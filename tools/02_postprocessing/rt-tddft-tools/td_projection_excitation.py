#!/usr/bin/env python3
"""Same-frame occupied-subspace projection for ABACUS LCAO rt-TDDFT.

This postprocessor consumes the files written by ``out_td_projection_data``:

* complete zero-field reference ``H(R)`` and ``S(R)`` CSR files;
* binary endpoint NAO wave functions;
* ``td_projection_snapshots.dat`` containing full-precision endpoint A and E.

For every snapshot and k point it folds the zero-field matrices into the
endpoint hybrid-gauge frame, solves the generalized reference eigenproblem,
and evaluates

    M = C_ref^H S(A_end) C_TD,
    N_exc = sum_k w_occ,k [N_active,k - Tr(M^H M)].

The current implementation intentionally targets nspin=1 integer-occupation
insulators.  It uses the exact ABACUS active-band rule
``abs(wg[k, band]) > td_occupation_threshold`` and therefore supports inactive
holes inside the propagated band span.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import glob
import json
import math
import multiprocessing as mp
import os
import re
import struct
import sys
from pathlib import Path
from typing import Iterable, Iterator, Sequence

# Small 158x158 folds/eigensolves are parallelized over k points.  Letting each
# worker also start a large BLAS team is substantially slower and can occupy an
# entire node unintentionally.  Advanced users may override this before launch
# with TD_PROJECTION_BLAS_THREADS.
_BLAS_THREADS = os.environ.get("TD_PROJECTION_BLAS_THREADS", "1")
for _variable in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_variable] = _BLAS_THREADS

import numpy as np

try:
    import scipy.linalg as sla
except ImportError as exc:  # pragma: no cover - exercised by deployment checks
    raise SystemExit(
        "td_projection_excitation.py requires scipy (in addition to numpy)."
    ) from exc


BOHR_TO_ANGSTROM = 0.529177210903
_COMPLEX_TOKEN = re.compile(
    r"^\(([-+0-9.eE]+),([-+0-9.eE]+)\)$"
)
_WFC_NAME = re.compile(r"^wfk(?P<k>[0-9]+)g(?P<g>[0-9]+)_nao\.dat$")


@dataclasses.dataclass(frozen=True)
class Snapshot:
    step: int
    time_fs: float
    a_end: np.ndarray
    e_end: np.ndarray
    occupation_threshold: float


@dataclasses.dataclass
class RealSpaceMatrices:
    path: Path
    nbasis: int
    declared_nR: int
    lat0_angstrom: float
    lattice_vectors: np.ndarray
    r_vectors: np.ndarray
    dense_blocks: np.ndarray

    @property
    def r_cart_bohr(self) -> np.ndarray:
        return (
            self.r_vectors @ self.lattice_vectors
            * (self.lat0_angstrom / BOHR_TO_ANGSTROM)
        )


@dataclasses.dataclass
class Wavefunction:
    path: Path
    k_index: int
    k_cart: np.ndarray
    energies_ry: np.ndarray
    weights: np.ndarray
    coefficients: np.ndarray  # shape (nbasis, nbands)

    @property
    def nbands(self) -> int:
        return self.coefficients.shape[1]

    @property
    def nbasis(self) -> int:
        return self.coefficients.shape[0]


@dataclasses.dataclass
class AnalysisContext:
    h_r: RealSpaceMatrices
    s_r: RealSpaceMatrices
    orthonormality_tolerance: float
    hermiticity_tolerance: float
    negative_loss_tolerance: float
    occupation_uniformity_tolerance: float
    save_singular_values: bool


class _LineReader:
    def __init__(self, handle: Iterable[str]):
        self._iterator = iter(handle)
        self.line_number = 0

    def next(self) -> str:
        line = next(self._iterator)
        self.line_number += 1
        return line.rstrip("\n")


def _parse_value_token(token: str) -> complex:
    match = _COMPLEX_TOKEN.match(token)
    if match:
        return complex(float(match.group(1)), float(match.group(2)))
    return complex(float(token), 0.0)


def _scan_marker(reader: _LineReader, marker: str) -> None:
    while True:
        line = reader.next().strip()
        if line.startswith("#") and marker in line:
            return


def _read_tokens(reader: _LineReader, count: int, converter) -> list:
    result: list = []
    while len(result) < count:
        line = reader.next().strip()
        if not line or line.startswith("#"):
            continue
        result.extend(converter(token) for token in line.split())
    if len(result) != count:
        raise ValueError(
            f"line {reader.line_number}: expected {count} values, got {len(result)}"
        )
    return result


def read_hcontainer_csr(path: os.PathLike[str] | str) -> RealSpaceMatrices:
    """Read the text CSR format emitted by ``write_hcontainer_csr``."""

    path = Path(path)
    nbasis: int | None = None
    declared_nr: int | None = None
    lat0_angstrom: float | None = None
    lattice_vectors: np.ndarray | None = None
    r_vectors: list[tuple[int, int, int]] = []
    blocks: list[np.ndarray] = []

    with path.open("r", encoding="utf-8") as handle:
        reader = _LineReader(handle)

        while True:
            line = reader.next()
            match = re.match(r"^\s*([0-9]+)\s+# number of localized basis", line)
            if match:
                nbasis = int(match.group(1))
                continue
            match = re.match(
                r"^\s*([0-9]+)\s+# number of Bravais lattice vector R", line
            )
            if match:
                declared_nr = int(match.group(1))
                # blank, lattice name, lattice constant, three lattice rows
                nonempty: list[str] = []
                while len(nonempty) < 5:
                    candidate = reader.next().strip()
                    if candidate:
                        nonempty.append(candidate)
                lat0_angstrom = float(nonempty[1].split()[0])
                lattice_vectors = np.asarray(
                    [[float(x) for x in row.split()[:3]] for row in nonempty[2:5]],
                    dtype=float,
                )
                continue
            if "CSR Format" in line:
                break

        if nbasis is None or declared_nr is None:
            raise ValueError(f"{path}: incomplete HContainer header")
        if lat0_angstrom is None or lattice_vectors is None:
            raise ValueError(f"{path}: missing lattice information")

        while True:
            try:
                line = reader.next().strip()
            except StopIteration:
                break
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) != 4:
                raise ValueError(
                    f"{path}:{reader.line_number}: invalid R-block header: {line}"
                )
            try:
                rx, ry, rz, nnz = (int(value) for value in fields)
            except ValueError as exc:
                raise ValueError(
                    f"{path}:{reader.line_number}: invalid R-block header: {line}"
                ) from exc

            _scan_marker(reader, "CSR values")
            values = np.asarray(
                _read_tokens(reader, nnz, _parse_value_token), dtype=np.complex128
            )
            _scan_marker(reader, "CSR column indices")
            columns = np.asarray(_read_tokens(reader, nnz, int), dtype=np.int64)
            _scan_marker(reader, "CSR row pointers")
            row_ptr = np.asarray(
                _read_tokens(reader, nbasis + 1, int), dtype=np.int64
            )

            if row_ptr[0] != 0 or row_ptr[-1] != nnz:
                raise ValueError(
                    f"{path}:{reader.line_number}: inconsistent CSR row pointers"
                )
            if np.any(np.diff(row_ptr) < 0):
                raise ValueError(f"{path}: non-monotonic CSR row pointers")
            if np.any(columns < 0) or np.any(columns >= nbasis):
                raise ValueError(f"{path}: CSR column index outside [0, nbasis)")

            dense = np.zeros((nbasis, nbasis), dtype=np.complex128)
            for irow in range(nbasis):
                begin, end = row_ptr[irow : irow + 2]
                dense[irow, columns[begin:end]] = values[begin:end]
            r_vectors.append((rx, ry, rz))
            blocks.append(dense)

    if len(blocks) != declared_nr:
        raise ValueError(
            f"{path}: header declares {declared_nr} R blocks, parsed {len(blocks)}"
        )
    return RealSpaceMatrices(
        path=path,
        nbasis=nbasis,
        declared_nR=declared_nr,
        lat0_angstrom=lat0_angstrom,
        lattice_vectors=lattice_vectors,
        r_vectors=np.asarray(r_vectors, dtype=np.int64),
        dense_blocks=np.asarray(blocks, dtype=np.complex128),
    )


def read_binary_complex_wfc(path: os.PathLike[str] | str) -> Wavefunction:
    """Read an ABACUS binary complex LCAO endpoint wave function."""

    path = Path(path)
    with path.open("rb") as handle:
        raw_header = handle.read(36)
    if len(raw_header) != 36:
        raise ValueError(f"{path}: truncated WFC header")

    k_index, kx, ky, kz, nbands, nbasis = struct.unpack("<i3d2i", raw_header)
    if k_index <= 0 or nbands <= 0 or nbasis <= 0:
        raise ValueError(
            f"{path}: invalid header (k={k_index}, nbands={nbands}, nbasis={nbasis})"
        )

    record_dtype = np.dtype(
        [
            ("band", "<i4"),
            ("energy", "<f8"),
            ("weight", "<f8"),
            ("coeff", "<f8", (nbasis, 2)),
        ],
        align=False,
    )
    expected_size = 36 + nbands * record_dtype.itemsize
    actual_size = path.stat().st_size
    if actual_size != expected_size:
        raise ValueError(
            f"{path}: expected {expected_size} bytes, found {actual_size}; "
            "only non-appended complex binary WFC files are supported"
        )

    records = np.memmap(
        path, mode="r", dtype=record_dtype, offset=36, shape=(nbands,)
    )
    expected_bands = np.arange(1, nbands + 1, dtype=np.int32)
    if not np.array_equal(records["band"], expected_bands):
        raise ValueError(f"{path}: band indices are not the expected 1..nbands sequence")
    coefficients = (
        np.asarray(records["coeff"][..., 0])
        + 1j * np.asarray(records["coeff"][..., 1])
    ).T.copy()
    return Wavefunction(
        path=path,
        k_index=k_index,
        k_cart=np.asarray([kx, ky, kz], dtype=float),
        energies_ry=np.asarray(records["energy"]).copy(),
        weights=np.asarray(records["weight"]).copy(),
        coefficients=coefficients,
    )


def read_snapshots(path: os.PathLike[str] | str) -> list[Snapshot]:
    path = Path(path)
    snapshots: list[Snapshot] = []
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            fields = stripped.split()
            if len(fields) != 9:
                raise ValueError(
                    f"{path}:{line_number}: expected 9 fields, got {len(fields)}"
                )
            snapshots.append(
                Snapshot(
                    step=int(fields[0]),
                    time_fs=float(fields[1]),
                    a_end=np.asarray([float(x) for x in fields[2:5]]),
                    e_end=np.asarray([float(x) for x in fields[5:8]]),
                    occupation_threshold=float(fields[8]),
                )
            )
    if not snapshots:
        raise ValueError(f"{path}: no projection snapshots found")
    steps = [snapshot.step for snapshot in snapshots]
    if len(set(steps)) != len(steps):
        raise ValueError(f"{path}: duplicate snapshot steps")
    return snapshots


def fold_matrix(matrix_r: RealSpaceMatrices, k_direct: np.ndarray, a_end: np.ndarray) -> np.ndarray:
    """Fold R blocks with the exact ABACUS endpoint hybrid-gauge phase."""

    phase_argument = (
        2.0 * np.pi * (matrix_r.r_vectors @ k_direct)
        + matrix_r.r_cart_bohr @ a_end
    )
    phases = np.exp(1j * phase_argument)
    return np.einsum("r,rij->ij", phases, matrix_r.dense_blocks, optimize=True)


def relative_hermiticity_error(matrix: np.ndarray) -> float:
    denominator = max(float(np.linalg.norm(matrix)), np.finfo(float).tiny)
    return float(np.linalg.norm(matrix - matrix.conj().T) / denominator)


def orthonormality_error(coefficients: np.ndarray, overlap: np.ndarray) -> float:
    gram = coefficients.conj().T @ overlap @ coefficients
    identity = np.eye(gram.shape[0], dtype=np.complex128)
    return float(np.linalg.norm(gram - identity, ord=2))


def metric_orthonormalize(
    coefficients: np.ndarray, overlap: np.ndarray
) -> tuple[np.ndarray, float, float]:
    """Return an S-orthonormal basis spanning exactly the same subspace.

    The TD propagator can leave roundoff-level norm drift that is larger than a
    very weak physical excitation.  Subspace population must not depend on
    column normalization, so use C (C^H S C)^(-1/2) after separately recording
    the uncorrected Gram error.
    """

    gram = coefficients.conj().T @ overlap @ coefficients
    gram = 0.5 * (gram + gram.conj().T)
    eigenvalues, eigenvectors = sla.eigh(gram, check_finite=False)
    minimum = float(np.min(eigenvalues))
    maximum = float(np.max(eigenvalues))
    if minimum <= 0.0:
        raise ValueError(
            f"coefficient Gram matrix is not positive definite (min={minimum:.3e})"
        )
    inverse_sqrt = (
        eigenvectors
        @ np.diag(eigenvalues ** -0.5)
        @ eigenvectors.conj().T
    )
    return coefficients @ inverse_sqrt, minimum, maximum


def occupied_subspace_loss(
    c_ref: np.ndarray, c_td: np.ndarray, overlap: np.ndarray
) -> tuple[float, np.ndarray, float]:
    """Return direct residual loss, singular values, and trace-difference loss."""

    cross = c_ref.conj().T @ overlap @ c_td
    singular_values = np.linalg.svd(cross, compute_uv=False)
    residual = c_td - c_ref @ cross
    direct_loss = float(
        np.real(np.trace(residual.conj().T @ overlap @ residual))
    )
    trace_loss = float(cross.shape[0] - np.sum(singular_values**2))
    return direct_loss, singular_values, trace_loss


def _discover_wfc_files(out_dir: Path, step: int) -> list[Path]:
    geometry_index = step + 1
    files: list[tuple[int, Path]] = []
    for path_string in glob.glob(str(out_dir / "WFC" / f"wfk*g{geometry_index}_nao.dat")):
        path = Path(path_string)
        match = _WFC_NAME.match(path.name)
        if match and int(match.group("g")) == geometry_index:
            files.append((int(match.group("k")), path))
    files.sort(key=lambda item: item[0])
    if not files:
        raise FileNotFoundError(
            f"no WFC files found for electronic step {step} in {out_dir / 'WFC'}"
        )
    expected = list(range(1, len(files) + 1))
    actual = [index for index, _ in files]
    if actual != expected:
        raise ValueError(
            f"step {step}: WFC k indices are incomplete or non-contiguous: "
            f"first={actual[:5]}, last={actual[-5:]}"
        )
    return [path for _, path in files]


def _parse_index_selection(text: str | None, upper_bound: int) -> list[int]:
    if text is None:
        return list(range(1, upper_bound + 1))
    selected: set[int] = set()
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            left, right = part.split("-", 1)
            selected.update(range(int(left), int(right) + 1))
        else:
            selected.add(int(part))
    if not selected or min(selected) < 1 or max(selected) > upper_bound:
        raise ValueError(
            f"selection must contain 1-based indices inside [1, {upper_bound}]"
        )
    return sorted(selected)


_WORKER_CONTEXT: AnalysisContext | None = None
_THREADPOOL_LIMITER = None


def _limit_worker_threads() -> None:
    global _THREADPOOL_LIMITER
    try:
        from threadpoolctl import threadpool_limits

        # Retain the controller for the complete worker lifetime.  Discarding
        # it immediately restores the original BLAS thread count.
        _THREADPOOL_LIMITER = threadpool_limits(limits=1)
    except ImportError:
        pass


def _analyze_one(task: tuple[Snapshot, Path]) -> dict:
    context = _WORKER_CONTEXT
    if context is None:
        raise RuntimeError("analysis worker context was not initialized")
    snapshot, wfc_path = task
    wavefunction = read_binary_complex_wfc(wfc_path)

    if wavefunction.nbasis != context.h_r.nbasis:
        raise ValueError(
            f"{wfc_path}: WFC nbasis={wavefunction.nbasis}, H(R) nbasis={context.h_r.nbasis}"
        )
    active_mask = np.abs(wavefunction.weights) > snapshot.occupation_threshold
    active_indices = np.flatnonzero(active_mask)
    if active_indices.size == 0:
        raise ValueError(f"{wfc_path}: no band satisfies the ABACUS active rule")
    if active_indices[-1] >= context.h_r.nbasis:
        raise ValueError(f"{wfc_path}: active band index exceeds basis dimension")

    active_weights = wavefunction.weights[active_mask]
    occupation_weight = float(np.mean(active_weights))
    weight_spread = float(np.max(np.abs(active_weights - occupation_weight)))
    weight_scale = max(abs(occupation_weight), np.finfo(float).tiny)
    if occupation_weight <= 0.0:
        raise ValueError(f"{wfc_path}: non-positive active occupation weight")
    if weight_spread / weight_scale > context.occupation_uniformity_tolerance:
        raise ValueError(
            f"{wfc_path}: fractional/non-uniform occupations are not supported; "
            f"relative active-weight spread={weight_spread / weight_scale:.3e}"
        )

    # ABACUS relation: k_direct = k_cartesian * transpose(lattice_vectors).
    k_direct = wavefunction.k_cart @ context.h_r.lattice_vectors.T
    h_k = fold_matrix(context.h_r, k_direct, snapshot.a_end)
    s_k = fold_matrix(context.s_r, k_direct, snapshot.a_end)
    h_herm = relative_hermiticity_error(h_k)
    s_herm = relative_hermiticity_error(s_k)
    if h_herm > context.hermiticity_tolerance:
        raise ValueError(
            f"{wfc_path}: folded H hermiticity error {h_herm:.3e} exceeds tolerance"
        )
    if s_herm > context.hermiticity_tolerance:
        raise ValueError(
            f"{wfc_path}: folded S hermiticity error {s_herm:.3e} exceeds tolerance"
        )
    # Remove only roundoff-level anti-Hermitian residue before the eigensolve.
    h_k = 0.5 * (h_k + h_k.conj().T)
    s_k = 0.5 * (s_k + s_k.conj().T)

    highest_active = int(active_indices[-1])
    _, reference_prefix = sla.eigh(
        h_k,
        s_k,
        subset_by_index=(0, highest_active),
        driver="gvx",
        check_finite=False,
        overwrite_a=True,
        overwrite_b=True,
    )
    c_ref = reference_prefix[:, active_indices]
    c_td = wavefunction.coefficients[:, active_indices]
    ref_orth = orthonormality_error(c_ref, s_k)
    td_orth = orthonormality_error(c_td, s_k)
    if ref_orth > context.orthonormality_tolerance:
        raise ValueError(
            f"{wfc_path}: reference orthonormality error {ref_orth:.3e} exceeds tolerance"
        )
    if td_orth > context.orthonormality_tolerance:
        raise ValueError(
            f"{wfc_path}: TD orthonormality error {td_orth:.3e} exceeds tolerance"
        )

    # Use a canonically normalized basis spanning the identical TD subspace.
    # This removes norm drift from the population without hiding it: td_orth
    # and the Gram eigenvalue range remain explicit output diagnostics.
    c_td_orth, td_gram_min, td_gram_max = metric_orthonormalize(c_td, s_k)
    raw_loss, singular_values, trace_loss = occupied_subspace_loss(
        c_ref, c_td_orth, s_k
    )
    if raw_loss < -context.negative_loss_tolerance:
        raise ValueError(
            f"{wfc_path}: subspace loss is significantly negative ({raw_loss:.3e})"
        )
    clipped_loss = max(raw_loss, 0.0)
    weighted_loss = occupation_weight * clipped_loss
    sigma_squared = singular_values**2
    sigma_violation = max(
        float(np.max(sigma_squared - 1.0)),
        float(np.max(-sigma_squared)),
        0.0,
    )

    result = {
        "step": snapshot.step,
        "time_fs": snapshot.time_fs,
        "k_index": wavefunction.k_index,
        "k_direct_x": float(k_direct[0]),
        "k_direct_y": float(k_direct[1]),
        "k_direct_z": float(k_direct[2]),
        "a_end_x_au": float(snapshot.a_end[0]),
        "a_end_y_au": float(snapshot.a_end[1]),
        "a_end_z_au": float(snapshot.a_end[2]),
        "active_bands": int(active_indices.size),
        "highest_active_band_1based": highest_active + 1,
        "occupation_weight": occupation_weight,
        "unweighted_loss_raw": raw_loss,
        "unweighted_loss": clipped_loss,
        "unweighted_loss_trace_check": trace_loss,
        "direct_trace_loss_difference": raw_loss - trace_loss,
        "weighted_excitation": weighted_loss,
        "sigma_min": float(np.min(singular_values)),
        "sigma_max": float(np.max(singular_values)),
        "sin_theta_max": float(
            np.sqrt(max(0.0, 1.0 - float(np.min(singular_values)) ** 2))
        ),
        "sigma_squared_bound_violation": sigma_violation,
        "reference_orth_error": ref_orth,
        "td_orth_error": td_orth,
        "td_gram_min_eigenvalue": td_gram_min,
        "td_gram_max_eigenvalue": td_gram_max,
        "h_hermiticity_error": h_herm,
        "s_hermiticity_error": s_herm,
    }
    if context.save_singular_values:
        result["singular_values"] = singular_values.tolist()
    return result


def _write_csv(path: Path, rows: Sequence[dict], fieldnames: Sequence[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _resolve_out_dir(case_or_out_dir: os.PathLike[str] | str) -> Path:
    path = Path(case_or_out_dir).expanduser().resolve()
    if (path / "td_projection_snapshots.dat").is_file():
        return path
    candidate = path / "OUT.ABACUS"
    if (candidate / "td_projection_snapshots.dat").is_file():
        return candidate
    raise FileNotFoundError(
        f"cannot find td_projection_snapshots.dat below {path} or {candidate}"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Compute same-endpoint-A occupied-subspace excitation from "
            "ABACUS out_td_projection_data files."
        )
    )
    parser.add_argument("case", help="case directory or its OUT.ABACUS directory")
    parser.add_argument(
        "--output-dir",
        help="analysis output directory (default: OUT.ABACUS/td_projection_analysis)",
    )
    parser.add_argument(
        "--steps",
        help="comma/range selection over snapshot step numbers, e.g. 272,312-352",
    )
    parser.add_argument(
        "--k-indices",
        help="1-based k-point subset for debugging, e.g. 1,2,10-20",
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--orthonormality-tol", type=float, default=1.0e-4)
    parser.add_argument("--hermiticity-tol", type=float, default=1.0e-8)
    parser.add_argument("--negative-loss-tol", type=float, default=1.0e-8)
    parser.add_argument("--occupation-uniformity-tol", type=float, default=1.0e-8)
    parser.add_argument("--save-singular-values", action="store_true")
    parser.add_argument("--plot", action="store_true")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.workers <= 0:
        raise ValueError("--workers must be positive")

    out_dir = _resolve_out_dir(args.case)
    analysis_dir = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else out_dir / "td_projection_analysis"
    )
    analysis_dir.mkdir(parents=True, exist_ok=True)

    snapshots = read_snapshots(out_dir / "td_projection_snapshots.dat")
    if args.steps:
        available_steps = {snapshot.step for snapshot in snapshots}
        requested_steps: set[int] = set()
        for part in args.steps.split(","):
            part = part.strip()
            if "-" in part:
                left, right = part.split("-", 1)
                requested_steps.update(range(int(left), int(right) + 1))
            elif part:
                requested_steps.add(int(part))
        missing = requested_steps - available_steps
        if missing:
            raise ValueError(f"requested steps are absent from metadata: {sorted(missing)}")
        snapshots = [s for s in snapshots if s.step in requested_steps]

    h_path = out_dir / "td_projection_ref_hrs1g1_nao.csr"
    s_path = out_dir / "td_projection_ref_srs1g1_nao.csr"
    print(f"Reading {h_path} ...", flush=True)
    h_r = read_hcontainer_csr(h_path)
    print(f"Reading {s_path} ...", flush=True)
    s_r = read_hcontainer_csr(s_path)
    if h_r.nbasis != s_r.nbasis:
        raise ValueError("H(R) and S(R) basis dimensions differ")
    if not np.allclose(h_r.lattice_vectors, s_r.lattice_vectors, atol=0.0, rtol=0.0):
        raise ValueError("H(R) and S(R) lattice vectors differ")
    if h_r.lat0_angstrom != s_r.lat0_angstrom:
        raise ValueError("H(R) and S(R) lattice constants differ")

    tasks: list[tuple[Snapshot, Path]] = []
    selected_k_count: int | None = None
    full_k_count: int | None = None
    for snapshot in snapshots:
        paths = _discover_wfc_files(out_dir, snapshot.step)
        if full_k_count is None:
            full_k_count = len(paths)
        elif full_k_count != len(paths):
            raise ValueError("different snapshots contain different k-point counts")
        selected = _parse_index_selection(args.k_indices, len(paths))
        if selected_k_count is None:
            selected_k_count = len(selected)
        tasks.extend((snapshot, paths[index - 1]) for index in selected)

    context = AnalysisContext(
        h_r=h_r,
        s_r=s_r,
        orthonormality_tolerance=args.orthonormality_tol,
        hermiticity_tolerance=args.hermiticity_tol,
        negative_loss_tolerance=args.negative_loss_tol,
        occupation_uniformity_tolerance=args.occupation_uniformity_tol,
        save_singular_values=args.save_singular_values,
    )
    global _WORKER_CONTEXT
    _WORKER_CONTEXT = context

    print(
        f"Analyzing {len(snapshots)} snapshots x {selected_k_count} k points "
        f"with {args.workers} worker(s) ...",
        flush=True,
    )
    if args.workers == 1:
        _limit_worker_threads()
        rows = [_analyze_one(task) for task in tasks]
    else:
        if sys.platform == "win32":
            raise RuntimeError(
                "--workers > 1 is supported on the Linux analysis host; "
                "use --workers 1 on Windows"
            )
        process_context = mp.get_context("fork")
        with process_context.Pool(
            processes=args.workers, initializer=_limit_worker_threads
        ) as pool:
            rows = []
            for completed, result in enumerate(
                pool.imap_unordered(_analyze_one, tasks, chunksize=1), 1
            ):
                rows.append(result)
                if completed % 100 == 0 or completed == len(tasks):
                    print(
                        f"  completed {completed}/{len(tasks)} k-snapshot projections",
                        flush=True,
                    )

    rows.sort(key=lambda row: (row["step"], row["k_index"]))
    k_fields = [
        "step",
        "time_fs",
        "k_index",
        "k_direct_x",
        "k_direct_y",
        "k_direct_z",
        "a_end_x_au",
        "a_end_y_au",
        "a_end_z_au",
        "active_bands",
        "highest_active_band_1based",
        "occupation_weight",
        "unweighted_loss_raw",
        "unweighted_loss",
        "unweighted_loss_trace_check",
        "direct_trace_loss_difference",
        "weighted_excitation",
        "sigma_min",
        "sigma_max",
        "sin_theta_max",
        "sigma_squared_bound_violation",
        "reference_orth_error",
        "td_orth_error",
        "td_gram_min_eigenvalue",
        "td_gram_max_eigenvalue",
        "h_hermiticity_error",
        "s_hermiticity_error",
    ]
    _write_csv(analysis_dir / "td_excitation_k.csv", rows, k_fields)

    total_rows: list[dict] = []
    singular_rows: list[dict] = []
    for snapshot in snapshots:
        group = [row for row in rows if row["step"] == snapshot.step]
        total_rows.append(
            {
                "step": snapshot.step,
                "time_fs": snapshot.time_fs,
                "kpoints_analyzed": len(group),
                "kpoints_full": full_k_count,
                "is_full_k_sum": int(len(group) == full_k_count),
                "excited_electrons": math.fsum(
                    row["weighted_excitation"] for row in group
                ),
                "ground_electrons_in_subset": math.fsum(
                    row["occupation_weight"] * row["active_bands"] for row in group
                ),
                "max_td_orth_error": max(row["td_orth_error"] for row in group),
                "max_reference_orth_error": max(
                    row["reference_orth_error"] for row in group
                ),
                "max_sigma_squared_bound_violation": max(
                    row["sigma_squared_bound_violation"] for row in group
                ),
                "min_sigma": min(row["sigma_min"] for row in group),
                "max_sigma": max(row["sigma_max"] for row in group),
                "max_h_hermiticity_error": max(
                    row["h_hermiticity_error"] for row in group
                ),
                "max_s_hermiticity_error": max(
                    row["s_hermiticity_error"] for row in group
                ),
            }
        )
        if args.save_singular_values:
            for row in group:
                for index, value in enumerate(row["singular_values"], 1):
                    singular_rows.append(
                        {
                            "step": row["step"],
                            "time_fs": row["time_fs"],
                            "k_index": row["k_index"],
                            "active_subspace_index": index,
                            "singular_value": value,
                            "one_minus_sigma_squared": 1.0 - value * value,
                        }
                    )

    total_fields = list(total_rows[0].keys())
    _write_csv(analysis_dir / "td_excitation_total.csv", total_rows, total_fields)
    if singular_rows:
        _write_csv(
            analysis_dir / "td_excitation_singular_values.csv",
            singular_rows,
            list(singular_rows[0].keys()),
        )

    provenance = {
        "definition": "same-endpoint-A occupied-subspace loss",
        "formula": "sum_k occupation_weight_k * (N_active - Tr(M^H M))",
        "numerical_estimator": "Tr(R^H S R), R=C_TD-C_ref(C_ref^H S C_TD)",
        "input_out_dir": str(out_dir),
        "h_r": str(h_path),
        "s_r": str(s_path),
        "snapshots": [snapshot.step for snapshot in snapshots],
        "full_k_count": full_k_count,
        "selected_k_count": selected_k_count,
        "is_full_k_sum": selected_k_count == full_k_count,
        "nspin": 1,
        "integer_occupation_only": True,
        "active_rule": "abs(wg) > snapshot occupation_threshold",
        "phase": "exp(i*(2*pi*k_direct.R + A_end.R_cart_bohr))",
        "tolerances": {
            "orthonormality": args.orthonormality_tol,
            "hermiticity": args.hermiticity_tol,
            "negative_loss": args.negative_loss_tol,
            "occupation_uniformity": args.occupation_uniformity_tol,
        },
        "blas_threads_per_worker": _BLAS_THREADS,
    }
    with (analysis_dir / "td_excitation_provenance.json").open(
        "w", encoding="utf-8"
    ) as handle:
        json.dump(provenance, handle, indent=2, ensure_ascii=False)
        handle.write("\n")

    if args.plot:
        try:
            import matplotlib.pyplot as plt
        except ImportError as exc:
            raise RuntimeError("--plot requires matplotlib") from exc
        figure, axis = plt.subplots(figsize=(7.2, 4.4))
        axis.plot(
            [row["time_fs"] for row in total_rows],
            [row["excited_electrons"] for row in total_rows],
            marker="o",
        )
        axis.set_xlabel("Time (fs)")
        axis.set_ylabel("Excited electrons")
        axis.grid(alpha=0.25)
        figure.tight_layout()
        figure.savefig(analysis_dir / "td_excitation_total.png", dpi=180)
        plt.close(figure)

    print("\nProjection summary")
    for row in total_rows:
        qualifier = "full" if row["is_full_k_sum"] else "partial-k diagnostic"
        print(
            f"  step={row['step']:d} time={row['time_fs']:.8g} fs "
            f"N_exc={row['excited_electrons']:.12e} ({qualifier}), "
            f"max TD orth err={row['max_td_orth_error']:.3e}"
        )
    print(f"Results written to {analysis_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

