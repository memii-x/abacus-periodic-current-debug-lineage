#!/usr/bin/env python3
"""Independent LU reference and checker for the ABACUS Berry determinant path.

Without ``--actual-log`` this runs the historical NumPy/SciPy-only reference
suite.  With ``--actual-log`` it parses ``BERRY_LU_PROBE`` records emitted by
the MPI C++ test, and compares those records with an mpmath high-precision
determinant.  Singular, underflow, overflow, and NaN cases are classified as
having no usable phase instead of being silently compared as ordinary numbers.
"""

from __future__ import annotations

import argparse
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import lu
from scipy.linalg.lapack import get_lapack_funcs


@dataclass(frozen=True)
class MatrixCase:
    name: str
    matrix: np.ndarray
    singular: bool


def phase_distance(lhs: float, rhs: float) -> float:
    return float(abs(np.angle(np.exp(1j * (lhs - rhs)))))


def observed_complex(fields: dict[str, str]) -> tuple[float, float, bool, bool]:
    real = float(fields["real"])
    imag = float(fields["imag"])
    finite = math.isfinite(real) and math.isfinite(imag)
    magnitude = math.hypot(real, imag) if finite else math.inf
    finite = finite and math.isfinite(magnitude)
    phase_defined = finite and magnitude > 0.0
    return real, imag, finite, phase_defined


def cases() -> list[MatrixCase]:
    return [
        MatrixCase("complex_2x2", np.array([[1.0 + 2.0j, 2.0 - 1.0j], [-0.5 + 0.75j, 3.0 + 0.5j]], dtype=np.complex128), False),
        MatrixCase("pivot_3x3", np.array([[0.0 + 0.0j, 1.0 + 1.0j, 2.0], [2.0 - 1.0j, 3.0, 0.5], [1.0, 0.25j, 4.0]], dtype=np.complex128), False),
        MatrixCase("scaled_3x3", np.diag(np.array([1.0e-150, 1.0e150, 1.0], dtype=np.complex128)), False),
        MatrixCase("near_singular_2x2", np.array([[1.0 + 0.0j, 1.0], [1.0, 1.0 + 1.0e-12j]], dtype=np.complex128), False),
        MatrixCase("singular_2x2", np.array([[1.0 + 0.0j, 2.0], [2.0, 4.0]], dtype=np.complex128), True),
    ]


def check_numpy_case(case: MatrixCase) -> dict[str, object]:
    matrix = np.array(case.matrix, dtype=np.complex128, copy=True)
    sign, logabs = np.linalg.slogdet(matrix)
    direct_det = np.linalg.det(matrix)
    phase_slogdet = float(np.angle(sign)) if sign != 0 else float("nan")
    phase_direct = float(np.angle(direct_det)) if direct_det != 0 else float("nan")
    lu_factor = get_lapack_funcs("getrf", (matrix,))
    _, _, info = lu_factor(matrix, overwrite_a=False)
    permutation, lower, upper = lu(matrix)
    residual = float(np.linalg.norm(permutation @ lower @ upper - matrix) / max(np.linalg.norm(matrix), np.finfo(float).tiny))
    if residual > 1.0e-12:
        raise AssertionError(f"{case.name}: A=P*L*U residual {residual:.3e}")
    if case.singular and info <= 0:
        raise AssertionError(f"{case.name}: expected positive LAPACK INFO, got {info}")
    if not case.singular and info != 0:
        raise AssertionError(f"{case.name}: expected INFO=0, got {info}")
    if not case.singular and phase_distance(phase_slogdet, phase_direct) > 1.0e-12:
        raise AssertionError(f"{case.name}: determinant phase mismatch")
    return {"case": case.name, "shape": list(matrix.shape), "lapack_info": int(info), "plu_residual_A_minus_PLU": residual, "det_phase": phase_slogdet, "det_logabs": float(logabs), "det_abs_finite": bool(np.isfinite(logabs)), "det_direct_finite": bool(np.isfinite(abs(direct_det)))}


def high_precision_cases() -> dict[str, tuple[list[list[tuple[str, str]]], int, bool, bool]]:
    return {
        "pivot_2x2": ([[("0", "0"), ("1", "2")], [("3", "-1"), ("4", "0")]], 0, True, True),
        "near_singular_2x2": ([[("1", "0"), ("1", "0")], [("1", "0"), ("1", "1e-12")]], 0, True, True),
        "singular_2x2": ([[("1", "0"), ("2", "0")], [("2", "0"), ("4", "0")]], 1, True, False),
        "overflow_2x2": ([[("1e200", "0"), ("0", "0")], [("0", "0"), ("1e200", "0")]], 0, False, False),
        "underflow_2x2": ([[("1e-200", "0"), ("0", "0")], [("0", "0"), ("1e-200", "0")]], 0, True, False),
        "nan_1x1": ([[("nan", "0")]], 0, False, False),
    }


def mp_matrix(entries: list[list[tuple[str, str]]]) -> mp.matrix:
    result = mp.matrix(len(entries), len(entries[0]))
    for row, values in enumerate(entries):
        for column, (real, imag) in enumerate(values):
            result[row, column] = mp.mpc(real, imag)
    return result


def check_actual_log(path: Path) -> list[str]:
    expectations = high_precision_cases()
    actual: dict[str, dict[str, str]] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "BERRY_LU_PROBE" not in line:
            continue
        fields = dict(re.findall(r"(case|info|real|imag|finite|phase_defined)=([^\s]+)", line))
        required = {"case", "info", "real", "imag", "finite", "phase_defined"}
        if not required.issubset(fields):
            raise AssertionError(f"cannot parse complete probe line: {line}")
        if fields["case"] in actual:
            raise AssertionError(f"duplicate actual probe case: {fields['case']}")
        actual[fields["case"]] = fields
    errors: list[str] = []
    missing = sorted(set(expectations) - set(actual))
    if missing:
        errors.append("missing actual probe cases: " + ", ".join(missing))
    mp.mp.dps = 100
    for name, (entries, expected_info, expected_finite, expected_phase) in expectations.items():
        if name not in actual:
            continue
        result = actual[name]
        info = int(result["info"])
        real, imag, derived_finite, derived_phase_defined = observed_complex(result)
        printed_finite = result["finite"] == "1"
        printed_phase_defined = result["phase_defined"] == "1"
        if printed_finite != derived_finite:
            errors.append(
                f"{name}: finite marker={printed_finite}, but real/imag imply {derived_finite}"
            )
        if printed_phase_defined != derived_phase_defined:
            errors.append(
                f"{name}: phase_defined marker={printed_phase_defined}, "
                f"but real/imag imply {derived_phase_defined}"
            )
        finite = derived_finite
        phase_defined = derived_phase_defined
        if (info == 0) != (expected_info == 0):
            errors.append(f"{name}: info={info}, expected zero-status={expected_info == 0}")
        if finite != expected_finite:
            errors.append(f"{name}: finite={finite}, expected {expected_finite}")
        if phase_defined != expected_phase:
            errors.append(f"{name}: phase_defined={phase_defined}, expected {expected_phase}")
        if expected_phase:
            expected = mp.det(mp_matrix(entries))
            expected_abs = abs(expected)
            observed_abs = math.hypot(real, imag)
            amplitude_error = abs(mp.mpf(observed_abs) - expected_abs)
            amplitude_tolerance = mp.mpf("1e-15") + mp.mpf("1e-10") * expected_abs
            if amplitude_error > amplitude_tolerance:
                errors.append(
                    f"{name}: determinant magnitude error={mp.nstr(amplitude_error, 6)} "
                    f"> tolerance={mp.nstr(amplitude_tolerance, 6)}"
                )
            observed_phase = math.atan2(imag, real)
            expected_phase_value = float(mp.arg(expected))
            phase_error = phase_distance(observed_phase, expected_phase_value)
            if phase_error > 1.0e-10:
                errors.append(f"{name}: determinant phase error={phase_error:.6e} rad")
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--actual-log", type=Path, help="MPI C++ test output containing BERRY_LU_PROBE records")
    args = parser.parse_args()
    if args.actual_log:
        errors = check_actual_log(args.actual_log)
        if errors:
            for error in errors:
                print(f"ACTUAL_LU_REFERENCE error={error}")
            return 1
        print("ACTUAL_LU_REFERENCE result=PASS cases=6 path=ScaLAPACK-getrf-local-pivot-MPI_PROD")
        return 0
    for case in cases():
        result = check_numpy_case(case)
        if args.json:
            print(json.dumps(result, sort_keys=True))
        else:
            print("REFERENCE_LU" + "".join(f" {key}={value}" for key, value in result.items()))
    print("REFERENCE_LU_NOTE actual ABACUS path not run; use --actual-log from MODULE_IO_berry_lcao_determinant_test_parallel")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
