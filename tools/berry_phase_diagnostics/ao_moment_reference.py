#!/usr/bin/env python3
"""Independent low-angular-momentum two-centre reference for Berry moments.

The probe log is emitted only by an ABACUS diagnostics build with
``ABACUS_BERRY_MOMENT_PROBE=1``.  This tool reads the original radial values from
an ``.orb`` file and evaluates the three-dimensional integrals directly in
spherical coordinates around the row centre.  The real-harmonic convention is
implemented for s, p, and d channels; this is a reference for the two-centre
integration, not a replacement for the production integral tables.
"""

from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

import numpy as np


PROBE_RE = re.compile(
    r"BERRY_MOMENT_PROBE\s+index=(?P<index>\d+)\s+iw1=(?P<iw1>-?\d+)\s+iw2=(?P<iw2>-?\d+)"
    r"\s+atom1=(?P<atom1>-?\d+)\s+atom2=(?P<atom2>-?\d+)"
    r"(?:\s+L1=(?P<L1>-?\d+)\s+N1=(?P<N1>-?\d+)\s+m1=(?P<m1>-?\d+)"
    r"\s+L2=(?P<L2>-?\d+)\s+N2=(?P<N2>-?\d+)\s+m2=(?P<m2>-?\d+))?"
    r"\s+R=\((?P<R>[^)]*)\)"
    r"\s+S=(?P<S>[^\s]+)(?:\s+T=\((?P<T>[^)]*)\))?"
    r"\s+rcut_sum=(?P<rcut>[^\s]+)\s+Q=\((?P<Q>[^)]*)\)"
)


def parse_orbital_channels(path: Path) -> tuple[np.ndarray, dict[tuple[int, int], np.ndarray]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    mesh = None
    dr = None
    for line in lines:
        fields = line.split()
        if len(fields) == 2 and fields[0] == "Mesh":
            mesh = int(fields[1])
        elif len(fields) == 2 and fields[0] == "dr":
            dr = float(fields[1])
    if mesh is None or dr is None:
        raise ValueError(f"missing Mesh/dr in {path}")

    channels: dict[tuple[int, int], list[float]] = {}
    for index, line in enumerate(lines[:-1]):
        if line.strip() != "Type                   L                   N":
            continue
        header = lines[index + 1].split()
        if len(header) != 3:
            raise ValueError(f"malformed orbital channel header near line {index + 2}")
        _, l_value, n_value = (int(value) for value in header)
        values: list[float] = []
        cursor = index + 2
        while cursor < len(lines) and len(values) < mesh:
            if lines[cursor].strip() == "Type                   L                   N":
                break
            values.extend(float(value) for value in lines[cursor].split())
            cursor += 1
        if len(values) < mesh:
            raise ValueError(f"channel (L={l_value}, N={n_value}) is truncated")
        channels[(l_value, n_value)] = values[:mesh]

    radial = np.arange(mesh, dtype=float) * dr
    return radial, {key: np.asarray(values, dtype=float) for key, values in channels.items()}


def parse_orbital(path: Path, angular_momentum: int = 0, radial_index: int = 0) -> tuple[np.ndarray, np.ndarray]:
    radial, channels = parse_orbital_channels(path)
    key = (angular_momentum, radial_index)
    if key not in channels:
        raise ValueError(f"channel {key} not found in {path}")
    return radial, channels[key]


def parse_probe(path: Path) -> list[dict[str, object]]:
    records: list[dict[str, object]] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = PROBE_RE.search(line)
        if match is None:
            continue
        record = match.groupdict()
        records.append(
            {
                "index": int(record["index"]),
                "iw1": int(record["iw1"]),
                "iw2": int(record["iw2"]),
                "atom1": int(record["atom1"]),
                "atom2": int(record["atom2"]),
                "L1": int(record["L1"] or 0),
                "N1": int(record["N1"] or 0),
                "m1": int(record["m1"] or 0),
                "L2": int(record["L2"] or 0),
                "N2": int(record["N2"] or 0),
                "m2": int(record["m2"] or 0),
                "R": [float(value) for value in record["R"].split(",")],
                "S": float(record["S"]),
                "T": [float(value) for value in (record["T"] or "0,0,0").split(",")],
                "rcut_sum": float(record["rcut"]),
                "Q": [float(value) for value in record["Q"].split(",")],
            }
        )
    return records


def real_ylm(angular_momentum: int, magnetic_index: int, direction: np.ndarray) -> np.ndarray:
    """Return ABACUS's real Y_lm on a final axis of unit directions."""
    if angular_momentum == 0 and magnetic_index == 0:
        return np.full(direction.shape[:-1], 0.28209479177387814)
    x, y, z = (direction[..., index] for index in range(3))
    c0 = 0.28209479177387814
    c1 = 0.4886025119029199
    if angular_momentum == 1:
        if magnetic_index == 0:
            return c1 * z
        if magnetic_index == 1:
            return -c1 * x
        if magnetic_index == -1:
            return -c1 * y
    if angular_momentum == 2:
        c2 = 1.9364916731037085
        c3 = 1.118033988749895
        c4 = 2.23606797749979
        c5 = 0.5773502691896258
        c6 = 1.2909944487358056
        y00 = c0
        y10 = c1 * z
        y11 = -c1 * x
        y1m1 = -c1 * y
        y20 = c2 * z * y10 - c3 * y00
        y21 = c4 * z * y11
        y2m1 = c4 * z * y1m1
        y22 = c5 * y20 - c6 * y00 - c4 * x * y11
        y2m2 = -c4 * x * y1m1
        return {0: y20, 1: y21, -1: y2m1, 2: y22, -2: y2m2}.get(magnetic_index, np.full_like(x, np.nan))
    raise ValueError(f"unsupported real harmonic channel (L={angular_momentum}, m={magnetic_index})")


def direct_moments(
    radial_a: np.ndarray,
    values_a: np.ndarray,
    angular_momentum_a: int,
    magnetic_index_a: int,
    radial_b: np.ndarray,
    values_b: np.ndarray,
    angular_momentum_b: int,
    magnetic_index_b: int,
    separation: np.ndarray,
    radial_order: int,
    cosine_order: int,
    azimuth_order: int,
    q_vector: np.ndarray | None = None,
) -> tuple[float, np.ndarray, np.ndarray, complex | None]:
    """Integrate phi_A(r) phi_B(r-R) times 1 and r_i r_j."""
    if separation.shape != (3,):
        raise ValueError("separation must have three components")
    separation_radius = float(np.linalg.norm(separation))
    if separation_radius == 0.0:
        e3 = np.array([0.0, 0.0, 1.0])
    else:
        e3 = separation / separation_radius
    trial = np.array([0.0, 0.0, 1.0]) if abs(e3[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(trial, e3)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(e3, e1)

    radial_nodes, radial_weights = np.polynomial.legendre.leggauss(radial_order)
    cosine_nodes, cosine_weights = np.polynomial.legendre.leggauss(cosine_order)
    azimuth = 2.0 * math.pi * np.arange(azimuth_order, dtype=float) / azimuth_order
    cos_azimuth = np.cos(azimuth)
    sin_azimuth = np.sin(azimuth)
    sin_polar = np.sqrt(np.maximum(0.0, 1.0 - cosine_nodes * cosine_nodes))

    # The radial tables have compact support.  Linear interpolation is used
    # here so the independent reference does not reuse ABACUS's spline helper.
    def interpolate(query: np.ndarray, radial: np.ndarray, values: np.ndarray) -> np.ndarray:
        return np.interp(query, radial, values, left=values[0], right=0.0)

    overlap = 0.0
    first = np.zeros(3, dtype=float)
    second = np.zeros(6, dtype=float)
    exact = 0.0j if q_vector is not None else None
    radial_limit = float(radial_a[-1])
    for node, weight in zip(radial_nodes, radial_weights):
        r = 0.5 * radial_limit * (node + 1.0)
        radial_weight = 0.5 * radial_limit * weight * r * r
        direction = (
            cosine_nodes[:, None, None] * e3[None, None, :]
            + sin_polar[:, None, None]
            * (cos_azimuth[None, :, None] * e1[None, None, :] + sin_azimuth[None, :, None] * e2[None, None, :])
        )
        points = r * direction
        distance_b = np.linalg.norm(points - separation[None, None, :], axis=2)
        direction_b = np.zeros_like(points)
        nonzero_b = distance_b > 1.0e-14
        direction_b[nonzero_b] = points[nonzero_b] - separation[None, None, :]
        direction_b[nonzero_b] /= distance_b[nonzero_b, None]
        direction_b[~nonzero_b, 2] = 1.0
        angular_a = real_ylm(angular_momentum_a, magnetic_index_a, direction)
        angular_b = real_ylm(angular_momentum_b, magnetic_index_b, direction_b)
        if angular_momentum_b > 0:
            angular_b = np.where(nonzero_b, angular_b, 0.0)
        product = (
            interpolate(np.full_like(distance_b, r), radial_a, values_a)
            * angular_a
            * interpolate(distance_b, radial_b, values_b)
            * angular_b
        )
        weighted = cosine_weights[:, None] * (2.0 * math.pi / azimuth_order) * product
        overlap += radial_weight * float(np.sum(weighted))
        x = points[:, :, 0]
        y = points[:, :, 1]
        z = points[:, :, 2]
        if exact is not None:
            phase = np.exp(-1j * (q_vector[0] * x + q_vector[1] * y + q_vector[2] * z))
            exact += radial_weight * np.sum(weighted * phase)

        for component, value in enumerate((x, y, z)):
            first[component] += radial_weight * float(np.sum(weighted * value))
        components = (x * x, x * y, x * z, y * y, y * z, z * z)
        for component, value in enumerate(components):
            second[component] += radial_weight * float(np.sum(weighted * value))
    return overlap, first, second, exact


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--orbital", type=Path, required=True, help="row-centre .orb file")
    parser.add_argument("--orbital-b", type=Path, help="column-centre .orb file (defaults to --orbital)")
    parser.add_argument("--probe-log", type=Path, required=True)
    parser.add_argument("--radial-order", type=int, default=220)
    parser.add_argument("--cosine-order", type=int, default=100)
    parser.add_argument("--azimuth-order", type=int, default=128)
    parser.add_argument("--q", help="optional comma-separated Cartesian q for link comparison")
    args = parser.parse_args()

    radial_a, channels_a = parse_orbital_channels(args.orbital)
    orbital_b = args.orbital_b or args.orbital
    radial_b, channels_b = parse_orbital_channels(orbital_b)
    records = parse_probe(args.probe_log)
    if not records:
        raise SystemExit("no BERRY_MOMENT_PROBE records found")
    output: list[dict[str, object]] = []
    for record in records:
        separation = np.asarray(record["R"], dtype=float)
        key_a = (int(record["L1"]), int(record["N1"]))
        key_b = (int(record["L2"]), int(record["N2"]))
        if key_a not in channels_a or key_b not in channels_b:
            raise SystemExit(f"missing probe channel(s): A={key_a} B={key_b}")
        q_vector = None
        if args.q:
            q_vector = np.asarray([float(value) for value in args.q.split(",")], dtype=float)
            if q_vector.shape != (3,):
                raise SystemExit("--q must contain three comma-separated components")
        reference_s, reference_t, reference_q, reference_exact = direct_moments(
            radial_a,
            channels_a[key_a],
            int(record["L1"]),
            int(record["m1"]),
            radial_b,
            channels_b[key_b],
            int(record["L2"]),
            int(record["m2"]),
            separation,
            args.radial_order,
            args.cosine_order,
            args.azimuth_order,
            q_vector,
        )
        observed_s = float(record["S"])
        observed_t = np.asarray(record["T"], dtype=float)
        observed_q = np.asarray(record["Q"], dtype=float)
        result = {
                "index": record["index"],
                "L1": record["L1"],
                "N1": record["N1"],
                "m1": record["m1"],
                "L2": record["L2"],
                "N2": record["N2"],
                "m2": record["m2"],
                "R": record["R"],
                "observed_S": observed_s,
                "reference_S": reference_s,
                "S_abs_error": abs(observed_s - reference_s),
                "observed_T": record["T"],
                "reference_T": reference_t.tolist(),
                "T_abs_error_max": float(np.max(np.abs(observed_t - reference_t))),
                "observed_Q": record["Q"],
                "reference_Q": reference_q.tolist(),
                "Q_abs_error_max": float(np.max(np.abs(observed_q - reference_q))),
                "Q_relative_error_max": float(
                    np.max(np.abs(observed_q - reference_q) / np.maximum(np.abs(reference_q), 1.0e-14))
                ),
            }
        if q_vector is not None and reference_exact is not None:
            q = q_vector
            linear = reference_s - 1j * float(np.dot(q, reference_t))
            quadratic = float(
                q[0] * q[0] * reference_q[0]
                + 2.0 * q[0] * q[1] * reference_q[1]
                + 2.0 * q[0] * q[2] * reference_q[2]
                + q[1] * q[1] * reference_q[3]
                + 2.0 * q[1] * q[2] * reference_q[4]
                + q[2] * q[2] * reference_q[5]
            )
            # The exact exponential is evaluated in the same quadrature loop
            # only in the optional link mode; the moment-only path above stays
            # independent of any production Fourier helper.
            result["link_q"] = q.tolist()
            result["link_exact"] = [float(reference_exact.real), float(reference_exact.imag)]
            result["link_order1_from_reference"] = [float(linear.real), float(linear.imag)]
            result["link_order2_from_reference"] = [float((linear - 0.5 * quadratic).real), float((linear - 0.5 * quadratic).imag)]
            result["link_order1_abs_error"] = float(abs(reference_exact - linear))
            result["link_order2_abs_error"] = float(abs(reference_exact - (linear - 0.5 * quadratic)))
            observed_linear = observed_s - 1j * float(np.dot(q, observed_t))
            observed_quadratic = float(
                q[0] * q[0] * observed_q[0]
                + 2.0 * q[0] * q[1] * observed_q[1]
                + 2.0 * q[0] * q[2] * observed_q[2]
                + q[1] * q[1] * observed_q[3]
                + 2.0 * q[1] * q[2] * observed_q[4]
                + q[2] * q[2] * observed_q[5]
            )
            result["observed_link_order1_abs_error"] = float(abs(reference_exact - observed_linear))
            result["observed_link_order2_abs_error"] = float(
                abs(reference_exact - (observed_linear - 0.5 * observed_quadratic))
            )
        output.append(result)
    print(json.dumps({"orbital": str(args.orbital), "records": output}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
