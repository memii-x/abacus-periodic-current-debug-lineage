#!/usr/bin/env python3
"""Compare CoF2 accepted observables from the 64-bit little-endian native files."""

from argparse import ArgumentParser
import csv
import json
import math
from pathlib import Path
import re
import struct

RY_TO_EV = 13.605698
OCC_SIZE = 2 * 4 * 5 * 5
DT_FS = 0.01
LIMITS = {
    "symmetry": {"energy_eV": 1e-6, "J_au": 1e-9, "Mz_uB": 1e-7, "occ": 1e-7, "field": 1e-14},
    "restart": {"energy_eV": 1e-8, "J_au": 1e-10, "Mz_uB": 1e-9, "occ": 1e-9, "field": 1e-14},
}


def unpack(stream, format_string):
    layout = struct.Struct("<" + format_string)
    return layout.unpack(stream.read(layout.size))


def cell_volume(path):
    text = path.read_text(encoding="utf-8")
    lat0 = float(re.search(r"LATTICE_CONSTANT\s*\n\s*(\S+)", text)[1])
    vectors = text.split("LATTICE_VECTORS", 1)[1].splitlines()[1:4]
    a, b, c = (tuple(map(float, row.split()[:3])) for row in vectors)
    determinant = sum(a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3]
                              - b[(i + 2) % 3] * c[(i + 1) % 3]) for i in range(3))
    return abs(determinant) * lat0**3


def endpoint(path, step):
    with path.open("rb") as stream:
        magic, saved_step, scalar_bytes = unpack(stream, "8sii")
        if magic != b"RTHSEND4" or saved_step != step or scalar_bytes != 16:
            raise ValueError(f"{path}: expected complex spinor Hubbard endpoint {step}")
        for _ in range(2):
            topology, count = unpack(stream, "QQ")
            stream.seek(4 * topology + scalar_bytes * count, 1)
        size, spin, _, _, nx, ny, nz, start, planes = unpack(stream, "9i")
        if spin != 4 or size != nx * ny * planes:
            raise ValueError(f"{path}: unexpected FFT slab")
        stream.seek(3 * size * 8, 1)
        mz_raw = math.fsum(unpack(stream, f"{size}d"))
        stream.seek(-8 * (1 + OCC_SIZE + 2), 2)
        if unpack(stream, "Q")[0] != OCC_SIZE:
            raise ValueError(f"{path}: unexpected Co occupation layout")
        occupancy = unpack(stream, f"{OCC_SIZE}d")
        hubbard, energy = unpack(stream, "dd")
    return (start, planes, nx, ny, nz), mz_raw, occupancy, hubbard, energy


def grid_weights(path, representatives, full_points):
    # RTHSEND4 ends with the identity, Co occupation and energy records.
    # In this case the identity contains 24 scalar geometry/field entries,
    # two k grids (count and xyz/weight), two species and six positions.
    identity_size = 24 + 2 + 4 * (representatives + full_points) + 3 * (2 + 6)
    with path.open("rb") as stream:
        stream.seek(-8 * (1 + identity_size + 1 + OCC_SIZE + 2), 2)
        if unpack(stream, "Q")[0] != identity_size:
            raise ValueError(f"{path}: unexpected native k-grid identity size")
        identity = unpack(stream, f"{identity_size}d")
    full_offset = 25 + 4 * representatives
    if identity[24] != representatives or identity[full_offset] != full_points:
        raise ValueError(f"{path}: unexpected k-grid sizes")
    reduced = identity[28:full_offset:4]
    full = identity[full_offset + 4:full_offset + 1 + 4 * full_points:4]
    if any(weight <= 0.0 for weight in reduced + full):
        raise ValueError(f"{path}: invalid nonpositive k weight")
    if any(not math.isclose(math.fsum(weights), 1.0, abs_tol=1e-12, rel_tol=0.0)
           for weights in (reduced, full)):
        raise ValueError(f"{path}: native k weights do not normalize to 1")
    return reduced, full


def numeric_series(path):
    rows = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        pieces = line.split()
        if pieces and pieces[0].isdigit():
            step = int(pieces[0]) - 1
            if step in rows:
                raise ValueError(f"{path}: duplicate step {step}")
            rows[step] = tuple(map(float, pieces[1:]))
    return rows


def electric_field(path, steps):
    values = {}
    for row in path.read_text(encoding="utf-8").splitlines():
        time_fs, value = map(float, row.split())
        step = round(time_fs / DT_FS)
        if step in values or not math.isclose(time_fs, step * DT_FS, abs_tol=1e-12):
            raise ValueError(f"{path}: electric field clock does not match {DT_FS} fs")
        values[step] = (value,)
    if 0 in steps:
        values.setdefault(0, (0.0,))
    return values


def read_case(path, steps):
    output = path / "OUT.CoF2"
    if (path / "case.exit").read_text().strip() != "0":
        raise ValueError(f"{path}: ABACUS did not exit normally")
    volume = cell_volume(path / "STRU")
    currents = numeric_series(output / "current_tot_comm.txt")
    vector_potentials = numeric_series(output / "vector_pot.txt")
    fields = [electric_field(file, steps) for file in sorted(output.glob("efield_*.txt"))]
    checkpoint = (output / "Restart_td.txt").read_text(encoding="utf-8").splitlines()
    clock, left, gauge, _, source = next(row.split() for row in checkpoint if not row.startswith("#"))
    if (int(clock), int(left), int(gauge), int(source)) != (steps[-1], steps[-1] - 1, 2, 0):
        raise ValueError(f"{path}: unexpected native field clock")
    if not fields or any(set(series) != set(steps) for series in [currents, vector_potentials, *fields]):
        raise ValueError(f"{path}: unexpected field/current clocks")
    samples = {}
    for step in steps:
        records = sorted(output.glob(f"RT_HS_ENDPOINT_{step}_*.bin"))
        if not records:
            raise ValueError(f"{path}: no native records at step {step}")
        slabs = sorted(endpoint(record, step) for record in records)
        occupancy, hubbard, energy = slabs[0][2:]
        z_coverage = 0
        for (start, planes, nx, ny, nz), _, occ, eu, total in slabs:
            if start != z_coverage or (occ, eu, total) != (occupancy, hubbard, energy):
                raise ValueError(f"{path}: inconsistent rank slabs at step {step}")
            z_coverage += planes
        if z_coverage != nz:
            raise ValueError(f"{path}: missing FFT planes at step {step}")
        mz = math.fsum(slab[1] for slab in slabs) * volume / (nx * ny * nz)
        field_values = tuple(value for source in fields for value in source[step])
        samples[step] = {
            "energy_eV": (energy * RY_TO_EV,),
            "J_au": currents[step],
            "Mz_uB": (mz,),
            "occ": occupancy,
            "field": vector_potentials[step] + field_values,
        }
    timing = (output / "td_sewing_timing.tsv").read_text(encoding="utf-8").splitlines()
    timings = csv.DictReader((row for row in timing if not row.startswith("#")), delimiter="\t")
    accepted = next(row for row in timings if row["scope"] == "accepted")
    count = int(accepted["nrep"])
    full_count = int(accepted["nfull"])
    operations = int(accepted["operations"])
    first_record = next(output.glob(f"RT_HS_ENDPOINT_{steps[0]}_*.bin"))
    weights, full_weights = grid_weights(first_record, count, full_count)
    return {"representatives": count, "full_points": full_count, "operations": operations,
            "representative_weights": sorted(set(weights)),
            "full_grid_weights": sorted(set(full_weights))}, samples


def compare(left, right, limits):
    if set(left) != set(right):
        raise ValueError("Comparison endpoints differ")
    return [
        {
            "step": step,
            **{
                key: max(abs(a - b) for a, b in zip(left[step][key], right[step][key], strict=True))
                for key in limits
            },
        }
        for step in sorted(left)
    ]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("case_root", type=Path)
    args = parser.parse_args()
    endpoints = {
        "z-full": range(7), "z-reduced": range(7), "xy-full": range(7), "xy-reduced": range(7),
        "z-prefix": range(4), "z-join": range(3, 7),
    }
    cases = {name: read_case(args.case_root / name, points) for name, points in endpoints.items()}
    comparisons = {}
    all_passed = True
    for label, reference, candidate, limits in (
        ("001", "z-full", "z-reduced", LIMITS["symmetry"]),
        ("110", "xy-full", "xy-reduced", LIMITS["symmetry"]),
        ("prefix", "z-reduced", "z-prefix", LIMITS["restart"]),
        ("restart", "z-reduced", "z-join", LIMITS["restart"]),
    ):
        ref_points = {step: cases[reference][1][step] for step in endpoints[candidate]}
        rows = compare(ref_points, cases[candidate][1], limits)
        passed = all(math.isfinite(row[key]) and row[key] <= limit
                     for row in rows for key, limit in limits.items())
        comparisons[label] = {"passed": passed, "limits": limits, "errors_per_step": rows}
        all_passed &= passed
    print(json.dumps({"cases": {name: item[0] for name, item in cases.items()},
                      "comparisons": comparisons}, indent=2))
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
