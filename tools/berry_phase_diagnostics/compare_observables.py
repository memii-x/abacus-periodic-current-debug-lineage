#!/usr/bin/env python3
"""Compare Berry physical markers without confusing text and physics gates.

The byte/text comparison remains a useful reproducibility diagnostic.  A
separate, predeclared numerical gate matches samples by time and observable,
checks completeness and finite values, and is only promotable to PASS when a
same-source build receipt and independent repeatability receipt are supplied.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any


SAMPLE_RE = re.compile(r"\bstep\s+(\d+)\s+time_fs\s+([^\s]+)")
NUMBER_RE = re.compile(r"(?<![A-Za-z_])[-+]?(?:(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|inf|nan)(?![A-Za-z_])", re.IGNORECASE)


@dataclass(frozen=True)
class Record:
    key: tuple[Any, ...]
    values: tuple[float, ...]
    raw: str


def numbers(line: str) -> tuple[float, ...]:
    return tuple(float(token) for token in NUMBER_RE.findall(line))


def physical_lines(path: Path) -> list[str]:
    return [
        line.strip()
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
        if line.strip() and "BERRY_DIAGNOSTICS" not in line and ("TD_OBSERVABLE_SAMPLE" in line or "P =" in line or "J_" in line)
    ]


def parse_log(path: Path) -> tuple[list[Record], list[str]]:
    records: list[Record] = []
    strict = physical_lines(path)
    sample: tuple[int, float] | None = None
    occurrence: dict[str, int] = {}
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if not line or "BERRY_DIAGNOSTICS" in line:
            continue
        if "TD_OBSERVABLE_SAMPLE" in line:
            match = SAMPLE_RE.search(line)
            if not match:
                raise ValueError(f"{path}: cannot parse observable sample: {line}")
            sample = (int(match.group(1)), float(match.group(2)))
            records.append(Record(("sample", sample), numbers(line), line))
            occurrence.clear()
        elif "P =" in line or "J_" in line:
            if sample is None:
                raise ValueError(f"{path}: observable precedes TD_OBSERVABLE_SAMPLE: {line}")
            kind = "P" if "P =" in line else "J"
            index = occurrence.get(kind, 0)
            occurrence[kind] = index + 1
            records.append(Record((kind, sample, index), numbers(line), line))
    return records, strict


def parse_current(path: Path) -> dict[int, Record]:
    rows: dict[int, Record] = {}
    for line_number, raw in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        fields = raw.split()
        if len(fields) != 4:
            raise ValueError(f"{path}:{line_number}: expected current_tot.txt columns step J_x J_y J_z")
        try:
            step = int(fields[0])
            values = tuple(float(field) for field in fields[1:])
        except ValueError:
            raise ValueError(f"{path}:{line_number}: non-numeric current_tot.txt row")
        if step <= 0:
            raise ValueError(f"{path}:{line_number}: current_tot.txt step must be positive, got {step}")
        if not all(math.isfinite(value) for value in values):
            raise ValueError(f"{path}:{line_number}: current_tot.txt contains a non-finite component")
        if step in rows:
            raise ValueError(f"{path}: duplicate current step {step}")
        rows[step] = Record(("current", step), values, raw.strip())
    return rows


def load_current_contract(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    expected = {
        "schema": 1,
        "file": "current_tot.txt",
        "columns": ["step", "J_x", "J_y", "J_z"],
        "directions": ["x", "y", "z"],
        "unit": "ABACUS native current_total/ucell.omega",
        "step_mapping": "current_tot row step = TD_OBSERVABLE_SAMPLE istep + 1",
    }
    for key, value in expected.items():
        if data.get(key) != value:
            raise ValueError(f"{path}: current contract {key}={data.get(key)!r}, expected {value!r}")
    return data


def current_sample_steps(records: list[Record]) -> list[int]:
    steps = [record.key[1][0] for record in records if record.key[0] == "sample"]
    if len(set(steps)) != len(steps):
        raise ValueError("duplicate TD_OBSERVABLE_SAMPLE step")
    return steps


def validate_current_alignment(path: Path, rows: dict[int, Record], sample_records: list[Record]) -> None:
    expected = [step + 1 for step in current_sample_steps(sample_records)]
    actual = list(rows)
    if actual != expected:
        missing = sorted(set(expected) - set(actual))
        extra = sorted(set(actual) - set(expected))
        raise ValueError(f"{path}: current/sample mapping mismatch; missing={missing}, extra={extra}, expected_order={expected}, actual_order={actual}")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_json_status(path: Path | None, label: str, run_identity: dict[str, Any] | None) -> str:
    if path is None:
        return "UNDETERMINED"
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        print(f"{label}=FAIL error={error}")
        return "FAIL"
    verdict = data.get("verdict")
    if verdict not in {"PASS", "FAIL"}:
        print(f"{label}=UNDETERMINED error=missing-valid-verdict")
        return "UNDETERMINED"
    if verdict == "FAIL":
        return "FAIL"
    if run_identity is None:
        print(f"{label}=UNDETERMINED error=missing-run-identity")
        return "UNDETERMINED"
    identity_pairs = {
        "source_identity_sha256": run_identity.get("source_identity_sha256"),
        "baseline_binary_sha256": run_identity.get("baseline_binary_sha256"),
        "instrumented_binary_sha256": run_identity.get("instrumented_binary_sha256"),
        "baseline_ldd_normalized_sha256": run_identity.get("baseline_ldd_normalized_sha256"),
        "instrumented_ldd_normalized_sha256": run_identity.get("instrumented_ldd_normalized_sha256"),
    }
    if not all(identity_pairs.values()):
        print(f"{label}=UNDETERMINED error=incomplete-run-identity")
        return "UNDETERMINED"
    if label == "build_identity":
        off = data.get("off")
        on = data.get("on")
        required = (
            bool(data.get("source_identity_sha256"))
            and isinstance(off, dict)
            and bool(off.get("binary_sha256"))
            and bool(off.get("ldd_normalized_sha256"))
            and isinstance(on, dict)
            and bool(on.get("binary_sha256"))
            and bool(on.get("ldd_normalized_sha256"))
        )
        if not required:
            print(f"{label}=UNDETERMINED error=incomplete-build-receipt")
            return "UNDETERMINED"
        if data["source_identity_sha256"] != identity_pairs["source_identity_sha256"]:
            print(f"{label}=FAIL error=source-identity-not-bound-to-run")
            return "FAIL"
        if off["binary_sha256"] != identity_pairs["baseline_binary_sha256"]:
            print(f"{label}=FAIL error=baseline-binary-not-bound-to-run")
            return "FAIL"
        if on["binary_sha256"] != identity_pairs["instrumented_binary_sha256"]:
            print(f"{label}=FAIL error=instrumented-binary-not-bound-to-run")
            return "FAIL"
        if off["ldd_normalized_sha256"] != identity_pairs["baseline_ldd_normalized_sha256"]:
            print(f"{label}=FAIL error=baseline-ldd-not-bound-to-run")
            return "FAIL"
        if on["ldd_normalized_sha256"] != identity_pairs["instrumented_ldd_normalized_sha256"]:
            print(f"{label}=FAIL error=instrumented-ldd-not-bound-to-run")
            return "FAIL"
        expected_receipt_hash = run_identity.get("build_pair_receipt_sha256")
        if expected_receipt_hash and sha256_file(path) != expected_receipt_hash:
            print(f"{label}=FAIL error=receipt-file-not-bound-to-run")
            return "FAIL"
    elif label == "repeatability":
        baseline = data.get("baseline_vs_baseline")
        instrumented = data.get("instrumented_vs_instrumented")
        required = (
            isinstance(baseline, dict)
            and baseline.get("verdict") == "PASS"
            and isinstance(instrumented, dict)
            and instrumented.get("verdict") == "PASS"
        )
        if not required:
            print(f"{label}=UNDETERMINED error=incomplete-repeatability-receipt")
            return "UNDETERMINED"
        for key, expected in identity_pairs.items():
            if data.get(key) != expected:
                print(f"{label}=FAIL error={key}-not-bound-to-run")
                return "FAIL"
        expected_input_hash = run_identity.get("input_bundle_sha256")
        if expected_input_hash and data.get("input_bundle_sha256") != expected_input_hash:
            print(f"{label}=FAIL error=input-bundle-not-bound-to-run")
            return "FAIL"
        expected_receipt_hash = run_identity.get("repeatability_receipt_sha256")
        if expected_receipt_hash and sha256_file(path) != expected_receipt_hash:
            print(f"{label}=FAIL error=repeatability-file-not-bound-to-run")
            return "FAIL"
    return verdict


def compare_records(lhs: list[Record], rhs: list[Record], absolute: float, relative: float) -> tuple[str, int, float, float, str]:
    left = {record.key: record for record in lhs}
    right = {record.key: record for record in rhs}
    if len(left) != len(lhs) or len(right) != len(rhs):
        return "FAIL", 0, math.inf, math.inf, "duplicate record key"
    if set(left) != set(right):
        return "FAIL", 0, math.inf, math.inf, "record completeness mismatch"
    differing = 0
    max_abs = 0.0
    max_rel = 0.0
    for key in sorted(left, key=repr):
        a, b = left[key], right[key]
        if len(a.values) != len(b.values):
            return "FAIL", differing, math.inf, math.inf, f"value count mismatch at {key!r}"
        for av, bv in zip(a.values, b.values):
            if not (math.isfinite(av) and math.isfinite(bv)):
                return "FAIL", differing, math.inf, math.inf, f"non-finite value at {key!r}"
            delta = abs(av - bv)
            scale = max(abs(av), abs(bv))
            max_abs = max(max_abs, delta)
            if scale > 0.0:
                max_rel = max(max_rel, delta / scale)
            if delta > absolute + relative * scale:
                differing += 1
    return ("PASS" if differing == 0 else "FAIL"), differing, max_abs, max_rel, ""


def current_records(path: Path) -> list[Record]:
    return list(parse_current(path).values())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("instrumented", type=Path)
    parser.add_argument("--baseline-current", type=Path)
    parser.add_argument("--instrumented-current", type=Path)
    parser.add_argument("--current-contract", type=Path, default=Path(__file__).with_name("current_tot_contract.json"))
    parser.add_argument("--tolerance-spec", type=Path, default=Path(__file__).with_name("regression_tolerances.json"))
    parser.add_argument("--pair-manifest", type=Path)
    parser.add_argument("--repeatability-receipt", type=Path)
    parser.add_argument("--run-identity", type=Path)
    parser.add_argument("--require-diagnostics", action="store_true")
    args = parser.parse_args()
    if bool(args.baseline_current) != bool(args.instrumented_current):
        parser.error("--baseline-current and --instrumented-current must be supplied together")
    spec = json.loads(args.tolerance_spec.read_text(encoding="utf-8"))
    current_contract = load_current_contract(args.current_contract)
    run_identity = None
    if args.run_identity:
        try:
            run_identity = json.loads(args.run_identity.read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            print(f"run_identity=FAIL error={error}")
            return 1
    physical_tol = spec["physical_markers"]
    current_tol = spec["current_tot"]
    base_records, base_strict = parse_log(args.baseline)
    inst_records, inst_strict = parse_log(args.instrumented)
    if not base_records or not inst_records:
        print("physical_numeric=FAIL error=no-physical-records")
        return 1
    required_kinds = {"sample", "P"}
    base_kinds = {record.key[0] for record in base_records}
    inst_kinds = {record.key[0] for record in inst_records}
    if not required_kinds.issubset(base_kinds) or not required_kinds.issubset(inst_kinds):
        print("physical_numeric=FAIL error=incomplete-observable-kinds")
        return 1
    strict_status = "PASS" if base_strict == inst_strict else "FAIL"
    strict_different = sum(left != right for left, right in zip(base_strict, inst_strict)) + abs(len(base_strict) - len(inst_strict))
    print(f"strict_text={strict_status} differing_lines={strict_different}")
    physical_status, physical_different, max_abs, max_rel, physical_error = compare_records(
        base_records, inst_records, float(physical_tol["absolute"]), float(physical_tol["relative"])
    )
    print(f"physical_numeric={physical_status} differing_values={physical_different} max_abs={max_abs:.17e} max_rel={max_rel:.17e}" + (f" error={physical_error}" if physical_error else ""))

    hard_failure = physical_status == "FAIL"
    if args.baseline_current and args.instrumented_current:
        try:
            base_current_rows = parse_current(args.baseline_current)
            inst_current_rows = parse_current(args.instrumented_current)
            validate_current_alignment(args.baseline_current, base_current_rows, base_records)
            validate_current_alignment(args.instrumented_current, inst_current_rows, inst_records)
            base_current = list(base_current_rows.values())
            inst_current = list(inst_current_rows.values())
        except (OSError, ValueError) as error:
            current_status, current_different, current_abs, current_rel, current_error = (
                "FAIL",
                0,
                math.inf,
                math.inf,
                str(error),
            )
        else:
            current_status, current_different, current_abs, current_rel, current_error = compare_records(
                base_current,
                inst_current,
                float(current_tol["absolute"]),
                float(current_tol["relative"]),
            )
            print(
                f"current_contract=PASS file={current_contract['file']} "
                f"directions={','.join(current_contract['directions'])} "
                f"unit={current_contract['unit']} mapping={current_contract['step_mapping']}"
            )
        print(f"current_numeric={current_status} differing_values={current_different} max_abs={current_abs:.17e} max_rel={current_rel:.17e}" + (f" error={current_error}" if current_error else ""))
        hard_failure = hard_failure or current_status == "FAIL"
    elif args.baseline_current or args.instrumented_current:
        print("current_numeric=FAIL error=only-one-current-file")
        hard_failure = True

    diagnostic_count = sum("BERRY_DIAGNOSTICS" in line for line in args.instrumented.read_text(encoding="utf-8", errors="replace").splitlines())
    diagnostics_status = "PASS" if diagnostic_count > 0 else "FAIL" if args.require_diagnostics else "UNDETERMINED"
    print(f"diagnostics={diagnostics_status} lines={diagnostic_count}")
    if args.require_diagnostics and diagnostic_count == 0:
        hard_failure = True
    build_status = load_json_status(args.pair_manifest, "build_identity", run_identity)
    repeat_status = load_json_status(args.repeatability_receipt, "repeatability", run_identity)
    print(f"build_identity={build_status}")
    print(f"repeatability={repeat_status}")
    if build_status == "FAIL" or repeat_status == "FAIL":
        hard_failure = True
    result = "FAIL" if hard_failure else "PASS" if build_status == "PASS" and repeat_status == "PASS" else "UNDETERMINED"
    print(f"COMPARE_OBSERVABLES result={result}")
    return {"PASS": 0, "FAIL": 1, "UNDETERMINED": 2}[result]


if __name__ == "__main__":
    raise SystemExit(main())
