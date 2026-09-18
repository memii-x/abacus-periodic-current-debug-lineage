#!/usr/bin/env python3
"""Evaluate the independent occupied-subspace determinant diagnostic gate."""

from __future__ import annotations

import argparse
import json
import math
import re
from collections import Counter
from pathlib import Path
from typing import Any


NUMBER = r"(?:[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[+-]?(?:nan|inf))"
LINE = re.compile(
    rf"BERRY_DETERMINANT_REFERENCE .*?delta_phase=(?P<phase>{NUMBER})\s+"
    rf"delta_log_abs=(?P<log_abs>{NUMBER}).*?status=(?P<status>\S+)"
)


def read_gate(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    gate = data.get("independent_determinant_reference")
    if not isinstance(gate, dict):
        raise ValueError("gate specification lacks independent_determinant_reference")
    return gate


def parse_log(path: Path) -> dict[str, Any]:
    statuses: Counter[str] = Counter()
    max_phase = 0.0
    max_log_abs = 0.0
    nonfinite = 0
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = LINE.search(line)
        if match is None:
            continue
        phase = float(match.group("phase"))
        log_abs = float(match.group("log_abs"))
        status = match.group("status")
        statuses[status] += 1
        if not math.isfinite(phase) or not math.isfinite(log_abs):
            nonfinite += 1
            continue
        max_phase = max(max_phase, abs(phase))
        max_log_abs = max(max_log_abs, abs(log_abs))
    return {
        "record_count": sum(statuses.values()),
        "status_counts": dict(sorted(statuses.items())),
        "max_nonfinite_records": nonfinite,
        "max_abs_phase_delta_rad": max_phase,
        "max_abs_log_abs_delta": max_log_abs,
    }


def evaluate(gate: dict[str, Any], metrics: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    records = int(metrics["record_count"])
    statuses = metrics["status_counts"]
    required_status = str(gate["required_status"])
    if records < int(gate["minimum_records"]):
        reasons.append("determinant-reference record count is below the minimum")
    if int(statuses.get(required_status, 0)) != records or sum(int(value) for value in statuses.values()) != records:
        reasons.append("determinant-reference status counts are incomplete or contain failures")
    if float(metrics["max_nonfinite_records"]) > float(gate["max_nonfinite_records"]):
        reasons.append("determinant-reference nonfinite count exceeds the gate")
    if float(metrics["max_abs_phase_delta_rad"]) > float(gate["max_abs_phase_delta_rad"]):
        reasons.append("determinant-reference phase delta exceeds the gate")
    if float(metrics["max_abs_log_abs_delta"]) > float(gate["max_abs_log_abs_delta"]):
        reasons.append("determinant-reference log-absolute-determinant delta exceeds the gate")
    return ("PASS" if not reasons else "FAIL"), reasons


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--gates", type=Path, default=Path(__file__).with_name("precision_gates.json"))
    parser.add_argument("--metrics-out", type=Path)
    args = parser.parse_args()
    try:
        gate = read_gate(args.gates)
        metrics = parse_log(args.log)
        verdict, reasons = evaluate(gate, metrics)
    except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError) as error:
        print(f"determinant_reference_gate=UNDETERMINED error={error}")
        return 2

    payload = {"independent_determinant_reference": metrics, "verdict": verdict, "log": str(args.log)}
    if args.metrics_out:
        args.metrics_out.parent.mkdir(parents=True, exist_ok=True)
        args.metrics_out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        "determinant_reference_gate="
        f"{verdict} records={metrics['record_count']} "
        f"max_abs_phase={metrics['max_abs_phase_delta_rad']:.17g} "
        f"max_abs_log_abs={metrics['max_abs_log_abs_delta']:.17g}"
    )
    for reason in reasons:
        print(f"determinant_reference_gate_reason={reason}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
