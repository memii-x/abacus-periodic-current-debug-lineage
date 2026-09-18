#!/usr/bin/env python3
"""Evaluate predeclared Berry short-window engineering gates.

The input metrics are produced by an external TDDFT analysis step.  This
checker deliberately does not manufacture a scientific convergence claim: it
only checks that a complete fixed-wavefunction diagnostic and an integrated
current/polarization short-window report satisfy the committed engineering
markers.  The default legacy link remains unchanged regardless of the result.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any


def finite_number(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be numeric")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    return number


def require_mapping(data: Any, label: str) -> dict[str, Any]:
    if not isinstance(data, dict):
        raise ValueError(f"{label} must be an object")
    return data


def evaluate(gates: dict[str, Any], metrics: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    try:
        fixed_gate = require_mapping(gates["fixed_wavefunction"], "fixed_wavefunction gate")
        fixed = require_mapping(metrics["fixed_wavefunction"], "fixed_wavefunction metrics")
        record_count = int(finite_number(fixed["record_count"], "fixed record_count"))
        if record_count < int(finite_number(fixed_gate["minimum_records"], "minimum_records")):
            reasons.append("fixed-wavefunction record count is below the minimum")
        statuses = require_mapping(fixed["status_counts"], "fixed status_counts")
        required_status = str(fixed_gate["required_status"])
        if int(statuses.get(required_status, 0)) != record_count or sum(int(v) for v in statuses.values()) != record_count:
            reasons.append("fixed-wavefunction status counts are incomplete or contain failures")
        if finite_number(fixed["max_nonfinite_records"], "max_nonfinite_records") > finite_number(
            fixed_gate["max_nonfinite_records"], "gate max_nonfinite_records"
        ):
            reasons.append("fixed-wavefunction nonfinite count exceeds the gate")
        if finite_number(fixed["max_first_order_info"], "max_first_order_info") > finite_number(
            fixed_gate["max_first_order_info"], "gate max_first_order_info"
        ):
            reasons.append("fixed-wavefunction LU INFO exceeds the gate")
        if finite_number(fixed["max_abs_determinant_phase_delta_rad"], "max_abs_determinant_phase_delta_rad") > finite_number(
            fixed_gate["max_abs_determinant_phase_delta_rad"], "gate max_abs_determinant_phase_delta_rad"
        ):
            reasons.append("fixed-wavefunction determinant phase delta exceeds the gate")

        pj_gate = require_mapping(gates["short_td_pj"], "short_td_pj gate")
        pj = require_mapping(metrics["short_td_pj"], "short_td_pj metrics")
        if finite_number(pj["field_V_per_m"], "field_V_per_m") < finite_number(
            pj_gate["minimum_field_V_per_m"], "gate minimum_field_V_per_m"
        ):
            reasons.append("short-TD field is below the declared signal floor")
        if finite_number(pj["integrated_current_polarization_corr"], "integrated correlation") < finite_number(
            pj_gate["minimum_integrated_current_polarization_corr"], "gate minimum correlation"
        ):
            reasons.append("integrated current/polarization correlation is below the gate")
        if finite_number(pj["integrated_rms_residual_over_peak_delta_P"], "integrated residual") > finite_number(
            pj_gate["maximum_integrated_rms_residual_over_peak_delta_P"], "gate maximum integrated residual"
        ):
            reasons.append("integrated current/polarization residual exceeds the gate")
    except (KeyError, TypeError, ValueError) as error:
        return "UNDETERMINED", [str(error)]
    return ("PASS" if not reasons else "FAIL"), reasons


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gates", type=Path, default=Path(__file__).with_name("precision_gates.json"))
    parser.add_argument("--metrics", type=Path, required=True)
    args = parser.parse_args()
    try:
        gates = json.loads(args.gates.read_text(encoding="utf-8"))
        metrics = json.loads(args.metrics.read_text(encoding="utf-8"))
        gates = require_mapping(gates, "gate specification")
        metrics = require_mapping(metrics, "metrics")
    except (OSError, json.JSONDecodeError, ValueError) as error:
        print(f"precision_gate=UNDETERMINED error={error}")
        return 2

    verdict, reasons = evaluate(gates, metrics)
    print(f"precision_gate={verdict}")
    for reason in reasons:
        print(f"precision_gate_reason={reason}")
    return 0 if verdict == "PASS" else 1 if verdict == "FAIL" else 2


if __name__ == "__main__":
    raise SystemExit(main())
