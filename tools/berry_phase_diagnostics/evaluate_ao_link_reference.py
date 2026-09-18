#!/usr/bin/env python3
"""Evaluate the exploratory real-ABACUS fixed-AO link reference gate."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any


def finite(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be numeric")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    return number


def mapping(value: Any, label: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be an object")
    return value


def ratio_range(gate: dict[str, Any], label: str) -> tuple[float, float]:
    values = gate.get(label)
    if not isinstance(values, list) or len(values) != 2:
        raise ValueError(f"{label} must contain two bounds")
    lower, upper = (finite(value, f"{label}[{index}]") for index, value in enumerate(values))
    if lower > upper:
        raise ValueError(f"{label} lower bound exceeds upper bound")
    return lower, upper


def evaluate(gate: dict[str, Any], manifest: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    logs = mapping(manifest["logs"], "logs")
    factor1 = mapping(logs["factor1"], "factor1 log")
    factor8 = mapping(logs["factor8"], "factor8 log")
    factor1_metrics = mapping(factor1["metrics"], "factor1 metrics")
    factor8_metrics = mapping(factor8["metrics"], "factor8 metrics")
    minimum_records = int(finite(gate["minimum_records_per_factor"], "minimum_records_per_factor"))
    for label, metrics in (("factor1", factor1_metrics), ("factor8", factor8_metrics)):
        if int(finite(metrics["record_count"], f"{label} record_count")) < minimum_records:
            reasons.append(f"{label} record count is below the minimum")

    if finite(factor8_metrics["max_S_abs_error"], "factor8 max S error") > finite(
        gate["maximum_factor8_S_abs_error"], "maximum_factor8_S_abs_error"
    ):
        reasons.append("factor8 S error exceeds the gate")
    if finite(factor8_metrics["max_T_abs_error"], "factor8 max T error") > finite(
        gate["maximum_factor8_T_abs_error"], "maximum_factor8_T_abs_error"
    ):
        reasons.append("factor8 T error exceeds the gate")
    if finite(factor8_metrics["max_Q_abs_error"], "factor8 max Q error") > finite(
        gate["maximum_factor8_Q_abs_error"], "maximum_factor8_Q_abs_error"
    ):
        reasons.append("factor8 Q error exceeds the gate")
    if finite(factor8_metrics["max_observed_link_order2_abs_error"], "factor8 order2 link error") > finite(
        gate["maximum_factor8_observed_order2_link_error"], "maximum_factor8_observed_order2_link_error"
    ):
        reasons.append("factor8 observed order2 link error exceeds the gate")

    factor8_q = finite(factor8_metrics["max_Q_abs_error"], "factor8 max Q error")
    factor1_q = finite(factor1_metrics["max_Q_abs_error"], "factor1 max Q error")
    if factor8_q <= 0.0:
        raise ValueError("factor8 Q error must be positive for an improvement ratio")
    improvement = factor1_q / factor8_q
    if improvement < finite(gate["minimum_factor8_Q_improvement_ratio"], "minimum_factor8_Q_improvement_ratio"):
        reasons.append("factor8 Q improvement ratio is below the gate")

    scaling = mapping(manifest["q_scaling_factor8"], "q_scaling_factor8")
    ratios = mapping(scaling["doubling_q_error_ratios"], "doubling_q_error_ratios")
    order1_bounds = ratio_range(gate, "order1_q_doubling_ratio")
    order2_bounds = ratio_range(gate, "order2_q_doubling_ratio")
    for name, value in ratios.items():
        ratio = finite(value, name)
        bounds = order1_bounds if name.startswith("order1_") else order2_bounds if name.startswith("order2_") else None
        if bounds is None:
            raise ValueError(f"unexpected q-scaling ratio key: {name}")
        if not bounds[0] <= ratio <= bounds[1]:
            reasons.append(f"{name} is outside the declared q-scaling range")
    return ("PASS" if not reasons else "FAIL"), reasons


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--gates", type=Path, default=Path(__file__).with_name("precision_gates.json"))
    args = parser.parse_args()
    try:
        manifest = mapping(json.loads(args.manifest.read_text(encoding="utf-8")), "manifest")
        gates = mapping(json.loads(args.gates.read_text(encoding="utf-8")), "gate specification")
        gate = mapping(gates["real_ao_link_reference"], "real_ao_link_reference gate")
        verdict, reasons = evaluate(gate, manifest)
    except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError) as error:
        print(f"real_ao_link_gate=UNDETERMINED error={error}")
        return 2

    factor8_metrics = mapping(mapping(manifest["logs"], "logs")["factor8"], "factor8 log")["metrics"]
    factor1_metrics = mapping(mapping(manifest["logs"], "logs")["factor1"], "factor1 log")["metrics"]
    improvement = finite(factor1_metrics["max_Q_abs_error"], "factor1 max Q error") / finite(
        factor8_metrics["max_Q_abs_error"], "factor8 max Q error"
    )
    print(
        f"real_ao_link_gate={verdict} records_factor1={factor1_metrics['record_count']} "
        f"records_factor8={factor8_metrics['record_count']} "
        f"factor8_max_Q={factor8_metrics['max_Q_abs_error']:.17g} "
        f"factor8_Q_improvement={improvement:.17g}"
    )
    for reason in reasons:
        print(f"real_ao_link_gate_reason={reason}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
