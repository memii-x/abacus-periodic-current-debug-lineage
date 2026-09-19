#!/usr/bin/env python3
"""Evaluate the independent real-AO exponential-link reference.

The input manifest is produced from ``ao_moment_reference.py`` and contains
direct spherical-quadrature values for the exact exponential link together
with the production S/T/Q reconstruction.  This evaluator deliberately
stops at the fixed-AO link level; it does not claim an occupied-subspace or
production P/J convergence result.
"""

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


def evaluate(gate: dict[str, Any], manifest: dict[str, Any]) -> tuple[str, list[str], dict[str, float]]:
    reasons: list[str] = []
    logs = mapping(manifest.get("logs"), "logs")
    factor_metrics: dict[str, dict[str, Any]] = {}
    minimum_records = int(finite(gate["minimum_records_per_factor"], "minimum_records_per_factor"))
    for factor in ("factor1", "factor8"):
        entry = mapping(logs.get(factor), f"{factor} log")
        metrics = mapping(entry.get("metrics"), f"{factor} metrics")
        factor_metrics[factor] = metrics
        if int(finite(metrics.get("record_count"), f"{factor} record_count")) < minimum_records:
            reasons.append(f"{factor} record count is below the minimum")
        for key in ("max_observed_link_order1_abs_error", "max_observed_link_order2_abs_error"):
            finite(metrics.get(key), f"{factor} {key}")

    factor8 = factor_metrics["factor8"]
    order1_error = finite(factor8["max_observed_link_order1_abs_error"], "factor8 order1 link error")
    order2_error = finite(factor8["max_observed_link_order2_abs_error"], "factor8 order2 link error")
    if order2_error > finite(gate["maximum_factor8_order2_link_error"], "maximum_factor8_order2_link_error"):
        reasons.append("factor8 order2 link error exceeds the gate")
    if order1_error <= 0.0 or order2_error <= 0.0:
        reasons.append("factor8 link errors must be positive")
    improvement = order1_error / order2_error if order2_error > 0.0 else math.nan
    if improvement < finite(gate["minimum_factor8_order1_to_order2_improvement"], "minimum improvement"):
        reasons.append("factor8 order2 link does not improve enough over order1")

    scaling = mapping(manifest.get("q_scaling_factor8"), "q_scaling_factor8")
    q_metrics = mapping(scaling.get("metrics"), "q-scaling metrics")
    minimum_q_levels = int(finite(gate["minimum_q_levels"], "minimum_q_levels"))
    if len(q_metrics) < minimum_q_levels:
        reasons.append("q-scaling has fewer levels than the minimum")
    for level, metrics_value in q_metrics.items():
        metrics = mapping(metrics_value, f"q-scaling metrics {level}")
        first = finite(metrics.get("max_observed_link_order1_abs_error"), f"{level} order1 link error")
        second = finite(metrics.get("max_observed_link_order2_abs_error"), f"{level} order2 link error")
        if first <= 0.0 or second <= 0.0 or second >= first:
            reasons.append(f"{level} does not show a positive order2 improvement")

    ratios = mapping(scaling.get("doubling_q_error_ratios"), "doubling_q_error_ratios")
    order1_bounds = ratio_range(gate, "order1_q_doubling_ratio")
    order2_bounds = ratio_range(gate, "order2_q_doubling_ratio")
    for name, value in ratios.items():
        ratio = finite(value, name)
        bounds = order1_bounds if name.startswith("order1_") else order2_bounds if name.startswith("order2_") else None
        if bounds is None:
            raise ValueError(f"unexpected q-scaling ratio key: {name}")
        if not bounds[0] <= ratio <= bounds[1]:
            reasons.append(f"{name} is outside the declared q-scaling range")

    return ("PASS" if not reasons else "FAIL"), reasons, {
        "factor8_order1_link_error": order1_error,
        "factor8_order2_link_error": order2_error,
        "factor8_order1_to_order2_improvement": improvement,
        "q_level_count": float(len(q_metrics)),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--gates", type=Path, default=Path(__file__).with_name("precision_gates.json"))
    args = parser.parse_args()
    try:
        manifest = mapping(json.loads(args.manifest.read_text(encoding="utf-8")), "manifest")
        gates = mapping(json.loads(args.gates.read_text(encoding="utf-8")), "gate specification")
        gate = mapping(gates["independent_exact_link_reference"], "independent_exact_link_reference gate")
        verdict, reasons, metrics = evaluate(gate, manifest)
    except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError) as error:
        print(f"exact_link_reference_gate=UNDETERMINED error={error}")
        return 2

    print(
        f"exact_link_reference_gate={verdict} "
        f"q_levels={int(metrics['q_level_count'])} "
        f"factor8_order1={metrics['factor8_order1_link_error']:.17g} "
        f"factor8_order2={metrics['factor8_order2_link_error']:.17g} "
        f"factor8_improvement={metrics['factor8_order1_to_order2_improvement']:.17g}"
    )
    for reason in reasons:
        print(f"exact_link_reference_gate_reason={reason}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
