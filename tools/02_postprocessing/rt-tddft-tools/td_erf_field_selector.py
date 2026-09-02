#!/usr/bin/env python3
"""Select one normalized shifted-erf field for two production time steps.

The selector always includes an internal 0.01 fs anchor.  It minimizes the
total number of propagation intervals subject to a midpoint-stage spectrum
target shared by all three selection steps.  The result is a frozen field card;
runtime jobs consume only the resolved F, k, and c.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
from scipy.special import erfc, erfcinv


HBAR_EV_FS = 0.6582119569
ANCHOR_DT_FS = 0.01


@dataclass(frozen=True)
class Candidate:
    k_fs_inv: float
    c: float
    t0_fs: float
    ramp_fs: float
    end_fs: float
    intervals_total: int
    lambda_each: tuple[float, ...]
    argmax_energy_each_ev: tuple[float, ...]

    @property
    def lambda_max(self) -> float:
        return max(self.lambda_each)


def shifted_erf(time_fs: np.ndarray, k_fs_inv: float, c: float) -> np.ndarray:
    center = erfcinv(2.0 * c) / k_fs_inv
    raw = 0.5 * erfc(k_fs_inv * (center - time_fs))
    return (raw - c) / (1.0 - c)


def common_time_quantum(values_fs: Sequence[float]) -> float:
    values = [Fraction(str(value)).limit_denominator(1_000_000) for value in values_fs]
    denominator = math.lcm(*(value.denominator for value in values))
    ticks = [value.numerator * (denominator // value.denominator) for value in values]
    numerator = math.lcm(*ticks)
    return float(Fraction(numerator, denominator))


def end_time(ramp_fs: float, sample_fs: float, steps_fs: Sequence[float]) -> float:
    quantum = common_time_quantum(steps_fs)
    return quantum * math.ceil((ramp_fs + sample_fs) / quantum - 1.0e-13)


def midpoint_stage_spectrum(
    k_fs_inv: float,
    c: float,
    dt_fs: float,
    end_fs: float,
    gap_ev: float,
    cutoff_ev: float,
) -> tuple[float, float]:
    intervals = int(round(end_fs / dt_fs))
    times = np.arange(intervals + 1, dtype=float) * dt_fs
    nodes = shifted_erf(times, k_fs_inv, c)
    stages = 0.5 * (nodes[:-1] + nodes[1:])
    jumps = np.empty(intervals + 1, dtype=float)
    jumps[0] = stages[0]
    jumps[1:-1] = np.diff(stages)
    jumps[-1] = 1.0 - stages[-1]

    nfft = 1
    while nfft < 16 * jumps.size:
        nfft *= 2
    spectrum = np.fft.rfft(jumps, n=nfft)
    energies = 2.0 * math.pi * HBAR_EV_FS * np.fft.rfftfreq(nfft, d=dt_fs)
    selected = np.flatnonzero((energies >= gap_ev) & (energies <= cutoff_ev))
    if selected.size == 0:
        raise ValueError("band gap is not below the common first-Nyquist cutoff")
    coarse_index = selected[np.argmax(np.abs(spectrum[selected]))]

    spacing = energies[1] - energies[0]
    lower = max(gap_ev, energies[coarse_index] - 2.0 * spacing)
    upper = min(cutoff_ev, energies[coarse_index] + 2.0 * spacing)
    probe = np.unique(np.concatenate(([gap_ev, cutoff_ev], np.linspace(lower, upper, 65))))
    phases = np.exp(-1j * np.outer(probe / HBAR_EV_FS, times))
    exact = np.abs(phases @ jumps)
    best = int(np.argmax(exact))
    return float(exact[best]), float(probe[best])


def evaluate(
    gap_ev: float,
    steps_fs: Sequence[float],
    k_fs_inv: float,
    c: float,
    delta: float,
    sample_fs: float,
) -> Candidate:
    t0_fs = float(erfcinv(2.0 * c) / k_fs_inv)
    ramp_fs = float((erfcinv(2.0 * c) + erfcinv(2.0 * delta * (1.0 - c))) / k_fs_inv)
    resolved_end = end_time(ramp_fs, sample_fs, steps_fs)
    cutoff_ev = min(math.pi * HBAR_EV_FS / step for step in steps_fs)
    spectra = [
        midpoint_stage_spectrum(k_fs_inv, c, step, resolved_end, gap_ev, cutoff_ev)
        for step in steps_fs
    ]
    return Candidate(
        k_fs_inv=k_fs_inv,
        c=c,
        t0_fs=t0_fs,
        ramp_fs=ramp_fs,
        end_fs=resolved_end,
        intervals_total=sum(int(round(resolved_end / step)) for step in steps_fs),
        lambda_each=tuple(item[0] for item in spectra),
        argmax_energy_each_ev=tuple(item[1] for item in spectra),
    )


def candidate_key(candidate: Candidate) -> tuple[float, ...]:
    return (candidate.intervals_total, candidate.ramp_fs, candidate.lambda_max)


def scan(
    gap_ev: float,
    steps_fs: Sequence[float],
    eta: float,
    delta: float,
    sample_fs: float,
    k_values: Iterable[float],
    c_values: Iterable[float],
) -> Candidate | None:
    feasible = []
    for k_fs_inv in k_values:
        for c in c_values:
            candidate = evaluate(gap_ev, steps_fs, float(k_fs_inv), float(c), delta, sample_fs)
            if candidate.lambda_max <= eta:
                feasible.append(candidate)
    return min(feasible, key=candidate_key) if feasible else None


def select_field(gap_ev: float, eta: float, h1_fs: float, h2_fs: float, delta: float, sample_fs: float) -> Candidate:
    if gap_ev <= 0.0 or eta <= 0.0 or eta >= 1.0:
        raise ValueError("gap must be positive and eta must be in (0, 1)")
    if h1_fs <= 0.0 or h2_fs <= 0.0:
        raise ValueError("time steps must be positive")
    steps = (ANCHOR_DT_FS, h1_fs, h2_fs)
    cutoff_ev = min(math.pi * HBAR_EV_FS / step for step in steps)
    if gap_ev >= cutoff_ev:
        raise ValueError(f"gap {gap_ev:g} eV reaches the common Nyquist cutoff {cutoff_ev:g} eV")

    warm = gap_ev / (2.0 * HBAR_EV_FS * math.sqrt(math.log(1.0 / eta)))
    coarse_k = np.linspace(0.7 * warm, 1.3 * warm, 13)
    coarse_c = np.logspace(-6.0, -3.0, 13)
    best = scan(gap_ev, steps, eta, delta, sample_fs, coarse_k, coarse_c)
    if best is None:
        raise RuntimeError("no feasible field found; widen the search or relax eta")

    refined_k = np.linspace(0.95 * best.k_fs_inv, 1.05 * best.k_fs_inv, 9)
    refined_c = np.logspace(math.log10(best.c) - 0.2, math.log10(best.c) + 0.2, 9)
    refined = scan(gap_ev, steps, eta, delta, sample_fs, refined_k, refined_c)
    return refined if refined is not None else best


def make_card(args: argparse.Namespace, candidate: Candidate) -> dict:
    selection_steps = [ANCHOR_DT_FS, args.h1_fs, args.h2_fs]
    resolved = {
        "field_form": "normalized_shifted_erf",
        "stage_definition": "endpoint_average",
        "amplitude_v_per_angstrom": args.amplitude_v_per_angstrom,
        "k_fs_inv": candidate.k_fs_inv,
        "c": candidate.c,
        "t0_fs": candidate.t0_fs,
        "selection": {
            "gap_ev": args.gap_ev,
            "eta": args.eta,
            "delta": args.delta,
            "sample_fs": args.sample_fs,
            "steps_fs": selection_steps,
        },
        "diagnostics": {
            "lambda_each": dict(zip(("anchor", "h1", "h2"), candidate.lambda_each)),
            "argmax_energy_each_ev": dict(zip(("anchor", "h1", "h2"), candidate.argmax_energy_each_ev)),
            "lambda_max": candidate.lambda_max,
            "ramp_fs": candidate.ramp_fs,
            "end_fs": candidate.end_fs,
            "intervals_total": candidate.intervals_total,
        },
    }
    fingerprint_payload = json.dumps(resolved, sort_keys=True, separators=(",", ":"))
    resolved["field_fingerprint_sha256"] = hashlib.sha256(fingerprint_payload.encode("utf-8")).hexdigest()
    resolved["abacus_input"] = {
        "td_error_amp": args.amplitude_v_per_angstrom,
        "td_error_k": candidate.k_fs_inv,
        "td_error_c": candidate.c,
    }
    return resolved


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap-ev", type=float, required=True)
    parser.add_argument("--eta", type=float, required=True)
    parser.add_argument("--h1-fs", type=float, required=True)
    parser.add_argument("--h2-fs", type=float, required=True)
    parser.add_argument("--amplitude-v-per-angstrom", type=float, required=True)
    parser.add_argument("--delta", type=float, default=1.0e-3)
    parser.add_argument("--sample-fs", type=float, default=1.0)
    parser.add_argument("--output", type=Path)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    candidate = select_field(args.gap_ev, args.eta, args.h1_fs, args.h2_fs, args.delta, args.sample_fs)
    card = make_card(args, candidate)
    rendered = json.dumps(card, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
