#!/usr/bin/env python3
"""Derive and validate a short Berry smoke INPUT from a frozen reference."""

from __future__ import annotations

import argparse
import re
from pathlib import Path


VALUE_RE = re.compile(r"^(?P<indent>\s*)(?P<key>[A-Za-z_][A-Za-z0-9_]*)\s+(?P<value>[^\s#]+)(?P<tail>.*)$")


def values(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = VALUE_RE.match(line)
        if match and not line.lstrip().startswith("#"):
            result[match.group("key")] = match.group("value")
    return result


def replace(text: str, key: str, value: str) -> str:
    pattern = re.compile(rf"^(\s*){re.escape(key)}(\s+)[^\s#]+(.*)$", re.MULTILINE)
    updated, count = pattern.subn(lambda match: f"{match.group(1)}{key}{match.group(2)}{value}{match.group(3)}", text)
    if count != 1:
        raise ValueError(f"expected exactly one active {key} line, found {count}")
    return updated


def require_reference(data: dict[str, str], key: str, expected: str) -> None:
    actual = data.get(key)
    if actual is None:
        raise ValueError(f"reference INPUT lacks {key}")
    if key == "td_dt":
        if abs(float(actual) - float(expected)) > 1.0e-12:
            raise ValueError(f"reference {key}={actual}, expected {expected}")
    elif actual != expected:
        raise ValueError(f"reference {key}={actual}, expected {expected}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--td-dt", required=True)
    parser.add_argument("--td-tend", required=True)
    parser.add_argument("--scf-thr", required=True)
    parser.add_argument("--md-nstep", required=True)
    parser.add_argument("--estep-per-md", required=True)
    parser.add_argument("--suffix", required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit(f"refusing to overwrite {args.output}")
    reference = values(args.input)
    require_reference(reference, "td_dt", args.td_dt)
    require_reference(reference, "td_tend", args.td_tend)
    text = args.input.read_text(encoding="utf-8", errors="replace")
    for key, value in (("scf_thr", args.scf_thr), ("md_nstep", args.md_nstep), ("estep_per_md", args.estep_per_md), ("suffix", args.suffix)):
        text = replace(text, key, value)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(text, encoding="utf-8", newline="\n")
    derived = values(args.output)
    for key, expected in (("td_dt", args.td_dt), ("td_tend", args.td_tend), ("scf_thr", args.scf_thr), ("md_nstep", args.md_nstep), ("estep_per_md", args.estep_per_md), ("suffix", args.suffix)):
        require_reference(derived, key, expected)
    print(f"SMOKE_INPUT_VALID input={args.input} output={args.output} td_dt={derived['td_dt']} td_tend={derived['td_tend']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
