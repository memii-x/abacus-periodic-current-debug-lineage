#!/usr/bin/env python3
"""Verify that OFF/ON build receipts differ only in Berry diagnostics."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path
from typing import Any


ALLOWED_DIFFERENCES = {"ENABLE_BERRY_DIAGNOSTICS"}
SKIP_CACHE_KEYS = {"CMAKE_BINARY_DIR", "CMAKE_CACHEFILE_DIR", "CMAKE_HOME_DIRECTORY"}
KEY_PREFIXES = ("ENABLE_", "CMAKE_", "MPI_", "ELPA", "LIBXC", "MKL", "SCALAPACK", "BLAS", "LAPACK")
REQUIRED_CACHE_VALUES = {
    "CMAKE_BUILD_TYPE": "Release",
    "ENABLE_LCAO": "ON",
    "ENABLE_LIBRI": "OFF",
    "ENABLE_MLALGO": "OFF",
    "ENABLE_MPI": "ON",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_cache(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not raw or raw.startswith("//") or raw.startswith("#") or ":" not in raw or "=" not in raw:
            continue
        key_type, value = raw.split("=", 1)
        key, _ = key_type.split(":", 1)
        values[key] = value
    return values


def comparable_cache(values: dict[str, str]) -> dict[str, str]:
    result: dict[str, str] = {}
    for key, value in values.items():
        if key in SKIP_CACHE_KEYS or key.endswith("_DIR") or key.endswith("_DIRS"):
            continue
        if key.startswith(KEY_PREFIXES):
            result[key] = value
    result.setdefault("ENABLE_BERRY_DIAGNOSTICS", "OFF")
    return result


def normalized_ldd(path: Path) -> list[str]:
    lines = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = re.sub(r"\s+\(0x[0-9a-fA-F]+\)", "", raw).strip()
        if line:
            lines.append(line)
    return sorted(lines)


def normalized_ldd_sha256(path: Path) -> str:
    payload = "\n".join(normalized_ldd(path)) + "\n"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def receipt(args: argparse.Namespace) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    source_manifest = json.loads(args.source_identity.read_text(encoding="utf-8"))
    source_digest = source_manifest.get("identity_sha256")
    if not source_digest:
        errors.append("source identity has no identity_sha256")
    for label, cache, binary, ldd in (("off", args.off_cache, args.off_binary, args.off_ldd), ("on", args.on_cache, args.on_binary, args.on_ldd)):
        for required in (cache, binary, ldd):
            if not required.is_file():
                errors.append(f"{label}: missing {required}")
    off_values = comparable_cache(parse_cache(args.off_cache)) if args.off_cache.is_file() else {}
    on_values = comparable_cache(parse_cache(args.on_cache)) if args.on_cache.is_file() else {}
    differences = {
        key: {"off": off_values.get(key), "on": on_values.get(key)}
        for key in sorted(set(off_values) | set(on_values))
        if off_values.get(key) != on_values.get(key)
    }
    unexpected = sorted(set(differences) - ALLOWED_DIFFERENCES)
    if unexpected:
        errors.append("cache differences outside diagnostics: " + ", ".join(unexpected))
    if off_values.get("ENABLE_BERRY_DIAGNOSTICS") != "OFF":
        errors.append("OFF cache does not set ENABLE_BERRY_DIAGNOSTICS=OFF")
    if on_values.get("ENABLE_BERRY_DIAGNOSTICS") != "ON":
        errors.append("ON cache does not set ENABLE_BERRY_DIAGNOSTICS=ON")
    for key, expected in REQUIRED_CACHE_VALUES.items():
        if off_values.get(key) != expected or on_values.get(key) != expected:
            errors.append(
                f"both caches must set {key}={expected} "
                f"(off={off_values.get(key)!r}, on={on_values.get(key)!r})"
            )
    if args.off_binary.resolve() == args.on_binary.resolve():
        errors.append("OFF and ON binary paths are identical")
    if args.off_ldd.is_file() and args.on_ldd.is_file() and normalized_ldd(args.off_ldd) != normalized_ldd(args.on_ldd):
        errors.append("normalized ldd dependencies differ")
    result: dict[str, Any] = {
        "schema": 1,
        "verdict": "PASS" if not errors else "FAIL",
        "source_identity_sha256": source_digest,
        "allowed_cache_differences": sorted(ALLOWED_DIFFERENCES),
        "cache_differences": differences,
        "unexpected_differences": unexpected,
        "off": {"cache": str(args.off_cache), "cache_sha256": sha256(args.off_cache) if args.off_cache.is_file() else None, "binary": str(args.off_binary), "binary_sha256": sha256(args.off_binary) if args.off_binary.is_file() else None, "ldd": str(args.off_ldd), "ldd_sha256": sha256(args.off_ldd) if args.off_ldd.is_file() else None, "ldd_normalized_sha256": normalized_ldd_sha256(args.off_ldd) if args.off_ldd.is_file() else None},
        "on": {"cache": str(args.on_cache), "cache_sha256": sha256(args.on_cache) if args.on_cache.is_file() else None, "binary": str(args.on_binary), "binary_sha256": sha256(args.on_binary) if args.on_binary.is_file() else None, "ldd": str(args.on_ldd), "ldd_sha256": sha256(args.on_ldd) if args.on_ldd.is_file() else None, "ldd_normalized_sha256": normalized_ldd_sha256(args.on_ldd) if args.on_ldd.is_file() else None},
        "errors": errors,
    }
    return result, errors


def check_receipt(path: Path, source_identity: Path, off_binary: Path, on_binary: Path, off_ldd: Path, on_ldd: Path) -> int:
    data = json.loads(path.read_text(encoding="utf-8"))
    identity = json.loads(source_identity.read_text(encoding="utf-8"))
    errors = []
    if data.get("verdict") != "PASS":
        errors.append(f"receipt verdict is {data.get('verdict')!r}")
    if data.get("source_identity_sha256") != identity.get("identity_sha256"):
        errors.append("receipt/source identity mismatch")
    for side in ("off", "on"):
        side_data = data.get(side)
        if not isinstance(side_data, dict):
            errors.append(f"receipt lacks {side} build record")
            continue
        for field in ("binary_sha256", "ldd_normalized_sha256", "cache_sha256"):
            if not side_data.get(field):
                errors.append(f"receipt lacks {side}.{field}")
    actuals = {
        "off": (off_binary, off_ldd),
        "on": (on_binary, on_ldd),
    }
    for side, (binary, ldd) in actuals.items():
        if not binary.is_file():
            errors.append(f"actual {side} binary is missing: {binary}")
            continue
        if not ldd.is_file():
            errors.append(f"actual {side} ldd record is missing: {ldd}")
            continue
        side_data = data.get(side, {})
        actual_binary_sha256 = sha256(binary)
        if actual_binary_sha256 != side_data.get("binary_sha256"):
            errors.append(
                f"actual {side} binary hash {actual_binary_sha256} does not match receipt {side_data.get('binary_sha256')}"
            )
        actual_ldd_sha256 = normalized_ldd_sha256(ldd)
        if actual_ldd_sha256 != side_data.get("ldd_normalized_sha256"):
            errors.append(
                f"actual {side} normalized ldd hash {actual_ldd_sha256} does not match receipt {side_data.get('ldd_normalized_sha256')}"
            )
    if errors:
        for error in errors:
            print(f"BUILD_PAIR_CHECK error={error}")
        return 1
    print("BUILD_PAIR_CHECK verdict=PASS")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-receipt", type=Path)
    parser.add_argument("--source-identity", type=Path, required=True)
    parser.add_argument("--off-cache", type=Path)
    parser.add_argument("--on-cache", type=Path)
    parser.add_argument("--off-binary", type=Path)
    parser.add_argument("--on-binary", type=Path)
    parser.add_argument("--off-ldd", type=Path)
    parser.add_argument("--on-ldd", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.check_receipt:
        required_actuals = (args.off_binary, args.on_binary, args.off_ldd, args.on_ldd)
        if any(value is None for value in required_actuals):
            parser.error("--check-receipt requires --off-binary, --on-binary, --off-ldd, and --on-ldd")
        return check_receipt(
            args.check_receipt,
            args.source_identity,
            args.off_binary,
            args.on_binary,
            args.off_ldd,
            args.on_ldd,
        )
    required = (args.off_cache, args.on_cache, args.off_binary, args.on_binary, args.off_ldd, args.on_ldd, args.output)
    if any(value is None for value in required):
        parser.error("pair verification requires both caches, binaries, ldd files, and --output")
    result, _ = receipt(args)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"BUILD_PAIR verdict={result['verdict']} source_identity_sha256={result['source_identity_sha256']}")
    return 0 if result["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
