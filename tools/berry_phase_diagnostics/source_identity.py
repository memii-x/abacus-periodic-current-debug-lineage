#!/usr/bin/env python3
"""Create a reproducible identity for a dirty exploratory source tree.

The manifest covers the parent commit, the complete tracked patch, and every
file in modified or untracked paths.  Write it outside the source tree (for
example, into a run directory) so the manifest cannot change its own inventory.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def git(root: Path, *args: str, binary: bool = False) -> bytes:
    result = subprocess.run(
        ["git", *args], cwd=root, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    return result.stdout if binary else result.stdout.decode("utf-8", errors="replace").encode("utf-8")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def status_paths(root: Path) -> list[tuple[str, str]]:
    raw = git(root, "status", "--porcelain=v1", "-z").decode("utf-8", errors="surrogateescape")
    result: list[tuple[str, str]] = []
    for entry in raw.split("\0"):
        if not entry:
            continue
        status = entry[:2]
        path = entry[3:]
        if " -> " in path:
            path = path.split(" -> ", 1)[1]
        result.append((status, path))
    return result


def changed_paths(root: Path, statuses: list[tuple[str, str]]) -> list[tuple[str, str]]:
    paths = {path: status for status, path in statuses}
    tracked = git(root, "diff", "--name-only", "--no-renames", "HEAD", "-z").decode(
        "utf-8", errors="surrogateescape"
    )
    for path in tracked.split("\0"):
        if path:
            paths.setdefault(path, " M")
    return sorted((status, path) for path, status in paths.items())


def file_inventory(root: Path, status_items: list[tuple[str, str]]) -> list[dict[str, str | int]]:
    files: dict[str, dict[str, str | int]] = {}
    for status, relative in status_items:
        path = root / relative
        candidates = [path] if path.is_file() else sorted(p for p in path.rglob("*") if p.is_file()) if path.is_dir() else []
        for candidate in candidates:
            rel = candidate.relative_to(root).as_posix()
            data = candidate.read_bytes()
            files[rel] = {
                "path": rel,
                "status": status,
                "size": len(data),
                "sha256": sha256_bytes(data),
            }
    return [files[key] for key in sorted(files)]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    statuses = status_paths(root)
    inventory = file_inventory(root, changed_paths(root, statuses))
    patch = git(root, "diff", "--binary", "--no-ext-diff", "HEAD", binary=True)
    payload: dict[str, object] = {
        "schema": 1,
        "source_root": str(root),
        "git_head": git(root, "rev-parse", "HEAD").decode().strip(),
        "git_branch": git(root, "branch", "--show-current").decode().strip(),
        "git_status": [{"status": status, "path": path} for status, path in statuses],
        "tracked_patch_sha256": sha256_bytes(patch),
        "changed_file_inventory": inventory,
        "generator": "tools/berry_phase_diagnostics/source_identity.py",
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["identity_sha256"] = sha256_bytes(canonical)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"SOURCE_IDENTITY identity_sha256={payload['identity_sha256']} files={len(inventory)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
