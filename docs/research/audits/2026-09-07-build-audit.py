from __future__ import annotations

import argparse
import hashlib
import json
import re
from datetime import datetime
from pathlib import Path


ROOT = Path(r"E:\agent projects\codex\abacus代码检查")
LEDGER = ROOT / "work" / "research-ledger"
PENDING = Path(r"E:\CodexData\project-memory-state\pending\abacus-periodic-current-debug")
AUDIT_QUEUE = Path(r"E:\CodexData\project-memory-state\audit")
AUDITS = LEDGER / "docs" / "research" / "audits"
INBOX = LEDGER / "docs" / "research" / "inbox"
PRIOR_MANIFEST = AUDITS / "2026-09-03-input-manifest.json"

MERGED = {
    "20260831-234201-rt-tddft-four-dialogue-knowledge",
    "20260901-142738-mos2-kpoint-ramp-result-checkpoint",
    "20260901-180951-mos2-projection-coherence-diagnostic",
    "20260902-003659-rt-k-point-field-symmetry-development-ownership",
    "20260902-193933-field-symmetry-review-baseline",
    "20260903-205106-systematic-rt-validation-matrix-v1-evidence-revi",
    "20260905-155644-adiabatic-ramp-spectrum-knowledge",
    "20260905-222617-multi-computer-git-workflow",
    "20260905-225745-mos2-t1-t2-local-field-tests",
    "20260906-151822-chatgpt-share-edmk-force-extraction",
    "20260906-224345-refine-systematic-test-matrix-for-nonlinear-resp",
}

RETAINED = {
    "20260901-132025-td-hse-moving-ion-frame-audit":
        "Run 49283 terminal state and HSE/Nexc outputs could not be refreshed because SSH to host 125 timed out.",
    "20260905-003555-ws2-sg15-orbital-cell-relax-review":
        "Job 49451 scheduler terminal state could not be refreshed because SSH to host 125 timed out.",
    "20260906-211254-mos2-tzdp-k-mesh-convergence-confirmation":
        "External TZDP INPUT/KPT/current/polarization/field artifacts and hashes are not locally available.",
}

CLEAR_MARKERS = {
    "01a01f8d-c5c0-7891-bcd3-6e9bf2487c68",
    "01a0720c-80ea-7973-b662-e3078bf4febd",
}

ITEM_RE = re.compile(r"^- \[(evidence|decision|repro|handoff|learning|conflict)\] (.*)$")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def delta_id(text: str) -> str:
    match = re.search(r"(?m)^id:\s*(\S+)\s*$", text)
    if not match:
        raise ValueError("delta has no id")
    return match.group(1)


def items(text: str) -> list[dict[str, str]]:
    result = []
    for line in text.splitlines():
        match = ITEM_RE.match(line)
        if match:
            result.append({"kind": match.group(1), "text": match.group(2), "line": line})
    return result


def classify(item: dict[str, str], prior_lines: set[str], retained: bool) -> tuple[str, str]:
    text = item["text"].lower()
    if item["kind"] == "conflict":
        return "conflict", "Explicit semantic/provenance conflict; preserved with scope."
    if any(word in text for word in ("supersed", "corrected", "replacement", "replaced", "stopped original", "earlier ")):
        return "supersession", "Later evidence or user decision replaces an earlier state without deleting history."
    if item["line"] in prior_lines:
        return "duplicate", "Already frozen and partially represented by the 2026-09-03 audit; no second promotion."
    if retained:
        return "refinement", "Useful refinement, but the delta remains pending because its blocking evidence is incomplete."
    if item["kind"] in {"learning", "decision"}:
        return "refinement", "Refines the accepted interpretation or operating boundary."
    return "new", "New evidence, reproducible identity, or still-open handoff since the previous audit."


def prepare() -> None:
    now = datetime.now().astimezone().isoformat(timespec="seconds")
    prior_by_id: dict[str, set[str]] = {}
    if PRIOR_MANIFEST.exists():
        prior = json.loads(PRIOR_MANIFEST.read_text(encoding="utf-8"))
        for entry in prior.get("deltas", []):
            original = entry.get("original", "")
            try:
                prior_by_id[delta_id(original)] = {x["line"] for x in items(original)}
            except ValueError:
                pass

    manifest: dict[str, object] = {
        "collected_at": now,
        "ledger_head_before": None,
        "deltas": [],
        "markers": [],
        "cleanup_policy": "Only delete merged inputs after commit, push, remote full-SHA verification, and unchanged-hash recheck.",
    }

    classification_lines = [
        "# 2026-09-07 pending-item classification",
        "",
        f"Frozen at: `{now}`",
        "",
        "Categories follow the requested audit vocabulary: `new`, `refinement`, `duplicate`, `conflict`, and `supersession`.",
        "",
    ]
    counts = {key: 0 for key in ("new", "refinement", "duplicate", "conflict", "supersession")}

    for path in sorted(PENDING.glob("*.md")):
        raw = path.read_text(encoding="utf-8")
        ident = delta_id(raw)
        disposition = "merged-after-push-verification" if ident in MERGED else "retain-pending"
        reason = RETAINED.get(ident, "All durable content is represented with evidence and scope boundaries.")
        entry_items = items(raw)
        manifest["deltas"].append({
            "id": ident,
            "path": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "item_count": len(entry_items),
            "disposition": disposition,
            "reason": reason,
            "original": raw,
        })
        classification_lines.extend((f"## {ident}", "", f"Disposition: `{disposition}`. {reason}", ""))
        prior_lines = prior_by_id.get(ident, set())
        for index, item in enumerate(entry_items, 1):
            category, why = classify(item, prior_lines, ident in RETAINED)
            counts[category] += 1
            classification_lines.append(
                f"{index}. **{category}** / `{item['kind']}` - {why}\n   {item['text']}"
            )
        classification_lines.append("")

        if ident in MERGED:
            archived = re.sub(r"(?m)^status:\s*pending\s*$", "status: merged", raw, count=1)
            (INBOX / path.name).write_text(archived, encoding="utf-8", newline="\n")
        elif ident in RETAINED:
            stale_archive = INBOX / path.name
            if stale_archive.exists():
                stale_archive.unlink()

    for path in sorted(AUDIT_QUEUE.glob("abacus-periodic-current-debug--*.json")):
        raw = path.read_bytes()
        data = json.loads(raw)
        marker_id = path.stem.split("--", 1)[1]
        transcript = data.get("transcript_path")
        transcript_path = Path(transcript) if transcript else None
        transcript_exists = bool(transcript_path and transcript_path.exists())
        transcript_sha = None
        transcript_hash_error = None
        if transcript_exists:
            try:
                transcript_sha = sha256(transcript_path)
            except OSError as exc:
                transcript_hash_error = str(exc)
        manifest["markers"].append({
            "id": marker_id,
            "path": str(path),
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "status": data.get("status"),
            "transcript_path": transcript,
            "transcript_exists": transcript_exists,
            "transcript_sha256": transcript_sha,
            "transcript_hash_error": transcript_hash_error,
            "disposition": "clear-after-push-verification" if marker_id in CLEAR_MARKERS else "retain-pending-review",
        })

    import subprocess
    manifest["ledger_head_before"] = subprocess.check_output(
        ["git", "-C", str(LEDGER), "rev-parse", "HEAD"], text=True
    ).strip()
    manifest["classification_counts"] = counts
    (AUDITS / "2026-09-07-input-manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    classification_lines[5:5] = [
        f"Counts: new `{counts['new']}`, refinement `{counts['refinement']}`, duplicate `{counts['duplicate']}`, conflict `{counts['conflict']}`, supersession `{counts['supersession']}`.",
        "",
    ]
    (AUDITS / "2026-09-07-item-classification.md").write_text(
        "\n".join(classification_lines).rstrip() + "\n", encoding="utf-8", newline="\n"
    )


def cleanup() -> None:
    manifest_path = AUDITS / "2026-09-07-input-manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for entry in manifest["deltas"]:
        if entry["disposition"] != "merged-after-push-verification":
            continue
        path = Path(entry["path"])
        if not path.exists() or sha256(path) != entry["sha256"]:
            raise RuntimeError(f"delta changed or disappeared: {path}")
        path.unlink()
    for entry in manifest["markers"]:
        if entry["disposition"] != "clear-after-push-verification":
            continue
        path = Path(entry["path"])
        if not path.exists() or sha256(path) != entry["sha256"]:
            raise RuntimeError(f"marker changed or disappeared: {path}")
        path.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("prepare", "cleanup"))
    args = parser.parse_args()
    if args.mode == "prepare":
        prepare()
    else:
        cleanup()
