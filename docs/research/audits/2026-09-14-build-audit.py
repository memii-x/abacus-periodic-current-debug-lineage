from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
from datetime import datetime
from pathlib import Path


ROOT = Path(r"E:\agent projects\codex\abacus代码检查")
LEDGER = ROOT / "work" / "research-ledger"
PENDING = Path(r"E:\CodexData\project-memory-state\pending\abacus-periodic-current-debug")
AUDIT_QUEUE = Path(r"E:\CodexData\project-memory-state\audit")
AUDITS = LEDGER / "docs" / "research" / "audits"
INBOX = LEDGER / "docs" / "research" / "inbox"
PRIOR_MANIFEST = AUDITS / "2026-09-10-input-manifest.json"

RETAINED = {
    "20260901-132025-td-hse-moving-ion-frame-audit":
        "Run 49283 terminal HSE/EXX/Nexc evidence remains unavailable; host 125 SSH timed out in this audit.",
}

MERGED = {
    "20260906-211254-mos2-tzdp-k-mesh-convergence-confirmation",
    "20260910-120831-20260910-hfalo-r1-dt-pair-analysis",
    "20260910-123705-berry-polarization-phase-1-baseline-and-handoff",
    "20260910-133118-berry-polarization-phase-2a-diagnostics-and-64-c",
    "20260910-141201-short-window-field-dependent-extrapolation",
    "20260910-215234-group-meeting-weekly-progress-selection",
}

CLEAR_MARKERS = {
    "01a08960-1074-7b53-8e1a-ac8b3d4a41d0",
    "01a089e0-758b-7141-a857-18384d912bd3",
}

ARTIFACTS = [
    ROOT / "results/hfalo_bec_pbesol_dir1_dt_convergence_20260910/analysis_metrics.json",
    ROOT / "results/hfalo_bec_pbesol_dir1_dt_convergence_20260910/force_metrics.json",
    ROOT / "results/hfalo_bec_pbesol_dir1_dt_convergence_20260910/zero_snapshot_metrics.json",
    ROOT / "submissions/mos2_chiyxx_multistep_20x20_20260909/retry_receipt.json",
    ROOT / "submissions/hfalo_diagnostic_20260910/receipt.json",
    Path(r"C:\Users\15425\.codex\worktrees\47a8\abacus代码检查\studies\berry-polarization-phase1\README.md"),
    ROOT / "worktrees/berry-phase-diagnostics-phase2/tools/berry_phase_diagnostics/compare_observables.py",
    ROOT / "results/short_window_field_coefficient_audit_20260910/CONCLUSIONS.md",
    ROOT / "results/first_fs_backtest_20260910/REPORT.md",
    ROOT / "results/sliding_one_fs_backtest_20260910/REPORT.md",
    ROOT / "results/group_meeting_20260911_ppt/RT-TDDFT_weekly_progress_20260912_v5.pptx",
    Path(r"E:\onedriveFile\OneDrive\Data\tzdp-j-dpdt-consistency-20260911-v1.zip"),
]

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
        return "conflict", "Explicit provenance or semantic conflict is preserved with scope."
    if any(word in text for word in (
        "supersed", "retract", "corrected", "correction", "replacement", "replaced",
        "failed before", "was canceled", "was cancelled", "excluded", "must not be reused",
    )):
        return "supersession", "Later evidence or a decision replaces an earlier state without deleting history."
    if item["line"] in prior_lines:
        return "duplicate", "Already frozen in the 2026-09-10 audit; not promoted twice."
    if retained:
        return "refinement", "Retained pending the named evidence blocker; no unsupported promotion."
    if item["kind"] in {"decision", "learning", "handoff"}:
        return "refinement", "Refines an interpretation, method boundary, or next action."
    return "new", "New evidence or reproducible identity since the previous audit."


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
        "ledger_head_before": subprocess.check_output(
            ["git", "-C", str(LEDGER), "rev-parse", "HEAD"], text=True
        ).strip(),
        "deltas": [],
        "markers": [],
        "artifact_hashes": [],
        "cleanup_policy": "Delete only merged inputs after commit, push, remote full-SHA verification, and unchanged-hash recheck.",
    }
    lines = [
        "# 2026-09-14 pending-item classification", "", f"Frozen at: `{now}`", "",
        "Categories: `new`, `refinement`, `duplicate`, `conflict`, and `supersession`.", "",
    ]
    counts = {key: 0 for key in ("new", "refinement", "duplicate", "conflict", "supersession")}

    for path in sorted(PENDING.glob("*.md")):
        raw = path.read_text(encoding="utf-8")
        ident = delta_id(raw)
        if ident not in MERGED and ident not in RETAINED:
            raise RuntimeError(f"unclassified delta: {ident}")
        disposition = "merged-after-push-verification" if ident in MERGED else "retain-pending"
        reason = RETAINED.get(ident, "All durable content is represented with evidence and scope boundaries.")
        entry_items = items(raw)
        manifest["deltas"].append({
            "id": ident, "path": str(path), "bytes": path.stat().st_size,
            "sha256": sha256(path), "item_count": len(entry_items),
            "disposition": disposition, "reason": reason, "original": raw,
        })
        lines.extend((f"## {ident}", "", f"Disposition: `{disposition}`. {reason}", ""))
        prior_lines = prior_by_id.get(ident, set())
        for index, item in enumerate(entry_items, 1):
            category, why = classify(item, prior_lines, ident in RETAINED)
            counts[category] += 1
            lines.append(f"{index}. **{category}** / `{item['kind']}` - {why}\n   {item['text']}")
        lines.append("")
        if ident in MERGED:
            archived = re.sub(r"(?m)^status:\s*pending\s*$", "status: merged", raw, count=1)
            (INBOX / path.name).write_text(archived, encoding="utf-8", newline="\n")

    for path in sorted(AUDIT_QUEUE.glob("abacus-periodic-current-debug--*.json")):
        raw = path.read_bytes()
        data = json.loads(raw)
        marker_id = path.stem.split("--", 1)[1]
        transcript = data.get("transcript_path")
        transcript_path = Path(transcript) if transcript else None
        exists = bool(transcript_path and transcript_path.exists())
        manifest["markers"].append({
            "id": marker_id, "path": str(path), "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(), "status": data.get("status"),
            "transcript_path": transcript, "transcript_exists": exists,
            "transcript_sha256": sha256(transcript_path) if exists else None,
            "disposition": "clear-after-push-verification" if marker_id in CLEAR_MARKERS else "retain-pending-review",
        })

    for path in ARTIFACTS:
        manifest["artifact_hashes"].append({
            "path": str(path), "exists": path.is_file(),
            "sha256": sha256(path) if path.is_file() else None,
        })

    manifest["classification_counts"] = counts
    (AUDITS / "2026-09-14-input-manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    lines[5:5] = [
        f"Counts: new `{counts['new']}`, refinement `{counts['refinement']}`, duplicate `{counts['duplicate']}`, conflict `{counts['conflict']}`, supersession `{counts['supersession']}`.", "",
    ]
    (AUDITS / "2026-09-14-item-classification.md").write_text(
        "\n".join(lines).rstrip() + "\n", encoding="utf-8", newline="\n"
    )


def cleanup() -> None:
    manifest = json.loads((AUDITS / "2026-09-14-input-manifest.json").read_text(encoding="utf-8"))
    for section in ("deltas", "markers"):
        wanted = "merged-after-push-verification" if section == "deltas" else "clear-after-push-verification"
        for entry in manifest[section]:
            if entry["disposition"] != wanted:
                continue
            path = Path(entry["path"])
            if not path.exists() or sha256(path) != entry["sha256"]:
                raise RuntimeError(f"input changed or disappeared: {path}")
            path.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("prepare", "cleanup"))
    args = parser.parse_args()
    prepare() if args.mode == "prepare" else cleanup()
