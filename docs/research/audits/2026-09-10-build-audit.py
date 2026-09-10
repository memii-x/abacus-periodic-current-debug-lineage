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
PRIOR_MANIFEST = AUDITS / "2026-09-07-input-manifest.json"

RETAINED = {
    "20260901-132025-td-hse-moving-ion-frame-audit":
        "Run 49283 terminal HSE/EXX/Nexc evidence is still unavailable; host 125 SSH timed out in this audit.",
    "20260906-211254-mos2-tzdp-k-mesh-convergence-confirmation":
        "External TZDP INPUT/KPT/current/polarization/field artifacts and hashes remain unavailable locally.",
}

MERGED = {
    "20260905-003555-ws2-sg15-orbital-cell-relax-review",
    "20260907-144904-submit-mos2-hse-k-point-sweep",
    "20260907-200153-ws2-job49451-provisional-period-average",
    "20260908-182609-mos2",
    "20260909-124854-mos2-coordinate-precision-four-way-10fs-test",
    "20260909-125216-mos2-hse-k-point-12x12-versus-16x16-results",
    "20260909-162736-mpi-reference-route-a-diagnosis",
    "20260909-191357-mos2-multistep-chi-yxx-force-cadence-inputs",
    "20260909-193713-prepared-hfalo-born-response-and-timing-instrume",
    "20260910-004452-20260910-hfalo-layout-selection-and-resubmission",
}

CLEAR_MARKERS = {
    "019fe233-ef48-7112-8825-a31527d5ce8f",
    "01a05dd1-bb50-7840-884d-79c8bf737f88",
}

ARTIFACTS = [
    ROOT / "results/ws2_sg15_4x4_w2p76_E0p027449_pos_dt005_25fs_r1/current_snapshot_20260909/tables/summary.json",
    ROOT / "results/ws2_sg15_4x4_w2p76_E0p027449_pos_dt005_25fs_r1/current_snapshot_20260909/tables/cycle_averages_y.tsv",
    Path(r"E:\cc projects\abacus-preprocess-project\results\MoS2_HSE_PBE_dielectric_fit_20260909\dielectric_plateau_difference.csv"),
    ROOT / "results/mos2_symmetry_coordinate_fourway_10fs_20260909/fourway_current_summary.json",
    ROOT / "results/mos2_nonorthogonal_static_symmetry_mpi_layers_full_rankbaseline_comparison_20260909.json",
    ROOT / "submissions/mos2_chiyxx_multistep_20x20_20260909/manifest.json",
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
        return "conflict", "Explicit semantic/provenance conflict is preserved with scope."
    if any(word in text for word in (
        "supersed", "corrected", "replacement", "replaced", "withdraw", "mistakenly",
        "failed before", "cancelled before", "earlier notes", "was removed", "excluded because",
    )):
        return "supersession", "Later evidence or a user decision replaces an earlier state without deleting history."
    if item["line"] in prior_lines:
        return "duplicate", "Already frozen in the 2026-09-07 audit; not promoted twice."
    if retained:
        return "refinement", "Useful refinement retained pending the named evidence blocker."
    if item["kind"] in {"learning", "decision"}:
        return "refinement", "Refines an accepted interpretation, plan, or operating boundary."
    return "new", "New evidence, reproducible identity, or open handoff since the previous audit."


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
        "# 2026-09-10 pending-item classification", "", f"Frozen at: `{now}`", "",
        "Categories: `new`, `refinement`, `duplicate`, `conflict`, and `supersession`.", "",
    ]
    counts = {key: 0 for key in ("new", "refinement", "duplicate", "conflict", "supersession")}

    for path in sorted(PENDING.glob("*.md")):
        raw = path.read_text(encoding="utf-8")
        ident = delta_id(raw)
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
        transcript_sha = sha256(transcript_path) if exists else None
        manifest["markers"].append({
            "id": marker_id, "path": str(path), "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(), "status": data.get("status"),
            "transcript_path": transcript, "transcript_exists": exists,
            "transcript_sha256": transcript_sha,
            "disposition": "clear-after-push-verification" if marker_id in CLEAR_MARKERS else "retain-pending-review",
        })

    for path in ARTIFACTS:
        manifest["artifact_hashes"].append({
            "path": str(path), "exists": path.is_file(),
            "sha256": sha256(path) if path.is_file() else None,
        })

    manifest["classification_counts"] = counts
    (AUDITS / "2026-09-10-input-manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    lines[5:5] = [
        f"Counts: new `{counts['new']}`, refinement `{counts['refinement']}`, duplicate `{counts['duplicate']}`, conflict `{counts['conflict']}`, supersession `{counts['supersession']}`.", "",
    ]
    (AUDITS / "2026-09-10-item-classification.md").write_text(
        "\n".join(lines).rstrip() + "\n", encoding="utf-8", newline="\n"
    )


def cleanup() -> None:
    manifest = json.loads((AUDITS / "2026-09-10-input-manifest.json").read_text(encoding="utf-8"))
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
