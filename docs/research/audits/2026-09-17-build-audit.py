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
PRIOR_MANIFEST = AUDITS / "2026-09-14-input-manifest.json"

MERGED = {
    "20260901-132025-td-hse-moving-ion-frame-audit",
    "20260914-190024-shg-midpoint-phase-theory-note",
    "20260914-224329-erf-quasistatic-single-run-compensation",
    "20260915-123537-dt002-test-matrix-and-physical-difference-check",
    "20260915-140411-berry-phase2a-wsl-review",
    "20260915-143511-berry-local-optimization-luna-max-handoff",
    "20260915-181255-mos2-chi2-retry-results",
    "20260915-223104-mos2-pbe-hse-kmesh-response-figures",
    "20260915-223442-systematic-rt-test-plan-boundaries",
    "20260915-235120-mos2-hse-tzdp-preparation-and-multistep-comparis",
    "20260916-161401-systematic-rt-td-input-package-handoff",
    "20260916-173646-tighten-workspace-file-placement-rules",
    "20260917-012209-systematic-rt-p1-submission-and-mpi-layout",
}

CLEAR_MARKERS = {
    "01a004fc-81fc-7e43-83e5-e6e208d0326c",
    "01a057c8-c22c-7e50-8ab0-7cd7e11799a9",
    "01a0a52d-de9f-7e01-8c25-25788e691a90",
}

ARTIFACTS = [
    ROOT / "studies/shg-midpoint-phase-theory/README.md",
    ROOT / "studies/shg-midpoint-phase-theory/FORMULAS.md",
    ROOT / "studies/field-design/ERF_STEP_BUILDER_HANDOFF.md",
    ROOT / "analysis/quasistatic-defect-theory/SELFCONSISTENT_VALIDATION.md",
    ROOT / "analysis/quasistatic-defect-theory/DIRECTIONAL_HISTORY_VALIDATION.md",
    ROOT / "analysis/quasistatic-defect-theory/verify_history_curvature.py",
    ROOT / "submissions/mos2_chiyxx_multistep_20x20_20260909/retry_receipt.json",
    ROOT / "analysis/mos2_k_convergence/mos2_kmesh_xy_summary.csv",
    ROOT / "studies/systematic-rt-validation/implementation-spec-20260915.md",
    ROOT / "submissions/systematic-rt-td-inputs-20260916/manifest.json",
    ROOT / "submissions/systematic-rt-td-inputs-20260916/SUBMISSION_RECEIPT.md",
    ROOT / "studies/workspace-layout/completion-audit.md",
    ROOT / "studies/workspace-layout/worktree-audit.md",
    ROOT / "tools/check_workspace_layout.py",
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


def classify(item: dict[str, str], prior_lines: set[str]) -> tuple[str, str]:
    text = item["text"].lower()
    if item["line"] in prior_lines:
        return "duplicate", "Already frozen in the 2026-09-14 audit; represented once in canonical state."
    if item["kind"] == "conflict":
        return "conflict", "Explicit semantic or provenance conflict is retained with its scope."
    if any(word in text for word in (
        "supersed", "retract", "corrected", "correction", "replacement", "replaced",
        "cancelled", "canceled", "excluded", "do not use", "must not", "not a standalone",
    )):
        return "supersession", "Later evidence or a decision replaces an earlier state without deleting history."
    if item["kind"] in {"decision", "learning", "handoff"}:
        return "refinement", "Refines a method boundary, interpretation, governance rule, or next action."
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

    paths = sorted(PENDING.glob("*.md"))
    actual = {delta_id(path.read_text(encoding="utf-8")) for path in paths}
    if actual != MERGED:
        raise RuntimeError(f"delta set changed: missing={sorted(MERGED-actual)} extra={sorted(actual-MERGED)}")

    manifest: dict[str, object] = {
        "collected_at": now,
        "ledger_head_before": subprocess.check_output(
            ["git", "-C", str(LEDGER), "rev-parse", "HEAD"], text=True
        ).strip(),
        "deltas": [],
        "markers": [],
        "artifact_hashes": [],
        "read_only_scheduler_snapshot": {
            "queried_at": "2026-09-17T12:52:00+08:00",
            "49283": "COMPLETED 0:0; 615-step ABACUS finish verified",
            "51621": "CANCELLED by user; first ionic step incomplete",
            "51795": "CANCELLED by user after 02:10:48; electronic step 31",
            "51933-51941": "COMPLETED 0:0; ABACUS finish and expected output counts verified",
            "51942-51943": "RUNNING",
            "51944-51951": "PENDING",
        },
        "cleanup_policy": "Delete only merged inputs and covered markers after commit, push, remote full-SHA verification, and unchanged-hash recheck.",
    }
    lines = [
        "# 2026-09-17 pending-item classification", "", f"Frozen at: `{now}`", "",
        "Categories: `new`, `refinement`, `duplicate`, `conflict`, and `supersession`.", "",
    ]
    counts = {key: 0 for key in ("new", "refinement", "duplicate", "conflict", "supersession")}

    for path in paths:
        raw = path.read_text(encoding="utf-8")
        ident = delta_id(raw)
        entry_items = items(raw)
        manifest["deltas"].append({
            "id": ident, "path": str(path), "bytes": path.stat().st_size,
            "sha256": sha256(path), "item_count": len(entry_items),
            "disposition": "merged-after-push-verification",
            "reason": "Durable content is represented with evidence and explicit open boundaries.",
            "original": raw,
        })
        lines.extend((f"## {ident}", "", "Disposition: `merged-after-push-verification`.", ""))
        prior_lines = prior_by_id.get(ident, set())
        for index, item in enumerate(entry_items, 1):
            category, why = classify(item, prior_lines)
            counts[category] += 1
            lines.append(f"{index}. **{category}** / `{item['kind']}` - {why}\n   {item['text']}")
        lines.append("")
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
    (AUDITS / "2026-09-17-input-manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    lines[5:5] = [
        f"Counts: new `{counts['new']}`, refinement `{counts['refinement']}`, duplicate `{counts['duplicate']}`, conflict `{counts['conflict']}`, supersession `{counts['supersession']}`.", "",
    ]
    (AUDITS / "2026-09-17-item-classification.md").write_text(
        "\n".join(lines).rstrip() + "\n", encoding="utf-8", newline="\n"
    )


def cleanup() -> None:
    manifest = json.loads((AUDITS / "2026-09-17-input-manifest.json").read_text(encoding="utf-8"))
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
