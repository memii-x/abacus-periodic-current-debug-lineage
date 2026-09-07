"""Read-only structural and coverage checks for the 2026-09-07 audit."""
from __future__ import annotations

import csv
import hashlib
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
from urllib.parse import unquote


AUDIT = Path(__file__).resolve().parent
LEDGER = AUDIT.parents[2]
ROOT = LEDGER.parent.parent


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check() -> dict[str, object]:
    manifest = json.loads((AUDIT / "2026-09-07-input-manifest.json").read_text(encoding="utf-8"))

    with (LEDGER / "docs/research/RUNS.tsv").open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert all(len(row) == 14 for row in rows), "RUNS.tsv must have exactly 14 fields per row"
    assert len({row[0] for row in rows[1:]}) == len(rows) - 1, "duplicate run_key"

    inbox_ids: list[str] = []
    for path in (LEDGER / "docs/research/inbox").glob("*.md"):
        text = path.read_text(encoding="utf-8-sig")
        match = re.search(r"(?m)^id:\s*(\S+)\s*$", text)
        if match:
            inbox_ids.append(match.group(1))
    assert len(inbox_ids) == len(set(inbox_ids)), "duplicate inbox id"

    for name, pattern in (
        ("CLAIMS.md", r"C-\d+"),
        ("IDEAS.md", r"I-\d+"),
        ("TEST_FAMILIES.md", r"TF-[A-Z0-9-]+"),
    ):
        text = (LEDGER / "docs/research" / name).read_text(encoding="utf-8")
        identifiers = re.findall(r"^\| (" + pattern + r") \|", text, re.M)
        assert len(identifiers) == len(set(identifiers)), f"duplicate id in {name}"

    classification_text = (AUDIT / "2026-09-07-item-classification.md").read_text(encoding="utf-8")
    classification = Counter(re.findall(
        r"(?m)^\d+\. \*\*(new|refinement|duplicate|conflict|supersession)\*\*", classification_text
    ))
    assert sum(classification.values()) == 293, classification
    assert dict(classification) == manifest["classification_counts"], "classification count drift"

    retained_drift: list[dict[str, str]] = []
    for entry in manifest["deltas"]:
        path = Path(entry["path"])
        current = digest(path)
        if current != entry["sha256"]:
            assert entry["disposition"] == "retain-pending", f"clearable delta drift: {path}"
            retained_drift.append({"path": str(path), "snapshot": entry["sha256"], "current": current})
        if entry["disposition"].startswith("merged"):
            archived = LEDGER / "docs/research/inbox" / path.name
            expected = entry["original"].replace("status: pending", "status: merged", 1)
            assert archived.read_text(encoding="utf-8") == expected, f"archive body mismatch: {path.name}"

    for entry in manifest["markers"]:
        path = Path(entry["path"])
        current = digest(path)
        if current != entry["sha256"]:
            assert entry["disposition"] == "retain-pending-review", f"clearable marker drift: {path}"
            retained_drift.append({"path": str(path), "snapshot": entry["sha256"], "current": current})

    artifact_paths = [
        "results/mos2_t1_t2_local_20260905/final_analysis/summary.json",
        "results/mos2_t1_t2_local_20260905/field_spectra_three_cases/summary.json",
        "results/hfo2_static_subgroup_force_20260906/comparison.json",
        "results/hfo2_static_subgroup_perf_20260905/full_vs_reduced_canonical/comparison.json",
        "results/ws2_sg15_orbital_rerun_20260905/cell-relax/STRU_FINAL.cif",
        "results/ws2_sg15_primitive_pyatb_20260905/pyatb/coarse/shift_current.dat",
        "results/ws2_sg15_primitive_pyatb_20260905/pyatb/fine/shift_current.dat",
        "results/group_meeting_20260904/amplitude_metrics.json",
        "results/test-matrix/测试矩阵_完善版.xlsx",
        "studies/rt-tddft-dialogue-knowledge/sources/ABC-share/edmk-6a9d1233/chat-6a9d1233/chat-6a9d1233.md",
    ]
    artifacts = {path: digest(ROOT / path) for path in artifact_paths}
    assert artifacts[artifact_paths[5]] == "d2e7c8740d5330885d766e06730bc03162554004eb7768f4c693dbd21a3acb36"
    assert artifacts[artifact_paths[6]] == "bf34f114f129285207f1b24399998d2abfd147da8cbc40fdb7c17af5abf04330"
    assert artifacts[artifact_paths[9]] == "2f93f9722f9a645c0e0b0f1b0e770f59bdbf02f9c49fad872b6fc03fbbf6314a"

    markdown_files = [LEDGER / "docs/research" / name for name in (
        "CURRENT.md", "CLAIMS.md", "IDEAS.md", "AUDIT_GAPS.md", "KNOWLEDGE.md",
        "VERSION_LINEAGE.md", "TEST_FAMILIES.md",
    )]
    markdown_files += list(AUDIT.glob("2026-09-07-*.md"))
    markdown_files += [LEDGER / "docs/learning/per-observable-field-tail-and-symmetry-boundaries.md"]
    links = 0
    tables = 0
    for path in markdown_files:
        text = path.read_text(encoding="utf-8")
        assert "\ufffd" not in text, path
        assert text.count("$$") % 2 == 0, f"unbalanced math fence: {path}"
        assert len(re.findall(r"(?m)^```", text)) % 2 == 0, f"unbalanced code fence: {path}"
        table_width = None
        for number, line in enumerate(text.splitlines(), 1):
            if line.startswith("|"):
                width = len(re.split(r"(?<!\\)\|", line))
                if table_width is None:
                    table_width = width
                    tables += 1
                assert width == table_width, (str(path), number, width, table_width)
            else:
                table_width = None
        for match in re.finditer(r"\[[^\]\n]+\]\(([^)\n]+)\)", text):
            url = unquote(match.group(1).strip("<>"))
            if url.startswith(("http:", "https:", "#", "mailto:")):
                continue
            target = url.split("#", 1)[0]
            assert (path.parent / target).exists(), (path, target)
            links += 1

    subprocess.run(["git", "-C", str(LEDGER), "diff", "--check"], check=True)
    subprocess.run(["git", "-C", str(LEDGER), "diff", "--cached", "--check"], check=True)
    return {
        "status": "PASS_WITH_RETAINED_DRIFT" if retained_drift else "PASS",
        "runs": len(rows) - 1,
        "run_fields": 14,
        "inbox_ids": len(inbox_ids),
        "delta_items": dict(classification),
        "deltas_merged": sum(x["disposition"].startswith("merged") for x in manifest["deltas"]),
        "deltas_retained": sum(x["disposition"] == "retain-pending" for x in manifest["deltas"]),
        "markers_clearable": sum(x["disposition"].startswith("clear") for x in manifest["markers"]),
        "markers_retained": sum(x["disposition"] == "retain-pending-review" for x in manifest["markers"]),
        "artifacts_checked": len(artifacts),
        "markdown_links": links,
        "markdown_tables": tables,
        "retained_input_drift": retained_drift,
        "scope": "Pre-cleanup, read-only validation; no scientific jobs or source edits.",
    }


if __name__ == "__main__":
    print(json.dumps(check(), ensure_ascii=False, indent=2))
