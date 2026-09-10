"""Read-only structural and coverage checks for the 2026-09-10 audit."""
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
    manifest = json.loads((AUDIT / "2026-09-10-input-manifest.json").read_text(encoding="utf-8"))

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

    classification_text = (AUDIT / "2026-09-10-item-classification.md").read_text(encoding="utf-8")
    classification = Counter(re.findall(
        r"(?m)^\d+\. \*\*(new|refinement|duplicate|conflict|supersession)\*\*", classification_text
    ))
    assert sum(classification.values()) == 273, classification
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

    artifacts = {}
    for entry in manifest["artifact_hashes"]:
        assert entry["exists"], entry
        current = digest(Path(entry["path"]))
        assert current == entry["sha256"], entry
        artifacts[entry["path"]] = current

    markdown_files = [LEDGER / "docs/research" / name for name in (
        "CURRENT.md", "CLAIMS.md", "IDEAS.md", "AUDIT_GAPS.md", "KNOWLEDGE.md",
        "VERSION_LINEAGE.md", "TEST_FAMILIES.md",
    )]
    markdown_files += list(AUDIT.glob("2026-09-10-*.md"))
    markdown_files += [LEDGER / "docs/learning/symmetry-mpi-observable-and-layout-boundaries.md"]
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
