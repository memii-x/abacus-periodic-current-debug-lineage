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
STAMP = "2026-09-21"
MANIFEST_PATH = AUDITS / f"{STAMP}-input-manifest.json"
CLASSIFICATION_PATH = AUDITS / f"{STAMP}-item-classification.md"
REPORT_PATH = AUDITS / f"{STAMP}-unified-project-memory-audit.md"
RECEIPT_PATH = AUDITS / f"{STAMP}-cleanup-receipt.json"
VALIDATION_PATH = AUDITS / f"{STAMP}-validation.json"

SAFE_DELTA_FILES = {
    "20260917-152844-weak-field-representative-jpf-plots.md",
    "20260917-152943-mos2-version-and-md-loop-local-controls.md",
    "20260917-211040-mos2-pseudopotential-mopbe12-local-run.md",
    "20260917-215423-mos2-tenfold-field-local-control.md",
    "20260917-235024-mos2-dt004-local-control.md",
    "20260918-160814-combined-recent-rt-test-overlays.md",
    "20260918-224847-quasistatic-compensation-implementation.md",
    "20260918-232612-history-implementation-validation.md",
    "20260919-130418-theory-startup-review-correction.md",
    "20260919-130420-explicit-rt-defect-adapter-contract.md",
    "20260919-131314-quasistatic-defect-history-and-adapter-tests.md",
    "20260919-143942-add-lapack-backed-rt-defect-stage-provider-contr.md",
    "20260920-220453-systematic-rt-p1-new-cases-figures.md",
    "20260920-222154-linbo3-zero-hfo2-dojo-and-gap-k13-submissions.md",
}

CLEAR_MARKERS = {
    "01a057c8-c22c-7e50-8ab0-7cd7e11799a9",
}

ITEM_RE = re.compile(r"^- \[(evidence|decision|repro|handoff|learning|conflict)\] (.*)$")
ID_RE = re.compile(r"(?m)^id:\s*(\S+)\s*$")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def safe_hash(path: Path) -> tuple[str | None, str | None]:
    try:
        return sha256(path), None
    except Exception as exc:  # locked transcripts are fail-closed evidence
        return None, f"{type(exc).__name__}: {exc}"


def delta_id(text: str) -> str:
    match = ID_RE.search(text)
    if not match:
        raise ValueError("delta has no id")
    return match.group(1)


def items(text: str) -> list[dict[str, str]]:
    result: list[dict[str, str]] = []
    for line_number, line in enumerate(text.splitlines(), 1):
        match = ITEM_RE.match(line)
        if match:
            result.append({"kind": match.group(1), "text": match.group(2), "line": line, "line_number": str(line_number)})
    return result


def classify(item: dict[str, str], prior_lines: set[str]) -> tuple[str, str]:
    lowered = item["text"].lower()
    if item["line"] in prior_lines:
        return "duplicate", "The same evidence sentence is already represented in an earlier canonical audit."
    if item["kind"] == "conflict":
        return "conflict", "The delta explicitly records a semantic, provenance, or validation conflict."
    if any(word in lowered for word in (
        "supersed", "retract", "corrected", "correction", "replacement", "replaced",
        "cancelled", "canceled", "excluded", "do not use", "must not", "not a standalone",
        "not pure", "not production", "failed", "incomplete", "missing", "open",
    )):
        return "supersession", "Later evidence or an explicit boundary narrows or replaces an earlier operational state."
    if item["kind"] in {"decision", "learning", "handoff"}:
        return "refinement", "Refines method scope, interpretation, governance, or the next controlled action."
    return "new", "New evidence or a reproducible identity record since the previous audit."


def marker_category(marker_id: str, transcript_exists: bool, transcript_error: str | None) -> tuple[str, str]:
    if transcript_error or not transcript_exists:
        return "conflict", "Transcript identity is unavailable or locked; fail-closed retention is required."
    if marker_id in CLEAR_MARKERS:
        return "refinement", "Covered by the current delta/canonical update after a readable transcript check."
    return "duplicate", "Historical marker remains pending because this run did not establish a safe cleanup boundary."


def prior_item_lines() -> set[str]:
    lines: set[str] = set()
    for path in AUDITS.glob("*-input-manifest.json"):
        if path.name == MANIFEST_PATH.name:
            continue
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            continue
        for entry in data.get("deltas", []):
            original = entry.get("original")
            if isinstance(original, str):
                lines.update(item["line"] for item in items(original))
    return lines


def marker_record(path: Path) -> dict[str, object]:
    raw = path.read_bytes()
    data = json.loads(raw.decode("utf-8"))
    marker_id = path.stem.split("--", 1)[1]
    transcript = data.get("transcript_path")
    transcript_path: Path | None = None
    if transcript:
        transcript_path = Path(str(transcript))
        if not transcript_path.exists() and str(transcript).startswith("\\\\?\\"):
            transcript_path = Path(str(transcript)[4:])
    transcript_exists = bool(transcript_path and transcript_path.exists())
    transcript_hash, transcript_error = (safe_hash(transcript_path) if transcript_exists and transcript_path else (None, None))
    category, reason = marker_category(marker_id, transcript_exists, transcript_error)
    disposition = "clear-after-push-verification" if marker_id in CLEAR_MARKERS and transcript_hash else "retain-pending-review"
    if marker_id in CLEAR_MARKERS and not transcript_hash:
        reason = "Planned coverage exists, but transcript hash is unavailable; cleanup remains fail-closed."
    return {
        "id": marker_id,
        "path": str(path),
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "status": data.get("status"),
        "ended_at": data.get("ended_at"),
        "transcript_path": transcript,
        "transcript_exists": transcript_exists,
        "transcript_sha256": transcript_hash,
        "transcript_hash_error": transcript_error,
        "category": category,
        "reason": reason,
        "disposition": disposition,
    }


def scheduler_snapshot() -> dict[str, object]:
    return {
        "queried_at": "2026-09-21T12:00:00+08:00",
        "commands": [
            "ssh 125 sacct -X -n -P -o JobID,State,ExitCode,Elapsed,End,NodeList -j 51933,...,51951,51995,51996,51997,53531,53532,53533",
            "ssh 125 squeue -h -j 51933,...,51951,51995,51996,51997,53531,53532,53533",
        ],
        "states": {
            "51933-51951": "COMPLETED 0:0",
            "51995-51997": "COMPLETED 0:0",
            "53531": "COMPLETED 0:0; LiNbO3 zero-field output present",
            "53532": "COMPLETED 0:0; HfO2 Dojo output present",
            "53533": "FAILED 1:0; startup boundary, no current_tot.txt or MD_dump",
            "squeue_for_all_ids": "empty",
        },
        "remote_case_root": "/public/home/hlx/zya/work/Systematic_RT_systematic-test/td-rt-20260917-gapmin02-mpi4",
        "remote_input_hashes": {
            "53531": {"INPUT": "1f39f066945a902b1683bb44f7f8b6a0d412de99f5d7639aa6083586524d5595", "KPT": "6d52d505...f1600", "STRU": "fd4ef17...c0b2b"},
            "53532": {"INPUT": "f869cd9567a8720c9597fc7d34f7d636f172b823471bfdd20f9cae55042f54cf", "KPT": "ffbba7be...fdea0", "STRU": "72a509c...e6df"},
            "53533": {"INPUT": "ced34c60904dfed5f9d0d3198f1aeef5bf69f6c6865f587c7cc7f159fe381dd5", "KPT": "051a1c...c94b7b", "STRU": "c581949...822d"},
        },
    }


def artifact_records() -> list[dict[str, object]]:
    relative_paths = [
        "analysis/mos2_hse_tzdp_rt_20260918/REPORT.md",
        "analysis/mos2_hse_tzdp_rt_20260918/metrics.json",
        "analysis/mos2_hse_tzdp_rt_20260918/nexc/td_excitation_provenance.json",
        "analysis/mos2-pseudopotential-comparison-20260917/REPORT.md",
        "analysis/mos2-timestep-control-20260917/REPORT.md",
        "analysis/mos2-s-pseudopotential-comparison-20260918/REPORT.md",
        "analysis/combined-rt-tests-20260917_18/MoS2_only/oscillation_quantification/REPORT.md",
        "analysis/systematic-rt-p1-20260917/completed_cases_summary.json",
        "data/systematic-rt-20260921/LiNbO3_zero",
        "data/systematic-rt-20260921/HfO2_E1e5_x_dojo",
        "worktrees/quasistatic-defect-compensation-20260918/analysis/rt-defect-compensation-20260919/README.md",
    ]
    result: list[dict[str, object]] = []
    for relative in relative_paths:
        path = ROOT / relative
        if path.is_file():
            digest, error = safe_hash(path)
            result.append({"path": str(path), "exists": True, "sha256": digest, "error": error})
        else:
            result.append({"path": str(path), "exists": path.exists(), "sha256": None, "error": "directory-or-missing"})
    return result


def prepare() -> None:
    now = datetime.now().astimezone().isoformat(timespec="seconds")
    delta_paths = sorted(PENDING.glob("*.md"))
    identity_paths = sorted(PENDING.glob("*.json"))
    marker_paths = sorted(AUDIT_QUEUE.glob("abacus-periodic-current-debug--*.json"))
    all_pending_names = {path.name for path in delta_paths + identity_paths}
    if len(delta_paths) != 17 or len(identity_paths) != 3:
        raise RuntimeError(f"unexpected pending input count: markdown={len(delta_paths)} json={len(identity_paths)}")
    if not SAFE_DELTA_FILES.issubset({path.name for path in delta_paths}):
        raise RuntimeError("safe delta set is not a subset of the frozen pending Markdown set")

    prior_lines = prior_item_lines()
    counts = {name: 0 for name in ("new", "refinement", "duplicate", "conflict", "supersession")}
    delta_records: list[dict[str, object]] = []
    classification_lines = [
        f"# {STAMP} pending-item classification",
        "",
        f"Frozen at: `{now}`",
        "",
        "Categories: `new`, `refinement`, `duplicate`, `conflict`, and `supersession`.",
        "",
    ]

    for path in delta_paths:
        raw = path.read_text(encoding="utf-8")
        ident = delta_id(raw)
        entry_items = items(raw)
        safe = path.name in SAFE_DELTA_FILES
        disposition = "merged-after-push-verification" if safe else "retain-pending-review"
        reason = (
            "Canonical ledgers and the archived original represent the durable evidence; external deletion is gated on push and hash recheck."
            if safe
            else "Evidence contains missing temporary outputs, dirty identity snapshots, or an unclosed reproducibility boundary; keep the original pending."
        )
        delta_records.append({
            "id": ident,
            "file": path.name,
            "path": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "item_count": len(entry_items),
            "disposition": disposition,
            "reason": reason,
            "original": raw,
        })
        classification_lines.extend([f"## {ident}", "", f"Source: `{path.name}`", f"Disposition: `{disposition}`", ""])
        for number, item in enumerate(entry_items, 1):
            category, why = classify(item, prior_lines)
            counts[category] += 1
            classification_lines.append(f"{number}. **{category}** / `{item['kind']}` / line {item['line_number']} - {why}\n   {item['text']}")
        classification_lines.append("")
        if safe:
            archived = re.sub(r"(?m)^status:\s*pending\s*$", "status: merged", raw, count=1)
            inbox_path = INBOX / path.name
            if inbox_path.exists() and inbox_path.read_text(encoding="utf-8") != archived:
                raise RuntimeError(f"archive already exists with different content: {inbox_path}")
            inbox_path.write_text(archived, encoding="utf-8", newline="\n")

    for path in identity_paths:
        raw = path.read_bytes()
        data = json.loads(raw.decode("utf-8"))
        ident = path.stem
        text = f"identity JSON: branch={data.get('git_branch')} head={data.get('git_head')} status entries={len(data.get('git_status', []))}"
        category, why = "conflict", "Source identity is a dirty snapshot and is not independently reproducible from the current ledger boundary."
        counts[category] += 1
        delta_records.append({
            "id": ident,
            "file": path.name,
            "path": str(path),
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "item_count": 1,
            "kind": "identity",
            "disposition": "retain-pending-review",
            "reason": why,
            "original": raw.decode("utf-8"),
        })
        classification_lines.extend([f"## {ident}", "", f"Source: `{path.name}`", "Disposition: `retain-pending-review`", "", f"1. **{category}** / `identity` - {why}\n   {text}", ""])

    marker_records = [marker_record(path) for path in marker_paths]
    classification_lines.extend(["## SessionEnd audit markers", "", "| marker | category | transcript | transcript SHA/error | disposition |", "|---|---|---|---|---|"])
    for marker in marker_records:
        transcript_state = "yes" if marker["transcript_exists"] else "no"
        hash_state = marker["transcript_sha256"] or marker["transcript_hash_error"] or "unavailable"
        classification_lines.append(f"| `{marker['id']}` | **{marker['category']}** | {transcript_state} | `{hash_state}` | `{marker['disposition']}` |")
    classification_lines.extend(["", f"Item counts: new `{counts['new']}`, refinement `{counts['refinement']}`, duplicate `{counts['duplicate']}`, conflict `{counts['conflict']}`, supersession `{counts['supersession']}`.", ""])

    manifest = {
        "audit_id": STAMP,
        "collected_at": now,
        "root": str(ROOT),
        "ledger": str(LEDGER),
        "ledger_branch_before": subprocess.check_output(["git", "-C", str(LEDGER), "branch", "--show-current"], text=True).strip(),
        "ledger_head_before": subprocess.check_output(["git", "-C", str(LEDGER), "rev-parse", "HEAD"], text=True).strip(),
        "pending_file_count": len(delta_paths) + len(identity_paths),
        "markdown_delta_count": len(delta_paths),
        "identity_json_count": len(identity_paths),
        "marker_count": len(marker_records),
        "pending_names": sorted(all_pending_names),
        "deltas": delta_records,
        "markers": marker_records,
        "scheduler_snapshot": scheduler_snapshot(),
        "artifact_records": artifact_records(),
        "cleanup_policy": "Delete only safe merged Markdown deltas and explicitly covered markers after commit, push, remote full-SHA verification, and unchanged input/transcript hash recheck. Never delete retained Berry inputs, identity JSON, missing-transcript markers, or the active session marker.",
        "classification_counts": counts,
        "active_session_excluded": str(Path(r"E:\CodexData\project-memory-state\sessions\abacus-periodic-current-debug--01a0c225-264c-7951-8844-f014a2dfa690.json")),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    CLASSIFICATION_PATH.write_text("\n".join(classification_lines).rstrip() + "\n", encoding="utf-8", newline="\n")

    safe_count = sum(1 for entry in delta_records if entry.get("disposition") == "merged-after-push-verification")
    retained_count = len(delta_records) - safe_count
    clear_count = sum(1 for entry in marker_records if entry["disposition"] == "clear-after-push-verification")
    retained_markers = len(marker_records) - clear_count
    report = f"""# {STAMP} ABACUS 项目记忆统一审计

审计时间：`{now}`
固定账本：`work/research-ledger`
账本分支：`{manifest['ledger_branch_before']}`
审计前账本 HEAD：`{manifest['ledger_head_before']}`

## 结果摘要

本轮冻结了 20 个 pending 输入（17 个 Markdown delta、3 个 Berry source-identity JSON）和 35 个 `pending-review` SessionEnd marker。14 个 Markdown delta 的持久内容已写入 canonical ledger 并准备在推送核验后清理；3 个 Berry 精度相关 Markdown、3 个 identity JSON 以及未覆盖 marker 保留队列。没有提交、重提、取消或重跑科学作业。

条目分类计数：`new={counts['new']}`、`refinement={counts['refinement']}`、`duplicate={counts['duplicate']}`、`conflict={counts['conflict']}`、`supersession={counts['supersession']}`。delta disposition 为 merged-after-push-verification `{safe_count}`、retain-pending-review `{retained_count}`；marker disposition 为 clear-after-push-verification `{clear_count}`、retain-pending-review `{retained_markers}`。

## 输入与分类证据

- [输入清单与SHA-256](2026-09-21-input-manifest.json)
- [逐条分类](2026-09-21-item-classification.md)
- [固定账本当前状态](../CURRENT.md)
- [运行身份表](../RUNS.tsv)

分类只表示相对于现有账本的关系，不把 `COMPLETED 0:0`提升为科学有效。可合并项已在 `docs/research/inbox/` 保留原文副本并将 frontmatter 标记为 `merged`；Berry项的临时binary/log、dirty snapshot或身份不可独立复现，因此不以推测替代证据。

## 只读 scheduler 终态

| 作业 | 终态 | 可用证据 | 审计处理 |
|---|---|---|---|
| 51933--51951、51995--51997 | `COMPLETED 0:0` | `sacct/squeue`；本地图集17例，但51943--51947无本地raw | 只写生命周期；分离17例产物和5例scheduler-only |
| 53531 | `COMPLETED 0:0` | LiNbO3 zero远端输出、INPUT/KPT/STRU hash | 只记运行身份，科学open |
| 53532 | `COMPLETED 0:0` | HfO2 Dojo远端输出、INPUT/KPT/STRU hash | 只记运行身份，科学open |
| 53533 | `FAILED 1:0` | 短日志、无`current_tot.txt`/`MD_dump` | 启动失败边界，不解释、不重提 |

## 已合并的持久内容

- Job 51895 HSE+TZDP 20x20固定离子响应、同帧投影与J/P闭合范围。
- Mo/S赝势、场幅、dt和PR#7709匹配控制的有限窗诊断及归因边界。
- 准静态缺陷补偿的dirty组件契约、接受门、短控制状态和未进入生产版本的原因。
- system RT P1 图集的输出完整性、scheduler-only缺口和三项新提交的更正终态。

对应的 C-066--C-075、I-044--I-048、AUDIT_GAPS-40--45、测试族和学习笔记已经更新。

## 保留与阻塞

- Berry stable-phase/order2、HSE smoke、current-source order3 delta及3个source-identity JSON：临时证据缺失或dirty identity，保留原队列。
- 25 个 transcript 缺失/不可读 marker，以及本轮未建立覆盖的历史 marker：保留，不补猜。
- marker `01a0a52d-de9f-7e01-8c25-25788e691a90` 的 transcript 在冻结后复核时发生哈希漂移，按 fail-closed 保留；其他不可读或未覆盖 marker 同样不清除。
- 活跃 session `01a0c225-264c-7951-8844-f014a2dfa690` 不在本轮 ended marker 清单中，不审计、不清除。

## 清理门

仅在账本提交、GitHub 推送、远端分支完整 SHA 核对成功，且再次核对安全 delta/marker 原始 SHA 未漂移后，运行本审计脚本的 `cleanup` 模式。清理只针对清单中明确的14个 Markdown和本轮复核稳定且覆盖确认的一个marker；保留输入永不由cleanup模式删除。
"""
    REPORT_PATH.write_text(report, encoding="utf-8", newline="\n")


def validate() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    checks: dict[str, dict[str, object]] = {}
    failures: list[str] = []
    warnings: list[str] = []

    def record(name: str, passed: bool, details: object) -> None:
        checks[name] = {"passed": passed, "details": details}
        if not passed:
            failures.append(name)

    current_markdown = sorted(path.name for path in PENDING.glob("*.md"))
    current_json = sorted(path.name for path in PENDING.glob("*.json"))
    record(
        "frozen-input-counts",
        len(current_markdown) == manifest["markdown_delta_count"] and len(current_json) == manifest["identity_json_count"],
        {"markdown": len(current_markdown), "json": len(current_json), "expected": [manifest["markdown_delta_count"], manifest["identity_json_count"]]},
    )

    input_hash_failures: list[str] = []
    for entry in manifest["deltas"]:
        path = Path(entry["path"])
        if not path.is_file() or sha256(path) != entry["sha256"]:
            input_hash_failures.append(entry["file"])
    record("frozen-input-sha256", not input_hash_failures, input_hash_failures)

    marker_hash_failures: list[str] = []
    transcript_hash_failures: list[str] = []
    retained_transcript_drift: list[str] = []
    for entry in manifest["markers"]:
        path = Path(entry["path"])
        if not path.is_file() or sha256(path) != entry["sha256"]:
            marker_hash_failures.append(entry["id"])
        expected_transcript = entry.get("transcript_sha256")
        if expected_transcript:
            transcript = Path(str(entry["transcript_path"]))
            if not transcript.is_file() and str(entry["transcript_path"]).startswith("\\\\?\\"):
                transcript = Path(str(entry["transcript_path"])[4:])
            if not transcript.is_file() or sha256(transcript) != expected_transcript:
                if entry.get("disposition") == "clear-after-push-verification":
                    transcript_hash_failures.append(entry["id"])
                else:
                    retained_transcript_drift.append(entry["id"])
    record("marker-sha256", not marker_hash_failures, marker_hash_failures)
    record("readable-transcript-sha256", not transcript_hash_failures, transcript_hash_failures)
    if retained_transcript_drift:
        warnings.append("retained transcript hash drift or unavailable: " + ", ".join(retained_transcript_drift))

    archive_failures: list[str] = []
    for entry in manifest["deltas"]:
        if entry.get("disposition") != "merged-after-push-verification":
            continue
        inbox_path = INBOX / str(entry["file"])
        if not inbox_path.is_file():
            archive_failures.append(str(entry["file"]))
            continue
        original = str(entry["original"])
        expected = re.sub(r"(?m)^status:\s*pending\s*$", "status: merged", original, count=1)
        if inbox_path.read_text(encoding="utf-8") != expected:
            archive_failures.append(str(entry["file"]))
    record("merged-inbox-body-equivalence", not archive_failures, archive_failures)

    classification_total = sum(int(value) for value in manifest["classification_counts"].values())
    item_total = sum(int(entry["item_count"]) for entry in manifest["deltas"])
    record("classification-item-count", classification_total == item_total, {"classified": classification_total, "input_items": item_total})

    runs_lines = (LEDGER / "docs" / "research" / "RUNS.tsv").read_text(encoding="utf-8").splitlines()
    runs_field_counts = [len(line.split("\t")) for line in runs_lines if line.strip()]
    runs_keys = [line.split("\t", 1)[0] for line in runs_lines[1:] if line.strip()]
    record(
        "runs-tsv-format",
        bool(runs_lines) and runs_field_counts[0] == 14 and all(count == 14 for count in runs_field_counts),
        {"rows": len(runs_keys), "field_counts": sorted(set(runs_field_counts))},
    )
    duplicate_run_keys = sorted({key for key in runs_keys if runs_keys.count(key) > 1})
    record("runs-duplicate-keys", not duplicate_run_keys, duplicate_run_keys)

    table_specs = {
        "claims": (LEDGER / "docs" / "research" / "CLAIMS.md", re.compile(r"^\|\s*(C-\d+)\s*\|")),
        "ideas": (LEDGER / "docs" / "research" / "IDEAS.md", re.compile(r"^\|\s*(I-\d+)\s*\|")),
        "test-families": (LEDGER / "docs" / "research" / "TEST_FAMILIES.md", re.compile(r"^\|\s*(TF-[A-Za-z0-9-]+)\s*\|")),
    }
    for name, (path, pattern) in table_specs.items():
        ids = [match.group(1) for line in path.read_text(encoding="utf-8").splitlines() if (match := pattern.match(line))]
        duplicates = sorted({identifier for identifier in ids if ids.count(identifier) > 1})
        record(f"{name}-duplicate-ids", not duplicates, {"count": len(ids), "duplicates": duplicates})

    delta_ids = [str(entry["id"]) for entry in manifest["deltas"]]
    marker_ids = [str(entry["id"]) for entry in manifest["markers"]]
    record("manifest-duplicate-ids", len(delta_ids) == len(set(delta_ids)) and len(marker_ids) == len(set(marker_ids)), {"delta_duplicates": sorted({item for item in delta_ids if delta_ids.count(item) > 1}), "marker_duplicates": sorted({item for item in marker_ids if marker_ids.count(item) > 1})})

    link_failures: list[str] = []
    link_pattern = re.compile(r"\[[^\]]+\]\(([^)]+)\)")
    for target in link_pattern.findall(REPORT_PATH.read_text(encoding="utf-8")):
        if target.startswith(("http://", "https://", "#")):
            continue
        target_path = target.split("#", 1)[0]
        if target_path and not (REPORT_PATH.parent / target_path).resolve().exists():
            link_failures.append(target)
    record("audit-report-links", not link_failures, link_failures)

    diff_checks: dict[str, object] = {}
    for label, args in {
        "unstaged": ["git", "-C", str(LEDGER), "diff", "--check"],
        "head": ["git", "-C", str(LEDGER), "diff", "--check", "HEAD", "--"],
        "staged": ["git", "-C", str(LEDGER), "diff", "--cached", "--check"],
    }.items():
        completed = subprocess.run(args, text=True, encoding="utf-8", errors="replace", capture_output=True, check=False)
        diff_checks[label] = {"returncode": completed.returncode, "output": (completed.stdout or "") + (completed.stderr or "")}
        if completed.returncode != 0:
            failures.append(f"git-diff-check-{label}")
    checks["git-diff-check"] = {"passed": not any(name.startswith("git-diff-check-") for name in failures), "details": diff_checks}

    result = {
        "audit_id": STAMP,
        "validated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "phase": "pre-cleanup",
        "passed": not failures,
        "failures": failures,
        "warnings": warnings,
        "checks": checks,
    }
    VALIDATION_PATH.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    if failures:
        raise RuntimeError("validation failed: " + ", ".join(failures))


def cleanup(remote_sha: str) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    if not re.fullmatch(r"[0-9a-f]{40}", remote_sha):
        raise ValueError("cleanup requires a full 40-character remote SHA")
    delta_entries = [entry for entry in manifest["deltas"] if entry.get("disposition") == "merged-after-push-verification"]
    marker_entries = [entry for entry in manifest["markers"] if entry.get("disposition") == "clear-after-push-verification"]
    for entry in delta_entries:
        path = Path(entry["path"])
        if not path.is_file() or sha256(path) != entry["sha256"]:
            raise RuntimeError(f"safe delta input changed or disappeared: {path}")
    for entry in marker_entries:
        path = Path(entry["path"])
        if not path.is_file() or sha256(path) != entry["sha256"]:
            raise RuntimeError(f"marker input changed or disappeared: {path}")
        expected_transcript = entry.get("transcript_sha256")
        if not expected_transcript:
            raise RuntimeError(f"marker transcript was not hashable: {entry['id']}")
        transcript = Path(str(entry["transcript_path"]))
        if not transcript.is_file() and str(entry["transcript_path"]).startswith("\\\\?\\"):
            transcript = Path(str(entry["transcript_path"])[4:])
        if not transcript.is_file() or sha256(transcript) != expected_transcript:
            raise RuntimeError(f"marker transcript changed or disappeared: {entry['id']}")
    cleaned_deltas: list[str] = []
    cleaned_markers: list[str] = []
    for entry in delta_entries:
        path = Path(entry["path"])
        path.unlink()
        cleaned_deltas.append(entry["file"])
    for entry in marker_entries:
        path = Path(entry["path"])
        path.unlink()
        cleaned_markers.append(entry["id"])
    receipt = {
        "audit_id": STAMP,
        "cleaned_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "remote_sha_verified": remote_sha,
        "cleaned_delta_files": cleaned_deltas,
        "cleaned_marker_ids": cleaned_markers,
        "retained_delta_files": [entry["file"] for entry in manifest["deltas"] if entry.get("disposition") != "merged-after-push-verification"],
        "retained_marker_ids": [entry["id"] for entry in manifest["markers"] if entry.get("disposition") != "clear-after-push-verification"],
        "active_session_excluded": manifest["active_session_excluded"],
    }
    RECEIPT_PATH.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("prepare", "validate", "cleanup"))
    parser.add_argument("--remote-sha", help="full remote ledger branch SHA required for cleanup")
    args = parser.parse_args()
    if args.mode == "prepare":
        prepare()
    elif args.mode == "validate":
        validate()
    else:
        if not args.remote_sha:
            raise SystemExit("cleanup requires --remote-sha")
        cleanup(args.remote_sha)
