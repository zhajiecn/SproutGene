"""RNA-FISH design snapshots and neutral, auditable exports."""
from __future__ import annotations

from dataclasses import asdict, replace
from hashlib import sha256
from io import StringIO
import csv
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from sproutgene.core.fish_selection import selection_workspace_run

SCHEMA = "fish_f4_analysis_v1"
COLUMNS = ("probe_id", "candidate_id", "target_name", "target_accession", "target_transcript_id",
           "target_start1", "target_end1", "antisense_dna_5to3", "length_nt", "gc_percent",
           "reference_tm_celsius", "tm_status", "specificity_verdict", "review_required",
           "risk_reasons", "background_id", "background_sha256", "label_name", "label_position",
           "design_status", "experimental_status")


def _snapshot(run):
    snapshot = json.loads(run.background_manifest_json)
    if "f3_selection" not in snapshot:
        raise ValueError("运行缺少 F3 集合分析快照")
    return snapshot


def _assert_order_dna(candidate, target):
    if candidate.start0 < 0 or candidate.end0 > len(target.target_sequence):
        raise ValueError("探针超出当前目标坐标")
    rc = candidate.probe_5to3_dna.upper().translate(str.maketrans("ACGT", "TGCA"))[::-1]
    expected = target.target_sequence[candidate.start0:candidate.end0].replace("U", "T")
    if rc != expected:
        raise ValueError("探针订购方向与目标 RNA 不一致")


def prepare_f4_run(target, f1_report, f2_reports, selection, *, label_name="", label_position="5prime"):
    """Save full candidate metrics and F2 rule hits in G1's existing versioned snapshot."""
    if label_position not in {"5prime", "3prime", "internal_unspecified"}:
        raise ValueError("探针标记位置无效")
    if any(ch in label_name for ch in "\r\n\t"):
        raise ValueError("标记名称不能含换行或制表符")
    run = selection_workspace_run(target, f1_report, f2_reports, selection)
    snapshot = _snapshot(run)
    f1 = f1_report.to_dict() if hasattr(f1_report, "to_dict") else f1_report
    snapshot["f1_report"] = f1
    snapshot["f4_design_metadata"] = {
        "schema_version": "fish_f4_metadata_v1", "label_name": label_name.strip(),
        "label_position": label_position,
        "scientific_scope": "computational sequence design; experimental_validation_not_established",
    }
    return replace(run, background_manifest_json=json.dumps(snapshot, ensure_ascii=False,
                                                               sort_keys=True, allow_nan=False))


def selected_probe_rows(target, run):
    if run.target_id != target.target_id or run.target_sha256 != target.sequence_sha256:
        raise ValueError("运行与当前靶标不匹配")
    if run.status in {"stale", "failed", "cancelled"}:
        raise ValueError("运行已失效，不能导出订购准备数据")
    snapshot = _snapshot(run)
    f1 = snapshot.get("f1_report")
    if not f1:
        raise ValueError("缺少 F1 候选指标，不能完成 F4 导出")
    f3 = snapshot["f3_selection"]
    if not run.probe_sets or run.probe_sets[0].set_id != f3["result_id"]:
        raise ValueError("保存的探针集合与 F3 快照不一致")
    members = run.probe_sets[0].candidate_ids
    if list(members) != list(f3["selected_ids"]) or not members:
        raise ValueError("没有已选探针或集合成员已改变")
    candidates = {item.candidate_id: item for item in run.candidates}
    windows = {w["candidate_id"]: w for w in f1["windows"]}
    decisions = {d["candidate_id"]: d for d in f3["decisions"]}
    metadata = snapshot.get("f4_design_metadata", {})
    context = f3["input_identity"].get("background") or {}
    rows = []
    seen_sequences = set()
    for order, cid in enumerate(members, 1):
        if cid not in candidates or cid not in windows or cid not in decisions or not decisions[cid]["selected"]:
            raise ValueError("集合成员缺少候选或决策证据")
        item, w, decision = candidates[cid], windows[cid], decisions[cid]
        _assert_order_dna(item, target)
        if (item.start0 != w["start0"] or item.end0 != w["end0"] or
                item.probe_5to3_dna != w["probe_5to3_dna"]):
            raise ValueError("保存的候选与 F1 指标不一致")
        if item.probe_5to3_dna in seen_sequences:
            raise ValueError("集合包含重复订购序列")
        seen_sequences.add(item.probe_5to3_dna)
        rows.append({"probe_id": f"FISH-{order:02d}", "candidate_id": cid,
                     "target_name": target.name, "target_accession": target.accession_version,
                     "target_transcript_id": target.transcript_id,
                     "target_start1": item.start0 + 1, "target_end1": item.end0,
                     "antisense_dna_5to3": item.probe_5to3_dna,
                     "length_nt": item.end0 - item.start0,
                     "gc_percent": w["gc_percent"],
                     "reference_tm_celsius": w["thermo"]["tm_celsius"],
                     "tm_status": w["thermo"]["status"],
                     "specificity_verdict": decision["specificity_verdict"],
                     "review_required": decision["review_required"],
                     "risk_reasons": ";".join(decision["reasons"]),
                     "background_id": context.get("background_id", ""),
                     "background_sha256": context.get("background_sha256", ""),
                     "label_name": metadata.get("label_name", ""),
                     "label_position": metadata.get("label_position", ""),
                     "design_status": run.status, "experimental_status": run.experimental_status})
    return tuple(rows)


def render_selected_export(target, run, fmt):
    """Render only saved members; FASTA omits details, JSON preserves full analysis."""
    if fmt not in {"fasta", "csv", "tsv", "json"}:
        raise ValueError("导出格式必须为 fasta、csv、tsv 或 json")
    rows = selected_probe_rows(target, run)
    if fmt == "fasta":
        return "".join(
            f">{row['probe_id']}|{row['candidate_id']}|target={row['target_start1']}-{row['target_end1']}|label={row['label_name'] or 'unspecified'}\n"
            f"{row['antisense_dna_5to3']}\n" for row in rows)
    if fmt in {"csv", "tsv"}:
        stream = StringIO(newline="")
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter="," if fmt == "csv" else "\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        return stream.getvalue()
    snapshot = _snapshot(run)
    payload = {"schema_version": SCHEMA, "target": asdict(target), "run": asdict(run),
               "selected_rows": rows, "selected_candidate_ids": list(run.probe_sets[0].candidate_ids),
               "full_f1_and_f2_rule_hits_included": True, "raw_blast_alignments_included": False,
               "source_f2_content_sha256": snapshot["f3_selection"]["input_identity"]["f2_content_sha256"]}
    return json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"


def render_unchecked_draft(target, f1_report, fmt):
    """Explicitly unchecked candidate draft when no usable background is supplied."""
    if fmt not in {"fasta", "csv", "tsv", "json"}:
        raise ValueError("草稿导出格式无效")
    f1 = f1_report.to_dict() if hasattr(f1_report, "to_dict") else f1_report
    rows = []
    for w in f1["windows"]:
        if w["eligible_for_next_stage"] and w["probe_5to3_dna"]:
            rows.append({"candidate_id": w["candidate_id"], "target_start1": w["start0"] + 1,
                         "target_end1": w["end0"], "antisense_dna_5to3": w["probe_5to3_dna"],
                         "background_status": "not_screened", "design_status": "draft_unchecked"})
    if fmt == "fasta":
        return "".join(f">DRAFT-{i:04d}|{r['candidate_id']}|not_screened\n{r['antisense_dna_5to3']}\n"
                       for i, r in enumerate(rows, 1))
    if fmt in {"csv", "tsv"}:
        stream = StringIO(newline="")
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]) if rows else
                                ("candidate_id", "target_start1", "target_end1", "antisense_dna_5to3",
                                 "background_status", "design_status"),
                                delimiter="," if fmt == "csv" else "\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        return stream.getvalue()
    return json.dumps({"schema_version": "fish_f4_unchecked_draft_v1", "target": asdict(target),
                       "f1_report": f1, "draft_rows": rows, "background_status": "not_screened"},
                      ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_export(path, content):
    """Replace a chosen output only after complete encoding and fsync."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile("w", encoding="utf-8", newline="", dir=path.parent,
                                prefix=f".{path.name}.", suffix=".tmp", delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    return {"path": str(path), "bytes": path.stat().st_size,
            "sha256": sha256(path.read_bytes()).hexdigest()}
