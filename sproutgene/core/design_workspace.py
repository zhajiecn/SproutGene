"""G1: persistent primer and RNA-FISH design objects, independent of views.

Coordinates are zero-based, half-open. The target is always a *linear mature
transcript* in biological 5'->3' order, never inferred from plasmid topology.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from hashlib import sha256
import json
import re
from uuid import uuid4

from Bio.Seq import Seq


SCHEMA_VERSION = 1
IUPAC = frozenset("ACGURYSWKMBDHVN")
RUN_STATES = frozenset({"draft_unchecked", "screened", "incomplete", "stale", "failed", "cancelled"})
SOURCE_KINDS = frozenset({"pasted_rna", "fasta_rna", "fasta_cdna", "file_transcript", "feature_extract", "selection_extract"})


def _object(data, name):
    if not isinstance(data, dict):
        raise ValueError(f"{name} 必须是对象")
    return data


def _fields(data, cls):
    from dataclasses import fields
    expected = {field.name for field in fields(cls)}
    if set(data) != expected:
        raise ValueError(f"{cls.__name__} 字段不匹配: {sorted(set(data) ^ expected)}")
    return cls(**data)


def _json_snapshot(value, name):
    if not isinstance(value, dict):
        raise ValueError(f"{name} 必须是对象")
    return json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False)


def _sequence_from_raw(raw: str, representation: str) -> str:
    if not isinstance(raw, str) or not raw.strip():
        raise ValueError("FISH 靶序列为空")
    lines = raw.splitlines()
    if any(line.startswith(">") for line in lines):
        if not lines[0].startswith(">") or sum(line.startswith(">") for line in lines) != 1:
            raise ValueError("仅支持单条 FASTA 转录本")
        lines = lines[1:]
    seq = re.sub(r"\s+", "", "".join(lines)).upper()
    if not seq:
        raise ValueError("FISH 靶序列为空")
    if "U" in seq and "T" in seq:
        raise ValueError("RNA U 与 cDNA T 不能混用")
    if representation not in {"rna_u", "cdna_t"}:
        raise ValueError("molecule_representation 必须是 rna_u 或 cdna_t")
    if representation == "rna_u" and "T" in seq:
        raise ValueError("RNA 输入不能包含 T")
    if representation == "cdna_t" and "U" in seq:
        raise ValueError("cDNA 输入不能包含 U")
    if set(seq) - (IUPAC | ({"T"} if representation == "cdna_t" else set())):
        raise ValueError("FISH 靶序列含非法字符")
    return seq.replace("T", "U")


@dataclass(frozen=True)
class SourceSegment:
    start0: int
    end0: int
    strand: int
    source_id: str
    source_version: str

    def __post_init__(self):
        if (type(self.start0) is not int or type(self.end0) is not int
                or not 0 <= self.start0 < self.end0 or self.strand not in (-1, 1)):
            raise ValueError("来源片段坐标/链无效")
        if not self.source_id or not self.source_version:
            raise ValueError("来源片段缺少文件/项目身份及版本")


@dataclass(frozen=True)
class FishTarget:
    target_id: str
    name: str
    source_kind: str
    raw_input: str
    raw_sha256: str
    molecule_representation: str
    target_sequence: str  # normalized RNA 5'->3', IUPAC positions retained
    sequence_sha256: str
    taxon_id: str
    source_database: str
    accession_version: str
    gene_id: str
    transcript_id: str
    transcript_type: str
    source_mapping: tuple[SourceSegment, ...]
    source_status: str = 'current'
    source_review_reason: str = ''

    @classmethod
    def from_input(cls, raw: str, *, name: str, source_kind: str,
                   representation: str, taxon_id: str = "", source_database: str = "",
                   accession_version: str = "", gene_id: str = "",
                   transcript_id: str = "", transcript_type: str = "",
                   source_mapping: tuple[SourceSegment, ...] = ()) -> "FishTarget":
        if source_kind not in SOURCE_KINDS:
            raise ValueError("不支持的 FISH 来源类型")
        if not name.strip():
            raise ValueError("靶转录本名称不能为空")
        if source_kind in {"feature_extract", "selection_extract"} and not source_mapping:
            raise ValueError("从项目提取转录本时必须保留来源坐标和版本")
        seq = _sequence_from_raw(raw, representation)
        return cls(
            uuid4().hex, name.strip(), source_kind, raw, sha256(raw.encode()).hexdigest(),
            representation, seq, sha256(seq.encode()).hexdigest(), taxon_id,
            source_database, accession_version, gene_id, transcript_id,
            transcript_type, tuple(source_mapping),
        )

    def __post_init__(self):
        if self.source_status not in ('current','stale') or not isinstance(self.source_review_reason,str):
            raise ValueError('FISH 来源状态无效')
        if self.source_status=='stale' and not self.source_review_reason.strip():
            raise ValueError('失效 FISH 来源必须说明原因')
        if not self.target_id or not self.name or self.source_kind not in SOURCE_KINDS:
            raise ValueError("FISH 靶标身份无效")
        normalized = _sequence_from_raw(self.raw_input, self.molecule_representation)
        if normalized != self.target_sequence or sha256(normalized.encode()).hexdigest() != self.sequence_sha256:
            raise ValueError("FISH 靶标序列/哈希与原文不一致")
        if sha256(self.raw_input.encode()).hexdigest() != self.raw_sha256:
            raise ValueError("FISH 靶标原文哈希不一致")
        if self.source_kind in {"feature_extract", "selection_extract"} and not self.source_mapping:
            raise ValueError("项目提取目标缺少来源映射")
        if self.source_mapping and sum(s.end0 - s.start0 for s in self.source_mapping) != len(normalized):
            raise ValueError("来源映射长度必须与靶转录本一致")
        if self.source_mapping:
            first = self.source_mapping[0]
            if any(s.source_id != first.source_id or s.source_version != first.source_version
                   or s.strand != first.strand for s in self.source_mapping):
                raise ValueError("来源映射片段必须来自同一版本、同一链")
            # A circular DNA origin may bisect a mature transcript's source.
            # Preserve biological order with at most one coordinate wrap;
            # arbitrary reordering and overlapping parts remain invalid.
            ordered = sorted(self.source_mapping, key=lambda s: s.start0)
            if any(a.end0 > b.start0 for a, b in zip(ordered, ordered[1:])):
                raise ValueError("来源映射片段互相重叠")
            wraps = sum((a.start0 > b.start0 if first.strand == 1 else a.start0 < b.start0)
                        for a, b in zip(self.source_mapping, self.source_mapping[1:]))
            if wraps > 1:
                raise ValueError("来源映射片段未按转录本生物学顺序排列")


@dataclass(frozen=True)
class PrimerEntity:
    primer_id: str
    name: str
    sequence_5to3: str
    start0: int
    end0: int
    direction: int
    source_version: str
    status: str = "current"

    def __post_init__(self):
        if not self.primer_id or not self.name or not self.sequence_5to3 or not self.source_version:
            raise ValueError("引物身份/序列/来源版本不能为空")
        if type(self.start0) is not int or type(self.end0) is not int or not 0 <= self.start0 < self.end0:
            raise ValueError("引物结合区坐标无效")
        if self.direction not in (-1, 1) or self.status not in {"current", "stale"}:
            raise ValueError("引物方向或状态无效")
        if set(self.sequence_5to3.upper()) - (IUPAC - {"U"} | {"T"}):
            raise ValueError("引物序列必须是 DNA/IUPAC")

    def view_dict(self) -> dict:
        return {"name": self.name, "start": self.start0, "end": self.end0,
                "direction": self.direction, "status": self.status,
                **({"color": "#929292"} if self.status == "stale" else {})}


@dataclass(frozen=True)
class ProbeCandidate:
    candidate_id: str
    target_id: str
    target_sha256: str
    start0: int
    end0: int
    probe_5to3_dna: str
    rule_version: str
    status: str
    rejection_reasons: tuple[str, ...] = ()

    def validate_target(self, target: FishTarget):
        if self.target_id != target.target_id or self.target_sha256 != target.sequence_sha256:
            raise ValueError("探针靶标身份或版本不一致")
        if type(self.start0) is not int or type(self.end0) is not int or not 0 <= self.start0 < self.end0 <= len(target.target_sequence):
            raise ValueError("探针靶区越界")
        target_dna = target.target_sequence[self.start0:self.end0].replace("U", "T")
        if str(Seq(self.probe_5to3_dna).reverse_complement()).upper() != target_dna:
            raise ValueError("探针 5′→3′ DNA 不是靶 RNA 的反向互补序列")
        if not self.candidate_id or not self.rule_version or self.status not in RUN_STATES:
            raise ValueError("探针身份/规则/状态无效")


@dataclass(frozen=True)
class SpecificityResult:
    candidate_id: str
    background_id: str
    background_sha256: str
    index_version: str
    status: str
    hits_json: str
    truncated: bool
    complete: bool

    def __post_init__(self):
        if self.status not in RUN_STATES or not isinstance(self.truncated, bool) or not isinstance(self.complete, bool):
            raise ValueError("背景结果状态无效")
        if self.status == "screened" and (not self.complete or self.truncated or not self.background_sha256):
            raise ValueError("不完整的背景核查不能标记 screened")
        if not isinstance(json.loads(self.hits_json), list):
            raise ValueError("背景命中必须是列表")


@dataclass(frozen=True)
class ProbeSet:
    set_id: str
    target_id: str
    candidate_ids: tuple[str, ...]
    status: str

    def __post_init__(self):
        if not self.set_id or not self.target_id or self.status not in RUN_STATES:
            raise ValueError("探针集合身份/状态无效")


@dataclass(frozen=True)
class ProbeDesignRun:
    run_id: str
    target_id: str
    target_sha256: str
    status: str
    conditions_json: str
    model_version: str
    rule_version: str
    background_manifest_json: str
    candidates: tuple[ProbeCandidate, ...]
    specificity_results: tuple[SpecificityResult, ...]
    probe_sets: tuple[ProbeSet, ...]
    log: tuple[str, ...]
    experimental_status: str = "not_tested"

    def __post_init__(self):
        if not self.run_id or not self.target_id or self.status not in RUN_STATES:
            raise ValueError("设计运行身份/状态无效")
        if not isinstance(json.loads(self.conditions_json), dict) or not isinstance(json.loads(self.background_manifest_json), dict):
            raise ValueError("条件和背景清单必须是对象")
        if self.status == "screened" and (not self.specificity_results or
            any(item.status != "screened" for item in self.specificity_results)):
            raise ValueError("未完整筛查的运行不能标记 screened")


@dataclass(frozen=True)
class DesignWorkspace:
    primers: tuple[PrimerEntity, ...] = ()
    fish_targets: tuple[FishTarget, ...] = ()
    probe_runs: tuple[ProbeDesignRun, ...] = ()

    def __post_init__(self):
        targets = {item.target_id: item for item in self.fish_targets}
        if len(targets) != len(self.fish_targets):
            raise ValueError("FISH 靶标 ID 重复")
        if len({p.primer_id for p in self.primers}) != len(self.primers):
            raise ValueError("引物 ID 重复")
        if len({r.run_id for r in self.probe_runs}) != len(self.probe_runs):
            raise ValueError("探针设计运行 ID 重复")
        for run in self.probe_runs:
            target = targets.get(run.target_id)
            if target is None or run.target_sha256 != target.sequence_sha256:
                raise ValueError("探针设计运行引用了不存在或版本不符的靶标")
            candidates = {c.candidate_id: c for c in run.candidates}
            if len(candidates) != len(run.candidates):
                raise ValueError("探针候选 ID 重复")
            for candidate in run.candidates:
                candidate.validate_target(target)
            if any(s.candidate_id not in candidates for s in run.specificity_results):
                raise ValueError("背景结果引用了不存在的候选")
            for probe_set in run.probe_sets:
                if probe_set.target_id != target.target_id or any(c not in candidates for c in probe_set.candidate_ids):
                    raise ValueError("探针集合引用了不存在的候选")

    def stale_for_project_edit(self) -> "DesignWorkspace":
        return replace(
            self,
            primers=tuple(replace(p, status="stale") for p in self.primers),
            probe_runs=tuple(replace(r, status="stale") if any(t.source_mapping for t in self.fish_targets if t.target_id == r.target_id) else r for r in self.probe_runs),
        )


def serialize_workspace(workspace: DesignWorkspace) -> dict:
    return {"schema_version": SCHEMA_VERSION, **asdict(workspace)}


def deserialize_workspace(data) -> DesignWorkspace:
    data = _object(data, "design_workspace")
    if data.get("schema_version") != SCHEMA_VERSION:
        raise ValueError("不支持的设计对象 schema_version")
    for key in ("primers", "fish_targets", "probe_runs"):
        if not isinstance(data.get(key), list):
            raise ValueError(f"design_workspace.{key} 必须是列表")
    primers = tuple(_fields(_object(p, "primer"), PrimerEntity) for p in data["primers"])
    targets = tuple(
        _fields({"source_status":"current", "source_review_reason":"", **_object(t, "fish_target"), "source_mapping": tuple(
            _fields(_object(s, "source_segment"), SourceSegment)
            for s in t.get("source_mapping", []))}, FishTarget)
        for t in data["fish_targets"]
    )
    runs = []
    for raw in data["probe_runs"]:
        raw = _object(raw, "probe_run")
        run = _fields({**raw,
            "candidates": tuple(_fields({**_object(c, "candidate"),
                "rejection_reasons": tuple(c.get("rejection_reasons", []))}, ProbeCandidate)
                for c in raw.get("candidates", [])),
            "specificity_results": tuple(_fields(_object(s, "specificity"), SpecificityResult) for s in raw.get("specificity_results", [])),
            "probe_sets": tuple(_fields({**_object(s, "probe_set"), "candidate_ids": tuple(s.get("candidate_ids", []))}, ProbeSet) for s in raw.get("probe_sets", [])),
            "log": tuple(raw.get("log", [])),
        }, ProbeDesignRun)
        runs.append(run)
    return DesignWorkspace(primers, targets, tuple(runs))
