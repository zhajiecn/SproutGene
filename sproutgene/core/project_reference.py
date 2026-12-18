"""路线 A / A2：不依赖增量映射的分子对象全量参考计算。

本模块故意不读取 ``MoleculeVersion.source_segments``。给定一个候选版本的
实际序列、拓扑和对象规格后，它直接重新提取注释与 CDS、扫描引物结合位点
和限制酶切点，用作 A3 增量更新的正确性基准。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

from Bio.Seq import Seq

from sproutgene.core.enzymes import CutSiteInfo, describe_cut_sites
from sproutgene.core.project_model import (
    DependencyState,
    MoleculeVersion,
    OrderedLocation,
    OrderedRange,
)


@dataclass(frozen=True)
class AnnotationSpec:
    dependency_id: str
    location: OrderedLocation
    expected_sequence: str | None = None


@dataclass(frozen=True)
class CdsSpec:
    dependency_id: str
    location: OrderedLocation
    codon_start: int = 1
    translation_table: int = 1
    expected_translation: str | None = None


@dataclass(frozen=True)
class PrimerSpec:
    dependency_id: str
    sequence: str
    strand: int
    expected_location: OrderedLocation | None = None

    def __post_init__(self):
        if self.strand not in (-1, 1):
            raise ValueError("引物 strand 必须为 -1 或 1")


@dataclass(frozen=True)
class AnnotationReference:
    dependency_id: str
    state: DependencyState
    sequence: str = ""
    reason: str = ""


@dataclass(frozen=True)
class CdsReference:
    dependency_id: str
    state: DependencyState
    coding_sequence: str = ""
    translation: str = ""
    reason: str = ""


@dataclass(frozen=True)
class PrimerReference:
    dependency_id: str
    state: DependencyState
    matches: tuple[OrderedLocation, ...] = ()
    reason: str = ""


@dataclass(frozen=True)
class EnzymeReference:
    name: str
    state: DependencyState
    search_positions: tuple[int, ...] = ()
    cut_sites: tuple[CutSiteInfo, ...] = ()
    reason: str = ""


@dataclass(frozen=True)
class FullReferenceResult:
    """一个版本上的完整、独立重算结果。"""

    version_id: str
    annotations: tuple[AnnotationReference, ...]
    cds: tuple[CdsReference, ...]
    primers: tuple[PrimerReference, ...]
    enzymes: tuple[EnzymeReference, ...]


def full_recompute(
    version: MoleculeVersion,
    *,
    annotations: Iterable[AnnotationSpec] = (),
    cds: Iterable[CdsSpec] = (),
    primers: Iterable[PrimerSpec] = (),
    enzyme_names: Iterable[str] = (),
) -> FullReferenceResult:
    """从 ``version.sequence`` 直接重新计算四类对象。

    该函数不使用父版本、编辑操作或来源映射。调用者可将 A3 的候选状态与
    此处结果比较；若不一致，A3 必须回退或拒绝提交。
    """
    annotation_results = tuple(_recompute_annotation(version, spec) for spec in annotations)
    cds_results = tuple(_recompute_cds(version, spec) for spec in cds)
    primer_results = tuple(_recompute_primer(version, spec) for spec in primers)
    enzyme_results = tuple(_recompute_enzyme(version, name) for name in enzyme_names)
    return FullReferenceResult(
        version.version_id, annotation_results, cds_results, primer_results, enzyme_results,
    )


def _extract_location(version: MoleculeVersion, location: OrderedLocation) -> str:
    """按 ``OrderedLocation.parts`` 的原始顺序提取序列并处理链向。"""
    sequence = version.sequence
    pieces = []
    for part in location.parts:
        if part.end > len(sequence):
            raise ValueError(f"位置 [{part.start}, {part.end}) 超出当前序列长度 {len(sequence)}")
        pieces.append(sequence[part.start:part.end])
    extracted = "".join(pieces)
    return str(Seq(extracted).reverse_complement()) if location.strand == -1 else extracted


def _recompute_annotation(version: MoleculeVersion, spec: AnnotationSpec) -> AnnotationReference:
    try:
        observed = _extract_location(version, spec.location)
    except ValueError as exc:
        return AnnotationReference(spec.dependency_id, DependencyState.FAILED, reason=str(exc))
    if spec.expected_sequence is not None and observed.upper() != spec.expected_sequence.upper():
        return AnnotationReference(
            spec.dependency_id, DependencyState.STALE, observed,
            "当前位置序列与注释声明的序列不一致",
        )
    return AnnotationReference(spec.dependency_id, DependencyState.VALID, observed)


def _recompute_cds(version: MoleculeVersion, spec: CdsSpec) -> CdsReference:
    if spec.codon_start not in (1, 2, 3):
        return CdsReference(spec.dependency_id, DependencyState.FAILED, reason="codon_start 必须为 1、2 或 3")
    try:
        extracted = _extract_location(version, spec.location)
    except ValueError as exc:
        return CdsReference(spec.dependency_id, DependencyState.FAILED, reason=str(exc))
    coding = extracted[spec.codon_start - 1:]
    if len(coding) % 3:
        return CdsReference(
            spec.dependency_id, DependencyState.STALE, coding,
            reason=f"CDS 长度 {len(coding)} 不是 3 的倍数",
        )
    try:
        translation = str(Seq(coding).translate(table=spec.translation_table))
    except Exception as exc:
        return CdsReference(spec.dependency_id, DependencyState.FAILED, coding, reason=str(exc))
    if "*" in translation[:-1]:
        return CdsReference(
            spec.dependency_id, DependencyState.STALE, coding, translation,
            "CDS 存在内部终止密码子",
        )
    if spec.expected_translation is not None and translation != spec.expected_translation:
        return CdsReference(
            spec.dependency_id, DependencyState.STALE, coding, translation,
            "当前翻译与声明翻译不一致",
        )
    return CdsReference(spec.dependency_id, DependencyState.VALID, coding, translation)


def _location_for_match(start: int, length: int, sequence_length: int,
                        topology: str, strand: int) -> OrderedLocation:
    end = start + length
    if end <= sequence_length:
        parts = (OrderedRange(start, end),)
    elif topology == "circular":
        parts = (OrderedRange(start, sequence_length), OrderedRange(0, end - sequence_length))
    else:
        raise ValueError("线性序列中的引物命中不允许跨越末端")
    return OrderedLocation(parts, strand)


def _find_matches(sequence: str, query: str, topology: str) -> tuple[int, ...]:
    if not query or len(query) > len(sequence) and topology == "linear":
        return ()
    search_space = sequence if topology == "linear" else sequence + sequence[:len(query) - 1]
    limit = len(sequence) - len(query) + 1 if topology == "linear" else len(sequence)
    return tuple(index for index in range(max(limit, 0)) if search_space[index:index + len(query)] == query)


def _recompute_primer(version: MoleculeVersion, spec: PrimerSpec) -> PrimerReference:
    primer = "".join(spec.sequence.split()).upper()
    if not primer or set(primer) - set("ATCG"):
        return PrimerReference(spec.dependency_id, DependencyState.FAILED, reason="引物序列必须是非空 A/T/C/G")
    query = primer if spec.strand == 1 else str(Seq(primer).reverse_complement())
    starts = _find_matches(version.sequence.upper(), query, version.topology)
    matches = tuple(
        _location_for_match(start, len(primer), len(version.sequence), version.topology, spec.strand)
        for start in starts
    )
    if not matches:
        return PrimerReference(spec.dependency_id, DependencyState.STALE, reason="未找到引物结合位点")
    if len(matches) != 1:
        return PrimerReference(spec.dependency_id, DependencyState.STALE, matches, "引物结合位点不唯一")
    if spec.expected_location is not None and matches[0] != spec.expected_location:
        return PrimerReference(spec.dependency_id, DependencyState.STALE, matches, "引物结合位置与声明位置不一致")
    return PrimerReference(spec.dependency_id, DependencyState.VALID, matches)


def _recompute_enzyme(version: MoleculeVersion, name: str) -> EnzymeReference:
    try:
        from Bio.Restriction import RestrictionBatch
        batch = RestrictionBatch([name])
        enzyme = next(iter(batch))
        positions = tuple(int(pos) for pos in enzyme.search(
            Seq(version.sequence), linear=version.topology == "linear",
        ))
        cut_sites = tuple(describe_cut_sites(
            [(name, list(positions))], len(version.sequence), version.sequence,
        ))
        return EnzymeReference(name, DependencyState.VALID, positions, cut_sites)
    except Exception as exc:
        return EnzymeReference(name, DependencyState.FAILED, reason=str(exc))

