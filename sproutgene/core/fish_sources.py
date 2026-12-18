"""Explicit DNA-source extraction for draft FISH targets.

Extraction records the exact source version and ordered genomic segments. A
selection or arbitrary feature is *not* proof of a mature spliced transcript.
"""
from __future__ import annotations

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, ExactPosition

from sproutgene.core.design_workspace import FishTarget, SourceSegment


def _segment(start: int, end: int, strand: int, source_id: str,
             source_version: str) -> SourceSegment:
    return SourceSegment(start, end, strand, source_id, source_version)


def target_from_selection(sequence: str, *, start0: int, end0: int,
                          strand: int, source_id: str, source_version: str,
                          name: str) -> FishTarget:
    """Create an unverified transcript-oriented draft from a linear selection."""
    if type(start0) is not int or type(end0) is not int or not 0 <= start0 < end0 <= len(sequence):
        raise ValueError("FISH 来源选区必须是不跨原点的有效区间")
    if strand not in (-1, 1):
        raise ValueError("FISH 来源链必须显式选择 +1 或 -1")
    dna = sequence[start0:end0].upper()
    if strand == -1:
        dna = str(Seq(dna).reverse_complement())
    return FishTarget.from_input(
        dna, name=name, source_kind="selection_extract", representation="cdna_t",
        transcript_type="unverified_selection",
        source_mapping=(_segment(start0, end0, strand, source_id, source_version),),
    )


def target_from_feature(sequence: str, feature, *, source_id: str,
                        source_version: str, name: str, circular: bool = False) -> FishTarget:
    """Extract a simple/compound feature in biological 5'->3' part order."""
    if feature.location is None:
        raise ValueError("特征没有位置")
    location = feature.location
    parts = list(location.parts) if isinstance(location, CompoundLocation) else [location]
    if not parts:
        raise ValueError("特征没有位置片段")
    strand = location.strand
    if strand not in (-1, 1) or any(part.strand != strand for part in parts):
        raise ValueError("FISH 来源特征必须有一致且明确的链方向")
    if any(not isinstance(part.start, ExactPosition) or
           not isinstance(part.end, ExactPosition) for part in parts):
        raise ValueError("模糊特征坐标不能建立精确 FISH 来源映射")
    intervals = [(int(part.start), int(part.end)) for part in parts]
    if any(not 0 <= start < end <= len(sequence) for start, end in intervals):
        raise ValueError("特征位置越界或跨原点；首版只支持线性区间")
    # In a circular document a compound annotation may cross the origin;
    # its extraction order must survive coordinate changes. Keep the legacy
    # linear transcript convention for callers without circular context.
    ordered = intervals if circular else sorted(intervals, key=lambda part: part[0], reverse=(strand == -1))
    if len(set(ordered)) != len(ordered):
        raise ValueError("特征片段重复")
    segments = tuple(_segment(start, end, strand, source_id, source_version)
                     for start, end in ordered)
    pieces = []
    for start, end in ordered:
        dna = sequence[start:end].upper()
        pieces.append(str(Seq(dna).reverse_complement()) if strand == -1 else dna)
    return FishTarget.from_input(
        "".join(pieces), name=name, source_kind="feature_extract",
        representation="cdna_t", transcript_type=f"unverified_{feature.type}",
        source_mapping=segments,
    )


def target_window_to_source(target: FishTarget, start0: int, end0: int):
    """Map a transcript half-open window to one contiguous source segment.

    Splice-junction windows have no single DNA interval and return None.
    """
    if not 0 <= start0 < end0 <= len(target.target_sequence):
        raise ValueError("探针区间超出目标 RNA")
    offset = 0
    for segment in target.source_mapping:
        length = segment.end0 - segment.start0
        if offset <= start0 and end0 <= offset + length:
            local_start, local_end = start0 - offset, end0 - offset
            if segment.strand == 1:
                return segment.start0 + local_start, segment.start0 + local_end, segment
            return segment.end0 - local_end, segment.end0 - local_start, segment
        offset += length
    return None


def source_mapping_matches_sequence(target: FishTarget, dna_sequence: str, source_version: str) -> bool:
    """Check saved mapping against the current version and DNA after Save As."""
    if target.source_status=='stale' or not target.source_mapping or any(s.source_version != source_version for s in target.source_mapping):
        return False
    pieces = []
    for segment in target.source_mapping:
        if segment.end0 > len(dna_sequence):
            return False
        dna = dna_sequence[segment.start0:segment.end0].upper()
        if segment.strand == -1:
            dna = str(Seq(dna).reverse_complement())
        pieces.append(dna.replace("T", "U"))
    return "".join(pieces) == target.target_sequence
