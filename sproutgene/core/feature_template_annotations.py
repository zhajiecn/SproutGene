"""Pure preview, duplicate resolution and staged annotation construction.

Documents and their old objects remain untouched until the owning UI command commits.
"""
from copy import deepcopy
from dataclasses import dataclass
import json
from bisect import bisect_left
from uuid import uuid4

from Bio.SeqFeature import ExactPosition, SeqFeature

from sproutgene.core.feature_templates import TemplateValidationError, qualifiers_dict, sequence_digest
from sproutgene.core.feature_template_matching import _UNSET


def _geometry(location):
    if location is None or getattr(location, "operator", "join") != "join":
        return None
    if location.strand not in (1, -1, None):
        return None
    parts = list(location.parts)
    if any(type(p.start) is not ExactPosition or type(p.end) is not ExactPosition or p.ref is not None
           or p.ref_db is not None or p.strand != location.strand for p in parts):
        return None
    if location.strand == -1:
        parts.reverse()
    normalized = []
    for part in parts:
        a, b = int(part.start), int(part.end)
        if normalized and normalized[-1][1] == a:
            normalized[-1] = (normalized[-1][0], b)
        else:
            normalized.append((a, b))
    return tuple(normalized)


@dataclass(frozen=True)
class AnnotationPreview:
    match: object
    location: object
    key: object
    status: str
    detail: str
    can_select: bool
    extracted_sequence: str


def preview_annotations(record, result, *, orientation_choices=None, include_sequence=False, check_cancel=None):
    if str(record.seq).upper() == "" or sequence_digest(str(record.seq).upper()) != result.target_sha256:
        raise TemplateValidationError("目标 DNA 已变化，请重新匹配")
    if len(record) != result.sequence_length or record.annotations.get("topology", "linear") != result.topology:
        raise TemplateValidationError("目标长度或拓扑已变化")
    choices = {} if orientation_choices is None else orientation_choices
    old_annotations = {}
    intervals = []
    for feature_index, feature in enumerate(record.features):
        if check_cancel and feature_index % 64 == 0:check_cancel()
        geometry = _geometry(feature.location)
        if geometry is not None:
            old_annotations.setdefault((geometry, feature.type), set()).add(feature.location.strand)
            intervals.extend(geometry)
    intervals.sort()
    starts, prefix_ends = [], []
    maximum = -1
    for start, end in intervals:
        starts.append(start)
        maximum = max(maximum, end)
        prefix_ends.append(maximum)
    previews = []
    for match_index, match in enumerate(result.matches):
        if check_cancel and match_index % 64 == 0:check_cancel()
        try:
            location = match.location(len(record), choice=choices.get(match, _UNSET))
        except TemplateValidationError as exc:
            previews.append(AnnotationPreview(match, None, None, "direction_required", str(exc), False, ""))
            continue
        template = result.library.get(match.template_id)
        # Validate matching orientation separately from the final annotation strand.
        check_location = deepcopy(location)
        if match.match_strand == -1 and location.strand is None:
            from Bio.Seq import Seq
            matched_sequence = str(Seq(str(location.extract(record.seq))).reverse_complement())
        else:
            matched_sequence = str(check_location.extract(record.seq))
        if matched_sequence.upper() != template.sequence:
            raise TemplateValidationError("位置提取序列与模板不一致")
        geometry = _geometry(location)
        key = (geometry, template.feature_type, location.strand)
        status, detail, selectable = "new", "可添加；生物学含义需复核", result.complete
        existing_strands = old_annotations.get((geometry, template.feature_type), set())
        if location.strand in existing_strands:
            status, detail, selectable = "duplicate", "已有相同位置、链和类型的注释，跳过", False
        elif existing_strands and (None in existing_strands or location.strand is None):
            status, detail, selectable = "possible_duplicate", "可能重复（链未指定），首版保守跳过", False
        overlaps = any((index := bisect_left(starts, b)) > 0 and prefix_ends[index - 1] > a for a, b in geometry)
        if status == "new" and overlaps:
            detail = "与已有注释区域重叠；坐标/类型/明确链不同，可确认后添加"
        if not result.complete:
            selectable, detail = False, result.message
        previews.append(AnnotationPreview(match, location, key, status, detail, selectable,
                                          str(location.extract(record.seq)).upper() if include_sequence else ""))
    keys = {}
    for index, row in enumerate(previews):
        if row.can_select:
            keys.setdefault(row.key, []).append(index)
    from dataclasses import replace
    for indices in keys.values():
        if len(indices) > 1:
            for index in indices:
                row = previews[index]
                previews[index] = replace(row, status="candidate_conflict",
                                           detail=row.detail + "；候选冲突：同一注释只能选择一个")
    if check_cancel:check_cancel()
    return tuple(previews)


@dataclass(frozen=True)
class AnnotationBatch:
    record: object
    added: tuple
    skipped: int


def validate_annotation_selection(result, selected, previews, *, orientation_choices=None):
    selected = tuple(selected)
    result.require_submittable(selected, orientation_choices=orientation_choices)
    rows = {row.match: row for row in previews}
    chosen = [rows[m] for m in selected]
    if any(not row.can_select for row in chosen):
        raise TemplateValidationError("选中项包含重复、未确认方向或不可添加的注释")
    if len({row.key for row in chosen}) != len(chosen):
        raise TemplateValidationError("同一注释的候选冲突，只能选择一个")
    return tuple(chosen)


def build_annotation_batch(record, result, selected, *, orientation_choices=None, project_id, sequence_version):
    previews = preview_annotations(record, result, orientation_choices=orientation_choices)
    chosen = validate_annotation_selection(result, selected, previews, orientation_choices=orientation_choices)
    after = deepcopy(record)
    # Preserve the identities used by selections; none of these old objects is edited.
    after.features = list(record.features)
    added = []
    for row in chosen:
        template = result.library.get(row.match.template_id)
        provenance = {"template": template.as_dict(), "library_schema": 1,
                      "library_revision": result.library.library_revision, "library_sha256": result.library_sha256,
                      "algorithm": "exact_dna_v1", "target_project_id": project_id,
                      "target_version": sequence_version, "target_sha256": result.target_sha256,
                      "match_strand": row.match.match_strand, "annotation_strand": row.location.strand,
                      "context": json.loads(result.context_json)}
        qualifiers = qualifiers_dict(template.qualifiers)
        qualifiers.update({"label": [template.name], "sgene_annotation_review": ["template_match_requires_review"],
                           "sgene_template_source": [json.dumps(provenance, ensure_ascii=False, sort_keys=True)]})
        if template.feature_type == "CDS":
            qualifiers.update({"pseudo": [""], "sgene_frame_review": ["template_match_requires_review"]})
        feature = SeqFeature(deepcopy(row.location), type=template.feature_type, id=str(uuid4()), qualifiers=qualifiers)
        added.append(feature)
    after.features.extend(added)
    return AnnotationBatch(after, tuple(added), sum(not row.can_select for row in previews))
