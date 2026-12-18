"""G4 global DNA transformations with sequence-verified annotation migration.

Bio feature parts and FISH source parts are in biological extraction order;
project OrderedLocation uses concatenation followed by reverse complement.
Keep these conventions separate, and stage everything before committing to UI.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, replace

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, ExactPosition, FeatureLocation

from sproutgene.core.design_workspace import SourceSegment
from sproutgene.core.fish_sources import source_mapping_matches_sequence


def map_interval(start, end, strand, length, operation):
    """Return exact parts in biological order, including a split at new origin."""
    if not 0 <= start < end <= length:
        raise ValueError("来源坐标超出分子范围")
    if operation.kind == "reverse_complement":
        return [(length - end, length - start, -strand if strand else strand)]
    offset = operation.start
    boundaries = sorted({start, end} | ({offset} if start < offset < end else set()))
    parts = [(s - offset if s >= offset else s + length - offset,
              e - offset if s >= offset else e + length - offset, strand)
             for s, e in zip(boundaries, boundaries[1:])]
    return parts[::-1] if strand == -1 else parts


def map_selection(selection, length, operation):
    if selection is None:
        return None
    start, end = selection
    span = end - start
    if not 0 <= start < length or not 0 < span <= length:
        raise ValueError("选区坐标无效")
    new_start = ((start - operation.start) % length if operation.kind == "rotate"
                 else (length - end) % length)
    return new_start, new_start + span


def _migrate_feature(feature, before, after, operation):
    migrated = deepcopy(feature)
    if feature.location is None:
        return migrated
    parts = []
    for part in feature.location.parts:
        if (type(part.start) is not ExactPosition or type(part.end) is not ExactPosition
                or part.ref is not None or part.ref_db is not None):
            raise ValueError("特征含模糊或远程坐标，不能可靠迁移；请先核对注释")
        parts.extend(FeatureLocation(s, e, strand=d) for s, e, d in
                     map_interval(int(part.start), int(part.end), part.strand,
                                  len(before), operation))
    migrated.location = (parts[0] if len(parts) == 1 else
                         CompoundLocation(parts, operator=getattr(feature.location, "operator", "join")))
    # For unstranded annotations RC changes the observed sequence by definition.
    if feature.location.strand in (-1, 1) and feature.extract(before.seq) != migrated.extract(after.seq):
        raise ValueError("特征迁移后的生物学序列不一致，拒绝操作")
    return migrated


def _binding_matches(primer, sequence, circular):
    n = len(sequence)
    if not (0 <= primer.start0 < n and 0 < primer.end0 - primer.start0 <= n):
        return False
    if not circular and primer.end0 > n:
        return False
    footprint = (sequence * 2 if circular else sequence)[primer.start0:primer.end0]
    if primer.direction == -1:
        footprint = str(Seq(footprint).reverse_complement())
    # 5' tails are allowed; the binding portion must equal the oligo's suffix.
    return primer.sequence_5to3.upper().endswith(footprint.upper())


@dataclass(frozen=True)
class TransformResult:
    record: object
    project: object
    workspace: object
    warnings: tuple[str, ...]
    feature_indices: tuple[int, ...] | None = None


def transform_molecule(record, project, workspace, operation):
    if operation.kind not in ("rotate", "reverse_complement"):
        raise ValueError("仅支持设置原点和全分子反向互补")
    if str(record.seq).upper() != project.current.sequence.upper():
        raise ValueError("序列与项目版本不一致")
    staged = project.apply(operation)
    if not staged.accepted:
        raise ValueError("；".join(staged.errors))
    child = staged.project
    n = len(record)
    after = deepcopy(record)
    after.seq = Seq(child.current.sequence)
    for key, values in record.letter_annotations.items():
        after.letter_annotations[key] = (values[operation.start:] + values[:operation.start]
                                          if operation.kind == "rotate" else values[::-1])
    after.features = [_migrate_feature(f, record, after, operation) for f in record.features]
    warnings, primers, targets, stale_targets = [], [], [], set()
    circular = child.current.topology == "circular"
    for primer in workspace.primers:
        if (primer.status == "current" and primer.source_version == project.current.version_id
                and _binding_matches(primer, project.current.sequence, circular)):
            start, end = map_selection((primer.start0, primer.end0), n, operation)
            updated = replace(primer, start0=start, end0=end,
                              direction=-primer.direction if operation.kind == "reverse_complement" else primer.direction,
                              source_version=child.current.version_id)
            if not _binding_matches(updated, child.current.sequence, circular):
                raise ValueError("引物结合序列迁移校验失败")
            primers.append(updated)
        else:
            primers.append(replace(primer, status="stale"))
            warnings.append(f"引物 {primer.name} 无法可靠迁移，已标记 stale")
    for target in workspace.fish_targets:
        if not target.source_mapping:
            targets.append(target)
            continue
        if (any(s.source_id != project.project_id for s in target.source_mapping) or
                not source_mapping_matches_sequence(target, project.current.sequence, project.current.version_id)):
            targets.append(target)
            stale_targets.add(target.target_id)
            warnings.append(f"FISH 靶标 {target.name} 来源不可验证，保留原映射并标记失效")
            continue
        parts = tuple(SourceSegment(s, e, d, project.project_id, child.current.version_id)
                      for part in target.source_mapping
                      for s, e, d in map_interval(part.start0, part.end0, part.strand, n, operation))
        updated = replace(target, source_mapping=parts)
        if not source_mapping_matches_sequence(updated, child.current.sequence, child.current.version_id):
            raise ValueError("FISH 转录本迁移后序列不一致，拒绝操作")
        targets.append(updated)
    runs = tuple(replace(run, status="stale",
                         candidates=tuple(replace(c, status="stale") for c in run.candidates),
                         specificity_results=tuple(replace(s, status="stale") for s in run.specificity_results),
                         probe_sets=tuple(replace(s, status="stale") for s in run.probe_sets),
                         log=run.log + ("全分子变换：来源映射不可可靠迁移",))
                 if run.target_id in stale_targets else run for run in workspace.probe_runs)
    return TransformResult(after, child, replace(workspace, primers=tuple(primers),
                                                fish_targets=tuple(targets), probe_runs=runs), tuple(warnings))
