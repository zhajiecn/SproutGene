"""Atomic length-changing DNA edits; exact biological parts, historical stale objects."""
from copy import deepcopy
from dataclasses import replace
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, ExactPosition, FeatureLocation
from sproutgene.core.design_workspace import SourceSegment
from sproutgene.core.fish_sources import source_mapping_matches_sequence
from sproutgene.core.molecule_transform import TransformResult, _binding_matches


def surviving_parts(start, end, strand, child):
    """Intersect one old exact interval with copied provenance, in biological order."""
    parts = []
    for segment in child.source_segments:
        if segment.source is None:
            continue
        a, b = max(start, segment.source.start), min(end, segment.source.end)
        if a < b:
            offset = segment.target.start - segment.source.start
            parts.append((a + offset, b + offset, strand))
    return parts[::-1] if strand == -1 else parts


def _source_unchanged(start, end, operation, n):
    if operation.kind == 'insert':
        return not start < operation.start < end
    removed = [(operation.start, min(operation.end, n))]
    if operation.end > n:
        removed.append((0, operation.end % n))
    return not any(max(start, a) < min(end, b) for a, b in removed)


def _source_parts_unchanged(parts, operation, n):
    if not all(_source_unchanged(s.start0,s.end0,operation,n) for s in parts):
        return False
    if operation.kind == 'insert':
        # A split at a prior origin must not hide an insertion inside a transcript.
        for a,b in zip(parts,parts[1:]):
            boundary_a = a.end0 if a.strand==1 else a.start0
            boundary_b = b.start0 if b.strand==1 else b.end0
            if boundary_a % n == boundary_b % n == operation.start:
                return False
    return True


def _intervals(start, end, n):
    return [(start, min(end, n))] + ([(0, end % n)] if end > n else [])


def map_edit_selection(selection, child, old_length):
    if selection is None:
        return None
    start, end = selection
    if not 0 <= start < old_length or not 0 < end-start <= old_length:
        raise ValueError('选区坐标无效')
    parts = [part for a,b in _intervals(start,end,old_length)
             for part in surviving_parts(a,b,1,child)]
    if not parts:
        return None
    first, last = parts[0][0], parts[-1][1]
    if last <= first:
        last += len(child.sequence)
    return first, last


def edit_molecule(record, project, workspace, operation):
    if operation.kind not in ('insert', 'delete', 'replace'):
        raise ValueError('仅支持插入、删除和替换')
    if str(record.seq).upper() != project.current.sequence.upper():
        raise ValueError('序列与项目版本不一致')
    n = len(record)
    child = project.apply(operation).project
    m = len(child.current.sequence)
    after = deepcopy(record)
    after.letter_annotations.clear()
    after.seq = Seq(child.current.sequence)
    inserted_bases = any(s.source is None for s in child.current.source_segments)
    # Unknown quality of inserted bases cannot be invented. Deletions keep exact values.
    for key, values in record.letter_annotations.items():
        if not inserted_bases:
            after.letter_annotations[key] = (values[operation.end % n:operation.start] if operation.end > n
                                             else values[:operation.start] + values[operation.end:])
    warnings = []
    if inserted_bases and record.letter_annotations:
        warnings.append('新增碱基无质量数据，当前版本已清除逐碱基质量；撤销可恢复')
    features, indices = [], []
    for index, feature in enumerate(record.features):
        f = deepcopy(feature)
        if f.location is None:
            features.append(f)
            indices.append(index)
            continue
        parts, touched = [], False
        for part in f.location.parts:
            if (type(part.start) is not ExactPosition or type(part.end) is not ExactPosition
                    or part.ref is not None or part.ref_db is not None):
                raise ValueError('特征含模糊或远程坐标，不能可靠迁移')
            a,b,d = int(part.start), int(part.end), part.strand
            if not 0 <= a < b <= n:
                raise ValueError('特征坐标超出分子范围')
            changed = not _source_unchanged(a,b,operation,n)
            touched |= changed
            mapped = surviving_parts(a,b,d,child.current)
            if operation.kind == 'insert' and changed:
                # Include inserted bases only inside this original biological part.
                mapped = [(min(p[0] for p in mapped), max(p[1] for p in mapped), d)]
            if (operation.kind == 'replace' and a < operation.start < operation.end < b
                    and operation.end <= n and mapped):
                # Only a single original part containing both flanks includes new bases.
                mapped = [(min(p[0] for p in mapped), max(p[1] for p in mapped), d)]
            parts.extend(FeatureLocation(s,e,strand=strand) for s,e,strand in mapped)
        if not parts:
            warnings.append(f"特征 {f.qualifiers.get('label',[f.type])[0]} 已完整删除（撤销可恢复）")
            continue
        f.location = parts[0] if len(parts)==1 else CompoundLocation(parts,operator=getattr(feature.location,'operator','join'))
        if touched:
            f.qualifiers['sgene_edit_status'] = ['stale']
            note = f.qualifiers.get('note', [])
            f.qualifiers['note'] = ([note] if isinstance(note, str) else list(note)) + ['序列编辑后需复核生物学含义']
            if f.type == 'CDS':
                before_length = len(feature.location)
                delta = len(f.location)-before_length
                f.qualifiers.pop('translation',None)
                if 'codon_start' in f.qualifiers:
                    f.qualifiers['sgene_previous_codon_start'] = f.qualifiers.pop('codon_start')
                f.qualifiers['pseudo'] = ['']
                f.qualifiers['sgene_frame_review'] = ['frameshift' if delta % 3 else 'in_frame_requires_review']
                warnings.append(f'CDS 长度变化 {delta:+d} nt；旧翻译/阅读框已失效，需复核')
        elif feature.location.strand in (-1,1) and feature.extract(record.seq) != f.extract(after.seq):
            raise ValueError('未受影响特征的生物学序列校验失败')
        features.append(f)
        indices.append(index)
    after.features = features
    primers = []
    circular = child.current.topology == 'circular'
    for primer in workspace.primers:
        spans = _intervals(primer.start0,primer.end0,n) if _binding_matches(primer,project.current.sequence,circular) else []
        good = (primer.status=='current' and primer.source_version==project.current.version_id and spans
                and all(_source_unchanged(a,b,operation,n) for a,b in spans)
                # The origin boundary can be internal to an unwrapped footprint.
                and not (operation.kind=='insert' and operation.start==0 and primer.end0>n))
        updated = primer
        if good:
            coords = map_edit_selection((primer.start0,primer.end0), child.current,n)
            updated = replace(primer,start0=coords[0],end0=coords[1],source_version=child.current.version_id)
            good = _binding_matches(updated,child.current.sequence,circular)
        if not good:
            updated = replace(primer,status='stale')
            warnings.append(f'引物 {primer.name} 保留历史结合坐标，已失效')
        primers.append(updated)
    targets, stale = [], set()
    for target in workspace.fish_targets:
        if not target.source_mapping:
            targets.append(target)
            continue
        good = (all(s.source_id==project.project_id for s in target.source_mapping)
                and _source_parts_unchanged(target.source_mapping,operation,n)
                and source_mapping_matches_sequence(target,project.current.sequence,project.current.version_id))
        updated = target
        if good:
            parts = tuple(SourceSegment(s,e,d,project.project_id,child.current.version_id)
                          for part in target.source_mapping
                          for s,e,d in surviving_parts(part.start0,part.end0,part.strand,child.current))
            updated = replace(target,source_mapping=parts)
            good = source_mapping_matches_sequence(updated,child.current.sequence,child.current.version_id)
        if not good:
            updated = target
            stale.add(target.target_id)
            warnings.append(f'FISH 靶标 {target.name} 保留原转录本及历史来源；来源失效，需重新提取设计')
        targets.append(updated)
    runs = tuple(replace(run,status='stale',candidates=tuple(replace(c,status='stale') for c in run.candidates),
                         specificity_results=tuple(replace(r,status='stale') for r in run.specificity_results),
                         probe_sets=tuple(replace(s,status='stale') for s in run.probe_sets),
                         log=run.log+('序列插删：来源失效，需重新提取设计',)) if run.target_id in stale else run
                 for run in workspace.probe_runs)
    return TransformResult(after,child,replace(workspace,primers=tuple(primers),fish_targets=tuple(targets),probe_runs=runs),tuple(warnings),tuple(indices))
