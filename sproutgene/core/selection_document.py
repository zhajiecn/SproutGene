"""Independent selected DNA documents with explicit, sequence-checked provenance."""
from copy import deepcopy
from dataclasses import replace
from hashlib import sha256
from uuid import uuid4
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, ExactPosition
from sproutgene.core.project_model import (SequenceProject, EditOperation, SourceSegment,
                                          OrderedRange)
from sproutgene.core.design_workspace import SourceSegment as FishSourceSegment
from sproutgene.core.molecule_transform import TransformResult, _binding_matches
from sproutgene.core.fish_sources import source_mapping_matches_sequence
from sproutgene.core.selection_copy import SequenceSelection

PROVENANCE_KEY = 'sproutgene_selection_source'
MODEL = 'selected-dna-v1'


def mapped_parts(start, end, strand, segments):
    """Keep source biological order; each segment's direction changes the child strand."""
    found = []
    for segment in segments:
        a, b = max(start, segment.source.start), min(end, segment.source.end)
        if a >= b:
            continue
        if segment.direction == 1:
            s, e = segment.target.start+a-segment.source.start, segment.target.start+b-segment.source.start
        else:
            s, e = segment.target.end-(b-segment.source.start), segment.target.end-(a-segment.source.start)
        found.append((a, (s, e, strand*segment.direction if strand else strand)))
    return [item for _, item in sorted(found, key=lambda item:item[0], reverse=strand == -1)]


def _footprint(parts, length, circular):
    merged = []
    for a, b, _ in sorted(parts):
        if merged and merged[-1][1] == a:
            merged[-1] = (merged[-1][0], b)
        else:
            merged.append((a, b))
    if len(merged) == 1:
        return merged[0]
    if circular and len(merged) == 2 and merged[0][0] == 0 and merged[-1][1] == length:
        return merged[-1][0], length+merged[0][1]
    return None


def _stale_run(run, reason):
    return replace(run, status='stale', candidates=tuple(replace(c,status='stale') for c in run.candidates),
                   specificity_results=tuple(replace(r,status='stale') for r in run.specificity_results),
                   probe_sets=tuple(replace(s,status='stale') for s in run.probe_sets), log=run.log+(reason,))


def document_from_selection(record, project, workspace, start, end, *, name, reverse=False,
                            topology='linear', source_file=''):
    if str(record.seq).upper() != project.current.sequence.upper():
        raise ValueError('序列与项目版本不一致')
    n = len(record)
    selection = SequenceSelection(start,end,n,str(record.seq))
    if end != selection.end or (project.current.topology == 'linear' and end > n):
        raise ValueError('选区坐标无效；跨原点仅适用于环状 DNA')
    if topology not in ('linear','circular') or (topology == 'circular' and
            (selection.length != n or project.current.topology != 'circular')):
        raise ValueError('仅完整环状源分子的整圈选区可保留环状拓扑')
    name = name.strip()
    if not name:
        raise ValueError('新项目名称不能为空')
    sequence = selection.sequence_5_to_3
    if reverse:
        sequence = str(Seq(sequence).reverse_complement())
    child = SequenceProject.create('selection-'+uuid4().hex,sequence,topology, preserve_case=True)
    segments, offset = [], 0
    for a,b in selection.ranges:
        size = b-a
        ts,te = ((selection.length-offset-size,selection.length-offset) if reverse else (offset,offset+size))
        segments.append(SourceSegment(OrderedRange(ts,te),project.current.version_id,
                                      OrderedRange(a,b),-1 if reverse else 1,0,'copied'))
        offset += size
    segments = tuple(replace(s,order=i) for i,s in enumerate(sorted(segments,key=lambda s:s.target.start)))
    child = replace(child,current=replace(child.current,parent_version_id=project.current.version_id,
        operation=EditOperation.copy(start,end,0,'从选区新建独立项目'),source_segments=segments))
    after = SeqRecord(Seq(sequence),id=child.project_id,name=name,
                      description=f'选区来源：{record.name}；{selection.coordinate_preview}；'+('反向互补' if reverse else '正向'),
                      annotations={'molecule_type':'DNA','topology':topology})
    warnings, features, audits = [], [], []
    for index,feature in enumerate(record.features):
        if feature.location is None:
            warnings.append(f'特征 #{index+1} 无位置，未推断其片段关联')
            audits.append({'index0':index,'status':'unlocated_not_copied'})
            continue
        parts = []
        for part in feature.location.parts:
            if (type(part.start) is not ExactPosition or type(part.end) is not ExactPosition
                    or part.ref is not None or part.ref_db is not None):
                raise ValueError('特征含模糊或远程坐标，不能可靠裁切')
            a,b = int(part.start),int(part.end)
            if not 0 <= a < b <= n:
                raise ValueError('特征坐标超出源分子范围')
            parts.extend(FeatureLocation(s,e,strand=d) for s,e,d in mapped_parts(a,b,part.strand,segments))
        if not parts:
            audits.append({'index0':index,'status':'outside_selection'})
            continue
        f = deepcopy(feature)
        f.location = parts[0] if len(parts)==1 else CompoundLocation(parts,operator=getattr(feature.location,'operator','join'))
        clipped = len(f.location) != len(feature.location)
        if clipped:
            f.qualifiers['sgene_edit_status'] = ['stale']
            f.qualifiers['sgene_selection_status'] = ['clipped']
            if f.type == 'CDS':
                f.qualifiers.pop('translation',None)
                if 'codon_start' in f.qualifiers:
                    f.qualifiers['sgene_previous_codon_start'] = f.qualifiers.pop('codon_start')
                f.qualifiers['pseudo'] = ['']
                f.qualifiers['sgene_frame_review'] = ['clipped_requires_review']
            warnings.append(f'特征 #{index+1}（{f.type}）已裁切并失效，需复核生物学含义')
        elif feature.location.strand in (-1,1) and feature.extract(record.seq) != f.extract(after.seq):
            raise ValueError('完整特征的生物学提取序列不一致')
        features.append(f)
        audits.append({'index0':index,'status':'clipped_stale' if clipped else 'complete'})
    after.features = features
    for key,values in record.letter_annotations.items():
        sliced = [value for a,b in selection.ranges for value in values[a:b]]
        after.letter_annotations[key] = sliced[::-1] if reverse else sliced
    primers = []
    for primer in workspace.primers:
        spans = ((primer.start0,min(primer.end0,n)),)+(((0,primer.end0%n),) if primer.end0>n else ())
        parts = [p for a,b in spans for p in mapped_parts(a,b,1,segments)]
        good = (primer.status=='current' and primer.source_version==project.current.version_id
                and _binding_matches(primer,project.current.sequence,project.current.topology=='circular')
                and sum(e-s for s,e,_ in parts)==primer.end0-primer.start0)
        coordinates = _footprint(parts,len(after),topology=='circular') if good else None
        updated = replace(primer,status='stale')
        if coordinates:
            updated = replace(primer,start0=coordinates[0],end0=coordinates[1],
                              direction=-primer.direction if reverse else primer.direction,
                              source_version=child.current.version_id)
            if not _binding_matches(updated,sequence,topology=='circular'):
                updated = replace(primer,status='stale')
        if updated.status=='stale':
            warnings.append(f'引物 {primer.name} 未完整可靠包含，保留历史结合坐标并失效')
        primers.append(updated)
    targets = []
    for target in workspace.fish_targets:
        updated = target
        if target.source_mapping:
            parts = tuple(FishSourceSegment(s,e,d,child.project_id,child.current.version_id)
                          for p in target.source_mapping for s,e,d in mapped_parts(p.start0,p.end0,p.strand,segments))
            good = (all(p.source_id==project.project_id for p in target.source_mapping)
                    and source_mapping_matches_sequence(target,project.current.sequence,project.current.version_id)
                    and sum(p.end0-p.start0 for p in parts)==len(target.target_sequence))
            if good:
                try:
                    candidate = replace(target,source_mapping=parts)
                    if source_mapping_matches_sequence(candidate,sequence,child.current.version_id):
                        updated = candidate
                except ValueError:
                    pass
            if updated is target:
                warnings.append(f'FISH 靶标 {target.name} 无法可靠包含，保留原转录本及历史来源并失效')
        targets.append(updated)
    runs = tuple(_stale_run(run,'选区建立独立分子：历史设计运行需重新核验') for run in workspace.probe_runs)
    if runs:
        warnings.append('全部历史探针运行已标记 stale；不得继承新分子的计算筛查结论')
    after.annotations[PROVENANCE_KEY] = {'schema':1,'model':MODEL,'source_file':source_file or '',
        'source_project_id':project.project_id,'source_version':project.current.version_id,
        'source_record_id':record.id,'source_name':record.name,'source_length':n,
        'source_sha256':sha256(project.current.sequence.encode()).hexdigest(),
        'child_sha256':sha256(sequence.encode()).hexdigest(),
        'source_topology':project.current.topology,'ranges0':[list(r) for r in selection.ranges],
        'reverse_complement':bool(reverse),'child_topology':topology,'features':audits,'warnings':warnings}
    return TransformResult(after,child,replace(workspace,primers=tuple(primers),fish_targets=tuple(targets),probe_runs=runs),tuple(warnings))


def provenance_summary(record):
    data=record.annotations.get(PROVENANCE_KEY)
    if data is None:return ''
    if not isinstance(data,dict) or data.get('schema')!=1 or data.get('model')!=MODEL:
        return '选区来源记录版本无效；未推断来源坐标。'
    try:
        ranges=data['ranges0'];n=data['source_length']
        if (not isinstance(ranges,list) or not ranges or type(n) is not int or n<=0
                or any(not isinstance(r,list) or len(r)!=2 or any(type(v) is not int for v in r)
                       or not 0<=r[0]<r[1]<=n for r in ranges)
                or not isinstance(data.get('warnings'),list)
                or any(not isinstance(w,str) for w in data['warnings'])):
            raise ValueError('来源结构无效')
        coordinates=' / '.join(f'{a+1}–{b}' for a,b in ranges)
    except (KeyError,TypeError,ValueError):
        return '选区来源记录无效；未推断来源坐标。'
    historical = sha256(str(record.seq).upper().encode()).hexdigest()!=data.get('child_sha256')
    return (f"选区新建来源（{'历史来源，当前序列已编辑' if historical else '创建时来源'}）：\n"
            f"{data.get('source_name','')}；{data.get('source_version','')}；{coordinates}；"
            f"{'反向互补' if data.get('reverse_complement') else '正向'}\n"
            f"来源文件：{data.get('source_file') or '未保存源项目'}\n"+'；'.join(data.get('warnings',[])))
