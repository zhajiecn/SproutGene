"""Precise annotation editing; biological order is explicit and never silently sorted."""
from copy import deepcopy
from dataclasses import dataclass, replace
from Bio.SeqFeature import FeatureLocation, CompoundLocation, ExactPosition


@dataclass(frozen=True)
class SegmentRow:
    start1: int
    end1: int


def rows_from_feature(feature):
    location=feature.location
    if location is None or getattr(location,'operator','join')!='join':
        raise ValueError('仅支持有位置的精确本地 join 注释')
    parts=list(location.parts)
    if location.strand not in (1,-1,None) or any(p.strand!=location.strand for p in parts):
        raise ValueError('混合链注释不能可靠编辑')
    for part in parts:
        if type(part.start) is not ExactPosition or type(part.end) is not ExactPosition or part.ref is not None or part.ref_db is not None:
            raise ValueError('模糊或远程坐标不能猜测转换')
    return [SegmentRow(int(p.start)+1,int(p.end)) for p in parts]


def make_location(rows, strand, length, circular=False):
    if not rows or strand not in (1,-1,None) or type(strand) is bool:
        raise ValueError('至少保留一个分段，且链方向必须有效')
    parts=[]
    for row in rows:
        if type(row.start1) is not int or type(row.end1) is not int or not 1<=row.start1<=length or not 1<=row.end1<=length:
            raise ValueError('坐标必须是范围内的整数（1-based，包含端点）')
        if row.start1<=row.end1:
            intervals=[(row.start1-1,row.end1)]
        elif circular:
            intervals=[(row.start1-1,length),(0,row.end1)]
            if strand==-1: intervals.reverse()
        else:
            raise ValueError('起点大于终点仅允许环状跨原点区间')
        parts.extend(FeatureLocation(a,b,strand=strand) for a,b in intervals)
    physical=sorted(parts,key=lambda p:int(p.start))
    if any(a.end>b.start for a,b in zip(physical,physical[1:])):
        raise ValueError('分段重复或相交，不允许重复计入碱基')
    ordered=sorted(parts,key=lambda p:int(p.start),reverse=strand==-1)
    starts=[int(p.start) for p in parts]; expected=[int(p.start) for p in ordered]
    valid=starts==expected if not circular else any(starts==expected[i:]+expected[:i] for i in range(len(expected)))
    if not valid:
        raise ValueError('列表未按链方向的生物学顺序排列，或绕行超过一圈；请调整分段顺序')
    return parts[0] if len(parts)==1 else CompoundLocation(parts,operator='join')


def merge_rows(first,second,strand,length,circular=False):
    a=make_location([first],strand,length,circular);b=make_location([second],strand,length,circular)
    make_location([first,second],strand,length,circular)
    ap,bp=list(a.parts),list(b.parts)
    if strand==-1:
        adjacent=ap[-1].start==bp[0].end or (circular and ap[-1].start==0 and bp[0].end==length)
        merged=SegmentRow(second.start1,first.end1)
    else:
        adjacent=ap[-1].end==bp[0].start or (circular and ap[-1].end==length and bp[0].start==0)
        merged=SegmentRow(first.start1,second.end1)
    if not adjacent:raise ValueError('仅能合并物理相邻且无间隙的分段，不自动填入间隔')
    location=make_location([merged],strand,length,circular)
    if len(location)!=len(a)+len(b):raise ValueError('合并结果长度不一致')
    return merged


@dataclass(frozen=True)
class FeatureEditResult:
    record: object
    workspace: object
    feature_index: int
    warnings: tuple
    changed: bool


def edit_feature_annotation(record,project,workspace,index,edited):
    if type(index) is not int or not 0<=index<len(record.features):raise ValueError('特征不属于当前文档')
    old=record.features[index]
    rows_from_feature(old)
    rows=rows_from_feature(edited)
    make_location(rows,edited.location.strand,len(record),project.current.topology=='circular')
    if str(record.seq).upper()!=project.current.sequence.upper():raise ValueError('序列与项目版本不一致')
    if old==edited:return FeatureEditResult(record,workspace,index,(),False)
    structural=old.location!=edited.location or old.type!=edited.type
    after=deepcopy(record); feature=deepcopy(edited);warnings=[];targets=workspace.fish_targets;runs=workspace.probe_runs
    if structural:
        feature.qualifiers['sgene_edit_status']=['stale']
        feature.qualifiers['sgene_annotation_review']=['segments_or_strand_changed_requires_review']
        warnings.append('注释位置/链或类型已变更，需复核生物学含义；DNA 序列与版本保持不变')
        if old.type=='CDS' or feature.type=='CDS':
            feature.qualifiers.pop('translation',None)
            if 'codon_start' in feature.qualifiers:feature.qualifiers['sgene_previous_codon_start']=feature.qualifiers.pop('codon_start')
            feature.qualifiers['pseudo']=['']
            feature.qualifiers['sgene_frame_review']=['annotation_changed_requires_review']
            warnings.append('CDS 旧翻译/阅读框已失效；新提取序列的三框诊断仅供复核')
        impacted=set();new_targets=[]
        for target in targets:
            linked=(target.source_kind=='feature_extract' and target.source_mapping and any(
                s.source_id==project.project_id and s.source_version==project.current.version_id and any(
                    s.start0<int(p.end) and int(p.start)<s.end0 for p in old.location.parts) for s in target.source_mapping))
            if linked:
                reason='特征注释已编辑；缺少稳定特征 ID，按原区域保守关联。原 RNA/映射保留，请重新提取核对。'
                target=replace(target,source_status='stale',source_review_reason=reason);impacted.add(target.target_id)
                warnings.append(f'FISH 靶标 {target.name} 来源失效；保留原 RNA 与原映射，不自动重写转录本')
            new_targets.append(target)
        targets=tuple(new_targets)
        from sproutgene.core.selection_document import _stale_run
        runs=tuple(_stale_run(run,'关联特征注释已编辑，来源需重新核验') if run.target_id in impacted else run for run in runs)
        warnings.append('引物及独立 RNA/选区来源未变；历史分析页将失效，撤销可恢复')
    after.features[index]=feature
    return FeatureEditResult(after,replace(workspace,fish_targets=targets,probe_runs=runs),index,tuple(warnings),True)


def edit_feature_segments(record,project,workspace,index,rows,strand):
    if type(index) is not int or not 0<=index<len(record.features):raise ValueError('特征不属于当前文档')
    edited=deepcopy(record.features[index])
    rows_from_feature(edited)
    edited.location=make_location(rows,strand,len(record),project.current.topology=='circular')
    return edit_feature_annotation(record,project,workspace,index,edited)
