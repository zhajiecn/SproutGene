"""Conservative, evidence-preserving Sanger consensus (no Qt or reference votes).

Only complete mapping snapshots enter judgement. A completed calculation may
still need review; that state is distinct from an interrupted calculation.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from datetime import datetime, timezone
import json
import time
from typing import Any

from .sanger_consensus_models import (
    Snapshot, MappingRun, CANONICAL, DNA, ConsensusValidationError,
    EvidenceBudgetExceeded, bounded_json_size, digest, frozen_json, identifier,
    incomplete_message, integer, new_id, number, plain, rc, require, sequence, sha, strings, text,
)
from .tasks import TaskCancelled

IUPAC = {frozenset(b): code for b, code in [
    ('A','A'), ('C','C'), ('G','G'), ('T','T'), ('AG','R'), ('CT','Y'),
    ('CG','S'), ('AT','W'), ('GT','K'), ('AC','M'), ('CGT','B'),
    ('AGT','D'), ('ACT','H'), ('ACG','V'), ('ACGT','N')]}
STATES = frozenset(('uncovered', 'deletion_only', 'single_high_quality',
    'bidirectional_support', 'same_direction_support', 'high_quality_conflict',
    'unresolved_quality_conflict', 'quality_unknown', 'low_quality_only',
    'mixed_peak_only', 'ambiguous_only'))


def _hash(value):
    return digest(json.dumps(plain(value), ensure_ascii=False, sort_keys=True,
                             separators=(',', ':'), allow_nan=False).encode('utf-8'))


@dataclass(frozen=True)
class ConsensusParameters(Snapshot):
    quality_cutoff: int = 20
    mixed_peak_ratio: float = .35
    max_auto_indel: int = 25
    max_columns: int = 20000
    timeout_seconds: float = 120
    max_evidence_bytes: int = 64*1024*1024
    profile: str = 'conservative-sanger-v1'

    def __post_init__(self):
        integer(self.quality_cutoff, 'quality_cutoff', 0, 255)
        number(self.mixed_peak_ratio, 'mixed_peak_ratio', 0)
        require(0 < self.mixed_peak_ratio <= 1, '峰比必须在 (0,1]')
        integer(self.max_auto_indel, 'max_auto_indel', 1, 25)
        integer(self.max_columns, 'max_columns', 1)
        number(self.timeout_seconds, 'timeout_seconds', 0)
        integer(self.max_evidence_bytes, 'max_evidence_bytes', 1)
        require(self.profile == 'conservative-sanger-v1', '未知共识 profile')


@dataclass(frozen=True)
class Observation(Snapshot):
    source_id: str
    read_id: str
    candidate_id: str
    raw_index: int | None
    raw_base: str
    base: str
    quality: int | None
    strand: int
    peak_sample: int | None = None
    mixed: bool = False
    manual_placement: bool = False

    def __post_init__(self):
        for key in ('source_id', 'read_id', 'candidate_id'):
            identifier(getattr(self, key), key)
        require(type(self.strand) is int and self.strand in (-1,1), '证据方向错误')
        require(type(self.mixed) is bool and type(self.manual_placement) is bool, '证据标记错误')
        if self.raw_index is None:
            require(self.base == self.raw_base == '-' and self.quality is None and
                    self.peak_sample is None and not self.mixed, 'gap 不得虚构碱基/质量/峰')
        else:
            integer(self.raw_index, 'raw_index')
            require(self.raw_base in DNA and len(self.raw_base)==1 and
                    self.base == (self.raw_base if self.strand==1 else rc(self.raw_base)),
                    '原始碱基与方向不符')
            if self.quality is not None:
                integer(self.quality, 'quality', 0, 255)
            if self.peak_sample is not None:
                integer(self.peak_sample, 'peak_sample')

    def eligible(self, parameters):
        return self.base in CANONICAL and not self.mixed and self.quality is not None and self.quality >= parameters.quality_cutoff

    @property
    def informative(self):
        return self.base in CANONICAL and not self.mixed


@dataclass(frozen=True)
class ColumnEvidence(Snapshot):
    reference0: int
    reference_base: str
    observations: tuple[Observation, ...]
    automatic_base: str
    automatic_state: str
    base: str
    state: str
    total_coverage: int
    qualified_coverage: int
    forward_coverage: int
    reverse_coverage: int
    qualified_forward: int
    qualified_reverse: int
    deletion_coverage: int
    flags: tuple[str, ...]

    def __post_init__(self):
        integer(self.reference0, 'reference0')
        require(self.reference_base in DNA and len(self.reference_base)==1, '参考背景碱基错误')
        require(type(self.observations) is tuple and all(isinstance(x, Observation) for x in self.observations), '列证据错误')
        require(self.automatic_state in STATES and self.state in STATES | {'manual_reviewed','manual_reference_fill'}, '列状态错误')
        require(self.automatic_base in DNA and len(self.automatic_base)==1 and self.base in DNA and len(self.base)==1, '共识碱基错误')
        for key in ('total_coverage','qualified_coverage','forward_coverage','reverse_coverage',
                    'qualified_forward','qualified_reverse','deletion_coverage'):
            integer(getattr(self,key), key)
        strings(self.flags, 'column.flags')

    @property
    def automatically_confirmed(self):
        return self.state == 'bidirectional_support' and not self.flags


def judge_column(reference0, reference_base, observations, parameters=None):
    """Raw evidence retained; each source contributes at most one vote."""
    p = parameters or ConsensusParameters()
    observations = tuple(observations)
    unique = {}
    for o in observations:
        require(isinstance(o, Observation), '列证据类型错误')
        previous = unique.setdefault(o.source_id, o)
        require((previous.base,previous.quality,previous.mixed) == (o.base,o.quality,o.mixed),
                '同一来源同列矛盾，必须重新定位或排除')
    votes = tuple(unique.values())
    paired = tuple(o for o in votes if o.raw_index is not None)
    high = tuple(o for o in paired if o.eligible(p))
    unknown = tuple(o for o in paired if o.informative and o.quality is None)
    hs, us = {o.base for o in high}, {o.base for o in unknown}
    flags = set()
    if any(o.manual_placement for o in votes): flags.add('manual_placement')
    if unknown: flags.add('quality_missing')
    if any(o.mixed for o in paired): flags.add('mixed_peak')
    if any(o.quality is not None and o.quality < p.quality_cutoff for o in paired): flags.add('low_quality')
    if any(o.base not in CANONICAL for o in paired): flags.add('ambiguous_read_base')
    if not paired:
        base, state = 'N', 'deletion_only' if votes else 'uncovered'
    elif len(hs)>1:
        base, state = IUPAC[frozenset(hs)], 'high_quality_conflict'
    elif unknown and len(hs | us)>1:
        base, state = IUPAC[frozenset(hs | us)], 'unresolved_quality_conflict'
    elif high:
        base = next(iter(hs))
        state = ('single_high_quality' if len(high)==1 else
                 'bidirectional_support' if {o.strand for o in high}=={-1,1} else 'same_direction_support')
    elif unknown:
        base, state = next(iter(us)), 'quality_unknown'
    elif any(o.mixed and o.base in CANONICAL for o in paired):
        base, state = 'N', 'mixed_peak_only'
    elif any(o.base in CANONICAL for o in paired):
        base, state = 'N', 'low_quality_only'
    else:
        base, state = 'N', 'ambiguous_only'
    if any(o.base in CANONICAL and o.base != base and not o.eligible(p) for o in paired):
        flags.add('nonqualified_disagreement')
    if any(o.raw_index is None for o in votes): flags.add('deletion_evidence')
    final = 'manual_reviewed' if 'manual_placement' in flags else state
    return ColumnEvidence(reference0,reference_base,observations,base,state,base,final,
        len(votes),len(high),sum(o.strand==1 for o in votes),sum(o.strand==-1 for o in votes),
        sum(o.strand==1 for o in high),sum(o.strand==-1 for o in high),
        sum(o.raw_index is None for o in votes),tuple(sorted(flags)))


@dataclass(frozen=True)
class ReviewDecision(Snapshot):
    decision_id: str
    revision: int
    target_kind: str
    target_id: str
    previous: str
    value: str
    reason: str
    timestamp: str
    evidence_sha256: str

    def __post_init__(self):
        identifier(self.decision_id, 'decision_id')
        integer(self.revision, 'decision.revision', 1)
        require(self.target_kind in {'read','column','event'}, '人工决定目标错误')
        for k in ('target_id','previous','value','reason','timestamp'):
            text(getattr(self,k), k)
        sha(self.evidence_sha256, 'decision.evidence_sha256')
        try:
            t = datetime.fromisoformat(self.timestamp)
            require(t.tzinfo is not None and t.utcoffset() is not None, '人工决定时间需时区')
        except ValueError as exc:
            raise ConsensusValidationError('人工决定时间格式错误') from exc


@dataclass(frozen=True)
class IndelEvidence(Snapshot):
    source_id: str
    read_id: str
    strand: int
    inserted: tuple[Observation, ...]
    flanks: tuple[Observation, ...]
    unique_placement: bool

    def __post_init__(self):
        identifier(self.source_id,'event.source_id'); identifier(self.read_id,'event.read_id')
        require(type(self.strand) is int and self.strand in (-1,1), '事件方向错误')
        require(type(self.unique_placement) is bool, '事件定位标记错误')
        for name in ('inserted','flanks'):
            values=getattr(self,name)
            require(type(values) is tuple and all(isinstance(o,Observation) and o.source_id==self.source_id and
                    o.read_id==self.read_id and o.strand==self.strand and o.raw_index is not None for o in values), '事件原始证据归属错误')
        require(len(self.flanks) in (0,1,2), '两侧证据数量错误')

    def eligible(self, p):
        return self.unique_placement and len(self.flanks)==2 and all(o.eligible(p) for o in self.flanks+self.inserted)


@dataclass(frozen=True)
class IndelEvent(Snapshot):
    event_id: str
    kind: str
    start0: int
    span: int
    inserted_sequence: str
    evidence: tuple[IndelEvidence, ...]
    opposing_sources: tuple[str, ...]
    automatic_state: str
    state: str
    flags: tuple[str, ...]

    def __post_init__(self):
        sha(self.event_id,'event_id'); integer(self.start0,'event.start0'); integer(self.span,'event.span')
        require(self.kind in {'insertion','deletion'}, '事件类型错误')
        require((self.kind=='insertion' and self.span==0 and bool(self.inserted_sequence) and set(self.inserted_sequence)<=DNA) or
                (self.kind=='deletion' and self.span>0 and self.inserted_sequence==''), '事件路径错误')
        require(type(self.evidence) is tuple and bool(self.evidence) and all(isinstance(e,IndelEvidence) for e in self.evidence), '事件证据错误')
        require(len({e.source_id for e in self.evidence})==len(self.evidence), '事件重复来源')
        strings(self.opposing_sources,'opposing_sources'); strings(self.flags,'event.flags')
        require(self.automatic_state in {'auto_supported','needs_review'} and
                self.state in {'auto_supported','needs_review','manual_accept','manual_reject','manual_reference_fill'}, '事件状态错误')

    @property
    def accepted(self):
        return self.state in {'auto_supported','manual_accept'}


@dataclass(frozen=True)
class ProductBase(Snapshot):
    reference0: int | None
    insertion_anchor0: int | None
    event_id: str | None
    observations: tuple[Observation, ...]

    def __post_init__(self):
        require((self.reference0 is None) != (self.insertion_anchor0 is None), '产物坐标必须恰为参考或插入')
        integer(self.reference0 if self.reference0 is not None else self.insertion_anchor0,'product.coordinate')
        require((self.event_id is None)==(self.reference0 is not None), '插入来源事件错误')
        if self.event_id is not None: sha(self.event_id,'product.event_id')
        require(type(self.observations) is tuple and all(isinstance(o,Observation) for o in self.observations), '产物原始来源错误')


@dataclass(frozen=True)
class ConsensusProduct(Snapshot):
    project_id: str
    sequence: str
    sequence_sha256: str
    mapping: tuple[ProductBase, ...]
    features: tuple[Any, ...]
    annotation_report: tuple[Any, ...]
    topology: str = 'linear'

    def __post_init__(self):
        identifier(self.project_id,'product.project_id'); sequence(self.sequence,'product.sequence')
        require(self.sequence_sha256==digest(self.sequence) and self.topology=='linear', '产物摘要或拓扑错误')
        require(type(self.mapping) is tuple and len(self.mapping)==len(self.sequence) and all(isinstance(m,ProductBase) for m in self.mapping), '产物长度/坐标映射错误')
        require(type(self.features) is tuple and type(self.annotation_report) is tuple, '产物注释类型错误')
        object.__setattr__(self,'features',frozen_json(self.features))
        object.__setattr__(self,'annotation_report',frozen_json(self.annotation_report))

    @property
    def version_id(self):
        return f'{self.project_id}:0'

    def is_current_project(self, project):
        """History remains readable; changed versions never regain confirmation."""
        return (project.project_id==self.project_id and project.current.version_id==self.version_id and
                project.current.sequence==self.sequence and project.current.topology==self.topology)


@dataclass(frozen=True)
class ConsensusRun(Snapshot):
    run_id: str
    revision: int
    mapping_run: MappingRun
    parameters: ConsensusParameters
    decisions: tuple[ReviewDecision, ...]
    evidence_sha256: str
    columns: tuple[ColumnEvidence, ...]
    events: tuple[IndelEvent, ...]
    product: ConsensusProduct | None
    complete: bool
    status: str
    blockers: tuple[str, ...]
    format: str = 'sproutgene.sanger_consensus'
    schema_version: int = 1
    engine: str = 'sproutgene-conservative-sanger'
    engine_version: str = '1'

    def __post_init__(self):
        identifier(self.run_id,'consensus.run_id'); integer(self.revision,'consensus.revision',1)
        require(isinstance(self.mapping_run,MappingRun) and isinstance(self.parameters,ConsensusParameters), '共识输入错误')
        sha(self.evidence_sha256,'consensus.evidence_sha256')
        require(type(self.decisions) is tuple and all(isinstance(d,ReviewDecision) for d in self.decisions), '人工决定数组错误')
        require(type(self.columns) is tuple and all(isinstance(c,ColumnEvidence) for c in self.columns), '共识列数组错误')
        require(type(self.events) is tuple and all(isinstance(e,IndelEvent) for e in self.events), '事件数组错误')
        strings(self.blockers,'blockers')
        require(type(self.complete) is bool and self.status in {'completed','needs_review','incomplete'}, '共识状态错误')
        require((self.status!='incomplete')==self.complete and (self.status=='completed')==(self.product is not None), '共识完整性/产物状态错误')
        require(self.product is None or isinstance(self.product,ConsensusProduct), '共识产物类型错误')
        require(not self.product or not self.blockers, '有阻塞不得生成产物')
        require(not self.product or self.product.project_id!=self.mapping_run.reference.project_id,'共识产物必须获得独立项目 ID')
        require(self.format=='sproutgene.sanger_consensus' and type(self.schema_version) is int and self.schema_version==1, '共识 schema 错误')
        require(self.engine=='sproutgene-conservative-sanger' and self.engine_version=='1','未知共识引擎版本')

    @property
    def can_save(self):
        return self.complete and self.product is not None and not self.blockers

    @property
    def display_message(self):
        reasons = '；'.join(self.blockers)
        if not self.complete:
            return incomplete_message(reasons)
        return ('待复核：' if not self.can_save else '共识核心产物已生成')+reasons

    @property
    def statistics(self):
        return dict(Counter(c.state for c in self.columns))

    @property
    def coverage_summary(self):
        n=len(self.columns)
        return {'reference_columns':n,
                'covered_columns':sum(c.total_coverage>c.deletion_coverage for c in self.columns),
                'qualified_columns':sum(c.qualified_coverage>0 for c in self.columns),
                'bidirectional_columns':sum(c.automatically_confirmed for c in self.columns),
                'qualified_coverage_fraction':sum(c.qualified_coverage>0 for c in self.columns)/n if n else 0,
                'bidirectional_support_fraction':sum(c.automatically_confirmed for c in self.columns)/n if n else 0,
                'uncovered_columns':sum(c.automatic_state=='uncovered' for c in self.columns),
                'quality_missing_columns':sum('quality_missing' in c.flags for c in self.columns),
                'conflict_columns':sum(c.automatic_state in {'high_quality_conflict','unresolved_quality_conflict'} for c in self.columns),
                'manual_decisions':len(self.decisions),
                'excluded_sources':sum(d.target_kind=='read' and d.value=='exclude' for d in self.decisions)}

    @property
    def full_bidirectional_support(self):
        deleted={i for e in self.events if e.accepted for i in _event_positions(e,len(self.columns))}
        return (self.can_save and not self.decisions and bool(self.columns) and
                all(c.automatically_confirmed for c in self.columns if c.reference0 not in deleted) and
                all(e.state=='auto_supported' for e in self.events))

    def is_current_request(self, mapping, parameters, decisions, context):
        return (self.mapping_run==mapping and self.parameters==parameters and
                self.decisions==tuple(decisions) and mapping.is_current_context(context))

    @classmethod
    def from_dict(cls, value):
        loaded = super().from_dict(value)
        if not loaded.complete:
            require(not loaded.columns and not loaded.events and loaded.product is None and bool(loaded.blockers), '不完整结果不得携带可投票列或产物')
            require(loaded.evidence_sha256==_evidence_hash(loaded.mapping_run,loaded.parameters,loaded.decisions), '不完整输入摘要错误')
            return loaded
        rebuilt = build_consensus(loaded.mapping_run,loaded.parameters,loaded.decisions,
            _run_id=loaded.run_id,_revision=loaded.revision,
            _product_id=loaded.product.project_id if loaded.product else None)
        require(loaded==rebuilt, '共识归档与原始证据/人工决定重算不一致')
        return loaded


def _evidence_hash(mapping, parameters, decisions=()):
    return _hash((mapping,parameters,tuple(d for d in decisions if d.target_kind=='read')))


def make_read_decision(mapping, read_id, value, reason, *, parameters=None, revision=1):
    p=parameters or ConsensusParameters()
    require(mapping.complete,'不完整定位不能人工绕过')
    placement=next((x for x in mapping.placements if x.read_id==read_id),None)
    require(placement is not None,'未知读段')
    require(value=='exclude' or placement.status=='ambiguous' and value in {c.candidate_id for c in placement.candidates}, '只能排除或选择真实完整候选')
    return ReviewDecision(new_id(),revision,'read',read_id,placement.status,value,reason,
        datetime.now(timezone.utc).isoformat(),_evidence_hash(mapping,p))


def make_review_decision(run, kind, target_id, value, reason, *, revision=1):
    require(run.complete,'不完整任务不能人工绕过')
    if kind=='column':
        column=next((c for c in run.columns if str(c.reference0)==str(target_id)),None)
        require(column is not None and value in DNA and len(value)==1,'列人工决定错误')
        previous=column.automatic_base
    else:
        require(kind=='event','未知人工决定类型')
        event=next((e for e in run.events if e.event_id==target_id),None)
        require(event is not None and value in {'accept','reject','reference'},'事件人工决定错误')
        previous=event.automatic_state
    return ReviewDecision(new_id(),revision,kind,str(target_id),previous,value,reason,
        datetime.now(timezone.utc).isoformat(),run.evidence_sha256)


def _observation(read,candidate,col,p,manual=False):
    i=col.raw_index
    if i is None:
        return Observation(read.source_id,read.read_id,candidate.candidate_id,None,'-','-',None,candidate.strand,manual_placement=manual)
    sample=read.trace.peak_locations[i] if read.trace.peak_locations else None
    raw=read.raw_sequence[i]
    mixed=False
    # Only complete, normalized A/C/G/T channels at the original call sample.
    # Reverse reads retain raw channel/call correspondence; no reversed trace copy.
    if read.trace.status=='complete' and raw in CANONICAL:
        called=max(0,read.trace.channels[raw][sample])
        secondary=max(max(0,read.trace.channels[b][sample]) for b in CANONICAL if b!=raw)
        mixed=called<=0 or secondary/called >= p.mixed_peak_ratio
    return Observation(read.source_id,read.read_id,candidate.candidate_id,i,raw,col.query_base,
        None if read.phred is None else read.phred[i],candidate.strand,sample,mixed,manual)


def _repeat_event(ref,kind,start,span,inserted):
    L=len(ref.sequence)
    def base(i):
        return ref.sequence[i%L] if ref.topology=='circular' or 0<=i<L else None
    if kind=='insertion':
        return base(start-1)==inserted[-1] or base(start)==inserted[0]
    return base(start-1)==base(start+span-1) or base(start)==base(start+span)


def _event_positions(event,L):
    return {(event.start0+i)%L for i in range(event.span)} if event.kind=='deletion' else set()


def _migrate_features(ref,columns,events,mapping,check):
    """Exact local geometry only. Biological claims and derived CDS are reviewed."""
    from Bio.SeqFeature import CompoundLocation, FeatureLocation
    from .sgene_format import _deserialize_feature, _serialize_feature
    features,report=[],[]
    lookup={m.reference0:i for i,m in enumerate(mapping) if m.reference0 is not None}
    for index,raw in enumerate(ref.features):
        check()
        try:
            f=_deserialize_feature(plain(raw),index)
            loc=f.location
            require(loc is not None,'缺失坐标')
            parts=list(loc.parts)
            require(not isinstance(loc,CompoundLocation) or loc.operator=='join','非 join 分段')
            require(len({x.strand for x in parts})==1,'混合方向')
            used=set(); newparts=[]; affected=False; changed_length=False
            all_positions=set()
            for part in parts:
                check()
                a,b=int(part.start),int(part.end)
                require(type(part.start).__name__=='ExactPosition' and type(part.end).__name__=='ExactPosition' and
                        not part.ref and not part.ref_db and 0<=a<b<=len(columns),'模糊/外部/越界坐标')
                positions=set(range(a,b)); require(not all_positions & positions,'重叠分段')
                all_positions |= positions
            for part in parts:
                a,b=int(part.start),int(part.end)
                require(type(part.start).__name__=='ExactPosition' and type(part.end).__name__=='ExactPosition' and
                        not part.ref and not part.ref_db and 0<=a<b<=len(columns),'模糊/外部/越界坐标')
                positions=set(range(a,b)); require(not used & positions,'重叠分段'); used |= positions
                retained=[lookup[i] for i in range(a,b) if i in lookup]
                retained += [i for i,m in enumerate(mapping) if m.reference0 is None and
                    a<=m.insertion_anchor0<b and m.insertion_anchor0 in all_positions and
                    (m.insertion_anchor0-1)%len(columns) in all_positions and
                    (m.insertion_anchor0>0 or ref.topology=='circular')]
                require(retained,'分段全部缺失，不能可靠迁移')
                require(max(retained)-min(retained)+1==len(retained),'非连续产物分段')
                newparts.append(FeatureLocation(min(retained),max(retained)+1,strand=part.strand))
                changed_length |= len(retained)!=b-a
                affected |= changed_length or any(columns[i].base!=columns[i].reference_base or
                    columns[i].state not in {'single_high_quality','same_direction_support','bidirectional_support'} or columns[i].flags for i in range(a,b))
                affected |= any(e.accepted and (e.kind=='deletion' and positions & _event_positions(e,len(columns)) or
                    e.kind=='insertion' and a<=e.start0<=b) for e in events)
            f.location=newparts[0] if len(newparts)==1 else CompoundLocation(newparts,'join')
            if affected:
                f.qualifiers['sproutgene_consensus_review']=['测序覆盖、碱基或结构发生变化；需复核']
                if f.type=='CDS':
                    for key in ('translation','codon_start','transl_except','ribosomal_slippage'):
                        f.qualifiers.pop(key,None)
                    f.qualifiers['sproutgene_consensus_cds_review']=['阅读框及蛋白翻译未重新确认']
            features.append(_serialize_feature(f,len(features)))
            report.append({'source_index':index,'status':'review' if affected else 'migrated',
                           'length_changed':changed_length,'reason':''})
        except (ValueError,TypeError,KeyError,AttributeError) as exc:
            report.append({'source_index':index,'status':'skipped','reason':str(exc)})
    return tuple(features),tuple(report)


def build_consensus(mapping, parameters=None, decisions=(), *, cancellation=None, progress=None,
                    _run_id=None, _revision=1, _product_id=None):
    """Pure immutable preview; unresolved placements/indels never produce a product.

    Manual decisions are active decisions for this exact request, not mutable
    overrides. The caller retains old snapshots as command/history evidence.
    """
    require(isinstance(mapping,MappingRun),'定位快照类型错误')
    p=parameters or ConsensusParameters()
    require(isinstance(p,ConsensusParameters),'共识参数类型错误')
    decisions=tuple(decisions)
    require(all(isinstance(d,ReviewDecision) for d in decisions),'人工决定类型错误')
    require(len({(d.target_kind,d.target_id) for d in decisions})==len(decisions),'同一目标存在多个活动决定')
    require(len({d.decision_id for d in decisions})==len(decisions),'决定 ID 重复')
    run_id=_run_id or new_id(); start=time.monotonic()
    input_hash=_evidence_hash(mapping,p)
    for d in decisions:
        if d.target_kind=='read': require(d.evidence_sha256==input_hash,'读段决定已失效')
    evidence_hash=_evidence_hash(mapping,p,decisions)
    for d in decisions:
        if d.target_kind!='read': require(d.evidence_sha256==evidence_hash,'复核决定已失效')
    def check():
        if cancellation is not None: cancellation.raise_if_cancelled()
        if time.monotonic()-start >= p.timeout_seconds: raise TimeoutError('共识计算超时')
    def result(columns=(),events=(),product=None,complete=True,blockers=()):
        return ConsensusRun(run_id,_revision,mapping,p,decisions,evidence_hash,tuple(columns),tuple(events),product,
            complete,'incomplete' if not complete else 'completed' if product else 'needs_review',tuple(blockers))
    if not mapping.complete:
        require(not decisions,'不完整定位不能人工绕过')
        return result(complete=False,blockers=(mapping.display_message,))
    try:
        check(); L=len(mapping.reference.sequence)
        if L>p.max_columns: raise EvidenceBudgetExceeded('共识参考列超过上限')
        bounded_json_size((mapping,p,decisions),p.max_evidence_bytes,check)
        read_decisions={d.target_id:d for d in decisions if d.target_kind=='read'}
        require(set(read_decisions)<= {r.read_id for r in mapping.reads},'未知读段决定')
        by_column=[[] for _ in range(L)]; selected=[]; blockers=[]; groups=defaultdict(list)
        for read,placement in zip(mapping.reads,mapping.placements):
            check(); d=read_decisions.get(read.read_id)
            if d:
                require(d.previous==placement.status,'读段旧状态错误')
                require(d.value=='exclude' or placement.status=='ambiguous' and d.value in {c.candidate_id for c in placement.candidates},'人工定位选择错误')
                if d.value=='exclude': continue
                c=next(c for c in placement.candidates if c.candidate_id==d.value)
            elif placement.status=='unique': c=placement.candidates[0]
            else:
                blockers.append(f'读段 {read.read_id}：{placement.status} 需要选择或明确排除'); continue
            manual=d is not None
            path_columns=tuple(c.columns)  # Expand only the explicitly selected path.
            obs=tuple(_observation(read,c,col,p,manual) for col in path_columns)
            selected.append((read,c,obs,manual))
            for col,o in zip(path_columns,obs):
                if col.operation!='I': by_column[col.reference0].append(o)
            j=0
            while j<len(path_columns):
                check(); col=path_columns[j]
                if col.operation not in {'I','D'}: j+=1; continue
                end=j+1
                while end<len(path_columns) and path_columns[end].operation==col.operation: end+=1
                kind='insertion' if col.operation=='I' else 'deletion'
                position=col.insertion_anchor0 if kind=='insertion' else col.reference0
                inserted=''.join(x.query_base for x in path_columns[j:end]) if kind=='insertion' else ''
                span=end-j if kind=='deletion' else 0
                flanks=tuple(obs[k] for k in (j-1,end) if 0<=k<len(obs) and path_columns[k].operation not in {'I','D'})
                evidence=IndelEvidence(read.source_id,read.read_id,c.strand,obs[j:end] if kind=='insertion' else (),flanks,not manual)
                groups[(kind,position,span,inserted)].append(evidence)
                j=end
        columns=tuple(judge_column(i,mapping.reference.sequence[i],values,p) for i,values in enumerate(by_column))
        events=[]
        for key,evidence in sorted(groups.items()):
            check(); kind,position,span,inserted=key; flags=set(); opposing=set()
            event_id=_hash(key)
            event_sources={e.source_id for e in evidence}
            left=position-1; right=position+(span if kind=='deletion' else 0)
            for read,c,obs,manual in selected:
                check()
                if read.source_id in event_sources: continue
                paired={col.reference_lifted0:o for col,o in zip(c.columns,obs) if col.operation not in {'I','D'}}
                # Lifted adjacency proves actual flanks; modulo coordinates alone
                # do not prove that a linear read bridges the circular origin.
                spanning=False
                for x,o in paired.items():
                    if x%L!=left%L: continue
                    other=paired.get(x+right-left)
                    if other and all(v.informative and (v.quality is None or v.quality>=p.quality_cutoff) for v in (o,other)):
                        spanning=True; break
                retained=kind=='deletion' and any(col.reference0 in {(position+i)%L for i in range(span)} and
                    o.informative and (o.quality is None or o.quality>=p.quality_cutoff) for col,o in zip(c.columns,obs) if col.operation not in {'I','D'})
                if spanning or retained: opposing.add(read.source_id)
            high=[e for e in evidence if e.eligible(p)]
            size=span or len(inserted)
            if size>p.max_auto_indel: flags.add('size_exceeds_auto_limit')
            if _repeat_event(mapping.reference,kind,position,span,inserted): flags.add('repeat_or_shiftable_gap')
            if len(high)<2 or {e.strand for e in high}!={-1,1}: flags.add('insufficient_bidirectional_evidence')
            if any(not e.unique_placement for e in evidence): flags.add('manual_placement')
            if any(len(e.flanks)!=2 or not all(o.eligible(p) for o in e.flanks) for e in evidence): flags.add('flanks_not_high_quality')
            if kind=='insertion' and any(not all(o.eligible(p) for o in e.inserted) for e in evidence): flags.add('inserted_bases_not_high_quality')
            if opposing: flags.add('spanning_disagreement')
            auto='needs_review' if flags else 'auto_supported'
            events.append(IndelEvent(event_id,kind,position,span,inserted,tuple(evidence),tuple(sorted(opposing)),auto,auto,tuple(sorted(flags))))
        # Different overlapping structural explanations need explicit decisions.
        for i,e in enumerate(events):
            for other in events[:i]:
                overlap=(e.kind==other.kind=='insertion' and e.start0==other.start0 or
                    e.kind==other.kind=='deletion' and _event_positions(e,L)&_event_positions(other,L) or
                    e.kind=='insertion' and e.start0 in _event_positions(other,L) or
                    other.kind=='insertion' and other.start0 in _event_positions(e,L))
                if overlap:
                    for index in (i,events.index(other)):
                        old=events[index]
                        events[index]=replace(old,automatic_state='needs_review',state='needs_review',flags=tuple(sorted(set(old.flags)|{'competing_event'})))
        column_decisions={d.target_id:d for d in decisions if d.target_kind=='column'}
        require(set(column_decisions)<= {str(i) for i in range(L)},'未知列决定')
        columns=list(columns)
        for key,d in column_decisions.items():
            c=columns[int(key)]
            require(d.previous==c.automatic_base and d.value in DNA and len(d.value)==1,'列旧值或人工碱基错误')
            matching=any(o.base==d.value for o in c.observations if o.raw_index is not None)
            state='manual_reference_fill' if d.value==c.reference_base and not matching else 'manual_reviewed'
            columns[int(key)]=replace(c,base=d.value,state=state,flags=tuple(sorted(set(c.flags)|{state})))
        event_decisions={d.target_id:d for d in decisions if d.target_kind=='event'}
        require(set(event_decisions)<= {e.event_id for e in events},'未知事件决定')
        for i,e in enumerate(events):
            d=event_decisions.get(e.event_id)
            if d:
                require(d.previous==e.automatic_state and d.value in {'accept','reject','reference'},'事件旧值或决定错误')
                state={'accept':'manual_accept','reject':'manual_reject','reference':'manual_reference_fill'}[d.value]
                require(d.value!='accept' or (e.span or len(e.inserted_sequence))<=p.max_auto_indel,
                        '首版不能人工接受超过 25 bp/配置上限的事件；请排除读段或另行分析')
                events[i]=replace(e,state=state)
                if d.value=='reference' and e.kind=='deletion':
                    for k in _event_positions(e,L):
                        require(str(k) not in column_decisions,'事件参考填充与逐列决定冲突')
                        c=columns[k]; columns[k]=replace(c,base=c.reference_base,state='manual_reference_fill',flags=tuple(sorted(set(c.flags)|{'manual_reference_fill'})))
            if events[i].state=='needs_review': blockers.append(f'事件 {e.event_id} 待复核')
        accepted=[e for e in events if e.accepted]
        deleted=set(); insertions={}
        for e in accepted:
            if e.kind=='deletion':
                positions=_event_positions(e,L)
                if positions & deleted: blockers.append('接受的缺失事件重叠')
                deleted |= positions
            else:
                if e.start0 in insertions: blockers.append('同一锚点接受了不同插入')
                insertions[e.start0]=e
        for anchor,e in insertions.items():
            if anchor in deleted and (anchor-1)%L in deleted: blockers.append('插入位于已删除区间内部')
        for e in events:
            if e.state=='manual_reference_fill' and _event_positions(e,L)&deleted: blockers.append('参考保留与接受缺失冲突')
        if any(str(k) in column_decisions for k in deleted): blockers.append('逐列人工决定位于接受缺失内')
        if not any(o.raw_index is not None for c in columns for o in c.observations): blockers.append('没有实际读段覆盖')
        product=None
        if not blockers:
            bases=[]; source_map=[]
            for i in range(L+1):
                check()
                if i in insertions:
                    e=insertions[i]
                    for j,b in enumerate(e.inserted_sequence):
                        bases.append(b); source_map.append(ProductBase(None,i,e.event_id,tuple(v.inserted[j] for v in e.evidence)))
                if i<L and i not in deleted:
                    bases.append(columns[i].base); source_map.append(ProductBase(i,None,None,columns[i].observations))
            if not bases: blockers.append('人工路径删除全部参考，不能生成空产物')
            else:
                features,report=_migrate_features(mapping.reference,columns,events,source_map,check)
                seq=''.join(bases)
                product=ConsensusProduct(_product_id or new_id(),seq,digest(seq),tuple(source_map),features,report)
        output=result(columns,events,product,blockers=blockers)
        bounded_json_size(output,p.max_evidence_bytes,check)
        if progress is not None: progress(100,'逐列证据与共识判定完成')
        check()
        return output
    except (TaskCancelled,TimeoutError,EvidenceBudgetExceeded) as exc:
        return result(complete=False,blockers=(str(exc),))
    except ConsensusValidationError:
        raise
    except Exception as exc:
        # Runtime/worker failures cannot masquerade as a zero-hit consensus.
        return result(complete=False,blockers=(f'共识计算失败：{type(exc).__name__}: {exc}',))
