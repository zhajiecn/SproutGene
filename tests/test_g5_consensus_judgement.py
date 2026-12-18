"""Third-batch judgement against frozen hand expectations and real mapping."""
from dataclasses import replace
import json
import itertools
from pathlib import Path
from uuid import uuid5, NAMESPACE_URL

import pytest
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, BeforePosition

from sproutgene.core.sanger_consensus_models import (
    ConsensusValidationError, MappingLimits, MappingParameters, MappingRun,
    PlacementCandidate, PlacementColumn, ReadPlacement, ReadSnapshot,
    ReferenceSnapshot, SourceSnapshot, TaskContext, TraceSnapshot, TrimSelection,
    cigar_for, digest, new_id, rc,
)
from sproutgene.core.sanger_consensus import (
    ConsensusParameters, ConsensusRun, Observation, ReviewDecision,
    build_consensus, judge_column, make_read_decision, make_review_decision,
)
from sproutgene.core.sanger_consensus_product import product_record
from sproutgene.core.sanger_reference_mapping import map_reads
from sproutgene.core.sgene_format import _serialize_feature, _deserialize_feature
from sproutgene.core.tasks import CancellationToken

FIX=Path(__file__).parent/'fixtures/g5_consensus'
REF='ATGCCAGTTCGA'


def read(seq, q=30, *, trim=None, trace=None):
    src=SourceSnapshot(new_id(),'text',digest(new_id()))
    phred=None if q is None else tuple(q if isinstance(q,(list,tuple)) else [q]*len(seq))
    return ReadSnapshot(new_id(),1,'sample',src,seq,digest(seq),phred,
        'missing' if phred is None else 'available',trim or TrimSelection(0,len(seq)),trace or TraceSnapshot())


def snapshot(ref, specs, topology='linear', features=()):
    """Create fully validated prescribed paths; not a substitute for mapper tests.

    spec=(read, direction, canonical start, operations including I/D).
    """
    ref=ReferenceSnapshot.create(ref,topology=topology,features=tuple(_serialize_feature(f,i) for i,f in enumerate(features)))
    params=MappingParameters(min_aligned_bases=1,min_identity=0,near_score_delta=0)
    reads=[]; placements=[]
    for r,strand,start,ops in specs:
        reads.append(r); view=r.oriented(strand); k=0; j=start; cols=[]; score=0; previous=None
        for requested in ops:
            base=view.sequence[k] if requested!='D' else '-'
            raw=view.raw_indexes[k] if requested!='D' else None
            rb=ref.sequence[j%len(ref.sequence)] if requested!='I' else '-'
            op=requested if requested in 'ID' else '=' if base==rb and base in 'ACGT' else 'X' if base in 'ACGT' and rb in 'ACGT' else 'U'
            cols.append(PlacementColumn(op,j if op!='I' else None,j%len(ref.sequence) if op!='I' else None,
                (j%len(ref.sequence) if topology=='circular' else j) if op=='I' else None,raw,rb,base))
            score+= params.gap_extend if op in 'ID' and previous==op else params.gap_open if op in 'ID' else params.match if op=='=' else params.mismatch if op=='X' else 0
            j+=op!='I'; k+=op!='D'; previous=op
        assert k==len(view.sequence)
        cols=tuple(cols)
        c=PlacementCandidate(new_id(),r.read_id,strand,start,j-start,score,cols,cigar_for(cols),
            sum(c.operation=='=' for c in cols),sum(c.operation=='X' for c in cols),sum(c.operation=='U' for c in cols),
            sum(c.operation=='I' for c in cols),sum(c.operation=='D' for c in cols))
        placements.append(ReadPlacement(r.read_id,'unique',True,(c,),c.candidate_id))
    return MappingRun(new_id(),1,ref,tuple(reads),params,MappingLimits(),TaskContext.for_reference(ref),
        tuple(placements),'completed',True,'',0,0)


def both(seq,ops,ref=REF,topology='linear',start=0,features=(),q=30):
    return snapshot(ref,[(read(seq,q),1,start,ops),(read(rc(seq),q),-1,start,ops)],topology,features)


def roundtrip(run):
    result=ConsensusRun.from_dict(json.loads(json.dumps(run.to_dict(),ensure_ascii=False)))
    assert result==run
    return result


CASES=json.loads((FIX/'column_cases.json').read_text())['cases']


@pytest.mark.parametrize('case',CASES,ids=[c['id'] for c in CASES])
def test_frozen_column_rules(case):
    evidence=[]
    for i,o in enumerate(case['observations']):
        uid=str(uuid5(NAMESPACE_URL,o['source_id']))
        raw=o['base'] if o['strand']==1 else rc(o['base'])
        evidence.append(Observation(uid,uid,uid,0,raw,o['base'],o['quality'],o['strand'],mixed=o['mixed']))
    c=judge_column(0,case['reference_base'],evidence)
    assert (c.base,c.state)==(case['expected_base'],case['expected_state'])
    assert c.total_coverage==len({o['source_id'] for o in case['observations']})
    assert len(c.observations)==len(evidence)


@pytest.mark.parametrize('bases,expected',[('AC','M'),('AG','R'),('AT','W'),('CG','S'),('CT','Y'),('GT','K'),
    ('ACG','V'),('ACT','H'),('AGT','D'),('CGT','B'),('ACGT','N')])
def test_no_majority_and_no_reference_vote(bases,expected):
    m=snapshot(REF,[(read(REF[:5]+b+REF[6:]),1,0,'='*len(REF)) for b in bases+bases[0]*5])
    run=build_consensus(m)
    assert run.columns[5].base==expected and run.columns[5].state=='high_quality_conflict'
    assert run.columns[5].total_coverage==len(bases)+5
    assert run.can_save and run.product.sequence[5]==expected
    assert not run.full_bidirectional_support


def test_partial_coverage_and_statistics():
    run=build_consensus(snapshot(REF,[(read('GCCAGTTC'),1,2,'='*8)]))
    assert run.product.sequence=='NNGCCAGTTCNN'
    assert run.statistics=={'uncovered':4,'single_high_quality':8}
    assert run.coverage_summary['qualified_coverage_fraction']==8/12
    assert [p.reference0 for p in run.product.mapping]==list(range(12))
    assert all(c.base=='N' and not c.observations for c in run.columns[:2])
    roundtrip(run)


@pytest.mark.parametrize('q,state,sequence',[([30]*12,'bidirectional_support',REF),
    ([19]*12,'low_quality_only','N'*12),(None,'quality_unknown',REF)])
def test_quality_states_with_real_bidirectional_original_indexes(q,state,sequence):
    m=both(REF,'='*12,q=q)
    raw=m.to_dict(); run=build_consensus(m)
    assert run.product.sequence==sequence and all(c.state==state for c in run.columns)
    assert run.columns[2].observations[1].raw_index==9
    assert run.columns[2].observations[1].raw_base==rc(REF[2])
    assert run.full_bidirectional_support==(state=='bidirectional_support')
    assert m.to_dict()==raw
    roundtrip(run)


def test_trim_reverse_quality_and_peak_index_are_not_renumbered():
    raw='TCGAACTG'; peaks=tuple(range(2,26,3))
    channels={b:tuple(100 if i in [peaks[j] for j,x in enumerate(raw) if x==b] else 0 for i in range(26)) for b in 'ACGT'}
    r=read(raw,list(range(41,49)),trim=TrimSelection(1,7),trace=TraceSnapshot('complete',peaks,channels,'ACGT'))
    m=snapshot('AGTTCG',[(r,-1,0,'='*6)])
    run=build_consensus(m)
    assert [c.observations[0].raw_index for c in run.columns]==[6,5,4,3,2,1]
    assert [c.observations[0].quality for c in run.columns]==[47,46,45,44,43,42]
    assert [c.observations[0].peak_sample for c in run.columns]==[20,17,14,11,8,5]
    assert run.product.sequence=='AGTTCG'


@pytest.mark.parametrize('strand',[1,-1])
@pytest.mark.parametrize('secondary',[34,35,90])
def test_mixed_peak_uses_raw_call_sample_and_threshold(strand,secondary):
    seq=REF if strand==1 else rc(REF); peaks=tuple(range(12))
    channels={b:tuple(100 if x==b else secondary for x in seq) for b in 'ACGT'}
    r=read(seq,trace=TraceSnapshot('complete',peaks,channels,'ACGT'))
    run=build_consensus(snapshot(REF,[(r,strand,0,'='*12)]))
    assert run.product.sequence==(REF if secondary<35 else 'N'*12)
    assert all(c.state==('single_high_quality' if secondary<35 else 'mixed_peak_only') for c in run.columns)


def test_duplicate_observation_no_extra_vote_and_contradiction_rejected():
    o=Observation(new_id(),new_id(),new_id(),0,'A','A',30,1)
    c=judge_column(0,'T',(o,o,replace(o,strand=-1,raw_base='T')))
    assert c.total_coverage==c.qualified_coverage==1 and c.state=='single_high_quality'
    with pytest.raises(ConsensusValidationError): judge_column(0,'T',(o,replace(o,base='C',raw_base='C')))


@pytest.mark.parametrize('kind,seq,ops,expected_map',[
    ('insertion','ATGCCAGATTTCGA','='*7+'II'+'='*5,[0,1,2,3,4,5,6,None,None,7,8,9,10,11]),
    ('deletion','ATGCCATCGA','='*6+'DD'+'='*4,[0,1,2,3,4,5,8,9,10,11]),
])
def test_actual_indel_flanks_dual_direction_and_product_map(kind,seq,ops,expected_map):
    run=build_consensus(both(seq,ops))
    assert run.can_save, run.blockers
    e=run.events[0]
    assert e.kind==kind and e.state=='auto_supported' and len(e.evidence)==2
    assert len(e.evidence[0].flanks)==2 and {v.strand for v in e.evidence}=={-1,1}
    assert run.product.sequence==seq and [b.reference0 for b in run.product.mapping]==expected_map
    if kind=='deletion':
        assert run.columns[6].deletion_coverage==2 and run.columns[6].qualified_coverage==0
        assert all(o.quality is None and o.raw_index is None for o in run.columns[6].observations)
    else:
        assert [o.raw_index for o in run.product.mapping[7].observations]==[7,6]
        assert all(b.event_id==e.event_id for b in run.product.mapping[7:9])
    roundtrip(run)


@pytest.mark.parametrize('cause',['single','same_direction','unknown','low_flank','low_insertion','repeat','opposed','unknown_opposed'])
def test_indel_requires_review_when_evidence_is_insufficient(cause):
    seq='ATGCCAGATTTCGA'; ops='='*7+'II'+'='*5
    specs=[(read(seq),1,0,ops),(read(rc(seq)),-1,0,ops)]
    if cause=='single': specs=specs[:1]
    if cause=='same_direction': specs[1]=(read(seq),1,0,ops)
    if cause=='unknown': specs[1]=(read(rc(seq),None),-1,0,ops)
    if cause=='low_flank':
        q=[30]*len(seq); q[6]=19; specs[0]=(read(seq,q),1,0,ops)
    if cause=='low_insertion':
        q=[30]*len(seq); q[7]=19; specs[0]=(read(seq,q),1,0,ops)
    if cause=='repeat':
        seq=REF[:7]+'T'+REF[7:]; ops='='*7+'I'+'='*5
        specs=[(read(seq),1,0,ops),(read(rc(seq)),-1,0,ops)]
    if cause in ('opposed','unknown_opposed'): specs.append((read(REF,None if cause=='unknown_opposed' else 30),1,0,'='*12))
    run=build_consensus(snapshot(REF,specs))
    assert run.complete and not run.can_save and run.product is None
    assert run.events[0].state=='needs_review' and run.blockers
    if cause.endswith('opposed'): assert len(run.events[0].opposing_sources)==1
    roundtrip(run)


@pytest.mark.parametrize('value,expected',[('accept','ATGCCAGATTTCGA'),('reject',REF),('reference',REF)])
def test_manual_event_decision_auditable(value,expected):
    seq='ATGCCAGATTTCGA'; ops='='*7+'II'+'='*5
    m=snapshot(REF,[(read(seq),1,0,ops)])
    preview=build_consensus(m)
    d=make_review_decision(preview,'event',preview.events[0].event_id,value,'已核对原峰图及双侧序列')
    final=build_consensus(m,decisions=(d,))
    assert final.can_save and final.product.sequence==expected
    assert final.events[0].state.startswith('manual_') and not final.full_bidirectional_support
    assert final.decisions[0].reason and final.decisions[0].previous=='needs_review'
    assert not preview.can_save
    roundtrip(final)


def test_deletion_reference_fill_not_gap_quality_or_confirmation():
    seq='ATGCCATCGA'; m=snapshot(REF,[(read(seq),1,0,'='*6+'DD'+'='*4)])
    preview=build_consensus(m)
    d=make_review_decision(preview,'event',preview.events[0].event_id,'reference','此区域尚未测序证实，人工保留参考')
    run=build_consensus(m,decisions=(d,))
    assert run.product.sequence==REF and run.columns[6].state=='manual_reference_fill'
    assert all(o.quality is None for o in run.columns[6].observations)
    assert not run.full_bidirectional_support
    reject=make_review_decision(preview,'event',preview.events[0].event_id,'reject','不接受缺失；保留未知状态')
    assert build_consensus(m,decisions=(reject,)).product.sequence=='ATGCCANNTCGA'
    roundtrip(run)


def test_manual_column_reference_fill_and_high_conflict_keeps_original():
    m=snapshot(REF,[(read(REF[2:10]),1,2,'='*8)])
    preview=build_consensus(m)
    d=make_review_decision(preview,'column','0','A','无覆盖，仅人工保留参考')
    final=build_consensus(m,decisions=(d,))
    assert final.columns[0].automatic_base=='N' and final.columns[0].state=='manual_reference_fill'
    assert not final.columns[0].observations and final.product.sequence.startswith('AN')
    roundtrip(final)


@pytest.mark.parametrize('change',['parameter','trim','context','read_revision','reference_version','read_exclusion'])
def test_manual_decisions_stale_when_any_bound_input_changes(change):
    m=both(REF,'='*12); p=ConsensusParameters(); preview=build_consensus(m,p)
    d=make_review_decision(preview,'column','0','C','人工核对')
    if change=='parameter': p=replace(p,quality_cutoff=21)
    if change=='context': m=replace(m,context=replace(m.context,activation_token='new'))
    if change=='read_revision': m=replace(m,reads=(replace(m.reads[0],revision=2),m.reads[1]))
    if change=='reference_version':
        ref=replace(m.reference,version_id='new'); m=replace(m,reference=ref,context=TaskContext.for_reference(ref))
    if change=='trim':
        # Same range, revised trim still invalidates evidence-bound decisions.
        r=m.reads[0].with_trim(replace(m.reads[0].trim,revision=2,user_modified=True))
        m=replace(m,reads=(r,m.reads[1]))
    decisions=(d,)
    if change=='read_exclusion': decisions=(make_read_decision(m,m.reads[1].read_id,'exclude','去掉来源'),d)
    with pytest.raises(ConsensusValidationError,match='失效'): build_consensus(m,p,decisions)


def test_true_mapper_preserves_conflict_unknown_and_reverse():
    ref='ACGTTGCATAGCTACCGATGCAGTACGT'
    variant=ref[:12]+'G'+ref[13:]
    m=map_reads(ReferenceSnapshot.create(ref),(read(ref),read(rc(variant)),read(ref,None)),
        parameters=MappingParameters(min_aligned_bases=10,min_identity=.8,near_score_delta=0))
    assert m.complete and all(p.status=='unique' for p in m.placements)
    run=build_consensus(m)
    assert run.can_save and run.columns[12].base=='K' and run.columns[12].state=='high_quality_conflict'
    assert run.columns[12].qualified_coverage==2 and run.columns[12].total_coverage==3
    assert 'quality_missing' in run.columns[12].flags
    roundtrip(run)


def test_ambiguous_read_not_first_selected_and_manual_selection_retains_marker():
    ref=ReferenceSnapshot.create('ACGTTGCAACGTTGCA')
    m=map_reads(ref,(read('ACGTTGCA'),),parameters=MappingParameters(min_aligned_bases=4,near_score_delta=0))
    assert m.placements[0].status=='ambiguous'
    run=build_consensus(m)
    assert not run.can_save and all(c.total_coverage==0 for c in run.columns)
    d=make_read_decision(m,m.reads[0].read_id,m.placements[0].candidates[0].candidate_id,'根据实验来源确认首段')
    selected=build_consensus(m,decisions=(d,))
    assert selected.can_save and any(c.state=='manual_reviewed' for c in selected.columns)
    assert not selected.full_bidirectional_support
    roundtrip(selected)


def test_no_hit_requires_explicit_exclusion_and_exclude_all_has_no_product():
    m=both(REF,'='*12)
    nohit=read('AAAAAAAA')
    m=replace(m,reads=m.reads+(nohit,),placements=m.placements+(ReadPlacement(nohit.read_id,'no_hit',True),))
    assert not build_consensus(m).can_save
    decision=make_read_decision(m,nohit.read_id,'exclude','不是该参考读段')
    run=build_consensus(m,decisions=(decision,))
    assert run.can_save and run.coverage_summary['excluded_sources']==1
    exclusions=tuple(make_read_decision(m,r.read_id,'exclude','排除') for r in m.reads)
    assert not build_consensus(m,decisions=exclusions).can_save
    roundtrip(run)


@pytest.mark.parametrize('cause',['mapping','cancel','timeout','columns','archive'])
def test_incomplete_task_no_product_or_partial_votes(cause):
    m=both(REF,'='*12); p=ConsensusParameters(); token=CancellationToken()
    if cause=='mapping':
        m=replace(m,placements=tuple(ReadPlacement(r.read_id,'incomplete',False) for r in m.reads),status='resource_limited',complete=False,reason='候选上限')
    if cause=='cancel': token.cancel()
    if cause=='timeout': p=replace(p,timeout_seconds=0)
    if cause=='columns': p=replace(p,max_columns=5)
    if cause=='archive': p=replace(p,max_evidence_bytes=1)
    run=build_consensus(m,p,cancellation=token)
    assert not run.complete and not run.can_save and not run.columns and not run.events
    assert '结果不完整' in run.display_message
    roundtrip(run)
    with pytest.raises(ConsensusValidationError): make_review_decision(run,'column','0','A','绕过')


def test_mid_calculation_cancel_discards_completed_votes():
    m=both(REF,'='*12); token=CancellationToken()
    def progress(*args): token.cancel()
    run=build_consensus(m,cancellation=token,progress=progress)
    assert not run.complete and not run.product and not run.columns


@pytest.mark.parametrize('field',['base','depth','raw_index','quality','product_sequence','product_map','feature','decision'])
def test_typed_archive_rejects_forged_derived_evidence(field):
    feature=SeqFeature(FeatureLocation(2,8),type='CDS',qualifiers={'translation':['OLD']})
    m=both(REF,'='*12,features=(feature,)); preview=build_consensus(m)
    d=make_review_decision(preview,'column','0','C','人工核对')
    run=build_consensus(m,decisions=(d,)); payload=run.to_dict()
    if field=='base': payload['columns'][0]['base']='G'
    if field=='depth': payload['columns'][0]['total_coverage']=99
    if field=='raw_index': payload['columns'][0]['observations'][0]['raw_index']=2
    if field=='quality': payload['columns'][0]['observations'][0]['quality']=255
    if field=='product_sequence':
        payload['product']['sequence']='A'+payload['product']['sequence'][1:]; payload['product']['sequence_sha256']=digest(payload['product']['sequence'])
    if field=='product_map': payload['product']['mapping'][0]['reference0']=2
    if field=='feature': payload['product']['features'][0]['qualifiers']['forged']=['yes']
    if field=='decision': payload['decisions'][0]['previous']='N'
    with pytest.raises(ConsensusValidationError): ConsensusRun.from_dict(payload)


def test_reliable_annotations_migrate_and_affected_cds_clears_derived_qualifiers():
    features=(SeqFeature(FeatureLocation(1,11,strand=-1),type='CDS',qualifiers={'translation':['OLD'],'codon_start':['1'],'note':['keep']}),
        SeqFeature(CompoundLocation([FeatureLocation(1,3,strand=-1),FeatureLocation(6,10,strand=-1)]),type='misc_feature'),
        SeqFeature(FeatureLocation(BeforePosition(2),5),type='misc_feature'),
        SeqFeature(FeatureLocation(1,3,ref='external'),type='misc_feature'))
    seq=REF[:7]+'AT'+REF[7:]
    run=build_consensus(both(seq,'='*7+'II'+'='*5,features=features))
    assert run.can_save
    migrated=[_deserialize_feature(dict(plain_feature),i) for i,plain_feature in enumerate(run.product.to_dict()['features'])]
    assert len(migrated)==2 and migrated[0].location.strand==-1
    assert (int(migrated[0].location.start),int(migrated[0].location.end))==(1,13)
    assert 'translation' not in migrated[0].qualifiers and 'codon_start' not in migrated[0].qualifiers
    assert migrated[0].qualifiers['note']==['keep'] and 'sproutgene_consensus_cds_review' in migrated[0].qualifiers
    assert [r['status'] for r in run.product.annotation_report]==['review','review','skipped','skipped']
    assert 'translation' in features[0].qualifiers
    roundtrip(run)


def mfeatures(features):
    return [_serialize_feature(f,i) for i,f in enumerate(features)]


def test_uncovered_cds_is_reviewed_even_when_user_fills_reference():
    f=SeqFeature(FeatureLocation(0,6),type='CDS',qualifiers={'translation':['MP']})
    m=snapshot(REF,[(read(REF[6:]),1,6,'='*6)],features=(f,))
    preview=build_consensus(m)
    ds=tuple(make_review_decision(preview,'column',str(i),REF[i],'人工参考补入') for i in range(6))
    run=build_consensus(m,decisions=ds)
    assert run.product.sequence==REF and 'translation' not in run.product.features[0]['qualifiers']
    assert not run.full_bidirectional_support


def test_circular_cross_origin_read_does_not_fill_uncovered_reference():
    run=build_consensus(snapshot(REF,[(read('GAATGC'),1,10,'='*6)],topology='circular'))
    assert run.product.sequence=='ATGCNNNNNNGA' and run.product.topology=='linear'
    assert [c.total_coverage for c in run.columns]==[1,1,1,1,0,0,0,0,0,0,1,1]
    roundtrip(run)


def test_circular_origin_insertion_with_actual_flanks_and_cross_origin_feature():
    seq='GA'+'CT'+'ATGC'; ops='=='+'II'+'===='
    f=SeqFeature(CompoundLocation([FeatureLocation(10,12,strand=1),FeatureLocation(0,4,strand=1)]),type='CDS',qualifiers={'translation':['OLD']})
    run=build_consensus(both(seq,ops,topology='circular',start=10,features=(f,)))
    assert run.can_save and run.events[0].state=='auto_supported'
    assert run.product.sequence=='CTATGCNNNNNNGA'
    assert [b.reference0 for b in run.product.mapping]==[None,None,*range(12)]
    loc=_deserialize_feature(run.product.to_dict()['features'][0],0).location
    assert [(int(p.start),int(p.end)) for p in loc.parts]==[(12,14),(0,6)]
    roundtrip(run)


def test_linearized_circle_does_not_provide_false_origin_spanning_opposition():
    # Read of one reference turn ends at L and starts at 0 but never bridges L->0.
    seq='GA'+'CT'+'ATGC'; ops='=='+'II'+'===='
    m=both(seq,ops,topology='circular',start=10)
    extra=snapshot(REF,[(read(REF),1,0,'='*12)],topology='circular')
    m=replace(m,reads=m.reads+extra.reads,placements=m.placements+extra.placements)
    run=build_consensus(m)
    assert run.can_save and not run.events[0].opposing_sources


def test_competing_insertions_require_all_manual_decisions_and_consistent_path():
    a=REF[:7]+'AT'+REF[7:]; b=REF[:7]+'GC'+REF[7:]; ops='='*7+'II'+'='*5
    m=snapshot(REF,[(read(a),1,0,ops),(read(rc(b)),-1,0,ops)])
    preview=build_consensus(m)
    assert len(preview.events)==2 and all(e.state=='needs_review' for e in preview.events)
    accept=tuple(make_review_decision(preview,'event',e.event_id,'accept','人工选择') for e in preview.events)
    assert not build_consensus(m,decisions=accept).can_save
    choose=(accept[0],make_review_decision(preview,'event',preview.events[1].event_id,'reject','另一个事件不采纳'))
    final=build_consensus(m,decisions=choose)
    assert final.can_save and len(final.product.sequence)==len(REF)+2
    roundtrip(final)


@pytest.mark.parametrize('kwargs',[{'quality_cutoff':True},{'mixed_peak_ratio':float('nan')},
    {'max_auto_indel':26},{'max_columns':0},{'timeout_seconds':-1},{'profile':'unknown'}])
def test_invalid_parameters(kwargs):
    with pytest.raises(ConsensusValidationError): ConsensusParameters(**kwargs)


def test_invalid_and_duplicate_decisions_do_not_silently_override():
    m=both(REF,'='*12); preview=build_consensus(m)
    d=make_review_decision(preview,'column','0','C','人工选择')
    with pytest.raises(ConsensusValidationError): build_consensus(m,decisions=(d,d))
    with pytest.raises(ConsensusValidationError): make_review_decision(preview,'column','999','A','越界')
    with pytest.raises(ConsensusValidationError): make_review_decision(preview,'column','0','A',' ')
    with pytest.raises(ConsensusValidationError): replace(d,timestamp='2026-10-04')
    with pytest.raises(ConsensusValidationError): build_consensus(m,decisions=(replace(d,target_id='000'),))


def test_new_product_identity_and_request_context():
    m=both(REF,'='*12); run=build_consensus(m)
    assert run.product.project_id!=m.reference.project_id
    assert run.is_current_request(m,run.parameters,(),m.context)
    assert not run.is_current_request(m,run.parameters,(),replace(m.context,activation_token='changed'))


@pytest.mark.parametrize('case',json.loads((FIX/'indel_cases.json').read_text())['cases'],ids=lambda c:c['id'])
def test_frozen_event_rules_from_actual_reads_not_supplied_flank_booleans(case):
    insertion=case['kind']=='insertion'
    # Frozen table "gap quality" is a conceptual flank condition, never a gap Q.
    seq=REF[:5]+'T'+REF[5:] if insertion else 'ATGCCATCGA'
    ops='='*5+'I'+'='*7 if insertion else '='*6+'DD'+'='*4
    specs=[]; seen=set()
    for support in case['support']:
        if support['source_id'] in seen: continue
        seen.add(support['source_id'])
        s=seq if support['strand']==1 else rc(seq)
        q=support['quality']
        if not case['both_flanks_high']:
            qualities=[q]*len(s); qualities[5 if support['strand']==1 else len(s)-6]=19; q=qualities
        specs.append((read(s,q),support['strand'],0,ops))
    if case['spanning_disagreement']: specs.append((read(REF),1,0,'='*12))
    m=snapshot(REF,specs)
    if not case['unique']:
        # Create genuine alternative placements and choose them explicitly.
        alt=REF[:7]+'T'+REF[7:]
        m=both(alt,'='*7+'I'+'='*5)
    run=build_consensus(m)
    assert run.events[0].state==case['expected']
    assert all(o.quality is None for c in run.columns for o in c.observations if o.raw_index is None)


def test_independent_small_column_exhaustion_all_quality_and_direction_combinations():
    # Independent simple set oracle, including duplicates. No engine-generated
    # expected bases or depth. 18 frozen examples above check named states.
    codes={''.join(sorted(k)):v for k,v in [('A','A'),('C','C'),('G','G'),('T','T'),
        ('AC','M'),('AG','R'),('AT','W'),('CG','S'),('CT','Y'),('GT','K'),
        ('ACG','V'),('ACT','H'),('AGT','D'),('CGT','B'),('ACGT','N')]}
    choices=list(itertools.product('ACGTN',(None,19,20),(1,-1)))
    ids=[new_id() for _ in range(3)]
    count=0
    for values in itertools.product(choices,repeat=2):
        observations=tuple(Observation(ids[i],ids[i],ids[i],0,b if s==1 else rc(b),b,q,s) for i,(b,q,s) in enumerate(values))
        high={b for b,q,_ in values if b in 'ACGT' and q is not None and q>=20}
        unknown={b for b,q,_ in values if b in 'ACGT' and q is None}
        selected=high if len(high)>1 else high|unknown if unknown else high
        expected=codes[''.join(sorted(selected))] if selected else 'N'
        column=judge_column(0,'T',observations)
        assert column.base==expected and column.total_coverage==2
        assert column.qualified_coverage==sum(b in 'ACGT' and q is not None and q>=20 for b,q,_ in values)
        count+=1
    assert count==900


@pytest.mark.parametrize('kind',['insertion','deletion'])
def test_real_mapper_indel_end_to_end(kind):
    ref='ACGTTGCATAGCTACCGATGCAGTACGT'
    seq=ref[:12]+'AT'+ref[12:] if kind=='insertion' else ref[:12]+ref[14:]
    m=map_reads(ReferenceSnapshot.create(ref),(read(seq),read(rc(seq))),
        parameters=MappingParameters(min_aligned_bases=10,min_identity=.8,near_score_delta=0))
    assert m.complete and all(p.status=='unique' for p in m.placements), m.display_message
    run=build_consensus(m)
    assert run.can_save,run.blockers
    assert run.product.sequence==seq and run.events[0].state=='auto_supported'
    roundtrip(run)


def test_circular_deletion_across_origin_removes_both_ends_without_changing_reference():
    seq='TCTGC'; ops='=='+'DDD'+'==='
    m=both(seq,ops,topology='circular',start=8)
    before=m.to_dict(); run=build_consensus(m)
    assert run.can_save and run.product.sequence=='TGCNNNNTC'
    assert [x.reference0 for x in run.product.mapping]==list(range(1,10))
    assert run.events[0].start0==10 and run.events[0].span==3
    assert m.to_dict()==before and run.product.topology=='linear'
    roundtrip(run)


def test_overlapping_deletions_block_incompatible_manual_choices():
    a=REF[:5]+REF[7:]; b=REF[:6]+REF[8:]
    m=snapshot(REF,[(read(a),1,0,'='*5+'DD'+'='*5),(read(rc(b)),-1,0,'='*6+'DD'+'='*4)])
    preview=build_consensus(m)
    assert len(preview.events)==2 and all('competing_event' in e.flags for e in preview.events)
    ds=tuple(make_review_decision(preview,'event',e.event_id,'accept','人工接受') for e in preview.events)
    final=build_consensus(m,decisions=ds)
    assert not final.can_save and '接受的缺失事件重叠' in final.blockers
    roundtrip(final)


def test_unanchored_insertion_and_adjacent_complex_gaps_require_review():
    leading=snapshot(REF,[(read('CT'+REF),1,0,'II'+'='*12)])
    assert 'flanks_not_high_quality' in build_consensus(leading).events[0].flags
    seq=REF[:6]+'AT'+REF[8:]; ops='='*6+'II'+'DD'+'='*4
    run=build_consensus(both(seq,ops))
    assert not run.can_save and all(e.state=='needs_review' for e in run.events)
    assert all('flanks_not_high_quality' in e.flags for e in run.events)


def test_large_indel_stays_unsupported_even_with_manual_accept():
    seq=REF[:7]+'AC'*13+REF[7:]; ops='='*7+'I'*26+'='*5
    m=both(seq,ops); run=build_consensus(m)
    assert not run.can_save and 'size_exceeds_auto_limit' in run.events[0].flags
    d=make_review_decision(run,'event',run.events[0].event_id,'accept','人工接受')
    with pytest.raises(ConsensusValidationError,match='25 bp'): build_consensus(m,decisions=(d,))


def test_deleted_column_manual_decision_is_not_silently_lost():
    m=both('ATGCCATCGA','='*6+'DD'+'='*4); run=build_consensus(m)
    d=make_review_decision(run,'column','6','G','人工核对')
    result=build_consensus(m,decisions=(d,))
    assert not result.can_save and '逐列人工决定位于接受缺失内' in result.blockers


def test_runtime_failure_has_incomplete_semantics(monkeypatch):
    import sproutgene.core.sanger_consensus as core
    def fail(*args): raise RuntimeError('simulated judgement failure')
    monkeypatch.setattr(core,'judge_column',fail)
    run=build_consensus(both(REF,'='*12))
    assert not run.complete and not run.can_save and '失败' in run.display_message and not run.columns


def test_timeout_includes_initial_evidence_hash(monkeypatch):
    import sproutgene.core.sanger_consensus as core
    import time
    original=core._hash
    def slow_hash(value):
        time.sleep(.01)
        return original(value)
    monkeypatch.setattr(core,'_hash',slow_hash)
    run=build_consensus(both(REF,'='*12),ConsensusParameters(timeout_seconds=.005))
    assert not run.complete and not run.product and '超时' in run.display_message


def test_extreme_feature_coordinates_are_skipped_before_allocating_coordinate_ranges():
    f=SeqFeature(FeatureLocation(0,10**30),type='CDS')
    run=build_consensus(both(REF,'='*12,features=(f,)))
    assert run.can_save and not run.product.features and run.product.annotation_report[0]['status']=='skipped'


@pytest.mark.parametrize('strand',[1,-1])
def test_deleted_entire_feature_segment_is_reported_and_not_fabricated(strand):
    f=SeqFeature(CompoundLocation([FeatureLocation(6,8,strand=strand),FeatureLocation(9,11,strand=strand)]),type='CDS')
    run=build_consensus(both('ATGCCATCGA','='*6+'DD'+'='*4,features=(f,)))
    assert run.can_save and not run.product.features and run.product.annotation_report[0]['status']=='skipped'


@pytest.mark.parametrize('strand',[1,-1])
def test_unchanged_join_order_and_annotation_preserved_when_reliable(strand):
    parts=[FeatureLocation(2,4,strand=strand),FeatureLocation(7,9,strand=strand)]
    if strand==-1: parts.reverse()
    f=SeqFeature(CompoundLocation(parts),type='CDS',qualifiers={'translation':['OLD'],'note':['中文来源']})
    before=mfeatures((f,)); m=both(REF,'='*12,features=(f,)); run=build_consensus(m)
    assert run.product.to_dict()['features']==before
    assert run.product.annotation_report[0]['status']=='migrated'
    assert mfeatures((f,))==before
    roundtrip(run)


@pytest.mark.parametrize('kind',['partial','unknown','insertion','deletion','manual','conflict','trace'])
def test_core_record_actual_sgene_disk_roundtrip_is_independent(tmp_path,kind):
    from sproutgene.core.sgene_format import export_sgene,import_sgene_document
    from sproutgene.core.project_model import SequenceProject
    if kind=='partial': m=snapshot(REF,[(read(REF[2:10]),1,2,'='*8)])
    elif kind=='unknown': m=both(REF,'='*12,q=None)
    elif kind=='insertion': m=both('ATGCCAGATTTCGA','='*7+'II'+'='*5)
    elif kind=='deletion': m=both('ATGCCATCGA','='*6+'DD'+'='*4)
    elif kind=='conflict': m=snapshot(REF,[(read(REF),1,0,'='*12),(read(rc(REF[:5]+'C'+REF[6:])),-1,0,'='*12)])
    elif kind=='trace':
        from sproutgene.core.sanger_read_import import ImportInput,import_reads
        imported=import_reads([ImportInput('ab1',path=FIX/'forward_synthetic.ab1'),ImportInput('ab1',path=FIX/'reverse_synthetic.ab1')])
        assert imported.complete
        m=map_reads(ReferenceSnapshot.create(REF),imported.reads,parameters=MappingParameters(min_aligned_bases=6))
    else: m=both(REF,'='*12)
    run=build_consensus(m)
    if kind=='manual':
        d=make_review_decision(run,'column','0','C','人工确认改变碱基')
        run=build_consensus(m,decisions=(d,))
    record=product_record(run,context=m.context)
    project=SequenceProject.create(project_id=run.product.project_id,sequence=str(record.seq),topology='linear')
    path=tmp_path/f'{kind}.sgene'
    export_sgene(record,str(path),project=project)
    reopened,loaded_project,workspace=import_sgene_document(str(path))
    assert str(reopened.seq)==run.product.sequence and reopened.annotations['topology']=='linear'
    assert reopened.letter_annotations==record.letter_annotations
    assert loaded_project.project_id==run.product.project_id and not workspace.primers and not workspace.fish_targets and not workspace.probe_runs
    assert run.product.is_current_project(loaded_project)
    from sproutgene.core.project_model import EditOperation
    edited=loaded_project.apply(EditOperation.replace(0,1,'A'))
    assert edited.accepted and not run.product.is_current_project(edited.project)
    assert ConsensusRun.from_dict(reopened.annotations['sproutgene_consensus'])==run
    assert 'phred_quality' not in reopened.letter_annotations
    if kind=='conflict': assert str(reopened.seq)[5]=='M' and reopened.letter_annotations['consensus_state'][5]=='high_quality_conflict'
    if kind=='trace': assert reopened.annotations['sproutgene_consensus']['mapping_run']['reads'][0]['trace']['channels']
    # The archive owns the complete original read/quality/trace snapshot.
    assert reopened.annotations['sproutgene_consensus']['mapping_run']['reads']==m.to_dict()['reads']
    reopened.annotations['sproutgene_consensus']['columns'][0]['base']='T'
    assert run.columns[0].base!= 'T' and m.reference.sequence==REF


def test_core_record_rejects_pending_stale_and_forged_results():
    m=snapshot(REF,[(read('ATGCCAGATTTCGA'),1,0,'='*7+'II'+'='*5)])
    pending=build_consensus(m)
    with pytest.raises(ConsensusValidationError): product_record(pending,context=m.context)
    m=both(REF,'='*12); run=build_consensus(m)
    with pytest.raises(ConsensusValidationError): product_record(run,context=replace(m.context,activation_token='stale'))
    forged=replace(run,columns=(replace(run.columns[0],total_coverage=100),*run.columns[1:]))
    with pytest.raises(ConsensusValidationError): product_record(forged,context=m.context)


def test_iupac_project_can_reopen_and_edit_without_erasing_conflicts(tmp_path):
    from sproutgene.core.project_model import SequenceProject,EditOperation
    from sproutgene.core.project_persistence import serialize_project,deserialize_project
    seq='ACGTRYSWKMBDHVN'
    project=SequenceProject.create('iupac',seq,'linear')
    reopened=deserialize_project(serialize_project(project),expected_sequence=seq)
    reverse=reopened.apply(EditOperation.reverse_complement())
    assert reverse.accepted and reverse.version.sequence==rc(seq)
    inserted=reverse.project.apply(EditOperation.insert(2,'AC'))
    assert inserted.accepted and inserted.version.sequence==rc(seq)[:2]+'AC'+rc(seq)[2:]
    replaced=inserted.project.apply(EditOperation.replace(2,4,'TG'))
    assert replaced.accepted and replaced.version.sequence==rc(seq)[:2]+'TG'+rc(seq)[2:]
    with pytest.raises(ValueError): reverse.project.apply(EditOperation.insert(2,'RN'))
    assert project.current.sequence==seq


@pytest.mark.parametrize('seq',['ACGU','AC-G','ACXG','AC1G',''])
def test_project_iupac_extension_still_rejects_non_dna(seq):
    from sproutgene.core.project_model import SequenceProject
    with pytest.raises(ValueError): SequenceProject.create('invalid',seq,'linear')
