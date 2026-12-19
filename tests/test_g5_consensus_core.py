"""Second-batch production models/import/mapper vs independent frozen evidence."""
from dataclasses import replace
import hashlib
import json
import itertools
from pathlib import Path
import random
import struct
import threading
import time

import pytest

from sproutgene.core.sanger_consensus_models import (
    ConsensusValidationError, MappingLimits, MappingParameters, MappingRun,
    ReadSnapshot, ReferenceSnapshot, SourceSnapshot, TaskContext, TraceSnapshot,
    TrimSelection, digest, new_id, suggest_trim,
)
from sproutgene.core.sanger_read_import import ImportInput, import_reads
from sproutgene.core.sanger_reference_mapping import map_reads
from sproutgene.core.tasks import CancellationToken
from scripts.freeze_g5_consensus_fixtures import abif
from scripts.g5_consensus_mapping_oracle import exhaustive_fitting

FIXTURES = Path(__file__).parent/'fixtures/g5_consensus'


def read(seq, phred=None, trace=None):
    src = SourceSnapshot(new_id(), 'text', digest(('input:'+new_id()).encode()))
    return ReadSnapshot(new_id(), 1, 'fixture', src, seq, digest(seq),
        None if phred is None else tuple(phred), 'missing' if phred is None else 'available',
        TrimSelection(0,len(seq)), trace or TraceSnapshot())


def run(ref, seq, **kwargs):
    reference = ref if isinstance(ref,ReferenceSnapshot) else ReferenceSnapshot.create(ref)
    return map_reads(reference, (seq if isinstance(seq,ReadSnapshot) else read(seq),), **kwargs)


def signatures(result):
    return {(c.reference_start_lifted0,c.reference_span,c.strand,''.join(v.operation for v in c.columns)):c.score
            for c in result.placements[0].candidates}


@pytest.mark.parametrize('name', ['forward_synthetic.ab1','reverse_synthetic.ab1',
                                  'missing_quality_synthetic.ab1','missing_trace_synthetic.ab1'])
def test_real_binary_parser_against_frozen_signals(name):
    batch = import_reads([ImportInput('ab1',path=FIXTURES/name)])
    assert batch.complete, batch.reason
    r = batch.reads[0]
    existing = json.loads((FIXTURES/'reads_example.json').read_text(encoding="utf-8"))['reads']
    if name.startswith(('forward','reverse')):
        e = next(x for x in existing if x['filename']==name)
        assert r.raw_sequence==e['raw_sequence'] and r.phred==tuple(e['phred'])
        assert r.trace.to_dict()['channels']==e['trace']['channels']
        assert r.trace.peak_locations==tuple(e['trace']['peak_locations'])
    assert (r.phred is None)==name.startswith('missing_quality')
    assert (r.trace.status=='unavailable')==name.startswith('missing_trace')
    assert r.source.file_sha256==hashlib.sha256((FIXTURES/name).read_bytes()).hexdigest()
    assert ReadSnapshot.from_dict(json.loads(json.dumps(r.to_dict())))==r
    if r.trace.raw_tags:
        assert '$bytes_hex' in r.trace.to_dict()['raw_tags']['PBAS2']


@pytest.mark.parametrize('payload', [' >f\nACGT\n>r\nAGTT\n','>f\nac gt\n>r\nAGTT\n'])
def test_fasta_no_quality_and_entry_identity(payload):
    b = import_reads([ImportInput('fasta',text=payload)])
    assert b.complete and len(b.reads)==2
    assert [r.source.entry_index for r in b.reads]==[1,2]
    assert [r.raw_sequence for r in b.reads]==['ACGT','AGTT']
    assert all(r.phred is None and r.trace.status=='unavailable' for r in b.reads)


@pytest.mark.parametrize('kind,value', [('text','ac g\ntN'),('fasta','>one\nACGTN')])
def test_plain_normalization_and_missing_not_zero(kind,value):
    b=import_reads([ImportInput(kind,text=value)])
    assert b.complete and b.reads[0].raw_sequence=='ACGTN' and b.reads[0].phred is None
    assert read('ACGTN',[0]*5).quality_status=='available'


@pytest.mark.parametrize('kind,value', [('text',''),('text','ATGU'),('text','AC-G'),('text','12AC'),
    ('text','>header\nACGT'),('fasta','ACGT'),('fasta','>\nACGT'),('fasta','>a\n>b\nACGT'),
    ('fasta','>a\nACGT\n;comment'),('fasta','>a\nA*CG')])
def test_invalid_input_atomic_rejection(kind,value):
    original = read('ACGT')
    b=import_reads([ImportInput('text',text='AGCT'),ImportInput(kind,text=value)],existing=(original,))
    assert not b.complete and b.status=='failed' and b.reads==(original,) and not b.imported_ids


def test_source_dedup_not_sequence_dedup_and_existing_trim_retained(tmp_path):
    a,b=tmp_path/'a.fa',tmp_path/'b.fa'
    a.write_text('>a\nACGT\n'); b.write_text('>b\nACGT\n')
    initial=import_reads([ImportInput('fasta',path=a),ImportInput('fasta',path=b),ImportInput('fasta',path=a)])
    assert initial.complete and len(initial.reads)==2 and len(initial.duplicate_sources)==1
    assert initial.reads[0].source_id!=initial.reads[1].source_id
    trimmed=initial.reads[0].with_trim(TrimSelection(1,3,revision=2,user_modified=True))
    again=import_reads([ImportInput('fasta',path=a)],existing=(trimmed,))
    assert again.complete and again.reads==(trimmed,) and not again.imported_ids
    altered=replace(trimmed,raw_sequence='AGGT',sequence_sha256=digest('AGGT'))
    bad=import_reads([ImportInput('fasta',path=a)],existing=(altered,))
    assert not bad.complete and '不一致' in bad.reason


def _change_tag(data,tag,number,mutate):
    data=bytearray(data)
    head=struct.unpack('>H4sI2H3I',data[4:30])
    for i in range(head[5]):
        pos=head[7]+28*i
        entry=struct.unpack('>4sI2H4I',data[pos:pos+28])
        if entry[:2]==(tag,number):
            mutate(data,pos,entry)
            return bytes(data)
    raise AssertionError('missing test tag')


@pytest.mark.parametrize('quality', [[0,255,128,30],[20,21,22,23]])
def test_ab1_full_unsigned_phred_preserved(tmp_path,quality):
    data,_,_=abif('ACGT',quality)
    p=tmp_path/'q.ab1';p.write_bytes(data)
    b=import_reads([ImportInput('ab1',path=p)])
    assert b.complete and b.reads[0].phred==tuple(quality)


@pytest.mark.parametrize('bad', ['quality_short','quality_empty','truncated','bad_magic','bad_directory','duplicate_tag'])
def test_corrupt_ab1_never_missing_quality(tmp_path,bad):
    data,_,_=abif('ACGT',[30]*4)
    if bad=='quality_short': data=abif('ACGT',[30]*3)[0]
    elif bad=='quality_empty': data=abif('ACGT',[])[0]
    elif bad=='truncated': data=data[:-5]
    elif bad=='bad_magic': data=b'BAD!'+data[4:]
    elif bad=='bad_directory': data=data[:26]+struct.pack('>I',999999)+data[30:]
    elif bad=='duplicate_tag': data=_change_tag(data,b'SMPL',1,lambda d,p,e: d.__setitem__(slice(p,p+8),b'PBAS'+struct.pack('>I',2)))
    p=tmp_path/'bad.ab1';p.write_bytes(data)
    b=import_reads([ImportInput('ab1',path=p)])
    assert not b.complete and b.status=='failed' and not b.reads


@pytest.mark.parametrize('damage', ['nonmonotonic','peak_outside','unequal_channels','bad_order','channel_type'])
def test_damaged_trace_retained_diagnostic_not_normal_missing(tmp_path,damage):
    data,_,_=abif('ACGT',[30]*4)
    if damage in {'nonmonotonic','peak_outside'}:
        def mutate(d,p,e):
            offset=e[6]; vals=[2,2,8,11] if damage=='nonmonotonic' else [2,5,8,999]
            d[offset:offset+8]=struct.pack('>4h',*vals)
        data=_change_tag(data,b'PLOC',2,mutate)
    elif damage=='unequal_channels':
        def mutate(d,p,e):
            d[p+12:p+20]=struct.pack('>2I',e[4]-1,e[5]-2)
        data=_change_tag(data,b'DATA',9,mutate)
    elif damage=='bad_order':
        data=_change_tag(data,b'FWO_',1,lambda d,p,e:d.__setitem__(slice(p+20,p+24),b'XXXX'))
    else:
        def mutate(d,p,e):
            d[p+8:p+16]=struct.pack('>2HI',7,4,e[5]//4)
        data=_change_tag(data,b'DATA',9,mutate)
    p=tmp_path/'damage.ab1';p.write_bytes(data)
    b=import_reads([ImportInput('ab1',path=p)])
    assert b.complete,b.reason
    assert b.reads[0].trace.status!='complete' and any('损坏' in w for w in b.reads[0].warnings)
    assert b.reads[0].trace.raw_tags


@pytest.mark.parametrize('mutation', ['empty','U','gap','quality_short','quality_negative','quality_bool',
    'quality_large','hash','trim_outside','empty_trim','boolean_revision','peak_length','unknown_field'])
def test_strict_read_decoder(mutation):
    payload=read('ACGT',[30]*4).to_dict()
    if mutation in {'empty','U','gap'}: payload['raw_sequence']={'empty':'','U':'ACGU','gap':'AC-T'}[mutation]
    elif mutation=='quality_short': payload['phred']=[30]
    elif mutation.startswith('quality_'): payload['phred'][0]={'quality_negative':-1,'quality_bool':True,'quality_large':256}[mutation]
    elif mutation=='hash': payload['sequence_sha256']='0'*64
    elif mutation=='trim_outside': payload['trim']['end0']=5
    elif mutation=='empty_trim': payload['trim']['end0']=0
    elif mutation=='boolean_revision': payload['revision']=True
    elif mutation=='peak_length': payload['trace'].update(status='partial',peak_locations=[1])
    else: payload['unknown']=1
    with pytest.raises(ConsensusValidationError): ReadSnapshot.from_dict(payload)


def test_snapshots_deep_immutable_and_bad_types():
    channels={b:(2,3,4,5,6) for b in 'ACGT'}
    raw={'PBAS2':b'ACGT','nested':{'v':[1,2]}}
    t=TraceSnapshot('complete',(0,1,2,3),channels,'GATC','family',raw)
    channels['A']=(99,);raw['nested']['v'].append(3)
    assert t.channels['A']==(2,3,4,5,6) and t.raw_tags['nested']['v']==(1,2)
    with pytest.raises(TypeError): t.channels['C']=(1,)
    with pytest.raises(ConsensusValidationError): replace(read('ACGT'),revision=True)
    with pytest.raises(ConsensusValidationError): MappingParameters(match=float('nan'))
    with pytest.raises(ConsensusValidationError): MappingLimits(max_candidates=True)
    with pytest.raises(ConsensusValidationError): replace(ReferenceSnapshot.create('ACGT'),origin0=1)


def test_trim_reverse_raw_quality_peak_mapping():
    t=TraceSnapshot('complete',tuple(range(2,26,3)),{b:tuple([2]*28) for b in 'ACGT'},'GATC','family')
    r=read('ATGCCAGT',range(31,39),t)
    trimmed=r.with_trim(TrimSelection(1,7,revision=2,user_modified=True))
    v=trimmed.oriented(-1)
    assert r.raw_sequence=='ATGCCAGT' and r.trim.end0==8
    assert v.sequence=='CTGGCA' and v.raw_indexes==(6,5,4,3,2,1)
    assert v.phred==(37,36,35,34,33,32) and v.peak_samples==(20,17,14,11,8,5)
    assert trimmed.revision==2


def test_automatic_trim_edges_only_and_empty_exclusion():
    r=read('ACGTACGT',[1,2,30,5,30,30,3,4])
    t=suggest_trim(r)
    assert (t.start0,t.end0)==(2,6) and r.with_trim(t).oriented().phred==(30,5,30,30)
    assert suggest_trim(read('ACGT')) is None
    low=read('ACGT',[0]*4); low=low.with_trim(suggest_trim(low))
    result=run('ACGT',low)
    assert result.complete and result.placements[0].status=='excluded' and not result.can_continue


@pytest.mark.parametrize('case',json.loads((FIXTURES/'placement_cases.json').read_text(encoding="utf-8"))['cases'],ids=lambda c:c['id'])
def test_frozen_exact_placements_through_production_mapper(case):
    ref=ReferenceSnapshot.create(case['reference'],topology=case['topology'])
    p=MappingParameters(min_aligned_bases=len(case['read']),min_identity=1,near_score_delta=0)
    result=run(ref,case['read'],parameters=p)
    assert result.complete,result.reason
    # Frozen first-batch cases describe EXACT matches only. A fitting mapper
    # may also find a legitimate gapped interpretation (P07), so compare the
    # exact subset without changing any frozen expected coordinate.
    actual=sorted((c.reference_start_lifted0,c.reference_span,c.strand) for c in result.placements[0].candidates
                  if not c.insertions and not c.deletions and not c.mismatches and not c.unknowns)
    assert actual==sorted(tuple(v) for v in case['expected'])


MAPPING_FIXTURE = json.loads((FIXTURES.parent/'g5_consensus_mapping/affine_cases.json').read_text(encoding="utf-8"))


@pytest.mark.parametrize('case',MAPPING_FIXTURE['cases'],ids=lambda c:c['id'])
def test_all_affine_paths_vs_independent_exhaustive_oracle(case):
    ref, query, topology = case['reference'], case['query'], case['topology']
    p=MappingParameters(**MAPPING_FIXTURE['parameters'])
    expected=exhaustive_fitting(ref,query,topology,p.to_dict())
    assert expected == {(v['start0'],v['span'],v['strand'],v['operations']):v['score'] for v in case['expected']}
    result=run(ReferenceSnapshot.create(ref,topology=topology),query,parameters=p,
               limits=MappingLimits(max_candidates=512,max_traceback_nodes=1_000_000))
    assert result.complete,result.reason
    assert signatures(result)==expected
    assert MappingRun.from_dict(json.loads(json.dumps(result.to_dict())))==result


@pytest.mark.parametrize('ref,query,topology', [
    (''.join(r), ''.join(q), topology) for r in itertools.product('ACN',repeat=3)
    for q in itertools.product('ACN',repeat=2) for topology in ('linear','circular')])
def test_exhaustive_small_input_space(ref,query,topology):
    p=MappingParameters(**MAPPING_FIXTURE['parameters'])
    expected=exhaustive_fitting(ref,query,topology,p.to_dict())
    result=run(ReferenceSnapshot.create(ref,topology=topology),query,parameters=p,
               limits=MappingLimits(max_candidates=512))
    assert result.complete,result.reason
    assert signatures(result)==expected


def test_near_best_location_and_gap_interpretations_are_retained():
    p=MappingParameters(min_aligned_bases=3,min_identity=.5,near_score_delta=5)
    result=run('ACGTACGA','ACGT',parameters=p)
    assert result.complete
    scores={c.score for c in result.placements[0].candidates}
    assert 8 in scores and 3 in scores and result.placements[0].status=='ambiguous'
    gap=run('ACAAAGT','ACAAGT',parameters=MappingParameters(min_aligned_bases=6,min_identity=1,near_score_delta=0))
    assert gap.complete and len(gap.placements[0].candidates)==3
    assert {c.cigar for c in gap.placements[0].candidates}=={'2=1D4=','3=1D3=','4=1D2='}


def test_column_indexes_insertions_deletions_and_circle():
    p=MappingParameters(min_aligned_bases=4,min_identity=1,near_score_delta=0)
    insertion=run('ACGT','ACTGT',parameters=p)
    assert insertion.complete
    candidate=insertion.placements[0].candidates[0]
    column=next(c for c in candidate.columns if c.operation=='I')
    assert column.reference0 is None and column.reference_lifted0 is None and column.raw_index==2 and column.insertion_anchor0==2
    circular=run(ReferenceSnapshot.create('ATGCCAGTTCGA',topology='circular'),'GAATGC',parameters=replace(p,min_aligned_bases=6))
    c=circular.placements[0].candidates[0]
    assert [x.reference_lifted0 for x in c.columns]==[10,11,12,13,14,15]
    assert [x.reference0 for x in c.columns]==[10,11,0,1,2,3]


@pytest.mark.parametrize('limit', ['max_direction_cells','max_total_cells','max_matrix_bytes',
    'max_frontier_nodes','max_traceback_nodes','max_candidates','max_reference_bases','max_read_bases','max_sources','max_evidence_bytes'])
def test_every_resource_limit_is_incomplete_never_no_hit(limit):
    limits=replace(MappingLimits(),**{limit:1})
    reads=(read('AAA'),read('AAA')) if limit=='max_sources' else (read('AAA'),)
    result=map_reads(ReferenceSnapshot.create('AAAAA'),reads,parameters=MappingParameters(min_aligned_bases=3,min_identity=1),limits=limits)
    assert not result.complete and result.status=='resource_limited' and not result.can_continue
    assert '结果不完整' in result.display_message and any(not p.complete for p in result.placements)
    assert all(p.status!='no_hit' for p in result.placements)


@pytest.mark.parametrize('limit', ['task_timeout_seconds','read_timeout_seconds'])
def test_real_timeout_interrupts_calculation(limit):
    result=run('ACGT'*300,'ACGT'*50,parameters=MappingParameters(min_aligned_bases=50),
               limits=replace(MappingLimits(),**{limit:.005}))
    assert not result.complete and result.status=='timed_out' and result.elapsed_seconds<1


def test_live_cancel_from_progress_and_thread_are_bounded():
    token=CancellationToken()
    seen=[]
    def progress(read_id,stage,fraction):
        seen.append(stage)
        if stage=='matrix': token.cancel()
    result=run('ACGT'*300,'ACGT'*60,cancellation=token,progress=progress)
    assert 'matrix' in seen and result.status=='cancelled' and not result.complete
    token=CancellationToken()
    worker=threading.Timer(.02,token.cancel);worker.start()
    try:
        result=run('ACGT'*1000,'ACGT'*200,cancellation=token)
        assert result.status=='cancelled' and result.elapsed_seconds<1
    finally:
        worker.join()


def test_precancel_failed_callback_and_final_cancel():
    token=CancellationToken();token.cancel()
    result=run('ACGT','ACGT',cancellation=token,parameters=MappingParameters(min_aligned_bases=4))
    assert not result.complete and result.status=='cancelled'
    def broken(*args): raise RuntimeError('fixture callback failed')
    result=run('ACGT','ACGT',progress=broken,parameters=MappingParameters(min_aligned_bases=4))
    assert not result.complete and result.status=='failed' and 'callback' in result.reason


def test_context_read_duplicates_and_run_corruption_rejected():
    reference=ReferenceSnapshot.create('ACGT')
    a=read('ACGT')
    with pytest.raises(ConsensusValidationError): map_reads(reference,(a,a))
    with pytest.raises(ConsensusValidationError): map_reads(reference,(a,),context=replace(TaskContext.for_reference(reference),version_id='old'))
    result=map_reads(reference,(a,),parameters=MappingParameters(min_aligned_bases=4,near_score_delta=0))
    for change in ('schema','context','raw_index','score','complete','unknown'):
        payload=result.to_dict()
        if change=='schema': payload['schema_version']=2
        elif change=='context': payload['context']['activation_token']='' 
        elif change=='raw_index': payload['placements'][0]['candidates'][0]['columns'][0]['raw_index']=99
        elif change=='score': payload['placements'][0]['candidates'][0]['score']=123
        elif change=='complete': payload['complete']=False
        else: payload['unknown']=1
        with pytest.raises(ConsensusValidationError): MappingRun.from_dict(payload)


@pytest.mark.parametrize('limit', ['max_file_bytes','max_sources','max_evidence_bytes'])
def test_import_budgets_atomic(limit):
    limits=replace(MappingLimits(),**{limit:1})
    b=import_reads([ImportInput('fasta',text='>a\nACGT\n>b\nACGT')],limits=limits)
    assert not b.complete and b.status=='resource_limited' and not b.reads


def test_import_precancel_timeout_and_file_failure(tmp_path):
    token=CancellationToken();token.cancel()
    b=import_reads([ImportInput('text',text='ACGT')],cancellation=token)
    assert b.status=='cancelled' and not b.reads
    b=import_reads([ImportInput('fasta',text='>x\nACGT')],limits=MappingLimits(task_timeout_seconds=1e-9))
    assert b.status=='timed_out' and not b.reads
    b=import_reads([ImportInput('ab1',path=tmp_path/'absent')])
    assert b.status=='failed' and not b.reads


def test_default_short_read_does_not_bypass_frozen_gate():
    result=run('ACGT','ACGT')
    assert result.complete and result.placements[0].status=='no_hit' and not result.can_continue

INSTRUMENT=FIXTURES.parent/'g5_consensus_instrument'


@pytest.mark.parametrize('name',['3730.ab1','310.ab1'])
def test_public_instrument_fixture_quality_peaks_and_channels(name):
    from Bio import SeqIO
    p=INSTRUMENT/name
    upstream=SeqIO.read(p,'abi')
    b=import_reads([ImportInput('ab1',path=p)])
    assert b.complete,b.reason
    r=b.reads[0]
    assert r.raw_sequence==str(upstream.seq) and r.phred==tuple(upstream.letter_annotations['phred_quality'])
    assert r.trace.status=='complete' and not r.trace.diagnostics
    tags=upstream.annotations['abif_raw']
    assert r.trace.peak_locations==tuple(tags['PLOC2'])
    for i,base in enumerate(tags['FWO_1'].decode('ascii'),9):
        assert r.trace.channels[base]==tuple(tags[f'DATA{i}'])
    assert r.sample==upstream.id
    snapshot=ReadSnapshot.from_dict(json.loads(json.dumps(r.to_dict())))
    assert snapshot==r
    trimmed=r.with_trim(suggest_trim(r))
    v=trimmed.oriented(-1)
    assert v.phred==tuple(r.phred[i]for i in v.raw_indexes)
    assert v.peak_samples==tuple(r.trace.peak_locations[i]for i in v.raw_indexes)


def test_public_instrument_files_fixed_and_source_license_recorded():
    manifest=json.loads((INSTRUMENT/'provenance.json').read_text(encoding="utf-8"))
    assert manifest['version']=='Biopython tag biopython-187'
    assert any(s['file']=='LICENSE.rst' for s in manifest['sources'])
    for s in manifest['sources']:
        assert hashlib.sha256((INSTRUMENT/s['file']).read_bytes()).hexdigest()==s['sha256']


def test_reverse_realistic_length_can_complete_without_wrong_strand_exhaustion():
    rng=random.Random(55)
    ref=''.join(rng.choice('ACGT')for _ in range(1600))
    complement=str.maketrans('ACGT','TGCA')
    reverse=ref[600:1200].translate(complement)[::-1]
    result=run(ref,reverse)
    assert result.complete,result.reason
    p=result.placements[0]
    assert p.status=='unique' and (p.candidates[0].reference_start_lifted0,p.candidates[0].strand)==(600,-1)
    assert result.is_current_context(result.context)
    assert not result.is_current_context(replace(result.context,activation_token='new'))
    assert not result.is_current_context(replace(result.context,window_token='other'))
    assert result.is_current_request(result.reference,result.reads,result.parameters,result.context)
    assert not result.is_current_request(result.reference,result.reads,
                                         replace(result.parameters,near_score_delta=1),result.context)
    altered=result.reads[0].with_trim(TrimSelection(1,599,revision=2,user_modified=True))
    assert not result.is_current_request(result.reference,(altered,),result.parameters,result.context)


def test_signed_abi_signal_preserved_not_confused_with_phred(tmp_path):
    data,_,_=abif('ACGT',[30]*4)
    data=_change_tag(data,b'DATA',9,lambda d,p,e:d.__setitem__(slice(e[6],e[6]+2),struct.pack('>h',-1)))
    p=tmp_path/'signed.ab1';p.write_bytes(data)
    b=import_reads([ImportInput('ab1',path=p)])
    assert b.complete and b.reads[0].trace.status=='complete' and b.reads[0].trace.channels['G'][0]==-1


@pytest.mark.parametrize('damage',['quality_bad','quality_missing','peak_bad'])
def test_public_instrument_derivatives_missing_vs_damaged_in_temp_dir(tmp_path,damage):
    data=(INSTRUMENT/'3730.ab1').read_bytes()
    if damage=='quality_bad':
        def mutate(d,p,e): d[p+12:p+20]=struct.pack('>2I',e[4]-1,e[5]-1)
        data=_change_tag(data,b'PCON',2,mutate)
    elif damage=='quality_missing':
        data=_change_tag(data,b'PCON',2,lambda d,p,e:d.__setitem__(slice(p,p+4),b'QQQQ'))
    else:
        def mutate(d,p,e): d[e[6]:e[6]+4]=struct.pack('>2h',5,5)
        data=_change_tag(data,b'PLOC',2,mutate)
    p=tmp_path/'instrument_derivative.ab1';p.write_bytes(data)
    b=import_reads([ImportInput('ab1',path=p)])
    if damage=='quality_bad': assert not b.complete and b.status=='failed'
    elif damage=='quality_missing': assert b.complete and b.reads[0].phred is None and any('PCON2' in w for w in b.reads[0].warnings)
    else: assert b.complete and b.reads[0].trace.status=='partial' and any('损坏' in w for w in b.reads[0].warnings)


def test_disk_mapping_snapshot_roundtrip_and_failed_write_keeps_source(tmp_path,monkeypatch):
    from sproutgene.core.sgene_format import export_sgene, import_sgene_document
    from sproutgene.core.project_model import SequenceProject
    from sproutgene.core.design_workspace import DesignWorkspace
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    r=run('ATGCCAGTTCGA','ATGCCAGT',parameters=MappingParameters(min_aligned_bases=6))
    record=SeqRecord(Seq(r.reference.sequence),id='reference',annotations={'molecule_type':'DNA','topology':'linear','mapping_test':r.to_dict()})
    record.features=[SeqFeature(SimpleLocation(1,5),type='misc_feature')]
    project=SequenceProject.create('mapping-transport',r.reference.sequence,topology='linear')
    workspace=DesignWorkspace()
    p=tmp_path/'transport.sgene'
    export_sgene(record,p,project=project,design_workspace=workspace)
    restored=import_sgene_document(p)
    assert MappingRun.from_dict(restored[0].annotations['mapping_test'])==r
    old=p.read_bytes()
    import sproutgene.core.sgene_format as store
    original=store.os.replace
    def fail(*args): raise OSError('fixture atomic save failure')
    monkeypatch.setattr(store.os,'replace',fail)
    with pytest.raises(OSError): export_sgene(record,p,project=project,design_workspace=workspace)
    assert p.read_bytes()==old
    monkeypatch.setattr(store.os,'replace',original)
    export_sgene(record,p,project=project,design_workspace=workspace)
    assert MappingRun.from_dict(import_sgene_document(p)[0].annotations['mapping_test'])==r
    # Test-only transport metadata is not the future consensus persistence/UI.


def test_entire_result_archive_budget_checked_after_mapping():
    from sproutgene.core.sanger_consensus_models import bounded_json_size
    a=read('ATGCCAGT')
    reference=ReferenceSnapshot.create('ATGCCAGTTCGA')
    p=MappingParameters(min_aligned_bases=6)
    baseline=map_reads(reference,(a,),parameters=p)
    assert baseline.complete
    full_size=bounded_json_size(baseline,10**9)
    small=replace(MappingLimits(),max_evidence_bytes=full_size-100)
    assert bounded_json_size((reference,(a,),p,small,baseline.context),10**9)<small.max_evidence_bytes
    result=map_reads(reference,(a,),parameters=p,limits=small)
    assert not result.complete and result.status=='resource_limited' and '证据' in result.reason


def test_import_cancel_during_text_scan_preserves_existing():
    # Synchronize with a mid-scan checkpoint instead of racing a 5 ms timer.
    scanning = threading.Event()
    cancelled = threading.Event()

    class ScanToken(CancellationToken):
        checks = 0

        def raise_if_cancelled(self):
            self.checks += 1
            if self.checks == 1000:
                scanning.set()
                assert cancelled.wait(5), "Cancellation thread did not respond"
            super().raise_if_cancelled()

    token = ScanToken()
    existing = read('ACGT')
    payload = '>large\n' + ('ACGT\n' * 100_000)

    def cancel_during_scan():
        if scanning.wait(5):
            token.cancel()
            cancelled.set()

    worker = threading.Thread(target=cancel_during_scan)
    worker.start()
    try:
        batch = import_reads([ImportInput('fasta', text=payload)], existing=(existing,), cancellation=token)
        assert scanning.is_set() and cancelled.is_set()
        assert not batch.complete and batch.status == 'cancelled' and batch.reads == (existing,)
    finally:
        worker.join()



def test_fractional_scoring_preserves_complete_candidate_scores():
    p=MappingParameters(min_aligned_bases=1,min_identity=.5,match=2.5,mismatch=-1.75,gap_open=-2.25,gap_extend=-.5,near_score_delta=2)
    ref,query='ACGT','AGT'
    expected=exhaustive_fitting(ref,query,'linear',p.to_dict())
    result=run(ref,query,parameters=p,limits=MappingLimits(max_candidates=512))
    assert result.complete,result.reason
    assert signatures(result)==expected


def test_large_integer_scoring_does_not_round_away_mismatch_penalty():
    p=MappingParameters(min_aligned_bases=4,min_identity=.5,match=2**24,near_score_delta=0)
    result=run('ACGT','ACGA',parameters=p)
    assert result.complete,result.reason
    assert all(c.score==3*2**24-3 for c in result.placements[0].candidates)
    assert result.placements[0].candidates
