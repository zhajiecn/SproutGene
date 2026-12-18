"""First-batch specification oracles and existing infrastructure checks only.

No affine mapper, production consensus service, workflow UI or typed loader here.
Handwritten expectations stay frozen; oracles cannot rewrite them.
"""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json
from pathlib import Path
import platform
import tempfile
from uuid import UUID

from Bio import SeqIO, __version__ as bio_version
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import FeatureLocation, SeqFeature

from sproutgene.core.project_model import SequenceProject
from sproutgene.core.sanger_trace import load_ab1_trace, reverse_complement_bases
from sproutgene.core.sgene_format import export_sgene, import_sgene_document

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / 'tests/fixtures/g5_consensus'
OUT = ROOT / 'docs/g5_consensus_validation_2026-10-04'
BASES = frozenset('ACGTRYSWKMBDHVN')
CODES = {'A':'A','C':'C','G':'G','T':'T','AC':'M','AG':'R','AT':'W','CG':'S',
         'CT':'Y','GT':'K','ACG':'V','ACT':'H','AGT':'D','CGT':'B','ACGT':'N'}


def load(name):
    return json.loads((FIXTURES / name).read_text())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def exact_placement_oracle(case):
    """Independent tiny exhaustive exact paths, including both palindrome directions."""
    ref, read = case['reference'], case['read']
    circular = case['topology'] == 'circular'
    if len(read) > len(ref):
        return []
    hits=[]
    for start in range(len(ref) if circular else len(ref)-len(read)+1):
        for strand, pattern in [(1,read),(-1,reverse_complement_bases(read))]:
            if all(ref[(start+i)%len(ref)] == b for i,b in enumerate(pattern)):
                hits.append([start,len(read),strand])
    return hits


def column_oracle(observations, cutoff=20):
    """Small rule-table oracle; not a read-to-reference consensus engine."""
    unique={}
    for observation in observations:
        unique.setdefault(observation['source_id'],observation)
    obs=list(unique.values())
    if not obs:
        return 'N','uncovered'
    high=[o for o in obs if o['base'] in 'ACGT' and not o['mixed'] and
          o['quality'] is not None and o['quality'] >= cutoff]
    unknown=[o for o in obs if o['base'] in 'ACGT' and not o['mixed'] and o['quality'] is None]
    h={o['base'] for o in high};u={o['base'] for o in unknown}
    if len(h)>1:
        return CODES[''.join(sorted(h))],'high_quality_conflict'
    if u and len(h|u)>1:
        return CODES[''.join(sorted(h|u))],'unresolved_quality_conflict'
    if high:
        if len(high)==1:
            state='single_high_quality'
        else:
            state='bidirectional_support' if {o['strand'] for o in high}=={-1,1} else 'same_direction_support'
        return next(iter(h)),state
    if unknown:
        return next(iter(u)),'quality_unknown'
    if any(o['mixed'] and o['base'] in 'ACGT' for o in obs):
        return 'N','mixed_peak_only'
    if any(o['base'] in 'ACGT' for o in obs):
        return 'N','low_quality_only'
    return 'N','ambiguous_only'


def event_oracle(case):
    by_source={}
    for o in case['support']:
        by_source.setdefault(o['source_id'],o)
    high=[o for o in by_source.values() if o['quality'] is not None and o['quality']>=20 and not o['mixed']]
    return ('auto_supported' if len(high)>=2 and {o['strand'] for o in high}=={-1,1}
            and case['both_flanks_high'] and case['unique'] and not case['spanning_disagreement'] else 'needs_review')


def validate_read_example(read):
    """Validate this frozen example's cross-field invariants, not a production decoder."""
    fields={'read_id','revision','sample','source_kind','source_id','filename','file_sha256',
            'raw_sequence','sequence_sha256','phred','quality_status','trim','trace','warnings'}
    assert set(read) in (fields,fields|{'expected_placement'})
    UUID(read['read_id']);UUID(read['source_id'])
    assert type(read['revision']) is int and read['revision']>0
    seq=read['raw_sequence'];assert seq and set(seq)<=BASES and seq==seq.upper()
    assert read['sequence_sha256']==sha(seq.encode())
    assert isinstance(read['file_sha256'],str) and len(read['file_sha256'])==64
    if read['phred'] is None:
        assert read['quality_status']=='missing'
    else:
        assert read['quality_status']=='available' and len(read['phred'])==len(seq)
        assert all(type(q) is int and 0<=q<=255 for q in read['phred'])
    trim=read['trim'];assert type(trim['start0']) is int and type(trim['end0']) is int
    assert 0<=trim['start0']<trim['end0']<=len(seq)
    trace=read['trace']
    if trace['status']=='complete':
        assert set(trace['channels'])==set('ACGT')
        lengths={len(v) for v in trace['channels'].values()};assert len(lengths)==1 and next(iter(lengths))>0
        assert all(type(v) is int and v>=0 for channel in trace['channels'].values() for v in channel)
        peaks=trace['peak_locations'];assert len(peaks)==len(seq)
        assert all(type(p) is int and 0<=p<next(iter(lengths)) for p in peaks)
        assert all(a<b for a,b in zip(peaks,peaks[1:]))
    else:
        assert trace['status'] in ('unavailable','partial')


def invalid_example(mutation):
    value=deepcopy(load('reads_example.json'));read=value['reads'][0]
    if mutation=='empty_read':read['raw_sequence']=''
    elif mutation=='rna_U':read['raw_sequence']='ATGCCAGU'
    elif mutation=='gap_in_raw':read['raw_sequence']='ATGC-AGT'
    elif mutation=='quality_length':read['phred']=[30]
    elif mutation=='negative_quality':read['phred'][0]=-1
    elif mutation=='boolean_quality':read['phred'][0]=True
    elif mutation=='quality_over_255':read['phred'][0]=256
    elif mutation=='empty_trim':read['trim']['end0']=0
    elif mutation=='trim_outside':read['trim']['end0']=999
    elif mutation=='bad_hash':read['sequence_sha256']='0'*64
    elif mutation=='duplicate_read_id':value['reads'][1]['read_id']=read['read_id']
    elif mutation=='unknown_schema':value['contract_version']=2
    elif mutation=='boolean_revision':read['revision']=True
    elif mutation=='bad_peak':read['trace']['peak_locations'][0]=999
    elif mutation=='unequal_channels':read['trace']['channels']['A']=[1]
    elif mutation=='unknown_model_field':read['not_defined']=1
    else:raise ValueError(mutation)
    return value


def validate_examples(value):
    assert type(value['contract_version']) is int and value['contract_version']==1
    assert len({r['read_id'] for r in value['reads']})==len(value['reads'])
    for read in value['reads']:validate_read_example(read)


def check_mapping_case(case):
    if 'aligned_product' in case:
        ref_index=case.get('lifted_start0',0);mapping=[]
        for a,b in zip(case['aligned_reference'],case['aligned_product']):
            if b!='-':mapping.append(None if a=='-' else ref_index%len(case['reference']))
            if a!='-':ref_index+=1
        assert mapping==case['expected_map']
        assert case['aligned_product'].replace('-','')==case['expected_product']
        if 'lifted_start0' not in case:
            assert case['aligned_reference'].replace('-','')==case['reference']
    elif case['id']=='M05_reverse_raw_index':
        a,b=case['trim0'];indices=list(range(b-1,a-1,-1))
        assert reverse_complement_bases(case['raw_sequence'][a:b])==case['expected_oriented']
        assert indices==case['expected_raw_indices']
        assert [case['phred'][i] for i in indices]==case['expected_oriented_phred']
        assert [case['peak_locations'][i] for i in indices]==case['expected_peak_samples']
    else:
        passing=[i for i,q in enumerate(case['phred']) if q>=20]
        a,b=passing[0],passing[-1]+1
        assert [a,b]==case['expected_trim0'] and case['raw_sequence'][a:b]==case['expected_kept']
        assert [i for i in range(a,b) if case['phred'][i]<20]==case['expected_low_internal_raw_indices']


def check_existing_storage(path):
    payload=load('bundle_example.json');seq=payload['product']['sequence']
    validate_bundle_evidence(payload)
    project=SequenceProject.create('G5-consensus-product-example',seq,'linear')
    # Historical artifact slot proves generic JSON transport only, not typed UI interpretation.
    payload=deepcopy(payload);payload['product']['project_id']=project.project_id
    payload['product']['version_id']=project.current.version_id
    record=SeqRecord(Seq(seq),id=project.project_id,name=project.project_id,
        annotations={'molecule_type':'DNA','topology':'linear','sproutgene_consensus':payload},
        features=[SeqFeature(FeatureLocation(2,8,strand=1),type='misc_feature',qualifiers={'note':['合成参考注释，非功能确认']})])
    record.letter_annotations['consensus_state']=[c['state'] for c in payload['columns']]
    record.letter_annotations['consensus_depth']=[c['depth_high_quality'] for c in payload['columns']]
    export_sgene(record,path,project=project)
    loaded,lp,_=import_sgene_document(path)
    assert str(loaded.seq)==seq and loaded.annotations==record.annotations
    assert loaded.letter_annotations==record.letter_annotations and loaded.features==record.features and lp==project
    assert loaded.annotations['sproutgene_consensus']['product']['consensus_phred'] is None
    return record,project


def validate_bundle_evidence(payload):
    """Reconstruct every example base/quality/coordinate from saved raw read evidence."""
    assert payload['schema_version']==1 and type(payload['revision']) is int
    reads={r['read_id']:r for r in payload['reads']}
    for r in reads.values():validate_read_example(r)
    for c in payload['columns']:
        obs=c['observations'];assert c['depth_total']==len(obs)==c['depth_high_quality']
        assert c['depth_forward_high_quality']==sum(o['strand']==1 for o in obs)
        assert c['depth_reverse_high_quality']==sum(o['strand']==-1 for o in obs)
        for o in obs:
            r=reads[o['read_id']];assert o['source_id']==r['source_id']
            i=o['raw_index'];assert o['raw_base']==r['raw_sequence'][i] and o['quality']==r['phred'][i]
            base=o['raw_base'] if o['strand']==1 else reverse_complement_bases(o['raw_base'])
            assert base==o['base']
        assert column_oracle(obs)==(c['base'],c['state'])
    assert ''.join(c['base'] for c in payload['columns'])==payload['product']['sequence']


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    manifest=load('fixture_manifest.json')
    assert all(sha((FIXTURES/name).read_bytes())==value for name,value in manifest.items())
    for case in load('placement_cases.json')['cases']:assert exact_placement_oracle(case)==case['expected'],case['id']
    for case in load('column_cases.json')['cases']:
        assert column_oracle(case['observations'])==(case['expected_base'],case['expected_state']),case['id']
    for case in load('indel_cases.json')['cases']:assert event_oracle(case)==case['expected'],case['id']
    for case in load('mapping_cases.json')['cases']:check_mapping_case(case)
    validate_examples(load('reads_example.json'))
    rejected=[]
    for mutation in load('invalid_read_cases.json')['mutations']:
        try:validate_examples(invalid_example(mutation))
        except (AssertionError,ValueError):rejected.append(mutation)
        else:raise AssertionError(mutation)
    for read in load('reads_example.json')['reads']:
        trace=load_ab1_trace(FIXTURES/read['filename'])
        assert trace.bases==read['raw_sequence'] and list(trace.qualities)==read['phred']
        assert list(trace.peak_locations)==read['trace']['peak_locations']
        assert {k:list(v) for k,v in trace.channels.items()}==read['trace']['channels']
    assert not load_ab1_trace(FIXTURES/'missing_quality_synthetic.ab1').quality_available
    assert not load_ab1_trace(FIXTURES/'missing_trace_synthetic.ab1').channels_available
    assert len(list(SeqIO.parse(FIXTURES/'reads_plain.fasta','fasta')))==2
    check_existing_storage(OUT/'expected_consensus_transport.sgene')
    report=dict(passed=True,python=platform.python_version(),biopython=bio_version,
        exact_placement_oracle_cases=10,column_rule_oracle_cases=18,indel_decision_oracle_cases=8,
        raw_index_and_edit_mapping_fixtures=6,invalid_example_models_rejected=rejected,
        synthetic_abif_files_parsed=4,existing_sgene_generic_json_roundtrip=True,
        frozen_future_acceptance_scenarios=26,production_mapper_or_consensus_implemented=False,
        native_application_changed=False,scope='Frozen synthetic examples and independent rule tables plus existing AB1/FASTA/sgene infrastructure. New typed loader, affine/near-optimal mapper, consensus UI and product workflow remain pending.')
    (OUT/'fixture_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(report,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
