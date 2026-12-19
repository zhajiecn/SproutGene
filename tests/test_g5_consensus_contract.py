"""G5 consensus first-batch fixture/infrastructure baseline, not implementation tests."""
from copy import deepcopy
import hashlib
import json

import pytest
from Bio import SeqIO
from sproutgene.core.alignment import AlignmentRequest, AlignmentService
from sproutgene.core.sanger_trace import load_ab1_trace
from sproutgene.core.sgene_format import import_sgene_document, export_sgene
from sproutgene.core.tasks import CancellationToken, TaskCancelled
from scripts.validate_g5_consensus_baseline import (
    FIXTURES,load,exact_placement_oracle,column_oracle,event_oracle,check_mapping_case,
    validate_examples,invalid_example,check_existing_storage,
)


@pytest.mark.parametrize('case',load('placement_cases.json')['cases'],ids=lambda c:c['id'])
def test_handwritten_exact_reference_placements(case):
    assert exact_placement_oracle(case)==case['expected']


@pytest.mark.parametrize('case',load('column_cases.json')['cases'],ids=lambda c:c['id'])
def test_handwritten_column_rule_table(case):
    assert column_oracle(case['observations'])==(case['expected_base'],case['expected_state'])
    # A different reference cannot supply a vote: the oracle receives observations only.
    assert case['reference_base']=='T'


@pytest.mark.parametrize('case',load('indel_cases.json')['cases'],ids=lambda c:c['id'])
def test_handwritten_indel_review_rules(case):
    assert event_oracle(case)==case['expected']


@pytest.mark.parametrize('case',load('mapping_cases.json')['cases'],ids=lambda c:c['id'])
def test_pre_aligned_handwritten_coordinate_maps(case):
    check_mapping_case(case)


@pytest.mark.parametrize('mutation',load('invalid_read_cases.json')['mutations'])
def test_invalid_example_cross_field_invariants(mutation):
    with pytest.raises((AssertionError,ValueError)):
        validate_examples(invalid_example(mutation))


@pytest.mark.parametrize('read',load('reads_example.json')['reads'],ids=lambda r:r['sample'])
def test_existing_binary_abif_parser_recovers_frozen_synthetic_signal(read):
    trace=load_ab1_trace(FIXTURES/read['filename'])
    assert trace.bases==read['raw_sequence'] and list(trace.qualities)==read['phred']
    assert list(trace.peak_locations)==read['trace']['peak_locations']
    assert {k:list(v) for k,v in trace.channels.items()}==read['trace']['channels']
    assert trace.mixed_peak_indices()==()


@pytest.mark.parametrize('name,quality,signals',[
    ('missing_quality_synthetic.ab1',False,True),('missing_trace_synthetic.ab1',True,False)])
def test_existing_parser_preserves_explicit_missing_data(name,quality,signals):
    trace=load_ab1_trace(FIXTURES/name)
    assert trace.quality_available==quality and trace.channels_available==signals
    if not quality:
        assert trace.qualities==() and trace.trim_suggestion() is None


def test_fasta_read_records_have_no_invented_phred():
    with (FIXTURES / "reads_plain.fasta").open(encoding="utf-8") as stream:
        records = list(SeqIO.parse(stream, "fasta"))
    assert [str(r.seq) for r in records]==['ATGCCAGT','TCGAACTG']
    assert all('phred_quality' not in r.letter_annotations for r in records)


def test_valid_missing_quality_example_is_distinct_from_low_quality_zero():
    value=deepcopy(load('reads_example.json'))
    value['reads'][0].update(phred=None,quality_status='missing')
    validate_examples(value)
    assert column_oracle([dict(source_id='r',base='A',quality=None,strand=1,mixed=False)])[1]=='quality_unknown'
    assert column_oracle([dict(source_id='r',base='A',quality=0,strand=1,mixed=False)])[1]=='low_quality_only'


def test_generic_sgene_transport_survives_external_read_removal(tmp_path):
    paths=[]
    for read in load('reads_example.json')['reads']:
        dest=tmp_path/read['filename'];dest.write_bytes((FIXTURES/read['filename']).read_bytes());paths.append(dest)
    dest=tmp_path/'product.sgene';record,project=check_existing_storage(dest)
    for p in paths:p.unlink()
    loaded,lp,_=import_sgene_document(dest)
    assert loaded.annotations==record.annotations and loaded.letter_annotations==record.letter_annotations and lp==project
    assert loaded.annotations['sproutgene_consensus']['reads'][1]['trace']['channels']['G']
    assert loaded.annotations['sproutgene_consensus']['product']['full_bidirectional_support'] is False


def test_actual_atomic_save_failure_preserves_prior_consensus_snapshot(tmp_path,monkeypatch):
    import sproutgene.core.sgene_format as sf
    path=tmp_path/'product.sgene';record,project=check_existing_storage(path);before=path.read_bytes()
    record.annotations['sproutgene_consensus']['manual_decisions']=[{'reason':'未提交的合成测试'}]
    def fail_replace(*args):raise OSError('injected atomic replace failure')
    with monkeypatch.context() as m:
        m.setattr(sf.os,'replace',fail_replace)
        with pytest.raises(OSError,match='atomic replace'):
            export_sgene(record,path,project=project)
    assert path.read_bytes()==before and not list(tmp_path.glob('*.tmp'))
    export_sgene(record,path,project=project)
    assert import_sgene_document(path)[0].annotations==record.annotations


def test_existing_pre_cancelled_alignment_cannot_produce_a_result():
    token=CancellationToken();token.cancel()
    with pytest.raises(TaskCancelled):
        AlignmentService().align(AlignmentRequest('ATGCCAGT','ATGCCA'),token)


def test_existing_multiple_optima_are_a_flag_not_an_enumerated_placement_set():
    result=AlignmentService().align(AlignmentRequest('ATGCCATGCC','ATGCC',mode='local'))
    assert result.multiple_optimal_solutions and result.reference_start in (0,5)
    # The full two-location oracle is a requirement for the new mapper, not delivered by this result.
    assert len(exact_placement_oracle(load('placement_cases.json')['cases'][2]))==2


def test_fourth_batch_integrates_consensus_metadata_dirty_tracking(tmp_path):
    from sproutgene.core.document_session import DocumentSession,feature_signature
    record,project=check_existing_storage(tmp_path/'base.sgene')
    session=DocumentSession(record=record,project=project,saved_project=project,
        saved_sequence=str(record.seq),saved_features=feature_signature(record.features))
    record.annotations['sproutgene_consensus']['manual_decisions']=[{'reason':'baseline only'}]
    assert session.dirty
    # The fourth batch closes the explicitly documented first-batch gap.


def test_fixture_hashes_and_future_acceptance_matrix_remain_explicit():
    for name,digest in load('fixture_manifest.json').items():
        assert hashlib.sha256((FIXTURES/name).read_bytes()).hexdigest()==digest
    scenarios=load('acceptance_scenarios.json')['scenarios']
    assert len(scenarios)==26 and len({s['id'] for s in scenarios})==26
    assert all(s['status']=='pending_implementation' for s in scenarios)
