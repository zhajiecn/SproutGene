"""CM3 scientific eligibility, counting and frozen dataset invariants."""
from collections import Counter
import importlib.util
from itertools import product
import json
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT/'docs/commercial_readiness/data/build_independent_codon_usage.py'
spec = importlib.util.spec_from_file_location('cm3_build', SCRIPT)
build = importlib.util.module_from_spec(spec)
spec.loader.exec_module(build)


@pytest.mark.parametrize('seq,header,table,reason', [
    ('ATGGCNTAA','',1,'ambiguous_bases'),
    ('ATGGCTTA','',1,'invalid_length_or_frame'),
    ('ATGGCTGCT','',1,'missing_terminal_stop'),
    ('ATGTAGGCTTAA','',1,'internal_stop'),
    ('ATGGCTTAA','[pseudo=true]',1,'pseudo'),
    ('ATGGCTTAA',"[partial=5']",1,'partial_or_fuzzy'),
    ('ATGGCTTAA','[location=join(<1..6,10..12)]',1,'partial_or_fuzzy'),
    ('ATGGCTTAA','[exception=ribosomal slippage]',1,'annotated_exception'),
    ('ATGGCTTAA','[transl_except=(pos:4..6,aa:Sec)]',1,'annotated_exception'),
    ('ATGGCTTAA','[transl_table=4]',1,'different_genetic_code'),
    ('GTGGCTTAA','',1,'invalid_start'),
    ('GTGGCTTAA','',11,None),
    ('ATGGCTTAA','[protein=partially modified pseudouridine synthase]',1,None),
])
def test_eligibility(seq, header, table, reason):
    assert build.rejection(seq,header,table) == reason


def test_count_denominator_and_alternative_bacterial_initiation():
    records = [SeqRecord(Seq('ATGGCTGCTTAA'),id='a'),
               SeqRecord(Seq('GTGGCTTAG'),id='b'),
               SeqRecord(Seq('ATGAAATGA'),id='bad',description='[partial=3\']')]
    counts,qc,_ = build.count_sequences(records,11)
    assert {c:n for c,n in counts.items() if n} == {
        'ATG':1,'GTG':1,'GCT':3,'TAA':1,'TAG':1}
    assert sum(counts.values()) == 7
    assert sum(counts[c] for c in ('TAA','TAG','TGA')) == 2
    assert qc == {'input_cds_count':3,'accepted_cds_count':2,'excluded_partial_or_fuzzy':1}
    # Actual GTG DNA codon stays GTG in statistics even though bacterial
    # initiation translates it as methionine; this is not a protein tally.


def test_reference_chromosome_selection_excludes_alt_and_mito(tmp_path):
    report = tmp_path/'report.txt'
    report.write_text(
        '1\tassembled-molecule\t1\tChromosome\tGB.1\t=\tNC.1\tPrimary Assembly\t99\tchr1\n'
        'MT\tassembled-molecule\tMT\tMitochondrion\tGBM.1\t=\tNCM.1\tnon-nuclear\t9\tchrM\n'
        'alt\talternate-scaffold\t1\tChromosome\tGBA.1\t=\tNCA.1\tALT_REF_LOCI_1\t9\tna\n')
    selected = build.primary_chromosomes(report)
    assert selected == {'GB.1','NC.1'}
    assert build.rejection('ATGGCTTAA','lcl|NC.1_cds_p_1',1,selected) is None
    assert build.rejection('ATGGCTTAA','lcl|NCM.1_cds_p_1',1,selected) == 'not_primary_nuclear_chromosome'


def test_frozen_reference_counts_and_full_61_positive_frequencies():
    data = json.loads((ROOT/'sproutgene/core/data/independent_codon_usage_v1.json').read_text())
    codons = {''.join(c) for c in product('ACGT',repeat=3)}
    stops = {'TAA','TAG','TGA'}
    assert set(data['species']) == {'E. coli','Human','S. cerevisiae','P. pastoris'}
    assert data['dataset_id'] == 'sproutgene-independent-reference-cds-v1'
    assert data['unit'] == 'per_thousand_total_cds_triplets_including_terminal_stops'
    expected = {'E. coli':(4294,1330718),'Human':(129440,89960790),
                'S. cerevisiae':(5955,2853391),'P. pastoris':(5051,2492261)}
    for name,row in data['species'].items():
        assert (row['cds_count'],row['codon_count']) == expected[name]
        assert set(row['counts']) == codons
        assert set(row['frequencies']) == codons-stops
        assert all(isinstance(n,int) and n >= 0 for n in row['counts'].values())
        assert all(n > 0 for n in row['frequencies'].values())
        assert sum(row['counts'].values()) == row['codon_count']
        assert sum(row['counts'][c] for c in stops) == row['cds_count'] == row['terminal_stop_count']
        assert row['sense_codon_count'] + row['terminal_stop_count'] == row['codon_count']
        assert row['qc']['input_cds_count'] == sum(v for k,v in row['qc'].items() if k != 'input_cds_count')
        assert sum(row['frequencies'].values()) == pytest.approx(
            1000*row['sense_codon_count']/row['codon_count'],abs=1e-6)
        for c,f in row['frequencies'].items():
            assert f == pytest.approx(1000*row['counts'][c]/row['codon_count'],abs=1e-8)
    kp = data['species']['P. pastoris']
    assert kp['taxonomy_id'] == kp['species_taxonomy_id'] == '4922'
    assert kp['assembly_accession'] == 'GCA_001708105.1'
    assert 'ATCC 28485' in kp['strain']
