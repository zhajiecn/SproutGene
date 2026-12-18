"""Verify newly constructed CM3 demo independently of its creator script."""
import hashlib
from itertools import product
from pathlib import Path

from Bio import SeqIO
from Bio.Restriction import BamHI, EcoRI, HindIII, XhoI, NotI, NdeI, NcoI
from Bio.Seq import Seq
import pytest

from sproutgene.core.cloning import ligate_fragments
from sproutgene.core.enzymes import digest_sequence
from sproutgene.core.pcr_results import PCRParameters, PCRTemplate, simulate_pcr

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT/'test_plasmid.gb'


def test_whole_sequence_reconstructs_from_explicit_hash_inputs():
    # This uses no creator module or legacy plasmid sequence. The independent
    # oracle enumerates bytes and standard-code codons directly.
    seed = 'SproutGene CM3 artificial teaching fixture v1 2026-10-08'
    nonce = 52
    def bytes_for(domain,n):
        result = b''
        for counter in range((n+31)//32):
            key = '\0'.join((seed,str(nonce),domain,str(counter))).encode()
            result += hashlib.sha256(key).digest()
        return result[:n]
    dna = ['ACGT'[b & 3] for b in bytes_for('backbone',2905)]
    sense = sorted(''.join(c) for c in product('ACGT',repeat=3)
                   if ''.join(c) not in {'TAA','TAG','TGA'})
    orfs = [(134,176,1,'demo_ORF_short'),(224,353,1,'demo_ORF_A'),
            (469,583,1,'demo_ORF_B'),(591,756,1,'demo_ORF_C'),
            (757,1552,1,'demo_ORF_D'),(1684,2902,-1,'demo_ORF_reverse')]
    for start,end,strand,label in orfs:
        seq = 'ATG'+''.join(sense[b % 61] for b in bytes_for(label,(end-start)//3-2))+'TAA'
        if strand == -1:
            seq = seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
        dna[start:end] = seq
    for start,motif in [(20,'GGATCC'),(68,'AAGCTT'),(128,'CTCGAG'),
                        (218,'GAATTC'),(353,'GCGGCCGC'),(585,'CATATG'),(1552,'CCATGG')]:
        dna[start:start+len(motif)] = motif
    expected = ''.join(dna)
    rec = SeqIO.read(FIXTURE,'genbank')
    assert str(rec.seq) == expected
    assert hashlib.sha256(expected.encode()).hexdigest() == 'e4074da75e972fa3d072ac5d382a3ab9abbde5dc43102c8b2e347105fecebba1'


def test_all_artificial_cds_have_truthful_complete_translation():
    rec = SeqIO.read(FIXTURE,'genbank')
    assert rec.name == 'SGSyntheticDemo'
    assert len(rec) == 2905 and len(rec.features) == 19
    assert rec.annotations['topology'] == 'circular'
    assert rec.annotations['molecule_type'] == 'DNA'
    cds = [f for f in rec.features if f.type == 'CDS']
    assert len(cds) == 6 and any(f.location.strand == -1 for f in cds)
    for feature in rec.features:
        assert 0 <= int(feature.location.start) < int(feature.location.end) <= len(rec)
        assert 'Artificial' in feature.qualifiers['note'][0]
    for feature in cds:
        peptide = str(feature.extract(rec.seq).translate(table=1,cds=True))
        assert '*' not in peptide
        assert feature.qualifiers['translation'] == [peptide]
        assert feature.qualifiers['product'] == ['artificial demonstration peptide']


def test_literal_sites_and_real_restriction_search_agree():
    seq = SeqIO.read(FIXTURE,'genbank').seq
    for enzyme,start,motif in [(BamHI,20,'GGATCC'),(HindIII,68,'AAGCTT'),
                              (XhoI,128,'CTCGAG'),(EcoRI,218,'GAATTC'),
                              (NotI,353,'GCGGCCGC'),(NdeI,585,'CATATG'),(NcoI,1552,'CCATGG')]:
        text = str(seq)+str(seq[:len(motif)-1])
        assert [i for i in range(len(seq)) if text[i:i+len(motif)] == motif] == [start]
        assert enzyme.search(seq,linear=False) == [start+enzyme.fst5+1]
    assert EcoRI.search(seq,linear=False) == [220]
    assert BamHI.search(seq,linear=False) == [22]


def test_actual_cut_and_ligation_preserve_complete_circle():
    seq = str(SeqIO.read(FIXTURE,'genbank').seq)
    res = digest_sequence(seq,len(seq),circular=True,
                          selected_enzymes=[('EcoRI',[220]),('BamHI',[22])])
    assert sorted(f.length for f in res.fragments) == [198,2707]
    assert sum(len(f.full_seq) for f in res.fragments) == len(seq)
    out = ligate_fragments(res.fragments,circular=True)
    assert out['success']
    assert seq in out['sequence']+out['sequence']


@pytest.mark.parametrize('forward_start,reverse_start',[(100,300),(500,700)])
def test_existing_pcr_consumer_windows_match_independent_substring_oracle(forward_start,reverse_start):
    rec = SeqIO.read(FIXTURE,'genbank')
    sequence = str(rec.seq)
    report = simulate_pcr(PCRTemplate.from_record(rec),sequence[forward_start:forward_start+20],
        str(Seq(sequence[reverse_start:reverse_start+20]).reverse_complement()),PCRParameters())
    expected = sequence[forward_start:reverse_start+20]
    assert any(product.sequence == expected for product in report.products)


def test_real_ui_opens_truthful_labels_and_draws_features(stable_qapplication):
    from sproutgene.ui.main_window import MainWindow
    window = MainWindow()
    try:
        window._open_file(str(FIXTURE))
        info = window._info_view.toPlainText()
        assert all(x in info for x in ('SGSyntheticDemo','2,905 bp','circular',
                                      '特征数量: 19','BamHI','demo_ORF_A','demo_ORF_reverse'))
        assert window._record.name == 'SGSyntheticDemo'
        assert len(window._record.features) == 19
        assert window._seq_view._features
    finally:
        window.close()
