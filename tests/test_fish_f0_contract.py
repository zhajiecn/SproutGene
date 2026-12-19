"""F0 固定参考夹具的独立一致性验证；正式候选/筛查服务在 F1/F2 实现。"""

import hashlib
import json
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt


ROOT = Path(__file__).resolve().parents[1] / "docs" / "fish_design"


def _manifest():
    return json.loads((ROOT / "reference_manifest.json").read_text())


def _fixture():
    return json.loads((ROOT / "fixtures" / "f0_cases.json").read_text())


def test_public_reference_and_synthetic_files_match_frozen_manifest():
    manifest = _manifest()
    target = manifest["public_target_fixture"]
    path = ROOT / target["fasta_path"]
    record = SeqIO.read(path, "fasta")
    assert record.id == target["accession_version"] == "NM_001101.5"
    assert len(record.seq) == target["length_nt"] == 1812
    assert hashlib.sha256(path.read_bytes()).hexdigest() == target["file_sha256"]
    assert hashlib.sha256(str(record.seq).upper().encode()).hexdigest() == target[
        "sequence_sha256_uppercase_t"
    ]

    background = manifest["synthetic_background_fixture"]
    background_path = ROOT / background["fasta_path"]
    with background_path.open(encoding="utf-8") as stream:
        records = list(SeqIO.parse(stream, "fasta"))
    assert len(records) == background["sequence_count"] == 4
    assert hashlib.sha256(background_path.read_bytes()).hexdigest() == background[
        "file_sha256"
    ]
    contract = manifest["contract_fixture"]
    assert hashlib.sha256((ROOT / contract["path"]).read_bytes()).hexdigest() == contract[
        "file_sha256"
    ]
    assert manifest["planned_full_background"]["usable_for_screened_status"] is False


@pytest.mark.parametrize("case", _fixture()["orientation_cases"], ids=lambda c: c["id"])
def test_target_orientation_and_display_coordinates(case):
    raw = case["raw_sequence"]
    rna = raw.replace("T", "U") if case["representation"] == "cdna_t" else raw
    target_t = rna.replace("U", "T")
    aligned = str(Seq(target_t).complement())
    probe = str(Seq(target_t).reverse_complement())
    assert rna == case["expected_target_rna"]
    assert target_t == case["expected_target_t"]
    assert aligned == case["expected_aligned_probe_3to5_dna"]
    assert probe == case["expected_probe_5to3_dna"]
    assert str(Seq(probe).reverse_complement()) == target_t
    start, end = case["region"]
    assert end - start == len(probe)
    assert case["expected_display_interval"] == [start + 1, end]
    assert probe != aligned  # 非回文夹具必须抓住误用配对展示字符串。


def test_ambiguous_and_mixed_alphabet_cases_preserve_positions():
    cases = {case["id"]: case for case in _fixture()["rejection_cases"]}
    ambiguous = cases["ambiguous_position_kept"]
    assert len(ambiguous["raw_sequence"]) == ambiguous["expected_length_after_normalization"]
    assert [i for i, base in enumerate(ambiguous["raw_sequence"])
            if base not in "ACGU"] == ambiguous["expected_ambiguous_zero_based_positions"]
    assert set(cases["mixed_u_t"]["raw_sequence"]) >= {"U", "T"}
    assert "X" in cases["invalid_character"]["raw_sequence"]
    assert cases["circular_rna_unsupported"]["topology"] == "circular"


@pytest.mark.parametrize("case", _fixture()["source_mapping_cases"], ids=lambda c: c["id"])
def test_negative_strand_source_mapping_has_biological_order(case):
    genomic = case["genomic_dna_5to3"]
    genomic_positions = [
        pos for start, end in case["segments_zero_based_half_open"]
        for pos in range(start, end)
    ]
    assert case["strand"] == -1
    biological_positions = list(reversed(genomic_positions))
    extracted_t = str(Seq("".join(genomic[pos] for pos in genomic_positions))
                      .reverse_complement())
    assert biological_positions == case["expected_source_bases_zero_based_in_transcript_order"]
    assert extracted_t.replace("T", "U") == case["expected_extracted_rna_5to3"]


def test_synthetic_background_distinguishes_target_paralog_and_isoform():
    cases = _fixture()["background_cases"]
    target_t = _fixture()["orientation_cases"][0]["expected_target_t"]
    with (ROOT / "fixtures" / "synthetic_background.fasta").open(encoding="utf-8") as stream:
        records = {rec.id: str(rec.seq) for rec in SeqIO.parse(stream, "fasta")}
    complete = cases[0]
    assert target_t in records[complete["expected_target_id"]]
    assert target_t in records[complete["forbidden_exact_id"]]
    assert target_t not in records[complete["forbidden_isoform_id"]]
    isoform_window = records[complete["forbidden_isoform_id"]][3:23]
    assert len(isoform_window) == len(target_t)
    assert sum(a != b for a, b in zip(isoform_window, target_t)) == 1
    assert complete["forbidden_isoform_id"] not in complete["allowed_target_ids"]
    assert cases[1]["expected_status"] == "incomplete"
    assert cases[1]["must_not_report"] == "screened"


@pytest.mark.parametrize("rna, expected_equimolar, expected_probe_excess", [
    ("AUGCCAUUGAAGCUACGUAA", 67.0424, 62.8956),
    ("AUAUAUAUGCGCAUAUAUAU", 55.3637, 51.4693),
    ("GCGCGCCGAGGCGCGCUGCC", 89.6086, 85.7146),
])
def test_legacy_one_molar_reference_is_numerically_reproducible(
    rna, expected_equimolar, expected_probe_excess,
):
    aligned_dna = str(Seq(rna).complement()).replace("U", "T")
    kwargs = dict(
        c_seq=aligned_dna, nn_table=mt.R_DNA_NN1, check=True, strict=True,
        Na=1000, saltcorr=0, selfcomp=False,
    )
    assert mt.Tm_NN(rna, dnac1=4000, dnac2=4000, **kwargs) == pytest.approx(
        expected_equimolar, abs=0.02
    )
    assert mt.Tm_NN(rna, dnac1=100, dnac2=0, **kwargs) == pytest.approx(
        expected_probe_excess, abs=0.02
    )


def test_biopython_documented_hybrid_table_example():
    seq = "CGTTCCAAAGATGTGGGCATGAGCTTAC"
    assert mt.Tm_NN(seq, nn_table=mt.R_DNA_NN1) == pytest.approx(58.45, abs=0.02)
