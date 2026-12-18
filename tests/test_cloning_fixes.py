"""克隆引擎修复回归测试（Golden Gate 参数、真实产物序列）"""

from Bio import SeqIO

from sproutgene.core.cloning import (
    ligate_fragments,
    simulate_gibson,
    simulate_golden_gate,
)
from sproutgene.core.enzymes import digest_sequence, Fragment


class TestLigateRealSequence:
    def test_single_circular_full_sequence(self):
        f = Fragment(
            0, 100, 100, "A" * 60, 50.0, full_seq="ATGC" * 25,
            left_overhang="AATT", right_overhang="AATT",
        )
        out = ligate_fragments([f], circular=True)
        assert out["success"] is True
        assert out["sequence"] == "ATGC" * 25
        assert out["length"] == 100

    def test_multi_fragment_reconstructs_plasmid(self):
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        seq = str(rec.seq)
        res = digest_sequence(
            seq, len(seq), circular=True,
            selected_enzymes=[("EcoRI", [220]), ("BamHI", [22])],
        )
        out = ligate_fragments(res.fragments, circular=True)
        assert out["success"] is True
        assert len(out["sequence"]) == len(seq)
        assert seq in out["sequence"] + out["sequence"]

    def test_type_iis_self_ligation_not_guessed(self):
        f = Fragment(
            0, 50, 50, "A" * 50, 50.0, full_seq="A" * 50,
            left_overhang="NNNN", right_overhang="NNNN",
        )
        out = ligate_fragments([f], circular=True)
        assert out["success"] is False
        assert "无法判断" in out["message"]


class TestGibson:
    def test_returns_real_sequence(self):
        A = "TTAAGAAGGAGATATACCGGATCC"
        B = "ACCTCGAGTAATGAGTTAACTTAAG"
        r = simulate_gibson(
            [A + B, A + "T" * 200 + B],
            circular=True, overlap_limit=15,
        )
        assert r["success"] is True
        assert len(r["sequence"]) == 249
        assert r["length"] == len(r["sequence"])


class TestGoldenGate:
    def test_requires_enzyme_argument_fixed(self):
        r = simulate_golden_gate(
            ["GGTCTC" + "A" * 40 + "GGTCTC",
             "GGTCTC" + "T" * 40 + "GGTCTC"],
            enzyme_name="BsaI",
        )
        assert r["success"] is True
        assert r["sequence"]
        assert len(r["sequences"]) == r["product_count"]

    def test_missing_site_fails_with_message(self):
        r = simulate_golden_gate(["A" * 50, "T" * 50], enzyme_name="BsaI")
        assert r["success"] is False
        assert "识别位点" in r["message"]

    def test_unsupported_enzyme(self):
        r = simulate_golden_gate(
            ["GGTCTC" + "A" * 10, "GGTCTC" + "T" * 10],
            enzyme_name="NotAnEnzyme",
        )
        assert r["success"] is False
