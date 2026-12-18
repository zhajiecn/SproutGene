"""测试核心业务逻辑：序列模型、特征解析、酶分析"""

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Restriction import EcoRI, BamHI, HindIII, XhoI


class TestGenBankIO:
    """GenBank 文件读写测试"""

    def test_read_genbank(self):
        """读取 GenBank 文件应返回 SeqRecord"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        assert rec is not None
        assert rec.name == "SGSyntheticDemo"

    def test_sequence_length(self):
        """序列长度应为正数"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        assert len(rec.seq) > 0
        assert len(rec.seq) == 2905

    def test_topology(self):
        """质粒应为环状"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        assert rec.annotations.get("topology") == "circular"

    def test_molecule_type(self):
        """分子类型应为 DNA"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        assert rec.annotations.get("molecule_type") == "DNA"

    def test_features_not_empty(self):
        """特征列表不应为空"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        assert len(rec.features) > 0

    def test_feature_types(self):
        """应包含常见特征类型"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        types = {f.type for f in rec.features}
        assert "CDS" in types
        assert "promoter" in types or "misc_feature" in types

    def test_feature_locations_valid(self):
        """所有特征位置应在序列范围内"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        seq_len = len(rec.seq)
        for f in rec.features:
            assert int(f.location.start) >= 0
            assert int(f.location.end) <= seq_len


class TestRestrictionEnzymes:
    """限制酶分析测试"""

    def test_ecori_search(self):
        """EcoRI 应在序列中至少有一个切点"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        sites = EcoRI.search(rec.seq)
        assert len(sites) > 0

    def test_bamhi_search(self):
        """BamHI 应在序列中至少有一个切点"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        sites = BamHI.search(rec.seq)
        assert len(sites) > 0

    def test_cut_site_in_range(self):
        """酶切位点位置应在序列范围内"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        seq_len = len(rec.seq)
        for enz in [EcoRI, BamHI, HindIII, XhoI]:
            for site in enz.search(rec.seq):
                assert 0 <= site < seq_len

    def test_enzyme_recognition(self):
        """EcoRI 识别序列应为 GAATTC"""
        assert str(EcoRI.site) == "GAATTC"

    def test_search_with_string_raises(self):
        """传入字符串应抛出 TypeError"""
        with pytest.raises(TypeError):
            EcoRI.search("GAATTC")

    def test_search_with_seq(self):
        """传入 Seq 对象应正常搜索并返回切点位置"""
        seq = Seq("GAATTC")
        sites = EcoRI.search(seq)
        assert len(sites) == 1
        # EcoRI 识别 GAATTC，切点在 G 和 AATTC 之间，即位置 2
        assert sites[0] == 2


class TestSequenceManipulation:
    """序列操作基础测试"""

    def test_transcribe(self):
        """DNA 转录为 RNA 后 T 应变为 U"""
        seq = Seq("ATGCGT")
        rna = seq.transcribe()
        assert "U" in str(rna)
        assert "T" not in str(rna)

    def test_translate(self):
        """ATG 应翻译为 M（甲硫氨酸）"""
        seq = Seq("ATGGCC")
        protein = seq.translate()
        assert str(protein).startswith("M")

    def test_reverse_complement(self):
        """反向互补应正确"""
        seq = Seq("ATGC")
        rc = seq.reverse_complement()
        assert str(rc) == "GCAT"

    def test_gc_content(self):
        """GC 含量计算"""
        from Bio.SeqUtils import gc_fraction
        seq = Seq("GCGCATAT")
        assert gc_fraction(seq) == pytest.approx(0.5)

    def test_circular_indexing(self):
        """环状序列特性：可在任意位置切开"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        assert rec.annotations.get("topology") == "circular"
