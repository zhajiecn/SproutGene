"""测试文件 I/O：GenBank、FASTA、SnapGene .dna 格式"""

import os
import tempfile

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

import sproutgene.io as sequence_io
from sproutgene.io import save


class TestGenBankFormat:
    """GenBank 格式读写"""

    def test_read_genbank(self):
        """读取 GenBank 文件"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        assert rec.name == "SGSyntheticDemo"

    def test_write_genbank(self):
        """写入 GenBank 文件并验证可重新读取"""
        original = SeqIO.read("test_plasmid.gb", "genbank")
        with tempfile.NamedTemporaryFile(suffix=".gb", delete=False, mode="w") as f:
            tmpfile = f.name
            SeqIO.write(original, f, "genbank")

        try:
            reloaded = SeqIO.read(tmpfile, "genbank")
            assert reloaded.name == original.name
            assert len(reloaded.seq) == len(original.seq)
            assert len(reloaded.features) == len(original.features)
        finally:
            os.unlink(tmpfile)


class TestFASTAFormat:
    """FASTA 格式读写"""

    def test_write_read_fasta(self):
        """FASTA 写入并读取应保持序列一致"""
        rec = SeqRecord(Seq("ATGCGTACG"), id="test", description="test sequence")
        with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False, mode="w") as f:
            tmpfile = f.name
            SeqIO.write(rec, f, "fasta")

        try:
            reloaded = SeqIO.read(tmpfile, "fasta")
            assert str(reloaded.seq) == "ATGCGTACG"
        finally:
            os.unlink(tmpfile)


class TestSnapGeneFormat:
    """SnapGene .dna 格式读取"""

    def test_import_internal_snapgene_reader(self):
        """维护的 MIT 读取器位于内部命名空间。"""
        from sproutgene._vendor.snapgene_reader import snapgene_file_to_seqrecord
        assert callable(snapgene_file_to_seqrecord)

    def test_create_and_read_dna_file(self):
        """读取仓库内合成 .dna 文件，验证格式解析"""
        from sproutgene.io import load
        rec = load(
            "tests/fixtures/html_text/synthetic_linear_rich.dna"
        )
        assert len(rec.seq) == 200
        assert len(rec.features) == 3

    def test_load_missing_file_raises_file_not_found(self):
        """加载不存在的文件应报 FileNotFoundError，而不是笼统的格式错误"""
        from sproutgene.io import load
        with pytest.raises(FileNotFoundError):
            load("/nonexistent/plasmid.gb")


class TestFormatConversion:
    """格式转换"""

    def test_genbank_to_fasta(self):
        """GenBank → FASTA 转换"""
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False, mode="w") as f:
            tmpfile = f.name
            SeqIO.write(rec, f, "fasta")

        try:
            fasta_rec = SeqIO.read(tmpfile, "fasta")
            assert len(fasta_rec.seq) == len(rec.seq)
            assert str(fasta_rec.seq).upper() == str(rec.seq).upper()
        finally:
            os.unlink(tmpfile)


class TestSaveContract:
    """保存格式必须明确，且失败不能覆盖已有文件。"""

    def test_save_rejects_snapgene_dna_output(self, tmp_path):
        target = tmp_path / "unsupported.dna"
        rec = SeqRecord(Seq("ATGC"), id="test")

        with pytest.raises(ValueError, match="只支持读取 .dna"):
            save(rec, target)

        assert not target.exists()

    def test_save_rejects_unknown_extension_without_explicit_format(self, tmp_path):
        target = tmp_path / "ambiguous.sequence"
        rec = SeqRecord(Seq("ATGC"), id="test")

        with pytest.raises(ValueError, match="无法从扩展名推断"):
            save(rec, target)

    def test_save_rejects_conflicting_extension_and_format(self, tmp_path):
        target = tmp_path / "plasmid.gb"
        rec = SeqRecord(Seq("ATGC"), id="test")

        with pytest.raises(ValueError, match="不一致"):
            save(rec, target, fmt="fasta")

    def test_save_sgene_uses_project_format(self, tmp_path):
        target = tmp_path / "plasmid.sgene"
        rec = SeqRecord(Seq("ATGC"), id="test")
        rec.annotations["molecule_type"] = "DNA"

        save(rec, target)

        from sproutgene.io import load
        back = load(target)
        assert str(back.seq) == "ATGC"
        assert back.id == "test"

    def test_generic_save_keeps_existing_file_when_atomic_replace_fails(self, tmp_path, monkeypatch):
        target = tmp_path / "protected.fasta"
        target.write_text("previous content", encoding="utf-8")
        rec = SeqRecord(Seq("ATGC"), id="test")

        def fail_replace(source, destination):
            raise OSError("simulated replacement failure")

        monkeypatch.setattr(sequence_io.os, "replace", fail_replace)

        with pytest.raises(OSError, match="simulated replacement failure"):
            save(rec, target)

        assert target.read_text(encoding="utf-8") == "previous content"
        assert not list(tmp_path.glob(".protected.fasta.*.tmp"))
