"""核心酶切引擎回归测试（2026-08-07 修复：0-based 坐标、完整序列、末端三态）"""

from Bio import SeqIO

from sproutgene.core.enzymes import (
    digest_sequence,
    compatible_ends,
    describe_cut_sites,
    Fragment,
)


def _load():
    return SeqIO.read("test_plasmid.gb", "genbank")


class TestDigestZeroBased:
    def test_linear_single_cut_returns_two_adjacent_fragments(self):
        """线性 DNA 不能把第一个切点与最后一个切点首尾相接。"""
        seq = "AAAAAGAATTCTTTTT"
        result = digest_sequence(
            seq, len(seq), circular=False,
            selected_enzymes=[("EcoRI", [7])],
        )
        assert [(f.start, f.end, f.length) for f in result.fragments] == [
            (0, 6, 6), (6, 16, 10),
        ]
        assert "".join(f.full_seq for f in result.fragments) == seq

    def test_fragment_lengths_and_full_seq(self):
        rec = _load()
        seq = str(rec.seq)
        res = digest_sequence(
            seq, len(seq), circular=True,
            selected_enzymes=[("EcoRI", [220]), ("BamHI", [22])],
        )
        assert sorted(f.length for f in res.fragments) == [198, 2707]
        # 完整序列重建（环状旋转等价）
        joined = "".join(f.full_seq for f in res.fragments)
        assert len(joined) == len(seq)
        assert seq in joined + joined

    def test_one_based_input_shifts_sequence(self):
        """回归：误传 1-based 位点时片段序列应不同，防止坐标回退"""
        rec = _load()
        seq = str(rec.seq)
        zero = digest_sequence(
            seq, len(seq), circular=True,
            selected_enzymes=[("EcoRI", [220]), ("BamHI", [22])],
        )
        one = digest_sequence(
            seq, len(seq), circular=True,
            selected_enzymes=[("EcoRI", [221]), ("BamHI", [23])],
        )
        assert zero.fragments[1].full_seq != one.fragments[1].full_seq

    def test_full_seq_not_truncated(self):
        rec = _load()
        seq = str(rec.seq)
        res = digest_sequence(
            seq, len(seq), circular=True,
            selected_enzymes=[("EcoRI", [220])],
        )
        assert len(res.fragments[0].full_seq) == len(seq)
        assert len(res.fragments[0].seq) == 60

    def test_digest_uses_biopython_search_positions_correctly(self):
        """search 返回 1-based 的 3' 片段首碱基，digest 应转换为 pos-1"""
        seq = "A" * 218 + "GAATTC" + "T" * 20
        res = digest_sequence(
            seq, len(seq), circular=True,
            selected_enzymes=[("EcoRI", [220])],
        )
        assert res.fragments[0].full_seq == seq[219:] + seq[:219]


class TestCutSiteInfo:
    def test_ecori_site_geometry(self):
        infos = describe_cut_sites([("EcoRI", [220])], 2905)
        assert len(infos) == 1
        info = infos[0]
        assert info.site_start == 218
        assert info.site_end == 224
        assert info.fcut == 219
        assert info.rcut == 223

    def test_unknown_enzyme_falls_back_to_center(self):
        infos = describe_cut_sites([("NotARealEnzyme", [100])], 1000)
        assert infos[0].site_length == 6
        assert infos[0].fcut == 99

    def test_type_iis_forward_and_reverse_geometry_uses_sequence_direction(self):
        from Bio.Restriction import RestrictionBatch
        from Bio.Seq import Seq

        enzyme = next(iter(RestrictionBatch(["BsaI"])))
        cases = [
            ("A" * 20 + "GGTCTC" + "A" * 20, 1, 20, 27, 31),
            ("A" * 20 + "GAGACC" + "A" * 20, -1, 20, 15, 19),
        ]
        for seq, strand, start, fcut, rcut in cases:
            search_pos = enzyme.search(Seq(seq))[0]
            info = describe_cut_sites(
                [("BsaI", [search_pos])], len(seq), sequence=seq,
            )[0]
            assert (info.strand, info.site_start, info.fcut, info.rcut) == (
                strand, start, fcut, rcut,
            )


class TestEndCompatibility:
    @staticmethod
    def _frag(right="", left=""):
        return Fragment(
            0, 10, 10, "A", 50.0,
            left_overhang=left, right_overhang=right,
        )

    def test_sticky_compatible(self):
        assert compatible_ends(self._frag(right="AATT"), self._frag(left="AATT")) is True

    def test_sticky_incompatible(self):
        assert compatible_ends(self._frag(right="AATT"), self._frag(left="GGCC")) is False

    def test_blunt_compatible(self):
        assert compatible_ends(self._frag(), self._frag()) is True

    def test_sticky_vs_blunt(self):
        assert compatible_ends(self._frag(right="AATT"), self._frag()) is False

    def test_type_iis_unknown(self):
        assert compatible_ends(self._frag(right="NNNN"), self._frag(left="NNNN")) is None
