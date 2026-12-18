"""完整密码子使用频率表和密码子优化回归测试。"""

from collections import Counter

import pytest

from sproutgene.core.codon_optimization import (
    CODON_TO_AA,
    PREFERRED_CODONS,
    SENSE_CODONS,
    get_available_species,
    get_codon_usage,
    get_codon_usage_metadata,
    optimize_codons,
    optimize_codons_with_stats,
)


ALL_CODONS = [a + b + c for a in "ATCG" for b in "ATCG" for c in "ATCG"]


def _translate(seq: str) -> str:
    return "".join(CODON_TO_AA[seq[i:i + 3]] for i in range(0, len(seq), 3))


class TestCodonUsageData:
    def test_four_supported_species_have_complete_sense_codon_tables(self):
        assert get_available_species() == [
            "E. coli", "Human", "S. cerevisiae", "P. pastoris"
        ]
        for species in get_available_species():
            usage = get_codon_usage(species)
            assert set(usage) == SENSE_CODONS, species
            assert len(usage) == 61, species
            assert all(value > 0 for value in usage.values()), species
            assert "TAA" not in usage and "TAG" not in usage and "TGA" not in usage

    def test_independent_reference_metadata_is_traceable(self):
        for species in get_available_species():
            metadata = get_codon_usage_metadata(species)
            assert metadata["taxonomy_id"].isdigit()
            assert metadata["cds_count"] > 0
            assert metadata["codon_count"] > 0
            assert metadata["source_url"].startswith(
                "https://ftp.ncbi.nlm.nih.gov/genomes/all/"
            )
            assert metadata["strain"] and metadata["assembly_accession"]
            assert len(metadata["source_files"]) == 2
            assert sum(metadata["counts"].values()) == metadata["codon_count"]

    def test_usage_accessor_returns_copy(self):
        usage = get_codon_usage("E. coli")
        usage["TTT"] = 0
        assert get_codon_usage("E. coli")["TTT"] == 22.27669574

    def test_frozen_independent_counts_and_optimal_codons(self):
        for species,codon,count,total in [('E. coli','CGC',29500,1330718),
                                         ('Human','CTG',3201747,89960790),
                                         ('S. cerevisiae','GAA',130868,2853391),
                                         ('P. pastoris','TTG',71342,2492261)]:
            assert get_codon_usage(species)[codon] == pytest.approx(1000*count/total,abs=1e-8)
        assert PREFERRED_CODONS["E. coli"]["R"] == "CGC"

    def test_metadata_nested_counts_are_independent_copies(self):
        metadata = get_codon_usage_metadata('E. coli')
        metadata['counts']['TTT'] = 0
        assert get_codon_usage_metadata('E. coli')['counts']['TTT'] == 29644


class TestApi:
    def test_returns_str(self):
        out = optimize_codons("ATGGCCAAA")
        assert isinstance(out, str)

    def test_stats_returns_tuple(self):
        out, changes = optimize_codons_with_stats("ATGCGACGA", "E. coli")
        assert isinstance(out, str)
        assert changes >= 0

    @pytest.mark.parametrize("strategy", ["optimal", "weighted"])
    def test_amino_acid_preserved_for_all_species(self, strategy):
        seq = "".join(ALL_CODONS)
        expected_aa = _translate(seq)
        for species in get_available_species():
            out = optimize_codons(seq, species, strategy=strategy, seed=17)
            assert _translate(out) == expected_aa, species

    def test_optimal_replaces_with_highest_frequency_synonym(self):
        out, changes = optimize_codons_with_stats("CGACGA", "E. coli")
        assert changes == 2
        assert out == "CGCCGC"

    def test_weighted_strategy_is_seeded_and_uses_multiple_synonyms(self):
        seq = "TTT" * 20000
        first = optimize_codons(seq, "Human", strategy="weighted", seed=20260827)
        second = optimize_codons(seq, "Human", strategy="weighted", seed=20260827)
        assert first == second
        counts = Counter(first[i:i + 3] for i in range(0, len(first), 3))
        assert set(counts) == {"TTT", "TTC"}
        # Frequencies are now close; a finite seeded sample need not put the
        # slightly larger weight first. Check the empirical conditional weight.
        usage = get_codon_usage('Human')
        expected = usage['TTC']/(usage['TTT']+usage['TTC'])
        assert counts['TTC']/20000 == pytest.approx(expected,abs=.015)

    def test_single_codon_amino_acids_and_stop_are_preserved(self):
        assert optimize_codons("ATGTGGTAA", "Human") == "ATGTGGTAA"

    def test_empty_input_raises(self):
        with pytest.raises(ValueError):
            optimize_codons("")

    def test_invalid_length_raises(self):
        with pytest.raises(ValueError):
            optimize_codons("AT")

    def test_invalid_base_raises(self):
        with pytest.raises(ValueError):
            optimize_codons("ATGN")

    def test_unknown_species_raises(self):
        with pytest.raises(ValueError):
            optimize_codons("ATGGCC", "Unknown")

    def test_unknown_strategy_raises(self):
        with pytest.raises(ValueError, match="优化策略"):
            optimize_codons("ATGGCC", strategy="random")
