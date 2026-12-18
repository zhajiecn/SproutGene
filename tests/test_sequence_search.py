"""目的片段精确检索核心的规范性测试。"""

import pytest

from sproutgene.core.sequence_search import (
    SequenceSearchValidationError,
    normalize_search_query,
    search_dna_sequence,
)


def test_normalizes_whitespace_case_and_a_leading_fasta_header():
    result = search_dna_sequence("GGATGCACTT", ">target fragment\n atg ca\n")

    assert result.query == "ATGCA"
    assert [(item.start, item.end, item.strand) for item in result.matches] == [
        (2, 7, 1),
    ]


def test_finds_forward_matches_with_zero_based_half_open_coordinates():
    result = search_dna_sequence("GGATGCACTTATGCA", "ATGCA")

    assert result.sequence_length == 15
    assert result.topology == "linear"
    assert [(item.start, item.end, item.length, item.display_strand)
            for item in result.matches] == [
        (2, 7, 5, "正向"),
        (10, 15, 5, "正向"),
    ]


def test_finds_reverse_complement_only_when_enabled():
    target = "GGGCATTT"

    enabled = search_dna_sequence(target, "ATGC")
    disabled = search_dna_sequence(target, "ATGC", include_reverse_complement=False)

    assert [(item.start, item.end, item.strand) for item in enabled.matches] == [
        (2, 6, -1),
    ]
    assert enabled.matches[0].display_strand == "反向互补"
    assert disabled.matches == ()


def test_palindromic_query_is_reported_once_at_each_position():
    result = search_dna_sequence("GGATATCC", "ATAT")

    assert len(result.matches) == 1
    match = result.matches[0]
    assert (match.start, match.end, match.strand) == (2, 6, 1)
    assert match.is_palindromic is True
    assert match.display_strand == "双向/回文"


def test_overlapping_matches_are_retained():
    result = search_dna_sequence("ATATA", "ATA", include_reverse_complement=False)

    assert [(item.start, item.end) for item in result.matches] == [(0, 3), (2, 5)]


def test_empty_target_is_a_controlled_zero_hit_result():
    result = search_dna_sequence("", "ATGC")

    assert result.sequence_length == 0
    assert result.matches == ()
    assert result.warning == "目标序列为空"


def test_linear_query_longer_than_target_is_a_controlled_zero_hit_result():
    result = search_dna_sequence("ATGC", "ATGCA")

    assert result.matches == ()
    assert "超过目标序列长度" in result.warning


def test_circular_search_finds_a_match_crossing_the_origin_once():
    result = search_dna_sequence(
        "TACG", "CGTA", topology="circular", include_reverse_complement=False,
    )

    assert [(item.start, item.end, item.length, item.wraps_origin)
            for item in result.matches] == [(2, 2, 4, True)]


def test_linear_search_does_not_create_a_crossing_origin_hit():
    result = search_dna_sequence(
        "TACG", "CGTA", topology="linear", include_reverse_complement=False,
    )

    assert result.matches == ()


def test_circular_query_longer_than_one_turn_is_not_repeated_to_make_a_false_hit():
    result = search_dna_sequence("ATGC", "ATGCAT", topology="circular")

    assert result.matches == ()
    assert "单圈序列" in result.warning


def test_match_limit_is_reported_without_changing_coordinate_order():
    result = search_dna_sequence(
        "ATATATAT", "AT", include_reverse_complement=False, max_matches=2,
    )

    assert [(item.start, item.end) for item in result.matches] == [(0, 2), (2, 4)]
    assert result.is_truncated is True
    assert "上限 2" in result.warning


def test_exactly_maximum_number_of_matches_is_not_reported_as_truncated():
    result = search_dna_sequence(
        "ATAT", "AT", include_reverse_complement=False, max_matches=2,
    )

    assert len(result.matches) == 2
    assert result.is_truncated is False
    assert result.warning == ""


@pytest.mark.parametrize("query", ["", "A", "ATGN", "AUGC"])
def test_invalid_queries_are_rejected_at_the_core_boundary(query):
    with pytest.raises(SequenceSearchValidationError):
        normalize_search_query(query)


def test_invalid_target_is_rejected_at_the_core_boundary():
    with pytest.raises(SequenceSearchValidationError, match="目标序列含非 A/T/C/G"):
        search_dna_sequence("ATGN", "ATG")


@pytest.mark.parametrize("target, query", [(None, "ATG"), ("ATG", None)])
def test_non_string_sequences_are_rejected(target, query):
    with pytest.raises(TypeError, match="字符串"):
        search_dna_sequence(target, query)  # type: ignore[arg-type]


def test_invalid_topology_and_options_are_rejected():
    with pytest.raises(SequenceSearchValidationError, match="topology"):
        search_dna_sequence("ATGC", "AT", topology="unknown")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="max_matches"):
        search_dna_sequence("ATGC", "AT", max_matches=0)
    with pytest.raises(TypeError, match="布尔值"):
        search_dna_sequence("ATGC", "AT", include_reverse_complement=1)  # type: ignore[arg-type]
