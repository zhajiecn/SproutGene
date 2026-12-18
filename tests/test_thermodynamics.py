"""选区 Tm 纯核心计算的规范性测试。"""

import math

import pytest

import sproutgene.core.thermodynamics as thermodynamics
from sproutgene.core.thermodynamics import TmConditions, calculate_tm


def test_short_sequence_uses_primer3_santalucia_with_whitespace_normalization():
    sequence = " ATGCGTACGT\nTACGATCGTA "

    result = calculate_tm(sequence)

    assert result.is_available
    assert result.sequence_length == 20
    assert result.method_label == "SantaLucia 最近邻法"
    assert result.value_celsius == pytest.approx(56.9834255754)


def test_long_sequence_is_explicitly_marked_as_empirical_estimate():
    result = calculate_tm("ATGC" * 20)

    assert result.is_available
    assert result.sequence_length == 80
    assert result.method_label == "长选区经验式估算"
    assert result.value_celsius == pytest.approx(81.4594588095)


@pytest.mark.parametrize(
    ("sequence", "reason"),
    [
        ("", "过短"),
        ("A", "过短"),
        ("ATGCN", "非 A/T/C/G"),
        ("AUGC", "非 A/T/C/G"),
    ],
)
def test_nonphysical_or_ambiguous_input_returns_controlled_unavailable_result(sequence, reason):
    result = calculate_tm(sequence)

    assert result.is_available is False
    assert result.value_celsius is None
    assert result.method_label == "Tm 不可计算"
    assert reason in result.reason


def test_custom_conditions_are_used_and_described():
    conditions = TmConditions(mv_conc=100.0, dna_conc=25.0, dmso_conc=5.0)
    result = calculate_tm("ATGCGTACGTTACGATCGTA", conditions)

    assert result.is_available
    assert result.value_celsius != pytest.approx(56.9834255754)
    assert "一价盐 100 mM" in conditions.description()
    assert "DNA 25 nM" in conditions.description()
    assert "DMSO 5%" in conditions.description()


def test_breslauer_conditions_use_the_matching_method_label():
    result = calculate_tm("ATGCGTACGTTACGATCGTA", TmConditions(tm_method="breslauer"))

    assert result.is_available
    assert result.method_label == "Breslauer 最近邻法"


def test_primer3_failure_is_not_exposed_as_an_exception(monkeypatch):
    monkeypatch.setattr(
        thermodynamics, "_calculate_with_engine",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(RuntimeError("simulated library failure")),
    )

    result = calculate_tm("ATGCGTACGTTACGATCGTA")

    assert result.is_available is False
    assert "primer3 计算失败" in result.reason
    assert "simulated library failure" in result.reason


@pytest.mark.parametrize("kwargs", [
    {"mv_conc": -1},
    {"dna_conc": math.inf},
    {"max_nn_length": 1},
    {"tm_method": "unknown"},
    {"salt_corrections_method": "unknown"},
])
def test_invalid_conditions_are_rejected(kwargs):
    with pytest.raises(ValueError):
        TmConditions(**kwargs)


def test_non_string_sequence_is_rejected_at_the_core_boundary():
    with pytest.raises(TypeError, match="字符串"):
        calculate_tm(None)  # type: ignore[arg-type]
