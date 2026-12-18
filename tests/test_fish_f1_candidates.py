"""F1 candidate enumeration, orientation, numerical scope and failure propagation."""
from dataclasses import replace
import json
from pathlib import Path

import pytest

from sproutgene.core.design_workspace import FishTarget, SourceSegment
from sproutgene.core.fish_candidates import (
    BASELINE_MODEL, LOW_SALT_MODEL, FishDesignRules, FishHybridizationConditions,
    calculate_hybrid_tm, generate_candidates,
)


FIXTURE = json.loads((Path(__file__).resolve().parents[1] / "docs" / "fish_design" /
                      "fixtures" / "f0_cases.json").read_text())


def target(raw: str, representation="rna_u", accession="tx.1") -> FishTarget:
    return FishTarget.from_input(raw, name="target", source_kind="pasted_rna",
                                 representation=representation, accession_version=accession)


@pytest.mark.parametrize("case", FIXTURE["orientation_cases"], ids=lambda c: c["id"])
def test_frozen_orientation_cases_are_real_candidate_outputs(case):
    report = generate_candidates(target(case["raw_sequence"], case["representation"]))
    assert report.counts == {"enumerated": 1, "eligible_for_next_stage": 1}
    item = report.windows[0]
    assert (item.start0, item.end0) == tuple(case["region"])
    assert item.target_window_rna == case["expected_target_rna"]
    assert item.probe_5to3_dna == case["expected_probe_5to3_dna"]
    assert item.thermo.tm_celsius == pytest.approx(67.0424, abs=0.02)
    assert report.status == "draft_unchecked"
    assert report.background_status == "background_unavailable"


def test_equal_rna_cdna_and_stable_content_identifiers():
    rna = generate_candidates(target("AUGCCAUUGAAGCUACGUAA"))
    cdna = generate_candidates(target("ATGCCATTGAAGCTACGTAA", "cdna_t"))
    assert rna.report_id == cdna.report_id
    assert rna.windows[0].candidate_id == cdna.windows[0].candidate_id
    assert rna.to_dict() == generate_candidates(target("AUGCCAUUGAAGCUACGUAA")).to_dict()
    assert generate_candidates(target("AUGCCAUUGAAGCUACGUAA", accession="tx.2")).windows[0].candidate_id != rna.windows[0].candidate_id


def test_source_project_version_is_part_of_candidate_identity():
    def extracted(version):
        return FishTarget.from_input(
            "AUGCCAUUGAAGCUACGUAA", name="target", source_kind="selection_extract",
            representation="rna_u", source_mapping=(SourceSegment(10, 30, 1, "plasmid", version),),
        )
    first = generate_candidates(extracted("v1"))
    second = generate_candidates(extracted("v2"))
    assert first.report_id != second.report_id
    assert first.windows[0].candidate_id != second.windows[0].candidate_id


def test_window_boundary_regions_and_reason_accumulation():
    t = target("AUGCCAUUGAAGCUACGUAA" + "A" * 5)
    rules = FishDesignRules(allowed_regions=((0, 20), (5, 25)), excluded_regions=((3, 5),))
    report = generate_candidates(t, rules)
    assert [(w.start0, w.end0) for w in report.windows] == [(n, n + 20) for n in range(6)]
    assert "masked_region" in report.windows[0].rejection_reasons
    assert "outside_allowed_region" in report.windows[1].rejection_reasons
    assert report.windows[-1].end0 == 25
    assert report.counts["enumerated"] == 6
    with pytest.raises(ValueError, match="半开"):
        generate_candidates(t, FishDesignRules(excluded_regions=((0, 26),)))


def test_all_supported_lengths_include_last_linear_window_without_wraparound():
    t = target("AUGCCAUUGAAGCUACGUAAAUGC")
    report = generate_candidates(t, FishDesignRules(lengths_nt=(18, 20, 22)))
    expected = sum(len(t.target_sequence) - n + 1 for n in (18, 20, 22))
    assert report.counts["enumerated"] == expected
    assert {w.end0 for w in report.windows if w.end0 == len(t.target_sequence)} == {len(t.target_sequence)}
    assert all(w.end0 <= len(t.target_sequence) for w in report.windows)


def test_ambiguous_base_keeps_position_and_no_fake_probe_or_tm():
    fixture = next(c for c in FIXTURE["rejection_cases"] if c["id"] == "ambiguous_position_kept")
    report = generate_candidates(target(fixture["raw_sequence"]))
    item = report.windows[0]
    assert item.end0 == fixture["expected_length_after_normalization"]
    assert item.target_window_rna[4] == "N"
    assert item.probe_5to3_dna is None
    assert "ambiguous_base" in item.rejection_reasons
    assert item.thermo.status == "thermo_unavailable" and item.thermo.tm_celsius is None


def test_input_errors_are_not_silently_normalized():
    for case in FIXTURE["rejection_cases"][:2]:
        with pytest.raises(ValueError):
            target(case["raw_sequence"])


def test_gc_complexity_and_rule_changes():
    t = target("G" * 5 + "AUGCCAUUGAAGCUA")
    report = generate_candidates(t)
    item = report.windows[0]
    assert item.max_homopolymer_nt == 5
    assert "low_complexity" in item.rejection_reasons
    assert "gc_out_of_range" in generate_candidates(t, FishDesignRules(gc_min_percent=90, gc_max_percent=100)).windows[0].rejection_reasons
    assert generate_candidates(t, FishDesignRules(max_homopolymer_nt=5)).windows[0].candidate_id != item.candidate_id


@pytest.mark.parametrize("rna, eq, excess", [
    ("AUGCCAUUGAAGCUACGUAA", 67.0424, 62.8956),
    ("AUAUAUAUGCGCAUAUAUAU", 55.3637, 51.4693),
    ("GCGCGCCGAGGCGCGCUGCC", 89.6086, 85.7146),
])
def test_one_molar_reference_and_concentration_units(rna, eq, excess):
    assert calculate_hybrid_tm(rna, FishHybridizationConditions()).tm_celsius == pytest.approx(eq, abs=0.02)
    assert calculate_hybrid_tm(rna, FishHybridizationConditions(
        probe_concentration_nM=100, target_concentration_nM=0)).tm_celsius == pytest.approx(excess, abs=0.02)


@pytest.mark.parametrize("rna, corrected_paper_tm", [
    ("GCCGUGAG", 41.1), ("UAUCUUCCGAAU", 32.9), ("GGCAGGAAUCCG", 56.6),
])
def test_corrected_100mm_table_1_short_duplexes(rna, corrected_paper_tm):
    result = calculate_hybrid_tm(rna, FishHybridizationConditions(
        model_id=LOW_SALT_MODEL, sodium_mM=100, phosphate_mM=10, edta_mM=1, ph=7))
    assert result.tm_celsius == pytest.approx(corrected_paper_tm, abs=0.5)
    assert result.delta_h_kcal_mol is not None and result.delta_g37_kcal_mol is not None


def test_100mm_smfish_length_is_gated_until_independent_validation():
    conditions = FishHybridizationConditions(model_id=LOW_SALT_MODEL, sodium_mM=100,
                                             phosphate_mM=10, edta_mM=1, ph=7)
    for length in range(18, 23):
        result = calculate_hybrid_tm(("AUGC" * 6)[:length], conditions)
        assert result.status == "model_validation_failed"
        assert result.tm_celsius is None
    report = generate_candidates(target("AUGCCAUUGAAGCUACGUAA"), conditions=conditions)
    assert report.windows[0].thermo.status == "model_validation_failed"
    assert report.windows[0].eligible_for_next_stage is False


def test_unsupported_buffers_and_models_never_emit_numbers():
    rna = "AUGCCAUUGAAGCUACGUAA"
    base = FishHybridizationConditions()
    unsupported = [
        replace(base, sodium_mM=100), replace(base, formamide_percent_vv=10),
        replace(base, potassium_mM=50), replace(base, magnesium_mM=1),
        replace(base, modified=True), replace(base, matched_duplex=False),
        replace(base, model_id="unknown"),
    ]
    for config in unsupported:
        result = calculate_hybrid_tm(rna, config)
        assert result.status == "thermo_unavailable" and result.tm_celsius is None
    with pytest.raises(ValueError, match="非负有限"):
        FishHybridizationConditions(probe_concentration_nM=float("nan"))


def test_report_json_keeps_units_model_and_rejection_reasons():
    config = FishHybridizationConditions(formamide_percent_vv=10)
    report = generate_candidates(target("AUGCCAUUGAAGCUACGUAA"), conditions=config)
    payload = json.loads(json.dumps(report.to_dict(), allow_nan=False))
    assert payload["conditions"]["probe_concentration_nM"] == 4000
    assert payload["conditions"]["sodium_mM"] == 1000
    assert payload["conditions"]["formamide_percent_vv"] == 10
    assert payload["conditions"]["model_id"] == BASELINE_MODEL
    assert payload["windows"][0]["thermo"]["tm_celsius"] is None
    assert "thermo_unavailable" in payload["windows"][0]["rejection_reasons"]
