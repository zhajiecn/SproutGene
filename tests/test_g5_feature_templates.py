"""G5 second batch: schema, source boundary and genuine bounded matcher acceptance."""
from copy import deepcopy
from dataclasses import FrozenInstanceError, replace
import itertools
import json
from pathlib import Path
from threading import Thread

from Bio.Seq import Seq
from Bio.SeqFeature import (BeforePosition, CompoundLocation, FeatureLocation, SeqFeature)
from Bio.SeqRecord import SeqRecord
import pytest

from sproutgene.core.feature_templates import (
    FeatureTemplate, FeatureTemplateLibrary, TemplatePart, TemplateSource, TemplateValidationError,
    create_template, decode_library, edit_template, encode_library,
    template_from_feature, template_from_selection,
)
from sproutgene.core.feature_template_matching import (
    IncompleteTemplateSearchError, match_feature_templates,
)
from sproutgene.core.project_model import SequenceProject
from sproutgene.core.tasks import CancellationToken

FIXTURES = Path(__file__).parent / "fixtures/g5_feature_library"
CASES = json.loads((FIXTURES / "acceptance_cases.json").read_text())


def _data():
    return json.loads((FIXTURES / "library_valid.json").read_text())


def _library(query="AACCGT", **kwargs):
    return FeatureTemplateLibrary((create_template("测试模板", query, **kwargs),), 1)


@pytest.mark.parametrize("filename", ["library_valid.json", "library_negative_source.json"])
def test_frozen_schema_roundtrip_and_nested_immutability(filename):
    data = json.loads((FIXTURES / filename).read_text())
    library = FeatureTemplateLibrary.from_dict(data)
    assert decode_library(encode_library(library)) == library
    assert library.as_dict() == data
    data["templates"][0]["qualifiers"]["note"].append("external mutation")
    assert "external mutation" not in library.templates[0].qualifiers[0][1]
    exported = library.as_dict()
    exported["templates"][0]["source"]["excluded_qualifiers"]["translation"] = ["M"]
    assert not library.templates[0].source.excluded_qualifiers
    with pytest.raises(FrozenInstanceError):
        library.templates[0].name = "modified"


@pytest.mark.parametrize("case", CASES["invalid_library_cases"], ids=lambda c: c["id"])
def test_frozen_invalid_examples_rejected_by_production_decoder(case):
    from scripts.validate_g5_feature_library_baseline import invalid_model
    with pytest.raises(TemplateValidationError):
        FeatureTemplateLibrary.from_dict(invalid_model(_data(), case["mutation"]))


@pytest.mark.parametrize("field,value", [
    ("template_id", None), ("template_id", "not-a-uuid"), ("template_id", 123),
    ("template_version", 0), ("template_version", 1.0), ("name", " x "),
    ("name", "x\n"), ("name", "a\u200bx"), ("name", "x" * 81), ("name", ""),
    ("feature_type", "bad type"), ("feature_type", ""), ("feature_type", False),
    ("sequence", "aaccgt"), ("sequence", ">a\nAACCGT"), ("strand_policy", "unknown"),
    ("qualifiers", {"note": "scalar"}), ("qualifiers", {"note": [1]}),
    ("qualifiers", {"note": ["x"] * 21}), ("qualifiers", {"note": ["x" * 2001]}),
    ("qualifiers", {"sgene_template_source": ["pretend"]}),
    ("created_at", "2026-10-02"), ("created_at", "2026-02-30T00:00:00Z"),
    ("created_at", "2026-10-02T08:00:00+08:00"), ("updated_at", "2026-10-01T00:00:00Z"),
])
def test_strict_template_fields(field, value):
    data = _data()
    data["templates"][0][field] = value
    with pytest.raises(TemplateValidationError):
        FeatureTemplateLibrary.from_dict(data)


@pytest.mark.parametrize("change", [
    {"library_revision": True}, {"library_revision": 0}, {"schema_version": False},
    {"templates": None}, {"extra": 0}, {"templates": [{}]},
])
def test_strict_library_fields(change):
    data = _data()
    data.update(change)
    with pytest.raises(TemplateValidationError):
        decode_library(json.dumps(data))


@pytest.mark.parametrize("raw", [b"not-json", b"\xff", b'{"format":1,"format":2}',
                                 b'{"revision":NaN}', b" " * (5 * 1024 * 1024 + 1)],
                         ids=["invalid", "encoding", "duplicate", "nan", "oversized"])
def test_corrupt_oversized_and_duplicate_json_keys_rejected(raw):
    with pytest.raises(TemplateValidationError):
        decode_library(raw)


def test_unicode_name_and_canonical_uuid_duplicate_protection():
    one = create_template("  é甲  ", "AACCGT")
    two = create_template("e\u0301甲", "TTGGCC")
    with pytest.raises(TemplateValidationError, match="名称重复"):
        FeatureTemplateLibrary((one, two), 1)
    with pytest.raises(TemplateValidationError):
        replace(one, template_id=one.template_id.upper())
    a = create_template("ABC", "AACCGT")
    b = create_template("abc", "TTGGCC")
    with pytest.raises(TemplateValidationError, match="名称重复"):
        FeatureTemplateLibrary((a, b), 1)


def test_template_limits_and_qualifier_total_bytes():
    with pytest.raises(TemplateValidationError):
        create_template("x", "A" * 10001)
    with pytest.raises(TemplateValidationError):
        FeatureTemplateLibrary(tuple(create_template(str(i), "AC", feature_type=f"type_{i}") for i in range(201)), 1)
    excluded = tuple((f"key_{i}", ("中" * 2000,) * 20) for i in range(2))
    with pytest.raises(TemplateValidationError, match="100 KiB"):
        create_template("x", "AACCGT", source=TemplateSource(excluded_qualifiers=excluded))


@pytest.mark.parametrize("change", [
    {"kind": "other"}, {"project_id": ""}, {"sequence_version": None},
    {"sequence_length": True}, {"sequence_length": 7}, {"sequence_length": 0},
    {"sequence_sha256": "Z" * 64}, {"strand": True}, {"strand": 0},
    {"parts": []}, {"parts": [{"start0": True, "end0": 8}]},
    {"parts": [{"start0": 8, "end0": 2}]},
    {"parts": [{"start0": 2, "end0": 12}]},
    {"parts": [{"start0": 2, "end0": 4}]},
    {"parts": [{"start0": 2, "end0": 4}, {"start0": 6, "end0": 8}]},
    {"excluded_qualifiers": {"translation": "scalar"}}, {"unknown": "value"},
    {"kind": "manual"},
])
def test_historical_source_invalid_fields_geometry_and_length(change):
    data = json.loads((FIXTURES / "library_negative_source.json").read_text())
    data["templates"][0]["source"].update(change)
    with pytest.raises(TemplateValidationError):
        FeatureTemplateLibrary.from_dict(data)


def test_creation_normalization_versions_noop_and_direction_switch():
    template = create_template("  甲  ", ">fixture\n aa ccgt \n", qualifiers={"note": ["保留"]})
    assert template.name == "甲" and template.sequence == "AACCGT"
    assert edit_template(template, name=" 甲 ", sequence="aa ccgt") is template
    edited = edit_template(template, qualifiers={"note": ["变更"]})
    assert edited.template_version == 2 and edited.template_id == template.template_id
    assert edited.created_at == template.created_at and edited.updated_at >= template.updated_at
    with pytest.raises(TemplateValidationError):
        edit_template(template, template_version=88)
    with pytest.raises(TemplateValidationError, match="重新核对"):
        edit_template(template, strand_policy="unstranded")
    assert edit_template(template, strand_policy="unstranded", sequence="AACCGT").sequence_orientation == "reference_5to3"


def _source(sequence="TTACGGTTGG", topology="linear"):
    record = SeqRecord(Seq(sequence), id="source")
    record.annotations = {"molecule_type": "DNA", "topology": topology}
    return record, SequenceProject.create("source", sequence, topology)


def test_negative_source_excludes_old_cds_inference_without_mutation():
    record, project = _source()
    feature = SeqFeature(FeatureLocation(2, 8, strand=-1), type="CDS",
                         qualifiers={"label": ["负链"], "note": ["原注释"], "translation": ["OLD"], "codon_start": ["2"]})
    record.features = [feature]
    before = deepcopy(record)
    template = template_from_feature(record, project, feature)
    assert template.sequence == "AACCGT" and template.source.strand == -1
    assert dict(template.qualifiers) == {"note": ("原注释",)}
    assert dict(template.source.excluded_qualifiers)["translation"] == ("OLD",)
    assert record.features == before.features and str(record.seq) == str(before.seq)
    result = match_feature_templates("AACCGT", FeatureTemplateLibrary((template,), 1))
    assert result.matches[0].annotation_strand == 1
    with pytest.raises(TemplateValidationError, match="生物学方向"):
        template_from_feature(record, project, feature, direction=1)
    unstranded = template_from_feature(record, project, feature, strand_policy="unstranded")
    assert unstranded.sequence == "ACGGTT" and unstranded.source.strand == -1


def test_long_excluded_translation_is_preserved_under_audit_budget():
    record, project = _source("ATG" * 1000)
    feature = SeqFeature(FeatureLocation(0, 3000, strand=1), type="CDS",
                         qualifiers={"translation": ["M" * 3000]})
    template = template_from_feature(record, project, feature, name="历史翻译")
    assert dict(template.source.excluded_qualifiers)["translation"] == ("M" * 3000,)
    assert not template.qualifiers
    with pytest.raises(TemplateValidationError):
        edit_template(template, sequence="ATG" * 999 + "AAA")
    revised = edit_template(template, sequence="ATG" * 999 + "AAA", source=TemplateSource())
    assert revised.template_version == 2 and revised.source.kind == "manual"


@pytest.mark.parametrize("strand", [1, -1, None])
@pytest.mark.parametrize("circular", [False, True])
def test_adjacent_join_and_origin_source(strand, circular):
    record, project = _source("CCGTAATT", "circular" if circular else "linear")
    ranges = [(6, 8), (0, 2)] if circular else [(2, 4), (4, 6)]
    if strand == -1:
        ranges.reverse()
    feature = SeqFeature(CompoundLocation([FeatureLocation(a, b, strand=strand) for a, b in ranges], "join"), type="promoter")
    template = template_from_feature(record, project, feature, name="连续模板")
    assert template.sequence == str(feature.extract(record.seq))
    assert len(template.source.parts) == 2


@pytest.mark.parametrize("location", [
    CompoundLocation([FeatureLocation(0, 2, strand=1), FeatureLocation(4, 6, strand=1)], "join"),
    CompoundLocation([FeatureLocation(4, 6, strand=1), FeatureLocation(2, 4, strand=1)], "join"),
    CompoundLocation([FeatureLocation(0, 4, strand=1), FeatureLocation(2, 6, strand=1)], "join"),
    CompoundLocation([FeatureLocation(0, 2, strand=1), FeatureLocation(2, 4, strand=-1)], "join"),
    CompoundLocation([FeatureLocation(0, 2), FeatureLocation(2, 4)], "order"),
    FeatureLocation(BeforePosition(2), 8, strand=1), FeatureLocation(2, 8, strand=1, ref="remote"),
    FeatureLocation(2, 12, strand=1), None,
])
def test_unsupported_source_geometry_rejected(location):
    record, project = _source()
    with pytest.raises(TemplateValidationError):
        template_from_feature(record, project, SeqFeature(location, type="CDS"), name="bad")


def test_linear_origin_and_unknown_oriented_source_rejected():
    record, project = _source("CCGTAATT")
    feature = SeqFeature(CompoundLocation([FeatureLocation(6, 8), FeatureLocation(0, 2)]), type="CDS")
    with pytest.raises(TemplateValidationError):
        template_from_feature(record, project, feature)
    with pytest.raises(TemplateValidationError, match="明确选择"):
        template_from_feature(record, project, SeqFeature(FeatureLocation(2, 8), type="CDS"), strand_policy="oriented")


@pytest.mark.parametrize("direction", [1, -1, None])
def test_selection_and_full_circle_length(direction):
    record, project = _source("CCGTAATT", "circular")
    template = template_from_selection(record, project, 6, 2, name="选区", direction=direction)
    assert template.sequence == ("GGAA" if direction == -1 else "TTCC")
    assert template.source.kind == "selection"
    full = template_from_selection(record, project, 3, 3, name="整圈", direction=direction, length=8)
    assert len(full.sequence) == 8 and sum(p.end0 - p.start0 for p in full.source.parts) == 8
    with pytest.raises(TemplateValidationError):
        template_from_selection(record, project, 3, 3, name="含混")
    with pytest.raises(TemplateValidationError):
        template_from_selection(record, project, 6, 2, name="长度错误", length=3)


@pytest.mark.parametrize("case", CASES["search_cases"], ids=lambda c: c["id"])
def test_all_frozen_exact_search_coordinates_with_production_matcher(case):
    library = _library(case["query"], strand_policy=case.get("strand_policy", "oriented"))
    result = match_feature_templates(case["target"], library, topology=case["topology"],
                                    include_reverse_complement=case.get("include_reverse", True),
                                    max_matches=case.get("max_matches", 5000))
    actual = [{k: getattr(m, k) for k in case["expected"][0]} for m in result.matches] if case["expected"] else []
    assert len(result.matches) == len(case["expected"]) and actual == case["expected"]
    assert result.complete == case["complete"]
    if not result.complete:
        assert not result.can_submit and "结果不完整" in result.message
        with pytest.raises(IncompleteTemplateSearchError):
            result.require_submittable(result.matches)
    else:
        assert result.completed_templates == result.requested_templates == 1
    if case.get("annotation_requires_orientation_choice"):
        with pytest.raises(TemplateValidationError):
            result.require_submittable([result.matches[0]])
        for choice in (1, -1, None):
            locations = result.require_submittable([result.matches[0]], orientation_choices={result.matches[0]: choice})
            assert locations[0].strand == choice
    elif result.complete and result.matches:
        locations = result.require_submittable(result.matches)
        for match, location in zip(result.matches, locations):
            sequence = str(location.extract(Seq("".join(case["target"].split()).upper())))
            assert len(sequence) == match.length
            expected = case.get("annotation_reference_sequence", library.templates[0].sequence)
            assert sequence == expected


@pytest.mark.parametrize("case", CASES["invalid_search_cases"], ids=lambda c: c["id"])
def test_all_frozen_invalid_search_inputs_rejected(case):
    with pytest.raises(TemplateValidationError):
        library = _library(case["query"])
        match_feature_templates(case.get("target", "ACGTACGT"), library,
                                topology=case.get("topology", "linear"), max_matches=case.get("max_matches", 5000))


def test_global_result_cap_and_exactly_cap_complete():
    templates = (create_template("a", "AA"), create_template("b", "AAA"))
    library = FeatureTemplateLibrary(templates, 1)
    result = match_feature_templates("AAAAA", library, max_matches=4)
    assert not result.complete and result.reason == "result_limit" and len(result.matches) == 4
    assert result.completed_templates == 1 and result.requested_templates == 2
    exact = match_feature_templates("AAAAA", FeatureTemplateLibrary((templates[0],), 1), max_matches=4)
    assert exact.complete and len(exact.matches) == 4
    all_hits = match_feature_templates("AAAAA", library)
    assert all_hits.complete and len(all_hits.matches) == 7


@pytest.mark.parametrize("change", [
    {"template_version": True}, {"start0": True}, {"end0": False}, {"length": True},
    {"match_strand": True}, {"match_strand": None}, {"wraps_origin": 1},
    {"is_palindromic": "true"}, {"template_id": "bad"},
])
def test_match_fields_reject_ambiguous_or_invalid_types(change):
    result = match_feature_templates("AACCGT", _library())
    with pytest.raises(TemplateValidationError):
        replace(result.matches[0], **change)


def test_block_boundaries_do_not_duplicate_or_lose_origin_or_reverse_hits():
    target = "A" * 4094 + "CCGT" + "A" * 4091 + "ACGG" + "A" * 100
    result = match_feature_templates(target, _library("CCGT"))
    assert [(m.start0, m.match_strand) for m in result.matches] == [(4094, 1), (8189, -1)]
    assert result.complete
    circular_target = "CC" + "A" * 9000 + "GT"
    circular = match_feature_templates(circular_target, _library("GTCC"), topology="circular")
    assert [(m.start0, m.end0, m.wraps_origin) for m in circular.matches] == [(9002, 2, True)]


def test_cancel_before_during_no_hit_scan_and_between_templates():
    token = CancellationToken()
    token.cancel()
    result = match_feature_templates("ACGT", _library("AC"), cancellation=token)
    assert result.reason == "cancelled" and result.completed_templates == 0
    token = CancellationToken()
    calls = []
    def clock():
        calls.append(1)
        if len(calls) == 6:
            token.cancel()
        return 0.0
    result = match_feature_templates("A" * 100000, _library("CC"), cancellation=token, clock=clock)
    assert result.reason == "cancelled" and not result.complete and not result.matches
    assert len(calls) < 20 and "结果不完整" in result.message
    token = CancellationToken()
    library = FeatureTemplateLibrary((create_template("a", "AC"), create_template("b", "GT")), 1)
    result = match_feature_templates("ACGT", library, cancellation=token, progress=lambda *_: token.cancel())
    assert result.reason == "cancelled" and result.completed_templates == 1
    assert result.scans[1].reason == "not_scanned"


def test_timeout_no_hit_failure_and_submission_gate():
    ticks = itertools.count()
    result = match_feature_templates("A" * 100000, _library("CC"), timeout_seconds=4, clock=lambda: float(next(ticks)))
    assert result.reason == "timeout" and not result.complete
    def failed(*_):
        raise RuntimeError("injected failure")
    result = match_feature_templates("AACCGT", _library(), progress=failed)
    assert result.reason == "failed" and "injected failure" in result.diagnostic and "结果不完整" in result.message
    with pytest.raises(IncompleteTemplateSearchError):
        result.require_submittable(result.matches)
    invalid = match_feature_templates("ACGT", _library("AAAAAA"))
    assert invalid.complete and not invalid.can_submit and invalid.scans[0].reason == "template_longer_than_target"


@pytest.mark.parametrize("kwargs", [
    {"timeout_seconds": 0}, {"timeout_seconds": True}, {"timeout_seconds": float("nan")},
    {"timeout_seconds": float("inf")}, {"include_reverse_complement": 1},
    {"template_ids": ["absent"]}, {"template_ids": "not-list"}, {"context": {"x": object()}},
    {"context": {"x": float("nan")}}, {"library_sha256": "bad"}, {"cancellation": True},
])
def test_invalid_request_options(kwargs):
    with pytest.raises(TemplateValidationError):
        match_feature_templates("ACGT", _library(), **kwargs)


def test_target_limits_context_snapshot_and_empty_library():
    with pytest.raises(TemplateValidationError):
        match_feature_templates("A" * 1000001, _library())
    with pytest.raises(TemplateValidationError):
        match_feature_templates("", _library())
    context = {"session": "A", "version": "v1"}
    result = match_feature_templates("AACCGT", _library(), context=context)
    context["session"] = "B"
    assert json.loads(result.context_json)["session"] == "A"
    empty = match_feature_templates("ACGT", FeatureTemplateLibrary())
    assert empty.complete and empty.message == "未选择模板" and not empty.can_submit


def test_worker_thread_core_is_qt_independent_and_nonmutating():
    results = []
    template = _library()
    thread = Thread(target=lambda: results.append(match_feature_templates("AACCGT", template)))
    thread.start()
    thread.join(timeout=5)
    assert not thread.is_alive() and results[0].complete


def test_exhaustive_small_binary_dna_against_independent_modular_oracle():
    """Independent enumeration includes RC, palindromes, circles and longer queries."""
    for n in range(1, 6):
        for target_chars in itertools.product("AT", repeat=n):
            target = "".join(target_chars)
            for length in range(2, 5):
                for query_chars in itertools.product("AT", repeat=length):
                    query = "".join(query_chars)
                    library = _library(query)
                    for topology in ("linear", "circular"):
                        result = match_feature_templates(target, library, topology=topology)
                        expected = []
                        reverse = str(Seq(query).reverse_complement())
                        starts = range(n if topology == "circular" else max(0, n-length+1)) if length <= n else []
                        for start in starts:
                            bases = "".join(target[(start+i) % n] for i in range(length))
                            if bases == query:
                                expected.append((start, 1))
                            if reverse != query and bases == reverse:
                                expected.append((start, -1))
                        assert result.complete and [(m.start0, m.match_strand) for m in result.matches] == expected
