"""Independent HT0 expectations and resource/ownership tests for HTML text."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import FrozenInstanceError
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

from sproutgene.core.html_text import (
    RULE_VERSION, HtmlTextError, HtmlTextLimitError, HtmlTextLimits,
    convert_html, normalize_snapgene_text,
)


ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests/fixtures/html_text/html_cases.json"
CASES = json.loads(FIXTURES.read_text())["cases"]


def test_frozen_independent_contract_has_not_changed_for_implementation():
    assert hashlib.sha256(FIXTURES.read_bytes()).hexdigest() == (
        "c973f4b1daf247ed92bb0bf879cad54c750d4a44a3d463c6fc74d451af8bf343"
    )
    contract = ROOT / "tests/fixtures/html_text/contract.json"
    assert hashlib.sha256(contract.read_bytes()).hexdigest() == (
        "90bbfc8b336a0a634f9b166b37f13a842c790fbe3467ed18fbaff77275b6a26b"
    )
    assert all(case["expectation_source"].startswith("independent manually") for case in CASES)


@pytest.mark.parametrize("case", CASES, ids=lambda case: case["id"])
def test_frozen_manual_text_and_separate_import_expectations(case):
    result = convert_html(case["input"])
    assert result.text == case["core_text_expected"]
    assert normalize_snapgene_text(result.text) == case["import_text_expected"]
    assert result.rule_version == RULE_VERSION == "sg-html-text-v1"
    assert type(result.diagnostics) is tuple


@pytest.mark.parametrize(("source", "expected", "diagnostic"), [
    ("A<!--hidden-->B", "AB", "omitted:comment"),
    ("A<script>if(a<b){alert('x')}</script>B", "AB", "omitted:script"),
    ("A<style>.x{color:red}</style>B", "AB", "omitted:style"),
    ("<head><title>secret</title></head>Body", "Body", "omitted:head"),
    ("<ATCG>", "<ATCG>", "preserved:unknown_tag:atcg"),
    ("A &notAValidEntity; B", "A &notAValidEntity; B", "preserved:unknown_entity"),
    ("<b>DNA", "DNA", "malformed:unclosed_tag:b"),
    ("A<b>B</i>C", "ABC", "malformed:unexpected_end:i"),
    ("a</>b", "a</>b", "preserved:malformed_marker"),
    ("a<!unknown>b", "a<!unknown>b", "preserved:malformed_marker"),
    ("a<?compute x?>b", "a<?compute x?>b", "preserved:processing_instruction"),
])
def test_omissions_and_ambiguous_markers_are_explained(source, expected, diagnostic):
    result = convert_html(source)
    assert result.text == expected
    assert diagnostic in result.diagnostics
    assert len(result.diagnostics) == len(set(result.diagnostics))


@pytest.mark.parametrize(("source", "expected"), [
    ('A<X-Gene data="x > y &amp;">B</X-Gene \n>C',
     'A<X-Gene data="x > y &amp;">B</X-Gene \n>C'),
    ("<unknown/><BR/>DNA", "<unknown/>\nDNA"),
    ("A <ATCG incomplete", "A <ATCG incomplete"),
    ("<plaintext><b>DNA</b></plaintext>", "<plaintext>DNA</plaintext>"),
    ("<textarea><b>RNA</b></textarea>", "<textarea>RNA</textarea>"),
    ('<img alt="&notAValidEntity; &amp;lt; β">', '&notAValidEntity; &lt; β'),
    ("<img alt='&#x1F9EC; &quot;gene&quot;'>", '🧬 "gene"'),
    ("<img ALT=ATCG />", "ATCG"),
    ("&copy; &copy &bogus; &bogus", "© © &bogus; &bogus"),
    ("&#0; &#x110000;", "� �"),
    ("<table><tr><td>A</td><td></td><td>B</td></tr></table>", "A\t\tB"),
    ("<table><tr><td></td><td>B</td></tr></table>", "\tB"),
    ("<ul><li>A<ul><li>B</li></ul></li><li>C</li></ul>", "* A\n* B\n* C"),
    ("<ol start='3'><li>A<ol><li>B</li></ol></li><li>C</li></ol>",
     "3. A\n1. B\n4. C"),
    ("<ol start='invalid'><li>A</li><li>B</li></ol>", "1. A\n2. B"),
    ("<head><script>1<2</script><style>x</style>secret</head><p>body</p>", "body"),
])
def test_additional_manual_boundaries_and_once_decoded_image_alt(source, expected):
    assert convert_html(source).text == expected


def test_import_normalization_cannot_reparse_or_double_decode_core_text():
    core = convert_html('  &amp;lt;b&amp;gt; "RNA"<br>β  ').text
    assert core == '  &lt;b&gt; "RNA"\nβ  '
    assert normalize_snapgene_text(core) == "&lt;b&gt; 'RNA' β"
    assert normalize_snapgene_text('<b>literal</b>') == '<b>literal</b>'


@pytest.mark.parametrize("source", [
    'A </Unknown data="x > y"> B',
    "A <Unknown>DNA</Unknown data='x > y'\n > B",
    'A </Unknown data="&amp; > y"> B',
])
def test_unknown_closing_marker_preserves_exact_consumed_attributes(source):
    assert convert_html(source).text == source


@pytest.mark.parametrize(("entity", "expected"), [
    ("&copy", "©"), ("&amp", "&"), ("&#65", "A"), ("&#x41", "A"),
    ("&notAValidEntity", "&notAValidEntity"), ("&amp;lt", "&lt"),
])
def test_complete_eof_entities_follow_same_once_only_body_and_alt_rule(entity, expected):
    assert convert_html(entity).text == expected
    assert convert_html(f'<img alt="{entity}">').text == expected


@pytest.mark.parametrize(("source", "limits", "resource", "actual", "limit"), [
    ("βββ", HtmlTextLimits(input_utf8_bytes=5), "input_utf8_bytes", 6, 5),
    ("🧬", HtmlTextLimits(output_utf8_bytes=3), "output_utf8_bytes", 4, 3),
    ("<b><i><u>DNA</u></i></b>", HtmlTextLimits(max_nesting=2), "max_nesting", 3, 2),
    ("<X><Y><Z>DNA</Z></Y></X>", HtmlTextLimits(max_nesting=2), "max_nesting", 3, 2),
    ("<head><b><i>hidden</i></b></head>", HtmlTextLimits(max_nesting=2), "max_nesting", 3, 2),
])
def test_resource_limits_are_utf8_aware_and_raise_without_partial_results(
        source, limits, resource, actual, limit):
    with pytest.raises(HtmlTextLimitError) as caught:
        convert_html(source, limits=limits)
    assert caught.value.resource == resource
    assert caught.value.actual == actual
    assert caught.value.limit == limit
    assert not hasattr(caught.value, "text")


def test_exact_limits_succeed_and_failure_does_not_contaminate_next_call():
    assert convert_html("ββ", limits=HtmlTextLimits(input_utf8_bytes=4, output_utf8_bytes=4)).text == "ββ"
    assert convert_html("<b><i>DNA</i></b>", limits=HtmlTextLimits(max_nesting=2)).text == "DNA"
    with pytest.raises(HtmlTextLimitError):
        convert_html("<b>too big</b>", limits=HtmlTextLimits(output_utf8_bytes=3))
    result = convert_html("RNA")
    assert result.text == "RNA" and result.diagnostics == ()


def test_one_mebibyte_complete_text_is_not_truncated_and_next_byte_is_refused():
    text = "ACGT" * 262_144
    assert len(text.encode()) == 1_048_576
    assert convert_html(text).text == text
    with pytest.raises(HtmlTextLimitError) as caught:
        convert_html(text + "A")
    assert caught.value.resource == "input_utf8_bytes"


def test_void_tags_do_not_consume_nesting_budget():
    source = "<br/><hr>" * 300
    assert convert_html(source, limits=HtmlTextLimits(max_nesting=1)).text == "\n" * 600


@pytest.mark.parametrize("field", ["input_utf8_bytes", "output_utf8_bytes", "max_nesting"])
@pytest.mark.parametrize("invalid", [0, -1, True, 1.2, "10", None])
def test_invalid_resource_configuration_is_rejected(field, invalid):
    with pytest.raises(ValueError):
        HtmlTextLimits(**{field: invalid})


@pytest.mark.parametrize("invalid", [None, b"<b>DNA</b>", 17, [], {}])
def test_string_only_interfaces_do_not_coerce_other_field_types(invalid):
    with pytest.raises(TypeError):
        convert_html(invalid)
    with pytest.raises(TypeError):
        normalize_snapgene_text(invalid)


def test_invalid_unicode_and_limit_object_fail_explicitly():
    with pytest.raises(HtmlTextError, match="UTF-8"):
        convert_html("\ud800")
    with pytest.raises(TypeError):
        convert_html("DNA", limits={"max_nesting": 3})


def test_result_is_immutable_and_repeated_calls_do_not_share_state():
    first = convert_html("<b>one")
    with pytest.raises(FrozenInstanceError):
        first.text = "changed"
    for _ in range(50):
        assert convert_html("two").text == "two"
        assert convert_html("two").diagnostics == ()
    assert first.text == "one"


def test_concurrent_calls_match_independent_frozen_expectations():
    inputs = CASES * 4
    with ThreadPoolExecutor(max_workers=8) as workers:
        actual = list(workers.map(lambda case: convert_html(case["input"]).text, inputs))
    assert actual == [case["core_text_expected"] for case in inputs]


def test_scientific_sdk_converter_import_has_no_qt_network_or_old_converter_dependency():
    code = """
import importlib.abc,json,sys
sys.path.insert(0,sys.argv[1])
blocked=('PySide6','PyQt6','html2text','snapgene_reader','urllib','requests')
class RejectThirdParty(importlib.abc.MetaPathFinder):
    def find_spec(self,fullname,path=None,target=None):
        if fullname.split('.')[0] in blocked:
            raise AssertionError('forbidden import: '+fullname)
sys.meta_path.insert(0,RejectThirdParty())
before=set(sys.modules)
from sproutgene.core.html_text import convert_html
assert convert_html('<b>DNA</b>').text=='DNA'
assert not any(name.split('.')[0] in blocked for name in set(sys.modules)-before)
assert not any(name.split('.')[0] in blocked[:4] for name in sys.modules)
print(json.dumps(dict(passed=True)))
"""
    completed = subprocess.run([sys.executable, "-c", code, str(ROOT)],
                               text=True, capture_output=True, timeout=10)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert json.loads(completed.stdout)["passed"]
