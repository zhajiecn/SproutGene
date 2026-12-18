"""Independent HT2 objects, evidence, resource and save-contract checks.

Targets are frozen HT0 JSON/manual fixtures. These tests do not import either
removed upstream distribution or use the new converter to derive expectations.
"""
from __future__ import annotations

import builtins
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import struct
import subprocess
import sys
import xml.etree.ElementTree as ET

import pytest
import xmltodict

from sproutgene._vendor.snapgene_reader import snapgene_file_to_dict, snapgene_file_to_seqrecord
from sproutgene._vendor.snapgene_reader._import_source import ReaderLimits, SOURCE_KEY
from sproutgene.core.html_text import HtmlTextLimits, convert_html, normalize_snapgene_text
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.io import load


ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "tests/fixtures/html_text"
SAMPLE = FIX / "synthetic_linear_rich.dna"


def _read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _sha(raw):
    return hashlib.sha256(raw).hexdigest()


def _record(record, *, remove_source=True):
    def location(value):
        def position(pos):
            return {"class": type(pos).__name__, "integer": int(pos), "string": str(pos)}
        result = {"class": type(value).__name__, "start": position(value.start), "end": position(value.end), "strand": value.strand, "ref": value.ref, "ref_db": value.ref_db}
        if hasattr(value, "operator"):
            result.update(operator=value.operator, parts=[location(p) for p in value.parts])
        return result
    annotations = dict(record.annotations)
    if remove_source:
        annotations.pop(SOURCE_KEY, None)
    return {"sequence": str(record.seq), "length": len(record), "id": record.id, "name": record.name, "description": record.description, "dbxrefs": record.dbxrefs, "annotations": annotations, "letter_annotations": record.letter_annotations, "features": [{"type": f.type, "id": f.id, "location": location(f.location), "qualifiers": f.qualifiers} for f in record.features]}


def _packets(raw):
    rows, offset, packet_index = [], 0, -1
    while offset < len(raw):
        kind = raw[offset]
        size = struct.unpack(">I", raw[offset + 1:offset + 5])[0]
        body = raw[offset + 5:offset + 5 + size]
        assert len(body) == size
        packet_index += 1
        rows.append((packet_index, kind, body))
        offset += 5 + size
    return rows


def _expected_converted_raw_values(path):
    """Independently enumerate the frozen legacy field-conversion scope."""
    values = []
    def notes_value(value):
        if isinstance(value, str):
            values.append(value)
        elif isinstance(value, dict):
            for inner in value.values():
                notes_value(inner)
        # Lists intentionally remain outside Notes conversion scope.
    for _, kind, body in _packets(path.read_bytes()):
        if kind == 6:
            notes_value(xmltodict.parse(body))
        elif kind == 10:
            root = ET.fromstring(body)
            for item in root.findall("Feature"):
                for qualifier in item.findall("Q"):
                    for value in qualifier.findall("V"):
                        attrs = list(value.attrib.items())
                        if attrs and attrs[0][0] != "int":
                            values.append(attrs[0][1])
    return Counter(values)


def _minimal(sequence="ACGT", *, features=b"<Features/>", notes=b"<Notes/>"):
    def packet(kind, body):
        return bytes([kind]) + struct.pack(">I", len(body)) + body
    raw = packet(9, b"SnapGene" + struct.pack(">HHH", 1, 1, 1))
    if sequence is not None:
        raw += packet(0, b"\x02" + sequence.encode("ascii"))
    if features is not None:
        raw += packet(10, features)
    if notes is not None:
        raw += packet(6, notes)
    return raw


@pytest.mark.parametrize("reader", [snapgene_file_to_seqrecord, load])
def test_reader_matches_synthetic_record(reader):
    assert _record(reader(str(SAMPLE))) == _read(FIX / "synthetic_target_records.json")["records"][SAMPLE.name]


@pytest.mark.parametrize("name", ["synthetic_linear_rich.dna", "synthetic_circular_segments.dna"])
def test_complete_synthetic_object_equals_independent_manual_target(name):
    expected = _read(FIX / "synthetic_target_records.json")["records"][name]
    assert _record(snapgene_file_to_seqrecord(str(FIX / name))) == expected


def test_synthetic_dictionary_preserves_feature_fields():
    actual = snapgene_file_to_dict(str(SAMPLE))
    actual.pop(SOURCE_KEY)
    assert [f["type"] for f in actual["features"]] == ["promoter", "CDS", "misc_feature"]
    assert actual["features"][0]["name"] == "正向启动子"


@pytest.mark.parametrize("name", ["synthetic_linear_rich.dna", "synthetic_circular_segments.dna"])
def test_raw_xml_and_every_converted_field_captured(name):
    path = FIX / name
    source = snapgene_file_to_seqrecord(str(path)).annotations[SOURCE_KEY]
    assert source["schema_version"] == 1
    assert source["rule_version"] == "sg-html-text-v1"
    assert source["upstream_reader"]["version"] == "0.1.23"
    assert source["upstream_reader"]["source_sha256"] == "d9fb32db7560ef99189af56822ffeec6fa5bad910c3ce015d671d1dd93206c19"
    assert source["source_file_sha256"] == _sha(path.read_bytes())
    expected_packets = [(index, kind, body) for index, kind, body in _packets(path.read_bytes()) if kind in (6, 10)]
    assert len(source["raw_xml_packets"]) == len(expected_packets)
    for actual, (index, kind, raw) in zip(source["raw_xml_packets"], expected_packets):
        assert actual == {"packet_index": index, "kind": kind, "sha256": _sha(raw), "raw_xml": raw.decode("utf-8")}
    rows = source["text_fields"]
    assert len({row["path"] for row in rows}) == len(rows)
    assert Counter(row["raw_text"] for row in rows) == _expected_converted_raw_values(path)
    assert all(isinstance(row["core_text"], str) and isinstance(row["converted_text"], str) and isinstance(row["diagnostics"], list) for row in rows)
    assert len(rows) == (11 if name == "synthetic_linear_rich.dna" else 3)


def test_nbsp_compatibility_is_reader_specific():
    data = _minimal(notes=b"<Notes><Comment>A&amp;nbsp;B</Comment></Notes>")
    source = snapgene_file_to_seqrecord(fileobject=io.BytesIO(data)).annotations[SOURCE_KEY]
    rows = [row for row in source["text_fields"] if "compat:nbsp_to_space" in row["diagnostics"]]
    assert len(rows) == 1
    for row in rows:
        assert "\u00a0" in row["core_text"]
        assert "\u00a0" not in row["converted_text"]
        assert row["converted_text"] == normalize_snapgene_text(row["core_text"]).replace("\u00a0", " ")
        assert "\u00a0" in row["raw_text"] or "&nbsp;" in row["raw_text"]
    assert convert_html("A&nbsp;B").text == "A\u00a0B"
    assert normalize_snapgene_text("A\u00a0B") == "A\u00a0B"


def test_notes_lists_multivalue_integer_and_keyed_dict_preserved():
    record = snapgene_file_to_seqrecord(str(FIX / "synthetic_linear_rich.dna"))
    assert record.annotations["Custom"] == {"Rich": "nested", "Count": "3", "Entry": ["<b>first</b>", "<i>second</i>"]}
    qualifiers = record.features[1].qualifiers
    assert qualifiers["note"] == ["first note", "second <tag>", "color: #2196f3"]
    assert type(qualifiers["codon_start"]) is int and qualifiers["codon_start"] == 1
    assert qualifiers["mapping"] == {"one": "甲乙", "two": "second"}
    assert not any("Entry" in row["path"] for row in record.annotations[SOURCE_KEY]["text_fields"])


def test_literal_and_circular_flattening_boundary_is_explicit():
    record = snapgene_file_to_seqrecord(str(FIX / "synthetic_circular_segments.dna"))
    assert [(int(f.location.start), int(f.location.end), f.location.strand) for f in record.features] == [(0, 120, 1), (4, 25, -1)]
    source = record.annotations[SOURCE_KEY]
    assert "113-120" in source["raw_xml_packets"][0]["raw_xml"]
    assert "1-12" in source["raw_xml_packets"][0]["raw_xml"]
    assert any("compound/circular" in boundary for boundary in source["support_boundaries"])
    linear = snapgene_file_to_seqrecord(str(FIX / "synthetic_linear_rich.dna"))
    assert linear.features[2].qualifiers["note"][0] == "<ATCG> &lt;b&gt;"


@pytest.mark.parametrize("name", ["wrong_magic.dna", "truncated_header.dna", "truncated_packet.dna", "invalid_xml.dna"])
def test_invalid_input_rejected_and_supplied_handle_closed(name):
    handle = io.BytesIO((FIX / name).read_bytes())
    with pytest.raises(Exception):
        snapgene_file_to_seqrecord(fileobject=handle)
    assert handle.closed


def test_fileobject_success_closed_and_data_independent():
    handle = io.BytesIO(SAMPLE.read_bytes())
    record = snapgene_file_to_seqrecord(fileobject=handle)
    assert handle.closed
    assert _record(record) == _read(FIX / "synthetic_target_records.json")["records"][SAMPLE.name]


@pytest.mark.parametrize("arguments", [{}, {"filepath": SAMPLE, "fileobject": io.BytesIO(b"unused")}])
def test_exactly_one_input_required(arguments):
    with pytest.raises(ValueError, match="exactly one"):
        snapgene_file_to_dict(**arguments)


def test_text_handle_is_rejected_and_closed():
    handle = io.StringIO("not bytes")
    with pytest.raises(ValueError, match="binary"):
        snapgene_file_to_dict(fileobject=handle)
    assert handle.closed


@pytest.mark.parametrize("notes", [None, b"<Notes/>"])
def test_missing_or_empty_notes_and_empty_features_supported(notes):
    record = snapgene_file_to_seqrecord(fileobject=io.BytesIO(_minimal(notes=notes)))
    assert str(record.seq) == "ACGT" and record.features == []
    assert record.annotations["topology"] == "linear"


def test_no_supported_dna_rejected():
    with pytest.raises(ValueError, match="No supported"):
        snapgene_file_to_seqrecord(fileobject=io.BytesIO(_minimal(sequence=None)))


def test_default_resource_values_match_frozen_contract():
    values = _read(FIX / "contract.json")["resources"]
    limits = ReaderLimits()
    assert (limits.file_bytes, limits.xml_packet_bytes, limits.aggregate_raw_text_bytes, limits.snapshot_bytes) == tuple(values[k] for k in ["reader_file_bytes", "reader_xml_packet_bytes", "aggregate_raw_text_utf8_bytes", "snapshot_serialized_utf8_bytes"])
    assert (limits.html.input_utf8_bytes, limits.html.max_nesting, limits.html.output_utf8_bytes) == (values["input_utf8_bytes"], values["max_nesting"], values["output_utf8_bytes"])


@pytest.mark.parametrize("field", ["file_bytes", "xml_packet_bytes", "aggregate_raw_text_bytes", "snapshot_bytes"])
@pytest.mark.parametrize("value", [0, -1, True, 1.0, float("nan")])
def test_resource_values_strict_positive_int(field, value):
    with pytest.raises(ValueError):
        ReaderLimits(**{field: value})


def test_file_budget_exact_and_plus_one():
    raw = (FIX / "synthetic_linear_rich.dna").read_bytes()
    assert snapgene_file_to_seqrecord(fileobject=io.BytesIO(raw), limits=ReaderLimits(file_bytes=len(raw)))
    handle = io.BytesIO(raw)
    with pytest.raises(ValueError, match="file_bytes"):
        snapgene_file_to_seqrecord(fileobject=handle, limits=ReaderLimits(file_bytes=len(raw)-1))
    assert handle.closed


def test_default_file_budget_actual_sparse_plus_one(tmp_path):
    path = tmp_path / "over64MiB.dna"
    with path.open("wb") as handle:
        handle.truncate(67_108_865)
    with pytest.raises(ValueError, match="file_bytes"):
        snapgene_file_to_seqrecord(filepath=path)


def test_xml_packet_budget_exact_and_plus_one():
    raw = (FIX / "synthetic_linear_rich.dna").read_bytes()
    size = max(len(body) for _, kind, body in _packets(raw) if kind in (6, 10))
    assert snapgene_file_to_seqrecord(fileobject=io.BytesIO(raw), limits=ReaderLimits(xml_packet_bytes=size))
    with pytest.raises(ValueError, match="xml_packet_bytes"):
        snapgene_file_to_seqrecord(fileobject=io.BytesIO(raw), limits=ReaderLimits(xml_packet_bytes=size-1))


def test_aggregate_text_budget_exact_and_plus_one():
    path = FIX / "synthetic_linear_rich.dna"
    raw_size = sum(len(text.encode("utf-8")) * count for text, count in _expected_converted_raw_values(path).items())
    assert snapgene_file_to_seqrecord(filepath=path, limits=ReaderLimits(aggregate_raw_text_bytes=raw_size))
    with pytest.raises(ValueError, match="aggregate_raw_text_bytes"):
        snapgene_file_to_seqrecord(filepath=path, limits=ReaderLimits(aggregate_raw_text_bytes=raw_size-1))


def test_serialized_snapshot_budget_exact_and_plus_one():
    path = FIX / "synthetic_linear_rich.dna"
    source = snapgene_file_to_seqrecord(filepath=path).annotations[SOURCE_KEY]
    size = len(json.dumps(source, ensure_ascii=False, separators=(",", ":")).encode("utf-8"))
    assert snapgene_file_to_seqrecord(filepath=path, limits=ReaderLimits(snapshot_bytes=size))
    with pytest.raises(ValueError, match="snapshot_bytes"):
        snapgene_file_to_seqrecord(filepath=path, limits=ReaderLimits(snapshot_bytes=size-1))


def test_html_budget_error_has_field_path_and_handle_closes():
    handle = io.BytesIO((FIX / "synthetic_linear_rich.dna").read_bytes())
    with pytest.raises(ValueError, match=r"packet\[.*Q.*input_utf8_bytes"):
        snapgene_file_to_seqrecord(fileobject=handle, limits=ReaderLimits(html=HtmlTextLimits(input_utf8_bytes=1)))
    assert handle.closed


@pytest.mark.parametrize("kind", ["notes", "nested_notes", "feature"])
def test_namespace_collision_fails_without_overwrite(kind):
    if kind == "notes":
        raw = _minimal(notes=f"<Notes><{SOURCE_KEY}>user data</{SOURCE_KEY}></Notes>".encode())
    elif kind == "nested_notes":
        raw = _minimal(notes=f"<Notes><Custom><{SOURCE_KEY}>user data</{SOURCE_KEY}></Custom></Notes>".encode())
    else:
        raw = _minimal(features=f'<Features><Feature name="x" type="misc_feature"><Segment range="1-2" color="#f00"/><Q name="{SOURCE_KEY}"><V text="user"/></Q></Feature></Features>'.encode())
    handle = io.BytesIO(raw)
    with pytest.raises(ValueError, match="namespace collision"):
        snapgene_file_to_seqrecord(fileobject=handle)
    assert handle.closed


def test_parallel_calls_have_independent_source_and_records():
    names = ["synthetic_linear_rich.dna", "synthetic_circular_segments.dna"] * 10
    expected = _read(FIX / "synthetic_target_records.json")["records"]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lambda name: snapgene_file_to_seqrecord(filepath=FIX / name), names))
    for name, record in zip(names, results):
        assert _record(record) == expected[name]
    results[0].annotations[SOURCE_KEY]["text_fields"][0]["raw_text"] = "mutated only first"
    assert results[2].annotations[SOURCE_KEY]["text_fields"][0]["raw_text"] != "mutated only first"


@pytest.mark.parametrize("name", ["synthetic_linear_rich.dna", "synthetic_circular_segments.dna"])
def test_saved_project_reopens_after_test_dna_moved_without_old_packages(name, tmp_path, monkeypatch):
    path = FIX / name
    copy = tmp_path / "input.dna"
    copy.write_bytes(path.read_bytes())
    record = load(str(copy))
    expected = _record(record, remove_source=False)
    saved = tmp_path / "output.sgene"
    export_sgene(record, str(saved))
    copy.rename(tmp_path / "original_moved.dna")
    original_import = builtins.__import__
    def blocked(name, *args, **kwargs):
        if name.split(".")[0] in {"html2text", "snapgene_reader"}:
            raise AssertionError("Removed distribution must not be imported")
        return original_import(name, *args, **kwargs)
    monkeypatch.setattr(builtins, "__import__", blocked)
    reopened, _, _ = import_sgene_document(str(saved))
    assert _record(reopened, remove_source=False) == expected
    source = reopened.annotations[SOURCE_KEY]
    assert source["raw_xml_packets"] and source["source_file_sha256"] == _sha(path.read_bytes())


def test_fresh_child_forbids_old_package_imports_and_reads_and_reopens(tmp_path):
    saved = tmp_path / "blocked.sgene"
    command = '''import importlib.abc,sys,json
class Block(importlib.abc.MetaPathFinder):
 def find_spec(self, fullname, path=None, target=None):
  if fullname.split('.')[0] in {'html2text','snapgene_reader'}: raise RuntimeError('forbidden old package')
sys.meta_path.insert(0,Block())
from sproutgene.io import load
from sproutgene.core.sgene_format import export_sgene,import_sgene_document
r=load(sys.argv[1]);export_sgene(r,sys.argv[2]);b,_,_=import_sgene_document(sys.argv[2])
assert str(r.seq)==str(b.seq) and r.annotations==b.annotations
assert not any(k.split('.')[0] in {'html2text','snapgene_reader'} for k in sys.modules)
print(json.dumps({'passed':True,'length':len(b),'source_present':'sproutgene_html_import_source_v1' in b.annotations}))
'''
    process = subprocess.run([sys.executable, "-c", command, str(SAMPLE), str(saved)], cwd=ROOT, capture_output=True, text=True, timeout=30)
    assert process.returncode == 0, process.stderr
    assert json.loads(process.stdout) == {"passed": True, "length": 200, "source_present": True}


def test_snapshot_bearing_save_failure_preserves_existing_file_and_record(tmp_path, monkeypatch):
    import sproutgene.core.sgene_format as format_module
    record = load(str(SAMPLE))
    before_record = _record(record, remove_source=False)
    target = tmp_path / "protected.sgene"
    export_sgene(record, str(target))
    before_file = target.read_bytes()
    def failed_replace(source, destination):
        raise OSError("controlled HT2 commit failure")
    monkeypatch.setattr(format_module.os, "replace", failed_replace)
    with pytest.raises(OSError, match="controlled HT2"):
        export_sgene(record, str(target))
    assert target.read_bytes() == before_file
    assert _record(record, remove_source=False) == before_record
    assert not list(tmp_path.glob(".protected.sgene.*.tmp"))


def test_later_edit_save_reopen_retains_original_import_evidence(tmp_path):
    import copy
    from Bio.Seq import Seq
    record = load(str(FIX / "synthetic_linear_rich.dna"))
    original_evidence = copy.deepcopy(record.annotations[SOURCE_KEY])
    original_sequence = str(record.seq)
    record.seq = Seq(("A" if original_sequence[0] != "A" else "C") + original_sequence[1:])
    record.features[0].qualifiers["note"][0] = "user edit"
    target = tmp_path / "edited.sgene"
    export_sgene(record, str(target))
    reopened, _, _ = import_sgene_document(str(target))
    assert str(reopened.seq) == str(record.seq) != original_sequence
    assert reopened.features[0].qualifiers["note"][0] == "user edit"
    assert reopened.annotations[SOURCE_KEY] == original_evidence
