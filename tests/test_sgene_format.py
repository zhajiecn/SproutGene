""".sgene 格式的兼容性、无损往返及故障安全测试。"""

import json

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import (
    AfterPosition,
    BeforePosition,
    CompoundLocation,
    ExactPosition,
    FeatureLocation,
    OneOfPosition,
    SeqFeature,
    WithinPosition,
)
from Bio.SeqRecord import SeqRecord

import sproutgene.core.sgene_format as sgene_format
from sproutgene.core.sgene_format import export_sgene, import_sgene


def test_roundtrip(tmp_path):
    rec = SeqIO.read("test_plasmid.gb", "genbank")
    target = tmp_path / "plasmid.sgene"

    export_sgene(rec, target)
    back = import_sgene(target)

    assert back.name == rec.name
    assert len(back.seq) == len(rec.seq)
    assert len(back.features) == len(rec.features)
    assert str(back.seq) == str(rec.seq)
    assert back.annotations == rec.annotations


def test_roundtrip_preserves_compound_fuzzy_locations_and_metadata(tmp_path):
    rec = SeqRecord(Seq("ATGCGTACGTTACGATCGTA"), id="project-1", name="demo")
    rec.description = "用于位置与元数据往返测试"
    rec.annotations = {
        "molecule_type": "DNA",
        "topology": "circular",
        "project": {"owner": "Lab A", "revision": 2},
    }
    rec.letter_annotations["phred_quality"] = list(range(len(rec)))
    rec.features = [
        SeqFeature(
            CompoundLocation(
                [
                    FeatureLocation(BeforePosition(16), ExactPosition(20), strand=1),
                    FeatureLocation(ExactPosition(0), AfterPosition(4), strand=1),
                ],
                operator="join",
            ),
            type="CDS",
            id="cross-origin-cds",
            qualifiers={"label": ["cross-origin"], "note": ["keeps both parts"]},
        ),
        SeqFeature(
            FeatureLocation(
                WithinPosition(1, 1, 3),
                OneOfPosition(8, [ExactPosition(8), ExactPosition(10)]),
                strand=-1,
                ref="reference-sequence",
                ref_db="INSDC",
            ),
            type="misc_feature",
            id="fuzzy-feature",
        ),
    ]
    target = tmp_path / "metadata.sgene"

    export_sgene(rec, target)
    back = import_sgene(target)

    assert back.annotations == rec.annotations
    assert back.letter_annotations == rec.letter_annotations
    assert back.features[0].id == "cross-origin-cds"
    assert back.features[0].qualifiers == rec.features[0].qualifiers
    assert isinstance(back.features[0].location, CompoundLocation)
    assert back.features[0].location.operator == "join"
    assert [repr(part) for part in back.features[0].location.parts] == [
        repr(part) for part in rec.features[0].location.parts
    ]
    assert repr(back.features[1].location) == repr(rec.features[1].location)


def test_import_accepts_legacy_v1_format(tmp_path):
    target = tmp_path / "legacy.sgene"
    target.write_text(
        json.dumps(
            {
                "format": "sgene",
                "version": "1.0",
                "sequence": {
                    "name": "legacy",
                    "id": "legacy-id",
                    "description": "old project",
                    "length": 4,
                    "bases": "ATGC",
                    "circular": True,
                    "molecule_type": "DNA",
                },
                "features": [
                    {
                        "type": "CDS",
                        "start": 1,
                        "end": 4,
                        "strand": -1,
                        "qualifiers": {"label": ["old CDS"]},
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    back = import_sgene(target)

    assert str(back.seq) == "ATGC"
    assert back.annotations["topology"] == "circular"
    assert repr(back.features[0].location) == "SimpleLocation(ExactPosition(1), ExactPosition(4), strand=-1)"


@pytest.mark.parametrize(
    ("document", "match"),
    [
        ({"format": "other", "version": "1.1", "sequence": {}, "features": []}, "项目文件"),
        ({"format": "sgene", "version": "99", "sequence": {}, "features": []}, "不支持的 .sgene 版本"),
        (
            {
                "format": "sgene",
                "version": "1.1",
                "sequence": {"bases": "ATGC", "length": 3},
                "features": [],
            },
            "实际长度为 4",
        ),
    ],
)
def test_import_rejects_invalid_document_contract(tmp_path, document, match):
    target = tmp_path / "invalid.sgene"
    target.write_text(json.dumps(document), encoding="utf-8")

    with pytest.raises(ValueError, match=match):
        import_sgene(target)


def test_export_rejects_unserializable_metadata_without_replacing_target(tmp_path):
    target = tmp_path / "protected.sgene"
    target.write_text("previous content", encoding="utf-8")
    rec = SeqRecord(Seq("ATGC"), id="bad")
    rec.annotations["unsupported"] = object()

    with pytest.raises(ValueError, match="不支持"):
        export_sgene(rec, target)

    assert target.read_text(encoding="utf-8") == "previous content"


def test_export_keeps_existing_file_when_atomic_replace_fails(tmp_path, monkeypatch):
    target = tmp_path / "protected.sgene"
    target.write_text("previous content", encoding="utf-8")
    rec = SeqRecord(Seq("ATGC"), id="test")

    def fail_replace(source, destination):
        raise OSError("simulated replacement failure")

    monkeypatch.setattr(sgene_format.os, "replace", fail_replace)

    with pytest.raises(OSError, match="simulated replacement failure"):
        export_sgene(rec, target)

    assert target.read_text(encoding="utf-8") == "previous content"
    assert not list(tmp_path.glob(".protected.sgene.*.tmp"))


def test_malformed_raises(tmp_path):
    target = tmp_path / "malformed.sgene"
    target.write_text("{not json", encoding="utf-8")

    with pytest.raises(ValueError, match="JSON 解析失败"):
        import_sgene(target)
