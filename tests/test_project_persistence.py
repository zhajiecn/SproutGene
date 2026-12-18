"""A4：统一项目版本在 .sgene 中的保存、重开与兼容性测试。"""

import json

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from sproutgene.core.project_model import (
    DependencyObject,
    EditOperation,
    OrderedLocation,
    OrderedRange,
    SequenceProject,
)
from sproutgene.core.sgene_format import export_sgene, import_sgene_project


def _project_with_edit() -> SequenceProject:
    project = SequenceProject.create("persisted", "AAAACCCCGGGGTTTT", "circular")
    project = project.with_dependencies([DependencyObject(
        "feature-1", "feature", OrderedLocation((OrderedRange(12, 16),), 1),
        project.current.version_id, "a4-test",
    )])
    result = project.apply(EditOperation.replace(4, 8, "GGGG", "A4 保存测试"))
    assert result.accepted
    return result.project


def _record_for(project: SequenceProject) -> SeqRecord:
    record = SeqRecord(Seq(project.current.sequence), id="record", name="record")
    record.annotations = {"molecule_type": "DNA", "topology": project.current.topology}
    return record


def test_sgene_roundtrip_restores_exact_project_version_state(tmp_path):
    project = _project_with_edit()
    target = tmp_path / "versioned.sgene"

    export_sgene(_record_for(project), target, project=project)
    record, restored = import_sgene_project(target)

    assert str(record.seq) == project.current.sequence
    assert restored == project
    document = json.loads(target.read_text(encoding="utf-8"))
    assert document["version"] == "1.4"
    assert document["project_state"]["current"]["version_id"] == "persisted:1"


def test_sgene_without_project_state_remains_readable_and_returns_none(tmp_path):
    record = SeqRecord(Seq("ATGC"), id="legacy-compatible", name="legacy-compatible")
    record.annotations = {"molecule_type": "DNA", "topology": "linear"}
    target = tmp_path / "plain-v12.sgene"

    export_sgene(record, target)
    restored_record, project = import_sgene_project(target)

    assert str(restored_record.seq) == "ATGC"
    assert project is None


@pytest.mark.parametrize("field, value, match", [
    ("sequence", "TTTT", "当前序列"),
    ("topology", "linear", "拓扑"),
])
def test_export_rejects_mixed_record_and_project_without_replacing_target(
    tmp_path, field, value, match
):
    project = _project_with_edit()
    record = _record_for(project)
    if field == "sequence":
        record.seq = Seq(value)
    else:
        record.annotations["topology"] = value
    target = tmp_path / "protected.sgene"
    target.write_text("unchanged", encoding="utf-8")

    with pytest.raises(ValueError, match=match):
        export_sgene(record, target, project=project)

    assert target.read_text(encoding="utf-8") == "unchanged"


def test_import_rejects_project_state_that_disagrees_with_file_sequence(tmp_path):
    project = _project_with_edit()
    target = tmp_path / "corrupt.sgene"
    export_sgene(_record_for(project), target, project=project)
    document = json.loads(target.read_text(encoding="utf-8"))
    document["project_state"]["current"]["sequence"] = "A" * len(project.current.sequence)
    target.write_text(json.dumps(document), encoding="utf-8")

    with pytest.raises(ValueError, match="不一致"):
        import_sgene_project(target)


def test_import_rejects_dependency_bound_to_another_project_version(tmp_path):
    project = _project_with_edit()
    target = tmp_path / "wrong-dependency-version.sgene"
    export_sgene(_record_for(project), target, project=project)
    document = json.loads(target.read_text(encoding="utf-8"))
    document["project_state"]["dependencies"][0]["source_version_id"] = "persisted:0"
    target.write_text(json.dumps(document), encoding="utf-8")

    with pytest.raises(ValueError, match="当前分子版本"):
        import_sgene_project(target)
