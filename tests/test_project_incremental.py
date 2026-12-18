"""路线 A / A3：范围索引、全量回退和原子提交测试。"""

from sproutgene.core.project_incremental import DependencyRangeIndex, ReferencePlan, apply_incremental
from sproutgene.core.project_model import (
    DependencyObject, DependencyState, EditOperation, OrderedLocation, OrderedRange, SequenceProject,
)
from sproutgene.core.project_reference import AnnotationSpec, CdsSpec, PrimerSpec


def _location(*parts, strand=1):
    return OrderedLocation(tuple(OrderedRange(*part) for part in parts), strand)


def _dependency(project, dependency_id, location, kind="annotation", state=DependencyState.VALID):
    return DependencyObject(
        dependency_id, kind, location, project.current.version_id, "a3", state,
    )


def test_range_index_uses_actual_cross_origin_parts_not_envelope():
    project = SequenceProject.create("index", "A" * 100, "circular")
    cross = _dependency(project, "cross", _location((90, 100), (0, 8)))
    middle = _dependency(project, "middle", _location((45, 50)))
    index = DependencyRangeIndex([cross, middle])

    assert index.query(OrderedRange(20, 30)) == ()
    assert index.query(OrderedRange(45, 50)) == ("middle",)
    assert index.query(OrderedRange(92, 96)) == ("cross",)


def test_local_replace_commits_when_reference_agrees():
    project = SequenceProject.create("local", "ATGAAATAGCCCCCC", "linear")
    annotation = _dependency(project, "annotation", _location((0, 9)))
    project = project.with_dependencies([annotation])
    plan = ReferencePlan(annotations=(AnnotationSpec("annotation", annotation.location, "ATGAAATAG"),))

    result = apply_incremental(project, EditOperation.replace(10, 13, "GGG"), plan)

    assert result.accepted is True
    assert result.impact.dependency_ids == ()
    assert result.fallback_used is False
    assert result.project.dependencies[0].state is DependencyState.VALID
    assert result.project.current.sequence == "ATGAAATAGCGGGCC"


def test_copy_and_enzyme_rules_force_full_fallback_and_keep_ambiguous_state():
    project = SequenceProject.create("copy", "ACGT" * 10, "linear")
    annotation = _dependency(project, "annotation", _location((4, 8)))
    project = project.with_dependencies([annotation])
    plan = ReferencePlan(
        annotations=(AnnotationSpec("annotation", annotation.location, "ACGT"),),
        enzyme_names=("EcoRI",),
    )

    result = apply_incremental(project, EditOperation.copy(4, 8, 16), plan)

    assert result.accepted is True
    assert result.impact.requires_full_recompute is True
    assert result.fallback_used is True
    assert any("一对多" in reason for reason in result.fallback_reasons)
    assert result.project.dependencies[0].state is DependencyState.STALE


def test_reference_can_make_a_preexisting_stale_object_valid_only_when_mapping_is_safe():
    project = SequenceProject.create("reconcile", "ATGAAATAGCCCCCC", "linear")
    stale = _dependency(project, "annotation", _location((0, 9)), state=DependencyState.STALE)
    project = project.with_dependencies([stale])
    plan = ReferencePlan(annotations=(AnnotationSpec("annotation", stale.location, "ATGAAATAG"),))

    result = apply_incremental(project, EditOperation.replace(10, 13, "GGG"), plan)

    assert result.accepted is True
    assert result.fallback_used is True
    assert result.project.dependencies[0].state is DependencyState.STALE
    assert "local=stale, reference=valid" in result.mismatches[0]


def test_invalid_reference_plan_rejects_without_partial_commit():
    project = SequenceProject.create("reject", "ATGAAATAG", "linear")
    annotation = _dependency(project, "annotation", _location((0, 9)))
    project = project.with_dependencies([annotation])
    duplicate = AnnotationSpec("annotation", annotation.location, "ATGAAATAG")
    plan = ReferencePlan(annotations=(duplicate, duplicate))

    result = apply_incremental(project, EditOperation.replace(0, 3, "CCC"), plan)

    assert result.accepted is False
    assert result.project is project
    assert result.staged is None
    assert "重复" in result.errors[0]


def test_untracked_dependency_is_explicitly_unsupported_after_commit():
    project = SequenceProject.create("untracked", "ATGAAATAGCCCCCC", "linear")
    tracked = _dependency(project, "tracked", _location((0, 9)))
    untracked = _dependency(project, "untracked", _location((10, 15)), kind="primer")
    project = project.with_dependencies([tracked, untracked])
    plan = ReferencePlan(annotations=(AnnotationSpec("tracked", tracked.location, "ATGAAATAG"),))

    result = apply_incremental(project, EditOperation.replace(10, 13, "GGG"), plan)

    assert result.accepted is True
    assert result.project.dependencies[0].state is DependencyState.VALID
    assert result.project.dependencies[1].state is DependencyState.UNSUPPORTED
    assert "缺少可执行" in result.project.dependencies[1].reason


def test_reference_materialization_failure_rejects_without_partial_commit():
    project = SequenceProject.create("missing-location", "ATGAAATAG", "linear")
    dependency = DependencyObject(
        "annotation", "annotation", None, project.current.version_id, "a3",
    )
    project = project.with_dependencies([dependency])
    plan = ReferencePlan(annotations=(AnnotationSpec("annotation", _location((0, 3)), "ATG"),))

    result = apply_incremental(project, EditOperation.replace(3, 6, "CCC"), plan)

    assert result.accepted is False
    assert result.project is project
    assert result.staged is not None
    assert "全量参考校验失败" in result.errors[0]


def test_global_transform_and_reference_failure_are_explicitly_propagated():
    project = SequenceProject.create("global", "ATGAAATAG", "linear")
    cds = _dependency(project, "cds", _location((0, 9)))
    primer = _dependency(project, "primer", _location((0, 6)), kind="primer")
    project = project.with_dependencies([cds, primer])
    plan = ReferencePlan(
        cds=(CdsSpec("cds", cds.location, codon_start=4),),
        primers=(PrimerSpec("primer", "ATGAAA", 1, primer.location),),
    )

    result = apply_incremental(project, EditOperation.reverse_complement(), plan)

    assert result.accepted is True
    assert result.impact.requires_full_recompute is True
    assert result.fallback_used is True
    assert result.project.dependencies[0].state is DependencyState.FAILED
    assert result.project.dependencies[1].state is DependencyState.VALID
