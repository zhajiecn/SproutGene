"""路线 A / A1：分子版本、来源映射和依赖状态的规范性测试。"""

import pytest

from sproutgene.core.project_model import (
    DependencyObject,
    DependencyState,
    EditOperation,
    OrderedLocation,
    OrderedRange,
    SequenceProject,
)


def _dependency(project, name, parts, **kwargs):
    return DependencyObject(
        dependency_id=name,
        kind=kwargs.pop("kind", "feature"),
        location=OrderedLocation(tuple(OrderedRange(*part) for part in parts), kwargs.pop("strand", 1)),
        source_version_id=project.current.version_id,
        rule_version="a1",
        **kwargs,
    )


class TestSequenceProjectVersions:
    def test_delete_keeps_cross_origin_parts_in_order_and_marks_overlap_stale(self):
        project = SequenceProject.create("circle", "A" * 100, "circular")
        cross_origin = _dependency(project, "cross-origin", [(90, 100), (0, 8)])
        overlaps_delete = _dependency(project, "overlap", [(21, 26)])
        project = project.with_dependencies([cross_origin, overlaps_delete])

        result = project.apply(EditOperation.replace(20, 30, ""))

        assert result.accepted is True
        assert result.version.sequence == "A" * 90
        valid, stale = result.dependencies
        assert valid.state is DependencyState.VALID
        assert [(part.start, part.end) for part in valid.location.parts] == [(80, 90), (0, 8)]
        assert stale.state is DependencyState.STALE
        assert "删除或替换" in stale.reason

    def test_copy_creates_one_to_many_provenance_and_refuses_ambiguous_dependency(self):
        project = SequenceProject.create("copy", "ACGT" * 10, "linear")
        copied = _dependency(project, "copied-region", [(4, 8)])
        outside = _dependency(project, "outside", [(20, 24)])
        project = project.with_dependencies([copied, outside])

        result = project.apply(EditOperation.copy(4, 8, 16))

        assert result.accepted is True
        duplicate = [segment for segment in result.version.source_segments if segment.relation == "duplicated"]
        assert len(duplicate) == 1
        assert (duplicate[0].source.start, duplicate[0].source.end) == (4, 8)
        assert (duplicate[0].target.start, duplicate[0].target.end) == (16, 20)
        assert result.dependencies[0].state is DependencyState.STALE
        assert "无法唯一更新" in result.dependencies[0].reason
        assert result.dependencies[1].state is DependencyState.VALID
        assert [(p.start, p.end) for p in result.dependencies[1].location.parts] == [(24, 28)]

    def test_inversion_reverses_location_strand_and_reverse_complement_is_supported(self):
        project = SequenceProject.create("invert", "AAAACCCCGGGGTTTT", "linear")
        feature = _dependency(project, "feature", [(4, 8)], strand=1)
        project = project.with_dependencies([feature])

        result = project.apply(EditOperation.invert(4, 12))

        assert result.version.sequence == "AAAACCCCGGGGTTTT"  # 选区恰为回文，但映射仍需验证
        mapped = result.dependencies[0]
        assert mapped.state is DependencyState.VALID
        assert mapped.location.strand == -1
        assert [(p.start, p.end) for p in mapped.location.parts] == [(8, 12)]

        reverse = result.project.apply(EditOperation.reverse_complement())
        assert reverse.accepted is True
        assert reverse.dependencies[0].state is DependencyState.VALID
        assert reverse.dependencies[0].location.strand == 1

    def test_rotate_requires_circular_topology_and_preserves_ordered_parts(self):
        circular = SequenceProject.create("rotate", "A" * 100, "circular")
        cross_origin = _dependency(circular, "cross", [(90, 100), (0, 8)])
        circular = circular.with_dependencies([cross_origin])

        result = circular.apply(EditOperation.rotate(90))

        mapped = result.dependencies[0]
        assert mapped.state is DependencyState.VALID
        assert [(p.start, p.end) for p in mapped.location.parts] == [(0, 10), (10, 18)]
        linear = SequenceProject.create("linear", "A" * 20, "linear")
        with pytest.raises(ValueError, match="环状"):
            linear.apply(EditOperation.rotate(3))

    def test_unsupported_dependency_and_validator_rejection_do_not_partially_commit(self):
        project = SequenceProject.create("atomic", "A" * 30, "linear")
        primer = _dependency(
            project, "primer", [(5, 10)], kind="primer",
            supported_operations=("replace",),
        )
        project = project.with_dependencies([primer])

        unsupported = project.apply(EditOperation.copy(0, 3, 20))
        assert unsupported.accepted is True
        assert unsupported.dependencies[0].state is DependencyState.UNSUPPORTED

        rejected = project.apply(
            EditOperation.replace(0, 3, "CCC"),
            validator=lambda _version, _dependencies: ["故意拒绝候选版本"],
        )
        assert rejected.accepted is False
        assert rejected.project is project
        assert rejected.version is project.current
        assert rejected.dependencies == project.dependencies
