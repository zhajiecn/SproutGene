"""``SequenceProject`` 的严格 JSON 持久化协议。

该协议只保存当前分子版本及其与父版本的来源映射。它是 ``.sgene`` 1.2
中的可选 ``project_state`` 字段，不替代 SeqRecord 对特征与元数据的保存。
读取时会严格校验对象结构，避免把损坏或不兼容的状态静默当成有效项目。
"""

from __future__ import annotations

from typing import Any

from sproutgene.core.project_model import (
    DependencyObject,
    DependencyState,
    EditOperation,
    MoleculeVersion,
    OrderedLocation,
    OrderedRange,
    SequenceProject,
    SourceSegment,
)


PROJECT_STATE_VERSION = 1
_OPERATION_KINDS = frozenset({
    "insert", "delete", "replace", "copy", "invert", "rotate", "reverse_complement",
})
_DEPENDENCY_STATES = frozenset(state.value for state in DependencyState)


def _range_to_data(value: OrderedRange) -> dict[str, int]:
    return {"start": value.start, "end": value.end}


def _range_from_data(data: Any, field: str) -> OrderedRange:
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是区间对象")
    start, end = data.get("start"), data.get("end")
    if (not isinstance(start, int) or isinstance(start, bool)
            or not isinstance(end, int) or isinstance(end, bool)):
        raise ValueError(f"{field}.start/end 必须是整数")
    try:
        return OrderedRange(start, end)
    except ValueError as exc:
        raise ValueError(f"{field} 无效: {exc}") from exc


def _location_to_data(value: OrderedLocation | None) -> dict[str, Any] | None:
    if value is None:
        return None
    return {
        "parts": [_range_to_data(part) for part in value.parts],
        "strand": value.strand,
    }


def _location_from_data(data: Any, field: str) -> OrderedLocation | None:
    if data is None:
        return None
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是位置对象或 null")
    parts = data.get("parts")
    strand = data.get("strand")
    if not isinstance(parts, list) or not parts:
        raise ValueError(f"{field}.parts 必须为非空列表")
    if strand not in (None, -1, 1):
        raise ValueError(f"{field}.strand 必须为 -1、1 或 null")
    return OrderedLocation(
        tuple(_range_from_data(part, f"{field}.parts[{index}]")
              for index, part in enumerate(parts)),
        strand,
    )


def _operation_to_data(value: EditOperation | None) -> dict[str, Any] | None:
    if value is None:
        return None
    return {
        "kind": value.kind,
        "start": value.start,
        "end": value.end,
        "sequence": value.sequence,
        "destination": value.destination,
        "description": value.description,
    }


def _operation_from_data(data: Any, field: str) -> EditOperation | None:
    if data is None:
        return None
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是编辑操作对象或 null")
    kind = data.get("kind")
    if kind not in _OPERATION_KINDS:
        raise ValueError(f"{field}.kind 不受支持: {kind!r}")
    start, end = data.get("start"), data.get("end")
    sequence, description = data.get("sequence"), data.get("description")
    destination = data.get("destination")
    if (not isinstance(start, int) or isinstance(start, bool)
            or not isinstance(end, int) or isinstance(end, bool)):
        raise ValueError(f"{field}.start/end 必须是整数")
    if not isinstance(sequence, str) or not isinstance(description, str):
        raise ValueError(f"{field}.sequence/description 必须是字符串")
    if destination is not None and (not isinstance(destination, int) or isinstance(destination, bool)):
        raise ValueError(f"{field}.destination 必须是整数或 null")
    return EditOperation(kind, start, end, sequence, destination, description)


def _segment_to_data(value: SourceSegment) -> dict[str, Any]:
    return {
        "target": _range_to_data(value.target),
        "source_version": value.source_version,
        "source": _range_to_data(value.source) if value.source else None,
        "direction": value.direction,
        "order": value.order,
        "relation": value.relation,
    }


def _segment_from_data(data: Any, field: str) -> SourceSegment:
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是来源片段对象")
    source_version, source = data.get("source_version"), data.get("source")
    direction, order, relation = data.get("direction"), data.get("order"), data.get("relation")
    if source_version is not None and not isinstance(source_version, str):
        raise ValueError(f"{field}.source_version 必须是字符串或 null")
    if direction not in (-1, 1):
        raise ValueError(f"{field}.direction 必须为 -1 或 1")
    if not isinstance(order, int) or isinstance(order, bool):
        raise ValueError(f"{field}.order 必须是整数")
    if not isinstance(relation, str) or not relation:
        raise ValueError(f"{field}.relation 必须是非空字符串")
    return SourceSegment(
        _range_from_data(data.get("target"), f"{field}.target"),
        source_version,
        _range_from_data(source, f"{field}.source") if source is not None else None,
        direction,
        order,
        relation,
    )


def serialize_project(project: SequenceProject) -> dict[str, Any]:
    """将项目的当前版本状态转换为 JSON 基本类型组成的字典。"""
    current = project.current
    return {
        "schema_version": PROJECT_STATE_VERSION,
        "project_id": project.project_id,
        "revision": project.revision,
        "current": {
            "version_id": current.version_id,
            "sequence": current.sequence,
            "topology": current.topology,
            "parent_version_id": current.parent_version_id,
            "operation": _operation_to_data(current.operation),
            "source_segments": [_segment_to_data(segment)
                                for segment in current.source_segments],
        },
        "dependencies": [
            {
                "dependency_id": dependency.dependency_id,
                "kind": dependency.kind,
                "location": _location_to_data(dependency.location),
                "source_version_id": dependency.source_version_id,
                "rule_version": dependency.rule_version,
                "state": dependency.state.value,
                "supported_operations": list(dependency.supported_operations),
                "reason": dependency.reason,
            }
            for dependency in project.dependencies
        ],
    }


def deserialize_project(data: Any, expected_sequence: str | None = None) -> SequenceProject:
    """从已解析 JSON 恢复项目，并校验其与宿主序列一致。"""
    if not isinstance(data, dict):
        raise ValueError("project_state 必须是对象")
    if data.get("schema_version") != PROJECT_STATE_VERSION:
        raise ValueError(
            f"不支持的 project_state.schema_version: {data.get('schema_version')!r}"
        )
    project_id = data.get("project_id")
    revision = data.get("revision")
    current_data = data.get("current")
    dependencies_data = data.get("dependencies", [])
    if not isinstance(project_id, str) or not project_id:
        raise ValueError("project_state.project_id 必须是非空字符串")
    if not isinstance(revision, int) or isinstance(revision, bool) or revision < 0:
        raise ValueError("project_state.revision 必须是非负整数")
    if not isinstance(current_data, dict):
        raise ValueError("project_state.current 必须是对象")
    version_id, sequence, topology = (
        current_data.get("version_id"), current_data.get("sequence"), current_data.get("topology"),
    )
    parent_version_id = current_data.get("parent_version_id")
    if not isinstance(version_id, str) or not version_id:
        raise ValueError("project_state.current.version_id 必须是非空字符串")
    if not isinstance(sequence, str) or not sequence:
        raise ValueError("project_state.current.sequence 必须是非空字符串")
    if topology not in ("linear", "circular"):
        raise ValueError("project_state.current.topology 必须为 linear 或 circular")
    if parent_version_id is not None and not isinstance(parent_version_id, str):
        raise ValueError("project_state.current.parent_version_id 必须是字符串或 null")
    if version_id != f"{project_id}:{revision}":
        raise ValueError("project_state.current.version_id 必须与 project_id 和 revision 一致")
    if expected_sequence is not None and sequence != expected_sequence:
        raise ValueError("project_state 当前序列与 sequence.bases 不一致")
    segments_data = current_data.get("source_segments", [])
    if not isinstance(segments_data, list):
        raise ValueError("project_state.current.source_segments 必须是列表")
    current = MoleculeVersion(
        version_id, sequence, topology, parent_version_id,
        _operation_from_data(current_data.get("operation"), "project_state.current.operation"),
        tuple(_segment_from_data(segment, f"project_state.current.source_segments[{index}]")
              for index, segment in enumerate(segments_data)),
    )
    if not isinstance(dependencies_data, list):
        raise ValueError("project_state.dependencies 必须是列表")
    dependencies = []
    for index, item in enumerate(dependencies_data):
        field = f"project_state.dependencies[{index}]"
        if not isinstance(item, dict):
            raise ValueError(f"{field} 必须是对象")
        dependency_id, kind = item.get("dependency_id"), item.get("kind")
        source_version_id, rule_version = item.get("source_version_id"), item.get("rule_version")
        state, supported_operations, reason = (
            item.get("state"), item.get("supported_operations"), item.get("reason"),
        )
        if not all(isinstance(value, str) and value for value in
                   (dependency_id, kind, source_version_id, rule_version)):
            raise ValueError(f"{field} 的标识字段必须为非空字符串")
        if state not in _DEPENDENCY_STATES:
            raise ValueError(f"{field}.state 不受支持: {state!r}")
        if (not isinstance(supported_operations, list)
                or any(operation not in _OPERATION_KINDS for operation in supported_operations)):
            raise ValueError(f"{field}.supported_operations 含不支持的编辑操作")
        if not isinstance(reason, str):
            raise ValueError(f"{field}.reason 必须是字符串")
        dependencies.append(DependencyObject(
            dependency_id, kind, _location_from_data(item.get("location"), f"{field}.location"),
            source_version_id, rule_version, DependencyState(state),
            tuple(supported_operations), reason,
        ))
    ids = [dependency.dependency_id for dependency in dependencies]
    if len(ids) != len(set(ids)):
        raise ValueError("project_state.dependencies 的 dependency_id 不能重复")
    if any(dependency.source_version_id != current.version_id for dependency in dependencies):
        raise ValueError("project_state.dependencies 必须绑定当前分子版本")
    return SequenceProject(project_id, current, tuple(dependencies), revision)
