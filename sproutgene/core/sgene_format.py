"""SproutGene .sgene 格式 — JSON 项目文件。

格式 1.4 在 1.3 的设计对象基础上支持无载体 RNA-FISH 工作区。
读取端兼容早期 1.0/1.1/1.2 文件，但未知
版本不会被静默按旧格式解释。
"""
from __future__ import annotations

import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Any

from Bio.Seq import Seq
from Bio.SeqFeature import (
    AfterPosition,
    BeforePosition,
    CompoundLocation,
    ExactPosition,
    FeatureLocation,
    OneOfPosition,
    SeqFeature,
    UnknownPosition,
    WithinPosition,
)
from Bio.SeqRecord import SeqRecord


FORMAT_NAME = "sgene"
CURRENT_VERSION = "1.4"
SUPPORTED_VERSIONS = frozenset({"1.0", "1.1", "1.2", "1.3", CURRENT_VERSION})


def _json_value(value: Any, field: str) -> Any:
    """返回可安全写入 JSON 的值，拒绝会被静默字符串化的数据。"""
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"{field} 包含非有限浮点数")
        return value
    if isinstance(value, (list, tuple)):
        return [_json_value(item, f"{field}[{index}]") for index, item in enumerate(value)]
    if isinstance(value, dict):
        converted = {}
        for key, item in value.items():
            if not isinstance(key, str):
                raise ValueError(f"{field} 包含非字符串键: {key!r}")
            converted[key] = _json_value(item, f"{field}.{key}")
        return converted
    raise ValueError(
        f"{field} 包含不支持的 {type(value).__name__}；"
        "请先转换为 JSON 基本类型，避免静默丢失数据"
    )


def _serialize_position(position: Any) -> dict[str, Any]:
    if isinstance(position, ExactPosition):
        return {"type": "ExactPosition", "position": int(position)}
    if isinstance(position, BeforePosition):
        return {"type": "BeforePosition", "position": int(position)}
    if isinstance(position, AfterPosition):
        return {"type": "AfterPosition", "position": int(position)}
    if isinstance(position, WithinPosition):
        return {
            "type": "WithinPosition",
            "position": int(position),
            "left": position._left,
            "right": position._right,
        }
    if isinstance(position, OneOfPosition):
        return {
            "type": "OneOfPosition",
            "position": int(position),
            "choices": [_serialize_position(choice) for choice in position.position_choices],
        }
    if isinstance(position, UnknownPosition):
        return {"type": "UnknownPosition"}
    raise ValueError(f"不支持的位置类型: {type(position).__name__}")


def _deserialize_position(data: Any, field: str):
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是位置对象")
    kind = data.get("type")
    position = data.get("position")
    if kind == "UnknownPosition":
        return UnknownPosition()
    if not isinstance(position, int) or isinstance(position, bool):
        raise ValueError(f"{field}.position 必须是整数")
    if kind == "ExactPosition":
        return ExactPosition(position)
    if kind == "BeforePosition":
        return BeforePosition(position)
    if kind == "AfterPosition":
        return AfterPosition(position)
    if kind == "WithinPosition":
        left, right = data.get("left"), data.get("right")
        if not isinstance(left, int) or not isinstance(right, int):
            raise ValueError(f"{field} 的 WithinPosition 必须包含整数 left/right")
        return WithinPosition(position, left, right)
    if kind == "OneOfPosition":
        choices = data.get("choices")
        if not isinstance(choices, list) or not choices:
            raise ValueError(f"{field} 的 OneOfPosition 必须包含非空 choices")
        return OneOfPosition(
            position,
            [_deserialize_position(choice, f"{field}.choices[{index}]")
             for index, choice in enumerate(choices)],
        )
    raise ValueError(f"{field} 使用了不支持的位置类型: {kind!r}")


def _serialize_simple_location(location: FeatureLocation) -> dict[str, Any]:
    return {
        "kind": "simple",
        "start": _serialize_position(location.start),
        "end": _serialize_position(location.end),
        "strand": location.strand,
        "ref": location.ref,
        "ref_db": location.ref_db,
    }


def _serialize_location(location) -> dict[str, Any] | None:
    if location is None:
        return None
    if isinstance(location, CompoundLocation):
        return {
            "kind": "compound",
            "operator": location.operator,
            "parts": [_serialize_simple_location(part) for part in location.parts],
        }
    if isinstance(location, FeatureLocation):
        return _serialize_simple_location(location)
    raise ValueError(f"不支持的特征位置类型: {type(location).__name__}")


def _deserialize_simple_location(data: Any, field: str) -> FeatureLocation:
    if not isinstance(data, dict) or data.get("kind") != "simple":
        raise ValueError(f"{field} 必须是 simple 位置对象")
    strand = data.get("strand")
    if strand not in (None, -1, 0, 1):
        raise ValueError(f"{field}.strand 必须为 -1、0、1 或 null")
    ref, ref_db = data.get("ref"), data.get("ref_db")
    if ref is not None and not isinstance(ref, str):
        raise ValueError(f"{field}.ref 必须为字符串或 null")
    if ref_db is not None and not isinstance(ref_db, str):
        raise ValueError(f"{field}.ref_db 必须为字符串或 null")
    return FeatureLocation(
        _deserialize_position(data.get("start"), f"{field}.start"),
        _deserialize_position(data.get("end"), f"{field}.end"),
        strand=strand,
        ref=ref,
        ref_db=ref_db,
    )


def _deserialize_location(data: Any, field: str):
    if data is None:
        return None
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是位置对象或 null")
    kind = data.get("kind")
    if kind == "simple":
        return _deserialize_simple_location(data, field)
    if kind == "compound":
        operator = data.get("operator")
        parts = data.get("parts")
        if not isinstance(operator, str) or not operator:
            raise ValueError(f"{field}.operator 必须是非空字符串")
        if not isinstance(parts, list) or not parts:
            raise ValueError(f"{field}.parts 必须是非空列表")
        return CompoundLocation(
            [_deserialize_simple_location(part, f"{field}.parts[{index}]")
             for index, part in enumerate(parts)],
            operator=operator,
        )
    raise ValueError(f"{field} 使用了不支持的位置类型: {kind!r}")


def _serialize_feature(feature: SeqFeature, index: int) -> dict[str, Any]:
    return {
        "type": feature.type,
        "id": feature.id,
        "location": _serialize_location(feature.location),
        "qualifiers": _json_value(feature.qualifiers, f"features[{index}].qualifiers"),
    }


def _deserialize_feature(data: Any, index: int) -> SeqFeature:
    field = f"features[{index}]"
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是对象")
    feature_type = data.get("type")
    if not isinstance(feature_type, str) or not feature_type:
        raise ValueError(f"{field}.type 必须是非空字符串")
    feature_id = data.get("id", "<unknown id>")
    if not isinstance(feature_id, str):
        raise ValueError(f"{field}.id 必须是字符串")
    qualifiers = data.get("qualifiers", {})
    if not isinstance(qualifiers, dict):
        raise ValueError(f"{field}.qualifiers 必须是对象")
    return SeqFeature(
        _deserialize_location(data.get("location"), f"{field}.location"),
        type=feature_type,
        id=feature_id,
        qualifiers=qualifiers,
    )


def _atomic_write_json(data: dict[str, Any], filepath: str) -> None:
    from .save_control import save_stage, save_complete, save_cleanup
    save_stage("prepare")
    path = Path(filepath)
    parent = path.parent
    if not parent.is_dir():
        raise FileNotFoundError(f"保存目录不存在: {parent}")
    temp_path: Path | None = None
    try:
        with NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=parent, prefix=f".{path.name}.",
            suffix=".tmp", delete=False,
        ) as handle:
            temp_path = Path(handle.name)
            save_stage("write")
            json.dump(data, handle, ensure_ascii=False, indent=2)
            handle.write("\n")
            handle.flush()
            save_stage("sync")
            os.fsync(handle.fileno())
        save_stage("commit")
        os.replace(temp_path, path)
        temp_path = None
        save_complete()
    finally:
        if temp_path is not None:
            save_cleanup()
            try:
                temp_path.unlink()
            except FileNotFoundError:
                pass


def export_sgene(rec: SeqRecord | None, filepath: str, project=None, design_workspace=None) -> None:
    """将序列项目或无载体 FISH 工作区原子导出为格式 1.4。

    支持 JSON 基本类型组成的 annotations、qualifiers 和逐碱基注释。遇到
    不能无损写入的对象会失败，而不是将其隐式转成字符串或丢弃。
    传入 ``SequenceProject`` 时，其当前序列必须与 ``rec`` 一致，并会保存
    为可校验的 ``project_state``，使重开后仍能恢复同一分子版本。
    """
    from .save_control import save_stage
    save_stage("serialize")
    if rec is None:
        from sproutgene.core.design_workspace import DesignWorkspace, serialize_workspace
        if project is not None or not isinstance(design_workspace, DesignWorkspace):
            raise ValueError("无载体工作区必须提供设计对象且不能带 DNA 项目版本")
        if design_workspace.primers:
            raise ValueError("无载体工作区不能包含载体引物")
        data = {
            "format": FORMAT_NAME, "version": CURRENT_VERSION,
            "document_kind": "fish_workspace",
            "created": datetime.now(timezone.utc).isoformat(),
            "sequence": None, "features": [],
            "design_workspace": serialize_workspace(design_workspace),
        }
        _atomic_write_json(data, filepath)
        return
    if project is not None:
        from sproutgene.core.project_persistence import serialize_project
        if project.current.sequence != str(rec.seq):
            raise ValueError("SequenceProject 当前序列与 SeqRecord 不一致，拒绝保存混合版本")
        record_topology = rec.annotations.get("topology", "circular")
        if record_topology not in ("linear", "circular"):
            raise ValueError("SeqRecord topology 必须为 linear 或 circular")
        if project.current.topology != record_topology:
            raise ValueError("SequenceProject 拓扑与 SeqRecord 不一致，拒绝保存混合版本")
        project_state = serialize_project(project)
    else:
        project_state = None
    annotations = _json_value(rec.annotations, "annotations")
    letter_annotations = _json_value(rec.letter_annotations, "letter_annotations")
    data = {
        "format": FORMAT_NAME,
        "version": CURRENT_VERSION,
        "document_kind": "sequence",
        "created": datetime.now(timezone.utc).isoformat(),
        "sequence": {
            "name": rec.name,
            "id": rec.id,
            "description": rec.description,
            "length": len(rec.seq),
            "bases": str(rec.seq),
            # 保留旧版读取器需要的字段，同时以 annotations 为完整来源。
            "circular": rec.annotations.get("topology") == "circular",
            "molecule_type": rec.annotations.get("molecule_type", "DNA"),
            "annotations": annotations,
            "letter_annotations": letter_annotations,
        },
        "features": [_serialize_feature(feature, index)
                     for index, feature in enumerate(rec.features)],
    }
    if project_state is not None:
        data["project_state"] = project_state
    if design_workspace is not None:
        from sproutgene.core.design_workspace import DesignWorkspace, serialize_workspace
        if not isinstance(design_workspace, DesignWorkspace):
            raise ValueError("design_workspace 必须是 DesignWorkspace")
        _validate_primer_bounds(rec, design_workspace, project)
        if project is not None and any(
            p.status == "current" and p.source_version != project.current.version_id
            for p in design_workspace.primers
        ):
            raise ValueError("当前引物结合位点的来源版本与分子版本不一致")
        data["design_workspace"] = serialize_workspace(design_workspace)
    _atomic_write_json(data, filepath)


def _validate_document(data: Any) -> tuple[str, dict[str, Any] | None, list[Any]]:
    if not isinstance(data, dict):
        raise ValueError(".sgene 根节点必须是 JSON 对象")
    if data.get("format") != FORMAT_NAME:
        raise ValueError(f"不是 {FORMAT_NAME!r} 项目文件")
    version = data.get("version")
    if version not in SUPPORTED_VERSIONS:
        raise ValueError(
            f"不支持的 .sgene 版本 {version!r}；支持版本: "
            f"{', '.join(sorted(SUPPORTED_VERSIONS))}"
        )
    sequence = data.get("sequence")
    if version == "1.4" and data.get("document_kind") == "fish_workspace":
        if sequence is not None or data.get("features") != [] or data.get("project_state") is not None:
            raise ValueError("无载体工作区不得包含 DNA 序列、特征或项目版本")
        return version, None, []
    if version == "1.4" and data.get("document_kind") != "sequence":
        raise ValueError(".sgene 1.4 缺少有效 document_kind")
    if not isinstance(sequence, dict):
        raise ValueError(".sgene 缺少 sequence 对象")
    bases = sequence.get("bases")
    if not isinstance(bases, str):
        raise ValueError("sequence.bases 必须是字符串")
    declared_length = sequence.get("length")
    if not isinstance(declared_length, int) or isinstance(declared_length, bool):
        raise ValueError("sequence.length 必须是整数")
    if declared_length != len(bases):
        raise ValueError(
            f"sequence.length 为 {declared_length}，但 bases 实际长度为 {len(bases)}"
        )
    features = data.get("features", [])
    if not isinstance(features, list):
        raise ValueError("features 必须是列表")
    return version, sequence, features


def _import_legacy_feature(data: Any, index: int) -> SeqFeature:
    field = f"features[{index}]"
    if not isinstance(data, dict):
        raise ValueError(f"{field} 必须是对象")
    start, end = data.get("start"), data.get("end")
    if not isinstance(start, int) or not isinstance(end, int):
        raise ValueError(f"{field} 的旧版 start/end 必须是整数")
    strand = data.get("strand", None)
    if strand not in (None, -1, 0, 1):
        raise ValueError(f"{field}.strand 必须为 -1、0、1 或 null")
    feature_type = data.get("type")
    if not isinstance(feature_type, str) or not feature_type:
        raise ValueError(f"{field}.type 必须是非空字符串")
    qualifiers = data.get("qualifiers", {})
    if not isinstance(qualifiers, dict):
        raise ValueError(f"{field}.qualifiers 必须是对象")
    return SeqFeature(
        FeatureLocation(start, end, strand=strand),
        type=feature_type,
        qualifiers=qualifiers,
    )


def _read_sgene_document(filepath: str) -> tuple[dict[str, Any], str, dict[str, Any] | None, list[Any]]:
    """读取 JSON 并返回通过基础文件契约校验的结构。"""
    path = Path(filepath)
    try:
        with path.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    except json.JSONDecodeError as exc:
        raise ValueError(f".sgene JSON 解析失败: {exc}") from exc

    version, sequence, features = _validate_document(data)
    return data, version, sequence, features


def _record_from_document(version: str, sequence: dict[str, Any], features: list[Any]) -> SeqRecord:
    """从已校验的 .sgene 文档主体构建 ``SeqRecord``。"""
    annotations = sequence.get("annotations", {})
    if not isinstance(annotations, dict):
        raise ValueError("sequence.annotations 必须是对象")
    annotations = dict(annotations)
    annotations.setdefault("molecule_type", sequence.get("molecule_type", "DNA"))
    annotations.setdefault(
        "topology", "circular" if sequence.get("circular") else "linear"
    )

    record = SeqRecord(
        Seq(sequence["bases"]),
        id=sequence.get("id", ""),
        name=sequence.get("name", ""),
        description=sequence.get("description", ""),
        annotations=annotations,
    )
    if version == "1.0":
        record.features = [_import_legacy_feature(feature, index)
                           for index, feature in enumerate(features)]
    else:
        record.features = [_deserialize_feature(feature, index)
                           for index, feature in enumerate(features)]

    letter_annotations = sequence.get("letter_annotations", {})
    if not isinstance(letter_annotations, dict):
        raise ValueError("sequence.letter_annotations 必须是对象")
    for key, values in letter_annotations.items():
        if not isinstance(key, str) or not isinstance(values, list):
            raise ValueError("sequence.letter_annotations 必须是字符串键和列表值")
        if len(values) != len(record):
            raise ValueError(
                f"sequence.letter_annotations.{key} 长度为 {len(values)}，"
                f"但序列长度为 {len(record)}"
            )
        record.letter_annotations[key] = values
    return record


def import_sgene_document(filepath: str):
    """导入记录、分子版本和设计对象；旧版缺失字段迁移为空工作区。"""
    from sproutgene.core.design_workspace import DesignWorkspace, deserialize_workspace
    data, version, sequence, features = _read_sgene_document(filepath)
    record = _record_from_document(version, sequence, features) if sequence is not None else None
    if record is not None:
        from sproutgene.core.molecule_type import declared, declared_kind
        outer = declared_kind(sequence.get("molecule_type"))
        inner = declared(record)
        if outer and inner and outer != inner:
            raise ValueError("项目中两处分子类型声明冲突，无法安全恢复。原文件未修改。")
    project_state = data.get("project_state")
    project = None
    if project_state is not None:
        if version not in {"1.2", "1.3", "1.4"}:
            raise ValueError(f".sgene {version} 不支持 project_state")
        from sproutgene.core.project_persistence import deserialize_project
        project = deserialize_project(project_state, expected_sequence=str(record.seq))
        record_topology = record.annotations.get("topology", "circular")
        if project.current.topology != record_topology:
            raise ValueError("project_state 拓扑与 sequence.annotations.topology 不一致")
    design_data = data.get("design_workspace")
    if design_data is not None and version not in {"1.3", "1.4"}:
        raise ValueError(f".sgene {version} 不支持 design_workspace")
    workspace = deserialize_workspace(design_data) if design_data is not None else DesignWorkspace()
    if record is None:
        if workspace.primers:
            raise ValueError("无载体工作区不能包含载体引物")
        return None, None, workspace
    _validate_primer_bounds(record, workspace, project)
    if project is not None and any(
        p.status == "current" and p.source_version != project.current.version_id
        for p in workspace.primers
    ):
        raise ValueError("当前引物结合位点的来源版本与分子版本不一致")
    return record, project, workspace


def _validate_primer_bounds(record, workspace, project=None):
    length = len(record)
    circular = record.annotations.get("topology", "circular") == "circular"
    if any(not 0 <= p.start0 < length or p.end0 - p.start0 > length
           or (not circular and p.end0 > length) for p in workspace.primers
           if not (p.status == "stale" and project is not None and p.source_version != project.current.version_id)):
        raise ValueError("引物结合位点超出分子序列")


def import_sgene_project(filepath: str) -> tuple[SeqRecord, Any | None]:
    """兼容旧调用：仅返回记录与分子版本。设计数据仍经过校验。"""
    record, project, _workspace = import_sgene_document(filepath)
    return record, project


def import_sgene(filepath: str) -> SeqRecord:
    """从受校验的 ``.sgene`` JSON 文件导入为 ``SeqRecord``。"""
    record, _project = import_sgene_project(filepath)
    if record is None:
        raise ValueError("这是无载体 RNA-FISH 工作区，请使用 import_sgene_document 读取")
    return record
