"""路线 A / A1 的拓扑感知分子版本和依赖一致性核心模型。

该模块刻意不依赖 Qt、Biopython 或文件格式。它把一次编辑表示为不可变的
分子版本转换，并保留从父版本到子版本的有序来源映射。UI 与 ``.sgene``
持久化将在 A4 接入该模型；A1 仅提供可独立复核的事实层。
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from enum import Enum
from typing import Callable, Literal

from Bio.Seq import Seq


Topology = Literal["linear", "circular"]
OperationKind = Literal["insert", "delete", "replace", "copy", "invert", "rotate", "reverse_complement"]


class DependencyState(str, Enum):
    """依赖对象在当前分子版本中的可信状态。"""

    VALID = "valid"
    STALE = "stale"
    UNSUPPORTED = "unsupported"
    FAILED = "failed"


@dataclass(frozen=True)
class OrderedRange:
    """一个实际存在的 0-based 半开区间；跨原点需拆成有序的多个 part。"""

    start: int
    end: int

    def __post_init__(self):
        if self.start < 0 or self.end <= self.start:
            raise ValueError(f"无效区间: [{self.start}, {self.end})")


@dataclass(frozen=True)
class OrderedLocation:
    """有序位置。``parts`` 的顺序具有语义，不能用最小/最大坐标替代。"""

    parts: tuple[OrderedRange, ...]
    strand: int | None = None

    def __post_init__(self):
        if not self.parts:
            raise ValueError("位置必须至少包含一个 part")
        if self.strand not in (None, -1, 1):
            raise ValueError("strand 必须为 -1、1 或 None")


@dataclass(frozen=True)
class SourceSegment:
    """目标版本的一个区段及其父版本来源。

    ``source_*`` 为 ``None`` 表示新插入序列；复制会让同一来源范围出现在
    多个 segment 中，因此下游对象不能被静默地视为唯一映射。
    """

    target: OrderedRange
    source_version: str | None
    source: OrderedRange | None
    direction: int = 1
    order: int = 0
    relation: str = "copied"

    def __post_init__(self):
        if self.direction not in (-1, 1):
            raise ValueError("来源方向必须为 -1 或 1")
        if (self.source is None) != (self.source_version is None):
            raise ValueError("source 与 source_version 必须同时存在或同时为空")
        if self.source is None and self.relation != "inserted":
            raise ValueError("没有来源的 segment 必须标记为 inserted")


@dataclass(frozen=True)
class EditOperation:
    """一次原子编辑。所有坐标针对操作前的父版本。"""

    kind: OperationKind
    start: int = 0
    end: int = 0
    sequence: str = ""
    destination: int | None = None
    description: str = ""

    @classmethod
    def replace(cls, start: int, end: int, sequence: str, description: str = "") -> "EditOperation":
        return cls("replace", start, end, sequence, description=description)

    @classmethod
    def insert(cls, position: int, sequence: str, description: str = "") -> "EditOperation":
        return cls("insert", position, position, sequence, description=description)

    @classmethod
    def delete(cls, start: int, end: int, description: str = "") -> "EditOperation":
        return cls("delete", start, end, description=description)

    @classmethod
    def copy(cls, start: int, end: int, destination: int, description: str = "") -> "EditOperation":
        return cls("copy", start, end, destination=destination, description=description)

    @classmethod
    def invert(cls, start: int, end: int, description: str = "") -> "EditOperation":
        return cls("invert", start, end, description=description)

    @classmethod
    def rotate(cls, offset: int, description: str = "") -> "EditOperation":
        return cls("rotate", start=offset, description=description)

    @classmethod
    def reverse_complement(cls, description: str = "") -> "EditOperation":
        return cls("reverse_complement", description=description)


@dataclass(frozen=True)
class MoleculeVersion:
    """不可变的 DNA 分子版本及其从父版本派生的来源映射。"""

    version_id: str
    sequence: str
    topology: Topology
    parent_version_id: str | None = None
    operation: EditOperation | None = None
    source_segments: tuple[SourceSegment, ...] = ()


@dataclass(frozen=True)
class DependencyObject:
    """依赖当前分子坐标的对象，如 feature、CDS、primer 或 restriction-site。"""

    dependency_id: str
    kind: str
    location: OrderedLocation | None
    source_version_id: str
    rule_version: str
    state: DependencyState = DependencyState.VALID
    supported_operations: tuple[OperationKind, ...] = (
        "replace", "copy", "invert", "rotate", "reverse_complement",
    )
    reason: str = ""


@dataclass(frozen=True)
class UpdateResult:
    """编辑尝试的结果；拒绝时 ``project`` 保持原对象，确保原子性。"""

    accepted: bool
    project: "SequenceProject"
    version: MoleculeVersion
    dependencies: tuple[DependencyObject, ...]
    errors: tuple[str, ...] = ()


@dataclass(frozen=True)
class SequenceProject:
    """统一事实来源：当前版本、依赖对象及其版本绑定关系。"""

    project_id: str
    current: MoleculeVersion
    dependencies: tuple[DependencyObject, ...] = ()
    revision: int = 0

    @classmethod
    def create(cls, project_id: str, sequence: str, topology: Topology = "circular", *,
               preserve_case: bool = False) -> "SequenceProject":
        """Validate DNA; imported records may explicitly retain display letter case.

        Manual inputs keep the existing uppercase normalization. For imported or
        copied records, preserve_case retains their exact DNA letter case so the
        project and SeqRecord share one literal sequence throughout persistence.
        """
        original = sequence
        sequence = _normalize_sequence(sequence, allow_empty=False, allow_ambiguous=True)
        if preserve_case:
            sequence = "".join(original.split())
        _validate_topology(topology)
        return cls(
            project_id=project_id,
            current=MoleculeVersion(f"{project_id}:0", sequence, topology),
        )

    def with_dependencies(self, dependencies: list[DependencyObject] | tuple[DependencyObject, ...]) -> "SequenceProject":
        deps = tuple(dependencies)
        ids = [dependency.dependency_id for dependency in deps]
        if len(ids) != len(set(ids)):
            raise ValueError("依赖对象 ID 不能重复")
        for dependency in deps:
            if dependency.source_version_id != self.current.version_id:
                raise ValueError("依赖对象必须绑定当前分子版本")
        return replace(self, dependencies=deps)

    def apply(
        self,
        operation: EditOperation,
        validator: Callable[[MoleculeVersion, tuple[DependencyObject, ...]], list[str] | tuple[str, ...]] | None = None,
    ) -> UpdateResult:
        """构造候选版本并原子提交。

        ``validator`` 可执行 A2/A3 的全量校验。它返回任意错误文本时，候选
        版本和依赖更新一律不提交，调用者继续持有原 ``SequenceProject``。
        """
        sequence, segments = _apply_operation(self.current, operation)
        next_revision = self.revision + 1
        version = MoleculeVersion(
            version_id=f"{self.project_id}:{next_revision}",
            sequence=sequence,
            topology=self.current.topology,
            parent_version_id=self.current.version_id,
            operation=operation,
            source_segments=tuple(segments),
        )
        dependencies = tuple(
            _update_dependency(dependency, self.current, version, operation)
            for dependency in self.dependencies
        )
        errors = tuple(validator(version, dependencies)) if validator else ()
        if errors:
            return UpdateResult(False, self, self.current, self.dependencies, errors)
        project = SequenceProject(self.project_id, version, dependencies, next_revision)
        return UpdateResult(True, project, version, dependencies)


def _validate_topology(topology: str) -> None:
    if topology not in ("linear", "circular"):
        raise ValueError("topology 必须为 linear 或 circular")


def _normalize_sequence(sequence: str, allow_empty: bool, allow_ambiguous: bool = False) -> str:
    normalized = "".join(sequence.split()).upper()
    if not normalized and not allow_empty:
        raise ValueError("序列不能为空")
    # Imported/derived projects preserve unknown N and IUPAC conflicts. Existing
    # manual insertion/replacement retains its explicit canonical-input contract.
    alphabet = "ACGTRYSWKMBDHVN" if allow_ambiguous else "ATCG"
    invalid = sorted(set(normalized) - set(alphabet))
    if invalid:
        raise ValueError(f"序列含非 DNA 碱基: {''.join(invalid)}")
    return normalized


def _validate_interval(start: int, end: int, length: int) -> None:
    if not 0 <= start < end <= length:
        raise ValueError(f"编辑区间无效: [{start}, {end})，序列长度为 {length}")


def _source_segment(target_start: int, target_end: int, source_version: str,
                    source_start: int, source_end: int, order: int,
                    direction: int = 1, relation: str = "copied") -> SourceSegment:
    return SourceSegment(
        OrderedRange(target_start, target_end), source_version,
        OrderedRange(source_start, source_end), direction, order, relation,
    )


def _inserted_segment(start: int, end: int, order: int) -> SourceSegment | None:
    if end <= start:
        return None
    return SourceSegment(OrderedRange(start, end), None, None, 1, order, "inserted")


def _apply_operation(version: MoleculeVersion, operation: EditOperation) -> tuple[str, list[SourceSegment]]:
    seq = version.sequence
    length = len(seq)
    source_id = version.version_id
    kind = operation.kind

    if kind == "insert":
        if type(operation.start) is not int or not 0 <= operation.start <= length:
            raise ValueError("插入位置必须在序列边界内")
        if version.topology == "circular" and operation.start == length:
            raise ValueError("环状分子末尾与原点为同一边界，请使用位置 0")
        added = _normalize_sequence(operation.sequence, allow_empty=False)
        position = operation.start
        segments = []
        if position:
            segments.append(_source_segment(0, position, source_id, 0, position, 0))
        segments.append(_inserted_segment(position, position + len(added), len(segments)))
        if position < length:
            segments.append(_source_segment(position + len(added), length + len(added), source_id,
                                            position, length, len(segments)))
        return seq[:position] + added + seq[position:], segments

    if kind == "delete":
        start, end = operation.start, operation.end
        if (type(start) is not int or type(end) is not int or not 0 <= start < length
                or not 0 < end - start < length
                or (version.topology == "linear" and end > length)):
            raise ValueError("删除区间无效或将删除整个分子；跨原点仅适用于环状 DNA")
        if end > length:
            # Removing the old origin: first surviving base becomes new origin.
            first = end % length
            return seq[first:start], [_source_segment(0, start-first, source_id, first, start, 0)]
        segments = []
        if start:
            segments.append(_source_segment(0, start, source_id, 0, start, 0))
        if end < length:
            segments.append(_source_segment(start, length-(end-start), source_id, end, length, len(segments)))
        return seq[:start] + seq[end:], segments

    if kind == "replace":
        start, end = operation.start, operation.end
        if (type(start) is not int or type(end) is not int or not 0 <= start < length
                or not 0 < end-start <= length
                or (version.topology == "linear" and end > length)):
            raise ValueError("替换区间无效；跨原点仅适用于环状 DNA")
        replacement = _normalize_sequence(operation.sequence, allow_empty=True)
        if length-(end-start)+len(replacement) == 0:
            raise ValueError("替换不能产生空 DNA 分子")
        if end > length:
            first = end % length
            segments = []
            inserted = _inserted_segment(0, len(replacement), 0)
            if inserted:
                segments.append(inserted)
            if first < start:
                segments.append(_source_segment(len(replacement), len(replacement)+start-first,
                                                source_id, first, start, len(segments)))
            return replacement + seq[first:start], segments
        delta = len(replacement) - (operation.end - operation.start)
        segments: list[SourceSegment] = []
        if operation.start:
            segments.append(_source_segment(0, operation.start, source_id, 0, operation.start, 0))
        inserted = _inserted_segment(operation.start, operation.start + len(replacement), len(segments))
        if inserted:
            segments.append(inserted)
        if operation.end < length:
            segments.append(_source_segment(
                operation.start + len(replacement), length + delta,
                source_id, operation.end, length, len(segments),
            ))
        return seq[:operation.start] + replacement + seq[operation.end:], segments

    if kind == "copy":
        _validate_interval(operation.start, operation.end, length)
        if operation.destination is None or not 0 <= operation.destination <= length:
            raise ValueError("复制目标位置必须在序列边界内")
        copied = seq[operation.start:operation.end]
        destination = operation.destination
        size = len(copied)
        segments = []
        if destination:
            segments.append(_source_segment(0, destination, source_id, 0, destination, 0))
        segments.append(_source_segment(
            destination, destination + size, source_id,
            operation.start, operation.end, len(segments), relation="duplicated",
        ))
        if destination < length:
            segments.append(_source_segment(
                destination + size, length + size, source_id,
                destination, length, len(segments),
            ))
        return seq[:destination] + copied + seq[destination:], segments

    if kind == "invert":
        _validate_interval(operation.start, operation.end, length)
        segments = []
        if operation.start:
            segments.append(_source_segment(0, operation.start, source_id, 0, operation.start, 0))
        segments.append(_source_segment(
            operation.start, operation.end, source_id,
            operation.start, operation.end, len(segments), direction=-1,
        ))
        if operation.end < length:
            segments.append(_source_segment(
                operation.end, length, source_id, operation.end, length, len(segments),
            ))
        inverted = str(Seq(seq[operation.start:operation.end]).reverse_complement())
        return seq[:operation.start] + inverted + seq[operation.end:], segments

    if kind == "rotate":
        if version.topology != "circular":
            raise ValueError("仅环状分子支持原点旋转")
        if not 0 <= operation.start < length:
            raise ValueError("原点旋转偏移量必须在序列范围内")
        offset = operation.start
        segments = []
        if offset < length:
            segments.append(_source_segment(0, length - offset, source_id, offset, length, 0))
        if offset:
            segments.append(_source_segment(length - offset, length, source_id, 0, offset, len(segments)))
        return seq[offset:] + seq[:offset], segments

    if kind == "reverse_complement":
        return str(Seq(seq).reverse_complement()), [
            _source_segment(0, length, source_id, 0, length, 0, direction=-1),
        ]

    raise ValueError(f"不支持的编辑操作: {kind}")


def _update_dependency(dependency: DependencyObject, parent: MoleculeVersion,
                       child: MoleculeVersion, operation: EditOperation) -> DependencyObject:
    if dependency.source_version_id != parent.version_id:
        return replace(
            dependency, source_version_id=child.version_id,
            state=DependencyState.STALE,
            reason="依赖对象未绑定编辑前版本，拒绝推断坐标",
        )
    if dependency.state != DependencyState.VALID:
        return replace(dependency, source_version_id=child.version_id)
    if operation.kind not in dependency.supported_operations:
        return replace(
            dependency, source_version_id=child.version_id,
            state=DependencyState.UNSUPPORTED,
            reason=f"{dependency.kind} 未声明支持 {operation.kind} 操作",
        )
    if dependency.location is None:
        return replace(
            dependency, source_version_id=child.version_id,
            state=DependencyState.UNSUPPORTED,
            reason="缺少坐标位置，无法更新",
        )

    mapped, reason = _map_location(dependency.location, child.source_segments, parent.version_id)
    if mapped is None:
        return replace(
            dependency, source_version_id=child.version_id,
            state=DependencyState.STALE,
            reason=reason,
        )
    return replace(dependency, location=mapped, source_version_id=child.version_id, reason="")


def _map_location(location: OrderedLocation, segments: tuple[SourceSegment, ...],
                  source_version_id: str) -> tuple[OrderedLocation | None, str]:
    mapped_parts: list[OrderedRange] = []
    directions: set[int] = set()
    ordered_segments = [
        segment for segment in segments
        if segment.source_version == source_version_id and segment.source is not None
    ]
    for source_part in location.parts:
        boundaries = {source_part.start, source_part.end}
        for segment in ordered_segments:
            if segment.source.start < source_part.end and segment.source.end > source_part.start:
                boundaries.add(max(source_part.start, segment.source.start))
                boundaries.add(min(source_part.end, segment.source.end))
        points = sorted(boundaries)
        for start, end in zip(points, points[1:]):
            candidates = [
                segment for segment in ordered_segments
                if segment.source.start <= start and segment.source.end >= end
            ]
            if not candidates:
                return None, f"位置 [{start}, {end}) 被删除或替换，无法保持有效"
            if len(candidates) != 1:
                return None, f"位置 [{start}, {end}) 存在 {len(candidates)} 个来源映射，无法唯一更新"
            segment = candidates[0]
            source_offset_start = start - segment.source.start
            source_offset_end = end - segment.source.start
            if segment.direction == 1:
                target = OrderedRange(
                    segment.target.start + source_offset_start,
                    segment.target.start + source_offset_end,
                )
            else:
                target = OrderedRange(
                    segment.target.end - source_offset_end,
                    segment.target.end - source_offset_start,
                )
            mapped_parts.append(target)
            directions.add(segment.direction)
    if len(directions) > 1:
        return None, "位置跨越不同方向的来源片段，无法安全合并"
    direction = next(iter(directions), 1)
    strand = -location.strand if direction == -1 and location.strand else location.strand
    if direction == -1:
        mapped_parts.reverse()
    return OrderedLocation(tuple(mapped_parts), strand), ""
