"""线性序列视图的限制酶位点布局。

本模块只把 :class:`~sproutgene.core.enzymes.CutSiteInfo` 转换为稳定的
渲染描述，不创建 Qt 图元。这样高密度区域的分层与聚合规则可以独立测试，
也能被序列视图在重绘可见行时复用。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Literal, Mapping

from sproutgene.core.enzymes import CutSiteInfo


CutSiteStyle = Literal["adaptive", "expanded", "cut_only"]
LabelWidthSource = Mapping[str, float] | Callable[[CutSiteInfo], float] | None


@dataclass(frozen=True)
class CutSiteLayoutOptions:
    """不依赖界面状态的布局阈值。

    ``adaptive`` 最多显示两条识别范围细带；再增加的相交范围会保留在
    ``collapsed_recognition_infos`` 中，并由下一阶段的聚合切点标记表达。
    """

    style: CutSiteStyle = "adaptive"
    max_recognition_lanes: int = 2
    max_label_lanes: int = 3
    marker_cluster_distance_px: float = 5.0

    def __post_init__(self):
        if self.style not in {"adaptive", "expanded", "cut_only"}:
            raise ValueError(f"未知酶切位点样式: {self.style}")
        if self.max_recognition_lanes < 1:
            raise ValueError("max_recognition_lanes 必须至少为 1")
        if self.max_label_lanes < 1:
            raise ValueError("max_label_lanes 必须至少为 1")
        if self.marker_cluster_distance_px < 0:
            raise ValueError("marker_cluster_distance_px 不能为负数")


@dataclass(frozen=True)
class CutSiteRecognitionSegment:
    """当前序列行中可绘制的识别范围片段（0-based、半开区间）。"""

    info: CutSiteInfo
    start: int
    end: int
    lane: int


@dataclass(frozen=True)
class CutSiteMarkerCluster:
    """同一像素邻域内的一个或多个真实正链切点。"""

    members: tuple[CutSiteInfo, ...]
    anchor_bp: int
    anchor_x: float
    marker_lane: int = 0

    @property
    def display_count(self) -> int:
        return len(self.members)

    @property
    def is_aggregate(self) -> bool:
        return self.display_count > 1


@dataclass(frozen=True)
class CutSiteLabelPlacement:
    """上方酶名标签的锚点、文字宽度和无重叠层号。"""

    info: CutSiteInfo
    anchor_bp: int
    anchor_x: float
    width: float
    lane: int


@dataclass(frozen=True)
class CutSiteLayout:
    """一行序列的完整限制酶视觉布局结果。"""

    line_start: int
    line_end: int
    recognition_segments: tuple[CutSiteRecognitionSegment, ...]
    collapsed_recognition_infos: tuple[CutSiteInfo, ...]
    marker_clusters: tuple[CutSiteMarkerCluster, ...]
    label_placements: tuple[CutSiteLabelPlacement, ...]
    label_overflow_infos: tuple[CutSiteInfo, ...]
    recognition_lane_count: int
    label_lane_count: int


def _stable_info_key(info: CutSiteInfo) -> tuple:
    return (
        int(info.fcut), int(info.rcut), int(info.site_start), int(info.site_end),
        str(info.name), int(info.search_pos), int(info.strand),
    )


def _recognition_ranges(info: CutSiteInfo, sequence_length: int) -> tuple[tuple[int, int], ...]:
    """返回一个识别范围的线性分段，处理环状序列跨越原点的情况。"""
    length = max(0, int(info.site_end) - int(info.site_start))
    if not length:
        return ()
    start = int(info.site_start) % sequence_length
    if length >= sequence_length:
        return ((0, sequence_length),)
    end = start + length
    if end <= sequence_length:
        return ((start, end),)
    return ((start, sequence_length), (0, end % sequence_length))


def _visible_recognition_segments(
    infos: tuple[CutSiteInfo, ...], line_start: int, line_end: int,
    sequence_length: int,
) -> list[tuple[CutSiteInfo, int, int]]:
    segments: list[tuple[CutSiteInfo, int, int]] = []
    for info in infos:
        for segment_start, segment_end in _recognition_ranges(info, sequence_length):
            start = max(segment_start, line_start)
            end = min(segment_end, line_end)
            if start < end:
                segments.append((info, start, end))
    return sorted(segments, key=lambda item: (item[1], item[2], _stable_info_key(item[0])))


def _label_width(info: CutSiteInfo, source: LabelWidthSource) -> float:
    if callable(source):
        width = source(info)
    elif source is not None:
        width = source.get(info.name, len(info.name) * 8.0 + 4.0)
    else:
        # 仅用于纯布局与测试的可预测估值；真实渲染会传入 QFontMetrics 的结果。
        width = len(info.name) * 8.0 + 4.0
    return max(1.0, float(width))


def _label_anchor(
    info: CutSiteInfo, visible_segments: list[tuple[CutSiteInfo, int, int]],
    line_start: int, line_end: int, sequence_length: int,
) -> int:
    fcut = int(info.fcut) % sequence_length
    if line_start <= fcut < line_end:
        return fcut
    starts_and_ends = [(start, end) for current, start, end in visible_segments if current == info]
    if not starts_and_ends:
        raise ValueError("标签必须对应当前行中的可见识别范围")
    start, end = starts_and_ends[0]
    return start + (end - start) // 2


def layout_cut_sites(
    cut_site_infos: list[CutSiteInfo] | tuple[CutSiteInfo, ...], *,
    line_start: int, line_end: int, sequence_length: int, char_width: float,
    label_widths: LabelWidthSource = None,
    options: CutSiteLayoutOptions | None = None,
) -> CutSiteLayout:
    """计算一个可见序列行的限制酶位点布局。

    所有输入坐标均为 0-based、半开区间；``fcut`` 和 ``rcut`` 代表切割
    边界。结果不包含 Qt 类，且以稳定顺序返回，以支持确定性的测试和截图。
    """
    if sequence_length <= 0:
        raise ValueError("sequence_length 必须为正数")
    if not 0 <= line_start < line_end <= sequence_length:
        raise ValueError("序列行必须位于 sequence_length 范围内")
    if char_width <= 0:
        raise ValueError("char_width 必须为正数")

    options = options or CutSiteLayoutOptions()
    infos = tuple(sorted(cut_site_infos, key=_stable_info_key))
    visible_segments = _visible_recognition_segments(
        infos, line_start, line_end, sequence_length,
    )

    recognition_segments: list[CutSiteRecognitionSegment] = []
    collapsed_infos: list[CutSiteInfo] = []
    ribbon_lane_ends: list[int] = []
    for info, start, end in visible_segments:
        if options.style == "cut_only":
            continue
        lane = next(
            (index for index, lane_end in enumerate(ribbon_lane_ends) if lane_end <= start),
            None,
        )
        if lane is None:
            if options.style == "adaptive" and len(ribbon_lane_ends) >= options.max_recognition_lanes:
                if info not in collapsed_infos:
                    collapsed_infos.append(info)
                continue
            lane = len(ribbon_lane_ends)
            ribbon_lane_ends.append(end)
        else:
            ribbon_lane_ends[lane] = end
        recognition_segments.append(CutSiteRecognitionSegment(info, start, end, lane))

    marker_infos = [
        info for info in infos
        if line_start <= int(info.fcut) % sequence_length < line_end
    ]
    marker_infos.sort(key=lambda info: (int(info.fcut) % sequence_length, _stable_info_key(info)))
    marker_clusters: list[CutSiteMarkerCluster] = []
    if options.style == "expanded":
        for info in marker_infos:
            anchor_bp = int(info.fcut) % sequence_length
            marker_clusters.append(CutSiteMarkerCluster(
                members=(info,), anchor_bp=anchor_bp,
                anchor_x=(anchor_bp - line_start) * char_width,
            ))
    else:
        members: list[CutSiteInfo] = []
        previous_anchor_x: float | None = None
        for info in marker_infos:
            anchor_bp = int(info.fcut) % sequence_length
            anchor_x = (anchor_bp - line_start) * char_width
            if members and previous_anchor_x is not None and (
                anchor_x - previous_anchor_x > options.marker_cluster_distance_px
            ):
                first = members[0]
                first_bp = int(first.fcut) % sequence_length
                marker_clusters.append(CutSiteMarkerCluster(
                    members=tuple(members), anchor_bp=first_bp,
                    anchor_x=(first_bp - line_start) * char_width,
                ))
                members = []
            members.append(info)
            previous_anchor_x = anchor_x
        if members:
            first = members[0]
            first_bp = int(first.fcut) % sequence_length
            marker_clusters.append(CutSiteMarkerCluster(
                members=tuple(members), anchor_bp=first_bp,
                anchor_x=(first_bp - line_start) * char_width,
            ))

    visible_infos: list[CutSiteInfo] = []
    for info, _start, _end in visible_segments:
        if info not in visible_infos:
            visible_infos.append(info)
    label_candidates = sorted(
        visible_infos,
        key=lambda info: (
            _label_anchor(info, visible_segments, line_start, line_end, sequence_length),
            _stable_info_key(info),
        ),
    )
    label_lane_ends: list[float] = []
    label_placements: list[CutSiteLabelPlacement] = []
    label_overflow: list[CutSiteInfo] = []
    for info in label_candidates:
        anchor_bp = _label_anchor(info, visible_segments, line_start, line_end, sequence_length)
        anchor_x = (anchor_bp - line_start) * char_width
        width = _label_width(info, label_widths)
        left = anchor_x - width / 2
        lane = next(
            (index for index, lane_end in enumerate(label_lane_ends) if lane_end <= left),
            None,
        )
        if lane is None:
            if len(label_lane_ends) >= options.max_label_lanes:
                label_overflow.append(info)
                continue
            lane = len(label_lane_ends)
            label_lane_ends.append(anchor_x + width / 2)
        else:
            label_lane_ends[lane] = anchor_x + width / 2
        label_placements.append(CutSiteLabelPlacement(
            info=info, anchor_bp=anchor_bp, anchor_x=anchor_x,
            width=width, lane=lane,
        ))

    return CutSiteLayout(
        line_start=line_start,
        line_end=line_end,
        recognition_segments=tuple(recognition_segments),
        collapsed_recognition_infos=tuple(collapsed_infos),
        marker_clusters=tuple(marker_clusters),
        label_placements=tuple(label_placements),
        label_overflow_infos=tuple(label_overflow),
        recognition_lane_count=len(ribbon_lane_ends),
        label_lane_count=len(label_lane_ends),
    )
