"""序列视图 — 轨道式自绘视图（M2 方案 A）

对齐 seqviz 的线性视图结构：
  索引刻度行 → 切点标签行 → 注释轨道（多行/箭头）→ 序列文本行
  → 互补链行（缩放时显示）→ 翻译轨道（AA 块 + 名称）

所有轨道共用同一个 bp→px 映射（char_width），保证按列对齐。
"""

import math
from bisect import bisect_right
from dataclasses import dataclass, replace

from PySide6.QtWidgets import (
    QGraphicsView, QGraphicsScene, QGraphicsPathItem,
    QGraphicsSimpleTextItem, QGraphicsRectItem, QApplication,
    QMenu, QToolTip,
)
from PySide6.QtGui import (
    QPainter, QPen, QBrush, QColor, QFont, QFontMetrics, QFontMetricsF,
    QPainterPath, QAction,
)
from PySide6.QtCore import Qt, QRectF, QPointF, QTimer, Signal

from sproutgene.ui.viewer_style import (
    feature_color, contrasting_text,
    border_color,
    label_font,
    mono_font,
    viewer_palette,
)
from sproutgene.core.selection_copy import SequenceSelection, dna_copy_text, translate_cds
from sproutgene.core.enzymes import CutSiteInfo, describe_cut_sites
from sproutgene.core.sequence_search import SequenceSearchMatch
from sproutgene.ui.feature_visibility import feature_type_name, normalize_hidden_types
from sproutgene.ui.cut_site_layout import (
    CutSiteLayoutOptions,
    CutSiteMarkerCluster,
    layout_cut_sites,
)


DEFAULT_BP_PER_LINE = 60
MIN_BP_PER_LINE = 10
DEFAULT_ZOOM = 25
INDEX_ROW_H = 18
CUT_LABEL_H = 14
SHORT_LABEL_H = 14
ELEMENT_H = 16
TRANSLATION_H = 18
ARROW_W = 10
LEFT_GUTTER = 28
RIGHT_GUTTER = 42
ANNOTATION_FEATURE_DATA_KEY = 1
CUT_SITE_ITEM_DATA_KEY = 2
CUT_SITE_CLUSTER_DATA_KEY = 3
CUT_SITE_OVERFLOW_DATA_KEY = 4
ENZYME_FILTER_MODES = ("all", "unique", "selected")
CUT_SITE_STYLES = ("adaptive", "expanded", "cut_only")
CUT_SITE_RIBBON_LANE_H = 3.5


@dataclass(frozen=True)
class SequenceDisplayOptions:
    """线性序列视图的显示状态；不会修改 DNA、特征或酶切计算。"""

    show_features: bool = True
    show_cut_sites: bool = True
    show_coordinates: bool = True
    show_feature_labels: bool = True
    show_enzyme_labels: bool = True
    show_short_feature_outer_labels: bool = True
    show_complement: bool = True
    enzyme_filter: str = "all"
    cut_site_style: str = "adaptive"

    @classmethod
    def from_mapping(cls, values: dict | None = None):
        values = values or {}
        filter_mode = values.get("enzyme_filter", "all")
        if filter_mode not in ENZYME_FILTER_MODES:
            filter_mode = "all"
        cut_site_style = values.get("cut_site_style", "adaptive")
        if cut_site_style not in CUT_SITE_STYLES:
            cut_site_style = "adaptive"
        return cls(
            show_features=bool(values.get("show_features", True)),
            show_cut_sites=bool(values.get("show_cut_sites", True)),
            show_coordinates=bool(values.get("show_coordinates", True)),
            show_feature_labels=bool(values.get("show_feature_labels", True)),
            show_enzyme_labels=bool(values.get("show_enzyme_labels", True)),
            show_short_feature_outer_labels=bool(
                values.get("show_short_feature_outer_labels", True)
            ),
            show_complement=bool(values.get("show_complement", True)),
            enzyme_filter=filter_mode,
            cut_site_style=cut_site_style,
        )

    def as_dict(self) -> dict:
        return {
            "show_features": self.show_features,
            "show_cut_sites": self.show_cut_sites,
            "show_coordinates": self.show_coordinates,
            "show_feature_labels": self.show_feature_labels,
            "show_enzyme_labels": self.show_enzyme_labels,
            "show_short_feature_outer_labels": self.show_short_feature_outer_labels,
            "show_complement": self.show_complement,
            "enzyme_filter": self.enzyme_filter,
            "cut_site_style": self.cut_site_style,
        }


class AnnotationBarItem(QGraphicsPathItem):
    """线性注释轨道条：方向箭头 + 悬停提示 + 点击回传"""

    def __init__(self, path, feat, color_hex: str, label: str):
        super().__init__(path)
        self._feat = feat
        self._label = label
        self._color = QColor(color_hex)
        self.setBrush(QBrush(self._color))
        self.setPen(QPen(border_color(color_hex), 1))
        self.setOpacity(0.75)
        self.setAcceptHoverEvents(True)
        self.setZValue(5)
        self._selected = False

    def set_selected(self, selected: bool):
        """给被点击的轨道特征一个明确的选中反馈。"""
        self._selected = bool(selected)
        if self._selected:
            self.setOpacity(1.0)
            self.setPen(QPen(QColor("#0b84f3"), 2))
            self.setZValue(7)
        else:
            self.setOpacity(0.75)
            self.setPen(QPen(border_color(self._color.name()), 1))
            self.setZValue(5)

    def hoverEnterEvent(self, event):
        self.setOpacity(1.0)
        self.setPen(QPen(border_color(self._color.name()).darker(150), 1.5))
        start = int(self._feat.location.start) + 1
        end = int(self._feat.location.end)
        strand = getattr(self._feat.location, "strand", 1)
        strand_str = "+" if strand == 1 else "-" if strand == -1 else "."
        QToolTip.showText(
            event.screenPos(),
            f"{self._feat.type}: {self._label}\n"
            f"位置: {start:,}–{end:,} ({abs(end - start):,} bp)\n"
            f"链: {strand_str}",
        )

    def hoverLeaveEvent(self, event):
        self.set_selected(self._selected)
        QToolTip.hideText()


class CutSiteRibbonItem(QGraphicsPathItem):
    """识别范围的低干扰细带；DNA 文本始终绘制在其上方。"""

    def __init__(self, path: QPainterPath, info: CutSiteInfo, palette):
        super().__init__(path)
        self._info = info
        self._palette = palette
        self._current = False
        self.setZValue(2.5)
        self.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
        self._apply_style()

    def set_current(self, current: bool):
        if self._current != bool(current):
            self._current = bool(current)
            self._apply_style()

    def _apply_style(self):
        color = (
            self._palette.cut_site_active
            if self._current else self._palette.cut_site_ribbon
        )
        border = (
            self._palette.cut_site_active
            if self._current else self._palette.cut_site_ribbon_border
        )
        self.setBrush(QBrush(color))
        self.setPen(QPen(border, 1.4 if self._current else 0.8))


class CutSiteMarkerItem(QGraphicsPathItem):
    """真实切点的主旗标与反链副刻度。"""

    def __init__(self, path: QPainterPath, cluster: CutSiteMarkerCluster, palette):
        super().__init__(path)
        self._cluster = cluster
        self._palette = palette
        self._current = False
        self._hovered = False
        self.setBrush(QBrush(Qt.BrushStyle.NoBrush))
        self.setZValue(4.5)
        self.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
        self._apply_style()

    @property
    def members(self) -> tuple[CutSiteInfo, ...]:
        return self._cluster.members

    def set_current(self, current: bool):
        if self._current != bool(current):
            self._current = bool(current)
            self._apply_style()

    def set_hovered(self, hovered: bool):
        if self._hovered != bool(hovered):
            self._hovered = bool(hovered)
            self._apply_style()

    def _apply_style(self):
        color = (
            self._palette.cut_site_active if self._current
            else self._palette.cut_site_marker_hover if self._hovered
            else self._palette.cut_site_marker
        )
        self.setPen(QPen(color, 2.0 if (self._current or self._hovered) else 1.25))


class CutSiteMarkerHitItem(QGraphicsRectItem):
    """切点旗标的透明命中区，避免细线难以悬停或点击。"""

    def __init__(self, rect: QRectF, marker: CutSiteMarkerItem, tooltip: str):
        super().__init__(rect)
        self._marker = marker
        self.setPen(QPen(Qt.PenStyle.NoPen))
        self.setBrush(QBrush(Qt.BrushStyle.NoBrush))
        self.setZValue(marker.zValue() + 0.1)
        self.setAcceptHoverEvents(True)
        self.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
        self.setToolTip(tooltip)

    def hoverEnterEvent(self, event):
        self._marker.set_hovered(True)
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self._marker.set_hovered(False)
        super().hoverLeaveEvent(event)


class CutSiteBadgeItem(QGraphicsPathItem):
    """聚合切点或标签溢出项的紧凑 ``+n`` 徽标。"""

    def __init__(self, center_x: float, y: float, text: str, palette, tooltip: str):
        font = label_font(8, True)
        metrics = QFontMetrics(font)
        width = max(14.0, metrics.horizontalAdvance(text) + 7.0)
        height = max(12.0, metrics.height() + 2.0)
        rect = QRectF(center_x - width / 2, y, width, height)
        path = QPainterPath()
        path.addRoundedRect(rect, height / 2, height / 2)
        super().__init__(path)
        self.setBrush(QBrush(palette.cut_site_marker))
        self.setPen(QPen(palette.cut_site_ribbon_border, 0.8))
        self.setZValue(5.0)
        self.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
        self.setToolTip(tooltip)
        label = QGraphicsSimpleTextItem(text, self)
        label.setFont(font)
        label.setBrush(QBrush(palette.background))
        label_rect = label.boundingRect()
        label.setPos(
            rect.x() + (rect.width() - label_rect.width()) / 2,
            rect.y() + (rect.height() - label_rect.height()) / 2 - 0.5,
        )
        label.setAcceptedMouseButtons(Qt.MouseButton.NoButton)


@dataclass(frozen=True, slots=True)
class LineTracks:
    forward: tuple
    reverse: tuple
    primers: tuple
    cut: int
    short_top: int
    short_bottom: int
    translation: int
    ribbon: int


class SequenceViewer(QGraphicsView):
    """轨道式序列视图：标尺/切点/注释/双链序列/可选翻译。"""

    region_selected = Signal(int, int)
    flanking_requested = Signal()
    feature_clicked = Signal(object)
    selection_changed = Signal(int, int)
    selection_copy_requested = Signal(bool, bool)
    translation_copy_requested = Signal()
    protein_location_requested = Signal()
    sequence_reloaded = Signal()
    edit_requested = Signal(int, int)
    viewport_changed = Signal(int, int)
    create_feature_requested = Signal(int, int)
    fish_target_requested = Signal(int, int)
    fish_design_requested = Signal(int, int)
    feature_context_requested = Signal(object, object)
    cut_site_activated = Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._scene = QGraphicsScene()
        self.setScene(self._scene)
        self.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._dark: bool = False
        self._palette = viewer_palette(False)
        self.setBackgroundBrush(QBrush(self._palette.background))

        self._seq: str = ""
        self._comp: str = ""
        self._seq_length: int = 0
        self._features: list = []
        self._hidden_feature_types: frozenset[str] = frozenset()
        self._cut_sites: list = []
        self._cut_site_infos: list = []
        self._primers: list = []
        self._primer_rows: list = []
        self._feature_rows: list = []
        self._forward_feature_rows: list[list] = []
        self._reverse_feature_rows: list[list] = []
        self._cds: list = []
        self._bases_per_line: int = DEFAULT_BP_PER_LINE
        self._compact = False
        self._tops = [0]
        self._tracks = []
        self._char_width: float = 9.0
        self._zoom: int = DEFAULT_ZOOM
        # N12 阶段 1：双链是默认阅读模式；以逐列互补链而非反向互补链绘制。
        self._show_complement: bool = True
        self._display_options = SequenceDisplayOptions()
        self._selected_enzyme_names: set[str] = set()
        self._visible_cut_site_infos: list = []
        self._current_cut_site: CutSiteInfo | None = None
        self._cut_site_ribbon_items: list[CutSiteRibbonItem] = []
        self._cut_site_marker_items: list[CutSiteMarkerItem] = []
        self._cut_site_hit_items: list[CutSiteMarkerHitItem] = []
        self._cut_site_badge_items: list[CutSiteBadgeItem] = []
        self._cut_site_ribbon_lane_count: int = 0
        self._cut_site_ribbon_extra_height: float = 0.0
        self._cut_site_menu: QMenu | None = None
        self._cut_label_lane_count: int = 0
        self._forward_short_label_lane_count: int = 0
        self._reverse_short_label_lane_count: int = 0
        self._bases_per_line_override: int | None = None
        # 阶段 3：只翻译真实 CDS，六个阅读框可独立关闭。
        self._enabled_translation_frames: set[str] = {
            "+1", "+2", "+3", "-1", "-2", "-3"
        }
        self._show_inline_translations: bool = True
        self._translation_lane_count: int = 0
        self._block_height: int = 80
        self._linked_ranges = ()
        self._selection = None
        self._drag_start = None
        self._sel_item: QGraphicsRectItem | None = None
        self._sel_items: list[QGraphicsRectItem] = []
        self._search_matches: tuple[SequenceSearchMatch, ...] = ()
        self._search_current_index: int | None = None
        self._search_items: list[QGraphicsRectItem] = []
        self._selected_feature = None
        self._annotation_items_by_feature_id: dict[int, list[AnnotationBarItem]] = {}
        self._top_line: int = 0
        self._line_count: int = 0
        self._suppress_scroll: bool = False
        self._scroll_timer = QTimer(self)
        self._scroll_timer.setSingleShot(True)
        self._scroll_timer.setInterval(16)
        self._scroll_timer.timeout.connect(lambda: self._rebuild(preserve_offset=True))
        self.verticalScrollBar().valueChanged.connect(self._on_scroll_changed)
        self._resize_timer = QTimer(self)
        self._resize_timer.setSingleShot(True)
        self._resize_timer.setInterval(30)
        self._resize_timer.timeout.connect(self.rewrap)

        self._update_char_width()

    # ------------------------------------------------------------------
    # 字体 / 行宽
    # ------------------------------------------------------------------

    def _font_size(self) -> int:
        return min(max(round(self._zoom * 0.1 + 9.5), 9), 18)

    def _font(self) -> QFont:
        font = mono_font(self._font_size())
        if not self._compact:
            font.setLetterSpacing(QFont.SpacingType.AbsoluteSpacing, 1.5)
        return font

    def set_compact(self, enabled):
        self._compact = bool(enabled)
        self._apply_zoom()

    def _reading_anchor(self):
        if self._selection:
            return self._selection[0]
        if self._selected_feature is not None:
            return int(self._selected_feature.location.parts[0].start)
        return self._current_top_line() * self._bases_per_line

    def _update_char_width(self):
        # Do not accumulate one integer rounding error for every character.
        fm = QFontMetricsF(self._font())
        self._char_width = fm.horizontalAdvance("A" * 100) / 100

    def _compute_bases_per_line(self) -> int:
        avail = max(200, self.viewport().width() - LEFT_GUTTER - RIGHT_GUTTER)
        n = int(avail / max(self._char_width, 1.0))
        n = max(MIN_BP_PER_LINE, (n // 10) * 10)
        return min(n, 500)

    @staticmethod
    def _valid_bases_per_line(value: int) -> int:
        value = int(value)
        if value < MIN_BP_PER_LINE or value % 10:
            raise ValueError("每行碱基数必须是不小于 10 的 10 的倍数")
        return value

    def set_bases_per_line(self, value: int | None):
        """设置固定行宽；传入 ``None`` 恢复根据视口的自适应行宽。"""
        self._bases_per_line_override = (
            self._valid_bases_per_line(value) if value is not None else None
        )
        next_value = self._bases_per_line_override or self._compute_bases_per_line()
        if next_value == self._bases_per_line:
            return
        self._top_line = self._reading_anchor() // next_value
        self._bases_per_line = next_value
        self._compute_block_height()
        if self._seq_length:
            self._rebuild()
            self._emit_viewport_range()

    def _sequence_x(self) -> float:
        """DNA 第一个碱基列的场景 x；所有轨道共用这个原点。"""
        return float(LEFT_GUTTER)

    @property
    def display_options(self) -> SequenceDisplayOptions:
        return self._display_options

    @property
    def display_stats(self) -> dict:
        return {
            "feature_total": len(self._features),
            "feature_visible": len(self.visible_features),
            "cut_site_total": len(self._cut_site_infos),
            "cut_site_visible": len(self._visible_cut_site_infos),
            "enzyme_filter": self._display_options.enzyme_filter,
            "cut_site_style": self._display_options.cut_site_style,
        }

    @property
    def visible_features(self) -> tuple:
        if not self._display_options.show_features:
            return ()
        return tuple(f for f in self._features
                     if feature_type_name(f) not in self._hidden_feature_types)

    def set_hidden_feature_types(self, types):
        hidden = normalize_hidden_types(types)
        if hidden == self._hidden_feature_types:
            return
        self._hidden_feature_types = hidden
        if (self._selected_feature is not None
                and feature_type_name(self._selected_feature) in hidden):
            self._selected_feature = None
        self._stack_features()
        self._build_cds_translations()
        if self._seq_length:
            self._compute_block_height()
            self._rebuild()
            self._emit_viewport_range()

    def set_display_options(self, options: SequenceDisplayOptions | dict):
        """更新显示开关和酶切筛选，只重绘线性视图。"""
        if isinstance(options, dict):
            options = SequenceDisplayOptions.from_mapping(options)
        if not isinstance(options, SequenceDisplayOptions):
            raise TypeError("options 必须是 SequenceDisplayOptions 或 dict")
        if options.enzyme_filter not in ENZYME_FILTER_MODES:
            raise ValueError(f"未知酶切位点过滤模式: {options.enzyme_filter}")
        if options.cut_site_style not in CUT_SITE_STYLES:
            raise ValueError(f"未知酶切位点样式: {options.cut_site_style}")
        if options == self._display_options:
            return
        self._display_options = options
        self._show_complement = options.show_complement
        self._refresh_visible_cut_sites()
        if self._seq_length:
            self._compute_block_height()
            self._rebuild()

    def set_selected_enzyme_names(self, names: set[str] | list[str]):
        """接收酶分析面板的勾选状态，用于“仅已选酶”实时过滤。"""
        selected = {str(name) for name in names}
        if selected == self._selected_enzyme_names:
            return
        self._selected_enzyme_names = selected
        if self._display_options.enzyme_filter == "selected":
            self._refresh_visible_cut_sites()
            if self._seq_length:
                self._compute_block_height()
                self._rebuild()

    @property
    def current_cut_site(self) -> CutSiteInfo | None:
        """当前由点击或键盘定位的酶切位点，不改变 DNA 数据。"""
        return self._current_cut_site

    def set_current_cut_site(self, info: CutSiteInfo | None):
        """更新切点旗标当前态；不可见或过期对象会被安全清除。"""
        if info is not None and info not in self._visible_cut_site_infos:
            info = None
        if self._current_cut_site == info:
            return
        self._current_cut_site = info
        if self._seq_length:
            self._rebuild()

    def activate_cut_site(self, info: CutSiteInfo):
        """响应标签或旗标点击，交由主窗口同步选区与酶分析面板。"""
        if info not in self._visible_cut_site_infos:
            return
        self.set_current_cut_site(info)
        self.cut_site_activated.emit(info)

    @property
    def enabled_translation_frames(self) -> frozenset[str]:
        return frozenset(self._enabled_translation_frames)

    def set_translation_frames(self, frames: set[str] | list[str]):
        """设置显示的 CDS 阅读框；只影响渲染，不改变特征或序列。"""
        valid = {"+1", "+2", "+3", "-1", "-2", "-3"}
        requested = {str(frame) for frame in frames}
        if not requested <= valid:
            raise ValueError("阅读框只能是 +1/+2/+3/-1/-2/-3")
        if requested == self._enabled_translation_frames:
            return
        self._enabled_translation_frames = requested
        if self._seq_length:
            self._compute_block_height()
            self._rebuild()

    def visible_base_range(self) -> tuple[int, int]:
        """当前视口覆盖的 0-based 半开 DNA 区间，供全长概览同步。"""
        if not self._seq_length or not self._bases_per_line:
            return 0, 0
        first = self._current_top_line()
        last = self._line_at(self.verticalScrollBar().value() + self.viewport().height() - 1)
        start = min(first * self._bases_per_line, self._seq_length)
        end = min((last + 1) * self._bases_per_line, self._seq_length)
        return start, end

    def _emit_viewport_range(self):
        self.viewport_changed.emit(*self.visible_base_range())

    # ------------------------------------------------------------------
    # 公共接口
    # ------------------------------------------------------------------

    def set_sequence(self, seq_str: str, features: list = None,
                     cut_sites: list = None, primers: list = None):
        """设置序列与特征（cut_sites 为 Biopython 1-based search 位置）。"""
        self._top_line = 0
        self._seq = seq_str or ""
        self._comp = ""
        self._seq_length = len(self._seq)
        self._features = features or []
        self._cut_sites = cut_sites or []
        self._primers = primers or []
        self._linked_ranges = ()
        self._selection = None
        self._search_matches = ()
        self._search_current_index = None
        self._selected_feature = None
        self._current_cut_site = None

        from Bio.Seq import Seq
        if self._seq:
            # 这里必须是逐列互补而非 reverse complement，才能与正链同一碱基列对齐。
            self._comp = str(Seq(self._seq).complement())

        self._update_char_width()
        self._bases_per_line = (
            self._bases_per_line_override or self._compute_bases_per_line()
        )
        self._stack_features()
        self._cut_site_infos = describe_cut_sites(
            self._cut_sites, self._seq_length, self._seq,
        )
        self._refresh_visible_cut_sites()
        self._stack_primers()
        self._build_cds_translations()
        self._compute_block_height()
        self._rebuild()
        self._emit_viewport_range()
        self.sequence_reloaded.emit()

    def refresh_feature_colors(self, features):
        self._features = list(features)
        self._stack_features()
        self._build_cds_translations()
        self._rebuild(preserve_offset=True)

    def set_show_complement(self, show: bool):
        self.set_display_options(replace(
            self._display_options, show_complement=bool(show)
        ))

    def set_color_scheme(self, dark: bool):
        """明/暗配色切换（跟随暗色主题）"""
        self._dark = dark
        self._palette = viewer_palette(dark)
        self.setBackgroundBrush(QBrush(self._palette.background))
        if self._seq_length:
            self._rebuild()

    def rewrap(self):
        """视口宽度变化后重新分行"""
        if self._seq_length == 0:
            return
        new_bpl = self._bases_per_line_override or self._compute_bases_per_line()
        if new_bpl == self._bases_per_line:
            return
        self._top_line = self._reading_anchor() // new_bpl
        self._bases_per_line = new_bpl
        self._compute_block_height()
        self._rebuild()
        self._emit_viewport_range()

    def scroll_to_base(self, pos: int):
        """滚动到指定 0-based 位置所在行"""
        line = max(0, pos // self._bases_per_line)
        self.verticalScrollBar().setValue(round(self._tops[min(line, len(self._tops)-1)]))
        # A programmatic jump may move beyond every buffered line. Populate the
        # target before presenting the tab instead of waiting a frame for scroll.
        if self._scroll_timer.isActive():
            self._scroll_timer.stop()
            self._rebuild(preserve_offset=True)
        self._emit_viewport_range()

    def zoom_in(self):
        self._zoom = min(self._zoom + 10, 100)
        self._apply_zoom()

    def zoom_out(self):
        self._zoom = max(self._zoom - 10, 5)
        self._apply_zoom()

    # 兼容主窗口编辑菜单
    def zoomIn(self):
        self.zoom_in()

    def zoomOut(self):
        self.zoom_out()

    def copy(self):
        if self._selection:
            start, end = self._selection
            selection = SequenceSelection(start, end, self._seq_length, self._seq)
            QApplication.clipboard().setText(dna_copy_text(selection))

    def selectAll(self):
        if self._seq_length:
            self.set_selection(0, self._seq_length)

    def set_selection(self, start: int, end: int):
        """外部设置选区（用于图谱→序列联动）"""
        self._linked_ranges = ()
        self._selection = (max(0, start), min(max(0, end), self._seq_length + max(0, start)))
        self._update_selection_item()
        self.selection_changed.emit(*self._selection)

    @property
    def search_matches(self) -> tuple[SequenceSearchMatch, ...]:
        """返回当前的只读检索高亮，不包含普通手动选区。"""
        return self._search_matches

    def set_search_matches(self, matches: list[SequenceSearchMatch] | tuple[SequenceSearchMatch, ...],
                           current_index: int | None = None):
        """设置检索命中绘制层；不触发选区或修改 DNA。"""
        requested = tuple(matches)
        if not all(isinstance(match, SequenceSearchMatch) for match in requested):
            raise TypeError("matches 必须由 SequenceSearchMatch 组成")
        if current_index is not None and not 0 <= current_index < len(requested):
            raise ValueError("current_index 超出检索结果范围")
        self._search_matches = requested
        self._search_current_index = current_index
        self._update_search_match_items()

    def clear_search_matches(self):
        """清除检索绘制层；保留普通选区和特征选择。"""
        self.set_search_matches(())

    def clear_selection(self):
        """清除碱基选区；特征选择与碱基选择保持为两种独立状态。"""
        if self._selection is None and not self._linked_ranges:
            return
        self._linked_ranges = ()
        self._selection = None
        self._update_selection_item()
        self.selection_changed.emit(0, 0)

    def set_selected_feature(self, feature):
        """选中特征轨道，而不把它误当成 DNA 碱基选区。"""
        self._selected_feature = (
            feature if (any(item is feature for item in self._features)
                        and feature_type_name(feature) not in self._hidden_feature_types)
            else None
        )
        self._refresh_selected_annotation_items()

    def _refresh_selected_annotation_items(self):
        selected_id = id(self._selected_feature) if self._selected_feature else None
        for feature_id, items in self._annotation_items_by_feature_id.items():
            for item in items:
                item.set_selected(feature_id == selected_id)

    # ------------------------------------------------------------------
    # 缩放 / 重绘
    # ------------------------------------------------------------------

    def _apply_zoom(self):
        self._update_char_width()
        anchor = self._reading_anchor()
        self._bases_per_line = (
            self._bases_per_line_override or self._compute_bases_per_line()
        )
        self._top_line = anchor // self._bases_per_line
        self._compute_block_height()
        self._rebuild()
        self._emit_viewport_range()

    def _current_top_line(self) -> int:
        if self._block_height <= 0:
            return 0
        return self._line_at(self.verticalScrollBar().value())

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._resize_timer.start()

    def showEvent(self, event):
        super().showEvent(event)
        self.rewrap()

    def wheelEvent(self, event):
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            if event.angleDelta().y() > 0:
                self.zoom_in()
            else:
                self.zoom_out()
            event.accept()
            return
        super().wheelEvent(event)

    # ------------------------------------------------------------------
    # 特征分行 / 翻译数据
    # ------------------------------------------------------------------

    def _stack_features(self):
        """按链分置特征，并以真实物理片段作碰撞分行。

        ``CompoundLocation`` 不可简化为最小/最大坐标；例如跨原点特征需要
        在首尾分别占用轨道，而不应阻塞中间整段 DNA。
        """
        forward: list[tuple] = []
        reverse: list[tuple] = []
        for idx, feat in enumerate(self._features):
            if feature_type_name(feat) in self._hidden_feature_types:
                continue
            segments = self._feature_segments(feat)
            color_hex = feature_color(feat)
            strand = getattr(feat.location, "strand", None)
            normalized_strand = -1 if strand == -1 else 1
            entry = (feat, segments, color_hex, self._extract_label(feat), normalized_strand)
            (reverse if normalized_strand == -1 else forward).append(entry)

        self._forward_feature_rows = self._stack_feature_group(forward)
        self._reverse_feature_rows = self._stack_feature_group(reverse)
        # 保留旧的扁平接口，供现有调用和基线统计使用。
        self._feature_rows = self._forward_feature_rows + self._reverse_feature_rows
        return self._feature_rows

    @staticmethod
    def _segments_overlap(first: list[tuple[int, int]], second: list[tuple[int, int]]) -> bool:
        return any(a_start < b_end and b_start < a_end
                   for a_start, a_end in first for b_start, b_end in second)

    def _stack_feature_group(self, entries: list[tuple]) -> list[list]:
        rows: list[list] = []
        occupied: list[list[tuple[int, int]]] = []
        for entry in sorted(entries, key=lambda item: min(start for start, _ in item[1])):
            segments = entry[1]
            for row, intervals in zip(rows, occupied):
                if not self._segments_overlap(intervals, segments):
                    row.append(entry)
                    intervals.extend(segments)
                    break
            else:
                rows.append([entry])
                occupied.append(list(segments))
        return rows

    def _stack_primers(self):
        """引物分行：primer 结构为 {name,start,end,direction,color?}"""
        rows: list[list] = []
        lane_end: list[int] = []
        ordered = sorted(enumerate(self._primers),
                         key=lambda t: int(t[1].get("start", 0)))
        for idx, primer in ordered:
            start = int(primer.get("start", 0))
            end = int(primer.get("end", start))
            if end < start:
                end += self._seq_length
            if self._seq_length and end > self._seq_length:
                # Unwrapped interval represents one circular binding site.
                # Draw both pieces, without a spurious arrow at the seam.
                tail = {**primer, "_seam_end": True}
                head = {**primer, "_seam_start": True}
                rows.append([(tail, start, self._seq_length),
                             (head, 0, end - self._seq_length)])
                lane_end.append(self._seq_length)
                continue
            assigned = False
            for ri, last in enumerate(lane_end):
                if last <= start:
                    rows[ri].append((primer, start, end))
                    lane_end[ri] = max(lane_end[ri], end)
                    assigned = True
                    break
            if not assigned:
                rows.append([(primer, start, end)])
                lane_end.append(end)
        self._primer_rows = rows
        return rows

    def _feature_segments(self, feat):
        parts = list(getattr(feat.location, "parts", ()) or ())
        if len(parts) > 1:
            return [(int(part.start), int(part.end)) for part in parts]
        start = int(feat.location.start)
        end = int(feat.location.end)
        if start < end:
            return [(start, end)]
        return [(start, self._seq_length), (0, end)]

    def _refresh_visible_cut_sites(self):
        """在渲染前完成酶切筛选，避免残留标签和切点图元。"""
        if not self._display_options.show_cut_sites:
            self._visible_cut_site_infos = []
        else:
            mode = self._display_options.enzyme_filter
            if mode == "all":
                self._visible_cut_site_infos = list(self._cut_site_infos)
            elif mode == "selected":
                self._visible_cut_site_infos = [
                    info for info in self._cut_site_infos
                    if info.name in self._selected_enzyme_names
                ]
            else:
                counts: dict[str, int] = {}
                for info in self._cut_site_infos:
                    counts[info.name] = counts.get(info.name, 0) + 1
                self._visible_cut_site_infos = [
                    info for info in self._cut_site_infos if counts[info.name] == 1
                ]
        if (self._current_cut_site is not None
                and self._current_cut_site not in self._visible_cut_site_infos):
            self._current_cut_site = None

    def _cut_label_layout(self, start: int, end: int) -> tuple[list[tuple], int]:
        """使用与旗标相同的锚点，为酶名分配最少的无重叠标签层。"""
        if not self._display_options.show_enzyme_labels:
            return [], 0
        layout = self._cut_site_visual_layout(start, end)
        return [
            (placement.info, self._sequence_x() + placement.anchor_x, placement.lane)
            for placement in layout.label_placements
        ], layout.label_lane_count

    def _cut_site_visual_layout(self, start: int, end: int):
        """返回当前样式下的位点布局；真实字体宽度只传给标签层。"""
        if not self._visible_cut_site_infos:
            return layout_cut_sites(
                (), line_start=start, line_end=end,
                sequence_length=self._seq_length, char_width=self._char_width,
            )
        metrics = QFontMetrics(label_font(9, True))
        style = self._display_options.cut_site_style
        expanded = style == "expanded"
        return layout_cut_sites(
            self._visible_cut_site_infos,
            line_start=start,
            line_end=end,
            sequence_length=self._seq_length,
            char_width=self._char_width,
            label_widths=lambda info: metrics.horizontalAdvance(info.name) + 4,
            options=CutSiteLayoutOptions(
                style=style,
                max_label_lanes=(
                    max(1, len(self._visible_cut_site_infos)) if expanded else 3
                ),
                marker_cluster_distance_px=(
                    0.0 if expanded else max(5.0, self._char_width * 1.1)
                ),
            ),
        )

    def _short_label_layout(self, start: int, end: int,
                            strand: int) -> tuple[list[tuple], int]:
        """为真正过短的特征在 DNA 邻侧安排外置标签，避免塞进色条。"""
        options = self._display_options
        if not (
            options.show_features and options.show_feature_labels
            and options.show_short_feature_outer_labels
        ):
            return [], 0
        metrics = QFontMetrics(label_font(9))
        pending = []
        seen: set[int] = set()
        for row in self._active_feature_rows(strand):
            for feat, segments, _color, label, _feature_strand in row:
                if id(feat) in seen or not label:
                    continue
                # 只将生物学上本来就短的特征外置；长特征在换行端的短残片
                # 仍沿用色条，不产生重复文字。
                total_width = sum(
                    (seg_end - seg_start) * self._char_width
                    for seg_start, seg_end in segments
                )
                if total_width >= 50:
                    continue
                for seg_start, seg_end in segments:
                    if seg_end <= start or seg_start >= end:
                        continue
                    x1 = self._sequence_x() + max(
                        0, (seg_start - start) * self._char_width
                    )
                    x2 = self._sequence_x() + min(
                        (end - start) * self._char_width,
                        (seg_end - start) * self._char_width,
                    )
                    if x2 - x1 < 2:
                        continue
                    text = label[:15]
                    width = metrics.horizontalAdvance(text) + 4
                    pending.append(((x1 + x2) / 2, width, text))
                    seen.add(id(feat))
                    break
        pending.sort(key=lambda item: item[0])
        lane_ends: list[float] = []
        result = []
        for center_x, text_width, text in pending:
            left = center_x - text_width / 2
            for lane, lane_end in enumerate(lane_ends):
                if lane_end <= left:
                    lane_ends[lane] = center_x + text_width / 2
                    break
            else:
                lane = len(lane_ends)
                lane_ends.append(center_x + text_width / 2)
            result.append((center_x, text, lane))
        return result, len(lane_ends)

    def _active_feature_rows(self, strand: int) -> list[list]:
        if not self._display_options.show_features:
            return []
        return self._reverse_feature_rows if strand == -1 else self._forward_feature_rows

    def _build_cds_translations(self):
        self._cds = []
        for idx, feat in enumerate(self._features):
            if feat.type != "CDS" or feature_type_name(feat) in self._hidden_feature_types:
                continue
            try:
                result = translate_cds(self._seq, feat)
                offset = result.skipped_bases
                positions = list(feat.location)[offset:]
                if result.trailing_bases:
                    positions = positions[:-result.trailing_bases]
                aa = result.amino_acids
            except Exception:
                continue
            strand = -1 if getattr(feat.location, "strand", 1) == -1 else 1
            first_codon_base = positions[0]
            # 负链的氨基酸文字向右绘制，因此用每个密码子在正链坐标中的
            # 左边界作显示锚点；阅读框仍依据生物学 5′ 端计算。
            positions = positions[2::3] if strand == -1 else positions[::3]
            if len(positions) != len(aa):
                continue
            frame_number = (
                ((self._seq_length - 1 - first_codon_base) % 3) + 1
                if strand == -1 else (positions[0] % 3) + 1
            )
            self._cds.append({
                "feat": feat,
                "aa": aa,
                "positions": positions,
                "name": self._extract_label(feat) or "CDS",
                "color": feature_color(feat),
                "strand": strand,
                "frame": f"{'-' if strand == -1 else '+'}{frame_number}",
            })

    def _translation_layout(self, start: int, end: int) -> tuple[list[tuple], int]:
        """按当前序列行的实际 CDS 覆盖范围分配阅读框轨道。"""
        active = []
        for cds in self._cds:
            if cds["frame"] not in self._enabled_translation_frames:
                continue
            positions = [pos for pos in cds["positions"] if start <= pos < end]
            if not positions:
                continue
            first = min(positions)
            last = max(positions) + 3
            active.append((first, last, cds))
        active.sort(key=lambda item: item[0])
        lane_ends: list[int] = []
        result = []
        for first, last, cds in active:
            for lane, lane_end in enumerate(lane_ends):
                if lane_end <= first:
                    lane_ends[lane] = last
                    break
            else:
                lane = len(lane_ends)
                lane_ends.append(last)
            result.append((cds, lane))
        return result, len(lane_ends)

    def _line_at(self, y):
        return max(0, min(len(self._tracks) - 1, bisect_right(self._tops, y) - 1))

    def _line_height(self, line):
        return self._tops[line + 1] - self._tops[line]

    def _compute_block_height(self):
        """One prefix sum drives painting, hit testing, search and scrolling."""
        self._tracks = []
        self._tops = [0]
        self._layout_bpl = self._bases_per_line
        base = INDEX_ROW_H if self._display_options.show_coordinates else 0
        self._glyph_height = math.ceil(QFontMetricsF(self._font()).height())
        self._primary_height = self._glyph_height + 8
        self._secondary_height = self._glyph_height + 3
        base += self._primary_height + 7
        if self._show_complement:
            base += self._secondary_height
        for start in range(0, self._seq_length, self._bases_per_line):
            end = min(start + self._bases_per_line, self._seq_length)
            def active_rows(strand):
                return tuple(row for row in self._active_feature_rows(strand)
                             if any(a < end and start < b for _, segments, *_ in row
                                    for a, b in segments))

            primers = tuple(row for row in self._primer_rows
                            if any(a < end and start < b for _, a, b in row))
            cuts = self._cut_site_visual_layout(start, end) if self._visible_cut_site_infos else None
            tracks = LineTracks(
                active_rows(1), active_rows(-1), primers,
                cuts.label_lane_count if cuts and self._display_options.show_enzyme_labels else 0,
                self._short_label_layout(start, end, 1)[1],
                self._short_label_layout(start, end, -1)[1],
                self._translation_layout(start, end)[1] if self._show_inline_translations else 0,
                cuts.recognition_lane_count if cuts else 0,
            )
            self._tracks.append(tracks)
            height = (base + tracks.cut * CUT_LABEL_H
                      + (len(tracks.forward) + len(tracks.reverse) + len(primers)) * ELEMENT_H
                      + (tracks.short_top + tracks.short_bottom) * SHORT_LABEL_H
                      + tracks.translation * TRANSLATION_H
                      + math.ceil(max(0, tracks.ribbon - 2) * CUT_SITE_RIBBON_LANE_H))
            self._tops.append(self._tops[-1] + height)

        # Keep the maximum values for the existing diagnostics.
        self._block_height = max((self._line_height(i) for i in range(len(self._tracks))), default=base)
        self._cut_label_lane_count = max((r.cut for r in self._tracks), default=0)
        self._forward_short_label_lane_count = max((r.short_top for r in self._tracks), default=0)
        self._reverse_short_label_lane_count = max((r.short_bottom for r in self._tracks), default=0)
        self._translation_lane_count = max((r.translation for r in self._tracks), default=0)
        self._cut_site_ribbon_lane_count = max((r.ribbon for r in self._tracks), default=0)
        self._cut_site_ribbon_extra_height = max(0, self._cut_site_ribbon_lane_count - 2) * CUT_SITE_RIBBON_LANE_H

    # ------------------------------------------------------------------
    # 渲染
    # ------------------------------------------------------------------

    def _rebuild(self, *, preserve_offset=False):
        scroll_y = self.verticalScrollBar().value()
        self._scene.clear()
        self._sel_item = None
        self._sel_items = []
        self._search_items = []
        self._cut_site_ribbon_items = []
        self._cut_site_marker_items = []
        self._cut_site_hit_items = []
        self._cut_site_badge_items = []
        self._annotation_items_by_feature_id.clear()
        if self._seq_length == 0:
            return

        line_count = math.ceil(self._seq_length / self._bases_per_line)
        self._line_count = line_count
        width = max(
            self.viewport().width(),
            LEFT_GUTTER + self._bases_per_line * self._char_width + RIGHT_GUTTER,
        )
        # 固定行宽在窄视口或高倍率下允许水平浏览，避免右侧 DNA 被静默裁掉。
        self.setHorizontalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAsNeeded
            if width > self.viewport().width()
            else Qt.ScrollBarPolicy.ScrollBarAlwaysOff
        )
        if self._layout_bpl != self._bases_per_line:
            self._compute_block_height()
        self._top_line = min(self._top_line, line_count - 1)
        height = self._tops[-1] + 20
        first, last = self._visible_line_range()
        if first <= last:
            for li in range(first, last + 1):
                self._draw_line(li)
        self.setSceneRect(QRectF(0, 0, width, height))

        # 恢复浏览位置（抑制滚动信号，避免连锁重建）
        self._suppress_scroll = True
        self.verticalScrollBar().setValue(
            scroll_y if preserve_offset else round(self._tops[self._top_line])
        )
        self._suppress_scroll = False
        self._update_search_match_items()
        self._update_selection_item()
        self._refresh_selected_annotation_items()

    def _visible_line_range(self) -> tuple[int, int]:
        """只渲染可见行（含上下 3 行余量），实现大质粒虚拟化"""
        if self._block_height <= 0 or self._line_count <= 0:
            return 0, -1
        value = self._tops[min(self._top_line, len(self._tops)-1)]
        first = max(0, self._line_at(value) - 3)
        last = self._line_at(value + max(self.viewport().height(), 1)) + 3
        last = min(self._line_count - 1, last)
        return first, last

    def _on_scroll_changed(self, _value: int):
        if self._suppress_scroll:
            return
        self._top_line = self._current_top_line()
        self._emit_viewport_range()
        self._scroll_timer.start()

    def _draw_line(self, li: int):
        start = li * self._bases_per_line
        end = min(start + self._bases_per_line, self._seq_length)
        y0 = self._tops[li]
        tracks = self._tracks[li]
        line_w = (end - start) * self._char_width

        y = y0
        if self._display_options.show_coordinates:
            self._draw_index_row(y, start, end, line_w)
            y += INDEX_ROW_H

        if tracks.cut:
            self._draw_cut_labels(y, start, end)
            y += CUT_LABEL_H * tracks.cut

        forward_rows = tracks.forward
        for ri, row in enumerate(forward_rows):
            self._draw_annotation_row(
                y + ri * ELEMENT_H, start, end, row,
                show_labels=self._display_options.show_feature_labels,
            )
        y += len(forward_rows) * ELEMENT_H
        if tracks.short_top:
            self._draw_short_feature_labels(y, start, end, 1)
            y += SHORT_LABEL_H * tracks.short_top

        y += 6
        seq_y = y
        self._draw_sequence_row(seq_y, start, end)
        y += self._primary_height + math.ceil(max(0, tracks.ribbon - 2) * CUT_SITE_RIBBON_LANE_H)

        if self._show_complement:
            self._draw_complement_row(y, start, end)
            y += self._secondary_height

        reverse_rows = tracks.reverse
        for ri, row in enumerate(reverse_rows):
            self._draw_annotation_row(
                y + ri * ELEMENT_H, start, end, row,
                show_labels=self._display_options.show_feature_labels,
            )
        y += len(reverse_rows) * ELEMENT_H
        if tracks.short_bottom:
            self._draw_short_feature_labels(y, start, end, -1)
            y += SHORT_LABEL_H * tracks.short_bottom

        # 引物是独立对象，始终放在序列/特征轨道之后，避免改变特征的链方向语义。
        for ri, row in enumerate(tracks.primers):
            self._draw_primer_row(y + ri * ELEMENT_H, start, end, row)
        y += len(tracks.primers) * ELEMENT_H

        if tracks.translation:
            translations, _ = self._translation_layout(start, end)
            for cds, lane in translations:
                self._draw_translation_row(
                    y + lane * TRANSLATION_H, start, end, cds
                )

    def _draw_index_row(self, y: int, start: int, end: int, line_w: float):
        x0 = self._sequence_x()
        x_end = x0 + line_w
        ruler_y = y + 14
        self._scene.addLine(x0, ruler_y, x_end, ruler_y,
                            QPen(self._palette.index, 1))

        # 连续的 10 bp 小刻度、50 bp 中刻度和 100 bp 主刻度。
        first_tick = start + ((9 - start) % 10)
        for p in range(first_tick, end, 10):
            bp = p + 1
            x = x0 + (p - start + 0.5) * self._char_width
            tick_top = ruler_y - (8 if bp % 100 == 0 else 6 if bp % 50 == 0 else 4)
            self._scene.addLine(x, tick_top, x, ruler_y,
                                QPen(self._palette.index, 1))
            if bp % 20 == 0 and bp != end:
                t = self._scene.addSimpleText(str(bp), label_font(8, bp % 100 == 0))
                t.setBrush(self._palette.index)
                tr = t.boundingRect()
                t.setPos(x - tr.width() / 2, y)
                t.setZValue(2)

        # 行首、行尾坐标均保留；右端坐标不会与 DNA 字符相撞。
        line_no = self._scene.addSimpleText(f"{start + 1:,}", label_font(8))
        line_no.setBrush(self._palette.index)
        line_no.setPos(1, y + 5)
        line_no.setZValue(2)
        if end == start + 1:
            return
        line_end = self._scene.addSimpleText(f"{end:,}", label_font(8))
        line_end.setBrush(self._palette.index)
        line_end.setPos(x_end + 5, y + 5)
        line_end.setZValue(2)

    def _draw_cut_labels(self, y: int, start: int, end: int):
        layout = self._cut_site_visual_layout(start, end)
        for placement in layout.label_placements:
            info = placement.info
            center_x = self._sequence_x() + placement.anchor_x
            lane = placement.lane
            lane_y = y + lane * CUT_LABEL_H
            # 标签与 DNA 上的识别位点通过短引线关联。即使文字被隐藏，切点仍保留。
            leader = self._scene.addLine(
                center_x, lane_y + 10,
                center_x, y + CUT_LABEL_H * layout.label_lane_count,
                QPen(self._palette.index, 0.8),
            )
            leader.setZValue(2)
            leader.setData(CUT_SITE_ITEM_DATA_KEY, info)
            leader.setToolTip(self._cut_site_tooltip((info,)))
            if self._display_options.show_enzyme_labels:
                t = self._scene.addSimpleText(info.name, label_font(9, True))
                t.setBrush(self._palette.index)
                tr = t.boundingRect()
                t.setPos(center_x - tr.width() / 2, lane_y + 1)
                t.setZValue(3)
                t.setData(CUT_SITE_ITEM_DATA_KEY, info)
                t.setToolTip(self._cut_site_tooltip((info,)))

        if layout.label_overflow_infos:
            overflow = layout.label_overflow_infos
            anchors = [
                int(info.fcut) % self._seq_length
                for info in overflow
                if start <= int(info.fcut) % self._seq_length < end
            ]
            badge = CutSiteBadgeItem(
                self._sequence_x() + ((min(anchors) if anchors else start) - start)
                * self._char_width + 10,
                y + max(0, layout.label_lane_count - 1) * CUT_LABEL_H + 1,
                f"+{len(overflow)}",
                self._palette,
                f"另有 {len(overflow)} 个密集酶名已收起；点击查看成员。\n"
                + self._cut_site_tooltip(tuple(overflow)),
            )
            badge.setData(CUT_SITE_OVERFLOW_DATA_KEY, tuple(overflow))
            self._scene.addItem(badge)
            self._cut_site_badge_items.append(badge)

    def _draw_annotation_row(self, y: int, start: int, end: int, row: list,
                             show_labels: bool = True):
        for (feat, segments, color_hex, label, strand) in row:
            for seg_start, seg_end in segments:
                seg_end = seg_end if seg_end is not None else self._seq_length
                if seg_end <= start or seg_start >= end:
                    continue
                x1 = self._sequence_x() + max(
                    0, (seg_start - start) * self._char_width
                )
                x2 = self._sequence_x() + min(
                    (end - start) * self._char_width,
                    (seg_end - start) * self._char_width,
                )
                if x2 - x1 < 2:
                    continue
                path = self._annotation_path(
                    x1, x2, y, ELEMENT_H,
                    forward=strand == 1 and seg_end <= end,
                    reverse=strand == -1 and seg_start >= start,
                )
                item = AnnotationBarItem(path, feat, color_hex, label)
                self._scene.addItem(item)
                self._annotation_items_by_feature_id.setdefault(id(feat), []).append(item)

                # 居中标签（足够宽才显示）
                if show_labels and x2 - x1 > 50 and label:
                    fm = QFontMetrics(label_font(9))
                    display = fm.elidedText(label, Qt.TextElideMode.ElideRight, int(x2 - x1 - 16))
                    tw = fm.horizontalAdvance(display)
                    t = self._scene.addSimpleText(display, label_font(9))
                    t.setBrush(contrasting_text(color_hex))
                    tr = t.boundingRect()
                    t.setPos(x1 + (x2 - x1 - tw) / 2, y + (ELEMENT_H - tr.height()) / 2)
                    t.setZValue(6)
                    # 文字覆盖条带时仍可被识别为同一个特征。
                    t.setData(ANNOTATION_FEATURE_DATA_KEY, feat)

    def _draw_short_feature_labels(self, y: int, start: int, end: int,
                                   strand: int):
        """在紧邻 DNA 的独立标签层绘制短特征名，保持色条本身干净。"""
        placements, _ = self._short_label_layout(start, end, strand)
        for center_x, text, lane in placements:
            t = self._scene.addSimpleText(text, label_font(9))
            t.setBrush(self._palette.text)
            tr = t.boundingRect()
            t.setPos(center_x - tr.width() / 2, y + lane * SHORT_LABEL_H + 1)
            t.setZValue(6)

    def _annotation_path(self, x1: float, x2: float, y: float,
                         height: float, forward: bool,
                         reverse: bool) -> QPainterPath:
        w = max(x2 - x1, 2.0)
        path = QPainterPath()
        if forward and w > ARROW_W * 2:
            rect_w = w - ARROW_W
            path.addRect(QRectF(0, 0, rect_w, height))
            path.moveTo(rect_w, 0)
            path.lineTo(w, height / 2)
            path.lineTo(rect_w, height)
            path.closeSubpath()
        elif reverse and w > ARROW_W * 2:
            rect_w = w - ARROW_W
            path.addRect(QRectF(ARROW_W, 0, rect_w, height))
            path.moveTo(ARROW_W, 0)
            path.lineTo(0, height / 2)
            path.lineTo(ARROW_W, height)
            path.closeSubpath()
        else:
            path.addRect(QRectF(0, 0, w, height))
        path.translate(x1, y)
        return path

    def _draw_primer_row(self, y: int, start: int, end: int, row: list):
        for (primer, p_start, p_end) in row:
            if p_end <= start or p_start >= end:
                continue
            direction = int(primer.get("direction", 1))
            color_hex = primer.get("color", "#6B81FF")
            x1 = self._sequence_x() + max(0, (p_start - start) * self._char_width)
            x2 = self._sequence_x() + min((end - start) * self._char_width,
                                           (p_end - start) * self._char_width)
            if x2 - x1 < 2:
                continue
            path = self._annotation_path(
                x1, x2, y, ELEMENT_H,
                forward=direction == 1 and p_end <= end and not primer.get("_seam_end"),
                reverse=direction == -1 and p_start >= start and not primer.get("_seam_start"),
            )
            item = QGraphicsPathItem(path)
            item.setBrush(QBrush(QColor(color_hex)))
            item.setPen(QPen(border_color(color_hex), 1))
            item.setOpacity(0.8)
            item.setZValue(5)
            item.setToolTip(f"{primer.get('name', '')}；{primer.get('status', 'current')}；"
                            f"结合区 {primer.get('start', 0) + 1}–{primer.get('end', 0)}")
            self._scene.addItem(item)

            name = primer.get("name", "")
            if x2 - x1 > 50 and name:
                fm = QFontMetrics(label_font(9))
                tw = fm.horizontalAdvance(name[:15])
                t = self._scene.addSimpleText(name[:15], label_font(9))
                t.setBrush(self._palette.text)
                tr = t.boundingRect()
                t.setPos(x1 + (x2 - x1 - tw) / 2,
                         y + (ELEMENT_H - tr.height()) / 2)
                t.setZValue(6)

    def _draw_sequence_row(self, y: int, start: int, end: int):
        self._draw_cut_site_visuals(y, start, end)

        seq = self._seq[start:end]
        t = self._scene.addSimpleText(seq, self._font())
        t.setBrush(self._palette.text)
        t.setPos(self._sequence_x(), y)
        t.setZValue(3)
        self._draw_strand_ends(y, start, end, forward=True)

    def _draw_cut_site_visuals(self, y: int, start: int, end: int):
        """绘制低干扰细带和旗标，替代覆盖 DNA 的虚线识别框。"""
        layout = self._cut_site_visual_layout(start, end)
        ribbon_base_y = y + self._glyph_height
        for segment in layout.recognition_segments:
            x1 = self._sequence_x() + (segment.start - start) * self._char_width
            x2 = self._sequence_x() + (segment.end - start) * self._char_width
            ribbon_y = ribbon_base_y + segment.lane * CUT_SITE_RIBBON_LANE_H
            path = QPainterPath()
            path.addRoundedRect(QRectF(x1, ribbon_y, max(1.0, x2 - x1), 2.4), 1.0, 1.0)
            item = CutSiteRibbonItem(path, segment.info, self._palette)
            item.set_current(segment.info == self._current_cut_site)
            self._scene.addItem(item)
            self._cut_site_ribbon_items.append(item)

        for cluster in layout.marker_clusters:
            primary_x = self._sequence_x() + cluster.anchor_x
            primary = cluster.members[0]
            secondary_x = self._sequence_x() + (
                (int(primary.rcut) % self._seq_length - start) * self._char_width
            )
            path = QPainterPath()
            path.moveTo(primary_x, y - 4)
            path.lineTo(primary_x, y + 2)
            path.moveTo(primary_x - 2.2, y - 4)
            path.lineTo(primary_x + 2.2, y - 4)
            if start <= int(primary.rcut) % self._seq_length < end:
                path.moveTo(secondary_x, ribbon_base_y - 1)
                path.lineTo(secondary_x, ribbon_base_y + 3)
            marker = CutSiteMarkerItem(path, cluster, self._palette)
            marker.set_current(self._current_cut_site in cluster.members)
            self._scene.addItem(marker)
            self._cut_site_marker_items.append(marker)
            hit = CutSiteMarkerHitItem(
                QRectF(primary_x - 6, y - 8, 12, self._glyph_height + 15), marker,
                self._cut_site_tooltip(cluster.members),
            )
            hit.setData(CUT_SITE_ITEM_DATA_KEY, cluster.members[0])
            hit.setData(CUT_SITE_CLUSTER_DATA_KEY, cluster)
            self._scene.addItem(hit)
            self._cut_site_hit_items.append(hit)
            if cluster.is_aggregate:
                badge = CutSiteBadgeItem(
                    primary_x + 11,
                    y - 11,
                    f"+{cluster.display_count}",
                    self._palette,
                    self._cut_site_tooltip(cluster.members),
                )
                badge.setData(CUT_SITE_CLUSTER_DATA_KEY, cluster)
                self._scene.addItem(badge)
                self._cut_site_badge_items.append(badge)

    def _cut_site_tooltip(self, infos: tuple[CutSiteInfo, ...]) -> str:
        """生成不依赖图元的切点说明，供旗标和酶名标签共用。"""
        if not infos:
            return ""
        if len(infos) > 1:
            positions = {int(info.fcut) % self._seq_length for info in infos}
            label = "同一切点" if len(positions) == 1 else "邻近切点"
            members = "、".join(
                f"{info.name}（{int(info.fcut) % self._seq_length + 1:,}）"
                for info in infos
            )
            return f"{label}的 {len(infos)} 个酶：{members}"
        info = infos[0]
        length = max(0, int(info.site_end) - int(info.site_start))
        motif = "".join(
            self._seq[(int(info.site_start) + offset) % self._seq_length]
            for offset in range(length)
        )
        strand = "正向识别" if info.strand == 1 else "反向识别"
        return (
            f"{info.name} | {strand}\n"
            f"识别序列：{motif}\n"
            f"识别范围：{int(info.site_start) % self._seq_length + 1:,}–"
            f"{(int(info.site_start) % self._seq_length + length - 1) % self._seq_length + 1:,}\n"
            f"正链切点：{int(info.fcut) % self._seq_length + 1:,}；"
            f"反链切点：{int(info.rcut) % self._seq_length + 1:,}"
        )

    def _draw_complement_row(self, y: int, start: int, end: int):
        comp = self._comp[start:end]
        t = self._scene.addSimpleText(comp, self._font())
        t.setBrush(self._palette.complement)
        t.setPos(self._sequence_x(), y)
        t.setZValue(3)
        self._draw_strand_ends(y, start, end, forward=False)

    def _draw_strand_ends(self, y: int, start: int, end: int, forward: bool):
        """显示与 DNA 列对齐的 5′/3′ 方向，互补链的方向相反。"""
        left_label, right_label = ("5′", "3′") if forward else ("3′", "5′")
        left = self._scene.addSimpleText(left_label, label_font(8, True))
        left.setBrush(self._palette.index)
        left.setPos(2, y + 2)
        left.setZValue(4)
        line_width = (end - start) * self._char_width
        right = self._scene.addSimpleText(right_label, label_font(8, True))
        right.setBrush(self._palette.index)
        right.setPos(self._sequence_x() + line_width + 7, y + 2)
        right.setZValue(4)

    def _draw_translation_row(self, y: int, start: int, end: int, cds: dict):
        # Track color belongs to the feature. Glyphs must contrast with the canvas.
        color = QColor("#95e6d8" if self._dark else "#006356")
        stop = QColor("#ff9e98" if self._dark else "#ae2222")
        # 阅读框写在左侧，不与 DNA 列竞争横向空间。
        frame_label = self._scene.addSimpleText(cds["frame"], label_font(8, True))
        frame_label.setBrush(color)
        frame_label.setToolTip(cds["name"])
        frame_label.setPos(2, y + 2)
        frame_label.setZValue(6)

        for i, aa in enumerate(cds["aa"]):
            pos = cds["positions"][i]
            if not (start <= pos < end):
                continue
            t = self._scene.addSimpleText(aa, mono_font(10))
            t.setBrush(stop if aa == "*" else color)
            t.setToolTip(cds["name"])
            tr = t.boundingRect()
            t.setPos(self._sequence_x() + (pos - start) * self._char_width
                     + self._char_width,
                     y + (TRANSLATION_H - tr.height()) / 2)
            t.setZValue(5)

    # ------------------------------------------------------------------
    # 选择 / 交互
    # ------------------------------------------------------------------

    def _base_at(self, scene_pos: QPointF) -> int:
        if self._block_height <= 0 or self._bases_per_line <= 0:
            return 0
        line = self._line_at(scene_pos.y())
        # mapFromScene rounds a boundary to an integer viewport pixel.
        col = max(0, math.floor((scene_pos.x() + 0.5 - self._sequence_x()) / self._char_width))
        pos = line * self._bases_per_line + col
        return min(pos, self._seq_length)

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position().toPoint()
            cut_site_target = self._cut_site_target_at(pos)
            if isinstance(cut_site_target, tuple):
                self._drag_start = None
                self._cut_site_menu = self._build_cut_site_members_menu(
                    cut_site_target, "收起的酶名",
                )
                self._cut_site_menu.popup(event.globalPosition().toPoint())
                event.accept()
                return
            if isinstance(cut_site_target, CutSiteMarkerCluster):
                self._drag_start = None
                if cut_site_target.is_aggregate:
                    self._show_cut_site_cluster_menu(
                        cut_site_target, event.globalPosition().toPoint(),
                    )
                else:
                    self.activate_cut_site(cut_site_target.members[0])
                event.accept()
                return
            if isinstance(cut_site_target, CutSiteInfo):
                self._drag_start = None
                self.activate_cut_site(cut_site_target)
                event.accept()
                return
            feature = self._feature_at(pos)
            if feature is not None:
                self._drag_start = None
                self.set_selected_feature(feature)
                self.feature_clicked.emit(feature)
                event.accept()
                return
            self._drag_start = self._base_at(self.mapToScene(pos))
            if self._linked_ranges:
                self.clear_selection()
            self._selection = None
            self._linked_ranges = ()
            self._update_selection_item()
        super().mousePressEvent(event)

    def _feature_at(self, viewport_pos):
        """命中轨道或其文字标签，即使上方已有碱基选区高亮也能选中特征。"""
        for item in self.items(viewport_pos):
            if isinstance(item, AnnotationBarItem):
                return item._feat
            feature = item.data(ANNOTATION_FEATURE_DATA_KEY)
            if feature is not None:
                return feature
        return None

    def _cut_site_target_at(self, viewport_pos):
        """命中切点旗标、聚合徽标、命中区或酶名标签。"""
        for item in self.items(viewport_pos):
            overflow = item.data(CUT_SITE_OVERFLOW_DATA_KEY)
            if isinstance(overflow, tuple) and overflow:
                return overflow
            cluster = item.data(CUT_SITE_CLUSTER_DATA_KEY)
            if isinstance(cluster, CutSiteMarkerCluster):
                return cluster
            info = item.data(CUT_SITE_ITEM_DATA_KEY)
            if isinstance(info, CutSiteInfo):
                return info
        return None

    def _cut_site_at(self, viewport_pos) -> CutSiteInfo | None:
        """兼容单项查询：聚合切点返回其第一个成员。"""
        target = self._cut_site_target_at(viewport_pos)
        if isinstance(target, CutSiteMarkerCluster):
            return target.members[0]
        return target if isinstance(target, CutSiteInfo) else None

    def _build_cut_site_cluster_menu(self, cluster: CutSiteMarkerCluster) -> QMenu:
        """为同一屏幕切点的成员提供可逐项选择的菜单。"""
        return self._build_cut_site_members_menu(cluster.members, "切点标记")

    def _build_cut_site_members_menu(
        self, members: tuple[CutSiteInfo, ...], heading_text: str,
    ) -> QMenu:
        menu = QMenu(self)
        heading = menu.addAction(f"{heading_text}：{len(members)} 个酶")
        heading.setEnabled(False)
        menu.addSeparator()
        for info in members:
            position = int(info.fcut) % self._seq_length + 1
            action = menu.addAction(f"{info.name}（正链切点 {position:,}）")
            action.setToolTip(self._cut_site_tooltip((info,)))
            action.triggered.connect(
                lambda checked=False, selected=info: self.activate_cut_site(selected)
            )
        return menu

    def _show_cut_site_cluster_menu(
        self, cluster: CutSiteMarkerCluster, global_pos,
    ):
        """非阻塞显示聚合成员菜单，保持拖拽选区状态已清除。"""
        self._cut_site_menu = self._build_cut_site_cluster_menu(cluster)
        self._cut_site_menu.popup(global_pos)

    def mouseMoveEvent(self, event):
        if self._drag_start is None:
            super().mouseMoveEvent(event)
            return
        current = self._base_at(self.mapToScene(event.position().toPoint()))
        start = min(self._drag_start, current)
        end = max(self._drag_start, current)
        if end - start > 0:
            self._selection = (start, end)
            self._update_selection_item()
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        if self._selection and self._drag_start is not None:
            self.selection_changed.emit(*self._selection)
        self._drag_start = None
        super().mouseReleaseEvent(event)

    def set_linked_ranges(self, ranges):
        self._linked_ranges = tuple(ranges)
        self._update_selection_item()

    def _update_selection_item(self):
        for item in self._sel_items:
            if item.scene():
                self._scene.removeItem(item)
        self._sel_item = None
        self._sel_items = []
        if self._bases_per_line <= 0:
            return
        ranges = self._linked_ranges
        if self._selection:
            start, end = self._selection
            if end <= start:
                return
            ranges = SequenceSelection(start, end, self._seq_length, self._seq).ranges
        if not ranges:
            return

        # 选区可跨越多个换行块。仅为可见行创建高亮，避免“全选”时向场景
        # 添加数千个图元；滚动会触发 _rebuild 并补绘新可见部分。
        first_visible, last_visible = self._visible_line_range()
        for start, end in ranges:
            first_line = max(start // self._bases_per_line, first_visible)
            last_line = min((end - 1) // self._bases_per_line, last_visible)
            for line in range(first_line, last_line + 1):
                line_start = line * self._bases_per_line
                line_end = min(line_start + self._bases_per_line, self._seq_length)
                selected_start = max(start, line_start)
                selected_end = min(end, line_end)
                if selected_end <= selected_start:
                    continue
                x1 = self._sequence_x() + (selected_start - line_start) * self._char_width
                x2 = self._sequence_x() + (selected_end - line_start) * self._char_width
                y = self._tops[line] + (
                    INDEX_ROW_H if self._display_options.show_coordinates else 0
                )
                rect = QGraphicsRectItem(
                    QRectF(
                        x1, y, x2 - x1,
                        self._line_height(line) - (
                            INDEX_ROW_H if self._display_options.show_coordinates else 0
                        ),
                    )
                )
                rect.setBrush(QBrush(self._palette.selection_fill))
                rect.setPen(QPen(self._palette.selection_border, 1,
                                 Qt.PenStyle.DashLine))
                rect.setZValue(100)
                # 选区仅负责绘制，不能截获后续针对特征条/标签的点击或右键。
                rect.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
                self._scene.addItem(rect)
                self._sel_items.append(rect)
        # 兼容已有内部访问；跨行时它代表首个可见选区块。
        self._sel_item = self._sel_items[0] if self._sel_items else None

    def _update_search_match_items(self):
        """仅在可见行绘制检索命中；跨原点结果拆成真实的两段。"""
        for item in self._search_items:
            if item.scene():
                self._scene.removeItem(item)
        self._search_items = []
        if not self._search_matches or self._bases_per_line <= 0:
            return
        first_visible, last_visible = self._visible_line_range()
        for index, match in enumerate(self._search_matches):
            for range_start, range_end in self._search_ranges(match):
                if range_start >= self._seq_length or range_end > self._seq_length:
                    continue
                first_line = max(range_start // self._bases_per_line, first_visible)
                last_line = min((range_end - 1) // self._bases_per_line, last_visible)
                for line in range(first_line, last_line + 1):
                    line_start = line * self._bases_per_line
                    line_end = min(line_start + self._bases_per_line, self._seq_length)
                    segment_start = max(range_start, line_start)
                    segment_end = min(range_end, line_end)
                    if segment_end <= segment_start:
                        continue
                    x1 = self._sequence_x() + (segment_start - line_start) * self._char_width
                    x2 = self._sequence_x() + (segment_end - line_start) * self._char_width
                    y = self._tops[line] + (
                        INDEX_ROW_H if self._display_options.show_coordinates else 0
                    )
                    item = QGraphicsRectItem(QRectF(
                        x1, y, x2 - x1,
                        self._line_height(line) - (
                            INDEX_ROW_H if self._display_options.show_coordinates else 0
                        ),
                    ))
                    is_current = index == self._search_current_index
                    item.setBrush(QBrush(QColor(255, 218, 90, 95 if is_current else 55)))
                    item.setPen(QPen(
                        QColor("#d97706") if is_current else QColor("#d7a525"),
                        2 if is_current else 1,
                    ))
                    item.setZValue(90 if is_current else 80)
                    item.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
                    self._scene.addItem(item)
                    self._search_items.append(item)

    def _search_ranges(self, match: SequenceSearchMatch) -> tuple[tuple[int, int], ...]:
        """将一个检索命中转换为线性序列视图的实际物理区间。"""
        if not match.wraps_origin:
            return ((match.start, match.end),) if match.end > match.start else ()
        if not (0 <= match.start < self._seq_length and 0 < match.end <= self._seq_length):
            return ()
        return ((match.start, self._seq_length), (0, match.end))

    def contextMenuEvent(self, event):
        feature = self._feature_at(event.pos())
        if feature is not None:
            self.set_selected_feature(feature)
            self.feature_context_requested.emit(feature, event.globalPos())
            event.accept()
            return
        menu = QMenu(self)
        if self._selection:
            start, end = self._selection
            length = end - start
            menu.addAction(f"选中区域: {length:,} bp").setEnabled(False)
            menu.addSeparator()
            copy_action = QAction("复制正向（5′→3′）", self)
            copy_action.triggered.connect(self.copy)
            menu.addAction(copy_action)
            reverse_action = menu.addAction("复制反向互补（5′→3′）")
            reverse_action.triggered.connect(lambda: self.selection_copy_requested.emit(True, False))
            coordinate_action = menu.addAction("复制正向（带坐标）")
            coordinate_action.triggered.connect(lambda: self.selection_copy_requested.emit(False, True))
            translation_action = menu.addAction("翻译并复制氨基酸…")
            translation_action.triggered.connect(self.translation_copy_requested.emit)
            menu.addAction("定位到蛋白质",self.protein_location_requested.emit)
            edit_action = QAction("替换选中序列...", self)
            edit_action.triggered.connect(
                lambda: self.edit_requested.emit(start, end)
            )
            edit_action.setEnabled(end <= self._seq_length)
            menu.addAction(edit_action)
            design_action = QAction("在选区内设计引物", self)
            design_action.triggered.connect(
                lambda: self.region_selected.emit(start, end)
            )
            menu.addAction(design_action)
            menu.addAction("验证插入片段 PCR…", self.flanking_requested.emit)
            fish_action = QAction("以此选区建立 FISH 靶标…", self)
            fish_action.triggered.connect(
                lambda: self.fish_target_requested.emit(start, end)
            )
            fish_action.setEnabled(end <= self._seq_length)
            menu.addAction(fish_action)
            fish_design_action = QAction("以此选区建立靶标并设计 FISH 探针…", self)
            fish_design_action.triggered.connect(
                lambda: self.fish_design_requested.emit(start, end)
            )
            fish_design_action.setEnabled(end <= self._seq_length)
            menu.addAction(fish_design_action)
            feature_action = QAction("以选区创建特征…", self)
            feature_action.triggered.connect(
                lambda: self.create_feature_requested.emit(start, end)
            )
            menu.addAction(feature_action)
        else:
            menu.addAction("拖拽选择区域 → 右键设计引物").setEnabled(False)
        menu.exec(event.globalPos())

    # ------------------------------------------------------------------
    # 工具
    # ------------------------------------------------------------------

    @staticmethod
    def _extract_label(feat) -> str:
        for key in ("label", "gene", "product"):
            if key in feat.qualifiers:
                val = feat.qualifiers[key]
                if isinstance(val, list):
                    return val[0]
                else:
                    return str(val)
        return ""
