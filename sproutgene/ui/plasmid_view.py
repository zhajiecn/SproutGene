"""环形质粒图谱视图 — QGraphicsView 分层渲染 + 交互

M1 重构：对齐 seqviz 的分层渲染与布局算法：
  索引刻度/中央信息 → 特征自动分行（多半径）→ 带箭头/边框的弧带
  → 酶切位点识别弧 → 内联标签 → 外置标签（引线 + 碰撞合并 + 悬停展开）

配色与算法参考 seqviz（MIT License）：
https://github.com/Lattice-Automation/seqviz
"""

import math
from dataclasses import dataclass

from PySide6.QtWidgets import (
    QGraphicsView, QGraphicsScene, QGraphicsPathItem,
    QGraphicsSimpleTextItem, QGraphicsRectItem, QGraphicsItemGroup, QToolTip,
    QMenu,
)
from PySide6.QtGui import (
    QPainter, QPen, QBrush, QColor, QFontMetrics,
    QPainterPath, QPolygonF,
)
from PySide6.QtCore import Qt, QRectF, QPointF, Signal, QTimer

from sproutgene.core.enzymes import describe_cut_sites
from sproutgene.core.sequence_search import SequenceSearchMatch
from sproutgene.ui.feature_visibility import feature_type_name, normalize_hidden_types
from sproutgene.ui.viewer_style import (
    feature_color, contrasting_text,
    border_color,
    label_font,
    mono_font,
    selected_pen,
    viewer_palette,
)


# ---------------------------------------------------------------------------
# 常量
# ---------------------------------------------------------------------------

INDEX_RADIUS = 200
LINE_HEIGHT = 14
CHAR_WIDTH = 7.2
RENDER_SEQ_LENGTH_CUTOFF = 80
LABEL_OVERLAP_Y_TOLERANCE = 15.0
FEATURE_FILL_OPACITY = 1.0
FEATURE_ROW_GAP = 3
MIN_CORE_RADIUS = 96
OUTER_LABEL_GAP = 6
MIN_ZOOM_FACTOR = 0.35
MAX_ZOOM_FACTOR = 12.0
# 图谱标签按弧的实际像素长度做取舍，不能只按碱基数量判断。短片段仍可
# 通过色块和悬停识别；仅在有足够空间时才添加箭头或环内文字。
MIN_ARROW_ARC_PX = 26.0
MIN_INLINE_LABEL_ARC_PX = 42.0
ENZYME_FILTER_MODES = ("all", "unique", "selected")


@dataclass(frozen=True)
class PlasmidDisplayOptions:
    """图谱展示状态；只影响绘制，不修改 ``SeqRecord`` 或酶切计算。"""

    show_features: bool = True
    show_cut_sites: bool = True
    show_coordinates: bool = True
    show_feature_labels: bool = True
    show_enzyme_labels: bool = True
    show_short_feature_outer_labels: bool = True
    enzyme_filter: str = "all"

    @classmethod
    def from_mapping(cls, values: dict | None = None):
        values = values or {}
        filter_mode = values.get("enzyme_filter", "all")
        if filter_mode not in ENZYME_FILTER_MODES:
            filter_mode = "all"
        return cls(
            show_features=bool(values.get("show_features", True)),
            show_cut_sites=bool(values.get("show_cut_sites", True)),
            show_coordinates=bool(values.get("show_coordinates", True)),
            show_feature_labels=bool(values.get("show_feature_labels", True)),
            show_enzyme_labels=bool(values.get("show_enzyme_labels", True)),
            show_short_feature_outer_labels=bool(
                values.get("show_short_feature_outer_labels", True)
            ),
            enzyme_filter=filter_mode,
        )

    def as_dict(self) -> dict:
        return {
            "show_features": self.show_features,
            "show_cut_sites": self.show_cut_sites,
            "show_coordinates": self.show_coordinates,
            "show_feature_labels": self.show_feature_labels,
            "show_enzyme_labels": self.show_enzyme_labels,
            "show_short_feature_outer_labels": self.show_short_feature_outer_labels,
            "enzyme_filter": self.enzyme_filter,
        }


# 兼容旧导入；两个视图共用核心选区对象。
from sproutgene.core.selection_copy import SequenceSelection as PlasmidSelection

# ---------------------------------------------------------------------------
# 图元
# ---------------------------------------------------------------------------

class FeatureArcItem(QGraphicsPathItem):
    """带箭头/边框的特征弧带，悬停时联动同特征所有片段提亮"""

    def __init__(self, path, feat, color_hex: str, feature_id: int,
                 hover_cb, seq_length: int, label: str, selection_pen):
        super().__init__(path)
        self._feat = feat
        self._feature_id = feature_id
        self._hover_cb = hover_cb
        self._seq_length = seq_length
        self._label = label
        self._base_color = QColor(color_hex)
        self._border_color = border_color(color_hex)
        self._selected_pen = selection_pen
        self._selected = False

        self.setPen(QPen(self._border_color, 1))
        self.setBrush(QBrush(self._base_color))
        self.setOpacity(FEATURE_FILL_OPACITY)
        self.setAcceptHoverEvents(True)
        self.setZValue(1)

    @property
    def feature(self):
        return self._feat

    @property
    def feature_id(self):
        return self._feature_id

    def _tooltip_text(self) -> str:
        feat = self._feat
        parts = list(getattr(feat.location, "parts", [])) or [feat.location]
        ranges = [(int(part.start), int(part.end)) for part in parts]
        position = " + ".join(
            f"{start + 1:,} – {end:,}" for start, end in ranges
        )
        total_bp = sum(end - start for start, end in ranges)
        strand = feat.location.strand if hasattr(feat.location, "strand") else 1
        strand_str = "+" if strand == 1 else "-" if strand == -1 else "."
        lines = [
            f"类型: {feat.type}",
            f"标签: {self._label}" if self._label else "标签: (无)",
            f"位置: {position} ({total_bp:,} bp)",
            f"链: {strand_str}",
        ]
        for key in ("gene", "product"):
            if key in feat.qualifiers:
                val = feat.qualifiers[key]
                v = val[0] if isinstance(val, list) else str(val)
                if v:
                    lines.append(f"{key}: {v[:80]}")
        return "\n".join(lines)

    def hoverEnterEvent(self, event):
        self._hover_cb(self._feature_id, True)
        QToolTip.showText(event.screenPos(), self._tooltip_text())

    def hoverLeaveEvent(self, event):
        self._hover_cb(self._feature_id, False)
        QToolTip.hideText()

    def set_selected(self, selected: bool):
        self._selected = selected
        if selected:
            self.setPen(self._selected_pen)
            self.setOpacity(1.0)
            self.setZValue(5)
        else:
            self._restore_pen()

    def _restore_pen(self):
        self.setPen(QPen(self._border_color, 1))
        self.setOpacity(FEATURE_FILL_OPACITY)
        self.setZValue(1)


class CutSiteItem(QGraphicsPathItem):
    """酶切位点识别弧，hover 高亮"""

    def __init__(self, path, name: str, pos: int, seq_length: int, palette,
                 site_start: int = 0, site_end: int = 0):
        super().__init__(path)
        self._name = name
        self._pos = pos
        self._seq_length = seq_length
        self._site_start = site_start
        self._site_end = site_end
        self._palette = palette
        self._pen = QPen(palette.index, 1)
        self.setPen(self._pen)
        idx = palette.index
        self.setBrush(QBrush(QColor(idx.red(), idx.green(), idx.blue(), 70)))
        self.setOpacity(0.8)
        self.setAcceptHoverEvents(True)
        self.setZValue(2)

    def hoverEnterEvent(self, event):
        self.setOpacity(1.0)
        self.setPen(QPen(self._palette.text, 1.5))
        QToolTip.showText(
            event.screenPos(),
            f"{self._name} @ {self._pos + 1} (1-based)\n"
            f"识别位点: {self._site_start + 1:,}–{self._site_end:,}",
        )

    def hoverLeaveEvent(self, event):
        self.setOpacity(0.8)
        self.setPen(self._pen)
        QToolTip.hideText()


# ---------------------------------------------------------------------------
# 图谱视图
# ---------------------------------------------------------------------------

class PlasmidView(QGraphicsView):
    """环形质粒图谱视图 — 分层渲染 + 缩放/拖拽/选中"""

    feature_selected = Signal(object)
    cut_label_activated = Signal(object)
    region_selected = Signal(int, int)
    selection_changed = Signal(object)
    selection_context_requested = Signal(object, object)
    feature_context_requested = Signal(object, object)
    display_stats_changed = Signal(dict)
    navigation_state_changed = Signal(dict)

    def __init__(self, parent=None, *, expand_outer_labels=False):
        super().__init__(parent)
        # 静态导出没有悬停入口，必须展开外置标签而非只显示“名称,+N”。
        self._expand_outer_labels = expand_outer_labels
        self.auto_fit = True
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorViewCenter)
        self._fit_timer = QTimer(self)
        self._fit_timer.setSingleShot(True)
        self._fit_timer.timeout.connect(self._fit_if_needed)

        self._scene = QGraphicsScene()
        self.setScene(self._scene)

        self.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.setDragMode(QGraphicsView.DragMode.NoDrag)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setViewportUpdateMode(QGraphicsView.ViewportUpdateMode.FullViewportUpdate)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setToolTip(
            "在环形骨架上左键拖拽可选择序列；空白区域可拖动平移；"
            "滚轮缩放，Shift + 滚轮旋转。"
        )
        self._dark: bool = False
        self._palette = viewer_palette(False)
        self._last = None
        self.setBackgroundBrush(QBrush(self._palette.background))

        self._seq_length: int = 0
        self._features: list = []
        self._hidden_feature_types: frozenset[str] = frozenset()
        self._visible_features: list = []
        self._arc_items: list[FeatureArcItem] = []
        self._feature_items_by_id: dict[int, list] = {}
        self._feature_rows: list = []
        self._inline_label_items: list = []
        self._coordinate_items: list = []
        self._outer_labels: list = []
        self._label_groups: list = []
        self._enzyme_items: list = []
        self._selected_item: FeatureArcItem | None = None
        self._cut_site_infos: list = []
        self._visible_cut_site_infos: list = []
        self._selected_enzyme_names: set[str] = set()
        self._display_options = PlasmidDisplayOptions()
        self._display_stats: dict = {}
        self._primer_preview = None
        self._preview_locations = ()
        self._region_item = None
        self._search_region_item = None
        self._search_match: SequenceSearchMatch | None = None
        self._region_drag_item = None
        self._region_start = None
        self._index_radius = INDEX_RADIUS
        self._zoom_factor = 1.0
        self._rotation_degrees = 0.0
        self._navigation_mode = "select"
        self._space_pan_active = False
        self._selection_length = 0
        self._selection: PlasmidSelection | None = None

    # ------------------------------------------------------------------
    # 公共接口
    # ------------------------------------------------------------------

    def set_plasmid(self, seq_length: int, features: list, enzymes: list = None,
                    name: str = "", seq: str = ""):
        self._last = (seq_length, features or [], enzymes, name, seq)
        self._render()

    @property
    def display_options(self) -> PlasmidDisplayOptions:
        return self._display_options

    @property
    def display_stats(self) -> dict:
        return dict(self._display_stats)

    @property
    def selection(self) -> PlasmidSelection | None:
        """当前环形选区；跨原点时保留完整的展开终点。"""
        return self._selection

    @property
    def search_match(self) -> SequenceSearchMatch | None:
        """当前检索命中；独立于用户在图谱上的手动选区。"""
        return self._search_match

    def set_search_match(self, match: SequenceSearchMatch | None):
        """在环形图谱上绘制当前检索命中的完整弧，不修改手动选区。"""
        if match is not None and not isinstance(match, SequenceSearchMatch):
            raise TypeError("match 必须是 SequenceSearchMatch 或 None")
        if match is not None and not self._is_valid_search_match(match):
            raise ValueError("检索命中坐标超出当前图谱范围")
        self._search_match = match
        self._draw_search_match()

    def clear_search_match(self):
        self.set_search_match(None)

    def set_display_options(self, options: PlasmidDisplayOptions | dict):
        """更新显示控制；状态可由主窗口持久化，数据始终留在原记录中。"""
        if isinstance(options, dict):
            options = PlasmidDisplayOptions.from_mapping(options)
        if not isinstance(options, PlasmidDisplayOptions):
            raise TypeError("options 必须是 PlasmidDisplayOptions 或 dict")
        if options.enzyme_filter not in ENZYME_FILTER_MODES:
            raise ValueError(f"未知酶切过滤模式: {options.enzyme_filter}")
        if options == self._display_options:
            return
        self._display_options = options
        if self._last:
            self._refresh_scene()

    def set_hidden_feature_types(self, types):
        hidden = normalize_hidden_types(types)
        if hidden == self._hidden_feature_types:
            return
        self._hidden_feature_types = hidden
        if not self._last:
            return
        self._refresh_scene()

    def set_selected_enzyme_names(self, names: set[str] | list[str]):
        """同步酶面板当前选中项；仅“仅已选酶”过滤模式会触发重绘。"""
        selected = {str(name) for name in names}
        if selected == self._selected_enzyme_names:
            return
        self._selected_enzyme_names = selected
        if self._last and self._display_options.enzyme_filter == "selected":
            self._refresh_scene()

    @property
    def navigation_mode(self) -> str:
        return self._navigation_mode

    def set_navigation_mode(self, mode: str):
        """切换互斥的选择/平移工具，不改动显示过滤或视图变换。"""
        if mode not in {"select", "pan"}:
            raise ValueError(f"未知图谱工具: {mode}")
        if mode == self._navigation_mode:
            return
        self._navigation_mode = mode
        self._apply_drag_mode()
        self._emit_navigation_state()

    def update_display_name(self, name):
        if self._last and self._last[3] != name:
            length, features, enzymes, _, seq = self._last
            self._last = length, features, enzymes, name, seq
            self._refresh_scene()

    def refresh_feature_colors(self, features):
        if self._last:
            self._last = (self._last[0], features, *self._last[2:])
            self._refresh_scene()

    def _refresh_scene(self):
        """Layer and theme changes must not discard selections or a manual view."""
        selection = self._selection
        selected = self._selected_item.feature if self._selected_item else None
        manual = not self.auto_fit
        transform = self.transform()
        center = self.mapToScene(self.viewport().rect().center())
        zoom, rotation = self._zoom_factor, self._rotation_degrees
        preview = self._preview_locations
        self._render()
        self.preview_primers(preview)
        if manual:
            self.auto_fit = False
            self.setTransform(transform)
            self.centerOn(center)
            self._zoom_factor, self._rotation_degrees = zoom, rotation
        self.set_selected_feature(selected)
        if selection:
            self.show_region(selection.start, selection.end)
        self._emit_navigation_state()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self.auto_fit:
            self._fit_timer.start(0)

    def showEvent(self, event):
        super().showEvent(event)
        self._fit_if_needed()

    def _fit_if_needed(self):
        if self.auto_fit and self.isVisible() and self._seq_length:
            self.fit_to_view()

    def fit_to_view(self):
        """适配全部场景，并重置平移、缩放和旋转。"""
        if self._scene.sceneRect().isNull() or self._scene.sceneRect().isEmpty():
            return
        self.auto_fit = True
        self.resetTransform()
        self.fitInView(self._scene.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio)
        self._zoom_factor = 1.0
        self._rotation_degrees = 0.0
        self._emit_navigation_state()

    def reset_rotation(self):
        """保留当前缩放与平移，仅把图谱旋转恢复为 0°。"""
        if self._rotation_degrees:
            self.rotate(-self._rotation_degrees)
            self._rotation_degrees = 0.0
        self._emit_navigation_state()

    def set_color_scheme(self, dark: bool):
        """明/暗配色切换（跟随暗色主题）"""
        self._dark = dark
        self._palette = viewer_palette(dark)
        self.setBackgroundBrush(QBrush(self._palette.background))
        if self._last:
            self._refresh_scene()

    def _render(self):
        seq_length, features, enzymes, name, seq = self._last
        # clear() 会销毁场景内图元；先丢弃旧选区引用，避免重绘后访问
        # 已被 Qt 删除的 QGraphicsItem（N10 编辑刷新会触发此路径）。
        self._primer_preview = None
        self._preview_locations = ()
        self._region_item = None
        self._search_region_item = None
        self._region_drag_item = None
        self._selection_length = 0
        self._selection = None
        self._scene.clear()
        self._seq_length = seq_length
        self._features = features
        self._visible_features = (
            [f for f in features if feature_type_name(f) not in self._hidden_feature_types]
            if self._display_options.show_features else []
        )
        self._arc_items.clear()
        self._feature_items_by_id.clear()
        self._feature_rows = []
        self._inline_label_items = []
        self._coordinate_items = []
        self._outer_labels = []
        self._label_groups = []
        self._enzyme_items.clear()
        self._selected_item = None
        self._hidden_short_feature_label_count = 0
        self._cut_site_infos = describe_cut_sites(enzymes or [], seq_length, seq)
        self._visible_cut_site_infos = self._filtered_cut_site_infos()
        if seq_length <= 0:
            self._update_display_stats()
            return

        self._stack_features(self._visible_features)
        # 行数多时扩大骨架半径，保证每行都有独立的绘制空间。
        self._index_radius = max(
            INDEX_RADIUS,
            MIN_CORE_RADIUS + 2 * LINE_HEIGHT + 3
            + len(self._feature_rows) * (LINE_HEIGHT + FEATURE_ROW_GAP),
        )
        self._draw_index(seq_length, name,
                         show_coordinates=self._display_options.show_coordinates)
        self._draw_feature_rows()
        self._draw_cut_sites()
        self._draw_outer_labels()
        self._draw_bases_if_short(seq)
        self._draw_search_match()

        content = self._scene.itemsBoundingRect()
        padding = max(36.0, self._index_radius * 0.08)
        self._scene.setSceneRect(content.adjusted(-padding, -padding,
                                                  padding, padding))
        self.fit_to_view()
        self._update_display_stats()

    def _is_valid_search_match(self, match: SequenceSearchMatch) -> bool:
        if self._seq_length <= 0 or not 0 <= match.start < self._seq_length:
            return False
        if match.length < 1 or match.length > self._seq_length:
            return False
        if not match.wraps_origin:
            return match.start < match.end <= self._seq_length
        return 0 < match.end <= self._seq_length

    def _search_match_ranges(self, match: SequenceSearchMatch) -> tuple[tuple[int, int], ...]:
        if not match.wraps_origin:
            return ((match.start, match.end),)
        return ((match.start, self._seq_length), (0, match.end))

    def preview_primers(self, locations=()):
        """Transient product and binding arcs, separate from DNA selection and export."""
        self._preview_locations = locations
        if self._primer_preview is not None:
            self._scene.removeItem(self._primer_preview)
            self._primer_preview = None
        if not locations or not self._seq_length:
            return
        group = QGraphicsItemGroup()
        for ranges, color, offset in zip(locations, ("#5195d7", "#00806e", "#c94661"), (15, 23, 23)):
            for a, b in ranges:
                path = self._band_path(a, min(359.9, (b-a) * 360 / self._seq_length),
                                       self._index_radius + offset, self._index_radius + offset - 6)
                item = QGraphicsPathItem(path)
                item.setBrush(QColor(color))
                item.setPen(QPen(Qt.PenStyle.NoPen))
                item.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
                group.addToGroup(item)
        group.setZValue(70)
        group.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
        self._scene.addItem(group)
        self._primer_preview = group

    def _draw_search_match(self):
        """绘制当前检索命中；跨原点时按真实物理区间拆为两段但共用一个组。"""
        if self._search_region_item and self._search_region_item.scene():
            self._scene.removeItem(self._search_region_item)
        self._search_region_item = None
        match = self._search_match
        if match is None or not self._is_valid_search_match(match):
            return
        group = QGraphicsItemGroup()
        for start, end in self._search_match_ranges(match):
            span_deg = min((end - start) / self._seq_length * 360.0, 359.5)
            path = self._band_path(
                start, span_deg, self._index_radius + 12, self._index_radius + 5,
            )
            item = QGraphicsPathItem(path)
            item.setBrush(QBrush(QColor(245, 158, 11, 150)))
            item.setPen(QPen(QColor("#d97706"), 2))
            item.setZValue(65)
            item.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
            group.addToGroup(item)
        group.setZValue(65)
        self._scene.addItem(group)
        self._search_region_item = group

    # ------------------------------------------------------------------
    # 交互
    # ------------------------------------------------------------------

    def wheelEvent(self, event):
        pixel_delta = event.pixelDelta().y()
        delta = pixel_delta if pixel_delta else event.angleDelta().y()
        if not delta:
            event.accept()
            return
        if event.modifiers() & Qt.KeyboardModifier.ShiftModifier:
            # 同时支持鼠标滚轮和触控板的细粒度旋转。
            rotation = delta * 0.04
            self.auto_fit = False
            self.rotate(rotation)
            self._rotation_degrees = self._normalise_rotation(
                self._rotation_degrees + rotation
            )
            self._emit_navigation_state()
            event.accept()
            return
        # 以滚动距离驱动指数缩放：滚轮保留自然步幅，触控板可连续微调。
        self._set_zoom_factor(self._zoom_factor * math.exp(delta * 0.0015))
        event.accept()

    def zoomIn(self):
        self._set_zoom_factor(self._zoom_factor * 1.2)

    def zoomOut(self):
        self._set_zoom_factor(self._zoom_factor / 1.2)

    def _set_zoom_factor(self, target: float):
        target = max(MIN_ZOOM_FACTOR, min(MAX_ZOOM_FACTOR, target))
        if self._zoom_factor <= 0:
            self._zoom_factor = 1.0
        self.auto_fit = False
        self.scale(target / self._zoom_factor, target / self._zoom_factor)
        self._zoom_factor = target
        self._emit_navigation_state()

    @staticmethod
    def _normalise_rotation(degrees: float) -> float:
        return (degrees + 180.0) % 360.0 - 180.0

    def _effective_navigation_mode(self) -> str:
        return "pan" if self._space_pan_active else self._navigation_mode

    def _apply_drag_mode(self):
        mode = (QGraphicsView.DragMode.ScrollHandDrag
                if self._effective_navigation_mode() == "pan"
                else QGraphicsView.DragMode.NoDrag)
        self.setDragMode(mode)

    def _emit_navigation_state(self):
        self.navigation_state_changed.emit({
            "tool": self._effective_navigation_mode(),
            "temporary_pan": self._space_pan_active,
            "zoom_percent": round(self._zoom_factor * 100),
            "rotation_degrees": round(self._rotation_degrees, 1),
            "selection_length": self._selection_length,
        })

    def mousePressEvent(self, event):
        if self._effective_navigation_mode() == "pan":
            self.auto_fit = False
            self._emit_navigation_state()
            super().mousePressEvent(event)
            return
        pos = event.position().toPoint()
        if event.button() == Qt.MouseButton.LeftButton:
            hit = self.itemAt(pos)
            for group in self._label_groups:
                if hit is group["item"]:
                    members = group["members"]
                    if len(members) == 1:
                        self._activate_label(members[0])
                    else:
                        popup = QMenu(self)
                        popup.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
                        self.populate_labels(popup, members)
                        popup.popup(event.globalPosition().toPoint())
                    event.accept()
                    return
        feature_item = self._feature_at(pos)
        if feature_item is not None:
            self._select_arc(feature_item)
            event.accept()
            return
        scene_pos = self.mapToScene(pos)
        radius = math.hypot(scene_pos.x(), scene_pos.y())
        if (event.button() == Qt.MouseButton.LeftButton
                and abs(radius - self._index_radius) <= LINE_HEIGHT * 2.0):
            self._region_start = self._base_at_scene(scene_pos)
            self._region_drag_item = QGraphicsPathItem()
            self._region_drag_item.setBrush(
                QBrush(self._palette.selection_fill))
            self._region_drag_item.setPen(
                QPen(self._palette.selection_border, 1,
                     Qt.PenStyle.DashLine))
            self._region_drag_item.setZValue(90)
            self._scene.addItem(self._region_drag_item)
            return
        self._deselect_all()
        event.accept()

    def mouseMoveEvent(self, event):
        if self._region_start is not None and self._region_drag_item is not None:
            current = self._base_at_scene(self.mapToScene(event.position().toPoint()))
            span = (current - self._region_start) % self._seq_length
            if span > 0:
                path = self._band_path(
                    self._region_start,
                    span / self._seq_length * 360.0,
                    self._index_radius + 7, self._index_radius - 7,
                )
                self._region_drag_item.setPath(path)
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        if self._region_start is not None:
            end = self._base_at_scene(self.mapToScene(event.position().toPoint()))
            start = self._region_start
            if self._region_drag_item and self._region_drag_item.scene():
                self._scene.removeItem(self._region_drag_item)
            self._region_drag_item = None
            self._region_start = None
            if end != start:
                if end < start:
                    end += self._seq_length
                self.show_region(start, end)
                self.region_selected.emit(start, end)
            return
        if self._effective_navigation_mode() == "pan":
            super().mouseReleaseEvent(event)
        else:
            event.accept()

    def contextMenuEvent(self, event):
        """在有效环形选区上请求主窗口提供的上下文操作。"""
        feature_item = self._feature_at(event.pos())
        if feature_item is not None:
            self._select_arc(feature_item)
            self.feature_context_requested.emit(feature_item.feature, event.globalPos())
            event.accept()
            return

        if self._selection is not None:
            self.selection_context_requested.emit(self._selection, event.globalPos())
            event.accept()
            return

        menu = QMenu(self)
        empty_action = menu.addAction("先用选择工具在环形骨架上拖拽选区")
        empty_action.setEnabled(False)
        menu.exec(event.globalPos())
        event.accept()

    def keyPressEvent(self, event):
        if (event.key() == Qt.Key.Key_Space and not event.isAutoRepeat()
                and self._navigation_mode == "select"):
            self._space_pan_active = True
            self._apply_drag_mode()
            self._emit_navigation_state()
            event.accept()
            return
        super().keyPressEvent(event)

    def keyReleaseEvent(self, event):
        if (event.key() == Qt.Key.Key_Space and self._space_pan_active
                and not event.isAutoRepeat()):
            self._space_pan_active = False
            self._apply_drag_mode()
            self._emit_navigation_state()
            event.accept()
            return
        super().keyReleaseEvent(event)

    def _base_at_scene(self, scene_pos: QPointF) -> int:
        """场景坐标 → 0-based 碱基位置（0 在正上方，顺时针递增）"""
        if self._seq_length <= 0:
            return 0
        theta_deg = math.degrees(math.atan2(-scene_pos.y(), scene_pos.x()))
        base = (90.0 - theta_deg) / 360.0 * self._seq_length
        return int(base % self._seq_length)

    def show_region(self, start: int, end: int):
        """在线性视图选区同步时，在环上绘制高亮弧（跨零自动拆两段）"""
        if self._region_item and self._region_item.scene():
            self._scene.removeItem(self._region_item)
        self._region_item = None
        if end <= start or self._seq_length <= 0:
            self._selection_length = 0
            if self._selection is not None:
                self._selection = None
                self.selection_changed.emit(None)
            self._emit_navigation_state()
            return None

        try:
            selection = PlasmidSelection(
                start=start,
                end=end,
                sequence_length=self._seq_length,
                # 单元测试和纯几何调用可省略碱基；仍保留完整坐标语义，
                # 而真实主窗口始终传入实际序列。
                sequence=(self._last[-1] if self._last and self._last[-1]
                          else "N" * self._seq_length),
            )
        except ValueError:
            self._selection_length = 0
            if self._selection is not None:
                self._selection = None
                self.selection_changed.emit(None)
            self._emit_navigation_state()
            return None

        ranges = selection.ranges

        group = QGraphicsItemGroup()
        for a, b in ranges:
            span_deg = min((b - a) / self._seq_length * 360.0, 359.5)
            path = self._band_path(a, span_deg,
                                   self._index_radius + 7, self._index_radius - 7)
            item = QGraphicsPathItem(path)
            item.setBrush(QBrush(self._palette.selection_fill))
            item.setPen(QPen(self._palette.selection_border, 1,
                             Qt.PenStyle.DashLine))
            item.setZValue(50)
            group.addToGroup(item)
        group.setZValue(50)
        self._scene.addItem(group)
        self._region_item = group
        selection_changed = selection != self._selection
        self._selection = selection
        self._selection_length = selection.length
        if selection_changed:
            self.selection_changed.emit(selection)
        self._emit_navigation_state()
        return selection

    def _select_arc(self, item: FeatureArcItem):
        self.set_selected_feature(item.feature)
        self.feature_selected.emit(item.feature)

    def set_selected_feature(self, feature) -> bool:
        """同步外部选择到环形特征；不触发信号，避免双视图递归联动。"""
        if self._selected_item:
            for previous in self._feature_items_by_id.get(
                    self._selected_item.feature_id, []):
                previous.set_selected(False)
        items = self._feature_items_by_id.get(id(feature), [])
        if not items:
            self._selected_item = None
            return False
        self._selected_item = items[0]
        # 复合位置的多个弧带是一个生物学特征：任一片段被点击时，所有
        # 片段都使用同一个选中样式。
        for sibling in items:
            sibling.set_selected(True)
        return True

    def _feature_at(self, viewport_pos) -> FeatureArcItem | None:
        """从叠放的选区/文字/弧带中找回真正的特征图元。"""
        for item in self.items(viewport_pos):
            if isinstance(item, FeatureArcItem):
                return item
        return None

    def _deselect_all(self):
        if self._selected_item:
            for item in self._feature_items_by_id.get(
                    self._selected_item.feature_id, []):
                item.set_selected(False)
            self._selected_item = None
        self.feature_selected.emit(None)

    def _on_feature_hover(self, feature_id: int, entering: bool):
        for item in self._feature_items_by_id.get(feature_id, []):
            item.setOpacity(1.0 if entering else FEATURE_FILL_OPACITY)

    def show_enzymes(self, selected_names: set | None):
        """兼容旧调用：同步酶面板选择，不再直接留下隐藏图元。"""
        self.set_selected_enzyme_names(selected_names or set())

    def _filtered_cut_site_infos(self) -> list:
        """在布局前筛选酶切位点，避免残留不可见引线或扩大场景范围。"""
        if not self._display_options.show_cut_sites:
            return []

        mode = self._display_options.enzyme_filter
        if mode == "all":
            return list(self._cut_site_infos)
        if mode == "selected":
            return [
                info for info in self._cut_site_infos
                if info.name in self._selected_enzyme_names
            ]

        # unique：按同一酶在当前序列的实际切点数判断，而不是按合并标签数。
        counts: dict[str, int] = {}
        for info in self._cut_site_infos:
            counts[info.name] = counts.get(info.name, 0) + 1
        return [info for info in self._cut_site_infos if counts[info.name] == 1]

    def _update_display_stats(self):
        label_total = sum(bool(self._extract_label(feat)) for feat in self._features)
        feature_labels_hidden = (
            label_total if self._display_options.show_features
            and not self._display_options.show_feature_labels else 0
        )
        hidden_short_labels = getattr(self, "_hidden_short_feature_label_count", 0)
        enzyme_labels_hidden = (
            len(self._visible_cut_site_infos)
            if self._display_options.show_cut_sites
            and not self._display_options.show_enzyme_labels else 0
        )
        self._display_stats = {
            "feature_total": len(self._features),
            "feature_visible": len(self._visible_features),
            "cut_site_total": len(self._cut_site_infos),
            "cut_site_visible": len(self._visible_cut_site_infos),
            "feature_labels_hidden": feature_labels_hidden + hidden_short_labels,
            "enzyme_labels_hidden": enzyme_labels_hidden,
            "enzyme_filter": self._display_options.enzyme_filter,
        }
        self.display_stats_changed.emit(dict(self._display_stats))

    # ------------------------------------------------------------------
    # 几何工具
    # ------------------------------------------------------------------

    def _point_at(self, index: float, radius: float) -> QPointF:
        """0-based 位置 → 场景坐标（0 在正上方，顺时针递增）"""
        if self._seq_length <= 0:
            return QPointF(0, 0)
        theta_deg = (index % self._seq_length) / self._seq_length * 360.0
        rad = math.radians(90.0 - theta_deg)
        return QPointF(radius * math.cos(rad), -radius * math.sin(rad))

    def _band_path(self, start: float, span_deg: float,
                   outer_radius: float, inner_radius: float, arrow: int = 0) -> QPainterPath:
        """绘制环形弧带（外弧 → 内弧 → 闭合）"""
        span = min(max(span_deg, 0.1), 359.5)
        qt_start = 90.0 - (start / self._seq_length) * 360.0
        # Shorten both arcs and join them at the true endpoint. Overlaying a
        # triangle on a closed band used to punch a white hole in the fill.
        mid = (outer_radius + inner_radius) / 2
        head = min(span * .4, math.degrees(11 / mid)) if arrow else 0
        if arrow == -1:
            qt_start -= head
        qt_span = -span + head
        qt_end = qt_start + qt_span

        outer_rect = QRectF(-outer_radius, -outer_radius,
                            2 * outer_radius, 2 * outer_radius)
        inner_rect = QRectF(-inner_radius, -inner_radius,
                            2 * inner_radius, 2 * inner_radius)

        path = QPainterPath()
        path.arcMoveTo(outer_rect, qt_start)
        path.arcTo(outer_rect, qt_start, qt_span)

        inner = QPainterPath()
        inner.arcMoveTo(inner_rect, qt_end)
        inner.arcTo(inner_rect, qt_end, -qt_span)
        if arrow == 1:
            path.lineTo(self._point_at(start + span / 360 * self._seq_length, mid))
        path.connectPath(inner)
        if arrow == -1:
            path.lineTo(self._point_at(start, mid))
        path.closeSubpath()
        return path

    # ------------------------------------------------------------------
    # 渲染：特征分行
    # ------------------------------------------------------------------

    def _normalise_feature_segments(self, feat) -> list[tuple[int, int]]:
        """将 Biopython 的位置对象转为可单独画在圆环上的物理片段。

        ``CompoundLocation`` 不能用其整体的最小/最大坐标表示：
        ``join(181..200,1..40)`` 的占位是 60 bp，而非 200 bp。这里保留
        每个组成片段；后续分行以全部片段作为一个碰撞组，绘制则逐段进行。
        """
        location = feat.location
        parts = list(getattr(location, "parts", [])) or [location]
        segments = []
        for part in parts:
            start = max(0, min(self._seq_length, int(part.start)))
            end = max(0, min(self._seq_length, int(part.end)))
            if end > start:
                segments.append((start, end))
        return segments

    @staticmethod
    def _segments_overlap(left: tuple[int, int], right: tuple[int, int]) -> bool:
        return left[0] < right[1] and right[0] < left[1]

    def _stack_features(self, features: list):
        """贪心分行，复合特征的所有环形片段保持在同一行。

        每行记录仍以单个绘制片段为单位，保留旧测试和调用方可读的
        ``(feature, start, end, ...)`` 形式；但分行碰撞按整个复合特征的
        片段集合判断，避免跨原点特征与 0 位点附近特征重叠。
        """
        rows: list[list] = []
        row_intervals: list[list[tuple[int, int]]] = []
        ordered = sorted(enumerate(features),
                         key=lambda t: int(t[1].location.start))

        for idx, feat in ordered:
            segments = self._normalise_feature_segments(feat)
            if not segments:
                continue
            color_hex = feature_color(feat)
            label = self._extract_label(feat)
            strand = feat.location.strand if hasattr(feat.location, "strand") else 1
            total_bp = sum(end - start for start, end in segments)
            entries = [
                (feat, start, end, color_hex, label, strand,
                 segment_index, len(segments), total_bp, tuple(segments))
                for segment_index, (start, end) in enumerate(segments)
            ]

            for ri, intervals in enumerate(row_intervals):
                if not any(self._segments_overlap(candidate, existing)
                           for candidate in segments for existing in intervals):
                    rows[ri].extend(entries)
                    intervals.extend(segments)
                    break
            else:
                rows.append(entries)
                row_intervals.append(list(segments))

        self._feature_rows = rows
        return rows

    def _row_radii(self, row_index: int) -> tuple[float, float]:
        outer = (self._index_radius - (2 * LINE_HEIGHT + 3)
                 - row_index * (LINE_HEIGHT + FEATURE_ROW_GAP))
        inner = outer - LINE_HEIGHT
        return outer, inner

    # ------------------------------------------------------------------
    # 渲染：索引 / 刻度 / 中央信息
    # ------------------------------------------------------------------

    def _draw_index(self, seq_length: int, name: str,
                    show_coordinates: bool = True):
        # 索引圆
        circle = QRectF(-self._index_radius, -self._index_radius,
                        2 * self._index_radius, 2 * self._index_radius)
        self._scene.addEllipse(circle, QPen(self._palette.text, 1.7),
                               QBrush(Qt.BrushStyle.NoBrush))

        # 主刻度（6 个，间隔取 10 的倍数）
        tick_count = 6
        increments = max(round(seq_length / tick_count, 2), 10)
        index_inc = int(increments)
        while index_inc % 10 != 0:
            index_inc += 1

        if show_coordinates:
            for tick in range(0, seq_length, index_inc):
                label_index = tick if tick > 0 else 1
                p1 = self._point_at(tick, self._index_radius)
                p2 = self._point_at(tick, self._index_radius - 7)
                tick_item = self._scene.addLine(
                    p1.x(), p1.y(), p2.x(), p2.y(), QPen(self._palette.index, 1)
                )
                self._coordinate_items.append(tick_item)
                label_pos = self._point_at(
                    label_index - 0.5, self._index_radius - 7 - LINE_HEIGHT * 0.6
                )
                text = self._scene.addSimpleText(str(label_index), label_font(9))
                text.setBrush(self._palette.index)
                tr = text.boundingRect()
                text.setPos(label_pos.x() - tr.width() / 2,
                            label_pos.y() - tr.height() / 2)
                text.setTransformOriginPoint(tr.center())
                # Rotated numeric runs can cause PDF readers to split unrelated
                # Chinese labels into individual glyphs during text selection.
                if not self._expand_outer_labels:
                    text.setRotation(self._upright_tangent_angle(label_index))
                text.setZValue(3)
                self._coordinate_items.append(text)

        # 原点标记（正上方小三角，指向环外）
        origin = QPolygonF([
            QPointF(0, -self._index_radius - 9),
            QPointF(-5, -self._index_radius + 3),
            QPointF(5, -self._index_radius + 3),
        ])
        self._scene.addPolygon(origin, QPen(self._palette.index, 1),
                               QBrush(self._palette.index))

        # 中央：质粒名 + 长度
        name = name or "unnamed"
        # Measure the available core after laying out the innermost feature track.
        core = self._row_radii(max(len(self._feature_rows) - 1, 0))[1]
        limit = int(core * 1.5)
        title_font = label_font(13, bold=True)
        metrics = QFontMetrics(title_font)
        spans = []
        remaining = name
        while remaining and len(spans) < 2:
            cut = 1
            while cut < len(remaining) and metrics.horizontalAdvance(remaining[:cut+1]) <= limit:
                cut += 1
            if cut < len(remaining):
                space = remaining.rfind(" ", 0, cut)
                if space >= cut // 2:
                    cut = space
            spans.append(remaining[:cut])
            remaining = remaining[cut:].lstrip()
        if remaining:
            spans.append(metrics.elidedText(remaining, Qt.TextElideMode.ElideMiddle, limit))
        step = metrics.height() + 3
        start_y = -len(spans) * step / 2
        for i, span in enumerate(spans):
            t = self._scene.addSimpleText(span, title_font)
            t.setToolTip(name)
            t.setBrush(self._palette.text)
            tr = t.boundingRect()
            t.setPos(-tr.width() / 2, start_y + i * step - tr.height() / 2)
            t.setZValue(3)

        subtitle = self._scene.addSimpleText(f"{seq_length:,} bp",
                                             label_font(12))
        subtitle.setBrush(self._palette.index)
        tr = subtitle.boundingRect()
        subtitle.setPos(-tr.width() / 2,
                        start_y + len(spans) * step - tr.height() / 2)
        subtitle.setZValue(3)

    # ------------------------------------------------------------------
    # 渲染：特征弧带 + 箭头
    # ------------------------------------------------------------------

    def _draw_feature_rows(self):
        for ri, row in enumerate(self._feature_rows):
            outer_r, inner_r = self._row_radii(ri)
            mid_r = (outer_r + inner_r) / 2
            inline_or_external_labelled: set[int] = set()
            for (feat, start, end, color_hex, label, strand,
                 segment_index, segment_count, total_bp, segments) in row:
                span_deg = (end - start) / self._seq_length * 360.0
                if span_deg <= 0:
                    continue

                arc_px = 2 * math.pi * mid_r * span_deg / 360.0
                # 方向箭头仅标在生物学方向的端点，并只在片段具有足够像素
                # 宽度时绘制。短特征保留色块和 tooltip，不再挤出畸形箭头。
                has_arrow = arc_px >= MIN_ARROW_ARC_PX and (
                    (strand == 1 and segment_index == segment_count - 1)
                    or (strand == -1 and segment_index == 0))
                path = self._band_path(start, span_deg, outer_r, inner_r,
                                       strand if has_arrow else 0)

                fid = id(feat)
                item = FeatureArcItem(path, feat, color_hex, fid,
                                      self._on_feature_hover,
                                      self._seq_length, label,
                                      selected_pen(self._dark))
                item.segment_start = start
                item.segment_end = end
                item.segment_index = segment_index
                item.segment_count = segment_count
                item.has_arrow = has_arrow
                self._scene.addItem(item)
                self._arc_items.append(item)
                self._feature_items_by_id.setdefault(fid, []).append(item)

                # 每个复合特征仅产生一个文字标签。锚点位于它的生物学中点，
                # 并根据该锚点实际所在片段的像素弧长决定内联或外置。
                if (label and self._display_options.show_feature_labels
                        and fid not in inline_or_external_labelled):
                    label_index, anchor_span = self._feature_label_anchor(segments)
                    anchor_arc_px = (
                        2 * math.pi * mid_r * anchor_span / self._seq_length
                    )
                    fm = QFontMetrics(label_font(12))
                    label_w = fm.horizontalAdvance(label) + 2 * CHAR_WIDTH
                    if (anchor_arc_px >= MIN_INLINE_LABEL_ARC_PX
                            and label_w < anchor_arc_px * 0.82):
                        self._add_inline_label(label, label_index, mid_r, color_hex)
                    elif self._display_options.show_short_feature_outer_labels:
                        self._outer_labels.append({
                            "name": label,
                            "index": label_index,
                            "kind": "annotation", "target": feat,
                        })
                    else:
                        self._hidden_short_feature_label_count += 1
                    inline_or_external_labelled.add(fid)

    @staticmethod
    def _feature_label_anchor(segments: tuple[tuple[int, int], ...]) \
            -> tuple[float, int]:
        """返回复合特征按组成顺序的中点及该点所在片段长度。"""
        total_bp = sum(end - start for start, end in segments)
        remaining = total_bp / 2
        for start, end in segments:
            length = end - start
            if remaining <= length:
                return start + remaining, length
            remaining -= length
        # 正常路径不会到这里；作为保护回退到最后一个有效片段。
        start, end = segments[-1]
        return (start + end) / 2, end - start

    def _upright_tangent_angle(self, index: float) -> float:
        """返回 [-90°, 90°] 的切线角，保证文字永远正向可读。"""
        theta = (index % self._seq_length) / self._seq_length * 360.0
        return ((theta + 90.0) % 180.0) - 90.0

    def _add_inline_label(self, label: str, index: float, radius: float, fill: str):
        text = QGraphicsSimpleTextItem(label)
        text.setFont(label_font(11, bold=True))
        text.setBrush(contrasting_text(fill))
        tr = text.boundingRect()
        pos = self._point_at(index, radius)
        text.setPos(pos.x() - tr.width() / 2, pos.y() - tr.height() / 2)
        text.setTransformOriginPoint(tr.center())
        text.setRotation(self._upright_tangent_angle(index))
        text.setZValue(4)
        self._scene.addItem(text)
        self._inline_label_items.append(text)

    # ------------------------------------------------------------------
    # 渲染：酶切位点
    # ------------------------------------------------------------------

    def _draw_cut_sites(self):
        band_outer = self._index_radius + LINE_HEIGHT
        band_inner = self._index_radius
        mid_radius = (band_outer + band_inner) / 2

        for info in self._visible_cut_site_infos:
            span_deg = info.site_length / self._seq_length * 360.0
            path = self._band_path(info.site_start, span_deg,
                                   band_outer, band_inner)
            item = CutSiteItem(path, info.name, info.search_pos,
                               self._seq_length, self._palette,
                               site_start=info.site_start,
                               site_end=info.site_end)
            self._scene.addItem(item)
            self._enzyme_items.append(item)

            # fcut（外）与 rcut（内）切点线 + 连接弧
            f1 = self._point_at(info.fcut, band_outer)
            f2 = self._point_at(info.fcut, mid_radius)
            line_f = self._scene.addLine(f1.x(), f1.y(), f2.x(), f2.y(),
                                         QPen(self._palette.index, 1.2))
            line_f.setZValue(2)
            self._enzyme_items.append(line_f)

            r1 = self._point_at(info.rcut, mid_radius)
            r2 = self._point_at(info.rcut, band_inner)
            line_r = self._scene.addLine(r1.x(), r1.y(), r2.x(), r2.y(),
                                         QPen(self._palette.index, 1.2))
            line_r.setZValue(2)
            self._enzyme_items.append(line_r)

            # 连接弧（fcut ↔ rcut）
            cut_span = abs(info.rcut - info.fcut)
            if cut_span > 0:
                conn = self._band_path(
                    min(info.fcut, info.rcut),
                    min(cut_span / self._seq_length * 360.0, 359.5),
                    mid_radius + 0.8, mid_radius - 0.8,
                )
                conn_item = QGraphicsPathItem(conn)
                conn_item.setPen(QPen(self._palette.index, 1))
                conn_item.setBrush(QBrush(Qt.BrushStyle.NoBrush))
                conn_item.setZValue(2)
                self._scene.addItem(conn_item)
                self._enzyme_items.append(conn_item)

            # 酶名作为外置标签（挂在 fcut 边界）
            if self._display_options.show_enzyme_labels:
                self._outer_labels.append({
                    "name": info.name,
                    "index": float(info.fcut),
                    "kind": "enzyme", "target": info,
                })

    # ------------------------------------------------------------------
    # 渲染：外置标签（引线 + 碰撞合并 + 悬停展开）
    # ------------------------------------------------------------------

    def _activate_label(self, entry):
        target = entry.get("target")
        if entry["kind"] == "enzyme":
            if any(info is target for info in self._visible_cut_site_infos):
                self.cut_label_activated.emit(target)
        elif id(target) in self._feature_items_by_id:
            self._select_arc(self._feature_items_by_id[id(target)][0])

    def populate_labels(self, menu, members=None):
        """Provide the same actions via the keyboard and the map."""
        menu.clear()
        for entry in self._outer_labels if members is None else members:
            caption = self._label_caption(entry)
            action = menu.addAction(caption.replace("&", "&&"))
            action.triggered.connect(lambda checked=False, item=entry: self._activate_label(item))
        if not menu.actions():
            menu.addAction("没有外置标注").setEnabled(False)

    def _label_caption(self, entry):
        target = entry.get("target")
        if entry["kind"] == "enzyme":
            pos = int(entry["index"]) % self._seq_length + 1
            return f"{entry['name']}  ({pos:,})"
        if target is not None:
            return entry["name"] + "  " + ", ".join(
                f"{int(part.start)+1:,}–{int(part.end):,}" for part in target.location.parts)
        return entry["name"]

    def _draw_outer_labels(self):
        if not self._outer_labels:
            return

        text_radius = self._index_radius + 62
        line_radius = self._index_radius + 22

        entries = []
        for lb in sorted(self._outer_labels, key=lambda x: x["index"]):
            tc = self._point_at(lb["index"], text_radius)
            lc = self._point_at(lb["index"], line_radius)
            entries.append({
                **lb,
                "kind": lb.get("kind", "annotation"),
                "text": tc,
                "line": lc,
                "anchor": "end" if tc.x() <= 0 else "start",
            })

        # 同侧 + 纵向距离 < 15px 的标签合并成组（参考 seqviz groupOverlappingLabels）
        groups: list[dict] = []
        for e in entries:
            target = None
            for g in groups:
                if (not self._expand_outer_labels and g["anchor"] == e["anchor"]
                        and g["labels"][0]["kind"] == e["kind"]
                        and abs(g["text"].y() - e["text"].y())
                        < LABEL_OVERLAP_Y_TOLERANCE):
                    target = g
                    break
            if target:
                target["labels"].append(e)
                target["text"] = e["text"]
                target["line"] = e["line"]
            else:
                groups.append({
                    "anchor": e["anchor"],
                    "text": e["text"],
                    "line": e["line"],
                    "labels": [e],
                })

        # 组内合并只减少重复信息；真正的纵向避让在每一侧独立完成，
        # 因而不会再被固定场景边界压回同一个坐标。
        for g in groups:
            names = [e["name"] for e in g["labels"]]
            g["names"] = names
            first = g["labels"][0]
            enzyme = first["kind"] == "enzyme"
            caption = self._label_caption(first) if enzyme else names[0]
            category = "酶切位点" if enzyme else "特征"
            g["display"] = caption if len(names) == 1 else f"{category} {len(names)} 项 ▸"
            g["font"] = label_font(11, bold=enzyme)
            probe = QGraphicsSimpleTextItem(g["display"])
            probe.setFont(g["font"])
            g["width"] = probe.boundingRect().width()
            g["height"] = probe.boundingRect().height()

        for anchor in ("start", "end"):
            side_groups = [g for g in groups if g["anchor"] == anchor]
            side_groups.sort(key=lambda g: g["text"].y())
            if not side_groups:
                continue

            placed_y: list[float] = []
            previous_height = 0
            for g in side_groups:
                desired = g["text"].y()
                placed_y.append(desired if not placed_y
                                else max(desired, placed_y[-1] +
                                         (previous_height + g["height"]) / 2 + OUTER_LABEL_GAP))
                previous_height = g["height"]
            # 保持整列的重心接近锚点，避免标签集中时整体偏向底部。
            offset = (sum(g["text"].y() for g in side_groups)
                      - sum(placed_y)) / len(placed_y)

            for g, ty in zip(side_groups, (y + offset for y in placed_y)):
                names = g["names"]
                display = g["display"]
                width = g["width"]
                sign = 1 if anchor == "start" else -1
                label_edge = sign * (text_radius + 22)
                x = label_edge if sign > 0 else label_edge - width
                y = ty - g["height"] / 2
                text_target = QPointF(label_edge, ty)
                elbow = QPointF(sign * (text_radius + 10), ty)

                path = QPainterPath(g["line"])
                path.lineTo(elbow)
                path.lineTo(text_target)
                leader = QGraphicsPathItem(path)
                leader.setPen(QPen(self._palette.leader, 1))
                leader.setZValue(8)
                self._scene.addItem(leader)

                text = QGraphicsSimpleTextItem(display)
                text.setFont(g["font"])
                text.setBrush(self._palette.text)
                text.setPos(x, y)
                text.setToolTip("\n".join(self._label_caption(e) for e in g["labels"]))
                text.setCursor(Qt.CursorShape.PointingHandCursor)
                text.setAcceptHoverEvents(True)
                text.setZValue(9)
                self._scene.addItem(text)

                self._label_groups.append({
                    "labels": names, "members": g["labels"],
                    "display": display,
                    "item": text,
                })

                # 酶标签随酶显隐联动。
                if any(e["kind"] == "enzyme" for e in g["labels"]):
                    self._enzyme_items.append(leader)
                    self._enzyme_items.append(text)

    # ------------------------------------------------------------------
    # 渲染：短序列环上碱基
    # ------------------------------------------------------------------

    def _draw_bases_if_short(self, seq: str):
        # 特征或外置标签存在时，碱基字符会与标注争夺环外空间；此时由
        # 序列视图承担碱基级阅读，图谱只保留可读的结构层。
        if (not seq or self._seq_length > RENDER_SEQ_LENGTH_CUTOFF
                or self._feature_rows or self._outer_labels):
            return

        from Bio.Seq import Seq

        comp = str(Seq(seq).reverse_complement())
        rows = [(seq, self._index_radius + 2 * LINE_HEIGHT),
                (comp, self._index_radius + LINE_HEIGHT)]
        font = mono_font(9)

        for text_seq, radius in rows:
            for i, base in enumerate(text_seq):
                t = self._scene.addSimpleText(base, font)
                t.setBrush(self._palette.text)
                t.setZValue(3)
                tr = t.boundingRect()
                pos = self._point_at(i, radius)
                t.setPos(pos.x() - tr.width() / 2, pos.y() - tr.height() / 2)
                theta = i / self._seq_length * 360.0
                t.setTransformOriginPoint(tr.center())
                t.setRotation(theta)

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
