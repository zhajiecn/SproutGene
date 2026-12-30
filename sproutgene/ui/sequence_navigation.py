"""N12 阶段 3：序列选区信息条和可交互的全长概览。"""

from __future__ import annotations

from Bio.Seq import Seq
from PySide6.QtCore import Qt, Signal, QTimer, Slot
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

from sproutgene.core.selection_copy import SequenceSelection
from sproutgene.core.thermodynamics import TmConditions, TmEstimate, calculate_tm
from sproutgene.core.sequence_search import SequenceSearchMatch
from sproutgene.ui.viewer_style import feature_color, label_font
from sproutgene.ui.feature_visibility import feature_type_name, normalize_hidden_types
from sproutgene.ui.primer3_worker import Primer3Worker, gui_engine_config


class SequenceSelectionInfoBar(QFrame):
    """显示选区坐标、GC、Tm、双向序列和命中特征/酶切摘要。"""

    def __init__(self, parent=None, tm_conditions: TmConditions | None = None, *,
                 engine_config=None, context_provider=None):
        super().__init__(parent)
        self._dark = False
        self._forward_sequence = ""
        self._reverse_sequence = ""
        self._tm_estimate = None
        self._tm_conditions = tm_conditions or TmConditions()
        self._selection_context = None
        self._engine_config = engine_config if engine_config is not None else gui_engine_config()
        self._context_provider = context_provider or (lambda: None)
        self._tm_generation = 0
        self._tm_worker = None
        self._tm_pending = None
        self._tm_display_parts = None
        self._closing_after_tm = False
        self._tm_timer = QTimer(self)
        self._tm_timer.setSingleShot(True)
        self._tm_timer.setInterval(125)
        self._tm_timer.timeout.connect(self._start_tm)
        self._summary = QLabel()
        self._summary.setWordWrap(True)
        self._summary.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )
        self._summary.setFont(label_font(10))
        self._forward = QLabel()
        self._reverse = QLabel()
        for label in (self._forward, self._reverse):
            label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            label.setStyleSheet("font-family: Menlo, Consolas, monospace; color: #444;")
        self._copy_forward = QPushButton("复制正向")
        self._copy_reverse = QPushButton("复制反向互补")
        self._copy_forward.setToolTip("正向序列，按 5′→3′ 复制")
        self._copy_reverse.setToolTip("反向互补序列，按 5′→3′ 复制")
        self._copy_forward.clicked.connect(lambda: self._copy(self._forward_sequence))
        self._copy_reverse.clicked.connect(lambda: self._copy(self._reverse_sequence))

        header = QHBoxLayout()
        header.setContentsMargins(6, 3, 6, 0)
        header.addWidget(self._summary, 1)
        header.addWidget(self._copy_forward)
        header.addWidget(self._copy_reverse)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 3)
        layout.setSpacing(1)
        layout.addLayout(header)
        layout.addWidget(self._forward)
        layout.addWidget(self._reverse)
        self.set_color_scheme(False)
        self.clear()

    def set_color_scheme(self, dark: bool):
        self._dark = dark
        if dark:
            self.setStyleSheet(
                "QFrame { background: #2d333b; border-top: 1px solid #607080; }"
                "QLabel { padding-left: 8px; color: #e6edf3; }"
                "QPushButton { padding: 2px 7px; color: #e6edf3; }"
            )
        else:
            self.setStyleSheet(
                "QFrame { background: #f7fbff; border-top: 1px solid #bdd7ee; }"
                "QLabel { padding-left: 8px; } QPushButton { padding: 2px 7px; }"
            )

    @staticmethod
    def _clip(sequence: str, limit: int = 72) -> str:
        return sequence if len(sequence) <= limit else f"{sequence[:limit]}…"

    def _copy(self, sequence: str):
        if sequence:
            from PySide6.QtWidgets import QApplication
            QApplication.clipboard().setText(sequence)

    def clear(self):
        self.cancel_tasks()
        self._forward_sequence = ""
        self._reverse_sequence = ""
        self._tm_estimate = None
        self._selection_context = None
        self._tm_display_parts = None
        self._summary.setText("拖拽选择 DNA 区域以查看坐标、GC%、序列及注释摘要")
        self._summary.setToolTip("")
        self._forward.setText("")
        self._reverse.setText("")
        self._copy_forward.setEnabled(False)
        self._copy_reverse.setEnabled(False)
        self.hide()

    def _tm_tooltip(self, estimate) -> str:
        """将核心 Tm 结果转换为简短的用户可读说明。"""
        prefix = "选区 Tm 估算，不是建议 PCR 退火温度。"
        if estimate is None:
            return f"{prefix}\nTm 正在计算。\n反应条件：{self._tm_conditions.description()}。"
        if not estimate.is_available:
            return f"{prefix}\nTm 不可计算：{estimate.reason}"
        long_note = (
            f"\n† 超过 {self._tm_conditions.max_nn_length} bp，Primer3 使用长选区经验式估算。"
            if estimate.method_label == "长选区经验式估算" else ""
        )
        return (
            f"{prefix}\n计算方法：{estimate.method_label}。\n"
            f"反应条件：{self._tm_conditions.description()}。{long_note}"
        )

    @property
    def tm_conditions(self) -> TmConditions:
        return self._tm_conditions

    def set_tm_conditions(self, conditions: TmConditions):
        """应用新条件，并立即刷新当前选区而不改变选区本身。"""
        if not isinstance(conditions, TmConditions):
            raise TypeError("conditions 必须是 TmConditions")
        if conditions == self._tm_conditions:
            return
        self._tm_conditions = conditions
        if self._selection_context is not None:
            self.set_selection(*self._selection_context)

    def set_engine_config(self, config):
        self._engine_config = config
        if self._selection_context is not None:
            self.set_selection(*self._selection_context)

    @property
    def tm_running(self):
        return self._tm_worker is not None

    def cancel_tasks(self, reason=""):
        had_pending = self._tm_worker is not None or self._tm_pending is not None
        self._tm_generation += 1
        self._tm_timer.stop()
        self._tm_pending = None
        if self._tm_worker is not None:
            self._tm_worker.cancel()
        if reason and had_pending:
            self._set_tm_display(TmEstimate(None, "Tm 不可计算", reason))

    def _set_tm_display(self, estimate):
        if self._tm_display_parts is None:
            return
        self._tm_estimate = estimate
        tm_summary = ("Tm 计算中…" if estimate is None else
            f"Tm {estimate.value_celsius:.1f} °C"
            f"{'†' if estimate.method_label == '长选区经验式估算' else ''}"
            if estimate.is_available else "Tm —")
        before, after = self._tm_display_parts
        self._summary.setText(before + tm_summary + after)
        self._summary.setToolTip(self._tm_tooltip(estimate))

    def _request_tm(self, selected):
        self.cancel_tasks()
        context = (self._tm_generation, self._context_provider())
        self._tm_pending = (context, selected, self._tm_conditions, self._engine_config)
        self._set_tm_display(None)
        self._tm_timer.start()

    def _start_tm(self):
        if self._tm_worker is not None or self._tm_pending is None:
            return
        context, sequence, conditions, config = self._tm_pending
        self._tm_pending = None
        if context != (self._tm_generation, self._context_provider()):
            return
        def operation(token, progress):
            return calculate_tm(sequence, conditions, engine_config=config, cancellation_token=token)
        worker = Primer3Worker(operation, context=context, parent=self)
        self._tm_worker = worker
        worker.finished.connect(self._tm_finished)
        worker.start()

    @Slot()
    def _tm_finished(self):
        worker = self.sender()
        if worker is self._tm_worker:
            self._finalize_tm(worker)

    def _finalize_tm(self, worker):
        if worker is not self._tm_worker:
            return
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda: self._finalize_tm(worker))
            return
        self._tm_worker = None
        valid = worker.context == (self._tm_generation, self._context_provider())
        if valid and not worker.cancelled and not worker.token.is_cancelled:
            if worker.error is not None:
                from sproutgene.core.thermodynamics import TmEstimate
                self._set_tm_display(TmEstimate(None, "Tm 不可计算", f"计算失败，结果不完整：{worker.error}"))
            else:
                self._set_tm_display(worker.result)
        worker.deleteLater()
        if self._closing_after_tm:
            self.close()
        elif self._tm_pending is not None and not self._tm_timer.isActive():
            self._tm_timer.start(0)

    def closeEvent(self, event):
        self.cancel_tasks()
        if self.tm_running:
            self._closing_after_tm = True
            event.ignore()
        else:
            super().closeEvent(event)

    def set_selection(self, sequence: str, start: int, end: int,
                      features: list, cut_site_infos: list):
        start = max(0, start)
        end = min(len(sequence) + start, max(start, end))
        if end <= start:
            self.clear()
            return
        self._selection_context = (sequence, start, end, list(features), list(cut_site_infos))
        selection = SequenceSelection(start, end, len(sequence), sequence)
        selected = selection.sequence_5_to_3.upper()
        reverse = str(Seq(selected).reverse_complement())
        gc = 100 * sum(base in "GC" for base in selected) / len(selected)
        labels = []
        for feature in features:
            # CompoundLocation 可能跨越原点；不能用它的全局 min/max 包络
            # 来判断选区相交，必须逐个实际片段判断。
            parts = getattr(feature.location, "parts", [feature.location])
            if any(int(part.start) < b and int(part.end) > a
                   for part in parts for a, b in selection.ranges):
                qualifiers = feature.qualifiers
                label = next((
                    str(qualifiers[key][0] if isinstance(qualifiers[key], list)
                        else qualifiers[key])
                    for key in ("label", "gene", "product") if key in qualifiers
                ), feature.type)
                labels.append(label)
        enzymes = sorted({
            info.name for info in cut_site_infos
            if any(a <= info.fcut < b or a <= info.rcut < b for a, b in selection.ranges)
        })
        annotation_summary = (
            f"；特征：{', '.join(labels[:3])}{'…' if len(labels) > 3 else ''}"
            if labels else "；特征：无"
        )
        enzyme_summary = (
            f"；酶切：{', '.join(enzymes[:4])}{'…' if len(enzymes) > 4 else ''}"
            if enzymes else "；酶切：无"
        )
        self._forward_sequence = selected
        self._reverse_sequence = reverse
        self._tm_display_parts = (
            f"选区 {selection.coordinate_preview}（{len(selected):,} bp，GC {gc:.1f}%，",
            f"）{annotation_summary}{enzyme_summary}")
        self._forward.setText(f"5′ {self._clip(selected)} 3′")
        self._reverse.setText(f"反向互补 5′ {self._clip(reverse)} 3′")
        self._copy_forward.setEnabled(True)
        self._copy_reverse.setEnabled(True)
        self.show()
        self._request_tm(selected)


class SequenceOverview(QWidget):
    """按全长比例绘制特征、切点密度、当前视口和选区的底部概览。"""

    navigate_requested = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumHeight(38)
        self.setMaximumHeight(54)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self._length = 0
        self._features = []
        self._hidden_feature_types = frozenset()
        self._cut_site_infos = []
        self._viewport = (0, 0)
        self._selection = None
        self._ranges = ()
        self._search_matches: tuple[SequenceSearchMatch, ...] = ()
        self._search_current_index: int | None = None
        self._dragging = False
        self._dark = False
        self.setToolTip("点击或拖拽可跳转序列位置；蓝框表示当前可见范围")

    def set_color_scheme(self, dark: bool):
        self._dark = dark
        self.update()

    def set_data(self, length: int, features: list, cut_site_infos: list):
        self._length = max(0, int(length))
        self._features = list(features)
        self._cut_site_infos = list(cut_site_infos)
        self.update()

    @property
    def visible_features(self) -> tuple:
        return tuple(f for f in self._features
                     if feature_type_name(f) not in self._hidden_feature_types)

    def set_hidden_feature_types(self, types):
        self._hidden_feature_types = normalize_hidden_types(types)
        self.update()

    def set_viewport(self, start: int, end: int):
        self._viewport = (max(0, start), min(self._length, max(start, end)))
        self.update()

    def set_ranges(self, ranges):
        self._ranges = ranges
        self.update()

    def set_selection(self, start: int | None, end: int | None = None):
        self._selection = (
            (max(0, start), min(self._length + max(0, start), max(start, end)))
            if start is not None and end is not None and end > start else None
        )
        self.update()

    @property
    def search_matches(self) -> tuple[SequenceSearchMatch, ...]:
        return self._search_matches

    def set_search_matches(self, matches: list[SequenceSearchMatch] | tuple[SequenceSearchMatch, ...],
                           current_index: int | None = None):
        """同步检索标记；不会改变视口或用户选区。"""
        requested = tuple(matches)
        if not all(isinstance(match, SequenceSearchMatch) for match in requested):
            raise TypeError("matches 必须由 SequenceSearchMatch 组成")
        if current_index is not None and not 0 <= current_index < len(requested):
            raise ValueError("current_index 超出检索结果范围")
        self._search_matches = requested
        self._search_current_index = current_index
        self.update()

    def _track_rect(self):
        return self.rect().adjusted(10, 12, -10, -10)

    def _position_to_x(self, position: int) -> float:
        rect = self._track_rect()
        return rect.left() + rect.width() * position / max(self._length, 1)

    def _x_to_position(self, x: float) -> int:
        rect = self._track_rect()
        ratio = (x - rect.left()) / max(rect.width(), 1)
        return max(0, min(self._length - 1, round(ratio * self._length)))

    def _navigate(self, x: float):
        if self._length:
            self.navigate_requested.emit(self._x_to_position(x))

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self._dragging = True
            self._navigate(event.position().x())
            event.accept()
            return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if self._dragging:
            self._navigate(event.position().x())
            event.accept()
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        self._dragging = False
        super().mouseReleaseEvent(event)

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        rect = self._track_rect()
        painter.fillRect(self.rect(), QColor("#252a30") if self._dark else QColor("#fbfcfe"))
        painter.setPen(QPen(QColor("#64717d") if self._dark else QColor("#b9c3ce"), 1))
        painter.setBrush(QColor("#343b43") if self._dark else QColor("#edf1f5"))
        painter.drawRoundedRect(rect, 3, 3)
        if not self._length:
            return

        for feature in self.visible_features:
            color = QColor(feature_color(feature))
            parts = list(getattr(feature.location, "parts", ()) or ())
            if not parts:
                parts = [feature.location]
            for part in parts:
                x1 = self._position_to_x(int(part.start))
                x2 = self._position_to_x(int(part.end))
                painter.fillRect(int(x1), rect.top() + 5,
                                 max(2, int(x2 - x1)), rect.height() - 10, color)

        painter.setPen(QPen(QColor("#b1bbc6") if self._dark else QColor("#6f7a86"), 1))
        for info in self._cut_site_infos:
            x = self._position_to_x(info.fcut)
            painter.drawLine(int(x), rect.bottom() - 4, int(x), rect.bottom())

        for index, match in enumerate(self._search_matches):
            ranges = (
                ((match.start, match.end),)
                if not match.wraps_origin else
                ((match.start, self._length), (0, match.end))
            )
            color = QColor("#d97706") if index == self._search_current_index else QColor("#eab308")
            for range_start, range_end in ranges:
                if not 0 <= range_start < range_end <= self._length:
                    continue
                x1 = self._position_to_x(range_start)
                x2 = self._position_to_x(range_end)
                painter.fillRect(int(x1), rect.top() + 3,
                                 max(2, int(x2 - x1)), 3, color)

        for start, end in self._ranges:
            x1, x2 = self._position_to_x(start), self._position_to_x(end)
            painter.fillRect(int(x1), rect.top()+1, max(2,int(x2-x1)), rect.height()-2, QColor(65,145,250,135))
        if self._selection:
            start, end = self._selection
            ranges = ((start, end),) if end <= self._length else ((start, self._length), (0, end - self._length))
            for start, end in ranges:
                x1, x2 = self._position_to_x(start), self._position_to_x(end)
                painter.fillRect(int(x1), rect.top() + 1,
                                 max(2, int(x2 - x1)), rect.height() - 2,
                                 QColor(90, 170, 255, 80))
        start, end = self._viewport
        if end > start:
            x1, x2 = self._position_to_x(start), self._position_to_x(end)
            painter.setPen(QPen(QColor("#1677c8"), 2))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRoundedRect(int(x1), rect.top(),
                                    max(3, int(x2 - x1)), rect.height(), 2, 2)
