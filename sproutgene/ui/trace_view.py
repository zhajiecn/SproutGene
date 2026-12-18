"""Sanger 峰图的轻量 Qt 视图。"""
from __future__ import annotations

from math import inf

from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QWidget

from sproutgene.core.sanger_trace import DNA_BASES, TraceRecord


CHANNEL_COLORS = {
    "A": QColor("#2e7d32"),
    "C": QColor("#1565c0"),
    "G": QColor("#202124"),
    "T": QColor("#c62828"),
}


class TraceView(QWidget):
    """显示当前一段 ABI 原始峰图，并把点击映射到 read 的碱基下标。"""

    base_selected = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumHeight(180)
        self._trace: TraceRecord | None = None
        self._selected_base: int | None = None
        self._samples_per_view = 300
        self._center_sample = 0
        self._quality_threshold = 20
        self._mixed_ratio = 0.35

    @property
    def trace(self) -> TraceRecord | None:
        return self._trace

    @property
    def selected_base(self) -> int | None:
        return self._selected_base

    @property
    def samples_per_view(self) -> int:
        return self._samples_per_view

    def set_trace(self, trace: TraceRecord | None) -> None:
        self._trace = trace
        self._selected_base = 0 if trace and trace.bases else None
        self._center_sample = self._sample_for_base(self._selected_base) or 0
        self.update()

    def set_evidence_thresholds(self, quality_threshold: int, mixed_ratio: float) -> None:
        """Render warnings using the same thresholds as the displayed evidence run."""
        if not 0 <= quality_threshold <= 255 or not 0 < mixed_ratio <= 1:
            raise ValueError('Invalid trace evidence thresholds')
        self._quality_threshold = quality_threshold
        self._mixed_ratio = mixed_ratio
        self.update()

    def set_selected_base(self, index: int | None) -> None:
        if not self._trace or index is None or not 0 <= index < len(self._trace.bases):
            return
        self._selected_base = index
        self._center_sample = self._sample_for_base(index) or self._center_sample
        self.update()

    def zoom_in(self) -> None:
        self._samples_per_view = max(40, int(self._samples_per_view / 1.5))
        self.update()

    def zoom_out(self) -> None:
        self._samples_per_view = min(10_000, int(self._samples_per_view * 1.5))
        self.update()

    def pan_left(self) -> None:
        self._center_sample = max(0, self._center_sample - self._samples_per_view // 2)
        self.update()

    def pan_right(self) -> None:
        if not self._trace:
            return
        self._center_sample = min(
            self._trace.sample_count - 1,
            self._center_sample + self._samples_per_view // 2,
        )
        self.update()

    def wheelEvent(self, event) -> None:  # noqa: N802 - Qt callback name
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            if event.angleDelta().y() > 0:
                self.zoom_in()
            elif event.angleDelta().y() < 0:
                self.zoom_out()
            event.accept()
            return
        super().wheelEvent(event)

    def mousePressEvent(self, event) -> None:  # noqa: N802 - Qt callback name
        if event.button() == Qt.MouseButton.LeftButton and self._trace:
            nearest = self._nearest_base_at_x(event.position().x())
            if nearest is not None:
                self.set_selected_base(nearest)
                self.base_selected.emit(nearest)
                event.accept()
                return
        super().mousePressEvent(event)

    def paintEvent(self, _event) -> None:  # noqa: N802 - Qt callback name
        painter = QPainter(self)
        painter.fillRect(self.rect(), self.palette().base())
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)
        trace = self._trace
        if not trace:
            self._draw_message(painter, "选择 .ab1 文件后显示峰图")
            return
        if not trace.channels_available:
            self._draw_message(painter, "此文件没有可显示的完整 A/C/G/T 峰图")
            return
        if not trace.peak_locations_available:
            self._draw_message(painter, "此文件没有可映射到碱基的峰位置")
            return

        left, top, right, bottom = 42, 24, 12, 38
        plot = self.rect().adjusted(left, top, -right, -bottom)
        if plot.width() <= 1 or plot.height() <= 1:
            return
        start, end = self._sample_window(trace.sample_count)
        if end - start < 2:
            self._draw_message(painter, "峰图数据为空")
            return
        max_signal = max(
            1,
            max(max(trace.channels[base][start:end], default=0) for base in DNA_BASES),
        )
        painter.setPen(QPen(QColor("#9e9e9e")))
        painter.drawRect(plot)
        painter.drawText(4, top + 10, str(max_signal))
        painter.drawText(10, plot.bottom(), "0")

        for base in DNA_BASES:
            path = QPainterPath()
            signal = trace.channels[base]
            for sample in range(start, end):
                x = self._x_for_sample(sample, start, end, plot)
                y = plot.bottom() - signal[sample] / max_signal * plot.height()
                if sample == start:
                    path.moveTo(QPointF(x, y))
                else:
                    path.lineTo(QPointF(x, y))
            painter.setPen(QPen(CHANNEL_COLORS[base], 1.2))
            painter.drawPath(path)

        self._draw_base_annotations(painter, trace, start, end, plot)
        self._draw_selected_peak(painter, trace, start, end, plot)
        painter.setPen(QPen(QColor("#555555")))
        painter.drawText(
            plot.left(), self.height() - 8,
            f"样本 {start + 1:,}–{end:,} / {trace.sample_count:,}  "
            "Ctrl + 滚轮缩放；点击峰位选择碱基",
        )

    def _draw_base_annotations(self, painter, trace: TraceRecord, start: int, end: int, plot) -> None:
        low_quality = set(trace.low_quality_indices(self._quality_threshold))
        mixed = set(trace.mixed_peak_indices(self._mixed_ratio))
        for index, peak in enumerate(trace.peak_locations):
            if not start <= peak < end:
                continue
            x = self._x_for_sample(peak, start, end, plot)
            if index in low_quality:
                color = QColor("#c62828")
            elif index in mixed:
                color = QColor("#ef6c00")
            else:
                color = CHANNEL_COLORS.get(trace.bases[index], QColor("#424242"))
            painter.setPen(QPen(color))
            painter.drawText(int(x - 3), plot.top() - 7, trace.bases[index])
            if trace.quality_available:
                painter.drawText(int(x - 7), plot.bottom() + 16, str(trace.qualities[index]))

    def _draw_selected_peak(self, painter, trace: TraceRecord, start: int, end: int, plot) -> None:
        if self._selected_base is None or self._selected_base >= len(trace.peak_locations):
            return
        sample = trace.peak_locations[self._selected_base]
        if not start <= sample < end:
            return
        x = self._x_for_sample(sample, start, end, plot)
        painter.setPen(QPen(QColor("#7b1fa2"), 1.5, Qt.PenStyle.DashLine))
        painter.drawLine(int(x), plot.top(), int(x), plot.bottom())

    def _sample_window(self, sample_count: int) -> tuple[int, int]:
        width = min(self._samples_per_view, sample_count)
        start = max(0, min(self._center_sample - width // 2, sample_count - width))
        return start, start + width

    @staticmethod
    def _x_for_sample(sample: int, start: int, end: int, plot) -> float:
        return plot.left() + (sample - start) / max(1, end - start - 1) * plot.width()

    def _sample_for_base(self, index: int | None) -> int | None:
        if index is None or not self._trace or not self._trace.peak_locations_available:
            return None
        return self._trace.peak_locations[index]

    def _nearest_base_at_x(self, x: float) -> int | None:
        trace = self._trace
        if not trace or not trace.peak_locations_available:
            return None
        plot = self.rect().adjusted(42, 24, -12, -38)
        start, end = self._sample_window(trace.sample_count)
        nearest, distance = None, inf
        for index, peak in enumerate(trace.peak_locations):
            if start <= peak < end:
                candidate_x = self._x_for_sample(peak, start, end, plot)
                if abs(candidate_x - x) < distance:
                    nearest, distance = index, abs(candidate_x - x)
        return nearest

    def _draw_message(self, painter: QPainter, message: str) -> None:
        painter.setPen(QPen(QColor("#666666")))
        painter.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, message)
