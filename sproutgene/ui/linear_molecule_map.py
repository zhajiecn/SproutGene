"""Zoomable linear map. Feature hit tests use the same rectangles as painting."""

from PySide6.QtCore import QPoint, QRect, Qt, Signal
from PySide6.QtGui import QColor, QFontMetrics, QPainter, QPen
from PySide6.QtWidgets import QAbstractScrollArea, QToolTip

from .feature_table import feature_name
from .viewer_style import feature_color, label_font


class LinearMap(QAbstractScrollArea):
    selected = Signal(int, int)
    located = Signal(object)

    def __init__(self):
        super().__init__()
        self.setAccessibleName("线性分子图谱")
        self.setMouseTracking(True)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.zoom = 1
        self.length = 1
        self.ranges = ()
        self.entries = []
        self.hits = []
        self.anchor = None
        self.ends = ("5′", "3′")
        self.labels = True
        self.width_px = 1
        self.top = 74
        self.margin = 50

    def bind(self, doc, entries):
        self.length = len(doc.record)
        self.ends = ("N", "C") if doc.kind == "PROTEIN" else ("5′", "3′")
        self.entries = sorted(entries, key=lambda pair: min(pair[1]))
        self.anchor = None
        self.relayout()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.relayout()

    def x(self, pos):
        return self.margin + round(pos * self.width_px / self.length)

    def index(self, x):
        return max(0, min(self.length - 1, (x - self.margin) * self.length // self.width_px))

    def relayout(self):
        self.width_px = max(1, self.viewport().width() - 2 * self.margin) * self.zoom
        self.hits = []
        rows = []
        metrics = QFontMetrics(label_font(12, True))
        for feature, parts in self.entries:
            start = self.x(min(parts)[0])
            end = self.x(max(parts)[1])
            label = feature_name(feature)
            label_width = (
                min(235, metrics.horizontalAdvance(label) + 10, self.width_px) if self.labels else 0
            )
            left = max(
                self.margin,
                min((start + end - label_width) // 2, self.x(self.length) - label_width),
            )
            lo, hi = min(left, start - 6), max(left + label_width, end + 6)
            lane = next((i for i, last in enumerate(rows) if last + 14 < lo), len(rows))
            if lane == len(rows):
                rows.append(hi)
            else:
                rows[lane] = hi
            y = self.top + 43 + lane * (54 if self.labels else 30)
            bars = []
            for a, b in parts:
                x = self.x(a)
                w = max(2, self.x(b) - x)
                if b - a == 1:
                    bars.append(QRect(x + w // 2 - 6, y, 12, 14))
                else:
                    bars.append(QRect(x, y, w, 14))
            self.hits.append((feature, bars, QRect(left, y + 16, label_width, 21), parts))
        self.horizontalScrollBar().setRange(
            0, self.x(self.length) + self.margin - self.viewport().width()
        )
        self.horizontalScrollBar().setPageStep(self.viewport().width())
        height = self.top + 65 + len(rows) * (54 if self.labels else 30)
        self.verticalScrollBar().setRange(0, max(0, height - self.viewport().height()))
        self.verticalScrollBar().setPageStep(self.viewport().height())
        self.viewport().update()

    def reveal(self, pos, feature=None):
        for bar, value in [
            (self.horizontalScrollBar(), self.x(pos)),
            (
                self.verticalScrollBar(),
                next((rect.y() for f, _, rect, _ in self.hits if f is feature), self.top),
            ),
        ]:
            if not bar.value() <= value < bar.value() + bar.pageStep():
                bar.setValue(value - bar.pageStep() // 2)

    def origin(self):
        return QPoint(self.horizontalScrollBar().value(), self.verticalScrollBar().value())

    def hit(self, point):
        for f, bars, label, _ in self.hits:
            if label.contains(point) or any(r.contains(point) for r in bars):
                return f

    def mousePressEvent(self, event):
        if event.button() != Qt.MouseButton.LeftButton:
            return
        pt = event.position().toPoint() + self.origin()
        feature = self.hit(pt)
        if feature is not None:
            self.located.emit(feature)
        else:
            self.anchor = self.index(pt.x())
            self.selected.emit(self.anchor, self.anchor + 1)

    def mouseMoveEvent(self, event):
        pt = event.position().toPoint() + self.origin()
        if self.anchor is not None and event.buttons() & Qt.MouseButton.LeftButton:
            end = self.index(pt.x())
            self.selected.emit(min(self.anchor, end), max(self.anchor, end) + 1)
        else:
            feature = self.hit(pt)
            if feature is not None:
                QToolTip.showText(event.globalPosition().toPoint(), feature_name(feature), self)
            else:
                QToolTip.hideText()

    def mouseReleaseEvent(self, event):
        self.anchor = None

    def paintEvent(self, event):
        p = QPainter(self.viewport())
        try:
            p.fillRect(self.viewport().rect(), self.palette().base())
            p.translate(-self.origin())
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            ink = self.palette().text().color()
            accent = QColor("#268ABA")
            center = Qt.AlignmentFlag.AlignCenter
            y = self.top
            p.setPen(QPen(accent, 4))
            p.drawLine(self.x(0), y, self.x(self.length), y)
            p.setPen(ink)
            p.setFont(label_font(13, True))
            for i, offset in enumerate((self.x(0) - 42, self.x(self.length) + 6)):
                p.drawText(QRect(offset, y - 14, 36, 28), center, self.ends[i])
            count = min(self.length - 1, max(1, self.width_px // 105))
            p.setFont(label_font(11))
            for j in range(count + 1):
                pos = round(j * (self.length - 1) / max(count, 1))
                x = (self.x(pos) + self.x(pos + 1)) // 2
                p.drawLine(x, y - 11, x, y - 4)
                p.drawText(QRect(x - 46, y - 38, 92, 21), center, f"{pos + 1:,}")
            for a, b in self.ranges:
                x = self.x(a)
                p.fillRect(
                    x,
                    y - 18,
                    max(3, self.x(b) - x),
                    self.viewport().height() + self.origin().y(),
                    QColor(44, 149, 220, 50),
                )
                p.fillRect(x, y - 4, max(3, self.x(b) - x), 8, accent)
            p.setFont(label_font(12, True))
            for feature, bars, label, parts in self.hits:
                if (
                    label.bottom() < self.origin().y()
                    or label.top() > self.origin().y() + self.viewport().height() + 22
                ):
                    continue
                color = QColor(feature_color(feature))
                p.setPen(
                    QPen(
                        accent if parts == self.ranges else color.darker(130),
                        2 if parts == self.ranges else 1,
                    )
                )
                p.setBrush(color)
                if len(bars) > 1:
                    p.drawLine(
                        min(r.left() for r in bars),
                        bars[0].center().y(),
                        max(r.right() for r in bars),
                        bars[0].center().y(),
                    )
                for rect, (a, b) in zip(bars, parts):
                    if b - a == 1:
                        p.drawEllipse(rect)
                    else:
                        p.drawRoundedRect(rect, 4, 4)
                if self.labels:
                    p.setPen(ink)
                    p.drawText(
                        label,
                        center,
                        p.fontMetrics().elidedText(
                            feature_name(feature), Qt.TextElideMode.ElideRight, label.width()
                        ),
                    )
            if not self.hits:
                p.setPen(ink)
                p.drawText(
                    QRect(self.origin().x(), y + 48, self.viewport().width(), 28),
                    center,
                    "无可定位注释，可直接在刻度轴上拖动选区",
                )
        finally:
            p.end()
