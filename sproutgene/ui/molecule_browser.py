"""Read-only molecule pages. One renderer per window, state per document."""

from Bio.SeqFeature import ExactPosition
from PySide6.QtCore import QRect, Qt, Signal
from PySide6.QtGui import QColor, QFontMetrics, QKeySequence, QPainter
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QApplication,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from .molecule_annotation import RESIDUE_COLORS, GROUPS
from .feature_table import FeatureBrowser, feature_name
from .linear_molecule_map import LinearMap
from .sequence_navigation import SequenceOverview
from .viewer_style import feature_color, mono_font


def intervals(feature, length):
    parts = getattr(feature.location, "parts", ())
    if not parts or any(
        p.ref
        or type(p.start) is not ExactPosition
        or type(p.end) is not ExactPosition
        or not 0 <= p.start < p.end <= length
        for p in parts
    ):
        return ()
    return tuple((int(p.start), int(p.end)) for p in parts)


class LetterView(QAbstractScrollArea):
    """Fixed-width virtual rows. Coordinates are zero-based offsets, not pixels."""

    selected = Signal(int, int)
    visible = Signal(int, int)
    left = 78

    def __init__(self):
        super().__init__()
        self.residue_colors = False
        self.text = ""
        self.ranges = ()
        self.tracks = []
        self.anchor = None
        self.columns = self.lines = 1
        self.size = 15
        self.setAccessibleName("只读序列")
        self.viewport().setCursor(Qt.CursorShape.IBeamCursor)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.verticalScrollBar().valueChanged.connect(self.refresh)
        self.reflow()

    def refresh(self):
        first = self.first()
        self.visible.emit(first, min(len(self.text), first + self.columns * self.lines))
        self.viewport().update()

    def first(self):
        return self.verticalScrollBar().value() * self.columns

    def reveal(self, pos):
        if not self.first() <= pos < self.first() + self.lines * self.columns:
            self.verticalScrollBar().setValue(pos // self.columns)

    def reflow(self):
        first = self.first()
        fm = QFontMetrics(mono_font(self.size))
        self.dx, self.dy = fm.horizontalAdvance("W") + 3, fm.height() + 21
        cells = max(1, (self.viewport().width() - self.left - 50) // self.dx)
        self.columns = cells if cells < 10 else cells // 10 * 10
        self.lines = max(1, self.viewport().height() // self.dy)
        count = (len(self.text) + self.columns - 1) // self.columns
        bar = self.verticalScrollBar()
        bar.setRange(0, max(0, count - self.lines))
        bar.setPageStep(self.lines)
        bar.setValue(first // self.columns)
        self.refresh()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.reflow()

    def offset(self, point):
        col = max(0, min(self.columns - 1, (point.x() - self.left) // self.dx))
        row = max(0, point.y() // self.dy)
        return min(len(self.text) - 1, self.first() + row * self.columns + col)

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton and self.text:
            self.anchor = self.offset(event.position().toPoint())
            self.selected.emit(self.anchor, self.anchor + 1)

    def mouseMoveEvent(self, event):
        if self.anchor is not None and event.buttons() & Qt.MouseButton.LeftButton:
            bar = self.verticalScrollBar()
            if event.position().toPoint().y() < 0:
                bar.setValue(bar.value() - 1)
            elif event.position().toPoint().y() >= self.viewport().height():
                bar.setValue(bar.value() + 1)
            pos = self.offset(event.position().toPoint())
            self.selected.emit(min(pos, self.anchor), max(pos, self.anchor) + 1)

    def mouseReleaseEvent(self, event):
        self.anchor = None

    def paintEvent(self, event):
        p = QPainter(self.viewport())
        try:
            p.fillRect(self.viewport().rect(), self.palette().base())
            for row in range(self.lines + 1):
                a = self.first() + row * self.columns
                if a >= len(self.text):
                    break
                b = min(a + self.columns, len(self.text))
                y = row * self.dy
                p.setFont(mono_font(11))
                p.setPen(self.palette().placeholderText().color())
                p.drawText(
                    QRect(0, y, self.left - 14, self.dy),
                    Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                    str(a + 1),
                )
                for start, end, color in self.tracks:
                    if start < b and end > a:
                        lo, hi = max(a, start) - a, min(b, end) - a
                        p.fillRect(self.left + lo * self.dx, y + 3, (hi - lo) * self.dx, 5, color)
                p.setFont(mono_font(self.size))
                for j in range(a, b):
                    rect = QRect(self.left + (j - a) * self.dx, y + 10, self.dx, self.dy - 16)
                    selected = any(start <= j < end for start, end in self.ranges)
                    ch = self.text[j]
                    fill = RESIDUE_COLORS.get(ch.upper()) if self.residue_colors else None
                    if selected:
                        p.fillRect(rect, QColor("#156590"))
                    elif fill:
                        p.fillRect(rect, QColor(fill))
                    p.setPen(
                        QColor("white")
                        if selected
                        else QColor("#142533") if fill
                        else QColor("#DD6A36")
                        if ch == "*"
                        else self.palette().text().color()
                    )
                    p.drawText(rect, Qt.AlignmentFlag.AlignCenter, ch)
        finally:
            p.end()


class MoleculeBrowser(QWidget):
    changed = Signal()

    def __init__(self):
        super().__init__()
        self.doc = None
        self.ranges = ()
        self.feature = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 4, 6, 6)
        self.tabs = QTabWidget()
        self.tabs.setObjectName("views")
        self.tabs.tabBar().setObjectName("viewTabs")
        self.info = FeatureBrowser(QTextEdit(readOnly=True))
        self.info.model.range_resolver = intervals
        self.tabs.addTab(self.info, "序列信息")
        seq = QWidget()
        box = QVBoxLayout(seq)
        self.letters = LetterView()
        self.overview = SequenceOverview()
        legend = QHBoxLayout()
        self.palette_toggle = QPushButton("残基配色")
        self.palette_toggle.setCheckable(True)
        self.palette_toggle.toggled.connect(self.toggle_colors)
        legend.addWidget(self.palette_toggle)
        self.legend = QLabel("　".join(
            f'<span style="background:{color};color:#142533"> {label} </span>'
            for label, letters, color in GROUPS))
        self.legend.setToolTip("\n".join(f"{label}  {letters}" for label,letters,_ in GROUPS))
        legend.addWidget(self.legend)
        legend.addStretch()
        box.addLayout(legend)
        box.addWidget(self.letters, 1)
        box.addWidget(self.overview)
        self.tabs.addTab(seq, "序列视图")
        self.map = LinearMap()
        self.tabs.addTab(self.map, "线性图谱")
        self.map.located.connect(lambda f: self.locate(f, 2))
        self.map.selected.connect(self.from_map)
        self.title = QLabel()
        self.title.setTextFormat(Qt.TextFormat.PlainText)
        self.title.setWordWrap(True)
        self.title.setObjectName("documentSummary")
        layout.addWidget(self.title)
        layout.addWidget(self.tabs, 1)
        controls = QHBoxLayout()
        self.summary = QLabel()
        self.summary.setTextFormat(Qt.TextFormat.PlainText)
        self.summary.setWordWrap(True)
        controls.addWidget(self.summary, 1)
        self.pos = QSpinBox()
        self.pos.setAccessibleName("定位到序列位置")
        controls.addWidget(self.pos)
        self.labels = QPushButton("图谱标签")
        self.labels.setCheckable(True)
        self.labels.setChecked(True)
        self.labels.toggled.connect(self.toggle_labels)
        controls.addWidget(self.labels)
        self.labels.hide()
        self.copy_button = QPushButton("复制选区")
        for btn, fn in [
            (QPushButton("定位"), self.jump),
            (QPushButton("−"), lambda: self.zoom(-1)),
            (QPushButton("＋"), lambda: self.zoom(1)),
            (self.copy_button, self.copy),
        ]:
            btn.clicked.connect(fn)
            controls.addWidget(btn)
        layout.addLayout(controls)
        self.overview.navigate_requested.connect(self.letters.reveal)
        self.letters.visible.connect(self.overview.set_viewport)
        self.letters.visible.connect(lambda *_: self.changed.emit())
        self.letters.selected.connect(lambda a, b: self.select(((a, b),)))
        self.info.locate.connect(self.locate)
        self.info.table.clicked.connect(lambda _: self.locate(self.info.current_feature(), 0))
        self.tabs.currentChanged.connect(self.tab_changed)

    def bind(self, doc, state):
        self.doc = doc
        self.ranges = ()
        self.feature = None
        if doc is None:
            self.info.set_document(None)
            self.letters.text = ""
            self.letters.tracks = []
            self.map.entries.clear()
            self.map.hits.clear()
            self.overview.set_data(0, [], [])
            self.feature = None
            return
        rec = doc.record
        self.palette_toggle.setVisible(doc.kind=="PROTEIN")
        self.palette_toggle.setChecked(doc.kind=="PROTEIN" and state.get("colors",True))
        self.toggle_colors(self.palette_toggle.isChecked())
        text = str(rec.seq)
        n = len(text)
        self.pos.setRange(1, n)
        self.pos.setValue(1)
        unit = doc.unit if "*" not in text else "字符"
        name = str(rec.id)[:100]
        desc = f"{n:,} {unit}"
        stops = [str(i + 1) for i, x in enumerate(text) if x == "*"]
        if stops:
            desc += f"  /  {n - len(stops):,} aa    终止符位置 {', '.join(stops[:6])}" + (
                "…" if len(stops) > 6 else ""
            )
        ends = "N → C" if doc.kind == "PROTEIN" else "5′ → 3′"
        self.title.setText(
            f"{name}     {doc.label}    {desc}     {ends}     "
            + ("可编辑" if doc.editable else "只读")
            + ("    临时预览，关闭后不会恢复" if not doc.digest and not doc.editable else "")
            + (f"    {sum('sg_review' in f.qualifiers for f in rec.features)} 条注释待核对"
               if any("sg_review" in f.qualifiers for f in rec.features) else "")
        )
        self.info.model.titles = (
            "名称",
            "类型",
            f"位置（{unit}）",
            f"长度（{unit}）",
            "方向",
            "颜色",
        )
        self.info.table.setColumnHidden(4, doc.kind == "PROTEIN")
        self.info.set_document(rec, name)
        self.info.title.setText(f"{doc.label}    {desc}    {len(rec.features)} 个特征")
        self.info.details.setPlainText(
            f"{rec.description}\n类型依据  {doc.source}\n"
            f"原始类型  {rec.annotations.get('molecule_type', '未声明')}\n"
            + ("终止符位置  " + ", ".join(stops) if stops else "")
        )
        if not rec.features:
            self.info.source.setChecked(True)
        valid = [f for f in rec.features if intervals(f, n)]
        self.overview.set_data(n, valid, [])
        self.tabs.setTabText(2, doc.label + "图谱")
        self.map.zoom = state.get("scale", 1)
        self.labels.setChecked(state.get("labels", True))
        self.map.bind(doc, [(f, intervals(f, n)) for f in valid])
        self.letters.text = text
        self.letters.anchor = None
        self.letters.tracks = [
            (a, b, QColor(feature_color(f))) for f in valid for a, b in intervals(f, n)
        ]
        self.letters.size = state.get("size", 15)
        self.tabs.setCurrentIndex(state.get("tab", 1))
        self.letters.reflow()
        self.letters.verticalScrollBar().setValue(state.get("first", 0) // self.letters.columns)
        index = state.get("feature", -1)
        self.select(
            tuple(tuple(r) for r in state.get("ranges", ())),
            rec.features[index] if 0 <= index < len(rec.features) else None,
        )

        self.map.horizontalScrollBar().setValue(state.get("map_x", 0))
        self.map.verticalScrollBar().setValue(state.get("map_y", 0))

    def snapshot(self):
        idx = next((i for i, f in enumerate(self.doc.record.features) if f is self.feature), -1)
        return dict(
            colors=self.letters.residue_colors,
            size=self.letters.size,
            first=self.letters.first(),
            tab=self.tabs.currentIndex(),
            ranges=self.ranges,
            feature=idx,
            scale=self.map.zoom,
            labels=self.map.labels,
            map_x=self.map.origin().x(),
            map_y=self.map.origin().y(),
        )

    def toggle_colors(self,enabled):
        self.letters.residue_colors=enabled
        self.legend.setVisible(enabled)
        self.letters.viewport().update()
        self.changed.emit()

    def toggle_labels(self, enabled):
        self.map.labels = enabled
        self.map.relayout()
        self.changed.emit()

    def from_map(self, a, b):
        self.select(((a, b),))
        self.letters.reveal(a)

    def keyPressEvent(self, event):
        # Native menu shortcuts can be delivered directly to the focused canvas.
        if event.matches(QKeySequence.StandardKey.SelectAll):
            self.select(((0, len(self.letters.text)),))
        elif event.matches(QKeySequence.StandardKey.Copy):
            self.copy()
        elif event.matches(QKeySequence.StandardKey.ZoomIn):
            self.zoom(1)
        elif event.matches(QKeySequence.StandardKey.ZoomOut):
            self.zoom(-1)
        else:
            super().keyPressEvent(event)
            return
        event.accept()

    def jump(self):
        i = self.pos.value() - 1
        self.tabs.setCurrentIndex(1)
        self.select(((i, i + 1),))
        self.letters.reveal(i)

    def zoom(self, delta):
        if self.tabs.currentIndex() == 2:
            self.map.zoom = min(16, max(1, self.map.zoom * 2 if delta > 0 else self.map.zoom // 2))
            self.map.relayout()
            if self.ranges:
                self.map.reveal(self.ranges[0][0], self.feature)
            self.changed.emit()
            return
        self.tabs.setCurrentIndex(1)
        self.letters.size = min(28, max(10, self.letters.size + delta))
        self.letters.reflow()

    def tab_changed(self, index):
        self.labels.setVisible(index == 2)
        if index == 2 and self.ranges:
            self.map.reveal(self.ranges[0][0], self.feature)
        if index == 1 and self.ranges:
            self.letters.reveal(self.ranges[0][0])
        self.changed.emit()

    def locate(self, feature, tab):
        if feature is None:
            return
        ranges = intervals(feature, len(self.letters.text))
        self.select(ranges, feature)
        if not ranges:
            self.summary.setText("该特征缺少可靠的本地坐标，无法定位。")
            return
        self.tabs.setCurrentIndex(tab)
        self.letters.reveal(ranges[0][0])

    def select(self, ranges, feature=None):
        self.feature = feature
        self.ranges = self.letters.ranges = ranges
        self.map.ranges = ranges
        self.map.viewport().update()
        if ranges and feature is not None:
            self.map.reveal(ranges[0][0], feature)
        self.letters.viewport().update()
        self.info.select_feature(feature)
        self.overview.set_ranges(ranges)
        self.copy_button.setEnabled(bool(ranges))
        if ranges:
            parts = ", ".join(f"{a + 1:,}–{b:,}" for a, b in ranges[:4])
            if len(ranges) > 4:
                parts += "…"
            length = sum(b - a for a, b in ranges)
            stars = sum(self.letters.text.count("*", a, b) for a, b in ranges)
            count = (
                f"{length:,} {self.doc.unit}"
                if not stars
                else f"{length} 字符 / {length - stars} aa"
            )
            names = [
                feature_name(f)
                for f in self.doc.record.features
                if any(
                    x < b and y > a
                    for x, y in intervals(f, len(self.letters.text))
                    for a, b in ranges
                )
            ]
            self.summary.setText(f"{parts}    {count}    " + "、".join(names[:3])[:80])
        else:
            self.summary.setText("拖动选择序列，或从特征表定位")
        self.changed.emit()

    def copy(self):
        if self.ranges:
            QApplication.clipboard().setText(
                "".join(self.letters.text[a:b] for a, b in self.ranges)
            )
