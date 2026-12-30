"""Document-free workspace. All document actions use the main window's open path."""
from pathlib import Path
from PySide6.QtCore import Signal, Qt
from PySide6.QtGui import QPainter, QPen, QColor
from PySide6.QtWidgets import QWidget, QLabel, QPushButton, QVBoxLayout, QHBoxLayout


def recent_label(path, paths):
    parts = Path(path).parts
    for width in range(1, len(parts) + 1):
        if sum(Path(p).parts[-width:] == parts[-width:] for p in paths) == 1:
            return str(Path(*parts[-width:]))
    return path


class Mark(QWidget):
    def __init__(self):
        super().__init__()
        self.setFixedSize(60, 60)

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        for start, span, color in ((15, 108, "#08977d"), (134, 71, "#e39a34"),
                                   (216, 95, "#4686be"), (322, 42, "#36b897")):
            painter.setPen(QPen(QColor(color), 8, Qt.PenStyle.SolidLine, Qt.PenCapStyle.FlatCap))
            painter.drawArc(5, 5, 50, 50, start * 16, span * 16)


class Welcome(QWidget):
    open_recent = Signal(str)

    def __init__(self):
        super().__init__()
        self.setObjectName("welcome")
        panel = QWidget()
        panel.setMaximumWidth(660)
        stack = QVBoxLayout(panel)
        stack.setSpacing(14)
        heading = QHBoxLayout()
        heading.addWidget(Mark())
        heading.addSpacing(12)
        name = QLabel("SproutGene")
        name.setObjectName("appName")
        heading.addWidget(name, 1)
        stack.addLayout(heading)
        stack.addSpacing(8)
        actions = QHBoxLayout()
        self.open = QPushButton("打开文件…")
        self.open.setObjectName("primaryAction")
        self.example = QPushButton("打开 DNA 示例副本…")
        self.new = QPushButton("新建 RNA-FISH 工作区")
        for button in (self.open, self.example, self.new):
            actions.addWidget(button)
        stack.addLayout(actions)
        views = QHBoxLayout()
        self.views = {}
        for kind, title in (("RNA", "RNA 视图"), ("PROTEIN", "蛋白质视图")):
            self.views[kind] = QPushButton(title)
            views.addWidget(self.views[kind])
        stack.addLayout(views)
        stack.addSpacing(16)
        stack.addWidget(QLabel("最近打开"))
        self.recent = QVBoxLayout()
        self.recent.setSpacing(3)
        stack.addLayout(self.recent)
        outer = QHBoxLayout(self)
        outer.setContentsMargins(32, 32, 32, 32)
        outer.addWidget(panel, 1, Qt.AlignmentFlag.AlignVCenter)

    def refresh(self, paths):
        while self.recent.count():
            item = self.recent.takeAt(0).widget()
            item.hide()
            item.deleteLater()
        if not paths:
            self.recent.addWidget(QLabel("支持 GenBank、FASTA、.dna 和 .sgene 文件，也可以拖入文件打开。"))
        for path in paths:
            button = QPushButton(recent_label(path, paths).replace("&", "&&"))
            button.setObjectName("recentFile")
            button.setToolTip(path)
            button.clicked.connect(lambda checked=False, file=path: self.open_recent.emit(file))
            self.recent.addWidget(button)
