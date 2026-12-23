"""Read-only result grid. Column preferences are independent of the document."""
from PySide6.QtCore import QEvent, QItemSelectionModel, Qt, Signal
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import QHeaderView, QMenu, QTableWidget

from sproutgene.utils.settings import _settings


class PrimerResultTable(QTableWidget):
    copy_requested = Signal()
    HEADERS = ("#", "正向引物", "反向引物", "产物", "Tm(F/R)", "GC%(F/R)", "评分")
    WIDTHS = (44, 240, 240, 88, 128, 128, 72)
    WIDTH_KEY = "primerDesign/results/widths/v1"

    def __init__(self, parent=None):
        super().__init__(0, len(self.HEADERS), parent)
        self.setAccessibleName("候选结果")
        self.setHorizontalHeaderLabels(self.HEADERS)
        self.setEditTriggers(self.EditTrigger.NoEditTriggers)
        self.setSelectionBehavior(self.SelectionBehavior.SelectRows)
        self.setSelectionMode(self.SelectionMode.ExtendedSelection)
        self.setWordWrap(False)
        self.setHorizontalScrollMode(self.ScrollMode.ScrollPerPixel)
        self.verticalHeader().hide()
        header = self.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        header.setStretchLastSection(False)
        header.setMinimumSectionSize(32)
        header.setMaximumSectionSize(4096)
        header.setToolTip("拖动分隔线调整列宽，双击适应内容，右键查看更多选项")
        self.width_menu = QMenu(self)
        self.width_menu.addAction("全部适应内容", self.fit_columns)
        self.width_menu.addAction("恢复默认列宽", self.reset_widths)
        header.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        header.customContextMenuRequested.connect(
            lambda pos: self.width_menu.popup(header.mapToGlobal(pos)))
        stored = _settings().value(self.WIDTH_KEY)
        if isinstance(stored, list) and len(stored) == len(self.WIDTHS) and all(
                str(w).isascii() and str(w).isdigit() and len(str(w)) <= 4
                and 32 <= int(w) <= 4096 for w in stored):
            self._apply_widths(map(int, stored))
        else:
            self.reset_widths()
        header.sectionResized.connect(self._remember_widths)

    def _apply_widths(self, widths):
        self._applying_widths = True
        try:
            for column, width in enumerate(widths):
                self.setColumnWidth(column, width)
        finally:
            self._applying_widths = False

    def _remember_widths(self):
        if not self._applying_widths:
            _settings().setValue(self.WIDTH_KEY,
                                 [self.columnWidth(i) for i in range(self.columnCount())])

    def reset_widths(self):
        header = self.horizontalHeader()
        self._apply_widths(max(w, header.sectionSizeHint(i) + 8)
                           for i, w in enumerate(self.WIDTHS))
        _settings().remove(self.WIDTH_KEY)

    def fit_columns(self):
        self._apply_widths(max(self.horizontalHeader().sectionSizeHint(i),
                               self.sizeHintForColumn(i)) + 12
                           for i in range(self.columnCount()))
        self._remember_widths()

    def selected_rows(self):
        return tuple(sorted(index.row() for index in self.selectionModel().selectedRows()))

    def event(self, event):
        if (event.type() == QEvent.Type.ShortcutOverride
                and event.matches(QKeySequence.StandardKey.Copy)):
            event.accept()
            return True
        return super().event(event)

    def keyPressEvent(self, event):
        if event.matches(QKeySequence.StandardKey.Copy):
            self.copy_requested.emit()
            event.accept()
            return
        super().keyPressEvent(event)

    def context_cell(self, pos):
        index = self.indexAt(pos)
        if index.isValid() and not self.selectionModel().isRowSelected(index.row()):
            flags = QItemSelectionModel.SelectionFlag
            self.selectionModel().setCurrentIndex(index, flags.ClearAndSelect | flags.Rows)
        return index


class FlankResultTable(PrimerResultTable):
    HEADERS = PrimerResultTable.HEADERS + ("正向位置", "反向位置", "间隔 F/R (bp)", "母分子模拟", "空载体")
    WIDTHS = PrimerResultTable.WIDTHS + (135, 135, 118, 162, 114)
    WIDTH_KEY = "primerDesign/flanking/widths/v1"
