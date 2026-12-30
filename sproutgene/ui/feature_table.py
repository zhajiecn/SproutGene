"""Read-only feature browser. Row identity always comes from the source model."""
from PySide6.QtCore import (Qt, QAbstractTableModel, QModelIndex, QSortFilterProxyModel,
                            Signal, QEvent)
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QTableView,
                               QHeaderView, QLabel, QLineEdit, QPushButton, QAbstractItemView)
from sproutgene.ui.viewer_style import feature_color


def feature_name(feature):
    for key in ("label", "gene", "product", "name"):
        value = feature.qualifiers.get(key)
        if isinstance(value, (list, tuple)) and value:
            value = value[0]
        if value:
            return str(value)
    return "未命名特征"


def coordinates(feature):
    return ", ".join(f"{int(p.start)+1:,}–{int(p.end):,}" for p in feature.location.parts)


def direction(feature):
    return {1: "+", -1: "−"}.get(feature.location.strand, "·")


class FeatureModel(QAbstractTableModel):
    titles = ("名称", "类型", "位置（bp）", "长度（bp）", "方向", "颜色")
    sort_role = Qt.ItemDataRole.UserRole + 1

    def __init__(self, parent):
        super().__init__(parent)
        self.features = ()
        self.rows = ()
        self.range_resolver = None
        self.query = ""

    def set_query(self, text):
        query = text.strip().casefold()
        if query == self.query:
            return
        # Cocoa's accessible table can retain stale cell IDs across incremental
        # proxy row removals/insertions. Publish a reset, keeping AX enabled.
        self.beginResetModel()
        self.query = query
        self.endResetModel()

    def reset_features(self, features):
        def row(f):
            name = feature_name(f)
            if self.range_resolver and "sg_review" in f.qualifiers:
                name += "（待核对）"
            if self.range_resolver and not self.range_resolver(f, self.sequence_length):
                return (name, f.type, "坐标不确定", None, "—", feature_color(f))
            return (name, f.type, coordinates(f), len(f), direction(f), feature_color(f))

        rows = [row(f) for f in features]
        self.beginResetModel()
        self.features = tuple(features)
        self.rows = rows
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.titles)

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):
        if role == Qt.ItemDataRole.DisplayRole and orientation == Qt.Orientation.Horizontal:
            return self.titles[section]
        return None

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid():
            return None
        row, col = index.row(), index.column()
        value = self.rows[row][col]
        if value is None:
            return -1 if role == self.sort_role else "—" if role == Qt.ItemDataRole.DisplayRole else None
        if role == self.sort_role:
            if col == 2 and self.rows[row][3] is None:
                return -1
            return int(self.features[row].location.parts[0].start) if col == 2 else value
        if role == Qt.ItemDataRole.DecorationRole and col == 5:
            return QColor(value)
        if role == Qt.ItemDataRole.TextAlignmentRole and col in (3, 4):
            return Qt.AlignmentFlag.AlignCenter
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.ToolTipRole):
            return f"{value:,}" if col == 3 else value
        return None


class FeatureProxy(QSortFilterProxyModel):
    def filterAcceptsRow(self, row, parent):
        model = self.sourceModel()
        if not model.query:
            return True
        name, kind = model.rows[row][:2]
        return model.query in name.casefold() or model.query in kind.casefold()


class FeatureBrowser(QWidget):
    locate = Signal(object, int)

    def __init__(self, details):
        super().__init__()
        self._record = None
        self._selected = None
        self.details = details
        self.title = QLabel()
        self.title.setTextFormat(Qt.TextFormat.PlainText)
        self.title.setObjectName("documentSummary")
        self.title.setWordWrap(True)
        self.search = QLineEdit()
        self.search.setClearButtonEnabled(True)
        self.search.setPlaceholderText("按名称或类型查找特征")
        self.search.setAccessibleName("查找特征")
        self.count = QLabel()
        self.table = QTableView()
        self.table.setAccessibleName("文档特征")
        self.model = FeatureModel(self)
        self.proxy = FeatureProxy(self)
        self.proxy.setSourceModel(self.model)
        self.proxy.setSortRole(self.model.sort_role)
        self.table.setModel(self.proxy)
        self.table.setSortingEnabled(True)
        self.table.sortByColumn(-1, Qt.SortOrder.AscendingOrder)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setShowGrid(False)
        self.table.setAlternatingRowColors(True)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(32)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setMinimumSectionSize(64)
        for col, width in enumerate((0, 155, 240, 120, 80, 110)):
            if col:
                self.table.setColumnWidth(col, width)
        self.sequence = QPushButton("查看序列")
        self.map = QPushButton("在图谱中查看")
        self.source = QPushButton("来源与详细记录")
        self.source.setCheckable(True)
        self.source.toggled.connect(details.setVisible)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(10)
        layout.addWidget(self.title)
        bar = QHBoxLayout()
        for widget in (self.search, self.count, self.sequence, self.map, self.source):
            bar.addWidget(widget)
        layout.addLayout(bar)
        layout.addWidget(self.table, 3)
        layout.addWidget(details, 1)
        self.search.textChanged.connect(self._filter)
        self.search.returnPressed.connect(self._first_result)
        self.table.selectionModel().selectionChanged.connect(self._update_buttons)
        self.table.activated.connect(lambda _: self._request(1))
        self.sequence.clicked.connect(lambda: self._request(1))
        self.map.clicked.connect(lambda: self._request(2))
        self.table.installEventFilter(self)
        self.search.installEventFilter(self)
        self.set_document(None)

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Type.KeyPress:
            if event.key() == Qt.Key.Key_Escape:
                self.search.clear()
                self.search.setFocus()
                return True
            if obj is self.table and event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                self._request(1)
                return True
        return super().eventFilter(obj, event)

    def set_document(self, record, name=""):
        if record is not self._record:
            self._selected = None
            self.search.clear()
            self.source.setChecked(False)
        self._record = record
        for widget in (self.title, self.search, self.count, self.sequence, self.map,
                       self.source, self.table):
            widget.setVisible(record is not None)
        self.details.setVisible(record is None or self.source.isChecked())
        if record is not None:
            meta = record.annotations
            self.title.setText(f"{name}     ·     {len(record):,} bp     ·     "
                               f"{meta.get('molecule_type', '—')}     ·     "
                               f"{meta.get('topology', '—')}")
        self.model.sequence_length = len(record) if record is not None else 0
        self.model.reset_features(record.features if record is not None else ())
        self._filter(self.search.text())

    def _filter(self, text):
        self.model.set_query(text)
        self.count.setText(f"{self.proxy.rowCount()} / {self.model.rowCount()} 个特征")
        self.select_feature(self._selected)

    def select_feature(self, feature):
        self._selected = feature
        row = next((i for i, f in enumerate(self.model.features) if f is feature), -1)
        index = self.proxy.mapFromSource(self.model.index(row, 0))
        if index.isValid():
            self.table.selectRow(index.row())
            self.table.scrollTo(index)
        else:
            self.table.clearSelection()
            self.table.setCurrentIndex(QModelIndex())
        self._update_buttons()

    def current_feature(self):
        rows = self.table.selectionModel().selectedRows()
        if rows:
            index = self.proxy.mapToSource(rows[0])
            if index.isValid():
                return self.model.features[index.row()]
        return None

    def _update_buttons(self):
        enabled = self.current_feature() is not None
        self.sequence.setEnabled(enabled)
        self.map.setEnabled(enabled)

    def _first_result(self):
        if self.proxy.rowCount():
            self.table.selectRow(0)
            self._request(1)

    def _request(self, tab):
        feature = self.current_feature()
        if feature is not None:
            self.locate.emit(feature, tab)
