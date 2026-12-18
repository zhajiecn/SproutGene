"""操作历史面板：以完整快照刷新，避开 Cocoa 增量插入的旧行缓存。"""
from datetime import datetime

from PySide6.QtCore import QAbstractListModel, QModelIndex, Qt, Signal
from PySide6.QtWidgets import (
    QDockWidget, QWidget, QVBoxLayout, QListView, QPushButton, QHBoxLayout,
)


class HistoryLogModel(QAbstractListModel):
    """最多 100 条只读日志；全量 reset 避免旧 AX 行引用随头部插入偏移。"""
    def __init__(self, parent=None):
        super().__init__(parent)
        self._entries = ()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self._entries)

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid() or not 0 <= index.row() < len(self._entries):
            return None
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.ToolTipRole):
            return self._entries[index.row()]
        return None

    def set_entries(self, entries):
        snapshot = tuple(entries)
        if snapshot == self._entries:
            return
        self.beginResetModel()
        self._entries = snapshot
        self.endResetModel()


class HistoryPanel(QDockWidget):
    """操作历史停靠面板（查看日志；仍不等同可恢复的项目版本历史）。"""
    history_jumped = Signal(int)

    def __init__(self, parent=None):
        super().__init__("操作历史", parent)
        self.setAllowedAreas(Qt.DockWidgetArea.RightDockWidgetArea | Qt.DockWidgetArea.LeftDockWidgetArea)
        self.setMinimumWidth(180)
        self._history: list[str] = []
        container = QWidget()
        layout = QVBoxLayout()
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)
        self._model = HistoryLogModel(self)
        self._list = QListView()
        self._list.setModel(self._model)
        self._list.doubleClicked.connect(self._on_item_double_clicked)
        layout.addWidget(self._list, 1)
        btn_layout = QHBoxLayout()
        clear_btn = QPushButton("清空")
        clear_btn.clicked.connect(self.clear)
        btn_layout.addWidget(clear_btn)
        layout.addLayout(btn_layout)
        container.setLayout(layout)
        self.setWidget(container)

    def add_entry(self, action: str):
        timestamp = datetime.now().strftime("%H:%M:%S")
        self._history.append(f"[{timestamp}] {action}")
        self._history = self._history[-100:]
        self._model.set_entries(reversed(self._history))

    def clear(self):
        self._history.clear()
        self._model.set_entries(())

    def _on_item_double_clicked(self, index: QModelIndex):
        if index.isValid():
            self.history_jumped.emit(index.row())
