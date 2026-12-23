"""酶分析面板 — 停靠面板：酶列表 + 搜索 + 片段计算 + 末端类型

Phase 2 Weeks 10-11: 限制酶消化模拟
"""
from PySide6.QtWidgets import (
    QDockWidget, QWidget, QVBoxLayout, QHBoxLayout,
    QLineEdit, QPushButton, QCheckBox, QScrollArea,
    QLabel, QTableWidget, QTableWidgetItem, QHeaderView,
    QMessageBox, QComboBox, QInputDialog,
)
from PySide6.QtGui import QFont, QColor
from PySide6.QtCore import Qt, Signal, QAbstractListModel, QModelIndex

from sproutgene.core.enzymes import COMMON_ENZYMES, digest_sequence, Fragment
from sproutgene.core.enzyme_groups import (
    BUILTIN_GROUPS, FILTER_MODES, EnzymeGroup, matches_filter, validate_library,
)
from sproutgene.utils import settings


END_COLORS = {
    "5' overhang": QColor("#d4edda"),
    "3' overhang": QColor("#d1ecf1"),
    "blunt": QColor("#f8f9fa"),
}


class EnzymeGroupListModel(QAbstractListModel):
    """Reset named entries atomically; avoid Cocoa's stale remove-row AX cache."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._entries = ()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self._entries)

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid() or not 0 <= index.row() < len(self._entries):
            return None
        label, key = self._entries[index.row()]
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.ToolTipRole):
            return label
        if role == Qt.ItemDataRole.UserRole:
            return key
        return None

    def set_entries(self, entries):
        entries = tuple(entries)
        if entries != self._entries:
            self.beginResetModel()
            self._entries = entries
            self.endResetModel()


class EnzymePanel(QDockWidget):
    """酶分析停靠面板 — Phase 2 增强版"""

    enzyme_selection_changed = Signal(list)
    digest_requested = Signal(list)
    ligation_requested = Signal(dict)  # legacy result signal
    assembly_requested = Signal(object)  # selected physical digest fragments
    gel_requested = Signal(bool)  # True = all fragments; False = checked fragments

    def __init__(self, parent=None):
        super().__init__("酶分析", parent)

        self.setAllowedAreas(
            Qt.DockWidgetArea.LeftDockWidgetArea
            | Qt.DockWidgetArea.RightDockWidgetArea
        )
        self.setMinimumWidth(280)

        self._enzyme_data: dict[str, list[int]] = {}
        self._checkboxes: dict[str, QCheckBox] = {}
        self._seq_length: int = 0
        self._seq: str = ""
        self._circular: bool = True
        self._fragments: list[Fragment] = []  # 当前酶切产物
        self._groups = settings.get_enzyme_groups()
        preferences = settings.get_enzyme_panel_preferences()
        self._filter_mode = preferences["filter_mode"]
        self._selection_override = None  # None retains legacy per-document automatic selection.
        self._active_group = ""

        self._setup_ui()
        self._refresh_group_combo()
        if preferences["active_group"]:
            self.apply_group(preferences["active_group"])
        self._apply_list_filter()

    def set_enzyme_data(self, enzymes: list, seq_length: int, seq: str = "",
                        circular: bool = True):
        self._enzyme_data = {}
        for name, positions in enzymes:
            self._enzyme_data[name] = positions
        self._seq_length = seq_length
        self._seq = seq
        self._circular = bool(circular)
        self._populate_enzyme_list()
        self._apply_list_filter()
        self._run_digestion()
        self._emit_selection()

    # ------------------------------------------------------------------
    # UI
    # ------------------------------------------------------------------

    def _setup_ui(self):
        container = QWidget()
        layout = QVBoxLayout()
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        group_layout = QHBoxLayout()
        self._group_combo = QComboBox()
        self._group_model = EnzymeGroupListModel(self._group_combo)
        self._group_combo.setModel(self._group_model)
        self._group_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self._group_combo.setMinimumContentsLength(8)
        self._group_combo.setAccessibleName("使用酶组")
        self._group_combo.activated.connect(self._on_group_activated)
        self._save_group_btn = QPushButton("保存酶组")
        self._save_group_btn.clicked.connect(self._save_group_dialog)
        self._manage_groups_btn = QPushButton("管理")
        self._manage_groups_btn.setToolTip("重命名、删除、导入或导出自定义酶组")
        self._manage_groups_btn.clicked.connect(self._manage_groups_dialog)
        group_layout.addWidget(self._group_combo, 1)
        group_layout.addWidget(self._save_group_btn)
        group_layout.addWidget(self._manage_groups_btn)
        layout.addLayout(group_layout)

        self._filter_combo = QComboBox()
        self._filter_combo.setAccessibleName("按切点数量筛选酶")
        for mode, title in FILTER_MODES.items():
            self._filter_combo.addItem(title, mode)
        self._filter_combo.setCurrentIndex(self._filter_combo.findData(self._filter_mode))
        self._filter_combo.currentIndexChanged.connect(self._on_filter_changed)
        layout.addWidget(self._filter_combo)

        # 搜索框
        search_layout = QHBoxLayout()
        self._search_input = QLineEdit()
        self._search_input.setPlaceholderText("搜索酶...")
        self._search_input.setMaxLength(80)
        self._search_input.textChanged.connect(self._on_search)
        search_layout.addWidget(self._search_input)
        layout.addLayout(search_layout)

        # 按钮栏
        btn_layout = QHBoxLayout()
        self._select_all_btn = QPushButton("全选可见")
        self._select_all_btn.setToolTip("勾选筛选后可见的酶；保留隐藏行的勾选")
        self._select_all_btn.clicked.connect(lambda: self._toggle_all(True))
        self._select_none_btn = QPushButton("全不选")
        self._select_none_btn.setToolTip("清空全部酶的勾选，包括隐藏行")
        self._select_none_btn.clicked.connect(lambda: self._toggle_all(False))
        digest_btn = QPushButton("酶切")
        digest_btn.setStyleSheet("font-weight: bold;")
        digest_btn.clicked.connect(self._run_digestion)
        btn_layout.addWidget(self._select_all_btn)
        btn_layout.addWidget(self._select_none_btn)
        btn_layout.addWidget(digest_btn)
        layout.addLayout(btn_layout)

        self._list_status = QLabel()
        self._list_status.setWordWrap(True)
        self._list_status.setToolTip("按当前序列和线性/环状拓扑计算 23 种常用酶；未分析不等于无切点。")
        layout.addWidget(self._list_status)
        hint = QLabel("筛选只影响列表；酶切使用全部已选酶。")
        hint.setWordWrap(True)
        layout.addWidget(hint)

        # 酶列表滚动区
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        self._enzyme_list_widget = QWidget()
        self._enzyme_list_layout = QVBoxLayout()
        self._enzyme_list_layout.setSpacing(1)
        self._enzyme_list_layout.setContentsMargins(0, 0, 0, 0)
        self._enzyme_list_layout.addStretch()
        self._enzyme_list_widget.setLayout(self._enzyme_list_layout)
        scroll.setWidget(self._enzyme_list_widget)
        layout.addWidget(scroll, 1)

        # 片段表格
        self._fragment_label = QLabel("酶切片段：未选择酶")
        self._fragment_label.setWordWrap(True)
        self._fragment_label.setStyleSheet("font-weight: bold; margin-top: 4px;")
        layout.addWidget(self._fragment_label)

        self._fragment_table = QTableWidget()
        self._fragment_table.setColumnCount(7)
        self._fragment_table.setHorizontalHeaderLabels([
            "选", "长度", "位置", "左末端", "右末端", "GC%", "序列"
        ])
        self._fragment_table.setMaximumHeight(220)
        self._fragment_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self._fragment_table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        header = self._fragment_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(0, 30)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(1, 55)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(2, 80)
        header.setSectionResizeMode(5, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(5, 45)
        header.setStretchLastSection(True)
        self._fragment_table.verticalHeader().setVisible(False)
        layout.addWidget(self._fragment_table)

        # 连接控制栏
        ligate_layout = QHBoxLayout()
        self._select_all_frags_btn = QPushButton("全选片段")
        self._select_all_frags_btn.clicked.connect(self._select_all_fragments)
        up_btn = QPushButton("↑")
        up_btn.setToolTip("上移选中片段")
        up_btn.clicked.connect(self._move_fragment_up)
        down_btn = QPushButton("↓")
        down_btn.setToolTip("下移选中片段")
        down_btn.clicked.connect(self._move_fragment_down)
        self._ligate_btn = QPushButton("连接片段")
        self._ligate_btn.setStyleSheet("font-weight: bold; background: #d4edda;")
        self._ligate_btn.clicked.connect(self._run_ligation)

        ligate_layout.addWidget(self._select_all_frags_btn)
        ligate_layout.addWidget(up_btn)
        ligate_layout.addWidget(down_btn)
        ligate_layout.addWidget(self._ligate_btn)
        layout.addLayout(ligate_layout)

        gel_layout = QHBoxLayout()
        selected_gel = QPushButton('所选片段到凝胶')
        selected_gel.clicked.connect(lambda: self.gel_requested.emit(False))
        all_gel = QPushButton('全部片段到凝胶')
        all_gel.clicked.connect(lambda: self.gel_requested.emit(True))
        gel_layout.addWidget(selected_gel)
        gel_layout.addWidget(all_gel)
        layout.addLayout(gel_layout)

        container.setLayout(layout)
        self.setWidget(container)

    def _populate_enzyme_list(self):
        while self._enzyme_list_layout.count() > 1:
            item = self._enzyme_list_layout.takeAt(0)
            if item.widget():
                item.widget().deleteLater()
        self._checkboxes.clear()

        for name, site in COMMON_ENZYMES:
            positions = self._enzyme_data.get(name)
            count = len(positions) if positions is not None else None

            row = QWidget()
            row_layout = QHBoxLayout()
            row_layout.setContentsMargins(0, 0, 0, 0)
            row_layout.setSpacing(4)

            cb = QCheckBox()
            cb.setAccessibleName(f"选择 {name}")
            cb.setEnabled(positions is not None and self._seq_length > 0)
            cb.setChecked(name in self._selection_override if self._selection_override is not None
                          else count is not None and 0 < count <= 5)
            cb.stateChanged.connect(self._on_checkbox_changed)
            row_layout.addWidget(cb)

            name_label = QLabel(name)
            name_label.setFixedWidth(70)
            name_label.setStyleSheet("font-family: Courier New; font-size: 12px;")
            row_layout.addWidget(name_label)

            site_label = QLabel(site)
            site_label.setFixedWidth(70)
            site_label.setStyleSheet("font-family: Courier New; font-size: 11px; color: #666;")
            row_layout.addWidget(site_label)

            count_label = QLabel(str(count) if count is not None else "未分析")
            count_label.setFixedWidth(46)
            count_label.setToolTip("尚未完成当前序列分析" if count is None else
                                   "已计算，未检出切点" if count == 0 else "当前序列的切点数量")
            count_label.setStyleSheet("font-size: 11px; color: #999;")
            count_label.setAlignment(Qt.AlignmentFlag.AlignRight)
            row_layout.addWidget(count_label)

            row_layout.addStretch()
            row.setLayout(row_layout)

            self._enzyme_list_layout.insertWidget(
                self._enzyme_list_layout.count() - 1, row
            )
            self._checkboxes[name] = cb

    # ------------------------------------------------------------------
    # 事件
    # ------------------------------------------------------------------

    def _on_checkbox_changed(self):
        self._mark_custom_selection()
        self._run_digestion()
        self._emit_selection()
        self._apply_list_filter()

    def _on_search(self, text: str):
        self._mark_custom_selection()
        self._apply_list_filter()

    def visible_enzyme_names(self):
        return {name for name in self._checkboxes if matches_filter(
            name, self._enzyme_data.get(name), self._filter_mode, self._search_input.text()
        )}

    def _apply_list_filter(self):
        visible = self.visible_enzyme_names()
        for name, cb in self._checkboxes.items():
            row = cb.parentWidget()
            if row:
                row.setVisible(name in visible)
        selected = self.selected_enzyme_names()
        topology = "环状" if self._circular else "线性"
        self._list_status.setText(
            f"{topology} · 显示 {len(visible)}/{len(COMMON_ENZYMES)}；"
            f"已选 {len(selected)}（隐藏 {len(selected - visible)}）"
            if self._seq_length else "尚未载入 DNA；无切点筛选需先分析序列。"
        )
        self._filter_combo.setEnabled(self._seq_length > 0)
        self._select_all_btn.setEnabled(bool(visible) and self._seq_length > 0)
        self._select_none_btn.setEnabled(self._seq_length > 0)
        self._save_group_btn.setEnabled(bool(selected))

    def _on_filter_changed(self):
        self._filter_mode = self._filter_combo.currentData()
        self._mark_custom_selection()
        self._apply_list_filter()

    def _toggle_all(self, checked: bool):
        visible = self.visible_enzyme_names()
        for name, cb in self._checkboxes.items():
            if not checked or (name in visible and cb.isEnabled()):
                cb.blockSignals(True)
                cb.setChecked(checked)
                cb.blockSignals(False)
        self._on_checkbox_changed()  # One result rebuild, not one per checkbox.

    def _mark_custom_selection(self):
        self._selection_override = {n for n, cb in self._checkboxes.items() if cb.isChecked()}
        self._active_group = ""
        self._refresh_group_combo()
        settings.set_enzyme_panel_preferences(self._filter_mode)

    def _refresh_group_combo(self):
        self._group_combo.blockSignals(True)
        self._group_model.set_entries([
            ("自动选择（1–5 个切点）", "__auto__"),
            ("自定义选择（未保存）", "__custom__"),
            *((group.name, group.name) for group in (*BUILTIN_GROUPS, *self._groups)),
        ])
        current = self._active_group or ("__auto__" if self._selection_override is None else "__custom__")
        self._group_combo.setCurrentIndex(self._group_combo.findData(current))
        self._group_combo.setToolTip(self._group_combo.currentText())
        self._group_combo.blockSignals(False)

    def _on_group_activated(self, index):
        name = self._group_combo.itemData(index)
        if name == "__auto__":
            self._selection_override = None
            self._active_group = ""
            self._filter_mode = "all"
            self._filter_combo.blockSignals(True)
            self._filter_combo.setCurrentIndex(self._filter_combo.findData("all"))
            self._filter_combo.blockSignals(False)
            self._search_input.blockSignals(True)
            self._search_input.clear()
            self._search_input.blockSignals(False)
            settings.set_enzyme_panel_preferences("all")
            self._populate_enzyme_list()
            self._apply_list_filter()
            self._run_digestion()
            self._emit_selection()
        elif name != "__custom__":
            self.apply_group(name)

    def apply_group(self, name):
        group = next((g for g in (*BUILTIN_GROUPS, *self._groups) if g.name == name), None)
        if group is None:
            return False
        self._selection_override = set(group.enzymes)
        self._active_group = group.name
        self._filter_mode = group.filter_mode
        self._search_input.blockSignals(True)
        self._search_input.setText(group.query)
        self._search_input.blockSignals(False)
        self._filter_combo.blockSignals(True)
        self._filter_combo.setCurrentIndex(self._filter_combo.findData(group.filter_mode))
        self._filter_combo.blockSignals(False)
        for enzyme, cb in self._checkboxes.items():
            cb.blockSignals(True)
            cb.setChecked(enzyme in self._selection_override)
            cb.blockSignals(False)
        self._refresh_group_combo()
        settings.set_enzyme_panel_preferences(self._filter_mode, self._active_group)
        self._apply_list_filter()
        self._run_digestion()
        self._emit_selection()
        return True

    def save_group(self, name, overwrite=False):
        group = EnzymeGroup(name, tuple(self.selected_enzyme_names()),
                            self._filter_mode, self._search_input.text())
        existing = next((g for g in self._groups if g.name == group.name), None)
        if existing and not overwrite:
            raise ValueError("酶组名称已存在")
        groups = [g for g in self._groups if g.name != group.name] + [group]
        self.replace_groups(groups)
        self.apply_group(group.name)
        return group

    def replace_groups(self, groups):
        groups = validate_library(groups)
        settings.set_enzyme_groups(groups)
        self._groups = groups
        if self._active_group and self._active_group not in {g.name for g in (*BUILTIN_GROUPS, *groups)}:
            self._active_group = ""
            settings.set_enzyme_panel_preferences(self._filter_mode)
        self._refresh_group_combo()

    def _save_group_dialog(self):
        name, accepted = QInputDialog.getText(self, "保存酶组", "名称（包含已选酶及当前列表筛选规则）：",
                                            text=self._active_group if self._active_group in {g.name for g in self._groups} else "")
        if not accepted:
            return
        overwrite = any(g.name == name.strip() for g in self._groups)
        if overwrite and QMessageBox.question(self, "替换酶组", f"替换已有酶组“{name.strip()}”？") != QMessageBox.StandardButton.Yes:
            return
        try:
            self.save_group(name, overwrite)
        except ValueError as exc:
            QMessageBox.warning(self, "酶组未保存", str(exc))

    def _manage_groups_dialog(self):
        from sproutgene.ui.enzyme_groups_dialog import EnzymeGroupsDialog
        from sproutgene.ui.tool_windows import auxiliary
        return auxiliary(self, "enzyme_groups", lambda parent: EnzymeGroupsDialog(self, parent))

    def _get_selected_enzymes(self) -> list:
        selected = []
        for name, cb in self._checkboxes.items():
            if cb.isChecked() and name in self._enzyme_data:
                selected.append((name, self._enzyme_data[name]))
        return selected

    def selected_enzyme_names(self) -> set[str]:
        """返回当前勾选酶名，供图谱的“仅已选酶”过滤实时同步。"""
        return {name for name, _ in self._get_selected_enzymes()}

    def reveal_enzyme(self, name: str):
        """在列表中定位一个酶，不改变其勾选或消化状态。"""
        self._search_input.setText(str(name))
        self._filter_combo.setCurrentIndex(self._filter_combo.findData("all"))
        checkbox = self._checkboxes.get(str(name))
        if checkbox is not None:
            checkbox.setFocus()

    def _emit_selection(self):
        self.enzyme_selection_changed.emit(self._get_selected_enzymes())

    # ------------------------------------------------------------------
    # 酶切模拟
    # ------------------------------------------------------------------

    def _run_digestion(self):
        selected = self._get_selected_enzymes()
        if not selected or self._seq_length == 0:
            self._fragment_label.setText("酶切片段：未选择酶" if self._seq_length else "酶切片段：尚未载入 DNA")
            self._fragment_table.clearContents()
            self._fragment_table.setRowCount(0)
            self._fragments = []
            return

        result = digest_sequence(
            self._seq, self._seq_length, circular=self._circular,
            selected_enzymes=selected,
        )
        self._fragments = result.fragments
        self._fragment_label.setText(
            f"酶切片段：{len(result.fragments)} 个" if result.fragments
            else "酶切片段：无切点，DNA 未切开"
        )

        # Replacing the entire result must reset cached cell identities before
        # shrinking rows (Qt Cocoa accessibility may still hold old cell IDs).
        self._fragment_table.clearContents()
        self._fragment_table.setRowCount(len(result.fragments))
        for i, frag in enumerate(result.fragments):
            self._set_table_row(i, frag)

        self.digest_requested.emit(selected)

    def _set_table_row(self, row: int, frag: Fragment):
        # 选择复选框
        cb = QCheckBox()
        cb.setChecked(True)
        self._fragment_table.setCellWidget(row, 0, cb)

        items = [
            f"{frag.length:,} bp",
            f"{frag.start + 1:,} – {frag.end:,}",
            self._display_overhang(frag.left_overhang),
            self._display_overhang(frag.right_overhang),
            f"{frag.gc_content:.1f}%",
            frag.seq,
        ]
        for col, text in enumerate(items, start=1):
            item = QTableWidgetItem(text)
            item.setFont(QFont("Courier New", 10))

            if col == 3:  # 左末端
                item.setBackground(END_COLORS.get(frag.left_end_type, QColor("#ffffff")))
            elif col == 4:  # 右末端
                item.setBackground(END_COLORS.get(frag.right_end_type, QColor("#ffffff")))

            self._fragment_table.setItem(row, col, item)

    @staticmethod
    def _display_overhang(overhang: str) -> str:
        """展示末端序列；Type IIS 酶的 NNNN 明确标注为未知"""
        if not overhang:
            return "平端"
        if "N" in overhang:
            return "Type IIS (NNNN)"
        return overhang

    # ------------------------------------------------------------------
    # 连接模拟
    # ------------------------------------------------------------------

    def _get_selected_fragments(self) -> list[Fragment]:
        """按表格顺序返回选中的片段"""
        selected = []
        for row in range(self._fragment_table.rowCount()):
            cb = self._fragment_table.cellWidget(row, 0)
            if cb and isinstance(cb, QCheckBox) and cb.isChecked():
                if row < len(self._fragments):
                    selected.append(self._fragments[row])
        return selected

    def available_fragments(self) -> list[Fragment]:
        """返回最近一次酶切产生的片段副本，供下游工作流选择。

        这里不按表格勾选状态过滤：组装对话框需要能从完整的最近
        酶切结果中选择骨架和插入片段，且不能暴露可修改的内部列表。
        """
        return list(self._fragments)

    def _select_all_fragments(self):
        state = all(
            self._fragment_table.cellWidget(r, 0).isChecked()
            for r in range(self._fragment_table.rowCount())
            if self._fragment_table.cellWidget(r, 0)
        )
        for row in range(self._fragment_table.rowCount()):
            cb = self._fragment_table.cellWidget(row, 0)
            if cb:
                cb.setChecked(not state)

    def _move_fragment_up(self):
        row = self._fragment_table.currentRow()
        if row > 0 and row < len(self._fragments):
            self._fragments[row], self._fragments[row - 1] = \
                self._fragments[row - 1], self._fragments[row]
            self._refresh_fragment_table()

    def _move_fragment_down(self):
        row = self._fragment_table.currentRow()
        if 0 <= row < len(self._fragments) - 1:
            self._fragments[row], self._fragments[row + 1] = \
                self._fragments[row + 1], self._fragments[row]
            self._refresh_fragment_table()

    def _refresh_fragment_table(self):
        for i, frag in enumerate(self._fragments):
            self._set_table_row(i, frag)

    def _run_ligation(self):
        selected_frags = self._get_selected_fragments()
        if len(selected_frags) < 1:
            QMessageBox.information(self, "提示", "请至少选择一个片段")
            return

        self.assembly_requested.emit(selected_frags)
