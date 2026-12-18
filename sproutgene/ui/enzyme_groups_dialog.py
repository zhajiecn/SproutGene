"""Local custom enzyme group management with transactional import validation."""
from dataclasses import replace

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog, QDialogButtonBox, QFileDialog, QHBoxLayout, QInputDialog,
    QLabel, QListWidget, QListWidgetItem, QMessageBox, QPushButton, QVBoxLayout,
)

from sproutgene.core.enzyme_groups import FILTER_MODES, export_groups, import_groups


class EnzymeGroupsDialog(QDialog):
    def __init__(self, panel, parent=None):
        super().__init__(parent)
        self._panel = panel
        self.setWindowTitle("管理自定义酶组")
        self.resize(560, 420)
        layout = QVBoxLayout(self)
        note = QLabel("酶组保存在本机，可导入/导出 JSON 或 CSV。\n"
                      "保存酶名、切点数量筛选和搜索词；切点按当前序列重新计算。\n"
                      "内置酶组只读；应用酶组后修改勾选，再保存可调整成员。")
        note.setWordWrap(True)
        layout.addWidget(note)
        self._list = QListWidget()
        layout.addWidget(self._list)
        self._detail = QLabel()
        self._detail.setWordWrap(True)
        layout.addWidget(self._detail)
        buttons = QHBoxLayout()
        self._rename_btn = QPushButton("重命名")
        self._delete_btn = QPushButton("删除")
        self._export_btn = QPushButton("导出所选")
        self._import_btn = QPushButton("导入…")
        for button, slot in ((self._rename_btn, self._rename), (self._delete_btn, self._delete),
                             (self._export_btn, self._export), (self._import_btn, self._import)):
            button.clicked.connect(slot)
            buttons.addWidget(button)
        layout.addLayout(buttons)
        close = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        close.rejected.connect(self.reject)
        layout.addWidget(close)
        self._list.currentItemChanged.connect(self._refresh_detail)
        self._refresh()

    def _selected(self):
        item = self._list.currentItem()
        return next((g for g in self._panel._groups
                     if item and g.name == item.data(Qt.ItemDataRole.UserRole)), None)

    def _refresh(self, selected_name=None):
        self._list.clear()
        for group in self._panel._groups:
            item = QListWidgetItem(f"{group.name}（{len(group.enzymes)} 种酶）")
            item.setData(Qt.ItemDataRole.UserRole, group.name)
            self._list.addItem(item)
            if group.name == selected_name:
                self._list.setCurrentItem(item)
        if self._list.currentRow() < 0 and self._list.count():
            self._list.setCurrentRow(0)
        self._refresh_detail()

    def _refresh_detail(self):
        group = self._selected()
        for button in (self._rename_btn, self._delete_btn, self._export_btn):
            button.setEnabled(group is not None)
        self._detail.setText(
            f"已选酶：{', '.join(group.enzymes)}\n筛选：{FILTER_MODES[group.filter_mode]}；"
            f"搜索词：{group.query or '无'}" if group else "尚无自定义酶组。请在酶分析面板勾选后保存，或导入已有文件。"
        )

    def _rename(self):
        group = self._selected()
        if not group:
            return
        name, accepted = QInputDialog.getText(self, "重命名酶组", "新名称：", text=group.name)
        if not accepted:
            return
        try:
            updated = replace(group, name=name)
            active = self._panel._active_group == group.name
            self._panel.replace_groups(updated if g.name == group.name else g for g in self._panel._groups)
            if active:
                self._panel.apply_group(updated.name)
            self._refresh(updated.name)
        except ValueError as exc:
            QMessageBox.warning(self, "未重命名", str(exc))

    def _delete(self):
        group = self._selected()
        if not group:
            return
        if QMessageBox.question(self, "删除酶组", f"删除“{group.name}”？当前勾选保留为未保存选择。") != QMessageBox.StandardButton.Yes:
            return
        self._panel.replace_groups(g for g in self._panel._groups if g.name != group.name)
        self._refresh()

    def _export(self):
        group = self._selected()
        if not group:
            return
        path, selected_filter = QFileDialog.getSaveFileName(
            self, "导出酶组", "enzyme_group.json", "JSON (*.json);;CSV (*.csv)")
        if not path:
            return
        if not path.lower().endswith((".json", ".csv")):
            path += ".csv" if selected_filter.startswith("CSV") else ".json"
        try:
            export_groups(path, [group])
            self._detail.setText(f"已导出酶组：{path}")
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "未导出", str(exc))

    def _import(self):
        path, _ = QFileDialog.getOpenFileName(self, "导入酶组", "", "酶组 (*.json *.csv)")
        if not path:
            return
        try:
            imported = import_groups(path)
            if not imported:
                raise ValueError("文件没有酶组")
            # Validate the complete proposed library before writing any settings.
            self._panel.replace_groups((*self._panel._groups, *imported))
            self._refresh(imported[0].name)
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "未导入任何酶组", str(exc))
