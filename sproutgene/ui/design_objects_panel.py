"""Inspect and manage persistent primer/FISH document objects."""
from __future__ import annotations

import json

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QDialog, QDialogButtonBox, QDockWidget, QFormLayout, QHBoxLayout,
    QLabel, QLineEdit, QPlainTextEdit, QPushButton, QTreeWidget,
    QTreeWidgetItem, QVBoxLayout, QWidget,
)


class DesignObjectsPanel(QDockWidget):
    add_target_requested = Signal()
    design_requested = Signal(str)
    review_run_requested = Signal(str)
    edit_requested = Signal(str, str)
    delete_requested = Signal(str, str)

    def __init__(self, parent=None):
        super().__init__("引物与 FISH 对象", parent)
        self.setMinimumWidth(300)
        root = QWidget()
        layout = QVBoxLayout(root)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["对象", "状态"])
        self.tree.setColumnWidth(0, 190)
        self.tree.currentItemChanged.connect(self._show_details)
        layout.addWidget(self.tree)
        self.details = QPlainTextEdit()
        self.details.setReadOnly(True)
        self.details.setMaximumHeight(150)
        layout.addWidget(self.details)
        buttons = QHBoxLayout()
        self.add_button = QPushButton("添加靶标")
        self.design_button = QPushButton("设计探针")
        self.review_button = QPushButton("审阅/导出")
        self.edit_button = QPushButton("编辑")
        self.delete_button = QPushButton("删除")
        self.add_button.clicked.connect(self.add_target_requested.emit)
        self.design_button.clicked.connect(self._design_selected)
        self.review_button.clicked.connect(self._review_selected)
        self.edit_button.clicked.connect(lambda: self._emit(self.edit_requested))
        self.delete_button.clicked.connect(lambda: self._emit(self.delete_requested))
        for button in (self.add_button, self.design_button, self.review_button,
                       self.edit_button, self.delete_button):
            buttons.addWidget(button)
        layout.addLayout(buttons)
        self.setWidget(root)
        self._show_details()

    def _emit(self, signal):
        key = self.selected_key()
        if key:
            signal.emit(*key)

    def _design_selected(self):
        key = self.selected_key()
        if key and key[0] == "target":
            self.design_requested.emit(key[1])

    def _review_selected(self):
        key = self.selected_key()
        if key and key[0] == "run":
            self.review_run_requested.emit(key[1])

    def selected_key(self) -> tuple[str, str] | None:
        item = self.tree.currentItem()
        if item is None:
            return None
        kind = item.data(0, 0x0100)
        object_id = item.data(0, 0x0101)
        return (kind, object_id) if kind and object_id else None

    def refresh(self, workspace, current_version: str | None = None, *, primer_provenance=None):
        primer_provenance = primer_provenance or {}
        previous = self.selected_key()
        self.tree.clear()
        groups = [("引物", workspace.primers, "primer"),
                  ("FISH 靶标", workspace.fish_targets, "target"),
                  ("探针设计运行", workspace.probe_runs, "run")]
        desired_item = None
        for label, objects, kind in groups:
            group = QTreeWidgetItem([f"{label}（{len(objects)}）", ""])
            self.tree.addTopLevelItem(group)
            for obj in objects:
                object_id = (obj.primer_id if kind == "primer" else
                             obj.target_id if kind == "target" else obj.run_id)
                name = obj.name if kind != "run" else f"运行 {object_id[:8]}"
                status = getattr(obj, "status", "RNA 5′→3′")
                if kind == "target" and obj.source_status=='stale':
                    status = "来源失效，需重新提取"
                elif kind == "target" and current_version and obj.source_mapping and any(
                    s.source_version != current_version for s in obj.source_mapping
                ):
                    status = "来源版本已变化"
                item = QTreeWidgetItem([name, status])
                item.setData(0, 0x0100, kind)
                item.setData(0, 0x0101, object_id)
                if kind == "primer":
                    detail = (f"ID: {object_id}\n5′→3′ DNA: {obj.sequence_5to3}\n"
                              f"结合区: {obj.start0 + 1}–{obj.end0}，链: {obj.direction:+d}\n"
                              f"来源版本: {obj.source_version}\n状态: {obj.status}")
                    provenance = primer_provenance.get(object_id)
                    if provenance is not None:
                        engine = provenance.get("engine", {})
                        detail += (f"\n原始设计引擎: {engine.get('engine_version', '未记录')}"
                                   f"\n构建 ID: {engine.get('build_id', '未记录')}\n"
                                   + json.dumps(provenance, ensure_ascii=False, indent=2))
                    else:
                        detail += "\n历史结果或手工对象，未记录引擎版本；重开不自动重算。"
                elif kind == "target":
                    mapping = "; ".join(
                        f"{s.start0 + 1}–{s.end0}({s.strand:+d})@{s.source_version}"
                        for s in obj.source_mapping
                    ) or "独立输入，无载体坐标"
                    detail = (f"ID: {object_id}\nRNA 5′→3′: {obj.target_sequence}\n"
                              f"来源状态: {obj.source_status}；{obj.source_review_reason}\n"
                              f"来源: {obj.source_kind}；{mapping}\n"
                              f"Accession: {obj.accession_version or '未指定'}；"
                              f"TaxID: {obj.taxon_id or '未指定'}")
                else:
                    detail = (f"ID: {object_id}\n靶标 ID: {obj.target_id}\n"
                              f"状态: {obj.status}；候选: {len(obj.candidates)}；"
                              f"集合: {len(obj.probe_sets)}\n"
                              f"模型: {obj.model_version}；规则: {obj.rule_version}\n"
                              "计算快照不可直接编辑；可选择靶标创建新的设计运行。")
                item.setData(0, 0x0102, detail)
                group.addChild(item)
                if kind == "run":
                    for candidate in obj.candidates:
                        child = QTreeWidgetItem([
                            f"候选 {candidate.candidate_id[:8]}："
                            f"{candidate.start0 + 1}–{candidate.end0}",
                            candidate.status,
                        ])
                        child.setData(0, 0x0100, "candidate")
                        child.setData(0, 0x0101, candidate.candidate_id)
                        child.setData(0, 0x0102,
                            f"ID: {candidate.candidate_id}\n"
                            f"靶标区间: {candidate.start0 + 1}–{candidate.end0}\n"
                            f"反义 DNA 5′→3′: {candidate.probe_5to3_dna}\n"
                            f"规则: {candidate.rule_version}；状态: {candidate.status}\n"
                            f"淘汰原因: {'；'.join(candidate.rejection_reasons) or '无'}"
                        )
                        item.addChild(child)
                    for probe_set in obj.probe_sets:
                        child = QTreeWidgetItem([
                            f"集合 {probe_set.set_id[:8]}", probe_set.status,
                        ])
                        child.setData(0, 0x0100, "set")
                        child.setData(0, 0x0101, probe_set.set_id)
                        child.setData(0, 0x0102,
                            f"ID: {probe_set.set_id}\n"
                            f"候选数: {len(probe_set.candidate_ids)}\n"
                            f"候选 ID: {', '.join(probe_set.candidate_ids)}"
                        )
                        item.addChild(child)
                if previous == (kind, object_id):
                    desired_item = item
            group.setExpanded(True)
        if desired_item:
            self.tree.setCurrentItem(desired_item)
        self._show_details()

    def _show_details(self, *_):
        item = self.tree.currentItem()
        key = self.selected_key()
        self.details.setPlainText(item.data(0, 0x0102) if key else "选择一个对象查看序列、来源和状态。")
        self.edit_button.setEnabled(bool(key and key[0] in {"primer", "target"}))
        self.design_button.setEnabled(bool(key and key[0] == "target"))
        self.review_button.setEnabled(bool(key and key[0] == "run"))
        self.delete_button.setEnabled(bool(key and key[0] in {"primer", "target", "run"}))


class PrimerEditDialog(QDialog):
    """Edit oligo identity without silently remapping its bound coordinates."""

    def __init__(self, primer, parent=None):
        super().__init__(parent)
        self.setWindowTitle("编辑引物")
        form = QFormLayout(self)
        self.name_input = QLineEdit(primer.name)
        self.sequence_input = QLineEdit(primer.sequence_5to3)
        form.addRow("名称", self.name_input)
        form.addRow("5′→3′ DNA 序列", self.sequence_input)
        form.addRow("原结合区", QLabel(f"{primer.start0 + 1}–{primer.end0}（{primer.direction:+d} 链）"))
        form.addRow(QLabel("更改序列后原结合位点会标为 stale，需重新核实。"))
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)
