"""组装对话框 — Gibson Assembly / Golden Gate

Phase 2 Weeks 13-15: 片段组装模拟 UI
"""
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel,
    QTextEdit, QPushButton, QSpinBox, QComboBox,
    QDialogButtonBox, QListWidget, QListWidgetItem, QMessageBox,
    QAbstractItemView,
)
from PySide6.QtCore import Qt

from sproutgene.core.cloning import simulate_gibson, simulate_golden_gate


class LegacyAssemblyDialog(QDialog):
    """Gibson / Golden Gate 组装对话框"""

    def __init__(self, parent=None, mode: str = "gibson",
                 fragment_sources: list[dict] | None = None):
        """
        Parameters
        ----------
        mode : "gibson" | "golden_gate"
        fragment_sources : 可从当前项目导入的片段。每项至少含
            ``label`` 和 ``sequence``；可选 ``kind`` 供界面显示。
        """
        super().__init__(parent)

        self._mode = mode
        self._fragment_sources = [
            source for source in (fragment_sources or [])
            if source.get("sequence", "").strip()
        ]
        title = "Gibson Assembly" if mode == "gibson" else "Golden Gate Assembly"
        self.setWindowTitle(title)
        self.setMinimumSize(520, 450)

        layout = QVBoxLayout()
        layout.setSpacing(8)

        # 说明
        if mode == "gibson":
            desc = QLabel(
                "输入片段序列（5'→3'），每个片段一行或多行。\n"
                "相邻片段末端的重叠区域（同源臂）将自动用于组装。"
            )
        else:
            desc = QLabel(
                "输入片段序列，每个片段末端需含 Type IIS 酶识别位点。\n"
                "片段将按输入顺序组装。"
            )
        desc.setStyleSheet("color: #666; font-size: 11px;")
        layout.addWidget(desc)

        # 参数行
        param_layout = QHBoxLayout()
        if mode == "gibson":
            param_layout.addWidget(QLabel("最小同源臂:"))
            self._overlap_spin = QSpinBox()
            self._overlap_spin.setRange(10, 50)
            self._overlap_spin.setValue(20)
            self._overlap_spin.setSuffix(" bp")
            param_layout.addWidget(self._overlap_spin)
        else:
            param_layout.addWidget(QLabel("Type IIS 酶:"))
            self._enzyme_combo = QComboBox()
            self._enzyme_combo.addItems(["BsaI", "BbsI", "BsmBI"])
            param_layout.addWidget(self._enzyme_combo)

        param_layout.addStretch()
        layout.addLayout(param_layout)

        # 片段输入
        layout.addWidget(QLabel("片段序列 (每段空行分隔):"))
        self._seq_input = QTextEdit()
        self._seq_input.setPlaceholderText(
            "ATGCTAGCT...\n\n"
            "GGTACCTAGC...\n\n"
            "TACGATCGAT..."
        )
        self._seq_input.setFont(self.font())
        layout.addWidget(self._seq_input)

        # N06: 当前项目/最近酶切结果可直接进入组装输入，避免手动复制序列。
        source_label = QLabel("从当前项目选择片段（可多选，追加到输入）:")
        source_label.setStyleSheet("font-weight: bold;")
        layout.addWidget(source_label)

        self._source_list = QListWidget()
        self._source_list.setSelectionMode(
            QAbstractItemView.SelectionMode.ExtendedSelection
        )
        self._source_list.setMaximumHeight(108)
        for source in self._fragment_sources:
            kind = source.get("kind", "片段")
            item = QListWidgetItem(f"[{kind}] {source['label']}")
            item.setData(Qt.ItemDataRole.UserRole, source["sequence"])
            self._source_list.addItem(item)
        self._source_list.itemDoubleClicked.connect(
            lambda _: self._append_selected_sources()
        )
        layout.addWidget(self._source_list)

        source_btn_layout = QHBoxLayout()
        self._append_source_btn = QPushButton("添加所选片段 → 输入区")
        self._append_source_btn.setEnabled(bool(self._fragment_sources))
        self._append_source_btn.clicked.connect(self._append_selected_sources)
        source_btn_layout.addStretch()
        source_btn_layout.addWidget(self._append_source_btn)
        layout.addLayout(source_btn_layout)

        # 结果
        layout.addWidget(QLabel("结果:"))
        self._result_view = QTextEdit()
        self._result_view.setReadOnly(True)
        self._result_view.setMaximumHeight(100)
        layout.addWidget(self._result_view)

        # 按钮
        btn_layout = QHBoxLayout()
        run_btn = QPushButton("运行组装")
        run_btn.setStyleSheet("font-weight: bold; background: #d4edda;")
        run_btn.clicked.connect(self._run)
        btn_layout.addStretch()
        btn_layout.addWidget(run_btn)

        button_box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        button_box.rejected.connect(self.reject)
        btn_layout.addWidget(button_box)
        layout.addLayout(btn_layout)

        self.setLayout(layout)

    def _append_selected_sources(self):
        """把所选项目片段以既有的空行分隔格式追加到文本输入。"""
        sequences = [
            item.data(Qt.ItemDataRole.UserRole)
            for item in self._source_list.selectedItems()
        ]
        sequences = [str(seq).strip().upper() for seq in sequences if seq]
        if not sequences:
            QMessageBox.information(self, "提示", "请先选择至少一个片段")
            return

        existing = self._seq_input.toPlainText().strip()
        parts = [existing] if existing else []
        parts.extend(sequences)
        self._seq_input.setPlainText("\n\n".join(parts))

    def _run(self):
        raw = self._seq_input.toPlainText().strip()
        if not raw:
            QMessageBox.warning(self, "提示", "请输入至少一个片段序列")
            return

        # 按空行分隔片段
        blocks = [b.strip().replace("\n", "").replace(" ", "").upper()
                  for b in raw.split("\n\n") if b.strip()]
        blocks = [b for b in blocks if b]

        if len(blocks) < 2:
            QMessageBox.warning(self, "提示", "至少需要 2 个片段")
            return

        if self._mode == "gibson":
            limit = self._overlap_spin.value()
            result = simulate_gibson(blocks, overlap_limit=limit)
        else:
            enzyme = self._enzyme_combo.currentText()
            result = simulate_golden_gate(blocks, enzyme_name=enzyme)

        if result["success"]:
            self._result_view.setStyleSheet("color: #155724; background: #d4edda;")
            self._result_view.setPlainText(result["message"])
        else:
            self._result_view.setStyleSheet("color: #721c24; background: #f8d7da;")
            self._result_view.setPlainText(result["message"])


def AssemblyDialog(parent=None,mode="gibson",fragment_sources=None):
    if mode in ("gibson","ligation","golden_gate"):
        from sproutgene.ui.assembly_result_dialog import AssemblyResultDialog
        return AssemblyResultDialog(parent,mode,fragment_sources)
    return LegacyAssemblyDialog(parent,mode,fragment_sources)
