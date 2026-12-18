"""从环形质粒选区创建注释特征的对话框。"""

from PySide6.QtCore import Qt
from Bio.SeqFeature import CompoundLocation
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QSpinBox,
    QVBoxLayout,
)

from sproutgene.ui.plasmid_view import PlasmidSelection


FEATURE_TYPES = (
    "misc_feature",
    "CDS",
    "gene",
    "promoter",
    "terminator",
    "rep_origin",
)


class CreateFeatureDialog(QDialog):
    """收集新特征的最小元数据，并明确显示写入坐标。"""

    def __init__(self, selection: PlasmidSelection, parent=None):
        super().__init__(parent)
        self._selection = selection
        self.setWindowTitle("以选区创建特征")
        self.setMinimumWidth(380)

        layout = QVBoxLayout(self)
        self._preview = QLabel(
            f"<b>坐标预览：</b>{selection.coordinate_preview}<br>"
            f"<b>长度：</b>{selection.length:,} bp"
        )
        self._preview.setTextFormat(Qt.TextFormat.RichText)
        self._preview.setWordWrap(True)
        layout.addWidget(self._preview)

        form = QFormLayout()
        self._name_input = QLineEdit()
        self._name_input.setPlaceholderText("例如：Cas9、AmpR promoter")
        self._type_combo = QComboBox()
        self._type_combo.addItems(FEATURE_TYPES)
        self._strand_combo = QComboBox()
        self._strand_combo.addItem("正链（+）", 1)
        self._strand_combo.addItem("负链（−）", -1)
        self._strand_combo.addItem("未指定（.）", None)
        form.addRow("名称：", self._name_input)
        form.addRow("类型：", self._type_combo)
        form.addRow("链方向：", self._strand_combo)
        layout.addLayout(form)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self._accept_if_valid)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _accept_if_valid(self):
        if not self._name_input.text().strip():
            QMessageBox.information(self, "需要名称", "请为新特征填写名称")
            self._name_input.setFocus()
            return
        self.accept()

    def feature_spec(self) -> dict:
        """返回写入 ``SeqFeature`` 所需的用户选择。"""
        return {
            "name": self._name_input.text().strip(),
            "type": self._type_combo.currentText(),
            "strand": self._strand_combo.currentData(),
        }


class EditFeatureDialog(QDialog):
    """编辑已有特征的常用字段，保留未显示的注释元数据。"""

    def __init__(self, feature, sequence_length: int, parent=None):
        super().__init__(parent)
        self._feature = feature
        self.setWindowTitle("编辑特征")
        self.setMinimumWidth(400)
        layout = QVBoxLayout(self)
        form = QFormLayout()

        self._name_input = QLineEdit()
        label = feature.qualifiers.get("label") or feature.qualifiers.get("gene") or [""]
        self._name_input.setText(str(label[0] if isinstance(label, (list, tuple)) else label))
        self._type_combo = QComboBox()
        self._type_combo.setEditable(True)
        self._type_combo.addItems(FEATURE_TYPES)
        self._type_combo.setCurrentText(str(feature.type))
        self._strand_combo = QComboBox()
        for text, strand in (("正链（+）", 1), ("负链（−）", -1), ("未指定（.）", None)):
            self._strand_combo.addItem(text, strand)
        strand_index = self._strand_combo.findData(feature.location.strand)
        self._strand_combo.setCurrentIndex(max(0, strand_index))
        form.addRow("名称：", self._name_input)
        form.addRow("类型：", self._type_combo)
        form.addRow("链方向：", self._strand_combo)

        self._start_input = QSpinBox()
        self._end_input = QSpinBox()
        for field in (self._start_input, self._end_input):
            field.setRange(1, max(1, sequence_length))
        self._start_input.setValue(int(feature.location.start) + 1)
        self._end_input.setValue(int(feature.location.end))
        if isinstance(feature.location, CompoundLocation):
            self._start_input.setEnabled(False)
            self._end_input.setEnabled(False)
            layout.addWidget(QLabel("此处保留分段坐标；增删合并请用 编辑 → 编辑特征分段。"))
        form.addRow("起点（1-based）：", self._start_input)
        form.addRow("终点（含）：", self._end_input)
        layout.addLayout(form)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self._accept_if_valid)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _accept_if_valid(self):
        if not self._name_input.text().strip():
            QMessageBox.information(self, "需要名称", "请填写特征名称")
            self._name_input.setFocus()
            return
        if not self._type_combo.currentText().strip():
            QMessageBox.information(self, "需要类型", "请填写特征类型")
            return
        if self._start_input.value() > self._end_input.value():
            QMessageBox.information(self, "坐标无效", "起点不能大于终点")
            return
        self.accept()

    def feature_spec(self) -> dict:
        return {
            "name": self._name_input.text().strip(),
            "type": self._type_combo.currentText().strip(),
            "strand": self._strand_combo.currentData(),
            "start": self._start_input.value() - 1,
            "end": self._end_input.value(),
        }
