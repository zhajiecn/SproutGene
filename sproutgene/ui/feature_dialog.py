"""从环形质粒选区创建注释特征的对话框。"""

from types import SimpleNamespace

from Bio.SeqFeature import CompoundLocation
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QComboBox, QColorDialog, QPushButton, QWidget, QHBoxLayout,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QSpinBox,
    QVBoxLayout,
)

from sproutgene.ui.viewer_style import original_color, custom_color, valid_override

from sproutgene.ui.plasmid_view import PlasmidSelection


FEATURE_TYPES = (
    "misc_feature",
    "CDS",
    "gene",
    "promoter",
    "terminator",
    "rep_origin",
)


def apply_color(feature, color):
    if color is None:
        feature.qualifiers.pop("sg_color", None)
    elif valid_override(color):
        feature.qualifiers["sg_color"] = [color.upper()]
    else:
        raise ValueError("颜色必须为 #RRGGBB")


class FeatureColorField(QWidget):
    """Stage a single override without modifying imported qualifiers."""
    def __init__(self, feature=None, type_combo=None):
        super().__init__()
        self.original = feature
        self.kind = type_combo
        self.override = custom_color(feature)
        self.changed = False
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        colors = QHBoxLayout()
        for value in ("#52B9AA", "#579BDB", "#7566C5", "#CF75AD",
                      "#DC626C", "#ED9149", "#EDC651", "#83B955"):
            swatch = QPushButton()
            swatch.setFixedSize(26, 24)
            swatch.setAccessibleName("颜色 " + value)
            swatch.setToolTip(value)
            swatch.setStyleSheet("QPushButton{background:" + value +
                                 ";border:1px solid #999;border-radius:5px}"
                                 "QPushButton:focus{border:2px solid palette(text)}")
            swatch.clicked.connect(lambda checked=False, v=value: self.choose(v))
            colors.addWidget(swatch)
        colors.addStretch()
        layout.addLayout(colors)
        row = QHBoxLayout()
        self.sample = QLabel()
        self.sample.setFixedSize(24, 24)
        self.label = QLabel()
        self.label.setTextFormat(Qt.TextFormat.PlainText)
        custom = QPushButton("自定义…")
        custom.clicked.connect(self.pick)
        restore = QPushButton("恢复原色")
        restore.clicked.connect(lambda: self.choose(None))
        for widget in (self.sample, self.label, custom, restore):
            row.addWidget(widget)
        layout.addLayout(row)
        if type_combo is not None:
            type_combo.currentTextChanged.connect(self.refresh)
        self.refresh()

    def refresh(self):
        kind = self.kind.currentText() if self.kind else self.original.type
        data = SimpleNamespace(type=kind, qualifiers=getattr(self.original, "qualifiers", {}))
        self.value = self.override or original_color(data)
        self.sample.setStyleSheet(f"background:{self.value};border:1px solid #999;border-radius:5px")
        label = "自定义" if self.override else ("原色" if self.original is not None else "随类型")
        if not self.changed and "sg_color" in data.qualifiers and not self.override:
            label = "颜色无效，已回退"
        self.label.setText(f"{label}  {self.value.upper()}")

    def choose(self, value):
        self.override = value
        self.changed = True
        self.refresh()

    def pick(self):
        color = QColorDialog.getColor(QColor(self.value), self, "选择特征颜色",
                                      QColorDialog.ColorDialogOption.DontUseNativeDialog)
        if color.isValid():
            self.choose(color.name())

    def spec(self):
        return {"color": self.override} if self.changed else {}


class FeatureColorDialog(QDialog):
    def __init__(self, feature, parent):
        super().__init__(parent)
        self.setWindowTitle("修改特征颜色")
        layout = QVBoxLayout(self)
        self.field = FeatureColorField(feature)
        layout.addWidget(self.field)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok |
                                   QDialogButtonBox.StandardButton.Cancel)
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText("确定")
        buttons.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)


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
        self._color = FeatureColorField(getattr(self, "_feature", None), self._type_combo)
        form.addRow("颜色：", self._color)
        layout.addLayout(form)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText("确定")
        buttons.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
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
            **self._color.spec(),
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
        self._color = FeatureColorField(getattr(self, "_feature", None), self._type_combo)
        form.addRow("颜色：", self._color)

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
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText("确定")
        buttons.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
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
            **self._color.spec(),
            "name": self._name_input.text().strip(),
            "type": self._type_combo.currentText().strip(),
            "strand": self._strand_combo.currentData(),
            "start": self._start_input.value() - 1,
            "end": self._end_input.value(),
        }
