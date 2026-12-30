"""Linear feature editing for independent RNA and protein records."""

import re
from copy import deepcopy

from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLineEdit,
    QMessageBox,
)

from .feature_dialog import FeatureColorField, apply_color
from .feature_table import feature_name

GROUPS = (
    ("疏水", "AVILMFWY", "#AAD8F5"),
    ("极性", "STNQC", "#AAE3CD"),
    ("酸性", "DE", "#FFBCBF"),
    ("碱性", "KRH", "#CABCF9"),
    ("特殊", "GP", "#FFE39B"),
    ("其他", "BXZJUO", "#D7DBE2"),
)
RESIDUE_COLORS = {ch: color for _, letters, color in GROUPS for ch in letters}


def parse_regions(text, n, strand):
    parts = []
    for item in text.replace("，", ",").split(","):
        match = re.fullmatch(r"\s*(\d+)\s*(?:[-–]\s*(\d+))?\s*", item)
        if not match:
            raise ValueError("请输入单点或起止位置，多段用逗号分隔")
        a, b = int(match[1]) - 1, int(match[2] or match[1])
        if not 0 <= a < b <= n or any(p.start < b and p.end > a for p in parts):
            raise ValueError("坐标应在序列范围内，且各段不可重叠")
        parts.append(SimpleLocation(a, b, strand=strand))
    return parts[0] if len(parts) == 1 else CompoundLocation(parts)


class AnnotationDialog(QDialog):
    def __init__(self, doc, current, ranges, parent=None):
        super().__init__(parent)
        self.setWindowTitle("编辑特征" if current is not None else "新增特征")
        self.result_feature = None
        self.current = current
        self.doc = doc
        form = QFormLayout(self)
        self.name = QLineEdit(feature_name(current) if current is not None else "")
        form.addRow("名称", self.name)
        self.kind = QComboBox()
        self.kind.setEditable(True)
        protein = doc.kind == "PROTEIN"
        self.kind.addItems(
            ["Region", "Site", "Domain", "misc_feature"]
            if protein
            else ["misc_feature", "5'UTR", "3'UTR", "CDS", "ncRNA"]
        )
        if current is not None:
            self.kind.setCurrentText(current.type)
        form.addRow("类型", self.kind)
        self.coords = QLineEdit(
            ", ".join(str(a + 1) if a + 1 == b else f"{a + 1}-{b}" for a, b in ranges)
        )
        self.coords.setPlaceholderText("例如 42 或 2-4, 9-10")
        form.addRow("位置（从 1 开始）", self.coords)
        self.color = FeatureColorField(current, self.kind)
        form.addRow("颜色", self.color)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)

    def build(self):
        name = self.name.text().strip()
        kind = self.kind.currentText().strip()
        if not name or not kind or not name.isprintable() or not kind.isprintable():
            raise ValueError("请填写名称和类型")
        f = deepcopy(self.current) if self.current is not None else SeqFeature()
        strand = None if self.doc.kind == "PROTEIN" else (getattr(f.location, "strand", None) or 1)
        f.location = parse_regions(self.coords.text(), len(self.doc.record), strand)
        f.type = kind
        f.qualifiers["label"] = [name]
        f.qualifiers.pop("sg_review", None)
        if self.color.changed:
            apply_color(f, self.color.override)
        return f

    def accept(self):
        try:
            self.result_feature = self.build()
        except ValueError as exc:
            QMessageBox.warning(self, "无法保存特征", str(exc))
            return
        super().accept()
