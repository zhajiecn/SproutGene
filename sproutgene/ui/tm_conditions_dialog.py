"""选区 Tm 反应条件配置对话框。"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
)

from sproutgene.core.thermodynamics import TmConditions


class TmConditionsDialog(QDialog):
    """编辑 Tm 条件；调用者确认后才负责持久化。"""

    help_requested = Signal()

    def __init__(self, conditions: TmConditions, parent=None):
        super().__init__(parent)
        if not isinstance(conditions, TmConditions):
            raise TypeError("conditions 必须是 TmConditions")
        self.setWindowTitle("Tm 计算条件")
        self.setMinimumWidth(410)
        self._base_conditions = conditions
        self._controls: dict[str, QDoubleSpinBox | QComboBox] = {}

        layout = QVBoxLayout(self)
        notice = QLabel(
            "这些条件仅用于选区 Tm 估算；Tm 不等同于建议 PCR 退火温度。"
        )
        notice.setWordWrap(True)
        layout.addWidget(notice)
        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        self._add_number(form, "mv_conc", "一价盐（mM）", conditions.mv_conc, 0, 1000, 2)
        self._add_number(form, "dv_conc", "Mg²⁺（mM）", conditions.dv_conc, 0, 100, 3)
        self._add_number(form, "dntp_conc", "dNTP（mM）", conditions.dntp_conc, 0, 100, 3)
        self._add_number(form, "dna_conc", "DNA（nM）", conditions.dna_conc, 0, 100000, 2)
        self._add_number(form, "dmso_conc", "DMSO（%）", conditions.dmso_conc, 0, 100, 2)
        self._add_number(form, "formamide_conc", "Formamide（mol/L）", conditions.formamide_conc, 0, 20, 3)
        self._add_choice(
            form, "tm_method", "Tm 方法", (("SantaLucia", "santalucia"), ("Breslauer", "breslauer")),
            conditions.tm_method,
        )
        self._add_choice(
            form, "salt_corrections_method", "盐校正", (
                ("SantaLucia", "santalucia"), ("Owczarzy", "owczarzy"),
                ("Schildkraut", "schildkraut"),
            ), conditions.salt_corrections_method,
        )
        layout.addLayout(form)

        restore = QPushButton("恢复推荐默认值")
        restore.clicked.connect(self.restore_defaults)
        layout.addWidget(restore)
        self._help = QPushButton("模型与单位帮助")
        self._help.clicked.connect(self.help_requested)
        layout.addWidget(self._help)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _add_number(self, form, key, label, value, minimum, maximum, decimals):
        control = QDoubleSpinBox()
        control.setRange(minimum, maximum)
        control.setDecimals(decimals)
        control.setSingleStep(0.1 if decimals <= 2 else 0.01)
        control.setValue(value)
        self._controls[key] = control
        form.addRow(label, control)

    def _add_choice(self, form, key, label, choices, value):
        control = QComboBox()
        for text, data in choices:
            control.addItem(text, data)
        control.setCurrentIndex(max(0, control.findData(value)))
        self._controls[key] = control
        form.addRow(label, control)

    def restore_defaults(self):
        defaults = TmConditions()
        self._base_conditions = defaults
        for key, control in self._controls.items():
            value = getattr(defaults, key)
            if isinstance(control, QDoubleSpinBox):
                control.setValue(value)
            else:
                control.setCurrentIndex(max(0, control.findData(value)))

    def conditions(self) -> TmConditions:
        """返回当前控件值，且由 ``TmConditions`` 再次执行核心校验。"""
        values = {
            "dmso_fact": self._base_conditions.dmso_fact,
            "annealing_temp_c": self._base_conditions.annealing_temp_c,
            "max_nn_length": self._base_conditions.max_nn_length,
        }
        for key, control in self._controls.items():
            values[key] = control.value() if isinstance(control, QDoubleSpinBox) else control.currentData()
        return TmConditions(**values)
