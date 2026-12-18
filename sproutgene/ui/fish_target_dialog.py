"""Independent mature RNA/cDNA input for the future FISH design workflow."""
from __future__ import annotations

from pathlib import Path
from dataclasses import replace

from PySide6.QtWidgets import (
    QComboBox, QDialog, QDialogButtonBox, QFileDialog, QFormLayout,
    QHBoxLayout, QLabel, QLineEdit, QMessageBox, QPlainTextEdit,
    QPushButton, QVBoxLayout,
)

from sproutgene.core.design_workspace import FishTarget


class FishTargetDialog(QDialog):
    def __init__(self, parent=None, preset_target: FishTarget | None = None):
        super().__init__(parent)
        self.setWindowTitle("添加独立 FISH 靶转录本")
        self.resize(640, 480)
        self.target: FishTarget | None = None
        self._file_path: str | None = None
        self._preset_target = preset_target

        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("输入线性成熟转录本 5′→3′ 序列；不会从当前质粒自动推断剪接或物种。"))
        form = QFormLayout()
        self.name_input = QLineEdit()
        form.addRow("名称", self.name_input)
        self.representation = QComboBox()
        self.representation.addItem("RNA (U)", "rna_u")
        self.representation.addItem("cDNA (T)", "cdna_t")
        form.addRow("输入字母表", self.representation)
        self.accession_input = QLineEdit()
        self.accession_input.setPlaceholderText("可选；如 NM_001101.5")
        form.addRow("带版本 accession", self.accession_input)
        self.transcript_input = QLineEdit()
        self.transcript_input.setPlaceholderText("可选；如 ENST00000646664.1，供背景允许集合核对")
        form.addRow("预期转录本 ID", self.transcript_input)
        self.taxon_input = QLineEdit()
        self.taxon_input.setPlaceholderText("可选；如 9606")
        form.addRow("Taxonomy ID", self.taxon_input)
        layout.addLayout(form)

        file_row = QHBoxLayout()
        button = QPushButton("从单条 FASTA 读取…")
        button.clicked.connect(self._choose_fasta)
        file_row.addWidget(button)
        file_row.addStretch()
        layout.addLayout(file_row)
        self.sequence_input = QPlainTextEdit()
        self.sequence_input.setPlaceholderText("粘贴 RNA/cDNA 序列或单条 FASTA；IUPAC 歧义位点保留原坐标")
        layout.addWidget(self.sequence_input)
        if preset_target is not None:
            self.name_input.setText(preset_target.name)
            self.accession_input.setText(preset_target.accession_version)
            self.transcript_input.setText(preset_target.transcript_id)
            self.taxon_input.setText(preset_target.taxon_id)
            self.sequence_input.setPlainText(preset_target.raw_input)
            self.sequence_input.setReadOnly(True)
            self.representation.setCurrentIndex(
                0 if preset_target.molecule_representation == "rna_u" else 1
            )
            self.representation.setEnabled(False)
            button.setEnabled(False)
            if preset_target.source_mapping:
                layout.addWidget(QLabel("来源片段按原版本冻结；请核对它是否代表完整成熟转录本。"))
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.buttons.accepted.connect(self._accept_target)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)

    def _choose_fasta(self):
        path, _ = QFileDialog.getOpenFileName(self, "选择转录本 FASTA", "", "FASTA (*.fasta *.fa *.fna *.txt);;所有文件 (*)")
        if not path:
            return
        try:
            raw = Path(path).read_text(encoding="utf-8")
        except (OSError, UnicodeError) as exc:
            QMessageBox.warning(self, "无法读取 FASTA", str(exc))
            return
        self._file_path = path
        self.sequence_input.setPlainText(raw)
        if not self.name_input.text().strip():
            self.name_input.setText(Path(path).stem)

    def _accept_target(self):
        raw = self.sequence_input.toPlainText()
        representation = self.representation.currentData()
        if self._preset_target is not None:
            name = self.name_input.text().strip()
            if not name:
                QMessageBox.warning(self, "靶标名称无效", "名称不能为空")
                return
            self.target = replace(
                self._preset_target, name=name,
                taxon_id=self.taxon_input.text().strip(),
                accession_version=self.accession_input.text().strip(),
                transcript_id=self.transcript_input.text().strip(),
            )
            self.accept()
            return
        source_kind = (
            "file_transcript" if self._file_path else
            ("fasta_rna" if representation == "rna_u" else "fasta_cdna") if raw.lstrip().startswith(">") else
            "pasted_rna"
        )
        try:
            self.target = FishTarget.from_input(
                raw, name=self.name_input.text(), source_kind=source_kind,
                representation=representation, taxon_id=self.taxon_input.text().strip(),
                accession_version=self.accession_input.text().strip(),
                transcript_id=self.transcript_input.text().strip(),
                source_database=self._file_path or "",
            )
        except ValueError as exc:
            QMessageBox.warning(self, "靶转录本输入无效", str(exc))
            return
        self.accept()
