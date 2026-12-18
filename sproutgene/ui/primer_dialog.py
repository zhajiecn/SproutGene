"""Primer design through the independent local Primer3 command-line service."""
from __future__ import annotations

from copy import deepcopy
from hashlib import sha256
import json

from PySide6.QtCore import QTimer, Slot
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QTextEdit, QPushButton,
    QSpinBox, QDialogButtonBox, QTableWidget, QTableWidgetItem, QHeaderView,
    QMessageBox, QGroupBox, QProgressBar,
)
from Bio.SeqFeature import SeqFeature, FeatureLocation

from sproutgene.ui.primer3_worker import Primer3Worker, gui_engine_config


class PrimerDesignDialog(QDialog):
    def __init__(self, parent=None, template_seq: str = "", *, engine_config=None,
                 context_provider=None, source_context=None, allow_backfill=True):
        super().__init__(parent)
        self._engine_config = engine_config if engine_config is not None else gui_engine_config()
        self._context_provider = context_provider or (lambda: None)
        self._source_context = deepcopy(source_context or {})
        self._allow_backfill = allow_backfill
        self._original_template = "".join(template_seq.split()).upper()
        self._result = None
        self._row_data = {}
        self._design_result = None
        self._worker = None
        self._closing = False
        self._generation = 0
        self._result_fingerprint = None
        self.setWindowTitle("引物设计")
        self.setMinimumSize(650, 560)
        layout = QVBoxLayout(self)
        layout.setSpacing(8)
        template_group = QGroupBox("模板序列")
        template_layout = QVBoxLayout(template_group)
        self._template_input = QTextEdit()
        self._template_input.setPlaceholderText("输入模板序列 (5′→3′)…")
        self._template_input.setPlainText(template_seq)
        template_layout.addWidget(self._template_input)
        layout.addWidget(template_group)
        parameters = QGroupBox("设计参数")
        row = QHBoxLayout(parameters)
        row.addWidget(QLabel("产物长度："))
        self._product_min = QSpinBox()
        self._product_min.setRange(50, 5000)
        self._product_min.setValue(100)
        row.addWidget(self._product_min)
        row.addWidget(QLabel("–"))
        self._product_max = QSpinBox()
        self._product_max.setRange(100, 10000)
        self._product_max.setValue(500)
        row.addWidget(self._product_max)
        row.addWidget(QLabel("bp"))
        row.addSpacing(16)
        row.addWidget(QLabel("返回数量："))
        self._num_return = QSpinBox()
        self._num_return.setRange(1, 10)
        self._num_return.setValue(3)
        row.addWidget(self._num_return)
        row.addStretch()
        layout.addWidget(parameters)
        self._result_table = QTableWidget(0, 7)
        self._result_table.setHorizontalHeaderLabels(
            ["#", "正向引物", "反向引物", "产物", "Tm(F/R)", "GC%(F/R)", "评分"])
        self._result_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self._result_table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        header = self._result_table.horizontalHeader()
        for column, width in ((0, 30), (3, 75), (4, 125), (5, 125), (6, 60)):
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.Fixed)
            header.resizeSection(column, width)
        for column in (1, 2):
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.Stretch)
        self._result_table.verticalHeader().setVisible(False)
        layout.addWidget(self._result_table, 1)
        self._metadata = QLabel("尚未设计；计算在本机完成")
        self._metadata.setWordWrap(True)
        layout.addWidget(self._metadata)
        self._backfill_btn = QPushButton("回填选中行引物对 → 序列视图")
        self._backfill_btn.setEnabled(False)
        self._backfill_btn.clicked.connect(self._on_backfill)
        if not allow_backfill:
            self._backfill_btn.setToolTip("选区模板使用局部坐标，仅查看设计结果；不能直接回填到母分子")
        row = QHBoxLayout()
        row.addStretch()
        row.addWidget(self._backfill_btn)
        layout.addLayout(row)
        row = QHBoxLayout()
        self._status = QLabel("就绪")
        row.addWidget(self._status, 1)
        self._progress = QProgressBar()
        self._progress.setTextVisible(False)
        self._progress.setRange(0, 1)
        self._progress.setValue(0)
        row.addWidget(self._progress)
        self._cancel_btn = QPushButton("取消计算")
        self._cancel_btn.setEnabled(False)
        self._cancel_btn.clicked.connect(self.cancel)
        row.addWidget(self._cancel_btn)
        layout.addLayout(row)
        row = QHBoxLayout()
        self._run_btn = QPushButton("设计引物")
        self._run_btn.setStyleSheet("font-weight: bold; background: #d4edda;")
        self._run_btn.clicked.connect(self._run)
        row.addStretch()
        row.addWidget(self._run_btn)
        self._buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        self._buttons.rejected.connect(self.reject)
        row.addWidget(self._buttons)
        layout.addLayout(row)
        self._template_input.textChanged.connect(self._input_changed)
        for control in (self._product_min, self._product_max, self._num_return):
            control.valueChanged.connect(self._input_changed)

    @property
    def running(self):
        return self._worker is not None

    def backfill_result(self):
        if not self._can_backfill() or self._result_fingerprint != self._fingerprint():
            return None
        return self._result

    def _can_backfill(self):
        current = "".join(self._template_input.toPlainText().split()).upper()
        return self._allow_backfill and current == self._original_template

    def _fingerprint(self):
        normalized = "".join(self._template_input.toPlainText().split()).upper()
        return (sha256(normalized.encode()).hexdigest(), self._product_min.value(),
                self._product_max.value(), self._num_return.value(), self._generation,
                self._context_provider())

    def _clear_results(self):
        self._result_table.clearContents()
        self._result_table.setRowCount(0)
        self._row_data = {}
        self._result = None
        self._design_result = None
        self._result_fingerprint = None
        self._backfill_btn.setEnabled(False)
        self._metadata.setText("尚无有效设计结果")
        self._metadata.setToolTip("")

    def _input_changed(self):
        self._generation += 1
        self._clear_results()
        if self.running:
            self.cancel()
        else:
            self._status.setText("输入已变化，请重新设计")

    def _on_backfill(self):
        if self.running or not self._can_backfill():
            return
        if self._result_fingerprint != self._fingerprint():
            self._clear_results()
            self._status.setText("设计来源或参数已变化，请重新设计")
            return
        row = self._result_table.currentRow()
        if row not in self._row_data:
            QMessageBox.information(self, "提示", "请先选中一个引物对结果行")
            return
        self._result = self._row_data[row]
        self.accept()

    def _set_busy(self, busy):
        self._run_btn.setEnabled(not busy)
        self._cancel_btn.setEnabled(busy)
        self._progress.setRange(0, 0 if busy else 1)

    def _run(self):
        if self.running:
            return
        self._clear_results()
        template = "".join(self._template_input.toPlainText().split()).upper()
        if len(template) < 50:
            self._status.setText("请提供至少 50 bp 的模板序列")
            QMessageBox.warning(self, "引物设计", "请提供至少 50 bp 的模板序列")
            return
        try:
            from sproutgene.core.primer3_service import build_design_request, design
            request = build_design_request(template, profile="gui",
                product_min=self._product_min.value(), product_max=self._product_max.value(),
                num_return=self._num_return.value())
        except Exception as exc:
            self._status.setText(f"参数无效：{exc}")
            QMessageBox.warning(self, "引物设计", str(exc))
            return
        context = self._fingerprint()
        def operation(token, progress):
            return design(request, engine_config=self._engine_config,
                          cancellation_token=token, progress=progress)
        worker = Primer3Worker(operation, context=context, parent=self)
        self._worker = worker
        worker.phase.connect(self._phase)
        worker.finished.connect(self._finished)
        self._status.setText("正在检查引擎…")
        self._set_busy(True)
        worker.start()

    @Slot(str)
    def _phase(self, text):
        if self.sender() is self._worker and not self._closing and not self._worker.token.is_cancelled:
            self._status.setText(text)

    @Slot()
    def _finished(self):
        worker = self.sender()
        if worker is self._worker:
            self._finalize(worker)

    def _finalize(self, worker):
        if worker is not self._worker:
            return
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda: self._finalize(worker))
            return
        self._worker = None
        self._set_busy(False)
        if self._closing:
            worker.deleteLater()
            super().reject()
            return
        if worker.cancelled or worker.token.is_cancelled:
            self._status.setText("已取消；结果不完整，不能回填")
        elif worker.context != self._fingerprint():
            self._status.setText("输入或来源已变化；结果失效，请重新设计")
        elif worker.error is not None:
            self._status.setText(f"结果不完整：{worker.error}")
            QMessageBox.warning(self, "引物设计失败", str(worker.error))
        else:
            try:
                self._show_result(worker.result, worker.context)
            except Exception as exc:
                self._clear_results()
                self._status.setText(f"结果校验失败；结果不完整：{exc}")
                QMessageBox.warning(self, "引物结果不可用", str(exc))
        worker.deleteLater()

    def _show_result(self, result, fingerprint):
        self._design_result = result
        self._result_fingerprint = fingerprint
        results = result.raw
        count = results["PRIMER_PAIR_NUM_RETURNED"]
        self._result_table.clearContents()
        self._result_table.setRowCount(count)
        self._row_data = {}
        provenance = deepcopy(result.provenance)
        provenance["source_document"] = deepcopy(self._source_context)
        for i in range(count):
            items = [str(i + 1), results[f"PRIMER_LEFT_{i}_SEQUENCE"],
                results[f"PRIMER_RIGHT_{i}_SEQUENCE"],
                f"{results[f'PRIMER_PAIR_{i}_PRODUCT_SIZE']} bp",
                f"{results[f'PRIMER_LEFT_{i}_TM']:.1f} / {results[f'PRIMER_RIGHT_{i}_TM']:.1f}",
                f"{results[f'PRIMER_LEFT_{i}_GC_PERCENT']:.1f} / {results[f'PRIMER_RIGHT_{i}_GC_PERCENT']:.1f}",
                f"{results[f'PRIMER_PAIR_{i}_PENALTY']:.1f}"]
            for column, text in enumerate(items):
                cell = QTableWidgetItem(text)
                cell.setFont(QFont("Courier New", 10))
                cell.setToolTip(text)
                self._result_table.setItem(i, column, cell)
            self._row_data[i] = self._build_backfill(i, results, result.request.template, provenance=provenance)
        self._backfill_btn.setEnabled(count > 0 and self._can_backfill())
        if self._allow_backfill and not self._can_backfill():
            self._backfill_btn.setToolTip("输入模板已改变，仅查看结果；请使用原文档完整模板重新设计后回填")
        if count:
            self._status.setText(f"计算完成；返回 {count} 个候选引物对")
        else:
            self._status.setText("计算完整完成；未找到合适的引物对")
        explanation = results.get("PRIMER_PAIR_EXPLAIN", "")
        warnings = results.get("PRIMER_WARNING", "")
        self._metadata.setText(
            f"本地 Primer3；候选范围为设置的返回数量。{explanation}" + (f"\n警告：{warnings}" if warnings else ""))
        self._metadata.setToolTip(json.dumps(provenance, ensure_ascii=False, indent=2))

    @staticmethod
    def _build_backfill(i: int, results: dict, template: str, *, provenance=None):
        """Convert public Primer3 zero-based left/right 5′ positions to intervals."""
        left_pos0, left_len = results[f"PRIMER_LEFT_{i}"]
        right_pos0, right_len = results[f"PRIMER_RIGHT_{i}"]
        left_seq = results[f"PRIMER_LEFT_{i}_SEQUENCE"]
        right_seq = results[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        product = results[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]
        right_start, right_end = right_pos0 - right_len + 1, right_pos0 + 1
        primers = [dict(name=f"F{i + 1}: {left_seq[:12]}", sequence=left_seq,
            start=left_pos0, end=left_pos0 + left_len, direction=1),
            dict(name=f"R{i + 1}: {right_seq[:12]}", sequence=right_seq,
            start=right_start, end=right_end, direction=-1)]
        qualifiers = {"label": f"引物对{i + 1}产物 ({product} bp)"}
        if provenance is not None:
            snapshot = deepcopy(provenance)
            snapshot["selected_pair_index"] = i
            snapshot["selected_pair"] = {"primers": deepcopy(primers), "product_length": product}
            qualifiers["sproutgene_primer3_provenance"] = [json.dumps(
                snapshot, ensure_ascii=False, sort_keys=True, allow_nan=False)]
        return primers, [SeqFeature(FeatureLocation(left_pos0, right_end, strand=1),
                                     type="misc_feature", qualifiers=qualifiers)]

    def cancel(self):
        if self.running:
            self._worker.cancel()
            self._cancel_btn.setEnabled(False)
            self._status.setText("正在取消计算…")

    def _defer_close(self):
        if not self.running:
            return False
        self._closing = True
        self.cancel()
        return True

    def reject(self):
        if not self._defer_close():
            super().reject()

    def done(self, result):
        if not self._defer_close():
            super().done(result)

    def closeEvent(self, event):
        if self._defer_close():
            event.ignore()
        else:
            super().closeEvent(event)
