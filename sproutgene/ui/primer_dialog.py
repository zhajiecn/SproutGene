"""Primer design through the independent local Primer3 command-line service."""
from __future__ import annotations

from copy import deepcopy
from datetime import datetime
from hashlib import sha256
import json

from PySide6.QtCore import QPersistentModelIndex, QTimer, Slot, Qt
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QTextEdit, QPushButton,
    QSpinBox, QDialogButtonBox, QTableWidgetItem, QToolButton,
    QMessageBox, QGroupBox, QProgressBar, QApplication, QMenu, QFileDialog,
)
from Bio.SeqFeature import SeqFeature, FeatureLocation

from sproutgene.ui.primer_result_export import ResultRow, clipboard_text, csv_path, write_csv
from sproutgene.ui.primer_result_table import PrimerResultTable
from sproutgene.ui.viewer_style import mono_font
from sproutgene.ui.primer3_worker import Primer3Worker, gui_engine_config


class PrimerDesignDialog(QDialog):
    table_type = PrimerResultTable

    def __init__(self, parent=None, template_seq: str = "", *, engine_config=None,
                 context_provider=None, source_context=None, allow_backfill=True):
        super().__init__(parent)
        self._engine_config = engine_config if engine_config is not None else gui_engine_config()
        self._context_provider = context_provider or (lambda: None)
        self._source_context = deepcopy(source_context or {})
        self._allow_backfill = allow_backfill
        self._source_valid = lambda: True
        self._commit = None
        self._selection_provider = None
        self._written = set()
        self._original_template = "".join(template_seq.split()).upper()
        self._result = None
        self._row_data = {}
        self._rows = ()
        self._design_result = None
        self._worker = None
        self._closing = False
        self._generation = 0
        self._result_fingerprint = None
        self.setWindowTitle("引物设计")
        self.setMinimumSize(650, 560)
        available = self.screen().availableGeometry()
        self.resize(min(1040, available.width() - 40), min(730, available.height() - 64))
        layout = QVBoxLayout(self)
        layout.setSpacing(8)
        self._source_label = QLabel()
        self._source_label.setTextFormat(Qt.TextFormat.PlainText)
        self._source_label.setWordWrap(True)
        self._source_label.hide()
        self._use_selection = QPushButton("使用当前选区")
        self._use_selection.hide()
        self._use_selection.clicked.connect(self._replace_selection)
        source_row = QHBoxLayout()
        source_row.addWidget(self._source_label, 1)
        source_row.addWidget(self._use_selection)
        layout.addLayout(source_row)
        template_group = QGroupBox("模板序列")
        template_layout = QVBoxLayout(template_group)
        self._template_input = QTextEdit()
        self._template_input.setPlaceholderText("输入模板序列 (5′→3′)…")
        self._template_input.setPlainText(template_seq)
        template_layout.addWidget(self._template_input)
        layout.addWidget(template_group, 2)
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
        self._result_table = self.table_type(self)
        tools = QHBoxLayout()
        self._result_count = QLabel("候选结果")
        tools.addWidget(self._result_count)
        tools.addStretch()
        self._width_btn = QToolButton()
        self._width_btn.setText("调整列宽")
        self._width_btn.setToolTip("拖动列边界可调整列宽，双击可适应内容")
        self._width_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self._width_btn.setMenu(self._result_table.width_menu)
        tools.addWidget(self._width_btn)
        self._copy_btn = QToolButton()
        self._copy_btn.setAccessibleName("复制候选结果")
        self._copy_btn.setToolTip("复制选中行，或展开菜单选择范围")
        self._copy_btn.clicked.connect(self._copy_rows)
        self._copy_menu = QMenu(self._copy_btn)
        self._copy_btn.setMenu(self._copy_menu)
        self._copy_menu.aboutToShow.connect(self._populate_copy_menu)
        tools.addWidget(self._copy_btn)
        self._export_btn = QToolButton()
        self._export_btn.setText("导出 CSV…")
        self._export_btn.setAccessibleName("导出全部结果为 CSV")
        self._export_btn.setPopupMode(QToolButton.ToolButtonPopupMode.MenuButtonPopup)
        self._export_btn.clicked.connect(self._export_csv)
        export_menu = QMenu(self._export_btn)
        self._export_all = export_menu.addAction("导出全部…", self._export_csv)
        self._export_selected = export_menu.addAction(
            "导出选中…", lambda: self._export_csv(selected_only=True))
        self._export_btn.setMenu(export_menu)
        tools.addWidget(self._export_btn)
        for button in (self._width_btn, self._copy_btn, self._export_btn):
            button.setMinimumHeight(30)
            button.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
            button.setStyleSheet("""
                QToolButton {
                    font-size: 12px; padding: 3px 23px 3px 10px;
                    border: 1px solid rgba(128, 143, 152, 155); border-radius: 5px;
                    background: transparent;
                }
                QToolButton:hover, QToolButton:focus { border-color: palette(highlight); }
                QToolButton:pressed { background: rgba(90, 144, 163, 50); }
                QToolButton::menu-button { width: 20px; border-left: 1px solid rgba(128,143,152,130); }
                QToolButton::menu-indicator { subcontrol-position: right center; right: 6px; width: 10px; height: 10px; }
                QToolButton::menu-arrow { width: 10px; height: 10px; }
            """)
        self._notice_timer = QTimer(self, singleShot=True, interval=2000)
        self._notice_timer.timeout.connect(self._refresh_actions)
        self._result_table.copy_requested.connect(self._copy_rows)
        self._result_table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self._result_table.customContextMenuRequested.connect(self._table_menu)
        self._result_table.itemSelectionChanged.connect(self._refresh_actions)
        layout.addLayout(tools)
        self._result_table.setMinimumHeight(146)
        layout.addWidget(self._result_table, 3)
        self._metadata = QLabel("尚未设计；计算在本机完成")
        self._metadata.setWordWrap(True)
        layout.addWidget(self._metadata)
        self._backfill_btn = QPushButton("回填选中行引物对 → 序列视图")
        self._backfill_btn.setEnabled(False)
        self._backfill_btn.clicked.connect(self._on_backfill)
        row = QHBoxLayout()
        row.addStretch()
        row.addWidget(self._backfill_btn)
        self._commit_row = row
        layout.addLayout(row)
        row = QHBoxLayout()
        self._status = QLabel("就绪")
        self._status.setWordWrap(True)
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
        self._run_btn.setStyleSheet("font-weight: bold; background: #d4edda; color: #153b29;")
        self._run_btn.clicked.connect(self._run)
        row.addStretch()
        row.addWidget(self._run_btn)
        self._buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        self._buttons.button(QDialogButtonBox.StandardButton.Close).setText("关闭")
        self._buttons.rejected.connect(self.reject)
        row.addWidget(self._buttons)
        layout.addLayout(row)
        self._template_input.textChanged.connect(self._input_changed)
        for control in (self._product_min, self._product_max, self._num_return):
            control.valueChanged.connect(self._input_changed)

        self._refresh_actions()

    def bind_document(self, name, valid, commit, selection_provider, selection):
        self._document_name = name
        self._source_valid = valid
        self._commit = commit
        self._selection_provider = selection_provider
        self._selection = selection
        self._use_selection.setVisible(selection_provider is not None)
        self._source_label.show()
        self.setWindowTitle(("选区内引物设计" if selection else "引物设计") + " · " + name)
        self.refresh_source()

    def refresh_source(self):
        if self._commit is None:
            return
        active = self._source_valid()
        self._use_selection.setEnabled(active and not self.running)
        label = self._document_name
        if self._selection:
            label += f"  ·  {self._selection.coordinate_preview}（{self._selection.length:,} bp）"
        if not active:
            label += "  ·  只读，来源未激活或已变化"
        self._source_label.setText(label)
        self._refresh_actions()

    def _replace_selection(self):
        if not self._source_valid() or self.running:
            return
        selected = self._selection_provider()
        if not selected:
            self._status.setText("请先在来源文档中框选区域")
            return
        if self._selection == selected:
            self._status.setText("选区未变化，保留现有结果")
            return False
        self._selection = selected
        self._source_context["source_ranges"] = [list(r) for r in selected.ranges]
        self._input_changed()
        self._template_input.setPlainText(selected.sequence_5_to_3)
        self.refresh_source()
        return True

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._width_btn.setVisible(self.width() >= 720)

    def _results_valid(self):
        return (bool(self._rows) and not self.running and not self._closing
                and self._design_result is not None
                and len(self._rows) == self._result_table.rowCount() == len(self._row_data)
                and self._result_fingerprint == self._fingerprint())

    def _refresh_actions(self):
        valid = self._results_valid()
        count = len(self._rows) if valid else 0
        selected = len(self._result_table.selected_rows()) if valid else 0
        self._result_count.setText(f"候选结果 {count} 行 · 已选 {selected} 行")
        self._backfill_btn.setEnabled(valid and self._can_backfill() and selected <= 1)
        if not self._allow_backfill:
            reason = "选区模板使用局部坐标，可复制或导出，不能直接回填到母分子"
        elif not self._source_valid():
            reason = "请切回原文档并核对来源版本"
        elif self._result_table.currentRow() in self._written:
            reason = "这一对已回填"
        elif not self._can_backfill():
            reason = "输入模板已改变，请使用原文档完整模板重新设计后回填"
        elif selected > 1:
            reason = "回填仅支持单行，请只选择一个结果"
        else:
            reason = ""
        self._backfill_btn.setToolTip(reason)
        self._export_btn.setEnabled(valid)
        self._export_btn.setToolTip(f"导出全部 {count} 行，或展开菜单导出选中行")
        self._export_all.setEnabled(valid)
        self._export_all.setText(f"导出全部 {count} 行…")
        self._export_selected.setEnabled(selected > 0)
        self._export_selected.setText(f"导出选中 {selected} 行…")
        self._copy_btn.setEnabled(valid)
        self._copy_btn.setText("复制选中行" if selected else "复制")
        self._copy_btn.setPopupMode(QToolButton.ToolButtonPopupMode.MenuButtonPopup if selected
                                    else QToolButton.ToolButtonPopupMode.InstantPopup)

    def _export_csv(self, checked=False, *, selected_only=False):
        if not self._results_valid():
            self._refresh_actions()
            self._notice("结果已失效，请重新设计")
            return
        snapshot = self._rows
        selected = self._result_table.selected_rows()
        if selected_only and not selected:
            self._notice("请先选择要导出的行")
            return
        rows = tuple(snapshot[i] for i in selected) if selected_only else snapshot
        scope = "选中" if selected_only else "全部"
        filename, _ = QFileDialog.getSaveFileName(
            self, f"导出{scope} {len(rows)} 行为 CSV",
            datetime.now().strftime("primer_results_%Y%m%d_%H%M%S.csv"),
            "CSV 文件 (*.csv)", options=QFileDialog.Option.DontConfirmOverwrite)
        if not filename:
            return
        path = csv_path(filename)
        if path.exists() and QMessageBox.question(
                self, "确认覆盖", f"文件已存在，是否覆盖？\n{path}",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No) != QMessageBox.StandardButton.Yes:
            return
        # Both dialogs may run nested event loops; never export a different batch.
        if (snapshot is not self._rows or not self._results_valid()
                or (selected_only and selected != self._result_table.selected_rows())):
            self._refresh_actions()
            self._notice("结果或选区已变化，请重新导出")
            return
        try:
            self._write_rows(path, rows)
        except (OSError, ValueError, TypeError) as exc:
            QMessageBox.warning(self, "CSV 导出失败", f"{exc}\n请检查文件或另选保存位置。")
            return
        self._notice(f"已导出 {len(rows)} 行")

    def _write_rows(self, path, rows):
        write_csv(path, rows)

    def _notice(self, text):
        self._result_count.setText(text)
        self._notice_timer.start()

    def _copy_rows(self, checked=False, *, all_rows=False, header=False, column=None, cell=None):
        if not self._results_valid():
            self._refresh_actions()
            self._notice("结果已失效，请重新设计")
            return
        indices = range(len(self._rows)) if all_rows else self._result_table.selected_rows()
        if cell is not None:
            if not cell.isValid():
                return
            indices = (cell.row(),)
            column = cell.column()
        if not indices:
            self._notice("请先选择要复制的行")
            return
        rows = [self._rows[i] for i in indices]
        headers = self._result_table.HEADERS if header else ()
        text = self._clipboard(rows, headers, column)
        QApplication.clipboard().setText(text)
        self._notice("已复制单元格" if cell is not None else f"已复制 {len(rows)} 行")

    def _clipboard(self, rows, headers, column):
        return clipboard_text(rows, headers=headers, column=column)

    def _add_copy_actions(self, menu):
        n = len(self._result_table.selected_rows())
        for label, options in (
            (f"复制选中 {n} 行", {}),
            ("复制选中行（含表头）", {"header": True}),
            ("仅复制正向列", {"column": 1}),
            ("仅复制反向列", {"column": 2}),
        ):
            action = menu.addAction(label)
            action.setEnabled(n > 0)
            action.triggered.connect(lambda checked=False, opts=options: self._copy_rows(**opts))
        menu.addSeparator()
        menu.addAction(f"复制全部 {len(self._rows)} 行（含表头）",
                       lambda: self._copy_rows(all_rows=True, header=True))

    def _populate_copy_menu(self):
        self._copy_menu.clear()
        self._add_copy_actions(self._copy_menu)

    def _table_menu(self, pos):
        if not self._results_valid():
            return
        table = self._result_table
        index = QPersistentModelIndex(table.context_cell(pos))
        menu = QMenu(self)
        if index.isValid():
            menu.addAction("复制当前单元格", lambda: self._copy_rows(cell=index))
            menu.addSeparator()
        self._add_copy_actions(menu)
        menu.exec(table.viewport().mapToGlobal(pos))
        menu.deleteLater()

    @property
    def running(self):
        return self._worker is not None

    def backfill_result(self):
        if not self._can_backfill() or self._result_fingerprint != self._fingerprint():
            return None
        return self._result

    def _can_backfill(self):
        current = "".join(self._template_input.toPlainText().split()).upper()
        return (self._allow_backfill and current == self._original_template
                and self._source_valid()
                and not self._written.intersection(self._result_table.selected_rows()))

    def _fingerprint(self):
        normalized = "".join(self._template_input.toPlainText().split()).upper()
        return (sha256(normalized.encode()).hexdigest(), self._product_min.value(),
                self._product_max.value(), self._num_return.value(), self._generation,
                self._context_provider(), repr(self._engine_config))

    def _clear_results(self):
        self._written.clear()
        self._result_table.clearContents()
        self._result_table.setRowCount(0)
        self._row_data = {}
        self._result = None
        self._rows = ()
        self._design_result = None
        self._result_fingerprint = None
        self._metadata.setText("尚无有效设计结果")
        self._metadata.setToolTip("")
        self._refresh_actions()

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
        rows = self._result_table.selected_rows()
        if len(rows) > 1:
            self._notice("回填仅支持单行")
            return
        if not self._results_valid() or not rows or rows[0] not in self._row_data:
            QMessageBox.information(self, "提示", "请先选中一个引物对结果行")
            return
        self._result = self._row_data[rows[0]]
        if self._commit is None:
            self.accept()
            return
        if self._commit():
            self._written.add(rows[0])
            self._status.setText(f"第 {rows[0]+1} 对已回填到来源文档")
        else:
            self._status.setText("来源或坐标已变化，未回填")
        self._result = None
        self._refresh_actions()

    def _set_busy(self, busy):
        self._use_selection.setEnabled(not busy and self._source_valid())
        self._run_btn.setEnabled(not busy)
        self._cancel_btn.setEnabled(busy)
        self._progress.setRange(0, 0 if busy else 1)
        self._refresh_actions()

    def _operation(self, template):
        from sproutgene.core.primer3_service import build_design_request, design
        request = build_design_request(template, profile="gui",
            product_min=self._product_min.value(), product_max=self._product_max.value(),
            num_return=self._num_return.value())
        config = self._engine_config
        return lambda token, progress: design(request, engine_config=config,
                                             cancellation_token=token, progress=progress)

    def _run(self):
        if self.running:
            return
        self._clear_results()
        if self._commit is not None:
            self._engine_config = gui_engine_config()
        template = "".join(self._template_input.toPlainText().split()).upper()
        if len(template) < 50 and self._source_context.get("template_scope") != "flanking":
            self._status.setText("请提供至少 50 bp 的模板序列")
            QMessageBox.warning(self, "引物设计", "请提供至少 50 bp 的模板序列")
            return
        try:
            operation = self._operation(template)
            self._generation += 1
        except Exception as exc:
            self._status.setText(f"参数无效：{exc}")
            QMessageBox.warning(self, "引物设计", str(exc))
            return
        context = self._fingerprint()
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
        rows = tuple(ResultRow.from_result(results, i) for i in range(count))
        for i, row in enumerate(rows):
            items = self._cells(row)
            for column, text in enumerate(items):
                cell = QTableWidgetItem(text)
                cell.setFont(mono_font(12))
                cell.setToolTip(text)
                self._result_table.setItem(i, column, cell)
            self._row_data[i] = self._candidate_data(i, result, provenance)
        self._rows = rows
        self._refresh_actions()
        if count:
            self._status.setText(f"计算完成；返回 {count} 个候选引物对")
        else:
            self._status.setText("计算完整完成；未找到合适的引物对")
        explanation = results.get("PRIMER_PAIR_EXPLAIN", "")
        warnings = results.get("PRIMER_WARNING", "")
        self._metadata.setText(
            f"本地 Primer3；候选范围为设置的返回数量。{explanation}" + (f"\n警告：{warnings}" if warnings else ""))
        self._metadata.setToolTip(json.dumps(provenance, ensure_ascii=False, indent=2))

    def _cells(self, row):
        return row.cells()

    def _candidate_data(self, index, result, provenance):
        return self._build_backfill(index, result.raw, result.request.template, provenance=provenance)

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
