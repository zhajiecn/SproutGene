"""MAFFT 多序列比对桌面入口。"""
from __future__ import annotations

from pathlib import Path
from typing import Sequence

from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QObject, QThread, QTimer, Qt, Slot
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from sproutgene.core.multiple_alignment import MafftOptions, MSAResult
from sproutgene.core.tasks import CancellationToken
from sproutgene.io import load_records
from sproutgene.ui.mafft_worker import MafftWorker
from sproutgene.utils.settings import get_mafft_executable, set_mafft_executable


class _MafftTaskDelivery(QObject):
    """Keep queued GUI delivery and cleanup tied to one immutable task instance."""

    def __init__(self, dialog, worker, thread, token):
        super().__init__(dialog)
        self.dialog, self.worker, self.thread, self.token = dialog, worker, thread, token

    def _active(self):
        return (self.dialog._task_delivery is self and self.dialog._worker is self.worker
                and self.dialog._thread is self.thread)

    @Slot(str, int)
    def status(self, message, progress):
        if self._active() and not self.token.is_cancelled:
            self.dialog._on_status(message, progress)

    @Slot(object)
    def succeeded(self, result):
        if self._active():
            if self.token.is_cancelled:
                self.dialog._on_cancelled()
            else:
                self.dialog._on_succeeded(result)

    @Slot()
    def cancelled(self):
        if self._active():
            self.dialog._on_cancelled()

    @Slot(str)
    def failed(self, message):
        if self._active():
            if self.token.is_cancelled:
                self.dialog._on_cancelled()
            else:
                self.dialog._on_failed(message)

    @Slot()
    def worker_finished(self):
        self.thread.quit()

    @Slot()
    def thread_finished(self):
        # A finished signal precedes native cleanup; never delete a QThread
        # while its Shiboken worker destructor might still need the GUI's GIL.
        if not self.thread.wait(0):
            QTimer.singleShot(1, self, self.thread_finished)
            return
        if self._active():
            self.dialog._task_delivery = None
            self.dialog._on_finished()
        else:
            self.thread.deleteLater()
        self.deleteLater()


class MafftDialog(QDialog):
    """导入多记录、调用 MAFFT，并展示可定位的对齐列。"""

    VISIBLE_COLUMNS = 1_600

    def __init__(self, parent=None, current_record: SeqRecord | None = None):
        super().__init__(parent)
        self.setWindowTitle("多序列比对（MAFFT）")
        self.setMinimumSize(920, 680)
        self._records: list[SeqRecord] = []
        self._result: MSAResult | None = None
        self._thread: QThread | None = None
        self._worker: MafftWorker | None = None
        self._task_delivery: _MafftTaskDelivery | None = None
        self._token: CancellationToken | None = None
        self._window_start = 0
        self._close_when_finished = False

        layout = QVBoxLayout(self)
        layout.addLayout(self._build_options())
        layout.addWidget(self._build_input_table(current_record), 1)
        layout.addWidget(self._build_result_area(), 2)
        layout.addLayout(self._build_task_status())
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        if current_record is not None:
            self._append_records([current_record], "当前项目")

    def _build_options(self) -> QHBoxLayout:
        layout = QHBoxLayout()
        layout.addWidget(QLabel("MAFFT 可执行文件:"))
        self._executable = QLineEdit(get_mafft_executable())
        self._executable.setPlaceholderText("mafft 或完整路径")
        layout.addWidget(self._executable, 2)
        browse = QPushButton("选择…")
        browse.clicked.connect(self._browse_executable)
        layout.addWidget(browse)
        layout.addWidget(QLabel("策略:"))
        self._strategy = QComboBox()
        self._strategy.addItem("自动选择", "auto")
        self._strategy.addItem("全局同源", "globalpair")
        self._strategy.addItem("局部同源", "localpair")
        self._strategy.addItem("低相似度", "genafpair")
        layout.addWidget(self._strategy)
        layout.addWidget(QLabel("线程:"))
        self._threads = QSpinBox()
        self._threads.setRange(0, 128)
        self._threads.setSpecialValueText("自动")
        layout.addWidget(self._threads)
        layout.addWidget(QLabel("超时(分):"))
        self._timeout = QSpinBox()
        self._timeout.setRange(0, 24 * 60)
        self._timeout.setValue(30)
        self._timeout.setSpecialValueText("不限")
        layout.addWidget(self._timeout)
        return layout

    def _build_input_table(self, current_record: SeqRecord | None) -> QWidget:
        widget = QWidget()
        layout = QVBoxLayout(widget)
        buttons = QHBoxLayout()
        self._add_files_button = QPushButton("添加 FASTA / GenBank 文件…")
        self._add_files_button.clicked.connect(self._add_files)
        buttons.addWidget(self._add_files_button)
        if current_record is not None:
            self._add_current_button = QPushButton("添加当前项目序列")
            self._add_current_button.clicked.connect(lambda: self._append_records([current_record], "当前项目"))
            buttons.addWidget(self._add_current_button)
        else:
            self._add_current_button = None
        self._remove_button = QPushButton("移除所选")
        self._remove_button.clicked.connect(self._remove_selected)
        buttons.addWidget(self._remove_button)
        self._run_button = QPushButton("运行 MAFFT")
        self._run_button.setStyleSheet("font-weight: bold; background: #d4edda;")
        self._run_button.clicked.connect(self._start)
        buttons.addWidget(self._run_button)
        buttons.addStretch(1)
        layout.addLayout(buttons)
        self._record_table = QTableWidget(0, 3)
        self._record_table.setHorizontalHeaderLabels(["序列 ID", "长度", "来源"])
        self._record_table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self._record_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self._record_table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self._record_table)
        return widget

    def _build_result_area(self) -> QWidget:
        widget = QWidget()
        layout = QVBoxLayout(widget)
        controls = QHBoxLayout()
        self._previous = QPushButton("上一窗口")
        self._previous.clicked.connect(lambda: self._set_window_start(self._window_start - self.VISIBLE_COLUMNS))
        self._previous.setEnabled(False)
        controls.addWidget(self._previous)
        self._next = QPushButton("下一窗口")
        self._next.clicked.connect(lambda: self._set_window_start(self._window_start + self.VISIBLE_COLUMNS))
        self._next.setEnabled(False)
        controls.addWidget(self._next)
        controls.addWidget(QLabel("对齐列:"))
        self._column = QSpinBox()
        self._column.setRange(1, 1)
        self._column.setEnabled(False)
        self._column.valueChanged.connect(self._on_column_changed)
        controls.addWidget(self._column)
        self._coordinates = QLabel("原序列坐标: —")
        controls.addWidget(self._coordinates, 1)
        export = QPushButton("导出比对…")
        export.clicked.connect(self._export)
        export.setEnabled(False)
        self._export_button = export
        controls.addWidget(export)
        layout.addLayout(controls)
        self._metadata = QLabel("尚未运行 MAFFT")
        self._metadata.setWordWrap(True)
        layout.addWidget(self._metadata)
        self._result_view = QTextEdit()
        self._result_view.setReadOnly(True)
        self._result_view.setFont(QFont("Courier New", 12))
        self._result_view.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        layout.addWidget(self._result_view, 1)
        return widget

    def _build_task_status(self) -> QHBoxLayout:
        layout = QHBoxLayout()
        self._status = QLabel("就绪")
        layout.addWidget(self._status)
        self._progress = QProgressBar()
        self._progress.setRange(0, 100)
        layout.addWidget(self._progress, 1)
        self._cancel = QPushButton("取消")
        self._cancel.clicked.connect(self._cancel_active)
        self._cancel.setEnabled(False)
        layout.addWidget(self._cancel)
        return layout

    def _add_files(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(
            self, "添加多序列文件", "", "序列文件 (*.fasta *.fa *.gb *.gbk);;所有文件 (*)"
        )
        for path in paths:
            try:
                self._append_records(load_records(path), Path(path).name)
            except Exception as exc:
                QMessageBox.warning(self, "导入失败", f"无法读取 {path}:\n{exc}")

    def _browse_executable(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "选择 MAFFT 可执行文件", self._executable.text().strip())
        if path:
            self._executable.setText(path)

    def _clear_result(self) -> None:
        self._result = None
        self._window_start = 0
        self._result_view.clear()
        self._metadata.setText("尚未运行 MAFFT")
        self._coordinates.setText("原序列坐标: —")
        self._column.setEnabled(False)
        self._previous.setEnabled(False)
        self._next.setEnabled(False)
        self._export_button.setEnabled(False)

    def _append_records(self, records: Sequence[SeqRecord], source: str) -> None:
        if self._thread is not None:
            return
        if records:
            self._clear_result()
        for record in records:
            self._records.append(record)
            row = self._record_table.rowCount()
            self._record_table.insertRow(row)
            self._record_table.setItem(row, 0, QTableWidgetItem(record.id))
            self._record_table.setItem(row, 1, QTableWidgetItem(f"{len(record.seq):,}"))
            self._record_table.setItem(row, 2, QTableWidgetItem(source))

    def _remove_selected(self) -> None:
        if self._thread is not None:
            return
        rows = sorted({index.row() for index in self._record_table.selectedIndexes()}, reverse=True)
        if rows:
            self._clear_result()
        for row in rows:
            self._record_table.removeRow(row)
            del self._records[row]

    def _start(self) -> None:
        if len(self._records) < 2:
            QMessageBox.warning(self, "提示", "请至少导入两条序列")
            return
        if self._thread is not None:
            return
        self._clear_result()
        timeout = self._timeout.value() * 60 or None
        options = MafftOptions(
            strategy=self._strategy.currentData(),
            thread_count=self._threads.value() or None,
            timeout_seconds=timeout,
        )
        self._token = CancellationToken()
        self._thread = QThread(self)
        self._worker = MafftWorker(self._records, self._executable.text().strip(), options, self._token)
        self._worker.moveToThread(self._thread)
        delivery = _MafftTaskDelivery(self, self._worker, self._thread, self._token)
        self._task_delivery = delivery
        self._thread.started.connect(self._worker.run)
        self._worker.status_changed.connect(delivery.status, Qt.ConnectionType.QueuedConnection)
        self._worker.succeeded.connect(delivery.succeeded, Qt.ConnectionType.QueuedConnection)
        self._worker.cancelled.connect(delivery.cancelled, Qt.ConnectionType.QueuedConnection)
        self._worker.failed.connect(delivery.failed, Qt.ConnectionType.QueuedConnection)
        self._worker.finished.connect(delivery.worker_finished, Qt.ConnectionType.QueuedConnection)
        self._thread.finished.connect(self._worker.deleteLater)
        self._thread.finished.connect(delivery.thread_finished, Qt.ConnectionType.QueuedConnection)
        self._run_button.setEnabled(False)
        self._add_files_button.setEnabled(False)
        if self._add_current_button is not None:
            self._add_current_button.setEnabled(False)
        self._remove_button.setEnabled(False)
        self._cancel.setEnabled(True)
        self._progress.setValue(0)
        self._thread.start()

    def _on_status(self, text: str, progress: int) -> None:
        self._status.setText(text)
        self._progress.setValue(progress)

    def _on_succeeded(self, result: MSAResult) -> None:
        self._result = result
        set_mafft_executable(result.metadata.executable)
        self._window_start = 0
        self._column.blockSignals(True)
        self._column.setRange(1, result.alignment_length)
        self._column.setValue(1)
        self._column.setEnabled(True)
        self._column.blockSignals(False)
        self._export_button.setEnabled(True)
        metadata = result.metadata
        self._metadata.setText(
            f"{len(result.records)} 条序列，{result.alignment_length:,} 列；{metadata.version}；"
            f"输入摘要 {metadata.input_sha256[:16]}；耗时 {metadata.elapsed_seconds:.2f} 秒"
        )
        self._render_window()
        self._on_column_changed(1)
        self._status.setText("MAFFT 比对完成")
        self._progress.setValue(100)

    def _on_cancelled(self) -> None:
        self._status.setText("MAFFT 比对已取消；未显示不完整结果")
        self._progress.setValue(0)

    def _on_failed(self, message: str) -> None:
        self._status.setText("MAFFT 比对失败")
        self._progress.setValue(0)
        QMessageBox.warning(self, "MAFFT 比对失败", message)

    def _on_finished(self) -> None:
        if self._thread is not None:
            self._thread.deleteLater()
        self._thread = None
        self._worker = None
        self._token = None
        self._run_button.setEnabled(True)
        self._add_files_button.setEnabled(True)
        if self._add_current_button is not None:
            self._add_current_button.setEnabled(True)
        self._remove_button.setEnabled(True)
        self._cancel.setEnabled(False)
        if self._close_when_finished:
            self._close_when_finished = False
            super().reject()

    def _cancel_active(self) -> None:
        if self._token is not None:
            self._token.cancel()
            self._cancel.setEnabled(False)
            self._status.setText("已请求取消，正在终止 MAFFT…")

    def _set_window_start(self, column: int) -> None:
        if self._result is None:
            return
        maximum = max(0, self._result.alignment_length - self.VISIBLE_COLUMNS)
        self._window_start = min(max(0, column), maximum)
        self._render_window()

    def _render_window(self) -> None:
        if self._result is None:
            return
        end = min(self._window_start + self.VISIBLE_COLUMNS, self._result.alignment_length)
        label_width = max(len(record.id) for record in self._result.records)
        lines = [f"显示对齐列: {self._window_start + 1:,}–{end:,} / {self._result.alignment_length:,}", ""]
        for line_start in range(self._window_start, end, 80):
            line_end = min(line_start + 80, end)
            for record in self._result.records:
                lines.append(f"{record.id:>{label_width}}  {record.aligned_sequence[line_start:line_end]}")
            columns = zip(*(record.aligned_sequence[line_start:line_end] for record in self._result.records))
            consensus = "".join("*" if len(set(column)) == 1 and column[0] != "-" else " " for column in columns)
            lines.append(" " * (label_width + 2) + consensus)
            lines.append("")
        self._result_view.setPlainText("\n".join(lines))
        self._previous.setEnabled(self._window_start > 0)
        self._next.setEnabled(end < self._result.alignment_length)

    def _on_column_changed(self, one_based_column: int) -> None:
        if self._result is None:
            return
        column = one_based_column - 1
        self._set_window_start(column)
        coordinates = []
        for record in self._result.records:
            base = record.aligned_sequence[column]
            coordinate = "gap" if base == "-" else str(sum(char != "-" for char in record.aligned_sequence[:column]) + 1)
            coordinates.append(f"{record.id}: {coordinate}")
        self._coordinates.setText("原序列坐标: " + " | ".join(coordinates))

    def _export(self) -> None:
        if self._result is None:
            return
        path, selected_filter = QFileDialog.getSaveFileName(
            self, "导出多序列比对", "alignment.fasta", "FASTA (*.fasta);;Clustal (*.aln)"
        )
        if not path:
            return
        fmt = "clustal" if "Clustal" in selected_filter else "fasta"
        try:
            self._result.export(path, fmt)
            provenance_path = f"{path}.metadata.json"
            self._result.export_provenance(provenance_path)
            self._status.setText(f"已导出比对与运行记录: {path}")
        except Exception as exc:
            QMessageBox.warning(self, "导出失败", str(exc))

    def reject(self) -> None:
        if self._thread is not None and self._thread.isRunning():
            self._close_when_finished = True
            self._cancel_active()
            return
        super().reject()
