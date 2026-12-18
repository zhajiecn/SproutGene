"""序列比对对话框：后台执行、取消和窗口化结果浏览。"""
from __future__ import annotations

import logging

from PySide6.QtCore import QObject, QThread, QTimer, Qt, Signal, Slot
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
    QTabWidget,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from sproutgene.core.alignment import AlignmentRequest
from sproutgene.core.sanger_trace import (
    TraceRecord,
    load_ab1_trace,
    reverse_complement_bases,
)
from sproutgene.core.tasks import CancellationToken
from sproutgene.ui.alignment_view import AlignmentView
from sproutgene.ui.alignment_worker import AlignmentWorker
from sproutgene.ui.trace_view import TraceView


logger = logging.getLogger(__name__)


class _AlignmentTaskDelivery(QObject):
    """GUI-affine task identity and result acknowledgement before worker cleanup."""

    def __init__(self, dialog, worker, thread, token):
        super().__init__(dialog)
        self.dialog, self.worker, self.thread, self.token = dialog, worker, thread, token

    def _active(self):
        return (self.dialog._task_delivery is self and self.dialog._worker is self.worker
                and self.dialog._thread is self.thread)

    @Slot(str, int)
    def status(self, message, progress):
        if self._active() and not self.token.is_cancelled:
            self.dialog._on_task_status_changed(message, progress)

    @Slot(object)
    def succeeded(self, result):
        if self._active():
            if self.token.is_cancelled:
                self.dialog._on_alignment_cancelled()
            else:
                self.dialog._on_alignment_succeeded(result)

    @Slot()
    def cancelled(self):
        if self._active():
            self.dialog._on_alignment_cancelled()

    @Slot(str)
    def failed(self, message):
        if self._active():
            if self.token.is_cancelled:
                self.dialog._on_alignment_cancelled()
            else:
                self.dialog._on_alignment_failed(message)

    @Slot()
    def worker_finished(self):
        # Signals to this GUI receiver are queued in emission order. Only after
        # their delivery can thread.finished safely delete the source QObject.
        self.thread.quit()

    @Slot()
    def thread_finished(self):
        # finished is emitted before native thread cleanup has fully returned.
        # Deleting QThread now can wait while holding Python's GIL, preventing
        # Shiboken from destroying worker wrappers in that same native thread.
        if not self.thread.wait(0):
            QTimer.singleShot(1, self, self.thread_finished)
            return
        if self._active():
            self.dialog._task_delivery = None
            self.dialog._on_task_finished()
        else:
            self.thread.deleteLater()
        self.deleteLater()


class AlignmentDialog(QDialog):
    """双序列与 Sanger 比对的非阻塞入口。"""

    reference_coordinate_selected = Signal(int)

    def __init__(self, parent=None, ref_seq: str = ""):
        super().__init__(parent)
        self.setWindowTitle("序列比对")
        self.setMinimumSize(800, 560)
        self._linked_reference = "".join(ref_seq.split()).upper()
        self._thread: QThread | None = None
        self._worker: AlignmentWorker | None = None
        self._task_delivery: _AlignmentTaskDelivery | None = None
        self._cancellation_token: CancellationToken | None = None
        self._last_result_reference = ""
        self._trace_record: TraceRecord | None = None
        self._trace_uses_reverse_complement = False

        layout = QVBoxLayout(self)
        tabs = QTabWidget()
        tabs.addTab(self._build_manual_tab(ref_seq), "手动比对")
        tabs.addTab(self._build_sanger_tab(ref_seq), "Sanger 测序比对")
        layout.addWidget(tabs)

        self._alignment_view = AlignmentView()
        self._alignment_view.window_changed.connect(self._on_window_changed)
        layout.addWidget(self._alignment_view, 1)
        self._trace_panel = self._build_trace_panel()
        layout.addWidget(self._trace_panel)
        layout.addLayout(self._build_result_navigation())
        layout.addLayout(self._build_task_status())

        button_box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        button_box.rejected.connect(self.reject)
        layout.addWidget(button_box)

    def _build_manual_tab(self, ref_seq: str) -> QWidget:
        widget = QWidget()
        layout = QVBoxLayout(widget)
        layout.addWidget(QLabel("参考序列 (5'→3'):"))
        self._ref_input = QTextEdit()
        self._ref_input.setPlainText(ref_seq)
        layout.addWidget(self._ref_input)

        layout.addWidget(QLabel("查询序列 (5'→3'):"))
        self._query_input = QTextEdit()
        layout.addWidget(self._query_input)

        parameter_layout = QHBoxLayout()
        parameter_layout.addWidget(QLabel("模式:"))
        self._manual_mode = QComboBox()
        self._manual_mode.addItem("全局 (global)", "global")
        self._manual_mode.addItem("局部 (local)", "local")
        parameter_layout.addWidget(self._manual_mode)
        parameter_layout.addWidget(QLabel("字母表:"))
        self._manual_alphabet = QComboBox()
        self._manual_alphabet.addItem("DNA（默认）", "DNA")
        self._manual_alphabet.addItem("RNA", "RNA")
        self._manual_alphabet.addItem("蛋白", "PROTEIN")
        parameter_layout.addWidget(self._manual_alphabet)
        parameter_layout.addWidget(QLabel("默认评分：match +1 / mismatch 0 / gap −1"))
        parameter_layout.addStretch(1)
        layout.addLayout(parameter_layout)

        self._manual_run_button = QPushButton("运行比对")
        self._manual_run_button.setStyleSheet("font-weight: bold; background: #d4edda;")
        self._manual_run_button.clicked.connect(self._run_pairwise)
        layout.addWidget(self._manual_run_button)
        return widget

    def _build_sanger_tab(self, ref_seq: str) -> QWidget:
        widget = QWidget()
        layout = QVBoxLayout(widget)

        reference_layout = QHBoxLayout()
        reference_layout.addWidget(QLabel("参考序列:"))
        self._sanger_ref = QTextEdit()
        self._sanger_ref.setMaximumHeight(60)
        self._sanger_ref.setPlainText(ref_seq)
        reference_layout.addWidget(self._sanger_ref)
        layout.addLayout(reference_layout)

        file_layout = QHBoxLayout()
        file_layout.addWidget(QLabel("测序文件 (.ab1):"))
        self._ab1_path = QLineEdit()
        self._ab1_path.setReadOnly(True)
        file_layout.addWidget(self._ab1_path)
        browse_button = QPushButton("浏览...")
        browse_button.clicked.connect(self._browse_ab1)
        file_layout.addWidget(browse_button)
        layout.addLayout(file_layout)

        self._sanger_run_button = QPushButton("比对 Sanger 测序")
        self._sanger_run_button.setStyleSheet("font-weight: bold; background: #d4edda;")
        self._sanger_run_button.clicked.connect(self._run_sanger)
        layout.addWidget(self._sanger_run_button)
        return widget

    def _build_result_navigation(self) -> QHBoxLayout:
        layout = QHBoxLayout()
        self._previous_window_button = QPushButton("上一窗口")
        self._previous_window_button.clicked.connect(self._alignment_view.previous_window)
        self._previous_window_button.setEnabled(False)
        layout.addWidget(self._previous_window_button)
        self._next_window_button = QPushButton("下一窗口")
        self._next_window_button.clicked.connect(self._alignment_view.next_window)
        self._next_window_button.setEnabled(False)
        layout.addWidget(self._next_window_button)
        layout.addWidget(QLabel("比对列:"))
        self._column_spin = QSpinBox()
        self._column_spin.setMinimum(1)
        self._column_spin.setMaximum(1)
        self._column_spin.setEnabled(False)
        self._column_spin.valueChanged.connect(self._on_alignment_column_changed)
        layout.addWidget(self._column_spin)
        self._coordinate_label = QLabel("参考: —  查询: —")
        layout.addWidget(self._coordinate_label)
        self._go_to_reference_button = QPushButton("定位到参考序列")
        self._go_to_reference_button.clicked.connect(self._go_to_reference_coordinate)
        self._go_to_reference_button.setEnabled(False)
        layout.addWidget(self._go_to_reference_button)
        layout.addStretch(1)
        return layout

    def _build_trace_panel(self) -> QWidget:
        panel = QWidget()
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)
        title_layout = QHBoxLayout()
        title_layout.addWidget(QLabel("Sanger 峰图（低质量/混合峰仅为提示）"))
        self._trace_info = QLabel()
        title_layout.addWidget(self._trace_info, 1)
        previous = QPushButton("峰图左移")
        previous.clicked.connect(lambda: self._trace_view.pan_left())
        title_layout.addWidget(previous)
        following = QPushButton("峰图右移")
        following.clicked.connect(lambda: self._trace_view.pan_right())
        title_layout.addWidget(following)
        zoom_out = QPushButton("−")
        zoom_out.setToolTip("缩小峰图")
        zoom_out.clicked.connect(lambda: self._trace_view.zoom_out())
        title_layout.addWidget(zoom_out)
        zoom_in = QPushButton("+")
        zoom_in.setToolTip("放大峰图")
        zoom_in.clicked.connect(lambda: self._trace_view.zoom_in())
        title_layout.addWidget(zoom_in)
        layout.addLayout(title_layout)
        self._trace_view = TraceView()
        self._trace_view.base_selected.connect(self._on_trace_base_selected)
        layout.addWidget(self._trace_view)
        panel.hide()
        return panel

    def _build_task_status(self) -> QHBoxLayout:
        layout = QHBoxLayout()
        self._task_status = QLabel("就绪")
        layout.addWidget(self._task_status)
        self._progress = QProgressBar()
        self._progress.setRange(0, 100)
        self._progress.setValue(0)
        layout.addWidget(self._progress, 1)
        self._cancel_button = QPushButton("取消")
        self._cancel_button.clicked.connect(self._cancel_active_task)
        self._cancel_button.setEnabled(False)
        layout.addWidget(self._cancel_button)
        return layout

    def _run_pairwise(self) -> None:
        self._clear_trace()
        self._start_alignment(
            AlignmentRequest(
                reference=self._ref_input.toPlainText(),
                query=self._query_input.toPlainText(),
                reference_id="Reference",
                query_id="Query",
                mode=self._manual_mode.currentData(),
                alphabet=self._manual_alphabet.currentData(),
            )
        )

    def _browse_ab1(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "打开测序文件", "", "ABI 测序文件 (*.ab1);;所有文件 (*)"
        )
        if path:
            self._ab1_path.setText(path)

    def _run_sanger(self) -> None:
        path = self._ab1_path.text()
        reference = self._sanger_ref.toPlainText()
        if not path:
            QMessageBox.warning(self, "提示", "请选择 .ab1 测序文件")
            return
        try:
            trace = load_ab1_trace(path)
        except Exception as exc:
            QMessageBox.warning(self, "读取失败", f"无法读取 Sanger 文件:\n{exc}")
            return
        self._set_trace_record(trace)
        if not reference.strip():
            self._alignment_view.show_message(
                f"测序文件: {trace.sample_name}\n序列长度: {len(trace.bases)} bp\n\n"
                "尚未提供参考序列，因此未执行比对，也不会显示“验证通过”。"
            )
            return
        forward_request = AlignmentRequest(
            reference=reference,
            query=trace.bases,
            reference_id="Reference",
            query_id=trace.sample_name,
            alphabet="DNA",
            mode="global",
        )
        reverse_request = AlignmentRequest(
            reference=reference,
            query=reverse_complement_bases(trace.bases),
            reference_id="Reference",
            query_id=f"{trace.sample_name} (反向互补)",
            alphabet="DNA",
            mode="global",
        )
        self._start_alignment(forward_request, alternate_request=reverse_request)

    def _start_alignment(
        self,
        request: AlignmentRequest,
        *,
        alternate_request: AlignmentRequest | None = None,
    ) -> None:
        if self._thread is not None:
            return
        self._cancellation_token = CancellationToken()
        self._thread = QThread(self)
        self._worker = AlignmentWorker(
            request, self._cancellation_token, alternate_request=alternate_request
        )
        self._worker.moveToThread(self._thread)
        delivery = _AlignmentTaskDelivery(self, self._worker, self._thread, self._cancellation_token)
        self._task_delivery = delivery
        self._thread.started.connect(self._worker.run)
        self._worker.status_changed.connect(delivery.status, Qt.ConnectionType.QueuedConnection)
        self._worker.succeeded.connect(delivery.succeeded, Qt.ConnectionType.QueuedConnection)
        self._worker.cancelled.connect(delivery.cancelled, Qt.ConnectionType.QueuedConnection)
        self._worker.failed.connect(delivery.failed, Qt.ConnectionType.QueuedConnection)
        self._worker.finished.connect(delivery.worker_finished, Qt.ConnectionType.QueuedConnection)
        self._thread.finished.connect(self._worker.deleteLater)
        self._thread.finished.connect(delivery.thread_finished, Qt.ConnectionType.QueuedConnection)
        self._set_task_controls(running=True)
        self._task_status.setText("正在准备比对…")
        self._progress.setValue(0)
        self._thread.start()

    def _cancel_active_task(self) -> None:
        if not self._cancellation_token or not self._thread or not self._thread.isRunning():
            return
        self._cancellation_token.cancel()
        self._task_status.setText("已请求取消，正在等待当前计算安全结束…")
        self._cancel_button.setEnabled(False)

    def _on_task_status_changed(self, message: str, progress: int) -> None:
        self._task_status.setText(message)
        self._progress.setValue(progress)

    def _on_alignment_succeeded(self, result) -> None:
        self._alignment_view.show_result(result)
        self._last_result_reference = result.request.reference
        self._trace_uses_reverse_complement = (
            self._trace_record is not None
            and result.request.query_id.endswith(" (反向互补)")
        )
        if result.status == "ok" and result.length:
            self._column_spin.blockSignals(True)
            self._column_spin.setMaximum(result.length)
            self._column_spin.setValue(1)
            self._column_spin.setEnabled(True)
            self._column_spin.blockSignals(False)
            self._on_alignment_column_changed(1)
        else:
            self._reset_coordinate_controls()
        self._task_status.setText(
            "比对完成（自动选择反向互补 read）"
            if self._trace_uses_reverse_complement else "比对完成"
        )
        self._progress.setValue(100)

    def _on_alignment_cancelled(self) -> None:
        self._alignment_view.show_message("比对已取消；未显示不完整结果。")
        self._reset_coordinate_controls()
        self._task_status.setText("比对已取消")
        self._progress.setValue(0)

    def _on_alignment_failed(self, message: str) -> None:
        logger.error("后台双序列比对失败: %s", message)
        self._alignment_view.show_message(f"比对失败：{message}")
        self._reset_coordinate_controls()
        self._task_status.setText("比对失败")
        self._progress.setValue(0)
        QMessageBox.warning(self, "比对失败", f"比对未完成，程序仍可继续使用。\n\n错误详情: {message}")

    def _on_task_finished(self) -> None:
        if self._thread:
            self._thread.deleteLater()
        self._thread = None
        self._worker = None
        self._cancellation_token = None
        self._set_task_controls(running=False)

    def _set_task_controls(self, *, running: bool) -> None:
        self._manual_run_button.setEnabled(not running)
        self._sanger_run_button.setEnabled(not running)
        self._cancel_button.setEnabled(running)

    def _on_window_changed(self, start: int, end: int, total: int) -> None:
        self._previous_window_button.setEnabled(start > 0)
        self._next_window_button.setEnabled(end < total)

    def _on_alignment_column_changed(self, one_based_column: int) -> None:
        column = one_based_column - 1
        try:
            reference_position, query_position = self._alignment_view.source_coordinates_at(column)
        except IndexError:
            self._coordinate_label.setText("参考: —  查询: —")
            self._go_to_reference_button.setEnabled(False)
            return
        self._alignment_view.set_window_start(column)
        if self._trace_record is not None and query_position is not None:
            trace_position = (
                len(self._trace_record.bases) - 1 - query_position
                if self._trace_uses_reverse_complement else query_position
            )
            self._trace_view.set_selected_base(trace_position)
        reference_label = "gap" if reference_position is None else f"{reference_position + 1:,}"
        query_label = "gap" if query_position is None else f"{query_position + 1:,}"
        self._coordinate_label.setText(f"参考: {reference_label}  查询: {query_label}")
        self._go_to_reference_button.setEnabled(
            reference_position is not None
            and self._last_result_reference == self._linked_reference
        )

    def _go_to_reference_coordinate(self) -> None:
        try:
            reference_position, _ = self._alignment_view.source_coordinates_at(
                self._column_spin.value() - 1
            )
        except IndexError:
            return
        if reference_position is not None and self._last_result_reference == self._linked_reference:
            self.reference_coordinate_selected.emit(reference_position)

    def _on_trace_base_selected(self, query_position: int) -> None:
        if self._trace_record is not None and self._trace_uses_reverse_complement:
            query_position = len(self._trace_record.bases) - 1 - query_position
        column = self._alignment_view.alignment_column_for_query_position(query_position)
        if column is None:
            return
        self._column_spin.setValue(column + 1)

    def _set_trace_record(self, trace: TraceRecord) -> None:
        self._trace_record = trace
        self._trace_uses_reverse_complement = False
        self._trace_view.set_trace(trace)
        self._trace_panel.show()
        summary: list[str] = []
        if trace.quality_available:
            low = trace.low_quality_indices()
            suggestion = trace.trim_suggestion()
            summary.append(f"低质量 Q<20: {len(low)}/{len(trace.bases)}")
            if suggestion is not None:
                summary.append(f"建议保留: {suggestion[0] + 1}–{suggestion[1]}")
        else:
            summary.append("未提供 Phred 质量")
        if trace.channels_available and trace.peak_locations_available:
            summary.append(f"候选混合峰: {len(trace.mixed_peak_indices())}")
        if trace.warnings:
            summary.append("；".join(trace.warnings))
        self._trace_info.setText(" | ".join(summary))

    def _clear_trace(self) -> None:
        self._trace_record = None
        self._trace_uses_reverse_complement = False
        self._trace_view.set_trace(None)
        self._trace_info.clear()
        self._trace_panel.hide()

    def _reset_coordinate_controls(self) -> None:
        self._column_spin.blockSignals(True)
        self._column_spin.setMaximum(1)
        self._column_spin.setValue(1)
        self._column_spin.setEnabled(False)
        self._column_spin.blockSignals(False)
        self._coordinate_label.setText("参考: —  查询: —")
        self._go_to_reference_button.setEnabled(False)

    def reject(self) -> None:
        """任务运行中先协作取消，避免销毁仍在运行的 QThread。"""
        if self._thread and self._thread.isRunning():
            self._cancel_active_task()
            return
        super().reject()
