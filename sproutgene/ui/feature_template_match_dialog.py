"""Modeless exact template search with owned cooperative worker lifetime."""
from copy import deepcopy
from dataclasses import replace
import json
import time

from PySide6.QtCore import QThread, QTimer, Qt, Signal, Slot
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QListWidget, QListWidgetItem,
                            QPushButton, QLabel, QProgressBar, QTableWidget, QTableWidgetItem,
                            QComboBox, QPlainTextEdit, QSpinBox, QDoubleSpinBox)

from sproutgene.core.tasks import CancellationToken
from sproutgene.core.feature_template_matching import match_feature_templates
from sproutgene.core.feature_template_annotations import preview_annotations, validate_annotation_selection
from sproutgene.ui.feature_library_dialog import library_file_stamp


class TemplateMatchWorker(QThread):
    progress = Signal(int, int)

    def __init__(self, record, snapshot, options, parent=None):
        super().__init__(parent)
        self.record, self.snapshot, self.options = record, snapshot, options
        self.token = CancellationToken()
        self.result, self.rows, self.error = None, (), ""

    def run(self):
        try:
            deadline = time.monotonic() + self.options["timeout_seconds"]
            def check_cancel():
                self.token.raise_if_cancelled()
                if time.monotonic() >= deadline:raise TimeoutError("注释预览超出时间预算")
            self.result = match_feature_templates(str(self.record.seq), self.snapshot.library,
                                                 topology=self.record.annotations.get("topology", "linear"),
                                                 library_sha256=self.snapshot.file_sha256, cancellation=self.token,
                                                 progress=self.progress.emit, **self.options)
            self.rows = preview_annotations(self.record, self.result, check_cancel=check_cancel)
        except Exception as exc:
            self.error = str(exc)
            if self.result is not None:
                reason = "cancelled" if self.token.is_cancelled else ("timeout" if isinstance(exc, TimeoutError) else "failed")
                self.result = replace(self.result, complete=False, reason=reason, diagnostic=self.error)


class FeatureTemplateMatchDialog(QDialog):
    def __init__(self, store, *, source_provider, current_context, apply_callback, busy=None,
                 locate=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("从模板检出特征")
        self.resize(1050, 780)
        self.store, self.source_provider, self.current_context = store, source_provider, current_context
        self.apply_callback, self.busy, self.locate = apply_callback, busy or (lambda: False), locate
        self._worker = None
        self._closing = False
        self._cancel_requested = False
        self._invalid = False
        self._context = None
        self.snapshot, self.result, self.rows, self.record = None, None, (), None
        self.choices = {}
        self._updating = False
        layout = QVBoxLayout(self)
        self.source_label = QLabel()
        layout.addWidget(self.source_label)
        self.templates = QListWidget()
        self.templates.setMaximumHeight(110)
        layout.addWidget(self.templates)
        controls = QHBoxLayout()
        self.reload_button = QPushButton("重新加载模板")
        self.reload_button.clicked.connect(self.reload)
        controls.addWidget(self.reload_button)
        for text, checked in (("全选模板", True), ("全不选", False)):
            button = QPushButton(text)
            button.clicked.connect(lambda _=False, c=checked: self._select_templates(c))
            controls.addWidget(button)
        self.limit = QSpinBox()
        self.limit.setRange(1, 5000)
        self.limit.setValue(5000)
        self.budget = QDoubleSpinBox()
        self.budget.setRange(0.001, 300)
        self.budget.setDecimals(3)
        self.budget.setValue(30)
        controls.addWidget(QLabel("结果上限"))
        controls.addWidget(self.limit)
        controls.addWidget(QLabel("预算（秒）"))
        controls.addWidget(self.budget)
        self.run_button = QPushButton("开始匹配")
        self.run_button.clicked.connect(self.start)
        controls.addWidget(self.run_button)
        layout.addLayout(controls)
        task = QHBoxLayout()
        self.progress = QProgressBar()
        self.progress.setRange(0, 100)
        task.addWidget(self.progress)
        self.cancel_button = QPushButton("取消匹配")
        self.cancel_button.clicked.connect(self.cancel)
        self.cancel_button.setEnabled(False)
        task.addWidget(self.cancel_button)
        layout.addLayout(task)
        self.status = QLabel()
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        self.table = QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(["添加", "模板/版本/类型", "坐标", "长度", "匹配方向", "注释链", "状态"])
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemChanged.connect(self.refresh_apply)
        self.table.currentCellChanged.connect(self.show_preview)
        layout.addWidget(self.table, 1)
        selection_controls = QHBoxLayout()
        for text, callback in (("勾选全部可添加", lambda: self._select_candidates(True)),
                               ("清空勾选", lambda: self._select_candidates(False)),
                               ("回文统一设为正链", lambda: self.set_palindrome_direction(1)),
                               ("回文统一设为负链", lambda: self.set_palindrome_direction(-1))):
            button = QPushButton(text)
            button.clicked.connect(callback)
            selection_controls.addWidget(button)
        layout.addLayout(selection_controls)
        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        self.preview.setMaximumHeight(220)
        layout.addWidget(self.preview)
        self.selection_status = QLabel()
        layout.addWidget(self.selection_status)
        buttons = QHBoxLayout()
        self.apply_button = QPushButton("添加勾选注释（0 条）")
        self.apply_button.clicked.connect(self.apply_selected)
        self.apply_button.setEnabled(False)
        close = QPushButton("取消并关闭")
        close.clicked.connect(self.reject)
        buttons.addWidget(self.apply_button)
        buttons.addWidget(close)
        layout.addLayout(buttons)
        # Return inside result cells must never reload and discard a preview.
        for button in self.findChildren(QPushButton):
            button.setAutoDefault(False)
            button.setDefault(False)
        self._timer = QTimer(self)
        self._timer.setInterval(250)
        self._timer.timeout.connect(self.check_context)
        self.reload()
        self._timer.start()

    @property
    def running(self):
        return self._worker is not None  # Includes queued finished delivery.

    def invalidate(self, reason):
        self._invalid = True
        self.apply_button.setEnabled(False)
        self.status.setText(f"结果已失效：{reason}；请重新加载并匹配。")
        if self._worker is not None:
            self._worker.token.cancel()

    def check_context(self):
        if self._context is not None and self._context != self.current_context():
            self.invalidate("当前文档、注释或所属窗口已变化")
        if self.snapshot is not None and library_file_stamp(self.store) != self._stamp:
            self.invalidate("本地模板库已变化")
        self.refresh_apply()

    def library_changed(self, snapshot):
        if self.snapshot is not None and self.snapshot != snapshot:
            self.invalidate("本地模板库修订已变化")

    def reload(self):
        if self.running:
            return
        self.result, self.rows, self.choices = None, (), {}
        self.table.setRowCount(0)
        self.preview.clear()
        self.apply_button.setEnabled(False)
        self._context = None
        self._invalid = False
        self.templates.clear()
        try:
            self.snapshot = self.store.load()
            self._stamp = library_file_stamp(self.store)
            for template in self.snapshot.library.templates:
                item = QListWidgetItem(f"{template.name} · {template.feature_type} · {len(template.sequence)} bp · v{template.template_version}")
                item.setData(Qt.ItemDataRole.UserRole, template.template_id)
                item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(Qt.CheckState.Unchecked)
                self.templates.addItem(item)
            self.status.setText("请选择本次模板；新命中不会自动勾选。" if self.templates.count() else "本地模板库为空，请先建立模板。")
            self.run_button.setEnabled(bool(self.templates.count()))
        except Exception as exc:
            self.snapshot = None
            self.status.setText(f"加载失败：{exc}；未清空原库。")
            self.run_button.setEnabled(False)

    def _select_templates(self, checked):
        if not self.running:
            for index in range(self.templates.count()):
                self.templates.item(index).setCheckState(Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked)

    def start(self):
        if self.running or self.snapshot is None:
            return
        self.apply_button.setEnabled(False)
        self._invalid = True
        self.result, self.rows, self.choices = None, (), {}
        self.table.setRowCount(0)
        self.preview.clear()
        try:
            selected_ids = [self.templates.item(i).data(Qt.ItemDataRole.UserRole)
                            for i in range(self.templates.count()) if self.templates.item(i).checkState() == Qt.CheckState.Checked]
            if not selected_ids:
                raise ValueError("请至少选择一个模板")
            if self.store.load() != self.snapshot:
                raise ValueError("本地库已变化，请重新加载")
            record, project = self.source_provider()
            self._stamp = library_file_stamp(self.store)
            self.record = deepcopy(record)
            self._context = self.current_context()
            self._invalid = False
            self._cancel_requested = False
            self.result, self.rows, self.choices = None, (), {}
            self.table.setRowCount(0)
            self.preview.clear()
            self.progress.setValue(0)
            self.source_label.setText(f"{record.name} · {len(record):,} bp · {project.current.topology} · 库修订 {self.snapshot.library.library_revision}")
            options = dict(template_ids=selected_ids, max_matches=self.limit.value(), timeout_seconds=self.budget.value(),
                           context={"project_id": project.project_id, "version": project.current.version_id,
                                    "session_token": repr(self._context[:3])})
            self._worker = TemplateMatchWorker(self.record, self.snapshot, options, self)
            self._worker.progress.connect(self._on_progress)
            self._worker.finished.connect(self._on_finished)
            self.run_button.setEnabled(False)
            self.reload_button.setEnabled(False)
            self.templates.setEnabled(False)
            self.apply_button.setEnabled(False)
            self.cancel_button.setEnabled(True)
            self.status.setText(f"正在匹配：0/{len(selected_ids)} 模板")
            self._worker.start()
        except Exception as exc:
            self.status.setText(f"匹配不能开始：{exc}")

    @Slot(int, int)
    def _on_progress(self, done, total):
        if not self._invalid:
            self.progress.setValue(round(100 * done / total) if total else 0)
            self.status.setText(f"正在匹配：{done}/{total} 模板")

    @Slot()
    def _on_finished(self):
        worker = self.sender()
        if worker is self._worker and worker is not None:
            self._finalize_worker(worker)

    def _finalize_worker(self, worker):
        if worker is not self._worker:
            return
        # finished() precedes native thread-local/Shiboken destruction. Keep the
        # owner alive and the GUI responsive until a nonblocking join succeeds.
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda: self._finalize_worker(worker))
            return
        self._worker = None
        self.run_button.setEnabled(self.snapshot is not None and bool(self.templates.count()))
        self.reload_button.setEnabled(True)
        self.templates.setEnabled(True)
        self.cancel_button.setEnabled(False)
        if worker is not None:
            self.result, self.rows = worker.result, worker.rows
            if self._cancel_requested and self.result is not None and self.result.complete:
                self.result = replace(self.result, complete=False, reason="cancelled", diagnostic="用户已取消本次请求")
            error = worker.error
            worker.deleteLater()
            self.check_context()
            if not self._invalid:
                self.status.setText(f"结果不完整：{error}" if error else
                                    f"{self.result.message}；已完成 {self.result.completed_templates}/{self.result.requested_templates} 模板")
                if error:
                    self._invalid = True
                else:
                    self.populate()
        if self._closing:
            self._timer.stop()
            super().reject()

    def cancel(self):
        if self._worker is not None:
            self._cancel_requested = True
            self._worker.token.cancel()
            self._invalid = True
            self.cancel_button.setEnabled(False)
            self.status.setText("已请求取消；结果不完整，不能添加注释。")

    def populate(self):
        checked = {self.rows[i].match for i in range(min(self.table.rowCount(), len(self.rows)))
                   if self.table.item(i, 0) and self.table.item(i, 0).checkState() == Qt.CheckState.Checked}
        self._updating = True
        try:
            self.table.setRowCount(len(self.rows))
            for index, row in enumerate(self.rows):
                match = row.match
                template = self.result.library.get(match.template_id)
                item = QTableWidgetItem()
                item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable |
                              (Qt.ItemFlag.ItemIsUserCheckable if row.can_select else Qt.ItemFlag.NoItemFlags))
                item.setCheckState(Qt.CheckState.Checked if row.can_select and match in checked else Qt.CheckState.Unchecked)
                self.table.setItem(index, 0, item)
                coordinate = f"{match.start0 + 1}–{match.end0}"
                if match.wraps_origin:
                    coordinate = f"{match.start0 + 1}–{self.result.sequence_length}, 1–{match.end0}（跨原点）"
                self.table.setItem(index, 1, QTableWidgetItem(f"{template.name} v{template.template_version} · {template.feature_type}"))
                self.table.setItem(index, 2, QTableWidgetItem(coordinate))
                self.table.setItem(index, 3, QTableWidgetItem(f"{match.length} bp"))
                self.table.setItem(index, 4, QTableWidgetItem("双向/回文" if match.is_palindromic else
                                                            ("正向" if match.match_strand == 1 else "反向互补")))
                if match.requires_orientation_choice:
                    combo = QComboBox()
                    for label, value in (("待确认", "pending"), ("正链", 1), ("负链", -1), ("无方向", None)):
                        combo.addItem(label, value)
                    if match in self.choices:
                        combo.setCurrentIndex(combo.findData(self.choices[match]))
                    combo.currentIndexChanged.connect(lambda _=0, m=match, c=combo: self.choose_direction(m, c.currentData()))
                    self.table.setCellWidget(index, 5, combo)
                else:
                    self.table.setItem(index, 5, QTableWidgetItem("无方向" if match.annotation_strand is None else
                                                                ("正链" if match.annotation_strand == 1 else "负链")))
                self.table.setItem(index, 6, QTableWidgetItem(row.detail))
            self.table.resizeColumnsToContents()
        finally:
            self._updating = False
        self.refresh_apply()

    def choose_direction(self, match, choice):
        if choice == "pending":
            self.choices.pop(match, None)
        else:
            self.choices[match] = choice
        self._refresh_orientation_rows()

    def set_palindrome_direction(self, strand):
        if self.result is None or self.running or self._invalid:
            return
        for index, row in enumerate(self.rows):
            if row.match.requires_orientation_choice:
                self.choices[row.match] = strand
                combo = self.table.cellWidget(index, 5)
                combo.blockSignals(True)
                combo.setCurrentIndex(combo.findData(strand))
                combo.blockSignals(False)
        self._refresh_orientation_rows()

    def _select_candidates(self, checked):
        if self.running or self._invalid:
            return
        self._updating = True
        try:
            for index, row in enumerate(self.rows):
                self.table.item(index, 0).setCheckState(Qt.CheckState.Checked if checked and row.can_select
                                                      else Qt.CheckState.Unchecked)
        finally:
            self._updating = False
        self.refresh_apply()

    def _refresh_orientation_rows(self):
        self.rows = preview_annotations(self.record, self.result, orientation_choices=self.choices)
        # Keep the emitting combo alive through its currentIndexChanged callback.
        self._updating = True
        try:
            for index, row in enumerate(self.rows):
                item = self.table.item(index, 0)
                item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable |
                              (Qt.ItemFlag.ItemIsUserCheckable if row.can_select else Qt.ItemFlag.NoItemFlags))
                if not row.can_select:
                    item.setCheckState(Qt.CheckState.Unchecked)
                self.table.item(index, 6).setText(row.detail)
        finally:
            self._updating = False
        self.refresh_apply()
        self.show_preview()

    def selected_matches(self):
        return tuple(self.rows[i].match for i in range(self.table.rowCount())
                     if self.table.item(i, 0).checkState() == Qt.CheckState.Checked)

    def refresh_apply(self, *_):
        if self._updating:
            return
        selected = self.selected_matches()
        valid = False
        message = "请勾选可添加项；回文需确认方向，同一注释候选只能选一个。"
        if self.result is not None and not self._invalid and not self.running and not self.busy():
            try:
                validate_annotation_selection(self.result, selected, self.rows, orientation_choices=self.choices)
                valid = True
            except Exception as exc:
                message = str(exc)
        self.selection_status.setText(message)
        self.apply_button.setText(f"添加勾选注释（{len(selected)} 条）")
        self.apply_button.setEnabled(valid)

    def show_preview(self, *_):
        index = self.table.currentRow()
        if not 0 <= index < len(self.rows):
            return
        row, template = self.rows[index], self.result.library.get(self.rows[index].match.template_id)
        if row.location is None:
            content = row.detail + "\n模板完整序列：\n" + template.sequence
        else:
            sequence = str(row.location.extract(self.record.seq))
            content = f"{row.detail}\n位置：{row.location}\n注释链：{row.location.strand}\n完整提取序列：\n{sequence}\n"
            if template.feature_type == "CDS":
                content += "CDS：不继承旧翻译/阅读框；添加后需复核。\n"
        self.preview.setPlainText(content + "\n模板完整快照：\n" + json.dumps(template.as_dict(), ensure_ascii=False, indent=2))
        if self.locate and self._context == self.current_context():
            self.locate(row.match.start0)

    def apply_selected(self):
        self.check_context()
        if not self.apply_button.isEnabled():
            return False
        try:
            count = self.apply_callback(self.result, self.selected_matches(), self.choices, self._context, self.snapshot)
            self._invalid = True
            self.apply_button.setEnabled(False)
            self.status.setText(f"已添加 {count} 条注释；可撤销。请重新匹配后继续添加。")
            return True
        except Exception as exc:
            self.status.setText(f"添加失败：{exc}；文档保留提交前状态。")
            self.apply_button.setEnabled(False)
            return False

    def reject(self):
        if self.running:
            self._closing = True
            self.cancel()
            return
        self._timer.stop()
        super().reject()

    def closeEvent(self, event):
        if self.running:
            self._closing = True
            self.cancel()
            event.ignore()
        else:
            self._timer.stop()
            super().closeEvent(event)
