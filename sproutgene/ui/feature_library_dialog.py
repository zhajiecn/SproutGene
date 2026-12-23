"""Local template management. CRUD affects the library, never a document."""
import json

from sproutgene.ui.tool_windows import confirm_edit
from PySide6.QtCore import QTimer, Signal
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QFormLayout, QLineEdit,
                            QPlainTextEdit, QComboBox, QCheckBox, QPushButton, QLabel,
                            QListWidget, QMessageBox)

from sproutgene.core.feature_templates import (
    TemplateSource, create_template, edit_template, reverse_complement, qualifiers_dict,
)


def library_file_stamp(store):
    try:
        stat = store.path.stat()
        return stat.st_ino, stat.st_size, stat.st_mtime_ns
    except FileNotFoundError:
        return None
    except OSError as exc:
        return "error", str(exc)


def _json_pairs(pairs):
    value = {}
    for key, item in pairs:
        if key in value:
            raise ValueError("限定词 JSON 包含重复字段")
        value[key] = item
    return value


class TemplateEditorDialog(QDialog):
    def __init__(self, *, template=None, editing=False, save_callback, parent=None):
        super().__init__(parent)
        self.setWindowTitle("编辑特征模板" if editing else "新建特征模板")
        self.resize(720, 700)
        self.original, self.editing, self.save_callback = template, editing, save_callback
        self.staged_template = None
        layout = QVBoxLayout(self)
        form = QFormLayout()
        self.name = QLineEdit(template.name if template else "")
        self.type_name = QLineEdit(template.feature_type if template else "misc_feature")
        self.sequence = QPlainTextEdit(template.sequence if template else "")
        self.sequence.setMaximumHeight(150)
        self.policy = QComboBox()
        self.policy.addItem("有方向：功能序列 5′→3′", "oriented")
        self.policy.addItem("无方向：参考路径 5′→3′", "unstranded")
        if template:
            self.policy.setCurrentIndex(self.policy.findData(template.strand_policy))
        self.qualifiers = QPlainTextEdit(json.dumps(qualifiers_dict(template.qualifiers) if template else {},
                                                   ensure_ascii=False, indent=2))
        self.qualifiers.setMaximumHeight(100)
        self.manual = QCheckBox("将修改后的序列明确记为手动来源")
        self.manual.setVisible(bool(template and template.source.kind != "manual"))
        for label, widget in (("名称", self.name), ("类型", self.type_name), ("DNA", self.sequence),
                              ("方向", self.policy), ("限定词 JSON", self.qualifiers)):
            form.addRow(label, widget)
        layout.addLayout(form)
        layout.addWidget(self.manual)
        layout.addWidget(QLabel("仅允许 note、gene、product、function、db_xref。精确序列不代表功能已验证。"))
        self.message = QLabel()
        self.message.setWordWrap(True)
        layout.addWidget(self.message)
        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        layout.addWidget(self.preview, 1)
        buttons = QHBoxLayout()
        self.save_button = QPushButton("保存模板")
        self.save_button.clicked.connect(self.save)
        cancel = QPushButton("取消")
        cancel.clicked.connect(self.reject)
        buttons.addWidget(self.save_button)
        buttons.addWidget(cancel)
        layout.addLayout(buttons)
        self._previous_policy = self.policy.currentData()
        self.policy.currentIndexChanged.connect(self._change_policy)
        for widget in (self.name, self.type_name):
            widget.textChanged.connect(self.refresh)
        self.sequence.textChanged.connect(self.refresh)
        self.qualifiers.textChanged.connect(self.refresh)
        self.manual.toggled.connect(self.refresh)
        self.refresh()

    def _change_policy(self):
        policy = self.policy.currentData()
        if self.original and self.original.source.strand == -1 and policy != self._previous_policy:
            text = "".join(self.sequence.toPlainText().split()).upper()
            if text and not set(text) - set("ACGT"):
                self.sequence.setPlainText(reverse_complement(text))
        self._previous_policy = policy
        self.refresh()

    def refresh(self):
        try:
            qualifiers = json.loads(self.qualifiers.toPlainText(), object_pairs_hook=_json_pairs)
            sequence = self.sequence.toPlainText()
            source = self.original.source if self.original else TemplateSource()
            if self.manual.isChecked():
                source = TemplateSource()
            # A policy change can only preserve historical source for the exact
            # reverse-complement conversion; arbitrary edits require manual source.
            if self.original and source.kind != "manual":
                normalized = "".join(sequence.split()).upper()
                allowed = {self.original.sequence}
                if self.policy.currentData() != self.original.strand_policy and source.strand == -1:
                    allowed.add(reverse_complement(self.original.sequence))
                if normalized not in allowed:
                    raise ValueError("来源模板的碱基已修改，请重新提取或勾选手动来源")
            values = dict(name=self.name.text(), sequence=sequence, feature_type=self.type_name.text(),
                          strand_policy=self.policy.currentData(), qualifiers=qualifiers, source=source)
            self.staged_template = edit_template(self.original, **values) if self.editing else create_template(**values)
            self.preview.setPlainText(json.dumps(self.staged_template.as_dict(), ensure_ascii=False, indent=2))
            self.message.setText("模板合法；来源与被排除的旧限定词见完整预览。" +
                                 (" 短于 12 bp，可能多处命中。" if len(self.staged_template.sequence) < 12 else ""))
            self.save_button.setEnabled(not self.editing or self.staged_template != self.original)
        except Exception as exc:
            self.staged_template = None
            self.preview.clear()
            self.message.setText(str(exc))
            self.save_button.setEnabled(False)

    def save(self):
        self.refresh()
        if self.staged_template is None or not self.save_button.isEnabled():
            return
        try:
            self.save_callback(self.staged_template)
        except Exception as exc:
            self.message.setText(f"保存失败：{exc}；输入保留，请核对或取消后重新加载。")
            return
        self.accept()


class FeatureLibraryDialog(QDialog):
    changed = Signal(object)

    def __init__(self, store, *, source_provider=None, source_available=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("本地特征模板库")
        self.resize(780, 620)
        self.store, self.source_provider, self.source_available = store, source_provider, source_available
        self.snapshot = None
        self._ids = []
        layout = QVBoxLayout(self)
        self.query = QLineEdit()
        self.query.setPlaceholderText("按名称检索本地模板…")
        self.query.textChanged.connect(self.refresh_list)
        layout.addWidget(self.query)
        self.list = QListWidget()
        self.list.currentRowChanged.connect(self._show_template)
        layout.addWidget(self.list)
        buttons = QHBoxLayout()
        self.new_button = QPushButton("新建…")
        self.edit_button = QPushButton("编辑…")
        self.delete_button = QPushButton("删除…")
        self.selection_button = QPushButton("从选区建立…")
        self.feature_button = QPushButton("从特征建立…")
        self.reload_button = QPushButton("重新加载")
        for button in (self.new_button, self.edit_button, self.delete_button, self.selection_button,
                       self.feature_button, self.reload_button):
            buttons.addWidget(button)
        self.new_button.clicked.connect(lambda: self.open_editor())
        self.edit_button.clicked.connect(self.edit_selected)
        self.delete_button.clicked.connect(self.delete_selected)
        self.selection_button.clicked.connect(lambda: self.from_source("selection"))
        self.feature_button.clicked.connect(lambda: self.from_source("feature"))
        self.reload_button.clicked.connect(self.reload)
        layout.addLayout(buttons)
        self.detail = QPlainTextEdit()
        self.detail.setReadOnly(True)
        layout.addWidget(self.detail, 1)
        self.message = QLabel()
        self.message.setWordWrap(True)
        layout.addWidget(self.message)
        close = QPushButton("关闭")
        close.clicked.connect(self.reject)
        layout.addWidget(close)
        self._timer = QTimer(self)
        self._timer.setInterval(300)
        self._timer.timeout.connect(self._poll)
        self.reload()
        self._timer.start()

    def reload(self):
        try:
            self.snapshot = self.store.load()
            self.message.setText(f"本地库修订 {self.snapshot.library.library_revision}；不修改项目或撤销历史。" +
                                 ("空库，请新建或从选区/特征建立模板。" if not self.snapshot.library.templates else ""))
        except Exception as exc:
            self.snapshot = None
            self.message.setText(f"模板库加载失败：{exc}；未清空或覆盖原文件。")
        self._stamp = library_file_stamp(self.store)
        self.refresh_list()

    def _poll(self):
        if self.isVisible() and library_file_stamp(self.store) != self._stamp:
            self.reload()
        available = self.source_available or (lambda kind: False)
        self.selection_button.setEnabled(self.snapshot is not None and available("selection"))
        self.feature_button.setEnabled(self.snapshot is not None and available("feature"))

    def refresh_list(self):
        self._ids = []
        self.list.clear()
        if self.snapshot is not None:
            for template in self.snapshot.library.templates:
                if self.query.text().strip().casefold() in template.name.casefold():
                    self._ids.append(template.template_id)
                    self.list.addItem(f"{template.name} · {template.feature_type} · {len(template.sequence)} bp · "
                                      f"{'有方向' if template.strand_policy == 'oriented' else '无方向'} · v{template.template_version}")
        self.new_button.setEnabled(self.snapshot is not None)
        self.list.setCurrentRow(0 if self._ids else -1)
        self._show_template(self.list.currentRow())
        available = self.source_available or (lambda kind: False)
        self.selection_button.setEnabled(self.snapshot is not None and available("selection"))
        self.feature_button.setEnabled(self.snapshot is not None and available("feature"))

    def selected_template(self):
        row = self.list.currentRow()
        return self.snapshot.library.get(self._ids[row]) if self.snapshot and 0 <= row < len(self._ids) else None

    def _show_template(self, _row):
        template = self.selected_template()
        self.detail.setPlainText(json.dumps(template.as_dict(), ensure_ascii=False, indent=2) if template else "")
        self.edit_button.setEnabled(template is not None)
        self.delete_button.setEnabled(template is not None)

    def open_editor(self, template=None, *, editing=False):
        if self.snapshot is None:
            return
        expected = self.snapshot
        def save(candidate):
            if editing:
                updated = self.store.edit(template.template_id, expected=expected, name=candidate.name,
                                          sequence=candidate.sequence, feature_type=candidate.feature_type,
                                          strand_policy=candidate.strand_policy, qualifiers=qualifiers_dict(candidate.qualifiers),
                                          source=candidate.source)
            else:
                updated = self.store.create(candidate, expected=expected)
            self.changed.emit(updated)
            self.reload()
        dialog = TemplateEditorDialog(template=template, editing=editing, save_callback=save, parent=self)
        try:
            return confirm_edit(dialog)
        finally:
            dialog.deleteLater()

    def edit_selected(self):
        template = self.selected_template()
        if template:
            self.open_editor(template, editing=True)

    def from_source(self, kind):
        try:
            template = self.source_provider(kind) if self.source_provider else None
            if template is not None:
                return self.open_editor(template)
        except Exception as exc:
            self.message.setText(f"来源提取失败：{exc}")

    def delete_selected(self):
        template, expected = self.selected_template(), self.snapshot
        if template is None:
            return
        if QMessageBox.question(self, "删除模板", f"删除 {template.name} v{template.template_version}？\n已有项目注释保留。",
                                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
                                QMessageBox.StandardButton.Cancel) != QMessageBox.StandardButton.Yes:
            return
        try:
            updated = self.store.delete(template.template_id, expected=expected)
            self.changed.emit(updated)
            self.reload()
        except Exception as exc:
            self.message.setText(f"删除失败：{exc}；原库保留。")
