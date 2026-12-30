"""Commands use the current session owner, including after moving a tab."""

from dataclasses import replace

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QHBoxLayout,
    QInputDialog,
    QMenu,
    QMessageBox,
    QPushButton,
    QWidget,
)

from sproutgene.core.commands import CallableCommand
from sproutgene.core.document_session import DocumentSession
from sproutgene.core.molecule_edits import edit, independent
from sproutgene.core.molecule_type import LABELS


def apply_snapshot(session, doc, state):
    w = session.owner
    if w._active_session is not session or w._save_in_progress:
        raise ValueError("当前文档不可编辑")
    session.preview = doc
    session.view_state = state.copy()
    w._browser.bind(doc, state)
    if state.get("ranges"):
        w._browser.letters.reveal(state["ranges"][0][0])
    w._update_modified_state()


class MoleculeEditor(QWidget):
    def __init__(self, window):
        super().__init__()
        self.w = window
        self.b = window._browser
        self.row = QHBoxLayout(self)
        self.row.setContentsMargins(0, 0, 0, 0)
        self.clone = self.button("创建可编辑副本", lambda: self.new(copy=True))
        self.operations = QMenu(self)
        self.edit_button = self.button("编辑序列")
        self.edit_button.setMenu(self.operations)
        for op in ["在选区前插入", "在选区后插入", "替换", "删除", "剪切", "粘贴"]:
            self.operations.addAction(op, lambda checked=False, x=op: self.run(x))
        self.annotations = self.button("特征")
        features = QMenu(self.annotations)
        self.annotations.setMenu(features)
        for key in ("新增", "修改", "删除"):
            features.addAction(key + "特征…", lambda checked=False, k=key: self.annotation(k))
        self.undo = self.button("撤销", window._on_undo)
        self.redo = self.button("重做", window._on_redo)
        self.save = self.button("保存", window._on_save)
        self.row.addStretch()
        self.exports = self.button("导出")
        outputs = QMenu(self.exports)
        outputs.addAction("完整线性图谱…", self.export_map)
        outputs.addSeparator()
        outputs.addAction("FASTA…", lambda: self.export("fasta"))
        outputs.addAction("GenBank…", lambda: self.export("gb"))
        self.exports.setMenu(outputs)
        self.b.letters.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.b.letters.customContextMenuRequested.connect(self.context)
        self.b.letters.installEventFilter(self)

    def button(self, label, handler=None):
        button = QPushButton(label)
        if handler:
            button.clicked.connect(handler)
        self.row.addWidget(button)
        return button

    def context(self, point):
        if self.w._active_session.editable_molecule:
            menu = QMenu(self)
            menu.addAction("复制", self.b.copy)
            menu.addActions(self.operations.actions())
            menu.exec(self.b.letters.viewport().mapToGlobal(point))
            menu.deleteLater()

    def eventFilter(self, obj, event):
        from PySide6.QtCore import QEvent

        if (
            obj is self.b.letters
            and event.type() == QEvent.Type.KeyPress
            and self.w._active_session.editable_molecule
        ):
            for key, handler in (
                (QKeySequence.StandardKey.Undo, self.w._on_undo),
                (QKeySequence.StandardKey.Redo, self.w._on_redo),
                (QKeySequence.StandardKey.Save, self.w._on_save),
            ):
                if event.matches(key):
                    handler()
                    return True
            for key, op in [
                (QKeySequence.StandardKey.Cut, "剪切"),
                (QKeySequence.StandardKey.Paste, "粘贴"),
            ]:
                if event.matches(key):
                    self.run(op)
                    return True
            if event.key() in (Qt.Key.Key_Backspace, Qt.Key.Key_Delete):
                self.run("删除")
                return True
        return super().eventFilter(obj, event)

    def sync(self):
        session = self.w._active_session
        enabled = session.editable_molecule
        self.clone.setVisible(
            bool(session.preview and session.preview.kind != "DNA" and not enabled)
        )
        for button in (self.edit_button, self.undo, self.redo, self.save, self.annotations):
            button.setVisible(enabled)
        self.undo.setEnabled(session.undo_stack.can_undo)
        self.redo.setEnabled(session.undo_stack.can_redo)

    def new(self, kind=None, *, copy=False):
        doc = self.w._active_session.preview if copy else None
        if copy:
            if not doc or doc.kind == "DNA":
                return
            kind = doc.kind
        default = (doc.record.id[:90] + " 副本") if copy else ("新建" + LABELS[kind])
        name, ok = QInputDialog.getText(self.w, "创建独立文档", "文档名称", text=default)
        if not ok:
            return
        text = ""
        if not copy:
            text, ok = QInputDialog.getMultiLineText(self.w, default, "输入一条纯序列")
            if not ok:
                return
        try:
            result = independent(kind, name, text, doc.record if doc else None)
        except ValueError as exc:
            QMessageBox.warning(self.w, "无法创建", str(exc))
            return
        self.w._add_document(DocumentSession(preview=result))

    def commit(self, session, doc, description, **updates):
        if self.w._active_session is not session or not session.editable_molecule:
            return
        old = session.preview
        if doc is old:
            return
        before = self.b.snapshot()
        after = {**before, **updates}
        session.undo_stack.execute(
            CallableCommand(
                description,
                lambda: apply_snapshot(session, doc, after),
                lambda: apply_snapshot(session, old, before),
            )
        )
        self.w._refresh_undo_redo_actions()
        self.sync()

    def run(self, op):
        session = self.w._active_session
        if not session.editable_molecule or self.w._save_in_progress:
            return
        doc = session.preview
        r = self.b.ranges
        try:
            if len(r) > 1:
                raise ValueError("请先选择连续的一段序列")
            if not r and op not in ("在选区前插入", "在选区后插入", "粘贴"):
                raise ValueError("请先选中要编辑的序列")
            a, b = r[0] if r else (len(doc.record),) * 2
            insert = ""
            if op == "在选区前插入":
                a = b = a if r else 0
            if op == "在选区后插入":
                a = b
            if op == "粘贴":
                insert = QApplication.clipboard().text()
            elif op not in ("删除", "剪切"):
                insert, ok = QInputDialog.getMultiLineText(self.w, op, "输入" + doc.label + "序列")
                if not ok:
                    return
            if not insert.strip() and op not in ("删除", "剪切"):
                raise ValueError("未提供序列，未修改文档")
            if self.w._active_session is not session or session.preview is not doc:
                return
            result = edit(doc, a, b, insert)
            if op == "剪切":
                self.w._write_cut_clipboard(str(doc.record.seq[a:b]))
            end = a + len("".join(insert.split()))
            self.commit(
                session, result, op, ranges=((a, end),) if end > a else (), feature=-1, tab=1
            )
        except (ValueError, RuntimeError) as exc:
            QMessageBox.warning(self.w, "无法编辑", str(exc))

    def export(self, fmt):
        from pathlib import Path

        from PySide6.QtWidgets import QFileDialog

        from sproutgene.core.molecule_project import export

        session = self.w._active_session
        doc = session.preview
        if not doc or self.w._save_in_progress:
            return
        warning = (
            "FASTA 仅保存序列和标题，不能保留特征、配色或可靠的分子类型。"
            if fmt == "fasta"
            else "GenBank 可能规范化大小写、名称或注释文本，不保存视图设置。"
        )
        if (
            QMessageBox.question(self.w, "导出副本", warning + "\n继续导出？")
            != QMessageBox.StandardButton.Yes
        ):
            return
        name, _ = QFileDialog.getSaveFileName(
            self.w, "导出序列", Path(doc.record.id).name + "." + fmt, f"序列文件 (*.{fmt})"
        )
        if not name or session is not self.w._active_session:
            return
        try:
            if not Path(name).suffix:
                name += "." + fmt
                if Path(name).exists():
                    raise ValueError("目标已存在，请明确选择包含扩展名的文件")
            if Path(name).suffix.lower() != "." + fmt or self.w._window_group.find_path(name):
                raise ValueError("请使用指定扩展名并避开已打开的文件")
            export(doc, name)
            self.w._status_bar.showMessage("已导出副本 · " + name)
        except Exception as exc:
            QMessageBox.warning(self.w, "无法导出", str(exc))

    def annotation(self, action):
        from copy import deepcopy

        from PySide6.QtWidgets import QDialog

        from .molecule_annotation import AnnotationDialog
        from .molecule_browser import intervals

        session = self.w._active_session
        if not session.editable_molecule or self.w._save_in_progress:
            return
        doc = session.preview
        rec = deepcopy(doc.record)
        old = None if action == "新增" else self.b.feature
        if action != "新增" and old is None:
            self.w._status_bar.showMessage("请先在序列信息或图谱中点击一个特征")
            return
        idx = next((i for i, f in enumerate(doc.record.features) if f is old), len(rec.features))
        if action == "删除":
            if (
                QMessageBox.question(self.w, "删除特征", "确认删除选中的特征？")
                != QMessageBox.StandardButton.Yes
            ):
                return
            rec.features.pop(idx)
            idx, ranges = -1, ()
        else:
            dlg = AnnotationDialog(doc, old, self.b.ranges, self.w)
            try:
                if dlg.exec() != QDialog.DialogCode.Accepted:
                    return
                f = dlg.result_feature
            finally:
                dlg.deleteLater()
            rec.features[idx : idx + 1] = [f]
            ranges = intervals(f, len(rec))
        if session.preview is doc:
            self.commit(
                session, replace(doc, record=rec), action + "特征", ranges=ranges, feature=idx
            )

    def export_map(self):
        from pathlib import Path

        from PySide6.QtWidgets import QFileDialog

        from .molecule_export import export_linear

        doc = self.b.doc
        if not doc:
            return
        path, fmt = QFileDialog.getSaveFileName(
            self.w,
            "导出完整线性图谱",
            Path(doc.record.id).name + "-map",
            "SVG (*.svg);;PDF (*.pdf);;PNG 600 dpi (*.png)",
        )
        if not path or self.b.doc is not doc:
            return
        try:
            ext = fmt.split()[0].lower()
            if not Path(path).suffix:
                path += "." + ext
                if Path(path).exists():
                    raise ValueError("目标已存在，请明确选择包含扩展名的文件")
            if Path(path).suffix.lower() != "." + ext or self.w._window_group.find_path(path):
                raise ValueError("请核对文件扩展名，避开已打开的文件")
            export_linear(doc, path)
            self.w._status_bar.showMessage("已导出完整图谱 · " + path)
        except Exception as exc:
            QMessageBox.warning(self.w, "图谱导出失败", str(exc))
