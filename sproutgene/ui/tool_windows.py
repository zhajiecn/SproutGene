"""Manage modeless tools without confusing focus with document ownership."""
from dataclasses import dataclass
from hashlib import sha256

from PySide6.QtCore import Qt, QThread
from PySide6.QtWidgets import QLineEdit, QPlainTextEdit, QTextEdit, QMessageBox, QDialog
from PySide6.QtGui import QKeySequence, QShortcut


@dataclass(frozen=True)
class DocumentSource:
    window: str
    session: str
    project: str | None
    version: str | None
    topology: str | None
    digest: str | None

    @classmethod
    def capture(cls, owner):
        project, record = owner._project_state, owner._record
        return cls(owner._window_id, owner._active_session.session_id,
                   project.project_id if project else None,
                   project.current.version_id if project else None,
                   record.annotations.get("topology", "linear") if record is not None else None,
                   sha256(str(record.seq).upper().encode()).hexdigest() if record is not None else None)

    def current(self, owner):
        if owner._window_id != self.window or owner._active_session.session_id != self.session:
            return False
        return (owner in owner._window_group.windows and not owner._switching_session
                and not owner._save_in_progress and not owner._window_group.update_locked
                and not owner._window_group.update_handoff and self == self.capture(owner))


def present(owner, key, create, finished=None):
    """Keep tools parented and strongly held until their deferred close completes."""
    if not hasattr(owner, "_tools"):
        owner._tools = {}
    tools = owner._tools
    dialog = tools.get(key)
    if dialog is None:
        dialog = create()
        tools[key] = dialog
        dialog._tool_draft = False
        dialog._initial_lanes = tuple(getattr(dialog, "_lanes", ()))
        if isinstance(key, tuple) and len(key) > 1 and isinstance(key[1], DocumentSource):
            if owner._record is not None and key[0] != "primer":
                dialog.setWindowTitle(dialog.windowTitle() + " · " + owner._display_name())
        def edited():
            dialog._tool_draft = True
        if key not in ("help", "terms", "notices"):
            watch_drafts(dialog, edited)
        dialog.setWindowModality(Qt.WindowModality.NonModal)
        close = QShortcut(QKeySequence("Ctrl+W"), dialog)
        close.activated.connect(dialog.close)

        def release(code):
            if tools.get(key) is not dialog:
                return
            del tools[key]
            try:
                if finished is not None:
                    finished(dialog, code)
            finally:
                dialog.deleteLater()

        dialog.finished.connect(release)
    if dialog.isMinimized():
        dialog.showNormal()
    dialog.show()
    dialog.raise_()
    dialog.activateWindow()
    return dialog


def watch_drafts(dialog, edited):
    for field in dialog.findChildren(QLineEdit):
        if not field.isReadOnly():
            field.textEdited.connect(edited)
    for field in dialog.findChildren(QTextEdit) + dialog.findChildren(QPlainTextEdit):
        if not field.isReadOnly():
            field.document().modificationChanged.connect(
                lambda dirty: edited() if dirty else None)


def target_is_open(dialog, path):
    group = getattr(dialog.parentWidget(), "_window_group", None)
    return group is not None and group.find_path(path) is not None


def auxiliary(parent, key, factory):
    """Place nested viewers under the document window, even if their opener closes."""
    owner = parent
    while owner.parentWidget() is not None and not hasattr(owner, "_window_group"):
        owner = owner.parentWidget()
    if not hasattr(owner, "_window_group"):
        owner = parent
    return present(owner, key, lambda: factory(owner))


def confirm_edit(dialog):
    """One short editing transaction. Other top-level documents remain usable."""
    dialog.setWindowModality(Qt.WindowModality.WindowModal)
    return dialog.exec()


def busy_tools(owner):
    for dialog in owner._tools.values():
        if any(not thread.wait(0) for thread in dialog.findChildren(QThread)):
            return True
    return False


def has_drafts(owner):
    return any(tool._tool_draft or tuple(getattr(tool, "_lanes", ())) != tool._initial_lanes
               for tool in owner._tools.values())


def can_leave_tools(owner):
    if busy_tools(owner):
        owner.statusBar().showMessage("工具仍在计算，请先取消或等待任务结束")
        return False
    if owner.isVisible() and has_drafts(owner):
        buttons = QMessageBox.StandardButton
        return QMessageBox.question(owner, "尚有工具输入未保存",
            "关闭窗口会丢弃工具中的输入或泳道。是否继续？",
            buttons.Discard | buttons.Cancel, buttons.Cancel) == buttons.Discard
    return True
