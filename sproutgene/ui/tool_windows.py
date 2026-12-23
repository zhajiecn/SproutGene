"""Manage modeless tools without confusing focus with document ownership."""
from dataclasses import dataclass
from hashlib import sha256

from PySide6.QtCore import Qt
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
    tools = owner._tools
    dialog = tools.get(key)
    if dialog is None:
        dialog = create()
        tools[key] = dialog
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
