"""Update-only checks. Never use quit_all or request worker cancellation here."""
import os
from PySide6.QtCore import QThread, QProcess
from PySide6.QtWidgets import QApplication
from sproutgene.core.design_workspace import DesignWorkspace
from sproutgene.ui.tool_windows import has_drafts


class Blocked(Exception):
    """A short, local message suitable for displaying to the user."""


def blockers(group, own_dialog=None):
    app = QApplication.instance()
    if not group.windows or group.busy:
        return "窗口正在切换，请稍后重试。"
    if getattr(app, "pending", None):
        return "有文件等待打开，请处理后重试。"
    if app.activeModalWidget() not in (None, own_dialog) or app.activePopupWidget():
        return "请先完成其他对话框中的操作。"
    for w in group.windows:
        if w._recovery_pending or w._restoring_session or w._switching_session:
            return "正在恢复会话或切换文档，请稍后重试。"
        if has_drafts(w):
            return "请先保留输入并关闭有修改的工具窗口，再更新。"
        if w._save_in_progress:
            return "项目正在保存，请等待保存结束。"
        for name, running in (("Primer3", w._has_running_primer3_tasks),
                              ("共识分析", w._has_running_consensus_tasks),
                              ("模板匹配", w._has_running_template_tasks),
                              ("FISH 筛查", w._has_running_fish_tasks)):
            if running(cancel=False):
                return f"{name} 正在运行，完成后再更新。"
    # Includes independent dialogs and children that are awaiting native teardown.
    for owner in app.topLevelWidgets():
        if (any(not t.wait(0) for t in owner.findChildren(QThread))
                or any(p.state() != QProcess.ProcessState.NotRunning for p in owner.findChildren(QProcess))):
            return "后台任务尚未结束，请等待任务完成。"
    return ""


def needs_save(s):
    return s.dirty or (not s.path and (s.record is not None or s.workspace != DesignWorkspace()))


def check(group, dialog=None):
    why = blockers(group, dialog)
    if why:
        raise Blocked(why)
    for w in group.windows:
        w._capture_document()


def snapshot(group):
    # Reject newly dirty documents and external file replacements before committing.
    result = []
    for w in group.windows:
        docs = []
        for s in w._sessions:
            if needs_save(s):
                raise Blocked("仍有未保存内容，请保存后重试。")
            stamp = None
            if s.path:
                try:
                    st = os.stat(s.path)
                except OSError:
                    raise Blocked("有项目文件已不可访问，请核对文件位置。") from None
                stamp = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)
            docs.append((s.session_id, s.path, stamp))
        result.append((w._window_id, tuple(docs)))
    return tuple(result)


def checkpoint(group):
    if any(w._recovery_enabled and w._recovery_armed for w in group.windows):
        if not group.checkpoint(group.windows[0], for_exit=True):
            raise Blocked("会话记录写入失败，已停止更新。")


def prepare(group, ask):
    check(group)
    todo = [(w, s) for w in group.windows for s in w._sessions if needs_save(s)]
    if todo:
        labels = [f"窗口 {group.windows.index(w)+1} · " +
                  (os.path.basename(s.path) if s.path else
                   str(getattr(s.record, "name", "RNA-FISH 工作区")) + "（未另存）")
                  for w, s in todo]
        if not ask(labels):
            raise Blocked("已取消更新，项目仍然打开。")
        for w, s in todo:
            check(group)
            if w not in group.windows or not any(s is doc for doc in w._sessions):
                raise Blocked("窗口或项目已发生变化，请重新检查。")
            original = w._active_session
            try:
                w._activate_document(s)
                if not w._on_save() or needs_save(s):
                    raise Blocked("保存未完成，已停止更新。所有窗口均保留。")
            finally:
                w._activate_document(original)
    check(group)
    state = snapshot(group)
    checkpoint(group)
    return state
