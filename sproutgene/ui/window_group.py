"""One live owner per document; one atomic checkpoint for all cooperating windows."""
from uuid import uuid4
import os
from PySide6.QtWidgets import QApplication
from sproutgene.core import session_recovery
from sproutgene.ui.tool_windows import busy_tools, can_leave_tools, has_drafts


class WindowGroup:
    def __init__(self):
        # These guards also prevent tool results writing into a closing project.
        self.update_locked = False
        self.update_handoff = False
        self.windows=[]
        self.active=None
        self.busy=False

    def register(self,window):
        self.windows.append(window)
        if self.active is None:self.active=window
        self.refresh_actions()

    def refresh_actions(self):
        for w in self.windows:
            if hasattr(w,'_window_menu'):w._refresh_window_actions()

    def find_path(self,path):
        canonical=os.path.realpath(path)
        return next(((w,s) for w in self.windows for s in w._sessions
                     if s.path and os.path.realpath(s.path)==canonical),None)

    def activate(self,w):
        self.active=w;w.show();w.raise_();w.activateWindow();self.refresh_actions()

    def new_window(self,source):
        from sproutgene.ui.main_window import MainWindow
        w=MainWindow(recovery_root=source._recovery_root,window_group=self,feature_template_store=source._feature_template_store)
        w._recovery_enabled=source._recovery_enabled
        w._recovery_armed=source._recovery_armed
        w.resize(source.size())
        return w

    def _stop_timers(self):
        for w in self.windows:w._recovery_timer.stop()

    def _check_transition(self):
        if any(w._save_in_progress for w in self.windows):
            raise ValueError('保存任务仍在运行，请等待完成后再移动/合并')
        if self.busy or QApplication.activeModalWidget() is not None:
            raise ValueError('当前有窗口操作或模态对话框，请先完成或取消')
        if any(w._has_running_consensus_tasks() for w in self.windows):
            raise ValueError('共识任务仍在运行；请等待或取消后再移动/合并')
        if any(w._has_running_template_tasks() for w in self.windows):
            raise ValueError("模板匹配仍在运行；请等待结束或取消后再移动/合并")
        if any(w._has_running_fish_tasks() for w in self.windows):
            raise ValueError('FISH 筛查仍在运行；请等待结束或取消后再移动/合并')
        if any(w._has_running_primer3_tasks() for w in self.windows):
            raise ValueError('Primer3 计算仍在运行；请等待结束或取消后再移动/合并')

        if any(busy_tools(w) for w in self.windows):
            raise ValueError("工具任务仍在运行，请等待或取消后再移动/合并")

    def checkpoint(self,initiator,*,for_exit=False,windows=None):
        selected=list(self.windows if windows is None else windows)
        for w in selected:w._capture_document()
        sessions=[s for w in selected for s in w._sessions]
        active=self.active if self.active in selected else (selected[0] if selected else initiator)
        session_recovery.checkpoint(initiator._recovery_root,sessions,active._active_session.session_id,
            load_document=initiator._load_document,for_exit=for_exit,
            windows=[dict(id=w._window_id,documents=[s.session_id for s in w._sessions],
                          active_id=w._active_session.session_id,size=[w.width(),w.height()]) for w in selected],
            active_window_id=active._window_id)
        return True

    @staticmethod
    def reparent_results(session,owner):
        widgets=[widget for widget,_ in session.extra_views]
        for command in session.undo_stack._undo_stack+session.undo_stack._redo_stack:
            if hasattr(command,'retained_widgets'):widgets+=command.retained_widgets()
        for widget in set(widgets):
            widget.setParent(owner._tab_widget)
            widget.hide()

    def _transition(self,source,changes,new_window=None,active_after=None,persist_windows=None):
        originals=[(w,list(w._sessions),w._active_session) for w in self.windows if w is not new_window]
        active_before=self.active
        self.busy=True;self._stop_timers()
        try:
            for w,_,_ in originals:w._capture_document()
            for w,sessions,active in changes:
                for s in sessions:
                    s.owner=w
                    self.reparent_results(s,w)
                w._install_document_layout(sessions,active)
            self.active=active_after or self.active
            if any(w._recovery_enabled and w._recovery_armed for w in self.windows):
                self.checkpoint(source,windows=persist_windows)
        except Exception:
            for w,sessions,active in originals:
                for s in sessions:s.owner=w;self.reparent_results(s,w)
                w._install_document_layout(sessions,active)
            self.active=active_before
            if new_window is not None:
                new_window._sessions=[];new_window._group_closing=True
                new_window.close();new_window.deleteLater()
            raise
        finally:
            self.busy=False;self.refresh_actions()
            for w in self.windows:w._refresh_tools()
            for w in self.windows:w._schedule_session_checkpoint()

    def move_current(self,source):
        self._check_transition()
        if not source._sessions:raise ValueError('当前窗口没有可移动项目')
        source._capture_document();session=source._active_session
        destination=self.new_window(source)
        remaining=[s for s in source._sessions if s is not session]
        index=source._sessions.index(session)
        active=remaining[min(index,len(remaining)-1)] if remaining else None
        self._transition(source,[(source,remaining,active),(destination,[session],session)],new_window=destination,active_after=destination)
        self.activate(destination)
        destination._schedule_session_checkpoint()
        return destination

    def merge_into(self,target):
        self._check_transition()
        others=[w for w in self.windows if w is not target]
        if not all(can_leave_tools(w) for w in others):return False
        if not others:return False
        sessions=list(target._sessions)+[s for w in others for s in w._sessions]
        ids=[s.session_id for s in sessions]
        paths=[os.path.realpath(s.path) for s in sessions if s.path]
        if len(set(ids))!=len(ids) or len(set(paths))!=len(paths):
            raise ValueError('窗口间存在重复项目身份或路径，不能安全合并')
        active=target._active_session if target._active_session in target._sessions else (sessions[0] if sessions else None)
        # Capture each source before removing its tabs. No model changes are made.
        self._transition(target,[(w,[],None) for w in others]+[(target,sessions,active)],active_after=target,persist_windows=[target])
        for w in others:
            w._group_closing=True;w.close();w.deleteLater()
        self.activate(target)
        return True

    def update_blocker(self):
        """Read-only preflight. Never cancel a worker to make an update possible."""
        if self.busy or QApplication.activeModalWidget() or self.update_handoff:
            return "请先完成当前操作或对话框。"
        for w in self.windows:
            if w._save_in_progress or w._recovery_pending or w._restoring_session or w._switching_session:
                return "正在保存、恢复或切换项目，请稍后重试。"
            if (w._has_running_consensus_tasks() or w._has_running_template_tasks()
                    or w._has_running_fish_tasks() or w._has_running_primer3_tasks() or busy_tools(w)):
                return "仍有任务运行。请等待完成或自行取消任务。"
            if has_drafts(w):
                return "工具中还有未保存的输入，请先处理草稿。"
        return ""

    def close_for_update(self):
        reason = self.update_blocker()
        if reason:
            return reason
        self.update_locked = True
        self._stop_timers()
        windows = list(self.windows)
        try:
            for w in windows:
                w._capture_document()
                original = w._active_session
                try:
                    for session in tuple(w._sessions):
                        if session.dirty:
                            w._activate_document(session)
                            if not w._on_save():
                                return "保存未完成，已取消升级。"
                finally:
                    w._activate_document(original)
            reason = self.update_blocker()
            if reason or windows != self.windows:
                return reason or "窗口状态已变化，请重试。"
            for w in windows:
                w._capture_document()
                if any(s.dirty for s in w._sessions):
                    return "仍有未保存的修改。"
            if any(w._recovery_enabled and w._recovery_armed for w in windows):
                self.checkpoint(windows[0], for_exit=True)
            self.update_handoff = True
            for w in windows:
                w._group_closing = True
                w.close()
            return "" if not self.windows else "部分窗口未能关闭。"
        except Exception:
            return "未能保存项目或恢复记录，已取消升级。"
        finally:
            if self.windows:
                self.update_locked = self.update_handoff = False
                for w in self.windows:
                    w._group_closing = False
                    w._schedule_session_checkpoint()

    def queued_exit_blocked(self):
        updates = getattr(self, "updates", None)
        if updates and updates.queued():
            reason = self.update_blocker()
            if reason:
                updates.display(reason + " 可取消退出时安装。", [("取消排队", updates.unschedule)], show=True)
                return True
        return False

    def close_window(self,w,*,prompt=True):
        if self.busy:return False
        if any(other._save_in_progress for other in self.windows):return False
        if w._has_running_consensus_tasks(cancel=True):return False
        if w._has_running_template_tasks(cancel=True):return False
        if w._has_running_fish_tasks(cancel=True):return False
        if w._has_running_primer3_tasks(cancel=True):return False
        if not can_leave_tools(w):return False
        self.busy=True;self._stop_timers()
        try:
            w._capture_document()
            if prompt and not w._preflight_close(w._sessions):return False
            if prompt and w._recovery_enabled and w._recovery_armed:
                remaining=[other for other in self.windows if other is not w]
                self.checkpoint(w,windows=remaining if remaining else [w],for_exit=not remaining)
            return True
        except Exception as exc:
            w._status_bar.showMessage(f'窗口关闭失败：{exc}；文档仍保留')
            return False
        finally:
            self.busy=False
            for other in self.windows:
                if other is not w:other._schedule_session_checkpoint()

    def remove(self,w):
        if w in self.windows:self.windows.remove(w)
        if self.active is w:self.active=self.windows[0] if self.windows else None
        if not self.windows and hasattr(self, "updates"):
            self.updates.normal_exit = True
            if self.updates.panel:
                self.updates.panel.hide()
        self.refresh_actions()

    def quit_all(self):
        if self.queued_exit_blocked():return False
        if self.busy:return False
        if any(w._save_in_progress for w in self.windows):return False
        if any(w._has_running_consensus_tasks(cancel=True) for w in self.windows):return False
        if any(w._has_running_template_tasks(cancel=True) for w in self.windows):return False
        if any(w._has_running_fish_tasks(cancel=True) for w in self.windows):return False
        primer3_running = [w._has_running_primer3_tasks(cancel=True) for w in self.windows]
        if any(primer3_running):return False
        if not all(can_leave_tools(w) for w in self.windows):return False
        self.busy=True;self._stop_timers()
        try:
            for w in list(self.windows):
                w._capture_document()
                if not w._preflight_close(w._sessions):return False
            if any(w._recovery_enabled and w._recovery_armed for w in self.windows):
                self.checkpoint(self.windows[0],for_exit=True)
            for w in list(self.windows):
                w._group_closing=True;w.close()
            return True
        except Exception as exc:
            for w in self.windows:w._status_bar.showMessage(f'退出失败：{exc}；窗口仍保留')
            return False
        finally:
            self.busy=False
            for w in self.windows:w._schedule_session_checkpoint()
