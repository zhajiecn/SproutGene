"""One application-owned transaction. Only Sparkle schedules network checks."""
from datetime import datetime
from PySide6.QtCore import QObject, QTimer, QUrl, QEvent, QSettings
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QDialog, QWidget

from sproutgene import __version__
from sproutgene.platform.macos_updater import RELEASES, valid_offer
from sproutgene.ui import update_safety as safety
from sproutgene.ui.update_dialog import UpdateDialog
from sproutgene.utils.settings import _settings


MESSAGES = {
    "latest": "已经是最新版本。",
    "none": "没有找到适用于这台 Mac 的预览版。",
    "system": "新版本不支持当前 macOS 版本或处理器。",
    "network": "暂时无法连接更新服务。请检查网络后重试。",
    "verification": "无法验证更新来源或文件完整性，已拒绝更新。请稍后重试。",
    "location": "请退出其他运行中的副本，将应用复制到可写的应用程序目录并推出安装镜像后重试。",
    "disk": "可用空间不足或无法写入更新文件，请检查磁盘后重试。",
    "install": "未能完成更新。请检查安装位置和权限，必要时从官方版本历史重新安装。",
    "interrupted": "上次安装未完成，已停止自动安装。请核对当前版本后重新检查。",
    "cancelled": "已取消更新。",
}
NOTICE = ("通过 GitHub 检查适用于这台 Mac 的预览版。服务方可以看到 IP 地址、请求时间和客户端版本等网络信息。"
          "不上传项目、序列或文件路径。只有你确认后才会下载和安装。")


class UpdateController(QObject):
    def __init__(self, app, group, backend, settings=None):
        super().__init__(app)
        self.app, self.group, self.backend = app, group, backend
        self.prefs = settings if settings is not None else _settings()
        self.prefs.beginGroup("macUpdates")
        self.dialog = UpdateDialog()
        self.dialog.chosen.connect(self.choose)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.poll)
        self.state = "inactive"
        self.token = 0
        self.item = None
        self.manual = False
        self.cancelled = False
        self.problem = ""
        self.prepared = None
        self.started = False
        self.polling = False
        self.waiting_for_begin = False
        self.saving = False
        self.deferred = False
        self.app.installEventFilter(self)
        self.app.aboutToQuit.connect(self.stop)
        group.updater = self

    def start(self):
        if self.started or not self.group.windows:
            return
        if safety.blockers(self.group):
            QTimer.singleShot(350, self.start)
            return
        self.started = True
        seen = self.prefs.value("notice", False, type=bool)
        if self.backend is None or not self.backend.start(seen):
            self.backend = None
            return
        self.state = "idle"
        self.timer.start(300)  # drain the native queue, never initiate network I/O
        target = self.prefs.value("target", "")
        if target:
            if target == __version__:
                self._clear_marker()
                self.result("更新完成", f"SproutGene {__version__} 已启动。")
            elif not self.prefs.value("warned", False, type=bool):
                self.prefs.setValue("warned", True)
                self.result("更新未完成", f"当前版本 {__version__}。{MESSAGES['interrupted']}", True)
        elif not seen:
            self.dialog.present("notice", "保持 SproutGene 更新", NOTICE, ["apply"], auto=True)

    def stop(self):
        self.timer.stop()
        self.app.removeEventFilter(self)
        self.dialog.hide()

    def eventFilter(self, obj, event):
        if self.group.update_handoff and event.type() in (
                QEvent.Type.MouseButtonPress, QEvent.Type.KeyPress, QEvent.Type.Shortcut,
                QEvent.Type.Drop, QEvent.Type.InputMethod):
            # AppKit may send its termination request on the next run-loop turn.
            if obj in self.group.windows or (isinstance(obj, QWidget) and obj.window() in self.group.windows):
                return True
        if self.group.update_locked and event.type() == QEvent.Type.Quit:
            event.ignore()
            self.cancel()
            return True
        return False

    def _clear_marker(self):
        for key in ("target", "from", "at", "warned"):
            self.prefs.remove(key)
        self.prefs.sync()

    def result(self, title, message, retry=False):
        self.dialog.present("result", title, message,
                            ["history", "close", "retry"] if retry else ["history", "close"])

    def request(self, settings=False):
        if not self.started or self.backend is None:
            self.result("应用内更新尚不可用", "请在支持更新的 Mac 安装版中使用，或打开官方版本历史。")
            return
        if self.state not in ("idle", "failed") or (self.dialog.page == "notice" and self.dialog.isVisible()):
            if self.dialog.isVisible():
                self.dialog.raise_()
                self.dialog.activateWindow()
            elif self.state == "checking":
                self.manual = True
                self._checking()
            elif self.deferred and not safety.blockers(self.group):
                self._show_offer()
            return
        if settings:
            last = self.prefs.value("last", "尚无成功记录")
            self.dialog.present("settings", f"SproutGene {__version__} · Mac 预览版",
                                f"上次成功检查　{last}\n\n{NOTICE}", ["history", "check", "apply"],
                                auto=self.backend.automatic)
            return
        busy = safety.blockers(self.group)
        if busy:
            self.result("请稍后检查", busy, True)
            return
        if self.backend.check():
            self.waiting_for_begin = True
            self.state = "checking"
            self.manual = True
            self._checking()
            # Consume the new cycle ID before the first Cancel click is possible.
            self.poll()
        else:
            self.poll()

    def _checking(self):
        self.dialog.present("checking", "正在检查更新…", f"当前版本 {__version__}", ["cancel"], progress=True)

    def choose(self, action):
        page = self.dialog.page
        if action == "history":
            QDesktopServices.openUrl(QUrl(RELEASES))
            return
        if page in ("notice", "settings"):
            if page == "notice" or action in ("apply", "check"):
                self.prefs.setValue("notice", True)
                self.prefs.sync()
                self.backend.set_automatic(action != "escape" and self.dialog.auto.isChecked())
            self.dialog.hide()
            if action == "check":
                self.request()
        elif page == "result":
            self.dialog.hide()
            if action == "retry":
                self.request()
        elif page == "save":
            self.dialog.done(int(action == "save"))
        elif self.state == "offered":
            if action == "download":
                self.prepare()
            else:
                self.dialog.hide()
                self.state = "finishing"
                self.backend.answer(self.token, "skip" if action == "skip" else "later")
        elif self.state == "ready" and action == "install":
            self.commit()
        elif action in ("cancel", "escape"):
            self.cancel()

    def cancel(self, problem=""):
        if self.state in ("idle", "inactive", "failed", "handoff", "finishing", "cancelling"):
            return
        self.problem = problem
        self.cancelled = True
        if self.saving:
            if self.dialog.page == "save":
                self.dialog.done(0)
            return
        self.state = "cancelling"
        self.dialog.present("cancelling", "正在取消更新…", "请等待更新器结束本次操作。",
                            [], modal=self.group.update_locked)
        if not self.waiting_for_begin:
            self.backend.answer(self.token, "cancel")

    def _ask_save(self, labels):
        self.dialog.present("save", "保存项目后继续？", "以下项目需要保存。取消将保留所有窗口。",
                            ["cancel", "save"], notes="\n".join(labels), modal=True)
        return self.dialog.exec() == QDialog.DialogCode.Accepted

    def _location(self):
        reason = self.backend.location_problem(self.item["size"])
        if reason:
            raise safety.Blocked(MESSAGES[reason])

    def prepare(self):
        self.dialog.hide()
        self.state = "preflight"
        self.group.update_locked = True
        self.saving = True
        try:
            self._location()
            self.prepared = safety.prepare(self.group, self._ask_save)
        except safety.Blocked as e:
            self.problem = str(e)
        except Exception:
            self.problem = "未能保存项目或写入恢复记录，已停止更新。"
        finally:
            self.saving = False
        if self.problem or self.cancelled:
            self.cancel(self.problem)
            return
        self.state = "downloading"
        self.group._stop_timers()
        self.dialog.present("downloading", "正在下载更新", self.item["version"], ["cancel"],
                            progress=True, modal=True)
        if not self.backend.answer(self.token, "download"):
            self.cancel("更新请求已失效，请重新检查。")

    def commit(self):
        try:
            self._location()
            safety.check(self.group, self.dialog)
            if not valid_offer(self.item) or safety.snapshot(self.group) != self.prepared:
                raise safety.Blocked("项目或版本已发生变化，请重新检查。")
            safety.checkpoint(self.group)
            self.prefs.setValue("from", __version__)
            self.prefs.setValue("target", self.item["version"])
            self.prefs.setValue("at", datetime.now().isoformat(timespec="seconds"))
            self.prefs.remove("warned")
            self.prefs.sync()
            if self.prefs.status() != QSettings.Status.NoError:
                raise safety.Blocked("无法写入更新状态，已停止安装。")
        except safety.Blocked as e:
            self.cancel(str(e))
            return
        except Exception:
            self.cancel("未能完成安装前的会话检查，所有项目保持打开。")
            return
        self.state = "handoff"
        for window in self.group.windows:
            window.statusBar().showMessage("正在安装更新，即将重新启动…")
        self.dialog.hide()
        self.group.update_locked = False
        self.group.update_handoff = True
        if not self.backend.answer(self.token, "install"):
            self.group.update_handoff = False
            self.group.update_locked = True
            self.state = "ready"
            self._clear_marker()
            self.cancel("更新交接失败，请重试。")

    def poll(self):
        if self.polling or self.saving or not self.backend:
            return
        self.polling = True
        try:
            for _ in range(40):
                event = self.backend.next_event()
                if event is None:
                    break
                self.receive(event)
            if self.deferred and not safety.blockers(self.group) and not self.dialog.isVisible():
                self._show_offer()
        finally:
            self.polling = False

    def _show_offer(self):
        self.deferred = False
        item = self.item
        size = f"{item['size']/1e6:.1f} MB" if item['size'] else "大小未知"
        self.dialog.present("offer", f"发现新版本 {item['version']} · 预览版",
                            f"当前 {__version__}　下载 {size}　最低 macOS {item['minimum'] or '未注明'}\n\n"
                            "安装会退出并重新启动。请先导出需要保留的临时分析结果。",
                            ["skip", "later", "download"], notes=item["notes"][:8000] or "暂无版本说明。")

    def receive(self, e):
        kind = e["kind"]
        if kind == "begin" and e["id"] > self.token and self.state in (
                "idle", "failed", "checking", "cancelling"):
            if self.state in ("checking", "cancelling") and not self.waiting_for_begin:
                return
            self.waiting_for_begin = False
            self.token = e["id"]
            self.manual = e["manual"]
            self.problem = ""
            self.item = None
            self.state = "checking"
            self.timer.setInterval(80)
            if self.cancelled:
                self.cancel()
            return
        if e["id"] != self.token or self.state in ("inactive", "idle", "failed"):
            return
        if kind == "end":
            self.finish(e["reason"])
            return
        if self.cancelled:
            return
        if kind == "blocked":
            self.problem = MESSAGES[e["reason"]]
        elif kind == "offer" and self.state == "checking":
            if not valid_offer(e):
                self.cancel(MESSAGES["verification"])
                return
            self.item = e
            self.state = "offered"
            self.success()
            if not self.manual and not self.backend.automatic:
                self.cancel()
            elif safety.blockers(self.group) or (self.dialog.isVisible() and self.dialog.page != "checking"):
                self.deferred = True
                if self.dialog.page == "checking":
                    self.dialog.hide()
            else:
                self._show_offer()
        elif kind == "progress" and self.state == "downloading":
            n, total = e["bytes"], e["total"]
            if total > 0:
                self.dialog.bar.setRange(0, 100)
                self.dialog.bar.setValue(min(100, n*100//total))
            self.dialog.message.setText(f"已下载 {n/1e6:.1f} MB")
        elif kind == "verify" and self.state == "downloading":
            self.state = "verifying"
            self.dialog.present("verifying", "正在验证并解包…", "验证通过后才能安装。",
                                ["cancel"], progress=True, modal=True)
        elif kind == "ready":
            if self.state not in ("downloading", "verifying") or not self.group.update_locked:
                self.cancel("更新状态已改变，请重新检查。")
                return
            self.state = "ready"
            self.dialog.present("ready", "更新已准备好", f"安装 {self.item['version']} 并重新启动 SproutGene？",
                                ["cancel", "install"], modal=True)

    def success(self):
        self.prefs.setValue("last", datetime.now().strftime("%Y-%m-%d %H:%M"))

    def finish(self, reason):
        locked = self.group.update_locked or self.group.update_handoff
        if self.state == "handoff" and not reason:
            return
        if reason in ("latest", "none", "system"):
            self.success()
        if self.state == "handoff" and reason:
            self._clear_marker()
        if self.dialog.page not in ("settings", "notice", "result"):
            self.dialog.hide()
        self.group.update_locked = self.group.update_handoff = False
        if locked:
            for w in self.group.windows:
                w.statusBar().clearMessage()
                w._schedule_session_checkpoint()
        problem = self.problem
        if not self.cancelled and reason and reason not in ("latest", "system", "none", "cancelled"):
            problem = MESSAGES.get(reason, MESSAGES["install"])
        self.state = "failed" if problem else "idle"
        self.prepared = self.item = None
        self.cancelled = self.deferred = False
        self.timer.setInterval(300)
        if problem and (self.manual or locked):
            self.result("更新未完成", problem, True)
        elif self.manual and reason in ("latest", "system", "none"):
            self.result("检查完成", f"当前版本 {__version__}。{MESSAGES[reason]}")
