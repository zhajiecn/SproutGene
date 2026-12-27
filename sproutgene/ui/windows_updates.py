"""One Windows update controller for every document window in this process."""
from datetime import datetime
from pathlib import Path
import json
import sys
import threading
import time

from PySide6.QtCore import QObject, QSettings, QStandardPaths, QTimer, QUrl, Signal, Qt
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QDialog, QLabel,
                               QHBoxLayout, QProgressBar, QPushButton, QTextBrowser, QVBoxLayout)
from sproutgene.platform import windows_feed as feed, windows_handoff as handoff
from sproutgene.platform.windows_build import BUILD, distribution


def due(now, last, retry):
    return now >= retry and (not last or now - last >= 86400 or last > now + 300)


def service(group):
    if not hasattr(group, "updates"):
        group.updates = Updates(group)
    return group.updates


class Panel(QDialog):
    def __init__(self, controller):
        super().__init__()
        self.setWindowTitle("SproutGene · 软件更新")
        self.resize(530, 325)
        self.setAttribute(Qt.WidgetAttribute.WA_QuitOnClose, False)
        box = QVBoxLayout(self)
        box.setContentsMargins(22, 20, 22, 18)
        box.setSpacing(12)
        kind = {"setup": "安装版", "portable": "便携版", "source": "开发环境",
                "unknown": "安装记录异常"}[controller.kind]
        title = QLabel(f"Windows x64 · {BUILD} · {kind}")
        title.setStyleSheet("font-size:16px;font-weight:600")
        box.addWidget(title)
        self.last = QLabel()
        box.addWidget(self.last)
        self.status = QLabel()
        self.status.setTextFormat(Qt.TextFormat.PlainText)
        self.status.setWordWrap(True)
        box.addWidget(self.status)
        self.notes = QTextBrowser()
        self.notes.setOpenLinks(False)
        self.notes.setMaximumHeight(155)
        box.addWidget(self.notes)
        self.bar = QProgressBar()
        self.bar.hide()
        box.addWidget(self.bar)
        self.auto = QCheckBox("每天自动检查一次 Windows 预览版")
        self.auto.setChecked(controller.enabled())
        box.addWidget(self.auto)
        self.mode = QComboBox()
        self.mode.addItems(["仅通知我", "自动下载，安装前询问" if controller.kind == "setup"
                            else "自动下载便携包，手动解压"])
        if controller.kind == "setup":
            self.mode.addItem("自动下载，正常退出后安装")
        self.mode.setCurrentIndex(min(controller.mode(), self.mode.count()-1))
        self.mode.setEnabled(self.auto.isChecked() and controller.kind in ("portable", "setup"))
        box.addWidget(self.mode)
        privacy = QLabel("检查和下载会连接 GitHub，不发送项目、序列或文件路径。设置即时生效。")
        privacy.setWordWrap(True)
        box.addWidget(privacy)
        self.auto.toggled.connect(controller.preferences)
        self.mode.currentIndexChanged.connect(controller.preferences)
        self.actions = QHBoxLayout()
        box.addLayout(self.actions)
        box.addStretch()
        row = QHBoxLayout()
        box.addLayout(row)
        for text, fn in [("发布记录", lambda: QDesktopServices.openUrl(QUrl(feed.RELEASES))),
                         ("检查更新", controller.check), ("关闭", self.close)]:
            button = QPushButton(text)
            row.addWidget(button)
            button.clicked.connect(fn)
            if text == "检查更新":
                self.check = button

    def buttons(self, actions):
        while self.actions.count():
            item = self.actions.takeAt(0).widget()
            item.hide()
            item.deleteLater()
        for label, fn in actions:
            button = QPushButton(label)
            button.clicked.connect(lambda checked=False, op=fn: op())
            self.actions.addWidget(button)


class Updates(QObject):
    completed = Signal(object, object, object)
    progress = Signal(int)

    def __init__(self, group):
        super().__init__()
        self.group = group
        self.kind = distribution()
        self.root = Path(QStandardPaths.writableLocation(
            QStandardPaths.StandardLocation.AppLocalDataLocation)) / "windows-updates"
        self.settings = QSettings()
        self.settings.beginGroup("windows-updates/" + self.kind)
        self.panel = None
        self.entry = self.job = self.ready = None
        self.manual = False
        self.shutdown = self.normal_exit = False
        self.process = None
        self.cancel = threading.Event()
        self.completed.connect(self.finish)
        self.progress.connect(self.show_progress)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.tick)

    def number(self, key):
        try:
            return int(self.settings.value(key, 0))
        except (TypeError, ValueError):
            return 0

    def enabled(self):
        return self.number("daily") == 1

    def mode(self):
        return self.number("mode") if self.enabled() else 0

    def preferences(self):
        p = self.panel
        p.mode.setEnabled(p.auto.isChecked() and self.kind in ("portable", "setup"))
        self.settings.setValue("daily", int(p.auto.isChecked()))
        self.settings.setValue("mode", p.mode.currentIndex())
        if self.mode() != 2:
            self.disarm()
            if self.ready and self.kind == "setup" and self.entry and not self.job:
                self.show_ready()
        if not self.enabled() and not self.manual:
            self.cancel.set()
        self.settings.sync()
        if self.enabled():
            QTimer.singleShot(0, self.tick)

    def disarm(self):
        self.settings.remove("queued")
        self.settings.sync()

    def start(self):
        if self.kind not in ("setup", "portable"):
            return
        report = self.root / "result.json"
        if self.kind == "setup" and report.exists():
            try:
                result = json.loads(report.read_bytes())
                ok = result["state"] == "success" and result["build"] == BUILD
                text = ("升级完成。当前版本 " + BUILD if ok else
                        "上次升级没有完成。请重新检查更新，或用已验证的安装器修复。")
                self.display(text, show=True)
                report.unlink()
            except (ValueError, OSError, KeyError):
                pass
        self.timer.start(15 * 60 * 1000)
        QTimer.singleShot(4500, self.tick)

    def tick(self):
        if self.shutdown or not self.group.windows:
            return
        if QApplication.activeModalWidget() or any(w._recovery_pending or w._restoring_session
                                                  for w in self.group.windows):
            QTimer.singleShot(5000, self.tick)
            return
        if not self.settings.contains("introduced"):
            self.open()
            return
        if self.enabled() and not self.job and due(time.time(), self.number("last"), self.number("retry")):
            self.check(background=True)

    def show_progress(self, percent):
        if self.panel and self.job:
            self.panel.bar.setRange(0, 100)
            self.panel.bar.setValue(percent)

    def display(self, status, actions=(), notes="", show=False):
        if not self.panel:
            self.panel = Panel(self)
        p = self.panel
        last = self.number("last")
        when = datetime.fromtimestamp(last).strftime("%Y-%m-%d %H:%M") if 0 < last < 4102444800 else "尚未检查"
        p.last.setText(f"预览渠道   ·   最近成功检查  {when}")
        p.status.setText(status)
        p.notes.setPlainText(notes)
        p.notes.setVisible(bool(notes))
        p.buttons(actions)
        p.check.setEnabled(not self.job)
        p.bar.setVisible(bool(self.job))
        if self.job:
            p.bar.setRange(0, 0)
        if show:
            p.show()
            p.raise_()
            p.activateWindow()

    def open(self, check=False):
        if self.job:
            self.manual = True
        first = not self.settings.contains("introduced")
        self.settings.setValue("introduced", 1)
        if not self.panel:
            text = ("是否启用每日检查？默认仅手动检查，可随时在帮助菜单中修改。"
                    if first else "点击“检查更新”查询 Windows 版本。")
            self.display(text)
        if self.queued() and not self.job and self.ready is None:
            self.display("已安排正常退出后安装。", [("取消排队", self.unschedule)])
        self.panel.show()
        self.panel.raise_()
        self.panel.activateWindow()
        if check:
            self.check()

    def check(self, *, background=False):
        if self.job:
            if not background:
                self.manual = True
            return
        self.manual = not background
        self.run("检查更新", lambda: feed.discover(self.root), self.checked)

    def run(self, label, task, done):
        if self.job:
            return
        self.job = label
        self.cancel.clear()
        self.display(label+"…", [("取消", self.cancel.set)], show=self.manual)

        def work():
            try:
                result = task()
            except Exception as exc:
                self.completed.emit(done, None, exc)
            else:
                self.completed.emit(done, result, None)
        threading.Thread(target=work, name="WindowsUpdates", daemon=True).start()

    def finish(self, done, result, error):
        if self.shutdown:
            if hasattr(result, "stdin"):
                handoff.abort(result)
            return
        label, self.job = self.job, None
        if self.cancel.is_set() or isinstance(error, InterruptedError):
            if hasattr(result, "stdin"):
                handoff.abort(result)
            self.display("操作已取消。")
            return
        if error:
            if label == "检查更新":
                self.settings.setValue("retry", int(time.time()) + 3600)
            text = str(error) if isinstance(error, feed.InvalidUpdate) else "网络、文件或服务异常，请稍后重试。"
            self.display(label+"失败。"+text, show=self.manual)
            return
        done(result)

    def checked(self, entry):
        self.settings.setValue("last", int(time.time()))
        self.settings.remove("retry")
        self.entry = entry
        if not entry:
            self.disarm()
            self.display("尚无可验证的 Windows 更新清单。可查看发布记录。", show=self.manual)
            return
        remote, local = feed.version(entry.build), feed.version(BUILD)
        if remote <= local:
            self.disarm()
            self.display("已是最新版本。" if remote == local else "当前测试版高于已发布版本。",
                         show=self.manual)
            return
        if sys.platform == "win32" and sys.getwindowsversion().build < entry.data["min_os"]:
            self.display("新版需要更高的 Windows 系统版本。", show=self.manual)
            return
        if not self.manual and self.settings.value("skip") == entry.build:
            self.display("已跳过 "+entry.build+"。手动检查可重新选择。")
            return
        if self.settings.value("queued") not in (None, "", entry.stamp[1]):
            self.disarm()
        self.ready = None
        if not self.manual and self.mode() and self.kind in ("setup", "portable"):
            self.download(background=True)
        else:
            self.offer()

    def offer(self):
        d = self.entry.data
        date = datetime.fromtimestamp(d["issued"]).strftime("%Y-%m-%d")
        label = f"发现新版本 {self.entry.build}   ·   {date}"
        if self.kind not in ("setup", "portable"):
            self.display(label+"。请通过发布记录手动获取。", notes=d["notes"], show=True)
            return
        size = d[self.kind]["size"] / 1048576
        self.display(f"{label}   ·   {size:.1f} MB",
                     [("下载更新" if self.kind=="setup" else "下载便携包", self.download),
                      ("跳过此版本", self.skip), ("稍后", self.panel.hide)], d["notes"], show=True)

    def skip(self):
        self.disarm()
        self.settings.setValue("skip", self.entry.build)
        self.display("已跳过 "+self.entry.build+"。手动检查可重新选择。")

    def download(self, *, background=False):
        self.manual = not background
        self.settings.remove("skip")
        entry = self.entry
        self.run("下载并校验更新",
                 lambda: feed.download(self.root, entry, self.kind,
                                       self.cancel.is_set, self.progress.emit),
                 self.downloaded)

    def downloaded(self, path):
        self.ready = path
        if self.kind == "portable":
            self.display("便携包已通过验证。请解压到新目录，保留旧目录供回退。",
                         [("打开下载目录", lambda: QDesktopServices.openUrl(
                             QUrl.fromLocalFile(str(path.parent))))], show=True)
        elif self.mode() == 2 and not self.manual:
            self.queue(False)
        else:
            self.show_ready()

    def show_ready(self):
        queued = self.settings.value("queued") == self.entry.stamp[1]
        actions = [("保存并重启升级", self.install),
                   ("取消排队", self.unschedule) if queued else ("退出时安装", self.queue),
                   ("稍后", self.panel.hide)]
        self.display(self.entry.build + " 已校验。" + (
            "正常退出后将自动安装，不会重启应用。" if queued else "安装前将检查所有窗口。"),
            actions, self.entry.data["notes"], show=True)

    def unschedule(self):
        self.disarm()
        if self.entry:
            self.settings.setValue("paused", self.entry.stamp[1])
        if self.ready and self.entry:
            self.show_ready()
        else:
            self.display("已取消退出时安装。")

    def queue(self, show=True):
        if not show and self.settings.value("paused") == self.entry.stamp[1]:
            self.show_ready()
            return
        self.settings.remove("paused")
        self.settings.setValue("queued", self.entry.stamp[1])
        self.settings.sync()
        if show:
            self.show_ready()
        else:
            self.display("已安排在正常退出后安装。", [("取消排队", self.unschedule)])
            if self.group.active:
                self.group.active.statusBar().showMessage("更新已就绪，退出时安装。可在帮助菜单取消。", 15000)

    def queued(self):
        return self.kind == "setup" and bool(self.settings.value("queued", ""))

    def install(self):
        self.disarm()
        reason = self.group.update_blocker()
        if reason:
            self.display(reason, [("重试", self.install)], show=True)
            return
        self.manual = True
        stamp = self.entry.stamp[1]
        self.run("安装前复核", lambda: handoff.prepare(self.root, stamp, True), self.prepared)

    def prepared(self, proc):
        if proc.poll() is not None:
            self.display("交接程序已退出，请重新检查更新。", show=True)
            return
        self.process = proc
        reason = self.group.close_for_update()
        if reason:
            handoff.abort(proc)
            self.process = None
            self.display(reason, [("重试", self.install)], show=True)
        else:
            QApplication.quit()

    def session_shutdown(self, *args):
        self.shutdown = True
        self.cancel.set()

    def after_exit(self, code):
        """Only an explicit normal close can authorize a waiting supervisor."""
        allowed = not self.shutdown and not code and self.normal_exit and not self.group.windows
        self.shutdown = True
        self.cancel.set()
        if not allowed:
            handoff.abort(self.process)
            return
        try:
            if self.process is None and self.queued():
                stamp = self.settings.value("queued")
                self.disarm()
                self.process = handoff.prepare(self.root, stamp, False)
            if self.process is not None:
                handoff.commit(self.process)
        except (OSError, ValueError):
            try:
                feed.atomic(self.root / "result.json", b'{"state":"failed"}')
            except OSError:
                pass
