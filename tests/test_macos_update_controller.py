"""Network-free updater tests with real Qt windows and synthetic projects."""
import base64
import sys
from types import SimpleNamespace

import pytest
from PySide6.QtCore import QEvent, QSettings, QTimer, QThread
from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox, QDialog

from sproutgene import __version__
from sproutgene.platform import macos_updater as mac
from sproutgene.ui.update_controller import UpdateController, MESSAGES
from sproutgene.ui import update_safety as guard
from sproutgene.ui.main_window import MainWindow
from tests.test_g4_window_group import open_file

VERSION = "999.10.1"
OFFER = dict(kind="offer", id=1, version=VERSION, notes="<b>原样显示</b>", minimum="15.0",
             size=9000, url=f"{mac.RELEASES}/download/v{VERSION}/SproutGene-{VERSION}-macOS-arm64.dmg")


class Backend:
    def __init__(self):
        self.automatic = False
        self.checks = 0
        self.answers = []
        self.events = []
        self.problem = ""

    def start(self, permission):
        self.seen = permission
        return True

    def set_automatic(self, enabled):
        self.automatic = enabled

    def check(self):
        self.checks += 1
        self.events.append(dict(kind="begin", id=self.checks, manual=True))
        return True

    def answer(self, token, action):
        self.answers.append((token, action))
        return True

    def next_event(self):
        return self.events.pop(0) if self.events else None

    def location_problem(self, size):
        return self.problem


@pytest.fixture
def ui(tmp_path, monkeypatch):
    app = QApplication.instance()
    monkeypatch.setattr(app, "pending", [], raising=False)
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **kw: QMessageBox.StandardButton.Ok)
    win = MainWindow(recovery_root=str(tmp_path / "recovery"))
    group = win._window_group
    back = Backend()
    prefs = QSettings(str(tmp_path / "prefs.ini"), QSettings.Format.IniFormat)
    c = UpdateController(app, group, back, prefs)
    yield SimpleNamespace(c=c, b=back, g=group, w=win, d=c.dialog, app=app, path=tmp_path)
    c.stop()
    c.dialog.deleteLater()
    c.deleteLater()
    group.update_locked = group.update_handoff = False
    for w in list(group.windows):
        w._recovery_timer.stop()
        w.hide()
        w.close()
        w.deleteLater()
    app.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def begin(u):
    u.c.start()
    assert u.d.page == "notice"
    u.d.reject()
    assert not u.b.automatic and not u.b.checks
    u.c.request()
    u.c.poll()
    u.c.receive(OFFER)
    assert u.c.state == "offered"


def end(u, reason="", token=1):
    u.c.receive(dict(kind="end", id=token, reason=reason))


def click(u, action):
    assert u.d.buttons[action].isVisible()
    u.d.buttons[action].click()


def test_first_run_and_settings(ui):
    u = ui
    u.c.start()
    assert u.d.auto.isChecked() and not u.b.checks
    click(u, "apply")
    assert u.b.automatic
    u.c.request(True)
    u.d.auto.setChecked(False)
    click(u, "apply")
    for _ in range(100):
        u.c.poll()
    assert not u.b.automatic and u.b.checks == 0 and u.c.prefs.value("notice", type=bool)


@pytest.mark.skipif(sys.platform != "darwin", reason="Mac menu only")
def test_single_menu_dispatch(ui):
    u = ui
    u.c.start()
    u.d.reject()
    other = u.g.new_window(u.w)
    for w in (other, u.w):
        w._help_actions["update_check"].trigger()
    assert u.b.checks == 1 and u.d.page == "checking"


@pytest.mark.parametrize("action", ["skip", "later"])
def test_manual_after_dismissal_and_obsolete_events(ui, action):
    u = ui
    begin(u)
    assert u.d.notes.toPlainText() == OFFER["notes"]
    click(u, action)
    assert u.b.answers == [(1, action)]
    end(u)
    u.c.request()
    u.c.poll()
    end(u, "network")
    u.c.receive(dict(OFFER, id=2))
    assert u.c.token == 2 and u.d.page == "offer" and u.b.checks == 2


@pytest.mark.parametrize("reason", ["network","verification","disk","location","system","latest","none","install"])
def test_manual_status(ui, reason):
    u = ui
    u.c.start()
    u.d.reject()
    u.c.request()
    u.c.poll()
    end(u, reason)
    assert MESSAGES[reason] in u.d.message.text()
    assert u.c.prefs.contains("last") == (reason in ("latest","none","system"))


def test_defer_recovery_and_background_failures(ui):
    u = ui
    u.c.start()
    click(u, "apply")
    u.c.receive(dict(kind="begin", id=1, manual=False))
    u.w._recovery_pending = True
    u.c.receive(OFFER)
    assert not u.d.isVisible()
    u.w._recovery_pending = False
    u.c.poll()
    assert u.d.isVisible()
    click(u, "later")
    end(u)
    u.c.receive(dict(kind="begin", id=2, manual=False))
    end(u, "network", 2)
    assert not u.d.isVisible() and not u.b.checks


@pytest.mark.parametrize("bad", [dict(url="http://wrong"),dict(version="1.2.3.4"),dict(version=__version__)])
def test_untrusted_or_old_item(ui, bad):
    u = ui
    u.c.start()
    u.d.reject()
    u.c.request()
    u.c.poll()
    u.c.receive(dict(OFFER, **bad))
    assert u.b.answers == [(1,"cancel")]


@pytest.mark.parametrize("worker", ["primer3","consensus","template","fish"])
def test_busy_never_cancels_even_in_peer(ui, worker, monkeypatch):
    u = ui
    peer = u.g.new_window(u.w)
    begin(u)
    calls = []
    def running(cancel=False):
        calls.append(cancel)
        return True
    monkeypatch.setattr(peer, f"_has_running_{worker}_tasks", running)
    click(u, "download")
    assert calls == [False] and u.b.answers == [(1, "cancel")]
    end(u)
    assert not u.g.update_locked and len(u.g.windows) == 2


def test_unclassified_thread_and_modal(ui):
    u = ui
    worker = QThread(u.w)
    worker.start()
    try:
        assert guard.blockers(u.g)
    finally:
        worker.quit()
        assert worker.wait(3000)
    modal = QDialog(u.w)
    modal.setModal(True)
    modal.show()
    assert guard.blockers(u.g)
    modal.hide()
    assert not guard.blockers(u.g)


@pytest.mark.parametrize("how", ["savecancel", "savefail", "nospace", "fileopen", "checkpoint", "changed", "worker", "savebusy"])
def test_two_window_rejection_preserves_documents(ui, how, monkeypatch):
    u = ui
    a = open_file(u.w, u.path, "甲 空格")
    open_file(u.w, u.path, "乙")
    peer = u.w._on_move_document_window()
    u.w._replace_sequence_range(0,3,"CCC")
    peer._replace_sequence_range(0,3,"AAA")
    # Do not let the debounced Tm jobs race an unrelated simulated download.
    from tests.test_primer3_ui import settle
    settle(u.app, lambda: all(not w._selection_info_bar._tm_timer.isActive()
                               and w._selection_info_bar._tm_worker is None
                               and not w._has_running_primer3_tasks() for w in (u.w, peer)))
    begin(u)
    if how == "savefail":
        monkeypatch.setattr(peer, "_on_save", lambda:False)
    if how == "savecancel":
        peer._active_session.path = None
        monkeypatch.setattr(QFileDialog,"getSaveFileName",lambda *a, **kw: ("",""))
    if how == "nospace":
        u.b.problem = "disk"
    else:
        QTimer.singleShot(0, u.d.buttons["save"].click)
    click(u,"download")
    if how not in ("savecancel","savefail","nospace"):
        assert u.c.state == "downloading"
        assert not u.g.quit_all() and not peer.close()
        if how == "changed":
            a.write_bytes(a.read_bytes() + b" ")
        if how == "worker":
            monkeypatch.setattr(peer,"_has_running_fish_tasks",lambda cancel=False:True)
        if how == "checkpoint":
            u.w._recovery_enabled = u.w._recovery_armed = True
            monkeypatch.setattr(u.g,"checkpoint",lambda *a, **kw: (_ for _ in ()).throw(OSError("full")))
        if how == "fileopen":
            u.app.pending.append("later")
        if how == "savebusy":
            peer._save_in_progress = True
        u.c.receive(dict(id=1,kind="ready"))
        click(u,"install")
        peer._save_in_progress = False
    assert u.b.answers[-1] == (1,"cancel")
    end(u)
    assert len(u.g.windows) == 2 and not u.g.update_locked
    assert str(peer._record.seq).startswith("AAA") and str(u.w._record.seq).startswith("CCC")
    if how in ("savefail","savecancel"):
        assert peer._active_session.dirty and not u.w._active_session.dirty


@pytest.mark.parametrize("stage",["downloading","verifying","ready"])
def test_cancel_waits_for_terminal_event(ui, stage):
    u = ui
    begin(u)
    click(u,"download")
    u.c.receive(dict(kind="progress",id=1,bytes=500,total=1000))
    assert u.d.bar.value() == 50
    if stage != "downloading":
        u.c.receive(dict(kind="verify",id=1))
    if stage == "ready":
        u.c.receive(dict(kind="ready",id=1))
    u.d.reject()
    u.c.receive(dict(kind="ready",id=1))
    assert u.g.update_locked and u.b.answers==[(1,"download"),(1,"cancel")]
    end(u)
    assert not u.g.update_locked and not u.c.prefs.contains("target")
    u.c.request()
    assert u.b.checks == 2


@pytest.mark.parametrize("recovery", [True,False])
def test_handoff_leaves_quit_to_sparkle(ui, recovery):
    u=ui
    open_file(u.w,u.path,"中文")
    u.w._recovery_enabled=u.w._recovery_armed=recovery
    begin(u)
    click(u,"download")
    u.c.receive(dict(id=1,kind="ready"))
    click(u,"install")
    assert u.b.answers==[(1,"download"),(1,"install")]
    assert u.c.prefs.value("target")==VERSION and u.g.windows==[u.w]
    assert (u.path/"recovery/manifest.json").exists() == recovery


@pytest.mark.parametrize("target",[__version__,"7.8.9"])
def test_post_restart(ui,target):
    ui.c.prefs.setValue("target",target)
    ui.c.start()
    assert ui.c.prefs.contains("target") == (target!=__version__)
    assert not ui.b.checks and ui.d.page=="result"


def test_source_runtime_and_bundle_policy(ui):
    assert mac.load_backend(ui.app) is None
    info = dict(mac.REQUIRED, CFBundleIdentifier=mac.PRODUCT_ID, SUFeedURL=mac.FEED,
                SUPublicEDKey=base64.b64encode(bytes(range(32))).decode(),
                SUSignedFeedFailureExpirationInterval=0, SUScheduledCheckInterval=86400,
                CFBundleVersion=__version__,CFBundleShortVersionString=__version__)
    assert mac.valid_bundle(info)
    for key in info:
        assert not mac.valid_bundle({k:v for k,v in info.items() if k != key})


def test_cancel_check_immediately_and_retry(ui):
    u = ui
    u.c.start()
    u.d.reject()
    u.c.request()
    u.d.reject()
    assert u.b.answers == [(1, "cancel")]
    end(u)
    u.c.request()
    end(u, "network", 2)
    click(u, "retry")
    assert u.b.checks == 3 and u.c.state == "checking" and u.c.token == 3


def test_delayed_native_start_and_duplicate_begin(ui, monkeypatch):
    u = ui
    u.c.start()
    u.d.reject()
    monkeypatch.setattr(u.b, "check", lambda: True)
    u.c.request()
    u.d.reject()
    assert not u.b.answers
    u.c.receive(dict(kind="begin", id=8, manual=True))
    u.c.receive(dict(kind="begin", id=9, manual=True))
    assert u.b.answers == [(8, "cancel")] and u.c.token == 8


def test_save_consent_cancellation(ui):
    u = ui
    open_file(u.w, u.path, "修改中")
    u.w._replace_sequence_range(0, 3, "CCC")
    begin(u)
    QTimer.singleShot(0, u.d.buttons["cancel"].click)
    click(u, "download")
    assert u.b.answers == [(1, "cancel")] and u.w._active_session.dirty
    end(u)
    assert not u.g.update_locked
    u.w._replace_sequence_range(0, 3, "GGG")
    assert str(u.w._record.seq).startswith("GGG")


def test_auto_disabled_ignores_inflight_offer(ui):
    u = ui
    u.c.start()
    u.d.reject()
    u.c.receive(dict(kind="begin", id=1, manual=False))
    u.c.receive(OFFER)
    end(u)
    assert u.b.answers == [(1,"cancel")] and not u.d.isVisible()


def test_start_defers_during_recovery(ui, monkeypatch):
    u = ui
    pending = []
    monkeypatch.setattr(QTimer, "singleShot", lambda ms, fn: pending.append(fn))
    u.w._recovery_pending = True
    u.c.start()
    assert not u.c.started and not u.d.isVisible()
    u.w._recovery_pending = False
    pending.pop()()
    assert u.c.started and u.d.page == "notice"


def test_cancel_during_handshake_and_restore_timers(ui, monkeypatch):
    u = ui
    open_file(u.w, u.path)
    u.w._recovery_enabled = u.w._recovery_armed = True
    begin(u)
    click(u,"download")
    u.c.receive(dict(kind="ready", id=1))
    old = u.b.answer
    monkeypatch.setattr(u.b,"answer",lambda t, action: False if action == "install" else old(t,action))
    click(u,"install")
    end(u)
    assert not u.g.update_handoff and not u.g.update_locked and u.w._recovery_timer.isActive()
    assert not u.c.prefs.contains("target") and u.b.answers[-1] == (1,"cancel")


def test_preflight_storage_failure_and_normal_quit(ui,monkeypatch):
    u = ui
    open_file(u.w,u.path)
    u.w._recovery_enabled = u.w._recovery_armed = True
    begin(u)
    monkeypatch.setattr(u.g, "checkpoint", lambda *a, **k: False)
    click(u, "download")
    assert u.b.answers == [(1,"cancel")]
    assert u.g.windows and not u.g.quit_all()
    end(u)
    assert not u.g.update_locked and u.g.windows


def test_reject_quit_event_before_install(ui):
    u = ui
    begin(u)
    click(u, "download")
    event = QEvent(QEvent.Type.Quit)
    assert u.c.eventFilter(u.app, event)
    assert not event.isAccepted() and u.b.answers[-1] == (1, "cancel")
    end(u)
    assert u.g.windows and not u.g.update_locked


def test_initially_unavailable_updates(ui):
    u = ui
    u.c.backend = None
    u.c.start()
    assert not u.d.isVisible() and not u.c.timer.isActive()
    u.c.request()
    assert "尚不可用" in u.d.headline.text() and u.d.buttons["history"].isVisible()
