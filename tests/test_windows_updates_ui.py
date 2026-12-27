from types import SimpleNamespace
from PySide6.QtCore import QSettings
from sproutgene.ui import windows_updates as ui


def test_schedule_and_shared_preferences(tmp_path):
    assert ui.due(100000, 0, 0)
    assert not ui.due(100000, 99999, 0)
    assert not ui.due(100000, 0, 100001)
    group = SimpleNamespace(windows=[])
    u = ui.service(group)
    assert u is ui.service(group)
    u.settings = QSettings(str(tmp_path/"test.ini"), QSettings.Format.IniFormat)
    u.kind = "setup"
    u.open()
    assert not u.enabled()
    u.panel.auto.click()
    u.panel.mode.setCurrentIndex(2)
    assert u.mode() == 2
    u.settings.setValue("queued", "0.3.3.4")
    u.panel.auto.click()
    assert not u.enabled() and not u.settings.contains("queued")
    u.panel.close()
    u.panel.deleteLater()


def test_no_manifest_different_from_up_to_date(tmp_path):
    u = ui.Updates(SimpleNamespace(windows=[]))
    u.settings = QSettings(str(tmp_path/"cfg.ini"), QSettings.Format.IniFormat)
    u.checked(None)
    assert "暂无" in u.panel.status.text() or "尚无" in u.panel.status.text()
    u.checked(SimpleNamespace(build=ui.BUILD))
    assert "最新" in u.panel.status.text()
    u.panel.deleteLater()


def test_update_preflight_never_cancels_and_never_discards():
    from sproutgene.ui.window_group import WindowGroup
    group = WindowGroup()
    calls = []
    w = SimpleNamespace(_save_in_progress=False, _recovery_pending=False, _restoring_session=False,
                        _switching_session=False, _tools={},
                        _has_running_consensus_tasks=lambda cancel=False:calls.append(cancel) or True)
    group.windows = [w]
    assert group.close_for_update() and calls == [False]
    w._has_running_consensus_tasks = w._has_running_template_tasks = lambda:False
    w._has_running_fish_tasks = w._has_running_primer3_tasks = lambda:False
    w._tools["draft"] = SimpleNamespace(findChildren=lambda _:[], _tool_draft=True)
    assert "草稿" in group.close_for_update()
    w._tools.clear()
    w._recovery_timer = SimpleNamespace(stop=lambda:None)
    w._schedule_session_checkpoint = w._capture_document = lambda:None
    w._active_session = SimpleNamespace(dirty=True)
    w._sessions = [w._active_session]
    w._activate_document = lambda session:None
    w._on_save = lambda:False
    assert "保存" in group.close_for_update()
    assert not group.update_locked and not group.update_handoff and group.windows == [w]


def test_exit_arms_only_after_normal_close(monkeypatch, tmp_path):
    u = ui.Updates(SimpleNamespace(windows=[]))
    u.kind = "setup"
    u.settings = QSettings(str(tmp_path/"exit.ini"), QSettings.Format.IniFormat)
    u.settings.setValue("queued","stamp")
    calls = []
    monkeypatch.setattr(ui.handoff,"prepare",lambda *a:calls.append(a) or "ready")
    monkeypatch.setattr(ui.handoff,"commit",lambda proc:calls.append(proc))
    u.after_exit(0)
    assert not calls
    u.normal_exit = True
    u.after_exit(0)
    assert not calls
    u.shutdown = False
    u.after_exit(0)
    assert calls == [(u.root, "stamp", False), "ready"]
    assert not u.queued()
