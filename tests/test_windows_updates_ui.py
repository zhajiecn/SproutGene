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
