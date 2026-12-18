"""将用户偏好写入测试临时目录，避免真实配置影响全套验收。"""

import pytest
from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QApplication


@pytest.fixture(scope="session", autouse=True)
def isolated_qsettings(tmp_path_factory):
    root = tmp_path_factory.mktemp("qsettings")
    previous = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(
        QSettings.Format.IniFormat,
        QSettings.Scope.UserScope,
        str(root),
    )
    try:
        yield
    finally:
        QSettings.setDefaultFormat(previous)


@pytest.fixture(scope="session", autouse=True)
def stable_qapplication(isolated_qsettings):
    """保留 QApplication 的 Python 引用，避免模块级 fixture 间被回收。"""
    app = QApplication.instance() or QApplication([])
    from sproutgene.platform.gui_gc import install_gui_gc
    collector = install_gui_gc(app)
    try:
        if app.platformName() == "offscreen":
            from tests.qt_clipboard_cleanup import clipboard_bytes, restore_offscreen_clipboard
            original_clipboard = clipboard_bytes(app.clipboard())
            try:
                yield app
            finally:
                restore_offscreen_clipboard(app, original_clipboard)
        else:
            yield app
    finally:
        collector.stop()
