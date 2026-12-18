"""Exercise real process teardown, including unknown binary clipboard formats."""
import os
from pathlib import Path
import subprocess
import sys

import pytest

from tests.qt_clipboard_cleanup import restore_offscreen_clipboard


def test_cleanup_refuses_native_platform_before_accessing_clipboard():
    class NativeApp:
        def platformName(self):
            return "cocoa"

        def clipboard(self):
            pytest.fail("The native clipboard must not be accessed")

    with pytest.raises(RuntimeError, match="must not write a native clipboard"):
        restore_offscreen_clipboard(NativeApp(), {"text/plain": b"synthetic"})


@pytest.mark.parametrize("empty_original", [False, True])
def test_offscreen_native_restore_keeps_every_format_and_exits_cleanly(empty_original):
    code = r'''
from PySide6.QtCore import QMimeData
from PySide6.QtWidgets import QApplication
from shiboken6 import ownedByPython, isValid
from tests.qt_clipboard_cleanup import clipboard_bytes, restore_offscreen_clipboard
app = QApplication([])
clipboard = app.clipboard()
original = QMimeData()
if not EMPTY:
    original.setText("synthetic 中文")
    original.setHtml("<b>synthetic 中文</b>")
    original.setData("application/x-sproutgene-test", b"\x00\xffpayload\x00")
    original.setData("application/unknown-format", bytes(range(256)))
clipboard.setMimeData(original)
expected = clipboard_bytes(clipboard)
test_mime = QMimeData()
test_mime.setText("temporary test content")
clipboard.setMimeData(test_mime)
assert not isValid(original)
restore_offscreen_clipboard(app, expected)
assert not isValid(test_mime)
assert not ownedByPython(clipboard.mimeData())
assert clipboard_bytes(clipboard) == expected
assert set(clipboard.mimeData().formats()) == set(expected)
print("complete MIME snapshot restored; native clipboard owns no Python subclass", flush=True)
'''.replace("EMPTY", repr(empty_original))
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen", QT_API="pyside6")
    result = subprocess.run(
        [sys.executable, "-c", code], cwd=Path(__file__).resolve().parents[1],
        env=env, capture_output=True, text=True, timeout=20,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "complete MIME snapshot restored" in result.stdout
