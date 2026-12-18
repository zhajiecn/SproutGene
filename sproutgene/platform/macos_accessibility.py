"""Version-scoped native guard for the Cocoa table ownership bug QTBUG-149612.

Call after constructing QApplication and before creating any application widgets.
The bridge contains no Python callbacks and leaves accessibility fully available.
"""
from dataclasses import dataclass
import ctypes
from pathlib import Path
import sys


AFFECTED_QT_VERSIONS = frozenset({"6.11.0", "6.11.1", "6.11.2"})
LIBRARY_NAME = "libsproutgene_accessibility_guard.dylib"
_native_library = None  # Retain the library whose native methods are installed.


@dataclass(frozen=True)
class GuardStatus:
    status: str
    qt_version: str | None = None
    detail: str = ""

    @property
    def ok(self) -> bool:
        return self.status in {"installed", "already_installed", "not_needed"}


def install_macos_accessibility_guard() -> GuardStatus:
    """Install the checked native workaround, returning a reportable status.

    Affected builds must treat ``failed`` as a startup error rather than continue
    into the table views known to crash. Development builds use
    ``python scripts/build_macos_accessibility_guard.py`` to produce the library.
    """
    global _native_library
    if sys.platform != "darwin":
        return GuardStatus("not_needed", detail="Platform is not macOS")

    from PySide6.QtCore import QThread, qVersion
    from PySide6.QtWidgets import QApplication

    version = qVersion()
    if version not in AFFECTED_QT_VERSIONS:
        return GuardStatus("not_needed", version, "Qt runtime is outside the verified workaround scope")
    app = QApplication.instance()
    if not isinstance(app, QApplication):
        return GuardStatus("failed", version, "QApplication must exist before guard installation")
    if QThread.currentThread() != app.thread():
        return GuardStatus("failed", version, "Guard must be installed on the GUI thread")
    # Offscreen/minimal Qt platforms have no Cocoa class and do not execute the
    # affected code. This also keeps headless tests independent of macOS UI.
    if app.platformName() != "cocoa":
        return GuardStatus("not_needed", version, "The active Qt platform is not Cocoa")

    path = Path(__file__).resolve().parent / "_native" / LIBRARY_NAME
    try:
        library = _native_library or ctypes.CDLL(str(path))
        install = library.SGInstallAccessibilityGuard
        install.argtypes = []
        install.restype = ctypes.c_int
        status = install()
    except (OSError, AttributeError) as exc:
        return GuardStatus("failed", version, f"Cannot load macOS accessibility guard: {exc}")

    if status in (0, 1):
        _native_library = library
        return GuardStatus("installed" if status == 0 else "already_installed", version,
                           "QTBUG-149612 parent-owned table elements retain their parent interface")
    reasons = {
        -1: "Native guard requires the main thread",
        -2: "QMacAccessibilityElement class is missing",
        -3: "Qt Cocoa accessibility ivars or object layout differ from the verified version",
        -4: "Qt Cocoa accessibility method signatures differ from the verified version",
        -5: "Qt Cocoa accessibility methods are inherited instead of owned by the expected class",
    }
    return GuardStatus("failed", version, reasons.get(status, f"Unexpected native guard status {status}"))
