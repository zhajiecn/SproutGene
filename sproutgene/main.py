"""SproutGene 程序入口"""

import os
import sys

# One Qt binding per application process, including QDarkStyle's QtPy selector.
os.environ["QT_API"] = "pyside6"


def qt_binding_check(output_path):
    """Inspect the packaged runtime without loading documents or preferences."""
    import ctypes
    import json
    from pathlib import Path
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    import PySide6
    import shiboken6
    import PySide6.support
    from PySide6 import QtCore, QtSvg, QtWidgets
    app = QtWidgets.QApplication([])
    app.setApplicationName("SproutGeneBindingCheck")
    paths = {name: sys.modules[name].__file__ for name in (
        "PySide6", "PySide6.support", "PySide6.QtCore", "PySide6.QtSvg", "shiboken6")}
    images = []
    if sys.platform == "darwin":
        dyld = ctypes.CDLL(None)
        dyld._dyld_image_count.restype = ctypes.c_uint32
        dyld._dyld_get_image_name.argtypes = [ctypes.c_uint32]
        dyld._dyld_get_image_name.restype = ctypes.c_char_p
        images = [dyld._dyld_get_image_name(i).decode() for i in range(dyld._dyld_image_count())]
    elif sys.platform == "win32":
        from sproutgene.platform.windows_modules import loaded_images
        images = loaded_images()
    markers = {}
    for symbol, fragment in (("SGQtSvgReplacementMarker", "QtSvg.framework"),
                             ("SGShibokenReplacementMarker", "libshiboken6")):
        for path in images:
            if fragment not in path:
                continue
            try:
                library = ctypes.CDLL(path)
                function = getattr(library, symbol)
                function.restype = ctypes.c_char_p
                markers[symbol] = function().decode()
            except AttributeError:
                pass
    frozen = bool(getattr(sys, "frozen", False))
    package_root = Path(sys._MEIPASS).resolve() if frozen else None
    report = {
        "binding": "PySide6", "binding_version": PySide6.__version__,
        "qt_version": QtCore.qVersion(), "shiboken_version": shiboken6.__version__,
        "platform": app.platformName(), "frozen": frozen, "module_paths": paths,
        "qt_library_paths": {kind.name: QtCore.QLibraryInfo.path(kind) for kind in (
            QtCore.QLibraryInfo.LibraryPath.PrefixPath, QtCore.QLibraryInfo.LibraryPath.LibrariesPath,
            QtCore.QLibraryInfo.LibraryPath.PluginsPath)},
        "qt_loaded_images": [p for p in images if any(s in p.replace("\\", "/") for s in (
            "/Qt", "/qwindows.dll", "/qoffscreen.dll", "libpyside", "libshiboken", "sproutgene_accessibility"))],
        "replacement_markers": markers,
        "python_replacement_marker": getattr(PySide6.support, "_sproutgene_replacement_probe", None),
        "no_settings_or_recovery_used": True,
    }
    report["passed"] = (PySide6.__version__ == shiboken6.__version__ == QtCore.qVersion() == "6.11.1"
                        and not any(n.startswith(("PyQt6", "PyQt5", "PySide2")) for n in sys.modules)
                        and (not frozen or all(Path(p).resolve().is_relative_to(
                            package_root.parent) for p in paths.values())))
    Path(output_path).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0 if report["passed"] else 1


def main():
    if sys.platform == "win32" and len(sys.argv) == 3 and sys.argv[1] == "--windows-native-check":
        from sproutgene.platform.windows_native_check import native_check
        sys.exit(native_check(sys.argv[2]))
    if len(sys.argv) == 3 and sys.argv[1] == "--readline-check":
        from sproutgene.core.readline_diagnostic import readline_check
        sys.exit(readline_check(sys.argv[2]))
    if len(sys.argv) == 3 and sys.argv[1] == "--html-import-check":
        from sproutgene.core.html_import_diagnostic import html_import_check
        sys.exit(html_import_check(sys.argv[2]))
    if len(sys.argv) == 3 and sys.argv[1] == "--qt-binding-check":
        sys.exit(qt_binding_check(sys.argv[2]))
    if len(sys.argv) == 3 and sys.argv[1] == "--runtime-check":
        from sproutgene.core.primer3_diagnostic import runtime_check
        sys.exit(runtime_check(sys.argv[2]))
    if len(sys.argv)==4 and sys.argv[1]=="--assembly-worker":
        from sproutgene.core.assembly_job import worker_main
        worker_main(sys.argv[2],sys.argv[3])
        return
    from PySide6.QtWidgets import QApplication, QMessageBox
    from sproutgene.ui.main_window import MainWindow
    from sproutgene.platform.macos_accessibility import install_macos_accessibility_guard
    from PySide6.QtCore import QEvent, QTimer

    class DocumentApplication(QApplication):
        """Queue Finder events until the startup recovery prompt has finished."""
        def event(self, event):
            if event.type() == QEvent.Type.FileOpen and event.file():
                self.pending.append(event.file())
                QTimer.singleShot(0, self.drain)
                return True
            return super().event(event)

        def drain(self):
            if self.group is None:
                return
            if self.group.busy or any(w._recovery_pending or w._save_in_progress
                                      for w in self.group.windows):
                QTimer.singleShot(150, self.drain)
                return
            window = self.group.active
            if window is not None:
                paths, self.pending = self.pending, []
                for path in dict.fromkeys(paths):
                    window._open_file(path)

        def __init__(self, args):
            self.group = None
            self.pending = [arg for arg in args[1:] if not arg.startswith("-")
                            and os.path.isfile(arg)]
            super().__init__(args)

    app = DocumentApplication(sys.argv)
    app.setApplicationName("SproutGene")
    app.setOrganizationName("SproutGene")

    guard = install_macos_accessibility_guard()
    app.setProperty("sproutgene_accessibility_guard", guard.status)
    if guard.status == "failed":
        message = "macOS 界面兼容性组件未能加载，请重新构建或安装 SproutGene。\n" + guard.detail
        print(message, file=sys.stderr)
        if app.platformName() != "offscreen":
            QMessageBox.critical(None, "SproutGene 启动检查失败", message)
        sys.exit(1)
    if guard.status in {"installed", "already_installed"}:
        print(f"SproutGene macOS accessibility guard: {guard.status}; Qt {guard.qt_version}", file=sys.stderr)

    window = MainWindow(restore_session=True)
    app.group = window._window_group
    window.show()
    QTimer.singleShot(0, app.drain)

    if sys.platform == "win32":
        from sproutgene.ui.windows_updates import service
        updates = service(app.group)
        app.commitDataRequest.connect(updates.session_shutdown)
        updates.start()
    code = app.exec()
    if sys.platform == "win32":
        updates.after_exit(code)
    sys.exit(code)


if __name__ == "__main__":
    main()
