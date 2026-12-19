"""Exercise a real Qt window in separate processes with a synthetic document.

Run from the source root with python -m scripts.smoke_windows_desktop.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
LABEL = "芽苗 α – 测试"


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def exercise(folder, action):
    from PySide6.QtCore import QSettings, QTimer
    from PySide6.QtWidgets import QApplication
    from sproutgene.core.feature_template_store import FeatureTemplateStore
    from sproutgene.ui.main_window import MainWindow
    from sproutgene import load

    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(folder))
    app = QApplication([])
    app.setApplicationName("SproutGeneDesktopTest")
    win = MainWindow(recovery_root=str(folder / "recovery"),
                     feature_template_store=FeatureTemplateStore(folder / "library.json"))
    original = folder / "示例 α.gb"
    saved = folder / "记录 α.sgene"
    report = folder / (action + ".json")

    def verify():
        try:
            print(action, "opening", flush=True)
            if action == "recover":
                require(win._restore_session() == 1, "missing checkpoint")
                require(win._is_modified(), "lost dirty state")
            else:
                require(win._open_file(str(original if action == "edit" else saved)), "open failed")
            expected = load(str(original))
            require(str(win._record.seq) == str(expected.seq), "sequence changed")
            if action == "edit":
                feature = win._record.features[0]
                loc = feature.location
                require(win._edit_feature(feature, name=LABEL, type=feature.type, strand=loc.strand,
                                           start=int(loc.start), end=int(loc.end)), "edit failed")
                require(win._is_modified() and win._checkpoint_session(), "checkpoint failed")
            require(len(win._record.features) == len(expected.features), "annotation count changed")
            require(win._record.features[0].qualifiers["label"] == [LABEL], "label changed")
            require(win._record.features[0].location == expected.features[0].location, "position changed")
            if action == "recover":
                require(win._save_to_path(str(saved)) and not win._is_modified(), "save failed")
            if action != "edit":
                require(win.close(), "close refused")
            else:
                # Leave an uncommitted checkpoint without a normal discard/close.
                win._recovery_timer.stop()
                win.hide()
            report.write_text(json.dumps({"step": action, "platform": app.platformName(),
                                          "length": len(expected.seq), "passed": True}), encoding="utf-8")
            app.exit(0)
        except Exception:
            import traceback
            traceback.print_exc()
            app.exit(1)

    win.show()
    QTimer.singleShot(0, verify)
    return app.exec()


def main():
    base = ROOT / ".local" / "windows" / "tmp"
    base.mkdir(parents=True, exist_ok=True)
    if len(sys.argv) == 3:
        folder = Path(sys.argv[2]).resolve()
        require(folder.parent == base.resolve(), "invalid test directory")
        return exercise(folder, sys.argv[1])
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    with tempfile.TemporaryDirectory(prefix="Windows 示例 ", dir=base) as name:
        folder = Path(name)
        source = ROOT / "test_plasmid.gb"
        original = folder / "示例 α.gb"
        shutil.copyfile(source, original)
        digest = hashlib.sha256(source.read_bytes()).digest()
        for action in ("edit", "recover", "reopen"):
            subprocess.run([sys.executable, "-m", "scripts.smoke_windows_desktop", action, name],
                           cwd=ROOT, check=True, timeout=90)
            result = json.loads((folder / (action + ".json")).read_text(encoding="utf-8"))
            require(result["step"] == action and result["passed"], action)
            require(result["platform"] == os.environ["QT_QPA_PLATFORM"], "wrong Qt platform")
            require(hashlib.sha256(original.read_bytes()).digest() == digest, "original changed")
            print(json.dumps(result), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
