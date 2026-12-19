"""Capture the entire application in an isolated Qt profile. Run from the project root."""
import argparse
import hashlib
import json
import platform
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from PySide6.QtCore import QSettings, qVersion
from PySide6.QtGui import QFontInfo
from PySide6.QtWidgets import QApplication, QGraphicsSimpleTextItem
from sproutgene.ui.main_window import MainWindow


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--sample", type=Path, default=Path("test_plasmid.gb"))
    parser.add_argument("--dark", action="store_true")
    parser.add_argument("--width", type=int, default=1600)
    parser.add_argument("--repeat", type=int, default=1)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(out / "config"))
    app = QApplication([])
    from sproutgene.platform.macos_accessibility import install_macos_accessibility_guard
    guard = install_macos_accessibility_guard()
    if not guard.ok:
        raise RuntimeError(guard.detail)
    data = dict(guard=guard.status, python=platform.python_version(), qt=qVersion(), platform=app.platformName(),
                sha256=hashlib.sha256(args.sample.read_bytes()).hexdigest(), dark=args.dark)
    times = []

    def settle():
        for _ in range(5):
            app.processEvents()

    def snap(name):
        settle()
        if not i:
            assert w.grab().save(str(out / (name + ".png")))

    for i in range(args.repeat):
        w = MainWindow()
        w.resize(args.width, 760 if args.width <= 1000 else 900)
        w.show()
        w._apply_effective_theme(args.dark)
        snap("welcome")
        timing = {}

        def measure(label, operation):
            start = perf_counter()
            operation()
            settle()
            timing[label] = round(1000 * (perf_counter() - start), 2)

        measure("open", lambda: w._open_file(str(args.sample)))
        assert w._record is not None
        v, m = w._seq_view, w._plasmid_view
        data.update(window=w.size().toTuple(), dpr=w.devicePixelRatioF(), tab=w._tab_widget.currentIndex(),
                    central=w.centralWidget().width() / w.width(), name=m._last[3],
                    features=len(w._record.features), font=QFontInfo(v._font()).family(),
                    layers=m.display_options.as_dict(), enzymes=sorted(w._enzyme_panel.selected_enzyme_names()))
        w._tab_widget.setCurrentIndex(0)
        snap("info")
        measure("sequence", lambda: w._tab_widget.setCurrentIndex(1))
        snap("sequence")
        data.update(bp=v._bases_per_line, block=v._block_height, visible=v.visible_base_range(),
                    viewport=v.viewport().size().toTuple())
        v.set_bases_per_line(130)
        snap("fixed")
        items = [t for t in v.scene().items() if isinstance(t, QGraphicsSimpleTextItem)]
        data["end_130"] = sum(t.text() == "130" for t in items)
        data["overlaps"] = sum(t.sceneBoundingRect().intersects(b.sceneBoundingRect())
                               for t in items if t.text() in ("3′", "5′")
                               for b in items if len(b.text()) == 130)
        w._tab_widget.setCurrentIndex(2)
        settle()
        measure("fit", m.fit_to_view)
        snap("map")
        data["scale_before"] = m.transform().m11()
        w.resize(2340, 1250)
        settle()
        data["scale_after"] = m.transform().m11()
        snap("resized")
        w.resize(*data["window"])
        settle()
        feature = max(w._record.features, key=len)
        measure("link", lambda: w._on_feature_selected(feature))
        w._tab_widget.setCurrentIndex(1)
        snap("linked")
        data["linked_items"] = len(v.items(v.viewport().rect()))
        assert data["linked_items"] > 0, "Empty sequence viewport after jump"
        data["linked_range"] = v.visible_base_range()
        w._enzyme_panel.show()
        w._history_panel.show()
        snap("panels")
        times.append(timing)
        w.close()
        w.deleteLater()
        settle()
    data["times_ms"] = times
    (out / "manifest.json").write_text(json.dumps(data, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
