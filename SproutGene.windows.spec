"""Windows x64 directory bundle for the Windows preview."""
import importlib.util
import os
from pathlib import Path
import sys

from PyInstaller.config import CONF
from PyInstaller.utils.hooks import collect_data_files, collect_dynamic_libs, copy_metadata
from PyInstaller.utils.hooks.qt import QtLibraryInfo

if sys.platform != "win32" or sys.maxsize <= 2**32:
    raise RuntimeError("Build in Windows x64")
project_root = Path(SPECPATH)
sys.path.insert(0, str(project_root))
os.environ["QT_API"] = "pyside6"

from sproutgene.core.primer3_engine import bundled_engine_config, inspect_engine
engine = inspect_engine(bundled_engine_config())
if any(exe.suffix.lower() != ".exe" for exe in engine.executables.values()):
    raise RuntimeError("Missing Windows CLI runtime")
engine_datas = [(str(engine.directory / name), str(Path("primer3_engine") / Path(name).parent))
                for name in [*engine.file_hashes, "engine_manifest.json"]]
native_binaries = [(str(project_root / "sproutgene/core/native/sanger_scores.dll"),
                    "sproutgene/core/native")]

allowed = {"QtCore", "QtGui", "QtWidgets", "QtSvg", "QtNetwork"}
pyside = Path(importlib.util.find_spec("PySide6").origin).parent
unused_qt_modules = ["PySide6." + f.stem for f in pyside.glob("Qt*.pyd") if f.stem not in allowed]
plugins = {
    "platforms": {"qwindows.dll", "qoffscreen.dll"},
    "imageformats": {"qsvg.dll", "qjpeg.dll", "qgif.dll", "qico.dll"},
    "iconengines": {"qsvgicon.dll"},
    "styles": {"qmodernwindowsstyle.dll", "qwindowsvistastyle.dll"},
    "tls": {"qcertonlybackend.dll", "qschannelbackend.dll"},
    "networkinformation": {"qnetworklistmanager.dll"},
}
collect_qt_plugins_original = QtLibraryInfo.collect_plugins


def selected(info, plugin_type):
    if plugin_type not in plugins:
        return []
    return [(src, dst) for src, dst in collect_qt_plugins_original(info, plugin_type)
            if Path(src).name.lower() in plugins[plugin_type]]


QtLibraryInfo.collect_plugins = selected

a = Analysis(
    [str(project_root / "sproutgene" / "main.py")],
    pathex=[str(project_root)],
    binaries=native_binaries + collect_dynamic_libs("pydivsufsort"),
    datas=[
        (str(project_root / "LICENSE"), "."),
        (str(project_root / "USER_AGREEMENT.md"), "."),
        (str(project_root / "sproutgene" / "ui" / "help_assets"), "sproutgene/ui/help_assets"),
        (str(project_root / "sproutgene" / "ui" / "license_assets"), "sproutgene/ui/license_assets"),
        # Include project data files
        (str(project_root / "test_plasmid.gb"), "."),
        # Ship only the independent statistics, never legacy Kazusa/raw inputs.
        (str(project_root / "sproutgene" / "core" / "data" / "independent_codon_usage_v1.json"), "sproutgene/core/data"),
    ] + sum((copy_metadata(package) for package in ("cryptography", "cffi", "pycparser")), []) + engine_datas + collect_data_files("qdarkstyle") + copy_metadata("seguid") + copy_metadata("pydna"),
    hiddenimports=[
        "PySide6.QtCore",
        "PySide6.QtGui",
        "PySide6.QtWidgets",
        "PySide6.QtSvg",
        "shiboken6",
        "sproutgene.platform.windows_job",
        "sproutgene.platform.windows_modules",
        "Bio",
        "Bio.SeqIO",
        "Bio.Seq",
        "Bio.SeqRecord",
        "Bio.SeqFeature",
        "Bio.Restriction",
        "Bio.Restriction.Restriction",
        "Bio.Align",
        "Bio.SeqUtils",
        "pydna",
        "pydna.dseqrecord",
        "pydna.dseq",
        "pydna.amplify",
        "pydna.primer",
        "pydna.assembly2",
        "pydna.gel",
        "pydna.ladders",
        "sproutgene._vendor.snapgene_reader",
        "sproutgene.core.html_text",
        "scipy",
        "scipy.interpolate",
        "PIL",
        "PIL.Image",
        "PIL.ImageDraw",
        "xmltodict",
        "networkx",
        "pydantic",
        "regex",
        "seguid",
        "pyfiglet",
        "qdarkstyle",
        "httpx",
        "httpcore",
        "h11",
        "certifi",
        "idna",
    ],
    hookspath=[str(project_root / "installer/windows/hooks")],
    hooksconfig={},
    runtime_hooks=[],
    # A single binding; omit optional developer-only imports from the shipped package.
    # This GUI/SDK does not provide a readline-based interactive shell. CPython's
    # site/doctest/debugging imports are optional collectors of its GNU extension;
    # retain those standard-library modules, but never ship the extension/library.
    excludes=["tkinter", "_tkinter", "readline", "gnureadline", "html2text", "snapgene_reader", "primer3", "primer3.bindings", "primer3.thermoanalysis", "PyQt5", "PyQt6", "PyQt6.sip", "sip", "PySide2",
              "pytest", "_pytest", "pygments", "PySide6.QtPdf", "PySide6.QtPdfWidgets",
              "PySide6.QtQml", "PySide6.QtQuick", "PySide6.QtQuickWidgets",
              "PySide6.QtVirtualKeyboard"] + unused_qt_modules,
    # External source must actually load; pyz+py would retain frozen duplicates.
    module_collection_mode={"PySide6": "py", "shiboken6": "py"},
    noarchive=False,
    optimize=0,
)
QtLibraryInfo.collect_plugins = collect_qt_plugins_original

# Do not redistribute OS files or a second OpenSSL pair from the builder PATH.
from scripts.validate_windows_bundle import excluded_runtime
a.binaries = [entry for entry in a.binaries if not excluded_runtime(entry[0])]

pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="SproutGene",
          console=False, debug=False, strip=False, upx=False,
          version=str(project_root / "installer/windows/version.txt"),
          icon=str(Path(CONF["workpath"]).parent / "SproutGene.ico"))
coll = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name="SproutGene")
