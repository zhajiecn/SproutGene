# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller spec for SproutGene macOS .app bundle"""

import os
import sys
from pathlib import Path
import runpy
import importlib.util

from PyInstaller.utils.hooks import collect_data_files, copy_metadata, collect_dynamic_libs
from PyInstaller.config import CONF
from PyInstaller.utils.hooks.qt import QtLibraryInfo

project_root = Path(SPECPATH)
sys.path.insert(0, str(project_root))
os.environ["QT_API"] = "pyside6"
# QtPy imports optional DataVisualization/OpenGL compatibility namespaces even
# when the application never uses them. Keep the four application modules and
# QtGui's verified Network/DBus transitive modules; fail closed for new addons.
allowed_qt_modules = {"QtCore", "QtGui", "QtWidgets", "QtSvg", "QtNetwork", "QtDBus"}
pyside_root = Path(importlib.util.find_spec("PySide6").origin).parent
unused_qt_modules = sorted({"PySide6." + path.name.split(".")[0]
                            for path in pyside_root.glob("Qt*.so")
                            if path.name.split(".")[0] not in allowed_qt_modules})
# QtGui's default hook collects every image/input-context plugin. Some unused
# ones pull GPL-only VirtualKeyboard, QtPdf/WebEngine, or QML/Quick. Select
# plugins before dependency analysis, rather than deleting only Python imports.
allowed_qt_plugins = {
    "platforms": {"libqcocoa.dylib", "libqoffscreen.dylib", "libqminimal.dylib"},
    "imageformats": {"libqsvg.dylib", "libqjpeg.dylib", "libqgif.dylib",
                     "libqico.dylib", "libqicns.dylib"},
    "styles": {"libqmacstyle.dylib"},
    "tls": {"libqcertonlybackend.dylib", "libqsecuretransportbackend.dylib"},
    "networkinformation": {"libqapplenetworkinformation.dylib"},
    "printsupport": set(),
}
collect_qt_plugins_original = QtLibraryInfo.collect_plugins
def collect_selected_qt_plugins(info, plugin_type):
    if sys.platform != "darwin":
        raise RuntimeError("This spec's Qt plugin policy is macOS-specific")
    allowed = allowed_qt_plugins.get(plugin_type, set())
    if not allowed:
        return []
    return [(src, dest) for src, dest in collect_qt_plugins_original(info, plugin_type)
            if Path(src).name in allowed]
QtLibraryInfo.collect_plugins = collect_selected_qt_plugins
native_binaries = []
build_scores = runpy.run_path(str(project_root / "scripts" / "build_sanger_scores.py"))["build_kernel"]
score_path = build_scores(Path(CONF["workpath"]) / "native_scores", deployment_target="14.0")
native_binaries.append((str(score_path), "sproutgene/core/native"))
if sys.platform == "darwin":
    build_guard = runpy.run_path(
        str(project_root / "scripts" / "build_macos_accessibility_guard.py")
    )["build_guard"]
    guard_path = build_guard(Path(CONF["workpath"]) / "native")
    native_binaries.append((str(guard_path), "sproutgene/platform/_native"))

# The standalone engine is supplied as a separate directory. Its three programs
# only depend on macOS system libraries; no Primer3 library enters the host.
from sproutgene import __version__
from sproutgene.core.primer3_engine import bundled_engine_config, inspect_engine
engine = inspect_engine(bundled_engine_config())
engine_datas = [(str(engine.directory / name), "primer3_engine/" + str(Path(name).parent))
                for name in [*engine.file_hashes, "engine_manifest.json"]]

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
    ] + engine_datas + collect_data_files("qdarkstyle") + copy_metadata("seguid") + copy_metadata("pydna"),
    hiddenimports=[
        "PySide6.QtCore",
        "PySide6.QtGui",
        "PySide6.QtWidgets",
        "PySide6.QtSvg",
        "shiboken6",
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
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    # A single binding; omit optional developer-only imports from the shipped package.
    # This GUI/SDK does not provide a readline-based interactive shell. CPython's
    # site/doctest/debugging imports are optional collectors of its GNU extension;
    # retain those standard-library modules, but never ship the extension/library.
    excludes=["readline", "gnureadline", "html2text", "snapgene_reader", "primer3", "primer3.bindings", "primer3.thermoanalysis", "PyQt5", "PyQt6", "PyQt6.sip", "sip", "PySide2",
              "pytest", "_pytest", "pygments", "PySide6.QtPdf", "PySide6.QtPdfWidgets",
              "PySide6.QtQml", "PySide6.QtQuick", "PySide6.QtQuickWidgets",
              "PySide6.QtVirtualKeyboard"] + unused_qt_modules,
    # External source must actually load; pyz+py would retain frozen duplicates.
    module_collection_mode={"PySide6": "py", "shiboken6": "py"},
    noarchive=False,
    optimize=0,
)
QtLibraryInfo.collect_plugins = collect_qt_plugins_original

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="SproutGene",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name="SproutGene",
)

app = BUNDLE(
    coll,
    name="SproutGene.app",
    icon=str(project_root / "assets" / "macos" / "SproutGene.icns"),
    bundle_identifier="cn.sproutgene.viewer",
    info_plist={
        "CFBundleName": "SproutGene",
        "CFBundleDisplayName": "SproutGene",
        "CFBundleShortVersionString": __version__,
        "CFBundleVersion": __version__,
        "CFBundleExecutable": "SproutGene",
        "CFBundlePackageType": "APPL",
        "NSHighResolutionCapable": True,
        # PySide6 6.11.1 wheel's actual wrappers/shiboken minos is 15.0,
        # despite its macosx_13_0 wheel tag and Qt frameworks' minos 13.
        "LSMinimumSystemVersion": "15.0",
    },
)
