"""Candidate safety, diagnostic boundaries and native deployment targeting."""
import importlib.util
import json
from pathlib import Path
import plistlib
import re
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location("test_" + name, ROOT / "scripts" / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("protected", [ROOT, ROOT / "dist", ROOT / "dist/SproutGene.app",
                                       ROOT / "sproutgene", ROOT / ".local",
                                       ROOT / ".local/pyside6-migration/env",
                                       ROOT / ".local/pyside6-migration/native"])
def test_artifact_paths_cannot_target_delivered_app_source_or_isolation(protected, tmp_path):
    module = load_script("build")
    with pytest.raises(ValueError):
        module.checked_paths(protected, tmp_path / "work")


def test_clean_requires_both_explicit_paths_and_does_not_touch_defaults(tmp_path):
    module = load_script("build")
    dist = tmp_path / "dist"
    dist.mkdir()
    marker = dist / "keep"
    marker.write_text("preserve")
    with pytest.raises(SystemExit):
        module.main(["--clean", "--distpath", str(dist)])
    assert marker.read_text() == "preserve"
    work = tmp_path / "work"
    work.mkdir()
    module.main(["--clean", "--distpath", str(dist), "--workpath", str(work)])
    assert not dist.exists() and not work.exists()


def test_build_refuses_existing_outputs_instead_of_overwriting(tmp_path):
    module = load_script("build")
    dist = tmp_path / "dist"
    dist.mkdir()
    marker = dist / "delivered-copy"
    marker.write_bytes(b"original")
    with pytest.raises(ValueError, match="not empty"):
        module.build(dist, tmp_path / "work")
    assert marker.read_bytes() == b"original"


def test_dist_work_overlap_and_formal_symlink_are_rejected(tmp_path):
    module = load_script("build")
    with pytest.raises(ValueError):
        module.checked_paths(tmp_path / "out", tmp_path / "out/work")
    link = tmp_path / "alias"
    link.symlink_to(ROOT / "dist", target_is_directory=True)
    with pytest.raises(ValueError):
        module.checked_paths(link, tmp_path / "work")


def test_build_preserves_work_cache_and_does_not_force_overwrite(tmp_path, monkeypatch):
    module = load_script("build")
    work = tmp_path / "work"
    work.mkdir()
    marker = work / "cache"
    marker.write_bytes(b"unchanged")
    dist = tmp_path / "dist"
    import PyInstaller.__main__
    calls = []
    def fake_build(args):
        calls.append(args)
        (dist / "SproutGene.app/Contents").mkdir(parents=True)
    monkeypatch.setattr(PyInstaller.__main__, "run", fake_build)
    assert module.build(dist, work) == dist / "SproutGene.app"
    assert marker.read_bytes() == b"unchanged"
    assert "--noconfirm" not in calls[0]


@pytest.mark.skipif(sys.platform != "darwin", reason="Mach-O deployment command is macOS-only")
def test_real_sanger_build_freezes_14_even_on_new_host(tmp_path, monkeypatch):
    module = load_script("build_sanger_scores")
    monkeypatch.setenv("MACOSX_DEPLOYMENT_TARGET", "26.0")
    built = module.build_kernel(tmp_path / "kernel", deployment_target="14.0")
    commands = subprocess.run(["otool", "-l", str(built)], capture_output=True, text=True, check=True).stdout
    assert re.findall(r"\bminos\s+(\S+)", commands) == ["14.0"]
    assert subprocess.run(["lipo", "-archs", str(built)], capture_output=True, text=True, check=True).stdout.strip() == "arm64"


def valid_binding_report(contents):
    package = contents / "Resources/PySide6"
    package.mkdir(parents=True)
    for name in ("__init__.py", "QtCore.abi3.so"):
        (package / name).touch()
    shiboken = contents / "Resources/shiboken6/__init__.py"
    shiboken.parent.mkdir()
    shiboken.touch()
    lib = contents / "Frameworks/PySide6/Qt/lib"
    lib.mkdir(parents=True)
    images = []
    for name in ("QtCore.framework", "QtGui.framework", "QtWidgets.framework", "QtSvg.framework", "libpyside6.dylib", "libshiboken6.dylib"):
        path = lib / name
        path.touch()
        images.append(str(path))
    return {"passed": True, "binding": "PySide6", "binding_version": "6.11.1",
            "shiboken_version": "6.11.1", "qt_version": "6.11.1", "platform": "offscreen",
            "frozen": True, "no_settings_or_recovery_used": True, "qt_loaded_images": images,
            "module_paths": {"PySide6": str(package / "__init__.py"),
                             "PySide6.QtCore": str(package / "QtCore.abi3.so"),
                             "shiboken6": str(shiboken)},
            "qt_library_paths": {"LibrariesPath": str(lib)}}


def test_binding_report_rejects_host_leak_missing_paths_and_wrong_version(tmp_path):
    module = load_script("validate_macos_bundle")
    contents = tmp_path / "Candidate.app/Contents"
    report = valid_binding_report(contents)
    assert module.binding_report_valid(report, contents)
    outside = tmp_path / "host.so"
    outside.touch()
    report["module_paths"]["PySide6.QtCore"] = str(outside)
    assert not module.binding_report_valid(report, contents)
    report = valid_binding_report_for_existing(report, contents)
    report["qt_version"] = "6.11.2"
    assert not module.binding_report_valid(report, contents)
    report["qt_version"] = "6.11.1"
    report["qt_loaded_images"].append(str(outside))
    assert not module.binding_report_valid(report, contents)
    report["qt_loaded_images"].pop()
    del report["module_paths"]["shiboken6"]
    assert not module.binding_report_valid(report, contents)


def valid_binding_report_for_existing(report, contents):
    report["module_paths"]["PySide6.QtCore"] = str(contents / "Resources/PySide6/QtCore.abi3.so")
    return report


def test_diagnostic_timeout_is_failure_not_success(tmp_path, monkeypatch):
    module = load_script("validate_macos_bundle")
    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(args[0], 1)
    monkeypatch.setattr(module.subprocess, "run", timeout)
    report = module.run_diagnostic(tmp_path / "exe", "--qt-binding-check", tmp_path / "report.json", timeout=1, env={})
    assert report["completed"] is False and report["error"] == "TimeoutExpired"


def test_zero_exit_without_complete_report_is_not_pass(tmp_path, monkeypatch):
    module = load_script("validate_macos_bundle")
    monkeypatch.setattr(module.subprocess, "run", lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "", ""))
    missing = module.run_diagnostic(tmp_path / "exe", "--qt-binding-check", tmp_path / "missing.json", timeout=1, env={})
    assert missing["completed"] is False
    file = tmp_path / "report.json"
    file.write_text(json.dumps({"passed": False}))
    failed = module.run_diagnostic(tmp_path / "exe", "--qt-binding-check", file, timeout=1, env={})
    assert failed["completed"] is False


def test_physical_scan_catches_unused_plugins_even_without_python_binding(tmp_path):
    module = load_script("validate_macos_bundle")
    contents = tmp_path / "Contents"
    plugin = contents / "Frameworks/PySide6/Qt/plugins/platforminputcontexts/libqtvirtualkeyboardplugin.dylib"
    plugin.parent.mkdir(parents=True)
    plugin.write_bytes(b"not-loaded-fixture")
    pdf = contents / "Frameworks/PySide6/Qt/plugins/imageformats/libqpdf.dylib"
    pdf.parent.mkdir(parents=True)
    pdf.write_bytes(b"not-loaded-fixture")
    extra = contents / "Frameworks/PySide6/QtDataVisualization.abi3.so"
    extra.write_bytes(b"not-loaded-fixture")
    notice = contents / "Resources/sproutgene/ui/license_assets/QtDataVisualization/LICENSE.txt"
    notice.parent.mkdir(parents=True)
    notice.write_text("A license notice can describe any upstream component")
    inventory = module.physical_inventory(contents)
    assert len(inventory["unwanted_qt_paths"]) == 3
    assert inventory["old_binding_paths"] == []


def test_old_app_is_inspected_without_launching_diagnostic_or_ui(tmp_path, monkeypatch):
    module = load_script("validate_macos_bundle")
    bundle = tmp_path / "Old.app"
    contents = bundle / "Contents"
    (contents / "MacOS").mkdir(parents=True)
    (contents / "MacOS/SproutGene").write_bytes(b"old")
    (contents / "libsproutgene_accessibility_guard.dylib").touch()
    (contents / "Info.plist").write_bytes(plistlib.dumps({"CFBundleExecutable": "SproutGene", "CFBundleVersion": "0.2.1", "LSMinimumSystemVersion": "14.0"}))
    monkeypatch.setattr(module, "archive_inventory", lambda _: {"old_binding_modules": [], "frozen_binding_python": [], "developer_modules": []})
    monkeypatch.setattr(module, "physical_inventory", lambda _: {"old_binding_paths": [], "unwanted_qt_paths": [], "binding_source_paths": ["Resources/PySide6/__init__.py", "Resources/shiboken6/__init__.py"], "pyside_wrappers": ["wrapper"], "shiboken_libraries": ["lib"], "all_macho_have_minos": True, "maximum_macos_minos": "14.0", "architectures": ["arm64"]})
    calls = []
    def run(args, **kwargs):
        calls.append(args)
        return subprocess.CompletedProcess(args, 0, "", "")
    monkeypatch.setattr(module.subprocess, "run", run)
    result = module.validate(bundle)
    assert result["passed"] is False and result["safe_diagnostic_version"] is False
    assert len(calls) == 1 and calls[0][0] == "codesign"
