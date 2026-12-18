"""Independent package and diagnostic gates for the maintained MIT reader."""
from __future__ import annotations

import copy
import importlib.util
import io
import json
from pathlib import Path
import plistlib
import subprocess
import sys
import tarfile
import types
import zipfile

import pytest

from sproutgene.core import html_import_diagnostic as diagnostic


ROOT = Path(__file__).resolve().parents[1]


def inspector():
    spec = importlib.util.spec_from_file_location("html_bundle_inspector", ROOT / "scripts/validate_macos_bundle.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_archive_inventory_distinguishes_exact_old_roots_and_internal_reader(monkeypatch):
    module = inspector()
    import PyInstaller.archive.readers
    names = {name: None for name in [*module.INTERNAL_READER_MODULES,
        "html2text", "html2text.utils", "snapgene_reader", "snapgene_reader.version",
        "snapgene_reader_extra", "sproutgene.core.html_text", "primer3.bindings"]}
    archive = types.SimpleNamespace(open_embedded_archive=lambda _: types.SimpleNamespace(toc=names))
    monkeypatch.setattr(PyInstaller.archive.readers, "CArchiveReader", lambda _: archive)
    result = module.archive_inventory(Path("synthetic-executable"))
    assert result["old_html_import_modules"] == ["html2text", "html2text.utils", "snapgene_reader", "snapgene_reader.version"]
    assert set(result["internal_snapgene_reader_modules"]) == module.INTERNAL_READER_MODULES
    assert result["primer3_binding_modules"] == ["primer3.bindings"]


@pytest.mark.parametrize("relative", [
    "Resources/html2text/__init__.py", "Resources/snapgene_reader/version.py",
    "Resources/__pycache__/snapgene_reader.cpython-311.pyc", "Resources/html2text.pyc",
    "Resources/html2text-2025.4.15.dist-info/METADATA",
    "Resources/snapgene_reader-0.1.23.egg-info/PKG-INFO",
])
def test_external_old_module_cache_and_metadata_are_detected(tmp_path, relative):
    module = inspector()
    path = tmp_path / relative
    path.parent.mkdir(parents=True)
    path.write_bytes(b"Name: other\nVersion: 1\n")
    result = module.html_import_artifacts(tmp_path)
    assert relative in result["old_html_import_paths"]
    assert not result["html_import_scan_errors"]


def test_internal_reader_and_historical_notices_are_not_old_modules(tmp_path):
    module = inspector()
    files = ["Resources/sproutgene/_vendor/snapgene_reader/__init__.py",
             "Resources/sproutgene/_vendor/snapgene_reader/__pycache__/version.cpython-311.pyc",
             "Resources/sproutgene/ui/license_assets/html2text/COPYING",
             "Resources/sproutgene/ui/license_assets/snapgene_reader/LICENSE",
             "Resources/THIRD_PARTY_NOTICES.md"]
    for relative in files:
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("Historical snapgene_reader -> html2text component names")
    result = module.html_import_artifacts(tmp_path)
    assert result["old_html_import_paths"] == []
    assert result["old_html_distribution_metadata"] == []
    assert result["old_html_requires_dist"] == []


def test_metadata_name_and_requires_dist_cannot_hide_under_other_directory(tmp_path):
    module = inspector()
    metadata = tmp_path / "Resources/renamed-1.dist-info/METADATA"
    metadata.parent.mkdir(parents=True)
    metadata.write_text("Name: SnapGene_Reader\nVersion: 0.1.23\nRequires-Dist: Html2Text>=2025; python_version >= '3'\n")
    result = module.html_import_artifacts(tmp_path)
    assert result["old_html_import_paths"] == []
    assert result["old_html_distribution_metadata"][0]["name"] == "SnapGene_Reader"
    assert result["old_html_requires_dist"][0]["forbidden_requires_dist"] == ["Html2Text>=2025; python_version >= '3'"]


def test_zip_scan_reads_only_names_and_metadata_never_code(tmp_path, monkeypatch):
    module = inspector()
    path = tmp_path / "Resources/hidden.zip"
    path.parent.mkdir()
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("snapgene_reader/__init__.pyc", b"synthetic unread code")
        archive.writestr("other-1.dist-info/METADATA", "Name: other\nRequires-Dist: snapgene-reader[optional]>=0.1\n")
        archive.writestr("sproutgene/_vendor/snapgene_reader/version.py", b"synthetic unread maintained code")
    original_read = zipfile.ZipFile.read
    reads = []
    def metadata_only(self, name, *args, **kwargs):
        reads.append(name)
        assert str(name).endswith("METADATA")
        return original_read(self, name, *args, **kwargs)
    monkeypatch.setattr(zipfile.ZipFile, "read", metadata_only)
    result = module.html_import_artifacts(tmp_path)
    assert result["old_html_import_paths"] == ["Resources/hidden.zip!snapgene_reader/__init__.pyc"]
    assert result["old_html_requires_dist"][0]["forbidden_requires_dist"] == ["snapgene-reader[optional]>=0.1"]
    assert reads == ["other-1.dist-info/METADATA"]


def test_tar_metadata_and_old_code_are_checked_without_extraction(tmp_path):
    module = inspector()
    path = tmp_path / "cache.tar.gz"
    with tarfile.open(path, "w:gz") as archive:
        for name, content in [("html2text/utils.py", b"synthetic unread code"),
                              ("renamed.egg-info/PKG-INFO", b"Name: html2text\nVersion: 1\n")]:
            info = tarfile.TarInfo(name)
            info.size = len(content)
            archive.addfile(info, io.BytesIO(content))
    result = module.html_import_artifacts(tmp_path)
    assert result["old_html_import_paths"] == ["cache.tar.gz!html2text/utils.py"]
    assert result["old_html_distribution_metadata"][0]["name"] == "html2text"
    assert not (tmp_path / "html2text").exists()


@pytest.mark.parametrize("name", ["damaged.zip", "damaged.pyz", "damaged.tar.gz"])
def test_unreadable_archive_is_incomplete_and_fails_closed(tmp_path, name):
    module = inspector()
    (tmp_path / name).write_bytes(b"not a complete archive")
    result = module.html_import_artifacts(tmp_path)
    assert len(result["html_import_scan_errors"]) == 1
    assert result["html_import_scan_errors"][0]["path"] == name


def valid_html_report(module, contents):
    return {"mechanism": "maintained_mit_reader_standard_library_converter", "passed": True,
        "frozen": True, "no_settings_or_recovery_used": True, "no_qapplication_created": True,
        "old_dependency_specs": {"html2text": None, "snapgene_reader": None},
        "old_dependency_distributions": [], "old_python_modules": [],
        "ui_or_settings_modules": [], "forbidden_import_attempts": [],
        "preloaded_qt_modules": [], "preloaded_qt_module_paths": {},
        "new_qt_modules": [], "unapproved_preloaded_qt_modules": [],
        "qt_bootstrap_only": True, "qcore_application_checked": False,
        "qcore_application_instance_absent": True,
        "synthetic_read_passed": True, "sgene_save_reopen_passed": True,
        "source_snapshot_independent": True, "original_file_removed_before_reopen": True,
        "source_snapshot": {"schema_version": 1, "rule_version": "sg-html-text-v1",
                            "raw_xml_packet_count": 2, "text_field_count": 2},
        "module_paths": {name: str(contents / "Frameworks" / (name.replace(".", "/") + ".py"))
            for name in {"sproutgene.io", "sproutgene.core.html_text", *module.INTERNAL_READER_MODULES}}}


@pytest.mark.parametrize("key,value", [
    ("frozen", False), ("no_settings_or_recovery_used", False), ("no_qapplication_created", False),
    ("old_dependency_specs", {"html2text": "host.py", "snapgene_reader": None}),
    ("old_dependency_distributions", [{"name": "snapgene_reader"}]),
    ("old_python_modules", ["html2text"]), ("ui_or_settings_modules", ["PySide6.QtCore"]),
    ("forbidden_import_attempts", ["snapgene_reader"]), ("source_snapshot_independent", False),
])
def test_frozen_runtime_gate_rejects_dirty_settings_or_incomplete_evidence(tmp_path, key, value):
    module = inspector()
    contents = tmp_path / "Candidate.app/Contents"
    report = valid_html_report(module, contents)
    assert module.html_import_report_valid(report, contents)
    report[key] = value
    assert not module.html_import_report_valid(report, contents)


def test_runtime_gate_rejects_host_module_and_boolean_schema(tmp_path):
    module = inspector()
    contents = tmp_path / "Candidate.app/Contents"
    report = valid_html_report(module, contents)
    report["module_paths"]["sproutgene.io"] = str(tmp_path / "host/io.py")
    assert not module.html_import_report_valid(report, contents)
    report = valid_html_report(module, contents)
    report["source_snapshot"]["schema_version"] = True
    assert not module.html_import_report_valid(report, contents)


def test_runtime_gate_allows_only_recorded_frozen_qt_bootstrap(tmp_path):
    module = inspector()
    contents = tmp_path / "Candidate.app/Contents"
    report = valid_html_report(module, contents)
    names = ["PySide6", "PySide6.QtCore", "PySide6.support", "PySide6.support.feature", "shiboken6", "shiboken6.Shiboken"]
    report.update(preloaded_qt_modules=names,
        preloaded_qt_module_paths={name: "shibokensupport/feature.py" if name == "PySide6.support.feature"
            else str(contents / "Frameworks" / (name.replace(".", "/") + ".py")) for name in names},
        qcore_application_checked=True)
    assert module.html_import_report_valid(report, contents)
    for mutation in ("added", "widgets", "host", "missing_checked", "application", "missing_paths"):
        changed = copy.deepcopy(report)
        if mutation == "added": changed["new_qt_modules"] = ["PySide6.QtGui"]
        elif mutation == "widgets":
            changed["preloaded_qt_modules"].append("PySide6.QtWidgets")
            changed["preloaded_qt_modules"].sort()
            changed["preloaded_qt_module_paths"]["PySide6.QtWidgets"] = str(contents / "QtWidgets.so")
        elif mutation == "host": changed["preloaded_qt_module_paths"]["PySide6.QtCore"] = str(tmp_path / "host.so")
        elif mutation == "missing_checked": changed["qcore_application_checked"] = False
        elif mutation == "application": changed["qcore_application_instance_absent"] = False
        else: changed["preloaded_qt_module_paths"].pop("PySide6.QtCore")
        assert not module.html_import_report_valid(changed, contents), mutation


def test_frozen_virtual_bootstrap_is_exact_and_requires_bundled_binary_anchors(tmp_path):
    module = inspector()
    contents = tmp_path / "Candidate.app/Contents"
    report = valid_html_report(module, contents)
    binary_names = {"PySide6", "PySide6.QtCore", "shiboken6", "shiboken6.Shiboken"}
    names = sorted(binary_names | set(module.FROZEN_QT_VIRTUAL_PATHS))
    paths = {name: str(contents / "Frameworks" / (name.replace(".", "/") + ".so"))
             for name in binary_names}
    paths.update(module.FROZEN_QT_VIRTUAL_PATHS)
    report.update(preloaded_qt_modules=names, preloaded_qt_module_paths=paths,
                  qcore_application_checked=True)
    assert module.html_import_report_valid(report, contents)
    for name, path in module.FROZEN_QT_VIRTUAL_PATHS.items():
        for wrong in ("../"+path, "/tmp/"+path, "other/"+path,
                      "shibokensupport/unknown.py", path.replace(".py", ".pyc"), None):
            changed = copy.deepcopy(report)
            changed["preloaded_qt_module_paths"][name] = wrong
            assert not module.html_import_report_valid(changed, contents), (name, wrong)
    changed = copy.deepcopy(report)
    changed["preloaded_qt_module_paths"]["PySide6.support.feature"] = module.FROZEN_QT_VIRTUAL_PATHS["PySide6.support.signature"]
    assert not module.html_import_report_valid(changed, contents)
    for missing in binary_names:
        changed = copy.deepcopy(report)
        changed["preloaded_qt_modules"].remove(missing)
        changed["preloaded_qt_module_paths"].pop(missing)
        if missing == "PySide6.QtCore": changed["qcore_application_checked"] = False
        assert not module.html_import_report_valid(changed, contents), missing


@pytest.mark.parametrize("case", ["source_qt", "frozen_core", "frozen_widgets", "new_qt", "preloaded_ui", "preloaded_settings", "application"])
def test_diagnostic_qt_bootstrap_preserves_strict_entry_and_new_import_boundaries(case):
    from types import SimpleNamespace
    core = SimpleNamespace(QCoreApplication=SimpleNamespace(instance=lambda: None), __file__="QtCore.so")
    entry = {"PySide6": SimpleNamespace(__file__="__init__.py"), "PySide6.QtCore": core}
    frozen = case != "source_qt"
    current = dict(entry)
    if case == "frozen_widgets": entry["PySide6.QtWidgets"] = current["PySide6.QtWidgets"] = SimpleNamespace()
    if case == "new_qt": current["PySide6.QtGui"] = SimpleNamespace()
    if case == "preloaded_ui": entry["sproutgene.ui.main_window"] = current["sproutgene.ui.main_window"] = SimpleNamespace()
    if case == "preloaded_settings": entry["sproutgene.settings"] = current["sproutgene.settings"] = SimpleNamespace()
    if case == "application": core.QCoreApplication.instance = lambda: object()
    result = diagnostic.runtime_isolation_report(entry, current, frozen)
    assert result["qt_bootstrap_only"] is (case == "frozen_core")
    assert result["qcore_application_checked"] is True
    assert result["no_qapplication_created"] is (case != "application")
    assert result["no_settings_or_recovery_used"] is (case not in {"preloaded_ui", "preloaded_settings"})


def test_original_import_blocker_forbids_both_names_but_allows_internal():
    guard = diagnostic.ForbiddenOriginalImports()
    assert guard.find_spec("sproutgene._vendor.snapgene_reader", None) is None
    for name in ["snapgene_reader", "snapgene_reader.version", "html2text", "html2text.utils"]:
        with pytest.raises(ImportError, match="forbidden"):
            guard.find_spec(name, None)
    assert guard.attempts == ["snapgene_reader", "snapgene_reader.version", "html2text", "html2text.utils"]


@pytest.mark.parametrize("mutation", ["version", "boolean_version", "upstream", "file_digest",
    "xml_digest", "xml_kind", "xml_order", "missing_html", "wrong_conversion", "duplicate_path"])
def test_snapshot_validator_rejects_tampering_and_broken_source_associations(mutation):
    from sproutgene._vendor.snapgene_reader import snapgene_file_to_seqrecord
    raw, expected = diagnostic.synthetic_dna()
    record = snapgene_file_to_seqrecord(fileobject=io.BytesIO(raw))
    snapshot = copy.deepcopy(record.annotations[diagnostic.SOURCE_KEY])
    assert diagnostic.validate_source_snapshot(snapshot, raw, expected)["text_field_count"] == 2
    if mutation == "version": snapshot["schema_version"] = 2
    elif mutation == "boolean_version": snapshot["schema_version"] = True
    elif mutation == "upstream": snapshot["upstream_reader"]["source_sha256"] = "0" * 64
    elif mutation == "file_digest": snapshot["source_file_sha256"] = "0" * 64
    elif mutation == "xml_digest": snapshot["raw_xml_packets"][0]["sha256"] = "0" * 64
    elif mutation == "xml_kind": snapshot["raw_xml_packets"][0]["kind"] = 10
    elif mutation == "xml_order": snapshot["raw_xml_packets"][0]["packet_index"] += 10
    elif mutation == "missing_html": snapshot["text_fields"].pop()
    elif mutation == "wrong_conversion":
        snapshot["text_fields"][0]["converted_text"], snapshot["text_fields"][1]["converted_text"] = (
            snapshot["text_fields"][1]["converted_text"], snapshot["text_fields"][0]["converted_text"])
    elif mutation == "duplicate_path": snapshot["text_fields"][0]["path"] = snapshot["text_fields"][1]["path"]
    with pytest.raises(ValueError):
        diagnostic.validate_source_snapshot(snapshot, raw, expected)


def test_dirty_source_runtime_fails_before_reading_any_project(tmp_path, monkeypatch):
    monkeypatch.setattr(diagnostic, "original_dependency_specs", lambda: {"html2text": "installed.py", "snapgene_reader": None})
    monkeypatch.setattr(diagnostic, "original_distributions", lambda: [])
    monkeypatch.setattr(diagnostic, "synthetic_dna", lambda: pytest.fail("Must refuse dirty runtime first"))
    path = tmp_path / "report.json"
    assert diagnostic.html_import_check(path) == 1
    report = json.loads(path.read_text())
    assert report["passed"] is False and "remain installed/discoverable" in report["error"]
    assert report["forbidden_import_attempts"] == []


def test_html_diagnostic_dispatch_precedes_any_qt_or_user_setting_import(tmp_path, monkeypatch):
    from sproutgene import main
    monkeypatch.setattr(sys, "argv", ["SproutGene", "--html-import-check", str(tmp_path / "report.json")])
    calls = []
    monkeypatch.setattr(diagnostic, "html_import_check", lambda path: calls.append(path) or 0)
    with pytest.raises(SystemExit) as stopped:
        main.main()
    assert stopped.value.code == 0 and calls == [str(tmp_path / "report.json")]


def test_real_maintained_reader_snapshot_and_save_reopen_with_original_imports_blocked(tmp_path):
    # Unit scope can run in the preserved old comparator env as well; discovery
    # is mocked only here. The actual clean-env/frozen diagnostics are separate.
    path = tmp_path / "real_contract.json"
    # A separate Python process is necessary because pytest's existing Qt tests
    # import binding modules during collection. This diagnostic must not do so.
    code = ("import sys; from sproutgene.core import html_import_diagnostic as d; "
            "d.original_dependency_specs=lambda: {'html2text':None,'snapgene_reader':None}; "
            "d.original_distributions=lambda: []; "
            "raise SystemExit(d.html_import_check(sys.argv[1]))")
    result = subprocess.run([sys.executable, "-c", code, str(path)], capture_output=True,
                            text=True, timeout=30)
    assert result.returncode == 0, path.read_text() + result.stderr
    report = json.loads(path.read_text())
    assert report["synthetic_read_passed"] is True and report["sgene_save_reopen_passed"] is True
    assert report["source_snapshot_independent"] is True
    assert report["source_snapshot"]["raw_xml_packet_count"] == 2
    assert report["forbidden_import_attempts"] == []


@pytest.mark.parametrize("version, expected_flags", [("0.2.3", ["--runtime-check", "--qt-binding-check"]),
                                                     ("0.2.4", ["--runtime-check", "--qt-binding-check", "--html-import-check"])])
def test_new_bundle_preserves_primer3_checks_and_only_adds_safe_html_diagnostic(tmp_path, monkeypatch, version, expected_flags):
    module = inspector()
    contents = tmp_path / "Candidate.app/Contents"
    (contents / "MacOS").mkdir(parents=True)
    (contents / "MacOS/SproutGene").write_bytes(b"synthetic-executable")
    (contents / "libsproutgene_accessibility_guard.dylib").touch()
    (contents / "Info.plist").write_bytes(plistlib.dumps({"CFBundleExecutable": "SproutGene",
        "CFBundleVersion": version, "LSMinimumSystemVersion": "15.0"}))
    archive = {"old_binding_modules": [], "frozen_binding_python": [], "developer_modules": [],
        "primer3_binding_modules": [], "old_html_import_modules": [],
        "internal_snapgene_reader_modules": sorted(module.INTERNAL_READER_MODULES)}
    physical = {"old_binding_paths": [], "unwanted_qt_paths": [],
        "binding_source_paths": ["Resources/PySide6/__init__.py", "Resources/shiboken6/__init__.py"],
        "pyside_wrappers": ["wrapper"], "shiboken_libraries": ["library"],
        "all_macho_have_minos": True, "maximum_macos_minos": "15.0", "architectures": ["arm64"],
        "primer3_binding_paths": [], "old_html_import_paths": [], "old_html_distribution_metadata": [],
        "old_html_requires_dist": [], "html_import_scan_errors": []}
    monkeypatch.setattr(module, "archive_inventory", lambda _: archive)
    monkeypatch.setattr(module, "physical_inventory", lambda _: physical)
    monkeypatch.setattr(module.subprocess, "run", lambda args, **kwargs: subprocess.CompletedProcess(args, 0, "", ""))
    monkeypatch.setattr(module, "binding_report_valid", lambda *args: True)
    calls = []
    def run(executable, flag, path, **kwargs):
        calls.append(flag)
        assert kwargs["env"]["PATH"] == "/usr/bin:/bin:/usr/sbin:/sbin"
        if flag == "--runtime-check":
            report = {"mechanism": "standalone_primer3_cli", "primer3_python_modules": [],
                "primer3_parent_library_images": [], "independent_process_ids": [2], "parent_pid": 1,
                "engine_probe": {"directory": str(contents / "Resources/primer3_engine")}}
        elif flag == "--html-import-check":
            report = valid_html_report(module, contents)
        else:
            report = {}
        return {"completed": True, "exit_code": 0, "report": report}
    monkeypatch.setattr(module, "run_diagnostic", run)
    result = module.validate(contents.parent)
    assert result["passed"] is True and result["independent_primer3_runtime_passed"] is True
    assert calls == expected_flags
    if version == "0.2.4":
        physical["old_html_requires_dist"] = [{"forbidden_requires_dist": ["html2text"]}]
        calls.clear()
        result = module.validate(contents.parent)
        assert result["passed"] is False and result["old_html_import_dependencies_absent"] is False
        assert calls == []
