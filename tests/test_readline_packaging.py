"""No-readline package gates: implementation, archives, native links and errors."""
from __future__ import annotations

import copy
import importlib.util
import io
from pathlib import Path
import plistlib
import subprocess
import tarfile
import types
import zipfile

import pytest


ROOT = Path(__file__).resolve().parents[1]


def inspector():
    spec = importlib.util.spec_from_file_location("readline_bundle_inspector", ROOT / "scripts/validate_macos_bundle.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def zip_bytes(entries):
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as archive:
        for name, content in entries:
            archive.writestr(name, content)
    return out.getvalue()


@pytest.mark.parametrize("name", ["readline", "readline.child", "gnureadline", "gnureadline.child"])
def test_embedded_pyz_exact_roots_detected_without_confusing_file_methods(monkeypatch, name):
    module = inspector()
    import PyInstaller.archive.readers
    archive = types.SimpleNamespace(toc={}, open_embedded_archive=lambda _: types.SimpleNamespace(
        toc={name: None, "readline_extra": None, "sproutgene.io": None}))
    monkeypatch.setattr(PyInstaller.archive.readers, "CArchiveReader", lambda _: archive)
    result = module.archive_inventory(Path("synthetic-executable"))
    assert result["readline_modules"] == [name]


def test_embedded_native_carchive_name_and_module_budget(monkeypatch):
    module = inspector()
    import PyInstaller.archive.readers
    archive = types.SimpleNamespace(toc={"readline.cpython-311-darwin.so": None},
        open_embedded_archive=lambda _: types.SimpleNamespace(toc={"safe": None}))
    monkeypatch.setattr(PyInstaller.archive.readers, "CArchiveReader", lambda _: archive)
    assert module.archive_inventory(Path("synthetic"))["readline_carchive_entries"] == ["readline.cpython-311-darwin.so"]
    monkeypatch.setattr(module, "ARCHIVE_ENTRIES_LIMIT", 0)
    with pytest.raises(ValueError, match="module limit"):
        module.archive_inventory(Path("synthetic"))


@pytest.mark.parametrize("name", [
    "Frameworks/libreadline.8.dylib", "Frameworks/libhistory.8.dylib",
    "Frameworks/python3__dot__11/lib-dynload/readline.cpython-311-darwin.so",
    "Resources/gnureadline/__init__.py", "Resources/__pycache__/readline.cpython-311.pyc",
    "Resources/readline.py", "Resources/readline-1.dist-info/METADATA",
])
def test_external_runtime_and_metadata_paths_detected(tmp_path, name):
    module = inspector()
    path = tmp_path / name
    path.parent.mkdir(parents=True)
    path.write_bytes(b"Name: fixture\nVersion: 1\n")
    result = module.readline_artifacts(tmp_path)
    assert name in result["readline_paths"]
    assert result["readline_scan_errors"] == []


def test_license_mentions_and_ordinary_file_readline_are_not_runtime_modules(tmp_path):
    module = inspector()
    paths = ["Resources/licenses/readline/COPYING", "Resources/THIRD_PARTY_NOTICES.md",
             "Resources/file_reader.py", "Resources/readline_extra.py"]
    for name in paths:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("GNU Readline history; stream.readline()")
    result = module.readline_artifacts(tmp_path)
    assert result["readline_paths"] == [] and result["readline_scan_errors"] == []


def test_renamed_metadata_detects_identity_and_indirect_requirement(tmp_path):
    module = inspector()
    path = tmp_path / "renamed-1.dist-info/METADATA"
    path.parent.mkdir()
    path.write_text("Name: GNUReadline\nVersion: 1\nRequires-Dist: readline>=1; python_version>'3'\n")
    result = module.readline_artifacts(tmp_path)
    assert result["readline_distribution_metadata"] == [{"path": "renamed-1.dist-info/METADATA", "name": "GNUReadline"}]
    assert result["readline_requires_dist"][0]["requires_dist"].startswith("readline")


@pytest.mark.parametrize("content", [b"Version: 1\n", b"Name: wrong name\n",
    b"Name: safe\nName: readline\n", b"Name: safe\nRequires-Dist: !!!\n"])
def test_malformed_metadata_is_incomplete_not_empty(tmp_path, content):
    module = inspector()
    path = tmp_path / "safe-1.dist-info/METADATA"
    path.parent.mkdir()
    path.write_bytes(content)
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]


def test_recursive_renamed_zip_detects_modules_metadata_and_never_installs(tmp_path):
    module = inspector()
    nested = zip_bytes([("readline.pyc", b"synthetic code"),
        ("renamed-1.dist-info/METADATA", b"Name: safe\nRequires-Dist: gnureadline\n")])
    path = tmp_path / "outer.zip"
    path.write_bytes(zip_bytes([("payload.bin", nested)]))
    result = module.readline_artifacts(tmp_path)
    assert result["readline_paths"] == ["outer.zip!payload.bin!readline.pyc"]
    assert result["readline_requires_dist"][0]["path"] == "outer.zip!payload.bin!renamed-1.dist-info/METADATA"
    assert len(result["readline_external_archives"]) == 2
    assert list(tmp_path.iterdir()) == [path]


def test_tar_zip_and_pyz_nested_without_installation(tmp_path, monkeypatch):
    module = inspector()
    import PyInstaller.archive.readers
    monkeypatch.setattr(PyInstaller.archive.readers, "ZlibArchiveReader",
                        lambda _: types.SimpleNamespace(toc={"gnureadline": None, "safe": None}))
    tar_path = tmp_path / "outer.tar.gz"
    content = zip_bytes([("cache.pyz", b"PYZ\x00synthetic")])
    with tarfile.open(tar_path, "w:gz") as tarred:
        member = tarfile.TarInfo("nested.zip")
        member.size = len(content)
        tarred.addfile(member, io.BytesIO(content))
    result = module.readline_artifacts(tmp_path)
    assert result["readline_paths"] == ["outer.tar.gz!nested.zip!cache.pyz!gnureadline"]
    assert result["readline_scan_errors"] == []


@pytest.mark.parametrize("compression", ["gz", "bz2", "xz"])
def test_renamed_compressed_tar_is_identified_by_content(tmp_path, compression):
    module = inspector()
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w:" + compression) as tarred:
        body = b"Name: gnureadline\nVersion: 1\n"
        member = tarfile.TarInfo("renamed-1.dist-info/METADATA")
        member.size = len(body)
        tarred.addfile(member, io.BytesIO(body))
    (tmp_path / "unknown-payload.bin").write_bytes(raw.getvalue())
    result = module.readline_artifacts(tmp_path)
    assert result["readline_distribution_metadata"][0]["name"] == "gnureadline"
    assert result["readline_scan_errors"] == []


@pytest.mark.parametrize("name", ["broken.zip", "broken.pyz", "broken.tar.gz"])
def test_archive_parse_failure_cannot_pass_as_zero_hits(tmp_path, name):
    module = inspector()
    (tmp_path / name).write_bytes(b"incomplete archive")
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]


@pytest.mark.parametrize("budget,value", [("ARCHIVE_BYTES_LIMIT", 2),
    ("ARCHIVE_TOTAL_BYTES_LIMIT", 2), ("ARCHIVE_ENTRIES_LIMIT", 0), ("ARCHIVE_DEPTH_LIMIT", 0)])
def test_fixed_archive_budgets_fail_closed(tmp_path, monkeypatch, budget, value):
    module = inspector()
    monkeypatch.setattr(module, budget, value)
    (tmp_path / "small.zip").write_bytes(zip_bytes([("safe.py", b"safe")]))
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]


def test_metadata_budget_and_nested_depth_fail_closed(tmp_path, monkeypatch):
    module = inspector()
    monkeypatch.setattr(module, "METADATA_BYTES_LIMIT", 2)
    (tmp_path / "metadata.zip").write_bytes(zip_bytes([("safe-1.dist-info/METADATA", b"Name: safe\n")]))
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]
    (tmp_path / "metadata.zip").unlink()
    monkeypatch.setattr(module, "ARCHIVE_DEPTH_LIMIT", 1)
    (tmp_path / "deep.zip").write_bytes(zip_bytes([("nested.zip", zip_bytes([("safe.py", b"safe")]))]))
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]


@pytest.mark.parametrize("name", ["../readline.py", "/absolute/readline.py", "bad\\readline.py", "C:/readline.py"])
def test_unsafe_archive_names_fail_closed_without_extracting(tmp_path, name):
    module = inspector()
    path = tmp_path / "unsafe.zip"
    # ZipFile normalizes backslashes on Windows. Write the intended raw
    # member name into both headers without changing offsets or payload.
    safe_name = name.replace("\\", "~")
    data = zip_bytes([(safe_name, b"synthetic")])
    path.write_bytes(data.replace(safe_name.encode(), name.encode()))
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]
    assert list(tmp_path.iterdir()) == [path]


def test_outside_and_dangling_package_symlinks_cannot_hide_runtime(tmp_path):
    module = inspector()
    contents = tmp_path / "Contents"
    contents.mkdir()
    external = tmp_path / "external"
    external.write_bytes(b"not read")
    (contents / "alias").symlink_to(external)
    (contents / "dangling").symlink_to(tmp_path / "missing")
    assert len(module.readline_artifacts(contents)["readline_scan_errors"]) == 2


def test_zip_symlink_and_tar_hardlink_fail_without_extracting(tmp_path):
    module = inspector()
    path = tmp_path / "symlink.zip"
    with zipfile.ZipFile(path, "w") as zipped:
        member = zipfile.ZipInfo("alias")
        member.create_system = 3
        member.external_attr = (0o120777 << 16)
        zipped.writestr(member, "/host/readline.so")
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]
    path.unlink()
    path = tmp_path / "hardlink.tar"
    with tarfile.open(path, "w") as tarred:
        member = tarfile.TarInfo("alias")
        member.type = tarfile.LNKTYPE
        member.linkname = "/host/readline.so"
        tarred.addfile(member)
    assert module.readline_artifacts(tmp_path)["readline_scan_errors"]
    assert list(tmp_path.iterdir()) == [path]


def load_command(kind="LC_LOAD_DYLIB", name="@rpath/safe.dylib"):
    field = "path" if kind == "LC_RPATH" else "name"
    return "Load command 0\n       cmd " + kind + "\n   cmdsize 64\n      " + field + " " + name + " (offset 24)\n"


@pytest.mark.parametrize("kind", ["LC_ID_DYLIB", "LC_LOAD_DYLIB", "LC_LOAD_WEAK_DYLIB",
    "LC_REEXPORT_DYLIB", "LC_LOAD_UPWARD_DYLIB", "LC_LAZY_LOAD_DYLIB", "LC_RPATH"])
def test_all_native_link_types_and_host_fallback_paths_are_checked(monkeypatch, kind):
    module = inspector()
    monkeypatch.setattr(module.subprocess, "run", lambda args, **kw: subprocess.CompletedProcess(args, 0, "", ""))
    target = "@rpath/libreadline.8.dylib" if kind != "LC_RPATH" else "/host/readline-8/lib"
    result = module.macho_readline_inventory(Path("renamed-native"), load_commands=load_command(kind, target))
    assert result["readline_references"] == [{"command": kind, "name": target}]


@pytest.mark.parametrize("symbols,identity", [
    ("_PyInit_readline\n", "readline_python_extension"),
    ("_PyInit_gnureadline\n", "gnureadline_python_extension"),
    ("_readline\n_rl_initialize\n_rl_library_version\n_rl_readline_version\n", "readline_compatible_native_API"),
    ("_using_history\n_history_list\n_add_history\n_read_history\n", "history_compatible_native_API"),
])
def test_renamed_native_identified_by_complete_API_not_filename(monkeypatch, symbols, identity):
    module = inspector()
    monkeypatch.setattr(module.subprocess, "run", lambda args, **kw: subprocess.CompletedProcess(args, 0, symbols, ""))
    result = module.macho_readline_inventory(Path("renamed-helper"), load_commands=load_command())
    assert result["readline_native_identities"] == [identity]


def test_single_readline_symbol_is_not_GNU_license_evidence(monkeypatch):
    module = inspector()
    monkeypatch.setattr(module.subprocess, "run", lambda args, **kw: subprocess.CompletedProcess(args, 0, "_readline\n", ""))
    result = module.macho_readline_inventory(Path("ordinary-code"), load_commands=load_command())
    assert result["readline_native_identities"] == []


@pytest.mark.parametrize("load", ["unparseable", "Load command 0\n nonsense\n",
    "Load command 0\n cmd LC_LOAD_DYLIB\n name missing offset\n"])
def test_unparseable_MachO_is_error_not_empty(monkeypatch, load):
    module = inspector()
    with pytest.raises(ValueError):
        module.macho_readline_inventory(Path("bad-native"), load_commands=load)


def test_failed_native_symbol_scan_is_not_zero_hits(monkeypatch):
    module = inspector()
    def failed(args, **kw):
        raise subprocess.CalledProcessError(1, args, stderr="cannot inspect")
    monkeypatch.setattr(module.subprocess, "run", failed)
    with pytest.raises(subprocess.CalledProcessError):
        module.macho_readline_inventory(Path("bad-native"), load_commands=load_command())


def test_physical_inventory_checks_extensionless_renamed_native_and_all_links(tmp_path, monkeypatch):
    module = inspector()
    path = tmp_path / "MacOS/renamed-helper"
    path.parent.mkdir()
    path.write_bytes(b"\xcf\xfa\xed\xfe" + b"synthetic native fixture")
    symbols = "_readline\n_rl_initialize\n_rl_library_version\n_rl_readline_version\n"
    load = (load_command("LC_LOAD_WEAK_DYLIB", "@rpath/libhistory.8.dylib")
            + "Load command 1\n cmd LC_BUILD_VERSION\n minos 15.0\n")
    def run(args, **kw):
        output = "arm64" if args[0] == "lipo" else load if args[0] == "otool" else symbols
        return subprocess.CompletedProcess(args, 0, output, "")
    monkeypatch.setattr(module.subprocess, "run", run)
    result = module.physical_inventory(tmp_path)
    assert result["macho_count"] == 1
    native = result["readline_native_dependencies"][0]
    assert native["path"] == "MacOS/renamed-helper"
    assert native["readline_references"] == [{"command": "LC_LOAD_WEAK_DYLIB", "name": "@rpath/libhistory.8.dylib"}]
    assert native["readline_native_identities"] == ["readline_compatible_native_API"]


def test_unparsed_static_native_archive_is_explicit_error(tmp_path):
    module = inspector()
    (tmp_path / "renamed-static-cache").write_bytes(b"!<arch>\nfixture")
    report = module.readline_artifacts(tmp_path)
    assert "Static native archive" in report["readline_scan_errors"][0]["error"]


def test_renamed_MachO_in_nested_archive_gets_actual_native_scan(tmp_path, monkeypatch):
    module = inspector()
    native = b"\xcf\xfa\xed\xfe" + b"synthetic native fixture"
    (tmp_path / "library.zip").write_bytes(zip_bytes([("renamed-helper", native)]))
    symbols = "_readline\n_rl_initialize\n_rl_library_version\n_rl_readline_version\n"
    def run(args, **kw):
        return subprocess.CompletedProcess(args, 0, load_command() if args[0] == "otool" else symbols, "")
    monkeypatch.setattr(module.subprocess, "run", run)
    result = module.readline_artifacts(tmp_path)
    assert result["readline_paths"] == ["library.zip!renamed-helper"]
    assert result["readline_scan_errors"] == []
    assert result["readline_archived_native"][0]["readline_native_identities"] == ["readline_compatible_native_API"]


def valid_static(module):
    return ({"readline_modules": [], "readline_carchive_entries": []},
        {key: [] for key in ["readline_paths", "readline_distribution_metadata", "readline_requires_dist",
                            "readline_native_dependencies", "readline_scan_errors"]})


def test_any_static_missing_field_error_or_actual_hit_fails_closed():
    module = inspector()
    archive, physical = valid_static(module)
    assert module.readline_static_valid(archive, physical)
    for data in [archive, physical]:
        for key in data:
            changed = copy.deepcopy(data)
            changed.pop(key)
            args = (changed, physical) if data is archive else (archive, changed)
            assert not module.readline_static_valid(*args)
            changed[key] = ["found or unparsed"]
            assert not module.readline_static_valid(*args)


def valid_runtime(module, contents):
    names = {"sproutgene.core.readline_diagnostic", "sproutgene.core.primer3_diagnostic",
        "sproutgene.core.html_import_diagnostic", "sproutgene.core.html_text", "sproutgene.io",
        *module.INTERNAL_READER_MODULES}
    return {"passed": True, "frozen": True, "no_settings_or_recovery_used": True,
        "no_qapplication_created": True, "python_specs_checked": True, "loaded_images_checked": True,
        "readline_specs": {"readline": None, "gnureadline": None},
        "workloads": {"science": True, "html_import": True},
        **{key: [] for key in ["readline_python_modules", "readline_library_images", "forbidden_import_attempts",
                              "scan_errors", "unexpected_ui_modules"]},
        "module_paths": {name: str(contents / "Frameworks" / (name.replace(".", "/") + ".py")) for name in names}}


@pytest.mark.parametrize("key,value", [
    ("passed", 1), ("frozen", False), ("no_settings_or_recovery_used", False),
    ("no_qapplication_created", False), ("python_specs_checked", False), ("loaded_images_checked", False),
    ("readline_specs", {"readline": "/host/readline.so", "gnureadline": None}),
    ("readline_specs", {"readline": None}), ("workloads", {"science": True, "html_import": False}),
    ("workloads", {"science": 1, "html_import": True}),
    ("readline_python_modules", ["readline"]), ("readline_library_images", ["host/libreadline.dylib"]),
    ("forbidden_import_attempts", ["readline"]), ("scan_errors", ["cannot inspect"]),
    ("unexpected_ui_modules", ["sproutgene.ui.main_window"]),
])
def test_runtime_requires_complete_actual_workload_and_no_host_fallback(tmp_path, key, value):
    module = inspector()
    contents = tmp_path / "Candidate.app/Contents"
    report = valid_runtime(module, contents)
    assert module.readline_report_valid(report, contents)
    report[key] = value
    assert not module.readline_report_valid(report, contents)


@pytest.mark.parametrize("path", [None, "relative.py", "/host/primer3_diagnostic.py"])
def test_runtime_module_paths_cannot_use_host_or_missing_identity(tmp_path, path):
    module = inspector()
    contents = tmp_path / "Candidate.app/Contents"
    report = valid_runtime(module, contents)
    report["module_paths"]["sproutgene.core.primer3_diagnostic"] = path
    assert not module.readline_report_valid(report, contents)


def synthetic_bundle(module, tmp_path, monkeypatch, version):
    contents = tmp_path / "Candidate.app/Contents"
    (contents / "MacOS").mkdir(parents=True)
    (contents / "MacOS/SproutGene").write_bytes(b"synthetic-executable")
    (contents / "libsproutgene_accessibility_guard.dylib").touch()
    (contents / "Info.plist").write_bytes(plistlib.dumps({"CFBundleExecutable": "SproutGene",
        "CFBundleVersion": version, "LSMinimumSystemVersion": "15.0"}))
    archive, physical = valid_static(module)
    archive.update(old_binding_modules=[], frozen_binding_python=[], developer_modules=[],
        primer3_binding_modules=[], old_html_import_modules=[],
        internal_snapgene_reader_modules=sorted(module.INTERNAL_READER_MODULES))
    physical.update(old_binding_paths=[], unwanted_qt_paths=[],
        binding_source_paths=["Resources/PySide6/__init__.py", "Resources/shiboken6/__init__.py"],
        pyside_wrappers=["wrapper"], shiboken_libraries=["library"], all_macho_have_minos=True,
        maximum_macos_minos="15.0", architectures=["arm64"], primer3_binding_paths=[],
        old_html_import_paths=[], old_html_distribution_metadata=[], old_html_requires_dist=[],
        html_import_scan_errors=[])
    monkeypatch.setattr(module, "archive_inventory", lambda _: archive)
    monkeypatch.setattr(module, "physical_inventory", lambda _: physical)
    monkeypatch.setattr(module.subprocess, "run", lambda args, **kw: subprocess.CompletedProcess(args, 0, "", ""))
    monkeypatch.setattr(module, "binding_report_valid", lambda *args: True)
    monkeypatch.setattr(module, "html_import_report_valid", lambda *args: True)
    calls = []
    def run(executable, flag, path, **kwargs):
        calls.append(flag)
        if flag == "--runtime-check":
            report = {"mechanism": "standalone_primer3_cli", "primer3_python_modules": [],
                "primer3_parent_library_images": [], "independent_process_ids": [2], "parent_pid": 1,
                "engine_probe": {"directory": str(contents / "Resources/primer3_engine")}}
        elif flag == "--readline-check":
            report = valid_runtime(module, contents)
        else:
            report = {}
        return {"completed": True, "exit_code": 0, "report": report}
    monkeypatch.setattr(module, "run_diagnostic", run)
    return contents.parent, archive, physical, calls


def test_025_requires_static_and_actual_readline_diagnostic_without_GUI(tmp_path, monkeypatch):
    module = inspector()
    bundle, archive, physical, calls = synthetic_bundle(module, tmp_path, monkeypatch, "0.2.5")
    result = module.validate(bundle)
    assert result["passed"] is True and result["readline_dependencies_absent"] is True
    assert result["readline_runtime_passed"] is True
    assert calls == ["--runtime-check", "--qt-binding-check", "--html-import-check", "--readline-check"]
    calls.clear()
    physical["readline_scan_errors"] = [{"error": "unparsed"}]
    result = module.validate(bundle)
    assert result["passed"] is False and result["readline_dependencies_absent"] is False
    assert calls == []


def test_024_historical_diagnostics_do_not_falsely_claim_new_policy(tmp_path, monkeypatch):
    module = inspector()
    bundle, archive, physical, calls = synthetic_bundle(module, tmp_path, monkeypatch, "0.2.4")
    physical["readline_paths"] = ["Frameworks/libreadline.8.dylib"]
    result = module.validate(bundle)
    assert result["passed"] is True and result["readline_policy_required"] is False
    assert "readline_dependencies_absent" not in result
    assert calls == ["--runtime-check", "--qt-binding-check", "--html-import-check"]


def test_unknown_future_version_cannot_launch_diagnostic_and_keeps_new_static_policy(tmp_path, monkeypatch):
    module = inspector()
    bundle, archive, physical, calls = synthetic_bundle(module, tmp_path, monkeypatch, "0.2.7")
    physical["readline_paths"] = ["readline.so"]
    result = module.validate(bundle)
    assert result["passed"] is False and result["safe_diagnostic_version"] is False
    assert result["readline_policy_required"] is True and result["readline_dependencies_absent"] is False
    assert calls == []


def test_native_scan_exception_stops_diagnostics_and_never_becomes_empty(tmp_path, monkeypatch):
    module = inspector()
    bundle, archive, physical, calls = synthetic_bundle(module, tmp_path, monkeypatch, "0.2.5")
    def failed(_):
        raise subprocess.CalledProcessError(1, ["otool", "-l"], stderr="unparsed")
    monkeypatch.setattr(module, "physical_inventory", failed)
    result = module.validate(bundle)
    assert result["passed"] is False and "CalledProcessError" in result["inventory_error"]
    assert calls == []


def test_spec_only_excludes_optional_extensions_and_preserves_standard_library():
    import ast
    tree = ast.parse((ROOT / "SproutGene.spec").read_text())
    analysis = next(node for node in ast.walk(tree) if isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Name) and node.func.id == "Analysis")
    excluded = next(kw.value for kw in analysis.keywords if kw.arg == "excludes")
    literals = ast.literal_eval(excluded.left)
    assert {"readline", "gnureadline"}.issubset(literals)
    assert not {"site", "cmd", "code", "pdb", "doctest"}.intersection(literals)
