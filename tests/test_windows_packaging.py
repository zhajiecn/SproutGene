"""The Windows candidate must fail closed on incomplete or host-provided evidence."""

import pytest

from scripts.validate_windows_bundle import validate_report, verify_layout


def test_reject_missing_files(tmp_path):
    with pytest.raises(RuntimeError, match="sanger_scores.dll"):
        verify_layout(tmp_path)


@pytest.mark.parametrize("code,passed,frozen", [(1, True, True), (0, False, True), (0, True, False)])
def test_require_successful_frozen_report(tmp_path, code, passed, frozen):
    with pytest.raises(RuntimeError):
        validate_report("html-import", code, {"passed": passed, "frozen": frozen}, tmp_path)


def test_reject_external_qt_or_wrong_platform(tmp_path):
    folder = tmp_path / "SproutGene"
    qt = folder / "_internal/platforms/qwindows.dll"
    report = dict(passed=True, frozen=True, platform="windows", qt_loaded_images=[str(qt)])
    validate_report("qt-binding", 0, report, folder)
    with pytest.raises(RuntimeError, match="External"):
        validate_report("qt-binding", 0, dict(report, qt_loaded_images=[str(qt), str(tmp_path / "Qt6Core.dll")]), folder)
    with pytest.raises(RuntimeError, match="platform"):
        validate_report("qt-binding", 0, dict(report, platform="offscreen"), folder)


def test_require_runtime_inventory_and_bundled_engine(tmp_path):
    report = dict(passed=True, frozen=True, parent_loaded_images=[],
                  engine_probe={"directory": str(tmp_path / "external")})
    with pytest.raises(RuntimeError, match="inventory"):
        validate_report("runtime", 0, report, tmp_path)
    with pytest.raises(RuntimeError, match="runtime source"):
        validate_report("runtime", 0, dict(report, parent_loaded_images=["kernel32.dll"]), tmp_path)


def test_inventory_rejects_invalid_or_x86_and_detects_data_changes(tmp_path):
    from scripts.validate_windows_bundle import inventory
    directory = tmp_path / "带空格 路径"
    directory.mkdir()
    dll = directory / "sample.dll"
    dll.write_bytes(b"MZ")
    with pytest.raises(RuntimeError, match="Bad executable"):
        inventory(directory)
    header = b"MZ" + bytes(58) + (64).to_bytes(4, "little") + b"PE\0\0"
    dll.write_bytes(header + b"\x4c\x01")
    with pytest.raises(RuntimeError, match="x64"):
        inventory(directory)
    dll.write_bytes(header + b"\x64\x86")
    resource = directory / "示例.txt"
    resource.write_text("original", encoding="utf-8")
    before = inventory(directory)
    resource.write_text("modified", encoding="utf-8")
    assert inventory(directory)["示例.txt"] != before["示例.txt"]


def test_require_both_precisions_and_internal_native_library(tmp_path):
    dll = tmp_path / "_internal/sproutgene/core/native/sanger_scores.dll"
    valid = dict(passed=True, frozen=True, library=str(dll), codes=["f", "d"], timezone=True, scipy_special=True)
    validate_report("windows-native", 0, valid, tmp_path)
    with pytest.raises(RuntimeError, match="dependency"):
        validate_report("windows-native", 0, dict(valid, timezone=False), tmp_path)
    with pytest.raises(RuntimeError, match="precision"):
        validate_report("windows-native", 0, dict(valid, codes=["f"]), tmp_path)
    with pytest.raises(RuntimeError, match="native library"):
        validate_report("windows-native", 0, dict(valid, library=str(tmp_path / dll.name)), tmp_path)


def test_missing_kernel_has_a_diagnostic(tmp_path, monkeypatch):
    import json
    from sproutgene.core import sanger_native_scores
    from sproutgene.platform.windows_native_check import native_check

    def missing():
        raise FileNotFoundError("missing sanger_scores.dll")

    monkeypatch.setattr(sanger_native_scores, "load_kernel", missing)
    output = tmp_path / "missing.json"
    assert native_check(output) == 1
    report = json.loads(output.read_text(encoding="utf-8"))
    assert not report["passed"] and "sanger_scores.dll" in report["error"]


def test_extracted_copy_requires_new_report_and_cannot_overwrite(tmp_path, monkeypatch):
    from scripts import validate_windows_bundle as validator
    from types import SimpleNamespace

    monkeypatch.setattr(validator, "ROOT", tmp_path)
    monkeypatch.setenv("SYSTEMROOT", str(tmp_path))
    run = tmp_path / ".local/windows/runs/test"
    package = run / "dist/SproutGene"
    internal = package / "_internal"
    for name in ("../SproutGene.exe", "WindowsUpdater/Update.exe", "sproutgene/core/native/sanger_scores.dll",
                 "primer3_engine/engine_manifest.json", "primer3_engine/bin/ntthal.exe",
                 "primer3_engine/bin/primer3_core.exe", "primer3_engine/bin/primer3_seqtm.exe",
                 "test_plasmid.gb", "LICENSE", "sproutgene/core/data/independent_codon_usage_v1.json",
                 "platforms/qwindows.dll", "platforms/qoffscreen.dll",
                 "sproutgene/ui/help_assets/page", "sproutgene/ui/license_assets/license"):
        file = internal / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_bytes(b"MZ" + bytes(58) + (64).to_bytes(4, "little") + b"PE\0\0\x64\x86")

    def no_report(args, *, cwd, env, timeout):
        assert cwd == run / "verify/中文 路径/SproutGene"
        assert args[0] == str(cwd / "SproutGene.exe")
        assert "PYTHONPATH" not in env and "QT_PLUGIN_PATH" not in env
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(validator.subprocess, "run", no_report)
    with pytest.raises(RuntimeError, match="missing report"):
        validator.validate(run)
    archive = run / "candidate.zip"
    before = archive.read_bytes()
    with pytest.raises(FileExistsError):
        validator.validate(run)
    assert archive.read_bytes() == before


def test_retired_windows_files_are_specific_and_not_active():
    from pathlib import Path
    import re
    from scripts.validate_windows_bundle import excluded_runtime
    text = (Path(__file__).resolve().parents[1] / "installer/windows/retired-0301.iss").read_text()
    names = re.findall(r"RemoveOldFile\('([\w.-]+)', '[0-9a-f]{64}'\);", text)
    assert all(line.strip().startswith(("//", "RemoveOldFile(")) for line in text.splitlines())
    assert len(set(names)) == text.count("RemoveOldFile(") == 49
    assert all(excluded_runtime(name) for name in names)
    for name in ("libcrypto-3.dll", "libssl-3.dll", "python311.dll", "vcruntime140.dll", "qwindows.dll"):
        assert not excluded_runtime(name)


def test_retired_tk_data_is_bounded_and_removed_leaf_first():
    import re
    from pathlib import Path, PureWindowsPath

    path = Path(__file__).resolve().parents[1] / "installer/windows/retired-tk-0301.iss"
    files, directories = set(), []
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith("//"):
            continue
        match = re.fullmatch(r"  RemoveOldFile\('([\w+./\\-]+)', '[0-9a-f]{64}'\);", line)
        if match:
            old = PureWindowsPath(match[1])
            assert old.parts[0] in {"tcl8", "_tk_data", "_tcl_data"}
            assert ".." not in old.parts and not directories
            files.add(old)
        else:
            prefix = "  RemoveDir(ExpandConstant('{app}\\_internal\\"
            assert line.startswith(prefix) and line.endswith("'));")
            directories.append(PureWindowsPath(line[len(prefix):-4]))
    assert len(files) == 922 and len(directories) == 36
    assert set(directories) == {p for f in files for p in f.parents if p.parts}
    for i, folder in enumerate(directories):
        assert set(folder.parents).isdisjoint(directories[:i])
