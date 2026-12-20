"""Portable guards, supplemented by the real Windows install/uninstall workflow."""
import pytest

from scripts import prepare_windows_installer as installer


def test_only_accepted_archive_in_fresh_workspace(tmp_path, monkeypatch):
    monkeypatch.setattr(installer, "ROOT", tmp_path)
    folder = tmp_path / ".local/windows/runs/candidate"
    foreign = tmp_path / "not-accepted.zip"
    foreign.write_bytes(b"invalid")
    with pytest.raises(RuntimeError, match="Invalid staging"):
        installer.stage(foreign, tmp_path / "outside")
    with pytest.raises(RuntimeError, match="Unrecognized"):
        installer.stage(foreign, folder)
    assert not folder.exists()
    folder.mkdir(parents=True)
    with pytest.raises(RuntimeError, match="must be new"):
        installer.stage(foreign, folder)
    assert foreign.read_bytes() == b"invalid"


def test_build_report_required_and_zip_checked(tmp_path, monkeypatch):
    import hashlib
    import zipfile

    monkeypatch.setattr(installer, "ROOT", tmp_path)
    run = tmp_path / ".local/windows/runs/candidate"
    reports = run / "reports"
    reports.mkdir(parents=True)
    dest = run.parent / "i"
    checksum = reports / "SHA256SUMS.txt"
    archive = run / "candidate.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("SproutGene/../outside", "unsafe")
    (reports / "files.json").write_text('{"SproutGene.exe": "invalid"}')
    for value, error in (("invalid", "Malformed"), ("0" * 64, "Unrecognized"),
                         (hashlib.sha256(archive.read_bytes()).hexdigest(), "Unsafe ZIP")):
        checksum.write_text(value + "  candidate.zip\n")
        with pytest.raises(RuntimeError, match=error):
            installer.stage_verified(run, dest, "a" * 40)
        assert not dest.exists()


def test_setup_uses_native_directory_page_for_new_installations():
    from configparser import ConfigParser

    spec = (installer.ROOT / "installer/windows/SproutGene.iss").read_text(encoding="utf-8-sig")
    setup = ConfigParser(interpolation=None)
    setup.read_string("[Setup]" + spec.split("[Setup]")[1].split("[Languages]")[0])
    options = setup["Setup"]
    assert options["DisableDirPage"] == "auto"
    assert options["DefaultDirName"] == r"{localappdata}\Programs\SproutGene"
    assert options["PrivilegesRequired"] == "lowest"
    assert '#define ProductId "SproutGene.Windows.x64"' in spec
    for key in ("UsePreviousAppDir", "AlwaysShowDirOnReadyPage", "AppendDefaultDirName"):
        assert options.getboolean(key)
    for key in ("AllowRootDirectory", "AllowUNCPath", "AllowNetworkDrive", "DisableReadyPage"):
        assert not options.getboolean(key)
    assert '#include "directory.iss"' in spec


def test_directory_limits_follow_archive_and_utf16(tmp_path):
    name = "中文 路径" + "a" * 30 + "🌱"
    (tmp_path / name).write_bytes(b"data")
    note = tmp_path / "Installation.txt"
    note.write_bytes(b"test")
    assert installer.install_limits(tmp_path, [name], note) == {"longest": len(name) + 1, "bytes": 8}
