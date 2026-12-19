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
