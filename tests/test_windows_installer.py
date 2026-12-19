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
