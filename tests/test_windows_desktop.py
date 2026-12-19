"""Native sharing violations on Windows plus portable ownership/encoding cases."""
import json
import os
from pathlib import Path

import pytest

from sproutgene.core import assembly_job, session_recovery


def checkpoint(root):
    session_recovery.checkpoint(root, [], None, load_document=None)


def test_manifest_handle_closed_before_commit(tmp_path, monkeypatch):
    root = tmp_path / "工作区 α"
    checkpoint(root)
    manifest = root / "manifest.json"
    previous = manifest.read_bytes()
    handles = []
    create = session_recovery.NamedTemporaryFile
    replace = os.replace

    def capture(*args, **kwargs):
        handle = create(*args, **kwargs)
        handles.append(handle)
        return handle

    def locked(source, target):
        assert handles[-1].closed
        raise PermissionError("sharing violation")

    monkeypatch.setattr(session_recovery, "NamedTemporaryFile", capture)
    monkeypatch.setattr(os, "replace", locked)
    with pytest.raises(PermissionError):
        checkpoint(root)
    assert manifest.read_bytes() == previous
    assert not list(root.glob("*.tmp"))
    monkeypatch.setattr(os, "replace", replace)
    checkpoint(root)
    assert handles[-1].closed


@pytest.mark.skipif(os.name != "nt", reason="Windows file sharing")
def test_windows_locked_manifest_then_retry(tmp_path):
    checkpoint(tmp_path)
    manifest = tmp_path / "manifest.json"
    old = manifest.read_bytes()
    with manifest.open("rb"), pytest.raises(PermissionError):
        checkpoint(tmp_path)
    assert manifest.read_bytes() == old
    assert not list(tmp_path.glob("*.tmp"))
    checkpoint(tmp_path)


def test_assembly_json_uses_explicit_utf8(tmp_path, monkeypatch):
    # Simulate an ANSI system default without changing the machine locale.
    original_read, original_write = Path.read_text, Path.write_text

    def read(path, encoding=None, **kwargs):
        return original_read(path, encoding=encoding or "ascii", **kwargs)

    def write(path, value, encoding=None, **kwargs):
        return original_write(path, value, encoding=encoding or "ascii", **kwargs)

    inp = tmp_path / "输入 数据.json"
    out = tmp_path / "输出 数据.json"
    inp.write_text('{"fragments": [], "parameters": {}, "label": "芽苗"}', encoding="utf-8")
    monkeypatch.setattr(Path, "read_text", read)
    monkeypatch.setattr(Path, "write_text", write)
    monkeypatch.setattr(assembly_job, "simulate_assembly", lambda *_: "芽苗 α – 测试")
    assembly_job.worker_main(inp, out)
    assert json.loads(out.read_text(encoding="utf-8")) == {"report": "芽苗 α – 测试"}


@pytest.mark.skipif(os.name != "nt", reason="Windows job objects")
def test_windows_orphan_cannot_keep_pipe_open(tmp_path):
    import sys
    import time
    from sproutgene.core.primer3_engine import Primer3IncompleteError, run_engine_tool

    marker = tmp_path / "child.lock"
    # The grandchild keeps stdout open after the first process exits.
    child = ("import sys,time; f=open(sys.argv[1], 'wb'); "
             "f.write(b'ready'); f.flush(); time.sleep(12)")
    parent = (
        "import subprocess,sys,time,pathlib\n"
        "path=pathlib.Path(sys.argv[1])\n"
        "subprocess.Popen([sys.executable, '-c', sys.argv[2], str(path)], "
        "stdout=sys.stdout, stderr=sys.stderr)\n"
        "while not path.exists(): time.sleep(.01)\n"
    )
    with pytest.raises(Primer3IncompleteError, match="输入输出"):
        run_engine_tool(sys.executable, ["-c", parent, str(marker), child], timeout_seconds=5)
    assert marker.read_bytes() == b"ready"
    deadline = time.monotonic() + 2
    while True:
        try:
            marker.unlink()
            break
        except PermissionError:
            if time.monotonic() >= deadline:
                pytest.fail("orphan still holds its file")
            time.sleep(.02)


@pytest.mark.skipif(os.name != "nt", reason="Windows module inventory")
def test_native_windows_modules(stable_qapplication):
    from sproutgene.platform.windows_modules import loaded_images
    libraries = {Path(p).name.lower() for p in loaded_images()}
    assert {"kernel32.dll", "qt6core.dll", "qt6widgets.dll"} <= libraries
