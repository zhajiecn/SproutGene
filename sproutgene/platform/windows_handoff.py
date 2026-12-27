"""Stage a separate supervisor. Only the process that owns its pipe may commit."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading

from .windows_build import distribution
from .windows_feed import InvalidUpdate, require


def abort(proc):
    if proc is not None:
        try:
            proc.stdin.close()
        except OSError:
            pass


def prepare(root, stamp, restart):
    require(distribution() == "setup", "请检查安装目录和版本记录")
    root.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix="run-", dir=root))
    source = Path(sys._MEIPASS) / "WindowsUpdater"
    destination = stage / "WindowsUpdater"
    shutil.copytree(source, destination)
    proc = subprocess.Popen(
        [str(destination/"Update.exe"), str(os.getpid()), str(Path(sys.executable).parent),
         str(root), stamp, "restart" if restart else "exit"],
        cwd=stage, env=dict(os.environ, PYINSTALLER_RESET_ENVIRONMENT="1"),
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
        creationflags=subprocess.CREATE_NO_WINDOW)
    ready = threading.Event()
    result = []
    def wait():
        result.append(proc.stdout.readline(64).strip())
        ready.set()
    threading.Thread(target=wait, daemon=True).start()
    if not ready.wait(60) or result != [b"READY"]:
        abort(proc)
        raise InvalidUpdate("升级准备失败。请检查网络、更新有效性和安装目录。")
    return proc


def commit(proc):
    try:
        proc.stdin.write(b"INSTALL\n")
        proc.stdin.flush()
    finally:
        abort(proc)
