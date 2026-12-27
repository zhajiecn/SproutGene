"""Standalone Windows supervisor bundled separately from SproutGene and Qt."""
import ctypes as c
from ctypes import wintypes as w
import json
import os
from pathlib import Path
import subprocess
import sys
import threading

import windows_feed as feed
from windows_build import BUILD, distribution, file_version


def supervise(parent, app, root, digest, mode):
    kernel = c.WinDLL("kernel32", use_last_error=True)
    kernel.OpenProcess.restype = w.HANDLE
    kernel.WaitForSingleObject.argtypes = [w.HANDLE, w.DWORD]
    kernel.GetExitCodeProcess.argtypes = [w.HANDLE, c.POINTER(w.DWORD)]
    kernel.CloseHandle.argtypes = [w.HANDLE]
    handle = kernel.OpenProcess(0x100000 | 0x1000, False, int(parent))
    feed.require(handle and mode in ("restart", "exit"))
    exe = app/"SproutGene.exe"
    report = root/"result.json"
    def record(state):
        feed.atomic(report, json.dumps(dict(state=state, build=release.build)).encode())
    try:
        feed.require(distribution(exe) == "setup")
        release = feed.discover(root)
        feed.require(release and release.stamp[1] == digest
                     and feed.version(release.build) > feed.version(BUILD)
                     and release.data["min_os"] <= sys.getwindowsversion().build)
        path = feed.payload(root, release, "setup")
        feed.require(path.resolve() == root.resolve()/digest/path.name)
        # Deny writes and deletion from verification through the entire installation.
        kernel.CreateFileW.restype = w.HANDLE
        locked = kernel.CreateFileW(str(path), 0x80000000, 1, None, 3, 0x80, None)
        feed.require(locked != w.HANDLE(-1).value)
        try:
            feed.validate_payload(path, release, "setup")
            print("READY", flush=True)
            command = []
            reader = threading.Thread(target=lambda: command.append(sys.stdin.buffer.readline(16)),
                                      daemon=True)
            reader.start()
            reader.join(300)
            if command != [b"INSTALL\n"]:
                return 2
            record("waiting")
            code = w.DWORD()
            feed.require(kernel.WaitForSingleObject(handle, 90000) == 0
                         and kernel.GetExitCodeProcess(handle, c.byref(code)) and code.value == 0)
            feed.require(distribution(exe) == "setup")
            feed.verify(release.raw, release.signature, release.data["tag"])
            feed.require(json.loads((root/"highest.json").read_bytes()) == release.stamp)
            record("installing")
            # Do not pass the supervisor's Python DLL search path to the installer.
            kernel.SetDllDirectoryW(None)
            env = {k:v for k,v in os.environ.items() if not k.startswith("_PYI_")}
            env["PYINSTALLER_RESET_ENVIRONMENT"] = "1"
            result = subprocess.run([str(path), "/SILENT", "/SUPPRESSMSGBOXES", "/NORESTART",
                                     "/NOCLOSEAPPLICATIONS", "/NORESTARTAPPLICATIONS"],
                                    cwd=path.parent, env=env)
            feed.require(result.returncode == 0 and file_version(exe) == release.build)
            test = Path.cwd()/"startup.json"
            result = subprocess.run([str(exe), "--qt-binding-check", str(test)], cwd=app,
                                    env=env, timeout=90)
            feed.require(result.returncode == 0 and json.loads(test.read_bytes())["passed"])
            record("success")
            if mode == "restart":
                subprocess.Popen([str(exe)], cwd=app, env=env, stdin=subprocess.DEVNULL,
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return 0
        finally:
            kernel.CloseHandle(locked)
    finally:
        kernel.CloseHandle(handle)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(2)
    pid, folder, cache, digest, mode = sys.argv[1:]
    try:
        sys.exit(supervise(pid, Path(folder), Path(cache), digest, mode))
    except Exception:
        feed.atomic(Path(cache)/"result.json", b'{"state":"failed"}')
        sys.exit(1)
