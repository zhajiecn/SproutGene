"""Operate visible Inno controls on a disposable runner. No /DIR or silent switches."""
import ctypes as ct
from ctypes import wintypes as wt
import os
from pathlib import Path
import re
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[2]
STAGE = ROOT / ".local/windows/runs/i"
SETUP = STAGE / "output/SproutGene-0.3.2.1-Windows-x64-Setup.exe"


def require(value, message):
    if not value:
        raise RuntimeError(message)


def exercise(mode):
    require(sys.platform == "win32" and os.getenv("CI_MACHINE") == "github-hosted"
            and os.getenv("GITHUB_ACTIONS") == "true" and ROOT == Path.cwd(),
            "Disposable Windows CI only")
    require(mode in ("default", "custom", "upgrade", "restore"), "Unexpected wizard scenario")
    default = Path(os.environ["LOCALAPPDATA"]) / "Programs/SproutGene"
    custom = STAGE / "中文 路径/SproutGene"
    target = custom if mode == "custom" else default
    if mode not in ("upgrade", "restore"):
        require(not target.exists(), "Refusing to replace an existing directory")
    user = ct.WinDLL("user32", use_last_error=True)
    callback = ct.WINFUNCTYPE(wt.BOOL, wt.HWND, wt.LPARAM)
    user.EnumWindows.argtypes = [callback, wt.LPARAM]
    user.EnumChildWindows.argtypes = [wt.HWND, callback, wt.LPARAM]
    user.GetClassNameW.argtypes = [wt.HWND, wt.LPWSTR, ct.c_int]
    user.GetWindowThreadProcessId.argtypes = [wt.HWND, ct.POINTER(wt.DWORD)]
    user.IsWindowVisible.argtypes = [wt.HWND]
    user.IsWindowEnabled.argtypes = [wt.HWND]
    user.PostMessageW.argtypes = [wt.HWND, wt.UINT, wt.WPARAM, wt.LPARAM]
    user.SendMessageTimeoutW.argtypes = [wt.HWND, wt.UINT, wt.WPARAM, wt.LPARAM,
                                         wt.UINT, wt.UINT, ct.POINTER(ct.c_size_t)]

    def handles(parent=None):
        found = []

        @callback
        def append(hwnd, _):
            if user.IsWindowVisible(hwnd):
                found.append(hwnd)
            return True
        if parent is None:
            user.EnumWindows(append, 0)
        else:
            user.EnumChildWindows(parent, append, 0)
        return found

    def pid(hwnd):
        result = wt.DWORD()
        user.GetWindowThreadProcessId(hwnd, ct.byref(result))
        return result.value

    def classname(hwnd):
        buf = ct.create_unicode_buffer(128)
        user.GetClassNameW(hwnd, buf, len(buf))
        return buf.value

    def send(hwnd, msg, wp=0, lp=0):
        result = ct.c_size_t()
        if not user.SendMessageTimeoutW(hwnd, msg, wp, lp, 2, 3000, ct.byref(result)):
            return 0
        return result.value

    def text(hwnd):
        buf = ct.create_unicode_buffer(2048)
        send(hwnd, 13, len(buf), ct.addressof(buf))
        return buf.value

    def button(parent, *labels):
        for hwnd in handles(parent):
            if "Button" in classname(hwnd) and user.IsWindowEnabled(hwnd):
                label = re.sub(r"\(&[A-Za-z]\)|[&<>. …]", "", text(hwnd)).casefold()
                if label in labels:
                    return hwnd

    def control(parent, name):
        return next((h for h in handles(parent) if classname(h) == name), None)

    def click(hwnd):
        require(hwnd and user.IsWindowEnabled(hwnd) and user.IsWindowVisible(hwnd),
                "Expected an enabled visible control")
        require(user.PostMessageW(hwnd, 0xF5, 0, 0), "Cannot click wizard button")

    def wait_for(read, what, timeout=20):
        end = time.monotonic() + timeout
        while time.monotonic() < end:
            value = read()
            if value:
                return value
            if process.poll() is not None:
                raise RuntimeError(f"Setup exited ({process.returncode}) waiting for {what}")
            time.sleep(0.12)
        raise RuntimeError("Timed out waiting for " + what)

    def set_path(box, value):
        buf = ct.create_unicode_buffer(str(value))
        require(send(box, 12, 0, ct.addressof(buf)), "Cannot type destination")
        wait_for(lambda: text(box) == str(value), "typed path")

    def top(name):
        return next((h for h in handles() if h not in initial and classname(h) == name
                     and (not owner or pid(h) == owner)), None)

    def directory():
        return control(form, "TNewPathEdit")

    def next_page():
        click(wait_for(lambda: button(form, "next", "下一步"), "Next"))
        time.sleep(0.35)

    if mode == "restore":
        # The second launch reuses the test user's recovery manifest. Dismiss
        # only this application's known question. The requested file must open.
        expected_pid = int(sys.argv[2])
        for h in handles():
            if pid(h) == expected_pid and text(h) == "恢复上次会话":
                require(user.PostMessageW(h, 0x100, 0x1B, 1), "Cannot decline restore")
                user.PostMessageW(h, 0x101, 0x1B, 1)
                print("PASS acknowledged previous session prompt for synthetic project", flush=True)
                break
        return

    initial = set(handles())
    owner = None
    args = [] if mode == "default" else ["/LANG=zhcn" if mode == "custom" else "/LANG=en"]
    process = subprocess.Popen([str(SETUP), *args], cwd=STAGE)
    try:
        first = wait_for(lambda: top("TSelectLanguageForm") or top("TWizardForm"), "Setup")
        owner = pid(first)
        if classname(first) == "TSelectLanguageForm":
            click(wait_for(lambda: button(first, "ok", "确定"), "language selection"))
        form = wait_for(lambda: top("TWizardForm"), "wizard form")
        require("SproutGene" in text(form), "Unexpected window")
        if mode != "upgrade":
            edit = wait_for(directory, "destination edit")
            require(Path(text(edit)) == default, "Unexpected initial directory")
            browse = wait_for(lambda: button(form, "browse", "浏览"), "Browse")
            print("PASS wizard", mode, "directory and Browse visible", text(browse), text(edit), flush=True)
            if mode == "custom":
                typed = STAGE / "工具" / "芽苗"
                set_path(edit, typed)
                next_page()
                wait_for(lambda: not directory(), "tasks after typing")
                click(wait_for(lambda: button(form, "back", "上一步"), "Back to typed path"))
                wait_for(directory, "check typed path")
                require(Path(text(directory())) == typed, "Setup appended a second directory")
                require(not typed.exists(), "Setup wrote files before confirmation")
                print("PASS wizard retained manually typed path", typed, flush=True)
            click(browse)
            dialog = wait_for(lambda: top("TSelectFolderForm"), "folder chooser")
            if mode == "custom":
                path_edit = wait_for(lambda: control(dialog, "TNewPathEdit"), "folder path")
                set_path(path_edit, target)
                click(wait_for(lambda: button(dialog, "ok", "确定"), "confirm folder"))
            else:
                click(wait_for(lambda: button(dialog, "cancel", "取消"), "cancel browsing"))
            wait_for(lambda: not top("TSelectFolderForm") and user.IsWindowEnabled(form), "return")
            require(Path(text(edit)) == target, "Browse selection did not persist")
            next_page()
            wait_for(lambda: not directory(), "tasks page")
            click(wait_for(lambda: button(form, "back", "上一步"), "Back"))
            wait_for(directory, "return to directory page")
            require(Path(text(directory())) == target, "Back lost destination")
            next_page()
            wait_for(lambda: not directory(), "tasks page again")
        else:
            require(not directory(), "Upgrade exposed editable location")
        if not button(form, "install", "安装"):
            next_page()
        install = wait_for(lambda: button(form, "install", "安装"), "install confirmation")
        memo = wait_for(lambda: control(form, "TNewMemo"), "ready memo")
        summary = text(memo)
        require(str(target).casefold() in summary.casefold(), "Ready page omitted target")
        if mode == "upgrade":
            require("current folder" in summary, "Missing move guidance")
        print("PASS wizard", mode, "confirmed", target, flush=True)
        click(install)
        finish = wait_for(lambda: button(form, "finish", "完成"), "Finish", 100)
        click(finish)
        require(process.wait(timeout=25) == 0, "Setup failed")
        require((target / "SproutGene.exe").is_file(), "Target differs from confirmed folder")
        print("PASS wizard", mode, "installed", target, flush=True)
    except Exception:
        for window in handles():
            if window not in initial and (pid(window) == owner or classname(window).startswith("TWizard")):
                print("Visible dialog", classname(window), text(window)[:120],
                      [(classname(h), text(h)[:140]) for h in handles(window)][:24], flush=True)
        raise


if __name__ == "__main__":
    exercise(sys.argv[1])
