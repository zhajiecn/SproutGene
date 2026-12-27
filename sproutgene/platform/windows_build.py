"""Windows distribution identity, independent of the SDK version."""
import os
from pathlib import Path
import sys

BUILD = "0.3.3.2"
PRODUCT = "SproutGene.Windows.x64"


def file_version(path):
    """Read the numeric PE file version without loading the binary."""
    import ctypes as c
    from ctypes import wintypes as w
    api = c.WinDLL("version")
    size = api.GetFileVersionInfoSizeW(str(path), None)
    if not 0 < size < 4_000_000:
        raise ValueError("无法读取程序版本")
    data = c.create_string_buffer(size)
    info = c.POINTER(w.DWORD)()
    length = w.UINT()
    if (not api.GetFileVersionInfoW(str(path), 0, size, data)
            or not api.VerQueryValueW(data, "\\", c.byref(info), c.byref(length))
            or length.value < 52 or info[0] != 0xFEEF04BD):
        raise ValueError("文件版本信息损坏")
    return ".".join(str(n) for v in (info[2], info[3]) for n in (v >> 16, v & 65535))


def classify(exe, directory, registered, uninstall, version):
    if not any((directory, registered, uninstall, version)):
        return "portable"
    uninstaller = Path(uninstall.strip('"'))
    if (not directory or not registered or not uninstaller.is_absolute()
            or not uninstaller.name.lower().startswith("unins")
            or uninstaller.suffix.lower() != ".exe" or not uninstaller.is_file()
            or Path(directory).resolve() != Path(registered).resolve()
            or uninstaller.resolve().parent != Path(directory).resolve()):
        return "unknown"
    if exe.resolve().parent != Path(directory).resolve():
        return "portable"
    return "setup" if version == BUILD else "unknown"


def distribution(exe=None):
    if sys.platform != "win32" or not getattr(sys, "frozen", False):
        return "source"
    import winreg
    def read(key, name):
        try:
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, key, 0,
                                winreg.KEY_READ | winreg.KEY_WOW64_64KEY) as h:
                return winreg.QueryValueEx(h, name)[0]
        except FileNotFoundError:
            return ""
    try:
        exe = Path(exe or sys.executable)
        if exe.name.lower() != "sproutgene.exe" or file_version(exe) != BUILD:
            return "unknown"
        key = rf"Software\Microsoft\Windows\CurrentVersion\Uninstall\{PRODUCT}_is1"
        return classify(exe, read(r"Software\SproutGene\WindowsSetup", "InstallDir"),
                        read(key, "InstallLocation"), read(key, "UninstallString"),
                        read(key, "DisplayVersion"))
    except (ValueError, OSError, TypeError, AttributeError, RuntimeError):
        return "unknown"
