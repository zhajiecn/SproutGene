"""Inspect the current process only. Reject incomplete module inventories."""
import ctypes
from ctypes import wintypes


def loaded_images():
    api = ctypes.WinDLL("kernel32", use_last_error=True)
    api.GetCurrentProcess.restype = wintypes.HANDLE
    process = api.GetCurrentProcess()
    enum = api.K32EnumProcessModules
    enum.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.HMODULE),
                     wintypes.DWORD, ctypes.POINTER(wintypes.DWORD)]
    enum.restype = wintypes.BOOL
    filename = api.GetModuleFileNameW
    filename.argtypes = [wintypes.HMODULE, wintypes.LPWSTR, wintypes.DWORD]
    filename.restype = wintypes.DWORD
    needed = wintypes.DWORD()
    size = ctypes.sizeof(wintypes.HMODULE)
    capacity = 256
    while capacity <= 16384:
        modules = (wintypes.HMODULE * capacity)()
        if not enum(process, modules, ctypes.sizeof(modules), ctypes.byref(needed)):
            raise ctypes.WinError(ctypes.get_last_error())
        if not needed.value or needed.value % size:
            raise RuntimeError("Invalid module list")
        count = needed.value // size
        if count <= capacity:
            break
        capacity = max(capacity * 2, count)
    else:
        raise RuntimeError("Module list exceeds limit")
    buffer = ctypes.create_unicode_buffer(32768)
    paths = []
    for module in modules[:count]:
        length = filename(module, buffer, len(buffer))
        if not length or length >= len(buffer):
            raise ctypes.WinError(ctypes.get_last_error())
        paths.append(buffer.value)
    return paths
