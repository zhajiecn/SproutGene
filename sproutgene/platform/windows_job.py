"""Give each CLI task its own Windows job for descendant cleanup."""
import ctypes
from ctypes import wintypes


def _api(name, result, *arguments):
    fn = getattr(ctypes.WinDLL("kernel32", use_last_error=True), name)
    fn.argtypes = arguments
    fn.restype = result
    return fn


_create = _api("CreateJobObjectW", wintypes.HANDLE, wintypes.LPVOID, wintypes.LPCWSTR)
_assign = _api("AssignProcessToJobObject", wintypes.BOOL, wintypes.HANDLE, wintypes.HANDLE)
_terminate = _api("TerminateJobObject", wintypes.BOOL, wintypes.HANDLE, wintypes.UINT)
_close = _api("CloseHandle", wintypes.BOOL, wintypes.HANDLE)


class WorkerJob:
    """Keep the job handle valid even if the direct child has exited."""

    def __init__(self, process):
        self.handle = _create(None, None)
        if not self.handle:
            raise ctypes.WinError(ctypes.get_last_error())
        # CPython's Popen owns the process handle. Never close it here.
        if not _assign(self.handle, int(process._handle)):
            error = ctypes.get_last_error()
            _close(self.handle)
            self.handle = None
            if process.poll() is None:
                raise ctypes.WinError(error)

    def finish(self):
        if self.handle:
            try:
                if not _terminate(self.handle, 1):
                    raise ctypes.WinError(ctypes.get_last_error())
            finally:
                _close(self.handle)
                self.handle = None
