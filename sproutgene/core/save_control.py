"""Thread-local save stages; cancellation stops only before atomic commit."""
from contextlib import contextmanager
from contextvars import ContextVar


class SaveCancelled(Exception):
    pass


_control = ContextVar("sproutgene_save_control", default=None)


@contextmanager
def save_control(report, cancelled):
    token = _control.set((report, cancelled))
    try:
        yield
    finally:
        _control.reset(token)


def save_stage(stage):
    control = _control.get()
    if control is not None:
        report, cancelled = control
        if cancelled():
            raise SaveCancelled("保存已取消，目标文件未提交")
        report(stage)


def save_complete():
    # A late cancellation must never turn a successful replace into failure.
    control = _control.get()
    if control is not None:
        control[0]("complete")


def save_cleanup():
    # Cleanup must run even when cancellation is pending; it can also wait on I/O.
    control = _control.get()
    if control is not None:
        control[0]("cleanup")
