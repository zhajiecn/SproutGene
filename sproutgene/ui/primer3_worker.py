"""Qt task wrapper for the independent local Primer3 service.

The callable receives a cooperative cancellation token and a phase callback.
Results stay on the worker until its native thread has fully stopped; GUI owners
must check ``wait(0)`` before delivery/deletion and defer closing while it runs.
"""
from __future__ import annotations

from typing import Callable

from PySide6.QtCore import QThread, Signal

from sproutgene.core.tasks import CancellationToken, TaskCancelled


def gui_engine_config():
    """GUI preference or the bundled engine; SDK environment overrides stay local to SDK."""
    from sproutgene.core.primer3_engine import EngineConfig, bundled_engine_config
    from sproutgene.utils.settings import get_primer3_engine_directory
    directory = get_primer3_engine_directory()
    return EngineConfig(directory) if directory else bundled_engine_config()


class Primer3Worker(QThread):
    phase = Signal(str)

    def __init__(self, operation: Callable, *, context=None, parent=None):
        super().__init__(parent)
        self.operation = operation
        self.context = context
        self.token = CancellationToken()
        self.result = None
        self.error: Exception | None = None
        self.cancelled = False

    def cancel(self):
        self.token.cancel()

    def run(self):
        try:
            self.token.raise_if_cancelled()
            result = self.operation(self.token, self.phase.emit)
            self.token.raise_if_cancelled()
            self.result = result
        except TaskCancelled:
            self.cancelled = True
        except Exception as exc:
            if self.token.is_cancelled:
                self.cancelled = True
            else:
                self.error = exc
