"""Exercise pipe ownership with plain Python children, independent of the engine."""
import subprocess
import sys
import threading

import pytest

from sproutgene.core import primer3_engine as runner
from sproutgene.core.tasks import CancellationToken, TaskCancelled


class PipeProbe:
    """Control the interval between entering fileno() and reading the handle."""

    def __init__(self, pipe, on_access):
        self.pipe = pipe
        self.on_access = on_access
        self.owner = None
        self.closer = None

    def fileno(self):
        self.owner = threading.current_thread()
        self.on_access()
        return self.pipe.fileno()

    def close(self):
        self.closer = threading.current_thread()
        self.pipe.close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()


def intercept_pipe(monkeypatch, name, on_access):
    popen = subprocess.Popen
    children = []

    def launch(*args, **kwargs):
        child = popen(*args, **kwargs)
        children.append(child)
        setattr(child, name, PipeProbe(getattr(child, name), on_access))
        return child

    monkeypatch.setattr(runner.subprocess, "Popen", launch)
    return children


@pytest.mark.parametrize("name", ["stdout", "stderr", "stdin"])
def test_cancel_cannot_close_pipe_under_suspended_worker(monkeypatch, name):
    token = CancellationToken()
    release = threading.Event()

    def pause():
        token.cancel()
        assert release.wait(5), "worker did not resume"

    children = intercept_pipe(monkeypatch, name, pause)
    try:
        with pytest.raises(TaskCancelled):
            runner.run_engine_tool(sys.executable, ["-c", "import time; time.sleep(20)"],
                                   stdin="payload", cancellation_token=token, timeout_seconds=4)
        child = children[0]
        probe = getattr(child, name)
        assert child.poll() is not None
        assert probe.owner.is_alive()
        assert not probe.pipe.closed, "controller closed a pipe still owned by the worker"
    finally:
        release.set()
        if children:
            worker = getattr(children[0], name).owner
            if worker is not None:
                worker.join(2)
    assert not worker.is_alive()
    assert probe.pipe.closed and probe.closer is probe.owner


@pytest.mark.parametrize("name", ["stdout", "stderr", "stdin"])
@pytest.mark.parametrize("failure", [ValueError, OSError])
def test_io_error_cannot_become_a_successful_result(monkeypatch, name, failure):
    def fail():
        raise failure("injected pipe failure")

    children = intercept_pipe(monkeypatch, name, fail)
    with pytest.raises(runner.Primer3IncompleteError, match="输入输出") as caught:
        runner.run_engine_tool(sys.executable, ["-c", "pass"], stdin="payload")
    assert isinstance(caught.value.__cause__, failure)
    child = children[0]
    assert child.poll() is not None
    probe = getattr(child, name)
    assert probe.pipe.closed and probe.closer is probe.owner


def test_partial_thread_start_failure_reaps_child_and_closes_pipes(monkeypatch):
    children = intercept_pipe(monkeypatch, "stdout", lambda: None)
    started = []

    class FailSecondStart(threading.Thread):
        def start(self):
            if started:
                raise RuntimeError("injected thread start failure")
            super().start()
            started.append(self)

    monkeypatch.setattr(runner, "Thread", FailSecondStart)
    with pytest.raises(RuntimeError, match="injected thread start failure"):
        runner.run_engine_tool(sys.executable, ["-c", "import time; time.sleep(20)"])
    child = children[0]
    try:
        assert child.poll() is not None
        assert not started[0].is_alive()
        assert child.stdout.pipe.closed and child.stdin.closed and child.stderr.closed
    finally:
        if child.poll() is None:
            child.kill()
            child.wait()
        started[0].join(2)
