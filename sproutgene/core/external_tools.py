"""外部命令行工具的安全、可取消执行契约。"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import shutil
import subprocess
import time
from typing import Sequence

from sproutgene.core.tasks import CancellationToken, TaskCancelled


class ExternalToolError(RuntimeError):
    """外部工具不能提供有效结果。"""


class ToolNotFoundError(ExternalToolError):
    """配置的外部可执行文件不在 PATH 或指定路径中。"""


class ToolTimeoutError(ExternalToolError):
    """外部工具超过调用方给定的时间上限。"""


class ToolExecutionError(ExternalToolError):
    """外部工具以非零退出码结束。"""

    def __init__(self, command: Sequence[str], returncode: int, stderr: str):
        self.command = tuple(command)
        self.returncode = returncode
        self.stderr = stderr
        detail = stderr.strip() or "工具未输出错误信息"
        super().__init__(f"外部工具退出码 {returncode}: {detail[:2_000]}")


class ToolCancelledError(TaskCancelled):
    """取消令牌请求后，已终止外部子进程。"""


@dataclass(frozen=True)
class ToolRunResult:
    command: tuple[str, ...]
    stdout: str
    stderr: str
    returncode: int
    elapsed_seconds: float


class ExternalToolRunner:
    """以参数数组启动程序，并处理缺失、取消、超时和非零退出。"""

    def __init__(self, executable: str | Path):
        self.executable = str(executable)

    def resolve_executable(self) -> str:
        candidate = Path(self.executable).expanduser()
        if candidate.is_file():
            return str(candidate.resolve())
        found = shutil.which(self.executable)
        if found:
            return found
        raise ToolNotFoundError(
            f"找不到外部工具 {self.executable!r}。请安装该工具，或在界面中填写可执行文件路径。"
        )

    def run(
        self,
        arguments: Sequence[str],
        *,
        stdin: str | None = None,
        cwd: str | Path | None = None,
        timeout_seconds: float | None = None,
        cancellation_token: CancellationToken | None = None,
    ) -> ToolRunResult:
        """运行一次命令；不经 shell，避免序列 ID 被解释为命令内容。"""
        if timeout_seconds is not None and timeout_seconds <= 0:
            raise ValueError("timeout_seconds 必须为正数或 None")
        executable = self.resolve_executable()
        command = (executable, *(str(argument) for argument in arguments))
        started = time.monotonic()
        try:
            process = subprocess.Popen(
                command,
                stdin=subprocess.PIPE if stdin is not None else None,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                errors="replace",
                cwd=str(cwd) if cwd is not None else None,
            )
        except OSError as exc:
            raise ExternalToolError(f"无法启动外部工具 {executable!r}: {exc}") from exc

        sent_input = False
        while True:
            if cancellation_token is not None and cancellation_token.is_cancelled:
                self._terminate(process)
                raise ToolCancelledError("已取消外部工具任务")
            elapsed = time.monotonic() - started
            if timeout_seconds is not None and elapsed >= timeout_seconds:
                self._terminate(process)
                raise ToolTimeoutError(f"外部工具超过 {timeout_seconds:g} 秒未完成")
            try:
                stdout, stderr = process.communicate(
                    input=stdin if not sent_input else None,
                    timeout=min(0.1, timeout_seconds - elapsed) if timeout_seconds else 0.1,
                )
                break
            except subprocess.TimeoutExpired:
                sent_input = True

        result = ToolRunResult(
            command=command,
            stdout=stdout,
            stderr=stderr,
            returncode=process.returncode,
            elapsed_seconds=time.monotonic() - started,
        )
        if result.returncode != 0:
            raise ToolExecutionError(command, result.returncode, result.stderr)
        return result

    @staticmethod
    def _terminate(process: subprocess.Popen[str]) -> None:
        process.terminate()
        try:
            process.communicate(timeout=2)
        except subprocess.TimeoutExpired:
            process.kill()
            process.communicate()
