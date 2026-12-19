"""Locate and run standalone Primer3 tools; no scientific library is loaded here.

This application-side implementation uses only documented text interfaces.
Primer3 source and the independent executables have their own source delivery.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from math import isfinite
import os
from pathlib import Path, PurePosixPath
import signal
import subprocess
import sys
from threading import Event, Lock, Thread
import time

from sproutgene.core.external_tools import ExternalToolError, ToolTimeoutError
from sproutgene.core.tasks import CancellationToken, TaskCancelled


class Primer3EngineError(ExternalToolError):
    """The independent engine cannot provide a verified result."""


class Primer3IncompleteError(Primer3EngineError):
    """No complete result may be committed after a limit or process failure."""


@dataclass(frozen=True)
class EngineConfig:
    directory: str | Path | None = None


@dataclass(frozen=True)
class EngineIdentity:
    directory: Path
    engine_version: str
    upstream_version: str
    build_id: str
    manifest_sha256: str
    parameter_sha256: str
    executables: dict[str, Path]
    file_hashes: dict[str, str]

    def provenance(self) -> dict:
        return {
            "engine_version": self.engine_version,
            "upstream_version": self.upstream_version,
            "build_id": self.build_id,
            "manifest_sha256": self.manifest_sha256,
            "parameter_sha256": self.parameter_sha256,
            "executable_sha256": {
                name: self.file_hashes[path.relative_to(self.directory).as_posix()]
                for name, path in self.executables.items()
            },
            "protocol_version": 1,
            "adapter_version": "sproutgene-primer3-cli-1",
        }


@dataclass(frozen=True)
class EngineRun:
    stdout: str
    stderr: str
    returncode: int
    pid: int
    elapsed_seconds: float


def default_engine_config() -> EngineConfig:
    configured = os.environ.get("SPROUTGENE_PRIMER3_ENGINE", "").strip()
    if configured:
        return EngineConfig(configured)
    return bundled_engine_config()


def bundled_engine_config() -> EngineConfig:
    """Select the supplied engine explicitly, ignoring an SDK environment override."""
    if getattr(sys, "frozen", False):
        return EngineConfig(Path(sys._MEIPASS) / "primer3_engine")
    return EngineConfig(Path(__file__).resolve().parents[2] / "third_party/primer3_engine/runtime")


_identity_cache: dict[tuple, EngineIdentity] = {}
_identity_lock = Lock()


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(262_144), b""):
            digest.update(block)
    return digest.hexdigest()


def inspect_engine(config: EngineConfig | None = None) -> EngineIdentity:
    config = config or default_engine_config()
    directory = Path(config.directory or default_engine_config().directory).expanduser().absolute()
    manifest = directory / "engine_manifest.json"
    try:
        with manifest.open("rb") as handle:
            contents = handle.read(2_000_001)
        if len(contents) > 2_000_000:
            raise ValueError("引擎清单过大")
        data = json.loads(contents)
        if not isinstance(data, dict):
            raise ValueError("引擎清单必须为对象")
        if data.get("schema_version") != 1 or data.get("protocol_version") != 1:
            raise ValueError("不支持的引擎清单／协议版本")
        files = data["files"]
        if not isinstance(files, list) or not files or len(files) > 4096:
            raise ValueError("引擎文件清单无效")
        hashes = {}
        stat_rows = []
        total_bytes = 0
        for row in files:
            if not isinstance(row, dict):
                raise ValueError("引擎文件项必须为对象")
            relative = row["path"]
            if not isinstance(relative, str):
                raise ValueError("引擎文件路径必须为字符串")
            parts = PurePosixPath(relative)
            if (parts.is_absolute() or ".." in parts.parts
                    or "\\" in relative or not parts.parts or relative in hashes
                    or parts.as_posix() != relative):
                raise ValueError("引擎文件路径无效／重复")
            digest = row["sha256"]
            if (not isinstance(digest, str) or len(digest) != 64
                    or any(c not in "0123456789abcdef" for c in digest)):
                raise ValueError("引擎文件摘要无效")
            path = directory / relative
            if not path.is_file():
                raise ValueError(f"引擎文件缺失: {relative}")
            stat = path.stat()
            if type(row.get("size_bytes")) is not int or row["size_bytes"] != stat.st_size:
                raise ValueError(f"引擎文件长度不符: {relative}")
            total_bytes += stat.st_size
            if stat.st_size > 16_777_216 or total_bytes > 67_108_864:
                raise ValueError("引擎目录超过文件／总字节资源上限")
            stat_rows.append((relative, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_ino))
            hashes[relative] = digest
        manifest_hash = hashlib.sha256(contents).hexdigest()
        key = (str(directory), manifest_hash, tuple(stat_rows))
        # On Windows, creation time does not signal content changes and the
        # write timestamp may be identical across two equal-length writes.
        if os.name != "nt":
            with _identity_lock:
                cached = _identity_cache.get(key)
            if cached is not None:
                return cached
        for relative, digest in hashes.items():
            if _file_sha256(directory / relative) != digest:
                raise ValueError(f"引擎文件摘要不符: {relative}")
        executables = {}
        for name in ("design", "tm", "structure"):
            relative = data["executables"][name]
            if relative not in hashes:
                raise ValueError(f"可执行文件没有来源摘要: {name}")
            path = directory / relative
            if os.name != "nt" and not os.access(path, os.X_OK):
                raise ValueError(f"引擎文件不能执行: {relative}")
            executables[name] = path
        parameter_rows = [(name, digest) for name, digest in hashes.items()
                          if name.startswith("primer3_config/")]
        if not parameter_rows:
            raise ValueError("热力学参数文件缺失")
        parameter_hash = hashlib.sha256("".join(
            f"{name.removeprefix('primer3_config/')}\t{digest}\n" for name, digest in sorted(parameter_rows)
        ).encode()).hexdigest()
        if parameter_hash != data["parameter_sha256"]:
            raise ValueError("热力学参数总摘要不符")
        identity = EngineIdentity(directory, str(data["engine_version"]),
                                  str(data["upstream_version"]), str(data["build_id"]),
                                  manifest_hash, parameter_hash, executables, hashes)
        if os.name != "nt":
            with _identity_lock:
                if len(_identity_cache) >= 32:
                    _identity_cache.clear()
                _identity_cache[key] = identity
        return identity
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise Primer3EngineError(
            f"本地 Primer3 引擎不可用: {exc}。请在“本地计算引擎 → Primer3 设置”检测或选择完整引擎目录。"
        ) from exc


def run_engine_tool(
    executable: Path | str,
    arguments=(),
    *,
    stdin: str | None = None,
    cwd: Path | str | None = None,
    timeout_seconds: float = 120.0,
    cancellation_token: CancellationToken | None = None,
    max_input_bytes: int = 2_097_152,
    max_stdout_bytes: int = 8_388_608,
    max_stderr_bytes: int = 65_536,
) -> EngineRun:
    """Bound both streams while running, including for a hung or noisy engine."""
    token = cancellation_token or CancellationToken()
    token.raise_if_cancelled()
    if (type(timeout_seconds) not in (float, int) or not isfinite(timeout_seconds) or timeout_seconds <= 0
            or any(type(x) is not int or x <= 0 for x in (max_input_bytes, max_stdout_bytes, max_stderr_bytes))):
        raise ValueError("任务时间必须为正有限数，数据上限必须为正整数")
    payload = stdin.encode("utf-8") if stdin is not None else b""
    if len(payload) > max_input_bytes:
        raise Primer3IncompleteError("结果不完整：输入超过独立引擎资源上限")
    started = time.monotonic()
    try:
        process = subprocess.Popen(
            [str(executable), *(str(a) for a in arguments)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
            bufsize=0, cwd=str(cwd) if cwd else None,
            env=dict(os.environ, LC_ALL="C"), start_new_session=os.name != "nt",
        )
    except OSError as exc:
        raise Primer3EngineError(f"无法启动本地 Primer3: {exc}") from exc
    buffers = [bytearray(), bytearray()]
    io_failed = Event()
    limit_stream = []
    thread_errors = []

    def drain(stream, index, limit):
        while True:
            block = os.read(stream.fileno(), 16_384)
            if not block:
                return
            remaining = limit - len(buffers[index])
            buffers[index].extend(block[:max(0, remaining)])
            if len(block) > remaining:
                limit_stream.append("stdout" if index == 0 else "stderr")
                io_failed.set()
                return

    def write_input(stream):
        view = memoryview(payload)
        while view:
            try:
                sent = os.write(stream.fileno(), view)
            except BrokenPipeError:
                return  # the exit status / record validator decides whether it completed
            view = view[sent:]

    def own_pipe(stream, operation, *args):
        # A bounded join can return before the worker runs again. Only the
        # worker may close its pipe, including during cancellation and timeout.
        try:
            with stream:
                operation(stream, *args)
        except (OSError, ValueError) as exc:
            thread_errors.append(exc)
            io_failed.set()

    def check_io():
        if limit_stream:
            raise Primer3IncompleteError(f"结果不完整：{limit_stream[0]} 超过输出上限")
        if thread_errors:
            raise Primer3IncompleteError("结果不完整：独立引擎输入输出未能完整结束") from thread_errors[0]

    pipes = [(process.stdout, drain, 0, max_stdout_bytes),
             (process.stderr, drain, 1, max_stderr_bytes),
             (process.stdin, write_input)]
    started_threads = []
    job = None

    def terminate():
        try:
            if os.name != "nt":
                os.killpg(process.pid, signal.SIGTERM)
            elif process.poll() is None:
                process.terminate()
        except ProcessLookupError:
            pass
        try:
            process.wait(timeout=0.5)
        except subprocess.TimeoutExpired:
            if os.name == "nt":
                process.kill()
        finally:
            # The parent may have exited while a descendant still owns a pipe.
            # Reap the whole POSIX group even when wait(parent) succeeds.
            if os.name != "nt":
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            process.wait(timeout=0.5)

    try:
        if os.name == "nt":
            from sproutgene.platform.windows_job import WorkerJob
            try:
                job = WorkerJob(process)
            except OSError as exc:
                raise Primer3EngineError(f"无法管理本地计算进程: {exc}") from exc
        for args in pipes:
            thread = Thread(target=own_pipe, args=args, daemon=True)
            thread.start()
            started_threads.append(thread)
        while process.poll() is None:
            token.raise_if_cancelled()
            check_io()
            if time.monotonic() - started >= timeout_seconds:
                raise ToolTimeoutError(f"结果不完整：本地 Primer3 超过 {timeout_seconds:g} 秒未完成")
            io_failed.wait(0.01)
        for thread in started_threads:
            thread.join(timeout=0.5)
        token.raise_if_cancelled()
        check_io()
        if any(thread.is_alive() for thread in started_threads):
            raise Primer3IncompleteError("结果不完整：独立引擎输入输出未能完整结束")
        try:
            stdout, stderr = [bytes(buffer).decode("utf-8", errors="strict") for buffer in buffers]
        except UnicodeError as exc:
            raise Primer3IncompleteError("结果不完整：引擎输出编码损坏") from exc
        if process.returncode:
            raise Primer3IncompleteError(f"结果不完整：本地 Primer3 退出码 {process.returncode}；{stderr[:2000]}")
        return EngineRun(stdout, stderr, process.returncode, process.pid, time.monotonic() - started)
    except BaseException:
        try:
            terminate()
        finally:
            # Only pipes whose workers failed to start still belong to us.
            for stream, *_ in pipes[len(started_threads):]:
                stream.close()
            for thread in started_threads:
                thread.join(timeout=0.5)
        raise
    finally:
        if job is not None:
            job.finish()


def probe_engine(config: EngineConfig | None = None, cancellation_token=None) -> dict:
    from sproutgene.core.primer3_protocol import parse_record
    token = cancellation_token or CancellationToken()
    token.raise_if_cancelled()
    identity = inspect_engine(config)
    core = run_engine_tool(identity.executables["design"], ["--about"], cwd=identity.directory,
                           timeout_seconds=5, cancellation_token=token, max_stdout_bytes=16_384)
    if identity.upstream_version not in core.stdout:
        raise Primer3EngineError("Primer3 设计引擎版本与清单不符")
    tm = run_engine_tool(identity.executables["tm"], ["--capabilities"], cwd=identity.directory,
                         timeout_seconds=5, cancellation_token=token, max_stdout_bytes=16_384)
    capabilities = parse_record(tm.stdout)
    if (capabilities.get("PROTOCOL_VERSION") != "1"
            or capabilities.get("PROGRAM") != "primer3_seqtm"
            or capabilities.get("ENGINE_VERSION") != identity.engine_version
            or "seqtm_v1" not in capabilities.get("CAPABILITIES", "").split(",")):
        raise Primer3EngineError("Primer3 Tm 引擎版本／能力与清单不符")
    return {"passed": True, **identity.provenance(), "directory": str(identity.directory),
            "core_about": core.stdout.strip(), "capabilities": capabilities,
            "independent_process_ids": [core.pid, tm.pid]}
