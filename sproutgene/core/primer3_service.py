"""Qt-free scientific services backed only by independent Primer3 processes."""
from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass, asdict
import hashlib
import os
import json
from math import isfinite
from threading import Lock
import uuid

from sproutgene.core.primer3_engine import (
    EngineConfig, EngineIdentity, Primer3EngineError, Primer3IncompleteError,
    inspect_engine, probe_engine, run_engine_tool,
)
from sproutgene.core.primer3_protocol import (
    DesignRequest, build_design_request, finite_number, integer, parse_design,
    parse_record, serialize_record,
)
from sproutgene.core.tasks import CancellationToken


def _parameter_path(identity):
    # Both child processes start in the verified runtime directory. Use an
    # ASCII path on Windows so the CLI does not decode a Unicode user path.
    return "primer3_config" if os.name == "nt" else str(identity.directory / "primer3_config")


@dataclass(frozen=True)
class DesignResult:
    raw: dict
    provenance: dict
    request: DesignRequest

    @property
    def is_complete(self) -> bool:
        return True


@dataclass(frozen=True)
class TmComputation:
    value_celsius: float
    provenance: dict
    model: str


_verified: OrderedDict[str, dict] = OrderedDict()
_verification_lock = Lock()
_tm_cache: OrderedDict[tuple, TmComputation] = OrderedDict()
_tm_cache_sizes: dict[tuple, int] = {}
_tm_cache_bytes = 0
_tm_lock = Lock()


def _ready(config, token) -> EngineIdentity:
    token.raise_if_cancelled()
    identity = inspect_engine(config)
    key = identity.manifest_sha256
    with _verification_lock:
        present = key in _verified
    if not present:
        report = probe_engine(EngineConfig(identity.directory), token)
        token.raise_if_cancelled()
        with _verification_lock:
            _verified[key] = report
            while len(_verified) > 32:
                _verified.popitem(last=False)
    return identity


def design(
    request: DesignRequest, engine_config: EngineConfig | None = None,
    cancellation_token: CancellationToken | None = None, progress=None,
    *, timeout_seconds: float = 120.0,
) -> DesignResult:
    token = cancellation_token or CancellationToken()
    notify = progress or (lambda message: None)
    notify("正在检查本地 Primer3 引擎…")
    identity = _ready(engine_config, token)
    notify("正在准备模板与设计参数…")
    params = request.parameters
    params["PRIMER_THERMODYNAMIC_PARAMETERS_PATH"] = _parameter_path(identity)
    record = serialize_record({"SEQUENCE_ID": request.request_id,
                               "SEQUENCE_TEMPLATE": request.template, **params})
    notify("正在本地计算候选引物…")
    run = run_engine_tool(identity.executables["design"],
                          ["--default_version=2", "--io_version=4", "--strict_tags"],
                          stdin=record, cwd=identity.directory, timeout_seconds=timeout_seconds,
                          cancellation_token=token)
    token.raise_if_cancelled()
    notify("正在核对候选序列、坐标和完整性…")
    raw = parse_design(run.stdout, request)
    provenance = {
        "schema_version": 1, "operation": "primer_design", "engine": identity.provenance(),
        "template_sha256": hashlib.sha256(request.template.encode("ascii")).hexdigest(),
        "template_length": len(request.template), "profile": request.profile,
        "parameters": request.parameters,
        "default_profile": "Primer3-default_version=2", "is_complete": True,
        "request_id": request.request_id,
        "elapsed_seconds": run.elapsed_seconds, "independent_process_id": run.pid,
    }
    if raw.get("PRIMER_WARNING"):
        provenance["warning"] = raw["PRIMER_WARNING"]
    token.raise_if_cancelled()
    return DesignResult(raw, provenance, request)


def compute_tm(sequence: str, conditions, engine_config=None, cancellation_token=None,
               *, timeout_seconds=10.0) -> TmComputation:
    global _tm_cache_bytes
    token = cancellation_token or CancellationToken()
    identity = _ready(engine_config, token)
    values = asdict(conditions)
    key = (identity.manifest_sha256, identity.parameter_sha256,
           hashlib.sha256(sequence.encode("ascii")).hexdigest(), len(sequence),
           json.dumps(values, sort_keys=True, separators=(",", ":")))
    with _tm_lock:
        cached = _tm_cache.get(key)
        if cached is not None:
            _tm_cache.move_to_end(key)
    if cached is not None:
        token.raise_if_cancelled()
        return cached
    request_id = uuid.uuid4().hex
    inputs = {"PROTOCOL_VERSION": 1, "REQUEST_ID": request_id, "SEQUENCE": sequence,
              **{name.upper(): value for name, value in values.items()}}
    run = run_engine_tool(identity.executables["tm"], stdin=serialize_record(inputs),
                          cwd=identity.directory, timeout_seconds=timeout_seconds,
                          cancellation_token=token)
    fields = parse_record(run.stdout)
    if (fields.get("PROGRAM") != "primer3_seqtm" or fields.get("PROTOCOL_VERSION") != "1"
            or fields.get("ENGINE_VERSION") != identity.engine_version
            or fields.get("REQUEST_ID") != request_id):
        raise Primer3IncompleteError("结果不完整：Tm 结果版本／请求标识不符")
    if fields.get("STATUS") == "error":
        if "TM_CELSIUS" in fields:
            raise Primer3IncompleteError("结果不完整：Tm 错误结果含有效数值字段")
        raise Primer3EngineError("Primer3 Tm 计算失败: " + fields.get("ERROR", "未知错误")[:2000])
    if fields.get("STATUS") != "ok":
        raise Primer3IncompleteError("结果不完整：Tm 完成状态未知")
    expected_model = "nearest_neighbor" if len(sequence) <= conditions.max_nn_length else "long_sequence"
    if (integer(fields, "SEQUENCE_LENGTH") != len(sequence)
            or integer(fields, "MAX_NN_LENGTH") != conditions.max_nn_length
            or fields.get("MODEL") != expected_model
            or fields.get("TM_METHOD") != conditions.tm_method
            or fields.get("SALT_CORRECTIONS_METHOD") != conditions.salt_corrections_method
            or fields.get("BOUND_STATUS") not in {"available", "not_calculated"}):
        raise Primer3IncompleteError("结果不完整：Tm 模型／参数与请求不符")
    value = finite_number(fields, "TM_CELSIUS")
    if value <= -273.15 or value >= 1_000_000:
        raise Primer3IncompleteError("结果不完整：Tm 引擎返回错误哨兵或非物理值")
    provenance = {
        "schema_version": 1, "operation": "dna_tm", "engine": identity.provenance(),
        "conditions": values, "sequence_sha256": key[2], "sequence_length": len(sequence),
        "model": expected_model, "is_complete": True,
        "request_id": request_id, "independent_process_id": run.pid,
        "elapsed_seconds": run.elapsed_seconds,
    }
    result = TmComputation(value, provenance, expected_model)
    token.raise_if_cancelled()
    with _tm_lock:
        size = len(json.dumps(provenance, ensure_ascii=False).encode()) + len(repr(key).encode()) + 256
        _tm_cache_bytes -= _tm_cache_sizes.get(key, 0)
        _tm_cache[key] = result
        _tm_cache_sizes[key] = size
        _tm_cache_bytes += size
        while len(_tm_cache) > 512 or _tm_cache_bytes > 4_194_304:
            removed, _ = _tm_cache.popitem(last=False)
            _tm_cache_bytes -= _tm_cache_sizes.pop(removed)
    return result


def clear_tm_cache():
    global _tm_cache_bytes
    with _tm_lock:
        _tm_cache.clear()
        _tm_cache_sizes.clear()
        _tm_cache_bytes = 0


def structure_check(engine_config=None, cancellation_token=None) -> dict:
    """Real parameter-loading diagnostic, not a new user structure model."""
    token = cancellation_token or CancellationToken()
    identity = _ready(engine_config, token)
    run = run_engine_tool(identity.executables["structure"],
                          ["-a", "HAIRPIN", "-s1", "ACGTTGCAACGTTGCAACGT", "-r",
                           "-mv", "50", "-dv", "1.5", "-n", "0.6", "-d", "50",
                           "-t", "37", "-path", _parameter_path(identity)],
                          cwd=identity.directory, timeout_seconds=10,
                          cancellation_token=token, max_stdout_bytes=65_536)
    try:
        tm = float(run.stdout.strip())
        if not isfinite(tm):
            raise ValueError("non-finite")
    except ValueError as exc:
        raise Primer3IncompleteError("结果不完整：结构诊断未返回有限数值") from exc
    return {"hairpin_tm_celsius": tm, "engine": identity.provenance(),
            "independent_process_id": run.pid, "elapsed_seconds": run.elapsed_seconds}
