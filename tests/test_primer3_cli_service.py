"""Independent text protocol and bounded-process failure paths."""
from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path
import sys
from threading import Thread
import time

import pytest

from sproutgene.core.primer3_engine import (
    EngineConfig, Primer3EngineError, Primer3IncompleteError, inspect_engine, run_engine_tool,
)
from sproutgene.core.external_tools import ToolTimeoutError
from sproutgene.core.primer3_protocol import (
    build_design_request, parse_design, parse_record, serialize_record,
)
from sproutgene.core.tasks import CancellationToken, TaskCancelled


def program(tmp_path, body):
    path = tmp_path / "fake.py"
    path.write_text(body, encoding="utf-8")
    return path


@pytest.mark.parametrize("output", ["", "STATUS=ok\n", "STATUS=ok\nSTATUS=ok\n=\n",
                                    "STATUS=ok\n=\nSTATUS=ok\n=\n", "not a record\n=\n"])
def test_incomplete_or_duplicate_output_never_becomes_zero_candidates(output):
    with pytest.raises(Primer3IncompleteError):
        parse_record(output)


def test_protocol_preserves_values_and_rejects_injection():
    payload = serialize_record({"REQUEST_ID": "r1", "SALT": 0.12345678912345678})
    assert parse_record(payload)["SALT"] == "0.12345678912345678"
    with pytest.raises(ValueError):
        serialize_record({"REQUEST_ID": "r1\nPRIMER_NUM_RETURN=999999"})
    with pytest.raises(ValueError):
        build_design_request("ATGC\nPRIMER_NUM_RETURN=1")


def test_profiles_keep_existing_sdk_and_ui_lengths():
    gui = build_design_request("ATGC" * 30, profile="gui")
    sdk = build_design_request("ATGC" * 30, profile="sdk")
    assert (gui.parameters["PRIMER_MIN_SIZE"], gui.parameters["PRIMER_MAX_SIZE"]) == (18, 25)
    assert (sdk.parameters["PRIMER_MIN_SIZE"], sdk.parameters["PRIMER_MAX_SIZE"]) == (18, 25)
    custom = build_design_request("ATGC" * 30, profile="sdk", primer_opt_size=23)
    assert (custom.parameters["PRIMER_MIN_SIZE"], custom.parameters["PRIMER_MAX_SIZE"]) == (21, 28)


def valid_design(request):
    # Reverse binding is checked independently at the far right, not by index 0.
    return serialize_record({
        "SEQUENCE_ID": request.request_id, "PRIMER_PAIR_NUM_RETURNED": 1,
        "PRIMER_LEFT_NUM_RETURNED": 1, "PRIMER_RIGHT_NUM_RETURNED": 1,
        "PRIMER_LEFT_0": "0,4", "PRIMER_RIGHT_0": "7,4",
        "PRIMER_LEFT_0_SEQUENCE": "ACGT", "PRIMER_RIGHT_0_SEQUENCE": "GGTT",
        "PRIMER_LEFT_0_TM": 60.0, "PRIMER_RIGHT_0_TM": 61.0,
        "PRIMER_LEFT_0_GC_PERCENT": 50.0, "PRIMER_RIGHT_0_GC_PERCENT": 50.0,
        "PRIMER_PAIR_0_PRODUCT_SIZE": 8, "PRIMER_PAIR_0_PENALTY": 1.0,
    })


def test_reverse_coordinate_and_product_validation():
    request = build_design_request("ACGTAACC")
    result = parse_design(valid_design(request), request)
    assert result["PRIMER_RIGHT_0"] == [7, 4]
    assert result["PRIMER_PAIR_0_PRODUCT_SIZE"] == 8
    for old, new in (("7,4", "3,4"), ("PRODUCT_SIZE=8", "PRODUCT_SIZE=7"),
                     ("SEQUENCE=GGTT", "SEQUENCE=AACC"), ("TM=61", "TM=nan")):
        with pytest.raises(Primer3IncompleteError):
            parse_design(valid_design(request).replace(old, new), request)


def test_normal_no_candidate_and_error_are_distinct():
    request = build_design_request("ATGC" * 30)
    output = serialize_record({"SEQUENCE_ID": request.request_id, "PRIMER_PAIR_NUM_RETURNED": 0,
                               "PRIMER_LEFT_NUM_RETURNED": 0, "PRIMER_RIGHT_NUM_RETURNED": 0,
                               "PRIMER_PAIR_EXPLAIN": "considered 0, ok 0"})
    assert parse_design(output, request)["PRIMER_PAIR_NUM_RETURNED"] == 0
    with pytest.raises(Primer3EngineError, match="参数"):
        parse_design(output.replace("PRIMER_PAIR_NUM_RETURNED=0", "PRIMER_ERROR=bad input"), request)
    with pytest.raises(Primer3IncompleteError):
        parse_design(output, replace(request, request_id="different"))


def test_runner_drains_both_streams_and_accepts_spaced_paths(tmp_path):
    folder = tmp_path / "空格 路径"
    folder.mkdir()
    script = program(folder, "import sys\ndata=sys.stdin.read()\nsys.stderr.write('notice')\nprint(data.upper(),end='')")
    result = run_engine_tool(sys.executable, [script], stdin="acgt\n", cwd=folder)
    # The child writes to a text stream, which uses the platform line ending.
    assert result.stdout == "ACGT" + os.linesep
    assert result.stderr == "notice"
    assert result.pid != os.getpid()


@pytest.mark.parametrize("stream", ["stdout", "stderr"])
def test_runner_bounds_live_output(tmp_path, stream):
    script = program(tmp_path, f"import sys,time\nsys.{stream}.write('x'*100000)\nsys.{stream}.flush()\ntime.sleep(10)")
    started = time.monotonic()
    with pytest.raises(Primer3IncompleteError, match="输出上限"):
        run_engine_tool(sys.executable, [script], max_stdout_bytes=1024, max_stderr_bytes=1024)
    assert time.monotonic() - started < 3


def test_cancel_is_real_and_pre_cancel_does_not_launch(tmp_path):
    marker = tmp_path / "pid"
    script = program(tmp_path, f"import os,time\nfrom pathlib import Path\nPath({str(marker)!r}).write_text(str(os.getpid()))\ntime.sleep(60)")
    token = CancellationToken()
    thread = Thread(target=lambda: (time.sleep(0.1), token.cancel()))
    thread.start()
    started = time.monotonic()
    with pytest.raises(TaskCancelled):
        run_engine_tool(sys.executable, [script], cancellation_token=token)
    thread.join()
    assert time.monotonic() - started < 3
    if os.name != "nt":
        with pytest.raises(ProcessLookupError):
            os.kill(int(marker.read_text()), 0)
    marker.unlink()
    with pytest.raises(TaskCancelled):
        run_engine_tool(sys.executable, [script], cancellation_token=token)
    assert not marker.exists()


def test_timeout_exit_encoding_and_input_limit_are_not_zero_results(tmp_path):
    script = program(tmp_path, "import time\ntime.sleep(10)")
    with pytest.raises(ToolTimeoutError):
        run_engine_tool(sys.executable, [script], timeout_seconds=0.1)
    script.write_text("import sys\nsys.exit(7)")
    with pytest.raises(Primer3IncompleteError, match="退出码 7"):
        run_engine_tool(sys.executable, [script])
    script.write_text("import sys\nsys.stdout.buffer.write(b'\\xff')")
    with pytest.raises(Primer3IncompleteError, match="编码"):
        run_engine_tool(sys.executable, [script])
    with pytest.raises(Primer3IncompleteError, match="输入"):
        run_engine_tool(sys.executable, [script], stdin="x" * 100, max_input_bytes=10)


@pytest.mark.parametrize("restore_mtime", [False, True])
def test_manifest_damage_unknown_versions_and_missing_tool_are_controlled(tmp_path, restore_mtime):
    with pytest.raises(Primer3EngineError):
        inspect_engine(EngineConfig(tmp_path))
    manifest = tmp_path / "engine_manifest.json"
    manifest.write_text(json.dumps({"schema_version": 99}))
    with pytest.raises(Primer3EngineError, match="版本"):
        inspect_engine(EngineConfig(tmp_path))
    tool = tmp_path / "bin/core"
    tool.parent.mkdir()
    tool.write_text("original")
    tool.chmod(0o755)
    parameter = tmp_path / "primer3_config/test"
    parameter.parent.mkdir()
    parameter.write_text("table")
    rows = [{"path": path.relative_to(tmp_path).as_posix(),
             "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
             "size_bytes": path.stat().st_size} for path in (tool, parameter)]
    digest = hashlib.sha256(f"test\t{rows[1]['sha256']}\n".encode()).hexdigest()
    payload = {"schema_version": 1, "protocol_version": 1, "engine_version": "test",
               "upstream_version": "test", "build_id": "test", "files": rows,
               "parameter_sha256": digest,
               "executables": dict.fromkeys(("design", "tm", "structure"), "bin/core")}
    manifest.write_text(json.dumps(payload))
    assert inspect_engine(EngineConfig(tmp_path)).parameter_sha256 == digest
    previous = tool.stat()
    tool.write_text("tampered")  # same length: exercise digest rather than size validation
    if restore_mtime:
        os.utime(tool, ns=(previous.st_atime_ns, previous.st_mtime_ns))
        assert tool.stat().st_mtime_ns == previous.st_mtime_ns
    with pytest.raises(Primer3EngineError, match="摘要不符"):
        inspect_engine(EngineConfig(tmp_path))


def test_traversal_manifest_rejected(tmp_path):
    manifest = tmp_path / "engine_manifest.json"
    manifest.write_text(json.dumps({"schema_version": 1, "protocol_version": 1,
                                    "files": [{"path": "../elsewhere", "sha256": "0" * 64}]}))
    with pytest.raises(Primer3EngineError, match="路径"):
        inspect_engine(EngineConfig(tmp_path))


def test_bundled_engine_ignores_sdk_environment_override(monkeypatch):
    from sproutgene.core.primer3_engine import bundled_engine_config, default_engine_config
    monkeypatch.setenv("SPROUTGENE_PRIMER3_ENGINE", "/a/custom/sdk-engine")
    assert default_engine_config().directory == "/a/custom/sdk-engine"
    assert Path(bundled_engine_config().directory).parts[-3:] == (
        "third_party", "primer3_engine", "runtime"
    )


@pytest.mark.skipif(os.name == "nt", reason="POSIX process-group cleanup")
def test_parent_exit_does_not_leave_descendant_holding_output_pipe(tmp_path):
    marker = tmp_path / "descendant_pid"
    script = program(tmp_path, "import os,signal,time\nfrom pathlib import Path\n"
                     "pid=os.fork()\nif pid:\n time.sleep(.1)\n os._exit(0)\n"
                     "signal.signal(signal.SIGTERM, signal.SIG_IGN)\n"
                     f"Path({str(marker)!r}).write_text(str(os.getpid()))\ntime.sleep(60)\n")
    with pytest.raises(Primer3IncompleteError, match="输入输出"):
        run_engine_tool(sys.executable, [script])
    child_pid = int(marker.read_text())
    deadline = time.monotonic() + 1
    while time.monotonic() < deadline:
        try:
            os.kill(child_pid, 0)
        except ProcessLookupError:
            break
        time.sleep(.01)
    else:
        pytest.fail("descendant survived process-group cleanup")


@pytest.mark.parametrize("limits", [{"timeout_seconds": float("nan")},
                                     {"timeout_seconds": float("inf")},
                                     {"max_stdout_bytes": 1.5}, {"max_stderr_bytes": True}])
def test_invalid_task_limits_cannot_disable_timeout_or_crash_reader(tmp_path, limits):
    marker = tmp_path / "launched"
    script = program(tmp_path, f"from pathlib import Path\nPath({str(marker)!r}).touch()")
    with pytest.raises(ValueError):
        run_engine_tool(sys.executable, [script], **limits)
    assert not marker.exists()


def test_manifest_resource_and_noncanonical_path_guards(tmp_path):
    manifest = tmp_path / "engine_manifest.json"
    manifest.write_bytes(b"x" * 2_000_001)
    with pytest.raises(Primer3EngineError, match="过大"):
        inspect_engine(EngineConfig(tmp_path))
    manifest.write_text(json.dumps({"schema_version": 1, "protocol_version": 1,
        "files": [{"path": "bin//core", "sha256": "0" * 64, "size_bytes": 1}]}))
    with pytest.raises(Primer3EngineError, match="路径"):
        inspect_engine(EngineConfig(tmp_path))
    large = tmp_path / "large"
    with large.open("wb") as handle:
        handle.truncate(16_777_217)
    manifest.write_text(json.dumps({"schema_version": 1, "protocol_version": 1,
        "files": [{"path": "large", "sha256": "0" * 64, "size_bytes": large.stat().st_size}]}))
    with pytest.raises(Primer3EngineError, match="资源上限"):
        inspect_engine(EngineConfig(tmp_path))


def test_flank_boundaries_are_checked_again_after_design():
    request = build_design_request("A" * 100, product_min=50, product_max=100, target=(20, 60))
    assert request.parameters["SEQUENCE_PRIMER_PAIR_OK_REGION_LIST"] == "0,20,80,20"
    response = (valid_design(request).replace("0,4", "0,20").replace("7,4", "99,20")
                .replace("ACGT", "A"*20).replace("GGTT", "T"*20)
                .replace("PRODUCT_SIZE=8", "PRODUCT_SIZE=100"))
    assert parse_design(response, request)["PRIMER_PAIR_0_PRODUCT_SIZE"] == 100
    for side, start, base in (("LEFT", 0, "A"), ("RIGHT", 99, "T")):
        overlap = response.replace(f"PRIMER_{side}_0={start},20", f"PRIMER_{side}_0={start},21")
        with pytest.raises(Primer3IncompleteError, match="外侧"):
            parse_design(overlap.replace(base*20, base*21), request)
