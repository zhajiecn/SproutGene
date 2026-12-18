#!/usr/bin/env python3
"""Exercise the actual standalone engine without importing the host or bindings.

SPDX-License-Identifier: GPL-3.0-or-later
This checks protocol protection and branch behavior, not experimental truth.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import time

FIELDS = {
    "PROTOCOL_VERSION": "1", "REQUEST_ID": "standalone-check",
    "SEQUENCE": "ACGTTGCAACGTTGCAACGT", "MV_CONC": "50", "DV_CONC": "1.5",
    "DNTP_CONC": "0.6", "DNA_CONC": "50", "DMSO_CONC": "0", "DMSO_FACT": "0.6",
    "FORMAMIDE_CONC": "0", "ANNEALING_TEMP_C": "-10", "MAX_NN_LENGTH": "60",
    "TM_METHOD": "santalucia", "SALT_CORRECTIONS_METHOD": "santalucia",
}

def encode(fields):
    return "".join(f"{k}={v}\n" for k, v in fields.items()) + "=\n"

def parse(text):
    records, record = [], {}
    for line in text.splitlines():
        if line == "=":
            records.append(record); record = {}; continue
        assert "=" in line, "missing key/value separator"
        key, value = line.split("=", 1)
        assert key not in record, "duplicate output field"
        record[key] = value
    assert not record, "unterminated output"
    return records

def validate(runtime: Path):
    executable = runtime / "bin/primer3_seqtm"
    cases = []
    def check(name, text=None, *, args=(), exit_code=0, statuses=("ok",), assertion=None):
        start = time.monotonic()
        result = subprocess.run([str(executable), *args], input=text,
            text=True, capture_output=True, timeout=10)
        passed, error = True, None
        try:
            assert result.returncode == exit_code, f"exit {result.returncode}"
            records = parse(result.stdout)
            if statuses is not None:
                assert [r.get("STATUS") for r in records] == list(statuses)
                for record in records:
                    assert record["PROTOCOL_VERSION"] == "1"
                    assert record["ENGINE_VERSION"] == "2.6.1+sgcli1"
                    if record["STATUS"] == "ok":
                        assert math.isfinite(float(record["TM_CELSIUS"]))
                        assert float(record["TM_CELSIUS"]) != -999999.9999
                    else:
                        assert "TM_CELSIUS" not in record
                        assert record.get("ERROR") and record.get("ERROR_CODE")
            if assertion:
                assertion(records)
        except Exception as exc:
            passed, error = False, str(exc)
        cases.append({"id": name, "passed": passed, "error": error,
            "exit_code": result.returncode, "elapsed_seconds": time.monotonic() - start,
            "stdout": result.stdout, "stderr": result.stderr,
            "input_sha256": hashlib.sha256((text or "").encode()).hexdigest()})
    def equal(actual, expected):
        assert actual == expected, f"{actual!r} != {expected!r}"
    for argument in ("--about", "--capabilities"):
        check(argument, args=(argument,), statuses=None,
            assertion=lambda r: equal((len(r), r[0]["CAPABILITIES"]), (1, "seqtm_v1")))
    check("default", encode(FIELDS))
    for length in (2, 18, 19, 20, 22, 36, 37, 59, 60, 61, 80, 15000):
        f = {**FIELDS, "SEQUENCE": ("ACGTTGCA" * (length // 8 + 1))[:length]}
        expected_model = "nearest_neighbor" if length <= 60 else "long_sequence"
        check(f"length_{length}", encode(f),
            assertion=lambda r, n=length, m=expected_model: equal(
                (int(r[0]["SEQUENCE_LENGTH"]), r[0]["MODEL"]), (n, m)))
    for tm in ("breslauer", "santalucia"):
        for salt in ("schildkraut", "santalucia", "owczarzy"):
            check(f"method_{tm}_{salt}", encode({**FIELDS, "TM_METHOD": tm,
                "SALT_CORRECTIONS_METHOD": salt}))
    check("additives_together", encode({**FIELDS, "DMSO_CONC": "5", "DMSO_FACT": "0.7",
        "FORMAMIDE_CONC": "0.5", "ANNEALING_TEMP_C": "37"}))
    check("custom_threshold", encode({**FIELDS, "MAX_NN_LENGTH": "15"}),
        assertion=lambda r: equal(r[0]["MODEL"], "long_sequence"))
    for key in FIELDS:
        f = dict(FIELDS); f.pop(key)
        check(f"missing_{key}", encode(f), statuses=("error",))
        check(f"duplicate_{key}", encode(FIELDS)[:-2] + f"{key}={FIELDS[key]}\n=\n",
            statuses=("error",))
    for key in ("MV_CONC", "DV_CONC", "DNTP_CONC", "DNA_CONC", "DMSO_CONC", "DMSO_FACT", "FORMAMIDE_CONC"):
        for value in ("-1", "nan", "inf", "1junk"):
            check(f"invalid_{key}_{value}", encode({**FIELDS, key: value}), statuses=("error",))
    for key, values in {
        "PROTOCOL_VERSION": ("2", ""), "REQUEST_ID": ("", "evil=key", "x" * 129, "中文"),
        "SEQUENCE": ("", "A", "ANCG", "AC GT"), "ANNEALING_TEMP_C": ("nan", "inf"),
        "MAX_NN_LENGTH": ("1", "2.0", "2147483648", " 60"),
        "TM_METHOD": ("unknown", "SANTALUCIA"), "SALT_CORRECTIONS_METHOD": ("unknown",),
    }.items():
        for index, value in enumerate(values):
            check(f"invalid_{key}_{index}", encode({**FIELDS, key: value}), statuses=("error",))
    check("unknown_field", encode({**FIELDS, "UNKNOWN": "1"}), statuses=("error",))
    check("NUL", encode(FIELDS).replace("SEQUENCE=", "SEQUENCE=\x00"), statuses=("error",))
    check("unterminated", encode(FIELDS)[:-2], exit_code=2, statuses=("error",))
    check("argument_misuse", args=("--unknown",), exit_code=2, statuses=None)
    check("oversized_line", encode({**FIELDS, "SEQUENCE": "A" * (1048576 + 513)}), statuses=("error",))
    check("too_many_lines", encode(FIELDS)[:-2] + "UNKNOWN=1\n" * 40 + "=\n", statuses=("error",))
    first = {**FIELDS, "MAX_NN_LENGTH": "15", "REQUEST_ID": "one"}
    second = {**FIELDS, "REQUEST_ID": "two"}
    check("records_no_parameter_carry", encode(first) + encode(second), statuses=("ok", "ok"),
        assertion=lambda r: equal([(x["REQUEST_ID"], x["MODEL"]) for x in r],
                                 [("one", "long_sequence"), ("two", "nearest_neighbor")]))
    invalid = {**FIELDS, "TM_METHOD": "unknown", "REQUEST_ID": "bad"}
    check("error_does_not_poison_next", encode(invalid) + encode(second), statuses=("error", "ok"))
    return {"schema_version": 1, "scope": "real standalone CLI, protocol/resource/branch checks; not experimental truth",
        "runtime": str(runtime), "cases": cases, "passed": all(c["passed"] for c in cases),
        "count": len(cases), "failed": [c["id"] for c in cases if not c["passed"]]}

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runtime-dir", type=Path, required=True)
    p.add_argument("--report", type=Path, required=True)
    args = p.parse_args()
    report = validate(args.runtime_dir.resolve())
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({k: report[k] for k in ("passed", "count", "failed")}, ensure_ascii=False))
    raise SystemExit(0 if report["passed"] else 1)
