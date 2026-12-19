"""Cross-platform checks of the native kernels and CLI location handling."""
from array import array
from pathlib import Path
import shutil
from types import SimpleNamespace

import pytest

from sproutgene.core.primer3_engine import EngineConfig, bundled_engine_config, probe_engine
from sproutgene.core.primer3_service import structure_check
from sproutgene.core.sanger_native_scores import advance


@pytest.mark.parametrize("code", ["f", "d"])
def test_native_recurrence(code):
    params = SimpleNamespace(match=2, mismatch=-1, ambiguous=-2, gap_open=-4, gap_extend=-1)
    previous = [array(code, [0, 0, 0, 0]) for _ in range(3)]
    current = [array(code, [0, 0, 0, 0]) for _ in range(3)]
    advance(code, b"ACN", "A", 1, 4, previous, current, params)
    assert list(current[0]) == [0, 2, -1, -2]
    assert list(current[1]) == [0, -1, -1, -1]
    assert list(current[2]) == [0, -1, -2, -3]


def test_unicode_engine_copy(tmp_path):
    original = Path(bundled_engine_config().directory)
    target = tmp_path / "程序 路径 α"
    shutil.copytree(original, target)
    config = EngineConfig(target)
    assert probe_engine(config)["passed"]
    assert structure_check(config)["hairpin_tm_celsius"] == pytest.approx(
        structure_check()["hairpin_tm_celsius"], abs=1e-8)


@pytest.mark.parametrize("name,size", [("sdk_default", 20), ("sdk_opt23", 23)])
def test_fixed_coordinates_and_scores(name, size, tmp_path):
    import hashlib
    import json
    from sproutgene.core.primer3_service import build_design_request, design

    cases = json.loads(Path("tests/fixtures/primer3_cli/design_baseline.json").read_text(encoding="utf-8"))
    case = next(c for c in cases["cases"] if c["request"]["id"] == name)
    expected = case["original_binding_observation"]["value"]
    request = build_design_request(case["request"]["seq_args"]["SEQUENCE_TEMPLATE"],
                                   profile="sdk", primer_opt_size=size)
    target = tmp_path / "本地 引擎"
    shutil.copytree(bundled_engine_config().directory, target)
    measured = design(request, EngineConfig(target))
    result = measured.raw
    assert result["PRIMER_PAIR_NUM_RETURNED"] == expected["PRIMER_PAIR_NUM_RETURNED"]
    errors = {}
    for index in range(expected["PRIMER_PAIR_NUM_RETURNED"]):
        pair = f"PRIMER_PAIR_{index}"
        assert result[pair + "_PRODUCT_SIZE"] == expected[pair + "_PRODUCT_SIZE"]
        numeric = [pair + "_PENALTY"]
        for side in ("LEFT", "RIGHT"):
            key = f"PRIMER_{side}_{index}"
            assert result[key] == expected[key]
            assert result[key + "_SEQUENCE"] == expected[key + "_SEQUENCE"]
            numeric.extend([key + "_TM", key + "_GC_PERCENT"])
        for key in numeric:
            errors[key] = abs(result[key] - expected[key])
            assert errors[key] <= 1e-8, (name, key, errors[key])
    worst = max(errors, key=errors.get)
    print(name, "max abs delta", worst, errors[worst], "fields", len(errors))
    fingerprint = hashlib.sha256(json.dumps(case["request"], sort_keys=True).encode()).hexdigest()
    engine = measured.provenance["engine"]
    print("PARITY_JSON", json.dumps({
        "case": name, "input_sha256": fingerprint, "build_id": engine["build_id"],
        "parameter_sha256": engine["parameter_sha256"], "values": {k: result[k] for k in errors}
    }, sort_keys=True))
