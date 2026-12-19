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
