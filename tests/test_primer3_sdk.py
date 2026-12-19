"""Real CLI SDK compatibility and GUI-independent imports."""
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("case_id,opt", [("sdk_default", 20), ("sdk_opt23", 23)])
def test_sdk_fields_match_frozen_binding_results(case_id, opt):
    import sproutgene as sg
    cases = json.loads((ROOT / "tests/fixtures/primer3_cli/design_baseline.json").read_text(encoding="utf-8"))["cases"]
    case = next(item for item in cases if item["request"]["id"] == case_id)
    expected = case["original_binding_observation"]["value"]
    pairs = sg.design_primers(case["request"]["seq_args"]["SEQUENCE_TEMPLATE"], primer_opt_size=opt)
    assert len(pairs) == expected["PRIMER_PAIR_NUM_RETURNED"]
    for i, pair in enumerate(pairs):
        assert pair.forward_seq == expected[f"PRIMER_LEFT_{i}_SEQUENCE"]
        assert pair.reverse_seq == expected[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        assert pair.product_size == expected[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]
        for attribute, key in (("forward_tm", f"PRIMER_LEFT_{i}_TM"),
                               ("reverse_tm", f"PRIMER_RIGHT_{i}_TM"),
                               ("forward_gc", f"PRIMER_LEFT_{i}_GC_PERCENT"),
                               ("reverse_gc", f"PRIMER_RIGHT_{i}_GC_PERCENT"),
                               ("penalty", f"PRIMER_PAIR_{i}_PENALTY")):
            assert getattr(pair, attribute) == pytest.approx(expected[key], abs=1e-8)
        assert pair.provenance["profile"] == "sdk"
        assert pair.provenance["is_complete"] is True


def test_core_import_is_lazy_and_sdk_needs_no_qt_or_binding():
    code = """
import sys
import sproutgene as sg
assert 'pydna' not in sys.modules and 'numpy' not in sys.modules
import typing
assert typing.get_type_hints(sg.digest_plasmid)['return'] == list[sg.Fragment]
from sproutgene.core.thermodynamics import calculate_tm
assert calculate_tm('ATGCGTACGTTACGATCGTA').is_available
assert not any(n.startswith(('PySide6', 'PyQt6', 'primer3')) for n in sys.modules)
assert all(name in dir(sg) for name in sg.__all__)
from sproutgene import PrimerPair, design_primers
assert PrimerPair is sg.PrimerPair and design_primers is sg.design_primers
assert not any(n.startswith(('PySide6', 'PyQt6', 'primer3')) for n in sys.modules)
"""
    result = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=15)
    assert result.returncode == 0, result.stderr


def test_provenance_does_not_change_existing_scientific_pair_equality():
    from sproutgene import PrimerPair
    values = ("ACGT", "TGCA", 60., 61., 50., 50., 100, 1.)
    assert PrimerPair(*values, provenance={"request_id": "first"}) == PrimerPair(
        *values, provenance={"request_id": "second"})
