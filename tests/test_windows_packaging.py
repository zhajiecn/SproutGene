"""The Windows candidate must fail closed on incomplete or host-provided evidence."""

import pytest

from scripts.validate_windows_bundle import validate_report, verify_layout


def test_reject_missing_files(tmp_path):
    with pytest.raises(RuntimeError, match="sanger_scores.dll"):
        verify_layout(tmp_path)


@pytest.mark.parametrize("code,passed,frozen", [(1, True, True), (0, False, True), (0, True, False)])
def test_require_successful_frozen_report(tmp_path, code, passed, frozen):
    with pytest.raises(RuntimeError):
        validate_report("html-import", code, {"passed": passed, "frozen": frozen}, tmp_path)


def test_reject_external_qt_or_wrong_platform(tmp_path):
    folder = tmp_path / "SproutGene"
    qt = folder / "_internal/platforms/qwindows.dll"
    report = dict(passed=True, frozen=True, platform="windows", qt_loaded_images=[str(qt)])
    validate_report("qt-binding", 0, report, folder)
    with pytest.raises(RuntimeError, match="External"):
        validate_report("qt-binding", 0, dict(report, qt_loaded_images=[str(qt), str(tmp_path / "Qt6Core.dll")]), folder)
    with pytest.raises(RuntimeError, match="platform"):
        validate_report("qt-binding", 0, dict(report, platform="offscreen"), folder)


def test_require_runtime_inventory_and_bundled_engine(tmp_path):
    report = dict(passed=True, frozen=True, parent_loaded_images=[],
                  engine_probe={"directory": str(tmp_path / "external")})
    with pytest.raises(RuntimeError, match="inventory"):
        validate_report("runtime", 0, report, tmp_path)
    with pytest.raises(RuntimeError, match="runtime source"):
        validate_report("runtime", 0, dict(report, parent_loaded_images=["kernel32.dll"]), tmp_path)
