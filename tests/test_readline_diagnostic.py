"""Actual isolated diagnostic execution and fail-closed image inspection."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

from sproutgene.core import readline_diagnostic as diagnostic


def test_source_cli_proves_workloads_but_cannot_claim_frozen_package(tmp_path):
    output = tmp_path / "readline.json"
    process = subprocess.run(
        [sys.executable, "-m", "sproutgene.main", "--readline-check", str(output)],
        cwd=Path(__file__).resolve().parents[1], capture_output=True, text=True,
        timeout=30, env=dict(os.environ, QT_QPA_PLATFORM="offscreen", QT_API="pyside6"),
    )
    report = json.loads(output.read_text(encoding="utf-8"))
    assert process.returncode == 1
    assert report["frozen"] is False and report["passed"] is False
    assert report["workloads"] == {"science": True, "html_import": True}
    assert report["no_qapplication_created"] is True
    assert report["unexpected_ui_modules"] == []
    assert report["forbidden_import_attempts"] == []
    assert report["readline_python_modules"] == []
    assert report["readline_library_images"] == []
    assert report["scan_errors"] == []
    assert set(report["module_paths"]) == set(diagnostic.REQUIRED_MODULES)


def test_image_scan_failure_cannot_report_readline_free(monkeypatch, tmp_path):
    output = tmp_path / "scan_failure.json"
    original_meta = tuple(sys.meta_path)
    def fail():
        raise OSError("dyld query unavailable")
    monkeypatch.setattr(diagnostic, "loaded_images", fail)
    assert diagnostic.readline_check(output) == 1
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["passed"] is False
    assert report["loaded_images_checked"] is False
    assert report["scan_errors"] == ["OSError: dyld query unavailable"]
    assert tuple(sys.meta_path) == original_meta


def test_scientific_import_attempt_is_recorded_and_blocker_restored(monkeypatch, tmp_path):
    from sproutgene.core import primer3_diagnostic
    output = tmp_path / "forbidden_import.json"
    original_meta = tuple(sys.meta_path)
    # Pytest may have loaded its own interactive helper already. Exercise a
    # fresh import, rather than Python's legitimate sys.modules cache return.
    monkeypatch.delitem(sys.modules, "readline", raising=False)
    def attempt(path):
        __import__("readline")
    monkeypatch.setattr(primer3_diagnostic, "runtime_check", attempt)
    assert diagnostic.readline_check(output) == 1
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["passed"] is False
    assert report["forbidden_import_attempts"] == ["readline"]
    assert report["workloads"]["science"] is False
    assert report["scan_errors"]
    assert tuple(sys.meta_path) == original_meta
