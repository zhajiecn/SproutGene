"""The same diagnostic command is run against the frozen .app at acceptance."""
import json
import subprocess
import sys
import math


def test_runtime_check_uses_real_independent_design_tm_and_structure(tmp_path):
    path = tmp_path / 'runtime.json'
    result = subprocess.run([sys.executable, '-m', 'sproutgene.main', '--runtime-check', str(path)],
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    report = json.loads(path.read_text(encoding="utf-8"))
    assert report['passed'] and report['primer3_tm_available']
    assert math.isfinite(report['tm_celsius']) and math.isfinite(report['hairpin_tm_celsius'])

    assert report['mechanism'] == 'standalone_primer3_cli'
    assert report['design_candidate_count'] > 0
    assert report['primer3_python_modules'] == []
    assert report['primer3_parent_library_images'] == []
    assert all(pid != report['parent_pid'] for pid in report['independent_process_ids'])
