"""Check the actual library used by the extracted app in a fresh process."""
from array import array
import json
from pathlib import Path
import sys
from types import SimpleNamespace


def native_check(output):
    report = {"passed": False, "frozen": bool(getattr(sys, "frozen", False)), "codes": []}
    try:
        from sproutgene.core.sanger_native_scores import advance, load_kernel
        from sproutgene.platform.windows_modules import loaded_images

        dll = Path(load_kernel()._name).resolve(strict=True)
        report["library"] = str(dll)
        if not any(Path(name).resolve() == dll for name in loaded_images()):
            raise RuntimeError("Library not found in process")
        params = SimpleNamespace(match=2, mismatch=-1, ambiguous=-2, gap_open=-4, gap_extend=-1)
        for code in ("f", "d"):
            previous = [array(code, [0] * 4) for _ in range(3)]
            current = [array(code, [0] * 4) for _ in range(3)]
            advance(code, b"ACN", "A", 1, 4, previous, current, params)
            if [list(row) for row in current] != [[0, 2, -1, -2], [0, -1, -1, -1], [0, -1, -2, -3]]:
                raise RuntimeError("Unexpected scores for " + code)
            report["codes"].append(code)
        report["passed"] = True
    except Exception as exc:
        report["error"] = type(exc).__name__ + ": " + str(exc)
    Path(output).write_text(json.dumps(report, ensure_ascii=False), encoding="utf-8")
    return 0 if report["passed"] else 1
