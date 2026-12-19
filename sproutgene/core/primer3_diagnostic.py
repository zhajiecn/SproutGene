"""Preference-free checks of independent scientific processes and host isolation."""
from __future__ import annotations

import ctypes
import json
import math
import os
from pathlib import Path
import random
import sys

from sproutgene.core.primer3_engine import bundled_engine_config, probe_engine
from sproutgene.core.primer3_service import build_design_request, design, structure_check


def loaded_images() -> list[str]:
    if sys.platform == "win32":
        from sproutgene.platform.windows_modules import loaded_images as windows_images
        return windows_images()
    if sys.platform != "darwin":
        return []
    dyld = ctypes.CDLL(None)
    dyld._dyld_image_count.restype = ctypes.c_uint32
    dyld._dyld_get_image_name.argtypes = [ctypes.c_uint32]
    dyld._dyld_get_image_name.restype = ctypes.c_char_p
    return [dyld._dyld_get_image_name(i).decode() for i in range(dyld._dyld_image_count())]


def runtime_check(output_path) -> int:
    from sproutgene.core.thermodynamics import calculate_tm
    report = {"mechanism": "standalone_primer3_cli", "passed": False,
              "no_settings_or_recovery_used": True, "parent_pid": os.getpid(),
              "frozen": bool(getattr(sys, "frozen", False))}
    try:
        config = bundled_engine_config()
        probe = probe_engine(config)
        estimate = calculate_tm("ACGTTGCAACGTTGCAACGT", engine_config=config)
        hairpin = structure_check(config)
        rng = random.Random(216)
        template = "".join(rng.choice("ACGT") for _ in range(1200))
        result = design(build_design_request(template), config)
        child_pids = [*probe["independent_process_ids"],
                      hairpin["independent_process_id"], result.provenance["independent_process_id"]]
        if estimate.provenance:
            child_pids.append(estimate.provenance["independent_process_id"])
        bindings = [name for name in sys.modules if name == "primer3" or name.startswith("primer3.")]
        images = loaded_images()
        forbidden = [path for path in images if any(word in path.replace("\\", "/").lower() for word in
                     ("libprimer3", "/primer3/", "primer3.bindings"))]
        report.update(primer3_tm_available=estimate.is_available, tm_celsius=estimate.value_celsius,
                      tm_error=estimate.reason, tm_provenance=estimate.provenance,
                      hairpin_tm_celsius=hairpin["hairpin_tm_celsius"],
                      design_candidate_count=result.raw["PRIMER_PAIR_NUM_RETURNED"],
                      design_provenance=result.provenance, engine_probe=probe,
                      independent_process_ids=child_pids, primer3_python_modules=bindings,
                      parent_loaded_images=images, primer3_parent_library_images=forbidden)
        report["passed"] = (estimate.is_available and math.isfinite(hairpin["hairpin_tm_celsius"])
                            and result.raw["PRIMER_PAIR_NUM_RETURNED"] > 0
                            and not bindings and not forbidden
                            and all(pid != os.getpid() for pid in child_pids))
    except Exception as exc:
        report["error"] = type(exc).__name__ + ": " + str(exc)
    Path(output_path).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0 if report["passed"] else 1
