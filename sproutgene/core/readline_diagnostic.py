"""Preference-free proof that scientific/import paths need no Readline runtime."""
from __future__ import annotations

import ctypes
import importlib.abc
import importlib.util
import json
from pathlib import Path
import sys
import tempfile


FORBIDDEN_ROOTS = frozenset({"readline", "gnureadline"})
REQUIRED_MODULES = (
    "sproutgene.core.readline_diagnostic", "sproutgene.core.primer3_diagnostic",
    "sproutgene.core.html_import_diagnostic", "sproutgene.core.html_text",
    "sproutgene.io", "sproutgene._vendor.snapgene_reader",
    "sproutgene._vendor.snapgene_reader.snapgene_reader",
    "sproutgene._vendor.snapgene_reader.version",
)


def loaded_images():
    if sys.platform == "win32":
        from sproutgene.platform.windows_modules import loaded_images as windows_images
        return windows_images()
    if sys.platform != "darwin":
        raise RuntimeError("The frozen Readline check currently targets macOS")
    dyld = ctypes.CDLL(None)
    dyld._dyld_image_count.restype = ctypes.c_uint32
    dyld._dyld_get_image_name.argtypes = [ctypes.c_uint32]
    dyld._dyld_get_image_name.restype = ctypes.c_char_p
    images = []
    for index in range(dyld._dyld_image_count()):
        raw = dyld._dyld_get_image_name(index)
        if not raw:
            raise RuntimeError("Unreadable dyld image at index " + str(index))
        images.append(raw.decode("utf-8", errors="strict"))
    return images


def readline_check(output_path):
    report = {
        "mechanism": "no_readline_scientific_and_html_import",
        "passed": False, "frozen": bool(getattr(sys, "frozen", False)),
        "no_settings_or_recovery_used": True,
        "no_qapplication_created": False, "python_specs_checked": False,
        "loaded_images_checked": False, "readline_specs": {},
        "readline_python_modules": [], "readline_library_images": [],
        "forbidden_import_attempts": [], "scan_errors": [],
        "workloads": {"science": False, "html_import": False},
        "module_paths": {},
    }

    class RejectReadline(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname.split(".")[0] in FORBIDDEN_ROOTS:
                report["forbidden_import_attempts"].append(fullname)
                raise ImportError("Readline is excluded from the application runtime")
            return None

    blocker = RejectReadline()
    try:
        for name in sorted(FORBIDDEN_ROOTS):
            spec = importlib.util.find_spec(name)
            report["readline_specs"][name] = None if spec is None else spec.origin
        report["python_specs_checked"] = True
        sys.meta_path.insert(0, blocker)
        with tempfile.TemporaryDirectory(prefix="sproutgene-readline-check-") as temp:
            from sproutgene.core.primer3_diagnostic import runtime_check
            from sproutgene.core.html_import_diagnostic import html_import_check
            for label, operation in (("science", runtime_check), ("html_import", html_import_check)):
                path = Path(temp) / (label + ".json")
                code = operation(path)
                result = json.loads(path.read_text(encoding="utf-8"))
                report["workloads"][label] = code == 0 and result.get("passed") is True
                report[label + "_result"] = result
        images = loaded_images()
        report["loaded_images_checked"] = True
        report["parent_loaded_images"] = images
        report["readline_library_images"] = sorted(
            path for path in images
            if any(name in Path(path).name.lower() for name in ("readline", "libhistory"))
        )
        report["readline_python_modules"] = sorted(
            name for name in sys.modules if name.split(".")[0] in FORBIDDEN_ROOTS
        )
        core = sys.modules.get("PySide6.QtCore")
        report["no_qapplication_created"] = core is None or core.QCoreApplication.instance() is None
        report["unexpected_ui_modules"] = sorted(
            name for name in sys.modules
            if name.startswith(("sproutgene.ui", "sproutgene.utils.settings", "sproutgene.core.session_recovery"))
        )
        for name in REQUIRED_MODULES:
            module = sys.modules.get(name)
            path = getattr(module, "__file__", None)
            if not isinstance(path, str):
                raise RuntimeError("Missing loaded diagnostic module " + name)
            report["module_paths"][name] = path
        package = Path(sys._MEIPASS).resolve().parent if report["frozen"] else None
        paths_internal = package is not None and all(
            Path(path).is_absolute() and Path(path).resolve().is_relative_to(package)
            for path in report["module_paths"].values()
        )
        report["passed"] = (
            report["frozen"] and paths_internal
            and report["readline_specs"] == {"gnureadline": None, "readline": None}
            and report["workloads"] == {"science": True, "html_import": True}
            and report["no_qapplication_created"]
            and not any(report[key] for key in (
                "readline_python_modules", "readline_library_images",
                "forbidden_import_attempts", "scan_errors", "unexpected_ui_modules",
            ))
        )
    except Exception as exc:
        report["scan_errors"].append(type(exc).__name__ + ": " + str(exc))
    finally:
        if blocker in sys.meta_path:
            sys.meta_path.remove(blocker)
    Path(output_path).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0 if report["passed"] else 1
