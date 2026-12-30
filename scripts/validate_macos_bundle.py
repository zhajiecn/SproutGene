#!/usr/bin/env python3
"""Inspect the migrated bundle and run preference-free diagnostic entry points.

Never start MainWindow for a preflight. Interactive startup and normal quitting
belong to the separate reversible native acceptance scope.
"""
from __future__ import annotations

import argparse
from email.parser import BytesParser
import hashlib
import io
import json
import os
from pathlib import Path
import plistlib
import re
import stat
import subprocess
import sys
import tarfile
import tempfile
import zipfile


OLD_BINDINGS = ("PyQt5", "PyQt6", "PySide2", "sip")
TARGET_BINDING_VERSION = "6.11.1"
ALLOWED_QT_MODULES = {"QtCore", "QtGui", "QtWidgets", "QtSvg", "QtNetwork", "QtDBus"}
ORIGINAL_HTML_DISTRIBUTIONS = {"html2text", "snapgene-reader"}
INTERNAL_READER_MODULES = {"sproutgene._vendor.snapgene_reader",
                           "sproutgene._vendor.snapgene_reader.snapgene_reader",
                           "sproutgene._vendor.snapgene_reader.version"}
READLINE_MODULES = {"readline", "gnureadline"}
MACHO_MAGIC = {b"\xce\xfa\xed\xfe", b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xce", b"\xfe\xed\xfa\xcf",
               b"\xca\xfe\xba\xbe", b"\xbe\xba\xfe\xca", b"\xca\xfe\xba\xbf", b"\xbf\xba\xfe\xca"}
# Fixed scanner budgets fail closed rather than declaring an uninspected archive
# empty. These are package-audit limits, not application input/biology limits.
ARCHIVE_BYTES_LIMIT = 64 * 1024 * 1024
ARCHIVE_TOTAL_BYTES_LIMIT = 128 * 1024 * 1024
ARCHIVE_ENTRIES_LIMIT = 10000
ARCHIVE_DEPTH_LIMIT = 4
METADATA_BYTES_LIMIT = 256 * 1024
# These exact logical __file__ names are embedded in the Shiboken binary; they
# are not expanded physical files. Do not treat arbitrary relative paths as such.
FROZEN_QT_VIRTUAL_PATHS = {
    "PySide6.support.feature": "shibokensupport/feature.py",
    "PySide6.support.signature": "shibokensupport/signature/__init__.py",
    "PySide6.support.signature.errorhandler": "shibokensupport/signature/errorhandler.py",
    "PySide6.support.signature.importhandler": "shibokensupport/signature/importhandler.py",
    "PySide6.support.signature.layout": "shibokensupport/signature/layout.py",
    "PySide6.support.signature.lib": "shibokensupport/signature/lib/__init__.py",
    "PySide6.support.signature.lib.enum_sig": "shibokensupport/signature/lib/enum_sig.py",
    "PySide6.support.signature.lib.pyi_generator": "shibokensupport/signature/lib/pyi_generator.py",
    "PySide6.support.signature.lib.tool": "shibokensupport/signature/lib/tool.py",
    "PySide6.support.signature.mapping": "shibokensupport/signature/mapping.py",
    "PySide6.support.signature.parser": "shibokensupport/signature/parser.py",
}


def archive_inventory(executable):
    from PyInstaller.archive.readers import CArchiveReader
    archive = CArchiveReader(str(executable))
    names = sorted(archive.open_embedded_archive("PYZ.pyz").toc)
    if len(names) > ARCHIVE_ENTRIES_LIMIT:
        raise ValueError("Embedded PYZ module limit exceeded")
    return {"pyz_module_count": len(names),
            "old_binding_modules": [n for n in names if n.split(".")[0] in OLD_BINDINGS],
            "frozen_binding_python": [n for n in names if n.split(".")[0] in ("PySide6", "shiboken6")],
            "primer3_binding_modules": [n for n in names if n.split(".")[0] == "primer3"],
            "readline_modules": [n for n in names if n.split(".")[0] in READLINE_MODULES],
            "readline_carchive_entries": [n for n in getattr(archive, "toc", {})
                                           if n in READLINE_MODULES or readline_artifact(n)],
            "old_html_import_modules": [n for n in names if n.split(".")[0] in ("html2text", "snapgene_reader")],
            "internal_snapgene_reader_modules": [n for n in names if n in INTERNAL_READER_MODULES],
            "developer_modules": [n for n in names if n.split(".")[0] in ("pytest", "_pytest", "pygments")]}


def readline_artifact(name):
    """Runtime names, not mentions in license/history or a file.readline method."""
    parts = Path(str(name).replace("\\", "/").replace("!", "/")).parts
    filename = parts[-1].lower() if parts else ""
    if any(distribution_name(part).startswith(("readline-", "gnureadline-"))
           and part.lower().endswith((".dist-info", ".egg-info", ".egg", ".whl")) for part in parts):
        return True
    if filename.endswith((".py", ".pyc", ".pyo", ".so", ".pyd", ".dll", ".dylib", ".a")):
        if any(part.lower() in READLINE_MODULES for part in parts):
            return True
        if filename.split(".", 1)[0] in READLINE_MODULES:
            return True
        return (filename.endswith((".so", ".pyd", ".dll", ".dylib", ".a"))
                and bool(re.match(r"^(?:lib)?(?:gnu)?(?:readline|history)(?:[._-]|$)", filename)))
    return False


def readline_reference(name):
    return (readline_artifact(name) or any(
        part.lower() in READLINE_MODULES or part.lower().startswith(("readline-", "gnureadline-"))
        for part in Path(str(name).replace("\\", "/")).parts))


def macho_readline_inventory(path, *, load_commands=None):
    """Check actual IDs/load commands and renamed native implementation evidence.

    The grouped API fingerprint is a conservative no-readline policy, not a
    determination of a renamed library's license. A lone readline-like symbol
    does not identify GNU Readline; compatible implementations require review.
    """
    if load_commands is None:
        load_commands = subprocess.run(["otool", "-l", str(path)], capture_output=True,
                                       text=True, check=True, timeout=15).stdout
    blocks = re.split(r"(?m)^Load command \d+\s*$", load_commands)[1:]
    if not blocks:
        raise ValueError("Mach-O load commands could not be parsed")
    references, commands = [], []
    for block in blocks:
        cmd = re.search(r"(?m)^\s*cmd\s+(LC_[A-Z0-9_]+)\s*$", block)
        if cmd is None:
            raise ValueError("Mach-O command identity missing")
        kind = cmd.group(1)
        if kind not in {"LC_ID_DYLIB", "LC_LOAD_DYLIB", "LC_LOAD_WEAK_DYLIB", "LC_REEXPORT_DYLIB",
                        "LC_LOAD_UPWARD_DYLIB", "LC_LAZY_LOAD_DYLIB", "LC_RPATH"}:
            continue
        field = "path" if kind == "LC_RPATH" else "name"
        match = re.search(r"(?m)^\s*" + field + r"\s+(.+?)\s+\(offset \d+\)\s*$", block)
        if match is None:
            raise ValueError("Mach-O " + kind + " path missing")
        record = {"command": kind, "name": match.group(1)}
        commands.append(record)
        if readline_reference(record["name"]):
            references.append(record)
    run = subprocess.run(["nm", "-g", "-j", str(path)], capture_output=True,
                         text=True, check=True, timeout=15)
    if len(run.stdout.encode("utf-8")) > 16 * 1024 * 1024:
        raise ValueError("Mach-O symbol output exceeds audit limit")
    symbols = {name.strip().removeprefix("_") for name in run.stdout.splitlines()}
    groups = {
        "readline_python_extension": {"PyInit_readline"},
        "gnureadline_python_extension": {"PyInit_gnureadline"},
        "readline_compatible_native_API": {"readline", "rl_initialize", "rl_library_version", "rl_readline_version"},
        "history_compatible_native_API": {"using_history", "history_list", "add_history", "read_history"},
    }
    identities = [name for name, required in groups.items() if required.issubset(symbols)]
    return {"load_commands": commands, "readline_references": references,
            "readline_native_identities": identities}


def readline_artifacts(contents):
    """Inspect modules/metadata and recursively inspect bounded external archives.

    Archive entries are never installed or executed. Native entries use a flat
    temporary file solely for otool/nm; archive member paths are never extracted.
    """
    paths, metadata, requirements, archives, errors, native = [], [], [], [], [], []
    seen = set()
    budget = {"entries": 0, "bytes": 0}

    def bounded_read(handle, limit):
        raw = handle.read(limit + 1)
        if len(raw) > limit:
            raise ValueError("Package audit byte limit exceeded")
        return raw

    def inspect_metadata(name, raw):
        if metadata_identity(name, b"") is None:
            return
        if len(raw) > METADATA_BYTES_LIMIT:
            raise ValueError("Package metadata exceeds audit limit")
        message = BytesParser().parsebytes(raw, headersonly=True)
        declared_names = message.get_all("Name", [])
        if len(declared_names) != 1 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", declared_names[0]):
            raise ValueError("Package metadata has missing/invalid/duplicate Name")
        declared = declared_names[0]
        if declared and distribution_name(declared) in READLINE_MODULES:
            metadata.append({"path": name, "name": declared})
        for value in message.get_all("Requires-Dist", []):
            match = re.match(r"\s*([A-Za-z0-9][A-Za-z0-9_.-]*)", value)
            if match is None:
                raise ValueError("Invalid Requires-Dist in " + name)
            if distribution_name(match.group(1)) in READLINE_MODULES:
                requirements.append({"path": name, "requires_dist": value})

    def archive_kind(name, prefix):
        lower = name.lower()
        if lower.endswith(".pyz") or prefix.startswith(b"PYZ\x00"):
            return "pyz"
        if lower.endswith((".zip", ".whl", ".egg")) or prefix.startswith((b"PK\x03\x04", b"PK\x05\x06")):
            return "zip"
        if (lower.endswith((".tar", ".tgz", ".tar.gz", ".tar.bz2", ".tar.xz"))
                or prefix[257:262] == b"ustar"
                or prefix.startswith((b"\x1f\x8b", b"BZh", b"\xfd7zXZ\x00"))):
            return "tar"
        return None

    def count_entry():
        budget["entries"] += 1
        if budget["entries"] > ARCHIVE_ENTRIES_LIMIT:
            raise ValueError("Archive entry limit exceeded")

    def check_member(name):
        if (not name or "\\" in name or name.startswith("/") or ".." in name.split("/")
                or re.match(r"^[A-Za-z]:", name)):
            raise ValueError("Unsafe archive member path")

    def inspect_native(name, raw):
        with tempfile.TemporaryDirectory(prefix="sproutgene-native-audit-") as temp:
            target = Path(temp) / "archived-native"
            target.write_bytes(raw)
            item = {"path": name, **macho_readline_inventory(target)}
        native.append(item)
        if item["readline_references"] or item["readline_native_identities"]:
            paths.append(name)

    def inspect_entry(name, prefix, read_all, depth):
        if readline_artifact(name):
            paths.append(name)
        kind = archive_kind(name, prefix)
        is_metadata = metadata_identity(name, b"") is not None
        if not (kind or is_metadata or prefix[:4] in MACHO_MAGIC):
            if prefix.startswith(b"!<arch>\n"):
                raise ValueError("Static native archive requires explicit component review")
            return
        raw = read_all(METADATA_BYTES_LIMIT if is_metadata else ARCHIVE_BYTES_LIMIT)
        budget["bytes"] += len(raw)
        if budget["bytes"] > ARCHIVE_TOTAL_BYTES_LIMIT:
            raise ValueError("Aggregate archive audit byte limit exceeded")
        if is_metadata:
            inspect_metadata(name, raw)
        if prefix[:4] in MACHO_MAGIC:
            inspect_native(name, raw)
        if kind:
            inspect_archive(name, raw, kind, depth)

    def inspect_archive(name, raw, kind, depth):
        if depth > ARCHIVE_DEPTH_LIMIT:
            raise ValueError("Nested archive depth limit exceeded")
        names = []
        archives.append({"path": name, "kind": kind, "depth": depth, "forbidden_module_entries": names})
        if kind == "pyz":
            from PyInstaller.archive.readers import ZlibArchiveReader
            with tempfile.TemporaryDirectory(prefix="sproutgene-pyz-audit-") as temp:
                path = Path(temp) / "embedded.pyz"
                path.write_bytes(raw)
                toc = ZlibArchiveReader(str(path)).toc
            for module in sorted(toc):
                count_entry()
                if module.split(".")[0] in READLINE_MODULES:
                    names.append(module)
                    paths.append(name + "!" + module)
            return
        if kind == "zip":
            with zipfile.ZipFile(io.BytesIO(raw)) as zipped:
                for member in zipped.infolist():
                    count_entry()
                    check_member(member.filename)
                    if member.flag_bits & 1 or stat.S_ISLNK(member.external_attr >> 16):
                        raise ValueError("Encrypted/symlink archive entry cannot be audited")
                    if member.is_dir():
                        continue
                    full = name + "!" + member.filename
                    if readline_artifact(member.filename):
                        names.append(member.filename)
                    with zipped.open(member) as handle:
                        prefix = handle.read(512)
                    def read_all(limit, member=member):
                        if member.file_size > limit:
                            raise ValueError("Archive member exceeds audit limit")
                        with zipped.open(member) as handle:
                            return bounded_read(handle, limit)
                    inspect_entry(full, prefix, read_all, depth + 1)
        else:
            with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tarred:
                for member in tarred:
                    count_entry()
                    check_member(member.name)
                    if member.isdir():
                        continue
                    if not member.isfile():
                        raise ValueError("Non-regular tar entry cannot be audited")
                    full = name + "!" + member.name
                    if readline_artifact(member.name):
                        names.append(member.name)
                    with tarred.extractfile(member) as handle:
                        prefix = handle.read(512)
                    def read_all(limit, member=member):
                        if member.size > limit:
                            raise ValueError("Archive member exceeds audit limit")
                        with tarred.extractfile(member) as handle:
                            return bounded_read(handle, limit)
                    inspect_entry(full, prefix, read_all, depth + 1)

    for path in sorted(contents.rglob("*")):
        relative = path.relative_to(contents).as_posix()
        if readline_artifact(relative):
            paths.append(relative)
        try:
            resolved = path.resolve(strict=True)
            if not resolved.is_relative_to(contents.resolve()):
                raise ValueError("Package symlink escapes Contents")
            if not path.is_file() or resolved in seen:
                continue
            seen.add(resolved)
            with path.open("rb") as handle:
                prefix = handle.read(512)
            kind = archive_kind(relative, prefix)
            if prefix.startswith(b"!<arch>\n"):
                raise ValueError("Static native archive requires explicit component review")
            if metadata_identity(relative, b"") is not None:
                with path.open("rb") as handle:
                    inspect_metadata(relative, bounded_read(handle, METADATA_BYTES_LIMIT))
            if kind:
                with path.open("rb") as handle:
                    raw = bounded_read(handle, ARCHIVE_BYTES_LIMIT)
                budget["bytes"] += len(raw)
                if budget["bytes"] > ARCHIVE_TOTAL_BYTES_LIMIT:
                    raise ValueError("Aggregate archive audit byte limit exceeded")
                inspect_archive(relative, raw, kind, 1)
        except Exception as exc:
            errors.append({"path": relative, "error": type(exc).__name__ + ": " + str(exc)})
    return {"readline_paths": sorted(set(paths)), "readline_distribution_metadata": metadata,
            "readline_requires_dist": requirements, "readline_external_archives": archives,
            "readline_archived_native": native, "readline_scan_errors": errors}


def distribution_name(text):
    """PEP 503 normalized distribution identity, separate from Python namespace."""
    return re.sub(r"[-_.]+", "-", str(text)).lower()


def original_html_artifact(name):
    parts = Path(str(name).replace("\\", "/")).parts
    # The maintained internal package must remain; an unrelated prefix is not
    # allowed to disguise an old top-level module in an external archive.
    internal = any(parts[index:index + 3] == ("sproutgene", "_vendor", "snapgene_reader")
                   for index in range(max(0, len(parts) - 2)))
    if any(distribution_name(part).startswith(("html2text-", "snapgene-reader-"))
           and part.lower().endswith((".dist-info", ".egg-info", ".egg", ".whl"))
           for part in parts):
        return True
    filename = parts[-1] if parts else ""
    if filename.endswith((".py", ".pyc", ".pyo", ".so", ".pyd")):
        if "html2text" in parts or ("snapgene_reader" in parts and not internal):
            return True
        module = filename.split(".", 1)[0]
        return module == "html2text" or (module == "snapgene_reader" and not internal)
    return False


def metadata_identity(name, content):
    """Read metadata only, never any GPL converter implementation."""
    path = Path(str(name).replace("\\", "/"))
    if not (path.name in {"METADATA", "PKG-INFO"} or path.name.endswith(".egg-info")):
        return None
    if path.name == "METADATA" and not any(part.endswith(".dist-info") for part in path.parts):
        return None
    if path.name == "PKG-INFO" and not any(part.endswith((".egg-info", ".egg")) for part in path.parts):
        return None
    message = BytesParser().parsebytes(content, headersonly=True)
    declared = message.get("Name")
    requirements = []
    for value in message.get_all("Requires-Dist", []):
        match = re.match(r"\s*([A-Za-z0-9][A-Za-z0-9_.-]*)", value)
        if match is None:
            raise ValueError("Invalid Requires-Dist in " + str(name))
        if distribution_name(match.group(1)) in ORIGINAL_HTML_DISTRIBUTIONS:
            requirements.append(value)
    return {"path": str(name), "name": declared,
            "old_distribution": distribution_name(declared) in ORIGINAL_HTML_DISTRIBUTIONS if declared else False,
            "forbidden_requires_dist": requirements}


def html_import_artifacts(contents):
    """Inspect external module names, caches, archives and installed metadata.

    License/history text is deliberately not searched for component names.
    Only archive names and metadata are read; Python implementation bytes are
    neither extracted nor executed by this audit.
    """
    paths, old_metadata, requirements, archives, errors = [], [], [], [], []
    seen_archives = set()

    def inspect_metadata(name, raw):
        record = metadata_identity(name, raw)
        if record is None:
            return
        if record["old_distribution"]:
            old_metadata.append(record)
        if record["forbidden_requires_dist"]:
            requirements.append(record)

    for path in sorted(contents.rglob("*")):
        relative = path.relative_to(contents).as_posix()
        if original_html_artifact(relative):
            paths.append(relative)
        if not path.is_file():
            continue
        try:
            if path.name in {"METADATA", "PKG-INFO"} or path.name.endswith(".egg-info"):
                inspect_metadata(relative, path.read_bytes())
            if not (path.suffix.lower() in {".zip", ".whl", ".egg", ".pyz", ".tar", ".tgz"}
                    or path.name.lower().endswith(".tar.gz")):
                continue
            resolved = path.resolve()
            if resolved in seen_archives:
                continue
            seen_archives.add(resolved)
            entries = []
            if path.suffix.lower() == ".pyz":
                from PyInstaller.archive.readers import ZlibArchiveReader
                names = sorted(ZlibArchiveReader(str(path)).toc)
                entries = [name for name in names if name.split(".")[0] in ("html2text", "snapgene_reader")]
                paths.extend(relative + "!" + name for name in entries)
            elif path.suffix.lower() in {".zip", ".whl", ".egg"}:
                with zipfile.ZipFile(path) as archive:
                    names = archive.namelist()
                    entries = [name for name in names if original_html_artifact(name)]
                    paths.extend(relative + "!" + name for name in entries)
                    for name in names:
                        if metadata_identity(name, b"") is not None:
                            inspect_metadata(relative + "!" + name, archive.read(name))
            else:
                with tarfile.open(path) as archive:
                    members = archive.getmembers()
                    entries = [member.name for member in members if original_html_artifact(member.name)]
                    paths.extend(relative + "!" + name for name in entries)
                    for member in members:
                        if member.isfile() and metadata_identity(member.name, b"") is not None:
                            handle = archive.extractfile(member)
                            inspect_metadata(relative + "!" + member.name, handle.read())
            archives.append({"path": relative, "forbidden_module_entries": entries})
        except Exception as exc:
            errors.append({"path": relative, "error": type(exc).__name__ + ": " + str(exc)})
    return {"old_html_import_paths": sorted(set(paths)),
            "old_html_distribution_metadata": old_metadata,
            "old_html_requires_dist": requirements,
            "html_import_archives": archives, "html_import_scan_errors": errors}


def version_tuple(text):
    return tuple(int(part) for part in str(text).split("."))


def physical_inventory(contents):
    old, source, wrappers, shiboken, unwanted_qt, primer3_bindings = [], [], [], [], [], []
    minos, architectures, machos = [], set(), []
    readline_native = []
    for path in sorted(contents.rglob("*")):
        rel = path.relative_to(contents).as_posix()
        if ("primer3" in path.relative_to(contents).parts
                or path.name.startswith(("primer3-py", "primer3_py", "libprimer3"))):
            primer3_bindings.append(rel)
        # License/source documents can legitimately mention unused Qt modules;
        # inspect executable Qt layout, not their text or notice directory names.
        if rel.startswith(("Frameworks/PySide6/", "Resources/PySide6/")):
            framework = next((part.removesuffix(".framework") for part in path.parts
                              if part.startswith("Qt") and part.endswith(".framework")), None)
            wrapper = path.name.split(".")[0] if path.name.startswith("Qt") and path.suffix == ".so" else None
            if ((framework is not None and framework not in ALLOWED_QT_MODULES)
                    or (wrapper is not None and wrapper not in ALLOWED_QT_MODULES)
                    or any(word in rel.lower() for word in ("qtvirtualkeyboard", "libqpdf.", "/qt/qml/"))):
                unwanted_qt.append(rel)
        if any(part.split("-")[0] in OLD_BINDINGS for part in path.relative_to(contents).parts) or path.name.startswith("sip."):
            old.append(rel)
        if path.name == "__init__.py" and path.parent.name in ("PySide6", "shiboken6"):
            source.append(rel)
        if path.name.startswith("Qt") and path.suffix == ".so" and "PySide6" in path.parts:
            wrappers.append(rel)
        if path.name.startswith("libshiboken6") and path.suffix == ".dylib":
            shiboken.append(rel)
        if path.is_symlink() or not path.is_file():
            continue
        with path.open("rb") as handle:
            header = handle.read(4)
        if header not in MACHO_MAGIC:
            continue
        arch = subprocess.run(["lipo", "-archs", str(path)], capture_output=True, text=True, check=True).stdout.split()
        load = subprocess.run(["otool", "-l", str(path)], capture_output=True, text=True, check=True).stdout
        versions = re.findall(r"\bminos\s+(\d+(?:\.\d+)+)", load)
        if not versions:
            versions = re.findall(r"\bversion\s+(\d+(?:\.\d+)+)\s*\n\s*sdk", load)
        architectures.update(arch)
        minos.extend(versions)
        identity = macho_readline_inventory(path, load_commands=load)
        if identity["readline_references"] or identity["readline_native_identities"]:
            readline_native.append({"path": rel, **identity})
        machos.append({"path": rel, "architectures": arch, "minos": versions,
                       "load_commands": identity["load_commands"]})
    return {"old_binding_paths": old, "binding_source_paths": source,
            "primer3_binding_paths": primer3_bindings,
            "unwanted_qt_paths": unwanted_qt,
            "pyside_wrappers": wrappers, "shiboken_libraries": shiboken,
            "macho_count": len(machos), "macho": machos,
            "architectures": sorted(architectures),
            "maximum_macos_minos": max(minos, key=version_tuple) if minos else None,
            "all_macho_have_minos": bool(machos) and all(row["minos"] for row in machos),
            "readline_native_dependencies": readline_native,
            **html_import_artifacts(contents), **readline_artifacts(contents)}


def readline_report_valid(report, contents):
    required = {"sproutgene.core.readline_diagnostic", "sproutgene.core.primer3_diagnostic",
                "sproutgene.core.html_import_diagnostic", "sproutgene.core.html_text",
                "sproutgene.io", *INTERNAL_READER_MODULES}
    paths = report.get("module_paths")
    if (not isinstance(paths, dict) or not required.issubset(paths)
            or any(not isinstance(path, str) or not Path(path).is_absolute()
                   or not Path(path).resolve().is_relative_to(contents.resolve())
                   for path in paths.values())):
        return False
    workloads = report.get("workloads")
    return (all(report.get(key) is True for key in (
        "passed", "frozen", "no_settings_or_recovery_used", "no_qapplication_created",
        "python_specs_checked", "loaded_images_checked"))
        and report.get("readline_specs") == {"readline": None, "gnureadline": None}
        and isinstance(workloads, dict) and set(workloads) == {"science", "html_import"}
        and all(value is True for value in workloads.values())
        and all(report.get(key) == [] for key in (
            "readline_python_modules", "readline_library_images", "forbidden_import_attempts",
            "scan_errors", "unexpected_ui_modules")))


def readline_static_valid(archive, physical):
    # Missing fields are incomplete evidence, never equivalent to an empty scan.
    return (all(archive.get(key) == [] for key in ("readline_modules", "readline_carchive_entries"))
            and all(physical.get(key) == [] for key in (
                "readline_paths", "readline_distribution_metadata", "readline_requires_dist",
                "readline_native_dependencies", "readline_scan_errors")))


def html_qt_bootstrap_report_valid(report, contents):
    names = report.get("preloaded_qt_modules")
    paths = report.get("preloaded_qt_module_paths")
    if (not isinstance(names, list) or not all(isinstance(name, str) for name in names)
            or names != sorted(set(names)) or not isinstance(paths, dict) or set(paths) != set(names)
            or report.get("new_qt_modules") != [] or report.get("unapproved_preloaded_qt_modules") != []
            or report.get("qt_bootstrap_only") is not True
            or report.get("qcore_application_instance_absent") is not True
            or report.get("qcore_application_checked") is not ("PySide6.QtCore" in names)):
        return False
    for name in names:
        if not (name in {"PySide6", "PySide6.QtCore", "PySide6.support", "shiboken6", "shiboken6.Shiboken"}
                or name.startswith("PySide6.support.")):
            return False
        path = paths[name]
        if name in FROZEN_QT_VIRTUAL_PATHS and path == FROZEN_QT_VIRTUAL_PATHS[name]:
            # Embedded support needs the genuine binary bootstrap anchors.
            if not {"PySide6", "PySide6.QtCore", "shiboken6", "shiboken6.Shiboken"}.issubset(names):
                return False
        elif (not isinstance(path, str) or not Path(path).is_absolute()
                or not Path(path).resolve().is_relative_to(contents.resolve())):
            return False
    return True


def html_import_report_valid(report, contents):
    required = {"sproutgene.io", "sproutgene.core.html_text", *INTERNAL_READER_MODULES}
    paths = report.get("module_paths", {})
    if not required.issubset(paths) or any(not isinstance(path, str) or not path for path in paths.values()):
        return False
    # Frozen PYZ modules can have logical __file__ paths without expanded .py
    # files. The archive inventory proves presence; the paths prove no host leak.
    if any(not Path(path).resolve().is_relative_to(contents.resolve()) for path in paths.values()):
        return False
    snapshot = report.get("source_snapshot", {})
    return (report.get("passed") is True and report.get("frozen") is True
            and report.get("mechanism") == "maintained_mit_reader_standard_library_converter"
            and report.get("no_settings_or_recovery_used") is True
            and report.get("no_qapplication_created") is True
            and html_qt_bootstrap_report_valid(report, contents)
            and report.get("old_dependency_specs") == {"html2text": None, "snapgene_reader": None}
            and report.get("old_dependency_distributions") == []
            and report.get("old_python_modules") == []
            and report.get("ui_or_settings_modules") == []
            and report.get("forbidden_import_attempts") == []
            and all(report.get(key) is True for key in ("synthetic_read_passed", "sgene_save_reopen_passed",
                         "source_snapshot_independent", "original_file_removed_before_reopen"))
            and type(snapshot.get("schema_version")) is int and snapshot.get("schema_version") == 1
            and snapshot.get("rule_version") == "sg-html-text-v1"
            and snapshot.get("raw_xml_packet_count") == 2 and snapshot.get("text_field_count") == 2)


def binding_report_valid(report, contents):
    required = {"PySide6", "PySide6.QtCore", "shiboken6"}
    modules = report.get("module_paths", {})
    libraries = report.get("qt_library_paths", {})
    images = report.get("qt_loaded_images", [])
    if (not required.issubset(modules) or not libraries or not images
            or report.get("frozen") is not True or report.get("no_settings_or_recovery_used") is not True):
        return False
    for path in [*modules.values(), *libraries.values()]:
        if not isinstance(path, str) or not Path(path).exists() or contents.resolve() not in Path(path).resolve().parents:
            return False
    for path in images:
        if not isinstance(path, str) or not Path(path).exists() or contents.resolve() not in Path(path).resolve().parents:
            return False
    if not all(any(fragment in path for path in images) for fragment in (
            "QtCore.framework", "QtGui.framework", "QtWidgets.framework", "QtSvg.framework",
            "libpyside6", "libshiboken6")):
        return False
    return (report.get("passed") is True and report.get("binding") == "PySide6"
            and report.get("binding_version") == TARGET_BINDING_VERSION
            and report.get("shiboken_version") == TARGET_BINDING_VERSION
            and report.get("qt_version") == TARGET_BINDING_VERSION
            and report.get("platform") == "offscreen")


def run_diagnostic(executable, argument, report, *, timeout, env):
    try:
        run = subprocess.run([str(executable), argument, str(report)], capture_output=True,
                             text=True, timeout=timeout, env=env)
        payload = json.loads(report.read_text()) if report.exists() else {"error": "Diagnostic report missing"}
        return {"exit_code": run.returncode, "report": payload, "stderr": run.stderr,
                "completed": run.returncode == 0 and payload.get("passed") is True}
    except (subprocess.TimeoutExpired, ValueError, OSError) as exc:
        return {"completed": False, "error": type(exc).__name__, "detail": str(exc)}


# Explicit capability levels. Bumping the SDK version never adds a runnable build.
DIAGNOSTICS = {"0.2.2": 1, "0.2.3": 2, "0.2.4": 3, "0.2.5": 4, "0.2.6": 4,
               "0.3.0": 4, "0.3.1": 5, "0.3.2": 5, "0.3.3": 5, "0.3.4": 5}


def arm64_inventory(physical, updater):
    if not updater:
        return physical["architectures"] == ["arm64"]
    return bool(physical.get("macho")) and all(
        row["architectures"] == ["arm64"] or
        (row["path"].startswith("Frameworks/Sparkle.framework/Versions/B/") and
         set(row["architectures"]) == {"arm64", "x86_64"})
        for row in physical["macho"])


def validate(bundle: Path, startup_seconds: float = 5.0, *, test_public=None, manual=False) -> dict:
    contents = bundle.resolve() / "Contents"
    info = plistlib.loads((contents / "Info.plist").read_bytes())
    executable = contents / "MacOS" / info["CFBundleExecutable"]
    guard = list(contents.rglob("libsproutgene_accessibility_guard.dylib"))
    result = {
        "bundle": str(bundle.resolve()), "version": info["CFBundleVersion"],
        "executable_sha256": hashlib.sha256(executable.read_bytes()).hexdigest(),
        "accessibility_guard_present": bool(guard), "passed": False,
        "scope": "Static package and preference-free diagnostic checks; native GUI acceptance is separate.",
        "no_main_window_started": True,
    }
    if guard:
        result["accessibility_guard_sha256"] = hashlib.sha256(guard[0].read_bytes()).hexdigest()
    signed = subprocess.run(["codesign", "--verify", "--deep", "--strict", str(bundle)],
                            capture_output=True, text=True)
    result["signature_valid"] = signed.returncode == 0
    result["signature_error"] = signed.stderr.strip()
    try:
        result["archive"] = archive_inventory(executable)
        result["physical"] = physical_inventory(contents)
    except Exception as exc:
        result["inventory_error"] = type(exc).__name__ + ": " + str(exc)
        return result
    archive, physical = result["archive"], result["physical"]
    result["old_bindings_absent"] = not archive["old_binding_modules"] and not physical["old_binding_paths"]
    result["external_binding_python"] = not archive["frozen_binding_python"] and all(
        any(path.endswith("/" + package + "/__init__.py") for path in physical["binding_source_paths"])
        for package in ("PySide6", "shiboken6"))
    result["pyside_runtime_present"] = bool(physical["pyside_wrappers"] and physical["shiboken_libraries"])
    result["developer_modules_absent"] = not archive["developer_modules"]
    result["unused_qt_components_absent"] = not physical["unwanted_qt_paths"]
    result["minimum_system_consistent"] = (physical["all_macho_have_minos"]
        and version_tuple(info.get("LSMinimumSystemVersion", "0")) >= version_tuple(physical["maximum_macos_minos"]))
    level = DIAGNOSTICS.get(info["CFBundleVersion"], 0)
    result["safe_diagnostic_version"] = level > 0
    independent_primer3 = level >= 2
    independent_html_import = level >= 3
    result["arm64_package"] = arm64_inventory(physical, level >= 5 and not manual)
    if level >= 5:
        result["updater_valid"] = False
        try:
            sys.path.insert(0, str(Path(__file__).resolve().parent))
            from macos_release_policy import inspect_update, inspect_manual
            if manual:
                inspect_manual(contents, info)
            else:
                inspect_update(contents, info, test_public)
            result["updater_valid"] = not manual
            result["manual_build"] = manual
            result["rehearsal"] = test_public is not None
        except (ValueError, OSError, KeyError, TypeError) as exc:
            result["updater_error"] = str(exc)
            return result
        finally:
            sys.path.pop(0)
    # Unknown future versions still cannot run diagnostics automatically; their
    # zero-readline static policy must also never silently revert to the past.
    readline_policy = version_tuple(info["CFBundleVersion"]) >= (0, 2, 5)
    result["readline_policy_required"] = readline_policy
    if readline_policy:
        result["readline_dependencies_absent"] = readline_static_valid(archive, physical)
    if independent_primer3:
        result["primer3_bindings_absent"] = not archive["primer3_binding_modules"] and not physical["primer3_binding_paths"]
    if independent_html_import:
        result["old_html_import_dependencies_absent"] = (archive.get("old_html_import_modules") == []
            and all(physical.get(key) == [] for key in ("old_html_import_paths", "old_html_distribution_metadata",
                                                      "old_html_requires_dist", "html_import_scan_errors")))
        result["internal_snapgene_reader_present"] = INTERNAL_READER_MODULES.issubset(
            archive.get("internal_snapgene_reader_modules", []))
    static_keys = ("accessibility_guard_present", "signature_valid", "old_bindings_absent",
                   "external_binding_python", "pyside_runtime_present", "developer_modules_absent",
                   "unused_qt_components_absent", "minimum_system_consistent", "arm64_package", "safe_diagnostic_version")
    if independent_primer3:
        static_keys += ("primer3_bindings_absent",)
    if independent_html_import:
        static_keys += ("old_html_import_dependencies_absent", "internal_snapgene_reader_present")
    if readline_policy:
        static_keys += ("readline_dependencies_absent",)
    if not all(result[key] for key in static_keys):
        return result
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen", QT_API="pyside6")
    env["PATH"] = "/usr/bin:/bin:/usr/sbin:/sbin"
    for key in ("PYTHONPATH", "PYTHONHOME", "CONDA_PREFIX", "SPROUTGENE_PRIMER3_ENGINE",
                "DYLD_LIBRARY_PATH", "DYLD_FRAMEWORK_PATH", "QT_PLUGIN_PATH"):
        env.pop(key, None)
    with tempfile.TemporaryDirectory(prefix="sproutgene-runtime-check-") as temp:
        science = run_diagnostic(executable, "--runtime-check", Path(temp) / "science.json", timeout=30, env=env)
        binding = run_diagnostic(executable, "--qt-binding-check", Path(temp) / "binding.json",
                                 timeout=max(30, startup_seconds), env=env)
        result["scientific_runtime"] = science
        result["scientific_runtime_passed"] = science["completed"]
        if independent_primer3:
            data = science.get("report", {})
            engine_dir = data.get("engine_probe", {}).get("directory", "")
            result["independent_primer3_runtime_passed"] = (
                data.get("mechanism") == "standalone_primer3_cli"
                and data.get("primer3_python_modules") == []
                and data.get("primer3_parent_library_images") == []
                and bool(data.get("independent_process_ids"))
                and all(pid != data.get("parent_pid") for pid in data["independent_process_ids"])
                and bool(engine_dir) and Path(engine_dir).resolve().is_relative_to(contents.resolve()))
        result["qt_binding_runtime"] = binding
        result["qt_binding_runtime_passed"] = (binding["completed"] and
            binding_report_valid(binding.get("report", {}), contents))
        if independent_html_import:
            html = run_diagnostic(executable, "--html-import-check", Path(temp) / "html.json", timeout=30, env=env)
            result["html_import_runtime"] = html
            result["html_import_runtime_passed"] = html["completed"] and html_import_report_valid(
                html.get("report", {}), contents)
        if readline_policy:
            readline = run_diagnostic(executable, "--readline-check", Path(temp) / "readline.json",
                                      timeout=30, env=env)
            result["readline_runtime"] = readline
            result["readline_runtime_passed"] = (readline["completed"] and
                readline_report_valid(readline.get("report", {}), contents))
    result["passed"] = all(result[key] for key in (
        *static_keys, "scientific_runtime_passed", "qt_binding_runtime_passed",
    ))
    if independent_primer3:
        result["passed"] = result["passed"] and result["independent_primer3_runtime_passed"]
    if independent_html_import:
        result["passed"] = result["passed"] and result["html_import_runtime_passed"]
    if readline_policy:
        result["passed"] = result["passed"] and result["readline_runtime_passed"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("--report", required=True, type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--test-public", type=Path)
    mode.add_argument("--manual", action="store_true", help="Local build without updater")
    args = parser.parse_args()
    if sys.platform != "darwin":
        parser.error("This check requires macOS")
    report = validate(args.bundle, test_public=args.test_public, manual=args.manual)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    sys.exit(0 if report["passed"] else 1)
