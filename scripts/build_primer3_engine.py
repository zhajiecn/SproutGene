#!/usr/bin/env python3
"""Build a standalone GPL Primer3 engine from frozen corresponding sources.

No application imports, Python Primer3 bindings, downloads, or GUI are used.
Outputs must be new directories. The official app and environments are untouched.
SPDX-License-Identifier: GPL-3.0-or-later
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def file_manifest(root: Path, exclude=()) -> list[dict]:
    return [{"path": p.relative_to(root).as_posix(), "sha256": sha256(p),
             "size_bytes": p.stat().st_size}
            for p in sorted(root.rglob("*"))
            if p.is_file() and p.relative_to(root).as_posix() not in exclude]


def parameter_digest(root: Path) -> str:
    return hashlib.sha256("".join(f"{r['path']}\t{r['sha256']}\n"
        for r in file_manifest(root)).encode("utf-8")).hexdigest()


def write_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def run(command, cwd: Path, log: Path, *, input_text=None, timeout=180) -> dict:
    began = dt.datetime.now(dt.timezone.utc).isoformat()
    result = subprocess.run([str(x) for x in command], cwd=cwd, input=input_text,
        text=True, encoding="utf-8", errors="replace", capture_output=True,
        timeout=timeout, env={**os.environ, "LC_ALL": "C", "LANG": "C"})
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(result.stdout + result.stderr, encoding="utf-8")
    record = {"command": [str(x) for x in command], "cwd": str(cwd), "started_utc": began,
              "exit_code": result.returncode, "log": str(log), "log_sha256": sha256(log)}
    if result.returncode:
        raise RuntimeError(f"Command exited {result.returncode}; see {log}")
    return record


def safe_extract(archive: Path, destination: Path) -> Path:
    with tarfile.open(archive, "r:gz") as source:
        members = source.getmembers()
        tops = {Path(m.name).parts[0] for m in members}
        if len(tops) != 1:
            raise ValueError("Expected one top-level source directory")
        for m in members:
            p = Path(m.name)
            if p.is_absolute() or ".." in p.parts or m.issym() or m.islnk():
                raise ValueError("Unexpected unsafe archive member")
        # All frozen members are regular files/directories; extraction is
        # supported by Python 3.11 as well as newer interpreter versions.
        if hasattr(tarfile, "data_filter"):
            source.extractall(destination, filter="data")
        else:
            source.extractall(destination)
        return destination / next(iter(tops))


def build(args) -> dict:
    project = Path(args.project_root).resolve()
    material = project / "third_party/primer3_engine"
    provenance = json.loads((material / "upstream_source.json").read_text())
    archive = project / provenance["archive"]
    if sha256(archive) != provenance["archive_sha256"]:
        raise ValueError("Frozen official source archive checksum mismatch")
    work, output = Path(args.work_dir).resolve(), Path(args.output_dir).resolve()
    kit = Path(args.source_kit_dir).resolve() if args.source_kit_dir else None
    if work == output or work in output.parents or output in work.parents:
        raise ValueError("Work and output must be separate directories")
    protected = project / "dist"
    for p in (work, output, kit):
        if p is None:
            continue
        if p.exists() or p == protected or protected in p.parents:
            raise ValueError(f"Refusing existing or formal distribution path: {p}")
    if platform.system() != "Darwin" or platform.machine() != "arm64":
        raise RuntimeError("This frozen build is verified only for macOS arm64; other platforms require separate build validation")
    work.mkdir(parents=True)
    output.mkdir(parents=True)
    commands = []
    source = safe_extract(archive, work / "source")
    pristine_files = file_manifest(source)
    patches = sorted((material / "patches").glob("*.patch"))
    if args.reference:
        patches = [p for p in patches if not p.name.startswith("0002-")]
    for patch in patches:
        commands.append(run(["patch", "--batch", "-p1", "-i", patch], source,
                            work / "logs" / (patch.name + ".log")))
    src = source / "src"
    compiler = Path("/usr/bin/clang")
    cxx = Path("/usr/bin/clang++")
    flags = "-O2 -g -Wall -arch arm64 -mmacosx-version-min=15.0"
    compiler_version = subprocess.check_output([str(compiler), "--version"], text=True)
    sdk_version = subprocess.check_output(["xcrun", "--show-sdk-version"], text=True).strip()
    makebase = ["make", f"-j{args.jobs}", f"CC={compiler}", f"CXX={cxx}",
                f"CFLAGS={flags}", f"CXXFLAGS={flags} -std=c++11", "CXX_STDLIB=-lc++"]
    if args.reference:
        # Extra test-only executables are never copied into runtime.
        targets = ["primer3_core", "ntthal", "oligotm", "ntdpal", "long_seq_tm_test"]
    else:
        targets = ["primer3_core", "ntthal"]
    for target in targets:
        linkmap = work / f"{target}.linkmap"
        commands.append(run([*makebase,
            f"LDFLAGS=-arch arm64 -mmacosx-version-min=15.0 -Wl,-map,{linkmap}", target],
            src, work / "logs" / f"build_{target}.log"))
    binary = src / "primer3_seqtm"
    commands.append(run([compiler, *flags.split(), "-std=c99", "-I", src,
        material / "entrypoints/primer3_seqtm.c", src / "oligotm.o", "-lm",
        f"-Wl,-map,{work / 'primer3_seqtm.linkmap'}", "-o", binary],
        src, work / "logs/build_primer3_seqtm.log"))
    (output / "bin").mkdir()
    for name in ("primer3_core", "primer3_seqtm", "ntthal"):
        destination = output / "bin" / name
        shutil.copy2(src / name, destination)
        commands.append(run(["codesign", "--force", "--sign", "-", destination],
            output, work / "logs" / f"sign_{name}.log"))
        commands.append(run(["codesign", "--verify", "--strict", destination],
            output, work / "logs" / f"verify_sign_{name}.log"))
        for label, tool in (("file", ["file"]), ("otool", ["otool", "-L"]),
                            ("build", ["vtool", "-show-build"]), ("symbols", ["nm", "-gU"])):
            commands.append(run([*tool, destination], output,
                                work / "logs" / f"{name}_{label}.log"))
    shutil.copytree(src / "primer3_config", output / "primer3_config")
    (output / "licenses").mkdir()
    shutil.copy2(source / "LICENSE", output / "licenses/GPL-2.0.txt")
    shutil.copy2(src / "LICENSE_GPL3_for_Amplicon3", output / "licenses/GPL-3.0.txt")
    for name in ("PROTOCOL.md", "protocol_schema.json", "NOTICE.md"):
        shutil.copy2(material / name, output / name)
    inputs = [{"path": p.relative_to(project).as_posix(), "sha256": sha256(p)}
              for p in [archive, material / "upstream_source.json",
                        material / "entrypoints/primer3_seqtm.c", material / "protocol_schema.json",
                        material / "PROTOCOL.md", material / "NOTICE.md", Path(__file__).resolve(), *patches]]
    identity = {"inputs": inputs, "compiler": compiler_version, "sdk": sdk_version,
                "flags": flags, "cxx_standard": "c++11", "cxx_runtime": "system libc++",
                "reference_output_precision": bool(args.reference)}
    build_id = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    manifest = {"schema_version": 1, "engine_version": "2.6.1+sgcli1",
        "protocol_version": 1, "upstream_version": "2.6.1", "build_id": build_id,
        "platform": "macOS", "architecture": "arm64", "minimum_macos": "15.0",
        "executables": {"design": "bin/primer3_core", "tm": "bin/primer3_seqtm", "structure": "bin/ntthal"},
        "files": file_manifest(output), "parameter_sha256": parameter_digest(output / "primer3_config"),
        "parameter_digest_algorithm": "sha256(sorted relative POSIX path + TAB + file SHA256 + LF; UTF-8)",
        "source": {"tag": provenance["tag"], "commit": provenance["commit"],
                   "archive_sha256": provenance["archive_sha256"], "archive_size_bytes": provenance["archive_size_bytes"],
                   "patches": [{"path": p.name, "sha256": sha256(p)} for p in patches]},
        "license": "GPL-3.0-or-later distribution; upstream GPL-2.0-or-later and GPL-3.0-or-later notices retained",
        "signature": "ad-hoc local build; not Developer ID or notarized", "build": identity}
    write_json(output / "engine_manifest.json", manifest)
    commands.append(run([output / "bin/primer3_seqtm", "--capabilities"], output,
                        work / "logs/seqtm_capabilities.log"))
    commands.append(run([output / "bin/primer3_core", "--about"], output,
                        work / "logs/core_about.log"))
    build_record = {"schema_version": 1, "built_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "manifest_sha256": sha256(output / "engine_manifest.json"), "output": str(output),
        "source_pristine_files": pristine_files, "source_after_patches_files": file_manifest(source,
        exclude=tuple(p.relative_to(source).as_posix() for p in source.rglob("*") if p.is_file()
        and (p.suffix in (".o", ".a") or p.name in (*targets, "primer3_seqtm")))),
        "commands": commands, "reference_build": args.reference, "source_kit": str(kit) if kit else None}
    write_json(work / "build_record.json", build_record)
    if kit:
        kit.mkdir(parents=True)
        dst = kit / "third_party/primer3_engine"
        for directory in ("archives", "entrypoints", "patches", "tests"):
            shutil.copytree(material / directory, dst / directory)
        for name in ("upstream_source.json", "PROTOCOL.md", "protocol_schema.json", "NOTICE.md"):
            shutil.copy2(material / name, dst / name)
        (kit / "scripts").mkdir()
        shutil.copy2(Path(__file__), kit / "scripts/build_primer3_engine.py")
        shutil.copytree(output / "licenses", kit / "licenses")
        shutil.copy2(output / "engine_manifest.json", kit / "original_engine_manifest.json")
        shutil.copy2(work / "build_record.json", kit / "original_build_record.json")
        shutil.copytree(work / "logs", kit / "original_build_logs")
        for p in work.glob("*.linkmap"):
            shutil.copy2(p, kit / p.name)
        (kit / "REBUILD.md").write_text(
            "# Corresponding sources for the standalone GPL Primer3 engine\n\n"
            "Complete official source archive, exact patches, entrypoint, protocol and build script are included. "
            "The source archive is checked before extraction. No network, Python Primer3 binding, Qt or SproutGene import is required.\n\n"
            "On macOS arm64 with Xcode Command Line Tools, Python 3.11+ and make/patch, from this directory run:\n\n"
            "```sh\npython3 scripts/build_primer3_engine.py --project-root . --work-dir ./rebuilt-work --output-dir ./rebuilt-runtime\n```\n\n"
            "Directories must not already exist. Minimum deployment target is macOS 15.0. "
            "Compiler/SDK or absolute build paths can change binary bytes; scientific behavior and protocol must be independently checked. "
            "Signatures are local ad-hoc and may be recreated with the documented build. No private signing key is required. "
            "This kit covers the separate GPL engine, not all licences or corresponding sources of the host application.\n",
            encoding="utf-8")
        write_json(kit / "source_kit_manifest.json", {"schema_version": 1, "build_id": build_id,
            "engine_manifest_sha256": sha256(output / "engine_manifest.json"), "files": file_manifest(kit)})
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", default=str(Path(__file__).resolve().parents[1]))
    parser.add_argument("--work-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--source-kit-dir")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--reference", action="store_true", help="test-only upstream precision build")
    args = parser.parse_args()
    if args.jobs < 1 or args.jobs > 16:
        parser.error("jobs must be 1..16")
    manifest = build(args)
    print(json.dumps({"build_id": manifest["build_id"], "engine_version": manifest["engine_version"],
                      "files": len(manifest["files"]), "output": str(Path(args.output_dir).resolve())}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
