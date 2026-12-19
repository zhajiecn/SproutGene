"""Build a private Windows x64 CLI runtime from the pinned, patched sources.

Run with Python 3.11, Git and a MinGW-w64 x64 toolchain on PATH.
SPDX-License-Identifier: GPL-3.0-or-later
"""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
import sys

from build_primer3_engine import file_manifest, safe_extract, sha256, write_json

ROOT = Path(__file__).resolve().parents[1]
MATERIAL = ROOT / "third_party/primer3_engine"
TOOLS = {"design": "primer3_core.exe", "tm": "primer3_seqtm.exe", "structure": "ntthal.exe"}


def build():
    if sys.platform != "win32" or sys.maxsize <= 2**32:
        raise RuntimeError("Run in 64-bit Windows Python")
    work = ROOT / ".local/windows/p3"
    target = MATERIAL / "runtime"
    for path in (work, target):
        if path.resolve() != path or path.exists():
            raise ValueError(f"Expected a new, unlinked directory: {path}")
    provenance = json.loads((MATERIAL / "upstream_source.json").read_text(encoding="utf-8"))
    archive = ROOT / provenance["archive"]
    if sha256(archive) != provenance["archive_sha256"]:
        raise ValueError("Source archive checksum mismatch")
    triplet = subprocess.check_output(["gcc", "-dumpmachine"], text=True).strip()
    if not triplet.startswith("x86_64-") or "mingw" not in triplet:
        raise RuntimeError(f"Expected MinGW-w64 x64, got {triplet}")
    compiler = subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0]
    print(compiler, triplet, flush=True)
    work.mkdir(parents=True)
    source = safe_extract(archive, work / "src")
    patches = sorted((MATERIAL / "patches").glob("*.patch"))
    if len(patches) != 2:
        raise ValueError("Check the list of upstream patches")
    for patch in patches:
        subprocess.run(["git", "apply", "--directory=" + source.relative_to(ROOT).as_posix(),
                        str(patch)], cwd=ROOT, check=True)
    src = source / "src"
    entry = MATERIAL / "entrypoints/primer3_seqtm.c"
    flags = "-O2 -ffp-contract=off -fno-fast-math"
    # Upstream uses pre-C23 declarations such as extern double strtod().
    make = shutil.which("mingw32-make") or "make"
    subprocess.run([make, "TESTOPTS=--windows", "CFLAGS=" + flags + " -std=gnu11",
                    "CXXFLAGS=" + flags + " -std=c++11", "LDFLAGS=-static",
                    TOOLS["design"], TOOLS["structure"]], cwd=src, check=True)
    subprocess.run(["gcc", *flags.split(), "-std=c99", "-static", "-I.", str(entry),
                    "oligotm.o", "-lm", "-o", TOOLS["tm"]], cwd=src, check=True)
    output = work / "runtime"
    (output / "bin").mkdir(parents=True)
    for name in TOOLS.values():
        exe = output / "bin" / name
        shutil.copyfile(src / name, exe)
        info = subprocess.check_output(["objdump", "-p", str(exe)], text=True)
        if "pei-x86-64" not in info:
            raise RuntimeError("Wrong binary architecture")
        print(name, [line.strip() for line in info.splitlines() if "DLL Name:" in line])
    shutil.copytree(src / "primer3_config", output / "primer3_config")
    (output / "licenses").mkdir()
    shutil.copyfile(source / "LICENSE", output / "licenses/GPL-2.0.txt")
    shutil.copyfile(src / "LICENSE_GPL3_for_Amplicon3", output / "licenses/GPL-3.0.txt")
    for name in ("PROTOCOL.md", "protocol_schema.json", "NOTICE.md"):
        shutil.copyfile(MATERIAL / name, output / name)
    files = file_manifest(output)
    parameters = sorted((f["path"].removeprefix("primer3_config/"), f["sha256"])
                        for f in files if f["path"].startswith("primer3_config/"))
    digest = hashlib.sha256("".join(f"{key}\t{value}\n" for key, value in parameters).encode())
    inputs = [archive, *patches, entry, Path(__file__).resolve(), ROOT / "scripts/build_primer3_engine.py"]
    build_info = {"compiler": compiler, "target": triplet, "flags": flags, "c": "gnu11", "cxx": "c++11", "static": True,
                  "inputs": {f.relative_to(ROOT).as_posix(): sha256(f) for f in inputs}}
    manifest = {
        "schema_version": 1, "protocol_version": 1, "engine_version": "2.6.1+sgcli1",
        "upstream_version": "2.6.1", "platform": "Windows", "architecture": "x64",
        "build_id": hashlib.sha256(json.dumps(build_info, sort_keys=True).encode()).hexdigest(),
        "build": build_info, "source": provenance, "files": files,
        "parameter_sha256": digest.hexdigest(), "signature": "unsigned test build",
        "executables": {k: "bin/" + v for k, v in TOOLS.items()},
    }
    write_json(output / "engine_manifest.json", manifest)
    for role, arg in (("design", "--about"), ("tm", "--capabilities")):
        subprocess.run([str(output / "bin" / TOOLS[role]), arg], cwd=output, check=True, timeout=10)
    output.rename(target)
    print("Engine:", manifest["build_id"], "parameters:", digest.hexdigest())


if __name__ == "__main__":
    build()
