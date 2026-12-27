"""Check the extracted Windows candidate without inheriting development paths."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def check(value, message):
    if not value:
        raise RuntimeError(message)


def verify_x64(path):
    with path.open("rb") as stream:
        header = stream.read(64)
        check(len(header) == 64 and header[:2] == b"MZ", f"Bad executable: {path.name}")
        stream.seek(struct.unpack_from("<I", header, 60)[0])
        check(stream.read(6) == b"PE\x00\x00\x64\x86", f"Expected x64: {path.name}")


def inventory(folder):
    files = {}
    for path in sorted(folder.rglob("*")):
        check(not path.is_symlink() and path.resolve().is_relative_to(folder), "External package entry")
        if path.is_file():
            if path.suffix.lower() in {".exe", ".pyd", ".dll"}:
                verify_x64(path)
            with path.open("rb") as stream:
                files[path.relative_to(folder).as_posix()] = hashlib.file_digest(stream, "sha256").hexdigest()
    return files


def excluded_runtime(filename):
    """Only use Windows 11 system API sets, CPython OpenSSL and the Qt UI."""
    name = Path(filename).name.lower()
    return (name.startswith("api-ms-win-") and name.endswith(".dll")) or name in {
        "ucrtbase.dll", "libcrypto-3-x64.dll", "libssl-3-x64.dll",
        "tcl86t.dll", "tk86t.dll", "_tkinter.pyd",
    }


def verify_layout(folder):
    internal = folder / "_internal"
    for rel in ("sproutgene/core/native/sanger_scores.dll", "primer3_engine/engine_manifest.json",
                "primer3_engine/bin/ntthal.exe", "primer3_engine/bin/primer3_core.exe",
                "primer3_engine/bin/primer3_seqtm.exe", "test_plasmid.gb", "LICENSE",
                "sproutgene/core/data/independent_codon_usage_v1.json"):
        check((internal / rel).is_file(), f"Missing runtime file: {rel}")
    for entry in internal.iterdir():
        check(not excluded_runtime(entry) and entry.name not in {"_tk_data", "_tcl_data", "tcl8"},
              f"Unexpected runtime component: {entry.name}")
    for name in ("qwindows.dll", "qoffscreen.dll"):
        check(any(p.parent.name == "platforms" for p in internal.rglob(name)), f"Missing {name}")
    for name in ("help_assets", "license_assets"):
        check((internal / "sproutgene/ui" / name).is_dir(), f"Missing {name}")
    check((folder / "SproutGene.exe").is_file(), "Missing application")


def validate_report(flag, code, report, folder):
    check(code == 0 and report.get("passed") is True and report.get("frozen") is True,
          f"{flag} failed: {code}, {report.get('error', report.get('scan_errors'))}")
    if flag == "qt-binding":
        images = [Path(p) for p in report["qt_loaded_images"]]
        check(report["platform"] == "windows", "Expected native platform")
        check(any(p.name.lower() == "qwindows.dll" for p in images), "Native plugin not loaded")
        check(all(p.resolve().is_relative_to(folder) for p in images), "External Qt dependency")
    if flag == "windows-native":
        check(report.get("codes") == ["f", "d"], "Missing native precision")
        check(Path(report["library"]).resolve() == folder / "_internal/sproutgene/core/native/sanger_scores.dll",
              "Unexpected native library")
        check(report.get("timezone") is True and report.get("scipy_special") is True,
              "Missing frozen dependency checks")
    if flag == "runtime":
        check(report["parent_loaded_images"], "No process inventory")
        check(Path(report["engine_probe"]["directory"]).resolve() == folder / "_internal/primer3_engine",
              "Unexpected runtime source")


def validate(run):
    run = Path(run).absolute()
    check(run.resolve() == run and run.is_relative_to(ROOT / ".local/windows/runs"), "Unexpected run")
    reports = run / "reports"
    reports.mkdir()
    package = run / "dist/SproutGene"
    verify_layout(package)
    files = inventory(package)
    (reports / "files.json").write_text(json.dumps(files, indent=2), encoding="utf-8")
    check(not (run / "verify").exists() and not (run / "candidate.zip").exists(), "Existing output")
    check((package / "_internal/WindowsUpdater/Update.exe").is_file(), "Missing supervisor")
    archive = Path(shutil.make_archive(str(run / "candidate"), "zip", package.parent, package.name))
    folder = run / "verify" / "中文 路径" / "SproutGene"
    folder.parent.mkdir(parents=True, exist_ok=False)
    shutil.unpack_archive(archive, folder.parent)
    verify_layout(folder)
    check(inventory(folder) == files, "Archive does not match build")
    print("Verified x64 package and file hashes:", len(files), flush=True)
    env = {k: v for k, v in os.environ.items()
           if k.upper() in {"SYSTEMROOT", "WINDIR", "TEMP", "TMP", "LOCALAPPDATA",
                            "APPDATA", "USERPROFILE", "COMSPEC", "PROGRAMDATA"}}
    env.update(PATH=os.path.join(env["SYSTEMROOT"], "System32"), QT_QPA_PLATFORM="windows")
    for flag in ("qt-binding", "runtime", "html-import", "readline", "windows-native"):
        output = reports / (flag + ".json")
        proc = subprocess.run([str(folder / "SproutGene.exe"), "--" + flag + "-check", str(output)],
                              cwd=folder, env=env, timeout=90)
        check(output.is_file(), f"{flag}: missing report (exit {proc.returncode})")
        report = json.loads(output.read_text(encoding="utf-8"))
        validate_report(flag, proc.returncode, report, folder)
        print(flag, "PASS", flush=True)
    # An empty request must round-trip a known validation message, not a boot error.
    request = reports / "worker-input.json"
    response = reports / "worker-output.json"
    request.write_text('{"fragments":[],"parameters":{}}', encoding="utf-8")
    exe = str(folder / "SproutGene.exe")
    subprocess.run([exe, "--assembly-worker", str(request), str(response)], cwd=folder,
                   env=env, check=True, timeout=60)
    check(json.loads(response.read_text(encoding="utf-8")).get("error") == "请选择 1–6 个完整片段",
          "Unexpected worker response")
    print("Frozen worker validation PASS", flush=True)

    # Only mutate the freshly extracted disposable copy. Always restore its DLL.
    dll = folder / "_internal/sproutgene/core/native/sanger_scores.dll"
    saved = reports / "removed.dll"
    missing = reports / "native-missing.json"
    dll.rename(saved)
    try:
        proc = subprocess.run([exe, "--windows-native-check", str(missing)], cwd=folder,
                              env=env, timeout=60)
        evidence = json.loads(missing.read_text(encoding="utf-8"))
        check(proc.returncode == 1 and evidence.get("passed") is False
              and "sanger_scores.dll" in evidence.get("error", ""), "Missing DLL was not diagnosed")
    finally:
        saved.rename(dll)
    print("Absent DLL correctly rejected", flush=True)
    with archive.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    (reports / "SHA256SUMS.txt").write_text(f"{checksum}  {archive.name}\n", encoding="ascii")
    print("Validated ephemeral ZIP", archive.stat().st_size, checksum)


if __name__ == "__main__":
    validate(sys.argv[1])
