"""Check the extracted Windows candidate without inheriting development paths."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def check(value, message):
    if not value:
        raise RuntimeError(message)


def verify_layout(folder):
    internal = folder / "_internal"
    for rel in ("sproutgene/core/native/sanger_scores.dll", "primer3_engine/engine_manifest.json",
                "primer3_engine/bin/ntthal.exe", "primer3_engine/bin/primer3_core.exe",
                "primer3_engine/bin/primer3_seqtm.exe", "test_plasmid.gb", "LICENSE",
                "sproutgene/core/data/independent_codon_usage_v1.json"):
        check((internal / rel).is_file(), f"Missing runtime file: {rel}")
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
    for file in package.rglob("*"):
        check(not file.is_symlink() and file.resolve().is_relative_to(package), "External package entry")
    archive = Path(shutil.make_archive(str(run / "candidate"), "zip", package.parent, package.name))
    folder = run / "verify" / "中文 路径" / "SproutGene"
    folder.parent.mkdir(parents=True)
    shutil.unpack_archive(archive, folder.parent)
    verify_layout(folder)
    env = {k: v for k, v in os.environ.items()
           if k.upper() in {"SYSTEMROOT", "WINDIR", "TEMP", "TMP", "LOCALAPPDATA",
                            "APPDATA", "USERPROFILE", "COMSPEC", "PROGRAMDATA"}}
    env.update(PATH=os.path.join(env["SYSTEMROOT"], "System32"), QT_QPA_PLATFORM="windows")
    for flag in ("qt-binding", "runtime", "html-import", "readline"):
        output = reports / (flag + ".json")
        proc = subprocess.run([str(folder / "SproutGene.exe"), "--" + flag + "-check", str(output)],
                              cwd=folder, env=env, timeout=90)
        check(output.is_file(), f"{flag}: missing report (exit {proc.returncode})")
        report = json.loads(output.read_text(encoding="utf-8"))
        validate_report(flag, proc.returncode, report, folder)
        print(flag, "PASS", flush=True)
    with archive.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    print("Validated ephemeral ZIP", archive.stat().st_size, checksum)


if __name__ == "__main__":
    validate(sys.argv[1])
