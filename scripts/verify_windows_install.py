"""Compare an installed candidate with the staged input and run frozen diagnostics."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from scripts.validate_windows_bundle import check, validate_report, verify_layout


def verify(stage, folder, label):
    stage, folder = Path(stage).resolve(), Path(folder).resolve()
    verify_layout(folder)
    files = json.loads((stage / "files.json").read_text(encoding="utf-8"))
    for relative, expected in files.items():
        path = folder / relative
        check(path.resolve().is_relative_to(folder), f"External file {relative}")
        with path.open("rb") as stream:
            check(hashlib.file_digest(stream, "sha256").hexdigest() == expected,
                  f"Installed file differs: {relative}")
    print(f"{label}: {len(files)} installed files match the accepted ZIP", flush=True)
    reports = stage / "reports" / label
    reports.mkdir(parents=True)
    env = {k: v for k, v in os.environ.items() if k.upper() in {
        "SYSTEMROOT", "WINDIR", "TEMP", "TMP", "LOCALAPPDATA", "APPDATA",
        "USERPROFILE", "COMSPEC", "PROGRAMDATA"}}
    env.update(PATH=os.path.join(env["SYSTEMROOT"], "System32"), QT_QPA_PLATFORM="windows")
    for flag in ("qt-binding", "runtime", "html-import", "readline", "windows-native"):
        output = reports / (flag + ".json")
        proc = subprocess.run([str(folder / "SproutGene.exe"), "--" + flag + "-check", str(output)],
                              cwd=folder, env=env, timeout=90)
        check(output.is_file(), f"{flag}: no report, exit {proc.returncode}")
        validate_report(flag, proc.returncode, json.loads(output.read_text(encoding="utf-8")), folder)
        print(label, flag, "PASS", flush=True)


if __name__ == "__main__":
    verify(*sys.argv[1:])
