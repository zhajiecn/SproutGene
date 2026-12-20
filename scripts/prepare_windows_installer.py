"""Stage a validated portable build without rebuilding the application."""
import hashlib
import json
from pathlib import Path
import argparse
import re
import zipfile

from scripts.validate_windows_bundle import check, inventory, verify_layout

ROOT = Path(__file__).resolve().parents[1]
REVISION = "5bbc89c470a6b03a332a182eb1957d8cc07be72c"
ZIP_SHA256 = "f0d960638a19b9cb7c69fbac36f5df530330b8dca5bf0e19c88438137bbb02b6"
PAYLOAD_FILES = 2433


def install_limits(app, files, notice):
    # Count Windows UTF-16 units. Include the extra notice and generated uninstaller.
    lengths = [len(name.encode("utf-16-le")) // 2 for name in files]
    longest = max(lengths + [len(notice.name), len("unins000.exe")])
    total = sum((app / name).stat().st_size for name in files) + notice.stat().st_size
    return {"longest": longest, "bytes": total}


def stage(archive, destination, *, digest=ZIP_SHA256, revision=REVISION, expected=None):
    from PIL import Image

    destination = Path(destination).absolute()
    check(destination.resolve() == destination and
          destination.is_relative_to(ROOT / ".local/windows/runs"), "Invalid staging root")
    check(not destination.exists(), "Staging folder must be new")
    with Path(archive).open("rb") as stream:
        check(hashlib.file_digest(stream, "sha256").hexdigest() == digest,
              "Unrecognized Windows ZIP")
        stream.seek(0)
        with zipfile.ZipFile(stream) as z:
            names = set()
            for entry in z.infolist():
                name = entry.filename.rstrip("/")
                parts = name.split("/")
                check(parts[0] == "SproutGene" and not any(
                    part in ("", ".", "..") or part.endswith((" ", ".")) or ":" in part
                    or chr(92) in part for part in parts
                ) and name.casefold() not in names, "Unsafe ZIP path")
                names.add(name.casefold())
            destination.mkdir(parents=True)
            z.extractall(destination / "input")
    app = destination / "input/SproutGene"
    verify_layout(app)
    files = inventory(app)
    if expected is None:
        check(len(files) == PAYLOAD_FILES, "Unexpected file count")
    else:
        check(files == expected, "Unexpected files or payload digest")
    check(revision in (app / "README-Windows.txt").read_text(encoding="utf-8"),
          "Wrong application revision")
    (destination / "files.json").write_text(json.dumps(files, indent=2), encoding="utf-8")
    limits = install_limits(app, files, ROOT / "installer/windows/Installation.txt")
    (destination / "limits.json").write_text(json.dumps(limits), encoding="ascii")
    print("Directory limits", limits)
    with Image.open(ROOT / "assets/macos/SproutGene.png") as image:
        image.save(destination / "SproutGene.ico",
                   sizes=[(x, x) for x in (16, 24, 32, 48, 64, 128, 256)])
    print(f"Validated ZIP {digest}, {len(files)} files from {revision}")


def stage_verified(run, destination, revision):
    run = Path(run).absolute()
    check(run.resolve() == run and run.is_relative_to(ROOT / ".local/windows/runs"),
          "Invalid build location")
    check(re.fullmatch("[a-f0-9]{40}", revision), "Missing revision")
    report = run / "reports"
    line = (report / "SHA256SUMS.txt").read_text(encoding="ascii").strip()
    check(re.fullmatch("[0-9a-f]{64}  candidate[.]zip", line), "Malformed build checksum")
    expected = json.loads((report / "files.json").read_text(encoding="utf-8"))
    check(isinstance(expected, dict) and expected, "Missing build inventory")
    stage(run / "candidate.zip", destination, digest=line[:64], revision=revision, expected=expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run")
    parser.add_argument("destination")
    parser.add_argument("revision")
    stage_verified(**vars(parser.parse_args()))
