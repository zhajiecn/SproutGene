"""Stage only the known, accepted portable build. No application rebuild."""
import hashlib
import json
from pathlib import Path
import sys
import zipfile

from scripts.validate_windows_bundle import check, inventory, verify_layout

ROOT = Path(__file__).resolve().parents[1]
REVISION = "5bbc89c470a6b03a332a182eb1957d8cc07be72c"
ZIP_SHA256 = "f0d960638a19b9cb7c69fbac36f5df530330b8dca5bf0e19c88438137bbb02b6"
PAYLOAD_FILES = 2433


def stage(archive, destination):
    from PIL import Image

    destination = Path(destination).absolute()
    check(destination.resolve() == destination and
          destination.is_relative_to(ROOT / ".local/windows/runs"), "Invalid staging root")
    check(not destination.exists(), "Staging folder must be new")
    with Path(archive).open("rb") as stream:
        check(hashlib.file_digest(stream, "sha256").hexdigest() == ZIP_SHA256,
              "Unrecognized Windows ZIP")
        stream.seek(0)
        with zipfile.ZipFile(stream) as z:
            destination.mkdir(parents=True)
            z.extractall(destination / "input")
    app = destination / "input/SproutGene"
    verify_layout(app)
    files = inventory(app)
    check(len(files) == PAYLOAD_FILES, "Unexpected file count")
    check(REVISION in (app / "README-Windows.txt").read_text(encoding="utf-8"),
          "Wrong application revision")
    (destination / "files.json").write_text(json.dumps(files, indent=2), encoding="utf-8")
    with Image.open(ROOT / "assets/macos/SproutGene.png") as image:
        image.save(destination / "SproutGene.ico",
                   sizes=[(x, x) for x in (16, 24, 32, 48, 64, 128, 256)])
    print(f"Validated ZIP {ZIP_SHA256}, {len(files)} files from {REVISION}")


if __name__ == "__main__":
    stage(*sys.argv[1:])
