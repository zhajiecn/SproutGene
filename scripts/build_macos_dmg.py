"""Package a local preview and validate its mounted contents on macOS."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import plistlib
import subprocess
import tempfile

from dmgbuild import build_dmg
from ds_store import DSStore

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "assets/macos"
APP = "SproutGene.app"
LINK = "Applications"
POSITIONS = {APP: (164, 207), LINK: (476, 207)}


def verify_app(app):
    with (app / "Contents/Info.plist").open("rb") as stream:
        info = plistlib.load(stream)
    if (app.name != APP or info["CFBundleIdentifier"] != "cn.sproutgene.viewer"
            or info["CFBundleExecutable"] != "SproutGene"):
        raise ValueError("Expected the SproutGene application bundle")
    subprocess.run(["codesign", "--verify", "--deep", "--strict", app], check=True)
    return info["CFBundleShortVersionString"]


def verify_image(image, version):
    subprocess.run(["hdiutil", "verify", image], check=True)
    with tempfile.TemporaryDirectory() as tmp:
        mount = Path(tmp) / "volume"
        subprocess.run(["hdiutil", "attach", "-readonly", "-nobrowse", "-noautoopen",
                        "-mountpoint", mount, image], check=True)
        try:
            visible = {p.name for p in mount.iterdir() if not p.name.startswith(".")}
            if visible != set(POSITIONS) or (mount / LINK).readlink() != Path("/Applications"):
                raise ValueError(f"Unexpected installer contents: {visible}")
            if verify_app(mount / APP) != version:
                raise ValueError("Image version mismatch")
            with DSStore.open(str(mount / ".DS_Store"), "r") as store:
                for name, pos in POSITIONS.items():
                    if tuple(store[name]["Iloc"]) != pos:
                        raise ValueError(f"Missing Finder position for {name}")
        finally:
            subprocess.run(["hdiutil", "detach", mount], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--app", type=Path, default=ROOT / ".local/build/dist" / APP)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    app = args.app.resolve(strict=True)
    out = args.output.absolute()
    if out.suffix.lower() != ".dmg" or out.exists() or out.is_symlink() or app in out.resolve().parents:
        parser.error("Use a new .dmg file outside the app")
    version = verify_app(app)
    out.parent.mkdir(parents=True, exist_ok=True)
    # Only move a validated disk image into the output directory.
    with tempfile.TemporaryDirectory(dir=out.parent) as folder:
        image = Path(folder) / "SproutGene.dmg"
        # Finder extension flags would change metadata on the signed app.
        build_dmg(str(image), f"SproutGene {version} Preview", settings={
            "format": "UDZO", "files": [str(app)], "symlinks": {LINK: "/Applications"},
            "icon": str(ASSETS / "SproutGene.icns"),
            "background": str(ASSETS / "install.png"),
            "window_rect": ((150, 150), (640, 380)), "icon_locations": POSITIONS,
            "icon_size": 106, "text_size": 14,
        })
        verify_image(image, version)
        image.rename(out)
    with out.open("rb") as stream:
        print(hashlib.file_digest(stream, "sha256").hexdigest(), out.name)


if __name__ == "__main__":
    main()
