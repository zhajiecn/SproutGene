"""Build a new Mac candidate with the pinned Sparkle SDK. Never edit an installed app."""
import argparse
from pathlib import Path
import plistlib
import subprocess

from build import build
from macos_release_policy import (ROOT, BRIDGE, VERSION, check_sdk, check_version, inspect_update,
                                  plist_updates, require)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdk", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--test-public", type=Path, help="Rehearsal only. Disables live updating.")
    args = parser.parse_args()
    sdk = args.sdk.resolve(strict=True)
    check_version()
    check_sdk(sdk)
    fields = plist_updates(args.test_public)
    args.output.mkdir(parents=True, exist_ok=False)
    app = build(args.output / "dist", args.output / "work")
    contents = app / "Contents"
    fw = contents / "Frameworks"
    module = fw / BRIDGE
    plist = contents / "Info.plist"
    info = plistlib.loads(plist.read_bytes())
    require(info["CFBundleVersion"] == info["CFBundleShortVersionString"] == VERSION,
            "Version mismatch before embedding")
    subprocess.run(["ditto", sdk / "Sparkle.framework", fw / "Sparkle.framework"], check=True)
    subprocess.run(["codesign", "--verify", "--deep", "--strict", fw / "Sparkle.framework"], check=True)
    subprocess.run(["xcrun", "clang", "-arch", "arm64", "-mmacosx-version-min=15.0",
                    "-dynamiclib", "-fobjc-arc", "-Wall", "-Werror", "-F", sdk,
                    "-framework", "Sparkle", "-framework", "AppKit", "-Wl,-rpath,@loader_path",
                    "-install_name", "@rpath/" + BRIDGE, ROOT / "sproutgene/platform/native/macos_updater.m",
                    "-o", module], check=True)
    subprocess.run(["codesign", "--force", "--sign", "-", module], check=True)
    info.update(fields)
    if args.test_public:
        info["CFBundleDisplayName"] = "SproutGene (Rehearsal)"
    plist.write_bytes(plistlib.dumps(info))
    inspect_update(contents, info, args.test_public)
    subprocess.run(["codesign", "--force", "--sign", "-", app], check=True)
    subprocess.run(["codesign", "--verify", "--deep", "--strict", app], check=True)
    print("Verified embedded updater", VERSION, "rehearsal" if args.test_public else "release")


if __name__ == "__main__":
    main()
