#!/usr/bin/env python3
"""Build SproutGene's narrow QTBUG-149612 workaround with Apple's toolchain.

The source depends only on Foundation and the Objective-C runtime. The build
does not modify Qt or the user's environment, and produces an ad-hoc-signed dylib.
"""
import argparse
from pathlib import Path
import platform
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "sproutgene/platform/native/macos_accessibility_guard.m"
LIBRARY_NAME = "libsproutgene_accessibility_guard.dylib"


def build_guard(output_dir: Path | None = None) -> Path:
    if sys.platform != "darwin":
        raise RuntimeError("The macOS accessibility guard must be built on macOS")
    destination = Path(output_dir) if output_dir is not None else ROOT / "sproutgene/platform/_native"
    destination.mkdir(parents=True, exist_ok=True)
    output = destination / LIBRARY_NAME
    architecture = platform.machine()
    if architecture not in {"arm64", "x86_64"}:
        raise RuntimeError(f"Unsupported macOS architecture: {architecture}")
    subprocess.run([
        "xcrun", "clang", "-dynamiclib", "-fno-objc-arc", "-fvisibility=hidden",
        "-Wall", "-Wextra", "-Werror", "-O2", "-arch", architecture,
        "-mmacosx-version-min=11.0", "-framework", "Foundation",
        "-install_name", f"@rpath/{LIBRARY_NAME}", str(SOURCE), "-o", str(output),
    ], check=True, capture_output=True, text=True)
    subprocess.run(["codesign", "--force", "--sign", "-", str(output)],
                   check=True, capture_output=True, text=True)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    try:
        print(build_guard(args.output_dir))
    except subprocess.CalledProcessError as exc:
        print(exc.stderr, file=sys.stderr)
        raise SystemExit(exc.returncode)
