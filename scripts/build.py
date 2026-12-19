#!/usr/bin/env python3
"""Build a candidate without deleting the delivered application.

Defaults: .local/build/dist and .local/build/work. --clean requires explicit
dist/work paths and can never remove project dist/SproutGene.app or its parents.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import shutil

PROJECT_ROOT = Path(__file__).resolve().parent.parent
FORMAL_DIST = PROJECT_ROOT / "dist"
DIST_DIR = PROJECT_ROOT / ".local/build/dist"
BUILD_DIR = PROJECT_ROOT / ".local/build/work"
SPEC_FILE = PROJECT_ROOT / "SproutGene.spec"


def checked_paths(dist, work):
    targets = []
    for raw in (dist, work):
        raw = Path(raw).expanduser()
        if raw.is_symlink():
            raise ValueError("Build/clean directory must not be a symlink")
        target = raw.resolve()
        protected = (FORMAL_DIST, PROJECT_ROOT / ".local/pyside6-migration/env",
                     PROJECT_ROOT / ".local/pyside6-migration/native",
                     PROJECT_ROOT / ".local/primer3-cli-migration/env",
                     PROJECT_ROOT / ".local/primer3-cli-migration/native",
                     PROJECT_ROOT / ".local/html-text-migration/env",
                     PROJECT_ROOT / ".local/html-text-migration/native",
                     PROJECT_ROOT / ".local/primer3-cli-migration/engine-source-kit-02")
        if any(target == p.resolve() or p.resolve() in target.parents or target in p.resolve().parents
               for p in protected):
            raise ValueError("Delivered dist, migration environment/backups and their parents are protected")
        if PROJECT_ROOT in target.parents:
            top = target.relative_to(PROJECT_ROOT).parts[0]
            if top not in (".local", "build"):
                raise ValueError("Inside the project use .local or build artifact directories")
        targets.append(target)
    dist, work = targets
    if dist == work or dist in work.parents or work in dist.parents:
        raise ValueError("Dist/work paths must be separate, non-overlapping directories")
    return dist, work


def clean(dist, work):
    dist, work = checked_paths(dist, work)
    for folder in (dist, work):
        if folder.exists():
            if not folder.is_dir():
                raise ValueError("Artifact path is not a directory")
            shutil.rmtree(folder)
    print("Explicit candidate artifact directories cleaned")


def build(dist=DIST_DIR, work=BUILD_DIR, spec=SPEC_FILE):
    dist, work = checked_paths(dist, work)
    spec = Path(spec).resolve(strict=True)
    if not spec.is_file() or any(folder == spec or folder in spec.parents for folder in (dist, work)):
        raise ValueError("Spec must be a file outside the artifact directories")
    if dist.exists() and (not dist.is_dir() or any(dist.iterdir())):
        raise ValueError("Candidate dist is not empty; choose a new path or explicitly clean it")
    # No implicit clean or --noconfirm overwrite of a delivered application.
    import PyInstaller.__main__
    print("Building candidate: " + str(dist))
    PyInstaller.__main__.run([str(spec), "--distpath", str(dist), "--workpath", str(work)])
    app_path = dist / "SproutGene.app"
    if not app_path.is_dir():
        raise RuntimeError("Build did not produce SproutGene.app")
    stats = (p.lstat() for p in app_path.rglob("*") if not p.is_symlink())
    size = sum(s.st_blocks * 512 if hasattr(s, "st_blocks") else s.st_size for s in stats)
    print(f"Candidate built: {app_path}\nBundle size: {size / (1024 * 1024):.1f} MB")
    return app_path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--distpath", type=Path)
    parser.add_argument("--workpath", type=Path)
    parser.add_argument("--spec", type=Path, default=SPEC_FILE)
    parser.add_argument("--clean", action="store_true", help="Clean only both explicitly supplied artifact paths")
    args = parser.parse_args(argv)
    if args.clean and (args.distpath is None or args.workpath is None):
        parser.error("--clean requires explicit --distpath and --workpath")
    try:
        if args.clean:
            clean(args.distpath, args.workpath)
        else:
            build(args.distpath or DIST_DIR, args.workpath or BUILD_DIR, args.spec)
    except (ValueError, RuntimeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
