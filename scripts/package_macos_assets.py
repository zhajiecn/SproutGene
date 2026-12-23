"""Assemble the four offline attachments from a clean checkout and a verified DMG."""
import argparse
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

from macos_release_policy import (ARCHIVE_SHA, ASSETS, DMG, ROOT, VERSION, check_version,
                                  require, sha)

PRIOR_SHA = "f1a78dd686fd1f6f5e47633b585dbe76099d6532a7b510e57657bee8e8838c06"
PRIOR = "SproutGene-0.3.0-ThirdPartyMaterials"
EXTRA = "SproutGene-ThirdPartyMaterials-0.3.0"


def files(folder):
    return [p for p in sorted(folder.rglob("*")) if p.is_file()]


def manifest(folder, filename, metadata):
    data = dict(metadata, files=[dict(path=p.relative_to(folder).as_posix(),
                                     bytes=p.stat().st_size, sha256=sha(p)) for p in files(folder)])
    (folder / filename).write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n")


def archive(folder, dest):
    with dest.open("xb") as out, gzip.GzipFile(filename="", fileobj=out, mode="wb", mtime=0,
                                                compresslevel=2) as stream:
        with tarfile.open(mode="w|", fileobj=stream) as tar:
            for p in files(folder):
                require(not p.is_symlink(), "Unexpected link in distribution")
                record = tarfile.TarInfo(p.relative_to(folder.parent).as_posix())
                record.size = p.stat().st_size
                record.mode = 0o755 if p.stat().st_mode & 0o111 else 0o644
                with p.open("rb") as src:
                    tar.addfile(record, src)


def populate(base, previous):
    require(sha(previous) == PRIOR_SHA, "Expected verified 0.3.0 companion archive")
    with tarfile.open(previous) as src:
        for entry in src:
            rel = Path(entry.name).relative_to(PRIOR)
            require(entry.isfile() and ".." not in rel.parts, "Invalid source material")
            if rel.parts[0] == EXTRA and rel.parts[1] in ("notices", "recipient_manifest.json"):
                continue
            if len(rel.parts) == 1 and rel.name != "README.md":
                continue
            path = base / str(rel).replace(EXTRA, f"SproutGene-ThirdPartyMaterials-{VERSION}")
            path.parent.mkdir(exist_ok=True, parents=True)
            with src.extractfile(entry) as source, path.open("xb") as dest:
                shutil.copyfileobj(source, dest)
    readme = base / "README.md"
    readme.write_text(readme.read_text().replace("0.3.0", VERSION) +
                      "\n- Sparkle-2.11.1 — upstream SDK, full notices and build instructions / 更新组件与构建材料\n")


def main():
    from build_macos_dmg import verify_image
    from release_macos_update import checksums
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("assets", "sparkle", "previous"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--test-public", type=Path)
    a = parser.parse_args()
    check_version()
    require(sha(a.sparkle) == ARCHIVE_SHA, "Unexpected Sparkle SDK archive")
    require([p.name for p in a.assets.iterdir()] == [DMG] and not (a.assets/DMG).is_symlink(),
            "Start with only the final disk image")
    require(not subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT), "Clean checkout required")
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    listing = subprocess.check_output(["git", "ls-tree", "-r", "--name-only", commit], cwd=ROOT,
                                      text=True).splitlines()
    for name in listing:
        require(not name.startswith(("scripts/macos_update_lab/", ".local/")) and
                not name.endswith((".key", ".p12", ".log", ".dmg", ".p8", ".pem")),
                "Unreviewed internal file type in source")
    with tempfile.TemporaryDirectory() as temp:
        tmp = Path(temp)
        root = tmp / f"SproutGene-{VERSION}-ThirdPartyMaterials"
        populate(root, a.previous)
        companion = root / f"SproutGene-ThirdPartyMaterials-{VERSION}"
        require((companion/"requirements.txt").read_bytes() == (ROOT/"requirements.txt").read_bytes(),
                "Dependencies changed. Refresh corresponding source materials.")
        notices = ROOT/"sproutgene/ui/license_assets"
        shutil.copytree(notices, companion/"notices")
        sdk = root / "Sparkle-2.11.1"
        sdk.mkdir()
        shutil.copyfile(a.sparkle, sdk/"Sparkle-2.11.1.tar.xz")
        shutil.copyfile(notices/"Sparkle-2.11.1/LICENSE.txt", sdk/"LICENSE.txt")
        shutil.copyfile(ROOT/"docs/macos-updates.md", sdk/"README.md")
        meta = dict(version=VERSION, source_commit=commit, dmg_sha256=sha(a.assets/DMG),
                    rehearsal=a.test_public is not None)

        def inspect(app):
            resources = app/"Contents/Resources"
            for p in files(notices):
                require(sha(p) == sha(resources/p.relative_to(ROOT)), "Notice mismatch")
            cert = sha(resources/"certifi/cacert.pem")
            require(cert == "9cc2a774b5198dcff14d9be1e66091f538975d867ce029a96bce15a55dfd730f",
                    "Refresh certifi materials")
            meta.update(corresponding_candidate_exe_sha256=sha(app/"Contents/MacOS/SproutGene"),
                        certifi_bundle_sha256=cert, cm4_notice_file_count=len(files(notices/"CM4")))

        verify_image(a.assets/DMG, VERSION, a.test_public, inspect=inspect)
        manifest(companion, "recipient_manifest.json", meta)
        source = tmp / ASSETS[1]
        subprocess.run(["git", "archive", "--format=tar.gz", f"--prefix=SproutGene-{VERSION}/",
                        "-o", source, commit], cwd=ROOT, check=True)
        manifest(root, "manifest.json", dict(meta, source_archive_sha256=sha(source)))
        (root/"SHA256SUMS.txt").write_text("".join(
            f"{sha(p)}  {p.relative_to(root).as_posix()}\n" for p in files(root)))
        archive(root, tmp / ASSETS[2])
        for name in ASSETS[1:]:
            shutil.copyfile(tmp/name, a.assets/name)
        require(sha(a.assets/DMG) == meta["dmg_sha256"], "DMG changed")
        (a.assets/"SHA256SUMS.txt").write_bytes(checksums(a.assets))
        print(commit, VERSION, "assets verified")


if __name__ == "__main__":
    main()
