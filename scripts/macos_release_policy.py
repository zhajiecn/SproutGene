"""Shared, offline macOS release invariants. No GUI or build dependencies."""
import base64
import hashlib
import json
import os
from pathlib import Path
import re
import ast

ROOT = Path(__file__).resolve().parents[1]
def constants(path):
    return {node.targets[0].id: ast.literal_eval(node.value)
            for node in ast.parse((ROOT / path).read_text()).body
            if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
            and isinstance(node.value, (ast.Constant, ast.Dict))}


VERSION = constants("sproutgene/__init__.py")["__version__"]
CONFIG = constants("sproutgene/platform/macos_updater.py")
FEED, PRODUCT_ID, REQUIRED, RELEASES = (CONFIG[k] for k in ("FEED", "PRODUCT_ID", "REQUIRED", "RELEASES"))
MINIMUM = "15.0"
DMG = f"SproutGene-{VERSION}-macOS-arm64.dmg"
ASSETS = [DMG, f"SproutGene-{VERSION}-Source.tar.gz", f"SproutGene-{VERSION}-ThirdPartyMaterials.tar.gz"]
BASE = f"{RELEASES}/download/v{VERSION}/"
FEED_PATH = "updates/macos/arm64/preview/appcast.xml"
PIN = ROOT / "scripts/macos-release.pub"
ARCHIVE_SHA = "d1ab0b72bb04127d1bc3c530a65521a69399149c772d18937e4b5a18a73ade98"
TOOL_SHA = "43c249771bafc3aa581228abae00731a012d324691b8292860896635050be76b"
LICENSE_SHA = "389a4e4e9a32f059775b13a06e25a591445ba229d2838d26dd3e7c0c45127cfe"
FRAMEWORK_SHA = "d041bc12fe0d7261e1b854fd8048a504eecb325bfb436b9a1aaab39da01c362a"
LICENSE = Path("sproutgene/ui/license_assets/Sparkle-2.11.1/LICENSE.txt")
BRIDGE = "libSproutUpdater.dylib"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def tree_sha(root):
    require(root.is_dir() and not root.is_symlink(), "Missing framework")
    rows = []
    for p in sorted(root.rglob("*")):
        if p.is_symlink():
            require(root.resolve() in p.resolve(strict=True).parents, "External framework link")
            value = os.readlink(p)
        elif p.is_file():
            value = [sha(p), bool(p.stat().st_mode & 0o111)]
        else:
            continue
        rows.append([p.relative_to(root).as_posix(), value])
    return hashlib.sha256(json.dumps(rows).encode()).hexdigest()


def check_sdk(sdk):
    require(tree_sha(sdk / "Sparkle.framework") == FRAMEWORK_SHA and
            sha(sdk / "LICENSE") == sha(ROOT / LICENSE) == LICENSE_SHA and
            sha(sdk / "bin/sign_update") == TOOL_SHA, "Unexpected Sparkle distribution")


def check_version():
    require(re.fullmatch(r"(?:0|[1-9][0-9]{0,4})(?:\.(?:0|[1-9][0-9]{0,4})){2}", VERSION),
            "Expected three numeric components")
    scope = ROOT / "sproutgene/ui/license_assets/Application/LICENSE_SCOPE.json"
    require(json.loads(scope.read_text())["version"] == VERSION and
            f'version: "{VERSION}"' in (ROOT / "CITATION.cff").read_text().splitlines() and
            f"## {VERSION} " in (ROOT / "CHANGELOG.md").read_text(), "Inconsistent metadata")
    require(FEED == "https://zhajiecn.github.io/SproutGene/" + FEED_PATH and
            PRODUCT_ID == "cn.sproutgene.viewer" and
            RELEASES == "https://github.com/zhajiecn/SproutGene/releases", "Wrong product or source")


def public_key(test_public=None):
    path = test_public or PIN
    require(path.is_file() and not path.is_symlink(), "Reviewed Ed25519 public key required")
    key = path.read_text().strip()
    raw = base64.b64decode(key, validate=True)
    require(len(raw) == 32 and len(set(raw)) >= 12 and base64.b64encode(raw).decode() == key,
            "Invalid public key")
    if test_public and PIN.exists():
        require(public_key() != key, "Production key in test mode")
    return key


def plist_updates(test_public=None):
    return dict(REQUIRED, SUFeedURL=FEED, SUPublicEDKey=public_key(test_public),
                SUSignedFeedFailureExpirationInterval=0, SUScheduledCheckInterval=86400,
                SGUpdateRehearsal=test_public is not None)


def inspect_update(contents, info, test_public=None):
    check_version()
    expected = plist_updates(test_public)
    require(info.get("CFBundleIdentifier") == PRODUCT_ID and
            info.get("CFBundleShortVersionString") == info.get("CFBundleVersion") == VERSION and
            info.get("LSMinimumSystemVersion") == MINIMUM and
            info.get("CFBundleExecutable") == "SproutGene" and
            {k: v for k, v in info.items() if k.startswith("SU") or k == "SGUpdateRehearsal"} == expected
            and info.get("SGUpdateRehearsal") is (test_public is not None), "Invalid updater metadata")
    fw = contents / "Frameworks"
    require(tree_sha(fw / "Sparkle.framework") == FRAMEWORK_SHA, "Unexpected framework")
    require(sha(contents / "Resources" / LICENSE) == LICENSE_SHA, "Missing Sparkle notices")
    require((fw / BRIDGE).is_file() and not (fw / BRIDGE).is_symlink(), "Missing native bridge")


def inspect_manual(contents, info):
    fw = contents / "Frameworks"
    require(info.get("CFBundleVersion") == info.get("CFBundleShortVersionString") == VERSION and
            info.get("CFBundleIdentifier") == PRODUCT_ID and info.get("CFBundleExecutable") == "SproutGene"
            and not any(k.startswith("SU") or k == "SGUpdateRehearsal" for k in info)
            and not any(os.path.lexists(fw / name) for name in (BRIDGE, "Sparkle.framework")),
            "Manual build must contain no updater configuration or framework")
