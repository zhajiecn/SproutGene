"""Small main-thread interface to the bundled Sparkle user driver."""
import base64
import ctypes
import json
import os
from pathlib import Path
import plistlib
import re
import shutil
import sys

from sproutgene import __version__

PRODUCT_ID = "cn.sproutgene.viewer"
FEED = "https://zhajiecn.github.io/SproutGene/updates/macos/arm64/preview/appcast.xml"
RELEASES = "https://github.com/zhajiecn/SproutGene/releases"
REQUIRED = {
    "SUEnableAutomaticChecks": False, "SUAutomaticallyUpdate": False,
    "SUAllowsAutomaticUpdates": False, "SUVerifyUpdateBeforeExtraction": True,
    "SURequireSignedFeed": True, "SURequireFeedBundleIdentifier": True,
    "SUAllowsPackageUpdates": False, "SUEnableJavaScript": False,
    "SUEnableSystemProfiling": False,
}
COMMANDS = {"download": 1, "later": 2, "skip": 3, "install": 4, "cancel": 5}


def valid_bundle(info):
    try:
        key = base64.b64decode(info["SUPublicEDKey"], validate=True)
    except (KeyError, TypeError, ValueError):
        return False
    return (info.get("CFBundleIdentifier") == PRODUCT_ID and info.get("SUFeedURL") == FEED
            and info.get("CFBundleVersion") == info.get("CFBundleShortVersionString") == __version__
            and len(key) == 32 and len(set(key)) > 1
            and info.get("SUSignedFeedFailureExpirationInterval") == 0
            and info.get("SUScheduledCheckInterval") == 86400
            and all(info.get(k) is v for k, v in REQUIRED.items()))


def allowed_url(version, url):
    return url == f"{RELEASES}/download/v{version}/SproutGene-{version}-macOS-arm64.dmg"


def valid_offer(item):
    version = item.get("version", "")
    if not re.fullmatch(r"[0-9]{1,5}\.[0-9]{1,5}\.[0-9]{1,5}", version):
        return False
    return (tuple(map(int, version.split("."))) > tuple(map(int, __version__.split(".")))
            and allowed_url(version, item.get("url")))


class Sparkle:
    def __init__(self, root):
        self.root = root
        info = plistlib.loads((root / "Contents/Info.plist").read_bytes())
        if info.get("SGUpdateRehearsal") is not False or not valid_bundle(info):
            raise ValueError("Missing or inconsistent update configuration")
        lib = root / "Contents/Frameworks/libSproutUpdater.dylib"
        if root not in lib.resolve(strict=True).parents:
            raise ValueError("External update bridge")
        self.lib = ctypes.CDLL(str(lib))
        for name, args, result in (
            ("start", [ctypes.c_int], ctypes.c_int), ("check", [], ctypes.c_int),
            ("next", [], ctypes.c_char_p), ("auto", [], ctypes.c_int),
            ("set_auto", [ctypes.c_int], None), ("has_peer", [], ctypes.c_int),
            ("answer", [ctypes.c_ulong, ctypes.c_int], ctypes.c_int),
        ):
            func = getattr(self.lib, "sg_" + name)
            func.argtypes, func.restype = args, result

    def start(self, permission):
        return bool(self.lib.sg_start(permission))

    def check(self):
        return bool(self.lib.sg_check())

    @property
    def automatic(self):
        return bool(self.lib.sg_auto())

    def set_automatic(self, on):
        self.lib.sg_set_auto(on)

    def next_event(self):
        data = self.lib.sg_next()
        return json.loads(data) if data else None

    def answer(self, token, action):
        return bool(self.lib.sg_answer(token, COMMANDS[action]))

    def location_problem(self, size):
        if (not os.access(self.root.parent, os.W_OK) or not os.access(self.root, os.W_OK)
                or "AppTranslocation" in self.root.parts or self.lib.sg_has_peer()):
            return "location"
        # Reserve space for the complete download, extraction and replacement.
        for directory in (self.root.parent, Path.home()):
            if shutil.disk_usage(directory).free < max(3 * size, 512 * 1024**2):
                return "disk"
        return ""


def load_backend(app):
    if sys.platform != "darwin" or not getattr(sys, "frozen", False) or app.platformName() != "cocoa":
        return None
    try:
        return Sparkle(Path(sys.executable).resolve().parents[2])
    except (OSError, AttributeError, ValueError, plistlib.InvalidFileException):
        return None
