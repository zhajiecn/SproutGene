"""Portable, offline CI tests. All keys exist in memory for a single test."""
import base64
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey

import macos_release_policy as policy
import release_macos_update as release


def b64(data):
    return base64.b64encode(data).decode()


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.key = Ed25519PrivateKey.generate()
        self.pub = self.root / "public"
        self.pub.write_text(b64(self.key.public_key().public_bytes_raw()))
        self.dmg = self.root / policy.DMG
        self.dmg.write_bytes(b"fixture")
        self.rss = release.make_feed(7, b64(self.key.sign(self.dmg.read_bytes())),
                                     "中文说明", "Wed, 23 Dec 2026 00:00:00 +0000", True)

    def signed(self):
        xml = ET.tostring(self.rss, encoding="utf-8", xml_declaration=True)
        tail = f"<!-- sparkle-signatures:\nedSignature: {b64(self.key.sign(xml))}\nlength: {len(xml)}\n-->\n"
        return xml + tail.encode()

    def test_signatures_and_bytes(self):
        data = self.signed()
        release.verify(data, self.dmg, self.pub)
        with self.assertRaises(InvalidSignature):
            release.verify(data.replace(b"Preview", b"PreviEw"), self.dmg, self.pub)
        self.dmg.write_bytes(b"fixturE")
        with self.assertRaises(InvalidSignature):
            release.verify(data, self.dmg, self.pub)
        self.pub.write_text(b64(Ed25519PrivateKey.generate().public_key().public_bytes_raw()))
        with self.assertRaises(InvalidSignature):
            release.verify(data, self.dmg, self.pub)

    def test_signed_but_invalid(self):
        original = ET.tostring(self.rss)
        for tag, value in (("bundleIdentifier", "other"), ("version", "0.1.1"),
                           ("shortVersionString", "0.3.0"), ("minimumSystemVersion", "99.0")):
            self.rss = ET.fromstring(original)
            self.rss.find(".//" + release.SP + tag).text = value
            with self.assertRaises(ValueError):
                release.verify(self.signed(), self.dmg, self.pub)
        self.rss = ET.fromstring(original)
        ET.SubElement(self.rss.find("./channel/item"), release.SP + "deltas")
        with self.assertRaises(ValueError):
            release.verify(self.signed(), self.dmg, self.pub)
        for url in (policy.BASE + "wrong.dmg", policy.BASE.replace("https:", "http:") + policy.DMG):
            self.rss = ET.fromstring(original)
            self.rss.find(".//enclosure").set("url", url)
            with self.assertRaises(ValueError):
                release.verify(self.signed(), self.dmg, self.pub)

    def test_destinations(self):
        release.safe_url(policy.BASE + policy.DMG, False)
        for url in ("http://github.com", "https://github.com.evil.invalid",
                    "https://github.com@evil.invalid", "https://github.com:8443"):
            with self.assertRaises(ValueError):
                release.safe_url(url, False)

    def test_pages_output(self):
        site = self.root / "pages"
        release.stage(self.signed(), self.dmg, site, self.pub)
        self.assertEqual((site / policy.FEED_PATH).read_bytes(), self.signed())
        with self.assertRaises(FileExistsError):
            release.stage(self.signed(), self.dmg, site, self.pub)

    def test_first_publish_and_replay(self):
        with patch.object(release, "fetch", side_effect=ValueError("Anonymous request returned HTTP 404")):
            with self.assertRaises(ValueError):
                release.publication_guard(b"new", False)
            release.publication_guard(b"new", True)
        with patch.object(release, "fetch", return_value=self.signed()), patch.object(policy, "PIN", self.pub):
            with self.assertRaises(ValueError):
                release.publication_guard(b"same version replacement", True)

    def test_unpublished_and_no_pin(self):
        with patch.object(release, "fetch", side_effect=ValueError("HTTP 404")):
            with self.assertRaises(ValueError):
                release.download(self.root)
        with patch.object(policy, "PIN", self.root / "missing"):
            with self.assertRaises(ValueError):
                policy.public_key()
        with patch.object(policy, "PIN", self.pub):
            with self.assertRaises(ValueError):
                release.verify(self.signed(), self.dmg)

    def test_config(self):
        policy.check_version()
        self.assertEqual(policy.sha(policy.ROOT / policy.LICENSE), policy.LICENSE_SHA)
        for key in ("SURequireSignedFeed", "SURequireFeedBundleIdentifier", "SUVerifyUpdateBeforeExtraction"):
            self.assertIs(policy.REQUIRED[key], True)
        for key in ("SUEnableAutomaticChecks", "SUAutomaticallyUpdate", "SUAllowsAutomaticUpdates",
                    "SUAllowsPackageUpdates", "SUEnableJavaScript", "SUEnableSystemProfiling"):
            self.assertIs(policy.REQUIRED[key], False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
