"""Sign on the release Mac. Verify using only a public key on CI or offline."""
import argparse
import base64
from datetime import datetime, timezone
from email.utils import format_datetime, parsedate_to_datetime
import hashlib
from pathlib import Path
import re
import subprocess
import tempfile
import urllib.error
import urllib.request
from urllib.parse import urlsplit
import xml.etree.ElementTree as ET

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
from macos_release_policy import (ASSETS, BASE, DMG, FEED, FEED_PATH, MINIMUM, PRODUCT_ID,
                                  VERSION, check_sdk, check_version, public_key, require, sha)

NS = "http://www.andymatuschak.org/xml-namespaces/sparkle"
ET.register_namespace("sparkle", NS)
SP = "{" + NS + "}"
SUMS = "SHA256SUMS.txt"
ACCOUNT = "cn.sproutgene.viewer.updates"
HOSTS = {"github.com", "release-assets.githubusercontent.com", "objects.githubusercontent.com"}


def safe_url(url, pages):
    u = urlsplit(url)
    require(u.scheme == "https" and u.netloc in ({"zhajiecn.github.io"} if pages else HOSTS)
            and not u.fragment, "Rejected download destination")


class Redirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        safe_url(newurl, urlsplit(req.full_url).hostname == "zhajiecn.github.io")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def fetch(url, limit, target=None):
    pages = url == FEED
    safe_url(url, pages)
    try:
        with urllib.request.build_opener(Redirect).open(url, timeout=90) as response:
            safe_url(response.url, pages)
            require(response.status == 200, "Unexpected HTTP response")
            if target is None:
                data = response.read(limit + 1)
                require(0 < len(data) <= limit, "Unexpected response size")
                return data
            with target.open("xb") as output:
                while block := response.read(1024 * 1024):
                    limit -= len(block)
                    require(limit >= 0, "Asset exceeds limit")
                    output.write(block)
    except urllib.error.HTTPError as exc:
        raise ValueError(f"Anonymous request returned HTTP {exc.code}") from None
    except OSError:
        raise ValueError("Anonymous HTTPS request failed") from None


def checksums(folder):
    return "".join(f"{sha(folder / n)}  {n}\n" for n in ASSETS).encode()


def check_assets(folder):
    require({p.name for p in folder.iterdir()} == set(ASSETS + [SUMS]) and
            all(p.is_file() and not p.is_symlink() and p.stat().st_size for p in folder.iterdir()),
            "Expected four regular release files")
    require((folder / SUMS).read_bytes() == checksums(folder), "Checksums differ")


def download(folder):
    for name in ASSETS + [SUMS]:
        fetch(BASE + name, 1024 * 1024 * 1024 if name != SUMS else 4096, folder / name)
    check_assets(folder)


def signature(data):
    require(len(data) < 32000, "Unexpected feed size")
    match = re.search(rb"<!-- sparkle-signatures:\nedSignature: ([A-Za-z0-9+/]{86}==)\nlength: ([0-9]+)\n-->\n?\Z", data)
    require(match and int(match[2]) == match.start(), "Bad signed length")
    return data[:match.start()], base64.b64decode(match[1], validate=True)


def parse_signed(data, key):
    body, sig = signature(data)
    key.verify(sig, body)
    require(b"<!" not in body and body.count(b"<?") == 1, "Unexpected XML directives")
    return ET.fromstring(body)


def make_feed(size, sig, notes, date, rehearsal):
    require(0 < len(notes) <= 1200 and
            re.search(r'[\u4e00-\u9fff]', notes) and not re.search(r'[<>]|://|www\.|localhost|127\.0\.', notes, re.I),
            "Provide short plain Chinese release notes without links")
    require(parsedate_to_datetime(date).tzinfo is not None, "Publication date needs a timezone")
    rss = ET.Element("rss", version="2.0")
    channel = ET.SubElement(rss, "channel")
    title = "SproutGene macOS arm64 Preview" + (" (Rehearsal)" if rehearsal else "")
    ET.SubElement(channel, "title").text = title
    ET.SubElement(channel, SP+"bundleIdentifier").text = PRODUCT_ID
    item = ET.SubElement(channel, "item")
    for name, value in (("title", f"SproutGene {VERSION}"), ("pubDate", date),
                        ("description", notes), (SP+"version", VERSION),
                        (SP+"shortVersionString", VERSION), (SP+"minimumSystemVersion", MINIMUM)):
        ET.SubElement(item, name).text = value
    ET.SubElement(item, "enclosure", {"url": BASE+DMG, "length": str(size),
                                    "type": "application/octet-stream", SP+"edSignature": sig})
    return rss


def verify(data, dmg, test_public=None):
    check_version()
    key = Ed25519PublicKey.from_public_bytes(base64.b64decode(public_key(test_public)))
    rss = parse_signed(data, key)
    item = rss.find("./channel/item")
    require(item is not None and item.find("enclosure") is not None and dmg.name == DMG,
            "Missing full update")
    sig = item.find("enclosure").get(SP+"edSignature", "")
    expected = make_feed(dmg.stat().st_size, sig, item.findtext("description", ""),
                         item.findtext("pubDate", ""), test_public is not None)
    require(ET.tostring(rss) == ET.tostring(expected), "Unexpected channel, metadata or attachment")
    key.verify(base64.b64decode(sig, validate=True), dmg.read_bytes())


def sign(sdk, dmg, notes, test_public=None, test_key=None):
    check_sdk(sdk)
    require(bool(test_public) == bool(test_key), "Test credentials must be paired")
    cmd = [sdk/"bin/sign_update"]
    if test_key:
        require(not test_key.is_symlink() and not test_key.stat().st_mode & 0o077,
                "Test key must be private")
        cmd += ["-f", test_key.resolve(strict=True)]
    else:
        cmd += ["--account", ACCOUNT]
    sig = subprocess.check_output([*cmd, "-p", dmg], text=True).strip()
    xml = make_feed(dmg.stat().st_size, sig, notes, format_datetime(datetime.now(timezone.utc)),
                    test_public is not None)
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"appcast.xml"
        path.write_bytes(ET.tostring(xml, encoding="utf-8", xml_declaration=True))
        subprocess.run([*cmd, "--disable-signing-warning", path], check=True)
        subprocess.run([*cmd, "--verify", path], check=True)
        subprocess.run([*cmd, "--verify", dmg, sig], check=True)
        data = path.read_bytes()
    verify(data, dmg, test_public)
    return data


def stage(data, dmg, dest, test_public=None):
    verify(data, dmg, test_public)
    dest.mkdir(parents=True, exist_ok=False)
    file = dest / FEED_PATH
    file.parent.mkdir(parents=True)
    with file.open("xb") as f:
        f.write(data)
    require([p for p in dest.rglob("*") if p.is_symlink() or not p.is_dir()] == [file] and
            file.read_bytes() == data, "Invalid Pages artifact")


def publication_guard(data, first):
    # Only a confirmed 404 can initialize an empty channel.
    try:
        old = fetch(FEED, 32000)
    except ValueError as e:
        if first and str(e) == "Anonymous request returned HTTP 404":
            return
        raise
    if old == data:
        return
    prior = parse_signed(old, Ed25519PublicKey.from_public_bytes(base64.b64decode(public_key())))
    channel = prior.find("channel")
    require(channel is not None and channel.findtext(SP+"bundleIdentifier") == PRODUCT_ID,
            "Previous feed identity mismatch")
    versions = [i.findtext(SP+"version", "") for i in channel.findall("item")]
    require(versions and all(re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", v) and
                             tuple(map(int, v.split("."))) < tuple(map(int, VERSION.split(".")))
                             for v in versions), "Existing feed must be older or identical")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["sign", "verify", "stage", "online"])
    parser.add_argument("--xml", type=Path, required=True)
    parser.add_argument("--assets", type=Path)
    parser.add_argument("--sdk", type=Path)
    parser.add_argument("--notes", type=Path)
    parser.add_argument("--test-public", type=Path)
    parser.add_argument("--test-key", type=Path)
    parser.add_argument("--pages", type=Path)
    parser.add_argument("--first", action="store_true")
    args = parser.parse_args()
    check_version()
    public_key(args.test_public)
    require(not args.test_key or args.test_public, "Missing test public key")
    with tempfile.TemporaryDirectory() as tmp:
        remote = Path(tmp)
        if args.action in ("sign", "verify"):
            require(args.assets, "Specify release files")
            check_assets(args.assets)
            dmg = args.assets / DMG
        if args.action == "sign":
            from build_macos_dmg import verify_image
            require(args.sdk and args.notes, "Specify SDK and notes")
            verify_image(dmg, VERSION, args.test_public)
            if not args.test_public:
                download(remote)
                require(checksums(remote) == checksums(args.assets), "Public release differs")
            data = sign(args.sdk, dmg, args.notes.read_text().strip(), args.test_public, args.test_key)
            check_assets(args.assets)
            with args.xml.open("xb") as out:
                out.write(data)
        else:
            data = args.xml.read_bytes()
            if args.action == "verify":
                verify(data, dmg, args.test_public)
            elif args.test_public:
                require(args.action == "stage" and args.assets and args.pages, "Test stage only")
                check_assets(args.assets)
                stage(data, args.assets / DMG, args.pages, args.test_public)
            else:
                download(remote)
                verify(data, remote / DMG)
                if args.action == "online":
                    require(fetch(FEED, 32000) == data, "Published XML differs")
                else:
                    require(args.pages, "Missing Pages destination")
                    publication_guard(data, args.first)
                    stage(data, remote / DMG, args.pages)
    print(args.action, VERSION, "rehearsal" if args.test_public else "release",
          "XML SHA256", hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
