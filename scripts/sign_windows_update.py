"""Offline signing of two already tested Windows artifacts. Never uploads files."""
import argparse
import hashlib
import json
from pathlib import Path
import time

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from sproutgene.platform import windows_feed as feed


def sign(directory, tag, serial, notes, keyfile, key_id, days):
    key = Ed25519PrivateKey.from_private_bytes(keyfile.read_bytes())
    if feed.KEYS.get(key_id) != key.public_key().public_bytes_raw():
        raise ValueError("Wrong Windows signing identity")
    now = int(time.time())
    doc = dict(schema=1, product=feed.PRODUCT, channel="preview", arch="x64", key=key_id,
               build=feed.BUILD, tag=tag, serial=serial, notes=notes, issued=now,
               expires=now + days * 86400, min_os=22000, minimum="0.3.3.2")
    for kind in ("setup", "portable"):
        p = directory / feed.filename(feed.BUILD, kind)
        with p.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        doc[kind] = dict(name=p.name, size=p.stat().st_size, sha256=digest)
    raw = json.dumps(doc, ensure_ascii=False, sort_keys=True).encode()
    sig = key.sign(raw)
    feed.verify(raw, sig, tag)
    feed.atomic(directory / feed.MANIFEST, raw)
    feed.atomic(directory / (feed.MANIFEST + ".sig"), sig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--serial", required=True, type=int)
    parser.add_argument("--notes", required=True, type=Path)
    parser.add_argument("--key", required=True, type=Path)
    parser.add_argument("--key-id", default="win-01")
    parser.add_argument("--days", default=180, type=int)
    args = parser.parse_args()
    sign(args.directory, args.tag, args.serial, args.notes.read_text(encoding="utf-8"),
         args.key, args.key_id, args.days)
