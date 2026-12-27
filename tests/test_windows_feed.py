import json
import time
import pytest
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from sproutgene.platform import windows_feed as feed
from sproutgene.platform.windows_build import classify
from scripts.sign_windows_update import sign


@pytest.fixture
def signed(tmp_path, monkeypatch):
    key = Ed25519PrivateKey.generate()
    monkeypatch.setattr(feed, "KEYS", {"test": key.public_key().public_bytes_raw()})
    private = tmp_path / "test.key"
    private.write_bytes(key.private_bytes_raw())
    for kind in ("setup", "portable"):
        (tmp_path / feed.filename(feed.BUILD, kind)).write_bytes(b"abc")
    tag = "windows-v0.3.3-preview.2"
    sign(tmp_path, tag, 8, "测试", private, "test", 1)
    raw = (tmp_path / feed.MANIFEST).read_bytes()
    assets = [{"name": p.name, "state": "uploaded"} for p in tmp_path.glob("*") if p != private]
    row = dict(tag_name=tag, draft=False, assets=assets)
    def get(url, limit):
        if url.startswith(feed.API):
            if url.endswith("page=1"):
                return json.dumps([{"tag_name":"v9.0.0"},dict(row,draft=True)]*25).encode()
            return json.dumps([row]).encode()
        return (tmp_path / url.split("/")[-1]).read_bytes()
    return key, row, json.loads(raw), get


def test_versions_and_distributions(tmp_path):
    assert feed.version("0.3.3.10") > feed.version("0.3.3.2") > feed.version("0.3.3.1")
    for v in ("0.3.3", "0.3.3.02", "0.3.3.2a", "0.3.3.65536"):
        with pytest.raises(ValueError):
            feed.version(v)
    uninstall = tmp_path / "unins000.exe"
    uninstall.touch()
    args = (str(tmp_path), str(tmp_path), str(uninstall), feed.BUILD)
    assert classify(tmp_path/"app", *args) == "setup"
    assert classify(tmp_path/"other"/"app", *args) == "portable"
    assert classify(tmp_path/"app", "", *args[1:]) == "unknown"


def test_paging_replay_and_missing_assets(tmp_path, signed):
    key, row, data, get = signed
    assert feed.discover(tmp_path, get).build == feed.BUILD
    assert feed.discover(tmp_path, lambda *a: b"[]") is None
    for serial in (7, 8):
        raw = json.dumps(dict(data, serial=serial)).encode()
        (tmp_path/feed.MANIFEST).write_bytes(raw)
        (tmp_path/(feed.MANIFEST+".sig")).write_bytes(key.sign(raw))
        with pytest.raises(feed.InvalidUpdate):
            feed.discover(tmp_path, get)
    row["assets"] = [a for a in row["assets"] if not a["name"].endswith(".sig")]
    with pytest.raises(feed.InvalidUpdate, match="附件"):
        feed.discover(tmp_path, get)


@pytest.mark.parametrize("field,value", [("arch","arm64"),("product","mac"),("key","x"),
    ("tag","v0.3.3"), ("minimum","1.0.0.0"), ("channel","stable"),("expires",1)])
def test_wrong_manifest(signed, field, value):
    key,row,data,get = signed
    raw = json.dumps(dict(data, **{field:value})).encode()
    with pytest.raises(feed.InvalidUpdate):
        feed.verify(raw, key.sign(raw), row["tag_name"])


def test_reject_tampering_and_redirects(signed):
    key,row,data,get = signed
    with pytest.raises(feed.InvalidUpdate, match="签名"):
        feed.verify(b"{}", key.sign(b"other"), row["tag_name"])
    for url in ("http://github.com", "https://github.com.attacker.invalid", "file:///local"):
        with pytest.raises(feed.InvalidUpdate):
            feed.safe_url(url)


def test_download_tamper_retry_cancel_and_zip(signed, tmp_path, monkeypatch):
    import hashlib
    from io import BytesIO
    import zipfile
    key, row, d, get = signed
    monkeypatch.setattr(feed, "BUILD", "0.3.3.1")
    d["minimum"] = feed.BUILD
    buffer = BytesIO()
    with zipfile.ZipFile(buffer, "w") as z:
        z.writestr("SproutGene/SproutGene.exe", b"MZ"+bytes(58)+b"@\0\0\0PE\0\0\x64\x86")
    content = buffer.getvalue()
    d["portable"].update(size=len(content), sha256=hashlib.sha256(content).hexdigest())
    raw = json.dumps(d).encode()
    entry = feed.verify(raw, key.sign(raw), row["tag_name"])
    root = tmp_path/"updates"
    feed.atomic(root/"highest.json", json.dumps(entry.stamp).encode())
    path = feed.payload(root, entry, "portable")
    path.parent.mkdir()
    path.write_bytes(b"old")
    def attempt(data, cancel=False):
        return feed.download(root, entry, "portable", lambda:cancel, lambda value:None,
                             read=lambda *args:[data])
    for bad in (content[:-1], content[::-1], content+b"x"):
        with pytest.raises(feed.InvalidUpdate):
            attempt(bad)
        assert path.read_bytes() == b"old"
    with pytest.raises(InterruptedError):
        attempt(content, True)
    assert not list(path.parent.glob("*.part"))
    assert attempt(content).read_bytes() == content
    path.write_bytes(content[::-1])
    assert attempt(content).read_bytes() == content
