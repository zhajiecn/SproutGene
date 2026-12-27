"""Read-only public Windows release feed. No editor or Qt dependencies."""
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile
import time
from urllib.parse import urlsplit
from urllib.request import build_opener, HTTPRedirectHandler, Request
from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey

if __package__:
    from .windows_build import BUILD, PRODUCT
    from .windows_keys import KEYS
else:  # Standalone installer supervisor.
    from windows_build import BUILD, PRODUCT
    from windows_keys import KEYS

REPO = "zhajiecn/SproutGene"
RELEASES = f"https://github.com/{REPO}/releases"
API = f"https://api.github.com/repos/{REPO}/releases"
MANIFEST = "windows-x64-update.json"
TAG = re.compile(r"windows-v[0-9]+\.[0-9]+\.[0-9]+-preview\.[0-9]+")
HOSTS = {"api.github.com", "github.com", "release-assets.githubusercontent.com",
         "objects.githubusercontent.com", "github-releases.githubusercontent.com"}


class InvalidUpdate(ValueError):
    pass


def require(ok, reason="更新清单不符合 Windows 发布规则"):
    if not ok:
        raise InvalidUpdate(reason)


def version(text):
    require(isinstance(text, str) and re.fullmatch(r"(?:0|[1-9][0-9]{0,4})(?:\.(?:0|[1-9][0-9]{0,4})){3}", text))
    parts = tuple(map(int, text.split(".")))
    require(max(parts) <= 65535)
    return parts


def filename(build, kind):
    suffix = {"setup": "-Setup.exe", "portable": ".zip"}[kind]
    return f"SproutGene-{build}-Windows-x64{suffix}"


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        finally:
            f.close()
    try:
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def safe_url(url):
    u = urlsplit(url)
    require(u.scheme == "https" and u.netloc.lower() in HOSTS, "已拒绝非 GitHub 更新地址")
    return url


class Redirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return super().redirect_request(req, fp, code, msg, headers, safe_url(newurl))


def chunks(url, limit, cancelled=lambda: False, timeout=15):
    request = Request(safe_url(url), headers={"User-Agent": "SproutGene-Windows-Update",
                                             "Accept-Encoding": "identity"})
    with build_opener(Redirect()).open(request, timeout=timeout) as response:
        safe_url(response.url)
        require(response.status == 200 and int(response.headers.get("Content-Length", 0)) <= limit,
                "更新文件大小或响应异常")
        while True:
            if cancelled():
                raise InterruptedError()
            block = response.read(min(limit + 1, 256 * 1024))
            if not block:
                break
            limit -= len(block)
            require(limit >= 0, "更新文件超过限制")
            yield block


def fetch(url, limit):
    return b"".join(chunks(url, limit))


@dataclass(frozen=True)
class Release:
    data: dict
    raw: bytes
    signature: bytes

    @property
    def build(self):
        return self.data["build"]

    @property
    def stamp(self):
        return [self.data["serial"], hashlib.sha256(self.raw).hexdigest()]

    def url(self, kind):
        return f"{RELEASES}/download/{self.data['tag']}/{filename(self.build, kind)}"


def verify(raw, signature, tag, now=None):
    require(len(raw) <= 65536 and len(signature) == 64 and TAG.fullmatch(tag))
    for key_id, key in KEYS.items():
        try:
            Ed25519PublicKey.from_public_bytes(key).verify(signature, raw)
            break
        except InvalidSignature:
            continue
    else:
        raise InvalidUpdate("更新清单签名无效，已停止更新")
    d = json.loads(raw.decode("utf-8"))
    require(isinstance(d, dict) and d.get("key") == key_id and d.get("schema") == 1
            and d.get("product") == PRODUCT and d.get("tag") == tag
            and d.get("channel") == "preview" and d.get("arch") == "x64")
    require(all(type(d.get(k)) is int and d[k] > 0 for k in ("serial", "issued", "expires", "min_os")))
    now = time.time() if now is None else now
    require(d["issued"] <= now + 300 and d["issued"] < d["expires"] and now < d["expires"],
            "更新清单已过期或本机时间不正确")
    require(isinstance(d.get("notes"), str) and len(d["notes"]) <= 8000)
    require(version(d.get("minimum")) <= version(BUILD), "请从 Windows 发布页手动安装新版更新器")
    build = version(d.get("build"))
    require(tag.split("-")[1] == "v" + ".".join(map(str, build[:3])))
    for kind in ("setup", "portable"):
        a = d.get(kind)
        require(isinstance(a, dict) and a.get("name") == filename(d["build"], kind)
                and type(a.get("size")) is int and 0 < a["size"] <= 1024**3
                and isinstance(a.get("sha256"), str) and re.fullmatch("[a-f0-9]{64}", a["sha256"]))
    return Release(d, raw, signature)


def discover(root, get=fetch):
    releases = {}
    for page in range(1, 11):
        rows = json.loads(get(f"{API}?per_page=50&page={page}", 4 * 1024**2))
        require(isinstance(rows, list))
        for row in rows:
            tag = row["tag_name"]
            if row.get("draft") or not TAG.fullmatch(tag):
                continue
            names = [a["name"] for a in row["assets"] if a.get("state") == "uploaded"]
            if MANIFEST not in names and MANIFEST+".sig" not in names:
                continue
            rank = tuple(map(int, re.findall("[0-9]+", tag)))
            require(rank not in releases, "更新标签冲突")
            releases[rank] = (tag, names)
        if len(rows) < 50:
            break
    else:
        raise InvalidUpdate("发布列表过长，未完成检查")
    if not releases:
        return None
    # Only fetch the current manifest. Older releases may have expired keys.
    tag, names = releases[max(releases)]
    require(names.count(MANIFEST) == names.count(MANIFEST+".sig") == 1, "更新签名附件不完整")
    url = f"{RELEASES}/download/{tag}/{MANIFEST}"
    best = verify(get(url, 65536), get(url+".sig", 64), tag)
    require(all(names.count(best.data[k]["name"]) == 1 for k in ("setup", "portable")),
            "Windows 发布附件不完整")
    marker = root / "highest.json"
    if marker.exists():
        previous = json.loads(marker.read_bytes())
        require(best.stamp == previous or best.stamp[0] > previous[0], "检测到重复或旧版更新清单")
    atomic(marker, json.dumps(best.stamp).encode())
    return best


def validate_payload(path, entry, kind):
    import zipfile
    import struct
    import sys
    from pathlib import PureWindowsPath
    asset = entry.data[kind]
    require(path.stat().st_size == asset["size"], "下载不完整，请重新下载")
    with path.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == asset["sha256"],
                "文件校验失败，已停止安装")
    if kind == "setup":
        if __package__:
            from .windows_build import file_version
        else:
            from windows_build import file_version
        require(sys.platform == "win32" and file_version(path) == entry.build, "安装器版本不匹配")
    else:
        with zipfile.ZipFile(path) as z:
            require(sum(f.file_size for f in z.infolist()) < 4 * 1024**3)
            seen = set()
            for f in z.infolist():
                name = PureWindowsPath(f.filename)
                require(not name.drive and not name.root and ".." not in name.parts
                        and ":" not in f.filename and name.parts[:1] == ("SproutGene",)
                        and name not in seen and (f.external_attr >> 28) != 10,
                        "便携包包含异常路径")
                seen.add(name)
            require(z.testzip() is None, "便携包损坏")
            with z.open("SproutGene/SproutGene.exe") as exe:
                header = exe.read(64)
                require(len(header) == 64 and header[:2] == b"MZ")
                exe.seek(struct.unpack_from("<I", header, 60)[0])
                require(exe.read(6) == b"PE\0\0\x64\x86", "便携包不适用于 Windows x64")


def payload(root, entry, kind):
    return root / entry.stamp[1] / filename(entry.build, kind)


def download(root, entry, kind, cancelled, progress, read=chunks):
    import shutil
    require(version(entry.build) > version(BUILD), "本机版本已更新")
    verify(entry.raw, entry.signature, entry.data["tag"])
    path = payload(root, entry, kind)
    path.parent.mkdir(parents=True, exist_ok=True)
    require(path.parent.resolve() == root.resolve() / entry.stamp[1])
    if path.exists() and not path.is_symlink():
        try:
            validate_payload(path, entry, kind)
            return path
        except (InvalidUpdate, OSError):
            pass
    size = entry.data[kind]["size"]
    require(shutil.disk_usage(path.parent).free >= size + 32 * 1024**2, "磁盘空间不足")
    fd, name = tempfile.mkstemp(dir=path.parent, suffix=".part")
    tmp = Path(name)
    try:
        received = 0
        with os.fdopen(fd, "wb") as stream:
            for block in read(entry.url(kind), size, cancelled):
                if cancelled():
                    raise InterruptedError()
                received += len(block)
                require(received <= size)
                stream.write(block)
                progress(min(99, received * 100 // size))
            stream.flush()
            os.fsync(stream.fileno())
        validate_payload(tmp, entry, kind)
        require(json.loads((root/"highest.json").read_bytes()) == entry.stamp,
                "可用版本已变化，请重新检查")
        if cancelled():
            raise InterruptedError()
        tmp.replace(path)
        progress(100)
        return path
    finally:
        tmp.unlink(missing_ok=True)
