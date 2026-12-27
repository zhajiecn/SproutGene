"""Disposable Windows CI only. Build a second, non-distributable test client."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from sproutgene.platform import windows_feed as feed

ROOT = Path.cwd()
RUN = ROOT / ".local/windows/runs"
LAB = RUN / "lab"
CLIENT = LAB / "client"


def change(name, old, new):
    path = CLIENT / name
    text = path.read_text(encoding="utf-8")
    assert old in text
    path.write_text(text.replace(old, new), encoding="utf-8")


def prepare():
    LAB.mkdir()
    CLIENT.mkdir()
    for name in ("sproutgene", "assets", "installer", "scripts", "third_party"):
        shutil.copytree(ROOT/name, CLIENT/name,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".git"))
    for name in ("SproutGene.windows.spec", "LICENSE", "USER_AGREEMENT.md", "test_plasmid.gb"):
        shutil.copyfile(ROOT/name, CLIENT/name)
    key = Ed25519PrivateKey.generate()
    public = key.public_key().public_bytes_raw().hex()
    assert bytes.fromhex(public) not in feed.KEYS.values()
    (CLIENT/"sproutgene/platform/windows_keys.py").write_text(
        f'KEYS = {{"lab": bytes.fromhex("{public}")}}\n', encoding="ascii")
    change("sproutgene/platform/windows_build.py", 'BUILD = "0.3.3.2"', 'BUILD = "0.3.3.1"')
    change("installer/windows/version.txt", "0.3.3.2", "0.3.3.1")
    change("installer/windows/version.txt", "0, 3, 3, 2", "0, 3, 3, 1")
    now = int(time.time())
    data = dict(schema=1, key="lab", product=feed.PRODUCT, channel="preview", arch="x64",
                serial=123, tag="windows-v0.3.3-preview.2", issued=now, expires=now+7200,
                notes="Windows CI only", minimum="0.3.3.1", min_os=22000, build=feed.BUILD)
    for kind in ("setup", "portable"):
        name = feed.filename(feed.BUILD, kind)
        path = ROOT/"windows-download"/name
        with path.open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
        data[kind] = dict(name=name, size=path.stat().st_size, sha256=digest)
        shutil.copyfile(path, LAB/name)
    raw = json.dumps(data).encode()
    (LAB/feed.MANIFEST).write_bytes(raw)
    (LAB/(feed.MANIFEST+".sig")).write_bytes(key.sign(raw))
    rows = [dict(tag_name=data["tag"], draft=False, assets=[
        dict(name=name, state="uploaded") for name in
        (feed.MANIFEST, feed.MANIFEST+".sig", data["setup"]["name"], data["portable"]["name"])])]
    (LAB/"releases.json").write_text(json.dumps(rows), encoding="utf-8")
    mock = '''
def chunks(url, limit, cancelled=lambda: False, timeout=15):
    source = Path(os.environ["SG_REHEARSAL"]) / (
        "releases.json" if url.startswith(API) else url.split("/")[-1])
    with source.open("rb") as f:
        while block := f.read(262144):
            yield block

'''
    change("sproutgene/platform/windows_feed.py", "def fetch(url, limit):", mock+"def fetch(url, limit):")
    change("scripts/windows_update_helper.py", '    except Exception:', """    except Exception:
        import traceback
        (Path(os.environ["SG_REHEARSAL"])/"helper-error.log").write_text(
            traceback.format_exc(), encoding="utf-8")""")
    change("sproutgene/main.py", "        updates.start()", """        from pathlib import Path
        lab = Path(os.environ["SG_REHEARSAL"])
        mode = os.environ["SG_ACTION"]
        updates.root = lab / mode
        updates.settings.clear()
        updates.settings.setValue("introduced", 1)
        window._recovery_enabled = False
        window._recovery_pending = False
        def exercise():
            def log(text):
                with (lab/(mode+".log")).open("a", encoding="utf-8") as f:
                    f.write(text+chr(10))
            if updates.panel is None:
                log("distribution "+updates.kind)
                updates.open(True)
            elif not updates.job:
                log(updates.panel.status.text())
                if "失败" in updates.panel.status.text():
                    app.exit(10)
                    return
                if not updates.entry or updates.kind != "setup":
                    app.exit(9)
                    return
                if not updates.ready:
                    updates.download()
                elif mode == "exit":
                    updates.queue()
                    window.close()
                    return
                else:
                    updates.install()
                    return
            QTimer.singleShot(300,exercise)
        QTimer.singleShot(900,exercise)""")
    change("sproutgene/main.py", "window = MainWindow(restore_session=True)",
           "window = MainWindow(restore_session=False)")
    subprocess.run([sys.executable, "scripts/build_windows.py", ".local/windows/runs/probe"],
                   check=True, cwd=CLIENT)
    print("PASS separate A client with ephemeral key. B package was frozen before key generation.")


if __name__ == "__main__":
    if (sys.platform != "win32" or os.environ.get("CI_MACHINE") != "github-hosted"
            or os.environ.get("GITHUB_ACTIONS") != "true" or ROOT.name != "SproutGene_windows"):
        raise SystemExit("Disposable CI only")
    prepare()
