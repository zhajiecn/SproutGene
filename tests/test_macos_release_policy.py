"""Run in the desktop test environment, without distribution credentials."""
import base64
import plistlib

import pytest

from tests.test_readline_packaging import inspector, synthetic_bundle
from sproutgene.platform import macos_updater as app


@pytest.mark.parametrize("version", ["0.3.3", "0.3.10", "1.0.0"])
def test_future_build_never_started(tmp_path, monkeypatch, version):
    module = inspector()
    bundle, _, _, calls = synthetic_bundle(module, tmp_path, monkeypatch, version)
    result = module.validate(bundle)
    assert not result["passed"] and not result["safe_diagnostic_version"] and not calls


def test_bad_config_no_diagnostics(tmp_path, monkeypatch):
    module = inspector()
    bundle, _, physical, calls = synthetic_bundle(module, tmp_path, monkeypatch, "0.3.1")
    physical["macho"] = [{"path": "MacOS/SproutGene", "architectures": ["arm64"]}]
    pub = tmp_path / "key.pub"
    pub.write_text(base64.b64encode(bytes(range(32))).decode())
    report = module.validate(bundle, test_public=pub)
    assert report["safe_diagnostic_version"] and not report["updater_valid"]
    assert not report["passed"] and not calls


def test_architecture_exception_is_narrow():
    module = inspector()
    row = dict(path="Frameworks/Sparkle.framework/Versions/B/Sparkle", architectures=["arm64", "x86_64"])
    physical = dict(macho=[row], architectures=row["architectures"])
    assert module.arm64_inventory(physical, True)
    assert not module.arm64_inventory(physical, False)
    row["path"] = "MacOS/SproutGene"
    assert not module.arm64_inventory(physical, True)


def test_rehearsal_does_not_start_network(tmp_path, monkeypatch):
    info = dict(app.REQUIRED, SUFeedURL=app.FEED, CFBundleIdentifier=app.PRODUCT_ID,
                SUPublicEDKey=base64.b64encode(bytes(range(32))).decode(), SGUpdateRehearsal=True,
                CFBundleVersion=app.__version__, CFBundleShortVersionString=app.__version__,
                SUScheduledCheckInterval=86400, SUSignedFeedFailureExpirationInterval=0)
    (tmp_path / "Contents").mkdir()
    (tmp_path / "Contents/Info.plist").write_bytes(plistlib.dumps(info))
    assert app.valid_bundle(info)
    with pytest.raises(ValueError, match="configuration"):
        app.Sparkle(tmp_path)
