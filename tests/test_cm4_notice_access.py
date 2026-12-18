"""Recipient-visible original notices, including upstream AUTHORS licenses."""
from sproutgene.ui import third_party_notices as notices


def test_overview_and_nonextension_license_are_reachable(tmp_path, monkeypatch, stable_qapplication):
    (tmp_path / "CM4").mkdir()
    (tmp_path / "CM4/OVERVIEW.md").write_text("# 总说明\n精确源码与数据通知", encoding="utf-8")
    (tmp_path / "THIRD_PARTY_NOTICES_Qt_PySide.md").write_text("# Qt 通知", encoding="utf-8")
    (tmp_path / "CM4/AUTHORS").write_text("Original author and complete license", encoding="utf-8")
    (tmp_path / "CM4/sample.html").write_text('<script>not executed</script>', encoding="utf-8")
    monkeypatch.setattr(notices, "ASSET_ROOT", tmp_path)
    dialog = notices.ThirdPartyNoticesDialog()
    try:
        assert dialog.files.currentData() == "CM4/OVERVIEW.md"
        assert "精确源码与数据通知" in dialog.browser.toPlainText()
        paths = [dialog.files.itemData(i) for i in range(dialog.files.count())]
        assert paths.count("CM4/OVERVIEW.md") == 1
        assert paths.count("THIRD_PARTY_NOTICES_Qt_PySide.md") == 1
        dialog.files.setCurrentIndex(paths.index("CM4/AUTHORS"))
        assert dialog.browser.toPlainText() == "Original author and complete license"
        dialog.files.setCurrentIndex(paths.index("CM4/sample.html"))
        assert dialog.browser.toPlainText() == '<script>not executed</script>'
        assert not dialog.browser.openLinks() and not dialog.browser.openExternalLinks()
        (tmp_path / "CM4/AUTHORS").unlink()
        dialog.files.setCurrentIndex(paths.index("CM4/AUTHORS"))
        assert "许可材料缺失" in dialog.browser.toPlainText()
    finally:
        dialog.close()
        dialog.deleteLater()
        stable_qapplication.processEvents()


def test_notice_search_navigation_empty_recovery_and_own_terms(tmp_path, monkeypatch, stable_qapplication):
    (tmp_path / "Application").mkdir()
    (tmp_path / "Application/LICENSE.txt").write_text("Own terms with LGPL exceptions", encoding="utf-8")
    (tmp_path / "Application/USER_AGREEMENT.md").write_text("# Agreement\nThird party rights retained", encoding="utf-8")
    (tmp_path / "Application/PRIVACY_NOTICE.md").write_text("# Privacy\nLocal files", encoding="utf-8")
    monkeypatch.setattr(notices, "ASSET_ROOT", tmp_path)
    dialog = notices.ThirdPartyNoticesDialog(selected_notice="Application/LICENSE.txt")
    try:
        assert dialog.browser.toPlainText() == "Own terms with LGPL exceptions"
        dialog.search.setText("application")
        assert len(dialog._matches) == 3 and dialog.files.count() == 5
        assert not dialog.previous.isEnabled() and dialog.next.isEnabled()
        dialog.next.click()
        assert "Third party rights retained" in dialog.browser.toPlainText()
        dialog.next.click()
        assert "Local files" in dialog.browser.toPlainText()
        assert not dialog.next.isEnabled()
        dialog.search.setText("missing-license-file")
        assert not dialog._matches and dialog.files.count() == 5
        assert "未找到匹配许可文件" in dialog.browser.toPlainText()
        assert not dialog.previous.isEnabled() and not dialog.next.isEnabled()
        dialog.search.clear()
        assert dialog.files.count() == 5
        assert dialog.files.findData("Application/LICENSE.txt") >= 0
        dialog.search.setText("privacy")
        assert len(dialog._matches) == 1 and dialog.files.count() == 5
        assert "Local files" in dialog.browser.toPlainText()
    finally:
        dialog.close()
        dialog.deleteLater()
        stable_qapplication.processEvents()


def test_requested_notice_cannot_read_outside_catalog(tmp_path, monkeypatch, stable_qapplication):
    assets = tmp_path / "assets"
    assets.mkdir()
    (tmp_path / "private.txt").write_text("outside secret", encoding="utf-8")
    monkeypatch.setattr(notices, "ASSET_ROOT", assets)
    dialog = notices.ThirdPartyNoticesDialog(selected_notice="../private.txt")
    try:
        assert dialog.files.currentData() == "CM4/OVERVIEW.md"
        assert "outside secret" not in dialog.browser.toPlainText()
    finally:
        dialog.close()
        dialog.deleteLater()
        stable_qapplication.processEvents()
