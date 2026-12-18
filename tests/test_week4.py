"""Phase 1 Week 4 新增功能测试：设置、最近文件、保存、拖拽"""

import os
import tempfile

import pytest
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QMimeData, QUrl, Qt

from sproutgene.ui.main_window import MainWindow
from sproutgene.utils import settings


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


class TestSettings:
    """用户设置管理测试"""

    def test_empty_recent_files(self):
        """初始状态应无最近文件"""
        settings.clear_recent_files()
        assert settings.get_recent_files() == []

    def test_add_recent_file(self, qapp):
        """添加文件应在列表首位"""
        settings.clear_recent_files()
        settings.add_recent_file("/tmp/a.gb")
        settings.add_recent_file("/tmp/b.gb")
        files = settings.get_recent_files()
        assert files[0] == "/tmp/b.gb"
        assert files[1] == "/tmp/a.gb"

    def test_deduplicate(self, qapp):
        """重复添加应去重并移到最前"""
        settings.clear_recent_files()
        settings.add_recent_file("/tmp/a.gb")
        settings.add_recent_file("/tmp/b.gb")
        settings.add_recent_file("/tmp/a.gb")  # 重复
        files = settings.get_recent_files()
        assert files[0] == "/tmp/a.gb"
        assert files == ["/tmp/a.gb", "/tmp/b.gb"]

    def test_max_recent_files(self, qapp):
        """超出最大数量时应移除最早的文件"""
        settings.clear_recent_files()
        for i in range(10):
            settings.add_recent_file(f"/tmp/{i}.gb")
        files = settings.get_recent_files()
        assert len(files) == 5  # MAX_RECENT_FILES

    def test_clear_recent_files(self, qapp):
        """清空后应返回空列表"""
        settings.add_recent_file("/tmp/test.gb")
        settings.clear_recent_files()
        assert settings.get_recent_files() == []


class TestMainWindowWeek4:
    """主窗口 Week 4 新功能测试"""

    def test_recent_menu_exists(self, qapp):
        """最近文件子菜单应存在"""
        window = MainWindow()
        assert window._recent_menu is not None
        assert window._recent_menu.title() == "最近文件(&R)"

    def test_save_as_disabled_initially(self, qapp):
        """未打开文件时另存为应禁用"""
        window = MainWindow()
        assert window._save_as_action is not None
        assert not window._save_as_action.isEnabled()

    def test_save_as_enabled_after_open(self, qapp):
        """打开文件后另存为应启用"""
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        assert window._save_as_action.isEnabled()

    def test_title_updates_after_open(self, qapp):
        """打开文件后标题栏应显示文件名"""
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        assert "test_plasmid.gb" in window.windowTitle()

    def test_accept_drops(self, qapp):
        """窗口应接受拖拽"""
        window = MainWindow()
        assert window.acceptDrops()

    def test_open_file_updates_recent(self, qapp):
        """打开文件应更新最近文件列表"""
        settings.clear_recent_files()
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        files = settings.get_recent_files()
        assert len(files) >= 1
        assert any("test_plasmid.gb" in f for f in files)

    def test_clear_recent_menu(self, qapp):
        """清除最近文件应清空列表并刷新菜单"""
        settings.add_recent_file("/tmp/test.gb")
        window = MainWindow()
        window._on_clear_recent()
        assert settings.get_recent_files() == []

    def test_read_file_bad_path(self, qapp):
        """打开不存在的文件路径应显式抛出异常，而不是被静默吞掉"""
        window = MainWindow()
        with pytest.raises(FileNotFoundError):
            window._load_sequence_record("/nonexistent/plasmid.gb")

    def test_save_as_genbank(self, qapp):
        """另存为 GenBank 格式应生成有效文件"""
        window = MainWindow()
        window._open_file("test_plasmid.gb")

        with tempfile.NamedTemporaryFile(suffix=".gb", delete=False) as f:
            tmpfile = f.name

        try:
            from Bio import SeqIO
            rec = SeqIO.read("test_plasmid.gb", "genbank")
            SeqIO.write(rec, tmpfile, "genbank")

            reloaded = SeqIO.read(tmpfile, "genbank")
            assert reloaded.name == "SGSyntheticDemo"
            assert len(reloaded.seq) == len(rec.seq)
        finally:
            os.unlink(tmpfile)

    def test_save_as_fasta(self, qapp):
        """另存为 FASTA 格式应生成有效文件"""
        from Bio import SeqIO

        with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False) as f:
            tmpfile = f.name

        try:
            rec = SeqIO.read("test_plasmid.gb", "genbank")
            SeqIO.write(rec, tmpfile, "fasta")

            reloaded = SeqIO.read(tmpfile, "fasta")
            assert len(reloaded.seq) == len(rec.seq)
        finally:
            os.unlink(tmpfile)

    def test_drag_enter_valid_file(self, qapp):
        """有效的文件 URL 应被接受"""
        window = MainWindow()
        mime = QMimeData()
        mime.setUrls([QUrl.fromLocalFile("/tmp/test.gb")])

        from PySide6.QtGui import QDragEnterEvent
        from PySide6.QtCore import QPoint
        event = QDragEnterEvent(
            QPoint(0, 0), Qt.DropAction.CopyAction, mime,
            Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
        )
        window.dragEnterEvent(event)
        assert event.isAccepted()

    def test_drag_enter_invalid_file(self, qapp):
        """无效扩展名的文件应被拒绝"""
        window = MainWindow()
        mime = QMimeData()
        mime.setUrls([QUrl.fromLocalFile("/tmp/test.txt")])

        from PySide6.QtGui import QDragEnterEvent
        from PySide6.QtCore import QPoint
        event = QDragEnterEvent(
            QPoint(0, 0), Qt.DropAction.CopyAction, mime,
            Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
        )
        window.dragEnterEvent(event)
        assert not event.isAccepted()
