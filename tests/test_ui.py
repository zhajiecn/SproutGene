"""Phase 1: PyQt 6 UI 层测试"""

import pytest
from PySide6.QtWidgets import QApplication, QMenu
from PySide6.QtGui import QAction
from PySide6.QtCore import Qt

from sproutgene import __version__
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.about_dialog import AboutDialog


@pytest.fixture(scope="module")
def qapp():
    """模块级别的 QApplication，所有测试共享"""
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


class TestMainWindow:
    """主窗口测试"""

    def test_window_creation(self, qapp):
        """主窗口应正确创建并显示含版本号的标题"""
        window = MainWindow()
        assert window.windowTitle() == f"SproutGene v{__version__} — DNA、RNA 与蛋白质"
        assert window.width() == 1024
        assert window.height() == 768

    def test_central_widget(self, qapp):
        """中央组件包含项目标签栏和三个文档视图。"""
        window = MainWindow()
        from PySide6.QtWidgets import QTabWidget
        assert window._tab_widget in window.centralWidget().findChildren(QTabWidget)
        assert window._document_tabs.count() == 0
        assert window._tab_widget.count() == 3
        assert window._tab_widget.tabText(2) == "质粒图谱"

    def test_status_bar_initial(self, qapp):
        """状态栏初始消息应为'就绪'"""
        window = MainWindow()
        assert window.statusBar().currentMessage() == "就绪"

    def test_menu_bar_exists(self, qapp):
        """菜单栏包含原有六个菜单及跨窗口管理菜单"""
        window = MainWindow()
        menubar = window.menuBar()
        assert menubar is not None

        actions = menubar.actions()
        menu_texts = [a.text() for a in actions]
        assert len(menu_texts) == 7
        assert menu_texts[-1] == "窗口(&W)"

    def test_file_menu_actions(self, qapp):
        """文件菜单应包含打开和退出"""
        window = MainWindow()
        file_menu = window.menuBar().actions()[0].menu()
        assert file_menu is not None

        action_texts = [file_menu.actions()[i].text() for i in range(len(file_menu.actions()))]
        assert "打开" in action_texts[0]
        assert "退出" in action_texts[-1]

    def test_edit_menu_actions(self, qapp):
        """编辑菜单应包含复制和全选"""
        window = MainWindow()
        edit_menu = window.menuBar().actions()[1].menu()

        action_texts = [edit_menu.actions()[i].text() for i in range(len(edit_menu.actions()))]
        assert any("复制" in t for t in action_texts)
        assert any("全选" in t for t in action_texts)

    def test_view_menu_actions(self, qapp):
        """视图菜单应包含放大和缩小"""
        window = MainWindow()
        view_menu = window.menuBar().actions()[2].menu()

        action_texts = [view_menu.actions()[i].text() for i in range(len(view_menu.actions()))]
        assert any("放大" in t for t in action_texts)
        assert any("缩小" in t for t in action_texts)

    def test_help_menu_actions(self, qapp):
        """帮助菜单应包含关于"""
        window = MainWindow()
        help_menu = window.menuBar().actions()[5].menu()

        action_texts = [help_menu.actions()[i].text() for i in range(len(help_menu.actions()))]
        assert any("关于" in t for t in action_texts)

    def test_read_sequence_file_genbank(self, qapp):
        """打开 GenBank 文件后信息视图应包含关键内容"""
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        info = window._info_view.toPlainText()
        assert "SGSyntheticDemo" in info
        assert "2,905 bp" in info
        assert "circular" in info
        assert "特征数量: 19" in info

    def test_read_sequence_file_has_features(self, qapp):
        """打开后特征列表应包含已知特征名"""
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        info = window._info_view.toPlainText()
        assert "demo_promoter_region" in info
        assert "BamHI" in info
        assert "demo_ORF_A" in info
        assert "demo_ORF_reverse" in info

    def test_current_file_initial_none(self, qapp):
        """初始状态下 _current_file 应为 None"""
        window = MainWindow()
        assert window._current_file is None

    def test_keyboard_shortcuts(self, qapp):
        """键盘快捷键应正确设置"""
        window = MainWindow()
        file_menu = window.menuBar().actions()[0].menu()

        # 打开 应有快捷键
        open_action = file_menu.actions()[0]
        assert not open_action.shortcut().isEmpty()
        assert open_action.shortcut().toString() == "Ctrl+O"

        # 菜单插入“保存”等操作后，按语义查找退出项。
        exit_action = next(action for action in file_menu.actions()
                           if action.text().startswith("退出"))
        assert not exit_action.shortcut().isEmpty()


class TestAboutDialog:
    """关于对话框测试"""

    def test_dialog_creation(self, qapp):
        """关于对话框应正确创建"""
        dialog = AboutDialog()
        assert dialog.windowTitle() == "关于 SproutGene"
        assert dialog.width() > 0

    def test_dialog_has_title(self, qapp):
        """对话框应包含 SproutGene 标题文本"""
        dialog = AboutDialog()
        from PySide6.QtWidgets import QLabel

        labels = dialog.findChildren(QLabel)
        label_texts = [l.text() for l in labels]

        assert any("SproutGene" in t for t in label_texts)
        assert any(__import__("sproutgene").__version__ in t for t in label_texts)

    def test_dialog_has_ok_button(self, qapp):
        """对话框应有确定按钮"""
        dialog = AboutDialog()
        from PySide6.QtWidgets import QDialogButtonBox

        buttons = dialog.findChildren(QDialogButtonBox)
        assert len(buttons) > 0
        assert buttons[0].standardButtons() & QDialogButtonBox.StandardButton.Ok


class TestMainEntry:
    """程序入口测试"""

    def test_main_module_import(self):
        """主模块应可导入"""
        from sproutgene import main
        assert hasattr(main, "main")
        assert callable(main.main)
