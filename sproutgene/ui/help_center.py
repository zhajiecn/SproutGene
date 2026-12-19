"""Bundled, offline task help and shortcuts derived from live menu actions."""
from __future__ import annotations

import html
import re
from pathlib import Path

from PySide6.QtCore import QIODevice, QSaveFile, QStandardPaths, QUrl, Signal
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QComboBox, QDialog, QHBoxLayout, QLabel, QLineEdit, QPushButton, QMenu,
    QTextBrowser, QVBoxLayout,
)

ASSET_ROOT = Path(__file__).resolve().parent / "help_assets"
TOPICS = (
    ("overview", "开始使用与保存"), ("search", "目的片段检索"),
    ("selection", "坐标选区与翻译复制"), ("features", "特征显隐与酶组"),
    ("map", "完整图谱导出"), ("pcr", "PCR 完整产物与保存"), ("assembly", "连接、Gibson 与 Golden Gate 完整方案"), ("codon", "密码子优化完整结果"), ("tm", "DNA 选区 Tm 条件与局限"),
    ("fish", "RNA-FISH / smFISH 设计"), ("examples", "示例项目"),
    ("reference", "符号与字母代码"), ("shortcuts", "快捷键与手势"),
)
EXAMPLES = (("dna", "环状 DNA 与跨原点特征"), ("rna", "无载体 RNA-FISH 工作区"))


def shortcut_inventory(menu_bar):
    """Read, never mutate, QAction shortcuts; de-duplicate shared menu actions."""
    rows, seen = [], set()
    # In PySide6 6.11.1, querying QAction.menu() can tie a menu's lifetime to
    # that temporary action wrapper. Releasing the wrapper then destroys the
    # still-owned QMenu. Resolve menus from their own menuAction instead, and
    # retain the mapping for this read-only traversal. No recursive closure is
    # needed, so inventory calls also leave no self-referential garbage cycle.
    menus = {menu.menuAction(): menu for menu in menu_bar.window().findChildren(QMenu)}
    stack = [(action, ()) for action in reversed(menu_bar.actions())]
    while stack:
        action, path = stack.pop()
        if action.isSeparator():
            continue
        name = re.sub(r"\(&.\)", "", action.text()).replace("&", "")
        route = (*path, name)
        menu = menus.get(action)
        if menu is None:
            owner = action.parent()
            if isinstance(owner, QMenu) and owner.menuAction() is action:
                menu = owner
        if menu is not None:
            stack.extend((child, route) for child in reversed(menu.actions()))
        elif id(action) not in seen:
            seen.add(id(action))
            for key in action.shortcuts():
                if not key.isEmpty():
                    rows.append({"action": " → ".join(route),
                                 "native": key.toString(QKeySequence.SequenceFormat.NativeText),
                                 "portable": key.toString(QKeySequence.SequenceFormat.PortableText),
                                 "enabled": action.isEnabled()})
    return rows


def shortcut_conflicts(rows):
    """Detect duplicate and multi-stroke prefix conflicts between different actions."""
    found = []
    for i, first in enumerate(rows):
        a = QKeySequence.fromString(first["portable"], QKeySequence.SequenceFormat.PortableText)
        for second in rows[i + 1:]:
            if first["action"] == second["action"]:
                continue
            b = QKeySequence.fromString(second["portable"], QKeySequence.SequenceFormat.PortableText)
            if (a.matches(b) != QKeySequence.SequenceMatch.NoMatch
                    or b.matches(a) != QKeySequence.SequenceMatch.NoMatch):
                found.append((first["action"], second["action"], first["native"]))
    return found


def default_output_path(filename, current_file=None):
    """Finder launches may have '/' as cwd; start in a useful user directory."""
    if current_file:
        directory = Path(current_file).resolve().parent
    else:
        directory = Path(QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DocumentsLocation))
        if not directory.is_dir():
            directory = Path.home()
    return str(directory / filename)


def example_path(key):
    if key not in {item[0] for item in EXAMPLES}:
        raise ValueError("未知示例")
    return ASSET_ROOT / "examples" / f"{key}.sgene"


def copy_example(key, destination, current_file=None):
    """Atomically copy the read-only bundled example; never overwrite current document."""
    path = Path(destination).resolve()
    if path.is_relative_to(ASSET_ROOT.resolve()):
        raise ValueError("请将示例副本保存到应用资源目录之外")
    if current_file and path == Path(current_file).resolve():
        raise ValueError("请另选文件名，避免覆盖当前项目")
    data = example_path(key).read_bytes()
    output = QSaveFile(str(path))
    if not output.open(QIODevice.OpenModeFlag.WriteOnly):
        raise OSError(output.errorString())
    if output.write(data) != len(data):
        output.cancelWriting()
        raise OSError("示例副本写入不完整")
    if not output.commit():
        raise OSError(output.errorString())
    return str(path)


class OfflineBrowser(QTextBrowser):
    def loadResource(self, resource_type, url):
        # Markdown has no required images/styles. Refuse remote and local resource loads.
        return None


class HelpDialog(QDialog):
    example_requested = Signal(str)

    def __init__(self, parent=None, *, topic="overview", shortcuts=()):
        super().__init__(parent)
        self.setWindowTitle("SproutGene 使用指南（离线）")
        self.resize(820, 620)
        self._shortcuts = tuple(shortcuts)
        root = QVBoxLayout(self)
        self.topics = QComboBox()
        for key, label in TOPICS:
            self.topics.addItem(label, key)
        root.addWidget(self.topics)
        row = QHBoxLayout()
        self.search = QLineEdit()
        self.search.setPlaceholderText("在当前帮助页查找文字")
        self.search.setAccessibleName("帮助页查找文字")
        find = QPushButton("查找下一处")
        find.clicked.connect(self.find_next)
        self.search.returnPressed.connect(self.find_next)
        row.addWidget(self.search, 1)
        row.addWidget(find)
        root.addLayout(row)
        self.browser = OfflineBrowser()
        self.browser.setReadOnly(True)
        self.browser.setOpenLinks(False)
        self.browser.setOpenExternalLinks(False)
        self.browser.anchorClicked.connect(self._follow_link)
        root.addWidget(self.browser, 1)
        self.find_status = QLabel("帮助不会改变当前项目；示例只打开另存的副本。")
        root.addWidget(self.find_status)
        self.example_row = QHBoxLayout()
        self.examples = QComboBox()
        for key, label in EXAMPLES:
            self.examples.addItem(label, key)
        self.copy_button = QPushButton("建立示例副本…")
        self.copy_button.clicked.connect(self._request_example)
        self.example_row.addWidget(self.examples, 1)
        self.example_row.addWidget(self.copy_button)
        root.addLayout(self.example_row)
        close = QPushButton("关闭帮助")
        close.clicked.connect(self.reject)
        root.addWidget(close)
        self.topics.currentIndexChanged.connect(self._render)
        self.set_topic(topic)

    def set_topic(self, topic):
        index = self.topics.findData(topic)
        self.topics.setCurrentIndex(max(0, index))
        self._render()

    def _render(self):
        key = self.topics.currentData()
        if key == "shortcuts":
            content = ["<h1>快捷键与手势</h1>",
                       "<p>从当前应用菜单生成。Windows 使用 Ctrl、Alt 和 Shift。macOS 使用 ⌘ 表示 Command、⌥ 表示 Option、⇧ 表示 Shift。"
                       "禁用状态为打开本页时的快照；切换项目后重新打开本页刷新。</p>",
                       "<p>输入框获得焦点时，复制、全选、撤销由输入框处理。未列快捷键的功能可从菜单进入。</p>",
                       "<table border='1' cellpadding='5'><tr><th>菜单动作</th><th>快捷键</th><th>当前可用</th></tr>"]
            for item in self._shortcuts:
                content.append("<tr>" + "".join(f"<td>{html.escape(value)}</td>" for value in
                    (item["action"], item["native"], "是" if item["enabled"] else "否")) + "</tr>")
            content.append("</table>")
            conflicts = shortcut_conflicts(self._shortcuts)
            content.append(f"<p>快捷键重复/前缀冲突：{len(conflicts)} 项。</p>")
            if conflicts:
                content.append("<p>" + html.escape(str(conflicts)) + "</p>")
            self.browser.setHtml("".join(content))
            self.browser.append((ASSET_ROOT / "gestures.md").read_text(encoding="utf-8"))
        else:
            self.browser.setMarkdown((ASSET_ROOT / f"{key}.md").read_text(encoding="utf-8"))
        self.examples.setVisible(key == "examples")
        self.copy_button.setVisible(key == "examples")
        self.find_status.setText("帮助不会改变当前项目；示例只打开另存的副本。")

    def _follow_link(self, url: QUrl):
        if url.scheme() == "help" and url.host() in dict(TOPICS) and not url.path():
            self.set_topic(url.host())

    def find_next(self):
        term = self.search.text().strip()
        if not term:
            self.find_status.setText("请输入要查找的文字")
            return
        if self.browser.find(term):
            self.find_status.setText("已找到；再次查找将继续下一处")
            return
        cursor = self.browser.textCursor()
        cursor.movePosition(cursor.MoveOperation.Start)
        self.browser.setTextCursor(cursor)
        self.find_status.setText("已从页首继续查找" if self.browser.find(term) else "本页没有匹配文字")

    def _request_example(self):
        self.example_requested.emit(self.examples.currentData())
        self.accept()
