"""Read bundled third-party notices without network or document access."""
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QComboBox, QDialog, QHBoxLayout, QLabel, QLineEdit,
                               QPushButton, QTextBrowser, QVBoxLayout)


ASSET_ROOT = Path(__file__).resolve().parent / "license_assets"


class ThirdPartyNoticesDialog(QDialog):
    def __init__(self, parent=None, selected_notice=None):
        super().__init__(parent)
        self.setWindowTitle("SproutGene 与第三方许可说明")
        self.resize(850, 650)
        layout = QVBoxLayout(self)
        notice = QLabel("SproutGene 自有代码与文档采用 GPL-3.0-only，第三方组件按各自许可提供。\n"
                        "本窗口只读取随应用提供的文字，不联网，也不读取当前项目。")
        notice.setWordWrap(True)
        layout.addWidget(notice)
        self.search = QLineEdit()
        self.search.setAccessibleName("许可文件检索")
        self.search.setPlaceholderText("检索本体或第三方许可文件，例如 REBASE、Primer3、LICENSE")
        layout.addWidget(self.search)
        self.files = QComboBox()
        self.files.setAccessibleName("选择许可文件")
        self.files.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self._catalog = [
            ("第三方组件、数据与源码交付总说明", "CM4/OVERVIEW.md"),
            ("Qt / PySide 通知与源码取得说明", "THIRD_PARTY_NOTICES_Qt_PySide.md"),
        ]
        preferred = {
            "Application/LICENSE.txt": "SproutGene 开源许可（GPL-3.0-only）",
            "Application/USER_AGREEMENT.md": "使用说明与第三方许可范围",
            "Application/PRIVACY_NOTICE.md": "隐私与网络访问说明",
        }
        for relative, label in preferred.items():
            if (ASSET_ROOT / relative).is_file():
                self._catalog.append((label, relative))
        for file in sorted(ASSET_ROOT.rglob("*")):
            if file.is_file() and (file.suffix in {".txt", ".md", ".json", ".html"}
                                   or file.name.startswith(("LICENSE", "LICENCE", "COPYING", "AUTHORS"))):
                relative = file.relative_to(ASSET_ROOT).as_posix()
                if relative in {row[1] for row in self._catalog}:
                    continue
                self._catalog.append((relative, relative))
        for label, relative in self._catalog:
            self.files.addItem(label, relative)
        self._matches = list(range(len(self._catalog)))
        layout.addWidget(self.files)
        self.match_status = QLabel("全部许可文件；可输入关键词跳转检索结果。")
        self.match_status.setWordWrap(True)
        layout.addWidget(self.match_status)
        navigation = QHBoxLayout()
        self.previous = QPushButton("上一份许可")
        self.next = QPushButton("下一份许可")
        self.previous.clicked.connect(lambda: self._step(-1))
        self.next.clicked.connect(lambda: self._step(1))
        navigation.addWidget(self.previous)
        navigation.addWidget(self.next)
        layout.addLayout(navigation)
        self.browser = QTextBrowser()
        self.browser.setOpenLinks(False)
        self.browser.setOpenExternalLinks(False)
        layout.addWidget(self.browser, 1)
        close = QPushButton("关闭许可说明")
        close.clicked.connect(self.reject)
        layout.addWidget(close)
        self.files.currentIndexChanged.connect(self.refresh)
        self.search.textChanged.connect(self._filter_notices)
        if selected_notice is not None:
            index = self.files.findData(selected_notice)
            if index >= 0:
                self.files.setCurrentIndex(index)
        self.refresh()

    def _step(self, delta):
        current = self.files.currentIndex()
        if current in self._matches:
            position = self._matches.index(current) + delta
            if 0 <= position < len(self._matches):
                self.files.setCurrentIndex(self._matches[position])

    def _filter_notices(self, text):
        needle = text.strip().casefold()
        # Keep the combo model stable: removing its rows during an AX setter
        # can crash Qt 6.11's macOS accessibility bridge. Search jumps between
        # matching entries; the dropdown always retains the complete catalog.
        self._matches = [index for index, (label, relative) in enumerate(self._catalog)
                         if needle in (label + " " + relative).casefold()]
        self.match_status.setText(
            f"检索命中 {len(self._matches)} 份；上一份／下一份在命中间切换，下拉列表保留全部文件。"
            if needle else "全部许可文件；可输入关键词跳转检索结果。")
        if self._matches and self.files.currentIndex() not in self._matches:
            self.files.setCurrentIndex(self._matches[0])
        self.refresh()

    def refresh(self):
        selected = self.files.currentData()
        position = (self._matches.index(self.files.currentIndex())
                    if self.files.currentIndex() in self._matches else -1)
        self.previous.setEnabled(position > 0)
        self.next.setEnabled(0 <= position < len(self._matches) - 1)
        if selected is None or not self._matches:
            self.browser.setPlainText("未找到匹配许可文件，请修改或清空检索内容。")
            return
        path = ASSET_ROOT / selected
        if not path.is_file():
            self.browser.setPlainText("许可材料缺失，请重新构建或安装完整应用。")
            return
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            self.browser.setPlainText("许可材料无法读取，请重新构建或安装完整应用。")
            return
        if path.suffix == ".md":
            self.browser.setMarkdown(text)
        else:
            self.browser.setPlainText(text)
