"""关于对话框"""

import sys
import platform

from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QLabel, QDialogButtonBox, QPushButton,
)
from PySide6.QtCore import Qt

import sproutgene


class AboutDialog(QDialog):
    """SproutGene 关于对话框"""

    def __init__(self, parent=None):
        super().__init__(parent)

        self.setWindowTitle("关于 SproutGene")
        self.setMinimumSize(520, 450)

        layout = QVBoxLayout()
        layout.setSpacing(10)

        title = QLabel("SproutGene")
        title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        title.setStyleSheet("font-size: 22px; font-weight: bold;")
        layout.addWidget(title)

        subtitle = QLabel("萌芽基因 — SnapGene 国产替代桌面软件")
        subtitle.setAlignment(Qt.AlignmentFlag.AlignCenter)
        subtitle.setStyleSheet("font-size: 13px; color: #666;")
        layout.addWidget(subtitle)

        layout.addSpacing(6)

        version = QLabel(f"版本 {sproutgene.__version__}")
        if sys.platform == "win32":
            from sproutgene.platform.windows_build import BUILD
            version.setText(version.text() + "  ·  Windows " + BUILD)
        version.setAlignment(Qt.AlignmentFlag.AlignCenter)
        version.setStyleSheet("font-size: 13px; font-weight: bold;")
        layout.addWidget(version)

        phase = QLabel(sproutgene.__phase__)
        phase.setAlignment(Qt.AlignmentFlag.AlignCenter)
        phase.setStyleSheet("font-size: 11px; color: #888;")
        layout.addWidget(phase)

        build = QLabel(f"构建日期: {sproutgene.__build__}")
        build.setAlignment(Qt.AlignmentFlag.AlignCenter)
        build.setStyleSheet("font-size: 11px; color: #888;")
        layout.addWidget(build)

        layout.addSpacing(6)

        desc = QLabel(
            f"专业分子克隆桌面软件 · 运行平台 {platform.system().replace('Darwin', 'macOS')} {platform.machine()}\n"
            "覆盖质粒图谱、克隆模拟、引物设计、序列比对、\n"
            "凝胶电泳模拟等分子生物学日常工作流。\n\n"
            "技术栈: Python 3.11 + PySide6 + BioPython + pydna\n"
            f"开源许可: {sproutgene.__license__}\n"
            f"Copyright © 2026 {sproutgene.__copyright_holder__}\n"
            f"GitHub @zhajiecn  ·  {sproutgene.__email__}"
        )
        desc.setWordWrap(True)
        desc.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        desc.setAlignment(Qt.AlignmentFlag.AlignCenter)
        desc.setStyleSheet("font-size: 12px; color: #444;")
        layout.addWidget(desc)

        layout.addStretch()

        terms = QPushButton("开源许可、使用与隐私说明…")
        terms.clicked.connect(self._show_application_terms)
        layout.addWidget(terms)

        notices = QPushButton("第三方许可与源码说明…")
        notices.clicked.connect(self._show_notices)
        layout.addWidget(notices)

        button_box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok)
        button_box.accepted.connect(self.accept)
        layout.addWidget(button_box)

        self.setLayout(layout)

    def _show_notices(self):
        from sproutgene.ui.third_party_notices import ThirdPartyNoticesDialog
        from sproutgene.ui.tool_windows import auxiliary
        return auxiliary(self, "notices", ThirdPartyNoticesDialog)

    def _show_application_terms(self):
        from sproutgene.ui.third_party_notices import ThirdPartyNoticesDialog
        from sproutgene.ui.tool_windows import auxiliary
        return auxiliary(self, "terms", lambda parent: ThirdPartyNoticesDialog(
            parent, selected_notice="Application/LICENSE.txt"))
