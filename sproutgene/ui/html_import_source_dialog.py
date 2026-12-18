"""Read-only, plain-text inspection of import-time HTML conversion evidence."""
from copy import deepcopy
import hashlib
import re

from sproutgene.core.html_text import RULE_VERSION

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView, QComboBox, QDialog, QDialogButtonBox, QLabel,
    QPlainTextEdit, QSplitter, QTabWidget, QTableWidget, QTableWidgetItem,
    QVBoxLayout, QWidget,
)


SOURCE_KEY = "sproutgene_html_import_source_v1"
HISTORY_NOTICE = (
    "这是导入时的历史来源，后续编辑不会改写这里的原文。"
    "当前序列和注释可能已改变，请以当前编辑视图为准。"
)
HASH_NOTICE = "XML 摘要用于检查快照内部一致性；原文件及上游源码摘要是导入时记录，未重新读取外部文件验证。"


def _check_sha256(value, label):
    if not isinstance(value, str) or re.fullmatch(r"[0-9a-fA-F]{64}", value) is None:
        raise ValueError(f"导入文字来源结构损坏：{label} 必须为 64 位 SHA256")


def _validate_snapshot(snapshot):
    if not isinstance(snapshot, dict) or type(snapshot.get("schema_version")) is not int:
        raise ValueError("导入文字来源结构损坏：缺少有效版本")
    if snapshot["schema_version"] != 1:
        raise ValueError(f"不支持导入文字来源版本 {snapshot['schema_version']}；保留的来源未被修改")
    for key in ("rule_version", "source_file_sha256"):
        if not isinstance(snapshot.get(key), str):
            raise ValueError(f"导入文字来源结构损坏：{key}")
    if snapshot["rule_version"] != RULE_VERSION:
        raise ValueError(f"不支持当前导入文字转换规则（仅支持 {RULE_VERSION}）；保留的来源未被修改")
    _check_sha256(snapshot["source_file_sha256"], "原文件摘要")
    reader = snapshot.get("upstream_reader")
    if not isinstance(reader, dict) or any(not isinstance(reader.get(k), str)
            for k in ("version", "source_sha256", "maintenance_version")):
        raise ValueError("导入文字来源结构损坏：读取器信息")
    _check_sha256(reader["source_sha256"], "上游源码摘要")
    fields, packets = snapshot.get("text_fields"), snapshot.get("raw_xml_packets")
    if not isinstance(fields, list) or not isinstance(packets, list):
        raise ValueError("导入文字来源结构损坏：文字字段或 XML 列表")
    paths = set()
    for field in fields:
        if (not isinstance(field, dict) or any(not isinstance(field.get(k), str)
                for k in ("path", "raw_text", "core_text", "converted_text"))
                or not isinstance(field.get("diagnostics"), list)
                or any(not isinstance(d, str) for d in field["diagnostics"])):
            raise ValueError("导入文字来源结构损坏：文字字段")
        if not field["path"].strip():
            raise ValueError("导入文字来源结构损坏：字段路径为空")
        if field["path"] in paths:
            raise ValueError("导入文字来源结构损坏：重复字段路径，来源标识不唯一")
        paths.add(field["path"])
    indices = set()
    for packet in packets:
        if (not isinstance(packet, dict)
                or any(type(packet.get(k)) is not int for k in ("packet_index", "kind"))
                or any(not isinstance(packet.get(k), str) for k in ("sha256", "raw_xml"))):
            raise ValueError("导入文字来源结构损坏：XML 包")
        if packet["packet_index"] < 0 or packet["kind"] not in (6, 10):
            raise ValueError("导入文字来源结构损坏：XML 包索引必须非负，类型必须为 Notes 或 Features")
        if packet["packet_index"] in indices:
            raise ValueError(f"导入文字来源结构损坏：重复 XML 包索引 {packet['packet_index']}")
        indices.add(packet["packet_index"])
        _check_sha256(packet["sha256"], f"XML 包 {packet['packet_index']} 摘要")
        try:
            actual = hashlib.sha256(packet["raw_xml"].encode("utf-8")).hexdigest()
        except UnicodeError as error:
            raise ValueError(f"导入文字来源结构损坏：XML 包 {packet['packet_index']} 不是有效 UTF-8") from error
        if actual != packet["sha256"].lower():
            raise ValueError(f"导入文字来源结构损坏：XML 包 {packet['packet_index']} 摘要与原文不一致")
    boundaries = snapshot.get("support_boundaries", [])
    if not isinstance(boundaries, list) or any(not isinstance(value, str) for value in boundaries):
        raise ValueError("导入文字来源结构损坏：支持边界")


def source_summary(snapshot):
    """A concise informational summary; malformed evidence is never hidden."""
    try:
        _validate_snapshot(snapshot)
    except ValueError as error:
        return f"导入文字来源：{error}\n可通过“文件 → 查看导入文字来源…”检查。"
    return (
        f"导入文字来源（历史快照）：{len(snapshot['text_fields'])} 个转换字段，"
        f"{len(snapshot['raw_xml_packets'])} 个原始 XML 包；规则 {snapshot['rule_version']}\n"
        f"原文件 SHA256（导入时记录）：{snapshot['source_file_sha256']}\n"
        f"{HISTORY_NOTICE}\n通过“文件 → 查看导入文字来源…”查看原文、结果和诊断。"
    )


def _plain_view():
    view = QPlainTextEdit()
    view.setReadOnly(True)
    view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
    return view


class HtmlImportSourceDialog(QDialog):
    def __init__(self, parent, snapshot, *, document_name="", current_modified=False):
        _validate_snapshot(snapshot)
        super().__init__(parent)
        self._snapshot = deepcopy(snapshot)
        self.setWindowTitle("查看导入文字来源" + (f" — {document_name}" if document_name else ""))
        self.resize(1000, 740)
        layout = QVBoxLayout(self)
        self._notice = QLabel(HISTORY_NOTICE + (" 当前文档有未保存编辑。" if current_modified else ""))
        self._notice.setTextFormat(Qt.TextFormat.PlainText)
        self._notice.setWordWrap(True)
        layout.addWidget(self._notice)
        self._tabs = QTabWidget()
        layout.addWidget(self._tabs)

        text_page = QWidget()
        text_layout = QVBoxLayout(text_page)
        self._path_view = _plain_view()
        self._path_view.setMaximumHeight(55)
        self._path_view.setPlaceholderText("选中字段的完整原始路径")
        text_layout.addWidget(self._path_view)
        splitter = QSplitter(Qt.Orientation.Vertical)
        text_layout.addWidget(splitter)
        self._field_table = QTableWidget(len(self._snapshot["text_fields"]), 3)
        self._field_table.setHorizontalHeaderLabels(["原始字段路径", "原文字数", "转换诊断"])
        self._field_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self._field_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self._field_table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self._field_table.verticalHeader().setVisible(False)
        for index, field in enumerate(self._snapshot["text_fields"]):
            values = (field["path"], str(len(field["raw_text"])), "; ".join(field["diagnostics"]) or "无")
            for column, value in enumerate(values):
                self._field_table.setItem(index, column, QTableWidgetItem(value))
        self._field_table.setColumnWidth(0, 500)
        self._field_table.setColumnWidth(1, 85)
        self._field_table.horizontalHeader().setStretchLastSection(True)
        splitter.addWidget(self._field_table)
        self._text_tabs = QTabWidget()
        self._raw_view, self._core_view, self._converted_view, self._diagnostics_view = (_plain_view() for _ in range(4))
        for label, view in (("原始文字", self._raw_view), ("核心转换", self._core_view),
                            ("最终导入文字", self._converted_view), ("完整转换诊断", self._diagnostics_view)):
            self._text_tabs.addTab(view, label)
        splitter.addWidget(self._text_tabs)
        splitter.setSizes([250, 350])
        self._tabs.addTab(text_page, "转换字段")
        self._field_table.currentCellChanged.connect(self._show_field)
        if self._field_table.rowCount():
            self._field_table.setCurrentCell(0, 0)
        else:
            self._raw_view.setPlainText("本次导入没有执行文字转换；原始 XML 与来源信息仍可查看。")

        xml_page = QWidget()
        xml_layout = QVBoxLayout(xml_page)
        self._packet_selector = QComboBox()
        for packet in self._snapshot["raw_xml_packets"]:
            self._packet_selector.addItem(f"包 {packet['packet_index']} / 类型 {packet['kind']} / SHA256 {packet['sha256']}")
        self._xml_view = _plain_view()
        xml_layout.addWidget(self._packet_selector)
        xml_layout.addWidget(self._xml_view)
        self._packet_selector.currentIndexChanged.connect(self._show_packet)
        self._show_packet(self._packet_selector.currentIndex())
        self._tabs.addTab(xml_page, "原始 XML")

        self._metadata_view = _plain_view()
        reader = self._snapshot["upstream_reader"]
        lines = [f"来源结构版本：{self._snapshot['schema_version']}",
                 f"转换规则：{self._snapshot['rule_version']}",
                 f"原文件 SHA256（导入时记录）：{self._snapshot['source_file_sha256']}",
                 f"上游读取器：{reader['version']}；维护版 {reader['maintenance_version']}",
                 f"上游源码 SHA256（导入时记录）：{reader['source_sha256']}",
                 f"已核对 {len(self._snapshot['raw_xml_packets'])} 个 XML 包的内部摘要一致性。",
                 HASH_NOTICE, "", "导入支持边界：",
                 *self._snapshot.get("support_boundaries", [])]
        self._metadata_view.setPlainText("\n".join(lines))
        self._tabs.addTab(self._metadata_view, "来源与支持边界")
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.button(QDialogButtonBox.StandardButton.Close).setText("关闭")
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _show_field(self, row, *_unused):
        if not 0 <= row < len(self._snapshot["text_fields"]):
            return
        field = self._snapshot["text_fields"][row]
        self._path_view.setPlainText(field["path"])
        for view, key in ((self._raw_view, "raw_text"), (self._core_view, "core_text"),
                          (self._converted_view, "converted_text")):
            view.setPlainText(field[key])
        self._diagnostics_view.setPlainText("\n".join(field["diagnostics"]) or "无转换诊断")

    def _show_packet(self, index):
        packets = self._snapshot["raw_xml_packets"]
        self._xml_view.setPlainText(packets[index]["raw_xml"] if 0 <= index < len(packets)
                                    else "本次导入没有 Notes 或 Features XML 包。")
