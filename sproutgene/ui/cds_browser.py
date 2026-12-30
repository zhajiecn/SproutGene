"""Links are live within a window group. No DNA sequence is copied back."""

from dataclasses import dataclass

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QMessageBox,
    QPushButton,
    QWidget,
)

from sproutgene.core.document_session import DocumentSession, feature_signature
from sproutgene.core.molecule_type import Preview
from sproutgene.core.selection_copy import translate_cds

from .document_display import display_name
from .feature_table import feature_name


@dataclass(frozen=True)
class Source:
    session_id: str
    version: str
    index: int
    signature: tuple

    @classmethod
    def capture(cls, session, index):
        return cls(
            session.session_id,
            session.project.current.version_id,
            index,
            feature_signature([session.record.features[index]]),
        )

    def current(self, session):
        return bool(
            session
            and session.project
            and self.index < len(session.record.features)
            and self == Source.capture(session, self.index)
        )


class CdsBrowser(QWidget):
    def __init__(self, window):
        super().__init__()
        self.window = window
        self.status = QLabel()
        self.status.setTextFormat(Qt.TextFormat.PlainText)
        self.status.setWordWrap(True)
        self.locate = QPushButton("定位到 DNA")
        self.locate.clicked.connect(self.to_source)
        self.back = QPushButton("返回来源 DNA")
        self.back.clicked.connect(self.go_back)
        self.refresh_button = QPushButton("刷新来源…")
        self.refresh_button.clicked.connect(self.refresh)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.status, 1)
        row.addWidget(self.locate)
        row.addWidget(self.back)
        row.addWidget(self.refresh_button)
        self.hide()

    def sessions(self):
        for owner in self.window._window_group.windows:
            yield from owner._sessions

    def resolve(self):
        link = self.window._active_session.cds_source
        source = next(
            (s for s in self.sessions() if link and s.session_id == link.session_id), None
        )
        return link, source

    def sync(self):
        link, source = self.resolve()
        self.setVisible(link is not None)
        if not link:
            return
        ok = link.current(source)
        self.back.setEnabled(ok)
        self.locate.setEnabled(ok)
        self.refresh_button.setVisible(not ok and source is not None)
        self.status.setText(
            "关联 CDS · 只读"
            if ok
            else "来源已变化，当前显示上次结果"
            if source
            else "来源已关闭，保留上次结果"
        )

    def activate(self, session):
        owner = session.owner
        owner._activate_document(session)
        if owner is not self.window:
            self.window._window_group.activate(owner)
        return owner

    def to_source(self):
        from sproutgene.core.cds_coordinates import to_dna

        link, source = self.resolve()
        if not link or not link.current(source):
            self.sync()
            return
        browser = self.window._browser
        if not browser.ranges:
            self.status.setText("请先选中蛋白质序列")
            return
        f = source.record.features[link.index]
        result = translate_cds(str(source.record.seq), f)
        parts = to_dna(f, result.skipped_bases, len(result.amino_acids), browser.ranges)
        owner = self.activate(source)
        owner._tab_widget.setCurrentIndex(1)
        owner._set_selected_feature(f)
        owner._seq_view.clear_selection()
        owner._seq_view.set_linked_ranges(parts)
        owner._plasmid_view.set_linked_ranges(parts)
        owner._sequence_overview.set_ranges(parts)
        owner._seq_view.scroll_to_base(parts[0][0])
        owner._status_bar.showMessage(
            "关联 DNA 高亮 · " + ", ".join(f"{a + 1}–{b}" for a, b in parts) + " bp"
        )

    def from_selection(self, selection=None):
        selection = selection or self.window._current_dna_selection()
        if not selection:
            self.window._status_bar.showMessage("请先选择 DNA 区间")
            return
        self.open(ranges=selection.ranges)

    def go_back(self):
        link, source = self.resolve()
        if link and link.current(source):
            self.activate(source)
        else:
            self.sync()

    def refresh(self):
        link, source = self.resolve()
        if link and source:
            self.open(source=source, refresh=True)

    def open(self, feature=None, *, source=None, refresh=False, ranges=None):
        w = self.window
        source = source or w._active_session
        record = source.record
        if record is None or source.project is None:
            w._status_bar.showMessage("请先打开带 CDS 注释的 DNA 项目")
            return
        indexed = [
            (i, f)
            for i, f in enumerate(record.features)
            if f.type == "CDS" and f.location is not None
        ]
        if (
            not ranges
            and not refresh
            and feature is None
            and source.selected_feature is not None
            and source.selected_feature.type == "CDS"
        ):
            feature = source.selected_feature
        if feature is not None:
            indexed = [(i, f) for i, f in indexed if f is feature]
        elif not refresh and (ranges or w._current_dna_selection()):
            selected = ranges or w._current_dna_selection().ranges
            indexed = [
                (i, f)
                for i, f in indexed
                if any(
                    isinstance(p.start, int)
                    and isinstance(p.end, int)
                    and a < p.end
                    and b > p.start
                    for a, b in selected
                    for p in f.location.parts
                )
            ]
        if not indexed:
            w._status_bar.showMessage("当前位置没有可用 CDS，请从 DNA 特征表选择 CDS")
            return
        choice = 0
        if len(indexed) > 1 or refresh:
            names = [f"#{i + 1}  {feature_name(f)}  {f.location}" for i, f in indexed]
            name, ok = QInputDialog.getItem(
                w, "选择来源 CDS", "请核对来源特征和位置", names, 0, False
            )
            if not ok:
                return
            choice = names.index(name)
        index, f = indexed[choice]
        if (
            not any(s is source for s in self.sessions())
            or index >= len(source.record.features)
            or source.record.features[index] is not f
        ):
            return
        link = Source.capture(source, index)
        existing = next((s for s in self.sessions() if s.cds_source == link), None)
        try:
            result = translate_cds(str(source.record.seq), f)
            if ranges:
                from sproutgene.core.cds_coordinates import to_protein

                mapped, warning = to_protein(
                    f, result.skipped_bases, len(result.amino_acids), ranges
                )
            name = f"{display_name(record, source.path)} · {feature_name(f)} #{index + 1}"
            peptide = SeqRecord(
                Seq(result.amino_acids),
                id=name,
                description="\n".join(
                    (name, result.description, f"密码表 {result.table}", *result.notices)
                ),
                annotations={"molecule_type": "protein"},
            )
            preview = Preview(peptide, "PROTEIN", source="CDS 翻译")
        except (ValueError, TypeError, IndexError) as exc:
            QMessageBox.warning(w, "无法可靠查看蛋白质", str(exc))
            return
        if existing:
            w = self.activate(existing)
        elif refresh:
            session = w._active_session
            session.preview, session.cds_source, session.view_state = preview, link, {}
            w._browser.bind(preview, {})
            w._update_window_title()
            self.sync()
        else:
            w._add_document(DocumentSession(preview=preview, cds_source=link))
        if ranges:
            w._browser.tabs.setCurrentIndex(1)
            w._browser.select(mapped)
            w._browser.letters.reveal(mapped[0][0])
            w._cds_browser.status.setText(warning or "已定位对应残基")
        return w
