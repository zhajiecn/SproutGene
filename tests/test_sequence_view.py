"""M2 轨道式序列视图回归测试"""

import math

import pytest
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QContextMenuEvent, QMouseEvent
from PySide6.QtWidgets import QApplication

from sproutgene.ui.sequence_editor import SequenceViewer
from sproutgene.ui.sequence_navigation import SequenceSelectionInfoBar


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


def _feat(start: int, end: int, strand: int = 1,
          label: str = "x", ftype: str = "CDS") -> SeqFeature:
    f = SeqFeature(FeatureLocation(start, end, strand=strand), type=ftype)
    f.qualifiers["label"] = label
    return f


class TestFeatureStacking:
    def test_rows_non_overlapping(self, qapp):
        v = SequenceViewer()
        feats = [_feat(0, 100), _feat(50, 150), _feat(120, 200), _feat(10, 40)]
        v.set_sequence("A" * 1000, feats)
        assert len(v._feature_rows) >= 1
        for row in v._feature_rows:
            intervals = []
            for (_f, segs, *_rest) in row:
                intervals.extend(
                    (s, e if e is not None else 1000) for s, e in segs
                )
            intervals.sort()
            for (a1, b1), (a2, b2) in zip(intervals, intervals[1:]):
                assert b1 <= a2

    def test_cross_zero_feature_does_not_crash(self, qapp):
        v = SequenceViewer()
        loc = CompoundLocation([
            FeatureLocation(900, 1000, strand=1),
            FeatureLocation(0, 100, strand=1),
        ])
        feat = SeqFeature(loc, type="misc_feature")
        feat.qualifiers["label"] = "cross-zero"
        v.set_sequence("A" * 1000, [feat])
        assert v._feature_rows


class TestTracks:
    def test_real_plasmid_builds_all_tracks(self, qapp):
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        v = SequenceViewer()
        v.set_sequence(str(rec.seq), rec.features,
                       cut_sites=[("EcoRI", [220]), ("BamHI", [22])])
        assert len(v.scene().items()) > 0
        assert len(v._feature_rows) >= 1
        cds_count = sum(1 for f in rec.features if f.type == "CDS")
        assert len(v._cds) == cds_count

    def test_cut_sites_render(self, qapp):
        v = SequenceViewer()
        v.set_sequence("A" * 500, cut_sites=[("EcoRI", [100])])
        assert v.scene().items()
        assert v._cut_sites

    def test_complement_toggle_rebuilds(self, qapp):
        v = SequenceViewer()
        v.set_sequence("ATCG" * 50)
        before = v._block_height
        v.set_show_complement(False)
        assert v._block_height < before
        v.set_show_complement(True)
        assert v._block_height == before
        assert v._comp[:4] == "TAGC"
        assert v.scene().items()


class TestInteraction:
    def test_select_all(self, qapp):
        v = SequenceViewer()
        v.set_sequence("ATCG" * 25)
        v.selectAll()
        assert v._selection == (0, 100)

    def test_zoom_changes_font_size(self, qapp):
        v = SequenceViewer()
        v.set_sequence("A" * 500)
        before = v._font_size()
        v.zoom_in()
        assert v._font_size() >= before

    def test_scroll_to_base_no_crash(self, qapp):
        v = SequenceViewer()
        v.set_sequence("A" * 1000)
        v.scroll_to_base(500)
        assert v.verticalScrollBar().value() >= 0


class TestColorScheme:
    def test_dark_scheme_switches_background(self, qapp):
        v = SequenceViewer()
        v.set_sequence("ATCG" * 100)
        light_bg = v.backgroundBrush().color().name()
        v.set_color_scheme(True)
        assert v.backgroundBrush().color().name() != light_bg
        assert v.scene().items()
        v.set_color_scheme(False)
        assert v.backgroundBrush().color().name() == light_bg


class TestCutSitePrecision:
    def test_ecori_site_geometry(self, qapp):
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        v = SequenceViewer()
        v.set_sequence(str(rec.seq), cut_sites=[("EcoRI", [220])])
        assert v._cut_site_infos[0].site_start == 218
        assert v._cut_site_infos[0].site_end == 224
        assert v._cut_site_infos[0].fcut == 219
        assert v._cut_site_infos[0].rcut == 223

    def test_reverse_type_iis_site_geometry(self, qapp):
        from Bio.Restriction import RestrictionBatch
        from Bio.Seq import Seq

        seq = "A" * 20 + "GAGACC" + "A" * 20
        position = next(iter(RestrictionBatch(["BsaI"]))).search(Seq(seq))[0]
        v = SequenceViewer()
        v.set_sequence(seq, cut_sites=[("BsaI", [position])])
        info = v._cut_site_infos[0]
        assert (info.strand, info.site_start, info.fcut, info.rcut) == (-1, 20, 15, 19)


class TestCrossOriginFeatures:
    def test_cds_translation_uses_compound_location_order(self, qapp):
        sequence = "ATG" * 34
        location = CompoundLocation([
            FeatureLocation(90, 100, strand=1),
            FeatureLocation(0, 8, strand=1),
        ])
        feature = SeqFeature(location, type="CDS")
        viewer = SequenceViewer()
        viewer.set_sequence(sequence, [feature])
        assert viewer._cds[0]["positions"] == [90, 93, 96, 99, 2, 5]

    def test_selection_summary_checks_actual_compound_parts(self, qapp):
        location = CompoundLocation([
            FeatureLocation(90, 100, strand=1),
            FeatureLocation(0, 8, strand=1),
        ])
        feature = SeqFeature(location, type="CDS")
        feature.qualifiers["label"] = ["cross_origin_CDS"]
        bar = SequenceSelectionInfoBar()
        bar.set_selection("A" * 100, 45, 50, [feature], [])
        assert "特征：无" in bar._summary.text()


class TestPrimers:
    def test_primers_build_rows_and_render(self, qapp):
        v = SequenceViewer()
        v.set_sequence(
            "A" * 500,
            primers=[
                {"name": "Fwd", "start": 10, "end": 40, "direction": 1},
                {"name": "Rev", "start": 300, "end": 330, "direction": -1},
            ],
        )
        assert v._primer_rows
        assert len(v.scene().items()) > 0


class TestSignals:
    def test_set_selection_emits_signal(self, qapp):
        v = SequenceViewer()
        v.set_sequence("ATCG" * 100)
        got = []
        v.selection_changed.connect(lambda s, e: got.append((s, e)))
        v.set_selection(10, 50)
        assert got == [(10, 50)]

    def test_annotation_click_emits_feature(self, qapp):
        from sproutgene.ui.sequence_editor import AnnotationBarItem

        v = SequenceViewer()
        feat = _feat(0, 100, label="geneA")
        v.set_sequence("A" * 500, [feat])
        bars = [i for i in v.scene().items() if isinstance(i, AnnotationBarItem)]
        assert bars

        got = []
        v.feature_clicked.connect(lambda f: got.append(f))
        label_items = [item for item in v.scene().items() if item.data(1) is feat]
        assert label_items
        # 点击文字标签本身；已有 DNA 选区高亮也不能遮蔽特征命中。
        label = label_items[0]
        scene_pt = label.mapToScene(label.boundingRect().center())
        vp = v.mapFromScene(scene_pt)
        v.set_selection(0, 60)
        press = QMouseEvent(
            QEvent.Type.MouseButtonPress,
            QPointF(vp), QPointF(vp),
            Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
        )
        v.mousePressEvent(press)
        assert got and got[0] is feat
        assert v._selected_feature is feat

        context = []
        v.feature_context_requested.connect(lambda f, _pos: context.append(f))
        right_click = QContextMenuEvent(
            QContextMenuEvent.Reason.Mouse, vp, v.mapToGlobal(vp)
        )
        v.contextMenuEvent(right_click)
        assert context == [feat]

    def test_drag_selection_renders_every_wrapped_line(self, qapp):
        v = SequenceViewer()
        v.resize(600, 300)
        v.set_sequence("A" * 40)
        v._bases_per_line = 10
        v._rebuild()

        def event(event_type, scene_pos, button, buttons):
            viewport_pos = v.mapFromScene(scene_pos)
            return QMouseEvent(
                event_type,
                QPointF(viewport_pos), QPointF(viewport_pos),
                button, buttons, Qt.KeyboardModifier.NoModifier,
            )

        start = QPointF(v._sequence_x() + 2 * v._char_width, 1)
        finish = QPointF(v._sequence_x() + 5 * v._char_width,
                         2 * v._block_height + 1)
        v.mousePressEvent(event(
            QEvent.Type.MouseButtonPress, start,
            Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
        ))
        v.mouseMoveEvent(event(
            QEvent.Type.MouseMove, finish,
            Qt.MouseButton.NoButton, Qt.MouseButton.LeftButton,
        ))
        v.mouseReleaseEvent(event(
            QEvent.Type.MouseButtonRelease, finish,
            Qt.MouseButton.LeftButton, Qt.MouseButton.NoButton,
        ))

        assert v._selection == (2, 25)
        assert len(v._sel_items) == 3
        assert [item.rect().width() for item in v._sel_items] == pytest.approx([
            8 * v._char_width, 10 * v._char_width, 5 * v._char_width,
        ])


class TestVirtualization:
    def test_large_sequence_items_bounded(self, qapp):
        v = SequenceViewer()
        v.resize(900, 620)
        v.set_sequence("A" * 200_000)
        items = len(v.scene().items())
        assert items < 3000
        assert v._line_count == math.ceil(200_000 / v._bases_per_line)

    def test_scroll_rebuild_keeps_items_bounded(self, qapp):
        v = SequenceViewer()
        v.resize(900, 620)
        v.set_sequence("A" * 200_000)
        v.scroll_to_base(100_000)
        v._rebuild()
        assert len(v.scene().items()) < 3000
        first, last = v._visible_line_range()
        assert first > 0
        assert last >= first
