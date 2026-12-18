"""N12 阶段 0：序列视图基线样例与可自动验证的视觉契约。"""

import math
from pathlib import Path

import pytest
from Bio.Seq import Seq
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QGraphicsSimpleTextItem
from PySide6.QtWidgets import QApplication

from scripts.capture_sequence_view_baselines import SAMPLES, find_common_enzymes
from sproutgene.io import load
from sproutgene.ui.sequence_editor import SequenceViewer


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


@pytest.mark.parametrize("identifier,path", SAMPLES, ids=[item[0] for item in SAMPLES])
def test_sequence_view_baseline_samples_build_stable_tracks(qapp, identifier, path: Path):
    record = load(str(path))
    view = SequenceViewer()
    view.resize(1600, 900)
    enzymes = find_common_enzymes(record)
    view.set_sequence(str(record.seq), record.features, cut_sites=enzymes)
    view.show()
    qapp.processEvents()
    view._rebuild()

    # 每行碱基映射是十进制栅格，并且所有轨道使用同一 bpl 与行数。
    assert view._bases_per_line >= 10
    assert view._bases_per_line % 10 == 0
    assert view._line_count == math.ceil(len(record.seq) / view._bases_per_line)
    assert view._block_height >= view._font_size() + 8
    assert view.scene().items()

    # 当前视口必须渲染一个合法、连续的可见行范围，供后续紧凑布局比较。
    first, last = view._visible_line_range()
    assert 0 <= first <= last < view._line_count

    # 非空注释不能在布局阶段丢失；跨原点样例还必须保留复合位置本身。
    assert len(view._feature_rows) >= 1
    assert sum(len(row) for row in view._feature_rows) == len(record.features)
    if identifier == "cross_origin":
        assert any(len(feature.location.parts) > 1 for feature in record.features)

    view.close()


def test_baseline_contract_keeps_tracks_on_shared_horizontal_grid(qapp):
    view = SequenceViewer()
    view.resize(800, 400)
    view.set_sequence("ATCG" * 100)
    width_before = view._char_width
    bpl_before = view._bases_per_line

    # 互补链只增加垂直轨道，不能修改 DNA 水平栅格或行数。
    line_count_before = view._line_count
    view.set_show_complement(True)
    assert view._char_width == width_before
    assert view._bases_per_line == bpl_before
    assert view._line_count == line_count_before
    assert view._show_complement is True
    assert view._block_height > 0


def test_stage1_dense_layout_is_compact_and_draws_two_strands(qapp):
    dense_path = next(path for identifier, path in SAMPLES if identifier == "dense")
    record = load(str(dense_path))
    view = SequenceViewer()
    view.resize(1600, 900)
    view.set_sequence(str(record.seq), record.features,
                      cut_sites=find_common_enzymes(record))
    view.show()
    qapp.processEvents()
    view._rebuild()

    # 阶段 0 的同尺寸基线为 228 px；双链默认开启后，阶段 1 将其压缩至 100 px。
    assert view._show_complement is True
    # 阶段 3 以真实 CDS 覆盖范围分配阅读框轨道，不能再为所有 CDS 固定留白。
    assert view._translation_lane_count <= 2
    assert view._block_height < 228
    assert view._visible_line_range()[1] >= 8
    text_items = [item.text() for item in view.scene().items()
                  if isinstance(item, QGraphicsSimpleTextItem)]
    assert text_items.count("5′") >= 2
    assert text_items.count("3′") >= 2
    assert view._comp[:20] == str(Seq(record.seq).complement())[:20]
    view.close()


def test_fixed_line_width_preserves_sequence_access_in_narrow_viewport(qapp):
    view = SequenceViewer()
    view.resize(360, 300)
    view.set_sequence("ATCG" * 100)
    view.set_bases_per_line(130)
    qapp.processEvents()
    assert view._bases_per_line == 130
    assert view.horizontalScrollBarPolicy() == Qt.ScrollBarPolicy.ScrollBarAsNeeded
