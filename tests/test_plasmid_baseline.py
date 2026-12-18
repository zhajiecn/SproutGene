"""N11 阶段 0：质粒图谱基线样例与视觉契约的结构性测试。"""

from pathlib import Path

import pytest
from Bio.SeqFeature import CompoundLocation
from PySide6.QtWidgets import QApplication

from sproutgene.io import load
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.plasmid_view import PlasmidView


PROJECT_ROOT = Path(__file__).resolve().parents[1]
ORDINARY = PROJECT_ROOT / "sproutgene/ui/help_assets/examples/dna.sgene"
DENSE = PROJECT_ROOT / "test_plasmid.gb"
CROSS_ORIGIN = PROJECT_ROOT / "tests" / "fixtures" / "circular_cross_origin.gb"


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication([])
    yield app


@pytest.mark.parametrize("path", (ORDINARY, DENSE, CROSS_ORIGIN))
def test_phase0_samples_load(path):
    record = load(str(path))
    assert len(record.seq) > 0
    assert record.features


def test_cross_origin_fixture_contains_compound_feature():
    record = load(str(CROSS_ORIGIN))
    feature = next(f for f in record.features
                   if f.qualifiers.get("label") == ["origin_spanning_feature"])
    assert isinstance(feature.location, CompoundLocation)
    assert [(int(part.start), int(part.end)) for part in feature.location.parts] == [
        (180, 200), (0, 40),
    ]


@pytest.mark.parametrize("path", (ORDINARY, DENSE, CROSS_ORIGIN))
def test_phase0_samples_render_with_complete_feature_arc_inventory(qapp, path):
    record = load(str(path))
    view = PlasmidView()
    enzymes = MainWindow._find_common_enzymes(record)
    view.set_plasmid(len(record.seq), record.features, enzymes=enzymes,
                     name=record.name, seq=str(record.seq))

    # 图谱视觉契约的基础：每个物理环形片段都应有可交互弧带；复合位置会
    # 拆为多个片段，但仍共享同一 feature id 以保持点击/悬停联动。
    expected_segments = sum(
        len(list(getattr(feature.location, "parts", [])) or [feature.location])
        for feature in record.features
    )
    assert len(view._arc_items) == expected_segments
    assert view.scene().sceneRect().contains(view.scene().itemsBoundingRect())
