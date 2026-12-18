"""生成 N12 阶段 0 的离屏序列视图基线截图与统计清单。"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from Bio.Restriction import RestrictionBatch
from PySide6.QtWidgets import QApplication

from sproutgene.io import load
from sproutgene.ui.sequence_editor import SequenceViewer


DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "docs" / "n12_phase0_sequence_baseline"
SAMPLES = (
    ("ordinary", PROJECT_ROOT / "sproutgene/ui/help_assets/examples/dna.sgene"),
    ("dense", PROJECT_ROOT / "test_plasmid.gb"),
    ("cross_origin", PROJECT_ROOT / "tests" / "fixtures" / "circular_cross_origin.gb"),
)
COMMON_ENZYME_NAMES = (
    "EcoRI", "BamHI", "HindIII", "XhoI", "NdeI", "NcoI", "NotI", "XbaI",
    "SacI", "KpnI", "PstI", "SalI", "SmaI", "BglII", "NheI", "SpeI",
    "BstBI", "ClaI", "ApaI", "AgeI", "BsaI", "BbsI", "BsmBI",
)
VIEWPORT_WIDTH = 1600
VIEWPORT_HEIGHT = 900


def find_common_enzymes(record) -> list[tuple[str, list[int]]]:
    """返回与主窗口酶分析面板一致的常用酶切位点输入。"""
    results = RestrictionBatch(list(COMMON_ENZYME_NAMES)).search(record.seq)
    return [
        (str(enzyme), [int(site) for site in sites])
        for enzyme, sites in results.items() if sites
    ]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def capture_sample(
    app: QApplication, identifier: str, path: Path, output_dir: Path
) -> dict:
    record = load(str(path))
    enzymes = find_common_enzymes(record)
    view = SequenceViewer()
    view.resize(VIEWPORT_WIDTH, VIEWPORT_HEIGHT)
    view.set_sequence(str(record.seq), record.features, cut_sites=enzymes)
    view.show()
    app.processEvents()
    view._rebuild()
    app.processEvents()

    image_path = output_dir / f"{identifier}.png"
    if not view.grab().save(str(image_path), "PNG"):
        raise RuntimeError(f"无法保存序列视图截图: {image_path}")

    scene_rect = view.scene().sceneRect()
    first, last = view._visible_line_range()
    result = {
        "id": identifier,
        "source": str(path.relative_to(PROJECT_ROOT)),
        "source_sha256": sha256(path),
        "sequence_length": len(record.seq),
        "feature_count": len(record.features),
        "compound_feature_count": sum(
            1 for feature in record.features
            if len(getattr(feature.location, "parts", ())) > 1
        ),
        "enzyme_name_count": len(enzymes),
        "cut_site_count": sum(len(sites) for _, sites in enzymes),
        "viewport": [VIEWPORT_WIDTH, VIEWPORT_HEIGHT],
        "bases_per_line": view._bases_per_line,
        "line_count": view._line_count,
        "block_height": view._block_height,
        "content_height": view._line_count * view._block_height + 20,
        "font_size": view._font_size(),
        "char_width": round(view._char_width, 2),
        "feature_row_count": len(view._feature_rows),
        "primer_row_count": len(view._primer_rows),
        "cds_translation_track_count": len(view._cds),
        "show_complement": view._show_complement,
        "line_width_mode": (
            "adaptive" if view._bases_per_line_override is None
            else f"fixed:{view._bases_per_line_override}"
        ),
        "inline_translation_tracks": view._show_inline_translations,
        "strand_rows": 2 if view._show_complement else 1,
        "visible_line_range": [first, last],
        "scene_item_count": len(view.scene().items()),
        "expected_line_count": math.ceil(len(record.seq) / view._bases_per_line),
        "scene_rect": [
            round(scene_rect.x(), 2), round(scene_rect.y(), 2),
            round(scene_rect.width(), 2), round(scene_rect.height(), 2),
        ],
        "image": image_path.name,
    }
    view.close()
    return result


def main(
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    purpose: str = "N12 phase 0 sequence-view visual baseline",
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    app = QApplication.instance() or QApplication([])
    samples = [
        capture_sample(app, identifier, path, output_dir)
        for identifier, path in SAMPLES
    ]
    manifest = {
        "purpose": purpose,
        "renderer": "SequenceViewer",
        "samples": samples,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="生成 N12 序列视图的离屏截图与统计清单。"
    )
    parser.add_argument(
        "--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR,
        help="截图与 manifest 的输出目录（默认：阶段 0 基线目录）。",
    )
    parser.add_argument(
        "--purpose", default="N12 phase 0 sequence-view visual baseline",
        help="写入 manifest 的用途说明。",
    )
    args = parser.parse_args()
    main(args.output_dir, args.purpose)
