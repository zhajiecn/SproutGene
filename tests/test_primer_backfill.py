"""N05 引物数据流回填测试：PCR/引物对话框 → 序列视图轨道"""

import pytest
from Bio import SeqIO
from PySide6.QtWidgets import QApplication, QMessageBox

from sproutgene.ui.pcr_dialog import PCRDialog
from sproutgene.ui.primer_dialog import PrimerDesignDialog
from sproutgene.ui.main_window import MainWindow
from tests.test_primer3_ui import settle


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


@pytest.fixture(autouse=True)
def no_message_box(monkeypatch):
    """offscreen 下 QMessageBox 模态弹窗会阻塞测试，统一替换为记录"""
    calls = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: calls.append(("warning", a)) or QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: calls.append(("info", a)) or QMessageBox.StandardButton.Ok)
    return calls


# 模板与引物（pET28a 区段，真实可 PCR）
TEMPLATE = (
    "ATGTCCATATGGCCATCGACATGGGTGCCGATATTGCTACCCCGACCACATGAAGC"
    "TGGTGCTGTTTTGTGAACCCATGATCTCTGAACATCGTGGTGAACTTGTTGCAGTA"
    "GCATTTCATCAGTTGCGCCGTTATCACGAAGTTGAAGGTATCGATCTGGATATCG"
    "CGCTGGTGGCAAATCACCCGCTGGTGGTGGTGGTGCGCGTCGTGGCGTGTCGGGT"
    "GATGTTGAAAAAACCTGCCCAAGCGTTGAAATGAAAGGTGTTCGTTTAGCTGATG"
    "TTGCGAAAGTTCGTCGTGTTCAACCGAAATCTCTGACCCCGGCAGAAGGTGAGCC"
)


def _rc(seq: str) -> str:
    from Bio.Seq import Seq
    return str(Seq(seq).reverse_complement())


def _make_pcr_dialog(template_seq=TEMPLATE, f="ATGTCCATATGGCCATCGAC",
                     r=None):
    if r is None:
        # 反向引物 = rc(模板第 155-175 bp 区间), 必然匹配模板
        r = _rc(TEMPLATE[155:175])
    d = PCRDialog(template_seq=template_seq)
    d._primer_f_input.setText(f)
    d._primer_r_input.setText(r)
    return d


class TestPCRDialogLocate:
    def test_forward_primer_binding(self, qapp):
        d = _make_pcr_dialog()
        pos = d._locate_primer(TEMPLATE, "ATGTCCATATGGCCATCGAC", reverse=False)
        assert pos == 0  # F 引物即模板开头

    def test_reverse_primer_binding(self, qapp):
        d = _make_pcr_dialog()
        r_primer = _rc(TEMPLATE[100:120])
        pos = d._locate_primer(TEMPLATE, r_primer, reverse=True)
        assert pos == 100

    def test_missing_primer_returns_none(self, qapp):
        d = _make_pcr_dialog()
        assert d._locate_primer(TEMPLATE, "AAAAAACCCCCCGGGGGGTT", reverse=False) is None


class TestPCRDialogBackfill:
    def test_run_product_backfill_data(self, qapp):
        d = _make_pcr_dialog()
        d._run()
        data = d.backfill_result()
        assert data is not None
        primers, features = data
        assert len(primers) == 2
        f, r = primers
        assert f["direction"] == 1 and f["start"] == 0
        assert r["direction"] == -1
        assert 155 <= r["start"] < 175
        assert r["end"] - r["start"] == 20
        assert len(features) == 1
        assert "PCR产物" in features[0].qualifiers["label"]

    def test_no_template_fails_so_no_backfill(self, qapp):
        d = PCRDialog(template_seq="")
        d._run()
        assert d.backfill_result() is None


class TestPrimerDialogBackfill:
    def test_run_backfill_structure(self, qapp):
        d = PrimerDesignDialog(template_seq=TEMPLATE)
        d._run()
        settle(qapp, lambda: not d.running)
        assert d._row_data, "应至少返回一行引物对"
        primers, features = d._row_data[0]
        assert len(primers) == 2
        f, r = primers
        assert f["direction"] == 1
        assert r["direction"] == -1
        # F 绑定区应与 primer3 位置一致: tmpl[start:end] == left_seq
        assert TEMPLATE[f["start"]:f["end"]].upper() == \
            d._result_table.item(0, 1).text()
        assert len(features) == 1
        assert "产物" in features[0].qualifiers["label"]
        # 产物特征跨度为 primer3 报告的 product size
        product_size = int(
            d._result_table.item(0, 3).text().replace(" bp", ""))
        assert features[0].location.end - features[0].location.start == product_size
        d.close()


class TestMainWindowBackfill:
    def _open_record(self, w):
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        w._open_file("test_plasmid.gb")
        return rec

    def test_backfill_into_seq_view(self, qapp):
        w = MainWindow()
        rec = self._open_record(w)
        original_feature_count = len(rec.features)
        seq = str(rec.seq)
        # 用真实序列生成匹配引物
        f = seq[100:120]
        r = _rc(seq[300:320])
        d = PCRDialog(template_seq=seq)
        d._primer_f_input.setText(f)
        d._primer_r_input.setText(r)
        d._run()
        primers, features = d.backfill_result()

        w._apply_dialog_backfill(d, "PCR 模拟")

        seq_view = w._seq_view
        assert len(seq_view._primers) == len(primers)
        assert seq_view._primer_rows
        # 新轨道特征也应纳入（record.features + 产物特征）
        assert len(features) == 1
        assert len(seq_view._features) == original_feature_count + 1
        assert len(w._record.features) == original_feature_count + 1
        assert w._is_modified()
        assert w._tab_widget.currentIndex() == 1

    def test_backfill_twice_appends(self, qapp):
        w = MainWindow()
        rec = self._open_record(w)
        seq = str(rec.seq)
        d = PCRDialog(template_seq=seq)
        d._primer_f_input.setText(seq[100:120])
        d._primer_r_input.setText(_rc(seq[300:320]))
        d._run()
        w._apply_dialog_backfill(d, "PCR 模拟")
        d2 = PCRDialog(template_seq=seq)
        d2._primer_f_input.setText(seq[500:520])
        d2._primer_r_input.setText(_rc(seq[700:720]))
        d2._run()
        w._apply_dialog_backfill(d2, "PCR 模拟")
        assert len(w._seq_view._primers) == 4  # 两次各 2 条
        w._on_undo()
        assert len(w._seq_view._primers) == 2
        w._on_redo()
        assert len(w._seq_view._primers) == 4

    def test_backfill_undo_and_redo_restore_view_state(self, qapp):
        w = MainWindow()
        rec = self._open_record(w)
        seq = str(rec.seq)
        d = PCRDialog(template_seq=seq)
        d._primer_f_input.setText(seq[100:120])
        d._primer_r_input.setText(_rc(seq[300:320]))
        d._run()

        w._apply_dialog_backfill(d, "PCR 模拟")
        assert len(w._seq_view._primers) == 2
        assert len(w._seq_view._features) == len(rec.features) + 1
        assert w._tab_widget.currentIndex() == 1
        assert w._undo_action.isEnabled()
        assert "PCR 模拟回填" in w._undo_action.text()

        w._on_undo()
        assert len(w._seq_view._primers) == 0
        assert len(w._seq_view._features) == len(rec.features)
        assert w._tab_widget.currentIndex() == 2  # restore initial circular map
        assert w._redo_action.isEnabled()
        assert "PCR 模拟回填" in w._redo_action.text()

        w._on_redo()
        assert len(w._seq_view._primers) == 2
        assert len(w._seq_view._features) == len(rec.features) + 1

    def test_opening_same_file_preserves_undo_history(self, qapp):
        w = MainWindow()
        rec = self._open_record(w)
        seq = str(rec.seq)
        d = PCRDialog(template_seq=seq)
        d._primer_f_input.setText(seq[100:120])
        d._primer_r_input.setText(_rc(seq[300:320]))
        d._run()
        w._apply_dialog_backfill(d, "PCR 模拟")
        assert w._undo_action.isEnabled()

        from unittest.mock import patch
        with patch.object(QMessageBox, "question", return_value=QMessageBox.StandardButton.Discard):
            w._open_file("test_plasmid.gb")
        assert w._undo_action.isEnabled()
        assert not w._redo_action.isEnabled()
        assert len(w._sessions) == 1

    def test_no_record_no_crash(self, qapp):
        w = MainWindow()
        d = _make_pcr_dialog()
        d._run()
        w._apply_dialog_backfill(d, "PCR 模拟")  # record 为 None, 应静默返回
