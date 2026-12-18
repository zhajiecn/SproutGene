"""Whole-result refreshes invalidate old cell identities before shrinking rows."""
from Bio.Seq import Seq
from PySide6.QtCore import QPersistentModelIndex
from PySide6.QtWidgets import QMessageBox

from sproutgene.ui.enzyme_panel import EnzymePanel
from sproutgene.ui.primer_dialog import PrimerDesignDialog
from tests.test_primer3_ui import settle
from PySide6.QtWidgets import QApplication
from types import SimpleNamespace


def test_digest_shrink_and_clear_drop_old_selection_and_cell_identity():
    panel = EnzymePanel()
    sequence = ("GAATTC" + "A" * 14) * 3
    table = panel._fragment_table
    panel.set_enzyme_data([("EcoRI", [2, 22, 42])], len(sequence), sequence)
    assert table.rowCount() == 3
    table.selectRow(0)
    first_cell = QPersistentModelIndex(table.model().index(0, 1))
    header = table.horizontalHeaderItem(1).text()

    # The row at index 0 still exists, but now represents a different fragment.
    # Its previous identity must be invalidated, rather than silently reused.
    panel.set_enzyme_data([("EcoRI", [2])], len(sequence), sequence)
    assert table.rowCount() == 1 and not first_cell.isValid()
    assert not table.selectedItems()
    assert table.item(0, 1).text() == "60 bp"
    assert panel._get_selected_fragments() == panel.available_fragments()
    assert table.horizontalHeaderItem(1).text() == header

    table.selectRow(0)
    last_cell = QPersistentModelIndex(table.model().index(0, 1))
    panel.set_enzyme_data([], len(sequence), sequence)
    assert table.rowCount() == 0 and not last_cell.isValid()
    assert not panel.available_fragments() and not panel._get_selected_fragments()
    assert table.horizontalHeaderItem(1).text() == header
    panel.close()


def _primer_results(template, count, start=0):
    result = {"PRIMER_PAIR_NUM_RETURNED": count}
    for i in range(count):
        left, right, size = start + i, start + i + 100, 18
        result.update({
            f"PRIMER_LEFT_{i}": [left, size],
            f"PRIMER_RIGHT_{i}": [right, size],
            f"PRIMER_LEFT_{i}_SEQUENCE": template[left:left + size],
            f"PRIMER_RIGHT_{i}_SEQUENCE": str(Seq(template[right - size + 1:right + 1]).reverse_complement()),
            f"PRIMER_PAIR_{i}_PRODUCT_SIZE": right - left + 1,
            f"PRIMER_LEFT_{i}_TM": 60., f"PRIMER_RIGHT_{i}_TM": 60.,
            f"PRIMER_LEFT_{i}_GC_PERCENT": 50., f"PRIMER_RIGHT_{i}_GC_PERCENT": 50.,
            f"PRIMER_PAIR_{i}_PENALTY": 1.,
        })
    return result


def test_primer_redesign_shrink_and_empty_reset_cells_and_backfill(monkeypatch):
    from sproutgene.core import primer3_service

    template = "ACGT" * 100
    outputs = iter([_primer_results(template, 3), _primer_results(template, 1, start=40),
                    _primer_results(template, 0)])
    monkeypatch.setattr(primer3_service, "design", lambda request, **kw:
        SimpleNamespace(raw=next(outputs), request=request, provenance={"fixture": "table identity"}))
    monkeypatch.setattr(QMessageBox, "information", lambda *_: QMessageBox.StandardButton.Ok)
    dialog = PrimerDesignDialog(template_seq=template)
    table = dialog._result_table
    dialog._run()
    settle(QApplication.instance(), lambda: not dialog.running)
    assert table.rowCount() == 3
    table.selectRow(0)
    first_cell = QPersistentModelIndex(table.model().index(0, 1))
    header = table.horizontalHeaderItem(1).text()

    dialog._run()
    settle(QApplication.instance(), lambda: not dialog.running)
    assert table.rowCount() == 1 and not first_cell.isValid()
    assert not table.selectedItems()
    assert list(dialog._row_data) == [0]
    assert dialog._row_data[0][0][0]["start"] == 40
    assert table.horizontalHeaderItem(1).text() == header
    assert dialog._backfill_btn.isEnabled()

    table.selectRow(0)
    remaining_cell = QPersistentModelIndex(table.model().index(0, 1))
    dialog._run()
    settle(QApplication.instance(), lambda: not dialog.running)
    assert table.rowCount() == 0 and not remaining_cell.isValid()
    assert not dialog._row_data and not dialog._backfill_btn.isEnabled()
    assert dialog.backfill_result() is None
    assert table.horizontalHeaderItem(1).text() == header
    dialog.close()
