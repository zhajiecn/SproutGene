"""Presentation-only fixtures. No design engine or user files required."""
import pytest
from PySide6.QtCore import Qt, QPoint
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QHeaderView, QTableWidgetItem

from sproutgene.ui.primer_dialog import PrimerDesignDialog
from sproutgene.ui.primer_result_table import PrimerResultTable
from sproutgene.utils.settings import _settings


@pytest.fixture(autouse=True)
def clean_widths():
    _settings().remove(PrimerResultTable.WIDTH_KEY)
    yield
    _settings().remove(PrimerResultTable.WIDTH_KEY)


def test_drag_restore_and_reset_widths(stable_qapplication):
    d = PrimerDesignDialog(engine_config={})
    table = d._result_table
    d.resize(650, 560)
    d.show()
    stable_qapplication.processEvents()
    h = table.horizontalHeader()
    assert table.horizontalScrollBar().maximum() > 0
    assert all(h.sectionResizeMode(i) == QHeaderView.ResizeMode.Interactive for i in range(7))
    edge = QPoint(h.sectionViewportPosition(2) - 1, h.height() // 2)
    old = h.sectionSize(1)
    QTest.mousePress(h.viewport(), Qt.MouseButton.LeftButton, pos=edge)
    QTest.mouseMove(h.viewport(), edge + QPoint(35, 0))
    QTest.mouseRelease(h.viewport(), Qt.MouseButton.LeftButton, pos=edge + QPoint(35, 0))
    assert h.sectionSize(1) == old + 35
    d.resize(1150, 700)
    d.close()
    reopened = PrimerResultTable()
    assert reopened.columnWidth(1) == old + 35
    reopened.reset_widths()
    assert reopened.columnWidth(1) == old
    assert not _settings().contains(table.WIDTH_KEY)


@pytest.mark.parametrize("invalid", [[12], [0]*7, ["bad"]*7, [5000]*7, "wrong"])
def test_widths_are_validated(invalid):
    _settings().setValue(PrimerResultTable.WIDTH_KEY, invalid)
    table = PrimerResultTable()
    assert table.columnWidth(1) == 240
    table.setRowCount(1)
    table.setItem(0, 1, QTableWidgetItem("long value " * 10))
    table.fit_columns()
    assert table.columnWidth(1) > 240


def populate(dialog, count=3):
    from types import SimpleNamespace
    data = {"PRIMER_PAIR_NUM_RETURNED": count}
    for i in range(count):
        for side in ("LEFT", "RIGHT"):
            prefix = f"PRIMER_{side}_{i}_"
            data[prefix + "SEQUENCE"] = f"{side}-{i}-" + "sample" * 8
            data[prefix + "TM"] = 12.345 + i
            data[prefix + "GC_PERCENT"] = 21.123 + i
        data[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"] = 100 + i
        data[f"PRIMER_PAIR_{i}_PENALTY"] = 0.1234567 + i
    result = SimpleNamespace(raw=data, request=SimpleNamespace(template="fixture"), provenance={})
    dialog._show_result(result, dialog._fingerprint())


@pytest.fixture
def dialog(monkeypatch, stable_qapplication):
    d = PrimerDesignDialog(template_seq="fixture", engine_config={}, allow_backfill=False)
    monkeypatch.setattr(d, "_build_backfill", lambda i, *args, **kwargs: ("row", i))
    populate(d)
    d.show()
    d.activateWindow()
    stable_qapplication.processEvents()
    yield d
    d.close()
    d.deleteLater()


def select_last_first(table):
    from PySide6.QtCore import QItemSelectionModel
    flags = QItemSelectionModel.SelectionFlag
    table.selectRow(2)
    table.selectionModel().select(table.model().index(0, 1), flags.Rows | flags.Select)
    assert table.selected_rows() == (0, 2)


def test_copy_shortcuts_and_focus(dialog, stable_qapplication):
    from PySide6.QtGui import QKeySequence
    table = dialog._result_table
    table.setColumnWidth(1, 42)
    table.setFocus()
    select_last_first(table)
    clip = stable_qapplication.clipboard()
    copy = QKeySequence(QKeySequence.StandardKey.Copy)
    QTest.keySequence(table, copy)
    lines = clip.text().splitlines()
    assert [line.split("\t") for line in lines] == [list(dialog._rows[i].cells()) for i in (0, 2)]
    assert not dialog._backfill_btn.isEnabled()
    dialog._template_input.setFocus()
    dialog._template_input.selectAll()
    QTest.keySequence(dialog._template_input, copy)
    assert clip.text() == "fixture"
    table.setFocus()
    table.clearSelection()
    QTest.keySequence(table, copy)
    assert clip.text() == "fixture"
    QTest.keySequence(table, QKeySequence(QKeySequence.StandardKey.SelectAll))
    assert table.selected_rows() == (0, 1, 2)


def test_copy_menu_and_context_target(dialog, stable_qapplication):
    table = dialog._result_table
    clip = stable_qapplication.clipboard()
    select_last_first(table)
    def cell(r, c):
        return table.context_cell(table.visualItemRect(table.item(r, c)).center())
    index = cell(2, 2)
    assert table.selected_rows() == (0, 2)
    dialog._copy_rows(cell=index)
    assert clip.text() == dialog._rows[2].reverse
    dialog._populate_copy_menu()
    actions = dialog._copy_menu.actions()
    actions[1].trigger()
    assert clip.text().splitlines()[0].split("\t") == list(table.HEADERS)
    assert len(clip.text().splitlines()) == 3
    for i in (1, 2):
        actions[i + 1].trigger()
        assert clip.text().splitlines() == [dialog._rows[r][i] for r in (0, 2)]
    cell(1, 1)
    assert table.selected_rows() == (1,)
    dialog._copy_btn.click()
    assert clip.text() == "\t".join(dialog._rows[1].cells())
    table.clearSelection()
    assert not table.context_cell(QPoint(-1, -1)).isValid()
    dialog._populate_copy_menu()
    dialog._copy_menu.actions()[-1].trigger()
    assert len(clip.text().splitlines()) == 4


def test_export_button_and_subset(dialog, tmp_path, monkeypatch):
    import csv
    from PySide6.QtWidgets import QFileDialog
    from sproutgene.ui.primer_result_export import CSV_HEADERS
    paths = iter(["全部", "选中.CSV"])
    titles = []

    def choose(parent, title, name, *args, **kwargs):
        titles.append(title)
        assert name.startswith("primer_results_") and name.endswith(".csv")
        return str(tmp_path / next(paths)), ""

    monkeypatch.setattr(QFileDialog, "getSaveFileName", choose)
    assert dialog._export_btn.isEnabled() and not dialog._export_selected.isEnabled()
    dialog._export_btn.click()
    select_last_first(dialog._result_table)
    assert dialog._export_selected.isEnabled()
    dialog._export_selected.trigger()
    assert "全部 3 行" in titles[0] and "选中 2 行" in titles[1]
    for path, expected in (("全部.csv", (0, 1, 2)), ("选中.CSV", (0, 2))):
        data = (tmp_path / path).read_bytes()
        assert data.startswith(b"\xef\xbb\xbf") and data.endswith(b"\r\n")
        header, *rows = csv.reader(data.decode("utf-8-sig").splitlines())
        assert header == list(CSV_HEADERS) and len(header) == 9
        assert rows == [list(map(str, dialog._rows[i])) for i in expected]
        assert rows[0][-1] == "0.1234567"
    assert dialog.isVisible() and dialog._result_table.selected_rows() == (0, 2)


def test_csv_roundtrip_and_validation(dialog, tmp_path):
    import csv
    from sproutgene.ui.primer_result_export import write_csv
    row = dialog._rows[0]._replace(forward='text,"quoted"\nsecond line')
    path = tmp_path / "sample.csv"
    write_csv(path, [row])
    with path.open(encoding="utf-8-sig", newline="") as stream:
        assert list(csv.reader(stream))[1] == list(map(str, row))
    before = path.read_bytes()
    for bad in ([], [row._replace(score=float("nan"))], [row._replace(reverse="")]):
        with pytest.raises(ValueError):
            write_csv(path, bad)
        assert path.read_bytes() == before
    with pytest.raises(OSError):
        write_csv(tmp_path / "missing" / "sample.csv", [row])


def test_cancel_and_confirm_final_filename(dialog, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    path = tmp_path / "already.csv"
    path.write_bytes(b"existing")
    paths = iter(["", str(path.with_suffix("")), str(path)])
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (next(paths), ""))
    answers = iter([QMessageBox.StandardButton.No, QMessageBox.StandardButton.Yes])

    def confirm(parent, title, text, *args):
        assert str(path) in text
        return next(answers)

    monkeypatch.setattr(QMessageBox, "question", confirm)
    for _ in range(2):
        dialog._export_csv()
        assert path.read_bytes() == b"existing"
    dialog._export_csv()
    assert path.read_bytes().startswith(b"\xef\xbb\xbf")


@pytest.mark.parametrize("change", ["context", "new_batch", "selection"])
def test_export_rechecks_after_chooser(dialog, tmp_path, monkeypatch, change):
    from PySide6.QtWidgets import QFileDialog
    dialog._result_table.selectRow(0)
    path = tmp_path / "stale.csv"

    def choose(*args, **kwargs):
        if change == "context":
            dialog._context_provider = lambda: "different"
        elif change == "new_batch":
            populate(dialog)
            dialog._result_table.selectRow(0)
        else:
            dialog._result_table.clearSelection()
        return str(path), ""

    monkeypatch.setattr(QFileDialog, "getSaveFileName", choose)
    dialog._export_csv(selected_only=True)
    assert not path.exists()


@pytest.mark.parametrize("failure", ["short_write", "commit"])
def test_atomic_failure_keeps_old_file(dialog, tmp_path, monkeypatch, failure):
    from sproutgene.ui import primer_result_export as export
    path = tmp_path / "results.csv"
    path.write_bytes(b"before")

    class BrokenSave(export.QSaveFile):
        def write(self, data):
            return super().write(data[:-1] if failure == "short_write" else data)

        def commit(self):
            self.cancelWriting()
            return super().commit()

    monkeypatch.setattr(export, "QSaveFile", BrokenSave)
    with pytest.raises(OSError):
        export.write_csv(path, dialog._rows)
    assert path.read_bytes() == b"before"


def test_only_one_actually_selected_row_can_backfill(dialog, monkeypatch):
    from PySide6.QtWidgets import QMessageBox
    monkeypatch.setattr(QMessageBox, "information", lambda *args: None)
    dialog._allow_backfill = True
    table = dialog._result_table
    select_last_first(table)
    assert not dialog._backfill_btn.isEnabled()
    assert "单行" in dialog._backfill_btn.toolTip()
    dialog._on_backfill()
    assert dialog.backfill_result() is None
    table.clearSelection()
    assert table.currentRow() >= 0
    dialog._on_backfill()
    assert dialog.backfill_result() is None
    table.selectRow(1)
    assert dialog._backfill_btn.isEnabled()
    dialog._on_backfill()
    assert dialog.backfill_result() == ("row", 1)


@pytest.mark.parametrize("change", ["empty", "input", "parameter", "context", "busy"])
def test_invalid_results_do_not_leave_dialog(dialog, stable_qapplication, monkeypatch, change):
    from PySide6.QtWidgets import QFileDialog
    def unexpected(*args, **kwargs):
        pytest.fail("invalid result opened the save panel")
    monkeypatch.setattr(QFileDialog, "getSaveFileName", unexpected)
    dialog._result_table.selectRow(0)
    clip = stable_qapplication.clipboard()
    clip.setText("existing")
    if change == "empty":
        populate(dialog, 0)
    elif change == "input":
        dialog._template_input.setPlainText("different")
    elif change == "parameter":
        dialog._num_return.setValue(4)
    elif change == "context":
        dialog._context_provider = lambda: "another document"
    else:
        dialog._worker = object()
        dialog._set_busy(True)
    try:
        dialog._copy_rows(all_rows=True)
        dialog._export_csv()
        assert clip.text() == "existing"
        assert not any(widget.isEnabled() for widget in (
            dialog._export_btn, dialog._copy_btn, dialog._backfill_btn))
    finally:
        dialog._worker = None


def test_replacing_results_invalidates_target_and_preserves_width(dialog, stable_qapplication):
    from PySide6.QtCore import QPersistentModelIndex
    table = dialog._result_table
    table.setColumnWidth(1, 301)
    table.selectRow(2)
    target = QPersistentModelIndex(table.model().index(2, 1))
    dialog._clear_results()
    populate(dialog, 1)
    assert table.columnWidth(1) == 301
    assert not table.selected_rows() and not target.isValid()
    clip = stable_qapplication.clipboard()
    clip.setText("old")
    dialog._copy_rows(cell=target)
    assert clip.text() == "old"
    assert dialog._export_all.isEnabled() and not dialog._export_selected.isEnabled()


def test_error_is_reported_without_losing_results(dialog, monkeypatch, tmp_path):
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    path = tmp_path / "missing" / "test.csv"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (str(path), ""))
    warnings = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: warnings.append(args))
    dialog._result_table.selectRow(2)
    dialog._export_selected.trigger()
    assert len(warnings) == 1 and not path.exists()
    assert dialog._results_valid() and dialog._result_table.selected_rows() == (2,)


def test_header_double_click_and_all_columns(dialog, stable_qapplication):
    table = dialog._result_table
    header = table.horizontalHeader()
    dialog.resize(1300, 720)
    stable_qapplication.processEvents()
    table.horizontalScrollBar().setValue(0)
    for col in range(table.columnCount()):
        start = header.sectionSize(col)
        point = QPoint(header.sectionViewportPosition(col) + start - 1, header.height() // 2)
        end = point + QPoint(10, 0)
        QTest.mousePress(header.viewport(), Qt.MouseButton.LeftButton, pos=point)
        QTest.mouseMove(header.viewport(), end)
        QTest.mouseRelease(header.viewport(), Qt.MouseButton.LeftButton, pos=end)
        assert header.sectionSize(col) == start + 10
    table.setColumnWidth(1, 60)
    edge = QPoint(header.sectionViewportPosition(2) - 1, header.height() // 2)
    QTest.mouseDClick(header.viewport(), Qt.MouseButton.LeftButton, pos=edge)
    assert table.columnWidth(1) >= table.sizeHintForColumn(1) > 60


def test_narrow_window_and_refresh_actions(dialog, stable_qapplication):
    dialog.resize(650, 560)
    stable_qapplication.processEvents()
    assert not dialog._width_btn.isVisible()
    assert dialog._result_table.viewport().height() >= sum(dialog._result_table.rowHeight(i)
                                                           for i in range(3))
    assert dialog._copy_btn.isVisible() and dialog._export_btn.isVisible()
    assert not dialog._copy_btn.geometry().intersects(dialog._export_btn.geometry())
    dialog.resize(1040, 730)
    stable_qapplication.processEvents()
    assert dialog._width_btn.isVisible()
    assert not dialog._width_btn.geometry().intersects(dialog._copy_btn.geometry())
