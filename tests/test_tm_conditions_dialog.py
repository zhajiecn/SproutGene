"""Tm 条件持久化、对话框和主窗口刷新测试。"""

import pytest
from PySide6.QtWidgets import QApplication

from sproutgene.core.thermodynamics import TmConditions
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.tm_conditions_dialog import TmConditionsDialog
from sproutgene.utils import settings
from tests.test_primer3_ui import settle


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def test_tm_conditions_settings_roundtrip_and_recover_from_invalid_storage():
    original = settings.get_tm_conditions()
    try:
        requested = TmConditions(
            mv_conc=90, dv_conc=2, dna_conc=25, dmso_conc=4,
            dmso_fact=0.7, annealing_temp_c=55, max_nn_length=70,
        )
        settings.set_tm_conditions(requested)
        assert settings.get_tm_conditions() == requested

        settings._settings().setValue("tm_conditions/mv_conc", -1)
        assert settings.get_tm_conditions() == TmConditions()
    finally:
        settings.set_tm_conditions(original)


def test_tm_conditions_dialog_edits_and_restores_defaults(qapp):
    dialog = TmConditionsDialog(TmConditions(
        mv_conc=75, tm_method="breslauer", annealing_temp_c=55, max_nn_length=70,
    ))
    try:
        assert dialog.conditions().mv_conc == 75
        assert dialog.conditions().tm_method == "breslauer"
        assert dialog.conditions().annealing_temp_c == 55
        assert dialog.conditions().max_nn_length == 70
        dialog._controls["mv_conc"].setValue(120)
        dialog._controls["salt_corrections_method"].setCurrentIndex(1)
        edited = dialog.conditions()
        assert edited.mv_conc == 120
        assert edited.salt_corrections_method == "owczarzy"

        dialog.restore_defaults()
        assert dialog.conditions() == TmConditions()
    finally:
        dialog.close()


def test_main_window_persists_conditions_and_refreshes_selected_tm(qapp):
    original = settings.get_tm_conditions()
    window = None
    try:
        settings.set_tm_conditions(TmConditions())
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        window._seq_view.set_selection(20, 50)
        settle(qapp, lambda: window._selection_info_bar._tm_estimate is not None)
        previous = window._selection_info_bar._summary.text()

        requested = TmConditions(mv_conc=100, dna_conc=25)
        window._apply_tm_conditions(requested)
        settle(qapp, lambda: window._selection_info_bar._tm_estimate is not None)

        assert settings.get_tm_conditions() == requested
        assert window._selection_info_bar.tm_conditions == requested
        assert window._selection_info_bar._summary.text() != previous
        assert "一价盐 100 mM" in window._selection_info_bar._summary.toolTip()
    finally:
        if window is not None:
            window.close()
        settings.set_tm_conditions(original)
