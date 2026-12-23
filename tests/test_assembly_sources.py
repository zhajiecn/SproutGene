"""N06：当前项目/酶切片段导入组装对话框的回归测试。"""

import pytest
from PySide6.QtWidgets import QApplication

import sproutgene.ui.main_window as main_window_module
from sproutgene.core.enzymes import Fragment
from sproutgene.ui.assembly_dialog import AssemblyDialog
from sproutgene.ui.main_window import MainWindow


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


class TestAssemblyDialogSources:
    def test_selected_sources_append_in_selection_order(self, qapp):
        sources = [
            {"kind": "当前质粒", "label": "vector (50 bp)", "sequence": "ATGC"},
            {"kind": "酶切片段", "label": "insert (50 bp)", "sequence": "GCTA"},
        ]
        dialog = AssemblyDialog(mode="gibson", fragment_sources=sources)

        assert dialog._source_list.count() == 2
        assert dialog._append_source_btn.isEnabled()
        dialog._source_list.item(0).setSelected(True)
        dialog._source_list.item(1).setSelected(True)
        dialog._append_selected_sources()

        assert dialog._seq_input.toPlainText() == "ATGC\n\nGCTA"

    def test_source_import_preserves_manual_input(self, qapp):
        dialog = AssemblyDialog(
            mode="gibson",
            fragment_sources=[{"label": "insert", "sequence": "GCTA"}],
        )
        dialog._seq_input.setPlainText("ATGC")
        dialog._source_list.item(0).setSelected(True)
        dialog._append_selected_sources()

        assert dialog._seq_input.toPlainText() == "ATGC\n\nGCTA"

    def test_no_current_project_source_is_safe(self, qapp):
        dialog = AssemblyDialog(mode="golden_gate")

        assert dialog._source_list.count() == 0
        assert not dialog._append_source_btn.isEnabled()

    def test_imported_sources_run_through_existing_gibson_path(self, qapp):
        overlap_a = "TTAAGAAGGAGATATACCGGATCC"
        overlap_b = "ACCTCGAGTAATGAGTTAACTTAAG"
        dialog = AssemblyDialog(
            mode="gibson",
            fragment_sources=[
                {"label": "vector", "sequence": overlap_a + overlap_b, "topology": "circular"},
                {"label": "insert", "sequence": overlap_a + "T" * 200 + overlap_b},
            ],
        )
        for row in range(dialog._source_list.count()):
            dialog._source_list.item(row).setSelected(True)
        dialog._append_selected_sources()
        dialog._run()

        assert "成功" in dialog._result_view.toPlainText()


class TestMainWindowAssemblySources:
    def test_current_record_and_digest_fragments_are_exposed(self, qapp):
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        fragment = Fragment(
            start=20, end=80, length=60, seq="A" * 60, gc_content=0.0,
            full_seq="A" * 60, left_enzyme="EcoRI", right_enzyme="BamHI",
        )
        window._enzyme_panel._fragments = [fragment]

        sources = window._assembly_fragment_sources()

        assert sources[0]["kind"] == "当前质粒"
        assert sources[0]["sequence"] == str(window._record.seq)
        assert sources[1]["kind"] == "酶切片段"
        assert sources[1]["sequence"] == "A" * 60
        assert "EcoRI / BamHI" in sources[1]["label"]

    @pytest.mark.parametrize(
        ("action_name", "expected_mode"),
        [("_on_gibson", "gibson"), ("_on_golden_gate", "golden_gate")],
    )
    def test_assembly_dialog_receives_current_sources(
        self, qapp, monkeypatch, action_name, expected_mode
    ):
        received = {}

        from PySide6.QtWidgets import QDialog
        class StubAssemblyDialog(QDialog):
            def __init__(self, parent, mode, fragment_sources):
                super().__init__(parent)
                self._report = self._open_product_path = None
                received["parent"] = parent
                received["mode"] = mode
                received["sources"] = fragment_sources

            def exec(self):
                raise AssertionError("unexpected modal assembly")

        monkeypatch.setattr(main_window_module, "AssemblyDialog", StubAssemblyDialog)
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        dialog = getattr(window, action_name)()
        assert dialog.isVisible() and not dialog.isModal()
        dialog.reject()

        assert received["parent"] is window
        assert received["mode"] == expected_mode
        assert received["sources"][0]["sequence"] == str(window._record.seq)
