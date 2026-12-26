"""Selection-bound design. Only verified, uniquely mapped pairs can be committed."""
from copy import deepcopy
import json

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QScrollArea, QVBoxLayout, QWidget
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPlainTextEdit, QPushButton, QSpinBox

from sproutgene.core.flanking_pcr import FlankWindow, verify_candidates
from sproutgene.core.pcr_results import PCRTemplate, normalize_dna
from sproutgene.core.primer3_service import build_design_request, design
from sproutgene.ui.primer_dialog import PrimerDesignDialog
from sproutgene.ui.primer_result_export import write_csv
from sproutgene.ui.primer_result_table import FlankResultTable


class FlankingDialog(PrimerDesignDialog):
    table_type = FlankResultTable

    def __init__(self, *args, **kwargs):
        self._candidates = ()
        self._window = None
        self._preview = None
        super().__init__(*args, **kwargs)
        self._template_input.setReadOnly(True)
        self._template_input.parentWidget().hide()
        self._width = QSpinBox()
        self._width.setRange(18, 1000000)
        self._width.setValue(200)
        self._width.setSuffix(" bp")
        self._topology = QComboBox()
        self._control_topology = QComboBox()
        for combo in (self._topology, self._control_topology):
            combo.addItem("环状", "circular")
            combo.addItem("线性", "linear")
        self._topology.setCurrentIndex(self._topology.findData(self._source_context["topology"]))
        self._range = QLabel()
        self._range.setWordWrap(True)
        bar = QHBoxLayout()
        for widget in (QLabel("母分子"), self._topology, QLabel("每侧搜索"), self._width, self._range):
            bar.addWidget(widget)
        bar.setStretchFactor(self._range, 1)
        self.layout().insertLayout(1, bar)
        comparison = QHBoxLayout()
        self._control = QPlainTextEdit()
        self._control.setPlaceholderText("可选，粘贴空载体 DNA 或单条 FASTA，与母分子使用同一对引物比较")
        self._control.setMaximumHeight(54)
        for widget in (QLabel("空载体"), self._control_topology, self._control):
            comparison.addWidget(widget)
        self.layout().insertLayout(2, comparison)
        self._details = QLabel()
        self._details.setTextFormat(Qt.TextFormat.PlainText)
        self._details.setWordWrap(True)
        self._simulate = QPushButton("用这一对模拟 PCR")
        self._simulate.clicked.connect(self._simulate_selected)
        self._commit_row.insertWidget(0, self._simulate)
        self.layout().insertWidget(self.layout().indexOf(self._metadata), self._details)
        self._backfill_btn.setText("回填到来源文档")
        self._run_btn.setText("设计外侧引物")
        self._product_min.setRange(1, 1048576)
        self._product_max.setRange(1, 1048576)
        self._width.valueChanged.connect(self._configure)
        self._topology.currentIndexChanged.connect(self._configure)
        self._control.textChanged.connect(self._input_changed)
        self._control_topology.currentIndexChanged.connect(self._input_changed)
        self._result_table.itemSelectionChanged.connect(self._preview_row)
        self._result_table.cellClicked.connect(lambda *_: self._preview_row())
        self.finished.connect(self._clear_preview)
        # Keep the form reachable on laptops and when crossing DPI boundaries.
        content = QWidget()
        content.setLayout(self.layout())
        content.setMinimumSize(780, 560)
        self._form_scroll = QScrollArea(self)
        self._form_scroll.setWidgetResizable(True)
        self._form_scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self._form_scroll.setWidget(content)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addWidget(self._form_scroll)
        self.setMinimumSize(400, 280)

    def bind_flanks(self, preview, simulate):
        self._preview = preview
        self._simulate_pair = simulate
        self.setWindowTitle("验证插入片段 PCR · " + self._document_name)
        self._configure()

    def _replace_selection(self):
        if super()._replace_selection():
            self._configure()

    def _configure(self):
        self._input_changed()
        self._window = None
        try:
            window = FlankWindow.build(self._selection, self._topology.currentData(), self._width.value())
            self._window = window
            self._original_template = window.template
            self._template_input.setPlainText(window.template)
            self._product_min.setValue(self._selection.length + 36)
            self._product_max.setValue(len(window.template))
            self._range.setText(f"实际左侧 {window.left} bp  ·  右侧 {window.right} bp")
            self._status.setText("确认母分子拓扑和选区后开始。产物长度不能判断插入方向。")
        except ValueError as exc:
            self._range.setText(str(exc))
            self._status.setText("无法设计，请调整选区或母分子拓扑")
        self._refresh_actions()

    def _clear_results(self):
        super()._clear_results()
        self._candidates = ()
        self._clear_preview()

    def _operation(self, template):
        window, config = self._window, self._engine_config
        if not window or template != window.template:
            raise ValueError("请重新确认选区")
        request = build_design_request(template, product_min=self._product_min.value(),
            product_max=self._product_max.value(), num_return=self._num_return.value(),
            target=window.target)
        raw = self._control.toPlainText().strip()
        control = PCRTemplate(normalize_dna(raw), self._control_topology.currentData()) if raw else None

        def run(token, progress):
            result = design(request, engine_config=config, cancellation_token=token, progress=progress)
            return verify_candidates(window, result, control, token, progress)
        return run

    def _show_result(self, pair, fingerprint):
        result, self._candidates = pair
        super()._show_result(result, fingerprint)
        if not self._rows:
            self._status.setText("未找到符合条件的外侧引物。请调整两侧范围或产物长度。")

    def _candidate_data(self, index, result, provenance):
        candidate = self._candidates[index]
        if candidate.mapped is None:
            return None
        primers, features = deepcopy(candidate.mapped)
        snapshot = deepcopy(provenance)
        size = result.raw[f"PRIMER_PAIR_{index}_PRODUCT_SIZE"]
        snapshot.update(selected_pair_index=index, selected_pair=dict(primers=primers, product_length=size))
        features[0].qualifiers["sproutgene_primer3_provenance"] = [json.dumps(
            snapshot, ensure_ascii=False, sort_keys=True, allow_nan=False)]
        return primers, features

    def _cells(self, row):
        return row.cells() + self._candidates[row.number-1].details

    def _write_rows(self, path, rows):
        write_csv(path, rows, extra_headers=self.table_type.HEADERS[7:],
                  extras=[self._candidates[r.number-1].details for r in rows])

    def _clipboard(self, rows, headers, column):
        lines = [self._cells(r) for r in rows]
        if column is not None:
            return "\n".join(line[column] for line in lines)
        return "\n".join("\t".join(line) for line in ([headers] if headers else []) + lines)

    def _single_index(self):
        indexes = self._result_table.selected_rows()
        if self._results_valid() and len(indexes) == 1:
            return indexes[0]
        return None

    def _can_backfill(self):
        index = self._single_index()
        return (index is not None and self._row_data[index] is not None
                and self._window.topology == self._source_context["topology"]
                and super()._can_backfill())

    def _refresh_actions(self):
        super()._refresh_actions()
        if not hasattr(self, "_simulate"):
            return
        index = self._single_index()
        self._run_btn.setEnabled(not self.running and self._window is not None)
        self._simulate.setEnabled(index is not None and self._source_valid())
        if index is None:
            self._details.setText("选择一行预览。蓝色为产物，绿色为正向，红色为反向。")
            return
        f, r, gap, status, comparison = self._candidates[index].details
        self._details.setText(f"正向 {f}  ·  反向 {r}  ·  间隔 {gap} bp  ·  {status}  ·  空载体 {comparison}")
        self._details.setToolTip("蓝色为产物，绿色为正向，红色为反向。长度相符不能确认方向和序列。")
        if self._window.topology != self._source_context["topology"]:
            self._backfill_btn.setToolTip("模拟拓扑与来源不符，无法回填")
        elif not self._row_data[index]:
            self._backfill_btn.setToolTip(status)

    def _clear_preview(self):
        if self._preview:
            self._preview(())

    def _preview_row(self):
        index = self._single_index()
        if index is not None and self._source_valid():
            self._preview(self._candidates[index].locations)
        else:
            self._clear_preview()

    def _simulate_selected(self):
        index = self._single_index()
        if index is not None and self._source_valid():
            row = self._rows[index]
            self._simulate_pair((row.forward, row.reverse), self._window.topology)
