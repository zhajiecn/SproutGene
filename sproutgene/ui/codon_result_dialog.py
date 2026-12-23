"""Complete, comparable codon optimization candidates and independent save."""
from copy import deepcopy
from pathlib import Path

from PySide6.QtCore import QThread, QTimer, Signal, Slot
from PySide6.QtWidgets import (
    QComboBox, QDialog, QDialogButtonBox, QFileDialog, QHBoxLayout, QLabel,
    QListView, QPlainTextEdit, QPushButton, QSpinBox, QSplitter, QStackedWidget,
    QTabWidget, QVBoxLayout,
)

from sproutgene.core.codon_optimization import get_available_species
from sproutgene.core.codon_results import (
    CodonParameters, product_document, save_product, simulate_codon_results,
)
from sproutgene.core.tasks import CancellationToken, TaskCancelled
from sproutgene.ui.help_center import HelpDialog, default_output_path
from sproutgene.ui.history_panel import HistoryLogModel
from sproutgene.ui.pcr_product_map import PCRProductMap
from sproutgene.ui.plasmid_view import PlasmidView


def _wrap(sequence):
    return "\n".join(sequence[i:i + 80] for i in range(0, len(sequence), 80))


class CodonWorker(QThread):
    result_ready = Signal(object)
    failed = Signal(str)
    cancelled = Signal()

    def __init__(self, record, feature_index, params, source_file, project, generation, parent):
        super().__init__(parent)
        self.record = record
        self.feature_index = feature_index
        self.params = params
        self.source_file = source_file
        self.project = project
        self.generation = generation
        self.token = CancellationToken()
        self._ui_completed = False

    def run(self):
        try:
            report = simulate_codon_results(
                self.record, self.feature_index, self.params, source_file=self.source_file,
                project=self.project, cancellation_token=self.token)
            self.token.raise_if_cancelled()
            self.result_ready.emit(report)
        except TaskCancelled:
            self.cancelled.emit()
        except Exception as exc:
            self.failed.emit(str(exc))

    def cancel(self):
        self.token.cancel()


class CodonResultDialog(QDialog):
    def __init__(self, record, *, source_file="", project=None, parent=None):
        super().__init__(parent)
        self._record = deepcopy(record)
        self._source_file = source_file or ""
        self._project = deepcopy(project)
        self._source_valid = lambda: True
        self._report = None
        self._selected_index = None
        self._open_product_path = None
        self._worker = None
        self._generation = 0
        self._closing = False
        self._pending_done = None
        self.setWindowTitle("密码子优化 · 完整结果")
        self.resize(1120, 830)
        root = QVBoxLayout(self)
        note = QLabel("只优化标准密码表、codon_start=1 的确定 CDS；保留蛋白、长度、分段和分子拓扑。"
                      "候选基于固定公开参考 CDS 的独立统计，不预测表达量。")
        note.setWordWrap(True)
        root.addWidget(note)
        row = QHBoxLayout()
        row.addWidget(QLabel("CDS："))
        self._cds = QComboBox()
        for i, feature in enumerate(self._record.features):
            if feature.type == "CDS":
                label = feature.qualifiers.get("label", ["CDS"])
                if isinstance(label, list):
                    label = label[0] if label else "CDS"
                self._cds.addItem(f"{label} · {int(feature.location.start)+1}–{int(feature.location.end)} · "
                                  f"{'+' if feature.location.strand == 1 else '-'}", i)
        row.addWidget(self._cds, 2)
        row.addWidget(QLabel("目标物种："))
        self._species = QComboBox()
        self._species.addItems(get_available_species())
        row.addWidget(self._species)
        root.addLayout(row)
        row = QHBoxLayout()
        row.addWidget(QLabel("加权候选："))
        self._weighted = QSpinBox()
        self._weighted.setRange(0, 8)
        self._weighted.setValue(3)
        row.addWidget(self._weighted)
        row.addWidget(QLabel("随机种子："))
        self._seed = QSpinBox()
        self._seed.setRange(0, 2_147_483_647)
        self._seed.setValue(20260930)
        row.addWidget(self._seed)
        row.addWidget(QLabel("CDS GC 范围："))
        self._gc_min = QSpinBox()
        self._gc_min.setRange(0, 100)
        self._gc_min.setValue(0)
        row.addWidget(self._gc_min)
        row.addWidget(QLabel("–"))
        self._gc_max = QSpinBox()
        self._gc_max.setRange(0, 100)
        self._gc_max.setValue(100)
        row.addWidget(self._gc_max)
        row.addWidget(QLabel("%"))
        root.addLayout(row)
        row = QHBoxLayout()
        self._run_button = QPushButton("生成并比较候选")
        self._run_button.clicked.connect(self._run)
        row.addWidget(self._run_button)
        self._cancel_button = QPushButton("取消计算")
        self._cancel_button.clicked.connect(self.cancel)
        row.addWidget(self._cancel_button)
        help_button = QPushButton("方法与限制")
        help_button.clicked.connect(self._help)
        row.addWidget(help_button)
        root.addLayout(row)
        self._status = QLabel("请选择 CDS 与条件，然后生成候选。")
        self._status.setWordWrap(True)
        root.addWidget(self._status)
        split = QSplitter()
        self._products = QListView()
        self._products.setAccessibleName("密码子优化全部候选")
        self._products.setMinimumWidth(310)
        self._model = HistoryLogModel(self)
        self._products.setModel(self._model)
        self._products.selectionModel().currentChanged.connect(self._select_product)
        split.addWidget(self._products)
        tabs = QTabWidget()
        self._detail = QPlainTextEdit()
        self._detail.setReadOnly(True)
        self._detail.setAccessibleName("密码子优化完整序列与依据")
        tabs.addTab(self._detail, "完整序列、蛋白与依据")
        self._map = QStackedWidget()
        self._linear_map = PCRProductMap(title="优化后完整线性分子")
        self._circle_map = PlasmidView(expand_outer_labels=True)
        self._map.addWidget(self._linear_map)
        self._map.addWidget(self._circle_map)
        tabs.addTab(self._map, "完整产物图谱")
        split.addWidget(tabs)
        split.setStretchFactor(1, 3)
        root.addWidget(split, 1)
        row = QHBoxLayout()
        self._save_button = QPushButton("保存所选候选…")
        self._save_button.clicked.connect(lambda: self._save(False))
        row.addWidget(self._save_button)
        self._open_button = QPushButton("保存并打开独立项目…")
        self._open_button.clicked.connect(lambda: self._save(True))
        row.addWidget(self._open_button)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        row.addWidget(buttons)
        root.addLayout(row)
        self._inputs = (self._cds, self._species, self._weighted, self._seed,
                        self._gc_min, self._gc_max)
        for widget in self._inputs:
            (widget.valueChanged if isinstance(widget, QSpinBox) else widget.currentIndexChanged).connect(self._invalidate)
        self._refresh_actions()

    def _invalidate(self, *_):
        self._generation += 1
        if self._worker and not self._worker._ui_completed:
            self._worker.cancel()
        self._report = None
        self._selected_index = None
        self._model.set_entries(())
        self._detail.clear()
        self._linear_map.set_record(None)
        self._circle_map.set_plasmid(0, [])
        self._status.setText("输入或条件已变化，请重新生成候选。")
        self._refresh_actions()

    def _refresh_actions(self):
        running = self._worker is not None and not self._worker._ui_completed
        valid = self._report is not None and self._selected_index is not None and not running and not self._closing
        self._save_button.setEnabled(valid)
        self._open_button.setEnabled(valid)
        self._run_button.setEnabled(self._cds.count() > 0 and not running and not self._closing)
        self._cancel_button.setEnabled(running)
        for widget in self._inputs:
            widget.setEnabled(not running and not self._closing)

    def _run(self):
        if self._worker and not self._worker._ui_completed:
            return
        self._invalidate()
        if not self._source_valid():
            self._status.setText("源项目已变化，请重新打开优化界面。")
            return
        try:
            params = CodonParameters(self._species.currentText(), self._weighted.value(),
                                     self._seed.value(), self._gc_min.value(), self._gc_max.value())
        except ValueError as exc:
            self._status.setText("未完成：" + str(exc))
            self._detail.setPlainText(self._status.text())
            return
        if self._worker:
            self._worker.deleteLater()
        self._worker = CodonWorker(self._record, self._cds.currentData(), params,
                                   self._source_file, self._project, self._generation, self)
        self._worker.result_ready.connect(self._worker_result)
        self._worker.failed.connect(self._failed)
        self._worker.cancelled.connect(self._cancelled)
        self._worker.finished.connect(self._finished)
        self._status.setText("正在生成并核验全部候选…")
        self._worker.start()
        self._refresh_actions()

    @Slot(object)
    def _worker_result(self, report):
        if (self.sender() is self._worker and not self._closing
                and not self._worker.token.is_cancelled
                and self._worker.generation == self._generation):
            self._apply_report(report)

    @Slot(str)
    def _failed(self, message):
        if self.sender() is self._worker and not self._closing:
            self._status.setText("未完成：" + message)
            self._detail.setPlainText(self._status.text())

    @Slot()
    def _cancelled(self):
        if self.sender() is self._worker and not self._closing:
            self._status.setText("计算已取消，没有新的完整结果可保存。")

    @Slot()
    def _finished(self):
        worker = self.sender()
        if worker is not None and worker is self._worker:
            self._finalize_worker(worker)

    def _finalize_worker(self, worker):
        if worker is not self._worker:
            return
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda w=worker: self._finalize_worker(w))
            return
        worker._ui_completed = True
        self._refresh_actions()
        if self._closing:
            super().done(self._pending_done if self._pending_done is not None
                         else QDialog.DialogCode.Rejected)

    def cancel(self):
        if self._worker and not self._worker._ui_completed:
            self._invalidate()
            self._status.setText("正在取消计算…")

    def _apply_report(self, report):
        self._report = report
        self._status.setText(report["message"])
        self._model.set_entries([
            f"{row['candidate_id']} · {'最高频' if row['strategy']=='optimal' else '加权'}"
            f" · Δ{row['changed_codons']} · GC {row['gc_percent']:.1f}% · 指数 {row['relative_frequency_index']:.3f}"
            for row in report["products"]
        ])
        if report["products"]:
            self._products.setCurrentIndex(self._model.index(0))
        else:
            self._detail.setPlainText(report["message"] + "\n" +
                                      "\n".join(f"{item['strategy']} seed={item['seed']}：{item['reason']}"
                                                for item in report["rejected"]))
        self._refresh_actions()

    def _select_product(self, index, previous=None):
        if self._report is None or not index.isValid() or not 0 <= index.row() < len(self._report["products"]):
            return
        self._selected_index = index.row()
        report = self._report
        row = report["products"][index.row()]
        source = report["source"]
        baseline = report["baseline"]
        rec, _, _ = product_document(report, index.row())
        lines = [report["message"],
                 f"候选 {index.row()+1}/{len(report['products'])} · {row['candidate_id']} · {len(row['sequence']):,} bp · {source['topology']}",
                 f"目标物种 {report['parameters']['species']}；策略 {'最高频确定性' if row['strategy']=='optimal' else '频率加权抽样'}；随机种子 {row['seed'] if row['seed'] is not None else '不适用'}。",
                 f"CDS 改动 {row['changed_codons']} 个密码子 / {row['changed_bases']} 个碱基；"
                 f"GC {baseline['gc_percent']}% → {row['gc_percent']}%；"
                 f"相对频率指数 {baseline['relative_frequency_index']:.3f} → {row['relative_frequency_index']:.3f}。",
                 f"筛选：CDS GC {report['parameters']['gc_min']}–{report['parameters']['gc_max']}%；蛋白、长度、末端终止密码子及分子拓扑不变。",
                 f"来源：{source['source_file'] or '当前未保存项目'}；项目/版本：{source['project_id'] or '无'} / {source['version_id'] or '无'}。",
                 f"频率表：{report['usage_metadata']['source_url']}；发布 {report['usage_source']['source_release']}；"
                 f"本地 SHA-256 {report['usage_dataset_sha256']}。",
                 f"参考：{report['usage_metadata']['strain']}；组装 {report['usage_metadata']['assembly_accession']}；"
                 f"注释 {report['usage_metadata']['annotation_pin']}。",
                 "统计范围：主要核染色体的完整 CDS；各转录本分别计数，未按表达量加权。每千项分母包含末端终止密码子。",
                 "相对频率指数为各有义密码子频率除以该氨基酸最高频密码子后的几何均值；不代表表达量。",
                 "\n原 CDS（生物学 5′→3′）：", _wrap(source["coding_sequence"]),
                 "\n优化 CDS（生物学 5′→3′）：", _wrap(row["coding_sequence"]),
                 "\n原蛋白 / 优化后蛋白（相同）：", _wrap(row["protein"]),
                 "\n完整来源分子：", _wrap(source["sequence"]),
                 "\n完整优化后分子：", _wrap(row["sequence"]),
                 "\n逐密码子替换（频率单位：每千个 CDS 三联体，包含末端终止）："]
        lines.extend(f"{item['codon_index1']}: {item['before']} → {item['after']} "
                     f"({item['amino_acid']}, {item['before_per_thousand']} → {item['after_per_thousand']})"
                     for item in row["substitutions"])
        lines.append("\n注释迁移：")
        reasons = {"selected_CDS_protein_unchanged": "选定 CDS 蛋白未变，保留",
                   "sequence_unchanged_at_location": "该注释位置序列未改变，保留",
                   "overlaps_changed_bases_requires_review": "与改变的碱基重叠，省略并待人工复核"}
        for item in row["annotation_audit"]:
            lines.append(f"来源注释 #{item['index']+1} {item['type']}：{reasons[item['reason']]}")
        if report["rejected"]:
            lines.append("\n未列入的尝试：")
            lines.extend(f"{item['strategy']} seed={item['seed']}：{item['reason']}"
                         for item in report["rejected"])
        self._detail.setPlainText("\n".join(lines))
        if source["topology"] == "circular":
            self._circle_map.set_plasmid(len(rec), rec.features, name=rec.name, seq=str(rec.seq))
            self._map.setCurrentIndex(1)
        else:
            self._linear_map.set_record(rec)
            self._map.setCurrentIndex(0)
        self._refresh_actions()

    def _save(self, open_after):
        if self._report is None or self._selected_index is None:
            return
        if not self._source_valid():
            self._status.setText("源项目已变化，请重新生成候选后保存。")
            return
        row = self._report["products"][self._selected_index]
        path, _ = QFileDialog.getSaveFileName(
            self, "保存独立优化产物",
            default_output_path(row["candidate_id"] + ".sgene", self._source_file),
            "SproutGene 项目 (*.sgene)")
        if not path:
            return
        if not Path(path).suffix:
            path += ".sgene"
        if Path(path).suffix.lower() != ".sgene":
            self._status.setText("请使用 .sgene 保存完整来源和注释。")
            return
        from sproutgene.ui.tool_windows import target_is_open
        if not self._source_valid() or target_is_open(self, path):
            self._status.setText("来源已变化或目标项目正在使用，请核对来源并选择独立文件。")
            return
        try:
            save_product(self._report, self._selected_index, path)
        except (ValueError, OSError) as exc:
            self._status.setText("保存失败：" + str(exc))
            return
        self._status.setText("所选候选已保存为独立项目。")
        if open_after:
            self._open_product_path = path
            self.accept()

    def _help(self):
        from sproutgene.ui.tool_windows import auxiliary
        return auxiliary(self, "help", lambda parent: HelpDialog(parent, topic="codon"))

    def done(self, result):
        if self._worker and not self._worker._ui_completed:
            self._closing = True
            self._pending_done = result
            self.cancel()
            self._refresh_actions()
            return
        super().done(result)

    def reject(self):
        self.done(QDialog.DialogCode.Rejected)
