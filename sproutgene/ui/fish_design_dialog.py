"""Five-step RNA-FISH design workspace with cancellable local screening."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
from types import SimpleNamespace

from PySide6.QtCore import Qt, QThread, QTimer, Signal, Slot
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDialog, QFileDialog, QFormLayout,
    QHBoxLayout, QLabel, QLineEdit, QMessageBox, QPlainTextEdit, QProgressBar,
    QPushButton, QSpinBox, QDoubleSpinBox, QStackedWidget, QTableWidget,
    QTableWidgetItem, QVBoxLayout, QWidget,
)

from sproutgene.core.fish_candidates import (
    BASELINE_MODEL, LOW_SALT_MODEL, FishDesignRules, FishHybridizationConditions,
    generate_candidates,
)
from sproutgene.core.fish_export import (prepare_f4_run, render_selected_export,
                                        render_unchecked_draft, write_export)
from sproutgene.core.fish_selection import SelectionRules, select_probe_set
from sproutgene.core.fish_specificity import ProbeQuery, screen_probes
from sproutgene.core.tasks import CancellationToken, TaskCancelled


STEP_TITLES = ("1 目标 RNA 与方向", "2 区域和条件", "3 背景与特异性", "4 集合预览", "5 保存与导出")
REASON_LABELS = {
    "selected_by_objective": "按集合目标入选", "screening_missing": "未完成背景筛查",
    "f1_ineligible": "未通过候选过滤", "gc_out_of_range": "GC 超出范围",
    "low_complexity": "低复杂度", "self_complement_threshold": "自身连续互补超阈值",
    "hairpin_stem_threshold": "发夹连续茎超阈值",
    "specificity_hard_reject": "存在非允许全长匹配", "user_excluded": "用户剔除",
    "model_validation_failed": "模型适用域未验证", "expected_site_evidence_missing": "缺预期位点证据",
    "screening_incomplete": "背景筛查不完整", "duplicate_probe_sequence": "订购序列重复",
}
SPECIFICITY_LABELS = {"unchecked": "未筛查", "needs_review": "需人工审阅",
                      "no_rule_hit": "无规则命中", "hard_reject": "硬排除"}


def _labels(reasons):
    return "；".join(REASON_LABELS.get(reason, reason) for reason in reasons)


def parse_ui_regions(text, length):
    """Convert one-based inclusive UI intervals into zero-based half-open pairs."""
    if not text.strip():
        return ()
    result = []
    for chunk in text.replace("，", ",").replace("\n", ",").split(","):
        chunk = chunk.strip()
        try:
            left, right = (int(part.strip()) for part in chunk.split("-"))
        except (ValueError, TypeError) as exc:
            raise ValueError("区域格式应为 1-100, 150-200（1-based 两端包含）") from exc
        if not 1 <= left <= right <= length:
            raise ValueError(f"区域 {chunk} 超出目标范围 1–{length}")
        result.append((left - 1, right))
    return tuple(sorted(set(result)))


def evenly_sample(windows, limit):
    """Reproducible subset; zero means every F1-eligible candidate."""
    if limit < 0:
        raise ValueError("筛查上限不能为负")
    windows = tuple(windows)
    if not limit or len(windows) <= limit:
        return windows
    if limit == 1:
        return (windows[(len(windows) - 1) // 2],)
    return tuple(windows[i * (len(windows) - 1) // (limit - 1)] for i in range(limit))


def locate_blastn():
    """Finder-launched macOS apps often lack the shell's BLAST+ PATH."""
    found = shutil.which("blastn")
    if found:
        return found
    for candidate in ("/usr/local/ncbi/blast/bin/blastn", "/opt/homebrew/bin/blastn",
                      "/usr/local/bin/blastn"):
        if Path(candidate).is_file() and os.access(candidate, os.X_OK):
            return candidate
    return ""


class FishDesignWorker(QThread):
    phase = Signal(str)
    result_ready = Signal(object, object, object)
    failed = Signal(str)
    cancelled = Signal()

    def __init__(self, target, candidate_rules, conditions, selection_rules, *, manifest_path="",
                 allowed_ids=(), expected_id="", screen_limit=48, imported_f2_paths=(),
                 blast_executable="blastn", existing_f1=None, existing_f2=(), parent=None):
        super().__init__(parent)
        self.target = target
        self.candidate_rules = candidate_rules
        self.conditions = conditions
        self.selection_rules = selection_rules
        self.manifest_path = manifest_path
        self.allowed_ids = tuple(allowed_ids)
        self.expected_id = expected_id
        self.screen_limit = screen_limit
        self.imported_f2_paths = tuple(imported_f2_paths)
        self.blast_executable = blast_executable
        self.existing_f1 = existing_f1
        self.existing_f2 = tuple(existing_f2)
        self.token = CancellationToken()
        self._ui_completed = False

    def cancel(self):
        self.token.cancel()

    def run(self):
        try:
            self.token.raise_if_cancelled()
            if self.existing_f1 is None:
                self.phase.emit("F1：生成候选与参考指标…")
                f1 = generate_candidates(self.target, self.candidate_rules, self.conditions)
            else:
                f1 = self.existing_f1
            reports = list(self.existing_f2)
            if self.imported_f2_paths and self.existing_f1 is None:
                self.phase.emit("读取并核对已有 F2 报告…")
                manifest = json.loads(Path(self.manifest_path).read_text(encoding="utf-8")) if self.manifest_path else None
                for filename in self.imported_f2_paths:
                    self.token.raise_if_cancelled()
                    report = json.loads(Path(filename).read_text(encoding="utf-8"))
                    if manifest and (report.get("background_id") != manifest.get("background_id") or
                                     report.get("background_sha256") != manifest.get("fasta_sha256") or
                                     report.get("index_version") != manifest.get("index_version")):
                        raise ValueError("导入的 F2 与指定背景库版本或哈希不符")
                    if sorted(report.get("input_context", {}).get("allowed_target_ids", [])) != sorted(self.allowed_ids):
                        raise ValueError("导入的 F2 允许转录本集合与当前输入不一致")
                    if any(query.get("expected_transcript_id") != self.expected_id
                           for query in report.get("input_context", {}).get("queries", [])):
                        raise ValueError("导入的 F2 预期转录本 ID 与当前输入不一致")
                    reports.append(report)
            elif self.manifest_path and self.existing_f1 is None:
                eligible = [w for w in f1.windows if w.eligible_for_next_stage]
                picked = evenly_sample(eligible, self.screen_limit)
                for offset in range(0, len(picked), 100):
                    self.token.raise_if_cancelled()
                    batch = picked[offset:offset + 100]
                    self.phase.emit(f"F2：筛查候选 {offset + 1}–{offset + len(batch)} / {len(picked)}；可取消")
                    report = screen_probes(
                        [ProbeQuery(w.candidate_id, w.target_window_rna, w.start0, self.expected_id)
                         for w in batch], self.manifest_path, allowed_target_ids=self.allowed_ids,
                        cancellation_token=self.token, timeout_seconds=900,
                        blast_executable=self.blast_executable,
                        max_hits=200000, max_blast_rows=600000,
                    )
                    reports.append(report)
                    if report.status == "cancelled":
                        raise TaskCancelled("背景筛查已取消")
                    if report.status != "screened":
                        break  # preserve the failed report; do not imply later batches were checked
            self.token.raise_if_cancelled()
            self.phase.emit("F3：检查集合约束和累计脱靶…")
            selection = select_probe_set(f1, reports, self.selection_rules,
                                         cancellation_token=self.token)
            self.token.raise_if_cancelled()
            self.result_ready.emit(f1, reports, selection)
        except TaskCancelled:
            self.cancelled.emit()
        except Exception as exc:
            self.failed.emit(f"{type(exc).__name__}: {exc}")


class ProbeCoverageTrack(QWidget):
    candidate_activated = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumHeight(82)
        self.setMouseTracking(True)
        self.target_length = 0
        self.members = ()
        self.active_id = ""

    def set_data(self, target_length, members, active_id=""):
        self.target_length = target_length
        self.members = tuple(sorted(members, key=lambda item: (item["start0"], item["candidate_id"])))
        self.active_id = active_id
        self.update()

    def _x(self, position):
        return 20 + (self.width() - 40) * position / max(1, self.target_length)

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), self.palette().base())
        if self.target_length <= 0:
            painter.setPen(self.palette().text().color())
            painter.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "运行设计后显示目标 RNA 探针轨道")
            return
        y = 40
        painter.setPen(QPen(self.palette().text().color(), 1))
        painter.drawLine(20, y, self.width() - 20, y)
        painter.drawText(20, 19, "RNA 5′")
        painter.drawText(self.width() - 70, 19, f"{self.target_length:,} nt 3′")
        for item in self.members:
            x1, x2 = self._x(item["start0"]), self._x(item["end0"])
            painter.setBrush(QColor("#e69b2e") if item["candidate_id"] == self.active_id else QColor("#2a99b7"))
            painter.setPen(QPen(QColor("#174b62"), 1))
            painter.drawRoundedRect(int(x1), y - 11, max(3, int(x2 - x1)), 22, 3, 3)
        painter.end()

    def mousePressEvent(self, event):
        if not self.members:
            return
        x = event.position().x()
        members = sorted(self.members, key=lambda item: (max(0, self._x(item["start0"]) - x,
                                                         x - self._x(item["end0"])), item["start0"]))
        chosen = members[0]
        if self._x(chosen["start0"]) - 5 <= x <= self._x(chosen["end0"]) + 5:
            self.candidate_activated.emit(chosen["candidate_id"])


class FishDesignDialog(QDialog):
    help_requested = Signal()
    save_run_requested = Signal(object)
    target_region_activated = Signal(object, int, int)

    def __init__(self, targets, *, current_context, default_target_id="", existing_run=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("RNA-FISH / smFISH 探针设计")
        self.resize(1050, 750)
        self.setModal(False)
        self._targets = tuple(targets)
        self._current_context = current_context
        self._saved_context = current_context()
        self._worker = None
        self._closing_after_worker = False
        self._pending_done_result = None
        self.f1 = None
        self.f2 = ()
        self.selection = None
        self._saved_run = None
        self._target_at_run = None
        self._step = 0
        self._locked = set()
        self._excluded = set()
        self._generation = 0
        self._review_only = existing_run is not None
        self._build_ui(default_target_id)
        self._target_changed()
        if existing_run is not None:
            self._load_saved_run(existing_run)
        self._update_navigation()

    def _load_saved_run(self, run):
        """Rehydrate saved F4 analysis for review and export after reopening .sgene."""
        try:
            snapshot = json.loads(run.background_manifest_json)
            f1 = snapshot["f1_report"]
            f3 = snapshot["f3_selection"]
            if self._target() is None or self._target().target_id != run.target_id:
                raise ValueError("运行的目标 RNA 不在当前工作区")
            self.f1 = SimpleNamespace(
                windows=tuple(SimpleNamespace(**{**w, "thermo": SimpleNamespace(**w["thermo"])})
                              for w in f1["windows"]),
                target_length_nt=f1["target_length_nt"],
            )
            self.f2 = tuple(snapshot.get("f2_reports", ()))
            self.selection = SimpleNamespace(**f3)
            self._target_at_run = self._target()
            self._saved_run = run
            metadata = snapshot.get("f4_design_metadata", {})
            self.label_edit.blockSignals(True)
            self.label_edit.setText(metadata.get("label_name", ""))
            self.label_edit.blockSignals(False)
            self.label_edit.setReadOnly(True)
            index = self.label_position.findData(metadata.get("label_position", "5prime"))
            self.label_position.blockSignals(True)
            self.label_position.setCurrentIndex(max(0, index))
            self.label_position.blockSignals(False)
            self.label_position.setEnabled(False)
            self._fill_table()
            self._render_summary()
            self._go(3)
            self._status.setText(
                "已读取保存的设计运行；可审阅并导出已选集合。" if run.status != "stale"
                else "来源或靶标身份已变化；此运行仅可审阅，须重新设计后导出。"
            )
        except (KeyError, TypeError, ValueError) as exc:
            self._status.setText(f"该运行无法作为 F4 结果重开：{exc}")
        self._refresh_export_buttons()

    def adopt_current_context(self):
        """Called only after MainWindow has saved the emitted run into this document."""
        self._saved_context = self._current_context()
        self._save_button.setEnabled(False)
        self._status.setText("运行已加入当前项目；请保存 .sgene 文件。")
        self._refresh_export_buttons()

    def _context_valid(self):
        return self._current_context() == self._saved_context

    def _build_ui(self, default_target_id):
        root = QVBoxLayout(self)
        self._header = QLabel()
        self._header.setStyleSheet("font-weight:600;font-size:15px;padding:4px")
        root.addWidget(self._header)
        self._pages = QStackedWidget()
        root.addWidget(self._pages, 1)
        self._build_target_page(default_target_id)
        self._build_rules_page()
        self._build_background_page()
        self._build_preview_page()
        self._build_export_page()
        row = QHBoxLayout()
        self._status = QLabel("选择目标并核对参数。")
        self._status.setWordWrap(True)
        row.addWidget(self._status, 1)
        self._progress = QProgressBar()
        self._progress.setMaximumWidth(130)
        self._progress.hide()
        row.addWidget(self._progress)
        self._cancel = QPushButton("取消计算")
        self._cancel.clicked.connect(self.cancel)
        self._cancel.hide()
        row.addWidget(self._cancel)
        self._back = QPushButton("上一步")
        self._back.clicked.connect(lambda: self._go(self._step - 1))
        self._help_button = QPushButton("设计帮助")
        self._help_button.clicked.connect(self.help_requested)
        row.addWidget(self._help_button)
        row.addWidget(self._back)
        self._next = QPushButton("下一步")
        self._next.clicked.connect(lambda: self._go(self._step + 1))
        row.addWidget(self._next)
        close = QPushButton("关闭")
        close.clicked.connect(self.close)
        row.addWidget(close)
        root.addLayout(row)

    def _build_target_page(self, default_target_id):
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.addWidget(QLabel("选择已保存的线性转录本。选区或特征提取的序列请先核对是否为成熟 RNA。"))
        self.target_box = QComboBox()
        for target in self._targets:
            self.target_box.addItem(f"{target.name} · {len(target.target_sequence):,} nt · {target.accession_version or '无版本'}",
                                    target.target_id)
        if default_target_id:
            idx = self.target_box.findData(default_target_id)
            if idx >= 0:
                self.target_box.setCurrentIndex(idx)
        self.target_box.currentIndexChanged.connect(self._target_changed)
        layout.addWidget(self.target_box)
        self._target_detail = QPlainTextEdit()
        self._target_detail.setReadOnly(True)
        layout.addWidget(self._target_detail)
        self._pages.addWidget(page)

    def _spin(self, low, high, value):
        spin = QSpinBox()
        spin.setRange(low, high)
        spin.setValue(value)
        return spin

    def _build_rules_page(self):
        page = QWidget()
        form = QFormLayout(page)
        self.length_spin = self._spin(18, 22, 20)
        self.count_spin = self._spin(1, 500, 48)
        self.minimum_spin = self._spin(0, 500, 24)
        self.gap_spin = self._spin(0, 500, 2)
        self.gc_min_spin = self._spin(0, 100, 35)
        self.gc_max_spin = self._spin(0, 100, 65)
        self.allow_edit = QLineEdit()
        self.allow_edit.setPlaceholderText("可选：1-100, 201-500")
        self.exclude_edit = QLineEdit()
        self.exclude_edit.setPlaceholderText("可选：101-150")
        self.model_box = QComboBox()
        self.model_box.addItem("1 M Na⁺ 参考计算（非实验条件）", BASELINE_MODEL)
        self.model_box.addItem("100 mM Na⁺ 短链模型（18–22 nt 未验证）", LOW_SALT_MODEL)
        self.formamide_spin = QDoubleSpinBox()
        self.formamide_spin.setRange(0, 100)
        self.formamide_spin.setSuffix(" % v/v")
        self.formamide_spin.setDecimals(1)
        for label, widget in (("探针长度", self.length_spin), ("目标数量", self.count_spin),
                              ("最低数量", self.minimum_spin), ("最小间距 nt", self.gap_spin),
                              ("GC 最低 %", self.gc_min_spin), ("GC 最高 %", self.gc_max_spin),
                              ("允许区域（1-based 闭区间）", self.allow_edit),
                              ("排除区域（1-based 闭区间）", self.exclude_edit),
                              ("RNA/DNA 模型", self.model_box), ("甲酰胺", self.formamide_spin)):
            form.addRow(label, widget)
        form.addRow(QLabel("Tm 仅显示模型参考值；混合溶剂及 18–22 nt 低盐验证缺口会明确阻止热力学通过。"))
        for widget in (self.length_spin, self.count_spin, self.minimum_spin, self.gap_spin,
                       self.gc_min_spin, self.gc_max_spin, self.formamide_spin):
            widget.valueChanged.connect(self._invalidate)
        self.allow_edit.textChanged.connect(self._invalidate)
        self.exclude_edit.textChanged.connect(self._invalidate)
        self.model_box.currentIndexChanged.connect(self._invalidate)
        self._pages.addWidget(page)

    def _build_background_page(self):
        page = QWidget()
        form = QFormLayout(page)
        self.manifest_edit = QLineEdit()
        manifest_row = QHBoxLayout()
        manifest_row.addWidget(self.manifest_edit)
        choose = QPushButton("浏览…")
        choose.clicked.connect(self._choose_manifest)
        manifest_row.addWidget(choose)
        form.addRow("本地背景 manifest", manifest_row)
        self.blast_edit = QLineEdit(locate_blastn())
        self.blast_edit.setPlaceholderText("选择 BLAST+ 的 blastn 可执行文件")
        blast_row = QHBoxLayout()
        blast_row.addWidget(self.blast_edit)
        choose_blast = QPushButton("浏览 blastn…")
        choose_blast.clicked.connect(self._choose_blastn)
        blast_row.addWidget(choose_blast)
        form.addRow("BLAST+ blastn", blast_row)
        self.import_edit = QLineEdit()
        self.import_edit.setPlaceholderText("可选：已有 F2 JSON；多个文件以分号分隔")
        choose_import = QPushButton("浏览 F2…")
        choose_import.clicked.connect(self._choose_f2)
        import_row = QHBoxLayout()
        import_row.addWidget(self.import_edit)
        import_row.addWidget(choose_import)
        form.addRow("复用已完成的 F2", import_row)
        self.expected_edit = QLineEdit()
        self.expected_edit.setPlaceholderText("如 ENST00000646664.1")
        form.addRow("预期转录本 ID", self.expected_edit)
        self.allowed_edit = QPlainTextEdit()
        self.allowed_edit.setMaximumHeight(85)
        self.allowed_edit.setPlaceholderText("每行一个明确允许的带版本转录本 ID")
        form.addRow("允许命中 ID", self.allowed_edit)
        self.limit_spin = self._spin(0, 100000, 48)
        form.addRow("筛查候选上限（0=全部）", self.limit_spin)
        self._background_detail = QLabel("缺背景时仅生成未筛查候选草稿。")
        self._background_detail.setWordWrap(True)
        form.addRow(self._background_detail)
        self.manifest_edit.textChanged.connect(self._inspect_manifest)
        self.blast_edit.textChanged.connect(self._invalidate)
        self.import_edit.textChanged.connect(self._invalidate)
        self.expected_edit.textChanged.connect(self._invalidate)
        self.allowed_edit.textChanged.connect(self._invalidate)
        self.limit_spin.valueChanged.connect(self._invalidate)
        run = QPushButton("运行候选生成、背景筛查与集合选择")
        run.clicked.connect(self.start)
        form.addRow(run)
        self._run_button = run
        self._pages.addWidget(page)

    def _build_preview_page(self):
        page = QWidget()
        layout = QVBoxLayout(page)
        self.track = ProbeCoverageTrack()
        self.track.candidate_activated.connect(self._focus_candidate)
        layout.addWidget(self.track)
        self._summary = QLabel("尚未运行。")
        self._summary.setWordWrap(True)
        layout.addWidget(self._summary)
        self._filter = QComboBox()
        self._filter.addItems(["仅入选", "已筛查候选", "全部候选"])
        self._filter.currentIndexChanged.connect(self._fill_table)
        layout.addWidget(self._filter)
        self.table = QTableWidget(0, 8)
        self.table.setHorizontalHeaderLabels(["序号/状态", "目标 1-based", "反义 DNA 5′→3′", "GC%",
                                              "参考 Tm °C", "特异性", "入选/淘汰原因", "标记"])
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        for index, width in enumerate((100, 110, 205, 65, 110, 105, 195, 90)):
            self.table.setColumnWidth(index, width)
        self.table.itemSelectionChanged.connect(self._show_candidate)
        layout.addWidget(self.table, 2)
        actions = QHBoxLayout()
        self._lock_button = QPushButton("锁定所选")
        self._exclude_button = QPushButton("剔除所选")
        self._unlock_button = QPushButton("清除所选锁定/剔除")
        self._lock_button.clicked.connect(lambda: self._change_mark("lock"))
        self._exclude_button.clicked.connect(lambda: self._change_mark("exclude"))
        self._unlock_button.clicked.connect(lambda: self._change_mark("clear"))
        for widget in (self._lock_button, self._exclude_button, self._unlock_button):
            actions.addWidget(widget)
        layout.addLayout(actions)
        self._details = QPlainTextEdit()
        self._details.setReadOnly(True)
        self._details.setMaximumHeight(130)
        layout.addWidget(self._details)
        self._pages.addWidget(page)

    def _build_export_page(self):
        page = QWidget()
        form = QFormLayout(page)
        self.label_edit = QLineEdit()
        self.label_edit.setPlaceholderText("请填入拟使用的荧光标记名称；需人工核对合成规格")
        self.label_position = QComboBox()
        self.label_position.addItem("5′ 端", "5prime")
        self.label_position.addItem("3′ 端", "3prime")
        self.label_position.addItem("内部位置待指定", "internal_unspecified")
        form.addRow("荧光标记名称", self.label_edit)
        form.addRow("标记位置", self.label_position)
        self._export_note = QLabel("导出的是供审核的采购准备数据；请核对标记化学、供应商规格、序列方向及未完成的验证事项。")
        self._export_note.setWordWrap(True)
        form.addRow(self._export_note)
        self._save_button = QPushButton("将设计运行加入当前项目")
        self._save_button.clicked.connect(self.save_run)
        form.addRow(self._save_button)
        buttons = QHBoxLayout()
        self._export_buttons = {}
        for fmt, title in (("fasta", "导出 FASTA"), ("csv", "导出 CSV"),
                           ("tsv", "导出 TSV"), ("json", "导出完整 JSON")):
            button = QPushButton(title)
            button.clicked.connect(lambda checked=False, name=fmt: self.export(name))
            buttons.addWidget(button)
            self._export_buttons[fmt] = button
        form.addRow(buttons)
        self._draft_button = QPushButton("导出未筛查候选草稿…")
        self._draft_button.clicked.connect(self.export_draft)
        form.addRow(self._draft_button)
        self.label_edit.textChanged.connect(self._metadata_changed)
        self.label_position.currentIndexChanged.connect(self._metadata_changed)
        self._pages.addWidget(page)

    def _target(self):
        ident = self.target_box.currentData()
        return next((item for item in self._targets if item.target_id == ident), None)

    def _target_changed(self):
        target = self._target()
        if target:
            self._target_detail.setPlainText(
                f"靶 RNA 5′→3′ · {len(target.target_sequence)} nt\n"
                f"来源: {target.source_kind} · {target.accession_version or '未指定 accession'} · "
                f"TaxID {target.taxon_id or '未指定'}\n"
                f"转录本版本: {target.transcript_id or '需在背景步骤填写'}\n"
                f"来源映射片段: {len(target.source_mapping)}\n\n{target.target_sequence[:500]}"
                + ("…" if len(target.target_sequence) > 500 else "")
                + (f"\n来源失效：{target.source_review_reason}\n当前计算使用历史 RNA，不能视为当前注释有效来源。" if target.source_status=='stale' else '')
            )
            self.expected_edit.setText(target.transcript_id)
            self.allowed_edit.setPlainText(target.transcript_id)
            default = Path('.local/fish_references/gencode_v47/index_plus_smallrna_v1/manifest.json')
            if target.taxon_id == "9606" and default.is_file():
                self.manifest_edit.setText(str(default.resolve()))
        self._invalidate()

    def _choose_manifest(self):
        path, _ = QFileDialog.getOpenFileName(self, "选择版本化 F2 背景", "", "Manifest (*.json)")
        if path:
            self.manifest_edit.setText(path)

    def _choose_blastn(self):
        path, _ = QFileDialog.getOpenFileName(self, "选择 BLAST+ blastn 可执行文件", "", "所有文件 (*)")
        if path:
            self.blast_edit.setText(path)

    def _choose_f2(self):
        files, _ = QFileDialog.getOpenFileNames(self, "选择已有 F2 JSON", "", "JSON (*.json)")
        if files:
            self.import_edit.setText(";".join(files))

    def _inspect_manifest(self):
        filename = self.manifest_edit.text().strip()
        if not filename:
            self._background_detail.setText("缺背景时仅生成未筛查候选草稿。")
        else:
            try:
                data = json.loads(Path(filename).read_text(encoding="utf-8"))
                coverage = data.get("coverage", {})
                self._background_detail.setText(
                    f"{data.get('background_id', '未知背景')} · {data.get('sequence_count', '?')} 条 · "
                    f"覆盖范围 {coverage.get('scope', '未声明')} · "
                    f"必需类别 {'齐全' if coverage.get('all_required_complete') else '未齐全'}"
                )
            except (OSError, ValueError) as exc:
                self._background_detail.setText(f"背景清单无法读取：{exc}")
        self._invalidate()

    def _invalidate(self, *_):
        self._generation += 1
        if self._worker and not self._worker._ui_completed:
            self._worker.cancel()
        self.f1, self.f2, self.selection, self._saved_run = None, (), None, None
        self._locked.clear()
        self._excluded.clear()
        if hasattr(self, "table"):
            self._reset_table_rows(0)
            self.track.set_data(0, ())
        if hasattr(self, "_summary"):
            self._summary.setText("参数已变化；请重新运行。")
        if hasattr(self, "_save_button"):
            self._refresh_export_buttons()
        if hasattr(self, "_status"):
            self._status.setText("输入已变化，先重新运行。")
        if hasattr(self, "_back"):
            self._update_navigation()

    def _metadata_changed(self, *_):
        if self._saved_run is not None:
            self._saved_run = None
        self._refresh_export_buttons()
        if self.selection and hasattr(self, "_save_button"):
            self._save_button.setEnabled(self._context_valid() and bool(self.selection.selected_ids))
        if hasattr(self, "table"):
            self._fill_table()

    def _go(self, index):
        if not 0 <= index < 5 or (index >= 3 and self.f1 is None):
            return
        self._step = index
        self._pages.setCurrentIndex(index)
        self._header.setText(STEP_TITLES[index])
        self._update_navigation()

    def _update_navigation(self):
        self._back.setEnabled(self._step > (3 if self._review_only else 0))
        self._next.setEnabled(self._step < 4 and (self._step < 2 or self.f1 is not None))
        self._run_button.setEnabled(not self._review_only and not (self._worker and not self._worker._ui_completed))
        for button in (self._lock_button, self._exclude_button, self._unlock_button):
            button.setEnabled(not self._review_only)

    def _inputs(self):
        target = self._target()
        if target is None:
            raise ValueError("请先添加并选择 FISH 靶转录本")
        if not self._context_valid():
            raise ValueError("当前文档已变化，请从新文档重新打开设计窗口")
        if self.minimum_spin.value() > self.count_spin.value():
            raise ValueError("最低数量不能大于目标数量")
        if self.gc_min_spin.value() > self.gc_max_spin.value():
            raise ValueError("GC 最低值不能大于最高值")
        rules = FishDesignRules((self.length_spin.value(),), self.gc_min_spin.value(), self.gc_max_spin.value(),
                                4, parse_ui_regions(self.allow_edit.text(), len(target.target_sequence)),
                                parse_ui_regions(self.exclude_edit.text(), len(target.target_sequence)))
        model = self.model_box.currentData()
        conditions = FishHybridizationConditions(
            model_id=model, sodium_mM=100 if model == LOW_SALT_MODEL else 1000,
            phosphate_mM=10 if model == LOW_SALT_MODEL else 0,
            edta_mM=1 if model == LOW_SALT_MODEL else 0,
            ph=7 if model == LOW_SALT_MODEL else None,
            formamide_percent_vv=self.formamide_spin.value(),
        )
        selection_rules = SelectionRules(target_count=self.count_spin.value(), minimum_count=self.minimum_spin.value(),
                                         min_gap_nt=self.gap_spin.value(), locked_ids=tuple(sorted(self._locked)),
                                         excluded_ids=tuple(sorted(self._excluded)))
        manifest = self.manifest_edit.text().strip()
        imported = tuple(s.strip() for s in self.import_edit.text().split(";") if s.strip())
        expected = self.expected_edit.text().strip()
        allowed = tuple(sorted(set(s.strip() for s in self.allowed_edit.toPlainText().splitlines() if s.strip())))
        if (manifest or imported) and (not expected or expected not in allowed):
            raise ValueError("有背景筛查时须填写预期带版本转录本 ID，并将其列入允许集合")
        if manifest and not Path(manifest).is_file():
            raise ValueError("指定背景 manifest 不存在")
        if imported and any(not Path(path).is_file() for path in imported):
            raise ValueError("已有 F2 文件不存在")
        blast = self.blast_edit.text().strip()
        resolved = shutil.which(blast) if blast else None
        if manifest and not imported and (not resolved or not os.access(resolved, os.X_OK)):
            raise ValueError("未找到可执行的 BLAST+ blastn；请在背景步骤选择本机程序")
        return target, rules, conditions, selection_rules, manifest, imported, expected, allowed, resolved or blast

    def start(self):
        if self._worker and not self._worker._ui_completed:
            return
        try:
            target, rules, conditions, selection_rules, manifest, imported, expected, allowed, blast = self._inputs()
        except ValueError as exc:
            QMessageBox.warning(self, "设计输入无效", str(exc))
            return
        self._target_at_run = target
        self._generation += 1
        generation = self._generation
        self.f1, self.f2, self.selection, self._saved_run = None, (), None, None
        self._worker = FishDesignWorker(target, rules, conditions, selection_rules,
                                        manifest_path=manifest, allowed_ids=allowed, expected_id=expected,
                                        screen_limit=self.limit_spin.value(), imported_f2_paths=imported,
                                        blast_executable=blast, parent=self)
        self._worker.generation = generation
        self._worker.phase.connect(self._phase_changed)
        self._worker.result_ready.connect(self._worker_results)
        self._worker.failed.connect(self._fail)
        self._worker.cancelled.connect(self._cancelled)
        self._worker.finished.connect(self._thread_finished)
        self._progress.setRange(0, 0)
        self._progress.show()
        self._cancel.show()
        self._worker.start()
        self._update_navigation()

    def cancel(self):
        if self._worker and not self._worker._ui_completed:
            self._worker.cancel()
            self._status.setText("正在取消后台筛查…")

    @Slot(object, object, object)
    def _worker_results(self, f1, f2, selection):
        worker = self.sender()
        if worker is not self._worker:
            return
        if (worker.generation != self._generation or not self._context_valid()
                or self._target_at_run != self._target()):
            self._accept_results(worker.generation, f1, f2, selection)
            return
        if worker.token.is_cancelled:
            self._cancelled()
            return
        self._accept_results(worker.generation, f1, f2, selection)

    def _accept_results(self, generation, f1, f2, selection):
        if (self._closing_after_worker or generation != self._generation or not self._context_valid()
                or self._target_at_run != self._target()):
            self._status.setText("文档或靶标已变化；旧任务结果已丢弃。")
            return
        self.f1, self.f2, self.selection = f1, tuple(f2), selection
        self._saved_run = None
        self._locked = set(selection.rules["locked_ids"])
        self._excluded = set(selection.rules["excluded_ids"])
        self._fill_table()
        self._render_summary()
        self._refresh_export_buttons()
        self._go(3)

    def _render_summary(self):
        if self.selection is None:
            return
        m = self.selection.metrics
        total_f2 = sum(len(r.candidate_status if hasattr(r, "candidate_status") else r["candidate_status"])
                       for r in self.f2)
        scope = "已指定背景筛查" if self.f2 and all(
            (r.status if hasattr(r, "status") else r["status"]) == "screened" for r in self.f2) else "未完成背景筛查"
        self._summary.setText(
            f"{scope}：本次查询 {total_f2} 条；入选 {m['count']} / 目标 {m['requested_count']}，"
            f"缺 {m['shortfall']}；最低 {m['minimum_count']}。"
            f"未筛查 {m['screening_missing_count']} 条；共同非靶标 {len(self.selection.shared_offtargets)} 个。"
            "设计状态未完成：实验条件 Tm 和杂交结果尚未验证。"
        )
        if self.selection.conflicts:
            self._status.setText("锁定冲突：" + json.dumps(self.selection.conflicts, ensure_ascii=False)[:300])
        else:
            self._status.setText("集合选择已完成；请核对每条风险和数量不足说明。")

    def _reset_table_rows(self, row_count):
        # clearContents emits modelReset before rows can be removed. Cocoa AX
        # may retain child IDs after its native representatives are discarded;
        # QAccessibleTable's reset clears those IDs before RowsRemoved uses them.
        # Keep model signals enabled: merely blocking paint/selection is not enough.
        self.table.clearContents()
        self.table.setRowCount(row_count)

    def _fill_table(self, *_):
        if self.selection is None or self.f1 is None:
            return
        mode = self._filter.currentIndex()
        decisions = {row["candidate_id"]: row for row in self.selection.decisions}
        self._windows = {w.candidate_id: w for w in self.f1.windows}
        ids = [cid for cid in self.selection.selected_ids] if mode == 0 else [
            w.candidate_id for w in self.f1.windows if mode == 2 or
            decisions[w.candidate_id]["specificity_verdict"] != "unchecked"]
        self.table.blockSignals(True)
        self._reset_table_rows(len(ids))
        for idx, cid in enumerate(ids):
            w, d = self._windows[cid], decisions[cid]
            status = (f"✓ {d['selected_order1']}" if d["selected"] else
                      "🔒 锁定" if cid in self._locked else "排除" if cid in self._excluded else "未入选")
            tm = w.thermo.tm_celsius
            values = (status, f"{w.start0 + 1}–{w.end0}", w.probe_5to3_dna or "—",
                      f"{w.gc_percent:.1f}" if w.gc_percent is not None else "—",
                      f"{tm:.2f}（参考）" if tm is not None else w.thermo.status,
                      SPECIFICITY_LABELS.get(d["specificity_verdict"], d["specificity_verdict"]),
                      _labels(d["reasons"]), self.label_edit.text() or "待指定")
            for column, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                item.setToolTip(str(value))
                item.setData(Qt.ItemDataRole.UserRole, cid)
                self.table.setItem(idx, column, item)
        self.table.blockSignals(False)
        if ids:
            self.table.selectRow(0)
        members = [{"candidate_id": cid, "start0": self._windows[cid].start0,
                    "end0": self._windows[cid].end0} for cid in self.selection.selected_ids]
        self.track.set_data(self.f1.target_length_nt, members,
                            ids[0] if ids else "")

    def _current_candidate_id(self):
        row = self.table.currentRow()
        item = self.table.item(row, 0) if row >= 0 else None
        return item.data(Qt.ItemDataRole.UserRole) if item else None

    def _focus_candidate(self, cid):
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            if item and item.data(Qt.ItemDataRole.UserRole) == cid:
                self.table.selectRow(row)
                self.table.scrollToItem(item)
                return
        self._filter.setCurrentIndex(0)
        self._focus_candidate(cid)

    def _show_candidate(self):
        cid = self._current_candidate_id()
        if not cid or self.selection is None:
            return
        w = self._windows[cid]
        dna = w.probe_5to3_dna or ""
        d = next(row for row in self.selection.decisions if row["candidate_id"] == cid)
        hits = [h for report in self.f2 for h in (report.hits if hasattr(report, "hits") else report["hits"])
                if (h.candidate_id if hasattr(h, "candidate_id") else h["candidate_id"]) == cid]
        subject = "\n".join(
            f"{h.transcript_id if hasattr(h, 'transcript_id') else h['transcript_id']} "
            f"{h.start0 + 1 if hasattr(h, 'start0') else h['start0'] + 1} "
            f"{h.strand if hasattr(h, 'strand') else h['strand']} "
            f"{h.kind if hasattr(h, 'kind') else h['kind']}"
            for h in hits[:15]
        )
        self._details.setPlainText(
            f"目标 RNA 5′→3′：{w.target_window_rna}\n"
            f"配对探针 3′→5′：{dna[::-1]}\n"
            f"订购 DNA 5′→3′：{dna}\n"
            f"F1: {_labels(w.rejection_reasons) or '通过工程过滤'}；"
            f"F2: {SPECIFICITY_LABELS.get(d['specificity_verdict'], d['specificity_verdict'])}；"
            f"F3: {_labels(d['reasons'])}\n"
            f"背景规则命中 {len(hits)} 条（下方最多显示 15 条，完整记录在 JSON）：\n{subject}"
        )
        self.track.active_id = cid
        self.track.update()
        if d["selected"] and self._target_at_run:
            self.target_region_activated.emit(self._target_at_run, w.start0, w.end0)

    def _change_mark(self, action):
        cid = self._current_candidate_id()
        if (not cid or self.f1 is None or not self._context_valid()
                or (self._worker and not self._worker._ui_completed)):
            return
        if action == "lock":
            self._locked.add(cid)
            self._excluded.discard(cid)
        elif action == "exclude":
            self._excluded.add(cid)
            self._locked.discard(cid)
        else:
            self._locked.discard(cid)
            self._excluded.discard(cid)
        base = SelectionRules(target_count=self.count_spin.value(), minimum_count=self.minimum_spin.value(),
                              min_gap_nt=self.gap_spin.value(), locked_ids=tuple(sorted(self._locked)),
                              excluded_ids=tuple(sorted(self._excluded)))
        self._worker = FishDesignWorker(self._target_at_run, None, None, base,
                                        existing_f1=self.f1, existing_f2=self.f2, parent=self)
        self._generation += 1
        generation = self._generation
        self._worker.generation = generation
        self._worker.phase.connect(self._phase_changed)
        self._worker.result_ready.connect(self._worker_results)
        self._worker.failed.connect(self._fail)
        self._worker.cancelled.connect(self._cancelled)
        self._worker.finished.connect(self._thread_finished)
        self._saved_run = None
        self._progress.setRange(0, 0)
        self._progress.show()
        self._cancel.show()
        self._worker.start()
        self._update_navigation()

    @Slot(str)
    def _phase_changed(self, message):
        if self.sender() is self._worker and not self._closing_after_worker:
            self._status.setText(message)

    @Slot(str)
    def _fail(self, message):
        if self.sender() is not self._worker:
            return
        self._status.setText("计算失败：" + message)
        self._refresh_export_buttons()

    @Slot()
    def _cancelled(self):
        if self.sender() is not self._worker:
            return
        self._status.setText("计算已取消；未生成新的完整结果。")
        self._refresh_export_buttons()

    @Slot()
    def _thread_finished(self):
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
        self._progress.hide()
        self._cancel.hide()
        self._update_navigation()
        if self._closing_after_worker:
            if self._pending_done_result is None:
                self.close()
            else:
                self.done(self._pending_done_result)

    def _refresh_export_buttons(self):
        valid = self._context_valid()
        has_set = valid and self.selection is not None and bool(self.selection.selected_ids) and not self.selection.conflicts
        self._save_button.setEnabled(not self._review_only and has_set and self._saved_run is None)
        for button in self._export_buttons.values():
            button.setEnabled(has_set and self._saved_run is not None and
                              self._saved_run.status not in {"stale", "failed", "cancelled"})
        self._draft_button.setEnabled(valid and self.f1 is not None and not self.f2)

    def save_run(self):
        if not self._context_valid() or self.selection is None or not self.selection.selected_ids or self.selection.conflicts:
            QMessageBox.warning(self, "无法保存", "文档已变化或没有可保存的探针集合。")
            return
        try:
            run = prepare_f4_run(self._target_at_run, self.f1, self.f2, self.selection,
                                 label_name=self.label_edit.text(), label_position=self.label_position.currentData())
        except (ValueError, KeyError) as exc:
            QMessageBox.warning(self, "无法保存设计", str(exc))
            return
        self.save_run_requested.emit(run)
        # MainWindow must adopt the new workspace context synchronously after saving.
        if self._context_valid():
            self._saved_run = run
            self._refresh_export_buttons()

    def export(self, fmt):
        if self._saved_run is None or not self._context_valid():
            QMessageBox.warning(self, "无法导出", "先将当前集合加入项目，并确认文档未变化。")
            return
        suffix = "fa" if fmt == "fasta" else fmt
        path, _ = QFileDialog.getSaveFileName(self, f"导出 {fmt.upper()}", f"fish_probes.{suffix}",
                                              f"{fmt.upper()} (*.{suffix})")
        if not path:
            return
        try:
            result = write_export(path, render_selected_export(self._target_at_run, self._saved_run, fmt))
        except (OSError, ValueError, KeyError) as exc:
            QMessageBox.warning(self, "导出失败", str(exc))
            return
        self._status.setText(f"已导出 {len(self.selection.selected_ids)} 条：{result['path']}")

    def export_draft(self):
        if self.f1 is None or self.f2 or not self._context_valid():
            return
        path, selected_filter = QFileDialog.getSaveFileName(self, "导出未筛查候选草稿", "fish_unchecked.csv",
            "CSV (*.csv);;TSV (*.tsv);;FASTA (*.fa);;JSON (*.json)")
        if not path:
            return
        fmt = {"CSV": "csv", "TSV": "tsv", "FASTA": "fasta", "JSON": "json"}[selected_filter.split(" ")[0]]
        try:
            result = write_export(path, render_unchecked_draft(self._target_at_run, self.f1, fmt))
        except (OSError, ValueError, KeyError) as exc:
            QMessageBox.warning(self, "草稿导出失败", str(exc))
            return
        self._status.setText(f"已导出未筛查草稿：{result['path']}")

    def _defer_close_for_worker(self, result=None):
        if self._worker and not self._worker._ui_completed:
            self._closing_after_worker = True
            self._pending_done_result = result
            self._worker.cancel()
            self._status.setText("正在取消后台计算；结束后关闭窗口…")
            return True
        return False

    def reject(self):
        # Escape invokes reject() directly and does not pass through closeEvent().
        self.done(QDialog.DialogCode.Rejected)

    def done(self, result):
        if self._defer_close_for_worker(result):
            return
        super().done(result)

    def closeEvent(self, event):
        if self._defer_close_for_worker():
            event.ignore()
            return
        super().closeEvent(event)
