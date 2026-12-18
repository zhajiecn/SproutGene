"""Modeless, owned Sanger consensus worker and evidence/trace review workspace."""
from dataclasses import replace
import math

from PySide6.QtCore import QThread,QTimer,Qt,Signal,Slot
from PySide6.QtGui import QColor,QFont,QStandardItem,QStandardItemModel
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QPushButton,QFileDialog,
    QPlainTextEdit,QTableWidget,QTableWidgetItem,QComboBox,QSpinBox,QDoubleSpinBox,
    QTabWidget,QWidget,QProgressBar,QLineEdit,QSplitter,QMessageBox)

from sproutgene.core.sanger_consensus_models import MappingLimits,TrimSelection,suggest_trim,require,incomplete_message
from sproutgene.core.sanger_read_import import ImportInput,import_reads
from sproutgene.core.sanger_reference_mapping import map_reads_capacity as map_reads
from sproutgene.core.sanger_consensus import build_consensus,make_read_decision,make_review_decision
from sproutgene.core.sanger_consensus_workspace import ConsensusWorkspace
from sproutgene.core.sanger_trace import TraceRecord
from sproutgene.core.tasks import CancellationToken
from sproutgene.ui.trace_view import TraceView


EVIDENCE_LABELS={
    'unique':'唯一定位','ambiguous':'多处定位，需选择','no_hit':'无符合条件的定位','excluded':'已排除',
    'failed':'任务失败','incomplete':'结果不完整','complete':'峰图完整','partial':'峰图不完整','unavailable':'无峰图',
    'missing_channels':'缺少峰图通道','missing_peaks':'缺少峰位置',
    'uncovered':'未覆盖','deletion_only':'仅有缺失证据','high_quality_conflict':'高质量碱基冲突',
    'unresolved_quality_conflict':'质量缺失且碱基冲突','single_high_quality':'单条高质量支持',
    'bidirectional_support':'双向高质量支持','same_direction_support':'同方向高质量支持',
    'quality_unknown':'质量未知','mixed_peak_only':'仅有混峰证据','low_quality_only':'仅有低质量证据',
    'ambiguous_only':'仅有模糊碱基','manual_reviewed':'人工复核','manual_reference_fill':'人工保留参考',
    'auto_supported':'双向事件支持','needs_review':'待人工复核','manual_accept':'人工接受',
    'manual_reject':'人工不接受','insertion':'插入','deletion':'缺失',
    'manual_placement':'含人工定位选择','quality_missing':'质量缺失','mixed_peak':'有混峰',
    'low_quality':'含低质量碱基','ambiguous_read_base':'含模糊读段碱基',
    'nonqualified_disagreement':'未达质量条件的观测存在分歧','deletion_evidence':'含缺失证据',
    'size_exceeds_auto_limit':'事件长度超过自动判定上限','repeat_or_shiftable_gap':'重复区或缺失位置不唯一',
    'insufficient_bidirectional_evidence':'缺少双向高质量支持','flanks_not_high_quality':'两侧证据不足或质量不达标',
    'inserted_bases_not_high_quality':'插入碱基质量不足或缺失','spanning_disagreement':'其他来源跨越此处且不支持该事件',
    'competing_event':'存在相互冲突的结构解释'}


def evidence_label(value):return EVIDENCE_LABELS.get(value,value)


def read_label(read):
    return read.sample if read.source.filename=='DNA text' else read.source.filename or read.sample or read.read_id[:8]


def result_message(run):
    if run.can_save:return '共识产物已生成；人工复核、质量缺失和未覆盖状态随产物保留。'
    if not run.complete:return run.display_message
    return f'待复核：有 {len(run.blockers)} 项未解决问题；请到“定位与差异复核”逐项处理，当前禁止保存产物。'


class ConsensusWorker(QThread):
    progress=Signal(int,str)

    def __init__(self,workspace,reference,context,mode,*,inputs=(),decisions=(),parent=None):
        super().__init__(parent)
        self.workspace,self.reference,self.context,self.mode=workspace,reference,context,mode
        self.inputs,self.decisions=inputs,decisions
        self.token=CancellationToken(); self.output=None; self.error=''

    def run(self):
        try:
            ws=self.workspace
            if self.mode=='import':
                self.progress.emit(0,'读取原始序列、质量及峰图')
                batch=import_reads(self.inputs,existing=ws.reads,cancellation=self.token)
                if not batch.complete:raise ValueError(batch.display_message if hasattr(batch,'display_message') else batch.reason)
                if batch.reads==ws.reads:
                    self.output=ws
                else:self.output=ws.changed(reads=batch.reads)
                self.progress.emit(100,f'新增 {len(batch.imported_ids)} 条；重复来源 {len(batch.duplicate_sources)} 条')
            else:
                if self.mode=='review':
                    mapping=ws.current_run.mapping_run
                else:
                    indexes={r.read_id:i for i,r in enumerate(ws.reads)}
                    def progress(read_id,stage,fraction):
                        index=indexes.get(read_id,0)
                        self.progress.emit(min(85,int(85*(index+fraction)/max(1,len(ws.reads)))),f'正在定位读段 {index+1}/{len(ws.reads)}')
                    mapping=map_reads(self.reference,ws.reads,parameters=ws.mapping_parameters,
                        context=self.context,cancellation=self.token,progress=progress)
                run=build_consensus(mapping,ws.consensus_parameters,self.decisions,
                    cancellation=self.token,progress=lambda value,message:self.progress.emit(85+int(15*value/100),message))
                if not run.complete:raise ValueError(run.display_message)
                self.output=ws.with_run(run)
            self.token.raise_if_cancelled()
        except Exception as exc:
            self.output=None; self.error=incomplete_message(exc)


class SangerConsensusDialog(QDialog):
    reference_selected=Signal(int)

    def __init__(self,*,source_provider,current_context,commit_callback,save_callback,
                 history_run=None,history_current=False,parent=None):
        super().__init__(parent)
        self.setWindowTitle('Sanger 多读段共识' if history_run is None else '共识产物来源与历史证据')
        self.resize(1180,880)
        self.source_provider,self.current_context=source_provider,current_context
        self.commit_callback,self.save_callback=commit_callback,save_callback
        self.readonly=history_run is not None; self.history_current=history_current
        self._worker=None; self._closing=False; self._invalid=False; self._updating=False; self._failed=False
        self._context=None; self._task_context=None; self._reference=None
        self.workspace=ConsensusWorkspace(); self._selected_read=None; self._review_rows=[]; self._window_start=0
        layout=QVBoxLayout(self)
        self.source_label=QLabel(); layout.addWidget(self.source_label)
        self.tabs=QTabWidget(); layout.addWidget(self.tabs,1)
        self.input_tab=QWidget(); self.result_tab=QWidget(); self.review_tab=QWidget()
        self.tabs.addTab(self.input_tab,'输入与条件'); self.tabs.addTab(self.result_tab,'比对、覆盖与峰图'); self.tabs.addTab(self.review_tab,'定位与差异复核')
        self._build_input(); self._build_result(); self._build_review()
        task=QHBoxLayout(); self.progress=QProgressBar(); task.addWidget(self.progress)
        self.cancel_button=QPushButton('取消任务'); self.cancel_button.clicked.connect(self.cancel); task.addWidget(self.cancel_button)
        layout.addLayout(task)
        self.status=QLabel(); self.status.setWordWrap(True); layout.addWidget(self.status)
        buttons=QHBoxLayout()
        self.reload_button=QPushButton('重新读取当前文档'); self.reload_button.clicked.connect(self.reload); buttons.addWidget(self.reload_button)
        self.run_button=QPushButton('计算共识'); self.run_button.clicked.connect(self.start); buttons.addWidget(self.run_button)
        self.save_button=QPushButton('保存独立共识 .sgene…'); self.save_button.clicked.connect(self.save_product); buttons.addWidget(self.save_button)
        close=QPushButton('关闭'); close.clicked.connect(self.reject); buttons.addWidget(close); layout.addLayout(buttons)
        for b in self.findChildren(QPushButton):b.setAutoDefault(False); b.setDefault(False)
        self.timer=QTimer(self); self.timer.setInterval(250); self.timer.timeout.connect(self.check_context)
        if history_run:
            self.workspace=ConsensusWorkspace(reads=history_run.mapping_run.reads,mapping_parameters=history_run.mapping_run.parameters,
                consensus_parameters=history_run.parameters,current_run=history_run)
            self._reference=history_run.mapping_run.reference; self._context=current_context()
            self._render(); self.tabs.setCurrentIndex(1)
            self.status.setText('产物历史证据：当前初始版本；工程支持不等于实验验证。' if history_current else '产物历史证据已失效：分子版本/序列已变化；历史峰图仍可查看。')
        else:self.reload()
        self.timer.start(); self.refresh_buttons()
        for control in (self.minimum,self.identity,self.near,self.qcut,self.mixed,self.trim_start,self.trim_end):
            control.valueChanged.connect(self.refresh_buttons)
        self.text_input.textChanged.connect(self.refresh_buttons)

    @property
    def running(self):return self._worker is not None

    @property
    def result(self):return self.workspace.current_run

    def _build_input(self):
        l=QVBoxLayout(self.input_tab); row=QHBoxLayout()
        self.files_button=QPushButton('导入 AB1 / FASTA 文件…'); self.files_button.clicked.connect(self.browse_files); row.addWidget(self.files_button)
        self.remove_button=QPushButton('移除所选读段'); self.remove_button.clicked.connect(self.remove_read); row.addWidget(self.remove_button)
        self.clear_history_button=QPushButton('清理历史预览…'); self.clear_history_button.clicked.connect(self.clear_history); row.addWidget(self.clear_history_button); l.addLayout(row)
        self.text_input=QPlainTextEdit(); self.text_input.setPlaceholderText('粘贴普通 DNA 或含 > 标题的多条 FASTA；无质量输入不会被赋予 Phred。'); self.text_input.setMaximumHeight(80); l.addWidget(self.text_input)
        self.text_button=QPushButton('导入粘贴序列'); self.text_button.clicked.connect(self.import_text); l.addWidget(self.text_button)
        self.read_table=QTableWidget(0,6); self.read_table.setHorizontalHeaderLabels(['来源/原始长度','质量','峰图','保留区间（1-based）','来源摘要','读段 ID'])
        self.read_table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows); self.read_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.read_table.currentCellChanged.connect(self.select_read); self.read_table.horizontalHeader().setStretchLastSection(True); l.addWidget(self.read_table,1)
        trim=QHBoxLayout(); self.trim_start=QSpinBox(); self.trim_end=QSpinBox()
        for w in (self.trim_start,self.trim_end):w.setRange(1,2000)
        trim.addWidget(QLabel('保留原始位置')); trim.addWidget(self.trim_start); trim.addWidget(QLabel('至')); trim.addWidget(self.trim_end)
        self.trim_button=QPushButton('应用修剪'); self.trim_button.clicked.connect(self.apply_trim); trim.addWidget(self.trim_button)
        self.auto_trim_button=QPushButton('按已应用质量阈值建议修剪'); self.auto_trim_button.clicked.connect(lambda:self.apply_trim(auto=True)); trim.addWidget(self.auto_trim_button); l.addLayout(trim)
        self.input_preview=QPlainTextEdit(); self.input_preview.setReadOnly(True); self.input_preview.setMaximumHeight(120); l.addWidget(self.input_preview)
        params=QHBoxLayout()
        self.minimum=QSpinBox(); self.minimum.setRange(1,2000)
        self.identity=QDoubleSpinBox(); self.identity.setRange(0,1); self.identity.setDecimals(3)
        self.near=QDoubleSpinBox(); self.near.setRange(0,100)
        self.qcut=QSpinBox(); self.qcut.setRange(0,255)
        self.mixed=QDoubleSpinBox(); self.mixed.setRange(.01,1); self.mixed.setDecimals(2)
        for label,w in [('最少配对',self.minimum),('最低一致率',self.identity),('近最优分差',self.near),('质量阈值',self.qcut),('混峰提示比',self.mixed)]:
            params.addWidget(QLabel(label)); params.addWidget(w)
        self.parameters_button=QPushButton('应用条件'); self.parameters_button.clicked.connect(self.apply_parameters); params.addWidget(self.parameters_button); l.addLayout(params)
        self.scoring_label=QLabel();l.addWidget(self.scoring_label)
        self.pending_notice=QLabel();l.addWidget(self.pending_notice)

    def _build_result(self):
        l=QVBoxLayout(self.result_tab); row=QHBoxLayout()
        self.position=QSpinBox(); self.position.setRange(1,20000); self.position.valueChanged.connect(self.go_position)
        row.addWidget(QLabel('参考位置')); row.addWidget(self.position)
        previous=QPushButton('上一段'); previous.clicked.connect(lambda:self.position.setValue(max(1,self.position.value()-80))); row.addWidget(previous)
        next_=QPushButton('下一段'); next_.clicked.connect(lambda:self.position.setValue(min(self.position.maximum(),self.position.value()+80))); row.addWidget(next_)
        self.summary=QLabel(); row.addWidget(self.summary,1); l.addLayout(row)
        self.track=QTableWidget(); self.track.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.track.cellClicked.connect(self.select_evidence); self.track.setFont(QFont('Menlo',10)); self.track.setMaximumHeight(280); l.addWidget(self.track)
        self.evidence_label=QLabel('点击参考、共识或读段碱基查看原始证据；插入列见事件复核。'); self.evidence_label.setWordWrap(True); l.addWidget(self.evidence_label)
        self.trace=TraceView(); self.trace.base_selected.connect(self.trace_selected); l.addWidget(self.trace,1)
        trace_controls=QHBoxLayout()
        for label,method in [('放大峰图',self.trace.zoom_in),('缩小峰图',self.trace.zoom_out),('左移',self.trace.pan_left),('右移',self.trace.pan_right)]:
            b=QPushButton(label); b.clicked.connect(method); trace_controls.addWidget(b)
        l.addLayout(trace_controls)
        self.alignment_preview=QPlainTextEdit(); self.alignment_preview.setReadOnly(True); self.alignment_preview.setMaximumHeight(130); l.addWidget(self.alignment_preview)
        self.full_sequence=QPlainTextEdit(); self.full_sequence.setReadOnly(True); self.full_sequence.setMaximumHeight(90); l.addWidget(self.full_sequence)

    def _build_review(self):
        l=QVBoxLayout(self.review_tab); row=QHBoxLayout()
        self.review_kind=QComboBox(); self.review_kind.addItems(['定位读段','逐列碱基证据','插入缺失事件']); self.review_kind.currentIndexChanged.connect(self.render_review); row.addWidget(self.review_kind)
        self.review_page=QSpinBox(); self.review_page.setMinimum(1); self.review_page.valueChanged.connect(self.render_review); row.addWidget(QLabel('页')); row.addWidget(self.review_page)
        self.review_count=QLabel(); row.addWidget(self.review_count); l.addLayout(row)
        candidate_row=QHBoxLayout()
        self.candidate_group=QComboBox();self.candidate_group.setAccessibleName('候选位置组')
        self.candidate_page=QSpinBox();self.candidate_page.setMinimum(1);self.candidate_page.setAccessibleName('候选解释页')
        self.candidate_count=QLabel();candidate_row.addWidget(QLabel('候选位置组'));candidate_row.addWidget(self.candidate_group)
        candidate_row.addWidget(QLabel('解释页'));candidate_row.addWidget(self.candidate_page);candidate_row.addWidget(self.candidate_count,1);l.addLayout(candidate_row)
        self._candidate_owner=None
        self.candidate_group.currentIndexChanged.connect(self._candidate_filter_changed)
        self.candidate_page.valueChanged.connect(self._candidate_page_changed)
        self.review_table=QTableWidget(0,4); self.review_table.setHorizontalHeaderLabels(['目标','状态/坐标','证据或可选方案','复核提示'])
        self.review_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers); self.review_table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.review_table.currentCellChanged.connect(self.review_selected); self.review_table.horizontalHeader().setStretchLastSection(True); l.addWidget(self.review_table,1)
        self.review_detail=QPlainTextEdit(); self.review_detail.setReadOnly(True); self.review_detail.setMaximumHeight(190); l.addWidget(self.review_detail)
        self.choice=QComboBox(); l.addWidget(self.choice)
        self.reason=QLineEdit(); self.reason.setPlaceholderText('人工决定理由（必填；保存原始证据、旧/新值及时间）'); l.addWidget(self.reason)
        self.review_button=QPushButton('应用决定并重新判定'); self.review_button.clicked.connect(self.apply_review); l.addWidget(self.review_button)

    def pending_input(self):
        if self.readonly or self._updating:return False
        ws=self.workspace
        parameters=(self.minimum.value(),self.identity.value(),self.near.value(),self.qcut.value(),self.mixed.value())
        expected=(ws.mapping_parameters.min_aligned_bases,ws.mapping_parameters.min_identity,ws.mapping_parameters.near_score_delta,ws.consensus_parameters.quality_cutoff,ws.consensus_parameters.mixed_peak_ratio)
        i=self.read_table.currentRow()
        trimmed=False
        if 0<=i<len(ws.reads):
            trim=ws.reads[i].trim
            trimmed=trim.start0<trim.end0 and (self.trim_start.value()-1,self.trim_end.value())!=(trim.start0,trim.end0)
        return parameters!=expected or trimmed or bool(self.text_input.toPlainText().strip())

    def refresh_buttons(self,*_):
        enabled=not self.readonly and not self.running and not self._invalid
        pending=self.pending_input()
        self.pending_notice.setText('尚有输入、条件或修剪未应用；请先应用/导入，旧结果不可提交。' if pending else '')
        for w in (self.files_button,self.text_button,self.remove_button,self.trim_button,self.auto_trim_button,self.parameters_button,self.clear_history_button):w.setEnabled(enabled)
        for w in (self.text_input,self.trim_start,self.trim_end,self.minimum,self.identity,self.near,self.qcut,self.mixed):w.setEnabled(enabled)
        for w in (self.choice,self.reason):w.setEnabled(enabled)
        self.run_button.setEnabled(enabled and not pending and bool(self.workspace.reads))
        self.reload_button.setEnabled(not self.readonly and not self.running)
        self.cancel_button.setEnabled(self.running)
        self.review_button.setEnabled(enabled and not pending and not self._failed and self.result is not None and self.result.complete)
        self.save_button.setEnabled(enabled and not pending and not self._failed and self.result is not None and self.result.can_save)

    def invalidate(self,reason):
        self._invalid=True
        self.status.setText(f'结果已失效：{reason}；旧证据保留，请重新读取当前文档。')
        if self.running:self._worker.token.cancel()
        self.refresh_buttons()

    def check_context(self):
        if self._context is not None and self._context!=self.current_context():self.invalidate('文档、版本、注释、输入条件或所属窗口已变化')

    def reload(self):
        if self.running or self.readonly:return
        try:
            reference,context,ws=self.source_provider()
            self._reference,self._context,self.workspace=reference,context,ws
            self._invalid=False; self._failed=False
            if ws.current_run and ws.current_run.mapping_run.reference!=reference:
                self._invalid=True; self.status.setText('历史定位来源已失效；保留历史证据。重新计算将使用当前参考。')
            else:self.status.setText('读段和条件通过文档命令保存；参数变化后需要重新计算。')
            self._render()
            # Source drift invalidates the old run, not the ability to explicitly recalculate.
            if self._invalid:
                self._failed=True; self._invalid=False
        except Exception as exc:
            self._invalid=True; self.status.setText(f'工作区证据不可用：{exc}；保留原始归档，不覆盖。')
        self.refresh_buttons()

    def _commit(self,ws,description):
        require(self._context==self.current_context() and not self._invalid,'文档已变化')
        self.commit_callback(ws,self._context,description)
        self.reload()

    def _launch(self,mode,*,inputs=(),decisions=()):
        self.check_context()
        if self.running or self._invalid or self.readonly:return False
        if mode!='import' and self.pending_input():return False
        self._task_context=self._context; self._failed=False; self.progress.setValue(0)
        w=ConsensusWorker(self.workspace,self._reference,self._context,mode,inputs=inputs,decisions=decisions,parent=self)
        self._worker=w; w.progress.connect(self._progress); w.finished.connect(self._finished)
        self.refresh_buttons(); w.start(); return True

    @Slot(int,str)
    def _progress(self,value,message):
        self.progress.setValue(value)
        if not self._invalid:self.status.setText(message)

    @Slot()
    def _finished(self):
        w=self.sender()
        if w is self._worker and w is not None:self._finalize_worker(w)

    def _finalize_worker(self,w):
        if w is not self._worker:return
        if not w.wait(0):
            QTimer.singleShot(1,self,lambda:self._finalize_worker(w))
            return
        self._worker=None
        try:
            if self._closing:return
            if w.token.is_cancelled or w.error:
                self._failed=True
                if not self._invalid:self.status.setText(w.error or '结果不完整：任务已取消；旧预览保留。')
            elif self._task_context!=self.current_context() or self._invalid:
                self.invalidate('后台结果不属于当前请求')
            elif w.output is not None:
                mode=w.mode
                if w.output!=self.workspace:self._commit(w.output,'导入共识读段' if mode=='import' else '更新共识计算或人工复核')
                else:self.status.setText('重复来源已忽略；原始读段和历史不变。')
                if mode=='import' and any(i.text is not None for i in w.inputs):self.text_input.clear()
                if mode!='import':
                    self.tabs.setCurrentIndex(1)
                    self.status.setText(result_message(self.result) if self.result else '尚无运行结果')
                    self.status.setToolTip(self.result.display_message if self.result else '')
        except Exception as exc:
            self._failed=True; self.status.setText(f'提交失败：{exc}；文档和旧证据保留。')
        finally:
            w.deleteLater(); self.refresh_buttons()
            if self._closing:self.reject()

    def cancel(self):
        if self.running:
            self._worker.token.cancel(); self.cancel_button.setEnabled(False)
            if not self._invalid:self.status.setText('正在取消；等待任务安全结束，不接受晚到结果。')

    def browse_files(self):
        paths,_=QFileDialog.getOpenFileNames(self,'导入同一样本的测序读段','', '测序序列 (*.ab1 *.fa *.fasta *.fna);;全部文件 (*)')
        if paths:self.import_inputs(tuple(ImportInput('ab1' if p.lower().endswith('.ab1') else 'fasta',path=p) for p in paths))

    def import_inputs(self,inputs):return self._launch('import',inputs=tuple(inputs))

    def import_text(self):
        value=self.text_input.toPlainText()
        if not value.strip():return
        return self.import_inputs((ImportInput('fasta' if value.lstrip().startswith('>') else 'text',text=value),))

    def start(self):return self._launch('map')

    def remove_read(self):
        i=self.read_table.currentRow()
        if not 0<=i<len(self.workspace.reads):return
        try:self._commit(self.workspace.changed(reads=self.workspace.reads[:i]+self.workspace.reads[i+1:]),'移除共识读段（保留历史证据）')
        except Exception as exc:self.status.setText(str(exc))

    def clear_history(self):
        if QMessageBox.question(self,'清理历史预览','清理当前工作区历史预览？原始读段和当前结果保留，此操作可撤销。')!=QMessageBox.StandardButton.Yes:return
        try:self._commit(self.workspace.clear_history(),'清理共识历史预览')
        except Exception as exc:self.status.setText(str(exc))

    def apply_trim(self,_=False,*,auto=False):
        i=self.read_table.currentRow()
        if not 0<=i<len(self.workspace.reads):return
        try:
            read=self.workspace.reads[i]
            trim=suggest_trim(read,self.workspace.consensus_parameters.quality_cutoff) if auto else TrimSelection(self.trim_start.value()-1,self.trim_end.value(),revision=read.trim.revision+1,user_modified=True)
            require(trim is not None,'质量缺失：无法自动建议修剪')
            reads=list(self.workspace.reads); reads[i]=read.with_trim(trim)
            self._commit(self.workspace.changed(reads=tuple(reads)),'更新共识读段修剪')
        except Exception as exc:self.status.setText(f'修剪未提交：{exc}')

    def apply_parameters(self):
        try:
            mp=replace(self.workspace.mapping_parameters,min_aligned_bases=self.minimum.value(),min_identity=self.identity.value(),near_score_delta=self.near.value())
            cp=replace(self.workspace.consensus_parameters,quality_cutoff=self.qcut.value(),mixed_peak_ratio=self.mixed.value())
            if (mp,cp)!=(self.workspace.mapping_parameters,self.workspace.consensus_parameters):
                self._commit(self.workspace.changed(mapping_parameters=mp,consensus_parameters=cp),'更新共识计算条件')
        except Exception as exc:self.status.setText(f'条件未提交：{exc}')

    def _render(self):
        self._updating=True
        try:
            self.trace.set_trace(None);self.trace.setEnabled(False);self.alignment_preview.clear()
            self.evidence_label.setText('点击参考、共识或读段碱基查看原始证据；插入列见事件复核。')
            ref=self.result.mapping_run.reference if self.result else self._reference
            self.source_label.setText(f'参考：{ref.project_id} / {ref.version_id} · {len(ref.sequence)} bp · {ref.topology}；来源只作参考，不参与投票。')
            self.position.setMaximum(len(ref.sequence))
            ws=self.workspace; self.minimum.setValue(ws.mapping_parameters.min_aligned_bases); self.identity.setValue(ws.mapping_parameters.min_identity)
            self.near.setValue(ws.mapping_parameters.near_score_delta); self.qcut.setValue(ws.consensus_parameters.quality_cutoff); self.mixed.setValue(ws.consensus_parameters.mixed_peak_ratio)
            mp,cp=ws.mapping_parameters,ws.consensus_parameters
            self.scoring_label.setText(f'定位评分：match {mp.match:+g} / mismatch {mp.mismatch:+g} / gap-open {mp.gap_open:+g} / gap-extend {mp.gap_extend:+g}；自动事件≤{cp.max_auto_indel} bp；参考不投票。')
            self.read_table.setRowCount(len(ws.reads))
            for i,r in enumerate(ws.reads):
                values=[f'{read_label(r)} · {len(r.raw_sequence)} bp',f'原 Phred {min(r.phred)}–{max(r.phred)}' if r.phred else '质量未知',evidence_label(r.trace.status),
                        f'{r.trim.start0+1}–{r.trim.end0}' if r.trim.end0>r.trim.start0 else '自动排除（全低质量）',r.source.file_sha256[:16]+'…',r.read_id[:8]+'…']
                for j,v in enumerate(values):
                    item=QTableWidgetItem(v);item.setToolTip(r.source.file_sha256 if j==4 else r.read_id if j==5 else v)
                    self.read_table.setItem(i,j,item)
            self.read_table.resizeColumnsToContents()
            if ws.reads:self.read_table.selectRow(0)
            if self.result:
                c=self.result.coverage_summary
                self.summary.setText(f'总参考 {c["reference_columns"]}；合格 {c["qualified_columns"]}；自动双向 {c["bidirectional_columns"]}；未覆盖 {c["uncovered_columns"]}；冲突 {c["conflict_columns"]}')
                self.full_sequence.setPlainText('完整产物序列（线性）：\n'+self.result.product.sequence if self.result.product else '未生成产物：'+result_message(self.result))
            else:self.summary.setText('尚未计算'); self.full_sequence.clear(); self.trace.set_trace(None); self.trace.setEnabled(False)
            self.render_track(); self.render_review()
        finally:self._updating=False

    def select_read(self,row,*_):
        if not 0<=row<len(self.workspace.reads):return
        r=self.workspace.reads[row]; self._selected_read=r.read_id
        self.trim_start.setMaximum(len(r.raw_sequence)); self.trim_end.setMaximum(len(r.raw_sequence))
        self.trim_start.setValue(r.trim.start0+1); self.trim_end.setValue(max(1,r.trim.end0))
        self.input_preview.setPlainText(f'原始 5′→3′：\n{r.raw_sequence}\n质量：{list(r.phred) if r.phred is not None else "缺失（不赋默认分数）"}\n保留：[{r.trim.start0},{r.trim.end0})；修订 {r.revision}')
        self.refresh_buttons()

    def go_position(self,value):
        if not self._updating:self.render_track()

    def render_track(self):
        run=self.result
        if not run or not run.columns:self.track.setRowCount(0); return
        start=((self.position.value()-1)//80)*80; end=min(len(run.columns),start+80); self._window_start=start
        rows=5+len(run.mapping_run.reads); self.track.setRowCount(rows); self.track.setColumnCount(end-start)
        self.track.setVerticalHeaderLabels(['参考背景','共识投影','总覆盖','合格覆盖','合格 + / −']+[read_label(r) for r in run.mapping_run.reads])
        self.track.setHorizontalHeaderLabels([str(i+1) for i in range(start,end)])
        for j,i in enumerate(range(start,end)):
            c=run.columns[i]; values=[c.reference_base,c.base,str(c.total_coverage),str(c.qualified_coverage),f'{c.qualified_forward}/{c.qualified_reverse}']
            obs={o.read_id:o for o in c.observations}
            values += [obs[r.read_id].base if r.read_id in obs else '·' for r in run.mapping_run.reads]
            for row,value in enumerate(values):
                item=QTableWidgetItem(value); item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                item.setToolTip(f'参考 {i+1}：{evidence_label(c.state)}\n'+'；'.join(evidence_label(f) for f in c.flags))
                if row==1:item.setBackground(QColor('#fff0d0' if c.state not in {'bidirectional_support','single_high_quality','same_direction_support'} else '#e4f2e7'))
                self.track.setItem(row,j,item)
            self.track.setColumnWidth(j,40)

    def select_evidence(self,row,column):
        if not self.result:return
        i=self._window_start+column
        if not 0<=i<len(self.result.columns):return
        self.reference_selected.emit(i)
        c=self.result.columns[i]
        if row>=5:
            rid=self.result.mapping_run.reads[row-5].read_id
            o=next((o for o in c.observations if o.read_id==rid),None)
        else:
            o=next((o for o in c.observations if o.read_id==self._selected_read and o.raw_index is not None),None) or next((o for o in c.observations if o.raw_index is not None),None)
        if o is None:
            self.trace.set_trace(None); self.trace.setEnabled(False); self.evidence_label.setText(f'参考 {i+1}：{evidence_label(c.state)}；此读段没有实际碱基观测。'); return
        self.show_observation(o,i)

    def show_observation(self,o,reference0=None):
        run=self.result; read=next(r for r in run.mapping_run.reads if r.read_id==o.read_id)
        self._selected_read=read.read_id
        if o.raw_index is None:
            self.trace.set_trace(None); self.trace.setEnabled(False); self.evidence_label.setText('缺失 gap：没有原始碱基或 gap Phred；两侧证据见事件复核。'); return
        complete=read.trace.status=='complete'
        self.trace.set_evidence_thresholds(run.parameters.quality_cutoff,run.parameters.mixed_peak_ratio)
        tr=TraceRecord(read.raw_sequence,read.sample,read.phred or (),read.trace.peak_locations,read.trace.channels,warnings=read.warnings)
        self.trace.set_trace(tr if complete else None); self.trace.setEnabled(complete)
        if complete:self.trace.set_selected_base(o.raw_index)
        self.evidence_label.setText(f'参考 {reference0+1 if reference0 is not None else "插入"}；来源 {read_label(read)}；原始位置 {o.raw_index+1}；原碱基 {o.raw_base}；参考方向 {o.base} / {o.strand:+d}；'+
            (f'原 Phred {o.quality}' if o.quality is not None else '质量未知')+'；'+(f'原峰样本 {o.peak_sample}' if complete else f'{evidence_label(read.trace.status)}，禁用联动'))
        candidate=next(c for p in run.mapping_run.placements for c in p.candidates if c.candidate_id==o.candidate_id)
        self.alignment_preview.setPlainText(f'原始读段（5′→3′）：{read.raw_sequence}\n朝参考方向的完整比对：\n'+''.join(c.reference_base for c in candidate.columns)+'\n'+''.join(c.query_base for c in candidate.columns)+f'\n方向 {candidate.strand:+d}；CIGAR {candidate.cigar}；原始保留 [{read.trim.start0},{read.trim.end0})')

    def trace_selected(self,index):
        run=self.result
        if not run:return
        for c in run.columns:
            o=next((o for o in c.observations if o.read_id==self._selected_read and o.raw_index==index),None)
            if o:
                self.position.setValue(c.reference0+1); self.show_observation(o,c.reference0); self.reference_selected.emit(c.reference0); return
        for event in run.events:
            for evidence in event.evidence:
                o=next((o for o in evidence.inserted if o.read_id==self._selected_read and o.raw_index==index),None)
                if o:self.show_observation(o); self.evidence_label.setText(self.evidence_label.text()+f'；插入锚点 {event.start0}（0-based）'); return
        self.evidence_label.setText(f'原始位置 {index+1} 未进入当前定位/修剪区间。')

    def render_review(self,*_):
        run=self.result; kind=self.review_kind.currentIndex()
        data=list(run.mapping_run.placements) if run and kind==0 else list(run.columns) if run and kind==1 else list(run.events) if run else []
        self.review_page.blockSignals(True); self.review_page.setMaximum(max(1,math.ceil(len(data)/500))); self.review_page.blockSignals(False)
        start=(self.review_page.value()-1)*500; self._review_rows=data[start:start+500]
        self.review_count.setText(f'共 {len(data)} 项；每页≤500，完整证据保留')
        self.review_table.blockSignals(True)
        self.review_table.setRowCount(len(self._review_rows))
        for i,obj in enumerate(self._review_rows):
            if kind==0: values=[read_label(next(r for r in run.mapping_run.reads if r.read_id==obj.read_id)),evidence_label(obj.status),f'{len(obj.candidates)} 个完整候选',obj.reason]
            elif kind==1: values=[str(obj.reference0+1),f'{obj.reference_base}→{obj.base} / {evidence_label(obj.state)}',f'总 {obj.total_coverage}；合格 {obj.qualified_coverage}','；'.join(evidence_label(f) for f in obj.flags)]
            else:values=[evidence_label(obj.kind),f'起点 {obj.start0+1} / 删除 {obj.span} bp / 插入 {obj.inserted_sequence}',evidence_label(obj.state),'；'.join(evidence_label(f) for f in obj.flags)]
            for j,v in enumerate(values):self.review_table.setItem(i,j,QTableWidgetItem(v))
        self.review_table.resizeColumnsToContents(); self.review_table.blockSignals(False); self.review_detail.clear()
        self._replace_review_choices([])
        if self._review_rows:self.review_table.selectRow(0); self.review_selected(0)

    def _replace_review_choices(self,choices):
        # Qt 6.11 Cocoa accessibility can dereference a removed combo item while
        # QComboBox.clear() emits rowsRemoved. Publish a fully populated model
        # instead; the view resets its indexes before the old model is released.
        model=QStandardItemModel(self.choice)
        for label,value in choices:
            item=QStandardItem(label);item.setData(value,Qt.ItemDataRole.UserRole);model.appendRow(item)
        self.choice.setModel(model)  # QComboBox releases its previous owned model.

    def _candidate_filter_changed(self,*_):
        self.candidate_page.blockSignals(True);self.candidate_page.setValue(1);self.candidate_page.blockSignals(False)
        self._candidate_page_changed()

    def _candidate_page_changed(self,*_):
        if hasattr(self,'review_table'):self.review_selected(self.review_table.currentRow())

    def review_selected(self,row,*_):
        if not 0<=row<len(self._review_rows):return
        obj=self._review_rows[row]; kind=self.review_kind.currentIndex();choices=[];self.reason.clear()
        def source_name(source_id):return read_label(next(r for r in self.result.mapping_run.reads if r.source_id==source_id))
        if kind==0:
            owner=(self.result.mapping_run.run_id,obj.read_id)
            if self._candidate_owner!=owner:
                self._candidate_owner=owner
                groups=sorted({(c.strand,c.reference_start_lifted0,c.reference_span) for c in obj.candidates})
                model=QStandardItemModel(self.candidate_group)
                for label,value in [('全部位置组',None)]+[(f'{start+1} · {strand:+d} · span {span}',(strand,start,span)) for strand,start,span in groups]:
                    item=QStandardItem(label);item.setData(value,Qt.ItemDataRole.UserRole);model.appendRow(item)
                self.candidate_group.blockSignals(True);self.candidate_group.setModel(model);self.candidate_group.blockSignals(False)
                self.candidate_page.blockSignals(True);self.candidate_page.setValue(1);self.candidate_page.blockSignals(False)
            group=self.candidate_group.currentData()
            candidates=[c for c in obj.candidates if group is None or (c.strand,c.reference_start_lifted0,c.reference_span)==tuple(group)]
            self.candidate_page.blockSignals(True);self.candidate_page.setMaximum(max(1,math.ceil(len(candidates)/32)));self.candidate_page.blockSignals(False)
            start=(self.candidate_page.value()-1)*32;page=candidates[start:start+32]
            complete=obj.complete and self.result.mapping_run.complete
            self.candidate_count.setText(f'{len(obj.candidates)} 条完整解释；{self.candidate_group.count()-1} 个位置组；当前 {len(candidates)} 条，每页≤32' if complete else f'已发现至少 {len(obj.candidates)} 条；结果不完整，禁止选择')
            self.candidate_group.setEnabled(bool(candidates));self.candidate_page.setEnabled(len(candidates)>32)
            if obj.status=='ambiguous' and complete:
                for c in page:choices.append((f'{c.reference_start_lifted0+1} · {c.strand:+d} · {c.cigar} · score {c.score}',c.candidate_id))
            choices.append(('明确排除此读段','exclude'))
            lines=[f'{c.candidate_id}：参考 {c.reference_start_lifted0+1} / span {c.reference_span} / 方向 {c.strand:+d}\n'+''.join(x.reference_base for x in c.columns)+'\n'+''.join(x.query_base for x in c.columns) for c in page]
            self.review_detail.setPlainText('\n\n'.join(lines) or obj.reason)
        elif kind==1:
            self.candidate_group.setEnabled(False);self.candidate_page.setEnabled(False);self.candidate_count.setText('逐列原始证据')
            for b in 'ACGTRYSWKMBDHVN':choices.append(('人工选择 '+b,b))
            self.review_detail.setPlainText(f'参考位置 {obj.reference0+1}；自动 {obj.automatic_base}/{evidence_label(obj.automatic_state)}；最终 {obj.base}/{evidence_label(obj.state)}\n'+
                '\n'.join(f'{source_name(o.source_id)}；原 {o.raw_index+1 if o.raw_index is not None else "缺失"}；{o.base}；Q={o.quality if o.quality is not None else "缺失"}；{o.strand:+d}' for o in obj.observations))
            self.position.setValue(obj.reference0+1)
        else:
            self.candidate_group.setEnabled(False);self.candidate_page.setEnabled(False);self.candidate_count.setText('结构事件原始证据')
            choices=[('接受有证据的事件','accept'),('不接受事件（不自动补参考）','reject'),('人工保留参考','reference')]
            self.review_detail.setPlainText(f'{evidence_label(obj.kind)}；自动 {evidence_label(obj.automatic_state)} / 最终 {evidence_label(obj.state)}\n'+ '\n'.join(f'{source_name(e.source_id)}；方向 {e.strand:+d}；两侧原位置 {[o.raw_index+1 for o in e.flanks]}；两侧 Q {[o.quality if o.quality is not None else "缺失" for o in e.flanks]}；插入原位置 {[o.raw_index+1 for o in e.inserted]}' for e in obj.evidence)+'\n对立来源：'+('、'.join(source_name(s) for s in obj.opposing_sources) or '无'))
            e=obj.evidence[0]; observations=e.inserted or e.flanks
            if observations:self.show_observation(observations[0])
        self._replace_review_choices(choices)
        target_kind=('read','column','event')[kind]
        ident=obj.read_id if kind==0 else str(obj.reference0) if kind==1 else obj.event_id
        decision=next((d for d in self.result.decisions if (d.target_kind,d.target_id)==(target_kind,ident)),None)
        if decision:
            self.choice.setCurrentIndex(max(0,self.choice.findData(decision.value)))
            self.review_detail.appendPlainText(f'\n已提交人工决定：{evidence_label(decision.previous)} → {evidence_label(decision.value)}\n理由：{decision.reason}\n时间：{decision.timestamp}')

    def apply_review(self):
        self.check_context()
        if not self.review_button.isEnabled():return False
        row=self.review_table.currentRow()
        if not 0<=row<len(self._review_rows):return False
        obj=self._review_rows[row]; run=self.result; kind=self.review_kind.currentIndex()
        try:
            if kind==0:
                d=make_read_decision(run.mapping_run,obj.read_id,self.choice.currentData(),self.reason.text(),parameters=run.parameters)
                decisions=tuple(x for x in run.decisions if x.target_kind=='read' and x.target_id!=obj.read_id)+(d,)
            else:
                target='column' if kind==1 else 'event'; ident=str(obj.reference0) if kind==1 else obj.event_id
                d=make_review_decision(run,target,ident,self.choice.currentData(),self.reason.text())
                decisions=tuple(x for x in run.decisions if (x.target_kind,x.target_id)!=(target,ident))+(d,)
            return self._launch('review',decisions=decisions)
        except Exception as exc:self.status.setText(f'人工决定未提交：{exc}'); return False

    def save_product(self):
        self.check_context()
        if not self.save_button.isEnabled():return False
        try:
            saved=self.save_callback(self.workspace,self._context)
            if saved:self.status.setText('所选共识已保存为独立项目；原参考保留。')
            return saved
        except Exception as exc:self.status.setText(f'保存失败：{exc}；原文档和预览保留。'); return False

    def reject(self):
        if self.running:self._closing=True; self.cancel(); return
        self.timer.stop(); super().reject()

    def closeEvent(self,event):
        if self.running:self._closing=True; self.cancel(); event.ignore()
        else:self.timer.stop(); super().closeEvent(event)
