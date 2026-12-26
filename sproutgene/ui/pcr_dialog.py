"""PCR: exhaustive product selection, cancellable calculation and .sgene documents."""
from __future__ import annotations
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

from Bio.Seq import Seq
from PySide6.QtCore import QThread, QTimer, Signal, Slot, Qt
from PySide6.QtWidgets import (
    QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTextEdit,QPlainTextEdit,QPushButton,
    QLineEdit,QDialogButtonBox,QMessageBox,QGroupBox,QComboBox,QSpinBox,QListView,
    QTabWidget,QFileDialog,QSplitter,
)
from sproutgene.core.pcr_results import (
    PCRParameters,PCRTemplate,normalize_dna,simulate_pcr,product_document,
    save_product,backfill_product,MODEL,
)
from sproutgene.core.tasks import CancellationToken,TaskCancelled
from sproutgene.ui.history_panel import HistoryLogModel
from sproutgene.ui.help_center import HelpDialog,default_output_path
from sproutgene.ui.pcr_product_map import PCRProductMap
from sproutgene.core.gel_results import pcr_lane
from sproutgene.ui.gel_dialog import GelDialog


class PCRWorker(QThread):
    result_ready=Signal(object)
    failed=Signal(str)
    cancelled=Signal()

    def __init__(self,template,primers,parameters,generation,parent=None):
        super().__init__(parent)
        self.template,self.primers,self.parameters=template,primers,parameters
        self.generation=generation
        self.token=CancellationToken()
        self._ui_completed=False

    def run(self):
        try:
            result=simulate_pcr(self.template,*self.primers,self.parameters,self.token)
            self.token.raise_if_cancelled()
            self.result_ready.emit(result)
        except TaskCancelled:
            self.cancelled.emit()
        except Exception as exc:
            self.failed.emit(str(exc))

    def cancel(self):
        self.token.cancel()


class PCRDialog(QDialog):
    def __init__(self,parent=None,template_seq='',*,template_record=None,source_file='',source_project=None,
                 source_valid=None,initial_primers=()):
        super().__init__(parent)
        self.setWindowTitle('PCR 模拟与完整产物')
        self.resize(1060,810)
        self._result=None;self._report=None;self._selected_index=None
        self._worker=None;self._generation=0;self._closing=False;self._pending_done=None
        self._open_product_path=None
        self._source_record=deepcopy(template_record)
        self._source_file=source_file or ''
        self._source_project=source_project
        self._source_valid=source_valid or (lambda:True)
        self._initial_sequence=str(template_record.seq) if template_record is not None else template_seq
        self._initial_topology=template_record.annotations.get('topology','linear') if template_record is not None else 'linear'
        root=QVBoxLayout(self)
        notice=QLabel('精确连续 3′ 配对模型：展示全部可能位点组合，包含两条引物互换方向及同一输入的双向配对。结果不表示实验产量或成功。')
        notice.setWordWrap(True);root.addWidget(notice)
        group=QGroupBox('模板与引物（5′→3′）');layout=QVBoxLayout(group)
        self._template_input=QTextEdit();self._template_input.setMaximumHeight(85)
        self._template_input.setPlaceholderText('粘贴单条 ATCG DNA 或单条 FASTA')
        self._template_input.setPlainText(self._initial_sequence);layout.addWidget(self._template_input)
        row=QHBoxLayout();row.addWidget(QLabel('模板拓扑：'))
        self._topology=QComboBox();self._topology.addItem('线性','linear');self._topology.addItem('环状','circular')
        self._topology.setCurrentIndex(max(0,self._topology.findData(self._initial_topology)));row.addWidget(self._topology)
        row.addWidget(QLabel('最短连续 3′ 配对（nt）：'))
        self._min_anneal=QSpinBox();self._min_anneal.setRange(10,60);self._min_anneal.setValue(13);row.addWidget(self._min_anneal)
        row.addStretch();layout.addLayout(row)
        self._primer_f_input=QLineEdit();self._primer_f_input.setAccessibleName('PCR 引物 F')
        self._primer_r_input=QLineEdit();self._primer_r_input.setAccessibleName('PCR 引物 R')
        for label,control in (('引物 F（5′→3′）：',self._primer_f_input),('引物 R（5′→3′）：',self._primer_r_input)):
            row=QHBoxLayout();row.addWidget(QLabel(label));row.addWidget(control);layout.addLayout(row)
        if len(initial_primers)==2:
            self._primer_f_input.setText(initial_primers[0]);self._primer_r_input.setText(initial_primers[1])
        root.addWidget(group)
        self._inputs=(self._template_input,self._primer_f_input,self._primer_r_input,self._topology,self._min_anneal)
        row=QHBoxLayout()
        self._run_button=QPushButton('运行 PCR');self._run_button.clicked.connect(self._start);row.addWidget(self._run_button)
        self._cancel_button=QPushButton('取消计算');self._cancel_button.clicked.connect(self.cancel);self._cancel_button.setEnabled(False);row.addWidget(self._cancel_button)
        help_button=QPushButton('PCR 模型与保存帮助');help_button.clicked.connect(self._help);row.addWidget(help_button)
        row.addStretch();root.addLayout(row)
        self._status=QLabel('填写引物后运行；当前项目保持不变。');self._status.setWordWrap(True);root.addWidget(self._status)
        splitter=QSplitter()
        self._products=QListView();self._products.setMinimumWidth(270)
        self._products.setAccessibleName('PCR 全部可能产物')
        self._model=HistoryLogModel(self);self._products.setModel(self._model)
        self._products.selectionModel().currentChanged.connect(self._select_product);splitter.addWidget(self._products)
        tabs=QTabWidget()
        self._result_view=QPlainTextEdit();self._result_view.setReadOnly(True)
        self._result_view.setAccessibleName('PCR 完整产物序列与来源')
        tabs.addTab(self._result_view,'完整序列与来源')
        self._map=PCRProductMap();tabs.addTab(self._map,'线性产物图谱')
        splitter.addWidget(tabs);splitter.setStretchFactor(1,3);root.addWidget(splitter,1)
        row=QHBoxLayout()
        self._save_button=QPushButton('保存所选产物…');self._save_button.clicked.connect(lambda:self._save(False));row.addWidget(self._save_button)
        self._open_button=QPushButton('保存并打开独立项目…');self._open_button.clicked.connect(lambda:self._save(True));row.addWidget(self._open_button)
        self._backfill_btn=QPushButton('回填到序列视图');self._backfill_btn.clicked.connect(self._on_backfill);row.addWidget(self._backfill_btn)
        self._gel_selected_btn=QPushButton('所选产物到凝胶');self._gel_selected_btn.clicked.connect(lambda:self._open_gel(False));row.addWidget(self._gel_selected_btn)
        self._gel_all_btn=QPushButton('全部产物到凝胶');self._gel_all_btn.clicked.connect(lambda:self._open_gel(True));row.addWidget(self._gel_all_btn)
        buttons=QDialogButtonBox(QDialogButtonBox.StandardButton.Close);buttons.rejected.connect(self.reject);row.addWidget(buttons)
        root.addLayout(row)
        for control in (self._template_input,self._primer_f_input,self._primer_r_input):control.textChanged.connect(self._invalidate)
        self._topology.currentIndexChanged.connect(self._invalidate);self._min_anneal.valueChanged.connect(self._invalidate)
        self._refresh_actions()

    def backfill_result(self):
        return self._result

    def _locate_primer(self,template,primer,reverse):
        # Retained for the old exact-match helper contract; result coordinates
        # now come only from frozen model bindings, never this first-find helper.
        target=str(Seq(primer).reverse_complement()) if reverse else primer
        pos=template.upper().find(target.upper())
        return pos if pos>=0 else None

    def _request(self):
        sequence=normalize_dna(self._template_input.toPlainText())
        topology=self._topology.currentData()
        if (self._source_record is not None and sequence==self._initial_sequence.upper()
                and topology==self._initial_topology):
            template=PCRTemplate.from_record(self._source_record,source_file=self._source_file,project=self._source_project)
        else:
            template=PCRTemplate(sequence,topology)
        return template,(self._primer_f_input.text(),self._primer_r_input.text()),PCRParameters(self._min_anneal.value())

    def _invalidate(self):
        self._generation+=1
        if self._worker is not None and not self._worker._ui_completed:self._worker.cancel()
        self._report=None;self._result=None;self._selected_index=None
        self._model.set_entries(());self._result_view.clear();self._map.set_record(None)
        self._status.setText('输入或条件已变化，旧结果已清除；请重新运行。')
        self._refresh_actions()

    def refresh_source(self):
        if self._report and self._selected_index is not None:
            self._select_product(self._model.index(self._selected_index))
        else:
            self._refresh_actions()

    def _refresh_actions(self):
        running=self._worker is not None and not self._worker._ui_completed
        valid=self._report is not None and self._selected_index is not None and not running and not self._closing
        self._save_button.setEnabled(valid);self._open_button.setEnabled(valid)
        self._backfill_btn.setEnabled(valid and self._result is not None)
        self._gel_selected_btn.setEnabled(valid)
        self._gel_all_btn.setEnabled(self._report is not None and bool(self._report.products) and not running and not self._closing)
        self._run_button.setEnabled(not running and not self._closing)
        self._cancel_button.setEnabled(running)
        for control in self._inputs:control.setEnabled(not running and not self._closing)

    def _start(self):
        if self._worker is not None and not self._worker._ui_completed:return
        self._invalidate()
        try:template,primers,parameters=self._request()
        except ValueError as exc:
            self._status.setText('输入错误：'+str(exc));return
        if self._worker is not None:self._worker.deleteLater()
        worker=PCRWorker(template,primers,parameters,self._generation,self);self._worker=worker
        worker.result_ready.connect(self._worker_result);worker.failed.connect(self._worker_failed)
        worker.cancelled.connect(self._worker_cancelled);worker.finished.connect(self._finished)
        self._status.setText('正在查找全部结合位点与产物组合…')
        worker.start();self._refresh_actions()

    def _run(self):
        """Synchronous compatibility entry for tests/legacy callers; button uses worker."""
        self._invalidate()
        try:
            template,primers,params=self._request()
            self._apply_report(simulate_pcr(template,*primers,params))
        except ValueError as exc:
            self._status.setText('PCR 未完成：'+str(exc));self._result_view.setPlainText(self._status.text())

    @Slot(object)
    def _worker_result(self,report):
        if (self.sender() is not self._worker or self._closing or self._worker.token.is_cancelled
                or self._worker.generation!=self._generation):return
        self._apply_report(report)

    @Slot(str)
    def _worker_failed(self,message):
        if self.sender() is self._worker and not self._closing:
            self._status.setText('PCR 未完成：'+message);self._result_view.setPlainText(self._status.text())

    @Slot()
    def _worker_cancelled(self):
        if self.sender() is self._worker:
            self._status.setText('计算已取消；没有新的完整结果可保存。')

    @Slot()
    def _finished(self):
        worker = self.sender()
        if worker is not None and worker is self._worker:
            self._finalize_worker(worker)

    def _finalize_worker(self, worker):
        if worker is not self._worker:return
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda w=worker: self._finalize_worker(w))
            return
        worker._ui_completed = True
        self._refresh_actions()
        if self._closing:
            super().done(self._pending_done if self._pending_done is not None else QDialog.DialogCode.Rejected)

    def cancel(self):
        if self._worker is not None and not self._worker._ui_completed:
            self._generation+=1;self._worker.cancel()
            self._report=None;self._result=None;self._selected_index=None
            self._model.set_entries(());self._result_view.clear();self._map.set_record(None)
            self._status.setText('正在取消计算…');self._refresh_actions()

    def _apply_report(self,report):
        self._report=report
        self._status.setText(report.message)
        labels=[f'{p.product_id} · {len(p.sequence):,} bp\n'
                f'{p.forward.input_name} → {p.forward.coordinate_label(len(report.template.sequence))} / '
                f'{p.reverse.input_name} ← {p.reverse.coordinate_label(len(report.template.sequence))}' for p in report.products]
        self._model.set_entries(labels)
        if len(report.products) == 1:
            self._products.setCurrentIndex(self._model.index(0))
        else:
            self._result_view.setPlainText(report.message)
        self._refresh_actions()

    def _select_product(self,index,previous=None):
        if self._report is None or not index.isValid():return
        row=index.row()
        if not 0<=row<len(self._report.products):return
        self._selected_index=row;report=self._report;product=report.products[row]
        rec,_,_=product_document(report,row)
        from sproutgene.core.pcr_results import PROVENANCE_KEY
        audit=rec.annotations[PROVENANCE_KEY]['annotation_audit']
        omitted=[a for a in audit if a['status']=='omitted' and a['reason']!='outside_product']
        summary=[f'{product.product_id} · 线性 · {len(product.sequence):,} bp · 候选 {row+1}/{len(report.products)}',
                 f'模板：{report.template.name} · {len(report.template.sequence):,} bp · {report.template.topology}',
                 f'来源项目/版本：{report.template.project_id or "粘贴输入"} / {report.template.version_id or "无版本"}',
                 f'规则：连续 3′ 精确配对至少 {report.parameters.min_anneal} nt；至多遍历模板一圈。',
                 '匹配不确定、产量、温度和实验成功均不由本模拟判断。']
        for binding in (product.forward,product.reverse):
            summary.extend([f'{binding.input_name} ({"→" if binding.direction==1 else "←"}) 实际结合区：'
                            f'{binding.coordinate_label(len(report.template.sequence))}；匹配 {binding.length} nt',
                            f'引物 5′→3′：{binding.primer_sequence}',f'5′ 尾端：{binding.tail_5prime or "无"}'])
        summary.append(f'完整迁移注释 {sum(a["status"]=="preserved" for a in audit)}；部分/不可靠注释未迁移 {len(omitted)}。')
        reasons={'unsupported_or_fuzzy_location':'位置含不确定边界或不受支持的引用',
                 'unsupported_location_operator':'分段连接方式不受支持',
                 'coordinate_dependent_translation_qualifier':'特殊翻译限定依赖原始坐标，需人工核对',
                 'partially_covered_not_copied':'只有部分注释在产物中，未裁切复制',
                 'extracted_sequence_not_preserved':'迁移前后注释对应序列不一致'}
        for a in omitted:summary.append(f'源注释 {a["source_feature_index"]+1} ({a["type"]})：{reasons.get(a["reason"],a["reason"])}')
        summary.append('\n完整产物序列（5′→3′）：\n'+ '\n'.join(product.sequence[i:i+80] for i in range(0,len(product.sequence),80)))
        self._result_view.setPlainText('\n'.join(summary));self._map.set_record(rec)
        try:matches=normalize_dna(self._initial_sequence)==report.template.sequence
        except ValueError:matches=False
        self._result=backfill_product(report,row) if (matches and report.template.topology==self._initial_topology and self._source_valid()) else None
        self._refresh_actions()

    def _save(self,open_after):
        if self._report is None or self._selected_index is None:return
        if self._worker is not None and not self._worker._ui_completed:return
        if self._source_record is not None and not self._source_valid():
            self._status.setText('源项目已变化；请重新运行后保存。');return
        product=self._report.products[self._selected_index]
        filepath,_=QFileDialog.getSaveFileName(self,'保存独立 PCR 产物',
                         default_output_path(product.product_id+'.sgene',self._source_file),'SproutGene 项目 (*.sgene)')
        if not filepath:return
        if not Path(filepath).suffix:filepath+='.sgene'
        if Path(filepath).suffix.lower()!='.sgene':
            QMessageBox.warning(self,'请选择项目格式','完整来源与注释请保存为 .sgene');return
        parent_current=getattr(self.parent(),'_current_file',None)
        if any(path and Path(filepath).resolve()==Path(path).resolve() for path in (self._source_file,parent_current)):
            QMessageBox.warning(self,'请选择独立文件','PCR 产物不能覆盖当前模板项目。');return
        from sproutgene.ui.tool_windows import target_is_open
        if not self._source_valid() or target_is_open(self, filepath):
            self._status.setText("来源已变化或目标项目正在使用，请核对来源并选择独立文件。")
            return
        try:save_product(self._report,self._selected_index,filepath)
        except (ValueError,OSError) as exc:
            self._status.setText('产物保存失败：'+str(exc));return
        self._status.setText('已保存独立 PCR 产物；模板项目未修改。')
        if open_after:
            self._open_product_path=filepath;self._result=None;self.accept()

    def _on_backfill(self):
        if self._result is not None and self._source_valid():self.accept()

    def _open_gel(self, all_products):
        if self._report is None or not self._report.products or self._closing:
            return
        if self._worker is not None and not self._worker._ui_completed:
            return
        if self._source_record is not None and not self._source_valid():
            self._status.setText('源项目已变化；请重新运行后导入凝胶。')
            return
        indices = range(len(self._report.products)) if all_products else (self._selected_index,)
        if not all_products and self._selected_index is None:
            return
        lane = pcr_lane(self._report, indices, 'PCR 全部候选' if all_products else 'PCR 所选产物')
        from sproutgene.ui.tool_windows import auxiliary
        return auxiliary(self, ("pcr_gel", repr(lane)), lambda parent: GelDialog(parent, (lane,)))

    def _help(self):
        from sproutgene.ui.tool_windows import auxiliary
        return auxiliary(self, "help", lambda parent: HelpDialog(parent, topic="pcr"))

    def _defer_close(self,result=None):
        if self._worker is not None and not self._worker._ui_completed:
            self._closing=True;self._pending_done=result;self.cancel();self._refresh_actions();return True
        return False

    def done(self,result):
        if not self._defer_close(result):super().done(result)

    def reject(self):self.done(QDialog.DialogCode.Rejected)

    def closeEvent(self,event):
        if self._defer_close():event.ignore();return
        super().closeEvent(event)
