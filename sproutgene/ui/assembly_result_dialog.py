"""Complete ligation, Gibson and Golden Gate result workflow."""
from dataclasses import replace
import json
import re
from pathlib import Path
from sproutgene.ui.tool_windows import confirm_edit
from PySide6.QtCore import Qt,QThread,QTimer,Signal,Slot
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTextEdit,QPlainTextEdit,QPushButton,
    QComboBox,QSpinBox,QCheckBox,QListWidget,QListWidgetItem,QAbstractItemView,QDialogButtonBox,
    QLineEdit,QListView,QSplitter,QTabWidget,QStackedWidget,QFileDialog,QMessageBox)
from sproutgene.core.assembly_results import (AssemblyFragment,AssemblyParameters,manual_fragment,dna,
    simulate_assembly,product_document,save_product)
from sproutgene.core.assembly_job import run_isolated
from sproutgene.core.tasks import CancellationToken,TaskCancelled
from sproutgene.ui.history_panel import HistoryLogModel
from sproutgene.ui.pcr_product_map import PCRProductMap
from sproutgene.ui.plasmid_view import PlasmidView
from sproutgene.ui.help_center import HelpDialog,default_output_path


class AssemblyWorker(QThread):
    result_ready=Signal(object);failed=Signal(str);cancelled=Signal()
    def __init__(self,fragments,params,generation,parent):
        super().__init__(parent);self.fragments=fragments;self.params=params;self.generation=generation;self.token=CancellationToken();self._ui_completed=False
    def run(self):
        try:
            report=run_isolated(self.fragments,self.params,self.token) if self.params.mode in ('gibson','golden_gate') else simulate_assembly(self.fragments,self.params,self.token)
            self.token.raise_if_cancelled();self.result_ready.emit(report)
        except TaskCancelled:self.cancelled.emit()
        except Exception as exc:self.failed.emit(str(exc))
    def cancel(self):self.token.cancel()


class FragmentEndsDialog(QDialog):
    def __init__(self,fragment,parent=None):
        super().__init__(parent);self.fragment=fragment;self.setWindowTitle('片段末端与拓扑');root=QVBoxLayout(self)
        notice=QLabel('输入序列为顶链 5′→3′；突出序列按突出链自身的 5′→3′ 填写。编辑后作为手动片段，不沿用源注释。')
        notice.setWordWrap(True);root.addWidget(notice)
        self.name=QLineEdit(fragment.name);root.addWidget(self.name)
        self.topology=QComboBox();self.topology.addItems(['线性','环状（无外端）']);self.topology.setCurrentIndex(fragment.topology=='circular');root.addWidget(self.topology)
        self.types=[];self.tails=[]
        for side,end in (('左端',fragment.dseq().five_prime_end()),('右端',fragment.dseq().three_prime_end())):
            row=QHBoxLayout();row.addWidget(QLabel(side));combo=QComboBox();combo.addItems(['blunt',"5'","3'"]);combo.setCurrentText(end[0])
            tail=QLineEdit(end[1].upper());tail.setPlaceholderText('突出链 5′→3′ 序列');row.addWidget(combo);row.addWidget(tail);root.addLayout(row)
            self.types.append(combo);self.tails.append(tail)
        self.error=QLabel();root.addWidget(self.error)
        buttons=QDialogButtonBox(QDialogButtonBox.StandardButton.Ok|QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self._accept);buttons.rejected.connect(self.reject);root.addWidget(buttons)
    def _accept(self):
        try:
            self.fragment=manual_fragment(self.fragment.watson,name=self.name.text(),left_type=self.types[0].currentText(),left=self.tails[0].text(),
                         right_type=self.types[1].currentText(),right=self.tails[1].text(),topology='circular' if self.topology.currentIndex() else 'linear')
        except ValueError as exc:self.error.setText(str(exc));return
        self.accept()


class AssemblyResultDialog(QDialog):
    def __init__(self,parent=None,mode='gibson',fragment_sources=None):
        super().__init__(parent);self._mode=mode;self._fragment_sources=list(fragment_sources or [])
        self._imported={};self._overrides={};self._report=None;self._selected_index=None;self._worker=None
        self._generation=0;self._closing=False;self._pending_done=None;self._open_product_path=None
        self._source_valid=lambda:True
        titles={'gibson':'Gibson Assembly · 完整方案','ligation':'片段连接 · 完整方案','golden_gate':'Golden Gate Assembly · 完整方案'}
        self.setWindowTitle(titles[mode]);self.resize(1120,850)
        root=QVBoxLayout(self)
        note=QLabel(('每段空行分隔，输入完整双链分子的顶链 5′→3′ ATCG；可导入完整环状载体。完全酶切后每个输入仅选一个两端均来自所选 Type IIS 酶切点的片段；保留该酶位点的产物不交付。' if mode=='golden_gate' else '每段空行分隔，输入顶链 5′→3′ ATCG。手动输入默认线性平端；导入片段保留来源和真实末端。每段使用一次；最多 6 片段 / 50,000 bp。'))
        note.setWordWrap(True);root.addWidget(note)
        self._seq_input=QTextEdit();self._seq_input.setMaximumHeight(100);self._seq_input.setAccessibleName('组装片段顶链序列');root.addWidget(self._seq_input)
        row=QHBoxLayout();row.addWidget(QLabel('产物：'));self._topology=QComboBox();self._topology.addItem('环状','circular');self._topology.addItem('线性','linear');row.addWidget(self._topology)
        self._all_orders=QCheckBox('搜索全部顺序');self._all_orders.setChecked(True);row.addWidget(self._all_orders)
        self._reverse=QCheckBox('尝试反向片段');self._reverse.setChecked(True);row.addWidget(self._reverse)
        self._overlap_spin=QSpinBox();self._overlap_spin.setRange(10,50);self._overlap_spin.setValue(20);self._overlap_spin.setSuffix(' bp')
        if mode=='gibson':row.addWidget(QLabel('最短同源区：'));row.addWidget(self._overlap_spin)
        else:self._overlap_spin.hide()
        self._enzyme_combo=QComboBox();self._enzyme_combo.addItems(['BsaI','BbsI','BsmBI'])
        if mode=='golden_gate':row.addWidget(QLabel('Type IIS 酶：'));row.addWidget(self._enzyme_combo)
        else:self._enzyme_combo.hide()
        root.addLayout(row)
        row=QHBoxLayout();self._fragment_combo=QComboBox();self._fragment_combo.setMinimumWidth(350)
        self._fragment_combo.setAccessibleName('待组装片段')
        self._fragment_model=HistoryLogModel(self._fragment_combo);self._fragment_combo.setModel(self._fragment_model)
        row.addWidget(self._fragment_combo)
        self._ends_button=QPushButton('查看 / 编辑片段末端…');self._ends_button.clicked.connect(self._edit_ends);row.addWidget(self._ends_button)
        root.addLayout(row)
        self._source_list=QListWidget();self._source_list.setMaximumHeight(80);self._source_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        for i,source in enumerate(self._fragment_sources):
            item=QListWidgetItem(f"[{source.get('kind','片段')}] {source['label']}");item.setData(Qt.ItemDataRole.UserRole,i);self._source_list.addItem(item)
        root.addWidget(self._source_list)
        row=QHBoxLayout();self._append_source_btn=QPushButton('添加所选片段 → 输入区');self._append_source_btn.setEnabled(bool(self._fragment_sources))
        self._append_source_btn.clicked.connect(self._append_selected_sources);row.addWidget(self._append_source_btn)
        self._run_button=QPushButton('运行组装');self._run_button.clicked.connect(self._start);row.addWidget(self._run_button)
        self._cancel_button=QPushButton('取消计算');self._cancel_button.clicked.connect(self.cancel);row.addWidget(self._cancel_button)
        help_button=QPushButton('组装帮助');help_button.clicked.connect(self._help);row.addWidget(help_button);root.addLayout(row)
        self._status=QLabel('选择片段和产物拓扑后运行；只交付计算完成的全部方案。');self._status.setWordWrap(True);root.addWidget(self._status)
        split=QSplitter();self._products=QListView();self._products.setAccessibleName('全部组装方案');self._products.setMinimumWidth(280)
        self._model=HistoryLogModel(self);self._products.setModel(self._model);self._products.selectionModel().currentChanged.connect(self._select_product);split.addWidget(self._products)
        tabs=QTabWidget();self._result_view=QPlainTextEdit();self._result_view.setReadOnly(True);self._result_view.setAccessibleName('组装完整序列与来源')
        tabs.addTab(self._result_view,'完整序列与来源')
        self._map=QStackedWidget();self._linear_map=PCRProductMap(title='线性组装产物');self._circle_map=PlasmidView(expand_outer_labels=True)
        self._map.addWidget(self._linear_map);self._map.addWidget(self._circle_map);tabs.addTab(self._map,'完整产物图谱');split.addWidget(tabs)
        split.setStretchFactor(1,3);root.addWidget(split,1)
        row=QHBoxLayout();self._save_button=QPushButton('保存所选产物…');self._save_button.clicked.connect(lambda:self._save(False));row.addWidget(self._save_button)
        self._open_button=QPushButton('保存并打开独立项目…');self._open_button.clicked.connect(lambda:self._save(True));row.addWidget(self._open_button)
        buttons=QDialogButtonBox(QDialogButtonBox.StandardButton.Close);buttons.rejected.connect(self.reject);row.addWidget(buttons);root.addLayout(row)
        self._seq_input.textChanged.connect(self._input_changed)
        for widget in (self._topology,self._overlap_spin,self._enzyme_combo,self._all_orders,self._reverse):
            (widget.currentIndexChanged if isinstance(widget,QComboBox) else widget.valueChanged if isinstance(widget,QSpinBox) else widget.toggled).connect(self._invalidate)
        self._inputs=(self._seq_input,self._topology,self._all_orders,self._reverse,self._overlap_spin,self._enzyme_combo,self._append_source_btn,self._source_list,self._fragment_combo,self._ends_button)
        self._refresh_actions()

    def _blocks(self):return [dna(block) for block in re.split(r'\n\s*\n',self._seq_input.toPlainText().strip()) if block.strip()]
    def _fragments(self):
        fragments=[]
        for i,seq in enumerate(self._blocks()):
            if i in self._overrides and self._overrides[i][0]==seq:f=self._overrides[i][1]
            elif i in self._imported and self._imported[i][0]==seq:
                source=self._imported[i][1]
                if source.get('snapshot_error'):raise ValueError(source['snapshot_error'])
                f=AssemblyFragment(**source['snapshot']) if 'snapshot' in source else manual_fragment(seq,i+1,name=source['label'],topology=source.get('topology','linear'))
            else:f=manual_fragment(seq,i+1)
            fragments.append(replace(f,fragment_id=f'F{i+1}'))
        return fragments

    def _input_changed(self):
        # Once an edited import loses identity, restoring text does not reattach it.
        try:blocks=self._blocks()
        except ValueError:blocks=[]
        for mapping in (self._imported,self._overrides):
            for i in list(mapping):
                if i>=len(blocks) or mapping[i][0]!=blocks[i]:mapping.pop(i)
        current=self._fragment_combo.currentIndex()
        try:fragments=self._fragments()
        except ValueError:fragments=[]
        # Cocoa can query a removed combo child synchronously during clear().
        # Publish a complete snapshot via reset, keeping accessibility enabled.
        self._fragment_model.set_entries(f'{f.fragment_id} · {f.name} · {f.topology} · {len(f.sequence)} bp' for f in fragments)
        self._fragment_combo.setCurrentIndex(min(max(current,0),len(fragments)-1))
        self._invalidate()

    def _append_selected_sources(self):
        selected=self._source_list.selectedItems()
        if not selected:self._status.setText('请先选择至少一个来源片段。');return
        try:blocks=self._blocks()
        except ValueError as exc:self._status.setText(str(exc));return
        mappings=[]
        for item in selected:
            source=self._fragment_sources[item.data(Qt.ItemDataRole.UserRole)]
            try:seq=dna(source['sequence'])
            except ValueError as exc:self._status.setText(str(exc));return
            index=len(blocks);blocks.append(seq);mappings.append((index,seq,source))
        self._seq_input.setPlainText('\n\n'.join(blocks))
        for index,seq,source in mappings:self._imported[index]=(seq,source)
        self._input_changed()

    def _edit_ends(self):
        try:fragments=self._fragments();i=self._fragment_combo.currentIndex()
        except ValueError as exc:self._status.setText(str(exc));return
        if not 0<=i<len(fragments):return
        dialog=FragmentEndsDialog(fragments[i],self)
        try:
            if confirm_edit(dialog)==QDialog.DialogCode.Accepted:
                self._overrides[i]=(self._blocks()[i],dialog.fragment);self._imported.pop(i,None);self._input_changed()
        finally:dialog.deleteLater()

    def _request(self):
        if not self._source_valid() and self._imported:raise ValueError('源项目已变化，请重新导入片段')
        return self._fragments(),AssemblyParameters(self._mode,self._topology.currentData(),self._overlap_spin.value(),self._all_orders.isChecked(),self._reverse.isChecked(),enzyme_name=self._enzyme_combo.currentText())
    def _invalidate(self,*_):
        self._generation+=1
        if self._worker and not self._worker._ui_completed:self._worker.cancel()
        self._report=None;self._selected_index=None;self._model.set_entries(());self._result_view.clear();self._linear_map.set_record(None)
        self._circle_map.set_plasmid(0,[]);self._status.setText('输入或条件已变化，请重新运行。');self._refresh_actions()
    def _refresh_actions(self):
        running=self._worker is not None and not self._worker._ui_completed;valid=self._report is not None and self._selected_index is not None and not running and not self._closing
        self._save_button.setEnabled(valid);self._open_button.setEnabled(valid);self._run_button.setEnabled(not running and not self._closing);self._cancel_button.setEnabled(running)
        for control in self._inputs:control.setEnabled(not running and not self._closing)
        if not running:self._append_source_btn.setEnabled(bool(self._fragment_sources) and not self._closing);self._ends_button.setEnabled(self._fragment_combo.count()>0 and not self._closing)
    def _start(self):
        if self._worker and not self._worker._ui_completed:return
        self._invalidate()
        try:fragments,params=self._request()
        except ValueError as exc:self._status.setText('输入错误：'+str(exc));return
        if self._worker:self._worker.deleteLater()
        self._worker=AssemblyWorker(fragments,params,self._generation,self)
        self._worker.result_ready.connect(self._worker_result);self._worker.failed.connect(self._failed);self._worker.cancelled.connect(self._cancelled);self._worker.finished.connect(self._finished)
        self._status.setText('正在计算全部有效方案…');self._worker.start();self._refresh_actions()
    def _run(self):
        self._invalidate()
        try:
            fragments,params=self._request();self._apply_report(simulate_assembly(fragments,params))
        except ValueError as exc:self._status.setText('未完成：'+str(exc));self._result_view.setPlainText(self._status.text())
    @Slot(object)
    def _worker_result(self,report):
        if self.sender() is self._worker and not self._closing and not self._worker.token.is_cancelled and self._worker.generation==self._generation:self._apply_report(report)
    @Slot(str)
    def _failed(self,message):
        if self.sender() is self._worker and not self._closing:self._status.setText('未完成：'+message);self._result_view.setPlainText(self._status.text())
    @Slot()
    def _cancelled(self):
        if self.sender() is self._worker:
            self._status.setText('计算已取消，没有新的完整结果可保存。')
    @Slot()
    def _finished(self):
        worker = self.sender()
        if worker is not None and worker is self._worker:self._finalize_worker(worker)
    def _finalize_worker(self,worker):
        if worker is not self._worker:return
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda w=worker: self._finalize_worker(w))
            return
        worker._ui_completed = True
        self._refresh_actions()
        if self._closing:super().done(self._pending_done if self._pending_done is not None else QDialog.DialogCode.Rejected)
    def cancel(self):
        if self._worker and not self._worker._ui_completed:
            self._generation+=1;self._worker.cancel();self._report=None;self._selected_index=None;self._model.set_entries(());self._result_view.clear()
            self._linear_map.set_record(None);self._circle_map.set_plasmid(0,[]);self._status.setText('正在取消计算…');self._refresh_actions()
    def _apply_report(self,report):
        self._report=report;self._status.setText(report['message'])
        self._model.set_entries([f"{p['product_id']} · {len(p['sequence']):,} bp · {p['topology']}\n"+' → '.join(f"{r['fragment_id']}{'→' if r['direction']==1 else '←'}" for r in p['route']) for p in report['products']])
        if report['products']:self._products.setCurrentIndex(self._model.index(0))
        else:
            digest='\n'.join(f"{d['fragment_id']} · {d['name']}：识别/有效切点 {len(d['recognition_sites0'])}/{len(d['cut_coordinates'])}；方向/位置 {', '.join(('→' if s['direction']==1 else '←')+str(s['start0']+1) for s in d['recognition_sites']) or '无'}；完全酶切 {d['total_digest_pieces']} 段；可用切片 {len(d['eligible_piece_indices'])} 段；额外内部位点 {d['extra_internal_sites']}。" for d in report.get('digestion',()))
            self._result_view.setPlainText(report['message']+('\n'+digest if digest else ''))
        self._refresh_actions()
    def _select_product(self,index,previous=None):
        if self._report is None or not index.isValid() or not 0<=index.row()<len(self._report['products']):return
        self._selected_index=index.row();p=self._report['products'][index.row()];rec,_,_=product_document(self._report,index.row())
        params=self._report['parameters'];labels={f['fragment_id']:f['name'] for f in self._report['fragments']}
        def positions(parts):
            return ' / '.join(f"{q['start0']+1}–{q['end0']}" for q in parts) if parts else '自然末端'
        def end_label(end):
            return '平端' if end[0]=='blunt' else f"{end[0]} 突出端 {end[1].upper()}（突出链 5′→3′）"
        lines=[self._report['message'],f"{p['product_id']} · {'环状' if p['topology']=='circular' else '线性'} · {len(p['sequence']):,} bp · 方案 {index.row()+1}/{len(self._report['products'])}",
               f"搜索：{'全部顺序' if params['all_orders'] else '输入顺序'}；{'允许反向' if params['allow_reverse'] else '仅正向'}。"+
               (f"最短精确同源区 {params['min_overlap']} bp。" if self._mode=='gibson' else f"{params['enzyme_name']} 完全酶切；仅用两端酶切片段，产物不保留该酶识别位点。" if self._mode=='golden_gate' else '检查末端极性、长度与互补序列。'),
               '片段顺序与方向：']
        for route in p['route']:
            lines.append(f"{route['fragment_id']} · {labels[route['fragment_id']]} · {'正向 →' if route['direction']==1 else '反向 ←'}")
            if self._mode=='gibson':
                lines.append(f"  所用方向上的左同源区：{positions(route['left_overlap_location'])}；右同源区：{positions(route['right_overlap_location'])}；参与区域 {len(route['retained_sequence'])} bp。")
            elif self._mode=='golden_gate':
                lines.append(f"  完全酶切片段 #{route['cut_piece_index']+1}：{len(route['cut_piece_sequence'])} bp；顶链 {route['cut_piece_watson']}；底链 {route['cut_piece_crick']}；偏移 {route['cut_piece_ovhg']}。")
        if self._mode=='golden_gate':
            lines.append('Type IIS 来源审计（识别位点为来源分子 1-based 起点）：')
            for d in self._report['digestion']:
                lines.append(f"{d['fragment_id']}：{params['enzyme_name']} 位点 {', '.join(str(x+1) for x in d['recognition_sites0']) or '无'}；有效切点 {len(d['cut_coordinates'])}；完全酶切 {d['total_digest_pieces']} 段；可用切片 {len(d['eligible_piece_indices'])}；额外内部位点 {d['extra_internal_sites']}。")
                for site in d['recognition_sites']:
                    lines.append(f"  来源位点 {site['start0']+1}，{'正向 →' if site['direction']==1 else '反向 ←'} {site['recognition_sequence']}；顶/底链切口（0-based 碱基间边界）{site['top_cut0']}/{site['bottom_cut0']}；{'有效' if site['effective_cut'] else '末端不足，未形成有效切口'}。")
        lines.append('接点 / 同源区（坐标为所用方向上 1-based inclusive）：')
        for j,junction in enumerate(p['junctions'],1):
            lines.append(f"{j}. {junction['left']} → {junction['right']}")
            if self._mode=='gibson':
                lines.append(f"  左片段 {positions(junction['left_location'])} / 右片段 {positions(junction['right_location'])}；{len(junction['overlap_sequence'])} bp 同源：{junction['overlap_sequence']}")
            else:lines.append(f"  {end_label(junction['right_end'])} ↔ {end_label(junction['left_end'])}")
        kept=sum(a['status']=='preserved' for a in p['annotation_audit']);omitted=[a for a in p['annotation_audit'] if a['status']=='omitted']
        lines.append(f"注释：完整迁移 {kept} 项；片段中未完整保留或不可靠 {len(omitted)} 项。")
        reasons={'not_fully_preserved':'未在该片段/产物中完整保留，不裁切复制',
                 'unsupported_or_fuzzy_location':'位置含模糊边界或外部引用',
                 'unsupported_location_operator':'分段连接方式不受支持',
                 'coordinate_dependent_translation_qualifier':'特殊翻译限定依赖原坐标，需人工核对'}
        for a in omitted:lines.append(f"  {a['fragment_id']} 来源注释 {a['source_feature_index']+1}（{a['type']}）：{reasons.get(a['reason'],a['reason'])}")
        lines.extend(['\n完整产物序列（双链包络，5′→3′）：','\n'.join(p['sequence'][i:i+80] for i in range(0,len(p['sequence']),80)),
                      f"外端：左 {end_label(p['left_end'])}；右 {end_label(p['right_end'])}" if p['topology']=='linear' else '产物已闭环，无外部末端。'])
        for data in self._report['fragments']:
            f=AssemblyFragment(**data);source=json.loads(f.source_json)
            lines.extend([f"\n{f.fragment_id} · {f.name} · {'环状' if f.topology=='circular' else '线性'} · 完整片段 {len(f.sequence)} bp：{f.sequence}",
                          f'顶链 Watson 5′→3′：{f.watson}',f'底链 Crick 5′→3′：{f.crick}',
                          f'左 {end_label(f.dseq().five_prime_end())}；右 {end_label(f.dseq().three_prime_end())}',
                          f"来源：{source.get('file') or '手动输入'}；项目/版本：{source.get('project_id') or '无'} / {source.get('version_id') or '无'}"])
            if source.get('digest'):
                cut=source['digest'];lines.append(f"源序列包络起点 {cut['start0']+1}，沿正向 {cut['length']} bp；左酶 {cut['left_enzyme'] or '自然末端'} / 右酶 {cut['right_enzyme'] or '自然末端'}。")
        lines.extend([f"\n物理产物顶链：{p['watson']}\n物理产物底链：{p['crick']}",
                      '线性黏性末端的包络序列含突出碱基；端部并非全配对。结果不表示实验成功。'])
        self._result_view.setPlainText('\n'.join(lines))
        if p['topology']=='circular':self._circle_map.set_plasmid(len(rec),rec.features,name=rec.name,seq=str(rec.seq));self._map.setCurrentIndex(1)
        else:self._linear_map.set_record(rec);self._map.setCurrentIndex(0)
        self._refresh_actions()
    def _save(self,open_after):
        if self._report is None or self._selected_index is None or self._worker and not self._worker._ui_completed:return
        if self._imported and not self._source_valid():self._status.setText('源项目已变化，请重新运行后保存。');return
        source_file=getattr(self.parent(),'_current_file',None);p=self._report['products'][self._selected_index]
        path,_=QFileDialog.getSaveFileName(self,'保存独立组装产物',default_output_path(p['product_id']+'.sgene',source_file),'SproutGene 项目 (*.sgene)')
        if not path:return
        if not Path(path).suffix:path+='.sgene'
        if Path(path).suffix.lower()!='.sgene':self._status.setText('请使用 .sgene 保存完整来源与注释。');return
        if source_file and Path(path).resolve()==Path(source_file).resolve():self._status.setText('请选择独立文件，不能覆盖当前项目。');return
        from sproutgene.ui.tool_windows import target_is_open
        if not self._source_valid() or target_is_open(self, path):
            self._status.setText("来源已变化或目标项目正在使用，请核对来源并选择独立文件。")
            return
        try:save_product(self._report,self._selected_index,path)
        except (ValueError,OSError) as exc:self._status.setText('保存失败：'+str(exc));return
        self._status.setText('所选方案已保存为独立项目。')
        if open_after:self._open_product_path=path;self.accept()
    def _help(self):
        from sproutgene.ui.tool_windows import auxiliary
        return auxiliary(self, "help", lambda parent: HelpDialog(parent, topic="assembly"))

    def done(self,result):
        if self._worker and not self._worker._ui_completed:
            self._closing=True;self._pending_done=result;self.cancel();self._refresh_actions();return
        super().done(result)
    def reject(self):self.done(QDialog.DialogCode.Rejected)
    def closeEvent(self,event):
        if self._worker and not self._worker._ui_completed:self.done(QDialog.DialogCode.Rejected);event.ignore();return
        super().closeEvent(event)
