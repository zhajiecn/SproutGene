"""Explicit biological segment order, staged annotation effects and full sequence preview."""
import warnings
from Bio.Seq import Seq
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QFormLayout,QLabel,QComboBox,
    QListWidget,QSpinBox,QHBoxLayout,QPushButton,QPlainTextEdit,QDialogButtonBox)
from sproutgene.core.feature_segments import SegmentRow,rows_from_feature,merge_rows,edit_feature_segments


class FeatureSegmentsDialog(QDialog):
    def __init__(self,record,project,workspace,selected_index=0,parent=None):
        super().__init__(parent)
        self.record,self.project,self.workspace=record,project,workspace
        self.rows=[];self.staged_result=None;self._loaded_strand=None;self._loading=False
        self.setWindowTitle('编辑特征分段');self.resize(820,720)
        layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        self.feature_box=QComboBox()
        for i,f in enumerate(record.features):
            label=f.qualifiers.get('label') or f.qualifiers.get('gene') or [f.type]
            label=label[0] if isinstance(label,(list,tuple)) else label
            self.feature_box.addItem(f'#{i+1} {label} · {f.type}',i)
        self.strand=QComboBox()
        for label,value in [('正链（+）',1),('负链（−）',-1),('未指定（.）',None)]:self.strand.addItem(label,value)
        form.addRow('当前文档特征：',self.feature_box);form.addRow('链方向：',self.strand)
        layout.addWidget(QLabel('列表按生物学 5′→3′ 顺序；正链升序、负链降序，环状允许一次循环。\n'
            '起点大于终点表示环状跨原点。合并仅连接邻接分段，不填间隔。DNA 序列不改变。'))
        self.list=QListWidget();layout.addWidget(self.list,1)
        editor=QHBoxLayout();self.start=QSpinBox();self.end=QSpinBox()
        self.start.setRange(1,len(record));self.end.setRange(1,len(record))
        editor.addWidget(QLabel('起点（1-based）：'));editor.addWidget(self.start)
        editor.addWidget(QLabel('终点（含）：'));editor.addWidget(self.end);layout.addLayout(editor)
        bar=QHBoxLayout();layout.addLayout(bar)
        for title,slot in [('添加分段',self.add_row),('更新所选分段',self.update_row),('删除所选分段',self.delete_row),
            ('与下一分段合并',self.merge_next),('上移',lambda:self.move_row(-1)),('下移',lambda:self.move_row(1))]:
            button=QPushButton(title);button.clicked.connect(slot);bar.addWidget(button)
        self.message=QLabel();self.message.setWordWrap(True);layout.addWidget(self.message)
        self.preview=QPlainTextEdit();self.preview.setReadOnly(True);layout.addWidget(self.preview,2)
        self.buttons=QDialogButtonBox(QDialogButtonBox.StandardButton.Ok|QDialogButtonBox.StandardButton.Cancel)
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setText('应用分段编辑')
        self.buttons.accepted.connect(self.accept);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
        self.feature_box.currentIndexChanged.connect(self.load_feature)
        self.strand.currentIndexChanged.connect(self.strand_changed)
        self.list.currentRowChanged.connect(self.select_row)
        self.feature_box.setCurrentIndex(selected_index);self.load_feature()

    def load_feature(self,*args):
        self._loading=True
        feature=self.record.features[self.feature_box.currentData()]
        try:self.rows=rows_from_feature(feature)
        except ValueError:self.rows=[]
        strand=feature.location.strand if feature.location is not None else None
        self.strand.setCurrentIndex(max(0,self.strand.findData(strand)))
        self._loaded_strand=self.strand.currentData();self._loading=False
        self.rebuild_list(0)

    def rebuild_list(self,index):
        self.list.blockSignals(True);self.list.clear()
        for i,row in enumerate(self.rows):self.list.addItem(f'{i+1}. {row.start1}–{row.end1}'+('（跨原点）' if row.start1>row.end1 else ''))
        self.list.setCurrentRow(min(index,len(self.rows)-1));self.list.blockSignals(False)
        self.select_row(self.list.currentRow());self.message.clear();self.refresh_preview()

    def select_row(self,index):
        if 0<=index<len(self.rows):
            self.start.setValue(self.rows[index].start1);self.end.setValue(self.rows[index].end1)

    def add_row(self):
        self.rows.append(SegmentRow(self.start.value(),self.end.value()));self.rebuild_list(len(self.rows)-1)

    def update_row(self):
        i=self.list.currentRow()
        if 0<=i<len(self.rows):self.rows[i]=SegmentRow(self.start.value(),self.end.value());self.rebuild_list(i)

    def delete_row(self):
        i=self.list.currentRow()
        if len(self.rows)<=1:self.message.setText('至少保留一个分段；整条删除请使用删除特征。');return
        if 0<=i<len(self.rows):self.rows.pop(i);self.rebuild_list(i)

    def merge_next(self):
        i=self.list.currentRow()
        if not 0<=i<len(self.rows)-1:self.message.setText('请选择具有下一分段的行。');return
        try:merged=merge_rows(self.rows[i],self.rows[i+1],self.strand.currentData(),len(self.record),self.project.current.topology=='circular')
        except ValueError as exc:self.message.setText(str(exc));return
        self.rows[i:i+2]=[merged];self.rebuild_list(i)

    def move_row(self,direction):
        i=self.list.currentRow();j=i+direction
        if 0<=i<len(self.rows) and 0<=j<len(self.rows):
            self.rows[i],self.rows[j]=self.rows[j],self.rows[i];self.rebuild_list(j)

    def strand_changed(self,*args):
        if self._loading:return
        new=self.strand.currentData()
        if self._loaded_strand in (1,-1) and new in (1,-1) and new!=self._loaded_strand:self.rows.reverse()
        self._loaded_strand=new;self.rebuild_list(0)

    def refresh_preview(self):
        self.staged_result=None;valid=False
        index=self.feature_box.currentData()
        try:
            result=edit_feature_segments(self.record,self.project,self.workspace,index,self.rows,self.strand.currentData())
            old=self.record.features[index];new=result.record.features[index]
            seq=str(new.extract(result.record.seq))
            text=f'特征 #{index+1}；DNA {len(self.record)} bp；分子版本保持 {self.project.current.version_id}\n'
            text+=f'原位置：{old.location}\n新位置：{new.location}\n提取长度：{len(old)} → {len(new)} nt\n'
            text+='\n'.join(result.warnings or ('无变化；不建立撤销命令。',))
            text+='\n\n完整带链 DNA 提取预览（按列表顺序）：\n'+seq
            if new.type=='CDS':
                text+='\n\n诊断翻译（不认定有效 CDS；起始框需复核）：'
                try:
                    table=int((new.qualifiers.get('transl_table') or ['1'])[0])
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        for frame in range(3):text+=f'\n框 +{frame+1}: '+str(Seq(seq[frame:]).translate(table=table))
                except (ValueError,TypeError) as exc:text+='\n无法翻译：'+str(exc)
            self.staged_result=result;valid=result.changed
            self.preview.setPlainText(text)
        except Exception as exc:self.preview.setPlainText('不能应用：'+str(exc))
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(valid)
