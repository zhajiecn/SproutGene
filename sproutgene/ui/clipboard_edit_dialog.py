"""Staged DNA clipboard editing and independent-document previews."""
from PySide6.QtWidgets import (QDialog,QDialogButtonBox,QVBoxLayout,QFormLayout,QLabel,
                            QPlainTextEdit,QSpinBox,QComboBox,QLineEdit)
from sproutgene.core.clipboard_edit import parse_clipboard_dna
from sproutgene.core.project_model import EditOperation
from sproutgene.core.molecule_edit import edit_molecule
from sproutgene.core.selection_document import document_from_selection
from sproutgene.core.selection_copy import SequenceSelection


def _preview(result, heading):
    sequence = str(result.record.seq)
    return (heading+'\n'+'\n'.join(result.warnings or ('坐标迁移与序列校验通过。',))+
            '\n\n完整序列预览：\n'+sequence)


class ClipboardEditDialog(QDialog):
    def __init__(self,record,project,workspace,kind,selection,text='',parent=None):
        super().__init__(parent)
        self.record,self.project,self.workspace,self.kind,self.selection = record,project,workspace,kind,selection
        self.setWindowTitle({'cut':'剪切 DNA 选区','paste':'粘贴 DNA 序列','reverse_paste':'反向互补粘贴 DNA'}[kind])
        self.resize(650,540)
        layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        self.mode=QComboBox();self.mode.addItem('替换当前选区','replace');self.mode.addItem('在指定位置之前插入','insert')
        if selection is None:
            self.mode.model().item(0).setEnabled(False);self.mode.setCurrentIndex(1)
        self.position=QSpinBox();self.position.setRange(1,len(record) if project.current.topology=='circular' else len(record)+1)
        self.position.setValue(selection[0]+1 if selection else 1)
        self.sequence=QPlainTextEdit();self.sequence.setMaximumHeight(100)
        self.sequence.setPlainText(text);self.sequence.setPlaceholderText('A/C/G/T 或单条 FASTA；拒绝 RNA、IUPAC、数字和缺口')
        if kind=='cut':
            region=SequenceSelection(*selection,len(record),str(record.seq)).coordinate_preview if selection else '无选区'
            form.addRow('剪切选区（1-based，包含端点）：',QLabel(region))
            layout.addWidget(QLabel('复制正向 5′→3′序列并删除选区；不能剪切整个分子。\n取消不写剪贴板；撤销只恢复文档。'))
        else:
            form.addRow('写入方式：',self.mode);form.addRow('插入位置（1-based，碱基之前）：',self.position)
            layout.addWidget(QLabel('有选区默认替换。线性末尾用长度+1，环状首尾边界用 1。\n跨原点替换后，写入序列的第一个碱基成为新原点。'))
            layout.addWidget(QLabel('输入将反向互补后按 5′→3′写入。' if kind=='reverse_paste' else '输入按正向 5′→3′写入。'))
            layout.addWidget(self.sequence)
        self.preview=QPlainTextEdit();self.preview.setReadOnly(True);layout.addWidget(self.preview,1)
        self.buttons=QDialogButtonBox(QDialogButtonBox.StandardButton.Ok|QDialogButtonBox.StandardButton.Cancel)
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setText('应用剪切' if kind=='cut' else '应用粘贴')
        self.buttons.accepted.connect(self.accept);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
        self.mode.currentIndexChanged.connect(self.refresh_preview);self.position.valueChanged.connect(self.refresh_preview)
        self.sequence.textChanged.connect(self.refresh_preview);self.refresh_preview()

    def operation(self):
        if self.kind=='cut':
            if self.selection is None:raise ValueError('请先建立 DNA 选区')
            return EditOperation.delete(*self.selection,description='剪切 DNA 选区')
        sequence=parse_clipboard_dna(self.sequence.toPlainText(),reverse=self.kind=='reverse_paste')
        description='反向互补粘贴 DNA' if self.kind=='reverse_paste' else '粘贴 DNA'
        if self.mode.currentData()=='replace':
            if self.selection is None:raise ValueError('没有可替换的选区')
            return EditOperation.replace(*self.selection,sequence,description=description)
        return EditOperation.insert(self.position.value()-1,sequence,description=description)

    def refresh_preview(self):
        self.position.setEnabled(self.mode.currentData()=='insert')
        try:
            operation=self.operation();result=edit_molecule(self.record,self.project,self.workspace,operation)
            heading=f'长度：{len(self.record)} → {len(result.record)} bp\n版本：{self.project.current.version_id} → {result.project.current.version_id}\n'
            if operation.kind=='replace' and operation.end>len(self.record):heading+='跨原点替换：写入序列成为新原点。\n'
            if self.kind=='cut':heading+='成功后复制：'+''.join(str(self.record.seq)[a:b] for a,b in
                ((self.selection[0],min(self.selection[1],len(self.record))),)+(((0,self.selection[1]%len(self.record)),) if self.selection[1]>len(self.record) else ()))+'\n'
            self.preview.setPlainText(_preview(result,heading));valid=True
        except Exception as exc:
            self.preview.setPlainText('不能应用：'+str(exc));valid=False
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(valid)


class SelectionDocumentDialog(QDialog):
    def __init__(self,record,project,workspace,selection,source_file='',parent=None):
        super().__init__(parent)
        self.record,self.project,self.workspace,self.selection,self.source_file=record,project,workspace,selection,source_file
        self.result=None;self.setWindowTitle('从选区新建独立项目');self.resize(650,540)
        layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        self.name=QLineEdit(f'{record.name} 选区 {selection[0]+1}–{selection[1]}')
        self.direction=QComboBox();self.direction.addItem('正向 5′→3′',False);self.direction.addItem('反向互补 5′→3′',True)
        self.topology=QComboBox();self.topology.addItem('线性 DNA（默认）','linear');self.topology.addItem('保留完整环状拓扑','circular')
        self.topology.model().item(1).setEnabled(project.current.topology=='circular' and selection[1]-selection[0]==len(record))
        form.addRow('项目名称：',self.name);form.addRow('序列方向：',self.direction);form.addRow('产物拓扑：',self.topology)
        layout.addWidget(QLabel('新项目独立编辑和保存；源项目保持不变。\n部分注释裁切并失效；无法验证的设计对象保留历史来源并失效。'))
        self.preview=QPlainTextEdit();self.preview.setReadOnly(True);layout.addWidget(self.preview,1)
        self.buttons=QDialogButtonBox(QDialogButtonBox.StandardButton.Ok|QDialogButtonBox.StandardButton.Cancel)
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setText('新建独立项目')
        self.buttons.accepted.connect(self.accept);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
        self.name.textChanged.connect(self.refresh_preview);self.direction.currentIndexChanged.connect(self.refresh_preview)
        self.topology.currentIndexChanged.connect(self.refresh_preview);self.refresh_preview()

    def refresh_preview(self):
        try:
            self.result=document_from_selection(self.record,self.project,self.workspace,*self.selection,
                name=self.name.text(),reverse=self.direction.currentData(),topology=self.topology.currentData(),source_file=self.source_file)
            region=SequenceSelection(*self.selection,len(self.record),str(self.record.seq)).coordinate_preview
            self.preview.setPlainText(_preview(self.result,f'独立 DNA：{len(self.result.record)} bp；{self.topology.currentData()}\n'
                f'特征：{len(self.result.record.features)}；引物：{len(self.result.workspace.primers)}；FISH 靶标：{len(self.result.workspace.fish_targets)}\n'
                f'来源：{self.project.current.version_id}；选区 {region}；{self.direction.currentText()}'))
            valid=True
        except Exception as exc:
            self.result=None;self.preview.setPlainText('不能新建：'+str(exc));valid=False
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(valid)
