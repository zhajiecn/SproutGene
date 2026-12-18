"""Current-document insertion/deletion with fully staged preview before accepting."""
from PySide6.QtWidgets import (QDialog,QDialogButtonBox,QFormLayout,QLabel,QPlainTextEdit,QSpinBox,QVBoxLayout)
from sproutgene.core.project_model import EditOperation
from sproutgene.core.molecule_edit import edit_molecule
from sproutgene.core.sequence_editing import normalize_dna


class LengthEditDialog(QDialog):
    def __init__(self,record,project,workspace,kind,selection,parent=None):
        super().__init__(parent)
        self.record,self.project,self.workspace,self.kind,self.selection=record,project,workspace,kind,selection
        self.setWindowTitle('插入 DNA 序列' if kind=='insert' else '删除选区 DNA')
        self.resize(600,480)
        layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        self.position=QSpinBox()
        circular=project.current.topology=='circular'
        self.position.setRange(1,len(record) if circular else len(record)+1)
        self.position.setValue(selection[0]+1 if selection else 1)
        self.sequence=QPlainTextEdit();self.sequence.setPlaceholderText('输入 A/T/C/G，可含空白或换行')
        if kind=='insert':
            form.addRow('在第几位碱基之前插入（1-based）：',self.position)
            layout.addWidget(QLabel('线性末尾用长度+1；环状首尾边界统一用 1。'))
            layout.addWidget(self.sequence)
        else:
            start,end=selection
            region=f'{start+1}–{end}' if end<=len(record) else f'{start+1}–{len(record)} + 1–{end%len(record)}'
            form.addRow('删除选区：',QLabel(f'{region}（{end-start} bp）'))
            layout.addWidget(QLabel('删除原点后，第一个保留碱基成为新原点；不允许删除整个分子。'))
        layout.addWidget(QLabel('仅修改当前文档。请核对受影响对象；应用后可撤销。'))
        self.preview=QPlainTextEdit();self.preview.setReadOnly(True);layout.addWidget(self.preview)
        self.buttons=QDialogButtonBox(QDialogButtonBox.StandardButton.Ok|QDialogButtonBox.StandardButton.Cancel)
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setText('应用编辑')
        self.buttons.accepted.connect(self.accept);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
        self.position.valueChanged.connect(self.refresh_preview);self.sequence.textChanged.connect(self.refresh_preview)
        self.refresh_preview()

    def operation(self):
        if self.kind=='insert':
            return EditOperation.insert(self.position.value()-1,normalize_dna(self.sequence.toPlainText()),'插入 DNA 序列')
        return EditOperation.delete(*self.selection,description='删除选区 DNA')

    def refresh_preview(self):
        try:
            op=self.operation();result=edit_molecule(self.record,self.project,self.workspace,op)
            old,new=len(self.record),len(result.record)
            text=f'长度：{old} → {new} bp（{new-old:+d}）\n版本：{self.project.current.version_id} → {result.project.current.version_id}\n'
            text+='\n'.join(result.warnings) or '坐标迁移与序列校验通过；历史分析将失效。'
            seq=str(result.record.seq)
            text+='\n\n新序列预览：\n'+(seq if len(seq)<=400 else seq[:200]+'…'+seq[-200:])
            self.preview.setPlainText(text);valid=True
        except Exception as exc:
            self.preview.setPlainText('不能应用：'+str(exc));valid=False
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(valid)
