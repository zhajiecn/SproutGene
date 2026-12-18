"""Full linear PCR product feature map, with one readable row per annotation."""
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QBrush, QPen, QPolygonF
from PySide6.QtCore import QPointF
from PySide6.QtWidgets import QGraphicsView, QGraphicsScene


class PCRProductMap(QGraphicsView):
    def __init__(self,parent=None,*,title="线性 PCR 产物"):
        self._title=title
        super().__init__(parent)
        self.setScene(QGraphicsScene(self))
        self.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        self.setAccessibleName(title+'完整注释图谱')
        self._record=None

    def set_record(self,record):
        self._record=record
        scene=self.scene();scene.clear()
        if record is None:
            return
        n=len(record.seq)
        left=210
        for feature in record.features:
            value=feature.qualifiers.get('label',feature.type)
            label=value[0] if isinstance(value,list) and value else str(value)
            left=max(left,min(340,self.fontMetrics().horizontalAdvance(f'{label[:22]} ({feature.type})')+16))
        width=max(220,self.viewport().width()-left-70)
        pen=QPen(self.palette().text().color())
        scene.addText(f'{self._title} · {n:,} bp · 每行一个完整注释').setDefaultTextColor(self.palette().text().color())
        scene.addLine(left,35,left+width,35,pen)
        for label,x in (("1",left),(f'{n:,}',left+width-45)):
            item=scene.addText(label);item.setPos(x,36);item.setDefaultTextColor(self.palette().text().color())
        for row,feature in enumerate(record.features):
            y=65+row*38
            value=feature.qualifiers.get('label',feature.type)
            label=value[0] if isinstance(value,list) and value else str(value)
            item=scene.addText(f'{label[:22]} ({feature.type})');item.setPos(0,y-8)
            item.setDefaultTextColor(self.palette().text().color())
            item.setToolTip(str(feature.qualifiers))
            color=QColor('#3d91c4' if feature.type=='primer_bind' else '#6aa968')
            for part in feature.location.parts:
                a=left+int(part.start)/n*width;b=left+int(part.end)/n*width
                scene.addRect(a,y,max(2,b-a),18,QPen(color.darker()),QBrush(color))
                tip=min(7,max(2,b-a));x=b if part.strand==1 else a
                if part.strand in (-1,1):
                    inward=x-tip if part.strand==1 else x+tip
                    scene.addPolygon(QPolygonF([QPointF(inward,y),QPointF(inward,y+18),QPointF(x,y+9)]),QPen(color.darker()),QBrush(color.darker()))
                item=scene.addText(f'{int(part.start)+1}–{int(part.end)}');item.setPos(a,y+12)
                item.setDefaultTextColor(self.palette().text().color())
        scene.setSceneRect(0,0,left+width+70,95+len(record.features)*38)

    def resizeEvent(self,event):
        super().resizeEvent(event)
        if self._record is not None:
            scroll=self.verticalScrollBar().value()
            self.set_record(self._record)
            self.verticalScrollBar().setValue(scroll)
