"""Schematic DNA gel: multiple provenance-preserving bands per lane."""
from __future__ import annotations

from dataclasses import replace
from math import log10
from pathlib import Path

from PySide6.QtCore import Qt, QRectF
from PySide6.QtGui import QColor, QFont, QImage, QPainter, QPen, QPixmap
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QPlainTextEdit, QPushButton,
    QDialogButtonBox, QScrollArea, QMessageBox, QGroupBox, QLineEdit,
    QListWidget, QInputDialog, QFileDialog, QSpinBox,
)

from sproutgene.core.gel_results import GelLane, manual_lane


LADDER = (10000, 5000, 3000, 2000, 1500, 1000, 700, 500, 300, 200, 100)


def band_group_label(bands) -> str:
    """Do not describe neighbouring unequal sizes as exact co-migrants."""
    sizes = [band.size_bp for band in bands]
    if not sizes:
        raise ValueError('条带分组不能为空')
    if len(set(sizes)) == 1:
        return f'{sizes[0]:,} bp' + (f' ×{len(sizes)}' if len(sizes) > 1 else '')
    return f'{min(sizes):,}–{max(sizes):,}×{len(sizes)}'


def render_gel(lanes: tuple[GelLane, ...], scale: int = 1) -> QImage:
    """Render a labelled log-length schematic; no fluorescence/yield prediction."""
    if not lanes:
        raise ValueError('请先添加至少一个泳道')
    if type(scale) is not int or not 1 <= scale <= 4:
        raise ValueError('导出分辨率必须为 1–4 倍')
    sizes = [band.size_bp for lane in lanes for band in lane.bands]
    maximum = max(max(sizes), LADDER[0])
    minimum = min(min(sizes), LADDER[-1])
    if maximum == minimum:
        maximum += 1
    top, bottom = 96, 562
    def ypos(size):
        return top + (log10(maximum) - log10(size)) / (log10(maximum) - log10(minimum)) * (bottom - top)
    width = max(650, 175 + 152 * len(lanes))
    image = QImage(width * scale, 660 * scale, QImage.Format.Format_RGB32)
    image.fill(QColor('#f8fafc'))
    painter = QPainter(image)
    painter.scale(scale, scale)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    try:
        painter.setPen(QColor('#243447'))
        font = QFont(); font.setPointSize(12); font.setBold(True)
        painter.setFont(font)
        painter.drawText(QRectF(16, 10, width - 32, 30), Qt.AlignmentFlag.AlignCenter, '虚拟凝胶 · 线性 DNA 长度示意')
        font.setPointSize(9); font.setBold(False); painter.setFont(font)
        painter.drawText(QRectF(16, 38, width - 32, 28), Qt.AlignmentFlag.AlignCenter,
                         '位置仅按 log10(bp) 排列；宽度/亮度不代表实验丰度')
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QColor('#16283b'))
        painter.drawRoundedRect(QRectF(62, 76, width - 88, 506), 8, 8)
        painter.setPen(QColor('#34495e'))
        painter.drawText(QRectF(20, 67, 40, 25), Qt.AlignmentFlag.AlignRight, 'Marker')
        for size in LADDER:
            y = ypos(size)
            if y < top - 1 or y > bottom + 1:
                continue
            painter.setPen(QPen(QColor('#a8d6ff'), 3))
            painter.drawLine(83, int(y), 115, int(y))
            painter.setPen(QColor('#34495e'))
            painter.drawText(QRectF(0, y - 9, 56, 18), Qt.AlignmentFlag.AlignRight, f'{size:,}')
        for index, lane in enumerate(lanes):
            x = 165 + index * 152
            painter.setPen(QColor('#d9e7f4'))
            painter.drawText(QRectF(x - 44, 67, 126, 25), Qt.AlignmentFlag.AlignCenter,
                             f'{index + 1}. {lane.label[:14]}')
            # Exact co-migrants and adjacent positions remain distinct in the
            # table, but one grouped mark is drawn when their centres collide.
            positions = sorted(((ypos(b.size_bp), b) for b in lane.bands), key=lambda item: item[0])
            groups = []
            for y, band in positions:
                if groups and y - groups[-1][-1][0] < 8:
                    groups[-1].append((y, band))
                else:
                    groups.append([(y, band)])
            last_label_y = -100.0
            for group in groups:
                y = sum(item[0] for item in group) / len(group)
                painter.setPen(QPen(QColor('#a2edff'), 5 if len(group) > 1 else 3,
                                    Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
                painter.drawLine(x - 31, int(y), x + 35, int(y))
                if y - last_label_y < 18:
                    # Marks remain on the gel; the side panel lists every band.
                    # Suppress text that would overlap another label.
                    continue
                painter.setPen(QColor('#ffffff'))
                label = band_group_label([band for _, band in group])
                painter.drawText(QRectF(x + 39, y - 11, 72, 22), Qt.AlignmentFlag.AlignLeft, label)
                last_label_y = y
        painter.setPen(QColor('#34495e'))
        painter.drawText(QRectF(15, 594, width - 30, 45), Qt.AlignmentFlag.AlignCenter,
                         '近邻/同长度条带合并标记；逐条来源、长度与计算条件请查看泳道明细。')
    finally:
        painter.end()
    return image


class GelDialog(QDialog):
    def __init__(self, parent=None, initial_lanes=()):
        super().__init__(parent)
        self.setWindowTitle('虚拟凝胶电泳')
        self.resize(960, 810)
        self._lanes: list[GelLane] = list(initial_lanes)
        self._image: QImage | None = None
        root = QVBoxLayout(self)
        notice = QLabel('每个泳道可含多个线性片段；本图仅示意长度位置，不预测迁移异常、产量或条带强度。未切环状 DNA 不可按长度可靠定位。')
        notice.setWordWrap(True); root.addWidget(notice)
        manual = QGroupBox('手动添加泳道')
        row = QHBoxLayout(manual)
        self._lane_name = QLineEdit(); self._lane_name.setPlaceholderText('泳道名称')
        self._lane_name.setAccessibleName('手动泳道名称')
        row.addWidget(self._lane_name, 1)
        self._fragment_input = QLineEdit(); self._fragment_input.setPlaceholderText('多个长度，如 100, 300, 500')
        self._fragment_input.setAccessibleName('手动片段长度')
        row.addWidget(self._fragment_input, 2)
        add = QPushButton('添加泳道'); add.clicked.connect(self._add_manual); row.addWidget(add)
        root.addWidget(manual)
        row = QHBoxLayout()
        self._lane_list = QListWidget(); self._lane_list.setMinimumWidth(250)
        self._lane_list.setAccessibleName('凝胶泳道列表')
        self._lane_list.currentRowChanged.connect(self._show_lane)
        row.addWidget(self._lane_list, 1)
        self._details = QPlainTextEdit(); self._details.setReadOnly(True)
        self._details.setAccessibleName('泳道条带来源与条件')
        row.addWidget(self._details, 2)
        root.addLayout(row, 1)
        row = QHBoxLayout()
        for title, callback in (('重命名', self._rename), ('移除', self._remove),
                                ('上移', lambda: self._move(-1)), ('下移', lambda: self._move(1))):
            button = QPushButton(title); button.clicked.connect(callback); row.addWidget(button)
        row.addStretch(); root.addLayout(row)
        self._gel_label = QLabel('添加泳道后生成凝胶')
        self._gel_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self._gel_label.setMinimumSize(650, 380)
        scroll = QScrollArea(); scroll.setWidget(self._gel_label); scroll.setWidgetResizable(True)
        root.addWidget(scroll, 3)
        row = QHBoxLayout()
        run = QPushButton('生成凝胶'); run.clicked.connect(self._run); row.addWidget(run)
        row.addWidget(QLabel('PNG 分辨率：'))
        self._scale = QSpinBox(); self._scale.setRange(1, 4); self._scale.setValue(2)
        self._scale.setSuffix('×'); row.addWidget(self._scale)
        self._export_button = QPushButton('导出 PNG…'); self._export_button.clicked.connect(self._export)
        self._export_button.setEnabled(False); row.addWidget(self._export_button)
        row.addStretch()
        close = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        close.rejected.connect(self.reject); row.addWidget(close)
        root.addLayout(row)
        self._refresh_lanes()
        if self._lanes:
            self._run()

    def add_lane(self, lane: GelLane):
        if not isinstance(lane, GelLane):
            raise TypeError('只接受已验证的 GelLane')
        self._lanes.append(lane)
        self._refresh_lanes(len(self._lanes)-1)
        self._image = None; self._export_button.setEnabled(False)

    def _refresh_lanes(self, selected=0):
        self._lane_list.clear()
        for index, lane in enumerate(self._lanes, 1):
            self._lane_list.addItem(f'{index}. {lane.label} · {len(lane.bands)} 片段')
        if self._lanes:
            self._lane_list.setCurrentRow(max(0, min(selected, len(self._lanes)-1)))
        else:
            self._details.clear()
        self._image = None; self._export_button.setEnabled(False)

    def _show_lane(self, index):
        if not 0 <= index < len(self._lanes):
            self._details.clear(); return
        lane = self._lanes[index]
        counts = {}
        for band in lane.bands:
            counts[band.size_bp] = counts.get(band.size_bp, 0) + 1
        lines = [f'{lane.label} · {len(lane.bands)} 个片段', lane.note]
        for number, band in enumerate(lane.bands, 1):
            lines += ['', f'{number}. {band.label} · {band.size_bp:,} bp',
                      f'来源：{band.source.kind} / {band.source.item_id}']
            if band.source.project_id or band.source.version_id:
                lines.append(f'项目/版本：{band.source.project_id or "—"} / {band.source.version_id or "—"}')
            if band.source.source_file:
                lines.append(f'文件：{band.source.source_file}')
            lines.extend(band.source.conditions)
            if counts[band.size_bp] > 1:
                lines.append(f'同长度共 {counts[band.size_bp]} 条，图中共迁移；来源仍分别保留。')
        self._details.setPlainText('\n'.join(lines))

    def _add_manual(self):
        name = self._lane_name.text().strip() or f'手动 {len(self._lanes)+1}'
        try:
            lane = manual_lane(name, self._fragment_input.text())
        except ValueError as exc:
            QMessageBox.warning(self, '无效输入', str(exc)); return
        self.add_lane(lane)
        self._fragment_input.clear()
        self._run()

    def _rename(self):
        index = self._lane_list.currentRow()
        if index < 0: return
        value, ok = QInputDialog.getText(self, '重命名泳道', '泳道名称：', text=self._lanes[index].label)
        if not ok: return
        if not value.strip():
            QMessageBox.warning(self, '无效名称', '泳道名称不能为空'); return
        self._lanes[index] = replace(self._lanes[index], label=value.strip())
        self._refresh_lanes(index); self._run()

    def _remove(self):
        index = self._lane_list.currentRow()
        if index < 0: return
        del self._lanes[index]
        self._refresh_lanes(index)
        if self._lanes: self._run()
        else: self._gel_label.setText('添加泳道后生成凝胶')

    def _move(self, delta):
        index = self._lane_list.currentRow(); target = index + delta
        if index < 0 or not 0 <= target < len(self._lanes): return
        self._lanes[index], self._lanes[target] = self._lanes[target], self._lanes[index]
        self._refresh_lanes(target); self._run()

    def _run(self):
        try:
            self._image = render_gel(tuple(self._lanes))
        except ValueError as exc:
            QMessageBox.information(self, '凝胶未生成', str(exc)); return
        pixmap = QPixmap.fromImage(self._image).scaledToHeight(
            340, Qt.TransformationMode.SmoothTransformation
        )
        self._gel_label.setPixmap(pixmap)
        self._gel_label.resize(pixmap.size())
        self._export_button.setEnabled(True)

    def _export(self):
        if not self._lanes:
            QMessageBox.warning(self, '无法导出', '没有泳道'); return
        path, _ = QFileDialog.getSaveFileName(self, '导出凝胶图', 'gel.png', 'PNG 图像 (*.png)')
        if not path: return
        if Path(path).suffix.lower() != '.png':
            path += '.png'
        try:
            image = render_gel(tuple(self._lanes), self._scale.value())
            if not image.save(path, 'PNG'):
                raise OSError('无法写入 PNG 文件')
        except (ValueError, OSError) as exc:
            QMessageBox.warning(self, '导出失败', str(exc))
