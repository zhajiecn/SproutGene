"""Immutable table rows preserve the original values behind formatted cells."""
import csv
import io
import math
from pathlib import Path
from typing import NamedTuple

from PySide6.QtCore import QIODevice, QSaveFile


CSV_HEADERS = ("编号", "正向引物", "反向引物", "产物长度(bp)", "正向Tm(°C)", "反向Tm(°C)",
               "正向GC(%)", "反向GC(%)", "评分")


class ResultRow(NamedTuple):
    number: int
    forward: str
    reverse: str
    size: int
    tm_f: float
    tm_r: float
    gc_f: float
    gc_r: float
    score: float

    @classmethod
    def from_result(cls, data, index):
        left, right, pair = (f"PRIMER_{side}_{index}_" for side in ("LEFT", "RIGHT", "PAIR"))
        return cls(index + 1, data[left + "SEQUENCE"], data[right + "SEQUENCE"],
                   data[pair + "PRODUCT_SIZE"], data[left + "TM"], data[right + "TM"],
                   data[left + "GC_PERCENT"], data[right + "GC_PERCENT"], data[pair + "PENALTY"])

    def cells(self):
        return (str(self.number), self.forward, self.reverse, f"{self.size} bp",
                f"{self.tm_f:.1f} / {self.tm_r:.1f}", f"{self.gc_f:.1f} / {self.gc_r:.1f}",
                f"{self.score:.1f}")


def clipboard_text(rows, *, headers=(), column=None):
    """Use complete values, independent of the viewport and column widths."""
    if column is not None:
        return "\n".join(row.cells()[column] for row in rows)
    lines = ["\t".join(headers)] if headers else []
    lines.extend("\t".join(row.cells()) for row in rows)
    return "\n".join(lines)


def csv_path(filename):
    path = Path(filename)
    return path if path.suffix.lower() == ".csv" else path.with_name(path.name + ".csv")


def write_csv(path, rows, *, extra_headers=(), extras=()):
    """Serialize and validate before opening the destination for atomic replacement."""
    if not rows:
        raise ValueError("没有可导出的结果")
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\r\n")
    writer.writerow(CSV_HEADERS + extra_headers)
    for index, row in enumerate(rows):
        if (not all(isinstance(v, str) and v for v in (row.forward, row.reverse))
                or not isinstance(row.size, int)
                or not all(math.isfinite(value) for value in row[4:])):
            raise ValueError(f"第 {row.number} 行数据不完整")
        writer.writerow(tuple(row) + (extras[index] if extra_headers else ()))
    data = stream.getvalue().encode("utf-8-sig")
    output = QSaveFile(str(path))
    if not output.open(QIODevice.OpenModeFlag.WriteOnly):
        raise OSError(output.errorString())
    if output.write(data) != len(data):
        error = output.errorString()
        output.cancelWriting()
        raise OSError(error or "文件写入不完整")
    if not output.commit():
        raise OSError(output.errorString())
