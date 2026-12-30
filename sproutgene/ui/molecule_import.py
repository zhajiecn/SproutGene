"""Document selection is transactional, including cancellation and type conflicts."""

from pathlib import Path

from PySide6.QtWidgets import QInputDialog

from sproutgene.core.molecule_type import LABELS, Preview, candidates, declared, records


def choose_document(owner, path, interactive=True, *, requested_kind=None):
    items, digest = records(path)
    index = 0
    if len(items) > 1:
        names = [f"{i + 1}. {r.id[:80]} ({len(r):,})" for i, r in enumerate(items)]
        chosen, ok = QInputDialog.getItem(
            owner, "选择记录", "仅浏览所选记录（只读）", names, 0, False
        )
        if not ok:
            return None
        index = names.index(chosen)
    record = items[index]
    options, conflict = candidates(record)
    hint = {".faa": "PROTEIN", ".frn": "RNA"}.get(Path(path).suffix.lower())
    kind = hint if hint in options else options[0]
    if requested_kind:
        if requested_kind not in options or conflict:
            raise ValueError(conflict or f"文件类型或序列与{LABELS[requested_kind]}不符，请用“打开文件”核对类型。")
        return Preview(record, requested_kind, digest, index, "指定类型"), len(items)
    # Non-interactive legacy DNA callers retain their original default.
    if conflict or (len(options) > 1 and (interactive or kind != "DNA")):
        labels = [LABELS[o] for o in options]
        message = f"{conflict}{record.id[:60]}  ·  {len(record):,} 个字符\n{record.seq[:42]}\n选择分子类型"
        answer, ok = QInputDialog.getItem(
            owner, "确认分子类型", message, labels, options.index(kind), False
        )
        if not ok:
            return None
        kind = options[labels.index(answer)]
    return Preview(
        record, kind, digest, index, "文件声明" if declared(record) == kind else "导入确认"
    ), len(items)
