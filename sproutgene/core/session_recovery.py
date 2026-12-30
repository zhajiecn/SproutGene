"""Local, atomic recovery checkpoints. The manifest commits only complete snapshots."""
from __future__ import annotations

import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from uuid import uuid4

import sproutgene
from sproutgene.core.document_session import DocumentSession, feature_signature


def checkpoint(root, sessions, active_id, *, load_document, for_exit=False, windows=None, active_window_id=None):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    entries, created = [], []
    try:
        for session in sessions:
            if session.editable_molecule:
                from . import molecule_project
                saved = session
                if for_exit and session.dirty:
                    if not session.path:
                        continue
                    try:
                        saved = molecule_project.load(session.path, required=True)
                    except Exception:
                        continue
                path = root / f"{uuid4()}.sgene"
                created.append(path)
                molecule_project.write(saved.preview, saved.view_state, path)
                entries.append(dict(id=session.session_id, path=session.path, snapshot=path.name,
                                    molecule=True, dirty=saved.dirty))
                continue
            if session.preview is not None:
                if session.path:
                    doc = session.preview
                    entries.append(dict(id=session.session_id,path=session.path,view=session.view_state,
                                        preview=dict(version=1,kind=doc.kind,index=doc.index,digest=doc.digest)))
                continue
            record, project, workspace = session.record, session.project, session.workspace
            dirty = session.dirty
            if for_exit and dirty:
                # A successful close preflight already authorized discard, or saved it.
                if not session.path:
                    continue
                try:
                    record, project, workspace = load_document(session.path)
                except Exception:
                    # Never resurrect explicitly discarded changes if the source is gone.
                    continue
                dirty = False
            filename = f"{uuid4()}.sgene"
            path = root / filename
            created.append(path)
            sproutgene.save(record, str(path), project=project, design_workspace=workspace)
            entries.append(dict(id=session.session_id, path=session.path, snapshot=filename,
                                dirty=dirty, selection=session.selection if record is session.record else None,
                                view=session.view_state))
        payload = dict(version=1, active_id=active_id, documents=entries)
        if windows is not None:
            surviving = {e['id'] for e in entries}
            payload.update(version=2, windows=[{**w, 'documents':[sid for sid in w['documents'] if sid in surviving]}
                                               for w in windows], active_window_id=active_window_id)
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=root,
                                prefix="manifest-", suffix=".tmp", delete=False) as handle:
            temp = Path(handle.name)
            try:
                json.dump(payload, handle, ensure_ascii=False)
                handle.flush()
                os.fsync(handle.fileno())
                os.replace(temp, root / "manifest.json")
            finally:
                temp.unlink(missing_ok=True)
    except Exception:
        for path in created:
            path.unlink(missing_ok=True)
        raise
    # Cleanup only our generated snapshots, after the new manifest is durable.
    keep = {path.name for path in created}
    for old in root.glob("*.sgene"):
        if old.name not in keep:
            old.unlink(missing_ok=True)
    return payload


def _restore_preview(entry):
    from sproutgene.core.molecule_type import Preview, READABLE, records
    meta, path, sid = entry["preview"], entry["path"], entry["id"]
    if (meta.get("version") != 1 or not isinstance(path,str) or not os.path.isabs(path)
            or not path.lower().endswith(READABLE) or not isinstance(sid,str) or not sid):
        raise ValueError("无效的只读文档记录")
    if not Path(path).is_file():
        raise ValueError(f"{path} 源文件不存在，已跳过")
    items, digest = records(path)
    index = meta["index"]
    if digest != meta["digest"]:
        raise ValueError(f"{path} 已变化，请重新打开")
    if type(index) is not int or not 0 <= index < len(items):
        raise ValueError("无效的记录序号")
    doc = Preview(items[index],meta["kind"],digest,index,"会话恢复")
    view = entry["view"]
    from .molecule_project import validate_view
    validate_view(doc, view)
    return DocumentSession(session_id=sid,path=path,preview=doc,view_state=view)


def restore(root, *, load_document):
    root = Path(root)
    try:
        data = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
        if data.get("version") not in (1,2) or not isinstance(data.get("documents"), list):
            raise ValueError("不支持的会话清单")
    except FileNotFoundError:
        return [], None, []
    except Exception as exc:
        return [], None, [f"会话清单读取失败：{exc}"]
    sessions, errors = [], []
    seen = set()
    for entry in data["documents"]:
        try:
            if "preview" in entry:
                session = _restore_preview(entry)
                if session.session_id in seen:
                    raise ValueError("文档 ID 重复")
                seen.add(session.session_id)
                sessions.append(session)
                continue
            filename = entry["snapshot"]
            if Path(filename).name != filename or not filename.endswith(".sgene"):
                raise ValueError("快照路径无效")
            snapshot = root / filename
            if snapshot.is_symlink():
                raise ValueError("快照不能是符号链接")
            if entry.get("molecule"):
                from . import molecule_project
                session = molecule_project.load(snapshot, required=True)
                sid, path = entry["id"], entry.get("path")
                if not isinstance(sid,str) or not sid or sid in seen or (path is not None and
                        (not isinstance(path,str) or not os.path.isabs(path) or not path.lower().endswith(".sgene"))):
                    raise ValueError("无效的独立项目记录")
                session.path = path
                session.session_id = sid
                session.recovered_dirty = bool(entry.get("dirty"))
                sessions.append(session)
                seen.add(sid)
                continue
            rec, project, workspace = load_document(str(snapshot))
            sid = str(entry["id"])
            if sid in seen:
                raise ValueError("会话 ID 重复")
            path = entry.get("path")
            if path is not None and not isinstance(path, str):
                raise ValueError("原项目路径无效")
            view = entry.get("view", {})
            if not isinstance(view, dict):
                raise ValueError("视图状态无效")
            selection = entry.get("selection")
            if selection is not None:
                start, end = selection
                if (rec is None or not isinstance(start, int) or not isinstance(end, int)
                        or not 0 <= start < end <= len(rec) + start):
                    raise ValueError("选区无效")
                selection = (start, end)
            session = DocumentSession(
                session_id=sid, path=path, record=rec, project=project,
                workspace=workspace, saved_workspace=workspace, fish_mode=rec is None,
                saved_sequence=str(rec.seq) if rec is not None else None,
                saved_features=feature_signature(rec.features) if rec is not None else None,
                saved_project=project,
                recovered_dirty=bool(entry.get("dirty")), selection=selection, view_state=view,
            )
            sessions.append(session)
            seen.add(sid)
        except Exception as exc:
            errors.append(f"文档恢复失败：{exc}")
    return sessions, data.get("active_id"), errors


def clear(root):
    root = Path(root)
    (root / "manifest.json").unlink(missing_ok=True)
    for path in root.glob("*.sgene"):
        path.unlink(missing_ok=True)


def restore_layout(root, sessions):
    """Restore ownership metadata, recovering readable documents after partial loss."""
    data = json.loads((Path(root)/'manifest.json').read_text(encoding='utf-8'))
    if data.get('version') == 1:
        return [], None, []
    available = {s.session_id for s in sessions}
    layout, errors, assigned, ids = [], [], set(), set()
    windows = data.get('windows')
    if not isinstance(windows,list):
        return [], None, ['窗口清单无效；可读文档恢复到当前窗口']
    for w in windows:
        try:
            wid, docs = w['id'], w['documents']
            if not isinstance(wid,str) or not wid or wid in ids or not isinstance(docs,list):
                raise ValueError('窗口身份/文档列表无效')
            if any(not isinstance(sid,str) for sid in docs) or len(set(docs))!=len(docs) or assigned.intersection(docs):
                raise ValueError('文档在多个窗口中重复归属')
            known={entry['id'] for entry in data.get('documents',[]) if isinstance(entry,dict) and 'id' in entry}
            if any(sid not in known for sid in docs):raise ValueError('窗口引用未登记文档')
            size=w.get('size',[1024,768])
            if (not isinstance(size,list) or len(size)!=2 or any(type(v) is not int or not 200<=v<=10000 for v in size)):
                raise ValueError('窗口大小无效')
            ids.add(wid);assigned.update(docs)
            layout.append({**w,'documents':[sid for sid in docs if sid in available], 'size':size})
        except Exception as exc:errors.append(f'窗口恢复失败：{exc}')
    leftovers=available-assigned
    if leftovers:
        errors.append('部分文档未匹配有效窗口，恢复到当前窗口')
        if not layout:layout.append(dict(id='recovery-fallback',documents=[],active_id=None,size=[1024,768]))
        layout[0]['documents'] += [s.session_id for s in sessions if s.session_id in leftovers]
    return layout, data.get('active_window_id'), errors
