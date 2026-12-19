"""Real file locks/revisions and injected disk failures in isolated temp libraries."""
from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from PySide6.QtCore import QLockFile
import pytest

from sproutgene.core.feature_templates import (
    FeatureTemplateLibrary, TemplateValidationError, create_template, decode_library,
)
from sproutgene.core.feature_template_store import (
    FeatureTemplateStore, FeatureLibraryConflictError, FeatureLibraryLockedError,
    FeatureLibraryStorageError, LibrarySnapshot,
)


def _store(tmp_path):
    return FeatureTemplateStore(tmp_path / "independent-library" / "library.json")


def test_missing_library_load_has_no_filesystem_side_effect(tmp_path):
    store = _store(tmp_path)
    empty = store.load()
    assert empty == LibrarySnapshot(FeatureTemplateLibrary(), None)
    assert not store.path.parent.exists()


def test_default_path_uses_qt_location_without_global_name_changes(tmp_path, monkeypatch):
    from PySide6.QtCore import QCoreApplication, QStandardPaths
    from sproutgene.core.feature_template_store import default_library_path
    old_names = QCoreApplication.applicationName(), QCoreApplication.organizationName()
    monkeypatch.setattr(QStandardPaths, "writableLocation", lambda *_: str(tmp_path))
    path = default_library_path()
    assert path.name == "library.json" and path.parent.name == "feature_templates"
    assert path.is_relative_to(tmp_path) and not path.exists()
    assert (QCoreApplication.applicationName(), QCoreApplication.organizationName()) == old_names
    monkeypatch.setattr(QStandardPaths, "writableLocation", lambda *_: "")
    with pytest.raises(FeatureLibraryStorageError):
        default_library_path()


def test_valid_library_aggregate_encoding_size_limit(tmp_path):
    from sproutgene.core.feature_templates import encode_library
    # Each template is individually within its limit; the assembled file is not.
    template = create_template("base", "AC", qualifiers={"note": ["中" * 1000] * 20})
    templates = tuple(replace(template, template_id=f"5ca20b5e-79b3-4a8c-bcb3-{i:012d}",
                              name=f"name{i}", feature_type=f"type_{i}") for i in range(90))
    library = FeatureTemplateLibrary(templates, 1)
    with pytest.raises(TemplateValidationError, match="5 MiB"):
        encode_library(library)


def test_real_crud_revision_noop_and_last_good_backup(tmp_path):
    store = _store(tmp_path)
    template = create_template("甲", "AACCGT")
    created = store.create(template, expected=store.load())
    assert created.library.library_revision == 1 and created.library.templates == (template,)
    original = store.path.read_bytes()
    assert not store.backup_path.exists() and not store.lock_path.exists()
    assert store.edit(template.template_id, expected=created, name=" 甲 ") == created
    assert store.path.read_bytes() == original and not store.backup_path.exists()
    edited = store.edit(template.template_id, expected=created, name="乙")
    assert edited.library.library_revision == 2 and edited.library.templates[0].template_version == 2
    assert edited.library.templates[0].template_id == template.template_id
    assert store.backup_path.read_bytes() == original
    before_delete = store.path.read_bytes()
    deleted = store.delete(template.template_id, expected=edited)
    assert deleted.library.templates == () and deleted.library.library_revision == 3
    assert store.load() == deleted and store.backup_path.read_bytes() == before_delete
    assert not store.lock_path.exists() and list(store.path.parent.glob(".feature-templates-*")) == []
    # Earlier snapshots are independent, including qualifiers and old names.
    assert created.library.templates[0].name == "甲"


@pytest.mark.parametrize("mutation", ["new_revision", "same_revision_bytes", "file_removed", "first_creator"])
def test_stale_snapshot_conflict_including_same_revision_file_change(tmp_path, mutation):
    a, b = _store(tmp_path), _store(tmp_path)
    initial = a.load()
    first = a.create(create_template("a", "AACCGT"), expected=initial)
    if mutation == "new_revision":
        b.edit(first.library.templates[0].template_id, expected=b.load(), name="edited")
        stale = first
    elif mutation == "same_revision_bytes":
        a.path.write_bytes(a.path.read_bytes() + b" ")
        stale = first
    elif mutation == "file_removed":
        a.path.unlink()
        stale = first
    else:
        stale = initial
    before = a.path.read_bytes() if a.path.exists() else None
    with pytest.raises(FeatureLibraryConflictError):
        a.create(create_template("b", "TTGGCC"), expected=stale)
    assert (a.path.read_bytes() if a.path.exists() else None) == before
    assert not a.lock_path.exists()


@pytest.mark.parametrize("kind", ["id", "name", "content", "version", "missing_id"])
def test_invalid_crud_never_writes_library(tmp_path, kind):
    store = _store(tmp_path)
    template = create_template("甲", "AACCGT")
    snapshot = store.create(template, expected=store.load())
    before = store.path.read_bytes()
    with pytest.raises(TemplateValidationError):
        if kind == "id":
            store.create(replace(template, name="乙", sequence="TTGGCC",
                                 sequence_sha256=hashlib.sha256(b"TTGGCC").hexdigest()), expected=snapshot)
        elif kind == "name":
            store.create(create_template("甲", "TTGGCC"), expected=snapshot)
        elif kind == "content":
            store.create(create_template("乙", "AACCGT"), expected=snapshot)
        elif kind == "version":
            store.create(replace(template, template_version=2), expected=snapshot)
        else:
            store.delete("absent", expected=snapshot)
    assert store.path.read_bytes() == before and not store.backup_path.exists()
    assert not store.lock_path.exists()


@pytest.mark.parametrize("content", [b"broken", b'{"schema_version":9}', b" " * (5*1024*1024+1)],
                         ids=["broken", "future", "oversized"])
def test_corrupt_or_future_library_is_not_empty_or_overwritten(tmp_path, content):
    store = _store(tmp_path)
    empty = store.load()
    store.path.parent.mkdir(parents=True)
    store.path.write_bytes(content)
    with pytest.raises(TemplateValidationError):
        store.load()
    with pytest.raises(TemplateValidationError):
        store.create(create_template("甲", "AACCGT"), expected=empty)
    assert store.path.read_bytes() == content and not store.backup_path.exists()


def test_real_lock_blocks_second_store_and_releases_after_failure(tmp_path):
    store = _store(tmp_path)
    snapshot = store.create(create_template("甲", "AACCGT"), expected=store.load())
    lock = QLockFile(str(store.lock_path))
    assert lock.tryLock(0)
    before = store.path.read_bytes()
    try:
        with pytest.raises(FeatureLibraryLockedError):
            _store(tmp_path).delete(snapshot.library.templates[0].template_id, expected=snapshot)
        assert store.path.read_bytes() == before
    finally:
        lock.unlock()
    assert store.edit(snapshot.library.templates[0].template_id, expected=snapshot, name="乙").library.library_revision == 2


def test_real_cross_process_lock_and_revision_conflict(tmp_path):
    store = _store(tmp_path)
    old = store.create(create_template("a", "AACCGT"), expected=store.load())
    lock = QLockFile(str(store.lock_path))
    assert lock.tryLock(0)
    script = '''
import sys
from sproutgene.core.feature_template_store import FeatureTemplateStore, FeatureLibraryLockedError
from sproutgene.core.feature_templates import create_template
s=FeatureTemplateStore(sys.argv[1])
try:
    s.create(create_template("child", "TTGGCC"), expected=s.load())
except FeatureLibraryLockedError:
    print("locked")
else:
    raise RuntimeError("unexpected write")
'''
    try:
        child = subprocess.run([sys.executable, "-c", script, str(store.path)], capture_output=True,
                               text=True, timeout=10, cwd=Path(__file__).resolve().parents[1])
        assert child.returncode == 0, child.stderr
        assert child.stdout.strip() == "locked"
    finally:
        lock.unlock()
    script = '''
import sys
from sproutgene.core.feature_template_store import FeatureTemplateStore
from sproutgene.core.feature_templates import create_template
s=FeatureTemplateStore(sys.argv[1])
s.create(create_template("child", "TTGGCC"), expected=s.load())
'''
    child = subprocess.run([sys.executable, "-c", script, str(store.path)], capture_output=True,
                           text=True, timeout=10, cwd=Path(__file__).resolve().parents[1])
    assert child.returncode == 0, child.stderr
    with pytest.raises(FeatureLibraryConflictError):
        store.delete(old.library.templates[0].template_id, expected=old)
    assert store.load().library.library_revision == 2


def test_dead_process_lock_is_recovered_without_breaking_live_lock(tmp_path):
    store = _store(tmp_path)
    old = store.create(create_template("a", "AACCGT"), expected=store.load())
    script = '''
import os, sys
from PySide6.QtCore import QLockFile
lock=QLockFile(sys.argv[1])
if not lock.tryLock(0):
    os._exit(2)
os._exit(0)
'''
    child = subprocess.run([sys.executable, "-c", script, str(store.lock_path)], capture_output=True,
                           text=True, timeout=10)
    assert child.returncode == 0 and store.lock_path.exists()
    edited = store.edit(old.library.templates[0].template_id, expected=old, name="recovered")
    assert edited.library.library_revision == 2 and not store.lock_path.exists()


@pytest.mark.parametrize("failure", ["stage_write", "fsync", "backup_stage", "backup_replace", "main_replace"])
def test_disk_failures_preserve_original_bytes_revision_and_release_lock(tmp_path, monkeypatch, failure):
    import sproutgene.core.feature_template_store as module
    store = _store(tmp_path)
    initial = store.create(create_template("甲", "AACCGT"), expected=store.load())
    before = store.path.read_bytes()
    real_stage, real_replace = store._stage, module.os.replace
    calls = []
    def stage(content):
        calls.append(1)
        if failure == "stage_write" or (failure == "backup_stage" and len(calls) == 2):
            raise OSError("injected stage failure")
        return real_stage(content)
    def do_replace(source, target):
        if ((failure == "backup_replace" and Path(target) == store.backup_path)
                or (failure == "main_replace" and Path(target) == store.path)):
            raise OSError("injected replace failure")
        return real_replace(source, target)
    with monkeypatch.context() as m:
        m.setattr(store, "_stage", stage)
        m.setattr(module.os, "replace", do_replace)
        if failure == "fsync":
            m.setattr(module.os, "fsync", lambda *_: (_ for _ in ()).throw(OSError("injected fsync failure")))
        with pytest.raises(FeatureLibraryStorageError):
            store.edit(initial.library.templates[0].template_id, expected=initial, name="乙")
    assert store.path.read_bytes() == before and store.load() == initial
    assert not store.lock_path.exists() and list(store.path.parent.glob(".feature-templates-*")) == []
    assert store.edit(initial.library.templates[0].template_id, expected=initial, name="成功重试").library.library_revision == 2


def test_first_commit_failure_and_directory_failure_leave_no_valid_fake_library(tmp_path, monkeypatch):
    import sproutgene.core.feature_template_store as module
    store = _store(tmp_path)
    with monkeypatch.context() as m:
        m.setattr(module.os, "replace", lambda *_: (_ for _ in ()).throw(OSError("injected")))
        with pytest.raises(FeatureLibraryStorageError):
            store.create(create_template("a", "AC"), expected=store.load())
    assert not store.path.exists() and store.load().library.library_revision == 0
    blocked_parent = tmp_path / "file_not_directory"
    blocked_parent.write_text("keep")
    store = FeatureTemplateStore(blocked_parent / "library.json")
    with pytest.raises(FeatureLibraryStorageError):
        store.create(create_template("a", "AC"), expected=LibrarySnapshot(FeatureTemplateLibrary(), None))
    assert blocked_parent.read_text() == "keep"


def test_storage_does_not_depend_on_document_and_two_paths_do_not_share_state(tmp_path):
    a = FeatureTemplateStore(tmp_path / "A/library.json")
    b = FeatureTemplateStore(tmp_path / "B/library.json")
    saved = a.create(create_template("a", "AACCGT"), expected=a.load())
    assert b.load().library.templates == () and not b.path.parent.exists()
    assert a.load() == saved and decode_library(a.path.read_bytes()) == saved.library


def test_reopen_template_snapshot_remains_independent_after_edit_delete(tmp_path):
    store = _store(tmp_path)
    created = store.create(create_template("历史", "AACCGT", qualifiers={"note": ["版本1"]}), expected=store.load())
    old_json = json.dumps(created.library.templates[0].as_dict(), ensure_ascii=False)
    edited = store.edit(created.library.templates[0].template_id, expected=created, qualifiers={"note": ["版本2"]})
    store.delete(edited.library.templates[0].template_id, expected=edited)
    from sproutgene.core.feature_templates import FeatureTemplate
    restored = FeatureTemplate.from_dict(json.loads(old_json))
    assert restored == created.library.templates[0] and restored.template_version == 1
