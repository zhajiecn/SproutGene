"""Revision checked, locked, atomic local template CRUD; no document coupling.

Qt is imported lazily for its cross-platform file lock and application data path.
No in-memory cache silently supersedes a library changed by another window/process.
"""
from __future__ import annotations

from dataclasses import dataclass
from contextlib import contextmanager
import hashlib
import os
from pathlib import Path
import tempfile

from sproutgene.core.feature_templates import (
    FeatureTemplate, FeatureTemplateLibrary, MAX_FILE_BYTES, TemplateValidationError,
    decode_library, edit_template, encode_library,
)


class FeatureLibraryStorageError(OSError):
    pass


class FeatureLibraryConflictError(FeatureLibraryStorageError):
    pass


class FeatureLibraryLockedError(FeatureLibraryStorageError):
    pass


@dataclass(frozen=True)
class LibrarySnapshot:
    library: FeatureTemplateLibrary
    file_sha256: str | None

    def __post_init__(self):
        if not isinstance(self.library, FeatureTemplateLibrary):
            raise TemplateValidationError("库快照无效")
        if self.library.library_revision == 0:
            if self.file_sha256 is not None:
                raise TemplateValidationError("未建立的库不能有文件摘要")
        elif (not isinstance(self.file_sha256, str) or len(self.file_sha256) != 64
              or set(self.file_sha256) - set("0123456789abcdef")):
            raise TemplateValidationError("库快照需有文件 SHA-256")


def default_library_path():
    from PySide6.QtCore import QCoreApplication, QStandardPaths
    if (QCoreApplication.applicationName() == "SproutGene"
            and QCoreApplication.organizationName() == "SproutGene"):
        directory = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation)
    else:
        # CLI use must not change process-wide Qt names or use a pytest data directory.
        generic = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.GenericDataLocation)
        if not generic:
            raise FeatureLibraryStorageError("无法取得应用本地数据目录")
        directory = str(Path(generic) / "SproutGene" / "SproutGene")
    if not directory:
        raise FeatureLibraryStorageError("无法取得应用本地数据目录")
    return Path(directory) / "feature_templates" / "library.json"


class FeatureTemplateStore:
    def __init__(self, path=None):
        self.path = Path(default_library_path() if path is None else path).expanduser().resolve()
        self.backup_path = self.path.with_name(self.path.name + ".bak")
        self.lock_path = self.path.with_name(self.path.name + ".lock")

    def _read(self):
        try:
            with self.path.open("rb") as stream:
                raw = stream.read(MAX_FILE_BYTES + 1)
        except FileNotFoundError:
            return LibrarySnapshot(FeatureTemplateLibrary(), None), None
        except OSError as exc:
            raise FeatureLibraryStorageError(f"读取模板库失败：{exc}") from exc
        # Corruption/unknown versions deliberately propagate; never masquerade as empty.
        library = decode_library(raw)
        return LibrarySnapshot(library, hashlib.sha256(raw).hexdigest()), raw

    def load(self):
        return self._read()[0]

    @contextmanager
    def checked_snapshot(self, expected):
        """Hold the library lock across a caller's document commit; never write the library."""
        if not isinstance(expected, LibrarySnapshot):
            raise TemplateValidationError("需提供原始库快照")
        from PySide6.QtCore import QLockFile
        if not self.path.parent.is_dir():
            raise FeatureLibraryConflictError("模板库目录已变化，请重新加载")
        lock = QLockFile(str(self.lock_path))
        lock.setStaleLockTime(0)
        if not lock.tryLock(0):
            raise FeatureLibraryLockedError("模板库被锁定，请稍后重试")
        try:
            current = self.load()
            if current != expected:
                raise FeatureLibraryConflictError("模板库已变更，请重新匹配")
            yield current
        finally:
            lock.unlock()

    def _stage(self, content):
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(prefix=".feature-templates-", dir=self.path.parent,
                                             mode="wb", delete=False) as stream:
                temporary = Path(stream.name)
                stream.write(content)
                stream.flush()
                os.fsync(stream.fileno())
            return temporary
        except BaseException:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
            raise

    def _commit(self, expected, transform):
        if not isinstance(expected, LibrarySnapshot):
            raise TemplateValidationError("提交前必须提供加载时的完整库快照")
        from PySide6.QtCore import QLockFile
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            raise FeatureLibraryStorageError(f"建立模板库目录失败：{exc}") from exc
        lock = QLockFile(str(self.lock_path))
        lock.setStaleLockTime(0)  # No age-based removal of a live process's lock.
        if not lock.tryLock(0):
            raise FeatureLibraryLockedError(f"模板库被锁定或无法建立锁：{lock.error().name}")
        temporary = backup_temporary = None
        try:
            current, old_bytes = self._read()
            if (current.library.library_revision != expected.library.library_revision
                    or current.file_sha256 != expected.file_sha256 or current.library != expected.library):
                raise FeatureLibraryConflictError("模板库已变更，请重新加载后再提交")
            templates = transform(current.library)
            if templates == current.library.templates:
                return current
            updated = FeatureTemplateLibrary(templates, current.library.library_revision + 1)
            content = encode_library(updated)
            temporary = self._stage(content)
            if old_bytes is not None:
                # Prepare a last-good backup before the commit point. Any failure here
                # leaves the original library byte-for-byte intact.
                backup_temporary = self._stage(old_bytes)
                os.replace(backup_temporary, self.backup_path)
                backup_temporary = None
            os.replace(temporary, self.path)
            temporary = None
            # Do not report a post-commit error as though the revision were unchanged.
            return LibrarySnapshot(updated, hashlib.sha256(content).hexdigest())
        except (TemplateValidationError, FeatureLibraryStorageError):
            raise
        except OSError as exc:
            raise FeatureLibraryStorageError(f"保存模板库失败，原库未替换：{exc}") from exc
        finally:
            try:
                for item in (temporary, backup_temporary):
                    if item is not None:
                        item.unlink(missing_ok=True)
            finally:
                lock.unlock()

    def create(self, template, *, expected):
        if not isinstance(template, FeatureTemplate) or template.template_version != 1:
            raise TemplateValidationError("新建模板必须是版本 1 的合法模板")
        return self._commit(expected, lambda library: library.templates + (template,))

    def edit(self, template_id, *, expected, **changes):
        def transform(library):
            old = library.get(template_id)
            new = edit_template(old, **changes)
            return tuple(new if t.template_id == template_id else t for t in library.templates)
        return self._commit(expected, transform)

    def delete(self, template_id, *, expected):
        def transform(library):
            library.get(template_id)
            return tuple(t for t in library.templates if t.template_id != template_id)
        return self._commit(expected, transform)
