"""Per-document state. Qt widgets and executable undo commands are never serialized."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any
from uuid import uuid4

from sproutgene.core.commands import UndoStack
from sproutgene.core.design_workspace import DesignWorkspace


def feature_signature(features, *, ignore_color=False) -> tuple:
    def values(items):
        return tuple(str(x) for x in items) if isinstance(items, (list, tuple)) else (str(items),)
    return tuple((str(f.type), repr(f.location), tuple(sorted(
        (str(k), values(v)) for k, v in f.qualifiers.items()
        if not (ignore_color and k == "sg_color")))) for f in features)


def consensus_signature(record):
    """Track only the explicitly editable consensus evidence/workspace metadata."""
    import json
    if record is None:return None
    keys=('sproutgene_consensus_workspace','sproutgene_consensus')
    return json.dumps({k:record.annotations[k] for k in keys if k in record.annotations},
                      sort_keys=True,ensure_ascii=False,separators=(',',':'))


@dataclass
class DocumentSession:
    session_id: str = field(default_factory=lambda: str(uuid4()))
    owner: Any = field(default=None, repr=False, compare=False)
    path: str | None = None
    record: Any = None
    project: Any = None
    workspace: DesignWorkspace = field(default_factory=DesignWorkspace)
    saved_workspace: DesignWorkspace = field(default_factory=DesignWorkspace)
    fish_mode: bool = False
    saved_sequence: str | None = None
    saved_features: tuple | None = None
    saved_project: Any = None
    saved_consensus_signature: str | None = None
    undo_stack: UndoStack = field(default_factory=UndoStack)
    recovered_dirty: bool = False
    selection: tuple[int, int] | None = None
    selected_feature: Any = None
    view_state: dict = field(default_factory=dict)
    analysis_results: dict = field(default_factory=dict)
    search_result: Any = None
    search_index: int | None = None
    search_original_selection: Any = None
    search_user_changed_selection: bool = False
    history: list[str] = field(default_factory=list)
    extra_views: list = field(default_factory=list)
    # The DNA projection (record/project) stays empty for read-only documents.
    preview: Any = None
    cds_source: Any = None

    def __post_init__(self):
        if self.saved_sequence is not None and self.saved_consensus_signature is None:
            self.saved_consensus_signature=consensus_signature(self.record)

    @property
    def editable_molecule(self):
        return self.preview is not None and self.preview.editable

    @property
    def dirty(self) -> bool:
        if self.recovered_dirty:
            return True
        if self.editable_molecule:
            record = self.preview.record
            return (self.saved_sequence != str(record.seq)
                    or self.saved_features != feature_signature(record.features))
        if self.fish_mode:
            return self.workspace != self.saved_workspace
        if self.record is None or self.saved_sequence is None:
            return False
        return (str(self.record.seq) != self.saved_sequence
                or feature_signature(self.record.features) != self.saved_features
                or (self.saved_project is not None and self.project != self.saved_project)
                or self.workspace != self.saved_workspace
                or consensus_signature(self.record) != self.saved_consensus_signature)

    @property
    def has_document(self) -> bool:
        return self.record is not None or self.fish_mode or self.preview is not None


def session_attribute(name):
    """Compatibility projection for existing commands; always resolve the active owner."""
    return property(lambda window: getattr(window._active_session, name),
                    lambda window, value: setattr(window._active_session, name, value))


# Saved baselines, undo history and logs are not part of an editable snapshot.
_STATE_FIELDS = ('record','project','workspace','selection','selected_feature','view_state',
                 'analysis_results','search_result','search_index','search_original_selection',
                 'search_user_changed_selection')


def capture_state(session):
    from copy import deepcopy
    state = deepcopy({name: getattr(session,name) for name in _STATE_FIELDS})
    state['extra_views'] = list(session.extra_views)
    state['_record_ref'] = session.record
    state['_feature_refs'] = list(session.record.features) if session.record is not None else []
    return state


def clone_state(state):
    from copy import deepcopy
    cloned = deepcopy({name: value for name,value in state.items() if name not in ('extra_views','_record_ref','_feature_refs')})
    cloned['extra_views'] = list(state['extra_views'])
    cloned['_record_ref'] = state['_record_ref']
    cloned['_feature_refs'] = list(state['_feature_refs'])
    return cloned


def restore_object_identity(state):
    """Restore frozen values into original model objects used by view selections."""
    record = state['record']
    record_ref = state['_record_ref']
    if record is not None and record_ref is not None:
        selected_index = next((i for i, feature in enumerate(record.features)
                               if feature is state['selected_feature']), None)
        features = []
        for feature, feature_ref in zip(record.features, state['_feature_refs']):
            feature_ref.__dict__.clear()
            feature_ref.__dict__.update(feature.__dict__)
            features.append(feature_ref)
        record.features = features
        record_ref.__dict__.clear()
        record_ref.__dict__.update(record.__dict__)
        state['record'] = record_ref
        if selected_index is not None:
            state['selected_feature'] = features[selected_index]
    return {name: value for name, value in state.items() if not name.startswith('_')}


class DocumentStateCommand:
    """Live undo follows the document, never a widget/window captured at creation."""
    def __init__(self, session, description, before, after):
        self.session,self.description,self.before,self.after=session,description,before,after

    def _apply(self,state):
        owner = self.session.owner
        if owner is None:
            raise RuntimeError('撤销文档没有所属窗口')
        owner._apply_document_snapshot(self.session,clone_state(state))

    def redo(self):self._apply(self.after)
    def undo(self):self._apply(self.before)

    def retained_widgets(self):
        return [widget for state in (self.before,self.after) for widget,_ in state['extra_views']]
