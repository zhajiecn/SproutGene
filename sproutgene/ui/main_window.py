"""SproutGene 主窗口

Phase 1 Week 6: Qt 6 框架（当前使用 PySide6） + 文件 I/O + 序列视图 + 质粒图谱
"""
import os
import sys
from copy import deepcopy
from collections import Counter
from dataclasses import replace
from uuid import uuid4
from Bio.Seq import Seq

from PySide6.QtWidgets import (
    QDialog, QMainWindow, QMenu, QTextEdit, QFileDialog, QMessageBox, QPushButton,
    QTabWidget, QVBoxLayout, QHBoxLayout, QWidget, QLabel, QToolButton,
    QInputDialog, QTabBar, QToolBar, QSizePolicy, QApplication, QLineEdit, QPlainTextEdit,
)
from PySide6.QtGui import (
    QAction, QActionGroup, QCursor, QGuiApplication, QKeySequence,
    QDragEnterEvent, QDropEvent, QWindow,
)
from PySide6.QtCore import Qt, QTimer, QStandardPaths, QEvent, QMimeData, QThread, Slot

from sproutgene.ui.tool_windows import DocumentSource, present, confirm_edit
from sproutgene.ui.feature_table import FeatureBrowser, coordinates, direction, feature_name
from sproutgene.ui.document_display import clean_field, display_name
from sproutgene.ui.welcome import Welcome, recent_label
from sproutgene.ui.viewer_style import workspace_style
from sproutgene.ui.about_dialog import AboutDialog
from sproutgene.ui.help_center import HelpDialog, shortcut_inventory, copy_example, default_output_path
from sproutgene.ui.feedback_dialog import FeedbackDialog
from sproutgene.ui.sequence_editor import SequenceDisplayOptions, SequenceViewer
from sproutgene.ui.sequence_navigation import (
    SequenceOverview,
    SequenceSelectionInfoBar,
)
from sproutgene.ui.plasmid_view import (
    PlasmidDisplayOptions,
    PlasmidSelection,
    PlasmidView,
)
from sproutgene.ui.feature_dialog import CreateFeatureDialog, EditFeatureDialog, FeatureColorDialog, apply_color
from sproutgene.ui.feature_segments_dialog import FeatureSegmentsDialog
from sproutgene.ui.feature_library_dialog import FeatureLibraryDialog
from sproutgene.ui.feature_template_match_dialog import FeatureTemplateMatchDialog
from sproutgene.core.feature_template_store import FeatureTemplateStore
from sproutgene.core.feature_templates import template_from_feature, template_from_selection, sequence_digest
from sproutgene.core.feature_template_annotations import build_annotation_batch
from sproutgene.core.feature_segments import edit_feature_annotation
from sproutgene.ui.feature_visibility import feature_type_name, normalize_hidden_types
from sproutgene.ui.enzyme_panel import EnzymePanel
from sproutgene.ui.assembly_dialog import AssemblyDialog
from sproutgene.ui.pcr_dialog import PCRDialog
from sproutgene.ui.primer_dialog import PrimerDesignDialog
from sproutgene.ui.primer3_engine_dialog import Primer3EngineDialog
from sproutgene.ui.primer3_worker import Primer3Worker, gui_engine_config
from sproutgene.ui.gel_dialog import GelDialog
from sproutgene.core.gel_results import digest_lane
from sproutgene.ui.history_panel import HistoryPanel
from sproutgene.ui.alignment_dialog import AlignmentDialog
from sproutgene.ui.mafft_dialog import MafftDialog
from sproutgene.ui.llm_design_panel import LLMDesignDialog
from sproutgene.ui.selection_copy_dialog import CoordinateSelectionDialog, TranslationCopyDialog
from sproutgene.ui.map_export import export_map, export_snapshot
from sproutgene.ui.map_export_dialog import MapExportDialog
from sproutgene.core.selection_copy import selection_from_coordinates, dna_copy_text
from sproutgene.ui.sequence_edit_dialog import SequenceEditDialog
from sproutgene.ui.length_edit_dialog import LengthEditDialog
from sproutgene.ui.clipboard_edit_dialog import ClipboardEditDialog, SelectionDocumentDialog
from sproutgene.ui.tm_conditions_dialog import TmConditionsDialog
from sproutgene.ui.sequence_search_bar import SequenceSearchBar
from sproutgene.ui.fish_target_dialog import FishTargetDialog
from sproutgene.ui.fish_design_dialog import FishDesignDialog
from sproutgene.ui.design_objects_panel import DesignObjectsPanel, PrimerEditDialog
from sproutgene.core.commands import CallableCommand, UndoStack
from sproutgene.core.document_session import DocumentSession, feature_signature, session_attribute
from sproutgene.core import session_recovery
from sproutgene.core.design_workspace import (
    DesignWorkspace, FishTarget, PrimerEntity, ProbeDesignRun,
)
from sproutgene.core.fish_sources import (target_from_feature, target_from_selection,
                                          target_window_to_source, source_mapping_matches_sequence)
from sproutgene.core.project_model import EditOperation, SequenceProject
from sproutgene.core.molecule_transform import transform_molecule, map_selection
from sproutgene.core.sequence_editing import replace_sequence_segment
from sproutgene.core.molecule_edit import edit_molecule, map_edit_selection
from sproutgene.core.thermodynamics import TmConditions
from sproutgene.core.sequence_search import (
    SequenceSearchResult,
    SequenceSearchValidationError,
    search_dna_sequence,
)
from sproutgene.utils import settings
from sproutgene.core.save_control import SaveCancelled
import sproutgene
from sproutgene.core.molecule_type import LABELS, READABLE, declared


class MainWindow(QMainWindow):
    """SproutGene 主窗口"""

    _current_file = session_attribute("path")
    _record = session_attribute("record")
    _project_state = session_attribute("project")
    _design_workspace = session_attribute("workspace")
    _saved_design_workspace = session_attribute("saved_workspace")
    _fish_workspace_mode = session_attribute("fish_mode")
    _saved_sequence = session_attribute("saved_sequence")
    _saved_feature_signature = session_attribute("saved_features")
    _undo_stack = session_attribute("undo_stack")
    _selected_feature = session_attribute("selected_feature")
    _sequence_search_result = session_attribute("search_result")
    _sequence_search_index = session_attribute("search_index")
    _sequence_search_original_selection = session_attribute("search_original_selection")
    _sequence_search_user_changed_selection = session_attribute("search_user_changed_selection")

    def __init__(self, *, restore_session=False, recovery_root=None, window_group=None, feature_template_store=None):
        from sproutgene.platform.gui_gc import install_gui_gc
        install_gui_gc()
        super().__init__()
        from sproutgene.ui.window_group import WindowGroup
        self._window_group = window_group or WindowGroup()
        self._window_id = str(uuid4())
        self._tools = {}
        self._group_closing = False
        self._feature_template_store = feature_template_store or FeatureTemplateStore()
        self._feature_library_dialog = None
        self._feature_template_match_dialog = None
        self._consensus_dialog = None
        self._sessions = []
        self._active_session = DocumentSession()
        self._activation_generation = 0
        self._switching_session = False
        self._recovery_enabled = restore_session
        self._recovery_pending = restore_session
        self._restoring_session = False
        self._recovery_armed = False
        self._save_in_progress = False
        self._save_dialog = None
        self._recovery_root = recovery_root or os.path.join(
            QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation),
            "document_sessions")
        self._recovery_timer = QTimer(self)
        self._recovery_timer.setSingleShot(True)
        self._recovery_timer.setInterval(800)
        self._recovery_timer.timeout.connect(self._checkpoint_session)

        self.setWindowTitle(f"SproutGene v{sproutgene.__version__} — DNA、RNA 与蛋白质")
        self.resize(1024, 768)
        self.setAcceptDrops(True)

        self._last_feedback_error = "none"
        self._current_file: str | None = None
        self._file_menu: QMenu | None = None
        self._recent_menu: QMenu | None = None
        self._record: object = None  # SeqRecord
        # A4: 任何会改变 DNA 的编辑都先生成不可变项目版本，再把该版本投影到
        # SeqRecord 和所有视图。SeqRecord 继续承载 Biopython 特征元数据。
        self._project_state: SequenceProject | None = None
        self._design_workspace = DesignWorkspace()
        self._saved_design_workspace = DesignWorkspace()
        self._fish_workspace_mode = False
        self._fish_design_dialog = None
        self._saved_sequence: str | None = None
        self._saved_feature_signature = None
        self._theme_actions: dict[str, QAction] = {}
        self._system_theme_hints = None
        self._undo_stack = UndoStack()
        self._focus_reading = False
        self._focus_restore_visibility: dict[object, bool] = {}
        self._selected_feature = None
        self._hidden_feature_types = settings.get_hidden_feature_types()
        self._sequence_search_result: SequenceSearchResult | None = None
        self._sequence_search_index: int | None = None
        self._sequence_search_original_selection = None
        self._sequence_search_user_changed_selection = False
        self._applying_sequence_search_match = False

        self._setup_central_widget()
        self._setup_feature_type_menu()
        self._setup_menu_bar()
        self._setup_status_bar()
        self._refresh_recent_files_menu()
        self._apply_saved_theme()
        self._window_group.register(self)
        QGuiApplication.instance().focusWindowChanged.connect(self._on_focus_window)
        if restore_session:
            QTimer.singleShot(0, self._offer_session_restore)

    # ------------------------------------------------------------------
    # 中央组件
    # ------------------------------------------------------------------

    def _setup_central_widget(self):
        """三标签页：序列信息 + 序列视图 + 质粒图谱"""
        self._tab_widget = QTabWidget()
        self._tab_widget.setObjectName("views")
        self._tab_widget.tabBar().setObjectName("viewTabs")
        self._tab_widget.currentChanged.connect(self._on_tab_changed)

        # 标签 1: 序列信息
        self._info_view = QTextEdit()
        self._info_view.setReadOnly(True)
        font = self._info_view.font()
        font.setPointSize(12)
        self._info_view.setFont(font)
        self._feature_browser = FeatureBrowser(self._info_view)
        self._feature_browser.setObjectName("featureBrowser")
        self._feature_browser.locate.connect(self._locate_table_feature)
        table = self._feature_browser.table
        table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        table.customContextMenuRequested.connect(self._table_feature_menu)
        self._feature_browser.table.clicked.connect(self._preview_table_feature)
        self._tab_widget.addTab(self._feature_browser, "序列信息")

        # 标签 2: 序列视图
        seq_container = QWidget()
        seq_layout = QVBoxLayout()
        seq_layout.setContentsMargins(0, 0, 0, 0)
        seq_layout.setSpacing(0)

        # 序列文本（上方，SnapGene 风格）
        self._seq_view = SequenceViewer()
        self._seq_view.set_display_options(
            SequenceDisplayOptions.from_mapping(
                settings.get_sequence_display_options()
            )
        )
        self._seq_view.set_translation_frames(settings.get_sequence_translation_frames())
        self._seq_view.flanking_requested.connect(self._on_flanking)
        self._seq_view.region_selected.connect(self._on_track_region_selected)
        self._seq_view.feature_clicked.connect(self._on_track_feature_clicked)
        self._seq_view.edit_requested.connect(self._on_edit_sequence_requested)
        self._seq_view.create_feature_requested.connect(
            self._on_sequence_create_feature_requested
        )
        self._seq_view.fish_target_requested.connect(
            lambda _start, _end: self._on_fish_target_from_selection()
        )
        self._seq_view.fish_design_requested.connect(
            lambda _start, _end: self._on_fish_design_from_selection()
        )
        self._seq_view.feature_context_requested.connect(
            self._show_feature_context_menu
        )
        self._seq_view.cut_site_activated.connect(
            self._on_sequence_cut_site_activated
        )
        self._seq_view.selection_changed.connect(self._on_sequence_selection_changed)
        self._seq_view.selection_copy_requested.connect(self._copy_selection)
        self._seq_view.translation_copy_requested.connect(self._show_translation_copy)
        self._seq_view.viewport_changed.connect(self._on_sequence_viewport_changed)
        self._seq_view.sequence_reloaded.connect(self._on_sequence_data_reloaded)
        seq_layout.addWidget(self._seq_view, 1)

        self._sequence_search_bar = SequenceSearchBar()
        self._sequence_search_bar.help_requested.connect(lambda: self._show_help("search"))
        self._sequence_search_bar.search_requested.connect(
            self._on_sequence_search_requested
        )
        self._sequence_search_bar.previous_requested.connect(
            lambda: self._navigate_sequence_search(-1)
        )
        self._sequence_search_bar.next_requested.connect(
            lambda: self._navigate_sequence_search(1)
        )
        self._sequence_search_bar.fill_from_selection_requested.connect(
            self._fill_sequence_search_from_selection
        )
        self._sequence_search_bar.clear_requested.connect(
            self._clear_sequence_search
        )
        self._sequence_search_bar.close_requested.connect(
            self._close_sequence_search
        )
        self._sequence_search_bar.hide()
        self._sequence_search_bar._input.textChanged.connect(self._schedule_session_checkpoint)
        seq_layout.addWidget(self._sequence_search_bar)

        self._selection_info_bar = SequenceSelectionInfoBar(
            tm_conditions=settings.get_tm_conditions(),
            engine_config=gui_engine_config(),
            context_provider=self._design_context_token,
        )
        seq_layout.addWidget(self._selection_info_bar)
        self._sequence_overview = SequenceOverview()
        self._sequence_overview.navigate_requested.connect(self._seq_view.scroll_to_base)
        seq_layout.addWidget(self._sequence_overview)

        self._translation_label = QLabel()
        self._translation_label.setTextFormat(Qt.TextFormat.RichText)
        self._translation_label.setStyleSheet(
            "background: #fafafa; padding: 6px 8px; font-family: Courier New; "
            "font-size: 11px; color: #555; border-top: 1px solid #ddd;"
        )
        self._translation_label.setWordWrap(True)
        self._translation_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )
        self._translation_label.hide()
        self._show_legacy_translation_preview = False
        seq_layout.addWidget(self._translation_label)

        seq_container.setLayout(seq_layout)
        self._tab_widget.addTab(seq_container, "序列视图")

        # 标签 3: 质粒图谱。阶段 2 的显示菜单独立于后续的导航工具栏，
        # 只控制绘制层，不会修改记录或酶切计算。
        plasmid_container = QWidget()
        plasmid_layout = QVBoxLayout()
        plasmid_layout.setContentsMargins(4, 4, 4, 0)
        plasmid_layout.setSpacing(3)
        plasmid_controls = QHBoxLayout()
        plasmid_controls.setContentsMargins(0, 0, 0, 0)
        self._plasmid_view = PlasmidView()
        self._plasmid_view.feature_selected.connect(self._on_feature_selected)
        self._plasmid_view.cut_label_activated.connect(self._locate_map_cut)
        self._plasmid_view.region_selected.connect(self._on_plasmid_region_selected)
        self._plasmid_view.selection_context_requested.connect(
            self._show_plasmid_selection_menu
        )
        self._plasmid_view.feature_context_requested.connect(
            self._show_feature_context_menu
        )
        self._plasmid_view.display_stats_changed.connect(
            self._on_plasmid_display_stats_changed
        )
        self._plasmid_view.navigation_state_changed.connect(
            self._on_plasmid_navigation_state_changed
        )
        self._seq_view.selection_changed.connect(self._plasmid_view.show_region)
        self._plasmid_fit_button = QToolButton()
        self._plasmid_fit_button.setText("适配")
        self._plasmid_fit_button.setToolTip("适配窗口（重置平移、缩放和旋转）")
        self._plasmid_fit_button.clicked.connect(self._plasmid_view.fit_to_view)
        self._plasmid_zoom_out_button = QToolButton()
        self._plasmid_zoom_out_button.setText("−")
        self._plasmid_zoom_out_button.setToolTip("缩小")
        self._plasmid_zoom_out_button.clicked.connect(self._plasmid_view.zoomOut)
        self._plasmid_zoom_in_button = QToolButton()
        self._plasmid_zoom_in_button.setText("+")
        self._plasmid_zoom_in_button.setToolTip("放大")
        self._plasmid_zoom_in_button.clicked.connect(self._plasmid_view.zoomIn)
        self._plasmid_reset_rotation_button = QToolButton()
        self._plasmid_reset_rotation_button.setText("复位旋转")
        self._plasmid_reset_rotation_button.setToolTip("仅重置图谱旋转")
        self._plasmid_reset_rotation_button.clicked.connect(
            self._plasmid_view.reset_rotation
        )
        self._plasmid_select_button = QToolButton()
        self._plasmid_select_button.setText("选择")
        self._plasmid_select_button.setToolTip("选择工具：在环形骨架左键拖拽选区")
        self._plasmid_select_button.setCheckable(True)
        self._plasmid_select_button.setChecked(True)
        self._plasmid_select_button.clicked.connect(
            lambda: self._set_plasmid_navigation_mode("select")
        )
        self._plasmid_pan_button = QToolButton()
        self._plasmid_pan_button.setText("平移")
        self._plasmid_pan_button.setToolTip("平移工具：左键拖动浏览；空格可临时平移")
        self._plasmid_pan_button.setCheckable(True)
        self._plasmid_pan_button.clicked.connect(
            lambda: self._set_plasmid_navigation_mode("pan")
        )
        self._plasmid_display_button = QToolButton()
        self._plasmid_display_button.setText("显示")
        self._plasmid_display_button.setToolTip("控制图谱图层与酶切位点过滤")
        self._plasmid_display_button.setPopupMode(
            QToolButton.ToolButtonPopupMode.InstantPopup
        )
        self._plasmid_display_menu = QMenu(self)
        self._plasmid_display_button.setMenu(self._plasmid_display_menu)
        self._plasmid_display_status = QToolButton()
        self._plasmid_display_status.setText("显示设置将在打开序列后生效")
        self._plasmid_display_status.setAutoRaise(True)
        self._plasmid_display_status.setEnabled(False)
        self._plasmid_display_status.setToolTip("打开序列后显示当前图谱内容")
        self._plasmid_display_status.clicked.connect(
            self._restore_all_plasmid_display_layers
        )
        for button in (
                self._plasmid_fit_button, self._plasmid_zoom_out_button,
                self._plasmid_zoom_in_button, self._plasmid_reset_rotation_button,
                self._plasmid_select_button, self._plasmid_pan_button):
            plasmid_controls.addWidget(button)
        plasmid_controls.addWidget(self._plasmid_display_button)
        labels = QToolButton()
        labels.setText("标注")
        labels.setToolTip("按名称与位置查看外圈标注")
        labels.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self._label_menu = QMenu(labels)
        self._label_menu.aboutToShow.connect(
            lambda: self._plasmid_view.populate_labels(self._label_menu))
        labels.setMenu(self._label_menu)
        plasmid_controls.addWidget(labels)
        self._plasmid_export_button = QToolButton()
        self._plasmid_export_button.setText("导出…")
        self._plasmid_export_button.setToolTip("导出完整图谱为 SVG、PDF 或 PNG")
        self._plasmid_export_button.setEnabled(False)
        self._plasmid_export_button.clicked.connect(self._on_export_map)
        plasmid_controls.addWidget(self._plasmid_export_button)
        self._plasmid_navigation_status = QLabel("选择 | 缩放 100% | 旋转 0°")
        self._plasmid_navigation_status.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self._plasmid_display_status.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        plasmid_controls.addWidget(self._plasmid_navigation_status, 2)
        plasmid_controls.addWidget(self._plasmid_display_status, 1)
        controls = QWidget()
        controls.setObjectName("mapControls")
        controls.setLayout(plasmid_controls)
        for button in controls.findChildren(QToolButton):
            button.setAccessibleName(button.toolTip() or button.text())
        plasmid_layout.addWidget(controls)
        plasmid_layout.addWidget(self._plasmid_view, 1)
        plasmid_container.setLayout(plasmid_layout)
        self._tab_widget.addTab(plasmid_container, "质粒图谱")
        self._setup_plasmid_display_menu()
        self._plasmid_view.set_display_options(
            PlasmidDisplayOptions.from_mapping(settings.get_plasmid_display_options())
        )
        self._sync_plasmid_display_controls()

        self._tab_widget.setTabEnabled(1, False)
        self._tab_widget.setTabEnabled(2, False)
        central = QWidget()
        central.setObjectName("workspace")
        layout = QVBoxLayout(central)
        self._welcome = Welcome()
        self._welcome.open_recent.connect(self._open_recent)
        self._welcome.example.clicked.connect(lambda: self._on_help_example("dna"))
        self._tab_widget.hide()
        layout.addWidget(self._welcome, 1)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self._document_tabs = QTabBar()
        self._document_tabs.setObjectName("documentTabs")
        self._document_tabs.setDocumentMode(True)
        self._document_tabs.setExpanding(False)
        self._document_tabs.setTabsClosable(True)
        self._document_tabs.setMovable(True)
        self._document_tabs.setAccessibleName("打开的项目")
        self._document_tabs.currentChanged.connect(self._on_document_tab_changed)
        self._document_tabs.tabCloseRequested.connect(self._close_document)
        self._document_tabs.tabMoved.connect(self._on_document_tab_moved)
        self._document_tabs.hide()
        document_row = QHBoxLayout()
        document_row.setContentsMargins(0, 0, 8, 0)
        document_row.setSpacing(6)
        document_row.addWidget(self._document_tabs, 1)
        self._view_buttons = {}
        for kind in ("RNA", "PROTEIN"):
            label = LABELS[kind]
            button = QPushButton(self._welcome.views[kind].text())
            button.setToolTip(f"在独立标签中浏览{label}文件、粘贴序列或查看示例")
            menu = QMenu(button)
            menu.addAction(f"打开{label}文件…", lambda checked=False, k=kind: self._open_typed_file(k))
            menu.addAction(f"粘贴{label}序列…", lambda checked=False, k=kind: self._paste_preview(kind=k))
            menu.addAction(f"新建{label}…", lambda checked=False,k=kind:self._molecule_editor.new(k))
            if kind == "PROTEIN":
                menu.addAction("查看当前 CDS", lambda: self._cds_browser.open())
                menu.addAction("定位到蛋白质", lambda: self._cds_browser.from_selection())
            menu.addSeparator()
            menu.addAction(f"查看{label}示例", lambda checked=False, k=kind: self._show_molecule_example(k))
            button.setMenu(menu)
            button.hide()
            self._view_buttons[kind] = button
            document_row.addWidget(button)
            self._welcome.views[kind].setMenu(menu)
        layout.addLayout(document_row)
        layout.addWidget(self._tab_widget, 1)
        from .molecule_browser import MoleculeBrowser
        self._browser = MoleculeBrowser()
        from .cds_browser import CdsBrowser
        self._cds_browser = CdsBrowser(self)
        self._seq_view.protein_location_requested.connect(self._cds_browser.from_selection)
        self._browser.layout().insertWidget(1, self._cds_browser)
        from .molecule_editor import MoleculeEditor
        self._molecule_editor = MoleculeEditor(self)
        self._browser.layout().insertWidget(2, self._molecule_editor)
        self._browser.hide()
        self._browser.changed.connect(self._schedule_session_checkpoint)
        layout.addWidget(self._browser,1)
        self.setCentralWidget(central)

        self._setup_enzyme_panel()
        self._setup_history_panel()
        self._setup_design_objects_panel()
        self._history_panel.hide()
        self._workspace_bar = QToolBar("常用操作", self)
        self._workspace_bar.setObjectName("workspaceBar")
        self._workspace_bar.hide()
        self._workspace_bar.setMovable(False)
        self._workspace_bar.setFloatable(False)
        self._workspace_bar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.addToolBar(self._workspace_bar)

    def _setup_feature_type_menu(self):
        self._feature_type_menu = QMenu("特征类型显隐", self)
        self._feature_type_actions: dict[str, QAction] = {}
        self._feature_type_all_action = self._feature_type_menu.addAction("全选（显示全部类型）")
        self._feature_type_all_action.triggered.connect(
            lambda: self._set_all_feature_types_visible(True)
        )
        self._feature_type_none_action = self._feature_type_menu.addAction("全不选（隐藏当前全部类型）")
        self._feature_type_none_action.triggered.connect(
            lambda: self._set_all_feature_types_visible(False)
        )
        self._feature_type_menu.addSeparator()
        hint = self._feature_type_menu.addAction("同步两视图与概览 · 新类型默认显示")
        hint.setEnabled(False)
        self._feature_type_menu.addSeparator()
        # macOS 原生菜单不支持同一个 QMenu 挂在多个父菜单下。
        # 各入口使用独立菜单，共享 QAction 以同步勾选状态。
        self._feature_type_menus = [self._feature_type_menu]
        self._seq_view.set_hidden_feature_types(self._hidden_feature_types)
        self._plasmid_view.set_hidden_feature_types(self._hidden_feature_types)
        self._sequence_overview.set_hidden_feature_types(self._hidden_feature_types)
        self._add_feature_type_menu(self._plasmid_display_menu)
        self._refresh_feature_type_menu()

    def _add_feature_type_menu(self, parent_menu):
        menu = QMenu("特征类型显隐", self)
        menu.addActions(self._feature_type_menu.actions())
        menu.setEnabled(self._feature_type_menu.isEnabled())
        self._feature_type_menus.append(menu)
        parent_menu.addMenu(menu)
        return menu

    def _refresh_feature_type_menu(self):
        if not hasattr(self, "_feature_type_menu"):
            return
        counts = Counter(feature_type_name(f) for f in self._record.features) if self._record else Counter()
        for action in self._feature_type_actions.values():
            for menu in self._feature_type_menus:
                menu.removeAction(action)
            action.deleteLater()
        self._feature_type_actions = {}
        for name, count in sorted(counts.items(), key=lambda item: item[0].casefold()):
            action = QAction(f"{name}（{count}）", self._feature_type_menu, checkable=True)
            action.setChecked(name not in self._hidden_feature_types)
            action.setToolTip("仅改变显示；完整注释仍会保存到项目。")
            action.toggled.connect(
                lambda checked, type_name=name: self._on_feature_type_toggled(type_name, checked)
            )
            for menu in self._feature_type_menus:
                menu.addAction(action)
            self._feature_type_actions[name] = action
        for menu in self._feature_type_menus:
            menu.setEnabled(bool(counts))

    def _on_feature_type_toggled(self, name, checked):
        hidden = set(self._hidden_feature_types)
        if checked:
            hidden.discard(name)
            self._ensure_feature_layers_visible()
        else:
            hidden.add(name)
        self._set_hidden_feature_types(hidden)

    def _set_all_feature_types_visible(self, visible):
        hidden = set() if visible else set(self._hidden_feature_types) | set(self._feature_type_actions)
        if visible:
            self._ensure_feature_layers_visible()
        self._set_hidden_feature_types(hidden)

    def _ensure_feature_layers_visible(self):
        if not self._seq_view.display_options.show_features:
            self._on_sequence_display_option_changed("show_features", True)
        if not self._plasmid_view.display_options.show_features:
            self._on_plasmid_display_option_changed("show_features", True)

    def _set_hidden_feature_types(self, types):
        self._hidden_feature_types = normalize_hidden_types(types)
        self._seq_view.set_hidden_feature_types(self._hidden_feature_types)
        self._plasmid_view.set_hidden_feature_types(self._hidden_feature_types)
        self._sequence_overview.set_hidden_feature_types(self._hidden_feature_types)
        settings.set_hidden_feature_types(self._hidden_feature_types)
        if (self._selected_feature is not None
                and feature_type_name(self._selected_feature) in self._hidden_feature_types):
            self._set_selected_feature(None)
        for name, action in self._feature_type_actions.items():
            action.blockSignals(True)
            action.setChecked(name not in self._hidden_feature_types)
            action.blockSignals(False)
        if self._record:
            stats = self._seq_view.display_stats
            self._status_bar.showMessage(
                f"特征类型显隐：序列显示 {stats['feature_visible']}/{stats['feature_total']} 个特征；"
                "完整注释保留，显示偏好已记住"
            )

    def _setup_plasmid_display_menu(self):
        """建立图谱“显示”菜单；各项只重绘对应图层。"""
        self._plasmid_display_actions: dict[str, QAction] = {}
        toggles = (
            ("show_features", "显示特征"),
            ("show_cut_sites", "显示酶切位点"),
            ("show_coordinates", "显示坐标"),
            ("show_feature_labels", "显示特征标签"),
            ("show_enzyme_labels", "显示酶名"),
            ("show_short_feature_outer_labels", "显示短特征外置标签"),
        )
        for key, text in toggles:
            action = QAction(text, self, checkable=True)
            action.toggled.connect(
                lambda checked, option_key=key:
                self._on_plasmid_display_option_changed(option_key, checked)
            )
            self._plasmid_display_menu.addAction(action)
            self._plasmid_display_actions[key] = action

        self._plasmid_display_menu.addSeparator()
        filter_menu = self._plasmid_display_menu.addMenu("酶切位点过滤")
        self._plasmid_enzyme_filter_actions: dict[str, QAction] = {}
        filter_group = QActionGroup(self)
        filter_group.setExclusive(True)
        for mode, text in (
                ("all", "全部酶切位点"),
                ("unique", "仅唯一切点"),
                ("selected", "仅已选酶")):
            action = QAction(text, self, checkable=True)
            action.setActionGroup(filter_group)
            action.triggered.connect(
                lambda checked=False, filter_mode=mode:
                self._on_plasmid_enzyme_filter_changed(filter_mode)
            )
            filter_menu.addAction(action)
            self._plasmid_enzyme_filter_actions[mode] = action

    def _on_plasmid_display_option_changed(self, key: str, checked: bool):
        values = self._plasmid_view.display_options.as_dict()
        values[key] = checked
        self._plasmid_view.set_display_options(values)
        settings.set_plasmid_display_options(values)
        self._sync_plasmid_display_controls()

    def _on_plasmid_enzyme_filter_changed(self, mode: str):
        values = self._plasmid_view.display_options.as_dict()
        values["enzyme_filter"] = mode
        self._plasmid_view.set_display_options(values)
        settings.set_plasmid_display_options(values)
        self._sync_plasmid_display_controls()

    def _sync_plasmid_display_controls(self):
        options = self._plasmid_view.display_options
        for key, action in self._plasmid_display_actions.items():
            action.blockSignals(True)
            action.setChecked(getattr(options, key))
            action.blockSignals(False)
        for mode, action in self._plasmid_enzyme_filter_actions.items():
            action.blockSignals(True)
            action.setChecked(options.enzyme_filter == mode)
            action.blockSignals(False)

    def _on_plasmid_display_stats_changed(self, stats: dict):
        """显示当前可见项目和隐藏数量，避免筛选状态没有反馈。"""
        visible = (
            f"显示 {stats['feature_visible']}/{stats['feature_total']} 个特征，"
            f"{stats['cut_site_visible']}/{stats['cut_site_total']} 个酶切位点"
        )
        hidden = []
        feature_hidden = stats["feature_total"] - stats["feature_visible"]
        cut_hidden = stats["cut_site_total"] - stats["cut_site_visible"]
        if feature_hidden:
            hidden.append(f"{feature_hidden} 个特征")
        if cut_hidden:
            hidden.append(f"{cut_hidden} 个酶切位点")
        if stats["feature_labels_hidden"]:
            hidden.append(f"{stats['feature_labels_hidden']} 个特征标签")
        if stats["enzyme_labels_hidden"]:
            hidden.append(f"{stats['enzyme_labels_hidden']} 个酶名")
        suffix = f"；已隐藏 {'、'.join(hidden)}" if hidden else ""
        self._plasmid_display_status.setText(visible + suffix)
        self._plasmid_display_status.setEnabled(bool(hidden))
        self._plasmid_display_status.setToolTip(
            ("点击恢复全部显示；" if hidden else "")
            + f"酶切位点过滤：{stats['enzyme_filter']}；" + visible + suffix
        )

    def _restore_all_plasmid_display_layers(self):
        """点击隐藏数量提示后恢复图层与全部酶切位点。"""
        options = PlasmidDisplayOptions()
        self._plasmid_view.set_display_options(options)
        settings.set_plasmid_display_options(options.as_dict())
        self._sync_plasmid_display_controls()
        self._set_hidden_feature_types(set())

    def _setup_sequence_display_menu(self, view_menu: QMenu):
        """建立线性序列的显示菜单；状态仅写入用户偏好。"""
        self._sequence_display_menu = view_menu.addMenu("序列视图显示")
        self._add_feature_type_menu(self._sequence_display_menu)
        self._sequence_display_actions: dict[str, QAction] = {}
        toggles = (
            ("show_features", "显示特征"),
            ("show_feature_labels", "显示特征标签"),
            ("show_cut_sites", "显示酶切位点"),
            ("show_enzyme_labels", "显示酶名"),
            ("show_coordinates", "显示坐标"),
            ("show_complement", "显示互补链"),
            ("show_short_feature_outer_labels", "显示短特征外置标签"),
        )
        for key, text in toggles:
            action = QAction(text, self, checkable=True)
            action.toggled.connect(
                lambda checked, option_key=key:
                self._on_sequence_display_option_changed(option_key, checked)
            )
            self._sequence_display_menu.addAction(action)
            self._sequence_display_actions[key] = action

        self._sequence_display_menu.addSeparator()
        filter_menu = self._sequence_display_menu.addMenu("酶切位点过滤")
        self._sequence_enzyme_filter_actions: dict[str, QAction] = {}
        filter_group = QActionGroup(self)
        filter_group.setExclusive(True)
        for mode, text in (
                ("all", "全部酶切位点"),
                ("unique", "仅唯一切点"),
                ("selected", "仅已选酶")):
            action = QAction(text, self, checkable=True)
            action.setActionGroup(filter_group)
            action.triggered.connect(
                lambda checked=False, filter_mode=mode:
                self._on_sequence_enzyme_filter_changed(filter_mode)
            )
            filter_menu.addAction(action)
            self._sequence_enzyme_filter_actions[mode] = action

        cut_site_style_menu = self._sequence_display_menu.addMenu("酶切位点样式")
        self._sequence_cut_site_style_actions: dict[str, QAction] = {}
        cut_site_style_group = QActionGroup(self)
        cut_site_style_group.setExclusive(True)
        for style, text in (
                ("adaptive", "自适应（聚合高密度切点）"),
                ("expanded", "展开（显示每个切点）"),
                ("cut_only", "仅切点（隐藏识别范围）")):
            action = QAction(text, self, checkable=True)
            action.setActionGroup(cut_site_style_group)
            action.triggered.connect(
                lambda checked=False, selected_style=style:
                self._on_sequence_cut_site_style_changed(selected_style)
            )
            cut_site_style_menu.addAction(action)
            self._sequence_cut_site_style_actions[style] = action

        self._sequence_display_menu.addSeparator()
        frame_menu = self._sequence_display_menu.addMenu("CDS 阅读框翻译")
        self._translation_frame_actions: dict[str, QAction] = {}
        for frame in ("+1", "+2", "+3", "-1", "-2", "-3"):
            action = QAction(frame, self, checkable=True)
            action.toggled.connect(
                lambda checked, selected_frame=frame:
                self._on_translation_frame_changed(selected_frame, checked)
            )
            frame_menu.addAction(action)
            self._translation_frame_actions[frame] = action
        self._sync_sequence_display_controls()

    def _on_sequence_display_option_changed(self, key: str, checked: bool):
        values = self._seq_view.display_options.as_dict()
        values[key] = checked
        self._seq_view.set_display_options(values)
        settings.set_sequence_display_options(values)
        self._sync_sequence_display_controls()

    def _on_sequence_enzyme_filter_changed(self, mode: str):
        values = self._seq_view.display_options.as_dict()
        values["enzyme_filter"] = mode
        self._seq_view.set_display_options(values)
        settings.set_sequence_display_options(values)
        self._sync_sequence_display_controls()

    def _on_sequence_cut_site_style_changed(self, style: str):
        values = self._seq_view.display_options.as_dict()
        values["cut_site_style"] = style
        self._seq_view.set_display_options(values)
        settings.set_sequence_display_options(values)
        self._sync_sequence_display_controls()

    def _on_translation_frame_changed(self, frame: str, checked: bool):
        frames = set(self._seq_view.enabled_translation_frames)
        if checked:
            frames.add(frame)
        else:
            frames.discard(frame)
        self._seq_view.set_translation_frames(frames)
        settings.set_sequence_translation_frames(frames)
        self._sync_sequence_display_controls()

    def _on_tm_conditions(self):
        def create():
            dialog = TmConditionsDialog(settings.get_tm_conditions(), self)
            dialog.help_requested.connect(lambda: self._show_help("tm", parent=dialog))
            dialog.accepted.connect(lambda: self._apply_tm_conditions(dialog.conditions()))
            return dialog
        return present(self, "tm_conditions", create)

    def _apply_tm_conditions(self, conditions: TmConditions):
        """持久化条件并让当前选区立即按同一条件重新计算。"""
        settings.set_tm_conditions(conditions)
        for window in self._window_group.windows:
            window._selection_info_bar.set_tm_conditions(conditions)
        self._status_bar.showMessage("已更新选区 Tm 计算条件")

    def _sync_sequence_display_controls(self):
        options = self._seq_view.display_options
        for key, action in self._sequence_display_actions.items():
            action.blockSignals(True)
            action.setChecked(getattr(options, key))
            action.blockSignals(False)
        for mode, action in self._sequence_enzyme_filter_actions.items():
            action.blockSignals(True)
            action.setChecked(options.enzyme_filter == mode)
            action.blockSignals(False)
        for style, action in self._sequence_cut_site_style_actions.items():
            action.blockSignals(True)
            action.setChecked(options.cut_site_style == style)
            action.blockSignals(False)
        for frame, action in self._translation_frame_actions.items():
            action.blockSignals(True)
            action.setChecked(frame in self._seq_view.enabled_translation_frames)
            action.blockSignals(False)

    def _set_focus_reading(self, enabled: bool):
        """收起停靠面板以扩大序列阅读面积，不丢弃其可见状态。"""
        if enabled == self._focus_reading:
            return
        self._focus_reading = enabled
        panels = (self._enzyme_panel, self._history_panel)
        if enabled:
            self._focus_tab = self._tab_widget.currentIndex()
            self._focus_restore_visibility = {
                panel: not panel.isHidden() for panel in panels
            }
            for panel in panels:
                panel.hide()
            self._tab_widget.setCurrentIndex(1)
            self._status_bar.showMessage("专注阅读模式：已收起酶分析和操作历史")
        else:
            for panel, visible in self._focus_restore_visibility.items():
                panel.setVisible(visible)
            self._focus_restore_visibility = {}
            self._tab_widget.setCurrentIndex(self._focus_tab)
            self._status_bar.showMessage("已恢复阅读前的工作区")

    def _restore_default_workspace(self):
        """恢复常用工作区；不会修改当前文件、选区或显示偏好。"""
        self._enzyme_panel.hide()
        self._history_panel.hide()
        self._focus_reading = False
        self._focus_restore_visibility = {}
        self._focus_reading_action.blockSignals(True)
        self._focus_reading_action.setChecked(False)
        self._focus_reading_action.blockSignals(False)
        self._status_bar.showMessage("已恢复默认工作区")

    def _current_sequence_position(self) -> int:
        selection = self._seq_view._selection
        if selection:
            return selection[1]
        return self._seq_view.visible_base_range()[0]

    def _jump_to_coordinate(self):
        if not self._record:
            return
        current = min(self._current_sequence_position() + 1, len(self._record.seq))
        position, accepted = QInputDialog.getInt(
            self, "跳转到坐标", "输入 1-based 碱基坐标：", current,
            1, len(self._record.seq), 1,
        )
        if accepted:
            self._seq_view.set_selection(position - 1, position)
            self._seq_view.scroll_to_base(position - 1)
            self._tab_widget.setCurrentIndex(1)

    @staticmethod
    def _next_position(positions: list[int], current: int, direction: int) -> int | None:
        if not positions:
            return None
        positions = sorted(set(positions))
        if direction > 0:
            return next((position for position in positions if position > current), positions[0])
        return next((position for position in reversed(positions) if position < current), positions[-1])

    def _navigate_feature(self, direction: int):
        if not self._record:
            return
        feature_by_start = {
            int(feature.location.start): feature for feature in self._record.features
            if feature_type_name(feature) not in self._hidden_feature_types
        }
        position = self._next_position(
            list(feature_by_start), self._current_sequence_position(), direction
        )
        if position is None:
            return
        feature = feature_by_start[position]
        self._set_selected_feature(feature)
        self._seq_view.clear_selection()
        self._seq_view.scroll_to_base(position)
        self._tab_widget.setCurrentIndex(1)
        self._status_bar.showMessage(
            f"特征：{self._extract_feature_label(feature) or feature.type}（{position + 1:,}）"
        )

    def _navigate_cut_site(self, direction: int):
        if not self._record:
            return
        infos = sorted(
            self._seq_view._visible_cut_site_infos,
            key=lambda info: (int(info.fcut), info.name, int(info.search_pos)),
        )
        if not infos:
            return
        current = self._seq_view.current_cut_site
        if current in infos:
            index = infos.index(current)
            info = infos[(index + direction) % len(infos)]
        else:
            position = self._current_sequence_position()
            if direction > 0:
                info = next((item for item in infos if int(item.fcut) > position), infos[0])
            else:
                info = next((item for item in reversed(infos) if int(item.fcut) < position), infos[-1])
        self._activate_sequence_cut_site(info)

    def _locate_map_cut(self, info):
        if not self._record:
            return
        position = int(info.fcut) % len(self._record)
        self._tab_widget.setCurrentIndex(1)
        self._seq_view.set_selection(position, position + 1)
        self._seq_view.scroll_to_base(position)
        self._status_bar.showMessage(f"{info.name} · {position + 1:,} bp")

    def _on_sequence_cut_site_activated(self, info):
        """点击线性视图中的旗标或酶名后复用统一的定位流程。"""
        if self._record:
            self._activate_sequence_cut_site(info, update_marker=False)

    def _activate_sequence_cut_site(self, info, *, update_marker: bool = True):
        if not self._record or info not in self._seq_view._visible_cut_site_infos:
            return
        if update_marker:
            self._seq_view.set_current_cut_site(info)
        position = int(info.fcut) % len(self._record.seq)
        self._seq_view.set_selection(position, min(position + 1, len(self._record.seq)))
        self._seq_view.scroll_to_base(position)
        self._tab_widget.setCurrentIndex(1)
        self._enzyme_panel.reveal_enzyme(info.name)
        self._enzyme_panel.show()
        self._status_bar.showMessage(
            f"酶切位点：{info.name}（{position + 1:,}；点击旗标可查看切点详情）"
        )

    def _set_plasmid_navigation_mode(self, mode: str):
        self._plasmid_view.set_navigation_mode(mode)
        self._sync_plasmid_navigation_controls()

    def _sync_plasmid_navigation_controls(self):
        is_select = self._plasmid_view.navigation_mode == "select"
        for button, checked in (
                (self._plasmid_select_button, is_select),
                (self._plasmid_pan_button, not is_select)):
            button.blockSignals(True)
            button.setChecked(checked)
            button.blockSignals(False)

    def _on_plasmid_navigation_state_changed(self, state: dict):
        tool_name = "临时平移" if state["temporary_pan"] else {
            "select": "选择", "pan": "平移",
        }[state["tool"]]
        selection = (
            f" | 选区 {state['selection_length']:,} bp"
            if state["selection_length"] else ""
        )
        mode = "适配" if self._plasmid_view.auto_fit else "手动"
        text = (f"{tool_name} | {mode} · 缩放 {state['zoom_percent']}% | "
                f"旋转 {state['rotation_degrees']:+.1f}°{selection}")
        self._plasmid_navigation_status.setText(text)
        self._plasmid_navigation_status.setToolTip(
            "滚轮缩放；Shift + 滚轮旋转；空格临时平移。"
        )
        if (hasattr(self, "_status_bar") and self._tab_widget.currentIndex() == 2
                and self._selected_feature is None):
            self._status_bar.showMessage(text)

    def _on_tab_changed(self, index: int):
        """切换到序列视图后等布局稳定，再按当前宽度重排序列行。"""
        self._schedule_session_checkpoint()
        if hasattr(self, "_status_bar") and index != 2 and self._selected_feature is None:
            self._status_bar.clearMessage()
        if index == 1:
            QTimer.singleShot(0, self._seq_view, self._seq_view.rewrap)
        elif index == 2:
            self._on_plasmid_navigation_state_changed({
                "tool": self._plasmid_view.navigation_mode,
                "temporary_pan": False,
                "zoom_percent": round(self._plasmid_view._zoom_factor * 100),
                "rotation_degrees": self._plasmid_view._rotation_degrees,
                "selection_length": self._plasmid_view._selection_length,
            })

    # ------------------------------------------------------------------
    # 历史面板
    # ------------------------------------------------------------------

    def _setup_history_panel(self):
        self._history_panel = HistoryPanel()
        self.addDockWidget(
            Qt.DockWidgetArea.RightDockWidgetArea, self._history_panel
        )

    def _setup_design_objects_panel(self):
        self._design_panel = DesignObjectsPanel(self)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, self._design_panel)
        self.tabifyDockWidget(self._history_panel, self._design_panel)
        self._design_panel.add_target_requested.connect(self._on_fish_target)
        self._design_panel.design_requested.connect(self._on_fish_design)
        self._design_panel.review_run_requested.connect(self._on_review_fish_run)
        self._design_panel.edit_requested.connect(self._on_edit_design_object)
        self._design_panel.delete_requested.connect(self._on_delete_design_object)
        self._design_panel.refresh(self._design_workspace,
            primer_provenance=self._primer_provenance())
        self._design_panel.hide()

    def _log_action(self, action: str):
        self._history_panel.add_entry(action)
        self._active_session.history = list(self._history_panel._history)

    def _setup_enzyme_panel(self):
        self._enzyme_panel = EnzymePanel()
        self._enzyme_panel.enzyme_selection_changed.connect(
            self._on_enzyme_selection_changed
        )
        self._enzyme_panel.assembly_requested.connect(self._on_ligation)
        self._enzyme_panel.gel_requested.connect(self._on_digest_gel)
        self.addDockWidget(
            Qt.DockWidgetArea.LeftDockWidgetArea, self._enzyme_panel
        )
        self._enzyme_panel.hide()

    # ------------------------------------------------------------------
    # 菜单栏
    # ------------------------------------------------------------------

    def _setup_menu_bar(self):
        menubar = self.menuBar()

        # ---- 文件菜单 ----
        self._file_menu = menubar.addMenu("文件(&F)")

        open_action = QAction("打开(&O)...", self)
        open_action.setShortcut(QKeySequence.StandardKey.Open)
        open_action.triggered.connect(self._on_open_file)
        self._file_menu.addAction(open_action)
        self._file_menu.addAction("粘贴序列并只读浏览…", self._paste_preview)
        for button in self._view_buttons.values():
            self._file_menu.addMenu(button.text()).addActions(button.menu().actions())

        new_fish_action = QAction("新建 RNA-FISH 工作区…", self)
        new_fish_action.triggered.connect(self._on_new_fish_workspace)
        self._file_menu.addAction(new_fish_action)
        self._welcome.open.clicked.connect(open_action.trigger)
        self._welcome.new.clicked.connect(new_fish_action.trigger)

        self._new_selection_action = self._file_menu.addAction("从选区新建独立项目…")
        self._new_selection_action.triggered.connect(self._on_selection_document)
        self._new_selection_action.setEnabled(False)

        self._save_action = QAction("保存(&S)", self)
        self._save_action.setShortcut(QKeySequence.StandardKey.Save)
        self._save_action.triggered.connect(self._on_save)
        self._save_action.setEnabled(False)
        self._file_menu.addAction(self._save_action)

        self._save_as_action = QAction("另存为(&A)...", self)
        self._save_as_action.setShortcut(QKeySequence.StandardKey.SaveAs)
        self._save_as_action.triggered.connect(self._on_save_as)
        self._save_as_action.setEnabled(False)
        self._file_menu.addAction(self._save_as_action)

        self._save_all_action = self._file_menu.addAction("全部保存")
        self._save_all_action.setShortcut("Ctrl+Alt+S")
        self._save_all_action.triggered.connect(self._on_save_all)
        self._save_all_action.setEnabled(False)
        self._close_document_action = self._file_menu.addAction("关闭当前项目")
        self._close_document_action.setShortcut("Ctrl+W")
        self._close_document_action.triggered.connect(lambda: self._close_document())
        self._close_document_action.setEnabled(False)
        self._close_all_action = self._file_menu.addAction("关闭全部项目")
        self._close_all_action.triggered.connect(self._close_all_documents)
        self._close_all_action.setEnabled(False)
        self._file_menu.addAction("关闭当前窗口", self.close)
        self._file_menu.addAction("恢复上次会话…", self._restore_session)
        self._file_menu.addAction("清除会话恢复记录", self._clear_session_recovery)
        previous_doc = QAction("上一个项目", self)
        previous_doc.setShortcut("Ctrl+Shift+Tab")
        previous_doc.triggered.connect(lambda: self._cycle_document(-1))
        self.addAction(previous_doc)
        next_doc = QAction("下一个项目", self)
        next_doc.setShortcut("Ctrl+Tab")
        next_doc.triggered.connect(lambda: self._cycle_document(1))
        self.addAction(next_doc)

        self._map_export_action = self._file_menu.addAction("导出完整图谱…")
        self._map_export_action.setEnabled(False)
        self._map_export_action.triggered.connect(self._on_export_map)

        self._html_import_source_action = self._file_menu.addAction("查看导入文字来源…")
        self._html_import_source_action.setEnabled(False)
        self._html_import_source_action.triggered.connect(self._on_html_import_source)

        self._file_menu.addSeparator()

        self._recent_menu = self._file_menu.addMenu("最近文件(&R)")
        self._recent_clear_action = QAction("清除最近文件", self)
        self._recent_clear_action.triggered.connect(self._on_clear_recent)

        self._file_menu.addSeparator()

        exit_action = QAction("退出(&X)", self)
        exit_action.setMenuRole(QAction.MenuRole.QuitRole)
        exit_action.setShortcut(QKeySequence.StandardKey.Quit)
        exit_action.triggered.connect(self._window_group.quit_all)
        self._file_menu.addAction(exit_action)

        # ---- 编辑菜单 ----
        edit_menu = menubar.addMenu("编辑(&E)")

        copy_action = QAction("复制(&C)", self)
        copy_action.setShortcut(QKeySequence.StandardKey.Copy)
        copy_action.triggered.connect(self._on_copy)
        edit_menu.addAction(copy_action)

        self._cut_dna_action = edit_menu.addAction("剪切 DNA 选区…")
        self._cut_dna_action.setShortcut(QKeySequence.StandardKey.Cut)
        self._cut_dna_action.triggered.connect(lambda: self._on_clipboard_edit('cut'))
        self._paste_dna_action = edit_menu.addAction("粘贴 DNA 序列…")
        self._paste_dna_action.setShortcut(QKeySequence.StandardKey.Paste)
        self._paste_dna_action.triggered.connect(lambda: self._on_clipboard_edit('paste'))
        self._reverse_paste_action = edit_menu.addAction("反向互补粘贴 DNA…")
        self._reverse_paste_action.setShortcut("Ctrl+Shift+V")
        self._reverse_paste_action.triggered.connect(lambda: self._on_clipboard_edit('reverse_paste'))

        select_all_action = QAction("全选(&A)", self)
        select_all_action.setShortcut(QKeySequence.StandardKey.SelectAll)
        select_all_action.triggered.connect(self._on_select_all)
        edit_menu.addAction(select_all_action)

        self._coordinate_selection_action = QAction("按坐标建立选区…", self)
        self._coordinate_selection_action.setShortcut(QKeySequence("Ctrl+Shift+G"))
        self._coordinate_selection_action.triggered.connect(self._select_by_coordinates)
        self._coordinate_selection_action.setEnabled(False)
        edit_menu.addAction(self._coordinate_selection_action)
        dna_menu = edit_menu.addMenu("复制 DNA 选区")
        self._dna_copy_actions = []
        for label, reverse, coordinates in (
            ("正向 5′→3′（纯序列）", False, False),
            ("反向互补 5′→3′（纯序列）", True, False),
            ("正向 5′→3′（带坐标）", False, True),
            ("反向互补 5′→3′（带坐标）", True, True),
        ):
            action = dna_menu.addAction(label)
            action.triggered.connect(lambda checked=False, r=reverse, c=coordinates: self._copy_selection(r, c))
            action.setEnabled(False)
            self._dna_copy_actions.append(action)
        self._translation_copy_action = edit_menu.addAction("翻译并复制氨基酸…")
        self._translation_copy_action.triggered.connect(lambda: self._show_translation_copy())
        self._translation_copy_action.setEnabled(False)

        edit_menu.addSeparator()
        self._insert_sequence_action = edit_menu.addAction("插入 DNA 序列…")
        self._insert_sequence_action.triggered.connect(lambda: self._on_length_edit("insert"))
        self._delete_sequence_action = edit_menu.addAction("删除选区 DNA…")
        self._delete_sequence_action.triggered.connect(lambda: self._on_length_edit("delete"))
        edit_menu.aboutToShow.connect(self._refresh_molecule_transform_actions)
        self._set_origin_action = edit_menu.addAction("将指定位置设为原点…")
        self._set_origin_action.setToolTip("仅环状 DNA：输入的新原点碱基成为第 1 位，迁移注释并支持撤销")
        self._set_origin_action.triggered.connect(self._on_set_origin)
        self._reverse_molecule_action = edit_menu.addAction("全分子反向互补…")
        self._reverse_molecule_action.setToolTip("修改当前 DNA 分子及注释方向；支持撤销，随后保存为 .sgene")
        self._reverse_molecule_action.triggered.connect(self._on_reverse_molecule)
        self._refresh_molecule_transform_actions()


        edit_menu.addSeparator()
        self._undo_action = QAction("撤销", self)
        self._undo_action.setShortcut(QKeySequence.StandardKey.Undo)
        self._undo_action.triggered.connect(self._on_undo)
        edit_menu.addAction(self._undo_action)

        self._redo_action = QAction("重做", self)
        self._redo_action.setShortcut(QKeySequence.StandardKey.Redo)
        self._redo_action.triggered.connect(self._on_redo)
        edit_menu.addAction(self._redo_action)
        self._refresh_undo_redo_actions()

        self._replace_sequence_action = QAction("替换选中序列...", self)
        self._replace_sequence_action.triggered.connect(self._on_edit_selected_sequence)
        self._replace_sequence_action.setEnabled(False)
        edit_menu.addSeparator()
        edit_menu.addAction(self._replace_sequence_action)

        self._edit_feature_action = QAction("编辑已选特征…", self)
        self._edit_feature_action.triggered.connect(self._edit_selected_feature)
        self._edit_feature_action.setEnabled(False)
        edit_menu.addAction(self._edit_feature_action)

        self._feature_segments_action = QAction("编辑特征分段…", self)
        self._feature_segments_action.triggered.connect(self._edit_feature_segments)
        self._feature_segments_action.setEnabled(False)
        edit_menu.addAction(self._feature_segments_action)
        self._copy_feature_action = QAction("复制已选特征", self)
        self._copy_feature_action.triggered.connect(self._copy_selected_feature)
        self._copy_feature_action.setEnabled(False)
        edit_menu.addAction(self._copy_feature_action)

        self._delete_feature_action = QAction("删除已选特征", self)
        self._delete_feature_action.setShortcuts([
            QKeySequence("Delete"), QKeySequence("Backspace"),
        ])
        self._delete_feature_action.setToolTip("删除当前选中的特征（可用撤销恢复）")
        self._delete_feature_action.triggered.connect(self._delete_selected_feature)
        self._delete_feature_action.setEnabled(False)
        edit_menu.addAction(self._delete_feature_action)

        edit_menu.addSeparator()
        self._selection_template_action = edit_menu.addAction("从当前 DNA 选区建立模板…")
        self._selection_template_action.triggered.connect(lambda: self._on_template_source("selection"))
        self._feature_template_action = edit_menu.addAction("将已选特征保存为模板…")
        self._feature_template_action.triggered.connect(lambda: self._on_template_source("feature"))
        self._selection_template_action.setEnabled(False)
        self._feature_template_action.setEnabled(False)

        # ---- 视图菜单 ----
        view_menu = menubar.addMenu("视图(&V)")
        view_menu.addAction(previous_doc)
        view_menu.addAction(next_doc)
        view_menu.addMenu(self._feature_type_menu)

        zoom_in_action = QAction("放大(&I)", self)
        zoom_in_action.setShortcut(QKeySequence.StandardKey.ZoomIn)
        zoom_in_action.triggered.connect(self._on_zoom_in)
        view_menu.addAction(zoom_in_action)

        zoom_out_action = QAction("缩小(&O)", self)
        zoom_out_action.setShortcut(QKeySequence.StandardKey.ZoomOut)
        zoom_out_action.triggered.connect(self._on_zoom_out)
        view_menu.addAction(zoom_out_action)

        theme_menu = view_menu.addMenu("主题")
        theme_group = QActionGroup(self)
        theme_group.setExclusive(True)
        for mode, label in (
            ("system", "跟随系统"),
            ("light", "浅色"),
            ("dark", "深色"),
        ):
            action = QAction(label, self)
            action.setCheckable(True)
            theme_group.addAction(action)
            theme_menu.addAction(action)
            self._theme_actions[mode] = action
            if mode == "dark":
                self._dark_theme_action = action  # 兼容已有内部调用
                action.triggered.connect(self._on_toggle_dark_theme)
            else:
                action.triggered.connect(
                    lambda checked=False, selected_mode=mode:
                    self._on_theme_mode_selected(selected_mode)
                )

        self._setup_sequence_display_menu(view_menu)
        design_panel_action = QAction("引物与 FISH 对象", self)
        design_panel_action.triggered.connect(self._design_panel.show)
        view_menu.addAction(design_panel_action)
        # 保持阶段 1 的内部访问和自动化测试接口。
        self._show_complement_action = self._sequence_display_actions[
            "show_complement"
        ]

        self._tm_conditions_action = QAction("Tm 计算条件…", self)
        self._tm_conditions_action.triggered.connect(self._on_tm_conditions)
        view_menu.addAction(self._tm_conditions_action)

        compact = view_menu.addAction("紧凑序列字距")
        compact.setCheckable(True)
        compact.toggled.connect(self._seq_view.set_compact)
        line_width_menu = view_menu.addMenu("序列每行碱基数")
        line_width_group = QActionGroup(self)
        line_width_group.setExclusive(True)
        self._sequence_line_width_actions = {}
        for value, label in ((None, "自适应"), (60, "60 bp"), (80, "80 bp"),
                             (100, "100 bp"), (120, "120 bp"), (130, "130 bp")):
            action = QAction(label, self)
            action.setCheckable(True)
            action.setChecked(value is None)
            action.triggered.connect(
                lambda checked=False, selected=value:
                self._seq_view.set_bases_per_line(selected)
            )
            line_width_group.addAction(action)
            line_width_menu.addAction(action)
            self._sequence_line_width_actions[value] = action

        view_menu.addSeparator()
        self._focus_reading_action = QAction("专注阅读模式", self)
        self._focus_reading_action.setCheckable(True)
        self._focus_reading_action.setShortcut("Ctrl+Shift+F")
        self._focus_tab = 0
        self._focus_reading_action.toggled.connect(self._set_focus_reading)
        view_menu.addAction(self._focus_reading_action)
        self._restore_workspace_action = QAction("恢复默认工作区", self)
        self._restore_workspace_action.triggered.connect(self._restore_default_workspace)
        view_menu.addAction(self._restore_workspace_action)

        navigation_menu = view_menu.addMenu("序列定位")
        self._sequence_search_action = QAction("检索目的片段…", self)
        self._sequence_search_action.setShortcut("Ctrl+F")
        self._sequence_search_action.setEnabled(False)
        self._sequence_search_action.triggered.connect(self._show_sequence_search)
        navigation_menu.addAction(self._sequence_search_action)
        open_action.setIconText("打开")
        self._save_action.setIconText("保存")
        self._undo_action.setIconText("撤销")
        self._redo_action.setIconText("重做")
        self._sequence_search_action.setIconText("查找序列")
        for action in (open_action, self._save_action, self._undo_action,
                       self._redo_action, self._sequence_search_action):
            self._workspace_bar.addAction(action)
            self._workspace_bar.widgetForAction(action).setAccessibleName(action.iconText())
        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self._workspace_bar.addWidget(spacer)
        for panel in (self._enzyme_panel, self._history_panel):
            action = panel.toggleViewAction()
            view_menu.addAction(action)
            self._workspace_bar.addAction(action)
            panel.visibilityChanged.connect(self._schedule_session_checkpoint)
        self._workspace_bar.addAction(self._focus_reading_action)
        navigation_menu.addSeparator()
        jump_action = QAction("跳转到坐标…", self)
        jump_action.setShortcut("Ctrl+L")
        jump_action.triggered.connect(self._jump_to_coordinate)
        navigation_menu.addAction(jump_action)
        for text, shortcut, direction, handler in (
                ("上一个特征", "Ctrl+Alt+Up", -1, self._navigate_feature),
                ("下一个特征", "Ctrl+Alt+Down", 1, self._navigate_feature),
                ("上一个酶切点", "Alt+Up", -1, self._navigate_cut_site),
                ("下一个酶切点", "Alt+Down", 1, self._navigate_cut_site)):
            action = QAction(text, self)
            action.setShortcut(shortcut)
            action.triggered.connect(
                lambda checked=False, move=direction, navigate=handler: navigate(move)
            )
            navigation_menu.addAction(action)
        display_action = QAction("打开序列显示设置", self)
        display_action.setShortcut("Ctrl+Shift+M")
        display_action.triggered.connect(
            lambda: self._sequence_display_menu.popup(QCursor.pos())
        )
        navigation_menu.addSeparator()
        navigation_menu.addAction(display_action)

        # ---- 比对菜单 ----
        align_menu = menubar.addMenu("比对(&A)")

        pairwise_action = QAction("双序列比对...", self)
        pairwise_action.triggered.connect(self._on_alignment)
        align_menu.addAction(pairwise_action)
        mafft_action = QAction("多序列比对（MAFFT）...", self)
        mafft_action.triggered.connect(self._on_multiple_alignment)
        align_menu.addAction(mafft_action)
        self._consensus_action = align_menu.addAction("Sanger 多读段共识…")
        self._consensus_action.triggered.connect(self._on_sanger_consensus)
        self._consensus_history_action = align_menu.addAction("查看共识产物来源…")
        self._consensus_history_action.triggered.connect(lambda:self._on_sanger_consensus(history=True))

        # ---- 工具菜单 ----
        tools_menu = menubar.addMenu("工具(&T)")
        engines_menu = tools_menu.addMenu("本地计算引擎")
        self._primer3_engine_action = engines_menu.addAction("Primer3 设置…")
        self._primer3_engine_action.triggered.connect(self._on_primer3_engine_settings)
        tools_menu.addSeparator()
        self._feature_library_action = tools_menu.addAction("本地特征模板库…")
        self._feature_library_action.triggered.connect(self._on_feature_library)
        self._template_match_action = tools_menu.addAction("从模板检出特征…")
        self._template_match_action.triggered.connect(self._on_template_match)
        self._template_match_action.setEnabled(False)
        tools_menu.addSeparator()

        ligation_action = QAction("片段连接...", self)
        ligation_action.triggered.connect(lambda: self._on_ligation())
        tools_menu.addAction(ligation_action)

        gibson_action = QAction("Gibson Assembly...", self)
        gibson_action.triggered.connect(self._on_gibson)
        tools_menu.addAction(gibson_action)

        golden_gate_action = QAction("Golden Gate Assembly...", self)
        golden_gate_action.triggered.connect(self._on_golden_gate)
        tools_menu.addAction(golden_gate_action)

        tools_menu.addSeparator()

        pcr_action = QAction("PCR 模拟...", self)
        pcr_action.triggered.connect(self._on_pcr)
        tools_menu.addAction(pcr_action)

        primer_action = QAction("引物设计...", self)
        primer_action.triggered.connect(self._on_primer)
        tools_menu.addAction(primer_action)
        tools_menu.addAction("验证插入片段 PCR…", self._on_flanking)

        self._fish_target_action = QAction("添加 RNA-FISH 靶转录本…", self)
        self._fish_target_action.triggered.connect(self._on_fish_target)
        tools_menu.addAction(self._fish_target_action)
        selection_target_action = QAction("从当前选区建立 FISH 靶标…", self)
        selection_target_action.triggered.connect(self._on_fish_target_from_selection)
        tools_menu.addAction(selection_target_action)
        design_selection_action = QAction("从当前选区建立靶标并设计 FISH 探针…", self)
        design_selection_action.triggered.connect(self._on_fish_design_from_selection)
        tools_menu.addAction(design_selection_action)
        feature_target_action = QAction("从已选特征建立 FISH 靶标…", self)
        feature_target_action.triggered.connect(self._on_fish_target_from_feature)
        tools_menu.addAction(feature_target_action)
        design_fish_action = QAction("设计 RNA-FISH / smFISH 探针…", self)
        design_fish_action.triggered.connect(self._on_fish_design)
        tools_menu.addAction(design_fish_action)

        gel_action = QAction("虚拟凝胶电泳...", self)
        gel_action.triggered.connect(self._on_gel)
        tools_menu.addAction(gel_action)

        tools_menu.addSeparator()

        sgene_action = QAction("导出为 .sgene 格式...", self)
        sgene_action.triggered.connect(self._on_export_sgene)
        tools_menu.addAction(sgene_action)

        codon_action = QAction("密码子优化...", self)
        codon_action.triggered.connect(self._on_codon_optimize)
        tools_menu.addAction(codon_action)

        batch_action = QAction("批量格式转换...", self)
        batch_action.triggered.connect(self._on_batch_convert)
        tools_menu.addAction(batch_action)

        tools_menu.addSeparator()

        llm_action = QAction("AI 克隆设计...", self)
        llm_action.triggered.connect(self._on_llm_design)
        tools_menu.addAction(llm_action)

        # ---- 帮助菜单 ----
        # Preserve navigation and clipboard actions shared by all document types.
        shared = (self._undo_action, self._redo_action, copy_action, select_all_action, zoom_in_action, zoom_out_action,
                  previous_doc, next_doc, theme_menu.menuAction())
        self._dna_actions = [a for menu in (view_menu, edit_menu, tools_menu, align_menu)
                            for a in menu.actions() if a not in shared and not a.isSeparator()]
        self._preview_disabled = []
        self._restore_design_panel = False
        help_menu = menubar.addMenu("帮助(&H)")
        self._help_actions = {}
        for key, label in (("overview", "使用指南（离线）…"), ("shortcuts", "快捷键与手势…"),
                           ("examples", "示例项目…"), ("reference", "符号与字母代码…")):
            action = QAction(label, self)
            action.triggered.connect(lambda checked=False, topic=key: self._show_help(topic))
            if key == "overview":
                action.setShortcut(QKeySequence("F1"))
            self._help_actions[key] = action
            help_menu.addAction(action)
        self._feedback_action = QAction("反馈与诊断摘要…", self)
        self._feedback_action.triggered.connect(self._on_feedback)
        help_menu.addAction(self._feedback_action)
        help_menu.addSeparator()

        if sys.platform == "darwin":
            for key, title in (("check", "检查更新…"), ("settings", "软件更新设置…")):
                action = QAction(title, self)
                action.setMenuRole(QAction.MenuRole.NoRole)
                action.triggered.connect(lambda checked=False, k=key: self._request_update(k))
                self._help_actions["update_" + key] = action
                help_menu.addAction(action)
            help_menu.addSeparator()

        about_action = QAction("关于 SproutGene(&A)...", self)
        about_action.triggered.connect(self._on_about)
        help_menu.addAction(about_action)

        self._window_menu = menubar.addMenu("窗口(&W)")
        self._move_window_action = self._window_menu.addAction("当前项目移到新窗口")
        self._move_window_action.triggered.connect(self._on_move_document_window)
        self._merge_windows_action = self._window_menu.addAction("合并窗口")
        self._merge_windows_action.triggered.connect(self._on_merge_document_windows)
        self._window_switch_menu = self._window_menu.addMenu("切换窗口")
        self._window_menu.aboutToShow.connect(self._refresh_window_actions)
        # PySide 6.11.1 can invalidate a live QMenu when a transient wrapper
        # queried via QAction.menu() is released. Keep its menu action wrapper
        # for the owning window's lifetime, including native/help inspection.
        self._menu_action_refs = [menu.menuAction() for menu in self.findChildren(QMenu)]

    # ------------------------------------------------------------------
    # 状态栏
    # ------------------------------------------------------------------

    def _setup_status_bar(self):
        self._status_bar = self.statusBar()
        self._status_bar.showMessage("就绪")

    def _request_update(self, key):
        updater = self._window_group.updater
        if updater is not None:
            updater.request(settings=key == "settings")
        else:
            self._status_bar.showMessage("应用内更新仅适用于配置了更新服务的 Mac 安装版。", 5000)

    def _apply_saved_theme(self):
        """启动时恢复上次保存的主题偏好"""
        self._apply_theme_mode(settings.get_theme_mode(), persist=False, log=False)
        self._connect_system_theme_signal()

    def _connect_system_theme_signal(self):
        """在 Qt 提供系统配色通知时监听它；旧 Qt 安全降级为启动时读取。"""
        try:
            self._system_theme_hints = QGuiApplication.styleHints()
            self._system_theme_hints.colorSchemeChanged.connect(
                self._on_system_color_scheme_changed
            )
        except AttributeError:
            self._system_theme_hints = None

    @staticmethod
    def _is_dark_color_scheme(color_scheme) -> bool:
        return color_scheme == Qt.ColorScheme.Dark

    def _system_is_dark(self) -> bool:
        """读取当前系统外观；Unknown 按浅色处理以保持可读的安全回退。"""
        return self._is_dark_color_scheme(QGuiApplication.styleHints().colorScheme())

    def _on_system_color_scheme_changed(self, color_scheme):
        """系统外观变化时，仅在跟随系统模式下更新应用。"""
        if settings.get_theme_mode() == "system":
            self._apply_effective_theme(self._is_dark_color_scheme(color_scheme))

    def _on_theme_mode_selected(self, mode: str):
        self._apply_theme_mode(mode)

    def _apply_theme_mode(self, mode: str, *, persist: bool = True,
                          log: bool = True):
        """选择并应用三态主题模式。"""
        if mode not in settings.THEME_MODES:
            raise ValueError(f"不支持的主题模式: {mode}")
        self._theme_actions[mode].setChecked(True)
        if persist:
            settings.set_theme_mode(mode)
        dark = self._system_is_dark() if mode == "system" else mode == "dark"
        self._apply_effective_theme(dark)
        if log:
            labels = {"system": "跟随系统主题", "light": "浅色主题", "dark": "深色主题"}
            self._log_action(labels[mode])

    def _apply_effective_theme(self, dark: bool):
        """将已解析的明/暗配色同步到 Qt 控件与两个绘图视图。"""
        base = ""
        if dark:
            try:
                import qdarkstyle
            except ImportError:
                QMessageBox.warning(
                    self, "缺少依赖",
                    "暗色主题需要 qdarkstyle，请先执行: pip install qdarkstyle",
                )
                dark = False
            else:
                base = qdarkstyle.load_stylesheet(qt_api="pyside6")
        self.setStyleSheet(base + workspace_style(dark))
        self._plasmid_view.set_color_scheme(dark)
        self._seq_view.set_color_scheme(dark)
        self._sequence_search_bar.set_color_scheme(dark)
        self._selection_info_bar.set_color_scheme(dark)
        self._sequence_overview.set_color_scheme(dark)
        self._browser.overview.set_color_scheme(dark)

    # ------------------------------------------------------------------
    # 最近文件菜单
    # ------------------------------------------------------------------

    def _open_recent(self, path):
        if os.path.isfile(path):
            self._open_file(path, interactive=True)
            return
        answer = QMessageBox.question(
            self, "找不到文件", f"{os.path.basename(path)} 已移动或暂时不可用。要从最近记录移除此项吗？",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No)
        if answer == QMessageBox.StandardButton.Yes:
            settings.remove_recent_file(path)
            self._refresh_recent_files_menu()

    def _refresh_recent_files_menu(self):
        self._recent_menu.clear()
        files = settings.get_recent_files()
        self._welcome.refresh(files)
        if files:
            for path in files:
                fname = recent_label(path, files)
                action = QAction(fname.replace("&", "&&"), self._recent_menu)
                action.setToolTip(path)
                action.triggered.connect(
                    lambda checked, p=path: self._open_recent(p)
                )
                self._recent_menu.addAction(action)
            self._recent_menu.addSeparator()
        self._recent_menu.addAction(self._recent_clear_action)
        self._recent_clear_action.setEnabled(len(files) > 0)

    def _refresh_undo_redo_actions(self):
        """将 UndoStack 状态映射到菜单动作，避免空操作。"""
        undo_description = self._undo_stack.undo_description
        redo_description = self._undo_stack.redo_description
        self._undo_action.setEnabled(undo_description is not None)
        if hasattr(self, "_molecule_editor"):
            self._molecule_editor.sync()
        self._redo_action.setEnabled(redo_description is not None)
        self._undo_action.setText(
            f"撤销：{undo_description}" if undo_description else "撤销"
        )
        self._redo_action.setText(
            f"重做：{redo_description}" if redo_description else "重做"
        )

    def _on_undo(self):
        if editor := self._focused_text_editor():
            editor.undo()
            return
        command = self._undo_stack.undo()
        if command:
            self._refresh_undo_redo_actions()
            self._log_action(f"撤销：{command.description}")

    def _on_redo(self):
        if editor := self._focused_text_editor():
            editor.redo()
            return
        command = self._undo_stack.redo()
        if command:
            self._refresh_undo_redo_actions()
            self._log_action(f"重做：{command.description}")

    def _on_sequence_selection_changed(self, start: int, end: int):
        """同步选区编辑状态、信息条、全长概览和质粒图谱。"""
        self._schedule_session_checkpoint()
        if self._plasmid_view._linked_ranges:
            self._plasmid_view.set_linked_ranges(())
            self._sequence_overview.set_ranges(())
        if not self._switching_session:
            self._active_session.selection = (start, end) if end > start else None
        if (self._sequence_search_result is not None
                and not self._applying_sequence_search_match and not self._switching_session):
            self._sequence_search_user_changed_selection = True
        self._replace_sequence_action.setEnabled(bool(self._record and 0 <= start < end <= len(self._record.seq)))
        self._refresh_selection_copy_actions()
        if hasattr(self,'_feature_segments_action'):
            self._feature_segments_action.setEnabled(self._record is not None and bool(self._record.features) and self._project_state is not None)
        if self._record and end > start:
            self._selection_info_bar.set_selection(
                str(self._record.seq), start, end,
                self._record.features, self._seq_view._visible_cut_site_infos,
            )
            self._sequence_overview.set_selection(start, end)
        else:
            self._selection_info_bar.clear()
            self._sequence_overview.set_selection(None)

    def _on_sequence_viewport_changed(self, start: int, end: int):
        self._sequence_overview.set_viewport(start, end)

    def _show_sequence_search(self):
        """显示目的片段检索栏；实际检索只针对已加载记录。"""
        if not self._record:
            self._status_bar.showMessage("请先打开包含测序结果的 DNA 序列")
            return
        self._tab_widget.setCurrentIndex(1)
        self._sequence_search_bar.focus_query()

    def _on_sequence_data_reloaded(self):
        """DNA 被重新加载或编辑后，旧检索坐标不再可信。"""
        self._refresh_feature_type_menu()
        if self._switching_session:
            return
        self._on_sequence_selection_changed(0, 0)
        if not hasattr(self, "_sequence_search_bar"):
            return
        self._clear_sequence_search(restore_selection=False)
        self._sequence_search_bar.clear_input()
        if hasattr(self, "_sequence_search_action"):
            self._sequence_search_action.setEnabled(bool(self._record and self._seq_view._seq))

    def _on_sequence_search_requested(self, query: str, include_reverse_complement: bool):
        """在当前记录中执行纯核心检索，并把结果同步给两个线性视图。"""
        if not self._record:
            self._sequence_search_bar.set_result(
                None, message="请先打开包含测序结果的 DNA 序列"
            )
            return
        if not query.strip():
            self._clear_sequence_search()
            return
        if (self._sequence_search_result is None
                and self._sequence_search_original_selection is None):
            self._sequence_search_original_selection = self._seq_view._selection
            self._sequence_search_user_changed_selection = False

        topology = self._record.annotations.get("topology", "circular")
        try:
            result = search_dna_sequence(
                str(self._record.seq), query,
                topology=topology,
                include_reverse_complement=include_reverse_complement,
            )
        except (SequenceSearchValidationError, TypeError, ValueError) as exc:
            self._sequence_search_result = None
            self._sequence_search_index = None
            self._seq_view.clear_search_matches()
            self._sequence_overview.set_search_matches(())
            self._plasmid_view.clear_search_match()
            self._sequence_search_bar.set_result(None, message=str(exc))
            self._status_bar.showMessage(f"目的片段检索未执行：{exc}")
            return

        self._sequence_search_result = result
        current_index = next(
            (index for index, match in enumerate(result.matches)
             if not match.wraps_origin),
            0 if result.matches else None,
        )
        self._sequence_search_index = current_index
        self._seq_view.set_search_matches(result.matches, current_index)
        self._sequence_overview.set_search_matches(result.matches, current_index)
        self._plasmid_view.clear_search_match()
        self._sequence_search_bar.set_result(result, current_index)
        if current_index is not None:
            self._activate_sequence_search_match(current_index)
        elif result.matches:
            self._status_bar.showMessage(
                "找到跨原点目的片段；完整双段定位将在阶段 3 提供"
            )
        else:
            self._status_bar.showMessage("未找到完整精确匹配的目的片段")

    def _activate_sequence_search_match(self, index: int):
        """定位一个命中；跨原点结果不会被伪装为连续线性选区。"""
        result = self._sequence_search_result
        if result is None or not 0 <= index < len(result.matches):
            return
        match = result.matches[index]
        self._sequence_search_index = index
        self._seq_view.set_search_matches(result.matches, index)
        self._sequence_overview.set_search_matches(result.matches, index)
        self._plasmid_view.set_search_match(match)
        self._sequence_search_bar.set_result(result, index)
        self._tab_widget.setCurrentIndex(1)
        self._seq_view.scroll_to_base(match.start)
        if match.wraps_origin:
            self._status_bar.showMessage(
                "当前命中跨越环状序列原点：已按两段高亮序列视图，并在图谱绘制完整检索弧"
            )
            return
        self._applying_sequence_search_match = True
        try:
            self._seq_view.set_selection(match.start, match.end)
        finally:
            self._applying_sequence_search_match = False
        self._status_bar.showMessage(
            f"目的片段命中：{match.start + 1:,}–{match.end:,} bp（{match.display_strand}）"
        )

    def _navigate_sequence_search(self, direction: int):
        result = self._sequence_search_result
        if result is None or not result.matches:
            return
        current = self._sequence_search_index
        if current is None:
            current = 0 if direction > 0 else len(result.matches) - 1
        else:
            current = (current + direction) % len(result.matches)
        self._activate_sequence_search_match(current)

    def _fill_sequence_search_from_selection(self):
        selection = self._seq_view._selection
        if not self._record or not selection or selection[1] <= selection[0]:
            self._status_bar.showMessage("请先在序列视图中选择目的片段")
            return
        start, end = selection
        self._sequence_search_bar.set_query_text(PlasmidSelection(
            start, end, len(self._record.seq), str(self._record.seq)
        ).sequence_5_to_3)
        self._sequence_search_bar.focus_query()

    def _clear_sequence_search(self, restore_selection: bool = True):
        """移除检索结果；必要时恢复检索开始前未被用户修改的选区。"""
        original_selection = self._sequence_search_original_selection
        should_restore = (
            restore_selection and original_selection is not None
            and not self._sequence_search_user_changed_selection
        )
        self._sequence_search_result = None
        self._sequence_search_index = None
        self._seq_view.clear_search_matches()
        self._sequence_overview.set_search_matches(())
        self._plasmid_view.clear_search_match()
        self._sequence_search_original_selection = None
        self._sequence_search_user_changed_selection = False
        self._sequence_search_bar.set_result(None)
        if should_restore:
            self._applying_sequence_search_match = True
            try:
                self._seq_view.set_selection(*original_selection)
            finally:
                self._applying_sequence_search_match = False

    def _close_sequence_search(self):
        self._clear_sequence_search()
        self._sequence_search_bar.clear_input()
        self._sequence_search_bar.hide()

    def _current_dna_selection(self):
        if self._record is None or not self._seq_view._selection:
            return None
        start, end = self._seq_view._selection
        if (self._seq_view._seq != str(self._record.seq)
                or not 0 <= start < len(self._record.seq)
                or not start < end <= start + len(self._record.seq)):
            return None
        return PlasmidSelection(start, end, len(self._record.seq), str(self._record.seq))

    def _refresh_selection_copy_actions(self):
        self._refresh_template_actions()
        self._refresh_molecule_transform_actions()
        enabled = bool(self._record is not None and len(self._record.seq))
        if hasattr(self, "_map_export_action"):
            self._map_export_action.setEnabled(enabled or bool(self._active_session.preview))
        self._plasmid_export_button.setEnabled(enabled)
        if not hasattr(self, "_coordinate_selection_action"):
            return
        self._coordinate_selection_action.setEnabled(bool(self._record and self._record.seq))
        selection = self._current_dna_selection()
        for action in self._dna_copy_actions:
            action.setEnabled(selection is not None)
        cds = self._selected_feature is not None and self._selected_feature.type == "CDS"
        self._translation_copy_action.setEnabled(bool(self._record and (selection or cds)))

    def _set_coordinate_selection(self, start1, end1):
        if self._record is None:
            raise ValueError("请先打开 DNA 序列")
        selection = selection_from_coordinates(
            str(self._record.seq), start1, end1,
            circular=self._record.annotations.get("topology", "circular") != "linear",
        )
        self._set_selected_feature(None)
        self._tab_widget.setCurrentIndex(1)
        self._seq_view.set_selection(selection.start, selection.end)
        self._seq_view.scroll_to_base(selection.start)
        self._log_action(f"按坐标建立选区：{selection.coordinate_preview}（{selection.length:,} bp）")
        return selection

    def _select_by_coordinates(self):
        if self._record is None or not self._record.seq:
            return
        dialog = CoordinateSelectionDialog(
            str(self._record.seq),
            circular=self._record.annotations.get("topology", "circular") != "linear",
            current=self._current_dna_selection(), parent=self,
        )
        if confirm_edit(dialog) == QDialog.DialogCode.Accepted:
            self._set_coordinate_selection(dialog._start.value(), dialog._end.value())

    def _copy_selection(self, reverse=False, with_coordinates=False, *, selection=None):
        selection = selection or self._current_dna_selection()
        if self._record is None or selection is None:
            return
        QGuiApplication.clipboard().setText(dna_copy_text(
            selection, reverse=reverse, with_coordinates=with_coordinates,
        ))
        self._status_bar.showMessage(f"已复制{'反向互补' if reverse else '正向'} 5′→3′；"
                                     f"{selection.coordinate_preview}；{selection.length:,} bp")

    def _show_translation_copy(self, *, selection=None):
        if self._record is None:
            return
        selection = selection or self._current_dna_selection()
        feature = self._selected_feature
        if feature is not None and feature.type != "CDS":
            feature = None
        if selection is None and feature is None:
            return
        source = DocumentSource.capture(self)
        def finished(dialog, code):
            if source.current(self) and dialog.result:
                self._log_action(f"查看翻译：{dialog.result.description}；密码表 {dialog.result.table}")
        return present(self, ("translation", source, selection, id(feature)),
            lambda: TranslationCopyDialog(str(self._record.seq), selection=selection,
                                          feature=deepcopy(feature), parent=self), finished)

    def _on_edit_selected_sequence(self):
        selection = getattr(self._seq_view, "_selection", None)
        if not selection:
            QMessageBox.information(self, "提示", "请先在序列视图中拖拽选择要替换的区域")
            return
        self._on_edit_sequence_requested(*selection)

    def _on_edit_sequence_requested(self, start: int, end: int):
        """从序列视图右键菜单启动等长度替换。"""
        if not self._record or not 0 <= start < end <= len(self._record.seq):
            QMessageBox.information(self, "提示", "请先选择有效的非空序列区域")
            return
        original = str(self._record.seq)[start:end]
        dialog = SequenceEditDialog(start, end, original, self)
        if confirm_edit(dialog) != QDialog.DialogCode.Accepted:
            return
        try:
            self._replace_sequence_range(start, end, dialog.replacement_text())
        except ValueError as exc:
            QMessageBox.warning(self, "替换失败", str(exc))

    def _on_sequence_create_feature_requested(self, start: int, end: int):
        """把线性选区适配为既有的可撤销特征创建工作流。"""
        if not self._record or not 0 <= start < len(self._record.seq) or not start < end <= start + len(self._record.seq):
            return
        selection = PlasmidSelection(
            start, end, len(self._record.seq), str(self._record.seq)
        )
        self._create_feature_from_plasmid_selection(selection)

    def _replace_sequence_range(self, start: int, end: int, replacement: str) -> bool:
        """以 Command 模式替换当前记录的一个等长度 DNA 区间。

        返回 ``True`` 表示产生实际变更；相同序列替换不会污染撤销历史。
        """
        if not self._record:
            raise ValueError("请先打开一个序列文件")
        before_sequence = str(self._record.seq)
        after_sequence = replace_sequence_segment(
            before_sequence, start, end, replacement
        )
        if after_sequence == before_sequence:
            return False
        before_project = self._project_state or self._new_project_for_record(
            self._record, self._current_file
        )
        result = before_project.apply(EditOperation.replace(
            start, end, replacement,
            description=f"替换序列 {start + 1:,}–{end:,}",
        ))
        if not result.accepted:
            raise ValueError("项目版本校验拒绝序列替换: " + "；".join(result.errors))
        after_project = result.project
        if after_project.current.sequence != after_sequence:
            raise RuntimeError("项目版本与等长度替换结果不一致")
        before_design = self._design_workspace
        after_design = before_design.stale_for_project_edit()

        command = CallableCommand(
            f"替换序列 {start + 1:,}–{end:,}",
            redo=lambda: self._apply_sequence_edit(after_project, start, end, after_design),
            undo=lambda: self._apply_sequence_edit(before_project, start, end, before_design),
        )
        self._execute_document_command(command)
        self._refresh_undo_redo_actions()
        self._log_action(f"{command.description}（{end - start:,} bp）")
        return True

    def _apply_sequence_edit(self, project: SequenceProject, start: int, end: int,
                             workspace: DesignWorkspace | None = None):
        """写入记录真值并刷新所有依赖序列的视图。"""
        if not self._record:
            return
        from Bio.Seq import Seq

        self._active_session.analysis_results.clear()
        # N10 只允许等长度替换，因此 record.features 的坐标无需调整。
        self._project_state = project
        if workspace is not None:
            self._design_workspace = workspace
        sequence = project.current.sequence
        self._record.seq = Seq(sequence)
        view_features = list(
            getattr(self._seq_view, "_features", []) or self._record.features
        )
        view_primers = self._visible_primer_dicts()
        enzymes = self._find_common_enzymes(self._record, include_noncutters=True)

        self._refresh_info()
        self._seq_view.set_sequence(
            sequence, view_features, cut_sites=enzymes, primers=view_primers
        )
        self._sequence_overview.set_data(
            len(sequence), view_features, self._seq_view._cut_site_infos
        )
        self._seq_view.set_selection(start, end)
        self._seq_view.scroll_to_base(start)
        self._update_translation_bar()
        self._plasmid_view.set_plasmid(
            len(sequence), self._record.features, enzymes,
            name=self._display_name(), seq=sequence,
        )
        self._plasmid_view.show_region(start, end)
        self._enzyme_panel.set_enzyme_data(
            enzymes, len(sequence), sequence,
            circular=self._record.annotations.get("topology", "circular") != "linear",
        )
        self._seq_view.set_selected_enzyme_names(
            self._enzyme_panel.selected_enzyme_names()
        )
        self._plasmid_view.set_selected_enzyme_names(
            self._enzyme_panel.selected_enzyme_names()
        )
        self._design_panel.refresh(
            self._design_workspace, current_version=project.current.version_id,
            primer_provenance=self._primer_provenance(),
        )
        self._update_modified_state()
        self._status_bar.showMessage(
            f"已替换 {start + 1:,}–{end:,}（{end - start:,} bp）"
        )

    def _refresh_molecule_transform_actions(self):
        if not hasattr(self, "_set_origin_action"):
            return
        dna = bool(self._record is not None and self._record.seq and
                   self._project_state is not None and not self._fish_workspace_mode)
        self._insert_sequence_action.setEnabled(dna)
        self._delete_sequence_action.setEnabled(dna and self._current_dna_selection() is not None)
        self._reverse_molecule_action.setEnabled(dna)
        self._set_origin_action.setEnabled(dna and self._project_state.current.topology == "circular")
        if hasattr(self,'_cut_dna_action'):
            selected = self._current_dna_selection() is not None
            self._cut_dna_action.setEnabled(dna and selected)
            self._paste_dna_action.setEnabled(dna)
            self._reverse_paste_action.setEnabled(dna)
            self._new_selection_action.setEnabled(dna and selected)
        if hasattr(self,'_feature_segments_action'):
            self._feature_segments_action.setEnabled(dna and bool(self._record.features))

    def _clipboard_context(self):
        return self._design_context_token(), self._seq_view._selection

    def _focused_text_editor(self):
        widget = QApplication.focusWidget()
        if (isinstance(widget,(QLineEdit,QPlainTextEdit,QTextEdit))
                and widget.window() is self and not widget.isReadOnly()):
            return widget
        return None

    @staticmethod
    def _clipboard_mime_snapshot():
        original = QGuiApplication.clipboard().mimeData()
        snapshot = QMimeData()
        if original is not None:
            for format_name in original.formats():
                snapshot.setData(format_name,original.data(format_name))
        return snapshot

    @staticmethod
    def _write_cut_clipboard(sequence):
        clipboard = QGuiApplication.clipboard()
        clipboard.setText(sequence)
        if clipboard.text() != sequence:
            raise RuntimeError('剪贴板写入未确认')

    def _commit_clipboard_edit(self,operation):
        """One undo entry, with cut data/clipboard rollback if either half fails."""
        if self._has_running_fish_tasks():
            raise ValueError('FISH 筛查仍在运行；请结束或取消后编辑 DNA')
        if operation.kind != 'delete':
            start = 0 if operation.kind=='replace' and operation.end>len(self._record) else operation.start
            return self._transform_current_molecule(operation,selection_override=(start,start+len(operation.sequence)))
        from sproutgene.core.document_session import capture_state
        self._capture_document();session=self._active_session
        before=capture_state(session);history=list(session.history)
        undo,redo=list(session.undo_stack._undo_stack),list(session.undo_stack._redo_stack)
        original_mime=self._clipboard_mime_snapshot()
        selected=PlasmidSelection(operation.start,operation.end,len(self._record),str(self._record.seq)).sequence_5_to_3
        try:
            self._transform_current_molecule(operation,selection_override=None)
            self._write_cut_clipboard(selected)
            return True
        except Exception:
            session.undo_stack._undo_stack=undo;session.undo_stack._redo_stack=redo
            session.history=history
            try:
                self._apply_document_snapshot(session,before)
            finally:
                QGuiApplication.clipboard().setMimeData(original_mime)
            raise

    def _on_clipboard_edit(self,kind):
        if self._active_session.preview is not None:
            return False
        editor=self._focused_text_editor()
        if editor is not None and kind in ('cut','paste'):
            editor.cut() if kind=='cut' else editor.paste()
            return
        if self._record is None or self._project_state is None:
            return False
        if self._has_running_fish_tasks():
            QMessageBox.warning(self,'暂不能编辑','FISH 筛查仍在运行；请结束或取消后编辑 DNA。')
            return False
        selection=self._seq_view._selection
        if kind=='cut' and self._current_dna_selection() is None:
            return False
        token=self._clipboard_context()
        dialog=ClipboardEditDialog(self._record,self._project_state,self._design_workspace,kind,
            selection,QGuiApplication.clipboard().text() if kind!='cut' else '',self)
        try:
            if confirm_edit(dialog)!=QDialog.DialogCode.Accepted or token!=self._clipboard_context():
                return False
            return self._commit_clipboard_edit(dialog.operation())
        except Exception as exc:
            self._last_feedback_error='clipboard_edit_failed'
            QMessageBox.warning(self,'DNA 剪贴板编辑失败',f'{exc}\n文档保留操作前状态。')
            return False
        finally:
            dialog.deleteLater()

    def _on_selection_document(self, *, selection=None):
        if self._record is None or self._project_state is None:
            return False
        selection=selection or self._current_dna_selection()
        if selection is None:
            return False
        if self._has_running_fish_tasks():
            QMessageBox.warning(self,'暂不能新建','FISH 筛查仍在运行；请结束或取消后新建选区项目。')
            return False
        token=self._clipboard_context()
        dialog=SelectionDocumentDialog(self._record,self._project_state,self._design_workspace,
            (selection.start,selection.end),self._current_file or '',self)
        try:
            if confirm_edit(dialog)!=QDialog.DialogCode.Accepted or token!=self._clipboard_context():
                return False
            if dialog.result is None:
                raise ValueError('选区预览无效')
            return self._open_selection_document(dialog.result)
        except Exception as exc:
            self._last_feedback_error='selection_document_failed'
            QMessageBox.warning(self,'选区新建失败',f'{exc}\n源项目保留；没有写入源文件。')
            return False
        finally:
            dialog.deleteLater()

    def _open_selection_document(self,result):
        session=DocumentSession(record=result.record,project=result.project,workspace=result.workspace,
            recovered_dirty=True,selection=(0,len(result.record)),view_state={'tab':1})
        self._add_document(session)
        self._log_action('从选区新建独立项目；源项目未修改')
        self._status_bar.showMessage('新项目尚未保存；请保存为独立 .sgene。'+'；'.join(result.warnings))
        return session

    def _on_length_edit(self, kind):
        self._refresh_molecule_transform_actions()
        action = self._insert_sequence_action if kind == "insert" else self._delete_sequence_action
        if not action.isEnabled():
            return
        token = self._design_context_token()
        selection = self._seq_view._selection
        dialog = LengthEditDialog(self._record, self._project_state, self._design_workspace,
                                  kind, selection, self)
        if confirm_edit(dialog) != QDialog.DialogCode.Accepted or token != self._design_context_token():
            return
        self._run_molecule_transform(dialog.operation())

    def _visible_primer_dicts(self, workspace=None):
        workspace = workspace if workspace is not None else self._design_workspace
        version = self._project_state.current.version_id if self._project_state else None
        return [p.view_dict() for p in workspace.primers if p.source_version == version]

    def _on_set_origin(self):
        if not self._set_origin_action.isEnabled():
            return
        token = self._design_context_token()
        selection = self._current_dna_selection()
        position, accepted = QInputDialog.getInt(
            self, "设置环状 DNA 原点", "选择成为第 1 位的碱基（1-based）：\n仅修改当前项目；可撤销并保存为 .sgene。",
            selection.start + 1 if selection else 1, 1, len(self._record), 1)
        if not accepted or token != self._design_context_token():
            return
        self._run_molecule_transform(EditOperation.rotate(position - 1, f"设置原点：原第 {position:,} 位"))

    def _on_reverse_molecule(self):
        if not self._reverse_molecule_action.isEnabled():
            return
        token = self._design_context_token()
        answer = QMessageBox.question(
            self, "全分子反向互补", "将当前 DNA 分子整体反向互补，同时迁移特征、选区和可验证的设计对象。\n"
            "历史分析结果将失效。操作可撤销；是否继续？",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Cancel)
        if answer != QMessageBox.StandardButton.Yes or token != self._design_context_token():
            return
        self._run_molecule_transform(EditOperation.reverse_complement("全分子反向互补"))

    def _run_molecule_transform(self, operation):
        try:
            return self._transform_current_molecule(operation)
        except Exception as exc:
            self._last_feedback_error = "molecule_transform_failed"
            QMessageBox.warning(self, "分子变换失败", f"{exc}\n项目已保留操作前状态。")
            return False

    def _transform_current_molecule(self, operation, *, selection_override=...):
        if self._record is None or self._project_state is None:
            raise ValueError("请先打开 DNA 项目")
        if (operation.kind == "rotate" and operation.start == 0
                and self._project_state.current.topology == "circular"):
            return False
        # Pure staging must finish before any persistent state or undo mutation.
        length_edit = operation.kind in ("insert", "delete", "replace")
        transform = edit_molecule if length_edit else transform_molecule
        result = transform(self._record, self._project_state, self._design_workspace, operation)
        self._capture_document()
        session = self._active_session
        fields = ("record", "project", "workspace", "selection", "selected_feature", "view_state",
                  "analysis_results", "search_result", "search_index", "search_original_selection",
                  "search_user_changed_selection", "extra_views")
        before = {name: getattr(session, name) for name in fields}
        selected_index = next((i for i, f in enumerate(session.record.features)
                               if f is session.selected_feature), None)
        if result.feature_indices is not None:
            selected_index = (result.feature_indices.index(selected_index)
                              if selected_index in result.feature_indices else None)
        after = dict(before)
        after.update(record=result.record, project=result.project, workspace=result.workspace,
                     selection=(selection_override if selection_override is not ... else
                                map_edit_selection(session.selection, result.project.current, len(session.record)) if length_edit
                                else map_selection(session.selection, len(session.record), operation)),
                     selected_feature=result.record.features[selected_index] if selected_index is not None else None,
                     view_state={**session.view_state, "scroll": 0,
                                 "tab": min(session.view_state.get("tab", 0), 2)},
                     analysis_results={"invalidated": {"status": "stale", "reason": operation.description or operation.kind,
                                                        "keys": list(session.analysis_results)}},
                     search_result=None, search_index=None, search_original_selection=None,
                     search_user_changed_selection=False, extra_views=[])

        def apply(snapshot):
            if self._active_session is not session:
                raise RuntimeError("分子变换命令不属于当前文档")
            previous = {name: getattr(session, name) for name in fields}
            switching = self._switching_session
            try:
                self._switching_session = True
                for name, value in snapshot.items():
                    setattr(session, name, value)
                self._render_document()
                self._switching_session = switching
                # Queries keep their meaning, but cached coordinates never do.
                if snapshot["search_result"] is None and session.view_state.get("query"):
                    selected = session.selection
                    self._on_sequence_search_requested(session.view_state["query"], session.view_state.get("reverse", True))
                    if selected:
                        self._seq_view.set_selection(*selected)
                    else:
                        self._seq_view.clear_selection()
                if session.selection:
                    self._seq_view.scroll_to_base(session.selection[0])
                self._update_modified_state()
            except Exception:
                self._switching_session = True
                for name, value in previous.items():
                    setattr(session, name, value)
                self._render_document()
                raise
            finally:
                self._switching_session = switching
            # Increment even on undo so obsolete analysis callbacks stay obsolete.
            self._activation_generation += 1
            self._close_fish_design_dialogs()
            self._schedule_session_checkpoint()

        command = CallableCommand(operation.description or operation.kind,
                                  redo=lambda: apply(after), undo=lambda: apply(before))
        self._execute_document_command(command)
        self._refresh_undo_redo_actions()
        details = "；".join(result.warnings)
        self._log_action(f"{command.description}；历史分析结果已失效" + (f"；{details}" if details else ""))
        self._status_bar.showMessage(f"{command.description}；可撤销，保存 .sgene 保留项目版本。"
                                     + (details or "历史分析结果已失效；可验证的引物与 FISH 来源已迁移。"))
        return True

    def _update_window_title(self):
        self._refresh_document_tabs()
        if self._active_session.preview:
            doc = self._active_session.preview
            mode = "可编辑" if doc.editable else "只读"
            self.setWindowTitle(f"SproutGene — {doc.record.id}  ·  {doc.label}  ·  {mode}" + (" *" if self._is_modified() else ""))
            return
        if self._current_file:
            suffix = " *" if self._is_modified() else ""
            self.setWindowTitle(
                f"SproutGene — {os.path.basename(self._current_file)}{suffix}"
            )
        elif self._fish_workspace_mode:
            suffix = " *" if self._is_modified() else ""
            self.setWindowTitle(f"SproutGene — RNA-FISH 工作区{suffix}")
        elif self._record is not None:
            suffix = " *" if self._is_modified() else ""
            self.setWindowTitle(f"SproutGene — {self._display_name()}{suffix}")
        else:
            self.setWindowTitle(f"SproutGene v{sproutgene.__version__} — DNA、RNA 与蛋白质")

    def _is_modified(self) -> bool:
        return self._active_session.dirty

    _feature_signature = staticmethod(feature_signature)

    def _update_modified_state(self):
        self._refresh_tools()
        self._update_window_title()
        self._refresh_document_tabs()
        self._schedule_session_checkpoint()

    def _on_clear_recent(self):
        settings.clear_recent_files()
        self._refresh_recent_files_menu()

    # ------------------------------------------------------------------
    # G4: document ownership, navigation and recovery
    # ------------------------------------------------------------------

    def _refresh_window_actions(self):
        if not hasattr(self,'_move_window_action'):
            return
        self._move_window_action.setEnabled(bool(self._sessions) and not self._window_group.busy)
        self._merge_windows_action.setEnabled(len(self._window_group.windows)>1 and not self._window_group.busy)
        self._window_switch_menu.clear()
        for index,window in enumerate(self._window_group.windows,1):
            action=self._window_switch_menu.addAction(f'{index}：{window.windowTitle()}')
            action.setCheckable(True);action.setChecked(window is self)
            action.triggered.connect(lambda checked=False,w=window:self._window_group.activate(w))

    def _on_move_document_window(self):
        try:
            return self._window_group.move_current(self)
        except Exception as exc:
            self._last_feedback_error='window_transfer_failed'
            QMessageBox.warning(self,'移动窗口失败',f'{exc}\n项目及原窗口仍保留。')
            return False

    def _on_merge_document_windows(self):
        try:
            return self._window_group.merge_into(self)
        except Exception as exc:
            self._last_feedback_error='window_merge_failed'
            QMessageBox.warning(self,'合并窗口失败',f'{exc}\n原窗口和文档布局仍保留。')
            return False

    def _install_document_layout(self,sessions,active):
        self._invalidate_consensus_dialog('文档移动或窗口合并')
        switching=self._switching_session
        self._switching_session=True
        try:
            self._sessions=list(sessions)
            self._active_session=active if active in self._sessions else DocumentSession(owner=self)
            self._activation_generation+=1
            self._close_fish_design_dialogs()
            self._document_tabs.blockSignals(True)
            try:
                while self._document_tabs.count():self._document_tabs.removeTab(0)
                for session in self._sessions:
                    session.owner=self
                    self._document_tabs.addTab('')
                self._document_tabs.setCurrentIndex(self._sessions.index(self._active_session) if self._sessions else -1)
            finally:self._document_tabs.blockSignals(False)
            self._render_document()
        finally:self._switching_session=switching

    def _execute_document_command(self,command):
        if self._active_session.preview is not None:
            return False
        from sproutgene.core.document_session import capture_state,DocumentStateCommand
        self._capture_document()
        session=self._active_session
        before=capture_state(session)
        try:
            command.redo()
            self._capture_document()
            after=capture_state(session)
        except Exception:
            self._apply_document_snapshot(session,before)
            raise
        session.undo_stack.record_applied(DocumentStateCommand(session,command.description,before,after))
        self._refresh_tools()
        self._refresh_undo_redo_actions()

    def _apply_document_snapshot(self,session,snapshot):
        from sproutgene.core.document_session import capture_state,restore_object_identity
        if session.owner is not self or session is not self._active_session:
            raise RuntimeError('撤销命令不属于当前窗口的活动文档')
        previous=capture_state(session)
        switching=self._switching_session
        try:
            self._switching_session=True
            for name,value in restore_object_identity(snapshot).items():
                setattr(session,name,value)
            self._render_document()
            self._switching_session=switching
            if session.search_result is None and session.view_state.get('query'):
                selection=session.selection
                self._on_sequence_search_requested(session.view_state['query'],session.view_state.get('reverse',True))
                self._seq_view.set_selection(*selection) if selection else self._seq_view.clear_selection()
            self._update_modified_state()
        except Exception:
            self._switching_session=True
            for name,value in restore_object_identity(previous).items():
                setattr(session,name,value)
            self._render_document()
            raise
        finally:self._switching_session=switching
        self._activation_generation+=1
        self._refresh_tools()
        self._invalidate_consensus_dialog('文档撤销/重做')
        self._close_fish_design_dialogs()
        self._schedule_session_checkpoint()

    def _refresh_document_tabs(self):
        if not hasattr(self, "_document_tabs"):
            return
        for i, session in enumerate(self._sessions):
            label = (os.path.basename(session.path) if session.path else
                     display_name(session.record, number=i + 1) if session.record is not None else "RNA-FISH 工作区")
            if session.preview:
                mode = "可编辑" if session.editable_molecule else "只读"
                label = f"{session.preview.label}  ·  {session.preview.record.id}  ({mode})"
            self._document_tabs.setTabText(i, label + (" *" if session.dirty else ""))
            self._document_tabs.setTabToolTip(i, session.path or "未保存的项目")
        self._document_tabs.setVisible(bool(self._sessions))
        for button in self._view_buttons.values():
            button.setVisible(bool(self._sessions))
        self._welcome.setVisible(not self._sessions)
        reading = self._active_session.preview is not None
        self._browser.setVisible(reading)
        self._cds_browser.sync()
        self._molecule_editor.sync()
        self._tab_widget.setVisible(bool(self._sessions) and not reading)
        self._workspace_bar.setVisible(bool(self._sessions) and not reading)
        self._window_group.refresh_actions()
        for name in ("_save_all_action", "_close_document_action", "_close_all_action"):
            action = getattr(self, name, None)
            if action is not None:
                action.setEnabled(bool(self._sessions))
        from sproutgene.ui.html_import_source_dialog import SOURCE_KEY
        action = getattr(self, "_html_import_source_action", None)
        if action is not None:
            action.setEnabled(self._record is not None and SOURCE_KEY in self._record.annotations)

    def _capture_document(self):
        session = self._active_session
        if session not in self._sessions:
            return
        if session.preview:
            if self._browser.doc is session.preview:
                session.view_state = self._browser.snapshot()
            return
        if self._sequence_search_bar._request_timer.isActive():
            self._sequence_search_bar._emit_search_requested()
        session.selection = self._seq_view._selection
        session.history = list(self._history_panel._history)
        session.extra_views = [(self._tab_widget.widget(i), self._tab_widget.tabText(i))
                               for i in range(3, self._tab_widget.count())]
        panel = self._enzyme_panel
        session.view_state = dict(
            tab=self._focus_tab if self._focus_reading else self._tab_widget.currentIndex(),
            layout_version=1,
            docks=[self._focus_restore_visibility.get(panel, not panel.isHidden())
                   for panel in (self._enzyme_panel, self._history_panel)],
            query=self._sequence_search_bar.query_text,
            reverse=self._sequence_search_bar.include_reverse_complement,
            search_visible=not self._sequence_search_bar.isHidden(),
            scroll=self._seq_view.verticalScrollBar().value(),
            selected_enzymes=sorted(panel.selected_enzyme_names()),
            enzyme_filter=panel._filter_mode, enzyme_query=panel._search_input.text(),
            enzyme_group=panel._active_group,
        )
        session.analysis_results["digest"] = (
            list(panel._fragments),
            [panel._fragment_table.cellWidget(i, 0).isChecked()
             for i in range(panel._fragment_table.rowCount())],
        )

    def _open_typed_file(self, kind):
        path, _ = QFileDialog.getOpenFileName(
            self, f"打开{LABELS[kind]}文件", "",
            "FASTA / GenBank (" + " ".join("*" + ext for ext in READABLE) + ")")
        if path:
            self._open_file(path, interactive=True, requested_kind=kind)

    def _show_molecule_example(self, kind):
        from sproutgene.core.molecule_type import Preview, records
        from sproutgene.ui.help_center import ASSET_ROOT

        for session in self._sessions:
            doc = session.preview
            if doc and doc.kind == kind and doc.source == "内置示例":
                self._activate_document(session)
                self._browser.tabs.setCurrentIndex(2)
                return
        name = "protein.gb" if kind == "PROTEIN" else "RNA.gb"
        try:
            items, _ = records(ASSET_ROOT / "examples" / name)
            doc = Preview(items[0], kind, source="内置示例")
        except (ValueError, OSError, IndexError) as exc:
            QMessageBox.warning(self, "示例读取失败", str(exc))
            return
        self._add_document(DocumentSession(preview=doc, view_state={"tab": 2}))

    def _paste_preview(self, *, kind=None):
        from sproutgene.core.molecule_type import Preview
        from Bio.SeqRecord import SeqRecord
        title = f"粘贴{LABELS[kind]}序列" if kind else "临时预览"
        value, ok = QInputDialog.getMultiLineText(self, title, "粘贴一条纯序列，关闭后不会恢复")
        if not ok:
            return
        if kind is None:
            labels = list(LABELS.values())
            name, ok = QInputDialog.getItem(self, "分子类型", "按下列类型浏览", labels, 1, False)
            if not ok:
                return
            kind = list(LABELS)[labels.index(name)]
        try:
            rec = SeqRecord(Seq("".join(value.split())),id="粘贴预览",description="临时序列")
            doc = Preview(rec, kind)
        except ValueError as exc:
            QMessageBox.warning(self,"无法预览",str(exc))
            return
        self._add_document(DocumentSession(preview=doc))

    def _render_document(self):
        for action in self._preview_disabled:
            action.setEnabled(True)
        self._preview_disabled.clear()
        session = self._active_session
        state = session.view_state
        if self._focus_reading:
            self._focus_reading = False
            self._focus_restore_visibility.clear()
            self._focus_reading_action.setChecked(False)
        docks = state.get("docks") if state.get("layout_version") == 1 else None
        if not isinstance(docks, list) or len(docks) != 2 or not all(type(v) is bool for v in docks):
            docks = [False, False]
        self._history_panel.setVisible(docks[1])
        if "enzyme_filter" not in state:
            preferences = settings.get_enzyme_panel_preferences()
            state = {**state, "enzyme_filter": preferences["filter_mode"],
                     "enzyme_group": preferences["active_group"]}
        while self._tab_widget.count() > 3:
            self._tab_widget.removeTab(3)
        for widget, label in session.extra_views:
            self._tab_widget.addTab(widget, label)
        self._sequence_search_bar._request_timer.stop()
        self._sequence_search_bar._input.blockSignals(True)
        self._sequence_search_bar._input.setPlainText(state.get("query", ""))
        self._sequence_search_bar._input.blockSignals(False)
        self._sequence_search_bar._reverse_complement.blockSignals(True)
        self._sequence_search_bar._reverse_complement.setChecked(state.get("reverse", True))
        self._sequence_search_bar._reverse_complement.blockSignals(False)
        self._sequence_search_bar.setVisible(bool(state.get("search_visible", False)) and self._record is not None)
        self._history_panel._history = list(session.history)
        self._history_panel._model.set_entries(reversed(session.history))
        panel = self._enzyme_panel
        panel._selection_override = set(state["selected_enzymes"]) if "selected_enzymes" in state else None
        panel._active_group = state.get("enzyme_group", "")
        panel._filter_mode = state.get("enzyme_filter", "all")
        if panel._filter_combo.findData(panel._filter_mode) < 0:
            panel._filter_mode = "all"
        panel._filter_combo.blockSignals(True)
        panel._filter_combo.setCurrentIndex(panel._filter_combo.findData(panel._filter_mode))
        panel._filter_combo.blockSignals(False)
        panel._search_input.blockSignals(True)
        panel._search_input.setText(state.get("enzyme_query", ""))
        panel._search_input.blockSignals(False)
        panel._refresh_group_combo()
        self._selection_info_bar.clear()
        self._sequence_overview.set_ranges(())
        self._replace_sequence_action.setEnabled(False)
        if self._record is None:
            self._plasmid_view.set_plasmid(0, [], [], name="", seq="")
            self._sequence_overview.set_data(0, [], [])
            if self._fish_workspace_mode:
                self._show_fish_workspace()
            else:
                self._feature_browser.set_document(None)
                self._info_view.clear()
                self._seq_view.set_sequence("", [])
                panel.set_enzyme_data([], 0, "", circular=False)
                panel.hide()
                self._design_panel.refresh(DesignWorkspace())
                self._tab_widget.setCurrentIndex(0)
                self._tab_widget.setTabEnabled(1, False)
                self._tab_widget.setTabEnabled(2, False)
        else:
            record = self._record
            enzymes = self._find_common_enzymes(record, include_noncutters=True)
            self._refresh_info()
            self._seq_view.set_sequence(str(record.seq), record.features, cut_sites=enzymes,
                                        primers=self._visible_primer_dicts())
            self._sequence_overview.set_data(len(record), record.features, self._seq_view._cut_site_infos)
            self._plasmid_view.set_plasmid(len(record), record.features, enzymes,
                                          name=self._display_name(), seq=str(record.seq))
            panel.set_enzyme_data(enzymes, len(record), str(record.seq),
                                 circular=record.annotations.get("topology", "circular") != "linear")
            if "selected_enzymes" not in state and panel._active_group:
                panel.apply_group(panel._active_group)
            digest = session.analysis_results.get("digest")
            if digest is not None:
                fragments, checked = digest
                panel._fragments = list(fragments)
                panel._refresh_fragment_table()
                for i, value in enumerate(checked):
                    if i < panel._fragment_table.rowCount():
                        panel._fragment_table.cellWidget(i, 0).setChecked(value)
            self._seq_view.set_selected_enzyme_names(panel.selected_enzyme_names())
            self._plasmid_view.set_selected_enzyme_names(panel.selected_enzyme_names())
            panel.setVisible(docks[0])
            self._tab_widget.setTabEnabled(1, True)
            self._tab_widget.setTabEnabled(2, True)
            circular = str(record.annotations.get("topology", "")).lower() == "circular"
            tab = state.get("tab", 2 if circular else 1)
            self._tab_widget.setCurrentIndex(tab if isinstance(tab, int) and 0 <= tab < self._tab_widget.count() else 0)
            self._design_panel.refresh(self._design_workspace,
                                      current_version=self._project_state.current.version_id,
                                      primer_provenance=self._primer_provenance())
            self._set_selected_feature(session.selected_feature)
            if session.selection:
                self._seq_view.set_selection(*session.selection)
            if session.search_result is not None:
                self._seq_view.set_search_matches(session.search_result.matches, session.search_index)
                self._sequence_overview.set_search_matches(session.search_result.matches, session.search_index)
                self._sequence_search_bar.set_result(session.search_result, session.search_index)
                if session.search_index is not None:
                    self._plasmid_view.set_search_match(session.search_result.matches[session.search_index])
            else:
                self._sequence_search_bar.set_result(None)
            self._seq_view.verticalScrollBar().setValue(state.get("scroll", 0))
        self._refresh_selection_copy_actions()
        self._sequence_search_action.setEnabled(self._record is not None)
        self._save_action.setEnabled(session.has_document and (session.preview is None or session.editable_molecule))
        self._save_as_action.setEnabled(session.has_document and (session.preview is None or session.editable_molecule))
        self._refresh_undo_redo_actions()
        self._update_translation_bar()
        self._update_window_title()
        if session.preview and not self._browser.doc:
            self._restore_design_panel = not self._design_panel.isHidden()
            self._design_panel.hide()
        elif not session.preview and self._browser.doc:
            self._design_panel.setVisible(self._restore_design_panel)
        if session.preview or self._browser.doc:
            self._browser.bind(session.preview, state)
        if session.preview:
            self._preview_disabled = [a for a in self._dna_actions if a.isEnabled()]
            for action in self._preview_disabled:
                action.setEnabled(False)
            self._status_bar.showMessage(session.path or ("独立文档 · 尚未保存" if session.editable_molecule
                                         else f"{session.preview.source} · 临时只读预览，关闭后不会恢复"))
            return
        self._status_bar.showMessage(
            f"RNA-FISH 工作区：{session.path or '未保存的项目'}" if session.fish_mode else
            f"当前项目：{session.path or '未保存的项目'}" if session.has_document else "就绪")

    def _activate_document(self, session, *, capture=True):
        if session is self._active_session and session in self._sessions:
            return
        if capture:
            self._capture_document()
        old = self._active_session
        self._sequence_search_bar._request_timer.stop()
        self._switching_session = True
        self._active_session = session
        self._activation_generation += 1
        self._invalidate_consensus_dialog('切换文档')
        self._close_fish_design_dialogs()
        try:
            self._render_document()
        except Exception:
            self._active_session = old
            self._render_document()
            raise
        finally:
            self._switching_session = False
            self._refresh_tools()
        self._document_tabs.blockSignals(True)
        self._document_tabs.setCurrentIndex(self._sessions.index(session) if session in self._sessions else -1)
        self._document_tabs.blockSignals(False)
        self._schedule_session_checkpoint()

    def _add_document(self, session):
        session.owner = self
        self._sessions.append(session)
        self._document_tabs.blockSignals(True)
        self._document_tabs.addTab("")
        self._document_tabs.blockSignals(False)
        try:
            self._activate_document(session)
        except Exception:
            self._sessions.remove(session)
            self._document_tabs.blockSignals(True)
            self._document_tabs.removeTab(self._document_tabs.count() - 1)
            self._document_tabs.blockSignals(False)
            self._refresh_document_tabs()
            raise

    def _on_document_tab_changed(self, index):
        if 0 <= index < len(self._sessions):
            self._activate_document(self._sessions[index])

    def _on_document_tab_moved(self, old, new):
        session = self._sessions.pop(old)
        self._sessions.insert(new, session)
        self._schedule_session_checkpoint()

    def _cycle_document(self, direction):
        if self._sessions:
            current = self._sessions.index(self._active_session)
            self._document_tabs.setCurrentIndex((current + direction) % len(self._sessions))

    def _on_save_all(self):
        if any(w._save_in_progress for w in self._window_group.windows):
            return False
        original = self._active_session
        try:
            for session in tuple(self._sessions):
                if session.preview is not None and not session.editable_molecule:
                    continue
                if session.dirty or not session.path:
                    self._activate_document(session)
                    if not self._on_save():
                        return False
            return True
        finally:
            self._activate_document(original)
            self._refresh_document_tabs()

    def _preflight_close(self, sessions):
        if any(w._save_in_progress for w in self._window_group.windows):
            return False
        original = self._active_session
        try:
            for session in tuple(sessions):
                self._activate_document(session)
                if not self._confirm_discard_changes():
                    return False
            return True
        finally:
            self._activate_document(original)

    def _close_document(self, index=None):
        if index is None or isinstance(index, bool):
            index = self._sessions.index(self._active_session) if self._sessions else -1
        if not 0 <= index < len(self._sessions):
            return False
        self._capture_document()
        session = self._sessions[index]
        if not self._preflight_close([session]):
            return False
        was_active = session is self._active_session
        self._document_tabs.blockSignals(True)
        self._sessions.pop(index)
        self._document_tabs.removeTab(index)
        self._document_tabs.blockSignals(False)
        if was_active:
            replacement = self._sessions[min(index, len(self._sessions) - 1)] if self._sessions else DocumentSession()
            self._activate_document(replacement, capture=False)
        else:
            self._document_tabs.blockSignals(True)
            self._document_tabs.setCurrentIndex(self._sessions.index(self._active_session))
            self._document_tabs.blockSignals(False)
        self._dispose_document(session)
        self._refresh_document_tabs()
        self._schedule_session_checkpoint()
        return True

    @staticmethod
    def _dispose_document(session):
        widgets=[widget for widget,_ in session.extra_views]
        for command in session.undo_stack._undo_stack+session.undo_stack._redo_stack:
            if hasattr(command,'retained_widgets'):widgets+=command.retained_widgets()
        for widget in set(widgets):widget.deleteLater()
        session.undo_stack.clear()
        session.owner=None

    def _close_all_documents(self):
        self._capture_document()
        if not self._preflight_close(self._sessions):
            return False
        closed = list(self._sessions)
        self._sessions.clear()
        self._document_tabs.blockSignals(True)
        while self._document_tabs.count():
            self._document_tabs.removeTab(0)
        self._document_tabs.blockSignals(False)
        self._activate_document(DocumentSession(), capture=False)
        for session in closed:
            self._dispose_document(session)
        self._refresh_document_tabs()
        self._schedule_session_checkpoint()
        return True

    def _schedule_session_checkpoint(self):
        if (self._recovery_enabled and not self._window_group.update_locked
                and not self._window_group.update_handoff and not self._switching_session
                and not self._recovery_pending and not self._restoring_session
                and not self._window_group.busy and not any(w._recovery_pending or w._restoring_session for w in self._window_group.windows)):
            if self._sessions:
                self._recovery_armed = True
            if self._recovery_armed:
                self._recovery_timer.start()

    def _checkpoint_session(self, *, for_exit=False):
        if any(w._save_in_progress for w in self._window_group.windows):
            return False  # Do not re-enter synchronous recovery I/O while saving.
        self._capture_document()
        try:
            self._window_group.checkpoint(self, for_exit=for_exit)
            return True
        except Exception as exc:
            self._last_feedback_error = "session_recovery_failed"
            self._status_bar.showMessage(f"会话恢复记录保存失败：{exc}；项目仍保留在当前窗口")
            return False

    def _offer_session_restore(self):
        try:
            if not os.path.isfile(os.path.join(self._recovery_root, "manifest.json")):
                return
            choice = QMessageBox.question(self, "恢复上次会话", "发现本地会话记录，是否恢复上次打开的项目？",
                                          QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                                          QMessageBox.StandardButton.Yes)
            if choice == QMessageBox.StandardButton.Yes:
                self._restore_session()
        finally:
            self._recovery_pending = False
            self._schedule_session_checkpoint()

    def _restore_session(self):
        group=self._window_group
        if group.busy:return 0
        group.busy=True;self._restoring_session=True
        try:
            group._stop_timers()
            sessions,active_id,errors=session_recovery.restore(self._recovery_root,load_document=self._load_document)
            existing={s.session_id for w in group.windows for s in w._sessions}
            candidates=[]
            for session in sessions:
                if session.session_id in existing or (session.path and group.find_path(session.path)):
                    continue
                candidates.append(session)
            if not candidates and any(w._sessions for w in group.windows):
                if errors:
                    QMessageBox.warning(self,"部分会话未恢复","\n".join(errors))
                return 0
            try:layout,active_window,layout_errors=session_recovery.restore_layout(self._recovery_root,sessions)
            except Exception as exc:layout,active_window,layout_errors=[],None,[] if not sessions else [str(exc)]
            errors+=layout_errors
            restored=[]
            by_id={s.session_id:s for s in candidates}
            assigned=set()
            if layout:
                for index,entry in enumerate(layout):
                    window=next((w for w in group.windows if w._window_id==entry['id']),None)
                    if window is None:
                        window=self if index==0 and not self._sessions else group.new_window(self)
                        window._window_id=entry['id']
                    window.resize(*entry['size'])
                    for sid in entry['documents']:
                        if sid not in by_id:continue
                        try:
                            window._add_document(by_id[sid]);restored.append(by_id[sid]);assigned.add(sid)
                            window._restore_document_search()
                        except Exception as exc:errors.append(f'文档界面恢复失败：{exc}')
                    active=next((s for s in window._sessions if s.session_id==entry.get('active_id')),None)
                    if active:window._activate_document(active)
                    if window is not self:window.show()
                for session in candidates:
                    if session.session_id not in assigned and not any(session in w._sessions for w in group.windows):
                        try:self._add_document(session);restored.append(session);self._restore_document_search()
                        except Exception as exc:errors.append(f'文档界面恢复失败：{exc}')
                active=next((w for w in group.windows if w._window_id==active_window),self)
                group.active=active
                if active is not self:group.activate(active)
            else:
                for session in candidates:
                    try:self._add_document(session);restored.append(session);self._restore_document_search()
                    except Exception as exc:errors.append(f'文档界面恢复失败：{exc}')
                active=next((s for s in self._sessions if s.session_id==active_id),None)
                if active:self._activate_document(active)
            if errors:QMessageBox.warning(self,'部分会话未恢复','\n'.join(errors))
            self._status_bar.showMessage(f'已恢复 {len(restored)} 个项目、{len(group.windows)} 个窗口；撤销历史从本次会话重新开始'
                                         if restored else '没有可恢复的新项目')
            return len(restored)
        finally:
            self._restoring_session=False;group.busy=False;group.refresh_actions()
            for w in group.windows:w._schedule_session_checkpoint()

    def _restore_document_search(self):
        if self._active_session.preview:
            return
        session=self._active_session
        if self._record is not None and session.view_state.get('query'):
            selection=session.selection
            self._on_sequence_search_requested(session.view_state['query'],session.view_state.get('reverse',True))
            self._seq_view.set_selection(*selection) if selection else self._seq_view.clear_selection()

    def _clear_session_recovery(self):
        self._window_group._stop_timers()
        try:
            session_recovery.clear(self._recovery_root)
            self._status_bar.showMessage("已清除会话恢复记录；打开的项目仍可继续编辑")
        except OSError as exc:
            QMessageBox.warning(self, "清除失败", str(exc))


    # ------------------------------------------------------------------
    # 文件操作
    # ------------------------------------------------------------------

    def _on_export_map(self):
        if self._active_session.preview:
            return self._molecule_editor.export_map()
        if self._record is None or not len(self._record.seq):
            return
        try:
            snapshot = export_snapshot(self._plasmid_view)
            try:
                dialog = MapExportDialog(snapshot.scene().sceneRect(), snapshot.display_stats, self)
            finally:
                snapshot.close()
                snapshot.deleteLater()
        except Exception as exc:
            self._last_feedback_error = "map_export_failed"
            QMessageBox.warning(self, "图谱导出失败", str(exc))
            return
        try:
            if confirm_edit(dialog) != QDialog.DialogCode.Accepted:
                return
            options = dialog.options()
        finally:
            dialog.deleteLater()
        stem = os.path.splitext(os.path.basename(self._current_file or self._record.name))[0]
        directory = os.path.dirname(self._current_file) if self._current_file else ""
        filepath, _ = QFileDialog.getSaveFileName(
            self, "保存完整图谱", os.path.join(directory, stem + "." + options.format),
            f"{options.format.upper()} 图谱 (*.{options.format})",
        )
        if not filepath:
            return
        if not os.path.splitext(filepath)[1]:
            filepath += "." + options.format
        try:
            result = export_map(self._plasmid_view, filepath, options)
        except Exception as exc:
            self._last_feedback_error = "map_export_failed"
            QMessageBox.warning(self, "图谱导出失败", str(exc))
            self._status_bar.showMessage("图谱导出失败")
            return
        self._status_bar.showMessage(f"已导出完整图谱：{filepath}")
        self._log_action(f"导出完整图谱 {result['format'].upper()}：{os.path.basename(filepath)}")

    def _on_open_file(self):
        filepath, _ = QFileDialog.getOpenFileName(
            self, "打开序列文件", "",
            "序列文件 (*.gb *.gbk *.gbff *.gp *.gpff *.fasta *.fa *.faa *.frn *.fna *.dna *.sgene);;"
            "GenBank (*.gb *.gbk);;FASTA (*.fasta *.fa);;"
            "SnapGene (*.dna);;SproutGene (*.sgene);;所有文件 (*)",
        )
        if filepath:
            self._open_file(filepath, interactive=True)

    def _on_html_import_source(self):
        from sproutgene.ui.html_import_source_dialog import HtmlImportSourceDialog, SOURCE_KEY
        if self._record is None or SOURCE_KEY not in self._record.annotations:
            return
        try:
            return present(self, ("html_source", DocumentSource.capture(self)),
                lambda: HtmlImportSourceDialog(self, deepcopy(self._record.annotations[SOURCE_KEY]),
                    document_name=self._record.name, current_modified=self._is_modified()))
        except ValueError as error:
            QMessageBox.warning(self, "无法查看导入文字来源", str(error))

    def _confirm_discard_changes(self) -> bool:
        """关闭文档前，只有保存成功或明确放弃才允许继续。"""
        if not self._is_modified():
            return True
        label = (os.path.basename(self._current_file) if self._current_file else
                 self._active_session.preview.record.id if self._active_session.editable_molecule else
                 self._record.name if self._record is not None else 'RNA-FISH 工作区')
        choice = QMessageBox.question(
            self, "未保存的修改", f"{label} 有未保存的修改。是否先保存？",
            QMessageBox.StandardButton.Save
            | QMessageBox.StandardButton.Discard
            | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Save,
        )
        if choice == QMessageBox.StandardButton.Save:
            return self._on_save()
        return choice == QMessageBox.StandardButton.Discard

    def _template_dna_available(self):
        return bool(self._record is not None and len(self._record) and self._project_state is not None
                    and not self._fish_workspace_mode)

    def _template_source_available(self, kind):
        return self._template_dna_available() and bool(
            self._current_dna_selection() if kind == "selection" else self._record.features)

    def _refresh_template_actions(self):
        if not hasattr(self, "_template_match_action"):return
        self._template_match_action.setEnabled(self._template_dna_available())
        self._selection_template_action.setEnabled(self._template_source_available("selection"))
        self._feature_template_action.setEnabled(self._template_dna_available() and self._selected_feature is not None)
        self._consensus_action.setEnabled(self._template_dna_available())
        self._consensus_history_action.setEnabled(self._record is not None and 'sproutgene_consensus' in self._record.annotations)

    def _consensus_context(self):
        from sproutgene.core.sanger_consensus_models import TaskContext
        import hashlib
        if not self._template_dna_available():return None
        raw=self._record.annotations.get('sproutgene_consensus_workspace')
        revision=raw.get('revision') if isinstance(raw,dict) else 'unavailable' if raw is not None else 0
        return TaskContext(self._project_state.project_id,self._project_state.current.version_id,
            sequence_digest(str(self._record.seq).upper()),self._active_session.session_id,self._window_id,
            f'{self._activation_generation}:{revision}:{hashlib.sha256(repr((feature_signature(self._record.features),tuple(f.id for f in self._record.features),self._record.annotations.get("topology","linear"))).encode("utf-8")).hexdigest()}')

    def _consensus_source(self):
        from sproutgene.core.sanger_consensus_models import ReferenceSnapshot
        from sproutgene.core.sanger_consensus_workspace import workspace_from_record
        from sproutgene.core.sgene_format import _serialize_feature
        if not self._template_dna_available():raise ValueError('请先打开有参考序列的 DNA 项目')
        project=self._project_state
        reference=ReferenceSnapshot.create(str(self._record.seq).upper(),project_id=project.project_id,
            version_id=project.current.version_id,topology=project.current.topology,
            features=tuple(_serialize_feature(f,i) for i,f in enumerate(self._record.features)))
        return reference,self._consensus_context(),workspace_from_record(self._record)

    def _on_sanger_consensus(self,checked=False,*,history=False):
        if self._active_session.preview is not None:
            return False
        from sproutgene.ui.sanger_consensus_dialog import SangerConsensusDialog
        from sproutgene.core.sanger_consensus import ConsensusRun
        if not self._template_dna_available():return None
        if self._consensus_dialog is not None:
            old=self._consensus_dialog
            if not old.running and (old.readonly!=history or old._invalid):old.close()
            else:
                old.show();old.raise_();return old
        try:
            run=ConsensusRun.from_dict(self._record.annotations['sproutgene_consensus']) if history else None
            dialog=SangerConsensusDialog(source_provider=self._consensus_source,current_context=self._consensus_context,
                commit_callback=self._commit_consensus_workspace,save_callback=self._save_consensus_product,
                history_run=run,history_current=bool(run and run.product and run.product.is_current_project(self._project_state)),parent=self)
            self._consensus_dialog=dialog
            def locate(position):
                if dialog._context!=self._consensus_context() or dialog._invalid:return
                if run and run.product:
                    if not run.product.is_current_project(self._project_state):return
                    position=next((i for i,m in enumerate(run.product.mapping) if m.reference0==position),-1)
                elif dialog.result and dialog.result.mapping_run.reference!=self._consensus_source()[0]:return
                self._on_alignment_reference_coordinate(position)
            dialog.reference_selected.connect(locate)
            def finished():
                if self._consensus_dialog is dialog:self._consensus_dialog=None
                dialog.deleteLater()
            dialog.finished.connect(finished)
            dialog.show();return dialog
        except Exception as exc:
            QMessageBox.warning(self,'共识证据不可用',f'{exc}\n原始归档保留，不覆盖历史。')
            return None

    def _commit_consensus_workspace(self,workspace,context,description):
        from sproutgene.core.sanger_consensus_workspace import ConsensusWorkspace,WORKSPACE_KEY
        if context!=self._consensus_context():raise ValueError('当前文档或共识请求已变化')
        if self._has_running_consensus_tasks():raise ValueError('任务仍在运行')
        # Typed workspace came from the worker; archive only JSON in the document.
        if not isinstance(workspace,ConsensusWorkspace):raise ValueError('工作区类型错误')
        payload=workspace.to_dict()
        def apply():
            self._record.annotations[WORKSPACE_KEY]=deepcopy(payload)
            self._update_modified_state()
        self._execute_document_command(CallableCommand(description,redo=apply,undo=lambda:None))
        self._update_modified_state();self._log_action(description)

    def _has_running_consensus_tasks(self,cancel=False):
        dialog=self._consensus_dialog
        running=dialog is not None and dialog.running
        if running and cancel:dialog.cancel()
        return running

    def _invalidate_consensus_dialog(self,reason):
        if self._consensus_dialog is not None:self._consensus_dialog.invalidate(reason)

    def _save_consensus_product(self,workspace,context,filepath=None):
        from pathlib import Path
        from tempfile import NamedTemporaryFile
        from sproutgene.core.sanger_consensus_product import product_record
        from sproutgene.core.sanger_consensus_workspace import workspace_from_record
        if context!=self._consensus_context() or workspace!=workspace_from_record(self._record):raise ValueError('文档或输入条件已变化，请重新计算')
        run=workspace.current_run
        if not run or not run.can_save or run.mapping_run.reference!=self._consensus_source()[0]:raise ValueError('旧结果、待复核或不完整结果不能保存产物')
        if filepath is None:
            filepath,_=QFileDialog.getSaveFileName(self,'保存独立共识项目','Sanger-consensus.sgene','SproutGene (*.sgene)')
        if not filepath:return False
        if context!=self._consensus_context():raise ValueError('保存选择期间文档已变化')
        if not str(filepath).lower().endswith('.sgene'):filepath=str(filepath)+'.sgene'
        destination=Path(filepath).absolute()
        if self._window_group.find_path(str(destination)):raise ValueError('不能覆盖任何已打开项目（包括原参考）')
        stamp=lambda:(destination.stat().st_ino,destination.stat().st_mtime_ns,destination.stat().st_size) if destination.exists() else None
        before_stamp=stamp()
        record=product_record(run,context=run.mapping_run.context)
        project=SequenceProject.create(run.product.project_id,str(record.seq),'linear')
        session=DocumentSession(path=str(destination),record=record,project=project,
            saved_sequence=str(record.seq),saved_features=feature_signature(record.features),saved_project=project,view_state={'tab':1})
        original=self._active_session; temp=None; attached=False
        try:
            snapshot = deepcopy(record)
            def prepare_product():
                with NamedTemporaryFile(dir=destination.parent,prefix='.consensus-',suffix='.sgene',delete=False) as handle:
                    prepared=Path(handle.name)
                try:
                    sproutgene.save(snapshot,str(prepared),project=project)
                    return prepared
                except Exception:
                    prepared.unlink(missing_ok=True)
                    raise
            temp=self._run_save_operation(f"产物临时文件 → {destination}", prepare_product)
            if stamp()!=before_stamp:raise ValueError('目标文件在保存期间发生变化，未覆盖')
            if context!=self._consensus_context():raise ValueError('保存期间文档已变化')
            self._add_document(session);attached=True
            def commit_product():
                from sproutgene.core.save_control import save_stage, save_complete
                save_stage('prepare')
                if stamp()!=before_stamp:raise ValueError('目标文件在保存期间发生变化，未覆盖')
                save_stage('commit')
                os.replace(temp,destination)
                save_complete()
            self._run_save_operation(str(destination), commit_product)
        except Exception:
            if attached:
                index=self._sessions.index(session);self._activate_document(original,capture=False)
                self._sessions.remove(session);self._document_tabs.removeTab(index);self._dispose_document(session);self._refresh_document_tabs()
            raise
        finally:
            if temp is not None:temp.unlink(missing_ok=True)
        settings.add_recent_file(str(destination));self._refresh_recent_files_menu()
        self._update_modified_state();self._log_action('保存独立 Sanger 共识产物')
        return True

    def _template_context(self):
        record = self._record
        return (self._window_id, self._design_context_token(),
                sequence_digest(str(record.seq).upper()) if record is not None else None,
                record.annotations.get("topology", "linear") if record is not None else None,
                feature_signature(record.features) if record is not None else None,
                tuple(f.id for f in record.features) if record is not None else ())

    def _template_source(self, kind):
        if not self._template_dna_available():raise ValueError("请先打开 DNA 项目")
        token = self._template_context()
        if kind == "feature":
            feature = self._selected_feature
            if feature is None:
                labels = [f"{i+1}. {self._extract_feature_label(f) or f.type}" for i,f in enumerate(self._record.features)]
                if not labels:raise ValueError("当前项目没有特征")
                choice, accepted = QInputDialog.getItem(self, "选择来源特征", "特征", labels, 0, False)
                if not accepted:return None
                feature = self._record.features[labels.index(choice)]
            if token != self._template_context():raise ValueError("来源文档已变化，请重新选择")
            return template_from_feature(self._record, self._project_state, feature)
        selection = self._current_dna_selection()
        if selection is None:raise ValueError("请先选择有效 DNA 区间")
        labels = ["参考正向（+）", "反向互补（−）", "无方向（参考路径）"]
        direction, accepted = QInputDialog.getItem(self, "确认模板方向", "选区模板方向", labels, 0, False)
        if not accepted:return None
        if token != self._template_context() or selection != self._current_dna_selection():
            raise ValueError("来源文档或选区已变化，请重新选择")
        return template_from_selection(self._record, self._project_state, selection.start,
            selection.end % len(self._record) if selection.end > len(self._record) else selection.end,
            name=f"{self._record.name} 选区 {selection.start+1}–{(selection.end-1)%len(self._record)+1}",
            direction=(1,-1,None)[labels.index(direction)], length=selection.length)

    def _on_feature_library(self):
        if self._feature_library_dialog is None:
            dialog = FeatureLibraryDialog(self._feature_template_store, source_provider=self._template_source,
                source_available=self._template_source_available, parent=self)
            self._feature_library_dialog = dialog
            dialog.changed.connect(self._broadcast_template_library)
            def finished():
                if self._feature_library_dialog is dialog:self._feature_library_dialog = None
                dialog.deleteLater()
            dialog.finished.connect(finished)
        self._feature_library_dialog.show();self._feature_library_dialog.raise_()
        return self._feature_library_dialog

    def _on_template_source(self, kind):
        self._on_feature_library().from_source(kind)

    def _broadcast_template_library(self, snapshot):
        for window in QApplication.topLevelWidgets():
            if isinstance(window, MainWindow) and window._feature_template_store.path == self._feature_template_store.path:
                if window._feature_library_dialog is not None:window._feature_library_dialog.reload()
                if window._feature_template_match_dialog is not None:window._feature_template_match_dialog.library_changed(snapshot)

    def _template_search_source(self):
        if not self._template_dna_available():raise ValueError("请先打开 DNA 项目")
        return self._record, self._project_state

    def _template_analysis_busy(self):
        return any(not thread.wait(0) for thread in self.findChildren(QThread))

    def _on_template_match(self):
        if not self._template_dna_available():return None
        if self._feature_template_match_dialog is None:
            dialog = FeatureTemplateMatchDialog(self._feature_template_store,
                source_provider=self._template_search_source, current_context=self._template_context,
                apply_callback=self._commit_template_annotations, busy=self._template_analysis_busy,
                locate=self._seq_view.scroll_to_base, parent=self)
            self._feature_template_match_dialog = dialog
            def finished():
                if self._feature_template_match_dialog is dialog:self._feature_template_match_dialog = None
                dialog.deleteLater()
            dialog.finished.connect(finished)
        self._feature_template_match_dialog.show();self._feature_template_match_dialog.raise_()
        return self._feature_template_match_dialog

    def _has_running_template_tasks(self, cancel=False):
        dialog = self._feature_template_match_dialog
        running = dialog is not None and dialog.running
        if running and cancel:
            dialog.cancel()
            self._status_bar.showMessage("正在取消模板匹配；结束后请再关闭窗口")
        return running

    def _commit_template_annotations(self, result, selected, choices, context, snapshot):
        if not self._template_dna_available() or context != self._template_context():
            raise ValueError("当前文档、窗口或注释已变化，请重新匹配")
        if self._template_analysis_busy():raise ValueError("分析任务仍在运行，请结束后添加注释")
        import json
        result_context = json.loads(result.context_json)
        if (result_context.get("project_id") != self._project_state.project_id
                or result_context.get("version") != self._project_state.current.version_id):
            raise ValueError("匹配来源项目或版本不一致")
        if result.library != snapshot.library or result.library_sha256 != snapshot.file_sha256:
            raise ValueError("匹配结果与库快照不一致")
        # Keep the library lock until the entire document transaction finishes.
        with self._feature_template_store.checked_snapshot(snapshot):
            if context != self._template_context():raise ValueError("文档已变化，请重新匹配")
            batch = build_annotation_batch(self._record, result, selected, orientation_choices=choices,
                project_id=self._project_state.project_id, sequence_version=self._project_state.current.version_id)
            description = f"从模板批量添加 {len(batch.added)} 条注释"
            def apply():
                self._record = batch.record
                self._active_session.analysis_results = {'invalidated': {'status': 'stale', 'reason': description,
                    'keys': list(self._active_session.analysis_results)}}
                self._active_session.extra_views = []
                self._active_session.view_state['tab'] = min(self._active_session.view_state.get('tab',0),2)
                switching = self._switching_session
                try:
                    self._switching_session = True
                    self._render_document()
                finally:self._switching_session = switching
            self._execute_document_command(CallableCommand(description, redo=apply, undo=lambda:None))
        self._activation_generation += 1
        self._close_fish_design_dialogs();self._schedule_session_checkpoint()
        hidden = sum(feature_type_name(f) in self._hidden_feature_types for f in batch.added)
        self._log_action(f"{description}；重复/不可选 {batch.skipped} 条；当前隐藏 {hidden} 条")
        self._status_bar.showMessage(f"{description}（隐藏 {hidden} 条）；可撤销，保存 .sgene 保留来源快照")
        return len(batch.added)

    def _has_running_fish_tasks(self, cancel=False):
        running = [d for d in self.findChildren(FishDesignDialog) if d._worker and not d._worker.wait(0)]
        if running and cancel:
            for d in running:d.cancel()
            self._status_bar.showMessage("正在取消 FISH 筛查；结束后请再关闭窗口")
        return bool(running)

    def closeEvent(self, event):
        if self._window_group.update_locked:
            event.ignore()
            return
        if self._has_running_primer3_tasks(cancel=True):
            event.ignore()
            return
        if not self._group_closing and not self._window_group.close_window(self,prompt=self.isVisible()):
            event.ignore()
            return
        self._recovery_timer.stop()
        self._activation_generation += 1
        self._close_fish_design_dialogs()
        for dialog in (self._feature_library_dialog, self._feature_template_match_dialog,self._consensus_dialog):
            if dialog is not None:dialog.close()
        for tool in tuple(self._tools.values()):
            tool.close()
        self._window_group.remove(self)
        for session in self._sessions:self._dispose_document(session)
        super().closeEvent(event)

    @Slot(QWindow)
    def _on_focus_window(self, window):
        if (window is not None and window is self.windowHandle()
                and self in self._window_group.windows):
            self._window_group.active = self

    def _open_file(self, filepath: str, *, interactive=False, requested_kind=None) -> bool:
        if any(w._save_in_progress for w in self._window_group.windows):
            self._status_bar.showMessage("保存任务仍在运行；结束后再打开项目，现有项目可继续查看")
            return False
        filepath = os.path.abspath(os.fspath(filepath))
        existing = self._window_group.find_path(filepath)
        if existing is not None:
            owner,session = existing
            if requested_kind and (not session.preview or session.preview.kind != requested_kind):
                QMessageBox.warning(self, "文件已打开", "此文件已按其他类型打开，请先关闭原标签再重新选择。")
                return False
            owner._activate_document(session)
            if owner is not self:self._window_group.activate(owner)
            return True
        # Read and validate before changing any active-document state.
        try:
            if filepath.lower().endswith(".sgene") and not requested_kind:
                from sproutgene.core.molecule_project import load
                typed = load(filepath)
                if typed is not None:
                    self._add_document(typed)
                    settings.add_recent_file(filepath)
                    self._refresh_recent_files_menu()
                    return True
            if requested_kind and not filepath.lower().endswith(READABLE):
                raise ValueError("请使用 FASTA 或 GenBank 文件。")
            if filepath.lower().endswith(READABLE):
                from sproutgene.ui.molecule_import import choose_document
                choice = choose_document(self, filepath, interactive, requested_kind=requested_kind)
                if choice is None:
                    return False
                doc, count = choice
                if doc.kind != "DNA" or count > 1:
                    self._add_document(DocumentSession(path=filepath, preview=doc))
                    settings.add_recent_file(filepath)
                    self._refresh_recent_files_menu()
                    return True
                rec, project, workspace = doc.record, None, DesignWorkspace()
            else:
                rec, project, workspace = self._load_document(filepath)
            # Capture the declared topology before the project layer supplies a default.
            initial_tab = 2 if rec is not None and str(
                rec.annotations.get("topology", "")).lower() == "circular" else 1
            if rec is not None:
                project = project or self._new_project_for_record(rec, filepath)
                self._find_common_enzymes(rec, include_noncutters=True)
            session = DocumentSession(
                path=filepath, record=rec, project=project,
                workspace=workspace, saved_workspace=workspace, fish_mode=rec is None,
                saved_sequence=str(rec.seq) if rec is not None else None,
                saved_features=self._feature_signature(rec.features) if rec is not None else None,
                saved_project=project,
            )
            if rec is not None:
                session.view_state["tab"] = initial_tab
            self._add_document(session)
        except Exception as exc:
            self._last_feedback_error = "document_open_failed"
            QMessageBox.warning(self, "打开文件失败", str(exc))
            self._status_bar.showMessage("文件读取失败")
            return False
        settings.add_recent_file(filepath)
        self._refresh_recent_files_menu()
        self._log_action(f"打开文件: {os.path.basename(filepath)}")
        self._schedule_session_checkpoint()
        return True

    def _on_save(self) -> bool:
        if self._active_session.editable_molecule:
            return self._save_to_path(self._current_file) if self._current_file else self._on_save_as()
        if self._record is None and not self._fish_workspace_mode:
            return False
        if self._fish_workspace_mode:
            return self._save_to_path(self._current_file) if self._current_file else self._on_save_as()
        ext = os.path.splitext(self._current_file or "")[1].lower()
        if ext in (".gb", ".gbk") and (self._design_workspace != DesignWorkspace() or any(k in self._record.annotations for k in ('sproutgene_consensus_workspace','sproutgene_consensus'))):
            return self._on_save_as()
        if ext not in (".sgene", ".gb", ".gbk"):
            return self._on_save_as()
        return self._save_to_path(self._current_file)

    def _save_to_path(self, filepath: str) -> bool:
        if self._active_session.preview is not None and not self._active_session.editable_molecule:
            return False
        if self._save_in_progress:
            return False
        filepath = os.path.abspath(os.fspath(filepath))
        if any(s is not self._active_session and s.path and
               os.path.realpath(s.path) == os.path.realpath(filepath) for w in self._window_group.windows for s in w._sessions):
            QMessageBox.warning(self, "保存路径冲突", "该路径属于另一个已打开项目。请选择其他路径。")
            return False
        ext = os.path.splitext(filepath)[1].lower()
        session = self._active_session
        if session.editable_molecule:
            if ext != ".sgene":
                QMessageBox.warning(self,"保存失败","独立项目需要 .sgene 扩展名")
                return False
            from sproutgene.core.molecule_project import write
            doc, view = session.preview, self._browser.snapshot()
            try:
                self._run_save_operation(filepath, lambda: write(doc,view,filepath))
            except SaveCancelled:
                return False
            except Exception as exc:
                QMessageBox.warning(self,"保存失败",str(exc))
                return False
            session.path = filepath
            session.saved_sequence = str(doc.record.seq)
            session.saved_features = feature_signature(doc.record.features)
            session.recovered_dirty = False
            self._update_modified_state()
            settings.add_recent_file(filepath)
            self._refresh_recent_files_menu()
            self._status_bar.showMessage(f"已保存 {filepath}")
            return True
        saved_workspace = self._design_workspace
        saved_project = self._project_state
        saved_sequence = str(self._record.seq) if self._record is not None else None
        saved_features = self._feature_signature(self._record.features) if self._record is not None else None
        from sproutgene.core.document_session import consensus_signature
        saved_consensus = consensus_signature(self._record)
        if self._fish_workspace_mode:
            if ext != ".sgene":
                QMessageBox.warning(self, "保存格式不支持", "无载体 FISH 工作区只能保存为 .sgene")
                return False
            try:
                self._write_document_file(None, filepath, design_workspace=self._design_workspace)
            except SaveCancelled:
                self._status_bar.showMessage("保存已取消；项目仍未保存")
                return False
            except Exception as e:
                self._last_feedback_error = "document_save_failed"
                QMessageBox.warning(self, "保存失败", str(e))
                return False
            session.recovered_dirty = False
            session.path = filepath
            session.saved_workspace = saved_workspace
            self._update_window_title()
            self._status_bar.showMessage(f"已保存 RNA-FISH 工作区: {filepath}")
            settings.add_recent_file(filepath)
            self._refresh_recent_files_menu()
            self._schedule_session_checkpoint()
            return True
        if ext == ".fasta" or ext == ".fa":
            try:
                self._write_document_file(self._record, filepath)
            except SaveCancelled:
                return False
            except Exception as e:
                self._last_feedback_error = "document_save_failed"
                QMessageBox.warning(self, "导出失败", str(e))
                return False
            self._status_bar.showMessage(f"已导出FASTA序列（不含特征和项目状态）: {filepath}")
            return False  # 有损导出不得满足保存当前项目的前置条件
        if ext in (".gb", ".gbk") and (self._design_workspace != DesignWorkspace() or any(k in self._record.annotations for k in ('sproutgene_consensus_workspace','sproutgene_consensus'))):
            try:
                self._write_document_file(self._record, filepath)
            except SaveCancelled:
                return False
            except Exception as e:
                self._last_feedback_error = "document_save_failed"
                QMessageBox.warning(self, "导出失败", str(e))
                return False
            self._status_bar.showMessage(f"已导出 GenBank（不含完整设计/共识证据，当前项目仍需保存 .sgene）: {filepath}")
            return False
        try:
            self._write_document_file(self._record, filepath, project=self._project_state,
                            design_workspace=self._design_workspace)
        except SaveCancelled:
            self._status_bar.showMessage("保存已取消；项目仍未保存")
            return False
        except Exception as e:
            self._last_feedback_error = "document_save_failed"
            QMessageBox.warning(self, "保存失败", str(e))
            return False
        session.recovered_dirty = False
        session.path = filepath
        session.saved_sequence = saved_sequence
        session.saved_features = saved_features
        session.saved_workspace = saved_workspace
        session.saved_project = saved_project
        session.saved_consensus_signature = saved_consensus
        if session is self._active_session:
            self._refresh_info()
            self._plasmid_view.update_display_name(self._display_name())
        self._update_modified_state()
        self._status_bar.showMessage(f"已保存: {filepath}")
        settings.add_recent_file(filepath)
        self._refresh_recent_files_menu()
        return True

    def _write_document_file(self, record, filepath, **kwargs):
        record, kwargs = deepcopy((record, kwargs))
        return self._run_save_operation(filepath, lambda: sproutgene.save(record, filepath, **kwargs))

    def _run_save_operation(self, filepath, operation):
        from sproutgene.ui.save_task_dialog import SaveTaskDialog
        if any(w._save_in_progress for w in self._window_group.windows):
            raise ValueError("已有保存任务，请等待完成后再保存")
        self._save_in_progress = True
        self._window_group._stop_timers()
        dialog = SaveTaskDialog(self, filepath, operation)
        self._save_dialog = dialog
        try:
            return dialog.run()
        finally:
            self._last_save_stages = list(dialog.stage_history)
            self._save_dialog = None
            self._save_in_progress = False
            self._refresh_tools()
            dialog.deleteLater()
            for window in self._window_group.windows:
                window._schedule_session_checkpoint()

    def _on_save_as(self) -> bool:
        if self._active_session.editable_molecule:
            session = self._active_session
            suggestion = session.path or os.path.basename(session.preview.record.id) + ".sgene"
            filepath, _ = QFileDialog.getSaveFileName(self, "保存独立项目", suggestion, "SproutGene 项目 (*.sgene)")
            if not filepath or self._active_session is not session:
                return False
            if not os.path.splitext(filepath)[1]:
                filepath += ".sgene"
                if os.path.exists(filepath):
                    QMessageBox.warning(self,"保存失败","目标已存在，请明确选择包含扩展名的文件")
                    return False
            return self._save_to_path(filepath)
        if self._active_session.preview is not None:
            return False
        if any(w._save_in_progress for w in self._window_group.windows):
            return False
        if self._record is None and not self._fish_workspace_mode:
            QMessageBox.information(self, "提示", "请先打开一个文件")
            return False

        suggested = self._current_file or (os.path.basename(self._record.name) if self._record is not None else "未命名")
        filepath, selected_filter = QFileDialog.getSaveFileName(
            self, "另存为", os.path.splitext(suggested)[0],
            ("SproutGene项目 (*.sgene)" if self._fish_workspace_mode else
             "SproutGene项目 (*.sgene);;GenBank (*.gb);;FASTA序列导出 (*.fasta);;所有文件 (*)"),
        )
        if not filepath:
            return False
        if not os.path.splitext(filepath)[1]:
            if selected_filter.startswith("GenBank"):
                filepath += ".gb"
            elif selected_filter.startswith("FASTA"):
                filepath += ".fasta"
            else:
                filepath += ".sgene"
        return self._save_to_path(filepath)

    def _load_sequence_record(self, filepath: str):
        return self._load_project_and_record(filepath)[0]

    def _load_project_and_record(self, filepath: str):
        rec, project, _design = self._load_document(filepath)
        return rec, project

    def _load_document(self, filepath: str):
        """读取记录及可选 `.sgene` 项目版本；普通格式从记录建立初始版本。"""
        if filepath.lower().endswith((".gb", ".gbk", ".gbff", ".gp", ".gpff")):
            from Bio import SeqIO
            return SeqIO.read(filepath, "genbank"), None, DesignWorkspace()
        elif filepath.lower().endswith(".dna"):
            from sproutgene.io import load
            return load(filepath), None, DesignWorkspace()
        elif filepath.lower().endswith(".sgene"):
            from sproutgene.core.sgene_format import import_sgene_document
            loaded = import_sgene_document(filepath)
            if loaded[0] is not None and declared(loaded[0]) in ("RNA", "PROTEIN"):
                raise ValueError("项目声明为非 DNA，不能作为 DNA 项目恢复。原文件未修改。")
            return loaded
        else:
            from Bio import SeqIO
            return SeqIO.read(filepath, "fasta"), None, DesignWorkspace()

    @staticmethod
    def _new_project_for_record(rec, filepath: str | None = None) -> SequenceProject:
        """为传统输入建立首个版本，保留旧 UI 对缺失拓扑的环状默认值。"""
        topology = rec.annotations.get("topology", "circular")
        if topology not in ("linear", "circular"):
            raise ValueError("序列 topology 必须为 linear 或 circular")
        stem = os.path.splitext(os.path.basename(filepath or rec.name or rec.id or "project"))[0]
        project_id = stem or "project"
        project = SequenceProject.create(project_id, str(rec.seq), topology, preserve_case=True)
        # Traditional formats such as FASTA do not encode topology. Materialize
        # the existing UI default so recovery cannot reload the same document
        # with a different topology inferred by another file-format layer.
        rec.annotations.setdefault("topology", topology)
        return project

    def _display_name(self):
        number = next((i for i, doc in enumerate(self._sessions, 1)
                       if doc is self._active_session), 1)
        return display_name(self._record, self._current_file, number)

    def _refresh_info(self):
        self._info_view.setPlainText(self._build_info_text(self._current_file or "当前序列", self._record))
        self._feature_browser.set_document(self._record, self._display_name())
        self._feature_browser.select_feature(self._selected_feature)

    def _preview_table_feature(self, index):
        feature = self._feature_browser.current_feature()
        if feature is not None and feature_type_name(feature) not in self._hidden_feature_types:
            self._on_feature_selected(feature)

    def _locate_table_feature(self, feature, tab):
        if not self._record or not any(f is feature for f in self._record.features):
            return
        view = self._seq_view if tab == 1 else self._plasmid_view
        self._tab_widget.setCurrentIndex(tab)
        if (feature_type_name(feature) in self._hidden_feature_types
                or not view.display_options.show_features):
            # Reveal coordinates only, without changing document or global filters.
            start, end = feature.location.parts[0].start, feature.location.parts[0].end
            self._set_selected_feature(None)
            self._seq_view.set_selection(int(start), int(end))
            self._seq_view.scroll_to_base(int(start))
            self._status_bar.showMessage("该特征已隐藏，临时标出首段范围。可在显示菜单恢复图层。")
        else:
            self._on_feature_selected(feature)
            if tab == 2 and view._feature_items_by_id.get(id(feature)):
                view.ensureVisible(view._feature_items_by_id[id(feature)][0])
        view.setFocus()

    def _build_info_text(self, filepath: str, rec) -> str:
        lines = [
            f"文件: {filepath}",
            f"名称: {self._display_name() if rec is self._record else display_name(rec, filepath)}",
            f"ID:   {clean_field(rec.id) or '—'}",
            f"描述: {clean_field(rec.description) or '—'}",
            f"长度: {len(rec.seq):,} bp",
            f"分子类型: {rec.annotations.get('molecule_type', 'N/A')}",
            f"拓扑结构: {rec.annotations.get('topology', 'N/A')}",
            f"特征数量: {len(rec.features)}",
            "",
            "-" * 60,
            f"{'类型':<16} {'标签':<22} {'位置':>12}  {'链'}",
            "-" * 60,
        ]
        for f in rec.features:
            label = self._extract_feature_label(f)
            strand = f.location.strand
            strand_str = "+" if strand == 1 else "-" if strand == -1 else "."
            lines.append(
                f"{f.type:<16} {label:<22} {coordinates(f)}  {strand_str}"
            )
        lines.append("")
        from sproutgene.core.pcr_results import provenance_summary
        pcr_source = provenance_summary(rec)
        if pcr_source:
            lines.extend(("", pcr_source))
        from sproutgene.core.assembly_results import provenance_summary as assembly_summary
        if assembly_source := assembly_summary(rec):
            lines.extend(("", assembly_source))
        from sproutgene.core.codon_results import provenance_summary as codon_summary
        if codon_source := codon_summary(rec):
            lines.extend(("", codon_source))
        from sproutgene.core.selection_document import provenance_summary as selection_summary
        if selection_source := selection_summary(rec):
            lines.extend(("",selection_source))
        from sproutgene.ui.html_import_source_dialog import SOURCE_KEY, source_summary
        if SOURCE_KEY in rec.annotations:
            lines.extend(("", source_summary(rec.annotations[SOURCE_KEY]), ""))
        lines.append(f"序列前 120 bp:\n{rec.seq[:120]}")
        return "\n".join(lines)

    @staticmethod
    def _extract_feature_label(f) -> str:
        for key in ("label", "gene", "product"):
            if key in f.qualifiers:
                val = f.qualifiers[key]
                if isinstance(val, list):
                    return val[0][:22]
                else:
                    return str(val)[:22]
        return ""

    @staticmethod
    def _find_common_enzymes(rec, include_noncutters=False) -> list:
        """查找常用限制酶的 Biopython search 位置（1-based 切后位置）。"""
        from Bio.Restriction import RestrictionBatch
        from sproutgene.core.enzymes import COMMON_ENZYMES
        enzymes = RestrictionBatch([name for name, _ in COMMON_ENZYMES])
        results = enzymes.search(
            rec.seq, linear=rec.annotations.get("topology", "circular") == "linear"
        )
        found = []
        for enz, sites in results.items():
            if sites or include_noncutters:
                found.append((str(enz), [s for s in sites]))
        return found

    def _on_feature_selected(self, feat):
        """图谱特征被点击时更新状态栏"""
        self._set_selected_feature(feat)
        if feat is None:
            self._status_bar.showMessage(
                f"已载入: {self._current_file}  "
                f"({len(self._record.seq):,} bp, {len(self._record.features)} 个特征)"
            )
            return
        self._seq_view.clear_selection()
        self._seq_view.scroll_to_base(int(feat.location.parts[0].start))
        self._status_bar.showMessage(
            f"已选中: {feat.type} | {feature_name(feat)} | "
            f"{coordinates(feat)} ({len(feat):,} bp) | 链: {direction(feat)}"
        )

    def _set_selected_feature(self, feature):
        """同步当前特征与删除动作，拒绝已不属于当前记录的旧图元。"""
        if (self._record and any(item is feature for item in self._record.features)
                and feature_type_name(feature) not in self._hidden_feature_types):
            self._selected_feature = feature
        else:
            self._selected_feature = None
        self._feature_browser.select_feature(self._selected_feature)
        if hasattr(self, "_delete_feature_action"):
            self._delete_feature_action.setEnabled(self._selected_feature is not None)
        for action_name in ("_edit_feature_action", "_copy_feature_action"):
            if hasattr(self, action_name):
                getattr(self, action_name).setEnabled(self._selected_feature is not None)
        self._refresh_selection_copy_actions()
        # 特征选择独立于 DNA 选区；两种视图均以高亮特征条/弧带反馈。
        if hasattr(self, "_seq_view"):
            self._seq_view.set_selected_feature(self._selected_feature)
        if hasattr(self, "_plasmid_view"):
            self._plasmid_view.set_selected_feature(self._selected_feature)

    def _table_feature_menu(self, pos):
        browser = self._feature_browser
        index = browser.proxy.mapToSource(browser.table.indexAt(pos))
        if index.isValid():
            feature = browser.model.features[index.row()]
            self._show_feature_context_menu(feature, browser.table.viewport().mapToGlobal(pos))

    def _show_feature_context_menu(self, feature, global_pos):
        """特征右键菜单：先明确目标，再提供可撤销删除。"""
        self._set_selected_feature(feature)
        if self._selected_feature is None:
            return
        label = self._extract_feature_label(feature) or feature.type
        menu = QMenu(self)
        summary = menu.addAction(
            f"特征：{label}（{int(feature.location.start) + 1:,}–"
            f"{int(feature.location.end):,}）"
        )
        summary.setEnabled(False)
        menu.addSeparator()
        template_action = menu.addAction("将此特征保存为模板…")
        fish_action = menu.addAction("以此特征建立 FISH 靶标…")
        color_action = menu.addAction("修改颜色…")
        edit_action = menu.addAction("编辑此特征…")
        segments_action = menu.addAction("编辑此特征分段…")
        copy_action = menu.addAction("复制此特征")
        translate_action = menu.addAction("翻译并复制此 CDS…")
        translate_action.setEnabled(feature.type == "CDS")
        protein_action = menu.addAction("查看蛋白质")
        protein_action.setEnabled(feature.type == "CDS")
        delete_action = menu.addAction("删除此特征")
        chosen = menu.exec(global_pos)
        if chosen is protein_action:
            self._cds_browser.open(feature)
        elif chosen is translate_action:
            self._show_translation_copy()
        elif chosen is template_action:
            self._on_template_source("feature")
        elif chosen is fish_action:
            self._on_fish_target_from_feature()
        elif chosen is color_action:
            token = self._feature_edit_context()
            dialog = FeatureColorDialog(feature, self)
            try:
                if (confirm_edit(dialog) == QDialog.DialogCode.Accepted and dialog.field.changed
                        and token == self._feature_edit_context()):
                    self._change_feature_color(feature, dialog.field.override)
            finally:
                dialog.deleteLater()
        elif chosen is edit_action:
            self._edit_selected_feature()
        elif chosen is segments_action:
            self._edit_feature_segments()
        elif chosen is copy_action:
            self._copy_selected_feature()
        elif chosen is delete_action:
            self._delete_feature(feature)

    def _edit_selected_feature(self):
        feature = self._selected_feature
        if feature is None or self._record is None:
            return
        token=self._feature_edit_context()
        dialog = EditFeatureDialog(feature, len(self._record.seq), self)
        try:
            if confirm_edit(dialog) == QDialog.DialogCode.Accepted and token==self._feature_edit_context():
                return self._edit_feature(feature, **dialog.feature_spec())
        except Exception as exc:
            QMessageBox.warning(self,'特征编辑失败',f'{exc}\n文档保留操作前状态。')
        finally:dialog.deleteLater()

    def _copy_selected_feature(self):
        if self._selected_feature is not None:
            self._copy_feature(self._selected_feature)

    def _feature_edit_context(self):
        return self._design_context_token(),self._feature_signature(self._record.features) if self._record is not None else None

    def _edit_feature_segments(self):
        if self._record is None or not self._record.features or self._project_state is None:return False
        if self._has_running_fish_tasks():
            QMessageBox.warning(self,'暂不能编辑','FISH 筛查仍在运行；请结束或取消后编辑注释。');return False
        token=self._feature_edit_context()
        index=next((i for i,f in enumerate(self._record.features) if f is self._selected_feature),0)
        dialog=FeatureSegmentsDialog(self._record,self._project_state,self._design_workspace,index,self)
        try:
            if confirm_edit(dialog)!=QDialog.DialogCode.Accepted or token!=self._feature_edit_context():return False
            if dialog.staged_result is None:raise ValueError('分段预览无效')
            return self._commit_feature_edit(dialog.staged_result,'编辑特征分段')
        except Exception as exc:
            self._last_feedback_error='feature_segments_failed'
            QMessageBox.warning(self,'特征分段编辑失败',f'{exc}\n文档与历史保留操作前状态。');return False
        finally:dialog.deleteLater()

    def _commit_feature_edit(self,result,description):
        if not result.changed:return False
        if self._has_running_fish_tasks():raise ValueError('FISH 筛查仍在运行；请结束或取消后编辑注释')
        def apply():
            self._record=result.record;self._design_workspace=result.workspace
            self._selected_feature=result.record.features[result.feature_index]
            self._active_session.analysis_results={'invalidated':{'status':'stale','reason':description,'keys':list(self._active_session.analysis_results)}}
            self._active_session.extra_views=[]
            self._active_session.view_state['tab']=min(self._active_session.view_state.get('tab',0),2)
            switching=self._switching_session
            try:
                self._switching_session=True
                self._render_document()
            finally:self._switching_session=switching
        self._execute_document_command(CallableCommand(description,redo=apply,undo=lambda:None))
        self._activation_generation+=1;self._close_fish_design_dialogs();self._schedule_session_checkpoint()
        self._log_action(description+('；'+'；'.join(result.warnings) if result.warnings else ''))
        self._status_bar.showMessage(description+'；可撤销，保存 .sgene 保留分段与来源状态。')
        return True

    def _apply_feature_lists(self, record_features, view_features, selected=None):
        """把一次注释变更投影到信息、序列、概览和图谱。"""
        self._record.features = list(record_features)
        sequence = str(self._record.seq)
        enzymes = self._find_common_enzymes(self._record)
        primers = list(getattr(self._seq_view, "_primers", []) or [])
        self._refresh_info()
        self._seq_view.set_sequence(
            sequence, list(view_features), cut_sites=enzymes, primers=primers
        )
        self._sequence_overview.set_data(
            len(sequence), list(view_features), self._seq_view._cut_site_infos
        )
        self._plasmid_view.set_plasmid(
            len(sequence), self._record.features, enzymes,
            name=self._display_name(), seq=sequence,
        )
        self._set_selected_feature(selected)
        self._update_modified_state()

    def _change_feature_color(self, feature, color):
        if self._record is None or not any(f is feature for f in self._record.features):
            return False
        edited = deepcopy(feature)
        apply_color(edited, color)
        if feature.qualifiers == edited.qualifiers:
            return False
        # Keep the live session and the feature references, never a previous window.
        session = self._active_session
        command = CallableCommand(f"修改特征颜色: {feature_name(feature)}",
            redo=lambda: session.owner._swap_feature_color(session, feature, edited),
            undo=lambda: session.owner._swap_feature_color(session, edited, feature))
        session.undo_stack.execute(command)
        self._refresh_undo_redo_actions()
        self._log_action(command.description)
        return True

    def _swap_feature_color(self, session, old, new):
        if self._active_session is not session or self._save_in_progress:
            raise RuntimeError("无法修改其他文档或保存中的特征")
        index = next(i for i, f in enumerate(self._record.features) if f is old)
        selected = self._selected_feature

        def refresh(feature, focus):
            self._record.features[index] = feature
            features = self._record.features
            self._refresh_info()
            self._seq_view.refresh_feature_colors(features)
            self._sequence_overview.set_data(len(self._record), features, self._seq_view._cut_site_infos)
            self._plasmid_view.refresh_feature_colors(features)
            self._set_selected_feature(focus)
            self._update_modified_state()

        try:
            refresh(new, new if selected is old else selected)
        except Exception:
            refresh(old, selected)
            raise

    def _edit_feature(self, feature, *, name, type, strand, start, end, color=...) -> bool:
        """以新对象替换特征；撤销还原原对象和全部原始限定词。"""
        from Bio.SeqFeature import CompoundLocation, FeatureLocation

        if self._record is None or not any(
            item is feature for item in self._record.features
        ):
            return False
        if not name.strip() or not type.strip() or not 0 <= start < end <= len(self._record.seq):
            raise ValueError("特征名称、类型或坐标无效")
        if strand not in (-1, 1, None):
            raise ValueError("特征链方向无效")
        if isinstance(feature.location, CompoundLocation) and (
            start != int(feature.location.start) or end != int(feature.location.end)
        ):
            raise ValueError("分段特征暂不支持在此修改坐标")
        edited = deepcopy(feature)
        if color is not ...:
            label = feature.qualifiers.get("label") or feature.qualifiers.get("gene") or [""]
            previous = str(label[0] if isinstance(label, (list, tuple)) else label)
            if (name.strip() == previous.strip() and type.strip() == feature.type
                    and strand == feature.location.strand
                    and (start, end) == (int(feature.location.start), int(feature.location.end))):
                return self._change_feature_color(feature, color)
            apply_color(edited, color)
        edited.type = type.strip()
        edited.qualifiers["label"] = [name.strip()]
        if isinstance(edited.location, CompoundLocation):
            if edited.location.strand in (1,-1) and strand in (1,-1) and edited.location.strand!=strand:
                edited.location=CompoundLocation(list(reversed(edited.location.parts)),operator=edited.location.operator)
            edited.location.strand = strand
        elif start != int(feature.location.start) or end != int(feature.location.end):
            edited.location = FeatureLocation(start, end, strand=strand)
        else:
            edited.location.strand = strand
        if self._feature_signature([feature]) == self._feature_signature([edited]):
            return False
        index=next(i for i,f in enumerate(self._record.features) if f is feature)
        result=edit_feature_annotation(self._record,self._project_state,self._design_workspace,index,edited)
        return self._commit_feature_edit(result,f"编辑特征: {name.strip()}")

    def _copy_feature(self, feature):
        """复制注释及其分段位置，生成独立可编辑对象。"""
        if self._record is None or not any(
            item is feature for item in self._record.features
        ):
            return None
        copied = deepcopy(feature)
        raw_label = feature.qualifiers.get("label") or feature.qualifiers.get("gene")
        label = (
            str(raw_label[0] if isinstance(raw_label, (list, tuple)) else raw_label)
            if raw_label else feature.type
        )
        copied.qualifiers["label"] = [f"{label} copy"]
        before = list(self._record.features)
        before_view = list(self._seq_view._features)
        index = next(i for i, item in enumerate(before) if item is feature)
        after = before[:index + 1] + [copied] + before[index + 1:]
        if any(item is feature for item in before_view):
            view_index = next(i for i, item in enumerate(before_view) if item is feature)
            after_view = before_view[:view_index + 1] + [copied] + before_view[view_index + 1:]
        else:
            after_view = before_view + [copied]
        command = CallableCommand(
            f"复制特征: {label}",
            redo=lambda: self._apply_feature_lists(after, after_view, copied),
            undo=lambda: self._apply_feature_lists(before, before_view, feature),
        )
        self._execute_document_command(command)
        self._refresh_undo_redo_actions()
        self._status_bar.showMessage(f"已复制特征：{label}（可撤销）")
        self._log_action(f"复制特征: {label}")
        return copied

    def _delete_selected_feature(self):
        if self._focused_text_editor() or self._feature_browser.table.hasFocus():
            return
        if self._selected_feature is None:
            return
        self._delete_feature(self._selected_feature)

    def _delete_feature(self, feature) -> bool:
        """删除一个具体的 ``SeqFeature``，并保留完整撤销/重做和视图同步。"""
        if not self._record:
            return False
        before_record_features = list(self._record.features)
        if not any(item is feature for item in before_record_features):
            self._set_selected_feature(None)
            return False
        before_view_features = list(
            getattr(self._seq_view, "_features", []) or before_record_features
        )
        before_primers = list(getattr(self._seq_view, "_primers", []) or [])
        after_record_features = [
            item for item in before_record_features if item is not feature
        ]
        after_view_features = [
            item for item in before_view_features if item is not feature
        ]
        name = self._extract_feature_label(feature) or feature.type

        def apply_feature_state(record_features, view_features):
            self._record.features = list(record_features)
            sequence = str(self._record.seq)
            enzymes = self._find_common_enzymes(self._record)
            self._refresh_info()
            self._seq_view.set_sequence(
                sequence,
                list(view_features),
                cut_sites=enzymes,
                primers=before_primers,
            )
            self._sequence_overview.set_data(
                len(sequence), list(view_features), self._seq_view._cut_site_infos
            )
            self._plasmid_view.set_plasmid(
                len(sequence), self._record.features, enzymes,
                name=self._display_name(), seq=sequence,
            )
            self._set_selected_feature(None)
            self._update_modified_state()

        command = CallableCommand(
            f"删除特征: {name}",
            redo=lambda: apply_feature_state(after_record_features, after_view_features),
            undo=lambda: apply_feature_state(before_record_features, before_view_features),
        )
        self._execute_document_command(command)
        self._refresh_undo_redo_actions()
        self._status_bar.showMessage(f"已删除特征：{name}（可用 Ctrl+Z 恢复）")
        self._log_action(f"删除特征: {name}")
        return True

    def _on_plasmid_region_selected(self, start: int, end: int):
        """图谱环形拖拽选区 → 序列视图同步。"""
        if not self._record:
            return
        selection = self._plasmid_view.selection
        if selection is None:
            return
        self._seq_view.set_selection(selection.start, selection.end)
        self._seq_view.scroll_to_base(selection.start)
        self._status_bar.showMessage(
            f"图谱选区: {selection.coordinate_preview}（{selection.length:,} bp）"
        )

    def _show_plasmid_selection_menu(self, selection: PlasmidSelection, global_pos):
        """在图谱选区上提供只读操作和一个可撤销的数据写入操作。"""
        if not self._record or selection != self._plasmid_view.selection:
            return
        menu = QMenu(self)
        summary = menu.addAction(
            f"选区：{selection.coordinate_preview}（{selection.length:,} bp）"
        )
        summary.setEnabled(False)
        menu.addSeparator()
        copy_action = menu.addAction("复制选区序列（正向 5′→3′）")
        reverse_action = menu.addAction("复制反向互补（5′→3′）")
        coordinates_action = menu.addAction("复制正向（带坐标）")
        translation_action = menu.addAction("翻译并复制氨基酸…")
        locate_protein = menu.addAction("定位到蛋白质")
        fragment_action = menu.addAction("在新标签页查看片段")
        new_document_action = menu.addAction("从选区新建独立项目…")
        primer_action = menu.addAction("在选区内设计引物")
        flank_action = menu.addAction("验证插入片段 PCR…")
        fish_action = menu.addAction("以选区建立 FISH 靶标…")
        fish_action.setEnabled(not selection.crosses_origin)
        menu.addSeparator()
        feature_action = menu.addAction("以选区创建特征…")

        chosen = menu.exec(global_pos)
        if chosen is copy_action:
            self._copy_plasmid_selection(selection)
        elif chosen is reverse_action:
            self._copy_selection(True, False, selection=selection)
        elif chosen is coordinates_action:
            self._copy_selection(False, True, selection=selection)
        elif chosen is locate_protein:
            self._cds_browser.from_selection(selection)
        elif chosen is translation_action:
            self._show_translation_copy(selection=selection)
        elif chosen is fragment_action:
            self._open_plasmid_selection_fragment(selection)
        elif chosen is new_document_action:
            self._on_selection_document(selection=selection)
        elif chosen is flank_action:
            self._open_primer_tool("flanking", selection)
        elif chosen is primer_action:
            self._design_primers_for_plasmid_selection(selection)
        elif chosen is fish_action:
            self._on_fish_target_from_selection()
        elif chosen is feature_action:
            self._create_feature_from_plasmid_selection(selection)

    def _copy_plasmid_selection(self, selection: PlasmidSelection):
        """把按环形 5'→3' 顺序拼接的选区序列复制到剪贴板。"""
        QGuiApplication.clipboard().setText(selection.sequence_5_to_3)
        self._status_bar.showMessage(
            f"已复制图谱选区序列（{selection.length:,} bp，5'→3'）"
        )
        self._log_action(
            f"复制图谱选区: {selection.coordinate_preview}（{selection.length:,} bp）"
        )

    def _open_plasmid_selection_fragment(self, selection: PlasmidSelection):
        """用独立的只读序列视图展示选区片段。"""
        container = QWidget()
        layout = QVBoxLayout(container)
        layout.setContentsMargins(0, 0, 0, 0)
        header = QLabel(
            f"图谱片段：{selection.coordinate_preview}，"
            f"{selection.length:,} bp（5'→3'）"
        )
        header.setStyleSheet("padding: 6px 8px; color: #555;")
        layout.addWidget(header)
        viewer = SequenceViewer()
        viewer.set_sequence(selection.sequence_5_to_3)
        layout.addWidget(viewer, 1)
        tab_index = self._tab_widget.addTab(container, f"片段 {selection.length:,} bp")
        self._tab_widget.setCurrentIndex(tab_index)
        self._status_bar.showMessage(
            f"已打开图谱选区片段（{selection.length:,} bp）"
        )
        self._log_action(
            f"查看图谱选区片段: {selection.coordinate_preview}"
        )

    def _design_primers_for_plasmid_selection(self, selection: PlasmidSelection):
        return self._open_primer_tool("plasmid_selection", selection)

    def _create_feature_from_plasmid_selection(self, selection: PlasmidSelection):
        dialog = CreateFeatureDialog(selection, self)
        if confirm_edit(dialog) != QDialog.DialogCode.Accepted:
            return
        spec = dialog.feature_spec()
        self._add_plasmid_selection_feature(selection, **spec)

    def _add_plasmid_selection_feature(
        self, selection: PlasmidSelection, name: str, type: str, strand: int | None, color=None
    ):
        """向当前记录添加选区特征，并以 Command 保留完整撤销/重做语义。"""
        if not self._record:
            raise ValueError("请先打开一个序列文件")
        if selection.sequence_length != len(self._record.seq):
            raise ValueError("选区不属于当前序列")
        from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature

        parts = [
            FeatureLocation(start, end, strand=strand)
            for start, end in selection.ranges
        ]
        location = (
            CompoundLocation(parts, operator="join")
            if selection.crosses_origin else parts[0]
        )
        feature = SeqFeature(
            location,
            type=type,
            qualifiers={"label": [name]},
        )
        apply_color(feature, color)
        before_record_features = list(self._record.features)
        before_view_features = list(
            getattr(self._seq_view, "_features", []) or before_record_features
        )
        before_primers = list(getattr(self._seq_view, "_primers", []) or [])
        after_record_features = before_record_features + [feature]
        after_view_features = before_view_features + [feature]

        def apply_feature_state(record_features, view_features):
            self._record.features = list(record_features)
            sequence = str(self._record.seq)
            enzymes = self._find_common_enzymes(self._record)
            self._refresh_info()
            self._seq_view.set_sequence(
                sequence,
                list(view_features),
                cut_sites=enzymes,
                primers=before_primers,
            )
            self._sequence_overview.set_data(
                len(sequence), list(view_features), self._seq_view._cut_site_infos
            )
            self._plasmid_view.set_plasmid(
                len(sequence), self._record.features, enzymes,
                name=self._display_name(), seq=sequence,
            )
            self._plasmid_view.show_region(selection.start, selection.end)
            self._update_modified_state()

        command = CallableCommand(
            f"创建特征: {name}",
            redo=lambda: apply_feature_state(after_record_features, after_view_features),
            undo=lambda: apply_feature_state(before_record_features, before_view_features),
        )
        self._execute_document_command(command)
        self._refresh_undo_redo_actions()
        self._status_bar.showMessage(
            f"已创建特征：{name}（{selection.coordinate_preview}）"
        )
        self._log_action(
            f"创建图谱特征: {name} | {type} | {selection.coordinate_preview}"
        )
        return feature

    def _on_enzyme_selection_changed(self, selected_enzymes: list):
        self._schedule_session_checkpoint()
        """酶面板选中变化 → 更新质粒图谱标记"""
        if self._record is None:
            return
        names = set(name for name, _ in selected_enzymes)
        self._seq_view.set_selected_enzyme_names(names)
        self._plasmid_view.set_selected_enzyme_names(names)

    def _on_track_region_selected(self, start: int, end: int):
        """Feature Track 上选中区域 → 打开引物设计"""
        if not self._record:
            return
        selection = PlasmidSelection(start, end, len(self._record.seq), str(self._record.seq))
        return self._open_primer_tool("sequence_selection", selection)

    def _on_track_feature_clicked(self, feat):
        """Track 上点击特征 → 序列视图跳转到对应位置"""
        if feat and self._seq_view:
            self._on_feature_selected(feat)

    # ------------------------------------------------------------------
    # 翻译条
    # ------------------------------------------------------------------

    def _update_translation_bar(self):
        # N12 阶段 1：旧预览固定占用序列视图底部，并且无法与 DNA 坐标对应。
        # 保留翻译计算接口，阶段 3 再以可开关的按位点轨道替换它。
        if not self._show_legacy_translation_preview:
            self._translation_label.hide()
            return

        if not self._record:
            return

        seq = str(self._record.seq).upper()
        if len(seq) < 3:
            self._translation_label.hide()
            return

        preview_len = min(300, len(seq))
        text = self._format_translation(seq, preview_len)
        self._translation_label.setText(text)
        self._translation_label.show()

    @staticmethod
    def _format_translation(seq: str, length: int) -> str:
        """格式化为三阅读框翻译 + 反向链 (HTML)"""
        codon_table = {
            "ATA": "I", "ATC": "I", "ATT": "I", "ATG": "M",
            "ACA": "T", "ACC": "T", "ACG": "T", "ACT": "T",
            "AAC": "N", "AAT": "N", "AAA": "K", "AAG": "K",
            "AGC": "S", "AGT": "S", "AGA": "R", "AGG": "R",
            "CTA": "L", "CTC": "L", "CTG": "L", "CTT": "L",
            "TTA": "L", "TTG": "L",
            "CCA": "P", "CCC": "P", "CCG": "P", "CCT": "P",
            "CAC": "H", "CAT": "H", "CAA": "Q", "CAG": "Q",
            "CGA": "R", "CGC": "R", "CGG": "R", "CGT": "R",
            "GTA": "V", "GTC": "V", "GTG": "V", "GTT": "V",
            "GCA": "A", "GCC": "A", "GCG": "A", "GCT": "A",
            "GAC": "D", "GAT": "D", "GAA": "E", "GAG": "E",
            "GGA": "G", "GGC": "G", "GGG": "G", "GGT": "G",
            "TCA": "S", "TCC": "S", "TCG": "S", "TCT": "S",
            "TTC": "F", "TTT": "F",
            "TAC": "Y", "TAT": "Y",
            "TGC": "C", "TGT": "C",
            "TGG": "W",
            "TAA": "*", "TAG": "*", "TGA": "*",
        }

        def translate_frame(offset: int, label: str) -> str:
            aa_list = []
            for i in range(offset, length, 3):
                codon = seq[i:i + 3]
                if len(codon) == 3:
                    aa = codon_table.get(codon, "X")
                    if aa == "*":
                        aa_list.append(f'<span style="color:#cc0000;font-weight:bold">*</span>')
                    else:
                        aa_list.append(aa)
            return f'<b>{label}</b> {" ".join(aa_list)}'

        # 三阅读框
        frames = [
            translate_frame(0, "+1"),
            translate_frame(1, "+2"),
            translate_frame(2, "+3"),
        ]

        # 反向链 (-1)
        from Bio.Seq import Seq
        rev_seq = str(Seq(seq[:length]).reverse_complement())
        rev_aa = []
        for i in range(0, length, 3):
            codon = rev_seq[i:i + 3]
            if len(codon) == 3:
                aa = codon_table.get(codon, "X")
                if aa == "*":
                    rev_aa.append(f'<span style="color:#cc0000;font-weight:bold">*</span>')
                else:
                    rev_aa.append(aa)
        frames.append(f'<b>-1</b> {" ".join(rev_aa)}')

        seq_preview = f"前 {length} bp" if len(seq) > length else f"{len(seq)} bp"
        header = f"<b>翻译:</b> {seq_preview}"
        return header + "<br>" + "<br>".join(frames)

    # ------------------------------------------------------------------
    # 编辑/视图操作（适配双标签页）
    # ------------------------------------------------------------------

    def _current_text_widget(self):
        """返回当前活动标签页中的文本组件（仅信息视图和序列视图）"""
        idx = self._tab_widget.currentIndex()
        if idx == 0:
            return self._info_view
        elif idx == 1:
            return self._seq_view
        return None

    def _on_copy(self):
        if self._active_session.preview:
            self._browser.copy()
            return
        w = self._focused_text_editor() or self._current_text_widget()
        if w:
            w.copy()
        elif self._tab_widget.currentIndex() == 2:
            self._copy_selection()

    def _on_select_all(self):
        if self._active_session.preview:
            self._browser.select(((0,len(self._browser.letters.text)),))
            return
        w = self._focused_text_editor() or self._current_text_widget()
        if w:
            w.selectAll()
        elif self._record and self._tab_widget.currentIndex() == 2:
            self._seq_view.selectAll()

    def _on_zoom_in(self):
        if self._active_session.preview:
            self._browser.zoom(1)
            return
        w = self._current_text_widget()
        if w:
            w.zoomIn()
        elif self._tab_widget.currentIndex() == 2:
            self._plasmid_view.zoomIn()

    def _on_zoom_out(self):
        if self._active_session.preview:
            self._browser.zoom(-1)
            return
        w = self._current_text_widget()
        if w:
            w.zoomOut()
        elif self._tab_widget.currentIndex() == 2:
            self._plasmid_view.zoomOut()

    # ------------------------------------------------------------------
    # 拖拽支持
    # ------------------------------------------------------------------

    def dragEnterEvent(self, event: QDragEnterEvent):
        if event.mimeData().hasUrls():
            for url in event.mimeData().urls():
                path = url.toLocalFile()
                if path.lower().endswith(READABLE + (".dna", ".sgene")):
                    event.acceptProposedAction()
                    return
        event.ignore()

    def dropEvent(self, event: QDropEvent):
        for url in event.mimeData().urls():
            path = url.toLocalFile()
            if path.lower().endswith(READABLE + (".dna", ".sgene")):
                self._open_file(path, interactive=True)
                break

    # ------------------------------------------------------------------
    # 对话框
    # ------------------------------------------------------------------

    def _show_help(self, topic="overview", *, parent=None):
        def create():
            dialog = HelpDialog(self, topic=topic, shortcuts=shortcut_inventory(self.menuBar()))
            dialog.example_requested.connect(self._on_help_example)
            return dialog
        dialog = present(self, "help", create)
        dialog.set_topic(topic)
        return dialog

    def _on_help_example(self, key):
        filepath, _ = QFileDialog.getSaveFileName(
            self, "保存示例副本", default_output_path(f"SproutGene-example-{key}.sgene", self._current_file),
            "SproutGene 项目 (*.sgene)")
        if not filepath:
            return
        if not os.path.splitext(filepath)[1]:
            filepath += ".sgene"
        try:
            copied = copy_example(key, filepath, self._current_file)
        except (OSError, ValueError) as exc:
            self._last_feedback_error = "example_copy_failed"
            QMessageBox.warning(self, "示例复制失败", str(exc))
            return
        self._open_file(copied)

    def _on_feedback(self):
        return present(self, ("feedback", DocumentSource.capture(self)),
            lambda: FeedbackDialog(self, error_category=self._last_feedback_error,
                                   current_file=self._current_file))

    def _on_about(self):
        return present(self, "about", lambda: AboutDialog(self))

    def _product_tool(self, mode, factory, variant=None):
        source = DocumentSource.capture(self)
        signature = self._feature_signature(self._record.features, ignore_color=True) if self._record else ()
        def valid():
            return source.current(self) and signature == (
                self._feature_signature(self._record.features, ignore_color=True) if self._record else ())
        def create():
            dialog = factory()
            dialog._source_valid = valid
            return dialog
        def finished(dialog, code):
            if not valid():
                return
            if dialog._report is not None:
                self._active_session.analysis_results[mode] = deepcopy(dialog._report)
            if code == QDialog.DialogCode.Accepted and dialog._open_product_path:
                self._open_file(dialog._open_product_path)
        return present(self, (mode, source, signature, variant), create, finished)

    def _show_assembly(self, mode, sources=None, auto_import=False):
        sources = self._assembly_fragment_sources() if sources is None else sources
        def create():
            dialog = AssemblyDialog(self, mode=mode, fragment_sources=deepcopy(sources))
            if auto_import:
                for i in range(dialog._source_list.count()):
                    dialog._source_list.item(i).setSelected(True)
                dialog._append_selected_sources()
            return dialog
        return self._product_tool(mode, create, (auto_import, tuple(s["label"] for s in sources)))

    def _on_gibson(self):
        if self._active_session.preview is not None:
            return False
        return self._show_assembly('gibson')

    def _on_ligation(self, selected=None):
        if self._active_session.preview is not None:
            return False
        sources = self._assembly_fragment_sources()
        if selected:
            sources = [s for s in sources if s.get('digest_fragment') in selected]
        return self._show_assembly('ligation', sources, bool(selected))

    def _on_golden_gate(self):
        if self._active_session.preview is not None:
            return False
        # This workflow digests intact source molecules itself. Recently cut
        # fragments belong to the separate ligation workflow.
        sources=[s for s in self._assembly_fragment_sources() if s.get('kind')!='酶切片段']
        return self._show_assembly('golden_gate',sources)

    def _assembly_fragment_sources(self) -> list[dict]:
        """构造组装对话框的当前项目来源。

        始终提供当前完整质粒；若酶切面板已有最近一次结果，再提供每个
        完整酶切片段。来源数据仅用于预填组装输入，不修改当前 record。
        """
        if not self._record:
            return []

        record_name = self._record.name or "当前质粒"
        sources = [{
            "kind": "当前质粒",
            "label": f"{record_name}（完整序列，{len(self._record.seq):,} bp）",
            "sequence": str(self._record.seq),
        }]
        for index, fragment in enumerate(self._enzyme_panel.available_fragments(), 1):
            sequence = fragment.full_seq or fragment.seq
            if not sequence:
                continue
            enzymes = " / ".join(
                enzyme for enzyme in (fragment.left_enzyme, fragment.right_enzyme)
                if enzyme
            )
            cut_info = f"；{enzymes}" if enzymes else ""
            sources.append({
                "kind": "酶切片段",
                "digest_fragment": fragment,
                "label": (
                    f"片段 {index}：{fragment.start + 1:,}–{fragment.end:,}，"
                    f"{fragment.length:,} bp{cut_info}"
                ),
                "sequence": sequence,
            })
        from dataclasses import asdict
        from sproutgene.core.assembly_results import fragment_from_record
        for index, source in enumerate(sources, 1):
            try:
                snapshot = fragment_from_record(self._record, index, source_file=self._current_file,
                            project=self._project_state, digest_fragment=source.get('digest_fragment'))
                source['snapshot'] = asdict(snapshot)
                source['sequence'] = snapshot.watson
                source['topology'] = snapshot.topology
            except ValueError as exc:
                source['snapshot_error'] = str(exc)
        return sources

    def _on_pcr(self):
        if self._active_session.preview is not None:
            return False
        forward = next((p.sequence_5to3 for p in self._design_workspace.primers
                        if p.direction == 1 and p.status == "current"), "")
        reverse = next((p.sequence_5to3 for p in self._design_workspace.primers
                        if p.direction == -1 and p.status == "current"), "")
        return self._open_pcr((forward, reverse) if forward and reverse else ())

    def _open_pcr(self, pair, topology=None, *, auto_run=False):
        source = DocumentSource.capture(self)
        key = ("pcr", source, pair if auto_run else None, topology)
        if auto_run:
            # A simulation may have become an independent draft. Preserve its inputs.
            index = 0
            while key in self._tools and self._tools[key]._generation != self._tools[key]._initial_run:
                index += 1
                key = ("pcr", source, pair, topology, index)
        session = self._active_session

        def create():
            dialog = PCRDialog(self, template_record=self._record,
                source_file=self._current_file, source_project=self._project_state,
                source_valid=lambda: source.current(self), initial_primers=pair)
            if topology is not None:
                dialog._topology.setCurrentIndex(dialog._topology.findData(topology))
            if auto_run:
                dialog._start()
                dialog._initial_run = dialog._generation
            return dialog

        def complete(dialog, code):
            if not source.current(self):
                return
            path = dialog._open_product_path
            if dialog._report is not None:
                session.analysis_results["pcr"] = dialog._report
            if code == QDialog.DialogCode.Accepted:
                if path:
                    self._open_file(path)
                else:
                    self._apply_dialog_backfill(dialog, "PCR 模拟", expected=source)

        return present(self, key, create, complete)

    def _on_flanking(self):
        selection = self._current_dna_selection()
        if selection is None:
            QMessageBox.information(self, "验证插入片段 PCR", "请先在图谱或序列视图框选完整插入片段。")
            return
        return self._open_primer_tool("flanking", selection)

    def _on_primer(self):
        if self._active_session.preview is not None:
            return False
        return self._open_primer_tool("full_document")

    def _refresh_tools(self):
        for tool in tuple(self._tools.values()):
            refresh = getattr(tool, "refresh_source", None)
            if refresh:
                refresh()

    def _open_primer_tool(self, scope, selection=None):
        source = DocumentSource.capture(self)
        if selection and (self._record is None or selection.sequence != str(self._record.seq)):
            self._status_bar.showMessage("选区来源已变更，请重新选择")
            return
        key = ("primer", source, scope)
        def create():
            template = selection.sequence_5_to_3 if selection else (
                str(self._record.seq) if self._record is not None else "")
            dialog = self._primer_design_dialog(template, source_scope=scope,
                source_ranges=selection.ranges if selection else (),
                allow_backfill=(not selection or scope == "flanking") and self._record is not None)
            dialog.bind_document(
                self._display_name() if self._record is not None else "手工模板",
                lambda: source.current(self),
                lambda: self._apply_dialog_backfill(dialog, "引物设计", expected=source),
                self._current_dna_selection if selection else None, selection)
            if scope == "flanking":
                def preview(locations):
                    if source.current(self):
                        if locations:
                            self._tab_widget.setCurrentIndex(2)
                        self._plasmid_view.preview_primers(locations)
                dialog.bind_flanks(preview, lambda pair, topology:
                                   self._open_pcr(pair, topology, auto_run=True))
            return dialog

        dialog = present(self, key, create)
        dialog.refresh_source()
        return dialog

    def _primer_design_dialog(self, template, *, allow_backfill=True,
                              source_scope="full_document", source_ranges=()):
        from hashlib import sha256
        source = dict(window_id=self._window_id, document_id=self._active_session.session_id,
            project_id=self._project_state.project_id if self._project_state is not None else None,
            sequence_version=self._project_state.current.version_id if self._project_state is not None else None,
            source_path=self._current_file, template_scope=source_scope,
            source_ranges=[list(pair) for pair in source_ranges],
            source_sequence_sha256=sha256(str(self._record.seq).upper().encode()).hexdigest()
                if self._record is not None else None)
        stamp = DocumentSource.capture(self)
        source["topology"] = stamp.topology
        dialog_type = PrimerDesignDialog
        if source_scope == "flanking":
            from sproutgene.ui.flanking_dialog import FlankingDialog
            dialog_type = FlankingDialog
        return dialog_type(self, template_seq=template, engine_config=gui_engine_config(),
            context_provider=lambda: stamp, source_context=source,
            allow_backfill=allow_backfill)

    def _primer_provenance(self):
        """Read independent original-design snapshots without invoking an engine."""
        import json
        result = {}
        if self._record is None:
            return result
        for feature in self._record.features:
            stored = feature.qualifiers.get("sproutgene_primer3_provenance")
            if not stored:
                continue
            try:
                text = stored[0] if isinstance(stored, list) else stored
                snapshot = json.loads(text)
                ids = snapshot.get("primer_entity_ids")
                if (snapshot.get("schema_version") != 1 or
                        snapshot.get("operation") != "primer_design" or
                        not isinstance(snapshot.get("engine"), dict) or
                        not isinstance(ids, list) or not all(isinstance(key, str) for key in ids)):
                    continue
                for key in ids:
                    result[key] = snapshot
            except (TypeError, ValueError, IndexError, AttributeError):
                continue
        return result

    def _on_primer3_engine_settings(self):
        def finished(dialog, code):
            if code == QDialog.DialogCode.Accepted:
                for window in self._window_group.windows:
                    window._selection_info_bar.set_engine_config(gui_engine_config())
                self._status_bar.showMessage("Primer3 引擎配置已更新；选区 Tm 按新配置重新计算")
        return present(self, "primer3_settings", lambda: Primer3EngineDialog(self), finished)

    def _has_running_primer3_tasks(self, cancel=False):
        workers = [worker for worker in self.findChildren(Primer3Worker) if not worker.wait(0)]
        if cancel:
            self._selection_info_bar.cancel_tasks("选区 Tm 计算已取消；重新选择选区可再次计算")
            for worker in workers:
                worker.cancel()
            if workers:
                self._status_bar.showMessage("正在取消 Primer3 计算；结束后请再关闭窗口")
        return bool(workers)

    def _show_fish_workspace(self):
        self._tab_widget.setCurrentIndex(0)
        self._tab_widget.setTabEnabled(1, False)
        self._tab_widget.setTabEnabled(2, False)
        self._seq_view.set_sequence("", [])
        self._enzyme_panel.set_enzyme_data([], 0, "", circular=False)
        self._selection_info_bar.clear()
        self._enzyme_panel.hide()
        names = "\n".join(
            f"• {target.name}: {len(target.target_sequence):,} nt，"
            f"{target.source_kind}，{target.accession_version or '无 accession'}"
            for target in self._design_workspace.fish_targets
        ) or "尚无靶转录本。请在右侧对象面板添加 RNA/cDNA 或单条 FASTA。"
        self._feature_browser.set_document(None)
        self._info_view.setPlainText(
            "RNA-FISH / smFISH 工作区（无 DNA 载体）\n"
            "此处保存线性转录本及设计对象；未完成背景核查前不表示探针特异。\n\n"
            f"靶转录本：\n{names}\n\n"
            f"探针设计运行：{len(self._design_workspace.probe_runs)}"
        )
        self._design_panel.refresh(self._design_workspace)
        self._design_panel.show()

    def _on_new_fish_workspace(self):
        self._add_document(DocumentSession(fish_mode=True))
        self._status_bar.showMessage("已新建无载体 RNA-FISH 工作区")
        self._schedule_session_checkpoint()
        return True

    def _on_fish_target(self):
        if self._active_session.preview is not None:
            return False
        dialog = FishTargetDialog(self)
        if confirm_edit(dialog) == QDialog.DialogCode.Accepted and dialog.target is not None:
            if self._record is None and not self._fish_workspace_mode:
                if not self._on_new_fish_workspace():
                    return
            self.add_fish_target(dialog.target)

    def _on_fish_target_from_selection(self):
        if self._record is None or self._project_state is None:
            QMessageBox.information(self, "没有 DNA 选区", "请先在载体序列视图中选取一个连续区间。")
            return
        selection = self._seq_view._selection
        if not selection:
            QMessageBox.information(self, "没有 DNA 选区", "请先在序列视图中选择一个连续区间。")
            return
        if selection[1] > len(self._record.seq):
            QMessageBox.information(self, "无法提取 FISH 来源", "跨原点 DNA 选区暂不用于提取线性转录本；请核对转录本或 CDS 来源。")
            return
        label, accepted = QInputDialog.getItem(
            self, "确认转录本链", "该片段属于转录本的哪条链？",
            ["正链（+）", "负链（−）"], 0, False,
        )
        if not accepted:
            return
        strand = 1 if label.startswith("正") else -1
        start, end = selection
        try:
            target = target_from_selection(
                str(self._record.seq), start0=start, end0=end, strand=strand,
                source_id=self._project_state.project_id,
                source_version=self._project_state.current.version_id,
                name=f"选区 {start + 1}–{end}",
            )
        except ValueError as exc:
            QMessageBox.warning(self, "无法提取 FISH 来源", str(exc))
            return
        return self._confirm_extracted_target(target)

    def _on_fish_design_from_selection(self):
        target = self._on_fish_target_from_selection()
        if target is not None:
            self._on_fish_design(target.target_id)

    def _on_fish_target_from_feature(self):
        if self._record is None or self._project_state is None or self._selected_feature is None:
            QMessageBox.information(self, "没有已选特征", "请先在序列视图或图谱中选择一个特征。")
            return
        feature = self._selected_feature
        label = self._extract_feature_label(feature) or feature.type
        from Bio.SeqFeature import CompoundLocation
        if (self._record.annotations.get("topology") == "circular" and
                isinstance(feature.location, CompoundLocation)):
            QMessageBox.warning(
                self, "无法确认跨原点来源",
                "环状载体的分段特征可能跨原点；首版请提供已核对的线性成熟转录本 FASTA。",
            )
            return
        try:
            target = target_from_feature(
                str(self._record.seq), feature,
                source_id=self._project_state.project_id,
                source_version=self._project_state.current.version_id,
                name=label,
                circular=self._project_state.current.topology == "circular",
            )
        except ValueError as exc:
            QMessageBox.warning(self, "无法提取 FISH 来源", str(exc))
            return
        self._confirm_extracted_target(target)

    def _confirm_extracted_target(self, target: FishTarget):
        dialog = FishTargetDialog(self, preset_target=target)
        dialog.setWindowTitle("核对 FISH 来源草稿")
        if confirm_edit(dialog) == QDialog.DialogCode.Accepted and dialog.target is not None:
            self.add_fish_target(dialog.target)
            return dialog.target
        return None

    def _design_context_token(self):
        version = self._project_state.current.version_id if self._project_state is not None else None
        return (self._active_session.session_id, self._activation_generation,
                id(self._design_workspace), id(self._record), version,
                self._fish_workspace_mode)

    def _close_fish_design_dialogs(self):
        """Retire previous-document windows after a successful document switch.

        A running dialog remains parent-owned until its close handler finishes
        cancellation, but it must no longer be reused for the new document.
        """
        self._fish_design_dialog = None
        for dialog in self.findChildren(FishDesignDialog):
            dialog.close()
            dialog._refresh_export_buttons()

    def _on_fish_design(self, target_id=""):
        if isinstance(target_id, bool):
            target_id = ""
        if not self._design_workspace.fish_targets:
            QMessageBox.information(self, "缺少 FISH 靶标", "请先添加或从选区/特征提取靶转录本。")
            return
        old = self._fish_design_dialog
        if old is not None and old.isVisible():
            old.raise_()
            old.activateWindow()
            return
        dialog = FishDesignDialog(self._design_workspace.fish_targets,
                                  current_context=self._design_context_token,
                                  default_target_id=target_id, parent=self)
        dialog.save_run_requested.connect(lambda run: self._save_fish_design_run(run)
                                          if dialog._context_valid() else None)
        dialog.help_requested.connect(lambda: self._show_help("fish", parent=dialog))
        dialog.target_region_activated.connect(lambda target, start, end: self._focus_fish_source_region(target, start, end)
                                              if dialog._context_valid() else None)
        self._fish_design_dialog = dialog
        dialog.show()

    def _on_review_fish_run(self, run_id):
        run = next((r for r in self._design_workspace.probe_runs if r.run_id == run_id), None)
        if run is None:
            return
        old = self._fish_design_dialog
        if old is not None and old.isVisible():
            old.raise_()
            old.activateWindow()
            return
        dialog = FishDesignDialog(self._design_workspace.fish_targets,
                                  current_context=self._design_context_token,
                                  default_target_id=run.target_id,
                                  existing_run=run, parent=self)
        dialog.help_requested.connect(lambda: self._show_help("fish", parent=dialog))
        dialog.target_region_activated.connect(lambda target, start, end: self._focus_fish_source_region(target, start, end)
                                              if dialog._context_valid() else None)
        self._fish_design_dialog = dialog
        dialog.show()

    def _save_fish_design_run(self, run):
        try:
            target = next(t for t in self._design_workspace.fish_targets if t.target_id == run.target_id)
            if target.sequence_sha256 != run.target_sha256:
                raise ValueError("靶标序列已变化")
            self.add_probe_run(run)
        except (StopIteration, ValueError) as exc:
            QMessageBox.warning(self, "保存设计失败", str(exc))
            return
        if self._fish_design_dialog is not None:
            self._fish_design_dialog.adopt_current_context()
        self._design_panel.show()

    def _focus_fish_source_region(self, target, start0, end0):
        if self._record is None or self._project_state is None:
            return
        mapped = target_window_to_source(target, start0, end0)
        if mapped is None:
            self._status_bar.showMessage("探针跨来源片段边界；仅在 RNA 轨道定位")
            return
        source_start, source_end, _segment = mapped
        if not source_mapping_matches_sequence(
            target, str(self._record.seq), self._project_state.current.version_id
        ):
            self._status_bar.showMessage("来源版本或序列已变化；未跳转 DNA 序列")
            return
        self._tab_widget.setCurrentIndex(1)
        self._seq_view.set_selection(source_start, source_end)
        self._seq_view.scroll_to_base(source_start)

    def _execute_design_change(self, after: DesignWorkspace, description: str) -> bool:
        if self._record is None and not self._fish_workspace_mode:
            raise ValueError("请先打开或新建项目")
        before = self._design_workspace
        if after == before:
            return False
        self._execute_document_command(CallableCommand(
            description,
            redo=lambda: self._apply_design_workspace(after),
            undo=lambda: self._apply_design_workspace(before),
        ))
        self._refresh_undo_redo_actions()
        return True

    def _apply_design_workspace(self, workspace: DesignWorkspace):
        if self._active_session.preview is not None:
            return False
        self._design_workspace = workspace
        if self._record is not None:
            enzymes = self._find_common_enzymes(self._record)
            self._seq_view.set_sequence(
                str(self._record.seq), list(self._record.features),
                cut_sites=enzymes,
                primers=self._visible_primer_dicts(workspace),
            )
            self._sequence_overview.set_data(
                len(self._record.seq), list(self._record.features),
                self._seq_view._cut_site_infos,
            )
            self._plasmid_view.set_plasmid(
                len(self._record.seq), self._record.features, enzymes,
                name=self._display_name(), seq=str(self._record.seq),
            )
            self._seq_view.set_selected_enzyme_names(
                self._enzyme_panel.selected_enzyme_names()
            )
            self._plasmid_view.set_selected_enzyme_names(
                self._enzyme_panel.selected_enzyme_names()
            )
            self._refresh_info()
        elif self._fish_workspace_mode:
            self._show_fish_workspace()
        self._design_panel.refresh(
            workspace,
            current_version=(self._project_state.current.version_id
                             if self._project_state is not None else None),
            primer_provenance=self._primer_provenance(),
        )
        self._update_modified_state()

    def add_fish_target(self, target: FishTarget):
        """在文档对象层添加独立转录本，并接入统一撤销栈。"""
        if self._record is None and not self._fish_workspace_mode:
            raise ValueError("请先打开项目")
        before = self._design_workspace
        after = replace(before, fish_targets=before.fish_targets + (target,))
        self._execute_design_change(after, "添加 FISH 靶转录本")
        self._design_panel.show()
        self._status_bar.showMessage(f"已添加 FISH 靶转录本 {target.name}（{len(target.target_sequence):,} nt）")

    def add_probe_run(self, run: ProbeDesignRun):
        """Append a frozen FISH design analysis using the document undo stack."""
        if self._record is None and not self._fish_workspace_mode:
            raise ValueError("请先打开项目")
        before = self._design_workspace
        after = replace(before, probe_runs=before.probe_runs + (run,))
        self._execute_design_change(after, "添加探针设计运行")

    def _on_edit_design_object(self, kind: str, object_id: str):
        workspace = self._design_workspace
        if kind == "primer":
            primer = next((p for p in workspace.primers if p.primer_id == object_id), None)
            if primer is None:
                return
            dialog = PrimerEditDialog(primer, self)
            if confirm_edit(dialog) != QDialog.DialogCode.Accepted:
                return
            try:
                new_sequence = dialog.sequence_input.text().strip().upper()
                edited = replace(
                    primer, name=dialog.name_input.text().strip(),
                    sequence_5to3=new_sequence,
                    status="stale" if new_sequence != primer.sequence_5to3 else primer.status,
                )
                after = replace(workspace, primers=tuple(
                    edited if p.primer_id == object_id else p for p in workspace.primers
                ))
            except ValueError as exc:
                QMessageBox.warning(self, "引物编辑无效", str(exc))
                return
        elif kind == "target":
            target = next((t for t in workspace.fish_targets if t.target_id == object_id), None)
            if target is None:
                return
            dialog = FishTargetDialog(self, preset_target=target)
            dialog.setWindowTitle("编辑 FISH 靶标元数据")
            if confirm_edit(dialog) != QDialog.DialogCode.Accepted or dialog.target is None:
                return
            edited = dialog.target
            identity_changed = (edited.taxon_id != target.taxon_id or
                                edited.accession_version != target.accession_version or
                                edited.transcript_id != target.transcript_id)
            after = replace(
                workspace,
                fish_targets=tuple(edited if t.target_id == object_id else t
                                   for t in workspace.fish_targets),
                probe_runs=tuple(
                    replace(run, status="stale") if identity_changed and run.target_id == object_id
                    else run for run in workspace.probe_runs
                ),
            )
        else:
            return  # 运行与候选是不可变分析快照；需重新运行设计。
        self._execute_design_change(after, "编辑引物" if kind == "primer" else "编辑 FISH 靶标")

    def _on_delete_design_object(self, kind: str, object_id: str):
        workspace = self._design_workspace
        if kind == "primer":
            after = replace(workspace, primers=tuple(p for p in workspace.primers if p.primer_id != object_id))
        elif kind == "target":
            after = replace(
                workspace,
                fish_targets=tuple(t for t in workspace.fish_targets if t.target_id != object_id),
                probe_runs=tuple(r for r in workspace.probe_runs if r.target_id != object_id),
            )
        elif kind == "run":
            after = replace(workspace, probe_runs=tuple(r for r in workspace.probe_runs if r.run_id != object_id))
        else:
            return
        if after == workspace:
            return
        reply = QMessageBox.question(
            self, "删除设计对象", "确认删除所选对象？删除靶标时其设计运行也会一并删除，可撤销。",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Cancel,
        )
        if reply == QMessageBox.StandardButton.Yes:
            self._execute_design_change(after, "删除设计对象")

    def _apply_dialog_backfill(self, dialog, source: str, *, expected=None):
        if self._active_session.preview is not None:
            return False
        """N05: 对话框回填 -> 序列视图引物轨道/产物特征"""
        if expected is not None and not expected.current(self):
            return False
        data = dialog.backfill_result()
        if not data:
            return
        primers, features = data
        if not primers:
            return
        if not self._record or not self._seq_view:
            return

        # G1: 设计对象及产物特征是文档真值；轨道只负责投影。
        before_workspace = self._design_workspace
        before_features = list(self._record.features)
        previous_tab = self._tab_widget.currentIndex()
        sequence = str(self._record.seq)
        version = self._project_state.current.version_id
        added_primers = []
        for item in primers:
            start, end, direction = item["start"], item["end"], item["direction"]
            if not 0 <= start < end <= len(sequence) or direction not in (-1, 1):
                return False
            binding = sequence[start:end]
            if expected is not None:
                target = binding if direction == 1 else str(Seq(binding).reverse_complement())
                if not item["sequence"].upper().endswith(target.upper()):
                    return False
            full_sequence = item.get("sequence") or (
                binding if direction == 1 else str(Seq(binding).reverse_complement())
            )
            added_primers.append(PrimerEntity(
                uuid4().hex, item["name"], full_sequence.upper(),
                start, end, direction, version,
            ))
        added_features = deepcopy(list(features))
        import json
        for feature in added_features:
            stored = feature.qualifiers.get("sproutgene_primer3_provenance")
            if not stored:
                continue
            text = stored[0] if isinstance(stored, list) else stored
            provenance = json.loads(text)
            provenance["primer_entity_ids"] = [primer.primer_id for primer in added_primers]
            feature.qualifiers["sproutgene_primer3_provenance"] = [json.dumps(
                provenance, ensure_ascii=False, sort_keys=True, allow_nan=False)]
        after_workspace = replace(
            before_workspace, primers=before_workspace.primers + tuple(added_primers)
        )

        def apply_document_state(workspace, record_features, tab_index, scroll_to=None):
            self._record.features = list(record_features)
            self._apply_design_workspace(workspace)
            self._tab_widget.setCurrentIndex(tab_index)
            if scroll_to is not None:
                self._seq_view.scroll_to_base(scroll_to)

        command = CallableCommand(
            f"{source}回填",
            redo=lambda: apply_document_state(
                after_workspace,
                before_features + added_features,
                1,
                added_primers[0].start0,
            ),
            undo=lambda: apply_document_state(
                before_workspace,
                before_features,
                previous_tab,
            ),
        )
        self._execute_document_command(command)
        self._refresh_undo_redo_actions()
        self._status_bar.showMessage(
            f"{source}: 已回填 {len(primers)} 条引物到序列视图"
        )
        return True

    def _on_gel(self):
        return self._open_lanes(self._active_session.analysis_results.get("gel", ()), "manual")

    def _open_lanes(self, lanes, kind):
        session = self._active_session
        source = DocumentSource.capture(self)
        def finished(dialog, code):
            if source.current(self):
                session.analysis_results["gel"] = tuple(dialog._lanes)
                self._log_action("虚拟凝胶电泳")
        return present(self, ("gel", source, kind), lambda: GelDialog(self, lanes), finished)

    def _on_digest_gel(self, all_fragments: bool):
        panel = self._enzyme_panel
        if self._record is None or not panel._get_selected_enzymes():
            QMessageBox.information(self, '无法导入酶切结果', '请先加载 DNA、选择酶并运行酶切。')
            return
        fragments = panel.available_fragments()
        indices = range(len(fragments)) if all_fragments else tuple(
            index for index in range(len(fragments))
            if panel._fragment_table.cellWidget(index, 0).isChecked()
        )
        project = self._project_state
        try:
            lane = digest_lane(
                fragments, indices, enzymes=panel._get_selected_enzymes(),
                topology=self._record.annotations.get('topology', 'circular'),
                template_length=len(self._record), template_name=self._record.name,
                project_id=project.project_id if project else '',
                version_id=project.current.version_id if project else '',
                source_file=self._current_file or '',
                label='酶切全部片段' if all_fragments else '酶切所选片段',
            )
        except ValueError as exc:
            QMessageBox.information(self, '无法导入酶切结果', str(exc))
            return
        return self._open_lanes((lane,), ("digest", repr(lane)))

    def _on_alignment(self):
        source = DocumentSource.capture(self)
        def create():
            seq = str(self._record.seq) if self._record else ""
            dialog = AlignmentDialog(self, ref_seq=seq)
            dialog.reference_coordinate_selected.connect(
                lambda position: self._on_alignment_reference_coordinate(position)
                if source.current(self) else None)
            return dialog
        return present(self, ("alignment", source), create)

    def _on_multiple_alignment(self):
        source = DocumentSource.capture(self)
        def finished(dialog, code):
            if source.current(self) and dialog._result is not None:
                self._active_session.analysis_results["mafft"] = dialog._result
        return present(self, ("mafft", source),
            lambda: MafftDialog(self, current_record=deepcopy(self._record)), finished)

    def _on_alignment_reference_coordinate(self, position: int):
        """比对结果列 → 当前项目参考序列的单碱基定位。"""
        if not self._record or not 0 <= position < len(self._record.seq):
            return
        self._tab_widget.setCurrentIndex(1)
        self._seq_view.set_selection(position, position + 1)
        self._seq_view.scroll_to_base(position)
        self._status_bar.showMessage(f"比对定位到参考序列: {position + 1:,} bp")

    def _on_toggle_dark_theme(self, checked: bool):
        """旧版暗色开关入口，映射到显式深/浅色模式。"""
        self._apply_theme_mode("dark" if checked else "light")

    def _on_export_sgene(self):
        if self._active_session.preview is not None:
            return False
        if not self._record and not self._fish_workspace_mode:
            QMessageBox.information(self, "提示", "请先打开或新建一个项目")
            return
        filepath, _ = QFileDialog.getSaveFileName(
            self, "导出为 .sgene", "", "SproutGene (*.sgene)"
        )
        if filepath:
            if not filepath.lower().endswith(".sgene"):
                filepath += ".sgene"
            try:
                self._write_document_file(self._record, filepath, project=self._project_state,
                             design_workspace=self._design_workspace)
                self._status_bar.showMessage(f"已导出: {filepath}")
                self._log_action(f"导出 .sgene: {os.path.basename(filepath)}")
            except SaveCancelled:
                self._status_bar.showMessage("导出已取消")
            except Exception as e:
                QMessageBox.warning(self, "导出失败", f"导出 .sgene 失败:\n{e}")

    def _on_codon_optimize(self):
        if self._active_session.preview is not None:
            return False
        from sproutgene.ui.codon_result_dialog import CodonResultDialog
        if not self._record:
            QMessageBox.information(self, "提示", "请先打开一个文件")
            return
        if not any(f.type == "CDS" for f in self._record.features):
            QMessageBox.information(
                self, "提示",
                "当前文件没有 CDS 特征。密码子优化仅支持编码序列，"
                "请打开包含 CDS 注释的文件。",
            )
            return
        return self._product_tool("codon", lambda: CodonResultDialog(
            self._record, source_file=self._current_file, project=self._project_state, parent=self))

    def _on_batch_convert(self):
        files, _ = QFileDialog.getOpenFileNames(
            self, "选择要转换的文件", "",
            "序列文件 (*.gb *.gbk *.fasta *.fa *.dna *.sgene);;所有文件 (*)"
        )
        if not files:
            return

        out_dir = QFileDialog.getExistingDirectory(self, "选择输出目录")
        if not out_dir:
            return

        fmt, ok = QInputDialog.getItem(
            self, "目标格式", "选择:",
            ["genbank", "fasta"], 0, False
        )
        if not ok:
            return

        out_ext = ".gb" if fmt == "genbank" else ".fasta"
        planned = []
        seen_destinations = set()
        failures = []
        for source in files:
            target = os.path.join(
                out_dir, os.path.splitext(os.path.basename(source))[0] + out_ext
            )
            key = os.path.normcase(os.path.abspath(target)).casefold()
            if key in seen_destinations:
                failures.append(f"{source}: 输出文件名与另一输入冲突，已跳过")
                continue
            seen_destinations.add(key)
            if os.path.realpath(source) == os.path.realpath(target):
                failures.append(f"{source}: 输入与输出是同一文件，已跳过")
                continue
            planned.append((source, target))

        if fmt == "fasta" and planned:
            choice = QMessageBox.question(
                self, "FASTA仅导出序列",
                "FASTA不会保留特征、拓扑及项目状态。确定继续批量导出序列吗？",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Cancel,
            )
            if choice != QMessageBox.StandardButton.Yes:
                return

        existing = [target for _, target in planned if os.path.exists(target)]
        if existing:
            choice = QMessageBox.question(
                self, "输出文件已存在",
                f"有 {len(existing)} 个目标文件已存在。是否覆盖这些文件？\n"
                "选择“否”将跳过已存在的文件。",
                QMessageBox.StandardButton.Yes
                | QMessageBox.StandardButton.No
                | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Cancel,
            )
            if choice == QMessageBox.StandardButton.Cancel:
                return
            if choice == QMessageBox.StandardButton.No:
                failures.extend(f"{target}: 已存在，按选择跳过" for target in existing)
                planned = [(source, target) for source, target in planned
                           if not os.path.exists(target)]

        count = 0
        for source, target in planned:
            try:
                rec = sproutgene.load(source)
                sproutgene.save(rec, target, fmt)
                count += 1
            except Exception as e:
                failures.append(f"{source}: {e}")

        detail = ""
        if failures:
            shown = failures[:10]
            detail = "\n\n失败明细:\n" + "\n".join(shown)
            if len(failures) > 10:
                detail += f"\n... 其余 {len(failures) - 10} 个失败"

        QMessageBox.information(
            self, "批量转换完成",
            f"成功转换 {count}/{len(files)} 个文件{detail}"
        )
        self._log_action(f"批量转换: {count} 文件 → {fmt}")

    def _on_llm_design(self):
        if not self._record:
            QMessageBox.information(self, "提示", "请先打开一个质粒文件")
            return

        enzymes = self._find_common_enzymes(self._record)
        features = self._record.features[:10]
        feat_lines = []
        for f in features:
            label = self._extract_feature_label(f)
            feat_lines.append(
                f"  {f.type}: {label} "
                f"({int(f.location.start)+1}-{int(f.location.end)})"
            )

        enzyme_lines = []
        for name, positions in enzymes:
            pos_str = ", ".join(str(p) for p in positions[:5])
            enzyme_lines.append(f"  {name}: {pos_str}")

        context = {
            "plasmid_name": self._record.name,
            "plasmid_length": len(self._record.seq),
            "topology": self._record.annotations.get("topology", "circular"),
            "feature_count": len(self._record.features),
            "features_summary": "\n".join(feat_lines),
            "enzymes_summary": "\n".join(enzyme_lines[:15]),
        }

        source = DocumentSource.capture(self)
        signature = self._feature_signature(self._record.features, ignore_color=True)

        def create():
            dialog = LLMDesignDialog(self, plasmid_context=context,
                                     enzyme_data=deepcopy(enzymes), record=deepcopy(self._record))
            dialog.source_valid = lambda: (source.current(self)
                and signature == self._feature_signature(self._record.features, ignore_color=True))
            return dialog

        return present(self, ("llm", source, signature), create)
