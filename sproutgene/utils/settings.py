"""用户配置管理

使用 QSettings 持久化用户偏好和最近文件列表。
"""
from PySide6.QtCore import QSettings

from sproutgene.core.thermodynamics import TmConditions
from sproutgene.ui.feature_visibility import normalize_hidden_types


ORGANIZATION = "SproutGene"
APPLICATION = "SproutGene"

MAX_RECENT_FILES = 5
THEME_MODES = ("system", "light", "dark")
PLASMID_ENZYME_FILTER_MODES = ("all", "unique", "selected")
SEQUENCE_ENZYME_FILTER_MODES = ("all", "unique", "selected")
SEQUENCE_CUT_SITE_STYLES = ("adaptive", "expanded", "cut_only")
_PLASMID_DISPLAY_DEFAULTS = {
    "show_features": True,
    "show_cut_sites": True,
    "show_coordinates": True,
    "show_feature_labels": True,
    "show_enzyme_labels": True,
    "show_short_feature_outer_labels": True,
    "enzyme_filter": "all",
}
_SEQUENCE_DISPLAY_DEFAULTS = {
    "show_features": True,
    "show_cut_sites": True,
    "show_coordinates": True,
    "show_feature_labels": True,
    "show_enzyme_labels": True,
    "show_short_feature_outer_labels": True,
    "show_complement": True,
    "enzyme_filter": "all",
    "cut_site_style": "adaptive",
}
SEQUENCE_TRANSLATION_FRAMES = ("+1", "+2", "+3", "-1", "-2", "-3")
_TM_CONDITIONS_DEFAULTS = TmConditions()


def _settings() -> QSettings:
    # The organization/application overload always uses NativeFormat on macOS,
    # even after setDefaultFormat(IniFormat). Respect explicit test/capture paths.
    return QSettings(QSettings.defaultFormat(), QSettings.Scope.UserScope,
                     ORGANIZATION, APPLICATION)


def get_mafft_executable() -> str:
    """Return the last working MAFFT path, or a locally discoverable default."""
    import shutil
    import sys
    from pathlib import Path

    saved = _settings().value("mafft_executable", "", type=str).strip()
    if saved:
        return saved
    found = shutil.which("mafft")
    if found:
        return found
    alongside_python = Path(sys.prefix) / "bin" / "mafft"
    return str(alongside_python) if alongside_python.is_file() else "mafft"


def set_mafft_executable(path: str) -> None:
    """Remember a successfully used executable for the next desktop session."""
    _settings().setValue("mafft_executable", str(path).strip())


def get_primer3_engine_directory() -> str:
    """An explicit tested GUI engine directory; empty means the bundled engine."""
    return _settings().value("primer3_engine/directory", "", type=str).strip()


def set_primer3_engine_directory(path: str) -> None:
    """Persist only the GUI preference, independent of the SDK environment."""
    _settings().setValue("primer3_engine/directory", str(path).strip())


def get_recent_files() -> list[str]:
    """返回最近文件列表（最新的在前）"""
    s = _settings()
    count = s.beginReadArray("recent_files")
    files = []
    for i in range(count):
        s.setArrayIndex(i)
        path = s.value("path", "")
        if path:
            files.append(path)
    s.endArray()
    return files


def add_recent_file(filepath: str) -> None:
    """添加文件到最近列表（去重，保持最多 MAX_RECENT_FILES 个）"""
    files = get_recent_files()
    if filepath in files:
        files.remove(filepath)
    files.insert(0, filepath)
    files = files[:MAX_RECENT_FILES]

    s = _settings()
    s.beginWriteArray("recent_files")
    for i, path in enumerate(files):
        s.setArrayIndex(i)
        s.setValue("path", path)
    s.endArray()


def clear_recent_files() -> None:
    """清空最近文件列表"""
    s = _settings()
    s.remove("recent_files")


def get_theme_mode() -> str:
    """读取主题模式（``system``、``light`` 或 ``dark``）。

    新安装默认跟随系统。存在旧版 ``dark_theme`` 配置时，迁移为对应的显式
    明/暗模式，以免升级后改变用户之前主动选择的外观。
    """
    s = _settings()
    mode = s.value("theme_mode", None, type=str)
    if mode in THEME_MODES:
        return mode
    if s.contains("dark_theme"):
        return "dark" if bool(s.value("dark_theme", False, type=bool)) else "light"
    return "system"


def set_theme_mode(mode: str) -> None:
    """保存主题模式。"""
    if mode not in THEME_MODES:
        raise ValueError(f"不支持的主题模式: {mode}（可用: {', '.join(THEME_MODES)}）")
    s = _settings()
    s.setValue("theme_mode", mode)


def get_dark_theme() -> bool:
    """旧版兼容：仅在显式深色模式下返回 ``True``。"""
    return get_theme_mode() == "dark"


def set_dark_theme(enabled: bool) -> None:
    """旧版兼容：将布尔偏好转换为显式明/暗主题模式。"""
    set_theme_mode("dark" if enabled else "light")


def get_plasmid_display_options() -> dict:
    """读取质粒图谱显示偏好；缺失或旧配置均回退为完整显示。"""
    s = _settings()
    values = {}
    for key, default in _PLASMID_DISPLAY_DEFAULTS.items():
        if isinstance(default, bool):
            values[key] = s.value(f"plasmid_display/{key}", default, type=bool)
        else:
            values[key] = s.value(f"plasmid_display/{key}", default, type=str)
    if values["enzyme_filter"] not in PLASMID_ENZYME_FILTER_MODES:
        values["enzyme_filter"] = "all"
    return values


def get_hidden_feature_types() -> frozenset[str]:
    """Shared display preference; types not seen before stay visible."""
    return normalize_hidden_types(_settings().value("feature_visibility/hidden_types", []))


def set_hidden_feature_types(types) -> None:
    _settings().setValue("feature_visibility/hidden_types", sorted(normalize_hidden_types(types)))


def set_plasmid_display_options(values: dict) -> None:
    """保存图谱显示偏好，不保存与当前文件相关的酶面板选择。"""
    merged = dict(_PLASMID_DISPLAY_DEFAULTS)
    merged.update({key: values[key] for key in merged if key in values})
    if merged["enzyme_filter"] not in PLASMID_ENZYME_FILTER_MODES:
        raise ValueError("不支持的酶切位点过滤模式")
    s = _settings()
    for key, value in merged.items():
        s.setValue(f"plasmid_display/{key}", value)


def get_sequence_display_options() -> dict:
    """读取线性序列视图显示偏好；默认完整显示双链和所有图层。"""
    s = _settings()
    values = {}
    for key, default in _SEQUENCE_DISPLAY_DEFAULTS.items():
        if isinstance(default, bool):
            values[key] = s.value(f"sequence_display/{key}", default, type=bool)
        else:
            values[key] = s.value(f"sequence_display/{key}", default, type=str)
    if values["enzyme_filter"] not in SEQUENCE_ENZYME_FILTER_MODES:
        values["enzyme_filter"] = "all"
    if values["cut_site_style"] not in SEQUENCE_CUT_SITE_STYLES:
        values["cut_site_style"] = "adaptive"
    return values


def set_sequence_display_options(values: dict) -> None:
    """保存线性序列视图偏好，不保存当前文件的酶面板勾选。"""
    merged = dict(_SEQUENCE_DISPLAY_DEFAULTS)
    merged.update({key: values[key] for key in merged if key in values})
    if merged["enzyme_filter"] not in SEQUENCE_ENZYME_FILTER_MODES:
        raise ValueError("不支持的酶切位点过滤模式")
    if merged["cut_site_style"] not in SEQUENCE_CUT_SITE_STYLES:
        raise ValueError("不支持的酶切位点样式")
    s = _settings()
    for key, value in merged.items():
        s.setValue(f"sequence_display/{key}", value)


def get_sequence_translation_frames() -> set[str]:
    """读取启用的 CDS 阅读框；旧配置默认显示全部真实 CDS 阅读框。"""
    s = _settings()
    values = s.value("sequence_display/translation_frames", None)
    if values is None:
        return set(SEQUENCE_TRANSLATION_FRAMES)
    if isinstance(values, str):
        values = [values]
    frames = {str(value) for value in values}
    return frames & set(SEQUENCE_TRANSLATION_FRAMES)


def set_sequence_translation_frames(frames: set[str] | list[str]) -> None:
    """保存六个 CDS 阅读框的可见状态。"""
    frames = {str(frame) for frame in frames}
    if not frames <= set(SEQUENCE_TRANSLATION_FRAMES):
        raise ValueError("不支持的 CDS 阅读框")
    _settings().setValue(
        "sequence_display/translation_frames",
        [frame for frame in SEQUENCE_TRANSLATION_FRAMES if frame in frames],
    )


def get_tm_conditions() -> TmConditions:
    """读取选区 Tm 条件；损坏或旧配置整体回退至推荐默认值。"""
    s = _settings()
    defaults = _TM_CONDITIONS_DEFAULTS
    values = {
        "mv_conc": s.value("tm_conditions/mv_conc", defaults.mv_conc, type=float),
        "dv_conc": s.value("tm_conditions/dv_conc", defaults.dv_conc, type=float),
        "dntp_conc": s.value("tm_conditions/dntp_conc", defaults.dntp_conc, type=float),
        "dna_conc": s.value("tm_conditions/dna_conc", defaults.dna_conc, type=float),
        "dmso_conc": s.value("tm_conditions/dmso_conc", defaults.dmso_conc, type=float),
        "dmso_fact": s.value("tm_conditions/dmso_fact", defaults.dmso_fact, type=float),
        "formamide_conc": s.value(
            "tm_conditions/formamide_conc", defaults.formamide_conc, type=float,
        ),
        "annealing_temp_c": s.value(
            "tm_conditions/annealing_temp_c", defaults.annealing_temp_c, type=float,
        ),
        "max_nn_length": s.value(
            "tm_conditions/max_nn_length", defaults.max_nn_length, type=int,
        ),
        "tm_method": s.value("tm_conditions/tm_method", defaults.tm_method, type=str),
        "salt_corrections_method": s.value(
            "tm_conditions/salt_corrections_method",
            defaults.salt_corrections_method,
            type=str,
        ),
    }
    try:
        return TmConditions(**values)
    except (TypeError, ValueError):
        return defaults


def set_tm_conditions(conditions: TmConditions) -> None:
    """保存选区 Tm 条件；仅影响本机用户偏好。"""
    if not isinstance(conditions, TmConditions):
        raise TypeError("conditions 必须是 TmConditions")
    s = _settings()
    for key in (
        "mv_conc", "dv_conc", "dntp_conc", "dna_conc", "dmso_conc", "dmso_fact",
        "formamide_conc", "annealing_temp_c", "max_nn_length", "tm_method",
        "salt_corrections_method",
    ):
        s.setValue(f"tm_conditions/{key}", getattr(conditions, key))


def get_enzyme_groups():
    """Load local named selections, with no sequence or cut coordinates."""
    from sproutgene.core.enzyme_groups import decode_groups
    raw = _settings().value("enzyme_panel/groups", "", type=str)
    if not raw:
        return ()
    try:
        return decode_groups(raw)
    except ValueError:
        return ()


def set_enzyme_groups(groups):
    from sproutgene.core.enzyme_groups import encode_groups
    _settings().setValue("enzyme_panel/groups", encode_groups(groups))


def get_enzyme_panel_preferences():
    from sproutgene.core.enzyme_groups import FILTER_MODES
    s = _settings()
    mode = s.value("enzyme_panel/filter_mode", "all", type=str)
    return {"filter_mode": mode if mode in FILTER_MODES else "all",
            "active_group": s.value("enzyme_panel/active_group", "", type=str)}


def set_enzyme_panel_preferences(filter_mode, active_group=""):
    from sproutgene.core.enzyme_groups import FILTER_MODES
    if filter_mode not in FILTER_MODES:
        raise ValueError("未知酶筛选模式")
    s = _settings()
    s.setValue("enzyme_panel/filter_mode", filter_mode)
    s.setValue("enzyme_panel/active_group", active_group or "")


def remove_recent_file(filepath: str) -> None:
    """Remove a single recent entry, without modifying the file itself."""
    files = [p for p in get_recent_files() if p != filepath]
    store = _settings()
    store.beginWriteArray("recent_files", len(files))
    for index, path in enumerate(files):
        store.setArrayIndex(index)
        store.setValue("path", path)
    store.endArray()
