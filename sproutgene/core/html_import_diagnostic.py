"""Preference-free HTML import checks using only an independent synthetic DNA file.

This entry point never constructs QApplication, reads settings/recovery or opens
user projects. Original converter/reader namespaces are checked, then blocked.
"""
from __future__ import annotations

import hashlib
import importlib.abc
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import struct
import sys
import tempfile
from xml.etree import ElementTree


SOURCE_KEY = "sproutgene_html_import_source_v1"
RULE_VERSION = "sg-html-text-v1"
UPSTREAM_READER_SHA256 = "d9fb32db7560ef99189af56822ffeec6fa5bad910c3ce015d671d1dd93206c19"
ORIGINAL_NAMES = ("html2text", "snapgene_reader")
REQUIRED_MODULES = (
    "sproutgene.io", "sproutgene.core.html_text",
    "sproutgene._vendor.snapgene_reader",
    "sproutgene._vendor.snapgene_reader.snapgene_reader",
    "sproutgene._vendor.snapgene_reader.version",
)


def qt_module_names(modules) -> list[str]:
    return sorted(name for name in modules
                  if name.split(".", 1)[0] in {"PySide6", "PyQt6", "shiboken6"})


def allowed_frozen_bootstrap(name: str) -> bool:
    # PyInstaller's PySide6 runtime hook imports QtCore before main. Only these
    # already-loaded bootstrap namespaces are allowed, never QtWidgets/QtGui.
    return (name in {"PySide6", "PySide6.QtCore", "PySide6.support", "shiboken6", "shiboken6.Shiboken"}
            or name.startswith("PySide6.support."))


def user_interface_modules(modules) -> list[str]:
    return sorted(name for name in modules
                  if name in {"sproutgene.ui", "sproutgene.settings", "sproutgene.core.session_recovery"}
                  or name.startswith(("sproutgene.ui.", "sproutgene.settings.", "sproutgene.core.session_recovery.")))


def runtime_isolation_report(entry_modules, modules, frozen) -> dict:
    preloaded = qt_module_names(entry_modules)
    unapproved = [name for name in preloaded if not frozen or not allowed_frozen_bootstrap(name)]
    qtcore = modules.get("PySide6.QtCore")
    checked = qtcore is not None
    # Inspect an existing module only: this check never imports Qt or creates an
    # application. QCoreApplication.instance also detects QApplication subclasses.
    absent = not checked or qtcore.QCoreApplication.instance() is None
    added = sorted(set(qt_module_names(modules)) - set(preloaded))
    ui = user_interface_modules(modules)
    return {"preloaded_qt_modules": preloaded,
            "preloaded_qt_module_paths": {name: getattr(entry_modules[name], "__file__", None)
                                          for name in preloaded},
            "unapproved_preloaded_qt_modules": unapproved,
            "new_qt_modules": added, "ui_or_settings_modules": ui,
            "qcore_application_checked": checked,
            "qcore_application_instance_absent": absent,
            "no_qapplication_created": absent,
            "no_settings_or_recovery_used": not ui,
            "qt_bootstrap_only": not unapproved and not added and absent and not ui}


class ForbiddenOriginalImports(importlib.abc.MetaPathFinder):
    def __init__(self):
        self.attempts = []

    def find_spec(self, fullname, path=None, target=None):
        if fullname.split(".", 1)[0] in ORIGINAL_NAMES:
            self.attempts.append(fullname)
            raise ImportError("Original HTML import dependency is forbidden: " + fullname)
        return None


def original_dependency_specs() -> dict:
    found = {}
    for name in ORIGINAL_NAMES:
        try:
            spec = importlib.util.find_spec(name)
            found[name] = None if spec is None else (spec.origin or "namespace-package")
        except (ImportError, ValueError) as exc:
            # A broken spec/module is evidence of a dirty runtime, not absence.
            found[name] = type(exc).__name__ + ": " + str(exc)
    return found


def original_distributions() -> list[dict]:
    rows = []
    for name in ORIGINAL_NAMES:
        try:
            distribution = importlib.metadata.distribution(name)
        except importlib.metadata.PackageNotFoundError:
            continue
        rows.append({"name": distribution.metadata.get("Name", name),
                     "version": distribution.version})
    return rows


def synthetic_dna() -> tuple[bytes, dict]:
    """Generate a format fixture with expectations chosen before any parser runs."""
    sequence = "acGT" * 5
    description_html = "<p>HTML 检查 &amp; 中文</p>"
    qualifier_html = '<b>诊断注释</b> &quot;保留&quot;'
    notes = ElementTree.Element("Notes")
    ElementTree.SubElement(notes, "Description").text = description_html
    notes_xml = ElementTree.tostring(notes, encoding="unicode")
    features = ElementTree.Element("Features")
    feature = ElementTree.SubElement(features, "Feature", {
        "name": "反向来源", "type": "promoter", "directionality": "2"})
    ElementTree.SubElement(feature, "Segment", {
        "range": "3-8", "color": "#3366cc", "type": "standard"})
    qualifier = ElementTree.SubElement(feature, "Q", {"name": "note"})
    ElementTree.SubElement(qualifier, "V", {"text": qualifier_html})
    features_xml = ElementTree.tostring(features, encoding="unicode")

    def packet(kind, content):
        return bytes([kind]) + struct.pack(">I", len(content)) + content

    data = (packet(9, b"SnapGene" + struct.pack(">HHH", 1, 1, 1))
            + packet(0, b"\x03" + sequence.encode("ascii"))
            + packet(6, notes_xml.encode("utf-8"))
            + packet(10, features_xml.encode("utf-8")))
    return data, {
        "sequence": sequence, "topology": "circular",
        "description": "HTML 检查 & 中文",
        "qualifier": "诊断注释 '保留'",
        "raw_texts": {description_html, qualifier_html},
        "raw_xml": {notes_xml, features_xml},
        "raw_xml_by_kind": {6: notes_xml, 10: features_xml},
        "packet_indices": {6: 2, 10: 3},
        "converted_by_raw": {description_html: "HTML 检查 & 中文",
                             qualifier_html: "诊断注释 '保留'"},
    }


def validate_source_snapshot(snapshot, fixture_bytes, expected) -> dict:
    if not isinstance(snapshot, dict):
        raise ValueError("Missing original HTML source snapshot")
    if type(snapshot.get("schema_version")) is not int or snapshot.get("schema_version") != 1 or snapshot.get("rule_version") != RULE_VERSION:
        raise ValueError("Unexpected original HTML source schema/rule version")
    upstream = snapshot.get("upstream_reader")
    if upstream != {"version": "0.1.23", "source_sha256": UPSTREAM_READER_SHA256,
                    "maintenance_version": "sg1"}:
        raise ValueError("Incorrect fixed upstream reader identity")
    if snapshot.get("source_file_sha256") != hashlib.sha256(fixture_bytes).hexdigest():
        raise ValueError("Original DNA digest differs from the fixture")
    packets = snapshot.get("raw_xml_packets")
    if not isinstance(packets, list) or len(packets) != 2:
        raise ValueError("Original Notes/Features XML packets are incomplete")
    indices = set()
    for packet in packets:
        if not isinstance(packet, dict):
            raise ValueError("Invalid original XML packet")
        index, xml = packet.get("packet_index"), packet.get("raw_xml")
        if type(index) is not int or index < 0 or index in indices or not isinstance(xml, str):
            raise ValueError("Invalid original XML packet index/text")
        indices.add(index)
        if packet.get("sha256") != hashlib.sha256(xml.encode("utf-8")).hexdigest():
            raise ValueError("Original XML packet digest does not match its text")
        if type(packet.get("kind")) is not int or packet["kind"] not in {6, 10}:
            raise ValueError("Original XML packet kind must be Notes=6 or Features=10")
        if (xml != expected["raw_xml_by_kind"][packet["kind"]]
                or index != expected["packet_indices"][packet["kind"]]):
            raise ValueError("Original XML packet type/order does not correspond to its source")
    if {packet["kind"] for packet in packets} != {6, 10}:
        raise ValueError("Original Notes/Features packet kinds are incomplete")
    if {packet["raw_xml"] for packet in packets} != expected["raw_xml"]:
        raise ValueError("Original Notes/Features XML text changed")
    fields = snapshot.get("text_fields")
    if not isinstance(fields, list) or len(fields) != 2:
        raise ValueError("Original HTML conversion fields are incomplete")
    paths = set()
    for field in fields:
        if not isinstance(field, dict):
            raise ValueError("Invalid HTML source field")
        if not all(isinstance(field.get(key), str) for key in
                   ("path", "raw_text", "core_text", "converted_text")):
            raise ValueError("HTML source field loses text or source path")
        if not field["path"] or field["path"] in paths:
            raise ValueError("HTML source paths are missing or repeated")
        paths.add(field["path"])
        if not isinstance(field.get("diagnostics"), list):
            raise ValueError("HTML source diagnostics must be explicit")
        if expected["converted_by_raw"].get(field["raw_text"]) != field["converted_text"]:
            raise ValueError("HTML source field associates the wrong original and converted text")
    if {field["raw_text"] for field in fields} != expected["raw_texts"]:
        raise ValueError("Original HTML text was not preserved")
    if {field["converted_text"] for field in fields} != {expected["description"], expected["qualifier"]}:
        raise ValueError("Converted text is inconsistent with the source evidence")
    if "support_boundaries" not in snapshot:
        raise ValueError("Reader support boundaries are absent")
    return {"schema_version": 1, "rule_version": RULE_VERSION,
            "raw_xml_packet_count": len(packets), "text_field_count": len(fields),
            "snapshot_sha256": hashlib.sha256(json.dumps(snapshot, sort_keys=True,
                ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()}


def html_import_check(output_path) -> int:
    entry_modules = dict(sys.modules)
    report = {"mechanism": "maintained_mit_reader_standard_library_converter", "passed": False,
              "frozen": bool(getattr(sys, "frozen", False)),
              "no_settings_or_recovery_used": True, "no_qapplication_created": True}
    guard = ForbiddenOriginalImports()
    try:
        report.update(runtime_isolation_report(entry_modules, sys.modules, report["frozen"]))
        report["old_dependency_specs"] = original_dependency_specs()
        report["old_dependency_distributions"] = original_distributions()
        if any(report["old_dependency_specs"].values()) or report["old_dependency_distributions"]:
            raise ValueError("Original HTML import dependencies remain installed/discoverable")
        if report["qt_bootstrap_only"] is not True:
            raise ValueError("HTML diagnostic entry contains non-bootstrap Qt/UI/settings or an application instance")
        sys.meta_path.insert(0, guard)
        from sproutgene import io
        fixture_bytes, expected = synthetic_dna()
        with tempfile.TemporaryDirectory(prefix="sproutgene-html-import-check-") as temporary:
            source_path, saved_path = Path(temporary) / "synthetic.dna", Path(temporary) / "independent.sgene"
            source_path.write_bytes(fixture_bytes)
            record = io.load(str(source_path))
            if (str(record.seq) != expected["sequence"]
                    or record.annotations.get("topology") != expected["topology"]
                    or record.annotations.get("molecule_type") != "DNA"
                    or record.annotations.get("Description") != expected["description"]
                    or len(record.features) != 1):
                raise ValueError("Synthetic sequence/topology/description/features differ")
            feature = record.features[0]
            if (int(feature.location.start), int(feature.location.end), feature.location.strand,
                    feature.type, feature.qualifiers) != (
                    2, 8, -1, "promoter", {"note": [expected["qualifier"], "color: #3366cc"],
                                         "label": "反向来源"}):
                raise ValueError("Synthetic feature position/direction/color/qualifiers differ")
            snapshot = record.annotations.get(SOURCE_KEY)
            report["source_snapshot"] = validate_source_snapshot(snapshot, fixture_bytes, expected)
            io.save(record, str(saved_path))
            saved_json = json.loads(saved_path.read_text(encoding="utf-8"))
            if saved_json["sequence"]["annotations"].get(SOURCE_KEY) != snapshot:
                raise ValueError("Serialized project loses original HTML evidence")
            source_path.unlink()
            reopened = io.load(str(saved_path))
            if (str(reopened.seq) != str(record.seq) or reopened.annotations != record.annotations
                    or reopened.features != record.features
                    or reopened.id != record.id or reopened.name != record.name
                    or reopened.description != record.description):
                raise ValueError("Independent project reopen changes imported record/evidence")
            report.update(synthetic_read_passed=True, sgene_save_reopen_passed=True,
                          source_snapshot_independent=True, original_file_removed_before_reopen=True,
                          synthetic_dna_sha256=hashlib.sha256(fixture_bytes).hexdigest(),
                          sequence_length=len(record), feature_count=len(record.features))
        report["module_paths"] = {name: getattr(sys.modules.get(name), "__file__", None)
                                  for name in REQUIRED_MODULES}
        report["old_python_modules"] = sorted(name for name in sys.modules
                                               if name.split(".", 1)[0] in ORIGINAL_NAMES)
        report.update(runtime_isolation_report(entry_modules, sys.modules, report["frozen"]))
        report["passed"] = (not guard.attempts and not report["old_python_modules"]
                            and report["qt_bootstrap_only"] is True
                            and all(report["module_paths"].values()))
    except Exception as exc:
        report["error"] = type(exc).__name__ + ": " + str(exc)
    finally:
        if guard in sys.meta_path:
            sys.meta_path.remove(guard)
        report["forbidden_import_attempts"] = guard.attempts
        report.update(runtime_isolation_report(entry_modules, sys.modules, report["frozen"]))
        if report["qt_bootstrap_only"] is not True:
            report["passed"] = False
    Path(output_path).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0 if report["passed"] else 1
