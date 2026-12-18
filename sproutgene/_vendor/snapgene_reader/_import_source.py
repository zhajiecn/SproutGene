"""SproutGene-authored bounded input and import-time text evidence.

The MIT reader retains its parsing semantics. This module does not execute HTML,
read external URLs, or depend on the original reader/converter distributions.
"""
from dataclasses import dataclass
import hashlib
import io
import json
from sproutgene.core.html_text import HtmlTextLimits, RULE_VERSION, convert_html, normalize_snapgene_text

SOURCE_KEY = "sproutgene_html_import_source_v1"
UPSTREAM_SHA256 = "d9fb32db7560ef99189af56822ffeec6fa5bad910c3ce015d671d1dd93206c19"


@dataclass(frozen=True)
class ReaderLimits:
    file_bytes: int = 67_108_864
    xml_packet_bytes: int = 8_388_608
    aggregate_raw_text_bytes: int = 8_388_608
    snapshot_bytes: int = 16_777_216
    html: HtmlTextLimits = HtmlTextLimits()

    def __post_init__(self):
        for name in ("file_bytes", "xml_packet_bytes", "aggregate_raw_text_bytes", "snapshot_bytes"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
        if not isinstance(self.html, HtmlTextLimits):
            raise TypeError("html must be HtmlTextLimits")


def bounded_input(filepath, fileobject, limits):
    if (filepath is None) == (fileobject is None):
        raise ValueError("Provide exactly one filepath or fileobject")
    handle = open(filepath, "rb") if filepath is not None else fileobject
    try:
        raw = handle.read(limits.file_bytes + 1)
        if not isinstance(raw, bytes):
            raise ValueError("SnapGene input must be a binary file")
        if len(raw) > limits.file_bytes:
            raise ValueError(f"SnapGene file exceeds file_bytes limit {limits.file_bytes}")
        return io.BytesIO(raw), hashlib.sha256(raw).hexdigest()
    finally:
        # The upstream interface closes supplied handles on success. Retain that
        # behavior and close them on failure too; SDK callers pass a path.
        handle.close()


class ImportSource:
    def __init__(self, file_sha256, limits):
        self.limits, self.raw_bytes = limits, 0
        self.value = dict(schema_version=1, rule_version=RULE_VERSION,
            upstream_reader=dict(version="0.1.23", source_sha256=UPSTREAM_SHA256,
                                 maintenance_version="sg1"),
            source_file_sha256=file_sha256, raw_xml_packets=[], text_fields=[],
            support_boundaries=["Only uncompressed DNA, Notes and Features are decoded; other packet types are ignored.",
                "SeqRecord retains upstream min/max simple feature intervals; compound/circular segment traversal is not reconstructed.",
                "Notes conversion recurses dictionaries only; lists retain their original strings.",
                "This evidence describes import time; later project edits do not rewrite the original source."])

    def xml_packet(self, raw, packet_index, kind):
        if len(raw) > self.limits.xml_packet_bytes:
            raise ValueError(f"packet[{packet_index}] XML exceeds xml_packet_bytes limit {self.limits.xml_packet_bytes}")
        text = raw.decode("utf-8")
        self.value["raw_xml_packets"].append(dict(packet_index=packet_index, kind=kind,
            sha256=hashlib.sha256(raw).hexdigest(), raw_xml=text))
        return text

    def convert(self, value, path):
        if not isinstance(value, str):
            return value
        self.raw_bytes += len(value.encode("utf-8"))
        if self.raw_bytes > self.limits.aggregate_raw_text_bytes:
            raise ValueError(f"{path}: aggregate_raw_text_bytes limit {self.limits.aggregate_raw_text_bytes} exceeded")
        try:
            result = convert_html(value, limits=self.limits.html)
        except ValueError as exc:
            raise ValueError(f"{path}: {exc}") from exc
        converted = normalize_snapgene_text(result.text)
        diagnostics = list(result.diagnostics)
        # The old .dna importer collapses NBSP. Keep this reader-only policy
        # separate from the core/default helper, and preserve raw/core evidence.
        if "\u00a0" in converted:
            converted = converted.replace("\u00a0", " ")
            diagnostics.append("compat:nbsp_to_space")
        self.value["text_fields"].append(dict(path=path, raw_text=value,
            core_text=result.text, converted_text=converted, diagnostics=diagnostics))
        return converted

    def notes(self, obj, path):
        if isinstance(obj, dict):
            for key in obj:
                if key == SOURCE_KEY:
                    raise ValueError(f"{path}/{key}: reserved import-source namespace collision")
                if isinstance(obj[key], str):
                    obj[key] = self.convert(obj[key], f"{path}/{key}")
                elif isinstance(obj[key], dict):
                    self.notes(obj[key], f"{path}/{key}")
        return obj

    def finish(self):
        size = len(json.dumps(self.value, ensure_ascii=False, separators=(",", ":")).encode("utf-8"))
        if size > self.limits.snapshot_bytes:
            raise ValueError(f"import source snapshot exceeds snapshot_bytes limit {self.limits.snapshot_bytes}: {size}")
        return self.value
