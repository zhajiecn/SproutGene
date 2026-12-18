"""SproutGene's independently written, standard-library HTML text conversion.

This is a visible-text importer, not a browser or a Markdown renderer. Unknown
markup is preserved as written. Entity-decoded text is never parsed again.
Only the separate SnapGene compatibility helper changes quotes or outer space.
"""
from __future__ import annotations

from dataclasses import dataclass
from html import unescape
from html.entities import html5
from html.parser import HTMLParser
import re


RULE_VERSION = "sg-html-text-v1"


class HtmlTextError(ValueError):
    """Conversion failed; there is no complete text result to commit."""


class HtmlTextLimitError(HtmlTextError):
    def __init__(self, resource: str, actual: int, limit: int):
        self.resource, self.actual, self.limit = resource, actual, limit
        super().__init__(f"HTML text {resource} limit exceeded: {actual} > {limit}")


@dataclass(frozen=True)
class HtmlTextLimits:
    input_utf8_bytes: int = 1_048_576
    max_nesting: int = 256
    output_utf8_bytes: int = 2_097_152

    def __post_init__(self):
        for name in ("input_utf8_bytes", "max_nesting", "output_utf8_bytes"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")


@dataclass(frozen=True)
class HtmlTextResult:
    text: str
    diagnostics: tuple[str, ...]
    rule_version: str = RULE_VERSION


_INLINE = frozenset(("a", "b", "strong", "i", "em", "span", "u", "s",
                     "sup", "sub", "code", "font"))
_BLOCK = frozenset(("p", "div", "h1", "h2", "h3", "h4", "h5", "h6", "pre"))
_STRUCTURE = frozenset(("html", "body", "ul", "ol", "li", "table", "thead",
                        "tbody", "tfoot", "tr", "td", "th"))
_OMITTED = frozenset(("script", "style", "head"))
_VOID = frozenset(("br", "hr", "img"))
_KNOWN = _INLINE | _BLOCK | _STRUCTURE | _OMITTED | _VOID
_ENTITY = re.compile(r"&(?:\#(?:[xX][0-9a-fA-F]+|[0-9]+)|[A-Za-z][A-Za-z0-9]*);?")
_ATTRIBUTE = re.compile(r"([^\s=/>]+)(?:\s*=\s*(?:\"([^\"]*)\"|'([^']*)'|([^\s>]+)))?")


def _entity_value(raw: str) -> str:
    if raw.startswith("&#"):
        return unescape(raw)  # The standard HTML5 numeric-codepoint rules.
    name = raw[1:]
    # A complete unknown name must not be partly decoded as a known prefix.
    return html5.get(name, raw)


def _decode_once(text: str) -> str:
    return _ENTITY.sub(lambda match: _entity_value(match.group()), text)


@dataclass
class _Frame:
    tag: str
    ordinal: int = 1
    cells: int = 0


class _TextParser(HTMLParser):
    def __init__(self, source: str, limits: HtmlTextLimits):
        super().__init__(convert_charrefs=False)
        self.source, self.limits = source, limits
        self.parts: list[str] = []
        self.output_bytes = 0
        self.frames: list[_Frame] = []
        self.diagnostics: list[str] = []
        self._diagnostic_set: set[str] = set()
        self._pending_line = False
        self._end_events = 0
        self._unknown_end = False
        # getpos() uses LF-based line offsets, including inside tag attributes.
        self._lines = [0] + [i + 1 for i, value in enumerate(source) if value == "\n"]

    def _diagnose(self, code: str):
        if code not in self._diagnostic_set:
            self._diagnostic_set.add(code)
            self.diagnostics.append(code)

    def _hidden(self) -> bool:
        return any(frame.tag in _OMITTED for frame in self.frames)

    def _offset(self) -> int:
        line, column = self.getpos()
        return self._lines[line - 1] + column

    def _raw_marker(self) -> str:
        start = self._offset()
        end = self.source.find(">", start)
        return self.source[start:end + 1] if end >= 0 else self.source[start:]

    def _append(self, text: str):
        if not text:
            return
        size = self.output_bytes + len(text.encode("utf-8"))
        if size > self.limits.output_utf8_bytes:
            raise HtmlTextLimitError("output_utf8_bytes", size, self.limits.output_utf8_bytes)
        self.parts.append(text)
        self.output_bytes = size

    def _emit(self, text: str):
        if not text or self._hidden():
            return
        if self._pending_line:
            if self.parts and not self.parts[-1].endswith("\n") and not text.startswith("\n"):
                self._append("\n")
            self._pending_line = False
        self._append(text)

    def _line(self):
        if not self._hidden():
            self._pending_line = True

    def _push(self, tag: str, attrs):
        if len(self.frames) >= self.limits.max_nesting:
            raise HtmlTextLimitError("max_nesting", len(self.frames) + 1, self.limits.max_nesting)
        frame = _Frame(tag)
        if tag == "ol":
            try:
                frame.ordinal = int(dict(attrs).get("start", "1"))
            except (ValueError, TypeError):
                self._diagnose("malformed:ordered_start")
        self.frames.append(frame)

    def _start(self, tag: str, attrs, *, self_closing=False):
        hidden_before = self._hidden()
        if not self_closing and tag not in _VOID:
            self._push(tag, attrs)
        if tag in _OMITTED:
            self._diagnose(f"omitted:{tag}")
            return
        if hidden_before or self._hidden():
            return
        if tag not in _KNOWN:
            self._diagnose(f"preserved:unknown_tag:{tag}")
            self._emit(self.get_starttag_text())
        elif tag in _BLOCK or tag in ("ul", "ol", "table", "tr"):
            self._line()
        elif tag in ("br", "hr"):
            self._emit("\n")
        elif tag == "li":
            self._line()
            parent = next((f for f in reversed(self.frames) if f.tag in ("ul", "ol")), None)
            if parent is not None and parent.tag == "ol":
                self._emit(f"{parent.ordinal}. ")
                parent.ordinal += 1
            else:
                self._emit("* ")
        elif tag in ("td", "th"):
            row = next((f for f in reversed(self.frames) if f.tag == "tr"), None)
            if row is not None:
                if row.cells:
                    self._emit("\t")
                row.cells += 1
            else:
                self._diagnose("malformed:cell_without_row")
        elif tag == "img":
            # HTMLParser decodes attributes even with convert_charrefs=False.
            # Read the raw alt value to enforce complete-name, one-pass decoding.
            raw = self.get_starttag_text()
            tag_end = re.match(r"<[^\s/>]+", raw).end()
            for match in _ATTRIBUTE.finditer(raw, tag_end):
                if match.group(1).lower() == "alt":
                    alt = next((v for v in match.groups()[1:] if v is not None), "")
                    self._emit(_decode_once(alt))
                    break
            else:
                self._diagnose("omitted:image_without_alt")

    def handle_starttag(self, tag, attrs):
        self._start(tag, attrs)

    def handle_startendtag(self, tag, attrs):
        self._start(tag, attrs, self_closing=True)

    def handle_endtag(self, tag):
        self._end_events += 1
        hidden_before = self._hidden()
        position = next((i for i in range(len(self.frames) - 1, -1, -1)
                         if self.frames[i].tag == tag), None)
        if position is None:
            self._diagnose(f"malformed:unexpected_end:{tag}")
        else:
            if position != len(self.frames) - 1:
                self._diagnose(f"malformed:mismatched_end:{tag}")
            del self.frames[position:]
        if hidden_before:
            return
        if tag not in _KNOWN:
            self._diagnose(f"preserved:unknown_tag:{tag}")
            # parse_endtag emits the exact interval consumed by HTMLParser.
            # A closing tag can contain quoted '>' characters in malformed
            # attributes; looking for the first '>' would lose source text.
            self._unknown_end = True
        elif tag in _BLOCK or tag in ("ul", "ol", "li", "table", "tr"):
            self._line()

    def set_cdata_mode(self, elem, **kwargs):
        # Unknown <plaintext>/<textarea> markers must not change subsequent
        # conversion rules. Only the explicitly omitted code tags are rawtext.
        if elem in ("script", "style"):
            super().set_cdata_mode(elem, **kwargs)

    def parse_endtag(self, i):
        # The standard parser silently discards </>. Preserve such malformed
        # markers, without copying or replacing its tokenization algorithm.
        raw, events = self.rawdata, self._end_events
        self._unknown_end = False
        end = super().parse_endtag(i)
        if end >= 0 and self._unknown_end:
            self._emit(raw[i:end])
        elif end >= 0 and events == self._end_events:
            self._diagnose("preserved:malformed_marker")
            self._emit(raw[i:end])
        return end

    def handle_data(self, data):
        self._emit(data)

    def _reference(self, prefix: str, name: str):
        start = self._offset()
        end = start + len(prefix) + len(name)
        if self.source[end:end + 1] == ";":
            end += 1
        raw = self.source[start:end]
        decoded = _entity_value(raw)
        if decoded == raw and not raw.startswith("&#"):
            self._diagnose("preserved:unknown_entity")
        self._emit(decoded)

    def handle_entityref(self, name):
        self._reference("&", name)

    def handle_charref(self, name):
        self._reference("&#", name)

    def handle_comment(self, data):
        self._end_events += 1
        if self.source.startswith("<!--", self._offset()):
            self._diagnose("omitted:comment")
        else:
            self._diagnose("preserved:malformed_marker")
            self._emit(self._raw_marker())

    def handle_decl(self, decl):
        self._diagnose("omitted:declaration")

    def handle_pi(self, data):
        self._diagnose("preserved:processing_instruction")
        self._emit(self._raw_marker())

    def unknown_decl(self, data):
        self._diagnose("preserved:unknown_declaration")
        self._emit(self._raw_marker())

    def close(self):
        # Python 3.11.15's EOF recovery may consume an incomplete <tag or </tag
        # without any callback. Such uncertain markers are scientific literals.
        if (self.rawdata and not self.cdata_elem
                and re.match(r"</?[A-Za-z]", self.rawdata)):
            self._diagnose("preserved:incomplete_marker")
            self._emit(self.rawdata)
            self.rawdata = ""
        elif (self.rawdata and not self.cdata_elem
              and _ENTITY.fullmatch(self.rawdata)):
            # HTMLParser may leave a complete semicolon-free reference in its
            # EOF buffer. Use the same complete-name rule as image alt values.
            raw = self.rawdata
            decoded = _entity_value(raw)
            if decoded == raw and not raw.startswith("&#"):
                self._diagnose("preserved:unknown_entity")
            self._emit(decoded)
            self.rawdata = ""
        super().close()

    def result(self) -> HtmlTextResult:
        for frame in self.frames:
            self._diagnose(f"malformed:unclosed_tag:{frame.tag}")
        return HtmlTextResult("".join(self.parts), tuple(self.diagnostics))


def convert_html(text: str, *, limits: HtmlTextLimits = HtmlTextLimits()) -> HtmlTextResult:
    """Convert a complete string, or fail explicitly without a partial result."""
    if not isinstance(text, str):
        raise TypeError("HTML text must be a string")
    if not isinstance(limits, HtmlTextLimits):
        raise TypeError("limits must be HtmlTextLimits")
    try:
        size = len(text.encode("utf-8"))
    except UnicodeError as error:
        raise HtmlTextError("HTML text is not valid UTF-8 Unicode") from error
    if size > limits.input_utf8_bytes:
        raise HtmlTextLimitError("input_utf8_bytes", size, limits.input_utf8_bytes)
    parser = _TextParser(text, limits)
    try:
        parser.feed(text)
        parser.close()
        return parser.result()
    except HtmlTextError:
        raise
    except (AssertionError, UnicodeError) as error:
        raise HtmlTextError("HTML text could not be completely converted") from error


def normalize_snapgene_text(text: str) -> str:
    """Apply only the legacy import trim/LF/quote policy, without reparsing."""
    if not isinstance(text, str):
        raise TypeError("Converted text must be a string")
    return text.strip().replace("\n", " ").replace('"', "'")
