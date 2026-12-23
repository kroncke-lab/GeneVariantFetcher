"""
Format Converters Module

Converts various file formats (XML, Excel, Word, PDF) to markdown
for unified LLM processing.

Supports optional image extraction from PDFs for downstream vision analysis.
"""

import base64
import logging
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd
from bs4 import BeautifulSoup

from harvesting.table_grid import html_table_rows, jats_table_rows

logger = logging.getLogger(__name__)

# pdfminer/MarkItDown's layout sorter can consume many gigabytes on a single
# vector-dense table page.  PyMuPDF returns the same selectable text in bounded
# time for this class of supplement, so preflight per-page text density before
# handing a PDF to MarkItDown.
DENSE_PDF_PAGE_CHAR_LIMIT = 50_000

# --- Nested-archive recursion budget ---------------------------------------
# A publisher bundle routinely contains the journal's own supplement archive.
# Descending is therefore required to read real per-patient tables, but an
# unbounded descent is a denial-of-service surface (nested-archive bombs, an
# archive that contains itself). Three independent limits bound it, and content
# digests make each distinct member convert exactly once.

#: How many archives deep to descend. 1 covers bundle-inside-bundle, which is
#: the observed publisher pattern; deeper nesting is recorded and skipped.
ARCHIVE_MAX_DEPTH = 3

#: Declared uncompressed size ceiling for any single member.
ARCHIVE_MAX_MEMBER_UNCOMPRESSED_BYTES = 256 * 1024 * 1024

#: Declared uncompressed budget shared by one archive tree.
ARCHIVE_MAX_TOTAL_UNCOMPRESSED_BYTES = 1024 * 1024 * 1024

#: Archive suffixes handled by the recursive expander. Deliberately zip-only:
#: the observed defect is zip-in-zip, and speculative tar/7z/rar support would
#: add publisher-shaped guesswork with no measured miss behind it.
ARCHIVE_SUFFIXES = frozenset({".zip"})


def read_delimited_keeping_rows(file_path: Path, sep: str) -> pd.DataFrame:
    """Parse a delimited supplement table without losing rows or fields.

    In supplementary tables the rows with more fields than the header are
    often the carrier rows, and ``pd.read_csv`` loses them two ways: when only
    some rows are long it raises (``on_bad_lines="skip"`` would drop them
    silently), and when every row has one extra field it turns the first field
    into an index that ``to_markdown(index=False)`` never renders (R
    ``write.table`` output, or a title line read as the header). A well-formed
    file parses exactly as ``pd.read_csv`` would. The inferred index is kept
    as a leading ``Unnamed: 0`` column, and a file with some long rows is
    re-read with the header widened by ``Unnamed: N`` columns; the number of
    long rows is logged. Any other parse error (a broken quote, say) is
    raised unchanged, so callers fall back to the raw text as they always did.
    """
    try:
        df = pd.read_csv(file_path, sep=sep, dtype=str)
    except pd.errors.ParserError as exc:
        parse_error = exc
        df = None
    if df is not None:
        if not isinstance(df.index, pd.RangeIndex):
            df = df.rename_axis("Unnamed: 0").reset_index()
        return df

    import csv

    with open(file_path, newline="", encoding="utf-8", errors="replace") as handle:
        rows = list(csv.reader(handle, delimiter=sep))
    lead = next((i for i, row in enumerate(rows) if row), 0)
    header = rows[lead] if rows else []
    width = max((len(row) for row in rows), default=0)
    long_rows = sum(1 for row in rows[lead + 1 :] if len(row) > len(header))
    if not long_rows:
        raise parse_error
    logger.warning(
        "%s: %d row(s) have more fields than the %d-column header; keeping "
        "them with %d extra column(s)",
        Path(file_path).name,
        long_rows,
        len(header),
        width - len(header),
    )
    names = header + [f"Unnamed: {i}" for i in range(len(header), width)]
    return pd.read_csv(
        file_path, sep=sep, dtype=str, header=None, skiprows=lead + 1, names=names
    )


def _file_sha256(path: Path) -> Optional[str]:
    """Content digest of a file, or None when unreadable. Never raises."""
    import hashlib

    try:
        hasher = hashlib.sha256()
        with Path(path).open("rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                hasher.update(chunk)
        return hasher.hexdigest()
    except OSError:
        return None


# Control characters that never appear in real converted text (C0 minus
# \t\n\r, DEL, and the Unicode replacement char from lossy decodes). A
# converter that "succeeds" on a binary it cannot actually parse — MarkItDown
# and textutil both do this on some legacy .doc files — emits the raw
# container bytes decoded as text, which is dense in exactly these.
_BINARY_GARBAGE_CHARS = [chr(i) for i in range(0x20) if chr(i) not in "\t\n\r"] + [
    "\x7f",
    "�",
]
# Real conversions measure 0.0% garbage chars (English/Chinese prose, pipe and
# fixed-width tables, sequence data all checked); leaked binary measures
# 19-49% in at least one 1 MB chunk. 2% is far from both.
_BINARY_GARBAGE_MAX_RATIO = 0.02
_BINARY_GARBAGE_CHUNK_CHARS = 1_000_000
_BINARY_GARBAGE_MIN_LEN = 1_000


def looks_like_binary_garbage(text: str) -> bool:
    """True when converted "text" is dominated by raw binary leakage.

    Checked per 1 MB chunk, not just overall: a leaked Word/OLE container
    often carries the document's real text run inside megabytes of structure
    bytes (RYR2 PMID 32508047's CTM2-10-238-s016.doc rendered as 14.5 MB of
    soup whose first 300 KB looked statistically like text), so any
    binary-dense region disqualifies the whole conversion.
    """
    if not text or len(text) < _BINARY_GARBAGE_MIN_LEN:
        return False
    for start in range(0, len(text), _BINARY_GARBAGE_CHUNK_CHARS):
        chunk = text[start : start + _BINARY_GARBAGE_CHUNK_CHARS]
        if len(chunk) < _BINARY_GARBAGE_MIN_LEN:
            # A short tail chunk has too little signal for a ratio test.
            continue
        garbage = sum(chunk.count(c) for c in _BINARY_GARBAGE_CHARS)
        if garbage > len(chunk) * _BINARY_GARBAGE_MAX_RATIO:
            return True
    return False


try:
    from markitdown import MarkItDown

    MARKITDOWN_AVAILABLE = True
except ImportError:
    MARKITDOWN_AVAILABLE = False
    print("WARNING: markitdown not available. Will use basic conversion for docx/xlsx.")

try:
    import olefile

    OLEFILE_AVAILABLE = True
except ImportError:
    OLEFILE_AVAILABLE = False


class FormatConverter:
    """Converts various file formats to markdown."""

    def __init__(self):
        """Initialize format converter."""
        self.markitdown = MarkItDown() if MARKITDOWN_AVAILABLE else None

    def _convert_tsv_to_markdown_tables(self, text: str) -> str:
        """
        Convert tab-separated content to markdown tables where possible.

        This helps LLMs better understand tabular data extracted from documents.
        Only converts sections that look like actual tables (multiple columns, consistent structure).
        """
        lines = text.split("\n")
        result_lines = []
        in_table = False
        table_lines = []

        for line in lines:
            # Check if line has tabs (potential table row)
            if "\t" in line:
                cols = line.split("\t")
                # Consider it a table row if it has 2+ non-empty columns
                non_empty_cols = [c for c in cols if c.strip()]
                if len(non_empty_cols) >= 2:
                    if not in_table:
                        in_table = True
                        table_lines = []
                    table_lines.append(cols)
                    continue

            # Line without tabs or single column - end current table if any
            if in_table and table_lines:
                # Convert accumulated table to markdown
                markdown_table = self._table_lines_to_markdown(table_lines)
                result_lines.append(markdown_table)
                table_lines = []
                in_table = False

            result_lines.append(line)

        # Handle table at end of text
        if in_table and table_lines:
            markdown_table = self._table_lines_to_markdown(table_lines)
            result_lines.append(markdown_table)

        return "\n".join(result_lines)

    def _normalize_textutil_doc_text(self, text: str) -> str:
        """Normalize macOS textutil output from legacy Word table cells."""
        # Legacy Word tables emitted by textutil often use BEL as a cell
        # separator. A repeated separator is the most reliable row boundary.
        text = text.replace("\x0c", "\n")
        text = re.sub(r"\x07{2,}", "\n", text)
        return text.replace("\x07", "\t")

    def _table_lines_to_markdown(self, table_lines: list) -> str:
        """Convert list of column lists to markdown table format."""
        if not table_lines:
            return ""

        # Find max columns and normalize all rows
        max_cols = max(len(row) for row in table_lines)

        # Build markdown table
        md_lines = []
        for i, row in enumerate(table_lines):
            # Pad row to max columns
            padded_row = row + [""] * (max_cols - len(row))
            # Clean up cells (remove excessive whitespace, escape pipes)
            cleaned_row = [cell.strip().replace("|", "\\|") for cell in padded_row]
            md_lines.append("| " + " | ".join(cleaned_row) + " |")

            # Add separator after first row (header)
            if i == 0:
                md_lines.append("|" + "|".join(["---"] * max_cols) + "|")

        return "\n".join(md_lines)

    def _pdfplumber_table_to_markdown(self, table: list) -> str:
        """Normalize a pdfplumber table matrix and convert it to markdown."""
        if not table:
            return ""

        normalized_rows = []
        max_cols = 0
        for row in table:
            if row is None:
                continue
            cleaned = []
            for cell in row:
                text = str(cell).strip() if cell is not None else ""
                text = re.sub(r"\s+", " ", text)
                cleaned.append(text)
            if any(cleaned):
                max_cols = max(max_cols, len(cleaned))
                normalized_rows.append(cleaned)

        if not normalized_rows or max_cols < 2:
            return ""

        padded_rows = [row + [""] * (max_cols - len(row)) for row in normalized_rows]
        return self._table_lines_to_markdown(padded_rows)

    @staticmethod
    def _xml_local_name(tag: str) -> str:
        """Return the local XML tag name, ignoring namespaces."""
        return tag.split("}")[-1] if tag else ""

    @staticmethod
    def _clean_cell_text(text: str) -> str:
        """Collapse table-cell whitespace while preserving readable content."""
        return re.sub(r"\s+", " ", text or "").strip()

    def _xml_table_to_markdown(self, table_elem: ET.Element) -> str:
        """Convert a JATS/XML ``<table>`` element to a markdown table."""
        return self._table_lines_to_markdown(jats_table_rows(table_elem))

    def _jats_table_headings(self, wrapper: ET.Element) -> list[str]:
        parts = []
        for child in wrapper:
            tag = self._xml_local_name(child.tag)
            if tag in {"label", "caption"}:
                text = self._clean_cell_text("".join(child.itertext()))
                if text:
                    parts.append(f"### {text}" if tag == "label" else text)
        return parts

    def _jats_table_wrap_to_markdown(self, table_wrap: ET.Element) -> str:
        """Keep a table's heading, data and qualifying notes together."""
        parts = self._jats_table_headings(table_wrap)

        for elem in table_wrap.iter():
            if self._xml_local_name(elem.tag) != "table":
                continue
            table_md = self._xml_table_to_markdown(elem)
            if table_md:
                parts.append(table_md)

        for child in table_wrap:
            if self._xml_local_name(child.tag) == "table-wrap-foot":
                # Keep each printed footnote label with its paragraphs; an
                # fn-group is just a container for several independent notes.
                pending = list(child)
                while pending:
                    note = pending.pop(0)
                    if self._xml_local_name(note.tag) == "fn-group":
                        pending[0:0] = list(note)
                        continue
                    if self._xml_local_name(note.tag) == "fn":
                        text = (note.text or "") + "".join(
                            " " + "".join(part.itertext()) + " " + (part.tail or "")
                            for part in note
                        )
                    else:
                        text = "".join(note.itertext())
                    text = self._clean_cell_text(text)
                    if text:
                        parts.append(text)

        if not parts:
            return ""
        return "\n\n".join(parts) + "\n\n"

    def jats_table_blocks(self, root: ET.Element) -> list[str]:
        """Every table of the deposited article that has rows, once each."""
        article = self._jats_main_article(root)
        blocks: list[str] = []
        pending = list(article) if article is not None else []
        while pending:
            element = pending.pop(0)
            tag = self._xml_local_name(element.tag)
            if tag in {"sub-article", "response"}:
                continue
            if tag != "table-wrap":
                pending[0:0] = list(element)
                continue
            if any(
                jats_table_rows(table)
                for table in element.iter()
                if self._xml_local_name(table.tag) == "table"
            ):
                block = self._jats_table_wrap_to_markdown(element)
                if block not in blocks:
                    blocks.append(block)
        return blocks

    def _xml_text_excluding_blocks(
        self, element: ET.Element, excluded: set[str]
    ) -> str:
        """Collect inline text without flattening nested JATS block content."""

        parts: List[str] = [element.text or ""]
        for child in list(element):
            if self._xml_local_name(child.tag) not in excluded:
                parts.append(self._xml_text_excluding_blocks(child, excluded))
            parts.append(child.tail or "")
        return self._clean_cell_text(" ".join(parts))

    def _jats_main_article(self, root: ET.Element) -> ET.Element | None:
        """Return the deposited article, never a nested decision/sub-article."""

        if self._xml_local_name(root.tag) == "article":
            return root
        pending = list(root)
        while pending:
            element = pending.pop(0)
            tag = self._xml_local_name(element.tag)
            if tag == "sub-article":
                continue
            if tag == "article":
                return element
            pending[0:0] = list(element)
        return None

    def _xml_first_local(
        self, element: ET.Element, name: str, *, direct: bool = False
    ) -> ET.Element | None:
        candidates = list(element) if direct else element.iter()
        return next(
            (
                candidate
                for candidate in candidates
                if self._xml_local_name(candidate.tag) == name
            ),
            None,
        )

    def _html_table_to_markdown(self, table) -> str:
        """Convert an HTML table, retaining the full heading above each column."""
        header_rows = []
        header_trs = []
        in_header = True
        for tr in table.find_all("tr"):
            if tr.find_parent("table") is not table:
                continue
            cells = tr.find_all(["th", "td"], recursive=False)
            if not cells:
                continue
            has_column_heads = all(cell.name == "th" for cell in cells)
            follows_group = header_rows and any(
                cell.has_attr("colspan") or cell.has_attr("rowspan")
                for cell in header_rows[-1]
            )
            if in_header and (
                tr.find_parent("thead") is not None
                or (has_column_heads and (not header_rows or follows_group))
            ):
                header_rows.append(cells)
                header_trs.append(tr)
                continue
            in_header = False
        rows = html_table_rows(
            table,
            lambda cell: self._clean_cell_text(cell.get_text(" ", strip=True)),
            skip=header_trs,
        )
        if header_rows:
            rows.insert(0, self._html_column_headers(header_rows))
        return self._table_lines_to_markdown(rows)

    def _html_column_headers(self, header_rows) -> List[str]:
        """Resolve HTML header spans into one ordered path per data column."""
        grid = [{} for _ in header_rows]
        for level, cells in enumerate(header_rows):
            column = 0
            for cell in cells:
                while column in grid[level]:
                    column += 1
                try:
                    width = min(1000, max(1, int(cell.get("colspan", 1))))
                except (TypeError, ValueError):
                    width = 1
                try:
                    height = int(cell.get("rowspan", 1))
                except (TypeError, ValueError):
                    height = 1
                # In HTML a zero rowspan extends to the end of its row group.
                end_level = (
                    len(grid) if height == 0 else min(len(grid), level + max(1, height))
                )
                label = self._clean_cell_text(cell.get_text(" ", strip=True))
                for covered in grid[level:end_level]:
                    for idx in range(column, column + width):
                        covered[idx] = label
                column += width

        width = 1 + max((max(row) for row in grid if row), default=-1)
        headers = []
        for column in range(width):
            parts = []
            for row in grid:
                name = row.get(column, "")
                if name and (not parts or parts[-1] != name):
                    parts.append(name)
            headers.append(" / ".join(parts))
        return headers

    def _doc_html_to_markdown(self, html: str) -> str:
        """Convert an HTML rendering of a legacy ``.doc`` to markdown.

        Used for the ``textutil -convert html`` route: tables survive there as
        real ``<table>`` markup, so every cell comes out as a pipe-delimited
        column instead of the delimiter-less runs the plain-text conversion
        produces (KCNQ1 24667783's mutation table flattened to
        ``…C>TMissensehetCM990761…`` under ``-convert txt``).
        """
        soup = BeautifulSoup(html, "html.parser")
        table_parts: List[str] = []
        for table in soup.find_all("table"):
            md = self._html_table_to_markdown(table)
            if md.strip():
                table_parts.append(md)
        for table in soup.find_all("table"):
            table.decompose()
        body_text = soup.get_text(separator="\n", strip=True)
        parts = [p for p in [body_text, *table_parts] if p and p.strip()]
        return "\n\n".join(parts)

    @staticmethod
    def _count_markdown_table_rows(text: str) -> int:
        """Count pipe-table rows that carry at least two populated cells.

        Used to judge whether a ``.doc`` conversion route actually recovered
        table structure. Separator rows and near-empty stub rows (a Word
        importer sometimes emits a one-cell header fragment while flattening
        the rest of the table) deliberately do not count.
        """
        rows = 0
        for line in text.splitlines():
            line = line.strip()
            if not (line.startswith("|") and line.endswith("|")):
                continue
            cells = [c.strip() for c in line.strip("|").split("|")]
            populated = [c for c in cells if c and set(c) != {"-"}]
            if len(populated) >= 2:
                rows += 1
        return rows

    # A ``.doc`` route wins on table structure only when its lead is real. A
    # Word HTML export routinely emits a two-row author/affiliation layout
    # <table> while the actual mutation table stays flattened in body text, and
    # a two-row antiword junk table must not cost a substantially richer
    # narrative rendering. Below both bars the most complete text wins instead.
    _DOC_ROUTE_DECISIVE_TABLE_ROWS = 5
    _DOC_ROUTE_TABLE_ROW_MARGIN = 3

    @classmethod
    def _select_doc_conversion(
        cls, candidates: Sequence[Tuple[str, str]]
    ) -> Optional[Tuple[str, str, int]]:
        """Choose one ``.doc`` rendering across every route that produced text.

        ``candidates`` are ``(label, text)`` in route-preference order; ties
        resolve to the earlier entry. Returns ``(label, text, table_rows)``, or
        ``None`` when no route produced usable text. Routes are scored, never
        short-circuited: whichever route runs first must not win on a thin
        table lead alone.
        """
        scored = [
            (label, text, cls._count_markdown_table_rows(text))
            for label, text in candidates
            if text and text.strip()
        ]
        if not scored:
            return None
        best = max(scored, key=lambda candidate: candidate[2])
        runner_up_rows = max(
            (candidate[2] for candidate in scored if candidate is not best),
            default=0,
        )
        if (
            best[2] >= cls._DOC_ROUTE_DECISIVE_TABLE_ROWS
            or best[2] - runner_up_rows >= cls._DOC_ROUTE_TABLE_ROW_MARGIN
        ):
            return best
        return max(scored, key=lambda candidate: len(candidate[1].strip()))

    def xml_to_markdown(self, xml_content: str) -> str:
        """
        Convert PubMed Central XML to markdown.

        Args:
            xml_content: XML string content from PMC

        Returns:
            Markdown formatted text
        """
        try:
            root = ET.fromstring(xml_content)

            markdown = "# MAIN TEXT\n\n"

            article = self._jats_main_article(root)
            if article is None:
                return markdown

            title_elem = self._xml_first_local(article, "article-title")
            if title_elem is not None:
                title = "".join(title_elem.itertext()).strip()
                markdown += f"## {title}\n\n"

            abstract_elem = self._xml_first_local(article, "abstract")
            if abstract_elem is not None:
                markdown += "### Abstract\n\n"
                abstract_text = "".join(abstract_elem.itertext()).strip()
                markdown += f"{abstract_text}\n\n"

            rendered_tables = set()
            table_blocks = {"table-wrap", "table-wrap-group"}
            excluded = {"sub-article", "response", "ref-list"}

            def render_children(parent, level=3, *, tables_only=False):
                nonlocal markdown
                for child in parent:
                    tag = self._xml_local_name(child.tag)
                    if tag in excluded:
                        continue
                    if tag == "table-wrap":
                        table_md = self._jats_table_wrap_to_markdown(child)
                        table_id = child.get("id")
                        # Deposits can repeat the same table in the body and
                        # floats. A caption-only occurrence must never suppress
                        # the data-bearing version with the same ID.
                        key = (table_id, table_md)
                        if table_md and (not table_id or key not in rendered_tables):
                            markdown += table_md
                            if table_id:
                                rendered_tables.add(key)
                    elif tag == "table-wrap-group":
                        for heading in self._jats_table_headings(child):
                            markdown += f"{heading}\n\n"
                        render_children(child, level, tables_only=True)
                    elif tag == "sec" and not tables_only:
                        title = self._xml_first_local(child, "title", direct=True)
                        if title is not None:
                            markdown += (
                                f"{'#' * level} {''.join(title.itertext()).strip()}\n\n"
                            )
                        render_children(child, min(level + 1, 6))
                    elif tag == "p" and not tables_only:
                        text = self._xml_text_excluding_blocks(
                            child, table_blocks | excluded | {"fig"}
                        )
                        if text:
                            markdown += f"{text}\n\n"
                        render_children(child, level, tables_only=True)
                    elif tag not in {"title", "label", "caption"}:
                        render_children(
                            child,
                            level,
                            tables_only=tables_only
                            or tag == "fig"
                            or self._xml_local_name(parent.tag) == "sec",
                        )

            for container in article:
                tag = self._xml_local_name(container.tag)
                if tag in {"body", "back", "floats-group"}:
                    render_children(container, tables_only=tag != "body")

            return markdown
        except Exception as e:
            print(f"  Error parsing XML: {e}")
            return "# MAIN TEXT\n\n[Error parsing XML content]\n\n"

    def pmc_html_to_markdown(self, html_content: str) -> str:
        """
        Convert PMC HTML (when XML lacks body text) to markdown.

        Args:
            html_content: HTML string from a PMC article page

        Returns:
            Markdown formatted text (best effort)
        """
        soup = BeautifulSoup(html_content, "html.parser")
        markdown = "# MAIN TEXT\n\n"

        # Title
        title_elem = soup.find("h1")
        if title_elem:
            title = title_elem.get_text(strip=True)
            markdown += f"## {title}\n\n"

        # Abstract
        abstract_section = soup.find("section", class_=lambda c: c and "abstract" in c)
        if abstract_section:
            markdown += "### Abstract\n\n"
            for p in abstract_section.find_all("p"):
                text = p.get_text(" ", strip=True)
                if text:
                    markdown += f"{text}\n\n"

        def process_section(section, level: int = 3):
            """Recursively walk PMC <section> blocks."""
            nonlocal markdown
            heading = section.find(["h2", "h3", "h4"], recursive=False)
            if heading:
                sec_title = heading.get_text(" ", strip=True)
                if sec_title:
                    markdown += f"{'#' * level} {sec_title}\n\n"

            for child in section.children:
                if getattr(child, "name", None) is None:
                    continue
                tag = child.name.lower()
                if tag == "p":
                    text = child.get_text(" ", strip=True)
                    if text:
                        markdown += f"{text}\n\n"
                elif tag in {"ul", "ol"}:
                    for li in child.find_all("li", recursive=False):
                        text = li.get_text(" ", strip=True)
                        if text:
                            markdown += f"- {text}\n"
                    markdown += "\n"
                elif tag == "table":
                    table_md = self._html_table_to_markdown(child)
                    if table_md:
                        markdown += f"{table_md}\n\n"
                elif tag in {"div", "figure"}:
                    for table in child.find_all("table", recursive=False):
                        table_md = self._html_table_to_markdown(table)
                        if table_md:
                            markdown += f"{table_md}\n\n"
                elif tag == "section":
                    process_section(child, min(level + 1, 6))

        # Main body: PMC pages typically wrap text in section.body.main-article-body
        body_section = soup.find(
            "section", class_=lambda c: c and "main-article-body" in c
        )
        if body_section:
            for sec in body_section.find_all("section", recursive=False):
                # Skip duplicate abstract sections we already handled
                sec_classes = sec.get("class", [])
                if any("abstract" == c for c in sec_classes):
                    continue
                process_section(sec)
        else:
            # Fallback: just pull all reasonably long paragraphs
            for p in soup.find_all("p"):
                text = p.get_text(" ", strip=True)
                if len(text) > 50:
                    markdown += f"{text}\n\n"

        return markdown

    def excel_to_markdown(self, file_path: Path) -> str:
        """
        Convert Excel file to markdown tables.

        Args:
            file_path: Path to Excel file (.xlsx or .xls)

        Returns:
            Markdown formatted tables
        """
        try:
            from pipeline.packet_compaction import compact_markdown_tables
            from utils.spreadsheet_tables import excel_markdown

            md = excel_markdown(Path(file_path))
            return compact_markdown_tables(md)[0]
        except Exception as e:
            print(f"    Error converting Excel {file_path}: {e}")
            return f"[Error converting Excel file: {e}]\n\n"

    def docx_to_markdown(self, file_path: Path) -> str:
        """
        Convert Word document to markdown.

        Args:
            file_path: Path to Word document (.docx)

        Returns:
            Markdown formatted text
        """
        if self.markitdown:
            try:
                from pipeline.packet_compaction import compact_markdown_tables

                result = self.markitdown.convert(str(file_path))
                if result.text_content.strip():
                    return compact_markdown_tables(result.text_content)[0]
            except Exception as e:
                print(f"    Error converting DOCX with markitdown {file_path}: {e}")
        try:
            from docx import Document
            from docx.table import Table

            blocks = []
            for item in Document(file_path).iter_inner_content():
                if isinstance(item, Table):
                    rows = [
                        [" ".join(cell.text.split()) for cell in row.cells]
                        for row in item.rows
                    ]
                    blocks.append(self._table_lines_to_markdown(rows))
                elif item.text.strip():
                    blocks.append(item.text)
            return "\n\n".join(blocks) + "\n\n"
        except Exception as e:
            print(f"    Error converting DOCX {file_path}: {e}")
            return f"[Error converting DOCX file: {e}]\n\n"

    def doc_to_markdown(self, file_path: Path) -> str:
        """
        Convert legacy Word document (.doc) to markdown.

        Args:
            file_path: Path to Word document (.doc)

        Returns:
            Markdown formatted text
        """
        # MarkItDown can handle .doc files directly
        if self.markitdown:
            try:
                result = self.markitdown.convert(str(file_path))
                if result and result.text_content:
                    # MarkItDown "succeeds" on some legacy .doc binaries by
                    # decoding the raw OLE container as text (RYR2 PMID
                    # 32508047: 13.6 MB .doc became 14.5 MB of \x00-dense
                    # soup that wedged the data scout downstream). Fall
                    # through to converters that parse the format properly.
                    if looks_like_binary_garbage(result.text_content):
                        print(
                            f"    Warning: markitdown output for "
                            f"{file_path.name} looks like raw binary; trying "
                            "other .doc converters"
                        )
                    else:
                        return result.text_content
            except Exception as e:
                print(
                    f"    Warning: markitdown failed for .doc file {file_path.name}: {e}"
                )

        # Try LibreOffice HTML conversion first - best for preserving table structure
        try:
            import subprocess
            import tempfile

            from bs4 import BeautifulSoup

            with tempfile.TemporaryDirectory() as tmpdir:
                result = subprocess.run(
                    [
                        "soffice",
                        "--headless",
                        "--convert-to",
                        "html",
                        "--outdir",
                        tmpdir,
                        str(file_path),
                    ],
                    capture_output=True,
                    text=True,
                    timeout=120,
                )
                if result.returncode == 0:
                    html_file = Path(tmpdir) / (file_path.stem + ".html")
                    if html_file.exists():
                        html = html_file.read_text(encoding="utf-8", errors="ignore")
                        if html.strip():
                            # Parse HTML and convert tables to markdown
                            soup = BeautifulSoup(html, "html.parser")
                            markdown_parts = []

                            # Extract all tables as markdown
                            for table in soup.find_all("table"):
                                rows = table.find_all("tr")
                                md_rows = []
                                for row in rows:
                                    cells = row.find_all(["td", "th"])
                                    cell_texts = [
                                        c.get_text(" ", strip=True).replace("|", "/")
                                        for c in cells
                                    ]
                                    if any(cell_texts):
                                        md_rows.append(
                                            "| " + " | ".join(cell_texts) + " |"
                                        )

                                if md_rows:
                                    # Add separator after header
                                    if len(md_rows) > 1:
                                        num_cols = md_rows[0].count("|") - 1
                                        separator = "|" + "---|" * num_cols
                                        md_rows.insert(1, separator)
                                    markdown_parts.append("\n".join(md_rows))

                            # Also get non-table text
                            for table in soup.find_all("table"):
                                table.decompose()
                            body_text = soup.get_text(separator="\n", strip=True)

                            if markdown_parts:
                                result_text = (
                                    body_text + "\n\n" + "\n\n".join(markdown_parts)
                                )
                            else:
                                result_text = body_text

                            if result_text.strip() and not looks_like_binary_garbage(
                                result_text
                            ):
                                print(
                                    f"    ✓ Extracted via LibreOffice HTML ({len(result_text)} chars, {len(markdown_parts)} tables)"
                                )
                                return result_text + "\n\n"
        except ImportError:
            # BeautifulSoup not available, fall back to text conversion
            try:
                import subprocess
                import tempfile

                with tempfile.TemporaryDirectory() as tmpdir:
                    result = subprocess.run(
                        [
                            "soffice",
                            "--headless",
                            "--convert-to",
                            "txt:Text",
                            "--outdir",
                            tmpdir,
                            str(file_path),
                        ],
                        capture_output=True,
                        text=True,
                        timeout=120,
                    )
                    if result.returncode == 0:
                        txt_file = Path(tmpdir) / (file_path.stem + ".txt")
                        if txt_file.exists():
                            text = txt_file.read_text(encoding="utf-8", errors="ignore")
                            if text.strip() and not looks_like_binary_garbage(text):
                                print(
                                    f"    ✓ Extracted text via LibreOffice ({len(text)} chars)"
                                )
                                return text + "\n\n"
            except Exception:
                pass
        except FileNotFoundError:
            pass  # LibreOffice not installed
        except Exception as e:
            print(
                f"    Warning: LibreOffice conversion failed for {file_path.name}: {e}"
            )

        # macOS textutil and antiword each recover cells the other drops:
        # textutil's Word importer flattened KCNQ1 24667783's mutation table
        # into delimiter-less cell runs ("…C>TMissensehetCM990761…") under
        # ``-convert html``, while ``-convert txt`` (BEL-delimited cells) kept
        # all 92 rows; other publisher .doc files invert that. So every route
        # runs and _select_doc_conversion scores them together — no route wins
        # by ordering, and none wins on a two-row layout table alone.
        doc_candidates: List[Tuple[str, str]] = []
        try:
            import subprocess

            result = subprocess.run(
                ["textutil", "-convert", "html", "-stdout", str(file_path)],
                capture_output=True,
                text=True,
                timeout=120,
            )
            if result.returncode == 0 and result.stdout.strip():
                doc_candidates.append(
                    ("textutil HTML", self._doc_html_to_markdown(result.stdout))
                )
        except FileNotFoundError:
            pass  # textutil is macOS-only
        except Exception as e:
            print(
                f"    Warning: textutil HTML conversion failed for "
                f"{file_path.name}: {e}"
            )

        try:
            import subprocess

            result = subprocess.run(
                ["textutil", "-convert", "txt", "-stdout", str(file_path)],
                capture_output=True,
                text=True,
                timeout=120,
            )
            if result.returncode == 0 and result.stdout.strip():
                text = self._normalize_textutil_doc_text(result.stdout)
                doc_candidates.append(
                    ("textutil", self._convert_tsv_to_markdown_tables(text))
                )
        except FileNotFoundError:
            pass  # textutil is macOS-only
        except Exception as e:
            print(f"    Warning: textutil fallback failed for {file_path.name}: {e}")

        try:
            import subprocess

            # Tab-delimited output first (better for tables); plain output is
            # the same binary's fallback, so it only runs when -t gave nothing.
            result = subprocess.run(
                ["antiword", "-t", str(file_path)],
                capture_output=True,
                text=True,
                timeout=60,
            )
            if result.returncode == 0 and result.stdout.strip():
                doc_candidates.append(
                    (
                        "antiword (tab-delimited)",
                        self._convert_tsv_to_markdown_tables(result.stdout),
                    )
                )
            else:
                result = subprocess.run(
                    ["antiword", str(file_path)],
                    capture_output=True,
                    text=True,
                    timeout=60,
                )
                if result.returncode == 0 and result.stdout.strip():
                    doc_candidates.append(("antiword", result.stdout))
        except FileNotFoundError:
            pass  # antiword not installed
        except Exception as e:
            print(f"    Warning: antiword fallback failed for {file_path.name}: {e}")

        # Drop routes that leaked raw binary (textutil does this on some
        # legacy .doc files) so they cannot win the table-row score with
        # pipe characters that are container bytes, not cells.
        clean_candidates = []
        for label, cand_text in doc_candidates:
            if looks_like_binary_garbage(cand_text):
                print(
                    f"    Warning: {label} output for {file_path.name} looks "
                    "like raw binary; discarding that route"
                )
            else:
                clean_candidates.append((label, cand_text))

        selected = self._select_doc_conversion(clean_candidates)
        if selected is not None:
            label, text, rows = selected
            print(
                f"    ✓ Extracted text via {label} ({len(text)} chars, "
                f"{rows} table rows)"
            )
            return text + "\n\n"

        # Try catdoc as another fallback (if installed)
        try:
            import subprocess

            result = subprocess.run(
                ["catdoc", str(file_path)], capture_output=True, text=True, timeout=60
            )
            if (
                result.returncode == 0
                and result.stdout.strip()
                and not looks_like_binary_garbage(result.stdout)
            ):
                return result.stdout + "\n\n"
        except FileNotFoundError:
            pass  # catdoc not installed
        except Exception as e:
            print(f"    Warning: catdoc fallback failed for {file_path.name}: {e}")

        # Try OLE compound document parsing as final fallback

        # Try OLE compound document parsing (more reliable than raw bytes)
        if OLEFILE_AVAILABLE:
            try:
                ole = olefile.OleFileIO(str(file_path))
                text_parts = []

                # Try to extract text from WordDocument stream (main text storage)
                for stream_name in ole.listdir():
                    try:
                        stream_data = ole.openstream(stream_name).read()
                        # Word stores text as UTF-16LE in some streams
                        # Try to decode as UTF-16 first, then fallback to latin-1
                        decoded_text = None
                        for encoding in ["utf-16-le", "utf-16", "latin-1", "cp1252"]:
                            try:
                                decoded_text = stream_data.decode(
                                    encoding, errors="ignore"
                                )
                                # Filter to keep only printable text
                                cleaned = re.sub(
                                    r"[^\x09\x0A\x0D\x20-\x7E\u00A0-\u00FF]",
                                    " ",
                                    decoded_text,
                                )
                                cleaned = re.sub(r"\s+", " ", cleaned).strip()
                                # Only keep if it looks like meaningful text (has words)
                                if len(cleaned) > 50 and re.search(
                                    r"[a-zA-Z]{3,}", cleaned
                                ):
                                    text_parts.append(cleaned)
                                    break
                            except Exception:
                                continue
                    except Exception:
                        continue

                ole.close()

                if text_parts:
                    # Join all extracted text and clean up
                    full_text = "\n".join(text_parts)
                    # Remove duplicate content (OLE files often have redundant streams)
                    lines = full_text.split("\n")
                    seen = set()
                    unique_lines = []
                    for line in lines:
                        line_clean = line.strip()
                        if line_clean and line_clean not in seen:
                            seen.add(line_clean)
                            unique_lines.append(line_clean)

                    result = "\n".join(unique_lines)
                    if len(result) > 200:
                        print(f"    ✓ Extracted {len(result)} chars via OLE parsing")
                        return result + "\n\n"

            except Exception as e:
                print(f"    Warning: OLE parsing failed for {file_path.name}: {e}")

        # Lightweight heuristic extraction directly from the binary when no
        # conversion tools are available. Many legacy .doc files store
        # human-readable text alongside formatting bytes; decoding and
        # filtering printable ranges often recovers table contents well enough
        # for downstream parsing.
        try:
            raw_bytes = file_path.read_bytes()
            # Decode with a permissive codec, then drop non-printable noise
            decoded = raw_bytes.decode("latin-1", errors="ignore")
            cleaned = re.sub(r"[^\x09\x0A\x0D\x20-\x7E]", "\n", decoded)
            # Collapse excessive whitespace/newlines while preserving row-ish
            # structure so tables remain legible to the extractor.
            normalized_lines = [
                line.strip() for line in cleaned.splitlines() if line.strip()
            ]
            merged = "\n".join(normalized_lines)
            if len(merged) > 200:
                return merged + "\n\n"
        except Exception as e:
            print(
                f"    Warning: heuristic .doc extraction failed for {file_path.name}: {e}"
            )

        # Final fallback - indicate manual review needed
        return f"[Legacy .doc file available at: {file_path.name} - text extraction failed, manual review required]\n\n"

    def pdf_to_markdown(self, file_path: Path) -> str:
        """
        Convert PDF to markdown.

        Args:
            file_path: Path to PDF file

        Returns:
            Markdown formatted text or placeholder
        """
        file_path = Path(file_path)

        # First verify the file is a valid PDF
        try:
            with open(file_path, "rb") as f:
                header = f.read(8)
                if not header.startswith(b"%PDF"):
                    print(f"    Warning: {file_path.name} is not a valid PDF file")
                    return f"[Invalid PDF file: {file_path.name}]\n\n"
        except Exception as e:
            print(f"    Error reading PDF header {file_path}: {e}")
            return f"[Error reading PDF file: {file_path.name}]\n\n"

        # Avoid pdfminer's pathological layout sort on vector-dense pages.  A
        # real BMPR2 supplement with two pages and 63k selectable characters on
        # page 1 otherwise used >5 GB RSS for >10 minutes.  This is a generic
        # complexity guard, not a PMID/file-name exception.
        try:
            import fitz  # PyMuPDF

            doc = fitz.open(str(file_path))
            dense_text = []
            is_dense = False
            try:
                for page_num, page in enumerate(doc, 1):
                    try:
                        text = page.get_text(sort=True)
                    except TypeError:
                        text = page.get_text()
                    if len(text) > DENSE_PDF_PAGE_CHAR_LIMIT:
                        is_dense = True
                    if text.strip():
                        dense_text.append(f"### Page {page_num}\n\n{text.strip()}")
            finally:
                doc.close()
            if is_dense and dense_text:
                converted = "\n\n".join(dense_text) + "\n\n"
                print(
                    "    ✓ Extracted dense PDF via PyMuPDF fast path "
                    f"({len(converted)} chars; MarkItDown bypassed)"
                )
                return converted
        except ImportError:
            pass
        except Exception as e:
            print(f"    Warning: dense-PDF preflight failed for {file_path.name}: {e}")

        # Try markitdown first (requires markitdown[pdf] extra for pdfminer.six)
        if self.markitdown:
            try:
                result = self.markitdown.convert(str(file_path))
                if (
                    result
                    and result.text_content
                    and len(result.text_content.strip()) > 100
                ):
                    print(
                        f"    ✓ Extracted PDF via markitdown ({len(result.text_content)} chars)"
                    )
                    return result.text_content
                elif result and result.text_content:
                    print(
                        f"    Warning: markitdown returned minimal content ({len(result.text_content)} chars)"
                    )
            except NameError as e:
                # Handle internal markitdown errors like 'excel_to_markdown' not defined
                print(
                    f"    Warning: markitdown internal error for {file_path.name}: {e}"
                )
            except ImportError as e:
                # Missing pdfminer.six - markitdown[pdf] not installed
                print(
                    f"    Warning: markitdown PDF support not installed (need markitdown[pdf]): {e}"
                )
            except Exception as e:
                print(f"    Warning: markitdown failed for {file_path.name}: {e}")

        # Try PyMuPDF (fitz) as fallback if available
        try:
            import fitz  # PyMuPDF

            doc = fitz.open(str(file_path))
            text_content = []
            for page_num, page in enumerate(doc, 1):
                text = page.get_text()
                if text.strip():
                    text_content.append(f"### Page {page_num}\n\n{text.strip()}")
            doc.close()
            if text_content:
                return "\n\n".join(text_content) + "\n\n"
        except ImportError:
            pass  # PyMuPDF not installed
        except Exception as e:
            print(f"    Warning: PyMuPDF fallback failed for {file_path.name}: {e}")

        # Try pdfplumber as another fallback, with table-aware extraction.
        try:
            import pdfplumber

            text_content = []
            with pdfplumber.open(str(file_path)) as pdf:
                for page_num, page in enumerate(pdf.pages, 1):
                    page_parts = [f"### Page {page_num}"]
                    text = page.extract_text()
                    if text and text.strip():
                        page_parts.append(text.strip())

                    try:
                        tables = page.extract_tables() or []
                    except Exception:
                        tables = []

                    if tables:
                        for idx, table in enumerate(tables, 1):
                            md_table = self._pdfplumber_table_to_markdown(table)
                            if md_table:
                                page_parts.append(f"#### Table {page_num}.{idx}\n")
                                page_parts.append(md_table)

                    if len(page_parts) > 1:
                        text_content.append("\n\n".join(page_parts))
            if text_content:
                return "\n\n".join(text_content) + "\n\n"
        except ImportError:
            pass  # pdfplumber not installed
        except Exception as e:
            print(f"    Warning: pdfplumber fallback failed for {file_path.name}: {e}")

        # Final fallback - just indicate the file exists
        logger.debug(f"PDF conversion for {file_path} complete")
        return f"[PDF file available at: {file_path.name} - text extraction failed, manual review required]\n\n"

    def pdf_to_markdown_with_images(
        self,
        file_path: Path,
        output_dir: Optional[Path] = None,
        extract_images: bool = True,
        min_image_size: int = 100,
    ) -> Tuple[str, List[Dict]]:
        """
        Convert PDF to markdown AND extract images for vision analysis.

        Args:
            file_path: Path to PDF file
            output_dir: Directory to save extracted images. If None, images are
                       returned as base64 in the metadata.
            extract_images: If True, extract images from the PDF
            min_image_size: Minimum width/height in pixels to extract (filters icons)

        Returns:
            Tuple of (markdown_text, list of image metadata dicts)

            Image metadata dict contains:
            - page: Page number (1-indexed)
            - index: Image index on that page
            - width: Image width in pixels
            - height: Image height in pixels
            - size_bytes: Size of image data
            - ext: File extension (png, jpeg, etc.)
            - path: Path to saved image (if output_dir provided)
            - base64: Base64-encoded image data (if no output_dir)
        """
        extracted_images: List[Dict] = []
        file_path = Path(file_path)

        # First verify the file is a valid PDF
        try:
            with open(file_path, "rb") as f:
                header = f.read(8)
                if not header.startswith(b"%PDF"):
                    logger.warning(f"{file_path.name} is not a valid PDF file")
                    return f"[Invalid PDF file: {file_path.name}]\n\n", []
        except Exception as e:
            logger.error(f"Error reading PDF header {file_path}: {e}")
            return f"[Error reading PDF file: {file_path.name}]\n\n", []

        # Try PyMuPDF (fitz) - best for image extraction
        try:
            import fitz  # PyMuPDF

            doc = fitz.open(str(file_path))
            text_content = []

            # Create figures directory if extracting images. parents=True so
            # callers may hand us an output_dir whose parent doesn't yet
            # exist (e.g. nested supplement bundles unpacked into a fresh
            # per-PMID run directory).
            figures_dir = None
            if extract_images and output_dir:
                figures_dir = (
                    output_dir
                    if output_dir.name == "figures"
                    else output_dir / "figures"
                )
                figures_dir.mkdir(parents=True, exist_ok=True)

            for page_num, page in enumerate(doc, 1):
                # Extract text
                text = page.get_text()
                if text.strip():
                    text_content.append(f"### Page {page_num}\n\n{text.strip()}")

                # Extract images
                if extract_images:
                    for img_index, img in enumerate(page.get_images(full=True)):
                        try:
                            xref = img[0]
                            base_image = doc.extract_image(xref)
                            image_bytes = base_image["image"]
                            image_ext = base_image.get("ext", "png")

                            # Get dimensions
                            width = base_image.get("width", 0)
                            height = base_image.get("height", 0)

                            # Skip tiny images (icons, bullets, decorations)
                            if width < min_image_size or height < min_image_size:
                                continue

                            # Skip very small file sizes (likely low-value)
                            if len(image_bytes) < 1000:
                                continue

                            img_filename = f"fig_p{page_num}_{img_index}.{image_ext}"
                            img_meta: Dict = {
                                "page": page_num,
                                "index": img_index,
                                "width": width,
                                "height": height,
                                "size_bytes": len(image_bytes),
                                "ext": image_ext,
                                "filename": img_filename,
                            }

                            if figures_dir:
                                img_path = figures_dir / img_filename
                                img_path.write_bytes(image_bytes)
                                img_meta["path"] = img_path
                                logger.debug(
                                    f"Extracted image: {img_filename} ({width}x{height})"
                                )
                            else:
                                # Store as base64 if no output dir
                                img_meta["base64"] = base64.b64encode(
                                    image_bytes
                                ).decode()

                            extracted_images.append(img_meta)

                            # Add placeholder in markdown for reference
                            text_content.append(
                                f"\n[Figure {len(extracted_images)} from page {page_num}: "
                                f"{img_filename} ({width}x{height}px)]\n"
                            )

                        except Exception as e:
                            logger.warning(
                                f"Failed to extract image {img_index} from page {page_num}: {e}"
                            )

            doc.close()

            if text_content:
                markdown = "\n\n".join(text_content) + "\n\n"
                if extracted_images:
                    logger.info(
                        f"Extracted {len(extracted_images)} images from {file_path.name}"
                    )
                return markdown, extracted_images

        except ImportError:
            logger.warning(
                "PyMuPDF not installed - falling back to text-only extraction"
            )
        except Exception as e:
            logger.warning(f"PyMuPDF extraction failed for {file_path.name}: {e}")

        # Fall back to text-only extraction
        text_only = self.pdf_to_markdown(file_path)
        return text_only, []

    # ------------------------------------------------------------------
    # Additional supplement formats
    # ------------------------------------------------------------------

    def tsv_to_markdown(self, file_path: Path) -> str:
        """Convert a TSV file to markdown tables.

        Treats the file as tab-separated CSV. Rows with more fields than the
        header are kept (see :func:`read_delimited_keeping_rows`). Falls back
        to raw text only when pandas raises or the parsed frame is empty.
        """
        try:
            df = read_delimited_keeping_rows(file_path, sep="\t")
            if df.empty:
                return file_path.read_text(encoding="utf-8", errors="ignore") + "\n\n"
            if len(df) > 10000:
                preface = (
                    f"*Note: Showing first 10000 rows of {len(df)} total rows*\n\n"
                )
                df = df.head(10000)
            else:
                preface = ""
            return preface + df.to_markdown(index=False) + "\n\n"
        except Exception as exc:
            logger.warning(
                f"TSV conversion fell back to raw text for {file_path}: {exc}"
            )
            try:
                return file_path.read_text(encoding="utf-8", errors="ignore") + "\n\n"
            except Exception as inner:
                return f"[Error reading TSV file: {inner}]\n\n"

    def html_supplement_to_markdown(self, file_path: Path) -> str:
        """Convert a standalone HTML supplement file to markdown.

        These are typically large variant tables published as separate HTML
        pages. We preserve table structure (markdown tables) and pull the
        rest of the readable text. Inline scripts/styles are dropped.
        """
        try:
            html = file_path.read_text(encoding="utf-8", errors="ignore")
        except Exception as exc:
            return f"[Error reading HTML supplement: {exc}]\n\n"

        if not html.strip():
            return ""

        soup = BeautifulSoup(html, "html.parser")
        for tag in soup(["script", "style", "noscript"]):
            tag.decompose()

        parts: List[str] = []

        # Title / heading
        title_elem = soup.find("title")
        if title_elem:
            title = title_elem.get_text(strip=True)
            if title:
                parts.append(f"#### {title}")

        # Convert tables to markdown
        for tbl_idx, table in enumerate(soup.find_all("table"), 1):
            markdown = self._html_table_to_markdown(table)
            if markdown:
                cap = table.find("caption")
                cap_text = cap.get_text(" ", strip=True) if cap else ""
                if cap_text:
                    parts.append(f"##### Table {tbl_idx}: {cap_text}")
                parts.append(markdown)
            table.decompose()  # remove so it's not duplicated in body text below

        # Remaining body text
        body_text = soup.get_text("\n", strip=True)
        if body_text:
            parts.append(body_text)

        return ("\n\n".join(parts) + "\n\n") if parts else ""

    def xml_supplement_to_markdown(self, file_path: Path) -> str:
        """Convert an arbitrary XML supplement to readable text.

        Many publishers ship variant tables as XML (BioC, JATS, custom).
        We strip tags and emit the text content. If the XML is malformed,
        fall back to raw text.
        """
        try:
            text = file_path.read_text(encoding="utf-8", errors="ignore")
        except Exception as exc:
            return f"[Error reading XML supplement: {exc}]\n\n"
        if not text.strip():
            return ""
        try:
            root = ET.fromstring(text)
            cleaned = "\n".join(
                line.strip()
                for line in (" ".join(root.itertext())).splitlines()
                if line.strip()
            )
            return re.sub(r"\s{2,}", " ", cleaned).strip() + "\n\n"
        except ET.ParseError:
            return text + "\n\n"

    def extract_zip_supplement(
        self,
        file_path: Path,
        dest_dir: Path,
        figures_dir: Optional[Path] = None,
        extract_images: bool = False,
        *,
        _depth: int = 0,
        _seen_digests: Optional[set] = None,
        _budget: Optional[dict] = None,
    ) -> Tuple[List[Path], str]:
        """Extract a ZIP supplement and convert each contained file to markdown.

        Args:
            file_path: ZIP file to extract.
            dest_dir: Directory to extract the contents into. Parent directories
                are created automatically.
            figures_dir: Optional directory where embedded images from nested
                PDFs are written. When ``extract_images`` is True the nested
                PDFs go through ``pdf_to_markdown_with_images`` so figure/table
                bitmaps land alongside top-level paper figures, available for
                downstream vision-text extraction.
            extract_images: Pull embedded images out of nested PDFs.

        Returns:
            Tuple of (list_of_extracted_paths, combined_markdown). The markdown
            includes one section per usable nested file, in the same format as
            top-level supplement processing. When ``extract_images`` is on,
            each nested PDF section also carries inline ``[Figure ...]``
            placeholders pointing at the saved bitmaps.
        """
        import zipfile

        extracted: List[Path] = []
        combined: List[str] = []
        nested_image_paths: List[Path] = []

        # Recursion budget. A publisher bundle that itself contains a
        # supplement archive is common (an EuropePMC bundle holding a
        # journal's own "-s001.zip"), and the inner archive used to be written
        # to disk and then skipped by every converter, so its contents were
        # never read by any extraction route. Recursion is bounded on three
        # independent axes so a hostile or accidentally recursive archive
        # cannot exhaust the machine.
        depth = int(_depth)
        if depth > ARCHIVE_MAX_DEPTH:
            logger.warning(
                "archive depth limit %d reached at %s; not descending further",
                ARCHIVE_MAX_DEPTH,
                file_path.name,
            )
            return [], ""
        seen_digests = _seen_digests if _seen_digests is not None else set()
        budget = (
            _budget
            if _budget is not None
            else {"bytes": ARCHIVE_MAX_TOTAL_UNCOMPRESSED_BYTES}
        )

        try:
            dest_dir.mkdir(parents=True, exist_ok=True)
            if figures_dir is not None and extract_images:
                figures_dir.mkdir(parents=True, exist_ok=True)
            # Resolve to absolute path so that nested.relative_to(dest_dir) works
            # even when the caller passes a path with unresolved symlinks
            # (e.g. /tmp on macOS, which is a symlink to /private/tmp).
            dest_dir = dest_dir.resolve()
            with zipfile.ZipFile(file_path, "r") as zf:
                safe_members = []
                for member in zf.namelist():
                    if member.endswith("/"):
                        continue
                    norm = Path(member).as_posix()
                    # Zip-slip: absolute or parent-traversal paths must never
                    # be written outside this paper's own directory.
                    if norm.startswith("/") or ".." in norm.split("/"):
                        logger.warning(
                            "refusing unsafe archive member %r in %s",
                            member,
                            file_path.name,
                        )
                        continue
                    if "__MACOSX" in norm.split("/") or Path(norm).name.startswith("."):
                        continue
                    info = zf.getinfo(member)
                    # Declared-size guard: refuse a single member that claims
                    # to expand beyond the per-file ceiling, and stop once the
                    # whole tree has spent its uncompressed budget.
                    if info.file_size > ARCHIVE_MAX_MEMBER_UNCOMPRESSED_BYTES:
                        logger.warning(
                            "skipping oversized archive member %s (%d bytes) in %s",
                            member,
                            info.file_size,
                            file_path.name,
                        )
                        continue
                    if info.file_size > budget["bytes"]:
                        logger.warning(
                            "archive uncompressed budget exhausted at %s in %s; "
                            "remaining members skipped",
                            member,
                            file_path.name,
                        )
                        break
                    budget["bytes"] -= info.file_size
                    safe_members.append(member)
                for member in safe_members:
                    zf.extract(member, dest_dir)
                    extracted.append((dest_dir / member).resolve())
        except zipfile.BadZipFile as exc:
            logger.warning(f"Bad ZIP supplement {file_path}: {exc}")
            return [], f"[Bad ZIP file: {file_path.name}]\n\n"
        except Exception as exc:
            logger.warning(f"ZIP extract failed for {file_path}: {exc}")
            return [], f"[ZIP extraction failed: {exc}]\n\n"

        # Snapshot: the nested-archive branch below appends the inner
        # archive's members to ``extracted`` for the caller's manifest, and
        # those members were already converted by the recursive call. Iterating
        # the live list would convert them a second time and double every table
        # they contain.
        for nested in list(extracted):
            try:
                if not nested.is_file():
                    continue
                ext = nested.suffix.lower()
                heading = f"##### Nested file: {nested.relative_to(dest_dir)}"
                if ext in {".xlsx", ".xls"}:
                    md = self.excel_to_markdown(nested)
                elif ext == ".docx":
                    md = self.docx_to_markdown(nested)
                elif ext == ".doc":
                    md = self.doc_to_markdown(nested)
                elif ext == ".pdf":
                    if extract_images and figures_dir is not None:
                        md, images = self.pdf_to_markdown_with_images(
                            nested,
                            output_dir=figures_dir,
                            extract_images=True,
                        )
                        if images:
                            logger.info(
                                "Extracted %d image(s) from nested PDF %s into %s",
                                len(images),
                                nested.name,
                                figures_dir,
                            )
                            for img_meta in images:
                                if "path" in img_meta:
                                    nested_image_paths.append(img_meta["path"])
                    else:
                        md = self.pdf_to_markdown(nested)
                elif ext in {".csv"}:
                    try:
                        df = read_delimited_keeping_rows(nested, sep=",")
                        md = (
                            (df.to_markdown(index=False) + "\n\n")
                            if not df.empty
                            else ""
                        )
                    except Exception:
                        md = (
                            nested.read_text(encoding="utf-8", errors="ignore") + "\n\n"
                        )
                elif ext in {".tsv"}:
                    md = self.tsv_to_markdown(nested)
                elif ext in {".txt"}:
                    md = nested.read_text(encoding="utf-8", errors="ignore") + "\n\n"
                elif ext in {".html", ".htm"}:
                    md = self.html_supplement_to_markdown(nested)
                elif ext in {".xml"}:
                    md = self.xml_supplement_to_markdown(nested)
                elif ext == ".zip":
                    # An archive inside an archive. This branch used to be a
                    # bare `continue`, so a journal supplement bundled inside a
                    # repository bundle was written to disk and then read by
                    # nothing. Descend with the shared depth/size budget, and
                    # key on content digest so a member that appears twice (or
                    # an archive containing itself) is converted exactly once.
                    digest = _file_sha256(nested)
                    if digest is None or digest in seen_digests:
                        continue
                    seen_digests.add(digest)
                    inner_paths, inner_md = self.extract_zip_supplement(
                        nested,
                        dest_dir=nested.parent / nested.stem,
                        figures_dir=figures_dir,
                        extract_images=extract_images,
                        _depth=depth + 1,
                        _seen_digests=seen_digests,
                        _budget=budget,
                    )
                    extracted.extend(inner_paths)
                    md = inner_md
                else:
                    continue  # binary / unsupported nested file — skip
                if md and md.strip():
                    combined.append(heading + "\n\n" + md)
            except Exception as exc:
                logger.warning(f"Failed to convert nested {nested}: {exc}")
                combined.append(
                    f"##### Nested file: {nested.name}\n\n[conversion failed: {exc}]"
                )

        return extracted + nested_image_paths, (
            "\n\n".join(combined) + "\n\n"
        ) if combined else ""
