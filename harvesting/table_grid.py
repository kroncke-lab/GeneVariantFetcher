"""Lay table cells out in columns, shared by every table converter.

Markdown has no merged cells. A cell merged across columns or down rows is
written once, and the other positions it covers stay blank, so later cells keep
their column. Without this, a row below a merged cell slides left and its counts
land under the wrong heading.
"""

from __future__ import annotations

from typing import Iterable, NamedTuple, Optional, Sequence
from xml.etree import ElementTree as ET

MAX_COLUMNS = 1000

_BLOCK_TAGS = frozenset(
    {
        "p",
        "list",
        "list-item",
        "def-list",
        "def-item",
        "disp-formula",
        "disp-quote",
    }
)


class Cell(NamedTuple):
    text: str
    colspan: int = 1
    rowspan: int = 1  # 0 means "to the end of the row group", as in HTML
    start: Optional[int] = None  # named first column, when the format gives one


def span(value: object) -> int:
    """A colspan or rowspan attribute as an integer; 1 when absent or invalid."""
    try:
        return max(0, int(str(value).strip()))
    except (TypeError, ValueError):
        return 1


def spread_rows(group: Sequence[Iterable[Cell]]) -> list[list[str]]:
    """Return one row group (thead, tbody or tfoot) with covered positions blank."""
    out: list[list[str]] = []
    held: dict[int, int] = {}  # column -> rows still covered by a cell above
    for index, cells in enumerate(group):
        row: list[str] = []
        opened: dict[int, int] = {}
        for cell in cells:
            while held.get(len(row), 0) > 0:
                held[len(row)] -= 1
                row.append("")
            while cell.start is not None and len(row) < min(cell.start, MAX_COLUMNS):
                if held.get(len(row), 0) > 0:
                    held[len(row)] -= 1
                row.append("")
            width = min(MAX_COLUMNS, max(1, cell.colspan))
            left = len(group) - index
            height = left if cell.rowspan == 0 else min(left, cell.rowspan)
            for column in range(len(row), len(row) + width):
                opened[column] = height - 1
            row.append(cell.text)
            row.extend([""] * (width - 1))
        for column in sorted(c for c in held if c >= len(row) and held[c] > 0):
            row.extend([""] * (column + 1 - len(row)))
            held[column] -= 1
        held.update(opened)
        out.append(row)
    return out


def _local(tag: object) -> str:
    return tag.split("}")[-1] if isinstance(tag, str) else ""


def jats_cell_text(cell: ET.Element) -> str:
    """Text of a JATS table cell, keeping separate numbers separate.

    ``7/111<break/>115.9`` must not read 7/111115.9 and 12 with footnote 1 must
    not read 121. Lines, paragraphs and list items are parted by a space, or by
    ``; `` when digits meet. A raised number straight after a digit gets ``^``.
    """
    parts: list[str] = []
    last = last_ink = ""
    new_line = raised = False

    def emit(text: Optional[str]) -> None:
        nonlocal last, last_ink, new_line, raised
        if not text:
            return
        if not text.strip():
            if last:
                last = " "
            parts.append(text)
            return
        if new_line and last:
            text = text.lstrip()
            digits_meet = last_ink.isdigit() and text[0].isdigit()
            text = ("; " if digits_meet else " ") + text
        elif raised and last.isdigit() and (text[0].isdigit() or text[0] in "−-–+"):
            text = "^" + text
        new_line = raised = False
        last, last_ink = text[-1], text.rstrip()[-1]
        parts.append(text)

    def walk(element: ET.Element) -> None:
        nonlocal new_line, raised
        tag = _local(element.tag)
        if tag == "break" or tag in _BLOCK_TAGS:
            new_line = True
        if tag == "sup" or (
            tag == "xref" and element.get("ref-type") in {"table-fn", "fn"}
        ):
            raised = True
        if tag:  # comments and processing instructions carry no cell text
            emit(element.text)
        for child in element:
            walk(child)
            emit(child.tail)
        if tag in _BLOCK_TAGS:
            new_line = True
        if tag in {"sup", "xref"}:
            raised = False

    walk(cell)
    return " ".join("".join(parts).split())


def jats_table_rows(table: ET.Element) -> list[list[str]]:
    """Rows of a JATS or XHTML ``<table>``, merged cells laid out, blanks dropped."""
    rows: list[list[str]] = []
    for parent in table.iter():
        group = [tr for tr in parent if _local(tr.tag) == "tr"]
        rows += spread_rows(
            [
                [
                    Cell(
                        jats_cell_text(cell),
                        span(cell.get("colspan", 1)),
                        span(cell.get("rowspan", 1)),
                    )
                    for cell in tr
                    if _local(cell.tag) in {"td", "th"}
                ]
                for tr in group
            ]
        )
    return [row for row in rows if any(row)]


def html_table_rows(table, text_of, skip=()) -> list[list[str]]:
    """Rows of a BeautifulSoup ``<table>``; rows of nested tables are left out."""
    skipped = {id(tr) for tr in skip}
    groups: list[tuple[object, list[list[Cell]]]] = []
    for tr in table.find_all("tr"):
        if tr.find_parent("table") is not table or id(tr) in skipped:
            continue
        cells = [
            Cell(text_of(c), span(c.get("colspan", 1)), span(c.get("rowspan", 1)))
            for c in tr.find_all(["th", "td"], recursive=False)
        ]
        if not cells:
            continue
        if not groups or groups[-1][0] is not tr.parent:
            groups.append((tr.parent, []))
        groups[-1][1].append(cells)
    rows = [row for _parent, group in groups for row in spread_rows(group)]
    return [row for row in rows if any(row)]
