"""Lossless worksheet-to-Markdown conversion with physical-cell provenance.

Titles, blank spacer rows and repeated header blocks are common in supplements.
Reading row one as pandas' header turns the real labels into data, while a fixed
row limit loses evidence. Infer only recognisable label rows, retain every data
row, and describe the original worksheet coordinates in a machine-readable
comment. Merged cells are propagated only inside headers, never into data.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd


_LABEL = re.compile(
    r"\b(?:gene|symbol|variant|mutation|hgvsc|hgvsp|protein|amino\s*acid|"
    r"cdna|nucleotide|case[s]?|control[s]?|carrier[s]?|proband[s]?|patient[s]?|"
    r"affected|unaffected|phenotype|diagnosis|exon|coding\s*effect|"
    r"classification|risk[_ ]group)\b",
    re.I,
)
_NOTATION = re.compile(r"(?:[cp]\.\(?[A-Za-z*]+\d|[cp]\.\(?[-*]?\d)")


def _cell(value: object) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return ""
    return str(value).strip().replace("\r", " ").replace("\n", " ")


def _label_score(row: list[str]) -> int:
    # A quoted variant in a table title is harmless, but a real data row must
    # never be promoted just because its annotation contains label words.
    if any(_NOTATION.search(cell) for cell in row):
        return 0
    return sum(bool(_LABEL.search(cell.replace("_", " "))) for cell in row)


def _header_blocks(rows: list[list[str]]) -> list[tuple[int, int]]:
    """Find label rows, including repeated labels after a gene partition."""
    if not rows:
        return []
    first = next((i for i, row in enumerate(rows) if _label_score(row) >= 2), 0)
    # Do not skip an entire unrecognised data section in search of labels.
    if first > 50 or any(_NOTATION.search(" ".join(r)) for r in rows[:first]):
        first = 0
    starts = [first]
    signature = {c.casefold() for c in rows[first] if c}
    for i in range(first + 1, len(rows)):
        labels = {c.casefold() for c in rows[i] if c}
        if _label_score(rows[i]) >= 2 and len(signature & labels) >= 2:
            starts.append(i)
    return [
        (i, starts[n + 1] if n + 1 < len(starts) else len(rows))
        for n, i in enumerate(starts)
    ]


def excel_markdown(path: Path) -> str:
    path = Path(path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    sheets: list[tuple[str, list[list[str]], list[tuple[int, int, int, int]]]] = []
    if path.suffix.lower() == ".xlsx":
        from openpyxl import load_workbook

        workbook = load_workbook(path, data_only=True)
        try:
            for sheet in workbook:
                rows = [[_cell(c.value) for c in row] for row in sheet.iter_rows()]
                merges = [
                    (r.min_row - 1, r.max_row - 1, r.min_col - 1, r.max_col - 1)
                    for r in sheet.merged_cells.ranges
                ]
                sheets.append((sheet.title, rows, merges))
        finally:
            workbook.close()
    else:
        with pd.ExcelFile(path) as workbook:
            for name in workbook.sheet_names:
                frame = workbook.parse(name, header=None, keep_default_na=False)
                sheets.append(
                    (
                        name,
                        [[_cell(v) for v in row] for row in frame.values.tolist()],
                        [],
                    )
                )

    output: list[str] = []
    for name, rows, merges in sheets:
        while rows and not any(rows[-1]):
            rows.pop()
        if not rows:
            continue
        blocks = _header_blocks(rows)
        preamble = [
            " ".join(c for c in row if c) for row in rows[: blocks[0][0]] if any(row)
        ]
        title = preamble[0] if preamble else ""
        output.extend([f"#### Sheet: {name}", "", *preamble, ""])
        for start, end in blocks:
            header_end = start
            # A merged parent spanning columns belongs to a hierarchy, not a
            # worksheet title. Include its child label row when it is text-only.
            while header_end + 1 < end and header_end - start < 7:
                child = rows[header_end + 1]
                has_parent = any(
                    (r0 == header_end and c1 > c0) or (start <= r0 <= header_end < r1)
                    for r0, r1, c0, c1 in merges
                )
                # Some publishers wrap only the denominator phrase onto the
                # next physical row, without an Excel merged-cell range.
                wrapped_denominator = any(
                    re.match(r"^in\s+[\d,]+\s+(?:cases|controls)\b", c, re.I)
                    for c in child
                )
                text_only = (
                    any(child)
                    and not _NOTATION.search(" ".join(child))
                    and all(
                        not c or not re.fullmatch(r"[+-]?\d+(?:\.\d+)?", c)
                        for c in child
                    )
                )
                if not (text_only and (has_parent or wrapped_denominator)):
                    break
                header_end += 1
            headers = [list(rows[i]) for i in range(start, header_end + 1)]
            for r0, r1, c0, c1 in merges:
                if start <= r0 <= header_end:
                    for r in range(r0, min(r1, header_end) + 1):
                        for c in range(c0, c1 + 1):
                            headers[r - start][c] = rows[r0][c0]
            combined = [
                " / ".join(dict.fromkeys(row[c] for row in headers if row[c]))
                for c in range(len(rows[start]))
            ]
            metadata = {
                "source_file": path.name,
                "source_sha256": digest,
                "sheet": name,
                "sheet_title": title,
                "header_rows": list(range(start + 1, header_end + 2)),
                "data_start_row": header_end + 2,
            }
            output.extend(
                [
                    "<!-- gvf-spreadsheet "
                    + json.dumps(metadata, ensure_ascii=True)
                    + " -->",
                    "",
                ]
            )
            # Repeat the actual title next to each table so gene-scope and
            # clinical-context readers see it, even after a long preamble.
            if title:
                output.extend([title, ""])

            def escaped(cell: str) -> str:
                return cell.replace("|", "&#124;")

            output.append("| " + " | ".join(map(escaped, combined)) + " |")
            output.append("| " + " | ".join("---" for _ in combined) + " |")
            for row in rows[header_end + 1 : end]:
                output.append("| " + " | ".join(map(escaped, row)) + " |")
            output.append("")
    return "\n".join(output) + "\n"
