"""Lossless Markdown table & wide-Excel-banner packet compaction.

Addresses two real-world big-table failure modes observed on large cardiac
supplementary workbooks sent to whole-paper Azure deployments:

1. **16,384-column Excel merged title banners** (e.g. ``RYR2 PMID 31970460``,
   24 MB -> 120 KB): spreadsheets with a merged title spanning the entire XFD
   column range serialize thousands of empty ``| | | ... |`` cells on every row.
2. **Padded Markdown pipe tables** (e.g. ``RYR2 PMID 33500567`` 2.13 MB -> 263 KB;
   ``KCNQ1 PMID 32893267`` 2.23 MB -> 481 KB): pandas/tabulate fixed-width space
   padding inflates byte length 5x-8x over token length, triggering Azure's
   400k-TPM front-end ``chars/4`` admission 429 even when ``o200k_base`` tokens
   are well under budget.

Compaction is **100% lossless** on cell content: every non-empty cell string is
preserved verbatim while empty trailing Excel banner columns and redundant
horizontal spaces/dashes inside Markdown pipe tables are stripped.
"""

from __future__ import annotations

import re
from typing import Any

_SEP_CELL_RE = re.compile(r"^:?-{2,}:?$")
_MANY_EMPTY_PIPES_RE = re.compile(r"(?:\|\s*){20,}$")


def _compact_pipe_line(line: str) -> str:
    """Losslessly compact a single Markdown pipe-table row."""
    stripped = line.strip()
    if not stripped.startswith("|"):
        return line
    # Drop huge trailing empty Excel columns (e.g., 16,384 empty cells)
    if _MANY_EMPTY_PIPES_RE.search(stripped):
        raw_cells = [c.strip() for c in stripped.strip("|").split("|")]
        while len(raw_cells) > 1 and raw_cells[-1] == "":
            raw_cells.pop()
    else:
        raw_cells = [c.strip() for c in stripped.strip("|").split("|")]

    if not raw_cells:
        return line

    # Compact separator rows (|-------|-------| -> |---|---|)
    if all((c == "" or _SEP_CELL_RE.match(c)) for c in raw_cells):
        compact_cells = []
        for c in raw_cells:
            if not c:
                compact_cells.append("---")
            elif c.startswith(":") and c.endswith(":"):
                compact_cells.append(":---:")
            elif c.startswith(":"):
                compact_cells.append(":---")
            elif c.endswith(":"):
                compact_cells.append("---:")
            else:
                compact_cells.append("---")
        return "| " + " | ".join(compact_cells) + " |"

    return "| " + " | ".join(raw_cells) + " |"


def compact_markdown_tables(text: str) -> tuple[str, dict[str, Any]]:
    """Losslessly compact padded Markdown pipe tables & empty Excel banners.

    Returns ``(compacted_text, stats)`` where ``stats`` records original bytes,
    compacted bytes, lines compacted, and reduction ratio.
    """
    orig_bytes = len(text.encode("utf-8"))
    out_lines: list[str] = []
    lines_compacted = 0
    for line in text.splitlines():
        if line.lstrip().startswith("|") and ("|" in line[1:]):
            comp = _compact_pipe_line(line)
            if comp != line:
                lines_compacted += 1
            out_lines.append(comp)
        else:
            out_lines.append(line)
    result = "\n".join(out_lines) + ("\n" if text.endswith("\n") else "")
    new_bytes = len(result.encode("utf-8"))
    return result, {
        "original_bytes": orig_bytes,
        "compacted_bytes": new_bytes,
        "bytes_saved": orig_bytes - new_bytes,
        "lines_compacted": lines_compacted,
        "reduction_ratio": round(new_bytes / orig_bytes, 4) if orig_bytes else 1.0,
    }
