"""Check in code that a carrier count is a cell of the variant's own table row.

A reader quotes one table row for a per-variant count and declares the column
it read.  The declaration is the model's, so it is not evidence.  This module
reads the row from the paper's source file instead:

- the quoted row exists in the file as a table line;
- that line names this variant and no other;
- exactly one of its cells holds the count;
- the header above that cell, also read here, is a count of people, and no
  header or section label of the table marks it as a control or population
  table.

The trust gate uses the result for one decision only.  A count that is far
above the paper's median is normally masked as a suspected cohort total or
population number.  When the same check places other counts of the paper in the
same column, the high count is that column's tail (a founder or hotspot
variant) and the magnitude alone no longer masks it.  Anything the check cannot
establish leaves the mask in place.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from pipeline.count_recovery import VariantGap

#: Rows of the same paper, outside the outlier set, that must sit in the same
#: column before a high count is read as the column's tail.
ROW_BOUND_MIN_PEERS = 3

_NUMBER = r"\d{1,3}(?:,\d{3})+|\d+"
#: A count cell: an integer, optionally followed by its percentage.
COUNT_CELL = re.compile(rf"(?P<n>{_NUMBER})\s*(?:\(\s*\d+(?:\.\d+)?\s*%?\s*\))?")
#: The header of a column that counts people.
PEOPLE_HEADER = re.compile(
    r"\b(?:n|no|number|count|counts|carriers?|patients?|subjects?|"
    r"individuals?|probands?)\b",
    re.I,
)
#: Header words that make a count something other than this variant's carriers:
#: families, a comparison group, alleles, a denominator, or a subset.
NOT_CARRIER_HEADER = re.compile(
    r"famil|kindred|pedigree|control|allele|chromosom|total|screened|tested|"
    r"genotyped|frequen|\bmaf\b|\bwith(?:out)?\b|events?|deaths?|\bage\b|years?",
    re.I,
)
#: A header or section label anywhere in the table that marks a control or
#: population table.  Its counts are not a clinical carrier series.
NOT_CARRIER_TABLE = re.compile(
    r"control|healthy|gnomad|exac|topmed|\besp\b|1000\s*genomes|biobank|"
    r"population|allele|\bmaf\b|genotype",
    re.I,
)
_SEPARATOR = re.compile(r"[\s|:\-]+")
_MAX_TABLE_LINES = 400


@dataclass(frozen=True)
class RowCount:
    """Where a count sits: its table's header cells and every column of the
    variant's row that prints it.  A row such as ``p.T613M | 1 | 1`` prints a
    count of one in two columns, so it cannot say which column was read."""

    header: tuple[str, ...]
    columns: tuple[int, ...]

    @property
    def column(self) -> Optional[int]:
        """The one column that holds the count, when there is only one."""
        return self.columns[0] if len(self.columns) == 1 else None

    def same_column(self, other: "RowCount") -> bool:
        """Whether both counts sit in one and the same column of one table.
        A row that prints its count twice supports no column: it would agree
        with whichever one was read."""
        return (
            self.column is not None
            and self.column == other.column
            and self.header == other.header
        )


def _cells(line: str) -> list[str]:
    """Split one table line into cells, keeping empty cells of a pipe table."""
    text = line.strip()
    if "|" in text:
        text = text.removeprefix("|").removesuffix("|")
        return [cell.strip() for cell in text.split("|")]
    return [cell for cell in re.split(r"\t+|\s{2,}", text) if cell]


def _is_count(cell: str) -> bool:
    return bool(COUNT_CELL.fullmatch(cell))


class SourceRows:
    """The lines of one paper's extracted source, for row-level checks."""

    def __init__(self, lines: tuple[str, ...] = ()):
        self.lines = tuple(lines)
        self._flat = tuple(" ".join(line.split()) for line in self.lines)

    @classmethod
    def read(cls, source_file: str, pmid: str) -> "SourceRows":
        """Read the extracted paper; an unreadable or foreign file binds nothing."""
        if not source_file:
            return cls()
        path = Path(source_file)
        if path.suffix.lower() not in {".md", ".txt"} or not re.match(
            rf"^{re.escape(pmid)}(?:_|\.)", path.name
        ):
            return cls()
        try:
            return cls(tuple(path.read_text().splitlines()))
        except (OSError, UnicodeError):
            return cls()

    def bind(
        self,
        quote: str,
        value: Optional[int],
        gene: str,
        protein: Optional[str],
        cdna: Optional[str],
        *,
        structural_description: Optional[str] = None,
        legacy_notation: Optional[str] = None,
    ) -> Optional[RowCount]:
        """Find the cells of the quoted row that hold ``value``, or return None.

        Every source line that carries the quote must give the same answer, so
        a quote that also matches prose, or rows of two different tables, binds
        nothing.
        """
        wanted = " ".join((quote or "").split())
        parts = tuple(
            v for v in (protein, cdna, structural_description, legacy_notation) if v
        )
        if not wanted or not parts or value is None or value <= 0:
            return None
        if value not in {int(n.replace(",", "")) for n in re.findall(_NUMBER, wanted)}:
            return None
        target = VariantGap(0, " ".join(parts), [], parts=parts)
        found: set[RowCount] = set()
        for index, flat in enumerate(self._flat):
            if wanted not in flat:
                continue
            binding = self._bind_line(index, value, gene, target)
            if binding is None:
                return None
            found.add(binding)
        return found.pop() if len(found) == 1 else None

    def _bind_line(
        self, index: int, value: int, gene: str, target: VariantGap
    ) -> Optional[RowCount]:
        from pipeline.count_repair import _scan_unit, scan_names_only_target

        line = self.lines[index]
        cells = _cells(line)
        holders = [
            i
            for i, cell in enumerate(cells)
            if (match := COUNT_CELL.fullmatch(cell))
            and int(match["n"].replace(",", "")) == value
        ]
        if len(cells) < 2 or not holders:
            return None
        scan = _scan_unit(line, gene, {})
        if not (
            scan.status == "complete"
            and scan.variants
            and scan_names_only_target(scan.variants, target, gene, line)
        ):
            return None
        if "|" in line:
            table = self._pipe_table(index, len(cells))
        else:
            table = self._aligned_table(index, len(cells), holders)
        if table is None:
            return None
        header, labels = table
        if any(NOT_CARRIER_TABLE.search(label) for label in (*header, *labels)):
            return None
        return RowCount(
            tuple(" ".join(cell.split()).casefold() for cell in header),
            tuple(holders),
        )

    def _pipe_table(
        self, index: int, width: int
    ) -> Optional[tuple[list[str], list[str]]]:
        """Header cells and section labels of the pipe table above a row.

        The table is the unbroken run of pipe lines ending at the row.  Its
        first line is the header; a header may wrap onto following lines whose
        first cell is empty and which hold no number.  A line with only its
        first cell filled is a section label.
        """
        start = index
        while start > 0 and "|" in self.lines[start - 1]:
            start -= 1
        if start == index or index - start > _MAX_TABLE_LINES:
            return None
        header = _cells(self.lines[start])
        if len(header) != width:
            return None
        body = start + 1
        for line in self.lines[start + 1 : index]:
            cells = _cells(line)
            if _SEPARATOR.fullmatch(line.strip()):
                body += 1
                break
            if (
                len(cells) != width
                or cells[0]
                or not any(cells)
                or any(_is_count(cell) for cell in cells if cell)
            ):
                break
            header = [" ".join(filter(None, pair)) for pair in zip(header, cells)]
            body += 1
        labels = []
        for line in self.lines[body:index]:
            cells = _cells(line)
            if cells and cells[0] and not any(cells[1:]):
                labels.append(cells[0])
        return header, labels

    def _aligned_table(
        self, index: int, width: int, columns: list[int]
    ) -> Optional[tuple[list[str], list[str]]]:
        """Header of a whitespace-aligned table: the nearest line above with
        the same number of cells and no number in the count columns.  A line
        of any other shape ends the search with no header."""
        for above in range(index - 1, max(-1, index - 1 - _MAX_TABLE_LINES), -1):
            line = self.lines[above]
            if not line.strip():
                continue
            cells = _cells(line)
            if "|" in line or len(cells) != width:
                return None
            if not any(_is_count(cells[column]) for column in columns):
                return cells, []
        return None


def counts_people(binding: RowCount) -> bool:
    """Whether the count sits in one column whose header counts this variant's
    carriers."""
    if binding.column is None:
        return False
    label = binding.header[binding.column]
    return bool(PEOPLE_HEADER.search(label)) and not NOT_CARRIER_HEADER.search(label)
