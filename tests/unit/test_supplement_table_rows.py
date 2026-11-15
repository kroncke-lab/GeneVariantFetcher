"""Delimited supplement tables keep every row and field.

Rows with more fields than the header are where carrier tables put trailing
notes; pandas either refuses them or (with ``on_bad_lines="skip"``) drops
them, and a file whose every row has one extra field loses that field as an
index that ``to_markdown(index=False)`` never prints.
"""

from __future__ import annotations

import zipfile
from pathlib import Path

import pandas as pd
import pytest

from harvesting.format_converters import FormatConverter, read_delimited_keeping_rows

# A quote opened in a cell and never closed: pandas fails on it, but no row
# has more fields than the header.
BROKEN_QUOTE_TSV = 'variant\tcarriers\tnote\np.G604S\t5\t"proband\np.A561V\t3\tok\n'


def test_ragged_tsv_keeps_the_long_row_and_its_extra_field(tmp_path: Path, caplog):
    path = tmp_path / "carriers.tsv"
    path.write_text(
        "variant\tcarriers\tphenotype\n"
        "p.G604S\t5\tLQT2\n"
        "p.A561V\t3\tLQT2\tproband plus 2 relatives\n"
        "p.R1047L\t2\tnone\n",
        encoding="utf-8",
    )

    markdown = FormatConverter().tsv_to_markdown(path)

    for value in ("p.G604S", "p.A561V", "proband plus 2 relatives", "p.R1047L"):
        assert value in markdown
    assert markdown.lstrip().startswith("|")  # still a table, not raw text
    assert "1 row(s) have more fields than the 3-column header" in caplog.text


def test_every_row_one_field_longer_keeps_the_first_field(tmp_path: Path):
    path = tmp_path / "rnames.tsv"
    path.write_text(
        "carriers\tphenotype\np.G604S\t5\tLQT2\np.A561V\t3\tLQT2\n", encoding="utf-8"
    )

    markdown = FormatConverter().tsv_to_markdown(path)

    assert "p.G604S" in markdown and "p.A561V" in markdown


def test_well_formed_tsv_parses_as_before(tmp_path: Path):
    path = tmp_path / "clean.tsv"
    path.write_text("variant\tcarriers\np.G604S\t5\np.A561V\t3\n", encoding="utf-8")

    expected = pd.read_csv(path, sep="\t", dtype=str).to_markdown(index=False)

    assert FormatConverter().tsv_to_markdown(path) == expected + "\n\n"
    assert read_delimited_keeping_rows(path, "\t").equals(
        pd.read_csv(path, sep="\t", dtype=str)
    )


def test_nested_csv_in_a_zip_keeps_long_rows(tmp_path: Path):
    archive = tmp_path / "bundle.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr(
            "table.csv", "variant,carriers\np.G604S,5\np.A561V,3,de novo\np.R1047L,2\n"
        )

    _paths, markdown = FormatConverter().extract_zip_supplement(
        archive, dest_dir=tmp_path / "bundle"
    )

    for value in ("p.G604S", "p.A561V", "de novo", "p.R1047L"):
        assert value in markdown


def test_broken_quote_tsv_falls_back_to_raw_text_unshifted(tmp_path: Path, caplog):
    path = tmp_path / "broken.tsv"
    path.write_text(BROKEN_QUOTE_TSV, encoding="utf-8")

    with pytest.raises(pd.errors.ParserError):
        read_delimited_keeping_rows(path, "\t")
    markdown = FormatConverter().tsv_to_markdown(path)

    # The caller's fallback: the file's own lines, columns where they were.
    assert markdown == BROKEN_QUOTE_TSV + "\n\n"
    assert "have more fields than" not in caplog.text


def test_parse_error_without_long_rows_is_not_re_read(tmp_path: Path, monkeypatch):
    path = tmp_path / "even.tsv"
    path.write_text("variant\tcarriers\np.G604S\t5\n", encoding="utf-8")
    calls: list = []
    error = pd.errors.ParserError("tokenizer failure")

    def failing_read_csv(*args, **kwargs):
        calls.append(kwargs)
        raise error

    monkeypatch.setattr(pd, "read_csv", failing_read_csv)

    with pytest.raises(pd.errors.ParserError) as raised:
        read_delimited_keeping_rows(path, "\t")

    assert raised.value is error
    assert len(calls) == 1  # no widened re-read without a long row
