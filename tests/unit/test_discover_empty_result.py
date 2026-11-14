"""An empty discovery result writes the same CSV header as a non-empty one."""

from __future__ import annotations

import csv
from types import SimpleNamespace

import cli.discover as discover
import pipeline.steps as steps


def test_empty_discovery_csv_has_the_full_header(tmp_path, monkeypatch):
    monkeypatch.setattr(discover, "initialize_runtime", lambda: None)
    monkeypatch.setattr(discover, "setup_logging", lambda **kwargs: None)
    monkeypatch.setattr(
        steps,
        "fetch_pmids",
        lambda **kwargs: SimpleNamespace(success=True, data={"pmids": []}),
    )

    path = discover.run_discover(
        gene_symbol="TESTGENE",
        email="x@example.com",
        output_dir=tmp_path,
        auto_synonyms=False,
    )

    with path.open(newline="", encoding="utf-8") as handle:
        header = next(csv.reader(handle))
    assert tuple(header) == discover.DISCOVER_COLUMNS
    assert "passed_filters" in header
