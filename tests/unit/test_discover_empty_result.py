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


def test_discover_passes_the_users_own_synonyms_unchecked(tmp_path, monkeypatch):
    """`gvf discover --synonym X`: X is named by the user, so the union scope's
    synonym check keeps it without a count; NCBI's synonyms are checked."""
    calls: list[dict] = []
    monkeypatch.setattr(discover, "initialize_runtime", lambda: None)
    monkeypatch.setattr(discover, "setup_logging", lambda **kwargs: None)
    monkeypatch.setattr(
        steps,
        "discover_synonyms",
        lambda **kwargs: SimpleNamespace(
            success=True, data={"synonyms": [*kwargs["existing_synonyms"], "IVF"]}
        ),
    )

    def fake_fetch_pmids(**kwargs):
        calls.append(kwargs)
        return SimpleNamespace(success=True, data={"pmids": []})

    monkeypatch.setattr(steps, "fetch_pmids", fake_fetch_pmids)

    discover.run_discover(
        gene_symbol="TESTGENE",
        email="x@example.com",
        output_dir=tmp_path,
        synonyms=["Nav1.5"],
    )

    [call] = calls
    assert call["synonyms"] == ["Nav1.5", "IVF"]
    assert call["user_synonyms"] == ["Nav1.5"]
