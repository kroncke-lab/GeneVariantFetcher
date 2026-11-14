"""PubMed discovery keeps every hit; a PMID cap is explicit and ordered.

``PubMedClient.search`` pages through all results and splits a query larger
than ESearch's 9,999-record window into PMID ranges. ``discover_pmids_for_gene``
merges the sources and applies its cap by query support, oldest first -- never
by a string sort of PMIDs. Offline: a fake ESearch answers every request.
"""

from __future__ import annotations

import json
import logging
import re
from types import SimpleNamespace

import pytest

import gene_literature.discovery as discovery
import gene_literature.pubmed_client as pubmed_client
from gene_literature.discovery import (
    build_gene_keyword_queries,
    discover_pmids_for_gene,
    rank_discovered_pmids,
)
from gene_literature.pubmed_client import ESEARCH_MAX_RECORDS, PubMedClient, PubMedError

_RANGED = re.compile(r"\((?P<base>.*)\) AND (?P<low>\d+):(?P<high>\d+)\[uid\]")


class FakeESearch(PubMedClient):
    """Answers ESearch the way PubMed does: a hit count, newest PMID first,
    only the first 9,999 records of a query, and ``low:high[uid]`` ranges."""

    def __init__(self, hits_by_term, **kwargs):
        super().__init__(**kwargs)
        self.hits_by_term = hits_by_term
        self.requests = []

    def _request(self, endpoint, params):
        assert endpoint == "esearch.fcgi"
        self.requests.append(dict(params))
        term = params["term"]
        ranged = _RANGED.fullmatch(term)
        if ranged:
            low, high = int(ranged["low"]), int(ranged["high"])
            pmids = [
                pmid
                for pmid in self.hits_by_term[ranged["base"]]
                if low <= int(pmid) <= high
            ]
        else:
            pmids = self.hits_by_term[term]
        retstart = int(params.get("retstart", 0))
        retmax = min(int(params.get("retmax", 20)), ESEARCH_MAX_RECORDS)
        if retstart > ESEARCH_MAX_RECORDS - 1:
            return json.dumps(
                {"esearchresult": {"ERROR": "'retstart' cannot be larger than 9998."}}
            )
        newest_first = sorted(pmids, key=int, reverse=True)[:ESEARCH_MAX_RECORDS]
        return json.dumps(
            {
                "esearchresult": {
                    "count": str(len(pmids)),
                    "idlist": newest_first[retstart : retstart + retmax],
                }
            }
        )


def _pmids(start, count, step=1):
    return [str(start + i * step) for i in range(count)]


def test_search_reads_every_page_with_retstart():
    hits = _pmids(30_000_000, 10)
    client = FakeESearch({"q": hits}, page_size=3)

    assert sorted(client.search("q")) == sorted(hits)
    assert [int(r["retstart"]) for r in client.requests] == [0, 3, 6, 9]
    assert {r["retmax"] for r in client.requests} == {"3"}


def test_search_splits_a_query_larger_than_the_esearch_window():
    hits = _pmids(10_000_000, 25_000, step=7)
    client = FakeESearch({"big": hits})

    found = client.search("big")

    assert len(found) == len(set(found)) == 25_000
    assert set(found) == set(hits)
    assert all(int(r["retstart"]) <= ESEARCH_MAX_RECORDS - 1 for r in client.requests)
    assert all(
        int(r["retstart"]) + int(r["retmax"]) <= ESEARCH_MAX_RECORDS
        for r in client.requests
    )


class _FlakyESearch(FakeESearch):
    """Reports a backend ERROR (in an HTTP 200 reply) for the first N requests."""

    def __init__(self, hits_by_term, failures, **kwargs):
        super().__init__(hits_by_term, **kwargs)
        self.failures = failures

    def _request(self, endpoint, params):
        if self.failures:
            self.failures -= 1
            self.requests.append(dict(params))
            return json.dumps({"esearchresult": {"ERROR": "Search Backend failed"}})
        return super()._request(endpoint, params)


def test_search_retries_a_transient_esearch_error(monkeypatch):
    monkeypatch.setattr(pubmed_client.time, "sleep", lambda seconds: None)
    hits = _pmids(30_000_000, 5)
    client = _FlakyESearch({"q": hits}, failures=2)

    assert sorted(client.search("q")) == hits
    assert len(client.requests) == 3


def test_search_raises_when_the_esearch_error_persists(monkeypatch):
    monkeypatch.setattr(pubmed_client.time, "sleep", lambda seconds: None)
    client = _FlakyESearch({"q": _pmids(30_000_000, 5)}, failures=10)

    with pytest.raises(PubMedError, match="Search Backend failed"):
        client.search("q")
    assert len(client.requests) == client.max_retries


def test_rank_puts_query_support_first_then_oldest_pmid():
    ranked = rank_discovered_pmids(
        {"31000000": 1, "10000000": 1, "9999999": 1, "20000000": 3, "8000000": 2}
    )
    # A string sort would put "10000000" first and "9999999" after "8000000".
    assert ranked == ["20000000", "8000000", "9999999", "10000000", "31000000"]


def _settings(cap, *, pubmind=False):
    return SimpleNamespace(
        ncbi_email="test@example.org",
        max_papers_per_source=cap,
        use_pubmind=pubmind,
        use_pubmed=True,
        use_europepmc=False,
        pubmind_only=False,
    )


def _wire(monkeypatch, hits_by_query_index, pubmind_pmids=()):
    queries = build_gene_keyword_queries("KCNH2")
    hits = {query: [] for query in queries}
    for index, pmids in hits_by_query_index.items():
        hits[queries[index]] = list(pmids)
    monkeypatch.setattr(
        discovery, "PubMedClient", lambda **kwargs: FakeESearch(hits, **kwargs)
    )

    class FakePubMind:
        def __init__(self, email):
            pass

        def fetch_pmids_for_gene(self, gene_symbol, max_results=None):
            assert max_results is None, "PubMind must be read in full"
            return list(pubmind_pmids)

        def save_pmids_to_file(self, pmids, output_file):
            pass

    monkeypatch.setattr(discovery, "PubMindFetcher", FakePubMind)


def test_discovery_keeps_every_hit_of_a_query_past_the_esearch_window(
    tmp_path, monkeypatch
):
    base = _pmids(20_000_000, 12_000)  # more than one ESearch reply can hold
    _wire(monkeypatch, {0: base, 1: base[:900]})
    combined_file = tmp_path / "KCNH2_pmids.txt"
    stale = tmp_path / "KCNH2_pmids_over_cap.txt"
    stale.write_text("1\n", encoding="utf-8")

    result = discover_pmids_for_gene(
        "KCNH2",
        settings=_settings(20_000),
        combined_output=combined_file,
        pubmed_output=tmp_path / "KCNH2_pmids_pubmed.txt",
    )

    assert sorted(result.combined_pmids) == sorted(base)
    assert result.removed_by_cap == []
    assert len(result.pubmed_pmids) == 12_000
    # Matched by two queries first, oldest first within each group.
    assert result.combined_pmids[0] == base[0]
    assert result.combined_pmids[900] == base[900]
    assert combined_file.read_text().split() == result.combined_pmids
    assert not stale.exists()


def test_explicit_cap_is_ordered_logged_and_saved(tmp_path, monkeypatch, caplog):
    old_7_digit = "9999999"
    newer = ["10000001", "10000002", "35000000"]
    supported = "12000000"  # returned by three PubMed queries and PubMind
    _wire(
        monkeypatch,
        {0: [old_7_digit, *newer, supported], 1: [supported], 3: [supported]},
        pubmind_pmids=[supported],
    )
    combined_file = tmp_path / "KCNH2_pmids.txt"
    caplog.set_level(logging.INFO, logger="gene_literature.discovery")

    result = discover_pmids_for_gene(
        "KCNH2",
        max_results=3,
        settings=_settings(10_000, pubmind=True),
        combined_output=combined_file,
    )

    # The former string sort kept 10000001, 10000002 and 12000000.
    assert result.combined_pmids == [supported, old_7_digit, "10000001"]
    assert result.removed_by_cap == ["10000002", "35000000"]
    over_cap = tmp_path / "KCNH2_pmids_over_cap.txt"
    assert over_cap.read_text().split() == result.removed_by_cap
    warning = next(
        record.getMessage()
        for record in caplog.records
        if record.levelno == logging.WARNING and "PMID cap" in record.getMessage()
    )
    assert "found 5 unique PMIDs" in warning
    assert "removed 2" in warning and "--max-pmids" in warning
    assert str(over_cap) in warning


def test_default_cap_comes_from_settings(tmp_path, monkeypatch):
    _wire(monkeypatch, {0: _pmids(30_000_000, 40)})

    result = discover_pmids_for_gene("KCNH2", settings=_settings(25))

    assert len(result.combined_pmids) == 25
    assert len(result.removed_by_cap) == 15
    assert result.combined_pmids[0] == "30000000"
    assert result.removed_by_cap[0] == "30000025"
