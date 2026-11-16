"""PubMed discovery keeps every hit; a PMID cap is explicit and ordered.

``PubMedClient.search`` pages through all results, splits a query larger than
ESearch's 9,999-record window into PMID ranges, and fails a query it cannot
read in full instead of returning part of it: each read is held to the count
measured before it, and the whole query to the count of its first reply.
Every HTTP attempt, retries included, counts against the request ceiling.
``discover_pmids_for_gene`` merges the sources, records failed queries, and
applies its cap by query support, oldest first -- never by a string sort of
PMIDs. Offline: a fake ESearch answers every HTTP request.
"""

from __future__ import annotations

import json
import logging
import re
import urllib.parse
from types import SimpleNamespace

import pytest

import gene_literature.discovery as discovery
import gene_literature.pubmed_client as pubmed_client
from gene_literature.discovery import (
    DiscoveryError,
    PMIDDiscoveryResult,
    build_gene_keyword_queries,
    discover_pmids_for_gene,
    rank_discovered_pmids,
)
from gene_literature.pubmed_client import ESEARCH_MAX_RECORDS, PubMedClient, PubMedError
from pipeline.steps import fetch_pmids

_RANGED = re.compile(r"\((?P<base>.*)\) AND (?P<low>\d+):(?P<high>\d+)\[uid\]")


@pytest.fixture(autouse=True)
def _no_backoff(monkeypatch):
    monkeypatch.setattr(pubmed_client.time, "sleep", lambda seconds: None)


class FakeESearch(PubMedClient):
    """Answers ESearch the way PubMed does: a hit count, newest PMID first,
    only the first 9,999 records of a query, and ``low:high[uid]`` ranges.

    It replaces only the HTTP call (``_open``), so every request still passes
    through the client's retry loop and request ceiling. ``failing_terms``
    get a backend ERROR on every request; ``ignore_ranges`` answers a ranged
    term as if the range were absent; a subclass may change the hits a reply
    is built from in ``_visible``.
    """

    def __init__(self, hits_by_term, *, failing_terms=(), ignore_ranges=False, **kw):
        super().__init__(**kw)
        self.hits_by_term = hits_by_term
        self.failing_terms = set(failing_terms)
        self.ignore_ranges = ignore_ranges
        self.requests = []
        self.ids_returned = 0

    def _open(self, request):
        url = urllib.parse.urlsplit(request.full_url)
        assert url.path.endswith("/esearch.fcgi")
        # A runaway search fails here instead of hanging the test.
        assert len(self.requests) < 500, "runaway ESearch request loop"
        params = dict(urllib.parse.parse_qsl(url.query))
        self.requests.append(params)
        return self._reply(params)

    def _reply(self, params):
        term = params["term"]
        ranged = _RANGED.fullmatch(term)
        base = ranged["base"] if ranged else term
        if base in self.failing_terms:
            return json.dumps({"esearchresult": {"ERROR": "Search Backend failed"}})
        pmids = self.hits_by_term[base]
        if ranged and not self.ignore_ranges:
            low, high = int(ranged["low"]), int(ranged["high"])
            pmids = [pmid for pmid in pmids if low <= int(pmid) <= high]
        pmids = self._visible(base, params, pmids)
        retstart = int(params.get("retstart", 0))
        retmax = min(int(params.get("retmax", 20)), ESEARCH_MAX_RECORDS)
        if retstart > ESEARCH_MAX_RECORDS - 1:
            return json.dumps(
                {"esearchresult": {"ERROR": "'retstart' cannot be larger than 9998."}}
            )
        newest_first = sorted(pmids, key=int, reverse=True)[:ESEARCH_MAX_RECORDS]
        idlist = self._page(newest_first, retstart, retmax)
        self.ids_returned += len(idlist)
        return json.dumps(
            {"esearchresult": {"count": str(len(pmids)), "idlist": idlist}}
        )

    def _visible(self, base, params, pmids):
        return pmids

    def _page(self, ordered, retstart, retmax):
        return ordered[retstart : retstart + retmax]


class _ShortReads(FakeESearch):
    """Reports the true hit count but ends the first ``short`` reads early: the
    first page holds ``keep`` PMIDs and later pages are empty, with no ERROR."""

    def __init__(self, hits_by_term, *, short, keep, **kw):
        super().__init__(hits_by_term, **kw)
        self.short, self.keep, self.reads = short, keep, 0

    def _page(self, ordered, retstart, retmax):
        if retmax and retstart == 0:
            self.reads += 1
        if retmax and self.reads <= self.short:
            return ordered[: self.keep] if retstart == 0 else []
        return super()._page(ordered, retstart, retmax)


class _UpperRangeReadsShort(FakeESearch):
    """Counts every range truthfully, but the first ``short`` reads of a range
    starting above PMID 1 report only ``keep`` of its hits, with no ERROR."""

    def __init__(self, hits_by_term, *, short, keep, **kw):
        super().__init__(hits_by_term, **kw)
        self.short, self.keep, self.reads = short, keep, 0

    def _visible(self, base, params, pmids):
        ranged = _RANGED.fullmatch(params["term"])
        if not ranged or int(ranged["low"]) == 1 or params["retmax"] == "0":
            return pmids
        if params["retstart"] == "0":
            self.reads += 1
        return pmids[: self.keep] if self.reads <= self.short else pmids


class _CountDrops(FakeESearch):
    """The first read stops after its first page, with no ERROR, and every
    reply after that first page reports only ``later`` of the hits."""

    def __init__(self, hits_by_term, *, later, **kw):
        super().__init__(hits_by_term, **kw)
        self.later = later

    def _visible(self, base, params, pmids):
        return pmids if len(self.requests) == 1 else pmids[: self.later]

    def _page(self, ordered, retstart, retmax):
        if len(self.requests) == 2:
            return []
        return super()._page(ordered, retstart, retmax)


class _Withdrawing(FakeESearch):
    """Citations are withdrawn while the query is read: each range count
    withdraws ``per_count`` of that range's hits just before it answers, so
    no split is short of its parent by more than twice that."""

    def __init__(self, hits_by_term, *, per_count, **kw):
        super().__init__(hits_by_term, **kw)
        self.per_count = per_count

    def _visible(self, base, params, pmids):
        if params["retmax"] != "0" or not pmids:
            return pmids
        gone = set(pmids[: self.per_count])
        self.hits_by_term[base] = [p for p in self.hits_by_term[base] if p not in gone]
        return [p for p in pmids if p not in gone]


class _TransportFailures(FakeESearch):
    """The first ``failures`` HTTP attempts fail before any reply arrives."""

    def __init__(self, hits_by_term, *, failures, **kw):
        super().__init__(hits_by_term, **kw)
        self.failures, self.attempts = failures, 0

    def _open(self, request):
        self.attempts += 1
        if self.attempts <= self.failures:
            raise OSError("connection reset by peer")
        return super()._open(request)


def _pmids(start, count, step=1):
    return [str(start + i * step) for i in range(count)]


def _split_hits():
    """12,000 hits that the first split divides into two 6,000-hit ranges."""
    return _pmids(1_000_000, 6_000) + _pmids(600_000_000, 6_000)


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
    # Ranges are counted (retmax=0) before they are read; only the first reply,
    # which reported the 25,000 hits, carried a page that was not used.
    assert client.ids_returned == 25_000 + ESEARCH_MAX_RECORDS
    for request in client.requests:
        ranged = _RANGED.fullmatch(request["term"])
        if ranged and request["retmax"] != "0":
            low, high = int(ranged["low"]), int(ranged["high"])
            assert sum(low <= int(p) <= high for p in hits) <= ESEARCH_MAX_RECORDS


def test_search_fails_a_query_whose_pages_stop_before_the_reported_count():
    client = _ShortReads({"q": _pmids(30_000_000, 8_000)}, short=99, keep=100)

    with pytest.raises(
        PubMedError, match="returned 100 PMIDs for a query counted at 8,000 hits"
    ):
        client.search("q")
    assert client.reads == client.max_retries


def test_search_reads_again_after_a_short_reply():
    hits = _pmids(30_000_000, 8_000)
    client = _ShortReads({"q": hits}, short=1, keep=100)

    assert sorted(client.search("q")) == hits
    assert client.reads == 2


def test_search_refuses_a_split_whose_halves_do_not_add_up():
    client = FakeESearch({"big": _pmids(10_000_000, 25_000)}, ignore_ranges=True)

    with pytest.raises(PubMedError, match="do not add up"):
        client.search("big")
    assert len(client.requests) == 3


def test_search_stops_at_the_request_ceiling():
    client = FakeESearch({"big": _pmids(10_000_000, 25_000, step=7)}, max_requests=4)

    with pytest.raises(PubMedError, match="more than 4 HTTP requests"):
        client.search("big")
    assert len(client.requests) == 4


def test_the_request_ceiling_counts_transport_retries():
    hits = _pmids(30_000_000, 5)

    client = _TransportFailures({"q": hits}, failures=2, max_requests=1)
    with pytest.raises(PubMedError, match="more than 1 HTTP requests") as raised:
        client.search("q")
    assert client.attempts == 1
    assert isinstance(raised.value.__cause__, OSError)

    client = _TransportFailures({"q": hits}, failures=2, max_requests=3)
    assert sorted(client.search("q")) == hits
    assert client.attempts == 3


def test_search_retries_a_transient_esearch_error():
    class Flaky(FakeESearch):
        def _reply(self, params):
            if len(self.requests) <= 2:
                return json.dumps({"esearchresult": {"ERROR": "Search Backend failed"}})
            return super()._reply(params)

    hits = _pmids(30_000_000, 5)
    client = Flaky({"q": hits})

    assert sorted(client.search("q")) == hits
    assert len(client.requests) == 3


def test_search_raises_when_the_esearch_error_persists():
    client = FakeESearch({"q": _pmids(30_000_000, 5)}, failing_terms={"q"})

    with pytest.raises(PubMedError, match="Search Backend failed"):
        client.search("q")
    assert len(client.requests) == client.max_retries


def test_a_range_read_must_reach_the_count_its_split_measured():
    # The upper range reads as empty although its split counted 6,000 hits.
    client = _UpperRangeReadsShort({"big": _split_hits()}, short=99, keep=0)

    with pytest.raises(
        PubMedError, match="returned 0 PMIDs for a query counted at 6,000 hits"
    ):
        client.search("big")
    assert client.reads == client.max_retries


def test_a_range_read_that_comes_back_short_is_read_again():
    hits = _split_hits()
    client = _UpperRangeReadsShort({"big": hits}, short=1, keep=500)

    assert sorted(client.search("big"), key=int) == hits
    assert client.reads == 2


def test_a_repeated_read_keeps_the_count_measured_before_it():
    # 5,000 hits; the first read stops at 3,000 and every later reply says
    # 3,000, which must not become the count the read is held to.
    client = _CountDrops({"q": _pmids(30_000_000, 5_000)}, later=3_000, page_size=3_000)

    with pytest.raises(
        PubMedError, match="returned 3,000 PMIDs for a query counted at 5,000 hits"
    ):
        client.search("q")


def test_a_repeated_read_accepts_citations_withdrawn_within_the_tolerance(caplog):
    hits = _pmids(30_000_000, 5_000)
    client = _CountDrops({"q": hits}, later=4_995, page_size=3_000)
    caplog.set_level(logging.WARNING, logger="gene_literature.pubmed_client")

    found = client.search("q")

    assert sorted(found) == hits[:4_995]
    assert any(
        "5000 hits when the query started and returned 4995" in r.getMessage()
        for r in caplog.records
    )


def test_split_shortfalls_add_up_against_the_first_count():
    # Each split is within its tolerance of its parent, but together the
    # ranges fall 90 PMIDs short of the 30,000 the first reply reported.
    hits = _pmids(10_000_000, 25_000, step=7) + _pmids(900_000_000, 5_000)
    client = _Withdrawing({"big": list(hits)}, per_count=5)

    with pytest.raises(
        PubMedError, match="reported 30,000 hits for the query and returned 29,910"
    ):
        client.search("big")


def test_a_range_shortfall_within_the_tolerance_is_kept_and_logged(caplog):
    hits = _split_hits()
    client = _Withdrawing({"big": list(hits)}, per_count=5)
    caplog.set_level(logging.WARNING, logger="gene_literature.pubmed_client")

    found = client.search("big")

    assert len(found) == len(set(found)) == 11_990
    assert set(found) < set(hits)
    assert any(
        "12000 hits when the query started and returned 11990" in r.getMessage()
        for r in caplog.records
    )


class _RangeReadsDrop(FakeESearch):
    """Counts every range truthfully (``retmax=0``), but each read of the range
    starting at PMID 1 reports ``lower`` fewer hits and each read of a range
    starting above it ``upper`` fewer, as if citations were withdrawn between
    the count and the read. The reads are complete for the count they report."""

    def __init__(self, hits_by_term, *, lower=0, upper=0, **kw):
        super().__init__(hits_by_term, **kw)
        self.lower, self.upper = lower, upper

    def _visible(self, base, params, pmids):
        ranged = _RANGED.fullmatch(params["term"])
        if not ranged or params["retmax"] == "0":
            return pmids
        drop = self.lower if int(ranged["low"]) == 1 else self.upper
        return pmids[drop:]


class _UpperRangeReadsLowerPmids(FakeESearch):
    """Counts every range truthfully, but a read of a range starting above
    PMID 1 answers with the lower range's PMIDs: the right number of IDs, all
    of them already returned."""

    def _visible(self, base, params, pmids):
        ranged = _RANGED.fullmatch(params["term"])
        if not ranged or params["retmax"] == "0" or int(ranged["low"]) == 1:
            return pmids
        return [pmid for pmid in self.hits_by_term[base] if int(pmid) < 500_000_000]


def test_a_read_short_of_its_own_reply_by_less_than_the_tolerance_is_read_again():
    # The reply reports 5,000 hits and the read stops at 4,995: inside the
    # tolerance of the count measured before it, but not every PMID the reply
    # reported, so it is not accepted as citations withdrawn.
    hits = _pmids(30_000_000, 5_000)
    client = _ShortReads({"q": hits}, short=1, keep=4_995)

    assert sorted(client.search("q")) == hits
    assert client.reads == 2


def test_a_range_read_may_fall_short_by_the_tolerance_and_no_more():
    tolerance = pubmed_client.HIT_COUNT_TOLERANCE
    assert tolerance == 10
    at_tolerance = _RangeReadsDrop({"big": _split_hits()}, upper=tolerance)

    assert len(at_tolerance.search("big")) == 12_000 - tolerance

    past_tolerance = _RangeReadsDrop({"big": _split_hits()}, upper=tolerance + 1)
    with pytest.raises(
        PubMedError, match="returned 5,989 PMIDs for a query counted at 6,000 hits"
    ):
        past_tolerance.search("big")


def test_the_whole_query_may_fall_short_by_one_tolerance_not_one_per_range():
    # Each range read is within the tolerance of its own count; the query is
    # held to a single tolerance against the count of its first reply.
    one_past = _RangeReadsDrop({"big": _split_hits()}, lower=1, upper=10)
    with pytest.raises(
        PubMedError,
        match="reported 12,000 hits for the query and returned 11,989 PMIDs, "
        "more than 10 short",
    ):
        one_past.search("big")

    each_at_tolerance = _RangeReadsDrop({"big": _split_hits()}, lower=10, upper=10)
    with pytest.raises(PubMedError, match="returned 11,980 PMIDs, more than 10 short"):
        each_at_tolerance.search("big")


def test_pmids_repeated_across_ranges_count_once_toward_the_query():
    # Both range reads hold the 6,000 IDs their counts promised, but they are
    # the same 6,000 PMIDs, so the query is 6,000 short.
    client = _UpperRangeReadsLowerPmids({"big": _split_hits()})

    with pytest.raises(
        PubMedError, match="reported 12,000 hits for the query and returned 6,000"
    ):
        client.search("big")


def test_rank_puts_query_support_first_then_oldest_pmid():
    ranked = rank_discovered_pmids(
        {"31000000": 1, "10000000": 1, "9999999": 1, "20000000": 3, "8000000": 2}
    )
    # A string sort would put "10000000" first and "9999999" after "8000000".
    assert ranked == ["20000000", "8000000", "9999999", "10000000", "31000000"]


def _settings(cap, *, pubmind=False, pubmed=True):
    return SimpleNamespace(
        ncbi_email="test@example.org",
        max_papers_per_source=cap,
        use_pubmind=pubmind,
        use_pubmed=pubmed,
        use_europepmc=False,
        pubmind_only=False,
    )


def _wire(
    monkeypatch,
    hits_by_query_index,
    pubmind_pmids=(),
    *,
    failing=(),
    pubmind_error=None,
    client=FakeESearch,
):
    queries = build_gene_keyword_queries("KCNH2")
    hits = {query: [] for query in queries}
    for index, pmids in hits_by_query_index.items():
        hits[queries[index]] = list(pmids)
    failing_terms = {queries[index] for index in failing}
    monkeypatch.setattr(
        discovery,
        "PubMedClient",
        lambda **kwargs: client(hits, failing_terms=failing_terms, **kwargs),
    )

    class FakePubMind:
        def __init__(self, email):
            self.last_error = None

        def fetch_pmids_for_gene(self, gene_symbol, max_results=None):
            assert max_results is None, "PubMind must be read in full"
            self.last_error = pubmind_error
            return [] if pubmind_error else list(pubmind_pmids)

        def save_pmids_to_file(self, pmids, output_file):
            pass

    monkeypatch.setattr(discovery, "PubMindFetcher", FakePubMind)
    return queries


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
    assert (result.queries_total, result.failed_queries) == (5, [])
    # Matched by two queries first, oldest first within each group.
    assert result.combined_pmids[0] == base[0]
    assert result.combined_pmids[900] == base[900]
    assert combined_file.read_text().split() == result.combined_pmids
    assert not stale.exists()


def test_a_query_read_short_of_its_count_is_a_failed_query(monkeypatch):
    base = _pmids(20_000_000, 12_000)
    queries = build_gene_keyword_queries("KCNH2")

    class ShortRangeReads(FakeESearch):
        # Range reads of the gene-only query report 100 hits each, no ERROR.
        def _visible(self, base_term, params, pmids):
            ranged = _RANGED.fullmatch(params["term"])
            if base_term == queries[0] and ranged and params["retmax"] != "0":
                return pmids[:100]
            return pmids

    _wire(monkeypatch, {0: base, 1: base[:900]}, client=ShortRangeReads)

    result = discover_pmids_for_gene("KCNH2", settings=_settings(20_000))

    assert sorted(result.combined_pmids) == base[:900]
    assert result.queries_total == 5
    assert [failure["query"] for failure in result.failed_queries] == [queries[0]]
    failure = result.failed_queries[0]
    assert failure["source"] == "PubMed"
    assert "returned 100 PMIDs for a query counted at" in failure["error"]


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


def test_a_failed_query_is_recorded_and_the_others_are_kept(monkeypatch):
    base = _pmids(20_000_000, 50)
    queries = _wire(monkeypatch, {0: base, 1: base[:10]}, failing=(1,))

    result = discover_pmids_for_gene("KCNH2", settings=_settings(10_000))

    assert sorted(result.combined_pmids) == base
    assert result.queries_total == 5
    assert result.failed_queries == [
        {
            "source": "PubMed",
            "query": queries[1],
            "error": "PubMed ESearch error: Search Backend failed",
        }
    ]


def test_discovery_fails_when_every_pubmed_query_fails(monkeypatch):
    _wire(monkeypatch, {0: _pmids(20_000_000, 50)}, failing=range(5))

    with pytest.raises(DiscoveryError, match="Every PubMed query for KCNH2 failed"):
        discover_pmids_for_gene("KCNH2", settings=_settings(10_000, pubmind=True))


def test_a_pubmind_failure_is_fatal_only_when_pubmind_is_the_only_source(
    monkeypatch,
):
    _wire(monkeypatch, {0: _pmids(20_000_000, 50)}, pubmind_error="503 after 4")

    result = discover_pmids_for_gene("KCNH2", settings=_settings(10_000, pubmind=True))
    assert len(result.combined_pmids) == 50
    assert result.failed_queries == [
        {"source": "PubMind", "query": "KCNH2", "error": "503 after 4"}
    ]

    with pytest.raises(DiscoveryError, match="Every discovery query for KCNH2"):
        discover_pmids_for_gene(
            "KCNH2", settings=_settings(10_000, pubmind=True, pubmed=False)
        )


def test_fetch_pmids_counts_and_names_failed_queries(tmp_path, monkeypatch, caplog):
    failed = [{"source": "PubMed", "query": "(KCNH2) AND (x)", "error": "boom"}]
    monkeypatch.setattr(
        "config.settings.get_settings", lambda: SimpleNamespace(ncbi_email="t@x.org")
    )
    monkeypatch.setattr(
        discovery,
        "discover_pmids_for_gene",
        lambda **kwargs: PMIDDiscoveryResult(
            pubmind_pmids=[],
            pubmed_pmids=["1", "2"],
            europepmc_pmids=[],
            combined_pmids=["1", "2"],
            queries_total=6,
            failed_queries=failed,
        ),
    )
    caplog.set_level(logging.WARNING, logger="pipeline.steps")

    result = fetch_pmids("KCNH2", "t@x.org", tmp_path)

    assert result.success is True
    assert (result.stats["queries_total"], result.stats["queries_failed"]) == (6, 1)
    assert result.data["failed_queries"] == failed
    warnings = [
        r.getMessage() for r in caplog.records if "incomplete" in r.getMessage()
    ]
    assert len(warnings) == 1 and "1 of 6 queries failed" in warnings[0]
    assert "boom" in warnings[0]


def test_fetch_pmids_fails_when_discovery_cannot_proceed(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "config.settings.get_settings", lambda: SimpleNamespace(ncbi_email="t@x.org")
    )

    def outage(**kwargs):
        raise DiscoveryError("Every PubMed query for KCNH2 failed (5)")

    monkeypatch.setattr(discovery, "discover_pmids_for_gene", outage)

    result = fetch_pmids("KCNH2", "t@x.org", tmp_path)

    assert result.success is False
    assert "Every PubMed query" in result.error
