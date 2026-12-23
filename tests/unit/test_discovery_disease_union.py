"""Discovery's disease scope and the synonym check behind its open queries.

The union scope runs the restrict scope's queries as a first tier and adds a
second tier: with disease terms, the four keyword lanes without the clause,
naming only the synonyms ``check_aliases_for_open_search`` keeps (at least 1%
of their PubMed records also name the gene symbol); without disease terms,
the queries name the kept synonyms first and the dropped ones in a second
tier of their own. Under the PMID cap every first-tier PMID (PubMind and
Europe PMC included) ranks ahead of every second-tier PMID, so the union
keeps every PMID the restrict scope keeps, at any cap. A count that fails
after its retries leaves its synonym undecided, and an undecided synonym is
searched as the restrict scope searches it. Synonyms the user named are not
checked. The restrict scope runs the earlier queries and sends no count.
Offline: fake PubMed clients answer every request.
"""

from __future__ import annotations

import ast
import json
import logging
import random
from pathlib import Path
from types import SimpleNamespace

import pytest

import gene_literature.discovery as discovery
import gene_literature.synonym_finder as synonym_finder
from gene_literature.discovery import (
    PMIDDiscoveryResult,
    build_discovery_queries,
    build_discovery_query_tiers,
    build_gene_keyword_queries,
    discover_pmids_for_gene,
    open_search_synonyms,
    rank_discovered_pmids,
)
from gene_literature.synonym_finder import (
    MIN_ALIAS_SYMBOL_SHARE,
    AliasCheck,
    SynonymFinder,
    SynonymFinderError,
    check_aliases_for_open_search,
)
from pipeline.steps import fetch_pmids

GENE = "SCN5A"
DISEASE_TERMS = ["Brugada syndrome", "long QT syndrome"]


@pytest.fixture(autouse=True)
def _no_backoff(monkeypatch):
    monkeypatch.setattr(synonym_finder.time, "sleep", lambda seconds: None)


def _alias(term: str) -> str:
    return f'"{term}"[Title/Abstract]'


def _with_symbol(term: str, gene: str = GENE) -> str:
    return f"({_alias(term)}) AND ({_alias(gene)})"


# Nav1.5: 300 of 1,033 records name SCN5A; IVF: 18 of 34,973; LQT9: no record;
# SCN5A itself: 2,426 records.
COUNTS = {
    _alias("Nav1.5"): 1_033,
    _with_symbol("Nav1.5"): 300,
    _alias("IVF"): 34_973,
    _with_symbol("IVF"): 18,
    _alias("LQT9"): 0,
    _alias(GENE): 2_426,
}


class _Counter:
    """A ``count`` callable answering from ``COUNTS``; ``failing`` raises."""

    def __init__(self, counts=COUNTS, failing=()):
        self.counts = dict(counts)
        self.failing = set(failing)
        self.terms: list[str] = []

    def __call__(self, term: str) -> int:
        self.terms.append(term)
        if term in self.failing:
            raise SynonymFinderError("Request failed after 3 attempts")
        return self.counts[term]


# ---------------------------------------------------------------------------
# check_aliases_for_open_search
# ---------------------------------------------------------------------------
def test_the_check_keeps_a_synonym_named_with_the_symbol_and_drops_the_rest():
    count = _Counter()

    checks = check_aliases_for_open_search(GENE, ["Nav1.5", "IVF"], count)

    assert [(c.alias, c.keep) for c in checks] == [("Nav1.5", True), ("IVF", False)]
    assert (checks[0].records, checks[0].with_symbol) == (1_033, 300)
    assert (checks[1].records, checks[1].with_symbol) == (34_973, 18)
    assert "18 of 34,973 records also name SCN5A" in checks[1].reason
    assert "below 1%" in checks[1].reason
    assert all(c.error is None for c in checks)
    # A synonym was dropped, so the symbol's records are counted once.
    assert [c.symbol_records for c in checks] == [2_426, 2_426]
    assert count.terms == [
        _alias("Nav1.5"),
        _with_symbol("Nav1.5"),
        _alias("IVF"),
        _with_symbol("IVF"),
        _alias(GENE),
    ]


def test_a_synonym_at_the_threshold_is_kept():
    assert MIN_ALIAS_SYMBOL_SHARE == 0.01
    count = _Counter({_alias("X1"): 1_000, _with_symbol("X1"): 10})
    assert check_aliases_for_open_search(GENE, ["X1"], count)[0].keep is True

    counts = {_alias("X1"): 1_000, _with_symbol("X1"): 9, _alias(GENE): 2_426}
    assert (
        check_aliases_for_open_search(GENE, ["X1"], _Counter(counts))[0].keep is False
    )

    lenient = check_aliases_for_open_search(
        GENE, ["X1"], _Counter(counts), min_symbol_share=0.005
    )
    assert lenient[0].keep is True


def test_the_symbol_is_counted_only_when_a_synonym_is_dropped():
    count = _Counter()

    checks = check_aliases_for_open_search(GENE, ["Nav1.5", "LQT9"], count)

    assert [c.keep for c in checks] == [True, True]
    assert all(c.symbol_records is None for c in checks)
    assert _alias(GENE) not in count.terms


def test_a_failed_symbol_count_leaves_the_decisions_alone():
    count = _Counter(failing={_alias(GENE)})

    checks = check_aliases_for_open_search(GENE, ["Nav1.5", "IVF"], count)

    assert [c.keep for c in checks] == [True, False]
    assert all(c.error is None and c.symbol_records is None for c in checks)


def test_a_synonym_no_record_names_is_kept_without_a_second_count():
    count = _Counter()

    [check] = check_aliases_for_open_search(GENE, ["LQT9"], count)

    assert check.keep is True
    assert (check.records, check.with_symbol) == (0, None)
    assert count.terms == [_alias("LQT9")]


def test_a_blank_synonym_is_kept_without_a_count():
    count = _Counter()

    checks = check_aliases_for_open_search(GENE, ["  ", "Nav1.5"], count)

    assert [(c.alias, c.keep) for c in checks] == [("  ", True), ("Nav1.5", True)]
    assert checks[0].error is None and checks[1].with_symbol == 300
    assert count.terms == [_alias("Nav1.5"), _with_symbol("Nav1.5")]


def test_a_failed_count_leaves_that_synonym_and_every_later_one_undecided():
    count = _Counter(failing={_with_symbol("IVF")})

    checks = check_aliases_for_open_search(GENE, ["Nav1.5", "IVF", "LQT9"], count)

    assert [c.keep for c in checks] == [True, None, None]
    assert checks[0].error is None
    assert checks[1].records == 34_973 and checks[1].with_symbol is None
    assert "Request failed after 3 attempts" in checks[1].error
    assert checks[2].error == checks[1].error
    assert checks[2].reason.startswith("not checked")
    # The outage is not retried for the synonyms after it, nor is the symbol
    # counted.
    assert _alias("LQT9") not in count.terms
    assert _alias(GENE) not in count.terms


# ---------------------------------------------------------------------------
# SynonymFinder.count_pubmed_records
# ---------------------------------------------------------------------------
class _Reply:
    def __init__(self, payload):
        self.payload = payload

    def json(self):
        if isinstance(self.payload, Exception):
            raise self.payload
        return self.payload


def _finder(*payloads):
    """A finder whose requests get ``payloads`` in turn (the last one repeats)."""
    finder = SynonymFinder(email="t@example.org", api_key="k")
    finder.requests = []

    def fake_request(url, params):
        finder.requests.append((url, params))
        return _Reply(payloads[min(len(finder.requests), len(payloads)) - 1])

    finder._request = fake_request  # type: ignore[method-assign]
    return finder


def test_count_pubmed_records_sends_one_count_only_esearch():
    finder = _finder({"esearchresult": {"count": "1033", "idlist": []}})

    assert finder.count_pubmed_records(_alias("Nav1.5")) == 1_033
    [(url, params)] = finder.requests
    assert url.endswith("/esearch.fcgi")
    assert params["db"] == "pubmed" and params["retmax"] == 0
    assert params["term"] == _alias("Nav1.5")


@pytest.mark.parametrize(
    "first_reply",
    [
        {"esearchresult": {"ERROR": "Search Backend failed: transient"}},
        ValueError("Invalid control character"),
    ],
)
def test_count_pubmed_records_asks_again_after_an_error_reply(monkeypatch, first_reply):
    slept: list[float] = []
    monkeypatch.setattr(synonym_finder.time, "sleep", slept.append)
    finder = _finder(first_reply, {"esearchresult": {"count": "34973"}})

    assert finder.count_pubmed_records(_alias("IVF")) == 34_973
    assert len(finder.requests) == 2
    assert slept == [1]


@pytest.mark.parametrize(
    "payload,message,requests",
    [
        ({"esearchresult": {"ERROR": "Search Backend failed"}}, "Backend failed", 3),
        (ValueError("Expecting value"), "not JSON", 3),
        ({"esearchresult": {}}, "no usable count", 1),
        ({"esearchresult": {"count": "many"}}, "no usable count", 1),
    ],
)
def test_count_pubmed_records_raises_on_an_unusable_reply(payload, message, requests):
    finder = _finder(payload)

    with pytest.raises(SynonymFinderError, match=message):
        finder.count_pubmed_records(_alias("Nav1.5"))
    assert len(finder.requests) == requests


class _HTTPReply:
    status_code = 200

    def __init__(self, payload):
        self.payload = payload

    def raise_for_status(self):
        return None

    def json(self):
        return self.payload


def test_one_transient_error_reply_leaves_no_synonym_unchecked():
    finder = SynonymFinder(email="t@example.org", api_key=None)
    terms: list[str] = []
    counts = {**COUNTS, _alias("HB1"): 454, _with_symbol("HB1"): 1}

    def fake_get(url, params=None, timeout=None):
        terms.append(params["term"])
        if len(terms) == 1:
            return _HTTPReply({"esearchresult": {"ERROR": "Search Backend failed"}})
        return _HTTPReply({"esearchresult": {"count": str(counts[params["term"]])}})

    finder.session.get = fake_get  # type: ignore[method-assign]

    checks = check_aliases_for_open_search(
        GENE, ["IVF", "HB1", "Nav1.5"], finder.count_pubmed_records
    )

    assert [(c.alias, c.keep) for c in checks] == [
        ("IVF", False),
        ("HB1", False),
        ("Nav1.5", True),
    ]
    assert all(c.error is None for c in checks)
    assert terms[:2] == [_alias("IVF"), _alias("IVF")]


# ---------------------------------------------------------------------------
# rank_discovered_pmids
# ---------------------------------------------------------------------------
def test_second_tier_pmids_rank_after_every_first_tier_pmid():
    first = {"30000000": 1, "20000000": 3}
    second = {"10000000": 4, "40000000": 2, "30000000": 4}

    assert rank_discovered_pmids(first, second) == [
        "20000000",
        "30000000",
        "10000000",
        "40000000",
    ]
    # A first-tier PMID ranks by its first-tier count alone.
    assert rank_discovered_pmids(first, second)[:2] == rank_discovered_pmids(first)


# ---------------------------------------------------------------------------
# build_discovery_query_tiers / build_discovery_queries / open_search_synonyms
# ---------------------------------------------------------------------------
def test_gene_keyword_queries_can_leave_out_the_gene_only_query():
    five = build_gene_keyword_queries(GENE, ["Nav1.5"])
    four = build_gene_keyword_queries(GENE, ["Nav1.5"], include_gene_only=False)

    assert len(five) == 5 and four == five[1:]


def test_union_ranks_the_restricted_queries_first_and_the_open_lanes_second():
    first, second = build_discovery_query_tiers(
        GENE,
        ["Nav1.5", "IVF"],
        disease_terms=DISEASE_TERMS,
        scope="union",
        open_synonyms=["Nav1.5"],
    )

    restricted = build_gene_keyword_queries(
        GENE, ["Nav1.5", "IVF"], disease_terms=DISEASE_TERMS
    )
    open_lanes = build_gene_keyword_queries(GENE, ["Nav1.5"], include_gene_only=False)
    assert (first, second) == (restricted, open_lanes)
    assert all('"IVF"' in q and "Brugada" in q for q in first)
    assert all('"IVF"' not in q and "Brugada" not in q for q in second)
    # The gene query without a keyword clause stays disease-restricted.
    assert f"({_alias(GENE)} OR {_alias('Nav1.5')})" not in first + second
    assert build_discovery_queries(
        GENE,
        ["Nav1.5", "IVF"],
        disease_terms=DISEASE_TERMS,
        scope="union",
        open_synonyms=["Nav1.5"],
    ) == (restricted + open_lanes)


def test_union_open_synonyms_default_to_every_synonym():
    queries = build_discovery_queries(
        GENE, ["Nav1.5", "IVF"], disease_terms=DISEASE_TERMS, scope="union"
    )

    assert queries[5:] == build_gene_keyword_queries(
        GENE, ["Nav1.5", "IVF"], include_gene_only=False
    )


def test_union_without_disease_terms_searches_dropped_synonyms_in_a_second_tier():
    first, second = build_discovery_query_tiers(
        GENE, ["Nav1.5", "IVF", "HB1"], scope="union", open_synonyms=["Nav1.5"]
    )

    assert first == build_gene_keyword_queries(GENE, ["Nav1.5"])
    # The second tier names only the dropped synonyms, not the symbol.
    assert second == [
        query.replace(
            f"{_alias(GENE)} OR {_alias('Nav1.5')}",
            f"{_alias('IVF')} OR {_alias('HB1')}",
        )
        for query in first
    ]
    assert all(_alias(GENE) not in q for q in second)


def test_union_without_disease_terms_and_every_synonym_open_is_the_restrict_scope():
    restrict = build_discovery_query_tiers(GENE, ["Nav1.5", "IVF"], scope="restrict")

    assert restrict == (build_gene_keyword_queries(GENE, ["Nav1.5", "IVF"]), [])
    assert (
        build_discovery_query_tiers(GENE, ["Nav1.5", "IVF"], scope="union") == restrict
    )
    assert (
        build_discovery_query_tiers(
            GENE, ["Nav1.5", "IVF"], scope="union", open_synonyms=["IVF", "Nav1.5"]
        )[1]
        == []
    )


@pytest.mark.parametrize("terms", [DISEASE_TERMS, None])
def test_restrict_runs_the_earlier_five_queries(terms):
    queries = build_discovery_queries(
        GENE,
        ["Nav1.5", "IVF"],
        disease_terms=terms,
        scope="restrict",
        open_synonyms=["Nav1.5"],
    )

    assert queries == build_gene_keyword_queries(
        GENE, ["Nav1.5", "IVF"], disease_terms=terms
    )


def test_an_unknown_scope_is_refused():
    with pytest.raises(ValueError, match="disease scope"):
        build_discovery_queries(GENE, scope="both")


def test_an_undecided_synonym_is_searched_as_the_restrict_scope_searches_it():
    checks = [
        AliasCheck(alias="Nav1.5", keep=True, reason="kept"),
        AliasCheck(alias="IVF", keep=False, reason="dropped"),
        AliasCheck(alias="hERG", keep=None, reason="not checked", error="down"),
    ]

    # With disease terms the restricted queries already name it.
    assert open_search_synonyms(checks, disease_clause=True) == ["Nav1.5"]
    # Without them it is named in the first tier, as restrict names it.
    assert open_search_synonyms(checks, disease_clause=False) == ["Nav1.5", "hERG"]


# ---------------------------------------------------------------------------
# discover_pmids_for_gene
# ---------------------------------------------------------------------------
class _FakeClient:
    """``PubMedClient.search`` answering from a query -> PMIDs map."""

    def __init__(self, hits):
        self.hits = hits
        self.queries: list[str] = []

    def search(self, query):
        self.queries.append(query)
        return list(self.hits.get(query, []))


def _settings(cap=10_000, **extra):
    values = dict(
        ncbi_email="test@example.org",
        max_papers_per_source=cap,
        use_pubmind=False,
        use_pubmed=True,
        use_europepmc=False,
        pubmind_only=False,
    )
    values.update(extra)
    return SimpleNamespace(**values)


def _wire(monkeypatch, hits, counter, pubmind=()):
    client = _FakeClient(hits)
    monkeypatch.setattr(discovery, "PubMedClient", lambda **kwargs: client)
    finders = []

    class FakeFinder:
        def __init__(self, **kwargs):
            finders.append(kwargs)

        def count_pubmed_records(self, term):
            return counter(term)

    class FakePubMind:
        last_error = None

        def __init__(self, **kwargs):
            pass

        def fetch_pmids_for_gene(self, gene_symbol):
            return list(pubmind)

        def save_pmids_to_file(self, pmids, output_file):
            pass

    monkeypatch.setattr(discovery, "SynonymFinder", FakeFinder)
    monkeypatch.setattr(discovery, "PubMindFetcher", FakePubMind)
    return client, finders


def test_union_discovery_checks_synonyms_and_searches_the_open_lanes(
    tmp_path, monkeypatch
):
    restricted = build_gene_keyword_queries(
        GENE, ["Nav1.5", "IVF"], disease_terms=DISEASE_TERMS
    )
    open_lanes = build_gene_keyword_queries(GENE, ["Nav1.5"], include_gene_only=False)
    hits = {restricted[1]: ["15000000"], open_lanes[0]: ["15000000", "20000000"]}
    client, finders = _wire(monkeypatch, hits, _Counter())
    combined = tmp_path / "SCN5A_pmids.txt"

    # Settings without the scope field fall back to the union default.
    result = discover_pmids_for_gene(
        GENE,
        settings=_settings(),
        synonyms=["Nav1.5", "IVF"],
        disease_terms=DISEASE_TERMS,
        combined_output=combined,
    )

    assert client.queries == restricted + open_lanes
    assert len(finders) == 1
    assert result.disease_scope == "union"
    assert result.open_synonyms == ["Nav1.5"]
    assert [(c["alias"], c["keep"]) for c in result.alias_checks] == [
        ("Nav1.5", True),
        ("IVF", False),
    ]
    assert result.combined_pmids == ["15000000", "20000000"]
    assert result.second_tier_pmids == ["20000000"]
    assert result.queries_total == 9 and result.failed_queries == []
    saved = json.loads((tmp_path / "SCN5A_pmids_alias_checks.json").read_text())
    assert saved["open_synonyms"] == ["Nav1.5"]
    assert saved["disease_scope"] == "union" and saved["disease_clause"] is True
    assert [c["alias"] for c in saved["checks"]] == ["Nav1.5", "IVF"]


def test_under_the_cap_a_paper_naming_a_disease_term_outranks_an_older_one(
    monkeypatch,
):
    restricted = build_gene_keyword_queries(GENE, disease_terms=DISEASE_TERMS)
    open_lanes = build_gene_keyword_queries(GENE, include_gene_only=False)
    # 30000000 names a disease term (restricted lane and its open twin);
    # 10000000 is older but only an open lane returns it.
    hits = {
        restricted[1]: ["30000000"],
        open_lanes[0]: ["30000000", "10000000"],
    }
    _wire(monkeypatch, hits, _Counter())

    result = discover_pmids_for_gene(
        GENE,
        max_results=1,
        settings=_settings(discovery_disease_scope="union"),
        disease_terms=DISEASE_TERMS,
    )

    assert result.combined_pmids == ["30000000"]
    assert result.removed_by_cap == ["10000000"]


def test_under_the_cap_more_keyword_lanes_do_not_outrank_pubmind(monkeypatch):
    restricted = build_gene_keyword_queries(GENE, disease_terms=DISEASE_TERMS)
    open_lanes = build_gene_keyword_queries(GENE, include_gene_only=False)
    # Both name a disease term. 10000000: the gene query, two keyword lanes
    # and PubMind (4 in the restrict scope); 20000000: the gene query and
    # three keyword lanes (also 4). Counting each open twin again would put
    # 20000000 (7) ahead of 10000000 (6), which the restrict scope keeps.
    hits = {restricted[0]: ["10000000", "20000000"]}
    for lane in (1, 2):
        hits[restricted[lane]] = ["10000000", "20000000"]
        hits[open_lanes[lane - 1]] = ["10000000", "20000000"]
    hits[restricted[3]] = ["20000000"]
    hits[open_lanes[2]] = ["20000000"]
    kept = {}
    for scope in ("restrict", "union"):
        _wire(monkeypatch, hits, _Counter(), pubmind=["10000000"])
        kept[scope] = discover_pmids_for_gene(
            GENE,
            max_results=1,
            settings=_settings(use_pubmind=True, discovery_disease_scope=scope),
            disease_terms=DISEASE_TERMS,
        ).combined_pmids

    assert kept == {"restrict": ["10000000"], "union": ["10000000"]}


def test_under_the_cap_a_pubmind_paper_outranks_an_older_open_lane_paper(
    monkeypatch,
):
    open_lanes = build_gene_keyword_queries(GENE, include_gene_only=False)
    # 20000000: PubMind only (no disease term); 10000000: older, one open lane.
    _wire(
        monkeypatch,
        {open_lanes[2]: ["10000000"]},
        _Counter(),
        pubmind=["20000000"],
    )

    result = discover_pmids_for_gene(
        GENE,
        max_results=1,
        settings=_settings(use_pubmind=True, discovery_disease_scope="union"),
        disease_terms=DISEASE_TERMS,
    )

    assert result.combined_pmids == ["20000000"]
    assert result.removed_by_cap == ["10000000"]


@pytest.mark.parametrize("seed", range(5))
def test_the_union_keeps_every_pmid_the_restrict_scope_keeps_under_any_cap(
    monkeypatch, seed
):
    rng = random.Random(seed)
    synonyms = ["Nav1.5", "IVF"]
    restricted = build_gene_keyword_queries(GENE, synonyms, disease_terms=DISEASE_TERMS)
    open_lanes = build_gene_keyword_queries(GENE, ["Nav1.5"], include_gene_only=False)
    pool = [str(10_000_000 + rng.randrange(30_000_000)) for _ in range(60)]
    hits = {query: rng.sample(pool, rng.randrange(1, 25)) for query in restricted}
    hits.update({query: rng.sample(pool, rng.randrange(1, 40)) for query in open_lanes})
    pubmind = rng.sample(pool, 10)

    def ranked(scope):
        _wire(monkeypatch, hits, _Counter(), pubmind=pubmind)
        result = discover_pmids_for_gene(
            GENE,
            max_results=1_000,
            settings=_settings(use_pubmind=True, discovery_disease_scope=scope),
            synonyms=synonyms,
            disease_terms=DISEASE_TERMS,
        )
        return result.combined_pmids

    restrict, union = ranked("restrict"), ranked("union")
    assert len(union) > len(restrict)
    for cap in range(1, len(union) + 1):
        assert set(restrict[:cap]) <= set(union[:cap])


def test_restrict_discovery_runs_the_earlier_queries_and_counts_nothing(
    tmp_path, monkeypatch
):
    restricted = build_gene_keyword_queries(
        GENE, ["Nav1.5", "IVF"], disease_terms=DISEASE_TERMS
    )
    client, finders = _wire(monkeypatch, {restricted[0]: ["15000000"]}, _Counter())
    stale = tmp_path / "SCN5A_pmids_alias_checks.json"
    stale.write_text("{}", encoding="utf-8")

    result = discover_pmids_for_gene(
        GENE,
        settings=_settings(discovery_disease_scope="restrict"),
        synonyms=["Nav1.5", "IVF"],
        disease_terms=DISEASE_TERMS,
        combined_output=tmp_path / "SCN5A_pmids.txt",
    )

    assert client.queries == restricted
    assert finders == []
    assert result.disease_scope == "restrict"
    assert (result.alias_checks, result.open_synonyms) == ([], [])
    assert result.second_tier_pmids == []
    assert result.combined_pmids == ["15000000"]
    assert not stale.exists()


def test_with_disease_terms_an_unchecked_synonym_stays_out_of_the_open_lanes(
    monkeypatch, caplog
):
    counter = _Counter(failing={_alias("IVF")})
    client, _ = _wire(monkeypatch, {}, counter)
    caplog.set_level(logging.WARNING, logger="gene_literature.discovery")

    result = discover_pmids_for_gene(
        GENE,
        settings=_settings(discovery_disease_scope="union"),
        synonyms=["IVF", "Nav1.5"],
        disease_terms=DISEASE_TERMS,
    )

    assert result.open_synonyms == []
    assert all(c["keep"] is None and c["error"] for c in result.alias_checks)
    assert counter.terms == [_alias("IVF")]
    # The restricted queries name both synonyms; the open lanes the symbol.
    assert client.queries == build_gene_keyword_queries(
        GENE, ["IVF", "Nav1.5"], disease_terms=DISEASE_TERMS
    ) + build_gene_keyword_queries(GENE, include_gene_only=False)
    assert result.failed_queries == [] and result.queries_total == 9
    assert any("synonym checks failed" in r.getMessage() for r in caplog.records)


def test_without_disease_terms_an_unchecked_synonym_is_searched_like_restrict(
    monkeypatch,
):
    client, _ = _wire(monkeypatch, {}, _Counter(failing={_alias("IVF")}))

    result = discover_pmids_for_gene(
        GENE,
        settings=_settings(discovery_disease_scope="union"),
        synonyms=["IVF", "Nav1.5"],
    )

    assert result.open_synonyms == ["IVF", "Nav1.5"]
    assert client.queries == build_gene_keyword_queries(GENE, ["IVF", "Nav1.5"])


def test_without_disease_terms_a_dropped_synonym_is_searched_and_ranked_last(
    tmp_path, monkeypatch
):
    first = build_gene_keyword_queries(GENE, ["Nav1.5"])
    ivf_only = build_gene_keyword_queries("IVF")
    # 10000000 is older and returned by more queries, but only IVF names it.
    hits = {
        first[0]: ["30000000"],
        ivf_only[0]: ["10000000"],
        ivf_only[1]: ["10000000"],
    }
    client, _ = _wire(monkeypatch, hits, _Counter())

    result = discover_pmids_for_gene(
        GENE,
        max_results=1,
        settings=_settings(discovery_disease_scope="union"),
        synonyms=["Nav1.5", "IVF"],
        combined_output=tmp_path / "SCN5A_pmids.txt",
    )

    assert client.queries == first + ivf_only
    assert result.open_synonyms == ["Nav1.5"]
    assert result.combined_pmids == ["30000000"]
    assert result.removed_by_cap == ["10000000"]
    assert result.second_tier_pmids == ["10000000"]
    saved = json.loads((tmp_path / "SCN5A_pmids_alias_checks.json").read_text())
    assert saved["disease_clause"] is False


def test_a_synonym_the_user_named_is_kept_without_a_count(monkeypatch):
    counter = _Counter()
    client, _ = _wire(monkeypatch, {}, counter)

    result = discover_pmids_for_gene(
        GENE,
        settings=_settings(discovery_disease_scope="union"),
        synonyms=["IVF", "Nav1.5"],
        user_synonyms=["ivf"],
        disease_terms=DISEASE_TERMS,
    )

    assert counter.terms == [_alias("Nav1.5"), _with_symbol("Nav1.5")]
    assert [(c["alias"], c["keep"], c["reason"]) for c in result.alias_checks] == [
        ("IVF", True, discovery.USER_SYNONYM_REASON),
        ("Nav1.5", True, result.alias_checks[1]["reason"]),
    ]
    assert result.open_synonyms == ["IVF", "Nav1.5"]
    assert client.queries[5:] == build_gene_keyword_queries(
        GENE, ["IVF", "Nav1.5"], include_gene_only=False
    )


def test_a_dropped_synonym_with_more_records_than_the_symbol_is_warned_about(
    monkeypatch, caplog
):
    gene = "STING1"
    counts = {
        _alias("STING"): 15_302,
        _with_symbol("STING", gene): 118,
        _alias("HB1"): 120,
        _with_symbol("HB1", gene): 0,
        _alias(gene): 274,
    }
    _wire(monkeypatch, {}, _Counter(counts))
    caplog.set_level(logging.INFO, logger="gene_literature.discovery")

    result = discover_pmids_for_gene(
        gene,
        settings=_settings(discovery_disease_scope="union"),
        synonyms=["STING", "HB1"],
    )

    assert [c["keep"] for c in result.alias_checks] == [False, False]
    warnings = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warnings) == 1
    assert "STING was dropped although 15302 PubMed records name it" in warnings[0]
    assert "--synonym" in warnings[0]
    # Without disease terms the dropped synonyms are still searched, last.
    assert result.open_synonyms == []


def test_an_unknown_configured_scope_stops_discovery(monkeypatch):
    _wire(monkeypatch, {}, _Counter())

    with pytest.raises(ValueError, match="DISCOVERY_DISEASE_SCOPE"):
        discover_pmids_for_gene(
            GENE, settings=_settings(discovery_disease_scope="everything")
        )


def test_fetch_pmids_reports_the_scope_and_the_synonym_checks(tmp_path, monkeypatch):
    checks = [
        {"alias": "Nav1.5", "keep": True, "error": None},
        {"alias": "IVF", "keep": False, "error": None},
        {"alias": "HB1", "keep": None, "error": "SynonymFinderError: down"},
    ]
    calls = []
    monkeypatch.setattr(
        "config.settings.get_settings", lambda: SimpleNamespace(ncbi_email="t@x.org")
    )

    def fake_discovery(**kwargs):
        calls.append(kwargs)
        return PMIDDiscoveryResult(
            pubmind_pmids=[],
            pubmed_pmids=["1", "2", "3"],
            europepmc_pmids=[],
            combined_pmids=["1", "2"],
            removed_by_cap=["3"],
            queries_total=9,
            disease_scope="union",
            alias_checks=checks,
            open_synonyms=["Nav1.5"],
            second_tier_pmids=["2", "3"],
        )

    monkeypatch.setattr(discovery, "discover_pmids_for_gene", fake_discovery)

    result = fetch_pmids(GENE, "t@x.org", tmp_path, user_synonyms=["Nav1.5"])

    assert result.success is True
    assert calls[0]["user_synonyms"] == ["Nav1.5"]
    assert result.stats["disease_scope"] == "union"
    assert result.stats["synonyms_dropped_open"] == 1
    assert result.stats["alias_checks_failed"] == 1
    assert result.stats["pmids_second_tier"] == 2
    assert result.stats["pmids_second_tier_kept"] == 1
    assert result.data["alias_checks"] == checks


def test_the_workflow_passes_the_users_own_synonyms_to_discovery():
    import cli.automated_workflow as workflow

    tree = ast.parse(Path(workflow.__file__).read_text(encoding="utf-8"))
    function = next(
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.FunctionDef)
        and node.name == "automated_variant_extraction_workflow"
    )
    [call] = [
        node
        for node in ast.walk(function)
        if isinstance(node, ast.Call) and getattr(node.func, "id", "") == "fetch_pmids"
    ]
    keywords = {keyword.arg: keyword.value for keyword in call.keywords}

    # ``synonyms`` is the parameter holding the synonyms the user named;
    # ``all_synonyms`` adds the ones NCBI Gene supplies.
    assert {
        node.id
        for node in ast.walk(keywords["user_synonyms"])
        if isinstance(node, ast.Name)
    } == {"synonyms"}
    assert {
        node.id for node in ast.walk(keywords["synonyms"]) if isinstance(node, ast.Name)
    } == {"all_synonyms"}


# ---------------------------------------------------------------------------
# DISCOVERY_DISEASE_SCOPE
# ---------------------------------------------------------------------------
@pytest.fixture
def _settings_env(monkeypatch):
    from config.settings import get_settings

    get_settings.cache_clear()
    monkeypatch.setenv("NCBI_EMAIL", "user@example.org")
    monkeypatch.setenv("ANTHROPIC_API_KEY", "sk-anthropic")
    monkeypatch.setenv("MODEL_PROVIDER", "anthropic")
    yield get_settings
    get_settings.cache_clear()


def test_the_scope_defaults_to_union():
    from config.settings import Settings

    assert Settings.model_fields["discovery_disease_scope"].default == "union"


@pytest.mark.parametrize(
    "value,expected", [(" Restrict ", "restrict"), ("union", "union"), ("", "union")]
)
def test_the_scope_setting_is_normalized(_settings_env, monkeypatch, value, expected):
    monkeypatch.setenv("DISCOVERY_DISEASE_SCOPE", value)

    assert _settings_env().discovery_disease_scope == expected


def test_an_unknown_scope_setting_fails_early(_settings_env, monkeypatch):
    monkeypatch.setenv("DISCOVERY_DISEASE_SCOPE", "both")

    with pytest.raises(ValueError, match="discovery_disease_scope"):
        _settings_env()
