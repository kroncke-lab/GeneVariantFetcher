"""The --compare-union measurement in scripts/recall_audit/discovery_gold_coverage.py.

Its numbers rest on these helpers: the request replay (what PubMedClient.search
sends for a cached hit list), the production disease terms read from a cached
ClinGen CSV, configurations built by production's own query builder and
ranked by production's ranking (or a named alternative), lists of queries the
cache lacks answered from cached lists, and the per-configuration gold,
new-PMID, per-cap and synonym-only accounting. The --alias-check-genes mode
runs the production synonym check on genes without gold. Offline.
"""

from __future__ import annotations

import csv
import json
import logging
from types import SimpleNamespace

import pytest

from gene_literature import disease_context
from gene_literature.discovery import (
    build_discovery_query_tiers,
    build_gene_keyword_queries,
    rank_discovered_pmids,
)
from scripts.recall_audit import discovery_gold_coverage as dgc

GENE = "SCN5A"


def _pmids(start, count):
    return [str(start + i) for i in range(count)]


def test_the_replay_counts_the_requests_production_sends():
    assert dgc.production_requests("q", _pmids(30_000_000, 5)) == 1
    assert dgc.production_requests("q", _pmids(30_000_000, 9_999)) == 1
    # 12,000 hits: the first reply, two range counts, one read per range.
    split = _pmids(1_000_000, 6_000) + _pmids(600_000_000, 6_000)
    assert dgc.production_requests("q", split) == 5


CLINGEN_CSV = "\n".join(
    [
        '"CLINGEN GENE DISEASE VALIDITY CURATIONS","","","","","","","","",""',
        '"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI",'
        '"SOP","CLASSIFICATION","ONLINE REPORT","CLASSIFICATION DATE","GCEP"',
        '"SCN5A","HGNC:10593","SCN5A-related cardiac rhythm disorder","MONDO:1",'
        '"AD","SOP11","Definitive","https://example.test/r","2025-10-08","HCVD"',
    ]
)


def test_production_terms_come_from_the_cached_csv_and_the_fetch_is_restored():
    original = disease_context.fetch_clinigen_gene_validity_curations

    terms, labels = dgc.production_disease_terms(GENE, CLINGEN_CSV)

    assert labels == ["SCN5A-related cardiac rhythm disorder"]
    assert terms[0] == "long QT syndrome type 3"
    assert "SCN5A-related cardiac rhythm disorder" in terms
    assert disease_context.fetch_clinigen_gene_validity_curations is original


def test_configurations_production_can_run_are_built_by_production():
    synonyms, checked = ["Nav1.5", "IVF"], ["Nav1.5"]
    terms, manual = ["Brugada syndrome", "LQTS"], ["Brugada syndrome"]

    tiers = dgc.union_config_tiers(GENE, synonyms, checked, terms, manual)

    assert tiers["restrict"] == build_discovery_query_tiers(
        GENE, synonyms, disease_terms=terms, scope="restrict"
    )
    union4 = build_discovery_query_tiers(
        GENE, synonyms, disease_terms=terms, scope="union", open_synonyms=checked
    )
    for key in ("union4", "union4_flat", "union4_distinct", "union4_distinct_pubmind"):
        assert tiers[key] == union4
    assert tiers["union4_manual"] == build_discovery_query_tiers(
        GENE, synonyms, disease_terms=manual, scope="union", open_synonyms=checked
    )
    assert tiers["union4_symbol_only"][1] == build_gene_keyword_queries(
        GENE, include_gene_only=False
    )
    assert tiers["open5_all"] == (build_gene_keyword_queries(GENE, synonyms), [])
    assert tiers["open5_tiered"] == build_discovery_query_tiers(
        GENE, synonyms, scope="union", open_synonyms=checked
    )
    assert tiers["open5_tiered"][1] == build_gene_keyword_queries("IVF")
    assert tiers["open5_checked"] == (tiers["open5_tiered"][0], [])
    assert tiers["union5"][1] == build_gene_keyword_queries(GENE, checked)
    assert set(tiers) == {key for key, *_ in dgc.UNION_CONFIGS}
    assert set(dgc.UNION_RANKING) <= set(tiers)


class _Hits:
    """Cached hit lists; a query not in ``hits`` is cached empty, or is not
    cached at all when ``uncached`` is set."""

    def __init__(self, hits, uncached=False):
        self.hits = hits
        self.uncached = uncached

    def get(self, query):
        if self.uncached and query not in self.hits:
            return {"query": query, "pmids": None, "error": "not cached"}
        return {"query": query, "pmids": list(self.hits.get(query, []))}


class _Counts:
    def __init__(self, counts):
        self.counts = counts

    def count(self, term):
        return self.counts.get(term, 0)


def _alias(term):
    return f'"{term}"[Title/Abstract]'


def test_one_gene_is_measured_per_configuration_and_per_synonym():
    synonyms, terms = ["Nav1.5", "IVF"], ["Brugada syndrome"]
    restricted = build_gene_keyword_queries(GENE, synonyms, disease_terms=terms)
    open_all = build_gene_keyword_queries(GENE, synonyms)
    open_checked = build_gene_keyword_queries(GENE, ["Nav1.5"])
    ivf_only = build_gene_keyword_queries("IVF")
    hits = _Hits(
        {
            restricted[1]: ["10", "11"],
            open_checked[1]: ["10", "11", "12"],
            open_all[0]: ["10", "11", "12", "13", "99"],
            open_all[1]: ["10", "11", "12", "99"],
            ivf_only[0]: ["99"],
            ivf_only[1]: ["99"],
            f"({_alias(GENE)})": ["10", "11", "12", "13"],
            f"({_alias('Nav1.5')})": ["11"],
            f"({_alias('IVF')})": ["99"],
        }
    )
    counts = _Counts(
        {
            _alias("Nav1.5"): 1_000,
            f"({_alias('Nav1.5')}) AND ({_alias(GENE)})": 300,
            _alias("IVF"): 35_000,
            f"({_alias('IVF')}) AND ({_alias(GENE)})": 18,
            _alias(GENE): 2_400,
        }
    )

    result = dgc.measure_union_gene(
        GENE,
        {"12", "99"},
        hits=hits,
        counts=counts,
        synonyms=synonyms,
        production_terms=terms,
        manual_terms=terms,
        pubmind={"pmids": ["13"], "error": None},
        cap=2,
        min_symbol_share=0.01,
        offline=True,
    )
    dgc.add_tier1(result, {"12": True, "13": False, "99": True}, cap=2)

    configs = result["configs"]
    assert result["dropped_synonyms"] == ["IVF"]
    # Two counts per synonym, and the symbol's once since IVF is dropped.
    assert result["alias_check_requests"] == 5
    assert result["dropped_above_symbol"] == ["IVF"]
    assert (configs["restrict"]["discovered"], configs["restrict"]["gold_found"]) == (
        3,
        0,
    )
    union4 = configs["union4"]
    assert union4["ranking"] == "tiered" and union4["second_tier_queries"] == 4
    assert union4["ranked"] == ["10", "11", "13", "12"]
    assert (union4["discovered"], union4["gold_found"]) == (4, 1)
    assert union4["new_gold_pmids"] == ["12"] and union4["new_gold_tier1"] == 1
    assert union4["esearch_requests"] - configs["restrict"]["esearch_requests"] == 9
    # Under a cap of 2, "10" and "11" (the restrict scope's first two) stay.
    assert union4["gold_found_cap"] == 0
    assert union4["caps"]["2"] == {
        "gold": 0,
        "carrier_gold": 0,
        "baseline_kept_lost": 0,
        "baseline_pubmind_lost": 0,
        "baseline_gold_lost": [],
    }
    assert set(union4["caps"]) == {"2", "200", "500", "1000", "2000"}
    # One count over every query ranks the open lane's "12" ahead of
    # PubMind's "13".
    assert configs["union4_flat"]["ranked"] == ["10", "11", "12", "13"]
    assert configs["open5_all"]["gold_found"] == 2
    assert configs["open5_checked"]["lost_gold"] == ["99"]
    # Without disease terms the dropped IVF is searched in the second tier.
    tiered = configs["open5_tiered"]
    assert tiered["ranked"] == ["10", "11", "12", "13", "99"]
    assert tiered["lost_gold"] == [] and tiered["caps"]["200"]["gold"] == 2
    assert result["derived_queries"] == 0
    ivf = next(row for row in result["alias_rows"] if row["alias"] == "IVF")
    assert (ivf["only_pmids"], ivf["only_gold"]) == (1, ["99"])
    assert ivf["adds_open5_gold"] == ["99"]
    assert ivf["kept"] is False and ivf["records_vs_symbol"] == round(35_000 / 2_400, 4)
    rules = result["alias_rules"]
    production = rules["share >= 1% (production)"]
    assert production["dropped"] == ["IVF"]
    assert (production["removed_open5_pmids"], production["removed_open5_gold"]) == (
        1,
        ["99"],
    )
    # Only IVF names "99", which an open keyword lane returns and no restricted
    # query does.
    assert production["removed_union4_gold"] == ["99"]
    assert rules["no check: keep every synonym"]["dropped"] == []
    # The three-character shape rule drops IVF as well; Nav1.5 is longer.
    assert rules["shape: drop 3 characters or fewer"]["dropped"] == ["IVF"]


def test_queries_the_cache_lacks_are_answered_from_cached_lists():
    synonyms, terms = ["Nav1.5", "IVF"], ["Brugada syndrome"]
    open_all = build_gene_keyword_queries(GENE, synonyms)
    lists = {query: ["10", "11", "12", "99"] for query in open_all}
    lists.update(
        {
            f"({_alias(GENE)})": ["10", "11"],
            f"({_alias('Nav1.5')})": ["12"],
            f"({_alias('IVF')})": ["99", "98"],
        }
    )
    counts = _Counts(
        {
            _alias("Nav1.5"): 1_000,
            f"({_alias('Nav1.5')}) AND ({_alias(GENE)})": 300,
            _alias("IVF"): 35_000,
            f"({_alias('IVF')}) AND ({_alias(GENE)})": 18,
            _alias(GENE): 2_400,
        }
    )

    result = dgc.measure_union_gene(
        GENE,
        {"99"},
        hits=_Hits(lists, uncached=True),
        counts=counts,
        synonyms=synonyms,
        production_terms=terms,
        manual_terms=terms,
        pubmind={"pmids": [], "error": None},
        cap=10,
        min_symbol_share=0.01,
        offline=True,
    )

    queries = {entry["query"]: entry for entry in result["queries"]}
    ivf_only = build_gene_keyword_queries("IVF")
    # IVF's own keyword lanes: the every-synonym lane, only where IVF's list
    # names the PMID. Its gene query is IVF's own cached list.
    for query in ivf_only[1:]:
        assert queries[query]["derived"] and queries[query]["pmids"] == 1
    assert not queries[ivf_only[0]]["derived"] and queries[ivf_only[0]]["pmids"] == 2
    # The symbol's own keyword lanes: the every-synonym lane where the
    # symbol's list names the PMID.
    for query in build_gene_keyword_queries(GENE, include_gene_only=False):
        assert queries[query]["derived"] and queries[query]["pmids"] == 2
    assert result["derived_queries"] == 8
    assert result["configs"]["open5_tiered"]["gold_found"] == 1
    # Second tier: "99" (IVF's gene query and its four lanes), then "98".
    assert result["configs"]["open5_tiered"]["ranked"][-2:] == ["99", "98"]
    # The restricted queries are neither cached nor derivable.
    assert any("not cached" in failure for failure in result["failures"])


def test_the_distinct_ranking_counts_an_open_lane_once_with_its_twin():
    restricted = [{"1", "2"}, {"1", "2"}, set(), set(), set()]
    open_lanes = [{"1", "2", "5"}, {"5", "6"}, {"6"}, set()]

    ranked = dgc.rank_distinct_lanes(restricted, open_lanes, pubmind={"3"})

    # "1" and "2": the gene query and lane 1 (its open twin adds nothing);
    # "6" and "5": two open lanes; "3": PubMind. Among equal counts, a PMID a
    # restricted query returned comes first.
    assert ranked == ["1", "2", "5", "6", "3"]
    # PubMind breaking ties as a restricted query does: "3" (PubMind) ahead
    # of an older open-lane-only PMID with the same count.
    assert dgc.rank_distinct_lanes(
        restricted, [set(), set(), {"0"}, set()], {"3"}, pubmind_breaks_ties=True
    ) == ["1", "2", "3", "0"]
    assert rank_discovered_pmids({"1": 2, "2": 2, "3": 1}) == ["1", "2", "3"]


def test_carrier_gold_keeps_pmids_whose_gold_rows_count_someone(tmp_path):
    source = tmp_path / "SCN5A_recall_input.csv"
    source.write_text(
        "variant,pmid,carriers,affected,unaffected,gold_v2_carriers\n"
        "R1232W,11417215,0,0,0,\n"
        "E1784K,10000001,3,2,1,\n"
        "S20A,10000002,,,,\n"
        "T1620M,10000002,0,0,0,2\n"
        "D1790G,10000003,5,5,0,\n",
        encoding="utf-8",
    )
    inventory = tmp_path / "inventory.tsv"
    inventory.write_text(
        "gene\tpmid\tgold_source\tstatus\n"
        f"SCN5A\t11417215\t{source}\tincluded\n"
        f"SCN5A\t10000001\t{source}\tincluded\n"
        f"SCN5A\t10000002\t{source}\tincluded\n",
        encoding="utf-8",
    )

    # 10000003 counts people but is not an inventory PMID for SCN5A.
    assert dgc.load_carrier_gold(inventory) == {"SCN5A": {"10000001", "10000002"}}


TNNT2_COUNTS = {
    _alias("cTnT"): 4_674,
    f"({_alias('cTnT')}) AND ({_alias('TNNT2')})": 36,
    _alias("CMD1D"): 4,
    f"({_alias('CMD1D')}) AND ({_alias('TNNT2')})": 1,
    _alias("LVNC6"): 0,
    _alias("TNNT2"): 630,
}


def test_the_synonym_check_runs_on_a_gene_without_gold():
    rows = dgc.alias_check_rows(
        "TNNT2",
        ["cTnT", "CMD1D", "LVNC6"],
        TNNT2_COUNTS.__getitem__,
        min_symbol_share=0.01,
    )

    assert [(row["alias"], row["kept"]) for row in rows] == [
        ("cTnT", False),
        ("CMD1D", True),
        ("LVNC6", True),
    ]
    assert rows[0]["symbol_share"] == round(36 / 4_674, 5)
    assert {row["symbol_records"] for row in rows} == {630}
    assert rows[2]["records"] == 0 and rows[2]["symbol_share"] is None
    # cTnT has more records than TNNT2: discovery warns about the drop.
    assert [row["warned"] for row in rows] == [True, False, False]
    table = dgc.alias_check_markdown(rows, 0.01)
    assert (
        "| TNNT2 | 630 | 3 | 1 | cTnT (0.77%; 4,674) | CMD1D (25.00%; 4) | cTnT |"
        in table
    )
    assert (
        "1 dropped, 1 named by no record, 1 dropped with more records than the "
        "symbol." in table
    )


def test_the_synonym_check_on_genes_without_gold_stops_on_a_failed_count():
    def failing(term):
        raise RuntimeError("PubMed count not cached and --offline set")

    with pytest.raises(SystemExit, match="count failed"):
        dgc.alias_check_rows("TNNT2", ["cTnT"], failing, min_symbol_share=0.01)


@pytest.fixture
def _script_logging(monkeypatch):
    """The script quiets project loggers; give them back their levels."""
    names = ("utils.pubmed_utils", "gene_literature", "pipeline", "Bio", "harvesting")
    levels = {name: logging.getLogger(name).level for name in names}
    monkeypatch.setattr(logging, "basicConfig", lambda **kwargs: None)
    yield
    for name, level in levels.items():
        logging.getLogger(name).setLevel(level)


def test_alias_check_genes_writes_counts_and_decisions_offline(
    tmp_path, monkeypatch, _script_logging
):
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / "TNNT2_synonyms_gvf_run.json").write_text(
        json.dumps({"gene": "TNNT2", "synonyms": ["cTnT", "CMD1D", "LVNC6"]}),
        encoding="utf-8",
    )
    (cache / "pubmed_counts.json").write_text(
        json.dumps(TNNT2_COUNTS), encoding="utf-8"
    )
    monkeypatch.setattr(
        dgc,
        "get_settings",
        lambda: SimpleNamespace(
            max_papers_per_source=10_000, ncbi_email="", ncbi_api_key=None
        ),
    )
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.delenv("NCBI_API_KEY", raising=False)
    out = tmp_path / "evidence"

    exit_code = dgc.main(
        [
            "--alias-check-genes",
            "TNNT2",
            "--offline",
            "--cache-dir",
            str(cache),
            "--evidence-dir",
            str(out),
        ]
    )

    assert exit_code == 0
    with (out / "alias_checks_out_of_sample.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [(row["alias"], row["kept"], row["warned"]) for row in rows] == [
        ("cTnT", "False", "True"),
        ("CMD1D", "True", "False"),
        ("LVNC6", "True", "False"),
    ]
    assert "cTnT (0.77%; 4,674)" in (out / "alias_checks_out_of_sample.md").read_text()


def test_text_records_split_when_pubmed_glues_the_next_record_number():
    reply = (
        "1. Circ Res. 2026;1:1.\n\nFirst title.\n\nPMID: 111 [Indexed for MEDLINE]"
        "\n\nConflict of interest statement: None.2. Heart. 2025;2:2.\n\n"
        "Second title, with 2. in its text.\n\nPMID: 2223. Lancet. 2024;3:3.\n\n"
        "Third title.\n\nPMID: 333 [Indexed for MEDLINE]4. BMJ. 2023;4:4.\n\n"
        "Not requested.\n\nPMID: 999\n"
    )

    records = dgc.split_text_records(reply, ["111", "222", "333", "444"])

    assert set(records) == {"111", "222", "333"}
    assert records["111"].endswith("Conflict of interest statement: None.")
    assert records["222"].startswith("2. Heart.")
    # "PMID: 2223. Lancet": record 3's number is glued onto PMID 222.
    assert records["222"].endswith("PMID: 222")
    assert records["333"].startswith("3. Lancet.")
    assert records["333"].endswith("PMID: 333 [Indexed for MEDLINE]")
    assert dgc.split_text_records("Error: no records", ["111"]) == {}
