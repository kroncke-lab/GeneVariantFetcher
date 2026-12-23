#!/usr/bin/env python3
"""How much of the mixed-gold inventory does PubMed discovery find, and what
does a PMID cap cost?  A $0, no-LLM, network-only measurement.

``gene_literature.discovery.discover_pmids_for_gene`` builds five PubMed
queries per gene with ``build_gene_keyword_queries`` (base
``"GENE"[Title/Abstract]`` plus four keyword clauses, optionally with gene
synonyms and a disease clause), reads every hit of every query, merges PubMind
(and Europe PMC when enabled), and holds the merged set to a PMID cap ordered by
``rank_discovered_pmids`` (query support, then oldest PMID).  The former path
asked each query for its N most recent hits and kept ``sorted(union)[:N]`` --
a lexical *string* sort cut -- before and after the PubMind merge.  This
script replays the queries against the gold inventory
(``benchmarks/evaluation_tiers/mixed_gold/inventory.tsv``, every row regardless
of status) and reports, per gene and overall:

  (a) gold found by the union of all queries, no cut
      (relevance order, up to 9,999 PMIDs per query);
  (b) gold found after the lexical rule: lexical sort of that union, first N;
  (c) gold found after a relevance alternative: round-robin over the queries by
      rank position, first N;
  (d) gold additionally found by Europe PMC (off by default in settings);
  (e) gold additionally found by PubMind (on by default), 60 s budget per gene;
  (f) gold found by the former production path: no ``sort`` and ``retmax=N``,
      so each query yields its N most recent PMIDs; union, lexical cut N, union
      PubMind, lexical cut N;
  (g) gold found by the current production path without a cap: every hit of
      every query (``PubMedClient.search`` pages through all results) union
      PubMind;
  (h) gold found by the current production path with the cap N applied in the
      ``rank_discovered_pmids`` order.

``--synonyms gvf-run`` adds the gene synonyms ``gvf-run`` resolves
(``pipeline.steps.discover_synonyms``: built-in aliases plus NCBI Gene).
``--disease-clause manual`` adds the disease clause built from the curated
``MANUAL_DISEASE_ALIASES`` defaults; ``--disease-clause production`` uses the
terms ``gvf-run`` builds with no ``--disease``
(``gene_literature.disease_context.build_gene_disease_context``: those defaults
plus every ClinGen gene-validity label, from a cached copy of ClinGen's CSV).

``--compare-union`` instead compares discovery configurations side by side,
always with the ``gvf-run`` synonyms and every hit of every query: the
disease-restricted queries (manual or production clause), the union scope of
``gene_literature.discovery.build_discovery_query_tiers`` (the restricted
queries ranked first, then keyword lanes without the clause naming the
synonyms that ``gene_literature.synonym_finder.check_aliases_for_open_search``
keeps; without disease terms, the kept synonyms first and the dropped ones in
a second tier), and its alternatives (other rankings of the same queries, all
five queries open, unchecked synonyms, the symbol alone, checked synonyms in
both tiers, dropped synonyms not searched). For each it reports gold found
with no cap and under the cap (also under the smaller caps of ``SMALL_CAPS``,
with the baseline's kept gold each one loses), PMIDs discovered, PMIDs
passing Tier 1
(``pipeline.filters.KeywordFilter`` on the PubMed text record that
``harvesting.abstracts.fetch_abstract_texts`` fetches, as ``gvf-run`` does),
Tier 1 survival of the PMIDs it adds to the restricted set (gold and non-gold
apart), and the ESearch requests ``PubMedClient.search`` and the synonym
checks send. A per-synonym table gives each synonym's PubMed counts, the check's
decision and the PMIDs and gold PMIDs only that synonym contributes.

``--alias-check-genes`` runs only that synonym check, on genes that need no
gold (by default the genes of ``ALIAS_CHECK_GENES``, none of them in the
inventory), and writes each synonym's PubMed counts and decision.

Every network response is cached under ``--cache-dir`` (per-query files in a
subdirectory per query configuration; with ``--compare-union``, every hit of a
query by query text under ``queries/``, PubMed counts in
``pubmed_counts.json``, ClinGen's CSV and the PubMed text records in
``abstracts.sqlite``) so the numbers can be regenerated with ``--offline``.
Nothing from ``.env`` is printed or written; the NCBI key is only handed to
``Bio.Entrez``, ``PubMedClient`` and ``SynonymFinder``.

Usage (``get_settings()`` loads the repo ``.env`` and ``GVF_EXTRA_ENV_FILE``;
a variable already set in the shell wins)::

    .venv/bin/python scripts/recall_audit/discovery_gold_coverage.py \\
        --synonyms gvf-run --disease-clause manual
    .venv/bin/python scripts/recall_audit/discovery_gold_coverage.py \\
        --compare-union --cache-dir tmp/<scratch>/cache
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import os
import re
import sqlite3
import sys
import threading
import time
import urllib.parse
import urllib.request
import zlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from Bio import Entrez  # noqa: E402

from config.settings import get_settings  # noqa: E402
from gene_literature import disease_context  # noqa: E402
from gene_literature.collector import build_gene_query  # noqa: E402
from gene_literature.discovery import (  # noqa: E402
    build_discovery_query_tiers,
    build_gene_keyword_queries,
    rank_discovered_pmids,
)
from gene_literature.disease_context import MANUAL_DISEASE_ALIASES  # noqa: E402
from gene_literature.pubmed_client import ESEARCH_MAX_RECORDS, PubMedClient  # noqa: E402
from gene_literature.pubmind_fetcher import PubMindFetcher  # noqa: E402
from gene_literature.synonym_finder import (  # noqa: E402
    MIN_ALIAS_SYMBOL_SHARE,
    SynonymFinder,
    check_aliases_for_open_search,
)
from utils.pubmed_utils import query_europepmc, query_pubmed_with_entrez  # noqa: E402

INVENTORY = (
    REPO_ROOT / "benchmarks" / "evaluation_tiers" / "mixed_gold" / "inventory.tsv"
)
DEFAULT_CACHE_DIR = REPO_ROOT / "tmp" / "plan_exec_20261017" / "discovery"
DEFAULT_EVIDENCE_DIR = (
    REPO_ROOT / "docs" / "evidence" / "zero_cost_measurements_20261017"
)
UNION_EVIDENCE_DIR = (
    REPO_ROOT / "docs" / "evidence" / "discovery_disease_union_20261117"
)
ESEARCH_RETMAX_CEILING = ESEARCH_MAX_RECORDS  # PubMed ESearch serves 9,999 records
PUBMIND_BUDGET_SECONDS = 60.0
NCBI_ATTEMPTS = 3

logger = logging.getLogger("discovery_gold_coverage")


# ---------------------------------------------------------------------------
# Inventory
# ---------------------------------------------------------------------------
def load_gold(inventory: Path) -> Dict[str, Dict[str, Any]]:
    """Return {gene: {"pmids": set, "status_counts": Counter, "rows": int}}."""
    genes: Dict[str, Dict[str, Any]] = {}
    with inventory.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            gene = (row.get("gene") or "").strip()
            pmid = (row.get("pmid") or "").strip()
            if not gene or not pmid:
                continue
            entry = genes.setdefault(
                gene, {"pmids": set(), "status_counts": Counter(), "rows": 0}
            )
            entry["pmids"].add(pmid)
            entry["status_counts"][(row.get("status") or "").strip()] += 1
            entry["rows"] += 1
    return genes


GOLD_COUNT_FIELDS = (
    "carriers",
    "affected",
    "unaffected",
    "gold_v2_carriers",
    "gold_v2_affected",
    "gold_v2_unaffected",
)


def load_carrier_gold(inventory: Path) -> Dict[str, Set[str]]:
    """Gold PMIDs with at least one person counted, per gene.

    Reads each inventory row's ``gold_source`` (a recall-input CSV) and keeps
    the gene's PMIDs where any row has a carrier, affected or unaffected count
    above zero; a PMID whose gold rows count nobody (an engineered or in-vitro
    variant, say) is left out.
    """
    sources: Dict[Tuple[str, str], Set[str]] = {}
    with inventory.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            gene = (row.get("gene") or "").strip()
            pmid = (row.get("pmid") or "").strip()
            source = (row.get("gold_source") or "").strip()
            if gene and pmid and source:
                sources.setdefault((gene, source), set()).add(pmid)
    carriers: Dict[str, Set[str]] = {}
    for (gene, source), pmids in sources.items():
        found = carriers.setdefault(gene, set())
        path = REPO_ROOT / source
        if not path.exists():
            continue
        with path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                pmid = (row.get("pmid") or "").strip()
                if pmid not in pmids:
                    continue
                for field in GOLD_COUNT_FIELDS:
                    try:
                        if float((row.get(field) or "").strip() or 0) > 0:
                            found.add(pmid)
                            break
                    except ValueError:
                        continue
    return carriers


# ---------------------------------------------------------------------------
# Cache helpers
# ---------------------------------------------------------------------------
def _read_cache(path: Path) -> Optional[Dict[str, Any]]:
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def _write_cache(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1))


# ---------------------------------------------------------------------------
# NCBI
# ---------------------------------------------------------------------------
class NCBI:
    """Thin pacing wrapper; reuses the project's ``query_pubmed_with_entrez``."""

    def __init__(self, email: Optional[str], api_key: Optional[str]) -> None:
        self.email = email
        # Handed to Biopython and the production client only; never logged or
        # written anywhere.
        Entrez.email = email or None
        Entrez.api_key = api_key or None
        self.client = _CountingClient(api_key=api_key or None, email=email or None)
        self.sleep_seconds = 0.11 if api_key else 0.34
        self.has_key = bool(api_key)
        self.calls = 0

    @property
    def total_calls(self) -> int:
        return self.calls + self.client.requests

    def _pace(self) -> None:
        self.calls += 1
        time.sleep(self.sleep_seconds)

    def count(self, query: str) -> Tuple[Optional[int], Optional[str]]:
        """Total hit count via ``retmax=0`` (the only field the project helper drops)."""
        last_error = None
        for attempt in range(1, NCBI_ATTEMPTS + 1):
            try:
                handle = Entrez.esearch(db="pubmed", term=query, retmax=0)
                record = Entrez.read(handle)
                handle.close()
                self._pace()
                return int(record["Count"]), None
            except Exception as exc:  # noqa: BLE001 - recorded, not raised
                last_error = f"{type(exc).__name__}: {exc}"
                time.sleep(2.0 * attempt)
        return None, last_error

    def search(
        self, query: str, retmax: int, sort: Optional[str]
    ) -> Tuple[Optional[List[str]], Optional[str]]:
        """At most ``retmax`` ordered PMIDs via the Entrez helper.

        ``sort=None`` replays the former production search, which sent no
        sort and one capped request per query.
        """
        try:
            if sort is None:
                # Biopython omits the parameter when it is None, so the request
                # carries no sort=, as the former production search did.
                pmids = query_pubmed_with_entrez(
                    query,
                    max_results=retmax,
                    sort=None,
                    email=self.email,  # type: ignore[arg-type]
                )
            else:
                pmids = query_pubmed_with_entrez(
                    query, max_results=retmax, sort=sort, email=self.email
                )
            self._pace()
            return [str(p) for p in pmids], None
        except Exception as exc:  # noqa: BLE001 - recorded, not raised
            self._pace()
            return None, f"{type(exc).__name__}: {exc}"

    def search_all(self, query: str) -> Tuple[Optional[List[str]], Optional[str]]:
        """Every hit, read by the production client (pages and PMID ranges)."""
        try:
            return self.client.search(query), None
        except Exception as exc:  # noqa: BLE001 - recorded, not raised
            return None, f"{type(exc).__name__}: {exc}"


class _CountingClient(PubMedClient):
    """The production client, counting the E-utilities requests it makes."""

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        self.requests = 0

    def _request(self, endpoint: str, params: dict) -> str:
        self.requests += 1
        return super()._request(endpoint, params)


def fetch_query_list(
    ncbi: Optional[NCBI],
    cache_path: Path,
    *,
    gene: str,
    query_index: int,
    query: str,
    sort: Optional[str],
    retmax: Optional[int],
    want_count: bool,
) -> Dict[str, Any]:
    """One query's PMIDs: ``retmax`` of them in ``sort`` order, or with
    ``retmax=None`` every hit via the production client."""
    cached = _read_cache(cache_path)
    if (
        cached
        and cached.get("pmids") is not None
        and not cached.get("error")
        and cached.get("query", query) == query
    ):
        cached["from_cache"] = True
        return cached
    if ncbi is None:
        return {
            "gene": gene,
            "query_index": query_index,
            "query": query,
            "sort": sort,
            "retmax": retmax,
            "count": None,
            "pmids": None,
            "error": "not cached and --offline set",
            "from_cache": False,
        }
    count, count_error = (None, None)
    if want_count:
        count, count_error = ncbi.count(query)
    if retmax is None:
        pmids, error = ncbi.search_all(query)
    else:
        pmids, error = ncbi.search(query, retmax, sort)
    payload = {
        "gene": gene,
        "query_index": query_index,
        "query": query,
        "sort": sort,
        "retmax": retmax,
        "count": count,
        "count_error": count_error,
        "returned": len(pmids) if pmids is not None else None,
        "truncated": (count is not None and pmids is not None and count > len(pmids)),
        "pmids": pmids,
        "error": error,
        "fetched_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "from_cache": False,
    }
    _write_cache(cache_path, payload)
    return payload


# ---------------------------------------------------------------------------
# Europe PMC and PubMind
# ---------------------------------------------------------------------------
def fetch_europepmc(
    gene: str, cap: int, cache_path: Path, offline: bool
) -> Dict[str, Any]:
    cached = _read_cache(cache_path)
    if cached and cached.get("pmids") is not None and not cached.get("error"):
        cached["from_cache"] = True
        return cached
    if offline:
        return {"gene": gene, "pmids": None, "error": "not cached and --offline set"}
    started = time.monotonic()
    try:
        pmids = sorted(query_europepmc(gene, max_results=cap))
        payload = {"gene": gene, "max_results": cap, "pmids": pmids, "error": None}
    except Exception as exc:  # noqa: BLE001
        payload = {
            "gene": gene,
            "max_results": cap,
            "pmids": None,
            "error": f"{type(exc).__name__}: {exc}",
        }
    payload["elapsed_s"] = round(time.monotonic() - started, 1)
    payload["fetched_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    _write_cache(cache_path, payload)
    payload["from_cache"] = False
    return payload


def fetch_pubmind(
    gene: str, email: str, cache_path: Path, offline: bool, budget: float
) -> Dict[str, Any]:
    """Every PMID PubMind lists for ``gene`` (discovery reads PubMind in full)."""
    cached = _read_cache(cache_path)
    if cached and cached.get("pmids") is not None and not cached.get("error"):
        cached["from_cache"] = True
        return cached
    if offline:
        return {"gene": gene, "pmids": None, "error": "not cached and --offline set"}

    box: Dict[str, Any] = {}

    def _run() -> None:
        try:
            fetcher = PubMindFetcher(email=email)
            box["pmids"] = [str(p) for p in fetcher.fetch_pmids_for_gene(gene)]
        except Exception as exc:  # noqa: BLE001
            box["error"] = f"{type(exc).__name__}: {exc}"

    started = time.monotonic()
    worker = threading.Thread(target=_run, name=f"pubmind-{gene}", daemon=True)
    worker.start()
    worker.join(budget)
    elapsed = round(time.monotonic() - started, 1)
    if worker.is_alive():
        payload = {
            "gene": gene,
            "max_results": None,
            "pmids": None,
            "error": f"timed out after {budget:.0f} s budget (request abandoned)",
        }
    elif "error" in box:
        payload = {
            "gene": gene,
            "max_results": None,
            "pmids": None,
            "error": box["error"],
        }
    else:
        pmids = box.get("pmids") or []
        payload = {
            "gene": gene,
            "max_results": None,
            "pmids": pmids,
            # The fetcher returns [] when PubMind answers but yields nothing.
            "error": None if pmids else "PubMind responded but returned 0 PMIDs",
        }
    payload["elapsed_s"] = elapsed
    payload["fetched_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    _write_cache(cache_path, payload)
    payload["from_cache"] = False
    return payload


# ---------------------------------------------------------------------------
# Ranking rules
# ---------------------------------------------------------------------------
def lexical_cut(pmids: Set[str], cap: int) -> List[str]:
    """The former discovery rule: ``sorted(pubmed_pmids)[:cap]``, a string sort."""
    return sorted(pmids)[:cap]


def round_robin_cut(ordered_lists: Sequence[Sequence[str]], cap: int) -> List[str]:
    """Interleave the queries by rank position; keep first-seen order; cut at cap."""
    seen: Set[str] = set()
    out: List[str] = []
    longest = max((len(lst) for lst in ordered_lists), default=0)
    for rank in range(longest):
        for lst in ordered_lists:
            if rank < len(lst):
                pmid = lst[rank]
                if pmid not in seen:
                    seen.add(pmid)
                    out.append(pmid)
                    if len(out) >= cap:
                        return out
    return out


# ---------------------------------------------------------------------------
# Per-gene measurement
# ---------------------------------------------------------------------------
def measure_gene(
    gene: str,
    gold: Set[str],
    status_counts: Counter,
    *,
    ncbi: Optional[NCBI],
    email: str,
    cap: int,
    ceiling: int,
    retmax: int,
    cache_dir: Path,
    query_cache_dir: Path,
    offline: bool,
    skip_europepmc: bool,
    skip_pubmind: bool,
    synonyms: Sequence[str] = (),
    disease_terms: Sequence[str] = (),
) -> Dict[str, Any]:
    # Same call shape as discover_pmids_for_gene.
    queries = build_gene_keyword_queries(
        gene,
        synonyms=list(synonyms) or None,
        disease=None,
        disease_terms=list(disease_terms) or None,
    )

    relevance_lists: List[List[str]] = []
    default_lists: List[List[str]] = []
    all_lists: List[List[str]] = []
    query_records: List[Dict[str, Any]] = []
    failures: List[str] = []
    truncations: List[str] = []

    for idx, query in enumerate(queries):
        rel = fetch_query_list(
            ncbi,
            query_cache_dir / f"{gene}_{idx}.json",
            gene=gene,
            query_index=idx,
            query=query,
            sort="relevance",
            retmax=retmax,
            want_count=True,
        )
        prod = fetch_query_list(
            ncbi,
            query_cache_dir / f"{gene}_{idx}_default{cap}.json",
            gene=gene,
            query_index=idx,
            query=query,
            sort=None,
            retmax=cap,
            want_count=False,
        )
        every = fetch_query_list(
            ncbi,
            query_cache_dir / f"{gene}_{idx}_all.json",
            gene=gene,
            query_index=idx,
            query=query,
            sort=None,
            retmax=None,
            want_count=True,
        )
        if rel.get("pmids") is not None:
            relevance_lists.append(list(rel["pmids"]))
        else:
            failures.append(f"{gene} query {idx} (relevance): {rel.get('error')}")
        if prod.get("pmids") is not None:
            default_lists.append(list(prod["pmids"]))
        else:
            failures.append(
                f"{gene} query {idx} (default sort, retmax {cap}): {prod.get('error')}"
            )
        if every.get("pmids") is not None:
            all_lists.append(list(every["pmids"]))
            if every.get("count") is not None and every["count"] > len(
                set(every["pmids"])
            ):
                truncations.append(
                    f"{gene} query {idx}: PubMed reports {every['count']:,} hits, "
                    f"the paged read returned {len(set(every['pmids'])):,}"
                )
        else:
            failures.append(f"{gene} query {idx} (every hit): {every.get('error')}")
        if (
            rel.get("count") is not None
            and rel.get("returned") is not None
            and rel["count"] > rel["returned"]
        ):
            truncations.append(
                f"{gene} query {idx}: PubMed reports {rel['count']:,} hits, "
                f"esearch returned {rel['returned']:,} (retmax ceiling)"
            )
        query_records.append(
            {
                "index": idx,
                "query": query,
                "relevance": {
                    "count": rel.get("count"),
                    "returned": rel.get("returned"),
                    "truncated": bool(rel.get("truncated")),
                    "gold_hit": len(gold & set(rel.get("pmids") or [])),
                    "error": rel.get("error"),
                    "from_cache": rel.get("from_cache", False),
                },
                "default_sort": {
                    "returned": prod.get("returned"),
                    "gold_hit": len(gold & set(prod.get("pmids") or [])),
                    "error": prod.get("error"),
                    "from_cache": prod.get("from_cache", False),
                },
                "every_hit": {
                    "count": every.get("count"),
                    "returned": every.get("returned"),
                    "gold_hit": len(gold & set(every.get("pmids") or [])),
                    "error": every.get("error"),
                    "from_cache": every.get("from_cache", False),
                },
            }
        )
        print(
            f"  [{gene}] q{idx}: relevance {rel.get('returned')} of {rel.get('count')} "
            f"(gold {len(gold & set(rel.get('pmids') or []))}); "
            f"default-sort/{cap} {prod.get('returned')} "
            f"(gold {len(gold & set(prod.get('pmids') or []))}); "
            f"every hit {every.get('returned')} "
            f"(gold {len(gold & set(every.get('pmids') or []))})",
            file=sys.stderr,
            flush=True,
        )

    union: Set[str] = set().union(*relevance_lists) if relevance_lists else set()
    lexical = lexical_cut(union, cap)
    relevance = round_robin_cut(relevance_lists, cap)
    union_all: Set[str] = set().union(*all_lists) if all_lists else set()

    # (f) former production path: default sort, retmax=cap per query.
    prod_union: Set[str] = set().union(*default_lists) if default_lists else set()
    prod_pubmed = lexical_cut(prod_union, cap)

    # (d) Europe PMC
    europepmc: Dict[str, Any] = {"pmids": None, "error": "skipped (--skip-europepmc)"}
    if not skip_europepmc:
        europepmc = fetch_europepmc(
            gene, cap, cache_dir / f"{gene}_europepmc.json", offline
        )
        if europepmc.get("error"):
            failures.append(f"{gene} Europe PMC: {europepmc['error']}")
    epmc_set: Set[str] = set(europepmc.get("pmids") or [])

    # (e) PubMind
    pubmind: Dict[str, Any] = {"pmids": None, "error": "skipped (--skip-pubmind)"}
    if not skip_pubmind:
        pubmind = fetch_pubmind(
            gene,
            email,
            cache_dir / f"{gene}_pubmind.json",
            offline,
            PUBMIND_BUDGET_SECONDS,
        )
        if pubmind.get("error"):
            failures.append(f"{gene} PubMind: {pubmind['error']}")
    pubmind_set: Set[str] = set(pubmind.get("pmids") or [])
    pubmind_ok = pubmind.get("pmids") is not None and not pubmind.get("error")

    # Former second cut after the merge -- union of per-source sets, lexical, cap.
    prod_combined = lexical_cut(set(prod_pubmed) | pubmind_set, cap)

    # (g)/(h) current production path: every hit of every query, PubMind merged,
    # ranked by query support then oldest PMID; a cap keeps a prefix.
    query_hits: Counter = Counter()
    for pmids in all_lists:
        query_hits.update(set(pmids))
    if pubmind_ok:
        query_hits.update(pubmind_set)
    ranked = rank_discovered_pmids(query_hits)

    def hit(pool: Sequence[str] | Set[str]) -> Set[str]:
        return gold & set(pool)

    found_union = hit(union)
    found_lexical = hit(lexical)
    found_relevance = hit(relevance)
    found_epmc = hit(epmc_set)
    found_pubmind = hit(pubmind_set)
    found_prod_pubmed = hit(prod_pubmed)
    found_prod_combined = hit(prod_combined)
    found_union_all = hit(union_all)
    found_paged = hit(ranked)
    found_paged_cap = hit(ranked[:cap])
    found_paged_ceiling = hit(ranked[:ceiling])

    n_gold = len(gold)

    def pct(n: int) -> float:
        return round(100.0 * n / n_gold, 1) if n_gold else 0.0

    def block(found: Set[str]) -> Dict[str, Any]:
        return {"n": len(found), "pct": pct(len(found))}

    result = {
        "gene": gene,
        "gold_pmids": n_gold,
        "gold_rows": sum(status_counts.values()),
        "gold_status_counts": dict(status_counts),
        "queries": query_records,
        "union_size": len(union),
        "union_over_cap": len(union) - cap,
        "found_union": block(found_union),
        "found_lexical_cap": block(found_lexical),
        "found_relevance_cap": block(found_relevance),
        "europepmc": {
            "status": "ok"
            if europepmc.get("pmids") is not None and not europepmc.get("error")
            else "failed",
            "error": europepmc.get("error"),
            "returned": len(epmc_set),
            "found": block(found_epmc),
            "additional_over_union": block(found_epmc - union),
            "additional_over_lexical_cap": block(found_epmc - set(lexical)),
        },
        "pubmind": {
            "status": "ok" if pubmind_ok else "failed",
            "error": pubmind.get("error"),
            "returned": len(pubmind_set),
            "elapsed_s": pubmind.get("elapsed_s"),
            "found": block(found_pubmind),
            "additional_over_union": block(found_pubmind - union),
            "additional_over_lexical_cap": block(found_pubmind - set(lexical)),
        },
        "production_path": {
            "description": (
                f"Former production search: no sort (PubMed default, most recent first), retmax={cap} "
                f"per query; union; sorted()[:{cap}]; union PubMind; sorted()[:{cap}]"
            ),
            "pubmed_union_size": len(prod_union),
            "found_pubmed_only": block(found_prod_pubmed),
            "pubmind_included": pubmind_ok,
            "found_combined": block(found_prod_combined),
        },
        "paged_path": {
            "description": (
                "PubMedClient.search reads every hit of every query; union PubMind; "
                "rank_discovered_pmids (query support, then oldest PMID); a cap keeps a prefix"
            ),
            "pubmed_union_size": len(union_all),
            "found_pubmed_only": block(found_union_all),
            "pubmind_included": pubmind_ok,
            "combined_size": len(ranked),
            "found_combined": block(found_paged),
            "cap": cap,
            "combined_size_cap": len(ranked[:cap]),
            "found_combined_cap": block(found_paged_cap),
            "ceiling": ceiling,
            "combined_size_ceiling": len(ranked[:ceiling]),
            "found_combined_ceiling": block(found_paged_ceiling),
        },
        "pmids_to_filtering": {
            "former_production_path": len(prod_combined),
            "paged_uncapped": len(ranked),
            "paged_with_ceiling": len(ranked[:ceiling]),
        },
        "cost_of_lexical_cut": {
            "n": len(found_union) - len(found_lexical),
            "pct_points": round(pct(len(found_union)) - pct(len(found_lexical)), 1),
        },
        "missed": {
            "by_union": sorted(gold - union),
            "by_lexical_cap": sorted(gold - set(lexical)),
            "by_relevance_cap": sorted(gold - set(relevance)),
            "by_production_path": sorted(gold - set(prod_combined)),
            "by_paged_path": sorted(gold - set(ranked)),
            "by_paged_path_cap": sorted(gold - set(ranked[:cap])),
        },
        "truncations": truncations,
        "failures": failures,
    }
    return result


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------
def _cell(block: Dict[str, Any]) -> str:
    return f"{block['n']} ({block['pct']:.1f}%)"


def _overall(results: List[Dict[str, Any]], cap: int) -> Dict[str, Any]:
    total_gold = sum(r["gold_pmids"] for r in results)

    def agg(path: Sequence[str]) -> Dict[str, Any]:
        n = 0
        for r in results:
            node: Any = r
            for key in path:
                node = node[key]
            n += node["n"]
        return {"n": n, "pct": round(100.0 * n / total_gold, 1) if total_gold else 0.0}

    return {
        "gene": "ALL",
        "gold_pmids": total_gold,
        "union_size": sum(r["union_size"] for r in results),
        "union_over_cap": sum(r["union_size"] for r in results) - cap * len(results),
        "found_union": agg(["found_union"]),
        "found_lexical_cap": agg(["found_lexical_cap"]),
        "found_relevance_cap": agg(["found_relevance_cap"]),
        "europepmc": {
            "found": agg(["europepmc", "found"]),
            "additional_over_union": agg(["europepmc", "additional_over_union"]),
            "additional_over_lexical_cap": agg(
                ["europepmc", "additional_over_lexical_cap"]
            ),
            "genes_failed": [
                r["gene"] for r in results if r["europepmc"]["status"] != "ok"
            ],
        },
        "pubmind": {
            "found": agg(["pubmind", "found"]),
            "additional_over_union": agg(["pubmind", "additional_over_union"]),
            "additional_over_lexical_cap": agg(
                ["pubmind", "additional_over_lexical_cap"]
            ),
            "genes_failed": [
                r["gene"] for r in results if r["pubmind"]["status"] != "ok"
            ],
        },
        "production_path": {
            "found_pubmed_only": agg(["production_path", "found_pubmed_only"]),
            "found_combined": agg(["production_path", "found_combined"]),
        },
        "paged_path": {
            "pubmed_union_size": sum(
                r["paged_path"]["pubmed_union_size"] for r in results
            ),
            "found_pubmed_only": agg(["paged_path", "found_pubmed_only"]),
            "combined_size": sum(r["paged_path"]["combined_size"] for r in results),
            "found_combined": agg(["paged_path", "found_combined"]),
            "combined_size_cap": sum(
                r["paged_path"]["combined_size_cap"] for r in results
            ),
            "found_combined_cap": agg(["paged_path", "found_combined_cap"]),
            "combined_size_ceiling": sum(
                r["paged_path"]["combined_size_ceiling"] for r in results
            ),
            "found_combined_ceiling": agg(["paged_path", "found_combined_ceiling"]),
        },
        "pmids_to_filtering": {
            key: sum(r["pmids_to_filtering"][key] for r in results)
            for key in (
                "former_production_path",
                "paged_uncapped",
                "paged_with_ceiling",
            )
        },
        "cost_of_lexical_cut": {
            "n": agg(["found_union"])["n"] - agg(["found_lexical_cap"])["n"],
            "pct_points": round(
                agg(["found_union"])["pct"] - agg(["found_lexical_cap"])["pct"], 1
            ),
        },
    }


def write_markdown(
    path: Path,
    results: List[Dict[str, Any]],
    overall: Dict[str, Any],
    *,
    cap: int,
    ceiling: int,
    retmax: int,
    template: List[str],
    query_config: Dict[str, Any],
    settings_note: Dict[str, Any],
    cache_dir_text: str,
    today: str,
    ncbi_calls: int,
    cached_calls: int,
    had_key: bool,
) -> None:
    rows = results + [overall]
    lines: List[str] = []
    lines.append(f"# PubMed discovery coverage of the mixed-gold inventory — {today}")
    lines.append("")
    lines.append(
        "Does GVF's literature discovery even *list* the papers the gold standard was built from, "
        f"and what does a {cap:,}-PMID cap cost? $0, no LLM, network only. "
        f"Query configuration: {query_config['label']}."
    )
    lines.append("")
    lines.append("## Before and after reading every hit")
    lines.append("")
    lines.append(
        "| Gene | Gold PMIDs | PubMed hits, every query read to the end "
        f"| Former path: PMIDs kept → gold found (retmax {cap:,}/query, lexical cuts, ∪ PubMind) "
        "| Current path, no cap: PMIDs → gold found "
        f"| Current path, cap {cap:,} (query support, oldest first): gold found "
        f"| Current path, cap {ceiling:,}: PMIDs → gold found |"
    )
    lines.append("|---|---:|---:|---:|---:|---:|---:|")
    for r in rows:
        is_all = r["gene"] == "ALL"
        label = f"**{r['gene']}**" if is_all else r["gene"]
        paged = r["paged_path"]
        sizes = r["pmids_to_filtering"]
        lines.append(
            f"| {label} | {r['gold_pmids']} | {paged['pubmed_union_size']:,} "
            f"| {sizes['former_production_path']:,} → {_cell(r['production_path']['found_combined'])} "
            f"| {sizes['paged_uncapped']:,} → {_cell(paged['found_combined'])} "
            f"| {_cell(paged['found_combined_cap'])} "
            f"| {sizes['paged_with_ceiling']:,} → {_cell(paged['found_combined_ceiling'])} |"
        )
    lines.append("")
    lines.append(
        "PMIDs are the merged set handed to Tier 1/Tier 2 filtering, abstract fetch and harvest. "
        "The current path unions every hit of the five queries with PubMind and orders the set with "
        "`gene_literature.discovery.rank_discovered_pmids`; a cap keeps a prefix of that order."
    )
    lines.append("")
    lines.append("## Relevance-sorted replay")
    lines.append("")
    lines.append(
        "| Gene | Gold PMIDs | Union size (5 queries, relevance, ≤9,999 each) | Found: union, no cut "
        f"| Found: lexical sort, first {cap:,} (former rule) | Found: relevance round-robin, first {cap:,} "
        "| +Europe PMC (beyond union) | +PubMind (beyond union) "
        f"| Former path (default sort, retmax {cap:,}/query, lexical cut, ∪ PubMind, lexical cut) |"
    )
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in rows:
        is_all = r["gene"] == "ALL"
        epmc_cell = _cell(r["europepmc"]["additional_over_union"])
        pm_cell = _cell(r["pubmind"]["additional_over_union"])
        if is_all:
            if r["europepmc"]["genes_failed"]:
                epmc_cell += " †"
            if r["pubmind"]["genes_failed"]:
                pm_cell += " ‡"
        else:
            if r["europepmc"]["status"] != "ok":
                epmc_cell = "failed †"
            if r["pubmind"]["status"] != "ok":
                pm_cell = "failed ‡"
        prod_cell = _cell(r["production_path"]["found_combined"])
        if not is_all and not r["production_path"]["pubmind_included"]:
            prod_cell += " ‡"
        union_cell = f"{r['union_size']:,}"
        if not is_all:
            union_cell += f" ({r['union_over_cap']:+,} vs {cap:,})"
        label = f"**{r['gene']}**" if is_all else r["gene"]
        lines.append(
            f"| {label} | {r['gold_pmids']} | {union_cell} | {_cell(r['found_union'])} "
            f"| {_cell(r['found_lexical_cap'])} | {_cell(r['found_relevance_cap'])} "
            f"| {epmc_cell} | {pm_cell} | {prod_cell} |"
        )
    lines.append("")
    lines.append(
        "Percentages are of that gene's gold PMIDs (overall row: of all "
        f"{overall['gold_pmids']:,} gold PMIDs; its union size is the sum of per-gene unions). "
        "`+Europe PMC` / `+PubMind` count gold PMIDs that source returned and the PubMed union did not; "
        "their raw hit counts and overlap with the lexical cut are in the JSON. "
        "† Europe PMC failed or was skipped for that gene. ‡ PubMind failed or timed out for that gene, so "
        "the former-path cell for it is PubMed-only."
    )
    lines.append("")
    lines.append("## Reading")
    lines.append("")
    paged = overall["paged_path"]
    sizes = overall["pmids_to_filtering"]
    lines.append(
        f"- Reading every hit and keeping all of them finds {_cell(paged['found_combined'])} of gold "
        f"with PubMind merged, against {_cell(overall['production_path']['found_combined'])} on the "
        f"former path; the merged set grows from {sizes['former_production_path']:,} to "
        f"{sizes['paged_uncapped']:,} PMIDs across these genes."
    )
    per_gene = ", ".join(
        f"{r['gene']} {r['pmids_to_filtering']['former_production_path']:,}→"
        f"{r['pmids_to_filtering']['paged_uncapped']:,}"
        for r in results
    )
    lines.append(
        f"- PMIDs sent to filtering per gene (former → current, no cap): {per_gene}."
    )
    lines.append(
        f"- With the cap at {cap:,}, the current order keeps {_cell(paged['found_combined_cap'])} of gold "
        f"(lexical order on the relevance union: {_cell(overall['found_lexical_cap'])}; relevance round-robin: "
        f"{_cell(overall['found_relevance_cap'])})."
    )
    cost = overall["cost_of_lexical_cut"]
    lines.append(
        f"- On the relevance replay the lexical cut alone costs {cost['n']} gold papers "
        f"({cost['pct_points']:.1f} points of coverage)."
    )
    over = [r for r in results if r["paged_path"]["combined_size"] > cap]
    lines.append(
        f"- {len(over)} of {len(results)} genes have a merged set larger than {cap:,}: "
        + (
            ", ".join(
                f"{r['gene']} ({r['paged_path']['combined_size']:,})" for r in over
            )
            or "none"
        )
        + "."
    )
    lines.append("")
    lines.append("## Methods")
    lines.append("")
    lines.append(
        f"Script: `scripts/recall_audit/discovery_gold_coverage.py`, run {today}. Gold: every row of "
        f"`benchmarks/evaluation_tiers/mixed_gold/inventory.tsv` regardless of `status` "
        f"({overall['gold_pmids']:,} distinct gene–PMID pairs). Queries are built with "
        "`gene_literature.discovery.build_gene_keyword_queries(gene, synonyms=..., disease=None, "
        f"disease_terms=...)`; {query_config['label']}. Query template without synonyms or a disease "
        "clause (GENE substituted):"
    )
    lines.append("")
    for i, q in enumerate(template):
        lines.append(f"{i}. `{q}`")
    lines.append("")
    for gene, synonyms in query_config["synonyms_by_gene"].items():
        if synonyms:
            lines.append(f"- {gene} synonyms: {', '.join(synonyms)}")
    for gene, terms in query_config["disease_terms_by_gene"].items():
        if terms:
            lines.append(f"- {gene} disease clause terms: {', '.join(terms)}")
    lines.append("")
    lines.append(
        "Each query was fetched three ways, cached per query under "
        f"`{cache_dir_text}`: with `utils.pubmed_utils.query_pubmed_with_entrez(query, max_results={retmax:,}, "
        'sort="relevance")` plus a `retmax=0` probe for the total hit count (`<GENE>_<i>.json`); with no `sort` '
        f"and `max_results={cap:,}` (`<GENE>_<i>_default{cap}.json`), which is what the former `PubMedClient.search` "
        "sent, so PubMed returned its default order (most recent first); and with the current "
        "`gene_literature.pubmed_client.PubMedClient.search`, which reads every hit, paging with `retstart` and "
        "splitting a query with more than 9,999 hits into PMID ranges (`<GENE>_<i>_all.json`). "
        f"Former rules: (b) `sorted(union)[:{cap:,}]`; (c) round-robin by rank position across the five relevance "
        "lists, first-seen order, cut at the same cap; former path = default-sort lists → union → "
        f"`sorted()[:{cap:,}]` → union PubMind → `sorted()[:{cap:,}]`. Current path = every hit of every query → "
        "union PubMind → `rank_discovered_pmids` (number of queries returning the PMID, then oldest PMID) → "
        f"prefix of length cap. Europe PMC: `utils.pubmed_utils.query_europepmc(gene, max_results={cap:,})` "
        f"(`USE_EUROPEPMC` default is {settings_note['use_europepmc']}; not part of either path). PubMind: "
        "`gene_literature.pubmind_fetcher.PubMindFetcher(email).fetch_pmids_for_gene(gene)` in a daemon thread "
        f"with a {PUBMIND_BUDGET_SECONDS:.0f} s budget per gene, or its cached response (`USE_PUBMIND` default is "
        f"{settings_note['use_pubmind']}). `max_papers_per_source` resolved to {settings_note['max_papers_per_source']:,} "
        f"from `config.settings.get_settings()`; cap used here {cap:,}. NCBI pacing: {'0.11' if had_key else '0.34'} s "
        f"between calls ({'with' if had_key else 'without'} an API key; {ncbi_calls} E-utilities calls live in this "
        f"invocation, {cached_calls} implied by the cached responses the numbers rest on; 0 LLM calls, $0). "
        "Credentials were read from the shell environment and are not recorded anywhere."
    )
    lines.append("")
    all_trunc = [t for r in results for t in r["truncations"]]
    all_fail = [f for r in results for f in r["failures"]]
    lines.append("## Truncations and failures")
    lines.append("")
    if all_trunc:
        lines.append(
            f"Queries whose hit count exceeded what was read: the relevance-sorted replay stops at {retmax:,} "
            "PMIDs per query; the current client reads every hit, so a shortfall there means records changed "
            "while paging:"
        )
        lines.append("")
        for t in all_trunc:
            lines.append(f"- {t}")
    else:
        lines.append(f"- No query exceeded the {retmax:,} `retmax` ceiling.")
    lines.append("")
    if all_fail:
        lines.append("Failures (recorded, run continued):")
        lines.append("")
        for f in all_fail:
            lines.append(f"- {f}")
    else:
        lines.append("- No network failures.")
    lines.append("")
    lines.append(
        "## Per-gene gold PMIDs the current path never returns (every hit ∪ PubMind)"
    )
    lines.append("")
    for r in results:
        missed = r["missed"]["by_paged_path"]
        if missed:
            shown = ", ".join(missed[:40]) + (
                f", … (+{len(missed) - 40} more in JSON)" if len(missed) > 40 else ""
            )
            lines.append(f"- {r['gene']} ({len(missed)}): {shown}")
        else:
            lines.append(f"- {r['gene']}: none")
    lines.append("")
    lines.append(
        "Per-gene numbers, per-query hit counts, and every miss list: `discovery_gold_coverage.json` beside this file."
    )
    lines.append("")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# Query configuration
# ---------------------------------------------------------------------------
def resolve_synonyms(
    gene: str, email: str, api_key: Optional[str], cache_dir: Path, offline: bool
) -> List[str]:
    """The synonyms ``gvf-run`` resolves for ``gene`` (cached per gene)."""
    cache_path = cache_dir / f"{gene}_synonyms_gvf_run.json"
    cached = _read_cache(cache_path)
    if cached and isinstance(cached.get("synonyms"), list):
        return [str(s) for s in cached["synonyms"]]
    if offline:
        raise SystemExit(f"{gene}: synonyms not cached and --offline set")
    from pipeline.steps import discover_synonyms

    result = discover_synonyms(gene, email, api_key=api_key)
    if not result.success:
        raise SystemExit(f"{gene}: synonym lookup failed: {result.error}")
    synonyms = [str(s) for s in result.data.get("synonyms", [])]
    _write_cache(
        cache_path,
        {
            "gene": gene,
            "synonyms": synonyms,
            "source": "pipeline.steps.discover_synonyms",
            "fetched_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        },
    )
    return synonyms


def manual_disease_terms(gene: str) -> List[str]:
    """The curated default disease aliases ``gvf-run`` puts in the disease clause."""
    return list(MANUAL_DISEASE_ALIASES.get(gene.upper(), {}).get("DEFAULT", []))


def clingen_csv(cache_dir: Path, offline: bool) -> str:
    """ClinGen's gene-validity CSV export, downloaded once and cached.

    Downloaded with ``requests`` (certifi's CA bundle): where Python's default
    CA file lacks ClinGen's root, ``disease_context``'s own ``urllib`` fetch
    fails certificate verification and ``gvf-run`` runs without ClinGen labels.
    """
    path = cache_dir / "clingen_gene_validity.csv"
    if path.exists():
        return path.read_text(encoding="utf-8")
    if offline:
        raise SystemExit("ClinGen gene-validity CSV not cached and --offline set")
    import requests

    response = requests.get(disease_context.CLINGEN_GENE_VALIDITY_CSV_URL, timeout=120)
    response.raise_for_status()
    text = response.content.decode("utf-8-sig", errors="replace")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return text


def production_disease_terms(gene: str, csv_text: str) -> Tuple[List[str], List[str]]:
    """The disease terms ``gvf-run`` builds for ``gene`` with no ``--disease``.

    Runs ``build_gene_disease_context`` itself, reading ClinGen's rows from
    ``csv_text`` instead of the network. Returns the terms and the ClinGen
    labels among them.
    """
    original = disease_context.fetch_clinigen_gene_validity_curations

    def cached(gene_symbol: str, *, timeout_s: int = 30) -> list:
        return disease_context.parse_clinigen_gene_validity_csv(csv_text, gene_symbol)

    disease_context.fetch_clinigen_gene_validity_curations = cached  # type: ignore[assignment]
    try:
        context = disease_context.build_gene_disease_context(
            gene, None, include_all_clinigen_phenotypes=False
        )
    finally:
        disease_context.fetch_clinigen_gene_validity_curations = original  # type: ignore[assignment]
    labels = [c.disease_label for c in context.selected_clinigen_curations]
    return list(context.disease_terms), labels


# ---------------------------------------------------------------------------
# Disease union comparison (--compare-union)
# ---------------------------------------------------------------------------
_RANGED_TERM = re.compile(r"\((?P<base>.*)\) AND (?P<low>\d+):(?P<high>\d+)\[uid\]")
VARIANT_LANGUAGE = "(variant OR mutation OR polymorphism)"
ABSTRACT_FETCH_CHUNK = 1_000
ABSTRACT_FETCH_WORKERS = 3


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class HitStore:
    """Every hit of a PubMed query, read by the production ``PubMedClient``.

    Cached by query text under ``<cache>/queries/``. A response an earlier run
    of this script cached as ``*_all.json`` (every hit of one query) is used
    when its query text matches.
    """

    def __init__(self, cache_dir: Path, ncbi: Optional[NCBI]) -> None:
        self.cache_dir = cache_dir
        self.root = cache_dir / "queries"
        self.ncbi = ncbi
        self._legacy: Optional[Dict[str, Path]] = None
        self._memo: Dict[str, Dict[str, Any]] = {}
        self.live_queries = 0

    def _path(self, query: str) -> Path:
        digest = hashlib.sha1(query.encode("utf-8")).hexdigest()[:20]
        return self.root / f"{digest}.json"

    def _legacy_index(self) -> Dict[str, Path]:
        if self._legacy is None:
            index: Dict[str, Path] = {}
            for path in sorted(self.cache_dir.rglob("*_all.json")):
                payload = _read_cache(path)
                if (
                    payload
                    and payload.get("query")
                    and payload.get("pmids") is not None
                    and not payload.get("error")
                ):
                    index.setdefault(payload["query"], path)
            self._legacy = index
        return self._legacy

    def get(self, query: str) -> Dict[str, Any]:
        if query in self._memo:
            return self._memo[query]
        path = self._path(query)
        cached = _read_cache(path)
        if (
            cached
            and cached.get("query") == query
            and cached.get("pmids") is not None
            and not cached.get("error")
        ):
            self._memo[query] = cached
            return cached
        legacy = self._legacy_index().get(query)
        if legacy is not None:
            payload = _read_cache(legacy) or {}
            entry = {
                "query": query,
                "pmids": [str(p) for p in payload["pmids"]],
                "error": None,
                "fetched_at": payload.get("fetched_at"),
                "copied_from": legacy.name,
            }
            _write_cache(path, entry)
            self._memo[query] = entry
            return entry
        if self.ncbi is None:
            return {
                "query": query,
                "pmids": None,
                "error": "not cached and --offline set",
            }
        before = self.ncbi.client.requests
        pmids, error = self.ncbi.search_all(query)
        self.live_queries += 1
        entry = {
            "query": query,
            "pmids": pmids,
            "error": error,
            "requests_live": self.ncbi.client.requests - before,
            "fetched_at": _now(),
        }
        if error is None:
            _write_cache(path, entry)
            self._memo[query] = entry
        print(
            f"    fetched {len(pmids) if pmids is not None else 'FAILED'} PMIDs "
            f"in {entry['requests_live']} requests: {query[:110]}",
            file=sys.stderr,
            flush=True,
        )
        return entry


class CountStore:
    """PubMed record counts from the production ``SynonymFinder.count_pubmed_records``.

    Cached by term in ``<cache>/pubmed_counts.json``; ``calls`` counts every
    lookup, cached or live, so a caller can tell how many requests production
    would send.
    """

    def __init__(
        self, cache_dir: Path, email: str, api_key: Optional[str], offline: bool
    ) -> None:
        self.path = cache_dir / "pubmed_counts.json"
        self.counts: Dict[str, int] = (
            json.loads(self.path.read_text()) if self.path.exists() else {}
        )
        self.finder = (
            None if offline else SynonymFinder(email=email, api_key=api_key or None)
        )
        self.live = 0

    def count(self, term: str) -> int:
        if term in self.counts:
            return self.counts[term]
        if self.finder is None:
            raise RuntimeError(f"PubMed count not cached and --offline set: {term}")
        value = self.finder.count_pubmed_records(term)
        self.live += 1
        self.counts[term] = value
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.counts, indent=1, sort_keys=True))
        return value


class _ReplayESearch(PubMedClient):
    """The production client answered from a known hit list.

    ``replies`` counts the ESearch requests ``PubMedClient.search`` sends for
    that query when nothing fails: pages, range counts and range reads.
    """

    def __init__(self, pmids: Iterable[str]) -> None:
        super().__init__(api_key=None, email=None, max_requests=1_000_000)
        self._hits = sorted({int(p) for p in pmids}, reverse=True)
        self.replies = 0

    def _throttle(self) -> None:
        return None

    def _open(self, request: urllib.request.Request) -> str:
        self.replies += 1
        params = dict(
            urllib.parse.parse_qsl(urllib.parse.urlsplit(request.full_url).query)
        )
        ranged = _RANGED_TERM.fullmatch(params["term"])
        hits = self._hits
        if ranged:
            low, high = int(ranged["low"]), int(ranged["high"])
            hits = [p for p in hits if low <= p <= high]
        retstart = int(params.get("retstart", 0))
        retmax = int(params.get("retmax", 20))
        window = hits[:ESEARCH_MAX_RECORDS][retstart : retstart + retmax]
        return json.dumps(
            {
                "esearchresult": {
                    "count": str(len(hits)),
                    "idlist": [str(p) for p in window],
                }
            }
        )


def production_requests(query: str, pmids: Sequence[str]) -> int:
    """ESearch requests ``PubMedClient.search`` sends to read ``pmids`` for ``query``."""
    client = _ReplayESearch(pmids)
    client.search(query)
    return client.replies


_TEXT_RECORD_PMID = re.compile(r"^PMID: *(\d+)", re.MULTILINE)


def split_text_records(reply: str, pmids: Sequence[str]) -> Dict[str, str]:
    """Each requested PMID's record in one batched PubMed text reply.

    PubMed numbers the records 1, 2, ... and gives each one ``PMID:`` line,
    but every 60 records it glues the next record's number onto the last line
    of the one before, its ``PMID:`` line included ("[Indexed for
    MEDLINE]61. J Cardiovasc...", "PMID: 20301690121. Ocul Immunol...").
    ``harvesting.abstracts.split_abstract_records`` requires a blank line
    before every number, so it rejects any reply of more than 60 records and
    ``fetch_abstract_texts`` fetches all of its PMIDs one at a time instead.
    Here record n + 1 starts at the first ``"n+1. "`` after record n's
    ``PMID:`` line; when the next number is glued onto that line, the PMID is
    the requested one the digits start with. A record without exactly one
    ``PMID:`` line, or for a PMID not requested or already seen, is left out,
    as is every PMID the reply omits.
    """
    body = reply.strip()
    if not body.startswith("1. "):
        return {}
    wanted = set(pmids)
    records: Dict[str, str] = {}
    start, number = 0, 1
    while True:
        line = _TEXT_RECORD_PMID.search(body, start)
        if line is None:
            return records
        digits, marker = line.group(1), str(number + 1)
        glued = (
            digits not in wanted
            and digits.endswith(marker)
            and digits[: -len(marker)] in wanted
        )
        if glued:
            following = line.start(1) + len(digits) - len(marker)
        else:
            following = body.find(f"{marker}. ", line.end())
        end = following if following >= 0 else len(body)
        record = body[start:end].rstrip()
        found = _TEXT_RECORD_PMID.findall(record)
        if len(found) == 1 and found[0] in wanted and found[0] not in records:
            records[found[0]] = record
        if following < 0:
            return records
        start, number = following, number + 1


def fetch_text_records(
    pmids: Sequence[str], email: Optional[str]
) -> Dict[str, Optional[str]]:
    """Each PMID's PubMed text record, None when PubMed returns none.

    The requests ``fetch_abstract_texts`` sends: one EFetch per
    ``EFETCH_BATCH_SIZE`` PMIDs, split with ``split_text_records``, and
    ``fetch_paper_abstract`` for each PMID a batch did not supply.
    """
    from harvesting.abstracts import EFETCH_BATCH_SIZE, _efetch_abstract_text
    from utils.pubmed_utils import fetch_paper_abstract

    texts: Dict[str, Optional[str]] = {}
    for offset in range(0, len(pmids), EFETCH_BATCH_SIZE):
        batch = [str(p) for p in pmids[offset : offset + EFETCH_BATCH_SIZE]]
        try:
            records = split_text_records(
                _efetch_abstract_text(batch, email=email) or "", batch
            )
        except Exception:  # noqa: BLE001 - every PMID is fetched alone instead
            records = {}
        for pmid in batch:
            texts[pmid] = records.get(pmid) or fetch_paper_abstract(pmid, email=email)
    return texts


class AbstractStore:
    """PubMed text records (citation and abstract) as ``gvf-run`` reads them.

    Fetched with ``fetch_text_records`` and cached zlib-compressed in
    ``<cache>/abstracts.sqlite``; a PMID PubMed returned nothing for is cached
    as unavailable.
    """

    def __init__(self, cache_dir: Path, email: str, offline: bool) -> None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(cache_dir / "abstracts.sqlite")
        self.db.execute(
            "CREATE TABLE IF NOT EXISTS abstracts "
            "(pmid TEXT PRIMARY KEY, text BLOB, fetched_at TEXT)"
        )
        self.email = email
        self.offline = offline
        self.live_pmids = 0

    def missing(self, pmids: Iterable[str]) -> List[str]:
        have = {row[0] for row in self.db.execute("SELECT pmid FROM abstracts")}
        return sorted({p for p in pmids if p not in have}, key=int)

    def fetch(self, pmids: Sequence[str]) -> None:
        if not pmids:
            return
        if self.offline:
            raise SystemExit(
                f"{len(pmids):,} PubMed text records not cached and --offline set"
            )
        chunks = [
            list(pmids[i : i + ABSTRACT_FETCH_CHUNK])
            for i in range(0, len(pmids), ABSTRACT_FETCH_CHUNK)
        ]
        print(
            f"  fetching {len(pmids):,} PubMed text records in {len(chunks)} chunks",
            file=sys.stderr,
            flush=True,
        )
        done = 0
        with ThreadPoolExecutor(max_workers=ABSTRACT_FETCH_WORKERS) as pool:
            for texts in pool.map(
                lambda chunk: fetch_text_records(chunk, self.email), chunks
            ):
                stamp = _now()
                self.db.executemany(
                    "INSERT OR REPLACE INTO abstracts VALUES (?, ?, ?)",
                    [
                        (
                            pmid,
                            zlib.compress(text.encode("utf-8")) if text else None,
                            stamp,
                        )
                        for pmid, text in texts.items()
                    ],
                )
                self.db.commit()
                done += len(texts)
                self.live_pmids += len(texts)
                print(
                    f"    {done:,}/{len(pmids):,} text records cached",
                    file=sys.stderr,
                    flush=True,
                )

    def tier1(
        self, pmids: Iterable[str], min_keyword_matches: int
    ) -> Tuple[Dict[str, bool], Set[str]]:
        """``pipeline.filters.KeywordFilter`` on each PMID's cached text record.

        ``filter_papers`` hands the filter the text record ``fetch_abstracts``
        saved as the abstract; a PMID without one passes (Tier 1 fails open).
        Returns the decisions and the PMIDs that had no text record.
        """
        from pipeline.filters import KeywordFilter
        from utils.models import FilterDecision, Paper

        keyword_filter = KeywordFilter(min_keyword_matches=min_keyword_matches)
        wanted = set(pmids)
        decisions: Dict[str, bool] = {}
        unavailable: Set[str] = set()
        for pmid, blob in self.db.execute("SELECT pmid, text FROM abstracts"):
            if pmid not in wanted:
                continue
            text = zlib.decompress(blob).decode("utf-8") if blob else None
            if not text:
                unavailable.add(pmid)
            result = keyword_filter.filter(Paper(pmid=pmid, abstract=text))
            decisions[pmid] = result.decision is FilterDecision.PASS
        return decisions, unavailable


# Discovery configurations: (key, label, baseline key, uses the synonym checks).
# A configuration's "new" PMIDs are those its baseline does not discover.
UNION_CONFIGS: Tuple[Tuple[str, str, str, bool], ...] = (
    (
        "restrict",
        "(a) restrict scope, production disease terms (manual + ClinGen)",
        "restrict",
        False,
    ),
    (
        "union4",
        "(b) union scope: (a) ranked first, then 4 keyword lanes without the "
        "clause, checked synonyms",
        "restrict",
        True,
    ),
    (
        "union4_flat",
        "(b)'s queries ranked by one count over all of them (the first pass)",
        "restrict",
        True,
    ),
    (
        "union4_distinct",
        "(b)'s queries, an open lane and its restricted twin counted once, "
        "a disease term breaking ties",
        "restrict",
        True,
    ),
    (
        "union4_distinct_pubmind",
        "as `union4_distinct`, PubMind breaking ties as a disease term does",
        "restrict",
        True,
    ),
    (
        "union5",
        "(a) ranked first, then all 5 queries without the clause, checked synonyms",
        "restrict",
        True,
    ),
    (
        "union4_unchecked",
        "(a) ranked first, then 4 keyword lanes without the clause, every synonym",
        "restrict",
        False,
    ),
    (
        "union4_symbol_only",
        "(a) ranked first, then 4 keyword lanes without the clause, the symbol "
        "alone (every count failed)",
        "restrict",
        False,
    ),
    (
        "union4_checked_both",
        "checked synonyms in both tiers (5 restricted, then 4 open)",
        "restrict",
        True,
    ),
    (
        "restrict_manual",
        "(a) with the manual disease terms only (ClinGen fetch failed)",
        "restrict_manual",
        False,
    ),
    (
        "union4_manual",
        "(b) with the manual disease terms only",
        "restrict_manual",
        True,
    ),
    (
        "open5_all",
        "no disease terms, restrict scope: 5 queries, every synonym",
        "open5_all",
        False,
    ),
    (
        "open5_tiered",
        "no disease terms, union scope: 5 queries with the checked synonyms "
        "ranked first, then 5 naming only the dropped ones",
        "open5_all",
        True,
    ),
    (
        "open5_checked",
        "no disease terms: 5 queries, checked synonyms, dropped ones not "
        "searched (the first pass)",
        "open5_all",
        True,
    ),
)
UNION_DEFAULT_CONFIG = "union4"
# How a configuration ranks its PMIDs under a cap. "tiered" (default) is
# production's rank_discovered_pmids over the first and second tiers; "flat"
# counts every query alike; "distinct" counts an open lane and its restricted
# twin as one lane and ranks a PMID a restricted query returned first among
# equal counts; "distinct_pubmind" also ranks a PubMind PMID first there.
UNION_RANKING: Dict[str, str] = {
    "union4_flat": "flat",
    "union4_distinct": "distinct",
    "union4_distinct_pubmind": "distinct_pubmind",
}
# Caps below the default at which each configuration's kept gold is reported
# (`gvf discover` caps at 200).
SMALL_CAPS: Tuple[int, ...] = (200, 500, 1_000, 2_000)


def union_config_tiers(
    gene: str,
    synonyms: Sequence[str],
    checked: Sequence[str],
    production_terms: Sequence[str],
    manual_terms: Sequence[str],
) -> Dict[str, Tuple[List[str], List[str]]]:
    """Each configuration's PubMed queries: (first tier, second tier).

    Configurations production can run are built by
    ``build_discovery_query_tiers`` itself; the alternatives join
    ``build_gene_keyword_queries`` lanes.
    """
    syn = list(synonyms) or None
    chk = list(checked)

    def tiers(
        terms: Sequence[str], scope: str, open_synonyms=None
    ) -> Tuple[List[str], List[str]]:
        return build_discovery_query_tiers(
            gene,
            synonyms=syn,
            disease_terms=list(terms) or None,
            scope=scope,
            open_synonyms=open_synonyms,
        )

    restricted = build_gene_keyword_queries(
        gene, synonyms=syn, disease_terms=list(production_terms) or None
    )
    union4 = tiers(production_terms, "union", chk)
    open5_tiered = tiers((), "union", chk)
    return {
        "restrict": tiers(production_terms, "restrict"),
        "union4": union4,
        "union4_flat": union4,
        "union4_distinct": union4,
        "union4_distinct_pubmind": union4,
        "union5": (restricted, build_gene_keyword_queries(gene, chk or None)),
        "union4_unchecked": tiers(production_terms, "union", None),
        "union4_symbol_only": tiers(production_terms, "union", []),
        "union4_checked_both": build_discovery_query_tiers(
            gene,
            synonyms=chk or None,
            disease_terms=list(production_terms) or None,
            scope="union",
            open_synonyms=chk,
        ),
        "restrict_manual": tiers(manual_terms, "restrict"),
        "union4_manual": tiers(manual_terms, "union", chk),
        "open5_all": tiers((), "restrict"),
        "open5_tiered": open5_tiered,
        "open5_checked": (open5_tiered[0], []),
    }


def rank_distinct_lanes(
    first: Sequence[Set[str]],
    second: Sequence[Set[str]],
    pubmind: Set[str],
    *,
    pubmind_breaks_ties: bool = False,
) -> List[str]:
    """The "distinct" ranking of a union with disease terms (an alternative).

    ``first`` holds the restricted queries' hit sets (the gene query, then
    the four keyword lanes) and ``second`` the open lanes' (the four keyword
    lanes). A PMID counts each restricted query that returns it, each open
    lane whose restricted twin does not, and PubMind; among equal counts a
    PMID a restricted query returned (or, with ``pubmind_breaks_ties``,
    PubMind) ranks first, then the older.
    """
    support: Counter = Counter()
    restricted: Set[str] = set(pubmind) if pubmind_breaks_ties else set()
    for hits in first:
        support.update(hits)
        restricted |= hits
    twins = list(first[1:])
    for index, hits in enumerate(second):
        twin = twins[index] if index < len(twins) else set()
        support.update(hits - twin)
    support.update(pubmind)
    return sorted(
        support,
        key=lambda pmid: (
            -support[pmid],
            pmid not in restricted,
            int(pmid) if pmid.isdigit() else -1,
            pmid,
        ),
    )


def _shape_short(alias: str) -> bool:
    """Shape rule A: three characters or fewer."""
    return len(alias) <= 3


def _shape_letters(alias: str) -> bool:
    """Shape rule B: four or fewer characters, letters only."""
    return len(alias) <= 4 and alias.isalpha()


def _share_at_least(threshold: float) -> Callable[[Dict[str, Any]], bool]:
    def keep(row: Dict[str, Any]) -> bool:
        if not row["records"]:
            return True
        return (row["with_symbol"] or 0) / row["records"] >= threshold

    return keep


# Candidate synonym rules, each a function of one synonym row returning True
# to keep the synonym in queries without the disease clause.
ALIAS_RULES: Tuple[Tuple[str, Callable[[Dict[str, Any]], bool]], ...] = (
    ("no check: keep every synonym", lambda row: True),
    ("share >= 1% (production)", _share_at_least(0.01)),
    ("share >= 0.5%", _share_at_least(0.005)),
    ("share >= 2%", _share_at_least(0.02)),
    ("share >= 5%", _share_at_least(0.05)),
    ("shape: drop 3 characters or fewer", lambda row: not row["shape_short"]),
    ("shape: drop 4 letters or fewer", lambda row: not row["shape_letters"]),
    (
        "frequency: drop more records than the symbol",
        lambda row: (row["records_vs_symbol"] or 0) <= 1,
    ),
    (
        "frequency: drop more than 5x the symbol's records",
        lambda row: (row["records_vs_symbol"] or 0) <= 5,
    ),
    (
        "variant language: drop below 10% of records",
        lambda row: row["variant_share"] is None or row["variant_share"] >= 0.10,
    ),
    (
        "variant language: drop below 20% of records",
        lambda row: row["variant_share"] is None or row["variant_share"] >= 0.20,
    ),
)


def measure_union_gene(
    gene: str,
    gold: Set[str],
    *,
    carrier_gold: Optional[Set[str]] = None,
    hits: HitStore,
    counts: CountStore,
    synonyms: Sequence[str],
    production_terms: Sequence[str],
    manual_terms: Sequence[str],
    pubmind: Dict[str, Any],
    cap: int,
    min_symbol_share: float,
    offline: bool,
) -> Dict[str, Any]:
    """Every configuration of ``UNION_CONFIGS`` for one gene (Tier 1 added later).

    ``carrier_gold`` is the part of ``gold`` whose gold rows count at least
    one person (``load_carrier_gold``); every gold PMID when None.

    Two kinds of query have no cached hit list of their own and are answered
    from cached lists instead, since PubMed evaluates each record alone: a
    query naming only the dropped synonyms (the second tier without disease
    terms) is the every-synonym query with the same keyword clause,
    intersected with the PMIDs any of those synonyms' own queries return; a
    keyword lane naming the symbol alone is the every-synonym lane
    intersected with the symbol's own query. A cached list is used when there
    is one.
    """
    carriers = set(gold if carrier_gold is None else carrier_gold & gold)
    # The production synonym check, on cached counts; every count it asks for
    # is a request production sends.
    check_calls = 0

    def counted(term: str) -> int:
        nonlocal check_calls
        check_calls += 1
        return counts.count(term)

    checks = check_aliases_for_open_search(
        gene, list(synonyms), counted, min_symbol_share=min_symbol_share
    )
    if any(check.error for check in checks):
        raise SystemExit(
            f"{gene}: a synonym count failed ({checks[-1].error}); "
            "rerun online or fill the count cache"
        )
    check_requests = check_calls
    checked = [check.alias for check in checks if check.keep]
    dropped = [check.alias for check in checks if check.keep is False]
    config_tiers = union_config_tiers(
        gene, synonyms, checked, production_terms, manual_terms
    )

    failures: List[str] = []
    syn = list(synonyms) or None

    def cached_set(query: str) -> Optional[Set[str]]:
        entry = hits.get(query)
        return None if entry.get("pmids") is None else set(entry["pmids"])

    # Per-synonym contributions: PMIDs only that synonym matches (neither the
    # symbol nor any other synonym does).
    symbol_entry = hits.get(f"({build_gene_query(gene)})")
    if symbol_entry.get("pmids") is None:
        failures.append(f"{gene} symbol list: {symbol_entry.get('error')}")
    symbol_set = set(symbol_entry.get("pmids") or [])
    alias_sets: Dict[str, Set[str]] = {}
    for check in checks:
        if not check.records:
            alias_sets[check.alias] = set()
            continue
        entry = hits.get(f"({build_gene_query(check.alias)})")
        if entry.get("pmids") is None:
            failures.append(f"{gene} synonym {check.alias}: {entry.get('error')}")
        alias_sets[check.alias] = set(entry.get("pmids") or [])

    # Lists answered from cached lists (see the docstring).
    every_lanes = [
        cached_set(query) or set()
        for query in build_gene_keyword_queries(gene, synonyms=syn)
    ]
    named_by_dropped: Set[str] = set()
    for alias in dropped:
        named_by_dropped |= alias_sets.get(alias, set())
    derivable: Dict[str, Set[str]] = {}
    for query, lane in zip(config_tiers["open5_tiered"][1], every_lanes):
        derivable[query] = lane & named_by_dropped
    for query, lane in zip(build_gene_keyword_queries(gene), every_lanes):
        derivable[query] = lane & symbol_set

    query_sets: Dict[str, Set[str]] = {}
    query_requests: Dict[str, int] = {}
    derived: List[str] = []

    def query_set(query: str) -> Set[str]:
        if query not in query_sets:
            found = cached_set(query)
            if found is None and query in derivable:
                found = derivable[query]
                derived.append(query)
            if found is None:
                failures.append(f"{gene}: not cached ({query[:120]})")
                query_sets[query] = set()
                query_requests[query] = 0
            else:
                query_sets[query] = found
                query_requests[query] = production_requests(query, sorted(found))
        return query_sets[query]

    pubmind_ok = pubmind.get("pmids") is not None and not pubmind.get("error")
    pubmind_set: Set[str] = set(pubmind.get("pmids") or []) if pubmind_ok else set()
    if not pubmind_ok:
        failures.append(f"{gene} PubMind: {pubmind.get('error')}")

    query_order: List[str] = []
    for key, _, _, _ in UNION_CONFIGS:
        first, second = config_tiers[key]
        query_order.extend(q for q in first + second if q not in query_order)
    configs: Dict[str, Dict[str, Any]] = {}
    for key, label, baseline, uses_checks in UNION_CONFIGS:
        first, second = config_tiers[key]
        queries = first + [q for q in second if q not in first]
        ranking = UNION_RANKING.get(key, "tiered")
        if ranking in ("distinct", "distinct_pubmind"):
            ranked = rank_distinct_lanes(
                [query_set(q) for q in first],
                [query_set(q) for q in second],
                pubmind_set,
                pubmind_breaks_ties=ranking == "distinct_pubmind",
            )
        else:
            support: Counter = Counter()
            for query in queries if ranking == "flat" else first:
                support.update(query_set(query))
            support.update(pubmind_set)
            second_support: Counter = Counter()
            if ranking == "tiered":
                for query in second:
                    second_support.update(query_set(query))
            ranked = rank_discovered_pmids(support, second_support)
        configs[key] = {
            "label": label,
            "baseline": baseline,
            "ranking": ranking,
            "query_indices": [query_order.index(q) for q in queries],
            "queries": len(queries),
            "second_tier_queries": len(queries) - len(first),
            "ranked": ranked,
            "discovered": len(ranked),
            "gold_found": len(gold & set(ranked)),
            "capped": len(ranked[:cap]),
            "gold_found_cap": len(gold & set(ranked[:cap])),
            "carrier_gold_found": len(carriers & set(ranked)),
            "carrier_gold_found_cap": len(carriers & set(ranked[:cap])),
            "esearch_requests": sum(query_requests[q] for q in queries)
            + (check_requests if uses_checks else 0),
            "esearch_requests_checks": check_requests if uses_checks else 0,
        }

    # Gold kept, and the baseline's kept PMIDs and gold lost, under each cap.
    caps = sorted({*SMALL_CAPS, cap})
    for key, _, baseline, _ in UNION_CONFIGS:
        ranked = configs[key]["ranked"]
        base = configs[baseline]["ranked"]
        by_cap: Dict[str, Dict[str, Any]] = {}
        for limit in caps:
            kept, base_kept = set(ranked[:limit]), set(base[:limit])
            by_cap[str(limit)] = {
                "gold": len(gold & kept),
                "carrier_gold": len(carriers & kept),
                "baseline_kept_lost": len(base_kept - kept),
                "baseline_pubmind_lost": len(pubmind_set & (base_kept - kept)),
                "baseline_gold_lost": sorted(gold & (base_kept - kept)),
            }
        configs[key]["caps"] = by_cap

    def union_of(queries: Iterable[str]) -> Set[str]:
        out: Set[str] = set()
        for query in queries:
            out |= query_set(query)
        return out

    restricted = union_of(
        build_gene_keyword_queries(
            gene, synonyms=syn, disease_terms=list(production_terms) or None
        )
    )
    open4_all = union_of(
        build_gene_keyword_queries(gene, synonyms=syn, include_gene_only=False)
    )
    open5_all = union_of(build_gene_keyword_queries(gene, synonyms=syn))

    symbol_records = counts.count(build_gene_query(gene))
    alias_rows: List[Dict[str, Any]] = []
    for check in checks:
        others: Set[str] = set(symbol_set)
        for other, pmids in alias_sets.items():
            if other != check.alias:
                others |= pmids
        only = alias_sets[check.alias] - others
        with_variant = (
            counts.count(f"({build_gene_query(check.alias)}) AND {VARIANT_LANGUAGE}")
            if check.records
            else 0
        )
        groups = {
            # What dropping the synonym from the open lanes removes from union4
            # with every synonym, and from a run without disease terms.
            "adds_union4": (only & open4_all) - restricted,
            "adds_open5": only & open5_all,
            # What the restricted lanes keep by naming every synonym.
            "only_in_restricted": only & restricted,
        }
        row = {
            "gene": gene,
            "alias": check.alias,
            "records": check.records,
            "with_symbol": check.with_symbol,
            "symbol_share": (
                round(check.with_symbol / check.records, 5)
                if check.records and check.with_symbol is not None
                else None
            ),
            "kept": check.keep,
            "reason": check.reason,
            "records_vs_symbol": (
                round((check.records or 0) / symbol_records, 4)
                if symbol_records
                else None
            ),
            "variant_share": (
                round(with_variant / check.records, 4) if check.records else None
            ),
            "shape_short": _shape_short(check.alias),
            "shape_letters": _shape_letters(check.alias),
            "only_pmids": len(only),
            "only_gold": sorted(gold & only),
        }
        for name, pmids in groups.items():
            row[f"{name}_pmids"] = len(pmids)
            row[f"{name}_gold"] = sorted(gold & pmids)
        alias_rows.append(row)

    # Each candidate rule, exactly: an open query loses a PMID only when every
    # name matching it is a dropped synonym; the restricted queries keep every
    # synonym.
    rules: Dict[str, Dict[str, Any]] = {}
    for name, keep in ALIAS_RULES:
        rule_dropped = [row["alias"] for row in alias_rows if not keep(row)]
        named_by_kept: Set[str] = set(symbol_set)
        for alias, pmids in alias_sets.items():
            if alias not in rule_dropped:
                named_by_kept |= pmids
        only_dropped: Set[str] = set()
        for alias in rule_dropped:
            only_dropped |= alias_sets[alias]
        only_dropped -= named_by_kept
        removed_union4 = (only_dropped & open4_all) - restricted
        removed_open5 = only_dropped & open5_all
        rules[name] = {
            "dropped": rule_dropped,
            "removed_union4_pmids": len(removed_union4),
            "removed_union4_gold": sorted(gold & removed_union4),
            "removed_open5_pmids": len(removed_open5),
            "removed_open5_gold": sorted(gold & removed_open5),
        }

    return {
        "gene": gene,
        "gold_pmids": len(gold),
        "carrier_gold_pmids": len(carriers),
        "synonyms": list(synonyms),
        "checked_synonyms": checked,
        "dropped_synonyms": dropped,
        "dropped_above_symbol": [
            check.alias
            for check in checks
            if check.keep is False
            and check.symbol_records is not None
            and (check.records or 0) > check.symbol_records
        ],
        "alias_check_requests": check_requests,
        "symbol_records": symbol_records,
        "production_terms": list(production_terms),
        "manual_terms": list(manual_terms),
        "caps": caps,
        "queries": [
            {
                "query": q,
                "pmids": len(query_sets[q]),
                "esearch_requests": query_requests[q],
                "derived": q in derived,
            }
            for q in query_order
        ],
        "derived_queries": len(derived),
        "pubmind": {
            "status": "ok" if pubmind_ok else "failed",
            "returned": len(pubmind_set),
            "gold": len(gold & pubmind_set),
        },
        "configs": configs,
        "alias_rows": alias_rows,
        "alias_rules": rules,
        "failures": failures,
        "_gold": gold,
        "_carrier_gold": carriers,
    }


def add_tier1(result: Dict[str, Any], tier1: Dict[str, bool], cap: int) -> None:
    """Tier 1 counts per configuration, and for what each adds to its baseline.

    A PMID missing from ``tier1`` counts as passing, as Tier 1 fails open.
    """
    gold: Set[str] = result["_gold"]

    def passing(pmids: Iterable[str]) -> int:
        return sum(1 for p in pmids if tier1.get(p, True))

    for config in result["configs"].values():
        base = result["configs"][config["baseline"]]
        ranked = config["ranked"]
        found_all, found_cap = set(ranked), set(ranked[:cap])
        config["tier1_pass"] = passing(found_all)
        config["tier1_pass_cap"] = passing(found_cap)
        for suffix, found, reference in (
            ("", found_all, set(base["ranked"])),
            ("_cap", found_cap, set(base["ranked"][:cap])),
        ):
            new = found - reference
            new_gold = new & gold
            new_other = new - gold
            config[f"new{suffix}"] = len(new)
            config[f"new_gold{suffix}"] = len(new_gold)
            config[f"new_gold_tier1{suffix}"] = passing(new_gold)
            config[f"new_other{suffix}"] = len(new_other)
            config[f"new_other_tier1{suffix}"] = passing(new_other)
            config[f"new_gold_pmids{suffix}"] = sorted(new_gold)
            config[f"new_carrier_gold{suffix}"] = len(
                new_gold & result["_carrier_gold"]
            )
            config[f"lost_gold{suffix}"] = sorted(gold & (reference - found))


_SUM_KEYS = (
    "queries",
    "discovered",
    "gold_found",
    "capped",
    "gold_found_cap",
    "carrier_gold_found",
    "carrier_gold_found_cap",
    "esearch_requests",
    "esearch_requests_checks",
    "tier1_pass",
    "tier1_pass_cap",
    "new",
    "new_gold",
    "new_gold_tier1",
    "new_carrier_gold",
    "new_other",
    "new_other_tier1",
    "new_cap",
    "new_gold_cap",
    "new_gold_tier1_cap",
    "new_carrier_gold_cap",
    "new_other_cap",
    "new_other_tier1_cap",
)


def union_overall(results: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
    overall: Dict[str, Dict[str, Any]] = {}
    for key, label, baseline, _ in UNION_CONFIGS:
        row: Dict[str, Any] = {"label": label, "baseline": baseline}
        for name in _SUM_KEYS:
            values = [r["configs"][key].get(name) for r in results]
            row[name] = sum(values) if all(v is not None for v in values) else None
        row["lost_gold"] = sum(len(r["configs"][key]["lost_gold"]) for r in results)
        row["lost_gold_cap"] = sum(
            len(r["configs"][key]["lost_gold_cap"]) for r in results
        )
        row["esearch_requests_added"] = row["esearch_requests"] - sum(
            r["configs"][baseline]["esearch_requests"] for r in results
        )
        row["caps"] = {
            limit: {
                "gold": sum(r["configs"][key]["caps"][limit]["gold"] for r in results),
                "carrier_gold": sum(
                    r["configs"][key]["caps"][limit]["carrier_gold"] for r in results
                ),
                "baseline_kept_lost": sum(
                    r["configs"][key]["caps"][limit]["baseline_kept_lost"]
                    for r in results
                ),
                "baseline_pubmind_lost": sum(
                    r["configs"][key]["caps"][limit]["baseline_pubmind_lost"]
                    for r in results
                ),
                "baseline_gold_lost": sum(
                    len(r["configs"][key]["caps"][limit]["baseline_gold_lost"])
                    for r in results
                ),
            }
            for limit in results[0]["configs"][key]["caps"]
        }
        overall[key] = row
    return overall


def _pct(n: int, d: int) -> str:
    return f"{100.0 * n / d:.1f}%" if d else "n/a"


def union_tables(
    results: List[Dict[str, Any]],
    overall: Dict[str, Dict[str, Any]],
    *,
    cap: int,
    min_symbol_share: float,
    tier1_done: bool,
) -> str:
    """Markdown tables for the evidence folder."""
    total_gold = sum(r["gold_pmids"] for r in results)
    total_carrier_gold = sum(r["carrier_gold_pmids"] for r in results)
    lines: List[str] = []

    def t1(value: Optional[int]) -> str:
        return f"{value:,}" if tier1_done and value is not None else "n/a"

    lines.append(f"### All {len(results)} genes, by configuration")
    lines.append("")
    lines.append(
        "| Configuration | Queries | PMIDs discovered | Gold found, no cap "
        f"| PMIDs kept, cap {cap:,} | Gold found, cap {cap:,} "
        "| Carrier gold found, no cap / cap "
        "| Pass Tier 1, no cap | Pass Tier 1, cap | ESearch requests (added vs baseline) |"
    )
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for key, label, baseline, _ in UNION_CONFIGS:
        row = overall[key]
        added = (
            ""
            if baseline == key
            else f" ({row['esearch_requests_added']:+,} vs `{baseline}`)"
        )
        lines.append(
            f"| `{key}`: {label} | {row['queries']} | {row['discovered']:,} "
            f"| {row['gold_found']:,} ({_pct(row['gold_found'], total_gold)}) "
            f"| {row['capped']:,} "
            f"| {row['gold_found_cap']:,} ({_pct(row['gold_found_cap'], total_gold)}) "
            f"| {row['carrier_gold_found']:,} / {row['carrier_gold_found_cap']:,} "
            f"| {t1(row['tier1_pass'])} | {t1(row['tier1_pass_cap'])} "
            f"| {row['esearch_requests']:,}{added} |"
        )
    lines.append("")
    lines.append(
        f"Gold: {total_gold:,} gene–PMID pairs, of which {total_carrier_gold:,} have a "
        "gold row counting at least one carrier, affected or unaffected person "
        "(carrier gold)."
    )
    lines.append("")

    limits = list(overall[UNION_DEFAULT_CONFIG]["caps"])
    lines.append(
        "### Gold kept under each PMID cap (baseline-kept gold the configuration loses)"
    )
    lines.append("")
    lines.append(
        "| Configuration | Baseline | Ranking | "
        + " | ".join(f"Cap {int(limit):,}" for limit in limits)
        + " |"
    )
    lines.append("|---|---|---|" + "---:|" * len(limits))
    for key, _, baseline, _ in UNION_CONFIGS:
        row = overall[key]
        cells = [
            f"{row['caps'][limit]['gold']:,} ({row['caps'][limit]['baseline_gold_lost']:,})"
            for limit in limits
        ]
        lines.append(
            f"| `{key}` | `{baseline}` | {UNION_RANKING.get(key, 'tiered')} | "
            + " | ".join(cells)
            + " |"
        )
    lines.append("")
    lines.append(
        "### Baseline-kept PMIDs each configuration drops under each PMID cap "
        "(of them, PMIDs PubMind returned)"
    )
    lines.append("")
    lines.append(
        "| Configuration | Baseline | "
        + " | ".join(f"Cap {int(limit):,}" for limit in limits)
        + " |"
    )
    lines.append("|---|---|" + "---:|" * len(limits))
    for key, _, baseline, _ in UNION_CONFIGS:
        if key == baseline:
            continue
        row = overall[key]
        cells = [
            f"{row['caps'][limit]['baseline_kept_lost']:,} "
            f"({row['caps'][limit]['baseline_pubmind_lost']:,})"
            for limit in limits
        ]
        lines.append(f"| `{key}` | `{baseline}` | " + " | ".join(cells) + " |")
    lines.append("")
    for base_key, new_key, flat_key in (
        ("restrict", UNION_DEFAULT_CONFIG, "union4_flat"),
        ("restrict_manual", "union4_manual", None),
    ):
        lines.append(
            f"### Per gene: gold kept under each cap, `{base_key}` → `{new_key}`"
            + (f" (`{flat_key}`)" if flat_key else "")
        )
        lines.append("")
        lines.append(
            "| Gene | " + " | ".join(f"Cap {int(limit):,}" for limit in limits) + " |"
        )
        lines.append("|---|" + "---:|" * len(limits))
        for r in results:
            cells = []
            for limit in limits:
                base_gold = r["configs"][base_key]["caps"][limit]["gold"]
                new_gold = r["configs"][new_key]["caps"][limit]["gold"]
                cell = f"{base_gold} → {new_gold}"
                if flat_key:
                    cell += f" ({r['configs'][flat_key]['caps'][limit]['gold']})"
                cells.append(cell)
            lines.append(f"| {r['gene']} | " + " | ".join(cells) + " |")
        lines.append("")

    for suffix, title in (("", "no cap"), ("_cap", f"cap {cap:,}")):
        lines.append(f"### What each configuration adds to its baseline, {title}")
        lines.append("")
        lines.append(
            "| Configuration | Baseline | New PMIDs | New gold | New carrier gold "
            "| New gold passing Tier 1 | New non-gold | New non-gold passing Tier 1 "
            "| Baseline gold lost |"
        )
        lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
        for key, _, baseline, _ in UNION_CONFIGS:
            if key == baseline:
                continue
            row = overall[key]
            lines.append(
                f"| `{key}` | `{baseline}` | {row['new' + suffix]:,} "
                f"| {row['new_gold' + suffix]:,} | {row['new_carrier_gold' + suffix]:,} "
                f"| {t1(row['new_gold_tier1' + suffix])} "
                f"| {row['new_other' + suffix]:,} | {t1(row['new_other_tier1' + suffix])} "
                f"| {row['lost_gold' + suffix]:,} |"
            )
        lines.append("")

    for key in ("restrict", UNION_DEFAULT_CONFIG, "restrict_manual", "union4_manual"):
        label = next(c[1] for c in UNION_CONFIGS if c[0] == key)
        lines.append(f"### Per gene: `{key}` ({label})")
        lines.append("")
        lines.append(
            "| Gene | Gold PMIDs | PMIDs discovered | Gold found, no cap "
            f"| PMIDs kept, cap {cap:,} | Gold found, cap {cap:,} | Pass Tier 1, no cap "
            "| Pass Tier 1, cap | ESearch requests |"
        )
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for r in results:
            c = r["configs"][key]
            lines.append(
                f"| {r['gene']} | {r['gold_pmids']} | {c['discovered']:,} "
                f"| {c['gold_found']} ({_pct(c['gold_found'], r['gold_pmids'])}) "
                f"| {c['capped']:,} "
                f"| {c['gold_found_cap']} ({_pct(c['gold_found_cap'], r['gold_pmids'])}) "
                f"| {t1(c.get('tier1_pass'))} | {t1(c.get('tier1_pass_cap'))} "
                f"| {c['esearch_requests']:,} |"
            )
        row = overall[key]
        lines.append(
            f"| **All** | {total_gold} | {row['discovered']:,} "
            f"| {row['gold_found']} ({_pct(row['gold_found'], total_gold)}) | {row['capped']:,} "
            f"| {row['gold_found_cap']} ({_pct(row['gold_found_cap'], total_gold)}) "
            f"| {t1(row['tier1_pass'])} | {t1(row['tier1_pass_cap'])} "
            f"| {row['esearch_requests']:,} |"
        )
        lines.append("")

    for key in (UNION_DEFAULT_CONFIG, "union4_manual", "open5_tiered"):
        baseline = next(c[2] for c in UNION_CONFIGS if c[0] == key)
        lines.append(f"### Per gene: what `{key}` adds to `{baseline}`")
        lines.append("")
        lines.append(
            "| Gene | New PMIDs | New PMIDs passing Tier 1 | New gold (passing Tier 1) "
            "| New carrier gold "
            f"| Gold lost | New PMIDs, cap {cap:,} | New gold, cap | Gold lost, cap "
            "| ESearch requests added (synonym checks) | Synonyms the check drops |"
        )
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for r in results:
            c = r["configs"][key]
            base = r["configs"][baseline]
            new_pass = (
                c["new_gold_tier1"] + c["new_other_tier1"] if tier1_done else None
            )
            lines.append(
                f"| {r['gene']} | {c['new']:,} | {t1(new_pass)} "
                f"| {c['new_gold']} ({t1(c.get('new_gold_tier1'))}) "
                f"| {c['new_carrier_gold']} | {len(c['lost_gold'])} "
                f"| {c['new_cap']:,} | {c['new_gold_cap']} | {len(c['lost_gold_cap'])} "
                f"| {c['esearch_requests'] - base['esearch_requests']:+,} "
                f"({c['esearch_requests_checks']}) "
                f"| {', '.join(r['dropped_synonyms']) or 'none'} |"
            )
        lines.append("")

    lines.append(
        "### Per gene, every configuration: gold found with no cap / under the cap (PMIDs discovered)"
    )
    lines.append("")
    lines.append(
        "| Gene (gold) | " + " | ".join(f"`{k}`" for k, _, _, _ in UNION_CONFIGS) + " |"
    )
    lines.append("|---|" + "---:|" * len(UNION_CONFIGS))
    for r in results:
        cells = []
        for key, _, _, _ in UNION_CONFIGS:
            c = r["configs"][key]
            cells.append(
                f"{c['gold_found']}/{c['gold_found_cap']} ({c['discovered']:,})"
            )
        lines.append(f"| {r['gene']} ({r['gold_pmids']}) | " + " | ".join(cells) + " |")
    lines.append("")

    lines.append(
        f"### Synonym checks (kept when at least {min_symbol_share * 100:g}% of the "
        "synonym's records also name the symbol)"
    )
    lines.append("")
    lines.append(
        "| Gene | Synonym | Records | With symbol | Share | Kept "
        "| Records ÷ symbol's | Variant-language share "
        "| Only this synonym: PMIDs (gold) "
        "| Of those, beyond (a) in `union4_unchecked` (gold) "
        "| Of those, inside (a) (gold) |"
    )
    lines.append("|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|")

    def dash(value: Any) -> str:
        return "–" if value is None else f"{value}"

    for r in results:
        for row in r["alias_rows"]:
            share = (
                f"{100 * row['symbol_share']:.2f}%"
                if row["symbol_share"] is not None
                else "–"
            )
            lines.append(
                f"| {row['gene']} | {row['alias']} | {dash(row['records'])} "
                f"| {dash(row['with_symbol'])} | {share} "
                f"| {'yes' if row['kept'] else '**no**'} "
                f"| {dash(row['records_vs_symbol'])} | {dash(row['variant_share'])} "
                f"| {row['only_pmids']:,} ({len(row['only_gold'])}) "
                f"| {row['adds_union4_pmids']:,} ({len(row['adds_union4_gold'])}) "
                f"| {row['only_in_restricted_pmids']:,} "
                f"({len(row['only_in_restricted_gold'])}) |"
            )
    lines.append("")

    lines.append("### Candidate synonym rules, all genes")
    lines.append("")
    lines.append(
        "| Rule | Synonyms dropped | PMIDs removed from `union4_unchecked` (gold) "
        "| PMIDs removed from a run without disease terms (gold) "
        "| Keeps hERG, Nav1.5 | Drops IVF, HB1, VF1 | Dropped |"
    )
    lines.append("|---|---:|---:|---:|---|---|---|")
    for name, _ in ALIAS_RULES:
        dropped = [
            (r["gene"], alias)
            for r in results
            for alias in r["alias_rules"][name]["dropped"]
        ]
        removed4 = sum(r["alias_rules"][name]["removed_union4_pmids"] for r in results)
        gold4 = sum(len(r["alias_rules"][name]["removed_union4_gold"]) for r in results)
        removed5 = sum(r["alias_rules"][name]["removed_open5_pmids"] for r in results)
        gold5 = sum(len(r["alias_rules"][name]["removed_open5_gold"]) for r in results)
        names = {alias for _, alias in dropped}
        keeps = "yes" if not names & {"hERG", "Nav1.5"} else "**no**"
        drops = "yes" if {"IVF", "HB1", "VF1"} <= names else "**no**"
        shown = ", ".join(f"{gene} {alias}" for gene, alias in dropped)
        lines.append(
            f"| {name} | {len(dropped)} | {removed4:,} ({gold4}) | {removed5:,} ({gold5}) "
            f"| {keeps} | {drops} | {shown or 'none'} |"
        )
    lines.append("")
    return "\n".join(lines)


def compare_union(
    args: argparse.Namespace, settings: Any, email: str, api_key: Optional[str]
) -> int:
    """``--compare-union``: every configuration of ``UNION_CONFIGS`` for every gene."""
    cap = args.cap or settings.max_papers_per_source
    gold_by_gene = load_gold(args.inventory)
    genes = args.genes or sorted(
        gold_by_gene, key=lambda g: -len(gold_by_gene[g]["pmids"])
    )
    unknown = [g for g in genes if g not in gold_by_gene]
    if unknown:
        print(f"Genes not in inventory: {unknown}", file=sys.stderr)
        return 2

    for name in (
        "utils.pubmed_utils",
        "gene_literature",
        "pipeline",
        "Bio",
        "harvesting",
    ):
        logging.getLogger(name).setLevel(logging.ERROR)

    carrier_gold = load_carrier_gold(args.inventory)
    cache_dir: Path = args.cache_dir
    ncbi = None if args.offline else NCBI(email=email, api_key=api_key)
    hits = HitStore(cache_dir, ncbi)
    counts = CountStore(cache_dir, email, api_key, args.offline)
    csv_text = clingen_csv(cache_dir, args.offline)

    results: List[Dict[str, Any]] = []
    started = time.monotonic()
    for gene in genes:
        print(
            f"[{gene}] {len(gold_by_gene[gene]['pmids'])} gold PMIDs",
            file=sys.stderr,
            flush=True,
        )
        synonyms = resolve_synonyms(gene, email, api_key, cache_dir, args.offline)
        production_terms, clingen_labels = production_disease_terms(gene, csv_text)
        pubmind = (
            {"pmids": None, "error": "skipped (--skip-pubmind)"}
            if args.skip_pubmind
            else fetch_pubmind(
                gene,
                email,
                cache_dir / f"{gene}_pubmind.json",
                args.offline,
                PUBMIND_BUDGET_SECONDS,
            )
        )
        result = measure_union_gene(
            gene,
            gold_by_gene[gene]["pmids"],
            carrier_gold=carrier_gold.get(gene, set()),
            hits=hits,
            counts=counts,
            synonyms=synonyms,
            production_terms=production_terms,
            manual_terms=manual_disease_terms(gene),
            pubmind=pubmind,
            cap=cap,
            min_symbol_share=args.min_symbol_share,
            offline=args.offline,
        )
        result["clingen_labels"] = clingen_labels
        results.append(result)
        c0, c1 = result["configs"]["restrict"], result["configs"][UNION_DEFAULT_CONFIG]
        print(
            f"[{gene}] restrict {c0['discovered']:,} PMIDs gold {c0['gold_found']}/{c0['gold_found_cap']} | "
            f"{UNION_DEFAULT_CONFIG} {c1['discovered']:,} PMIDs gold {c1['gold_found']}/{c1['gold_found_cap']} | "
            f"dropped {result['dropped_synonyms']}",
            file=sys.stderr,
            flush=True,
        )

    tier1_done = False
    tier1_note: Dict[str, Any] = {"computed": False}
    if not args.skip_tier1:
        abstracts = AbstractStore(cache_dir, email, args.offline)
        everything: Set[str] = set()
        for r in results:
            for config in r["configs"].values():
                everything.update(config["ranked"])
        abstracts.fetch(abstracts.missing(everything))
        tier1, unavailable = abstracts.tier1(everything, settings.tier1_min_keywords)
        for r in results:
            add_tier1(r, tier1, cap)
        tier1_done = True
        tier1_note = {
            "computed": True,
            "pmids": len(everything),
            "text_records_unavailable": len(unavailable),
            "pass": sum(1 for p in everything if tier1.get(p, True)),
            "min_keyword_matches": settings.tier1_min_keywords,
            "text_records_fetched_live": abstracts.live_pmids,
        }
    else:
        for r in results:
            add_tier1(r, {}, cap)

    overall = union_overall(results)
    tables = union_tables(
        results,
        overall,
        cap=cap,
        min_symbol_share=args.min_symbol_share,
        tier1_done=tier1_done,
    )
    print(tables)
    print(
        f"elapsed {time.monotonic() - started:.0f}s; live queries {hits.live_queries}, "
        f"live counts {counts.live}, NCBI requests {ncbi.total_calls if ncbi else 0}",
        file=sys.stderr,
    )
    if args.no_write:
        return 0

    out_dir: Path = args.evidence_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "tables.md").write_text(tables + "\n", encoding="utf-8")

    def _public(r: Dict[str, Any]) -> Dict[str, Any]:
        configs = {}
        for key, config in r["configs"].items():
            configs[key] = {k: v for k, v in config.items() if k != "ranked"}
        return {
            k: (configs if k == "configs" else v)
            for k, v in r.items()
            if not k.startswith("_")
        }

    payload = {
        "generated": _now(),
        "script": "scripts/recall_audit/discovery_gold_coverage.py --compare-union",
        "inventory": str(args.inventory.resolve().relative_to(REPO_ROOT))
        if args.inventory.resolve().is_relative_to(REPO_ROOT)
        else str(args.inventory),
        "cap": cap,
        "caps": sorted({*SMALL_CAPS, cap}),
        "min_symbol_share": args.min_symbol_share,
        "default_config": UNION_DEFAULT_CONFIG,
        "configs": [
            {
                "key": k,
                "label": label,
                "baseline": baseline,
                "uses_synonym_checks": uses_checks,
                "ranking": UNION_RANKING.get(k, "tiered"),
            }
            for k, label, baseline, uses_checks in UNION_CONFIGS
        ],
        "tier1": tier1_note,
        "pubmind_budget_s": PUBMIND_BUDGET_SECONDS,
        "llm_calls": 0,
        "overall": overall,
        "genes": [_public(r) for r in results],
    }
    (out_dir / "summary.json").write_text(
        json.dumps(payload, indent=1) + "\n", encoding="utf-8"
    )

    with (out_dir / "per_gene.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = [
            "config",
            "gene",
            "gold_pmids",
            *_SUM_KEYS,
            "lost_gold",
            "lost_gold_cap",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for r in results:
            for key, _, _, _ in UNION_CONFIGS:
                c = r["configs"][key]
                writer.writerow(
                    {
                        "config": key,
                        "gene": r["gene"],
                        "gold_pmids": r["gold_pmids"],
                        **{name: c.get(name) for name in _SUM_KEYS},
                        "lost_gold": len(c["lost_gold"]),
                        "lost_gold_cap": len(c["lost_gold_cap"]),
                    }
                )
    with (out_dir / "synonym_checks.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        fields = [
            "gene",
            "alias",
            "records",
            "with_symbol",
            "symbol_share",
            "kept",
            "records_vs_symbol",
            "variant_share",
            "shape_short",
            "shape_letters",
            "only_pmids",
            "only_gold",
            "adds_union4_pmids",
            "adds_union4_gold",
            "adds_open5_pmids",
            "adds_open5_gold",
            "only_in_restricted_pmids",
            "only_in_restricted_gold",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for r in results:
            for row in r["alias_rows"]:
                writer.writerow(
                    {
                        k: (" ".join(v) if isinstance(v, list) else v)
                        for k, v in row.items()
                        if k in fields
                    }
                )
    print(
        f"Wrote {out_dir}/tables.md, summary.json, per_gene.csv, synonym_checks.csv",
        file=sys.stderr,
    )
    return 0


# ---------------------------------------------------------------------------
# Synonym check on genes without gold (--alias-check-genes)
# ---------------------------------------------------------------------------
# Genes outside the inventory, measured when --alias-check-genes names none:
# cardiac, cancer-predisposition, neurological and metabolic genes, and genes
# renamed after much of their literature used the earlier symbol (KMT2A was
# MLL, GBA1 was GBA, PRKN was PARK2, ELP1 was IKBKAP, MRE11 was MRE11A; from
# SEPTIN9 on, genes HGNC renamed since 2018, such as STING1, formerly TMEM173
# and mostly written STING, and TAFAZZIN, formerly TAZ).
ALIAS_CHECK_GENES: Tuple[str, ...] = (
    "LMNA",
    "MYH7",
    "TTN",
    "PKP2",
    "DSP",
    "FLNC",
    "TNNT2",
    "KCNJ2",
    "CACNA1C",
    "CALM1",
    "TP53",
    "PTEN",
    "MLH1",
    "MSH2",
    "PALB2",
    "ATM",
    "CHEK2",
    "APC",
    "SCN1A",
    "MECP2",
    "LDLR",
    "PCSK9",
    "CFTR",
    "HFE",
    "FBN1",
    "KMT2A",
    "GBA1",
    "PRKN",
    "ELP1",
    "MRE11",
    "SEPTIN9",
    "H3-3A",
    "H3-3B",
    "H1-4",
    "TENT5C",
    "CCN2",
    "NSD2",
    "KMT2D",
    "KMT5B",
    "ODAD1",
    "ODAD2",
    "DNAAF11",
    "DNAAF4",
    "STING1",
    "TAFAZZIN",
    "MRTFA",
    "KNL1",
    "COQ8A",
)


def alias_check_rows(
    gene: str,
    synonyms: Sequence[str],
    count: Callable[[str], int],
    *,
    min_symbol_share: float,
) -> List[Dict[str, Any]]:
    """The production synonym check for one gene, one row per synonym.

    Reads no gold. A failed count stops the measurement (production would
    keep the synonym unchecked), so every row is a decision.
    """
    checks = check_aliases_for_open_search(
        gene, list(synonyms), count, min_symbol_share=min_symbol_share
    )
    failed = [check for check in checks if check.error]
    if failed:
        raise SystemExit(
            f"{gene}: a synonym count failed ({failed[0].error}); "
            "rerun online or fill the count cache"
        )
    symbol_records = count(build_gene_query(gene))
    return [
        {
            "gene": gene,
            "symbol_records": symbol_records,
            "alias": check.alias,
            "records": check.records,
            "with_symbol": check.with_symbol,
            "symbol_share": (
                round(check.with_symbol / check.records, 5)
                if check.records and check.with_symbol is not None
                else None
            ),
            "kept": check.keep,
            # Discovery logs a warning for this drop (more records than the
            # symbol's).
            "warned": check.keep is False
            and check.symbol_records is not None
            and (check.records or 0) > check.symbol_records,
        }
        for check in checks
    ]


def alias_check_markdown(
    rows: Sequence[Dict[str, Any]], min_symbol_share: float
) -> str:
    """One line per gene: its synonyms, those dropped, the lowest share kept."""

    def named(row: Dict[str, Any]) -> str:
        return f"{row['alias']} ({100 * row['symbol_share']:.2f}%; {row['records']:,})"

    genes = list(dict.fromkeys(row["gene"] for row in rows))
    lines = [
        f"### Synonym check on {len(genes)} genes without gold (kept when at least "
        f"{min_symbol_share * 100:g}% of the synonym's records also name the symbol)",
        "",
        "| Gene | Symbol's records | Synonyms | No record | Dropped: synonym "
        "(share of its records naming the symbol; records) | Lowest share kept "
        "| Dropped with more records than the symbol (warned) |",
        "|---|---:|---:|---:|---|---|---|",
    ]
    for gene in genes:
        gene_rows = [row for row in rows if row["gene"] == gene]
        dropped = [row for row in gene_rows if not row["kept"]]
        kept = [
            row for row in gene_rows if row["kept"] and row["symbol_share"] is not None
        ]
        lowest = min(kept, key=lambda row: row["symbol_share"], default=None)
        dropped_text = ", ".join(named(row) for row in dropped) or "none"
        lowest_text = named(lowest) if lowest else "–"
        warned_text = (
            ", ".join(row["alias"] for row in gene_rows if row.get("warned")) or "none"
        )
        lines.append(
            f"| {gene} | {gene_rows[0]['symbol_records']:,} | {len(gene_rows)} "
            f"| {sum(1 for row in gene_rows if not row['records'])} "
            f"| {dropped_text} | {lowest_text} | {warned_text} |"
        )
    dropped_all = [row for row in rows if not row["kept"]]
    lines.append("")
    lines.append(
        f"{len(rows)} synonyms over {len(genes)} genes; {len(dropped_all)} dropped, "
        f"{sum(1 for row in rows if not row['records'])} named by no record, "
        f"{sum(1 for row in rows if row.get('warned'))} dropped with more records "
        "than the symbol."
    )
    return "\n".join(lines)


def alias_checks_out_of_sample(
    args: argparse.Namespace, email: str, api_key: Optional[str]
) -> int:
    """``--alias-check-genes``: the production synonym check on genes without gold."""
    genes = list(args.alias_check_genes or ALIAS_CHECK_GENES)
    for name in ("utils.pubmed_utils", "gene_literature", "pipeline", "Bio"):
        logging.getLogger(name).setLevel(logging.ERROR)
    counts = CountStore(args.cache_dir, email, api_key, args.offline)
    rows: List[Dict[str, Any]] = []
    for gene in genes:
        synonyms = resolve_synonyms(gene, email, api_key, args.cache_dir, args.offline)
        gene_rows = alias_check_rows(
            gene, synonyms, counts.count, min_symbol_share=args.min_symbol_share
        )
        rows.extend(gene_rows)
        print(
            f"[{gene}] {len(gene_rows)} synonyms; dropped "
            f"{[row['alias'] for row in gene_rows if not row['kept']]}",
            file=sys.stderr,
            flush=True,
        )
    table = alias_check_markdown(rows, args.min_symbol_share)
    print(table)
    print(f"live counts {counts.live}", file=sys.stderr)
    if args.no_write:
        return 0
    out_dir: Path = args.evidence_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "alias_checks_out_of_sample.md").write_text(
        table + "\n", encoding="utf-8"
    )
    fields = [
        "gene",
        "symbol_records",
        "alias",
        "records",
        "with_symbol",
        "symbol_share",
        "kept",
        "warned",
    ]
    with (out_dir / "alias_checks_out_of_sample.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(
        f"Wrote {out_dir}/alias_checks_out_of_sample.md and .csv",
        file=sys.stderr,
    )
    return 0


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--genes",
        nargs="*",
        help="Subset of genes (default: every gene in the inventory)",
    )
    parser.add_argument("--inventory", type=Path, default=INVENTORY)
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument(
        "--evidence-dir",
        type=Path,
        default=None,
        help=(
            f"Where to write the evidence files (default: {DEFAULT_EVIDENCE_DIR.name}, "
            f"or {UNION_EVIDENCE_DIR.name} with --compare-union)"
        ),
    )
    parser.add_argument(
        "--cap",
        type=int,
        default=None,
        help="Override max_papers_per_source (default: settings)",
    )
    parser.add_argument(
        "--ceiling",
        type=int,
        default=10_000,
        help="A second, larger cap to report for the current path (default: 10,000)",
    )
    parser.add_argument(
        "--retmax",
        type=int,
        default=ESEARCH_RETMAX_CEILING,
        help="Relevance list length per query",
    )
    parser.add_argument(
        "--synonyms",
        choices=("none", "gvf-run"),
        default="none",
        help="Add the gene synonyms gvf-run resolves (NCBI Gene + built-in aliases)",
    )
    parser.add_argument(
        "--disease-clause",
        choices=("none", "manual", "production"),
        default="none",
        help=(
            "Add a disease clause: manual = the curated MANUAL_DISEASE_ALIASES "
            "defaults; production = the terms gvf-run builds with no --disease "
            "(those defaults plus every ClinGen gene-validity label)"
        ),
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Use cached responses only; never touch the network",
    )
    parser.add_argument("--skip-europepmc", action="store_true")
    parser.add_argument("--skip-pubmind", action="store_true")
    parser.add_argument(
        "--no-write",
        action="store_true",
        help="Compute and print; do not write evidence files",
    )
    parser.add_argument(
        "--compare-union",
        action="store_true",
        help=(
            "Compare the disease-restricted discovery with the union scope and "
            "its alternatives (gvf-run synonyms, every hit of every query)"
        ),
    )
    parser.add_argument(
        "--min-symbol-share",
        type=float,
        default=MIN_ALIAS_SYMBOL_SHARE,
        help=(
            "With --compare-union: the synonym check's threshold "
            f"(default: production's {MIN_ALIAS_SYMBOL_SHARE})"
        ),
    )
    parser.add_argument(
        "--skip-tier1",
        action="store_true",
        help="With --compare-union: do not fetch text records or count Tier 1 passes",
    )
    parser.add_argument(
        "--alias-check-genes",
        nargs="*",
        default=None,
        metavar="GENE",
        help=(
            "Run only the production synonym check (with --min-symbol-share) on "
            "these genes, which need no gold; with no gene, on the "
            f"{len(ALIAS_CHECK_GENES)} genes of ALIAS_CHECK_GENES"
        ),
    )
    args = parser.parse_args(argv)
    if args.evidence_dir is None:
        args.evidence_dir = (
            UNION_EVIDENCE_DIR
            if args.compare_union or args.alias_check_genes is not None
            else DEFAULT_EVIDENCE_DIR
        )

    logging.basicConfig(
        level=logging.WARNING, format="%(levelname)s %(name)s: %(message)s"
    )
    # The project helpers log every query at INFO; keep the console to warnings.
    for name in ("utils.pubmed_utils", "gene_literature", "pipeline", "Bio"):
        logging.getLogger(name).setLevel(logging.WARNING)

    settings = get_settings()
    cap = args.cap or settings.max_papers_per_source
    retmax = min(args.retmax, ESEARCH_RETMAX_CEILING)
    email = os.environ.get("NCBI_EMAIL") or settings.ncbi_email or ""
    api_key = os.environ.get("NCBI_API_KEY") or settings.ncbi_api_key
    if not email and not args.offline:
        print(
            "NCBI_EMAIL is not set; run `set -a; source .env; set +a` first.",
            file=sys.stderr,
        )
        return 2
    if args.alias_check_genes is not None:
        return alias_checks_out_of_sample(args, email, api_key)
    if args.compare_union:
        return compare_union(args, settings, email, api_key)

    gold_by_gene = load_gold(args.inventory)
    genes = args.genes or sorted(
        gold_by_gene, key=lambda g: -len(gold_by_gene[g]["pmids"])
    )
    unknown = [g for g in genes if g not in gold_by_gene]
    if unknown:
        print(f"Genes not in inventory: {unknown}", file=sys.stderr)
        return 2

    # Per-query caches live in one subdirectory per query configuration; the
    # gene-only configuration keeps the original flat layout.
    config_parts = []
    if args.synonyms != "none":
        config_parts.append(f"synonyms-{args.synonyms}")
    if args.disease_clause != "none":
        config_parts.append(f"disease-{args.disease_clause}")
    query_cache_dir = (
        args.cache_dir / "_".join(config_parts) if config_parts else args.cache_dir
    )
    label_parts = [
        "gvf-run synonyms" if args.synonyms == "gvf-run" else "no synonyms",
        {
            "manual": "manual disease clause (MANUAL_DISEASE_ALIASES defaults; "
            "ClinGen labels not fetched)",
            "production": "production disease clause (build_gene_disease_context "
            "with no --disease: manual defaults plus every ClinGen label)",
        }.get(args.disease_clause, "no disease clause"),
    ]
    csv_text = (
        clingen_csv(args.cache_dir, args.offline)
        if args.disease_clause == "production"
        else ""
    )

    ncbi = None if args.offline else NCBI(email=email, api_key=api_key)
    had_key = bool(api_key)

    synonyms_by_gene: Dict[str, List[str]] = {}
    disease_terms_by_gene: Dict[str, List[str]] = {}
    results: List[Dict[str, Any]] = []
    started = time.monotonic()
    for gene in genes:
        synonyms = (
            resolve_synonyms(gene, email, api_key, args.cache_dir, args.offline)
            if args.synonyms == "gvf-run"
            else []
        )
        if args.disease_clause == "manual":
            disease_terms = manual_disease_terms(gene)
        elif args.disease_clause == "production":
            disease_terms = production_disease_terms(gene, csv_text)[0]
        else:
            disease_terms = []
        synonyms_by_gene[gene] = synonyms
        disease_terms_by_gene[gene] = disease_terms
        print(
            f"[{gene}] {len(gold_by_gene[gene]['pmids'])} gold PMIDs",
            file=sys.stderr,
            flush=True,
        )
        results.append(
            measure_gene(
                gene,
                gold_by_gene[gene]["pmids"],
                gold_by_gene[gene]["status_counts"],
                ncbi=ncbi,
                email=email,
                cap=cap,
                ceiling=args.ceiling,
                retmax=retmax,
                cache_dir=args.cache_dir,
                query_cache_dir=query_cache_dir,
                offline=args.offline,
                skip_europepmc=args.skip_europepmc,
                skip_pubmind=args.skip_pubmind,
                synonyms=synonyms,
                disease_terms=disease_terms,
            )
        )
        r = results[-1]
        print(
            f"[{gene}] union {r['union_size']:,} | found union {_cell(r['found_union'])} | "
            f"lexical {_cell(r['found_lexical_cap'])} | relevance {_cell(r['found_relevance_cap'])} | "
            f"+EPMC {_cell(r['europepmc']['additional_over_union'])} ({r['europepmc']['status']}) | "
            f"+PubMind {_cell(r['pubmind']['additional_over_union'])} ({r['pubmind']['status']}) | "
            f"former {r['pmids_to_filtering']['former_production_path']:,} PMIDs "
            f"{_cell(r['production_path']['found_combined'])} | "
            f"current {r['pmids_to_filtering']['paged_uncapped']:,} PMIDs "
            f"{_cell(r['paged_path']['found_combined'])} | "
            f"current cap {cap:,} {_cell(r['paged_path']['found_combined_cap'])}",
            file=sys.stderr,
            flush=True,
        )

    overall = _overall(results, cap)
    today = date.today().isoformat()
    template = build_gene_keyword_queries(
        "GENE", synonyms=None, disease=None, disease_terms=None
    )
    settings_note = {
        "use_europepmc": settings.use_europepmc,
        "use_pubmind": settings.use_pubmind,
        "max_papers_per_source": settings.max_papers_per_source,
    }
    query_config = {
        "synonyms": args.synonyms,
        "disease_clause": args.disease_clause,
        "label": ", ".join(label_parts),
        "synonyms_by_gene": synonyms_by_gene,
        "disease_terms_by_gene": disease_terms_by_gene,
    }
    ncbi_calls = ncbi.total_calls if ncbi else 0

    print("", file=sys.stderr)
    print(
        f"ALL: gold {overall['gold_pmids']} | union {_cell(overall['found_union'])} | "
        f"lexical {_cell(overall['found_lexical_cap'])} | relevance {_cell(overall['found_relevance_cap'])} | "
        f"+EPMC {_cell(overall['europepmc']['additional_over_union'])} | "
        f"+PubMind {_cell(overall['pubmind']['additional_over_union'])} | "
        f"former {_cell(overall['production_path']['found_combined'])} | "
        f"current {_cell(overall['paged_path']['found_combined'])} | "
        f"current cap {cap:,} {_cell(overall['paged_path']['found_combined_cap'])} | "
        f"elapsed {time.monotonic() - started:.0f}s, NCBI calls {ncbi_calls}",
        file=sys.stderr,
    )

    if args.no_write:
        return 0

    # Calls the cached responses represent: count probe + search per relevance
    # query, one search per default-sort query, count probe + at least one page
    # per every-hit query (ignores retries and extra pages).
    cached_calls = sum(
        (2 if r["relevance"].get("returned") is not None else 0)
        + (1 if r["default_sort"].get("returned") is not None else 0)
        + (2 if r["every_hit"].get("returned") is not None else 0)
        for res in results
        for r in res["queries"]
    )

    def _repo_relative(path: Path) -> str:
        resolved = path.resolve()
        return (
            str(resolved.relative_to(REPO_ROOT))
            if resolved.is_relative_to(REPO_ROOT)
            else str(path)
        )

    payload = {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "date": today,
        "script": "scripts/recall_audit/discovery_gold_coverage.py",
        "inventory": _repo_relative(args.inventory),
        "cache_dir": _repo_relative(query_cache_dir),
        "cap": cap,
        "ceiling": args.ceiling,
        "relevance_retmax": retmax,
        "query_template": template,
        "query_config": query_config,
        "settings": settings_note,
        "ncbi_calls_live": ncbi_calls,
        "ncbi_calls_cached": cached_calls,
        "ncbi_api_key_present": had_key,
        "llm_calls": 0,
        "genes": results,
        "overall": overall,
    }
    args.evidence_dir.mkdir(parents=True, exist_ok=True)
    (args.evidence_dir / "discovery_gold_coverage.json").write_text(
        json.dumps(payload, indent=1)
    )
    write_markdown(
        args.evidence_dir / "discovery_gold_coverage.md",
        results,
        overall,
        cap=cap,
        ceiling=args.ceiling,
        retmax=retmax,
        template=template,
        query_config=query_config,
        settings_note=settings_note,
        cache_dir_text=_repo_relative(query_cache_dir),
        today=today,
        ncbi_calls=ncbi_calls,
        cached_calls=cached_calls,
        had_key=had_key,
    )
    print(
        f"Wrote {args.evidence_dir / 'discovery_gold_coverage.md'} and .json",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
