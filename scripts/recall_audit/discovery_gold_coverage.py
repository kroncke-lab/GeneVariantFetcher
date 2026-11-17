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
``MANUAL_DISEASE_ALIASES`` defaults; ``gvf-run`` also adds ClinGen
gene-validity labels, which this script does not fetch.

Every network response is cached under ``--cache-dir`` (per-query files in a
subdirectory per query configuration) so the numbers can be regenerated with
``--offline``.  Nothing from ``.env`` is printed or written; the NCBI key is
only handed to ``Bio.Entrez`` and ``PubMedClient``.

Usage (``get_settings()`` loads the repo ``.env`` and ``GVF_EXTRA_ENV_FILE``;
a variable already set in the shell wins)::

    .venv/bin/python scripts/recall_audit/discovery_gold_coverage.py \\
        --synonyms gvf-run --disease-clause manual
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import sys
import threading
import time
from collections import Counter
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from Bio import Entrez  # noqa: E402

from config.settings import get_settings  # noqa: E402
from gene_literature.discovery import (  # noqa: E402
    build_gene_keyword_queries,
    rank_discovered_pmids,
)
from gene_literature.disease_context import MANUAL_DISEASE_ALIASES  # noqa: E402
from gene_literature.pubmed_client import ESEARCH_MAX_RECORDS, PubMedClient  # noqa: E402
from gene_literature.pubmind_fetcher import PubMindFetcher  # noqa: E402
from utils.pubmed_utils import query_europepmc, query_pubmed_with_entrez  # noqa: E402

INVENTORY = (
    REPO_ROOT / "benchmarks" / "evaluation_tiers" / "mixed_gold" / "inventory.tsv"
)
DEFAULT_CACHE_DIR = REPO_ROOT / "tmp" / "plan_exec_20261017" / "discovery"
DEFAULT_EVIDENCE_DIR = (
    REPO_ROOT / "docs" / "evidence" / "zero_cost_measurements_20261017"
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
    parser.add_argument("--evidence-dir", type=Path, default=DEFAULT_EVIDENCE_DIR)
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
        choices=("none", "manual"),
        default="none",
        help="Add the disease clause from the curated MANUAL_DISEASE_ALIASES defaults",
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
    args = parser.parse_args(argv)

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
        "manual disease clause (MANUAL_DISEASE_ALIASES defaults; ClinGen labels not fetched)"
        if args.disease_clause == "manual"
        else "no disease clause",
    ]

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
        disease_terms = (
            manual_disease_terms(gene) if args.disease_clause == "manual" else []
        )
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
