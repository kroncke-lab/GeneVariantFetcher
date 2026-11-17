"""Utilities for combining PubMind, PubMed, and EuropePMC PMID discovery."""

from __future__ import annotations

import json
import logging
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence

from config.settings import Settings, get_settings
from utils.pubmed_utils import query_europepmc

from .collector import build_gene_query
from .pubmed_client import PubMedClient, PubMedError
from .pubmind_fetcher import PubMindFetcher

logger = logging.getLogger(__name__)


class DiscoveryError(RuntimeError):
    """Raised when discovery has no usable result: every PubMed query failed,
    or every enabled source did."""


@dataclass
class PMIDDiscoveryResult:
    """Structured representation of PMID discovery results.

    ``failed_queries`` lists each query that returned nothing usable, as
    ``{"source", "query", "error"}``: a PubMed query that still failed or read
    short of its reported hit count after retries, or a PubMind lookup that
    failed. ``queries_total`` counts every query attempted, failed or not.
    """

    pubmind_pmids: List[str]
    pubmed_pmids: List[str]
    europepmc_pmids: List[str]
    combined_pmids: List[str]
    synonyms_used: List[str] = field(default_factory=list)
    removed_by_cap: List[str] = field(default_factory=list)
    queries_total: int = 0
    failed_queries: List[Dict[str, str]] = field(default_factory=list)


def _pmid_number(pmid: str) -> int:
    return int(pmid) if pmid.isdigit() else -1


def rank_discovered_pmids(query_hits: Mapping[str, int]) -> List[str]:
    """Order discovered PMIDs for the discovery cap.

    ``query_hits`` maps each PMID to the number of discovery queries that
    returned it (each PubMed keyword query, PubMind and Europe PMC count once).
    PMIDs returned by more queries come first: in a large, noisy result set
    (an ambiguous gene alias) the keyword queries are what separate variant
    papers from the rest. Ties go to the older paper (lower PMID), where the
    original case and family reports sit. A cap keeps a prefix of this order.
    """
    return sorted(
        query_hits,
        key=lambda pmid: (-query_hits[pmid], _pmid_number(pmid), pmid),
    )


def build_gene_keyword_queries(
    gene_symbol: str,
    synonyms: Optional[Sequence[str]] = None,
    disease: Optional[str] = None,
    disease_terms: Optional[Sequence[str]] = None,
) -> List[str]:
    """Return a set of PubMed queries focused on a gene and variant keywords.

    Args:
        gene_symbol: Primary gene symbol to search for
        synonyms: Optional list of gene synonyms to include in queries
        disease: Optional disease term (e.g. "atrial fibrillation"). When set,
            an additional disease clause is appended to every query. When None
            (default), behavior is unchanged from the gene-only baseline.

    Returns:
        List of PubMed query strings
    """
    base_query = f"({build_gene_query(gene_symbol, synonyms)})"
    keyword_clauses: Sequence[str] = (
        "",  # base gene query
        "AND (variant OR mutation OR polymorphism)",
        "AND (pathogenic OR germline OR somatic OR hereditary)",
        "AND (case report OR cohort OR patient)",
        # Carrier-first / penetrance lane: recruit segregation, cascade, and
        # prospective-carrier studies that report UNAFFECTED carriers, not just
        # affected probands. Each clause is a separate PubMed search whose PMIDs
        # are unioned, so this only broadens recall.
        (
            "AND (penetrance OR segregation OR co-segregation OR cosegregation OR "
            '"cascade screening" OR "cascade testing" OR "unaffected carrier" OR '
            '"asymptomatic carrier" OR "mutation carrier" OR kindred OR '
            '"prospective cohort")'
        ),
    )

    disease_clause = _build_disease_query_clause(disease, disease_terms)

    queries: List[str] = []
    for clause in keyword_clauses:
        query = f"{base_query} {clause}".strip()
        if disease_clause:
            query = f"{query}{disease_clause}"
        if query not in queries:
            queries.append(query)

    synonym_info = f" (+ {len(synonyms)} synonyms)" if synonyms else ""
    disease_info = f" [disease: {disease}]" if disease else ""
    logger.debug(
        "Built %d PubMed keyword queries for %s%s%s",
        len(queries),
        gene_symbol,
        synonym_info,
        disease_info,
    )
    return queries


def discover_pmids_for_gene(
    gene_symbol: str,
    *,
    email: str | None = None,
    max_results: int | None = None,
    pubmind_output: Path | None = None,
    pubmed_output: Path | None = None,
    combined_output: Path | None = None,
    api_key: str | None = None,
    settings: Settings | None = None,
    synonyms: Sequence[str] | None = None,
    disease: str | None = None,
    disease_terms: Sequence[str] | None = None,
) -> PMIDDiscoveryResult:
    """Fetch PMIDs from configured sources, merge, and persist them.

    Every PubMed query is read to its last hit and PubMind is read in full.
    Europe PMC, when enabled, contributes only its first page of at most 1,000
    records; its later hits are neither fetched nor listed.
    The merged set is then held to a PMID cap in the order of
    ``rank_discovered_pmids``. When the cap removes PMIDs, a warning gives the
    counts and the removed PMIDs are saved beside ``combined_output`` as
    ``<name>_over_cap.txt``.

    A PubMed or PubMind query that fails is skipped and listed in
    ``failed_queries``. When every PubMed query fails, or every query of every
    enabled source does, ``DiscoveryError`` is raised instead: an outage must
    not pass for a gene without literature. A Europe PMC failure is not
    recorded that way: once its retries are used up the request error
    propagates and ends discovery.

    Args:
        gene_symbol: Primary gene symbol to search for
        email: NCBI email for API access
        max_results: Cap on the merged PMID set (``settings.max_papers_per_source``
            when None); also the number of records requested from Europe PMC,
            which returns at most 1,000
        pubmind_output: Path to save PubMind PMIDs
        pubmed_output: Path to save PubMed PMIDs
        combined_output: Path to save combined PMIDs
        api_key: NCBI API key for higher rate limits
        settings: Configuration settings
        synonyms: Optional list of gene synonyms to include in PubMed queries

    Returns:
        PMIDDiscoveryResult containing PMIDs from all sources
    """
    settings = settings or get_settings()
    effective_email = email or settings.ncbi_email
    if not effective_email:
        raise ValueError("NCBI email is required for PMID discovery.")

    # Convert synonyms to list for consistent handling
    synonyms_list = list(synonyms) if synonyms else []
    if synonyms_list:
        logger.info(
            "Using %d gene synonyms: %s", len(synonyms_list), ", ".join(synonyms_list)
        )

    effective_max_results = max_results or settings.max_papers_per_source

    # Resolve which sources are active
    use_pubmind = settings.use_pubmind
    use_pubmed = settings.use_pubmed
    use_europepmc = settings.use_europepmc

    if settings.pubmind_only:
        use_pubmed = False
        use_europepmc = False

    if not any([use_pubmind, use_pubmed, use_europepmc]):
        raise ValueError(
            "No literature sources are enabled. Set PUBMIND_ONLY=true to limit to PubMind or toggle USE_PUBMED/USE_EUROPEPMC to disable specific sources."
        )

    # Number of discovery queries that returned each PMID; orders the cap.
    query_hits: Counter[str] = Counter()
    queries_total = 0
    failed_queries: list[dict[str, str]] = []

    # PubMind discovery
    pubmind_pmids: list[str] = []
    if use_pubmind:
        queries_total += 1
        pubmind_fetcher = PubMindFetcher(email=effective_email)
        pubmind_pmids = pubmind_fetcher.fetch_pmids_for_gene(gene_symbol)
        if pubmind_fetcher.last_error:
            failed_queries.append(
                {
                    "source": "PubMind",
                    "query": gene_symbol,
                    "error": pubmind_fetcher.last_error,
                }
            )
        query_hits.update(set(pubmind_pmids))
        if pubmind_output:
            pubmind_fetcher.save_pmids_to_file(pubmind_pmids, pubmind_output)

    # PubMed discovery using keyword-focused queries (with synonyms if provided)
    pubmed_pmids_list: list[str] = []
    if use_pubmed:
        pubmed_client = PubMedClient(api_key=api_key, email=effective_email)
        pubmed_pmids: set[str] = set()
        queries = build_gene_keyword_queries(
            gene_symbol,
            synonyms=synonyms_list or None,
            disease=disease,
            disease_terms=disease_terms,
        )
        pubmed_failures = 0
        for query in queries:
            queries_total += 1
            try:
                query_pmids = set(pubmed_client.search(query))
            except (PubMedError, json.JSONDecodeError) as exc:
                # json.JSONDecodeError: NCBI occasionally returns malformed JSON
                # (e.g. an unescaped newline inside an ERROR string).
                logger.warning("PubMed query failed for '%s': %s", query, exc)
                failed_queries.append(
                    {"source": "PubMed", "query": query, "error": str(exc)}
                )
                pubmed_failures += 1
                continue
            query_hits.update(query_pmids)
            pubmed_pmids.update(query_pmids)
        if queries and pubmed_failures == len(queries):
            raise DiscoveryError(
                f"Every PubMed query for {gene_symbol} failed ({len(queries)}); "
                f"last error: {failed_queries[-1]['error']}"
            )

        pubmed_pmids_list = sorted(pubmed_pmids, key=_pmid_number)
        logger.info(
            "PubMed returned %d unique PMIDs across %d queries",
            len(pubmed_pmids_list),
            len(queries),
        )
        if pubmed_output:
            _save_pmids(pubmed_pmids_list, pubmed_output)

    # EuropePMC discovery
    europepmc_pmids: list[str] = []
    if use_europepmc:
        queries_total += 1
        europepmc_pmids = sorted(
            query_europepmc(gene_symbol, max_results=effective_max_results)
        )
        query_hits.update(europepmc_pmids)

    if failed_queries and len(failed_queries) == queries_total:
        raise DiscoveryError(
            f"Every discovery query for {gene_symbol} failed; last error: "
            f"{failed_queries[-1]['error']}"
        )

    # Merge, de-duplicate and apply the cap in a fixed, documented order.
    ranked_pmids = rank_discovered_pmids(query_hits)
    combined_pmids = ranked_pmids[:effective_max_results]
    removed_by_cap = ranked_pmids[effective_max_results:]
    over_cap_output = (
        Path(combined_output).with_name(f"{Path(combined_output).stem}_over_cap.txt")
        if combined_output
        else None
    )
    if removed_by_cap:
        logger.warning(
            "Discovery found %d unique PMIDs for %s; the PMID cap of %d "
            "(--max-pmids / MAX_PAPERS_PER_SOURCE) removed %d of them, keeping "
            "the PMIDs returned by the most queries, oldest first. Raise the cap "
            "to keep them all. Removed PMIDs: %s",
            len(ranked_pmids),
            gene_symbol,
            effective_max_results,
            len(removed_by_cap),
            over_cap_output or "not saved",
        )
    else:
        logger.info(
            "Discovery found %d unique PMIDs for %s; all kept (PMID cap %d)",
            len(ranked_pmids),
            gene_symbol,
            effective_max_results,
        )

    if combined_output:
        _save_pmids(combined_pmids, combined_output)
    if over_cap_output:
        if removed_by_cap:
            _save_pmids(removed_by_cap, over_cap_output)
        else:
            over_cap_output.unlink(missing_ok=True)

    return PMIDDiscoveryResult(
        pubmind_pmids=pubmind_pmids,
        pubmed_pmids=pubmed_pmids_list,
        europepmc_pmids=europepmc_pmids,
        combined_pmids=combined_pmids,
        synonyms_used=synonyms_list,
        removed_by_cap=removed_by_cap,
        queries_total=queries_total,
        failed_queries=failed_queries,
    )


def _build_disease_query_clause(
    disease: str | None, disease_terms: Sequence[str] | None = None
) -> str:
    terms: list[str] = []
    if disease and disease.strip():
        terms.append(disease.strip())
    terms.extend(
        term.strip() for term in (disease_terms or []) if term and term.strip()
    )

    seen: set[str] = set()
    clauses: list[str] = []
    for term in terms:
        key = term.lower()
        if key in seen:
            continue
        seen.add(key)
        clauses.append(f'"{term}"[Title/Abstract]')

    if not clauses:
        return ""
    if len(clauses) == 1:
        return f" AND {clauses[0]}"
    return f" AND ({' OR '.join(clauses)})"


def _save_pmids(pmids: List[str], output_file: Path) -> None:
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, "w") as handle:
        for pmid in pmids:
            handle.write(f"{pmid}\n")
    logger.info("Saved %d PMIDs to %s", len(pmids), output_file)
