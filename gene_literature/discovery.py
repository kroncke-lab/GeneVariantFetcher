"""Utilities for combining PubMind, PubMed, and EuropePMC PMID discovery."""

from __future__ import annotations

import json
import logging
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from config.settings import Settings, get_settings
from utils.pubmed_utils import query_europepmc

from .collector import build_gene_query
from .pubmed_client import PubMedClient, PubMedError
from .pubmind_fetcher import PubMindFetcher
from .synonym_finder import (
    MIN_ALIAS_SYMBOL_SHARE,
    AliasCheck,
    SynonymFinder,
    check_aliases_for_open_search,
)

logger = logging.getLogger(__name__)

# How PubMed discovery uses the run's disease terms (DISCOVERY_DISEASE_SCOPE).
# "restrict": every query names every synonym and, with disease terms, carries
# the clause. "union": the restrict scope's queries, plus second-tier queries
# whose PMIDs rank after every other PMID under the cap
# (build_discovery_query_tiers): with disease terms, the four keyword lanes
# without the clause, naming the synonyms check_aliases_for_open_search keeps;
# without disease terms, the queries name the kept synonyms first and the
# dropped ones only in the second tier.
DISCOVERY_DISEASE_SCOPES = ("union", "restrict")
DEFAULT_DISCOVERY_DISEASE_SCOPE = "union"
# The reason recorded for a synonym the user named, which is not checked.
USER_SYNONYM_REASON = "named by the user: not checked"

# Keyword lanes added to the gene query. Each lane is a separate PubMed search
# whose PMIDs are unioned, so a lane only broadens recall.
_KEYWORD_CLAUSES: tuple[str, ...] = (
    "AND (variant OR mutation OR polymorphism)",
    "AND (pathogenic OR germline OR somatic OR hereditary)",
    "AND (case report OR cohort OR patient)",
    # Carrier-first / penetrance lane: recruit segregation, cascade, and
    # prospective-carrier studies that report UNAFFECTED carriers, not just
    # affected probands.
    (
        "AND (penetrance OR segregation OR co-segregation OR cosegregation OR "
        '"cascade screening" OR "cascade testing" OR "unaffected carrier" OR '
        '"asymptomatic carrier" OR "mutation carrier" OR kindred OR '
        '"prospective cohort")'
    ),
)


class DiscoveryError(RuntimeError):
    """Raised when discovery has no usable result: every PubMed query failed,
    or every enabled source did."""


@dataclass
class PMIDDiscoveryResult:
    """Structured representation of PMID discovery results.

    ``failed_queries`` lists each query that returned nothing usable, as
    ``{"source", "query", "error"}``: a PubMed query that still failed or read
    short of its reported hit count after retries, a PubMind lookup that
    failed, or a Europe PMC query that failed. ``queries_total`` counts every
    query attempted, failed or not.

    ``alias_checks`` holds one ``AliasCheck.to_dict()`` per synonym in the
    union scope; ``open_synonyms`` lists the synonyms named with the gene
    symbol in its queries without the disease clause (the four open keyword
    lanes with disease terms, the first-tier queries without). Both are empty
    in the restrict scope, without synonyms, or with PubMed off.
    ``second_tier_pmids`` lists, in rank order, the PMIDs that only the
    union scope's second-tier queries returned; they rank after every other
    PMID, so the PMID cap removes them first.
    """

    pubmind_pmids: List[str]
    pubmed_pmids: List[str]
    europepmc_pmids: List[str]
    combined_pmids: List[str]
    synonyms_used: List[str] = field(default_factory=list)
    removed_by_cap: List[str] = field(default_factory=list)
    queries_total: int = 0
    failed_queries: List[Dict[str, str]] = field(default_factory=list)
    disease_scope: str = DEFAULT_DISCOVERY_DISEASE_SCOPE
    alias_checks: List[Dict[str, Any]] = field(default_factory=list)
    open_synonyms: List[str] = field(default_factory=list)
    second_tier_pmids: List[str] = field(default_factory=list)


def _pmid_number(pmid: str) -> int:
    return int(pmid) if pmid.isdigit() else -1


def rank_discovered_pmids(
    query_hits: Mapping[str, int],
    second_tier_hits: Optional[Mapping[str, int]] = None,
) -> List[str]:
    """Order discovered PMIDs for the discovery cap.

    ``query_hits`` maps each PMID to the number of discovery queries that
    returned it (each PubMed keyword query, PubMind and Europe PMC count once).
    PMIDs returned by more queries come first: in a large, noisy result set
    (an ambiguous gene alias) the keyword queries are what separate variant
    papers from the rest. Ties go to the older paper (lower PMID), where the
    original case and family reports sit. A cap keeps a prefix of this order.

    ``second_tier_hits`` counts, the same way, the queries that only widen
    discovery (the union scope's second tier). A PMID in ``query_hits`` ranks
    by those counts alone, exactly where it would rank without the second
    tier; a PMID only the second tier returned ranks after all of them, by
    its own count, then oldest first. So under any cap the second tier only
    fills room the first-tier PMIDs leave and never displaces one of them.
    """
    first = sorted(
        query_hits,
        key=lambda pmid: (-query_hits[pmid], _pmid_number(pmid), pmid),
    )
    if not second_tier_hits:
        return first
    rest = [pmid for pmid in second_tier_hits if pmid not in query_hits]
    return first + sorted(
        rest,
        key=lambda pmid: (-second_tier_hits[pmid], _pmid_number(pmid), pmid),
    )


def build_gene_keyword_queries(
    gene_symbol: str,
    synonyms: Optional[Sequence[str]] = None,
    disease: Optional[str] = None,
    disease_terms: Optional[Sequence[str]] = None,
    *,
    include_gene_only: bool = True,
) -> List[str]:
    """Return a set of PubMed queries focused on a gene and variant keywords.

    Args:
        gene_symbol: Primary gene symbol to search for
        synonyms: Optional list of gene synonyms to include in queries
        disease: Optional disease term (e.g. "atrial fibrillation"). When set,
            or when ``disease_terms`` holds a term, a disease clause is
            appended to every query. When neither is set (default), the
            queries are the gene-only baseline.
        disease_terms: Optional disease aliases OR-ed into the disease clause.
        include_gene_only: Start with the gene query that has no keyword
            clause (default). False returns only the four keyword lanes.

    Returns:
        List of PubMed query strings
    """
    base_query = f"({build_gene_query(gene_symbol, synonyms)})"
    keyword_clauses: Sequence[str] = (
        ("", *_KEYWORD_CLAUSES) if include_gene_only else _KEYWORD_CLAUSES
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


def build_discovery_query_tiers(
    gene_symbol: str,
    synonyms: Optional[Sequence[str]] = None,
    disease: Optional[str] = None,
    disease_terms: Optional[Sequence[str]] = None,
    *,
    scope: str = DEFAULT_DISCOVERY_DISEASE_SCOPE,
    open_synonyms: Optional[Sequence[str]] = None,
) -> Tuple[List[str], List[str]]:
    """The PubMed queries discovery runs for one gene: (first tier, second tier).

    Under the PMID cap every PMID a first-tier query, PubMind or Europe PMC
    returns ranks ahead of every PMID only a second-tier query returns
    (``rank_discovered_pmids``).

    The ``"restrict"`` scope has no second tier. Its first tier is the five
    ``build_gene_keyword_queries`` queries, with every synonym and, when
    there are disease terms, the disease clause.

    The ``"union"`` scope with disease terms keeps that first tier. Its
    second tier is the four keyword lanes again without the clause, naming
    the symbol and ``open_synonyms``. So, under any cap, it keeps every PMID
    the restrict scope keeps (those naming a disease term, and PubMind's and
    Europe PMC's), and the open lanes add PMIDs only in the room the cap
    leaves.

    The ``"union"`` scope without disease terms names the symbol and
    ``open_synonyms`` in its five first-tier queries, and the other synonyms
    in five second-tier queries of their own. Together these return what the
    restrict scope's five queries return; under the cap, PMIDs that only the
    other synonyms name rank last.

    ``open_synonyms`` is every synonym when None.
    """
    if scope not in DISCOVERY_DISEASE_SCOPES:
        raise ValueError(
            f"discovery disease scope must be one of {DISCOVERY_DISEASE_SCOPES}; "
            f"got {scope!r}"
        )
    if scope == "restrict":
        return (
            build_gene_keyword_queries(
                gene_symbol,
                synonyms=synonyms,
                disease=disease,
                disease_terms=disease_terms,
            ),
            [],
        )
    open_terms = list(synonyms or []) if open_synonyms is None else open_synonyms
    if not _build_disease_query_clause(disease, disease_terms):
        open_keys = {term.strip().lower() for term in open_terms if term}
        others = [
            term.strip()
            for term in synonyms or []
            if term and term.strip() and term.strip().lower() not in open_keys
        ]
        return (
            build_gene_keyword_queries(gene_symbol, synonyms=open_terms),
            _queries_naming_only(others),
        )
    first = build_gene_keyword_queries(
        gene_symbol, synonyms=synonyms, disease=disease, disease_terms=disease_terms
    )
    second = [
        query
        for query in build_gene_keyword_queries(
            gene_symbol, synonyms=open_terms, include_gene_only=False
        )
        if query not in first
    ]
    return first, second


def build_discovery_queries(
    gene_symbol: str,
    synonyms: Optional[Sequence[str]] = None,
    disease: Optional[str] = None,
    disease_terms: Optional[Sequence[str]] = None,
    *,
    scope: str = DEFAULT_DISCOVERY_DISEASE_SCOPE,
    open_synonyms: Optional[Sequence[str]] = None,
) -> List[str]:
    """Every PubMed query of ``build_discovery_query_tiers``, first tier first."""
    first, second = build_discovery_query_tiers(
        gene_symbol,
        synonyms,
        disease,
        disease_terms,
        scope=scope,
        open_synonyms=open_synonyms,
    )
    return first + [query for query in second if query not in first]


def _queries_naming_only(names: Sequence[str]) -> List[str]:
    """The five keyword queries naming only ``names`` (not the gene symbol)."""
    if not names:
        return []
    return build_gene_keyword_queries(names[0], synonyms=names[1:])


def open_search_synonyms(
    checks: Sequence[AliasCheck], *, disease_clause: bool
) -> List[str]:
    """The synonyms the union scope names with the symbol without a disease clause.

    A synonym the check keeps is named there; a dropped one is not. A synonym
    the check could not decide (``keep`` None: its count failed) is treated
    as the restrict scope treats it. With disease terms it is left out of the
    open keyword lanes, since the disease-restricted queries already name it
    as before; without them it is named in the first-tier queries, as the
    restrict scope names every synonym.
    """
    return [
        check.alias
        for check in checks
        if check.keep or (check.keep is None and not disease_clause)
    ]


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
    user_synonyms: Sequence[str] | None = None,
) -> PMIDDiscoveryResult:
    """Fetch PMIDs from configured sources, merge, and persist them.

    The PubMed queries are those of ``build_discovery_query_tiers`` for
    ``settings.discovery_disease_scope``. In the ``"union"`` scope each
    synonym is first checked with ``check_aliases_for_open_search`` (at most
    two PubMed counts per synonym, and one for the symbol when a synonym is
    dropped); ``open_search_synonyms`` then picks the synonyms named with the
    symbol without the disease clause. A synonym also in ``user_synonyms``
    (named by the user) is kept without a check. The checks are logged and
    returned in ``alias_checks``; with ``combined_output`` they are also
    saved beside it as ``<name>_alias_checks.json``. A failed count never
    stops discovery: its synonym is searched as the restrict scope searches
    it.

    Every PubMed query is read to its last hit and PubMind is read in full.
    Europe PMC, when enabled, contributes only its first page of at most 1,000
    records; its later hits are neither fetched nor listed.
    The merged set is then held to a PMID cap in the order of
    ``rank_discovered_pmids``: PubMind, Europe PMC and the first-tier PubMed
    queries rank every PMID they return, and the PMIDs only the second-tier
    queries return follow. When the cap removes PMIDs, a warning gives the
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
        disease: Optional disease term for the disease clause
        disease_terms: Optional disease aliases OR-ed into the disease clause
        user_synonyms: Synonyms the user named (matched to ``synonyms``
            ignoring case); the union scope searches them like the symbol,
            without a check

    Returns:
        PMIDDiscoveryResult containing PMIDs from all sources
    """
    settings = settings or get_settings()
    effective_email = email or settings.ncbi_email
    if not effective_email:
        raise ValueError("NCBI email is required for PMID discovery.")
    disease_scope = _disease_scope(settings)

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

    # Number of discovery queries that returned each PMID; orders the cap. The
    # union scope's second-tier queries count apart (rank_discovered_pmids).
    query_hits: Counter[str] = Counter()
    second_tier_hits: Counter[str] = Counter()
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
    alias_checks: list[dict[str, Any]] = []
    open_synonyms: list[str] = []
    alias_checks_output = (
        Path(combined_output).with_name(
            f"{Path(combined_output).stem}_alias_checks.json"
        )
        if combined_output
        else None
    )
    disease_clause = bool(_build_disease_query_clause(disease, disease_terms))
    if use_pubmed:
        pubmed_client = PubMedClient(api_key=api_key, email=effective_email)
        pubmed_pmids: set[str] = set()
        if disease_scope == "union" and synonyms_list:
            checks = _check_synonyms(
                gene_symbol,
                synonyms_list,
                user_synonyms or [],
                SynonymFinder(
                    email=effective_email, api_key=api_key
                ).count_pubmed_records,
            )
            alias_checks = [check.to_dict() for check in checks]
            open_synonyms = open_search_synonyms(checks, disease_clause=disease_clause)
            _log_alias_checks(gene_symbol, checks, disease_clause=disease_clause)
        first_tier, second_tier = build_discovery_query_tiers(
            gene_symbol,
            synonyms=synonyms_list or None,
            disease=disease,
            disease_terms=disease_terms,
            scope=disease_scope,
            open_synonyms=open_synonyms if disease_scope == "union" else None,
        )
        queries = first_tier + second_tier
        pubmed_failures = 0
        for tier_hits, tier in (
            (query_hits, first_tier),
            (second_tier_hits, second_tier),
        ):
            for query in tier:
                queries_total += 1
                try:
                    query_pmids = set(pubmed_client.search(query))
                except (PubMedError, json.JSONDecodeError) as exc:
                    # json.JSONDecodeError: NCBI occasionally returns malformed
                    # JSON (e.g. an unescaped newline inside an ERROR string).
                    logger.warning("PubMed query failed for '%s': %s", query, exc)
                    failed_queries.append(
                        {"source": "PubMed", "query": query, "error": str(exc)}
                    )
                    pubmed_failures += 1
                    continue
                tier_hits.update(query_pmids)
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
        try:
            europepmc_pmids = sorted(
                query_europepmc(gene_symbol, max_results=effective_max_results),
                key=_pmid_number,
            )
        except Exception as exc:
            logger.warning("Europe PMC discovery failed for '%s': %s", gene_symbol, exc)
            failed_queries.append(
                {
                    "source": "EuropePMC",
                    "query": gene_symbol,
                    "error": str(exc),
                }
            )
            europepmc_pmids = []
        else:
            query_hits.update(europepmc_pmids)

    if failed_queries and len(failed_queries) == queries_total:
        raise DiscoveryError(
            f"Every discovery query for {gene_symbol} failed; last error: "
            f"{failed_queries[-1]['error']}"
        )

    # Merge, de-duplicate and apply the cap in a fixed, documented order.
    ranked_pmids = rank_discovered_pmids(query_hits, second_tier_hits)
    second_tier_pmids = ranked_pmids[len(query_hits) :]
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
            "(--max-pmids / MAX_PAPERS_PER_SOURCE) removed %d of them (%d of the "
            "%d only second-tier queries returned), keeping the PMIDs returned "
            "by the most queries, oldest first, second-tier PMIDs last. Raise "
            "the cap to keep them all. Removed PMIDs: %s",
            len(ranked_pmids),
            gene_symbol,
            effective_max_results,
            len(removed_by_cap),
            min(len(removed_by_cap), len(second_tier_pmids)),
            len(second_tier_pmids),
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
    if alias_checks_output:
        if alias_checks:
            _save_alias_checks(
                alias_checks_output,
                gene_symbol=gene_symbol,
                disease_scope=disease_scope,
                disease_clause=disease_clause,
                alias_checks=alias_checks,
                open_synonyms=open_synonyms,
            )
        else:
            alias_checks_output.unlink(missing_ok=True)

    return PMIDDiscoveryResult(
        pubmind_pmids=pubmind_pmids,
        pubmed_pmids=pubmed_pmids_list,
        europepmc_pmids=europepmc_pmids,
        combined_pmids=combined_pmids,
        synonyms_used=synonyms_list,
        removed_by_cap=removed_by_cap,
        queries_total=queries_total,
        failed_queries=failed_queries,
        disease_scope=disease_scope,
        alias_checks=alias_checks,
        open_synonyms=open_synonyms,
        second_tier_pmids=second_tier_pmids,
    )


def _disease_scope(settings: Settings) -> str:
    """The configured discovery disease scope; the default when unset."""
    scope = str(
        getattr(settings, "discovery_disease_scope", None)
        or DEFAULT_DISCOVERY_DISEASE_SCOPE
    )
    scope = scope.strip().lower()
    if scope not in DISCOVERY_DISEASE_SCOPES:
        raise ValueError(
            f"DISCOVERY_DISEASE_SCOPE must be one of {DISCOVERY_DISEASE_SCOPES}; "
            f"got {scope!r}"
        )
    return scope


def _check_synonyms(
    gene_symbol: str,
    synonyms: Sequence[str],
    user_synonyms: Sequence[str],
    count: Callable[[str], int],
) -> List[AliasCheck]:
    """``check_aliases_for_open_search`` on the synonyms the user did not name.

    A synonym matching one of ``user_synonyms`` (ignoring case) is kept
    without a count. Returns one check per synonym, in input order.
    """
    user_keys = {
        term.strip().lower() for term in user_synonyms if term and term.strip()
    }

    def named_by_user(term: str) -> bool:
        return bool(term) and term.strip().lower() in user_keys

    checked = iter(
        check_aliases_for_open_search(
            gene_symbol,
            [term for term in synonyms if not named_by_user(term)],
            count,
        )
    )
    return [
        AliasCheck(alias=term, keep=True, reason=USER_SYNONYM_REASON)
        if named_by_user(term)
        else next(checked)
        for term in synonyms
    ]


def _log_alias_checks(
    gene_symbol: str, checks: Sequence[AliasCheck], *, disease_clause: bool
) -> None:
    dropped = [check for check in checks if check.keep is False]
    unchecked = [check for check in checks if check.keep is None]
    logger.info(
        "%s: %d of %d synonyms kept for the queries without the disease clause; "
        "dropped (named with %s in fewer than %g%% of their PubMed records), so "
        "searched only %s: %s",
        gene_symbol,
        sum(1 for check in checks if check.keep),
        len(checks),
        gene_symbol,
        MIN_ALIAS_SYMBOL_SHARE * 100,
        "in the disease-restricted queries"
        if disease_clause
        else "in second-tier queries ranked last",
        ", ".join(f"{check.alias} ({check.reason})" for check in dropped) or "none",
    )
    for check in dropped:
        if (
            check.records is not None
            and check.symbol_records is not None
            and check.records > check.symbol_records
        ):
            logger.warning(
                "%s: synonym %s was dropped although %d PubMed records name it, "
                "more than the %d naming %s (%s). If it is the gene's usual name, "
                "pass it with --synonym (gvf extract) so it is searched like the "
                "symbol.",
                gene_symbol,
                check.alias,
                check.records,
                check.symbol_records,
                gene_symbol,
                check.reason,
            )
    if unchecked:
        logger.warning(
            "%s: %d synonym checks failed (%s); %s, as the restrict scope "
            "searches them: %s",
            gene_symbol,
            len(unchecked),
            unchecked[0].error,
            "they are left out of the open keyword lanes and searched in the "
            "disease-restricted queries"
            if disease_clause
            else "they are searched in the first-tier queries",
            ", ".join(check.alias for check in unchecked),
        )


def _save_alias_checks(
    output_file: Path,
    *,
    gene_symbol: str,
    disease_scope: str,
    disease_clause: bool,
    alias_checks: Sequence[Dict[str, Any]],
    open_synonyms: Sequence[str],
) -> None:
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "gene": gene_symbol,
        "disease_scope": disease_scope,
        "disease_clause": disease_clause,
        "min_symbol_share": MIN_ALIAS_SYMBOL_SHARE,
        "open_synonyms": list(open_synonyms),
        "checks": list(alias_checks),
    }
    output_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    logger.info("Saved %d synonym checks to %s", len(alias_checks), output_file)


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
