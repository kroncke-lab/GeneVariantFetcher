"""
PubMed/NCBI utilities for querying and fetching paper metadata.

This module provides Entrez-based PubMed search, metadata, abstract, DOI and
affiliation lookups plus a Europe PMC search. It is not the only PubMed
client: gene discovery searches through ``gene_literature/pubmed_client.py``.
"""

import logging
import os
from http.client import IncompleteRead
from typing import Any, Dict, List, Optional, Set
from urllib.error import URLError

import requests
from Bio import Entrez
from Bio.Entrez.Parser import ValidationError

from .retry_utils import api_retry, get_standard_retry_decorator

logger = logging.getLogger(__name__)

# Exceptions that should trigger a retry
_RETRYABLE_EXCEPTIONS = (
    requests.exceptions.RequestException,
    requests.exceptions.Timeout,
    ConnectionError,
    TimeoutError,
    IncompleteRead,  # Server closes connection before sending complete response
    URLError,  # General urllib network errors
)


def _set_entrez_email(custom_email: Optional[str] = None) -> str:
    """Set ``Entrez.email`` to the provided value or the configured default."""

    email = custom_email or os.getenv("NCBI_EMAIL")
    if not email:
        # Keep PubMed helpers usable in isolated tests/utilities without
        # requiring full application settings initialization.
        email = "gvf@example.org"
        logger.warning(
            "NCBI_EMAIL is not set; falling back to '%s' for Entrez requests.", email
        )
    Entrez.email = email
    return email


_pubmed_retry = get_standard_retry_decorator(
    max_attempts=3,
    retry_exceptions=_RETRYABLE_EXCEPTIONS,
)


@_pubmed_retry
def query_pubmed_with_entrez(
    query: str,
    max_results: int = 100,
    sort: str = "relevance",
    email: Optional[str] = None,
) -> List[str]:
    """
    Query PubMed using Bio.Entrez and return PMIDs.

    Uses the official Biopython Entrez interface. Pipeline discovery does not
    call this; it searches through ``gene_literature.pubmed_client.PubMedClient``.

    Args:
        query: PubMed search query (e.g., "BRCA1[Gene Symbol]")
        max_results: Maximum number of results to return (default: 100)
        sort: Sort order - "relevance", "pub_date", or "first_author" (default: "relevance")

    Returns:
        List of PMID strings

    Example:
        >>> pmids = query_pubmed_with_entrez("BRCA1[Gene Symbol]", max_results=50)
        >>> print(f"Found {len(pmids)} papers")
    """
    logger.info(f"Querying PubMed with query: {query}")

    try:
        _set_entrez_email(email)
        handle = Entrez.esearch(db="pubmed", term=query, retmax=max_results, sort=sort)
        record = Entrez.read(handle)
        handle.close()

        pmids = record.get("IdList", [])
        logger.info(f"PubMed query returned {len(pmids)} PMIDs")

        return pmids

    except _RETRYABLE_EXCEPTIONS as exc:
        logger.warning(
            "Transient error during PubMed query for '%s'; raising for retry",
            query,
            exc_info=exc,
        )
        raise
    except (ValidationError, ValueError) as exc:
        logger.error("PubMed query returned malformed data for '%s': %s", query, exc)
        return []


@api_retry
def fetch_paper_metadata(
    pmid: str, email: Optional[str] = None
) -> Optional[Dict[str, Any]]:
    """
    Fetch metadata for a single paper from PubMed.

    Uses the Entrez ESummary API to retrieve comprehensive metadata
    including title, authors, journal, publication date, etc.

    Args:
        pmid: PubMed ID (as string)

    Returns:
        Dictionary containing paper metadata, or None if fetch fails

    Example:
        >>> metadata = fetch_paper_metadata("12345678")
        >>> print(metadata.get("Title"))
    """
    logger.debug(f"Fetching metadata for PMID: {pmid}")

    try:
        _set_entrez_email(email)
        handle = Entrez.esummary(db="pubmed", id=pmid)
        record = Entrez.read(handle)
        handle.close()

        if not record:
            logger.warning(f"No metadata found for PMID: {pmid}")
            return None

        # ESummary returns a list with one document
        metadata = record[0] if isinstance(record, list) else record

        logger.debug(f"Successfully fetched metadata for PMID: {pmid}")
        return metadata

    except _RETRYABLE_EXCEPTIONS as exc:
        logger.warning(
            "Transient error fetching metadata for PMID %s; raising for retry",
            pmid,
            exc_info=exc,
        )
        raise
    except (ValidationError, ValueError, IndexError, KeyError) as exc:
        logger.error("Malformed metadata response for PMID %s: %s", pmid, exc)
        return None


def fetch_paper_abstract(pmid: str, email: Optional[str] = None) -> Optional[str]:
    """
    Fetch the abstract text for a paper from PubMed.

    This wrapper handles failures gracefully so callers don't have to guard
    against retries exhausting and raising. After retries are exhausted, the
    function returns ``None`` and logs the error.
    """

    try:
        return _fetch_paper_abstract_with_retry(pmid, email=email)
    except Exception as exc:
        logger.error(
            "Failed to fetch abstract for PMID %s after retries; returning None. Error: %s",
            pmid,
            exc,
        )
        return None


_abstract_retry = get_standard_retry_decorator(
    retry_exceptions=_RETRYABLE_EXCEPTIONS,
    max_attempts=3,
    multiplier=1.5,
    min_wait=1.0,
    max_wait=15.0,
)


@_abstract_retry
def _fetch_paper_abstract_with_retry(
    pmid: str, email: Optional[str] = None
) -> Optional[str]:
    """Retryable helper that performs the actual Entrez fetch."""
    logger.debug(f"Fetching abstract for PMID: {pmid}")

    _set_entrez_email(email)
    handle = Entrez.efetch(db="pubmed", id=pmid, rettype="abstract", retmode="text")
    abstract = handle.read()
    handle.close()

    if abstract:
        logger.debug(f"Successfully fetched abstract for PMID: {pmid}")
        return abstract

    logger.warning(f"No abstract found for PMID: {pmid}")
    return None


@api_retry
def get_doi_from_pmid(pmid: str, email: Optional[str] = None) -> Optional[str]:
    """
    Get the DOI for a paper given its PMID.

    Args:
        pmid: PubMed ID (as string)

    Returns:
        DOI string, or None if not found

    Example:
        >>> doi = get_doi_from_pmid("12345678")
        >>> print(doi)
        '10.1038/nature12345'
    """
    logger.debug(f"Fetching DOI for PMID: {pmid}")

    try:
        _set_entrez_email(email)
        # Fetch the full record in XML format
        handle = Entrez.efetch(db="pubmed", id=pmid, rettype="xml", retmode="xml")
        records = Entrez.read(handle)
        handle.close()

        # Navigate the XML structure to find DOI
        if records and "PubmedArticle" in records:
            for article in records["PubmedArticle"]:
                article_ids = article.get("PubmedData", {}).get("ArticleIdList", [])
                for article_id in article_ids:
                    if (
                        hasattr(article_id, "attributes")
                        and article_id.attributes.get("IdType") == "doi"
                    ):
                        doi = str(article_id)
                        logger.debug(f"Found DOI {doi} for PMID {pmid}")
                        return doi

        logger.warning(f"No DOI found for PMID: {pmid}")
        return None

    except _RETRYABLE_EXCEPTIONS as exc:
        logger.warning(
            "Transient error fetching DOI for PMID %s; raising for retry",
            pmid,
            exc_info=exc,
        )
        raise
    except (ValidationError, ValueError, KeyError, IndexError) as exc:
        logger.error("Malformed DOI response for PMID %s: %s", pmid, exc)
        return None


@api_retry
def _efetch_pubmed_articles(pmids: List[str], email: Optional[str] = None):
    _set_entrez_email(email)
    handle = Entrez.efetch(
        db="pubmed", id=",".join(pmids), rettype="xml", retmode="xml"
    )
    records = Entrez.read(handle)
    handle.close()
    return records


def batch_fetch_affiliations(
    pmids: List[str], batch_size: int = 200, email: Optional[str] = None
) -> Dict[str, str]:
    """PMID -> first non-empty author affiliation string, via batched EFetch.

    A last-resort signal for cohort geographic origin (the study's author country).
    Returns only PMIDs where an affiliation was found; failures are skipped.
    """
    out: Dict[str, str] = {}
    for i in range(0, len(pmids), batch_size):
        batch = [str(p) for p in pmids[i : i + batch_size]]
        try:
            records = _efetch_pubmed_articles(batch, email=email)
        except Exception as exc:  # noqa: BLE001
            logger.error("Failed to efetch affiliations for batch at %d: %s", i, exc)
            continue
        articles = records["PubmedArticle"] if "PubmedArticle" in records else []
        for article in articles:
            try:
                medline = article["MedlineCitation"]
                pmid = str(medline["PMID"])
                authors = medline.get("Article", {}).get("AuthorList", []) or []
                affiliation = None
                for author in authors:
                    for entry in author.get("AffiliationInfo") or []:
                        text = str(entry.get("Affiliation") or "").strip()
                        if text:
                            affiliation = text
                            break
                    if affiliation:
                        break
                if affiliation:
                    out[pmid] = affiliation
            except (KeyError, TypeError, ValueError):
                continue
    return out


EUROPEPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPEPMC_MAX_PAGE_SIZE = 1000


@api_retry
def _fetch_europepmc_page(params: Dict[str, Any]) -> Dict[str, Any]:
    """Fetch and decode one Europe PMC REST search page with retry."""
    try:
        response = requests.get(EUROPEPMC_SEARCH_URL, params=params, timeout=30)
        response.raise_for_status()
        data = response.json()
    except _RETRYABLE_EXCEPTIONS as exc:
        logger.warning(
            "Transient error querying Europe PMC (cursorMark=%s); raising for retry",
            params.get("cursorMark"),
            exc_info=exc,
        )
        raise
    if not isinstance(data, dict):
        raise ValueError(f"Europe PMC returned non-object JSON ({type(data).__name__})")
    return data


def query_europepmc(gene_symbol: str, max_results: int = 100) -> Set[str]:
    """
    Query Europe PMC for papers mentioning a gene symbol using cursor paging.

    Europe PMC caps each page at 1,000 records. This helper follows
    ``cursorMark`` / ``nextCursorMark`` across pages until all hits are read or
    ``max_results`` unique PMIDs have been collected. Records without a PMID
    are skipped. When additional pages remain beyond ``max_results``, a warning
    logs the reported ``hitCount`` so truncation is never silent.

    Args:
        gene_symbol: Gene symbol to search for
        max_results: Maximum number of unique PMIDs to collect (default: 100)

    Returns:
        Set of PMID strings

    Raises:
        The request or JSON decode error once per-page ``api_retry`` attempts
        are exhausted, rather than returning a silently truncated partial set.

    Example:
        >>> pmids = query_europepmc("BRCA1", max_results=50)
        >>> print(pmids)
    """
    if max_results <= 0:
        return set()

    logger.info(
        "Querying Europe PMC for gene symbol: %s (max_results=%d)",
        gene_symbol,
        max_results,
    )

    pmids: Set[str] = set()
    cursor_mark = "*"
    seen_cursors: Set[str] = {cursor_mark}
    pages = 0
    records_seen = 0
    hit_count: Optional[int] = None
    has_more_pages = False
    # Guard against runaway pagination if a server never repeats a cursor or
    # serves mostly non-PMID records.
    max_pages = max(25, (max_results // 200) + 25)

    while len(pmids) < max_results and pages < max_pages:
        remaining = max_results - len(pmids)
        if pages == 0:
            page_size = min(max_results, EUROPEPMC_MAX_PAGE_SIZE)
        else:
            page_size = min(
                max(remaining, min(max_results, 100)),
                EUROPEPMC_MAX_PAGE_SIZE,
            )
        params = {
            "query": f"{gene_symbol}",
            "format": "json",
            "pageSize": page_size,
            "resultType": "core",
            "cursorMark": cursor_mark,
        }
        data = _fetch_europepmc_page(params)
        pages += 1

        if hit_count is None and data.get("hitCount") is not None:
            try:
                hit_count = int(data["hitCount"])
            except (TypeError, ValueError):
                hit_count = None

        result_list = data.get("resultList")
        if result_list is None:
            results: List[Any] = []
        elif isinstance(result_list, dict):
            raw_results = result_list.get("result", [])
            if not isinstance(raw_results, list):
                raise ValueError("Europe PMC resultList.result is not a list")
            results = raw_results
        else:
            raise ValueError("Europe PMC resultList is not a JSON object")

        if not results:
            has_more_pages = False
            break

        records_seen += len(results)
        for result in results:
            if isinstance(result, dict) and result.get("pmid"):
                pmids.add(str(result["pmid"]))
                if len(pmids) >= max_results:
                    break

        next_cursor = data.get("nextCursorMark")
        if not next_cursor or str(next_cursor) in seen_cursors:
            has_more_pages = False
            break
        has_more_pages = True
        cursor_mark = str(next_cursor)
        seen_cursors.add(cursor_mark)

    capped_with_more = (len(pmids) >= max_results or pages >= max_pages) and (
        has_more_pages or (hit_count is not None and hit_count > records_seen)
    )
    if capped_with_more:
        logger.warning(
            "Europe PMC returned %d PMIDs for %s across %d page(s) before reaching "
            "limit (max_results=%d, reported hitCount=%s); additional hits were not fetched",
            len(pmids),
            gene_symbol,
            pages,
            max_results,
            hit_count if hit_count is not None else "unknown",
        )
    else:
        logger.info(
            "Europe PMC returned %d PMIDs for %s across %d page(s)",
            len(pmids),
            gene_symbol,
            pages,
        )
    return pmids


def batch_fetch_metadata(
    pmids: List[str], batch_size: int = 200, email: Optional[str] = None
) -> Dict[str, Dict[str, Any]]:
    """
    Fetch metadata for multiple papers in batches.

    This is more efficient than fetching metadata one paper at a time.

    Args:
        pmids: List of PMIDs
        batch_size: Number of PMIDs to fetch per batch (default: 200)

    Returns:
        Dictionary mapping PMIDs to their metadata

    Example:
        >>> pmids = ["12345678", "87654321"]
        >>> metadata_dict = batch_fetch_metadata(pmids)
        >>> print(metadata_dict["12345678"]["Title"])
    """
    logger.info(f"Fetching metadata for {len(pmids)} papers in batches of {batch_size}")

    metadata_dict = {}

    # Process in batches
    for i in range(0, len(pmids), batch_size):
        batch = pmids[i : i + batch_size]
        batch_ids = ",".join(batch)

        try:
            _set_entrez_email(email)
            handle = Entrez.esummary(db="pubmed", id=batch_ids)
            records = Entrez.read(handle)
            handle.close()

            # Parse the batch results
            for record in records:
                if "Id" in record:
                    pmid = str(record["Id"])
                    metadata_dict[pmid] = record

            logger.debug(f"Fetched metadata for batch {i // batch_size + 1}")

        except Exception as e:
            logger.error(f"Failed to fetch metadata for batch starting at {i}: {e}")
            continue

    logger.info(f"Successfully fetched metadata for {len(metadata_dict)} papers")
    return metadata_dict
