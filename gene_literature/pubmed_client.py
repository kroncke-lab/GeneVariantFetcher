"""Client utilities for interacting with the PubMed E-utilities API."""

from __future__ import annotations

import http.client
import json
import logging
import time
import urllib.parse
import urllib.request
from typing import List, Optional, Tuple

logger = logging.getLogger(__name__)

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
USER_AGENT = "GeneLiteratureCollector/0.1 (+https://github.com/openai)"

# PubMed ESearch serves only the first 9,999 records of a query: ``retstart``
# may not exceed 9,998, and the history server enforces the same limit.
ESEARCH_MAX_RECORDS = 9_999
# PMID bounds for splitting a larger query into ``low:high[uid]`` ranges.
PMID_RANGE = (1, 999_999_999)
# NCBI allows 3 requests per second without an API key and 10 with one.
MIN_REQUEST_INTERVAL = 0.34
MIN_REQUEST_INTERVAL_WITH_KEY = 0.11


class PubMedError(Exception):
    """Raised when communication with the PubMed API fails."""


class PubMedClient:
    """Thin wrapper around the PubMed E-utilities endpoints used by the project."""

    def __init__(
        self,
        api_key: Optional[str] = None,
        email: Optional[str] = None,
        *,
        timeout: float = 15.0,
        max_retries: int = 3,
        page_size: int = ESEARCH_MAX_RECORDS,
    ) -> None:
        self.api_key = api_key
        self.email = email
        self.timeout = timeout
        self.max_retries = max_retries
        self.page_size = max(1, min(page_size, ESEARCH_MAX_RECORDS))
        self.min_interval = (
            MIN_REQUEST_INTERVAL_WITH_KEY if api_key else MIN_REQUEST_INTERVAL
        )
        self._last_request = 0.0

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------
    def search(self, query: str) -> List[str]:
        """Return every PubMed ID (PMID) that matches ``query``.

        Results are read page by page with ``retstart``. A query with more hits
        than ESearch serves is split into PMID ranges until each range fits, so
        no hit is dropped. A shortfall against PubMed's reported count (records
        added or removed while paging) is logged.
        """

        logger.info("Searching PubMed with query: %s", query)
        count, first_page = self._esearch(query, retstart=0)
        if count <= ESEARCH_MAX_RECORDS:
            pmids = self._read_pages(query, count, first_page)
        else:
            logger.info(
                "PubMed reports %d hits, more than the %d one ESearch returns; "
                "reading them in PMID ranges",
                count,
                ESEARCH_MAX_RECORDS,
            )
            pmids = self._search_pmid_range(query, *PMID_RANGE)
        unique = list(dict.fromkeys(pmids))
        if len(unique) < count:
            logger.warning(
                "PubMed reported %d hits but returned %d PMIDs for query: %s",
                count,
                len(unique),
                query,
            )
        logger.debug("PubMed returned %d PMIDs", len(unique))
        return unique

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------
    def _search_pmid_range(self, query: str, low: int, high: int) -> List[str]:
        """Return the hits of ``query`` with PMIDs in ``low..high``, halving the
        range until each part fits in one ESearch result window."""
        ranged = f"({query}) AND {low}:{high}[uid]"
        count, first_page = self._esearch(ranged, retstart=0)
        if count <= ESEARCH_MAX_RECORDS or low >= high:
            return self._read_pages(ranged, count, first_page)
        middle = (low + high) // 2
        return self._search_pmid_range(query, low, middle) + self._search_pmid_range(
            query, middle + 1, high
        )

    def _read_pages(self, term: str, count: int, first_page: List[str]) -> List[str]:
        """Continue from the first page with ``retstart`` until all hits are read."""
        pmids = list(first_page)
        reachable = min(count, ESEARCH_MAX_RECORDS)
        while len(pmids) < reachable:
            _, page = self._esearch(term, retstart=len(pmids))
            if not page:
                break
            pmids.extend(page)
        return pmids

    def _esearch(self, term: str, *, retstart: int) -> Tuple[int, List[str]]:
        """One ESearch page: (total hit count, PMIDs from ``retstart``).

        PubMed reports backend failures ("Search Backend failed", "Search is
        temporarily unavailable") as an ``ERROR`` field in an HTTP 200 reply;
        those are retried like network errors before the query fails.
        """
        retmax = min(self.page_size, ESEARCH_MAX_RECORDS - retstart)
        params = {
            "db": "pubmed",
            "term": term,
            "retstart": str(retstart),
            "retmax": str(retmax),
            "retmode": "json",
        }
        attempts = max(1, self.max_retries)
        for attempt in range(1, attempts + 1):
            result = (
                json.loads(self._request("esearch.fcgi", params)).get("esearchresult")
                or {}
            )
            if not result.get("ERROR"):
                break
            logger.warning(
                "PubMed ESearch error (attempt %d/%d): %s",
                attempt,
                attempts,
                result["ERROR"],
            )
            if attempt == attempts:
                raise PubMedError(f"PubMed ESearch error: {result['ERROR']}")
            time.sleep(min(5, 2 ** (attempt - 1)))
        try:
            count = int(result.get("count", 0))
        except (TypeError, ValueError) as exc:
            raise PubMedError(
                f"PubMed ESearch returned no usable hit count: {result.get('count')!r}"
            ) from exc
        return count, [str(pmid) for pmid in result.get("idlist", [])]

    def _throttle(self) -> None:
        wait = self._last_request + self.min_interval - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        self._last_request = time.monotonic()

    def _request(self, endpoint: str, params: dict) -> str:
        payload = {**params}
        if self.api_key:
            payload["api_key"] = self.api_key
        if self.email:
            payload["email"] = self.email
        query = urllib.parse.urlencode(payload)
        url = f"{EUTILS_BASE}/{endpoint}?{query}"

        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        last_error: Optional[Exception] = None
        for attempt in range(1, self.max_retries + 1):
            self._throttle()
            try:
                with urllib.request.urlopen(request, timeout=self.timeout) as response:
                    return response.read().decode("utf-8")
            except (OSError, http.client.HTTPException) as exc:
                last_error = exc
                logger.warning(
                    "PubMed request failed (attempt %d/%d): %s",
                    attempt,
                    self.max_retries,
                    exc,
                )
                if attempt == self.max_retries:
                    break
                sleep_for = min(5, 2 ** (attempt - 1))
                logger.debug("Sleeping %.1f seconds before retry", sleep_for)
                time.sleep(sleep_for)

        raise PubMedError("Failed to communicate with PubMed") from last_error
