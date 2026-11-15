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
# The two halves of a split PMID range may differ from the parent's hit count
# by this many records (citations indexed or withdrawn between requests). A
# larger gap means PubMed is not applying the range, so the split stops.
RANGE_SPLIT_TOLERANCE = 10
# ESearch requests one search may spend on pages, range counts and retries.
MAX_REQUESTS_PER_SEARCH = 1_000
# NCBI allows 3 requests per second without an API key and 10 with one.
MIN_REQUEST_INTERVAL = 0.34
MIN_REQUEST_INTERVAL_WITH_KEY = 0.11


class PubMedError(Exception):
    """Raised when communication with the PubMed API fails."""


def _pmid_range_term(query: str, low: int, high: int) -> str:
    return f"({query}) AND {low}:{high}[uid]"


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
        max_requests: int = MAX_REQUESTS_PER_SEARCH,
    ) -> None:
        self.api_key = api_key
        self.email = email
        self.timeout = timeout
        self.max_retries = max_retries
        self.page_size = max(1, min(page_size, ESEARCH_MAX_RECORDS))
        self.max_requests = max_requests
        self.min_interval = (
            MIN_REQUEST_INTERVAL_WITH_KEY if api_key else MIN_REQUEST_INTERVAL
        )
        self._last_request = 0.0
        self._requests_left = max_requests

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------
    def search(self, query: str) -> List[str]:
        """Return every PubMed ID (PMID) that matches ``query``.

        A query with at most 9,999 hits is read page by page with ``retstart``.
        A larger one is split into PMID ranges until each range fits; both
        halves of a split are counted first, and their counts must add up to
        the parent's. Every range must yield as many PMIDs as ESearch reported
        in the reply that started the read: a short read is repeated, then the
        query fails. Failures raise ``PubMedError``, as does a query that needs
        more than ``max_requests`` ESearch requests; a partial list is never
        returned.
        """

        logger.info("Searching PubMed with query: %s", query)
        self._requests_left = self.max_requests
        count, first_page = self._esearch(query, retstart=0)
        if count <= ESEARCH_MAX_RECORDS:
            return self._read_all(query, count, first_page)
        logger.info(
            "PubMed reports %d hits, more than the %d one ESearch returns; "
            "reading them in PMID ranges",
            count,
            ESEARCH_MAX_RECORDS,
        )
        pmids = self._search_pmid_range(query, *PMID_RANGE, count)
        if len(pmids) != count:
            # Each range was read in full; the totals differ only by citations
            # indexed or withdrawn after the first reply.
            logger.info(
                "PubMed reported %d hits when the query started and %d across "
                "its PMID ranges: %s",
                count,
                len(pmids),
                query,
            )
        return pmids

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------
    def _search_pmid_range(
        self, query: str, low: int, high: int, count: int
    ) -> List[str]:
        """Read the ``count`` hits of ``query`` with PMIDs in ``low..high``.

        A range larger than one ESearch window is halved, and both halves are
        counted (``retmax=0``) before any PMID is fetched.
        """
        if count <= ESEARCH_MAX_RECORDS:
            term = _pmid_range_term(query, low, high)
            return self._read_all(term, *self._esearch(term, retstart=0))
        if low >= high:
            raise PubMedError(
                f"PubMed reports {count:,} hits for the single PMID {low}; the "
                f"PMID range is being ignored for query: {query}"
            )
        middle = (low + high) // 2
        left = self._count(_pmid_range_term(query, low, middle))
        right = self._count(_pmid_range_term(query, middle + 1, high))
        if abs(left + right - count) > RANGE_SPLIT_TOLERANCE:
            raise PubMedError(
                f"PubMed counts {left:,} hits in PMIDs {low}-{middle} and {right:,} "
                f"in {middle + 1}-{high}, which do not add up to the {count:,} of "
                f"the whole range; refusing to split query: {query}"
            )
        return self._search_pmid_range(
            query, low, middle, left
        ) + self._search_pmid_range(query, middle + 1, high, right)

    def _read_all(self, term: str, count: int, first_page: List[str]) -> List[str]:
        """Every PMID of ``term``, a query of at most one ESearch window.

        Pages are read with ``retstart`` until ``count`` (reported in the reply
        that carried ``first_page``) is reached. A read that ends short, on an
        empty or truncated page, starts again from a fresh first page; one
        still short after ``max_retries`` attempts raises ``PubMedError``.
        """
        attempts = max(1, self.max_retries)
        for attempt in range(1, attempts + 1):
            if attempt > 1:
                time.sleep(min(5, 2 ** (attempt - 2)))
                count, first_page = self._esearch(term, retstart=0)
            pmids = list(first_page)
            while len(pmids) < min(count, ESEARCH_MAX_RECORDS):
                _, page = self._esearch(term, retstart=len(pmids))
                if not page:
                    break
                pmids.extend(page)
            unique = list(dict.fromkeys(pmids))
            if len(unique) >= count:
                return unique
            logger.warning(
                "PubMed returned %d of %d PMIDs (attempt %d/%d) for query: %s",
                len(unique),
                count,
                attempt,
                attempts,
                term,
            )
        raise PubMedError(
            f"PubMed returned {len(unique):,} of the {count:,} PMIDs it reported "
            f"for query: {term}"
        )

    def _count(self, term: str) -> int:
        """Hit count of ``term`` without fetching any PMID."""
        return self._esearch(term, retstart=0, retmax=0)[0]

    def _esearch(
        self, term: str, *, retstart: int, retmax: Optional[int] = None
    ) -> Tuple[int, List[str]]:
        """One ESearch page: (total hit count, PMIDs from ``retstart``).

        PubMed reports backend failures ("Search Backend failed", "Search is
        temporarily unavailable") as an ``ERROR`` field in an HTTP 200 reply;
        those are retried like network errors before the query fails.
        """
        if retmax is None:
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
            if self._requests_left <= 0:
                raise PubMedError(
                    f"PubMed query needs more than {self.max_requests:,} ESearch "
                    f"requests; narrow it: {term}"
                )
            self._requests_left -= 1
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
