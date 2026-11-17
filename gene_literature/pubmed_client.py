"""Client utilities for interacting with the PubMed E-utilities API."""

from __future__ import annotations

import http.client
import json
import logging
import time
import urllib.parse
import urllib.request
from typing import List, Optional, Tuple

from config.constants import DEFAULT_USER_AGENT

logger = logging.getLogger(__name__)

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# PubMed ESearch serves only the first 9,999 records of a query: ``retstart``
# may not exceed 9,998, and the history server enforces the same limit.
ESEARCH_MAX_RECORDS = 9_999
# PMID bounds for splitting a larger query into ``low:high[uid]`` ranges.
PMID_RANGE = (1, 999_999_999)
# Citations indexed or withdrawn while a query is read may move its hit count
# by this many records, and no more. The PMIDs read for a whole query may fall
# this far short of the count in its first reply; a range read may fall this
# far short of the count its split measured; the two halves of a split may
# differ from the parent's count by this much (a larger gap means PubMed is
# not applying the range, so the split stops).
HIT_COUNT_TOLERANCE = 10
# HTTP requests one search may send: pages, range counts and every retry,
# transport retries included.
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
        the parent's. Each read must hold every PMID its reply reports and come
        within ``HIT_COUNT_TOLERANCE`` of the count measured before it (the
        first reply's for one window, the split's for a range): a short read is
        repeated, a repeat whose reply reports fewer hits does not lower that
        bar, and a read still short fails the query. The unique PMIDs of the
        whole query must then come within the same tolerance of the count in
        its first reply. Failures raise ``PubMedError``, as does a query that
        needs more than ``max_requests`` HTTP requests; a partial list is never
        returned.
        """

        logger.info("Searching PubMed with query: %s", query)
        self._requests_left = self.max_requests
        count, first_page = self._esearch(query, retstart=0)
        if count <= ESEARCH_MAX_RECORDS:
            pmids = self._read_all(query, count, first_reply=(count, first_page))
        else:
            logger.info(
                "PubMed reports %d hits, more than the %d one ESearch returns; "
                "reading them in PMID ranges",
                count,
                ESEARCH_MAX_RECORDS,
            )
            pmids = list(
                dict.fromkeys(self._search_pmid_range(query, *PMID_RANGE, count))
            )
        if count - len(pmids) > HIT_COUNT_TOLERANCE:
            raise PubMedError(
                f"PubMed reported {count:,} hits for the query and returned "
                f"{len(pmids):,} PMIDs, more than {HIT_COUNT_TOLERANCE} short: "
                f"{query}"
            )
        if len(pmids) != count:
            # Within the tolerance: citations indexed or withdrawn while the
            # query was read.
            logger.log(
                logging.WARNING if len(pmids) < count else logging.INFO,
                "PubMed reported %d hits when the query started and returned "
                "%d PMIDs: %s",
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
        counted (``retmax=0``) before any PMID is fetched. A range that fits
        one window is read and must reach the ``count`` its split measured.
        """
        if count <= ESEARCH_MAX_RECORDS:
            return self._read_all(_pmid_range_term(query, low, high), count)
        if low >= high:
            raise PubMedError(
                f"PubMed reports {count:,} hits for the single PMID {low}; the "
                f"PMID range is being ignored for query: {query}"
            )
        middle = (low + high) // 2
        left = self._count(_pmid_range_term(query, low, middle))
        right = self._count(_pmid_range_term(query, middle + 1, high))
        if abs(left + right - count) > HIT_COUNT_TOLERANCE:
            raise PubMedError(
                f"PubMed counts {left:,} hits in PMIDs {low}-{middle} and {right:,} "
                f"in {middle + 1}-{high}, which do not add up to the {count:,} of "
                f"the whole range; refusing to split query: {query}"
            )
        return self._search_pmid_range(
            query, low, middle, left
        ) + self._search_pmid_range(query, middle + 1, high, right)

    def _read_all(
        self,
        term: str,
        expected: int,
        first_reply: Optional[Tuple[int, List[str]]] = None,
    ) -> List[str]:
        """Every PMID of ``term``, a query of at most one ESearch window.

        ``expected`` is the hit count measured before the read. Each attempt
        starts from a first page (``first_reply`` on the first attempt when
        given, a fresh ESearch otherwise) and pages with ``retstart`` until
        the count in that page's reply is reached. The read is complete when it
        holds that many PMIDs and at least ``expected`` less
        ``HIT_COUNT_TOLERANCE``, so a reply that reports fewer hits than were
        measured cannot shorten the read. A read that ends short starts again;
        one still short after ``max_retries`` attempts raises ``PubMedError``.
        """
        floor = expected - HIT_COUNT_TOLERANCE
        attempts = max(1, self.max_retries)
        for attempt in range(1, attempts + 1):
            if attempt > 1:
                time.sleep(min(5, 2 ** (attempt - 2)))
            if attempt == 1 and first_reply is not None:
                count, first_page = first_reply
            else:
                count, first_page = self._esearch(term, retstart=0)
            pmids = list(first_page)
            while len(pmids) < min(count, ESEARCH_MAX_RECORDS):
                _, page = self._esearch(term, retstart=len(pmids))
                if not page:
                    break
                pmids.extend(page)
            unique = list(dict.fromkeys(pmids))
            if len(unique) >= max(count, floor):
                return unique
            logger.warning(
                "PubMed returned %d PMIDs for a query counted at %d hits; its "
                "reply reported %d (attempt %d/%d): %s",
                len(unique),
                expected,
                count,
                attempt,
                attempts,
                term,
            )
        raise PubMedError(
            f"PubMed returned {len(unique):,} PMIDs for a query counted at "
            f"{expected:,} hits; its last reply reported {count:,}: {term}"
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
        """GET one E-utilities endpoint, retrying transport failures.

        Every HTTP attempt, retries included, spends one request of the
        search's ``max_requests``; an attempt beyond them raises
        ``PubMedError`` instead of being sent.
        """
        payload = {**params}
        if self.api_key:
            payload["api_key"] = self.api_key
        if self.email:
            payload["email"] = self.email
        query = urllib.parse.urlencode(payload)
        url = f"{EUTILS_BASE}/{endpoint}?{query}"

        request = urllib.request.Request(
            url, headers={"User-Agent": DEFAULT_USER_AGENT}
        )
        last_error: Optional[Exception] = None
        for attempt in range(1, self.max_retries + 1):
            if self._requests_left <= 0:
                raise PubMedError(
                    f"PubMed query needs more than {self.max_requests:,} HTTP "
                    f"requests (pages, range counts and retries): "
                    f"{params.get('term', '')}"
                ) from last_error
            self._requests_left -= 1
            self._throttle()
            try:
                return self._open(request)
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

    def _open(self, request: urllib.request.Request) -> str:
        """Send one HTTP request and return the reply body as text."""
        with urllib.request.urlopen(request, timeout=self.timeout) as response:
            return response.read().decode("utf-8")
