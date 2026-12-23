"""
Automatic synonym discovery for genes using NCBI Gene database.

This module provides functionality to:
1. Query NCBI Gene database for official gene synonyms and aliases
2. Select synonyms automatically by source (automatic_synonym_selection);
   there is no interactive selection
3. Return selected synonyms for use in PubMed searches
4. Check which aliases name the gene often enough in PubMed to be searched
   without a disease clause (check_aliases_for_open_search)
"""

import logging
import time
from dataclasses import asdict, dataclass
from typing import Any, Callable, Dict, List, Optional, Sequence, Set

import requests
from requests.adapters import HTTPAdapter, Retry

from .collector import build_gene_query

logger = logging.getLogger(__name__)

# Share of the PubMed records naming an alias (title or abstract) that must
# also name the gene symbol before discovery searches the alias without a
# disease clause.
MIN_ALIAS_SYMBOL_SHARE = 0.01


class SynonymFinderError(Exception):
    """Raised when synonym lookup fails."""


@dataclass
class GeneSynonym:
    """Represents a gene synonym with metadata."""

    term: str
    source: str  # e.g., "official_symbol", "alias", "other_designations"
    gene_id: Optional[int] = None


@dataclass
class AliasCheck:
    """Whether discovery may search one alias without the disease clause.

    ``keep`` is True for an alias the check keeps, False for one it drops, and
    None for one it could not check (``error`` then holds the failed count's
    error). ``records`` counts the PubMed records naming the alias in title or
    abstract and ``with_symbol`` those that also name the gene symbol; either
    is None when it was not counted. ``symbol_records`` counts the records
    naming the gene symbol: it is counted once, only when the check drops an
    alias, and is None otherwise.
    """

    alias: str
    keep: Optional[bool]
    reason: str
    records: Optional[int] = None
    with_symbol: Optional[int] = None
    error: Optional[str] = None
    symbol_records: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


class SynonymFinder:
    """
    Finds gene synonyms using NCBI Gene database.

    Uses the NCBI E-utilities API to search for genes and retrieve their
    official symbols, aliases, and other designations.
    """

    BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

    def __init__(
        self,
        email: Optional[str] = None,
        api_key: Optional[str] = None,
        retry_attempts: int = 3,
    ):
        """
        Initialize the SynonymFinder.

        Args:
            email: Email address for NCBI API (recommended)
            api_key: NCBI API key for higher rate limits (optional)
            retry_attempts: Number of retry attempts for failed requests
        """
        self.email = email
        self.api_key = api_key
        self.retry_attempts = retry_attempts

        # Configure session with retry logic
        self.session = requests.Session()
        retry_strategy = Retry(
            total=retry_attempts,
            backoff_factor=1,
            status_forcelist=[429, 500, 502, 503, 504],
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

    def find_gene_synonyms(
        self,
        gene: str,
        include_other_designations: bool = True,
    ) -> List[GeneSynonym]:
        """
        Find synonyms for a given gene.

        Args:
            gene: Gene name or symbol to search for
            include_other_designations: Include other gene designations

        Returns:
            List of GeneSynonym objects

        Raises:
            SynonymFinderError: If the API request fails
        """
        logger.info("Searching for synonyms of '%s'", gene)

        # Step 1: Search for the gene to get Gene ID
        gene_id = self._search_gene(gene)
        if gene_id is None:
            logger.warning("No gene found for '%s'", gene)
            return []

        logger.info("Found Gene ID: %s", gene_id)

        # Step 2: Fetch gene summary to get synonyms
        synonyms = self._fetch_gene_summary(gene_id, include_other_designations)

        logger.info("Found %d synonyms for '%s'", len(synonyms), gene)

        return synonyms

    def _search_gene(self, gene: str) -> Optional[int]:
        """
        Search for a gene in NCBI Gene database.

        Args:
            gene: Gene name or symbol

        Returns:
            Gene ID if found, None otherwise
        """
        url = f"{self.BASE_URL}/esearch.fcgi"

        # Resolve the exact official symbol first. A bare "[Gene Name]" search
        # ranks by relevance, so a colliding symbol resolves to the more-studied
        # gene (e.g. "TTN" returned TTR/transthyretin 7276 ahead of titin 7273).
        # "[Preferred Symbol]" matches only the gene whose current official
        # symbol is exactly this token; fall back to the broader field for
        # inputs given as a full gene name rather than a symbol.
        for field in ("Preferred Symbol", "Gene Name"):
            params = {
                "db": "gene",
                # Quote the term so multi-word names (e.g. "lamin A/C") are
                # searched as one phrase; unquoted, NCBI splits on spaces and
                # only the last token is bound to the field.
                "term": f'"{gene}"[{field}] AND human[Organism]',
                "retmode": "json",
                "retmax": 1,  # Only need the top result
            }
            if self.email:
                params["email"] = self.email
            if self.api_key:
                params["api_key"] = self.api_key

            try:
                response = self._request(url, params)
                data = response.json()
            except SynonymFinderError:
                # _request already wraps request failures; don't double-wrap.
                raise
            except Exception as e:
                logger.error("Failed to search for gene '%s': %s", gene, e)
                raise SynonymFinderError(f"Gene search failed: {e}") from e

            id_list = data.get("esearchresult", {}).get("idlist", [])
            if id_list:
                return int(id_list[0])

        return None

    def _fetch_gene_summary(
        self,
        gene_id: int,
        include_other_designations: bool,
    ) -> List[GeneSynonym]:
        """
        Fetch gene summary including synonyms.

        Args:
            gene_id: NCBI Gene ID
            include_other_designations: Include other gene designations

        Returns:
            List of GeneSynonym objects
        """
        params = {
            "db": "gene",
            "id": str(gene_id),
            "retmode": "json",
        }

        if self.email:
            params["email"] = self.email
        if self.api_key:
            params["api_key"] = self.api_key

        url = f"{self.BASE_URL}/esummary.fcgi"

        try:
            response = self._request(url, params)
            data = response.json()

            result = data.get("result", {}).get(str(gene_id), {})
            synonyms = []

            # Official symbol
            official_symbol = result.get("name")
            if official_symbol:
                synonyms.append(
                    GeneSynonym(
                        term=official_symbol,
                        source="official_symbol",
                        gene_id=gene_id,
                    )
                )

            # Aliases (common synonyms)
            aliases = result.get("otheraliases", "").split(", ")
            for alias in aliases:
                alias = alias.strip()
                if alias:
                    synonyms.append(
                        GeneSynonym(
                            term=alias,
                            source="alias",
                            gene_id=gene_id,
                        )
                    )

            # Other designations (if requested)
            if include_other_designations:
                other_designations = result.get("otherdesignations", "").split("|")
                for designation in other_designations:
                    designation = designation.strip()
                    if designation:
                        synonyms.append(
                            GeneSynonym(
                                term=designation,
                                source="other_designation",
                                gene_id=gene_id,
                            )
                        )

            return synonyms

        except Exception as e:
            logger.error("Failed to fetch gene summary for ID %s: %s", gene_id, e)
            raise SynonymFinderError(f"Gene summary fetch failed: {e}") from e

    def count_pubmed_records(self, term: str) -> int:
        """Number of PubMed records matching ``term``: an ESearch for no IDs.

        PubMed reports a backend failure ("Search Backend failed") as an
        ``ERROR`` field in an HTTP 200 reply, and now and then sends a reply
        that is not JSON. Either is asked for again, up to ``retry_attempts``
        replies in all, after 1, 2, then at most 5 seconds, as
        ``PubMedClient`` retries an ``ERROR`` reply. The last such reply, a
        reply without a usable count, and a failed request raise
        ``SynonymFinderError``.
        """
        params = {"db": "pubmed", "term": term, "retmax": 0, "retmode": "json"}
        if self.email:
            params["email"] = self.email
        if self.api_key:
            params["api_key"] = self.api_key

        attempts = max(1, self.retry_attempts)
        result: Dict[str, Any] = {}
        for attempt in range(1, attempts + 1):
            response = self._request(f"{self.BASE_URL}/esearch.fcgi", params)
            try:
                result = response.json().get("esearchresult") or {}
                problem = (
                    f"PubMed ESearch error: {result['ERROR']}"
                    if result.get("ERROR")
                    else None
                )
            except ValueError as e:
                problem = f"PubMed count reply is not JSON: {e}"
            if problem is None:
                break
            logger.warning(
                "PubMed count failed (attempt %d/%d) for %s: %s",
                attempt,
                attempts,
                term,
                problem,
            )
            if attempt == attempts:
                raise SynonymFinderError(problem)
            time.sleep(min(5, 2 ** (attempt - 1)))
        try:
            return int(result["count"])
        except (KeyError, TypeError, ValueError) as e:
            raise SynonymFinderError(
                f"PubMed ESearch returned no usable count: {result.get('count')!r}"
            ) from e

    def _request(self, url: str, params: dict) -> requests.Response:
        """
        Make an HTTP request with retry logic.

        Args:
            url: URL to request
            params: Query parameters

        Returns:
            Response object

        Raises:
            SynonymFinderError: If request fails after retries
        """
        for attempt in range(self.retry_attempts):
            try:
                # Add delay to respect NCBI rate limits (3 requests/sec without API key)
                if attempt > 0:
                    delay = 2**attempt  # Exponential backoff
                    logger.debug("Retrying request after %ds delay...", delay)
                    time.sleep(delay)
                else:
                    # Small delay between requests
                    time.sleep(0.34)

                response = self.session.get(url, params=params, timeout=30)
                response.raise_for_status()
                return response

            except requests.RequestException as e:
                logger.warning("Request attempt %d failed: %s", attempt + 1, e)
                if attempt == self.retry_attempts - 1:
                    raise SynonymFinderError(
                        f"Request failed after {self.retry_attempts} attempts"
                    ) from e

        # Should not reach here, but just in case
        raise SynonymFinderError("Request failed")


def automatic_synonym_selection(
    gene: str,
    synonyms: List[GeneSynonym],
    include_official: bool = True,
    include_aliases: bool = True,
    include_other_designations: bool = False,
) -> List[str]:
    """
    Automatically select synonyms for batch/non-interactive mode.

    Args:
        gene: Original gene name
        synonyms: List of found synonyms
        include_official: Include official gene symbols
        include_aliases: Include gene aliases
        include_other_designations: Include verbose other designations

    Returns:
        List of selected synonym terms
    """
    if not synonyms:
        logger.info("No synonyms found for '%s'", gene)
        return []

    selected: Set[str] = set()

    for syn in synonyms:
        # Filter by source type
        if syn.source == "official_symbol" and include_official:
            selected.add(syn.term)
        elif syn.source == "alias" and include_aliases:
            selected.add(syn.term)
        elif syn.source == "other_designation" and include_other_designations:
            selected.add(syn.term)

    # Remove the primary gene if it's in the list (avoid duplication)
    selected.discard(gene)
    selected.discard(gene.upper())
    selected.discard(gene.lower())

    result = sorted(selected)
    logger.info(
        "Automatically selected %d synonyms for '%s': %s",
        len(result),
        gene,
        ", ".join(result) if result else "(none)",
    )
    return result


def check_aliases_for_open_search(
    gene_symbol: str,
    aliases: Sequence[str],
    count: Callable[[str], int],
    *,
    min_symbol_share: float = MIN_ALIAS_SYMBOL_SHARE,
) -> List[AliasCheck]:
    """Decide which aliases discovery may search without a disease clause.

    ``count`` returns the number of PubMed records matching a query. For each
    alias it is asked for the records naming the alias in title or abstract,
    then for those that also name ``gene_symbol``. An alias is kept when at
    least ``min_symbol_share`` of its records name the symbol, and dropped
    otherwise: an abbreviation that also means something else (SCN5A's "IVF",
    BRCA2's "FAD", BRCA1's "IRIS") shares a record with the symbol about once
    in a thousand or less, a name for the gene several times in a hundred or
    more (hERG for KCNH2: about six). Searched without the disease clause, a
    dropped alias would bring in mostly unrelated papers. An alias no record
    names is kept, since it adds nothing, and its second count is skipped.

    The share is of the alias's records, so an alias with more than
    ``1 / min_symbol_share`` times the symbol's records is always dropped,
    even when it is the gene's usual name and the official symbol is rare
    (STING for STING1). When the check drops an alias, the symbol's records
    are counted, once, and set on every check as ``symbol_records``, so a
    dropped alias with more records than the symbol can be reported.

    Every check is independent of PubMed's answer for any other alias, except
    for failures: when a count fails (after ``count``'s own retries), that
    alias and every alias not yet checked are left undecided (``keep`` None),
    each with the error recorded, and no other count is sent, so a PubMed
    outage costs one failed count rather than one per alias.

    Returns one ``AliasCheck`` per alias, in input order.
    """
    checks: List[AliasCheck] = []
    failure: Optional[str] = None
    symbol_term = build_gene_query(gene_symbol)
    for alias in aliases:
        if not alias or not alias.strip():
            checks.append(
                AliasCheck(alias=alias, keep=True, reason="blank: names nothing")
            )
            continue
        if failure is not None:
            checks.append(
                AliasCheck(
                    alias=alias,
                    keep=None,
                    reason="not checked: an earlier PubMed count failed",
                    error=failure,
                )
            )
            continue
        records: Optional[int] = None
        alias_term = build_gene_query(alias)
        try:
            records = count(alias_term)
            if records == 0:
                checks.append(
                    AliasCheck(
                        alias=alias,
                        keep=True,
                        reason="no PubMed record names it",
                        records=0,
                    )
                )
                continue
            with_symbol = count(f"({alias_term}) AND ({symbol_term})")
        except Exception as exc:  # noqa: BLE001 - recorded; discovery continues
            failure = f"{type(exc).__name__}: {exc}"
            checks.append(
                AliasCheck(
                    alias=alias,
                    keep=None,
                    reason="not checked: its PubMed count failed",
                    records=records,
                    error=failure,
                )
            )
            continue
        share = with_symbol / records
        keep = share >= min_symbol_share
        checks.append(
            AliasCheck(
                alias=alias,
                keep=keep,
                reason=(
                    f"{with_symbol:,} of {records:,} records also name "
                    f"{gene_symbol} ({share:.2%}; "
                    f"{'at least' if keep else 'below'} {min_symbol_share * 100:g}%)"
                ),
                records=records,
                with_symbol=with_symbol,
            )
        )
    if failure is None and any(check.keep is False for check in checks):
        try:
            symbol_records = count(symbol_term)
        except Exception as exc:  # noqa: BLE001 - only reporting depends on it
            logger.info(
                "Could not count the PubMed records naming %s: %s", gene_symbol, exc
            )
        else:
            for check in checks:
                check.symbol_records = symbol_records
    return checks
