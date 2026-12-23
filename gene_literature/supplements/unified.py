"""Unified supplement fetcher - lists supplements from the API-backed sources.

Tries sources in priority order and deduplicates results:
    PMC (free, via Europe PMC + NCBI eUtils)
    Elsevier (needs ELSEVIER_API_KEY)
    CrossRef

It only lists files. Downloading, and the DOI-page scraping fallback for
publishers with no API here (``harvesting/supplement_scraper.py``), are driven
by ``harvesting/orchestrator.py``.

Usage:
    fetcher = UnifiedSupplementFetcher()
    supplements = fetcher.fetch_all("24667783", "10.1093/hmg/ddu...")
    legacy_dicts = fetcher.to_legacy_format(supplements)
"""

import logging
from typing import Dict, List, Optional

from .base import SupplementFetcher, SupplementFile
from .crossref_fetcher import CrossRefSupplementFetcher
from .elsevier_fetcher import ElsevierSupplementFetcher
from .pmc_fetcher import PMCSupplementFetcher

logger = logging.getLogger(__name__)


class UnifiedSupplementFetcher:
    """Orchestrates supplement retrieval across all tiers.

    Deduplicates by normalized URL so the same supplement isn't
    returned multiple times from different sources.
    """

    def __init__(self, timeout: int = 30):
        self.timeout = timeout
        self.pmc_fetcher = PMCSupplementFetcher(timeout=timeout)
        self.elsevier_fetcher = ElsevierSupplementFetcher(timeout=timeout)
        self.crossref_fetcher = CrossRefSupplementFetcher(timeout=timeout)

        # Ordered list of fetchers to try
        self._fetchers: List[SupplementFetcher] = [
            self.pmc_fetcher,
            self.elsevier_fetcher,
            self.crossref_fetcher,
        ]

    def fetch_all(
        self,
        pmid: str,
        doi: str = "",
        pmcid: Optional[str] = None,
        include_pmc: bool = True,
    ) -> List[SupplementFile]:
        """Fetch supplements from all available tiers, deduplicated.

        Args:
            pmid: PubMed ID
            doi: Digital Object Identifier (optional)
            pmcid: PubMed Central ID when already known by the caller. This
                avoids a redundant PMID->PMCID lookup in the PMC tier.
            include_pmc: False when the caller already knows PMC has no
                supplement files for this paper.

        Returns:
            Deduplicated list of SupplementFile objects from all sources
        """
        all_supplements: List[SupplementFile] = []
        seen_urls: set = set()

        for fetcher in self._fetchers:
            if fetcher is self.pmc_fetcher and not include_pmc:
                continue
            fetcher_name = fetcher.__class__.__name__
            try:
                if isinstance(fetcher, PMCSupplementFetcher):
                    results = fetcher.fetch(pmid, doi, pmcid=pmcid)
                else:
                    results = fetcher.fetch(pmid, doi)
                new_count = 0
                for supp in results:
                    norm_url = supp.normalized_url
                    if norm_url not in seen_urls:
                        seen_urls.add(norm_url)
                        supp.pmid = pmid
                        all_supplements.append(supp)
                        new_count += 1

                if results:
                    logger.info(
                        f"{fetcher_name}: {len(results)} found, "
                        f"{new_count} new (after dedup)"
                    )
            except Exception as e:
                logger.warning(f"{fetcher_name} failed for PMID {pmid}: {e}")
                continue

        logger.info(
            f"Unified fetch for PMID {pmid}: {len(all_supplements)} total supplements"
        )
        return all_supplements

    def to_legacy_format(
        self, supplements: List[SupplementFile]
    ) -> List[Dict[str, str]]:
        """Convert SupplementFile list to legacy dict format.

        For compatibility with existing harvesting/supplement_scraper.py
        consumers that expect List[Dict] with 'url' and 'name' keys.
        """
        return [s.to_dict() for s in supplements]
