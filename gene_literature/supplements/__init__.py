"""Unified supplement retrieval system.

Tiered fetcher architecture:
    Tier 1 (free): PMC via NCBI eUtils / Europe PMC
    Tier 2 (API key): Elsevier
    Tier 2.5 (free): CrossRef

Scraping (harvesting/supplement_scraper.py) is not a tier of this package;
harvesting/orchestrator.py drives it as the fallback.

Public API:
    UnifiedSupplementFetcher - Tries all tiers, deduplicates results
    PMCSupplementFetcher    - Free PMC supplement access
    ElsevierSupplementFetcher - Elsevier API-based access
    CrossRefSupplementFetcher - CrossRef DOI-metadata supplement links
    SupplementFetcher       - Abstract base class
    SupplementFile          - Dataclass for supplement metadata
"""

from .base import SupplementFetcher, SupplementFile
from .crossref_fetcher import CrossRefSupplementFetcher
from .elsevier_fetcher import ElsevierSupplementFetcher
from .pmc_fetcher import PMCSupplementFetcher
from .unified import UnifiedSupplementFetcher

__all__ = [
    "SupplementFetcher",
    "SupplementFile",
    "PMCSupplementFetcher",
    "ElsevierSupplementFetcher",
    "CrossRefSupplementFetcher",
    "UnifiedSupplementFetcher",
]
