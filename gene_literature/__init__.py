"""Gene-focused literature discovery utilities.

This package provides tools for discovering relevant papers about genes
from PubMind and PubMed. Relevance filtering lives in ``pipeline/filters.py``.

Public API:
    PubMindFetcher - Fetches PMIDs from PubMind for a gene
    discover_pmids_for_gene - Combine PubMind with PubMed E-utilities discovery
"""

from .discovery import discover_pmids_for_gene
from .pubmind_fetcher import PubMindFetcher

__all__ = [
    "PubMindFetcher",
    "discover_pmids_for_gene",
]
