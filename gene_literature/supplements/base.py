"""Abstract base class for supplement fetchers.

Defines the interface that all tier-specific fetchers must implement,
plus shared utilities for normalizing supplement file names and URLs.
"""

import logging
import re
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List
from urllib.parse import urlparse

import requests

logger = logging.getLogger(__name__)


@dataclass
class SupplementFile:
    """Metadata for a single supplementary file.

    Compatible with the existing harvesting system's Dict[str, str] format
    (with 'url' and 'name' keys) but adds richer metadata.
    """

    url: str
    name: str
    source: str = ""  # e.g. "pmc", "elsevier", "scraper"
    pmid: str = ""
    pmcid: str = ""
    mime_type: str = ""
    size_bytes: int = 0
    description: str = ""

    def to_dict(self) -> Dict[str, str]:
        """Convert to legacy dict format for compatibility with existing scrapers."""
        return {"url": self.url, "name": self.name}

    @classmethod
    def from_dict(cls, d: Dict[str, str], source: str = "scraper") -> "SupplementFile":
        """Create from legacy dict format."""
        return cls(url=d["url"], name=d.get("name", ""), source=source)

    @property
    def extension(self) -> str:
        """File extension (lowercase, without dot)."""
        path = urlparse(self.url).path
        suffix = Path(path).suffix.lower()
        return suffix.lstrip(".")

    @property
    def normalized_url(self) -> str:
        """URL normalized for deduplication (no fragment, no trailing slash)."""
        return self.url.split("#")[0].rstrip("/")


class SupplementFetcher(ABC):
    """Abstract base for tier-specific supplement fetchers.

    Subclasses must implement:
        fetch(pmid, doi) -> List[SupplementFile]

    Provides shared utilities:
        _clean_filename(name) -> str
    """

    VALID_EXTENSIONS = {
        "pdf",
        "docx",
        "doc",
        "xlsx",
        "xls",
        "csv",
        "tsv",
        "zip",
        "rar",
        "gz",
        "tar",
        "txt",
        "xml",
        "html",
        "pptx",
        "ppt",
        "json",
        "rtf",
        "tiff",
        "tif",
        "png",
        "jpg",
        "jpeg",
        "svg",
        "eps",
        "mp4",
        "avi",
        "mov",
    }

    def __init__(self, timeout: int = 30):
        self.timeout = timeout
        self.session = requests.Session()
        self.session.headers.update(
            {
                "User-Agent": "GeneVariantFetcher/1.0 (Bot for clinical variant extraction)",
                "Accept": "*/*",
            }
        )

    @abstractmethod
    def fetch(self, pmid: str, doi: str = "") -> List[SupplementFile]:
        """Fetch supplement file metadata for a paper.

        Args:
            pmid: PubMed ID
            doi: Digital Object Identifier (optional but improves coverage)

        Returns:
            List of SupplementFile objects found for this paper
        """

    # ------------------------------------------------------------------
    # Utilities
    # ------------------------------------------------------------------

    @staticmethod
    def _clean_filename(name: str) -> str:
        """Sanitize a filename for safe filesystem use."""
        cleaned = re.sub(r"[^\w\-_.\s]", "", name)
        cleaned = re.sub(r"\s+", "_", cleaned.strip())
        return cleaned or "supplement"

    @staticmethod
    def _has_valid_extension(url: str) -> bool:
        """Check if a URL points to a file with a recognized extension."""
        path = urlparse(url).path
        suffix = Path(path).suffix.lower().lstrip(".")
        return suffix in SupplementFetcher.VALID_EXTENSIONS
