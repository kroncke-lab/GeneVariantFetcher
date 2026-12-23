"""
Orchestrator Module

Main PMCHarvester class that coordinates all harvesting operations:
- Converts PMIDs to PMCIDs
- Downloads full-text and supplemental files
- Creates unified markdown files for LLM processing
"""

import csv
import datetime
import json
import os
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import unquote, urljoin, urlparse
from xml.etree.ElementTree import ParseError

import requests
from bs4 import BeautifulSoup
from config.constants import REUSE_FULL_CONTEXT_BYTES
from config.settings import get_settings
from utils.bootstrap import initialize_runtime
from utils.logging_utils import get_logger

from utils.resilience import CircuitBreaker, ResilientAPIClient

from .doi_resolver import DOIResolver
from .elsevier_api import ElsevierAPIClient
from .format_converters import FormatConverter
from .free_text_fetch_service import fetch_main_content_for_free_text
from .free_text_flow import initialize_free_text_access
from .free_text_output_service import (
    source_from_free_text_flags,
    write_free_text_output,
)
from .pmc_api import NON_ARTICLE_LINKOUT_DOMAINS, PMCAPIClient
from .pmc_pow import attach_pmc_pow_cookie, is_pmc_pow_challenge
from .content_validation import (
    has_substantive_supplement_content,
    publisher_shell_reason,
    validate_content_quality,
)
from .persistence import (
    append_paywalled_entry,
    append_success_entry,
    initialize_harvest_logs,
    write_pmid_status_file,
)
from .supplement_processing_service import (
    SUPPLEMENT_PROVENANCE_SUPPLEMENT_CONTAINER,
    process_supplement_files,
)
from .springer_api import SpringerAPIClient
from .supplement_reference_parser import check_supplement_gap
from gene_literature.supplements import UnifiedSupplementFetcher
from gene_literature.supplements.pmc_fetcher import timed_out
from . import pmc_oa_bucket
from .artifacts_log import ArtifactsLog
from .figure_extractor import (
    CaptionExtractionResult,
    extract_from_html as extract_captions_from_html,
    extract_from_jats_xml as extract_captions_from_jats_xml,
    merge_results as merge_caption_results,
    render_captions_markdown,
    save_captions_json,
)
from .supplement_link_resolver import (
    looks_like_supplement_file,
    pmc_article_url,
    pmc_supplement_url,
)
from .supplement_scraper import SupplementScraper
from .unpaywall_api import UnpaywallClient
from .repository_pdf_fallback import RepositoryPDFRecovery, write_repository_source
from .wiley_api import WileyAPIClient

logger = get_logger(__name__)


_DOI_RE = re.compile(r"10\.\d{4,9}/[^\s\"'<>]+", re.IGNORECASE)


def _normalized_image_url(value: str, base_url: str = "") -> str:
    """Return a comparable form of a figure image URL.

    Caption extraction resolves hrefs against the page while a raw ``<img
    src>`` may be protocol-relative or carry a CDN resize query, so the two
    sides of a caption↔image join have to be normalized before comparison.
    """

    raw = str(value or "").strip()
    if not raw:
        return ""
    if base_url:
        raw = urljoin(base_url, raw)
    parsed = urlparse(raw)
    host = (parsed.netloc or "").lower()
    return f"{host}{parsed.path}" if host else parsed.path


def _clean_doi(value: str) -> str:
    """Delegate to the canonical cleaner (see :mod:`utils.doi`).

    Harvest-time DOIs come from metadata fields and from rendered page bodies.
    The latter can glue the next word onto the identifier with no delimiter,
    which the shared cleaner trims at a digit-to-capitalised-word boundary.
    """
    from utils.doi import clean_doi

    return clean_doi(value)


def _doi_from_text(text: str) -> str:
    """Pull the article DOI out of free text (metadata value or abstract body).

    Prefer a ``doi:``-labelled match — that is the NLM citation line for the
    article itself — before falling back to the first DOI anywhere in the text,
    so we never mistake a reference's DOI for the paper's own.
    """
    if not text:
        return ""
    labelled = re.search(r"doi:\s*(10\.\d{4,9}/[^\s\"'<>]+)", text, flags=re.IGNORECASE)
    if labelled:
        return _clean_doi(labelled.group(1))
    match = _DOI_RE.search(text)
    return _clean_doi(match.group(0)) if match else ""


# =============================================================================
# INPUT VALIDATION
# =============================================================================

# PMID pattern: 1-8 digit numeric string
PMID_PATTERN = re.compile(r"^\d{1,8}$")
ABSTRACT_ONLY_FALLBACK_MARKER = "abstract-only fallback"
SUPPLEMENT_DOWNLOAD_ATTEMPTS = 3
# These refuse scripts for every file, so one 403 settles a paper. A publisher
# may refuse one file and serve the next, so its other files are still asked for.
SCRIPT_REFUSING_HOSTS = frozenset({"pmc.ncbi.nlm.nih.gov", "europepmc.org"})
# Hang for minutes when they hang, so a timeout there is not retried.
EUROPE_PMC_HOSTS = frozenset({"www.ebi.ac.uk", "europepmc.org"})
# Status recorded on a paper whose supplements no unattended route can deliver.
SUPPLEMENT_NOT_AVAILABLE = "supplement not available automatically"
# Aliased from config.constants so the consolidate-prior-downloads path in
# pipeline/steps.py and this thin-context gate stay in lockstep. Allow an
# env-var override (GVF_REUSE_FULL_CONTEXT_BYTES) for one-off tuning.
THIN_FULL_CONTEXT_BYTES = int(
    os.environ.get("GVF_REUSE_FULL_CONTEXT_BYTES", REUSE_FULL_CONTEXT_BYTES)
)
PUBLISHER_SHELL_MARKERS = (
    "eletters should relate to an article recently published",
    "comments and feedback on aha/asa scientific statements",
    "access through your institution",
    "institutional sign in",
    "please enable javascript",
    "enable cookies",
    "purchase access",
    "rent this article",
    "subscribe to this journal",
    "sign in to view",
)


class ValidationError(Exception):
    """Raised when input validation fails."""

    pass


def validate_pmid_format(pmid: str) -> bool:
    """
    Validate that a PMID has correct format.

    Args:
        pmid: PMID string to validate

    Returns:
        True if valid, False otherwise
    """
    if not pmid:
        return False
    # Strip whitespace and check format
    return bool(PMID_PATTERN.match(str(pmid).strip()))


def validate_pmid_list(pmids: List[str]) -> Tuple[List[str], List[str]]:
    """
    Validate a list of PMIDs and return valid/invalid lists.

    Args:
        pmids: List of PMID strings

    Returns:
        Tuple of (valid_pmids, invalid_pmids)
    """
    valid = []
    invalid = []

    for pmid in pmids:
        pmid_str = str(pmid).strip()
        if validate_pmid_format(pmid_str):
            valid.append(pmid_str)
        else:
            invalid.append(pmid_str)

    return valid, invalid


def validate_output_directory(output_dir: Path) -> None:
    """
    Validate that output directory is writable.

    Args:
        output_dir: Path to output directory

    Raises:
        ValidationError: If output directory is not writable
    """
    if output_dir.exists():
        if not output_dir.is_dir():
            raise ValidationError(
                f"Output path exists but is not a directory: {output_dir}"
            )
        if not os.access(output_dir, os.W_OK):
            raise ValidationError(f"Output directory is not writable: {output_dir}")
    else:
        # Check if parent directory is writable (so we can create output_dir)
        parent = output_dir.parent
        if parent.exists() and not os.access(parent, os.W_OK):
            raise ValidationError(
                f"Cannot create output directory (parent not writable): {output_dir}"
            )


def full_context_needs_retry(full_context_path: Path, output_dir: Path) -> bool:
    """Return True when an existing FULL_CONTEXT artifact is not usable full text."""
    if not full_context_path.exists():
        return True

    try:
        file_size = full_context_path.stat().st_size
    except OSError:
        return True

    if file_size == 0:
        return True

    try:
        with open(full_context_path, encoding="utf-8", errors="ignore") as f:
            # A long abstract can end well beyond the old 12 KB cutoff.
            head = f.read(4 * 1024 * 1024)
    except OSError:
        return True

    normalized = head[:12_000].lower()
    if ABSTRACT_ONLY_FALLBACK_MARKER in normalized:
        return True

    if any(
        marker in normalized for marker in PUBLISHER_SHELL_MARKERS
    ) or publisher_shell_reason(head):
        return not has_substantive_supplement_content(head)

    if file_size >= THIN_FULL_CONTEXT_BYTES:
        return False

    pmid = full_context_path.name.replace("_FULL_CONTEXT.md", "")
    status_file = output_dir / "pmid_status" / f"{pmid}.json"
    if status_file.exists():
        try:
            with open(status_file, encoding="utf-8") as f:
                status_data = json.load(f)
        except (OSError, json.JSONDecodeError):
            status_data = {}
        status = str(status_data.get("status") or "").lower()
        source = str(status_data.get("source") or "").lower()
        if status == "abstract_only" or source == "pubmed_abstract":
            return True

    return False


def validate_harvest_inputs(pmids: List[str], output_dir: Path) -> List[str]:
    """
    Validate all inputs for the harvest operation.

    Args:
        pmids: List of PMIDs to process
        output_dir: Path to output directory

    Returns:
        List of valid PMIDs (after filtering out invalid ones)

    Raises:
        ValidationError: If critical validation fails
    """
    # Check PMID list is not empty
    if not pmids:
        raise ValidationError(
            "PMID list is empty. Provide at least one PMID to process."
        )

    # Validate PMIDs format
    valid_pmids, invalid_pmids = validate_pmid_list(pmids)

    if invalid_pmids:
        logger.warning(
            f"Skipping {len(invalid_pmids)} invalid PMIDs: {invalid_pmids[:5]}"
            + (
                f"... and {len(invalid_pmids) - 5} more"
                if len(invalid_pmids) > 5
                else ""
            )
        )

    if not valid_pmids:
        raise ValidationError(
            f"No valid PMIDs found. All {len(pmids)} PMIDs have invalid format. "
            f"PMIDs must be 1-8 digit numbers (e.g., 12345678)."
        )

    # Validate output directory
    validate_output_directory(output_dir)

    return valid_pmids


from utils.manifest import Manifest, ManifestEntry, Stage, Status


class PMCHarvester:
    """Harvests full-text and supplemental materials from PubMed Central."""

    SUSPICIOUS_FREE_URL_DOMAINS = NON_ARTICLE_LINKOUT_DOMAINS

    @property
    def _should_extract_figures(self) -> bool:
        """Check if figure extraction is enabled in settings."""
        try:
            return get_settings().extract_figures
        except Exception:
            return False

    def __init__(self, output_dir: str = "pmc_harvest", gene_symbol: str = None):
        """
        Initialize PMC Harvester.

        Args:
            output_dir: Directory to save harvested files
            gene_symbol: Target gene symbol, recorded in the manifest and
                passed to the source fetchers
        """
        initialize_runtime()

        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
        self.paywalled_log = self.output_dir / "paywalled_missing.csv"
        self.success_log = self.output_dir / "successful_downloads.csv"
        self.abstract_only_log = self.output_dir / "abstract_only_fallback.csv"
        self.gene_symbol = gene_symbol

        # Initialize session with browser-like headers
        self.session = requests.Session()
        HEADERS = {
            "User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/131.0.0.0 Safari/537.36",
            "Accept": "text/html,application/xhtml+xml,application/xml;q=0.9,image/avif,image/webp,image/apng,*/*;q=0.8,application/signed-exchange;v=b3;q=0.7",
            "Accept-Language": "en-US,en;q=0.9",
            "Accept-Encoding": "gzip, deflate, br",
            "Referer": "https://pubmed.ncbi.nlm.nih.gov/",
            "DNT": "1",
            "Connection": "keep-alive",
            "Upgrade-Insecure-Requests": "1",
        }
        self.session.headers.update(HEADERS)

        # Initialize component modules
        self.pmc_api = PMCAPIClient(session=self.session)
        self.doi_resolver = DOIResolver(
            session=self.session, paywalled_log=self.paywalled_log
        )
        self.scraper = SupplementScraper()
        self.converter = FormatConverter()

        # Initialize publisher API clients (optional - uses API keys from settings/env if available)
        elsevier_api_key = None
        elsevier_insttoken = None
        wiley_api_key = None
        springer_api_key = None
        try:
            settings = get_settings()
            elsevier_api_key = settings.elsevier_api_key
            elsevier_insttoken = settings.elsevier_insttoken
            wiley_api_key = settings.wiley_api_key
            springer_api_key = getattr(settings, "springer_api_key", None)
        except Exception:
            pass  # Settings validation may fail if other keys are missing

        # Fall back to environment variables if not in settings
        if springer_api_key is None:
            springer_api_key = os.environ.get("SPRINGER_API_KEY")

        self.elsevier_api = ElsevierAPIClient(
            api_key=elsevier_api_key,
            insttoken=elsevier_insttoken,
            session=self.session,
        )
        self.wiley_api = WileyAPIClient(api_key=wiley_api_key, session=self.session)
        self.springer_api = SpringerAPIClient(
            api_key=springer_api_key, session=self.session
        )

        # Initialize Unpaywall client (free service, uses NCBI_EMAIL)
        ncbi_email = os.environ.get("NCBI_EMAIL", "gvf@example.com")
        self.unpaywall = UnpaywallClient(email=ncbi_email, session=self.session)

        # Initialize circuit breakers for API resilience
        self.elsevier_circuit = CircuitBreaker(
            "elsevier", max_failures=5, reset_timeout=60
        )
        self.wiley_circuit = CircuitBreaker("wiley", max_failures=5, reset_timeout=60)
        self.springer_circuit = CircuitBreaker(
            "springer", max_failures=5, reset_timeout=60
        )

        # Create resilient API clients with circuit breaker protection
        self.elsevier_client = ResilientAPIClient(
            self.elsevier_api, self.elsevier_circuit
        )
        self.wiley_client = ResilientAPIClient(self.wiley_api, self.wiley_circuit)
        self.springer_client = ResilientAPIClient(
            self.springer_api, self.springer_circuit
        )

        initialize_harvest_logs(self.paywalled_log, self.success_log)

        # Tier 3.5: Browser HTML fallback (lazy — no browser spawned until used).
        # Enabled by default (ENABLE_BROWSER_HTML_FALLBACK defaults to true); the
        # fetcher reads that flag to gate fetch(). Set it false to opt out.
        self.browser_html = None
        try:
            from .browser_html import BrowserHTMLFetcher

            settings_obj = get_settings()
            self.browser_html = BrowserHTMLFetcher(
                scraper=self.scraper,
                converter=self.converter,
                session=self.session,
                output_dir=self.output_dir,
                settings=settings_obj,
                validate_content_quality=validate_content_quality,
            )
        except Exception as e:
            logger.debug(f"Browser HTML fallback not available: {e}")
            self.browser_html = None

    def _log_paywalled(
        self, pmid: str, reason: str, url: str, classification: str = ""
    ) -> None:
        """
        Log a paper to the paywalled/missing CSV.

        Args:
            pmid: PubMed ID
            reason: Why the paper couldn't be downloaded
            url: URL attempted or PubMed URL
            classification: One of PAYWALLED, CAPTCHA_BLOCKED,
                INSTITUTIONAL_ACCESS, SUPPLEMENT_ONLY, API_LIMIT, or empty.
        """
        append_paywalled_entry(
            self.paywalled_log, pmid, reason, url, classification=classification
        )

    def _write_pmid_status(
        self, pmid: str, status: str, details: Dict[str, Any] = None
    ) -> None:
        """
        Write the status of a PMID to a JSON file.

        Args:
            pmid: PubMed ID
            status: Status of the PMID (downloaded, extracted, failed, paywalled, no_variants)
            details: Dictionary of details to write to the file
        """
        write_pmid_status_file(self.output_dir, pmid, status, details)

    def _extract_pmc_figures(
        self,
        pmcid: str,
        pmid: str,
        artifacts: Optional["ArtifactsLog"] = None,
    ) -> Tuple[int, "CaptionExtractionResult"]:
        """
        Extract figure images and captions from a PMC article page.

        PMC articles embed figures in the HTML rather than ship them as
        separate downloads. We:
          1. Fetch the article HTML once.
          2. Pull every ``<figure>`` block via ``figure_extractor`` so we
             have caption + image_url pairs.
          3. Download each image (existing behaviour) and persist a
             ``{PMID}_figures/captions.json`` mapping filenames to
             captions for downstream auditability.

        Args:
            pmcid: PubMed Central ID
            pmid: PubMed ID (for output directory naming)
            artifacts: Optional artifacts log to populate.

        Returns:
            Tuple of (downloaded_count, caption_extraction_result). The
            caption result is empty when nothing usable was found.
        """
        empty_captions = CaptionExtractionResult()
        if not self._should_extract_figures:
            return 0, empty_captions

        if not pmcid:
            return 0, empty_captions

        # Create figures directory
        figures_dir = self.output_dir / f"{pmid}_figures"
        figures_dir.mkdir(exist_ok=True)

        try:
            # Fetch the PMC article page
            pmc_url = f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/"
            response = self.session.get(pmc_url, timeout=30)
            response.raise_for_status()
            html_text = response.text
        except Exception as e:
            self._note_refusal(e, pmc_url, pmid)
            logger.warning(f"Failed to fetch PMC article HTML for {pmcid}: {e}")
            return 0, empty_captions

        # Extract structured caption metadata from the page. Pass the page URL
        # so supplement/image hrefs are recorded absolute — PMC writes them
        # relative, and an unresolved href can never be fetched later.
        try:
            captions_result = extract_captions_from_html(html_text, base_url=pmc_url)
        except Exception as e:
            logger.warning(f"Caption extraction failed for {pmcid}: {e}")
            captions_result = CaptionExtractionResult()

        # Map image_url -> caption for filename pairing below. Both sides are
        # normalized (absolute, query/fragment stripped) because the caption
        # extractor resolves hrefs against the page while the raw <img src> may
        # stay protocol-relative or carry a CDN resize query — an exact string
        # match missed those and silently fell through to positional pairing.
        caption_by_url: Dict[str, Any] = {}
        for fig in captions_result.figures:
            if fig.image_url:
                caption_by_url[_normalized_image_url(fig.image_url, pmc_url)] = fig

        try:
            soup = BeautifulSoup(html_text, "html.parser")

            figure_urls: List[str] = []
            for img in soup.find_all("img"):
                src = img.get("src", "") or img.get("data-src", "")
                if src and "cdn.ncbi.nlm.nih.gov/pmc" in src:
                    if "logo" in src.lower() or "icon" in src.lower():
                        continue
                    # Match on the path, not the raw src: a CDN resize query
                    # ("image.jpg?w=600") is still a figure image.
                    if (
                        urlparse(src)
                        .path.lower()
                        .endswith((".jpg", ".jpeg", ".png", ".gif"))
                    ):
                        figure_urls.append(src)

            if not figure_urls:
                logger.debug(f"No figures found in PMC article {pmcid}")
                return 0, captions_result

            downloaded = 0
            captions_index: List[Dict[str, Any]] = []
            ordered_captions = list(captions_result.figures)

            for i, url in enumerate(figure_urls, 1):
                try:
                    ext = ".jpg"
                    for e in [".png", ".gif", ".jpeg"]:
                        if e in url.lower():
                            ext = e
                            break

                    filename = f"fig_pmc_{i}{ext}"
                    filepath = figures_dir / filename

                    img_response = self.session.get(url, timeout=30)
                    img_response.raise_for_status()

                    content = img_response.content
                    valid = (
                        content[:4]
                        in (
                            b"\x89PNG",
                            b"\xff\xd8\xff\xe0",
                            b"\xff\xd8\xff\xe1",
                            b"GIF8",
                        )
                        or content[:4] == b"\xff\xd8\xff\xdb"
                    )

                    if not valid:
                        logger.debug(f"Skipped non-image content from {url}")
                        continue

                    filepath.write_bytes(content)
                    downloaded += 1
                    logger.debug(
                        f"Downloaded figure: {filename} ({len(content)} bytes)"
                    )

                    # Attach caption: prefer URL-keyed match; otherwise
                    # use the i-th caption as a positional fallback. The two
                    # are recorded distinctly — positional pairing walks every
                    # matching <img>, not just semantic figures, so one banner
                    # or equation shifts the sequence and hands a pedigree the
                    # next figure's caption. Consumers that act on a caption
                    # (vision triage) must use url-bound entries only.
                    cap = caption_by_url.get(_normalized_image_url(url, pmc_url))
                    cap_binding = "url" if cap is not None else None
                    if cap is None and i - 1 < len(ordered_captions):
                        cap = ordered_captions[i - 1]
                        cap_binding = "positional"
                    cap_label = cap.label if cap else None
                    cap_title = cap.title if cap else None
                    cap_text = cap.text if cap else None
                    fig_id = cap.figure_id if cap else None

                    captions_index.append(
                        {
                            "filename": filename,
                            "label": cap_label,
                            "title": cap_title,
                            "text": cap_text,
                            "figure_id": fig_id,
                            "source_url": url,
                            "binding": cap_binding,
                        }
                    )

                    if artifacts is not None:
                        artifacts.record_figure(
                            ArtifactsLog.figure_artifact_from_path(
                                filepath,
                                source="pmc_html",
                                source_url=url,
                                caption_label=cap_label,
                                caption_title=cap_title,
                                caption_text=cap_text,
                                figure_id=fig_id,
                            )
                        )

                except Exception as e:
                    logger.warning(f"Failed to download figure from {url}: {e}")
                    continue

            # Persist captions sidecar — gives a quick audit answer for
            # "did we capture caption N for figure N?".
            if captions_index:
                try:
                    captions_path = figures_dir / "captions.json"
                    import json as _json

                    captions_path.write_text(
                        _json.dumps(captions_index, indent=2),
                        encoding="utf-8",
                    )
                except Exception as e:
                    logger.warning(f"Failed to write captions.json for {pmid}: {e}")

            if downloaded > 0:
                print(f"  ✓ Extracted {downloaded} figures from PMC article")
                logger.info(f"Extracted {downloaded} figures from PMC article {pmcid}")

            return downloaded, captions_result
        except Exception as e:
            logger.warning(f"Failed to extract figures from PMC article {pmcid}: {e}")
            return 0, captions_result

    @staticmethod
    def _markdown_missing_body(markdown: str) -> bool:
        """
        Detect whether the converted markdown is missing main body text.

        Returns True when only the abstract is present or the content
        is suspiciously short, signalling that we should try an HTML scrape.
        """
        if not markdown:
            return True
        headings = [line for line in markdown.splitlines() if line.startswith("### ")]
        non_abstract = [h for h in headings if not h.startswith("### Abstract")]
        return (len(non_abstract) == 0) or (len(markdown) < 2000)

    # ------------------------------------------------------------------
    # Refused hosts
    # ------------------------------------------------------------------

    @staticmethod
    def _supplement_host(url: str) -> str:
        """The host that answers *url*; the old PMC address only redirects."""
        parsed = urlparse(url or "")
        host = (parsed.hostname or "").lower()
        if host == "www.ncbi.nlm.nih.gov" and parsed.path.startswith("/pmc/articles/"):
            return "pmc.ncbi.nlm.nih.gov"
        return host

    def _note_refusal(self, exc: Exception, url: str, pmid: str) -> bool:
        """Remember a host that answered 403 for this paper."""
        # ``Response`` is falsy for 4xx, so compare with None.
        response = getattr(exc, "response", None)
        if response is None or getattr(response, "status_code", None) != 403:
            return False
        refused = self.__dict__.setdefault("_refused_hosts", {}).setdefault(pmid, [])
        for candidate in (url, getattr(response, "url", None)):
            host = self._supplement_host(str(candidate or ""))
            if host and host not in refused:
                refused.append(host)
        return True

    def _hosts_refusing(self, pmid: str) -> List[str]:
        return self.__dict__.get("_refused_hosts", {}).get(pmid, [])

    # ------------------------------------------------------------------
    # Supplements
    # ------------------------------------------------------------------

    def _lookup_pmc_bucket(
        self, pmcid: str, pmid: str
    ) -> Optional[pmc_oa_bucket.BucketArticle]:
        """What NCBI's public bucket holds for a paper, or None if unanswered."""
        try:
            article = pmc_oa_bucket.lookup_article(pmcid, pmid)
        except (ValueError, ParseError, requests.RequestException) as exc:
            logger.warning("PMC public bucket lookup failed for %s: %s", pmcid, exc)
            return None
        self.__dict__.setdefault("_bucket_articles", {})[pmid] = article
        return article

    def get_supplemental_files(
        self, pmcid: str, pmid: str, doi: str
    ) -> List[Dict[str, Any]]:
        """
        List supplemental files: NCBI's public bucket, then APIs, then scraping.

        A bucket listing is complete for an open-access paper, so nothing else
        is asked once it names files. When the bucket has the paper but no
        files (author manuscripts always; open-access papers without
        supplements), the other PMC addresses are skipped because they serve
        the same record; the publisher routes still run.

        Args:
            pmcid: PubMed Central ID
            pmid: PubMed ID (for logging)
            doi: Digital Object Identifier (for fallback scraping)

        Returns:
            List of supplement file dictionaries with 'url' and 'name' keys,
            plus 'base_url' and 'original_url' for PMC supplements
        """
        all_supplements = []

        # 1. NCBI's public bucket
        article = self._lookup_pmc_bucket(pmcid, pmid) if pmcid else None
        if article and article.files:
            listed = [
                {
                    "url": f.url,
                    "name": f.name,
                    "description": f.description,
                    "source": "pmc_oa_bucket"
                    + (
                        f":{SUPPLEMENT_PROVENANCE_SUPPLEMENT_CONTAINER}"
                        if f.advertised
                        else ""
                    ),
                    # The PMC page address of the same file, used only if the
                    # bucket download fails.
                    "base_url": pmc_article_url(pmcid),
                    "original_url": pmc_supplement_url(pmcid, f.name),
                }
                for f in article.files
                if not self.scraper._is_known_non_supplement_file(f.name)
            ]
            if listed:
                print(f"  ✓ Found {len(listed)} supplemental files in PMC's bucket")
                return listed
        ask_pmc = article is None or article.status == pmc_oa_bucket.ABSENT

        # 2. Unified fetcher: PMC (Europe PMC + XML + NCBI OA), Elsevier API,
        # then the CrossRef listing
        try:
            unified = UnifiedSupplementFetcher(timeout=30)
            supplements = unified.fetch_all(
                pmid, doi or "", pmcid=pmcid, include_pmc=ask_pmc
            )
            if supplements:
                legacy = unified.to_legacy_format(supplements)
                # Add PMC base_url for URL variant generation if available
                if pmcid:
                    pmc_base_url = f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/"
                    for f in legacy:
                        f["base_url"] = pmc_base_url
                        f["original_url"] = f.get("url", "")
                logger.info(
                    f"Unified fetcher found {len(legacy)} supplements for PMID {pmid}"
                )
                print(f"  ✓ Found {len(legacy)} supplemental files via unified fetcher")
                all_supplements.extend(legacy)
        except Exception as e:
            logger.warning(f"Unified supplement fetcher failed for {pmid}: {e}")

        # 3. Fallback: PMC HTML scraping for non-OA PMC articles
        if not all_supplements and pmcid and ask_pmc:
            pmc_html_supps = self.scrape_pmc_html_supplements(pmcid, pmid)
            if pmc_html_supps:
                logger.info(
                    "PMC HTML scraper found %s supplements for PMID %s (%s)",
                    len(pmc_html_supps),
                    pmid,
                    pmcid,
                )
                print(
                    f"  ✓ Found {len(pmc_html_supps)} supplemental files via PMC HTML"
                )
                all_supplements.extend(pmc_html_supps)

        all_supplements = [
            f
            for f in all_supplements
            if not self.scraper._is_known_non_supplement_file(
                f.get("name") or Path(urlparse(f.get("url", "")).path).name
            )
        ]

        # 4. Fallback: DOI-based web scraping (existing logic)
        if not all_supplements and doi:
            print(f"  - Falling back to DOI scraping for {doi}")
            return self.doi_resolver.resolve_and_scrape_supplements(
                doi, pmid, self.scraper
            )
        elif not all_supplements:
            print("  - API failed and no DOI available. Cannot scrape.")
            pmc_url = (
                f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/"
                if pmcid
                else "N/A"
            )
            self._log_paywalled(
                pmid,
                "Supplemental files API failed, no DOI",
                pmc_url,
                classification="SUPPLEMENT_ONLY",
            )

        return all_supplements

    def scrape_pmc_html_supplements(
        self, pmcid: str, pmid: str = ""
    ) -> List[Dict[str, Any]]:
        """
        Scrape supplement links from PMC HTML when OA APIs return no files.

        This targets public-access (non-OA) PMC pages where supplement links are
        visible in HTML but not exposed by OA-specific supplement APIs.
        """
        if not pmcid:
            return []

        base_url = f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
        if self._supplement_host(base_url) in self._hosts_refusing(pmid):
            return []
        found_files: List[Dict[str, Any]] = []
        seen: set[str] = set()

        try:
            # NCBI guidance: keep requests at or below 3 req/s.
            time.sleep(0.35)
            response = self.session.get(base_url, timeout=30)
            response.raise_for_status()
        except Exception as exc:
            self._note_refusal(exc, base_url, pmid)
            logger.warning("PMC HTML supplement fetch failed for %s: %s", pmcid, exc)
            return []

        soup = BeautifulSoup(response.text, "html.parser")

        # Prefer supplementary sections, then fall back to all links.
        candidate_links = []
        selectors = [
            "div#mc-supplementary-materials a[href]",
            "div.supplementary-material a[href]",
            "div.suppl-data a[href]",
            'section[id*="supplement"] a[href]',
        ]
        for selector in selectors:
            candidate_links.extend(soup.select(selector))
        if not candidate_links:
            candidate_links = soup.select("a[href]")

        file_exts = (".xlsx", ".xls", ".csv", ".tsv", ".zip", ".pdf", ".doc", ".docx")
        for link in candidate_links:
            href = (link.get("href") or "").strip()
            if not href:
                continue

            link_text = link.get_text(" ", strip=True).lower()
            href_l = href.lower()
            is_suppish = any(
                token in (link_text + " " + href_l)
                for token in (
                    "supplement",
                    "supplementary",
                    "table s",
                    "appendix",
                    "/bin/",
                )
            )
            if not is_suppish and not href_l.endswith(file_exts):
                continue

            normalized = self.scraper._normalize_pmc_url(href, base_url)
            filename = Path(urlparse(normalized).path).name
            if not filename:
                continue
            if self.scraper._is_known_non_supplement_file(filename):
                continue
            if filename.lower().startswith("pmc") and "." not in filename:
                continue
            if normalized in seen:
                continue

            seen.add(normalized)
            found_files.append(
                {
                    "url": normalized,
                    "name": filename,
                    "base_url": base_url,
                    "original_url": href,
                }
            )

        return found_files

    def download_supplement(
        self,
        url: str,
        output_path: Path,
        pmid: str,
        filename: str,
        base_url: str = None,
        original_url: str = None,
    ) -> bool:
        """
        Download a supplemental file.

        A file in NCBI's public bucket comes from there, checked against NCBI's
        checksum. Other PMC supplements are tried at several addresses. An
        address that answers 403 is not retried, and PMC and Europe PMC are not
        asked again for this paper; a publisher's other files still are.

        Args:
            url: URL of the supplement file
            output_path: Path to save the file
            pmid: PubMed ID (for logging)
            filename: Name of the file (for logging)
            base_url: Base URL of the article page (for PMC URL variant generation)
            original_url: Original URL before normalization (for PMC URL variant generation)

        Returns:
            True if download succeeded, False otherwise
        """
        last_error = None
        if pmc_oa_bucket.is_bucket_url(url):
            try:
                output_path.write_bytes(pmc_oa_bucket.download(url))
                return True
            except (ValueError, requests.RequestException) as exc:
                last_error = f"PMC public bucket: {exc}"
                print(f"    ⚠ {filename}: {last_error}")
            url = original_url or ""

        # Generate URL variants for PMC supplements
        urls_to_try = [url] if url else []
        if (
            url
            and base_url
            and (
                "ncbi.nlm.nih.gov/pmc/" in base_url
                or "pmc.ncbi.nlm.nih.gov/" in base_url
            )
        ):
            # Use the scraper's method to generate URL variants
            source_url = original_url if original_url else url
            variants = self.scraper.get_pmc_supplement_url_variants(
                source_url, base_url
            )
            # Put primary URL first, then add unique variants
            urls_to_try = [url] + [v for v in variants if v != url]

        normalized_urls_to_try = []
        for candidate_url in urls_to_try:
            if base_url:
                candidate_url = self.scraper._normalize_pmc_url(candidate_url, base_url)
                candidate_url = urljoin(base_url, candidate_url)
            if candidate_url.startswith("ftp://ftp.ncbi.nlm.nih.gov/"):
                normalized_urls_to_try.append(
                    "https://ftp.ncbi.nlm.nih.gov/"
                    + candidate_url.removeprefix("ftp://ftp.ncbi.nlm.nih.gov/")
                )
                continue
            normalized_urls_to_try.append(candidate_url)
        urls_to_try = list(dict.fromkeys(normalized_urls_to_try))

        for try_url in urls_to_try:
            host = self._supplement_host(try_url)
            if host in SCRIPT_REFUSING_HOSTS and host in self._hosts_refusing(pmid):
                last_error = last_error or f"{host} refuses automatic downloads (403)"
                continue
            content = None
            for attempt in range(1, SUPPLEMENT_DOWNLOAD_ATTEMPTS + 1):
                try:
                    # Use the session to download, which includes our headers
                    response = self.session.get(
                        try_url, timeout=60, stream=True, allow_redirects=True
                    )
                    response.raise_for_status()

                    # Collect content to validate before writing
                    content_chunks = []
                    for chunk in response.iter_content(chunk_size=8192):
                        content_chunks.append(chunk)

                    content = b"".join(content_chunks)
                    break

                except Exception as e:
                    last_error = str(e)
                    if self._note_refusal(e, try_url, pmid):
                        break
                    if host in EUROPE_PMC_HOSTS and timed_out(e):
                        break
                    if attempt < SUPPLEMENT_DOWNLOAD_ATTEMPTS:
                        print(
                            f"    Retrying {filename} after download error "
                            f"({attempt}/{SUPPLEMENT_DOWNLOAD_ATTEMPTS}): {last_error}"
                        )
                        time.sleep(1.0 * attempt)
                        continue
                    break

            if content is None:
                continue

            try:
                if len(content) == 0:
                    last_error = f"{filename}: empty response body"
                    print(f"    ⚠ {filename}: Empty response body")
                    continue

                # Validate the downloaded content
                ext = output_path.suffix.lower()

                # Check for HTML error pages disguised as other file types
                # HTML pages typically start with <!DOCTYPE, <html, or have these early in the content
                content_start = (
                    content[:4096].lower() if len(content) >= 4096 else content.lower()
                )
                is_html_page = (
                    content_start.startswith(b"<!doctype")
                    or content_start.startswith(b"<html")
                    or b"<!doctype html" in content_start
                    or b"<html" in content_start[:500]
                    or
                    # Some servers return XHTML
                    b"<?xml" in content_start[:100]
                    and b"<html" in content_start[:500]
                )

                # Detect specific access denial patterns in HTML
                access_denied_patterns = [
                    # HTTP error codes
                    b"403 forbidden",
                    b"401 unauthorized",
                    b"access denied",
                    # Paywall messages
                    b"subscription required",
                    b"purchase this article",
                    b"institutional access",
                    b"sign in to access",
                    b"log in to access",
                    b"login required",
                    # Content not available
                    b"pdf not available",
                    b"full text not available",
                    b"content not available",
                    b"article not found",
                    # ScienceDirect specific
                    b"sciencedirect",
                    b"elsevier",
                    b"get access",
                    # Wiley specific
                    b"wiley online library",
                    # Generic paywall indicators
                    b"buy this article",
                    b"rent this article",
                    b"get full access",
                    b"view full text",
                ]
                is_access_denied = is_html_page and any(
                    pattern in content_start for pattern in access_denied_patterns
                )

                browser_challenge_patterns = [
                    b"preparing to download",
                    b"cloudpmc-viewer-pow",
                    b"pow_challenge",
                    b"checking your browser",
                    b"recaptcha",
                    b"cf-mitigated",
                    b"challenges.cloudflare.com",
                ]
                is_browser_challenge = is_html_page and any(
                    pattern in content_start for pattern in browser_challenge_patterns
                )
                if is_browser_challenge and is_pmc_pow_challenge(content):
                    solved = attach_pmc_pow_cookie(
                        self.session,
                        html=content.decode("utf-8", errors="ignore"),
                        url=try_url,
                    )
                    if solved:
                        response = self.session.get(
                            try_url, timeout=60, stream=True, allow_redirects=True
                        )
                        response.raise_for_status()
                        content = b"".join(
                            chunk for chunk in response.iter_content(chunk_size=8192)
                        )
                        content_start = (
                            content[:4096].lower()
                            if len(content) >= 4096
                            else content.lower()
                        )
                        is_html_page = (
                            content_start.startswith(b"<!doctype")
                            or content_start.startswith(b"<html")
                            or b"<!doctype html" in content_start
                            or b"<html" in content_start[:500]
                            or b"<?xml" in content_start[:100]
                            and b"<html" in content_start[:500]
                        )
                        is_browser_challenge = is_html_page and any(
                            pattern in content_start
                            for pattern in browser_challenge_patterns
                        )
                    else:
                        last_error = f"{filename}: PMC POW challenge unsolved"
                        print(f"    ⚠ {filename}: PMC POW challenge unsolved")
                        continue

                # Check for specific publisher error page signatures
                is_publisher_error = is_html_page and (
                    b"error" in content_start[:200]
                    or b"not found" in content_start[:500]
                    or b"unavailable" in content_start[:500]
                )

                # PDF validation: PDFs should start with %PDF
                if ext == ".pdf":
                    if not content.startswith(b"%PDF"):
                        if is_browser_challenge:
                            last_error = (
                                f"{filename}: browser challenge page received "
                                "instead of PDF"
                            )
                            print(
                                f"    ⚠ {filename}: Browser challenge page received "
                                "instead of PDF"
                            )
                            continue  # Try next URL variant
                        if is_access_denied:
                            last_error = (
                                f"{filename}: ACCESS DENIED (paywall/login required)"
                            )
                            print(
                                f"    ⚠ {filename}: Access denied - likely paywall or login required"
                            )
                            continue  # Try next URL variant
                        elif is_publisher_error:
                            last_error = f"{filename}: Publisher error page received instead of PDF"
                            print(
                                f"    ⚠ {filename}: Received publisher error page instead of PDF"
                            )
                            continue  # Try next URL variant
                        elif is_html_page:
                            last_error = f"{filename}: HTML page received instead of PDF (file may be paywalled)"
                            print(
                                f"    ⚠ {filename}: Received HTML page instead of PDF - file may be paywalled or URL expired"
                            )
                            continue  # Try next URL variant
                        else:
                            # Content doesn't start with %PDF but isn't HTML either
                            # Could be corrupted or wrong content type
                            content_preview = (
                                content[:50].hex() if len(content) > 0 else "(empty)"
                            )
                            last_error = f"{filename}: Invalid PDF (starts with: {content_preview[:20]}...)"
                            print(
                                f"    ⚠ {filename}: Invalid PDF file (wrong magic bytes)"
                            )
                            continue  # Try next URL variant

                # For other file types, check if we got an HTML error page
                elif ext in [".docx", ".xlsx", ".xls", ".doc", ".zip"]:
                    if is_browser_challenge:
                        last_error = (
                            f"{filename}: browser challenge page received "
                            f"instead of {ext} file"
                        )
                        print(
                            f"    ⚠ {filename}: Browser challenge page received "
                            f"instead of {ext} file"
                        )
                        continue  # Try next URL variant
                    if is_access_denied:
                        last_error = (
                            f"{filename}: ACCESS DENIED - file appears paywalled"
                        )
                        print(
                            f"    ⚠ {filename}: Access denied - file may be paywalled"
                        )
                        continue  # Try next URL variant
                    elif is_html_page:
                        last_error = (
                            f"{filename}: HTML page received instead of {ext} file"
                        )
                        print(
                            f"    ⚠ {filename}: Received HTML page instead of {ext} file - may be paywalled"
                        )
                        continue  # Try next URL variant

                # Write the validated content
                with open(output_path, "wb") as f:
                    f.write(content)

                if try_url != url:
                    print(f"    ✓ Downloaded from alternate URL: {try_url}")
                return True

            except Exception as e:
                self._note_refusal(e, try_url, pmid)
                last_error = str(e)
                continue  # Try next URL variant

        # All URL variants failed
        print(f"    Error downloading {filename}: {last_error}")
        # Log failed supplemental download
        self._log_paywalled(
            pmid,
            f"Supplemental file download failed: {filename}",
            url,
            classification="SUPPLEMENT_ONLY",
        )
        return False

    def _process_supplements(
        self, pmid: str, pmcid: str, doi: str
    ) -> Tuple[str, int, list]:
        """
        Download supplemental files and convert them to markdown.

        Also extracts figures from PDF supplements when extract_figures is enabled.

        Args:
            pmid: PubMed ID
            pmcid: PubMed Central ID
            doi: Digital Object Identifier for fallback scraping

        Returns:
            Tuple of ``(supplement_markdown, downloaded_count, file_results)``.
            ``file_results`` is a list of ``SupplementFileResult`` rows used to
            populate the per-PMID artifacts audit log.
        """
        extract_figures = self._should_extract_figures

        # Create figures directory if extracting
        figures_dir = None
        if extract_figures:
            figures_dir = self.output_dir / f"{pmid}_figures"
            figures_dir.mkdir(exist_ok=True)

        supplements_dir = self.output_dir / f"{pmid}_supplements"
        supp_files = self.get_supplemental_files(pmcid, pmid, doi)
        print(f"  Found {len(supp_files)} supplemental files")
        if not supp_files:
            self._log_paywalled(
                pmid,
                "SUPPLEMENT_NOT_FOUND: checked API + HTML/DOI fallbacks",
                f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/" if pmcid else "",
                classification="SUPPLEMENT_ONLY",
            )
            return "", 0, []

        result = process_supplement_files(
            supp_files=supp_files,
            supplements_dir=supplements_dir,
            pmid=pmid,
            converter=self.converter,
            download_callback=lambda url, file_path, pmid, filename, supp: (
                self.download_supplement(
                    url,
                    file_path,
                    pmid,
                    filename,
                    supp.get("base_url"),
                    supp.get("original_url"),
                )
            ),
            extract_figures=extract_figures,
            figures_dir=figures_dir,
            logger=logger,
            sleep_seconds=0.5,
            doi=doi,
        )

        if result.total_figures_extracted > 0:
            print(
                f"  ✓ Extracted {result.total_figures_extracted} figures from PDF supplements"
            )

        return (
            result.supplement_markdown,
            result.downloaded_count,
            result.file_results,
        )

    # ------------------------------------------------------------------
    # FULL_CONTEXT assembly + artifacts logging helpers
    # ------------------------------------------------------------------

    def _record_supplement_results(
        self,
        artifacts: "ArtifactsLog",
        file_results: list,
    ) -> None:
        """Push per-supplement-file metadata into the artifacts log."""
        for fr in file_results:
            artifacts.record_supplement_dict(
                filename=fr.filename,
                path=fr.path,
                url=fr.url,
                size_bytes=fr.size_bytes,
                source=fr.source,
                description=fr.description or None,
                converted=fr.converted_chars > 0,
                converted_chars=fr.converted_chars,
                figures_extracted=fr.figures_extracted,
                nested_files=list(fr.nested_files),
                error=fr.error,
            )

    def _record_supplement_gap(
        self,
        artifacts: "ArtifactsLog",
        *,
        advertised: bool = False,
        markup_incomplete: bool = False,
    ) -> str:
        """Record a paper whose supplements could not all be downloaded.

        Counts files that failed to download and, with *advertised*, documents
        the article's PMC markup names that no route delivered. With
        *markup_incomplete* the markup cannot say whether supplements exist, so
        a refusal that left none found is recorded as unchecked. Writes the
        artifacts record and one paper-level row in ``paywalled_missing.csv``.
        Returns the status, or "" when nothing is missing.
        """
        manifest = artifacts.manifest
        missing = {
            s.filename.lower(): s.filename
            for s in manifest.supplements
            if s.download_failed
        }
        if advertised:
            for link in manifest.supplement_links:
                if not link.downloaded and looks_like_supplement_file(link.href):
                    name = Path(unquote(urlparse(link.href).path)).name
                    missing.setdefault(name.lower(), name)
        pmid = manifest.pmid
        article = self.__dict__.get("_bucket_articles", {}).get(pmid)
        refused = self._hosts_refusing(pmid)
        unchecked = bool(markup_incomplete and refused and not manifest.supplements)
        if not missing and not unchecked:
            return ""

        if article and article.is_manuscript:
            code = "author_manuscript"
            reason = "PMC does not release supplements of author manuscripts to scripts"
        elif refused:
            code = "host_refused"
            reason = f"403 from {', '.join(refused)}"
            if not missing:
                reason += "; whether the paper has supplements is unknown"
        else:
            code, reason = "download_failed", "no route delivered the file"
        manifest.supplement_availability = {
            "status": SUPPLEMENT_NOT_AVAILABLE,
            "reason_code": code,
            "reason": reason,
            "missing_files": list(missing.values()),
            "downloaded_files": sum(
                not s.download_failed for s in manifest.supplements
            ),
        }
        print(f"  ⚠️  {SUPPLEMENT_NOT_AVAILABLE}: {len(missing)} file(s), {reason}")
        self._log_paywalled(
            pmid,
            f"{SUPPLEMENT_NOT_AVAILABLE} ({reason})"
            + (f": {'; '.join(missing.values())}" if missing else ""),
            pmc_article_url(manifest.pmcid)
            if manifest.pmcid
            else f"https://doi.org/{manifest.doi}"
            if manifest.doi
            else "",
            classification="SUPPLEMENT_ONLY",
        )
        return SUPPLEMENT_NOT_AVAILABLE

    def _record_html_figure_artifacts(
        self,
        artifacts: "ArtifactsLog",
        captions: "CaptionExtractionResult",
        source_label: str,
    ) -> None:
        """Record figure captions extracted from HTML when no images were downloaded.

        These artifact rows have no on-disk filename — they are caption-only
        records useful for audit purposes (we know the paper had figure N
        with this caption, even if we didn't store the image).
        """
        for fig in captions.figures:
            artifacts.record_figure_dict(
                filename=fig.figure_id or fig.label,
                path="",
                size_bytes=0,
                source_url=fig.image_url,
                source=source_label,
                caption_label=fig.label,
                caption_title=fig.title,
                caption_text=fig.text,
                figure_id=fig.figure_id,
            )

    def _build_unified_content(
        self,
        main_markdown: str,
        captions: "CaptionExtractionResult",
        supplement_markdown: str,
    ) -> str:
        """Concatenate main text + caption block + supplement markdown.

        Captions land between main text and supplements so the variant
        scanner / LLM sees them in document order.
        """
        captions_md = render_captions_markdown(captions)
        return (main_markdown or "") + (captions_md or "") + (supplement_markdown or "")

    def _log_abstract_only(self, pmid: str, reason: str, output_path: str) -> None:
        """Append a row to the abstract-only fallback log (creates header if missing)."""
        log_path = self.abstract_only_log
        write_header = not log_path.exists() or log_path.stat().st_size == 0
        with open(log_path, "a", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            if write_header:
                writer.writerow(["PMID", "Reason", "Output_Path", "Timestamp"])
            writer.writerow(
                [
                    pmid,
                    reason,
                    output_path,
                    datetime.datetime.now().isoformat(),
                ]
            )

    def _build_abstract_only_fallback(
        self, pmid: str, reason: str
    ) -> Tuple[bool, str, Optional[str]]:
        """Last-resort fallback: build a minimal FULL_CONTEXT.md from the abstract.

        Called only after all full-text harvest paths (PMC XML, PMC HTML,
        publisher APIs, Tier 3.5 browser fallback) have failed. The resulting
        file is clearly marked as "ABSTRACT-ONLY FALLBACK" in its header so
        downstream extraction can distinguish it from full-text successes.
        Logs to ``abstract_only_fallback.csv`` and writes a pmid_status of
        ``abstract_only`` for audit. Returns (False, reason, None) when even
        the abstract is unavailable.
        """
        from utils.pubmed_utils import batch_fetch_metadata, fetch_paper_abstract

        email = os.environ.get("NCBI_EMAIL") or "gvf@example.com"
        try:
            meta_dict = batch_fetch_metadata([pmid], email=email)
        except Exception as e:
            logger.warning(
                f"Abstract-only fallback metadata fetch failed for {pmid}: {e}"
            )
            meta_dict = {}
        metadata = meta_dict.get(pmid, {}) or {}

        try:
            abstract = fetch_paper_abstract(pmid, email=email)
        except Exception as e:
            logger.warning(
                f"Abstract-only fallback abstract fetch failed for {pmid}: {e}"
            )
            abstract = None

        if not abstract and not metadata:
            return (
                False,
                "Abstract-only fallback: no abstract or metadata available",
                None,
            )

        title = (metadata.get("Title") or "").strip()
        journal = (
            metadata.get("FullJournalName") or metadata.get("Source") or ""
        ).strip()
        pubdate = (metadata.get("PubDate") or "").strip()

        # Preserve the DOI/PMCID we already have in hand. Dropping them here is
        # what strands abstract-only stubs: source recovery routes on DOI, so a
        # stub with no persisted DOI can never be re-fetched from its publisher.
        doi = _clean_doi(
            str(metadata.get("DOI") or metadata.get("doi") or "")
        ) or _doi_from_text(abstract or "")
        pmcid = str(
            metadata.get("PmcRefId")
            or metadata.get("pmc")
            or metadata.get("PMCID")
            or ""
        ).strip()

        authors: List[str] = []
        for author in metadata.get("AuthorList") or []:
            if isinstance(author, dict):
                name = author.get("Name") or " ".join(
                    p for p in [author.get("ForeName"), author.get("LastName")] if p
                )
                if name:
                    authors.append(str(name))
            elif author:
                authors.append(str(author))

        mesh_terms: List[str] = []
        for m in metadata.get("MeshHeadingList") or []:
            if isinstance(m, dict):
                desc = m.get("DescriptorName") or m.get("Descriptor")
                if desc:
                    mesh_terms.append(str(desc))
            elif m:
                mesh_terms.append(str(m))

        parts = [
            "# ABSTRACT-ONLY FALLBACK",
            "",
            f"> **WARNING:** Full text could not be retrieved for PMID {pmid}.",
            f"> Reason: {reason}",
            ">",
            "> This document contains only the PubMed abstract and metadata.",
            "> Variants extracted here are lower-confidence than from full-text",
            "> papers. Treat as preliminary and seek the full text when possible.",
            "",
        ]
        identifiers = [f"PMID: {pmid}"]
        if doi:
            identifiers.append(f"DOI: {doi}")
        if pmcid:
            identifiers.append(f"PMCID: {pmcid}")
        parts += ["## Identifiers", " | ".join(identifiers), ""]
        if title:
            parts += ["## Title", title, ""]
        if authors:
            parts += ["## Authors", ", ".join(authors), ""]
        if journal or pubdate:
            citation = " ".join(
                p for p in [journal, f"({pubdate})" if pubdate else ""] if p
            ).strip()
            parts += ["## Citation", citation, ""]
        if mesh_terms:
            parts += ["## MeSH Terms", "; ".join(mesh_terms), ""]
        if abstract:
            parts += ["## Abstract", abstract.strip(), ""]

        content = "\n".join(parts)

        output_file = self.output_dir / f"{pmid}_FULL_CONTEXT.md"
        with open(output_file, "w", encoding="utf-8") as f:
            f.write(content)

        # Persist a minimal artifacts.json so downstream source recovery and the
        # corpus index can route this stub by DOI on a later pass — abstract-only
        # papers previously wrote no artifacts.json at all, losing the DOI.
        try:
            artifacts_path = self.output_dir / f"{pmid}_artifacts.json"
            artifacts_path.write_text(
                json.dumps(
                    {
                        "pmid": pmid,
                        "doi": doi,
                        "pmcid": pmcid,
                        "gene_symbol": self.gene_symbol or "",
                        "timestamp": datetime.datetime.now().isoformat(),
                        "source": "abstract_only_fallback",
                        "notes": reason,
                        "figures": [],
                        "supplements": [],
                    },
                    indent=2,
                ),
                encoding="utf-8",
            )
        except OSError as e:
            logger.warning(
                "Failed to write abstract-only artifacts.json for %s: %s", pmid, e
            )

        self._log_abstract_only(pmid, reason, str(output_file))

        self._write_pmid_status(
            pmid,
            "abstract_only",
            {
                "download_timestamp": datetime.datetime.now().isoformat(),
                "failure_reason": reason,
                "source": "pubmed_abstract",
                "doi": doi,
                "pmcid": pmcid,
            },
        )

        print(
            f"  ⚠️  Abstract-only fallback: wrote {output_file.name} "
            f"(no full text — {reason})"
        )
        logger.info(f"PMID {pmid}: abstract-only fallback used (reason: {reason})")
        return True, str(output_file), content

    def download_pmid(self, pmid: str) -> Tuple[bool, str, Optional[str]]:
        """
        Download content for a single PMID.

        This method handles the download phase:
        - PMID to PMCID conversion
        - Full-text XML download
        - Figure extraction from PMC
        - Supplement download and conversion
        - Create unified markdown file

        The data scout is a separate step (cli.scout.run_scout). Pedigree
        figures are read later, by the figure recovery layer
        (scripts/extract_figure_variants.py --pedigrees).

        Args:
            pmid: PubMed ID to process

        Returns:
            Tuple of (success: bool, result: str, unified_content: Optional[str])
            - success: Whether download completed successfully
            - result: Output file path on success, or error message on failure
            - unified_content: The full markdown content (for passing to post-processing)
        """
        print(f"\nProcessing PMID: {pmid}")

        # Get DOI first (needed for supplement fallback and free text retrieval)
        doi = self.pmc_api.get_doi_from_pmid(pmid)
        if doi:
            print(f"  ✓ DOI: {doi}")
        else:
            print("  - No DOI found for this PMID.")

        # Convert PMID to PMCID
        pmcid = self.pmc_api.pmid_to_pmcid(pmid)

        if not pmcid:
            # No PMCID - check if this is a free full text article via publisher
            print("  - No PMCID found, checking for free full text via publisher...")
            success, result, content = self._download_with_tier35_fallback(pmid, doi)
            if success:
                return success, result, content
            return self._build_abstract_only_fallback(
                pmid,
                reason=f"No PMCID and free-text/Tier 3.5 fallback failed: {result}",
            )

        print(f"  ✓ PMCID: {pmcid}")

        # Get full-text XML from PMC
        xml_content = self.pmc_api.get_fulltext_xml(pmcid)

        if not xml_content:
            print("  - Full-text XML not available from PMC, trying publisher APIs...")
            # Don't give up — try publisher APIs via DOI before marking paywalled
            if doi:
                success, result, content = self._download_with_tier35_fallback(
                    pmid, doi
                )
                if success:
                    return success, result, content
                return self._build_abstract_only_fallback(
                    pmid,
                    reason=(
                        f"PMC XML unavailable and publisher/Tier 3.5 fallback "
                        f"failed: {result}"
                    ),
                )
            else:
                recovered = self._download_repository_pmid(pmid, None)
                if recovered[0]:
                    return recovered
                print("  ❌ No DOI available for publisher API fallback")
                pmc_url = f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/"
                self._log_paywalled(
                    pmid,
                    "Full-text not available from PMC and no DOI",
                    pmc_url,
                    classification="PAYWALLED",
                )
                return self._build_abstract_only_fallback(
                    pmid,
                    reason="Full-text not available from PMC and no DOI",
                )

        print("  ✓ Full-text XML retrieved from PMC")

        # Per-PMID artifact log built up across the rest of this method.
        artifacts = ArtifactsLog(
            pmid=pmid,
            output_dir=self.output_dir,
            pmcid=pmcid,
            doi=doi,
            gene_symbol=self.gene_symbol,
        )

        # Extract figures from the PMC article page (also yields caption metadata).
        _, html_captions = self._extract_pmc_figures(pmcid, pmid, artifacts=artifacts)

        # Convert main text to markdown
        main_markdown = self.converter.xml_to_markdown(xml_content)
        main_text_source = "pmc_xml"

        # Pull caption-like content (figures, table-wraps, supplementary-material
        # descriptions) from the JATS XML — these are silently dropped by
        # xml_to_markdown which only walks <sec>/<p>.
        # JATS records <graphic>/<media> hrefs as bare filenames; in PMC both are
        # served out of the article's bin/ directory, so that is the base.
        jats_media_base = (
            f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/bin/" if pmcid else None
        )
        try:
            xml_captions = extract_captions_from_jats_xml(
                xml_content, base_url=jats_media_base
            )
        except Exception as e:
            logger.warning(f"JATS caption extraction failed for {pmid}: {e}")
            xml_captions = CaptionExtractionResult()

        captions = merge_caption_results(xml_captions, html_captions)

        # Some PMC entries block XML full text (only abstract). Fall back to scraping
        # the PMC HTML page when the markdown looks incomplete.
        body_missing = self._markdown_missing_body(main_markdown)
        pmc_url = f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
        if body_missing and (
            self._supplement_host(pmc_url) not in self._hosts_refusing(pmid)
        ):
            try:
                html_response = self.session.get(
                    pmc_url, timeout=30, allow_redirects=True
                )
                html_response.raise_for_status()
                html_markdown = self.converter.pmc_html_to_markdown(html_response.text)
                if html_markdown and len(html_markdown) > len(main_markdown):
                    main_markdown = html_markdown
                    main_text_source = "pmc_html"
                    print(
                        "  ✓ Recovered full text from PMC HTML (XML body unavailable)"
                    )
                # Even if XML markdown was longer, the HTML may carry
                # additional <figure> blocks that the JATS extractor missed.
                try:
                    fallback_captions = extract_captions_from_html(
                        html_response.text,
                        base_url=str(getattr(html_response, "url", "") or pmc_url),
                    )
                    captions = merge_caption_results(captions, fallback_captions)
                except Exception as exc:
                    logger.warning(
                        f"PMC HTML caption extraction failed for {pmid}: {exc}"
                    )
            except Exception as e:
                self._note_refusal(e, pmc_url, pmid)
                print(f"  - PMC HTML fallback failed: {e}")

        (
            supplement_markdown,
            downloaded_count,
            supp_results,
        ) = self._process_supplements(pmid, pmcid, doi)
        self._record_supplement_results(artifacts, supp_results)
        # Record the supplement links the markup advertised, so a later recovery
        # pass can resolve and fetch whatever the PMC/publisher APIs missed.
        artifacts.record_supplement_links(captions, source="pmc")
        supplement_status = self._record_supplement_gap(
            artifacts, advertised=True, markup_incomplete=body_missing
        )

        # Persist a sidecar of the full caption set next to the figures dir.
        try:
            captions_path = self.output_dir / f"{pmid}_figures" / "captions_index.json"
            if captions_path.parent.exists():
                save_captions_json(captions, captions_path)
        except Exception as e:
            logger.warning(f"Failed to write captions_index.json for {pmid}: {e}")

        # Create the unified markdown file.
        # Captions block lives between main text and supplements so it is
        # contiguous with the article body for the scanner / LLM.
        unified_content = self._build_unified_content(
            main_markdown=main_markdown,
            captions=captions,
            supplement_markdown=supplement_markdown,
        )

        artifacts.record_main_text(
            source=main_text_source,
            chars=len(main_markdown or ""),
            figure_captions=len(captions.figures),
            table_captions=len(captions.tables),
            supplement_descriptions=len(captions.supplements),
        )

        # Validate content quality before writing (catches binary/garbage content)
        is_valid, validation_reason = validate_content_quality(unified_content)
        if not is_valid:
            print(f"  ❌ Content validation failed: {validation_reason}")
            self._log_paywalled(
                pmid,
                f"Content validation failed: {validation_reason}",
                f"PMCID: {pmcid}",
                classification="CONTENT_INVALID",
            )
            artifacts.add_note(f"content_validation_failed: {validation_reason}")
            artifacts.save()
            recovered = self._download_repository_pmid(
                pmid,
                doi,
                supplement_markdown=(render_captions_markdown(captions) or "")
                + (supplement_markdown or ""),
            )
            if recovered[0]:
                return recovered
            return self._build_abstract_only_fallback(
                pmid,
                reason=f"Content validation failed: {validation_reason}",
            )

        output_file = self.output_dir / f"{pmid}_FULL_CONTEXT.md"
        with open(output_file, "w", encoding="utf-8") as f:
            f.write(unified_content)
        artifacts.save()

        print(f"  ✅ Downloaded: {output_file.name} ({downloaded_count} supplements)")

        # Check for supplement gaps (Task 5: post-download validation)
        gap_result = check_supplement_gap(
            text=main_markdown,
            downloaded_count=downloaded_count,
            extracted_variant_count=None,  # Runs pre-extraction; no count exists yet
        )
        if gap_result["has_gap"]:
            for warning in gap_result["warnings"]:
                print(f"  ⚠️  PMID {pmid}: {warning}")
                logger.warning(f"PMID {pmid}: {warning}")

        # Log success
        append_success_entry(self.success_log, pmid, pmcid, downloaded_count)

        self._write_pmid_status(
            pmid,
            "extracted",
            {
                "download_timestamp": datetime.datetime.now().isoformat(),
                "variant_count": 0,  # Placeholder; extraction updates this later
                "source": "pmc",
                "supplement_status": supplement_status or None,
            },
        )

        return True, str(output_file), unified_content

    def _download_with_tier35_fallback(
        self, pmid: str, doi: str
    ) -> Tuple[bool, str, Optional[str]]:
        """Preserve publisher/browser completion, then try indexed article copies."""
        success, result, content = self._download_free_text_pmid(pmid, doi)
        if success:
            return success, result, content

        if self.browser_html is None or not self.browser_html.is_enabled():
            return self._download_repository_pmid(pmid, doi)
        if not doi:
            return self._download_repository_pmid(pmid, doi)

        try:
            from .browser_html import get_pub_date_from_pmid

            pub_date = get_pub_date_from_pmid(pmid, self.pmc_api)
        except Exception:
            pub_date = None

        print("  → Tier 3.5: trying browser-based HTML fallback...")
        try:
            fr = self.browser_html.fetch(pmid=pmid, doi=doi, pub_date=pub_date)
            if fr is not None and fr.is_usable():
                return self._finalize_browser_html(pmid, doi, fr)
        except Exception as exc:
            logger.warning("PMID %s browser fallback failed: %s", pmid, exc)
        return self._download_repository_pmid(pmid, doi)

    def _download_repository_pmid(self, pmid, doi, *, supplement_markdown=""):
        """Default fallback, independent of PubMed free flag/browser settings."""
        recovery = RepositoryPDFRecovery(
            email=self.unpaywall.email, session=self.session, unpaywall=self.unpaywall
        ).recover(pmid=pmid, doi=doi, output_dir=self.output_dir)
        if not recovery.success:
            logger.info("PMID %s repository recovery: %s", pmid, recovery.error)
            return False, recovery.error, None
        path, content = write_repository_source(
            recovery,
            self.output_dir,
            gene=self.gene_symbol,
            supplement_markdown=supplement_markdown,
        )
        append_success_entry(self.success_log, pmid, "REPOSITORY_PDF", 0)
        self._write_pmid_status(
            pmid,
            "extracted",
            {
                "source": "repository_pdf",
                "source_url": recovery.source_url,
                "source_identity_verified": True,
                "supplement_surface_status": "unavailable",
            },
        )
        print(
            f"  ✓ Repository PDF recovered: {pmid} ({len(content)} chars; supplements unverified)"
        )
        return True, str(path), content

    def _finalize_browser_html(
        self, pmid: str, doi: str, fr
    ) -> Tuple[bool, str, Optional[str]]:
        """Persist a successful Tier 3.5 fetch using existing free-text plumbing."""
        from .browser_html import FetchResult  # for type clarity only

        supp_files = list(fr.supp_files or [])
        supplements_dir = self.output_dir / f"{pmid}_supplements"
        extract_figures = self._should_extract_figures
        figures_dir = None
        if extract_figures:
            figures_dir = self.output_dir / f"{pmid}_figures"
            figures_dir.mkdir(exist_ok=True)

        # Per-PMID artifact log for this Tier 3.5 fetch.
        artifacts = ArtifactsLog(
            pmid=pmid,
            output_dir=self.output_dir,
            pmcid=None,
            doi=doi,
            gene_symbol=self.gene_symbol,
        )

        # Pull captions from the rendered HTML when the strategy preserved it.
        captions = CaptionExtractionResult()
        raw_html = getattr(fr, "main_html", None)
        if raw_html:
            try:
                captions = extract_captions_from_html(
                    raw_html, base_url=getattr(fr, "final_url", None)
                )
            except Exception as exc:
                logger.warning(f"Tier 3.5 caption extraction failed for {pmid}: {exc}")
                captions = CaptionExtractionResult()
        captions_md = render_captions_markdown(captions)

        # Record any figure files Tier 3.5 already downloaded (best-effort
        # caption pairing — list order is preserved by the strategies).
        figure_paths = list(getattr(fr, "figure_paths", []) or [])
        ordered_caps = list(captions.figures)
        for i, fp in enumerate(figure_paths):
            cap = ordered_caps[i] if i < len(ordered_caps) else None
            artifacts.record_figure(
                ArtifactsLog.figure_artifact_from_path(
                    Path(fp),
                    source=f"browser_html:{fr.publisher or 'generic'}",
                    caption_label=cap.label if cap else None,
                    caption_title=cap.title if cap else None,
                    caption_text=cap.text if cap else None,
                    figure_id=cap.figure_id if cap else None,
                )
            )
        # Caption-only rows for figures we didn't (or couldn't) save.
        if len(ordered_caps) > len(figure_paths):
            for cap in ordered_caps[len(figure_paths) :]:
                artifacts.record_figure_dict(
                    filename=cap.figure_id or cap.label,
                    path="",
                    size_bytes=0,
                    source_url=cap.image_url,
                    source=f"browser_html:{fr.publisher or 'generic'}",
                    caption_label=cap.label,
                    caption_title=cap.title,
                    caption_text=cap.text,
                    figure_id=cap.figure_id,
                )

        if supp_files:
            supp_result = process_supplement_files(
                supp_files=supp_files,
                supplements_dir=supplements_dir,
                pmid=pmid,
                converter=self.converter,
                download_callback=lambda url, file_path, pmid, filename, supp: (
                    self.download_supplement(
                        url,
                        file_path,
                        pmid,
                        filename,
                        supp.get("base_url"),
                        supp.get("original_url"),
                    )
                ),
                extract_figures=extract_figures,
                figures_dir=figures_dir,
                logger=logger,
                sleep_seconds=0.5,
                doi=doi,
            )
            supplement_markdown = supp_result.supplement_markdown
            downloaded_count = supp_result.downloaded_count
            self._record_supplement_results(artifacts, supp_result.file_results)
        else:
            supplement_markdown = ""
            downloaded_count = 0

        artifacts.record_supplement_links(
            captions, source=f"browser_html:{fr.publisher or 'generic'}"
        )
        self._record_supplement_gap(artifacts)

        from .free_text_output_service import FreeTextOutputSource

        source = FreeTextOutputSource(
            success_marker="BROWSER_HTML",
            status_source=f"browser-html-{fr.publisher or 'generic'}",
            source_tag=f"[via browser HTML: {fr.publisher or 'generic'}]",
        )

        artifacts.record_main_text(
            source=source.status_source,
            chars=len(fr.main_markdown or ""),
            figure_captions=len(captions.figures),
            table_captions=len(captions.tables),
            supplement_descriptions=len(captions.supplements),
        )

        output_file, unified_content = write_free_text_output(
            output_dir=self.output_dir,
            success_log=self.success_log,
            pmid=pmid,
            main_markdown=fr.main_markdown,
            supplement_markdown=supplement_markdown,
            downloaded_count=downloaded_count,
            source=source,
            write_pmid_status=self._write_pmid_status,
            log_paywalled=None,  # don't pollute the paywall log on Tier 3.5
            captions_markdown=captions_md,
        )
        if output_file is None:
            artifacts.add_note(f"content_validation_failed: {unified_content}")
            artifacts.save()
            return False, unified_content, None

        artifacts.save()
        return True, str(output_file), unified_content

    @staticmethod
    def _validate_free_text_html(
        content: str, source_url: Optional[str] = None
    ) -> Tuple[bool, str]:
        """Reject abstract-only publisher landing stubs before accepting scraped HTML."""
        is_valid, reason = validate_content_quality(content, source_url)
        if not is_valid:
            return False, reason
        from .browser_html.content_quality import validate_article_content

        return validate_article_content(content)

    def _download_free_text_pmid(
        self, pmid: str, doi: str
    ) -> Tuple[bool, str, Optional[str]]:
        """
        Download content for a PMID that has no PMCID but may have free full text via publisher.

        This handles the download only.

        Args:
            pmid: PubMed ID to process
            doi: DOI for the article (may be None)

        Returns:
            Tuple of (success: bool, result: str, unified_content: Optional[str])
        """
        init_state = initialize_free_text_access(
            pmid=pmid,
            doi=doi,
            output_dir=self.output_dir,
            success_log=self.success_log,
            pmc_api=self.pmc_api,
            elsevier_api=self.elsevier_api,
            springer_api=self.springer_api,
            wiley_api=self.wiley_api,
            try_elsevier_api=self._try_elsevier_api,
            try_springer_api=self._try_springer_api,
            try_wiley_api=self._try_wiley_api,
            doi_resolver=self.doi_resolver,
            scraper=self.scraper,
            write_pmid_status=self._write_pmid_status,
            log_paywalled=self._log_paywalled,
            logger=logger,
        )

        if init_state.early_result is not None:
            return init_state.early_result

        is_free = init_state.is_free
        free_url = init_state.free_url

        print("  ✓ Article marked as free full text on PubMed")

        content_result = fetch_main_content_for_free_text(
            pmid=pmid,
            doi=doi,
            free_url=free_url,
            suspicious_free_url_domains=self.SUSPICIOUS_FREE_URL_DOMAINS,
            elsevier_api=self.elsevier_api,
            springer_api=self.springer_api,
            wiley_api=self.wiley_api,
            elsevier_client=self.elsevier_client,
            wiley_client=self.wiley_client,
            session=self.session,
            scraper=self.scraper,
            doi_resolver=self.doi_resolver,
            try_elsevier_api=self._try_elsevier_api,
            try_wiley_api=self._try_wiley_api,
            try_springer_api=self._try_springer_api,
            validate_content_quality=self._validate_free_text_html,
            log_paywalled=self._log_paywalled,
        )
        if content_result.early_result is not None:
            return content_result.early_result

        main_markdown = content_result.main_markdown
        final_url = content_result.final_url
        supp_files = content_result.supp_files
        used_elsevier_api = content_result.used_elsevier_api
        used_wiley_api = content_result.used_wiley_api

        # Per-PMID artifact log for the free-text path.
        artifacts = ArtifactsLog(
            pmid=pmid,
            output_dir=self.output_dir,
            pmcid=None,
            doi=doi,
            gene_symbol=self.gene_symbol,
        )

        # Pull captions from raw HTML if the scraper preserved it (the API
        # branches return markdown directly so we have nothing to parse).
        captions = CaptionExtractionResult()
        if getattr(content_result, "raw_html", None):
            try:
                captions = extract_captions_from_html(
                    content_result.raw_html, base_url=final_url
                )
            except Exception as exc:
                logger.warning(f"Free-text caption extraction failed for {pmid}: {exc}")
                captions = CaptionExtractionResult()
        captions_md = render_captions_markdown(captions)

        # Even when no images were downloaded, log caption-only artifact rows
        # so we have an audit trail for what the paper contained.
        if captions.figures:
            self._record_html_figure_artifacts(
                artifacts, captions, source_label="publisher_html"
            )

        supplements_dir = self.output_dir / f"{pmid}_supplements"

        extract_figures = self._should_extract_figures

        # Create figures directory if extracting
        figures_dir = None
        if extract_figures:
            figures_dir = self.output_dir / f"{pmid}_figures"
            figures_dir.mkdir(exist_ok=True)

        print(f"  Found {len(supp_files)} supplemental files")
        if not supp_files:
            self._log_paywalled(
                pmid,
                "SUPPLEMENT_NOT_FOUND: checked publisher/API fallbacks",
                final_url or free_url or f"https://doi.org/{doi}" if doi else "",
                classification="SUPPLEMENT_ONLY",
            )
            supplement_markdown = ""
            downloaded_count = 0
            source = source_from_free_text_flags(
                used_elsevier_api=used_elsevier_api,
                used_wiley_api=used_wiley_api,
            )
            artifacts.record_main_text(
                source=source.status_source,
                chars=len(main_markdown or ""),
                figure_captions=len(captions.figures),
                table_captions=len(captions.tables),
                supplement_descriptions=len(captions.supplements),
            )
            output_file, unified_content = write_free_text_output(
                output_dir=self.output_dir,
                success_log=self.success_log,
                pmid=pmid,
                main_markdown=main_markdown,
                supplement_markdown=supplement_markdown,
                downloaded_count=downloaded_count,
                source=source,
                log_paywalled=self._log_paywalled,
                captions_markdown=captions_md,
            )
            # Handle validation failure
            if output_file is None:
                artifacts.add_note(f"content_validation_failed: {unified_content}")
                artifacts.save()
                return (
                    False,
                    unified_content,
                    None,
                )  # unified_content contains error message
            artifacts.save()
            return True, str(output_file), unified_content

        free_text_supp_result = process_supplement_files(
            supp_files=supp_files,
            supplements_dir=supplements_dir,
            pmid=pmid,
            converter=self.converter,
            download_callback=lambda url, file_path, pmid, filename, supp: (
                self.download_supplement(
                    url,
                    file_path,
                    pmid,
                    filename,
                    supp.get("base_url"),
                    supp.get("original_url"),
                )
            ),
            extract_figures=extract_figures,
            figures_dir=figures_dir,
            logger=logger,
            sleep_seconds=0.5,
            doi=doi,
        )

        if free_text_supp_result.total_figures_extracted > 0:
            print(
                f"  ✓ Extracted {free_text_supp_result.total_figures_extracted} figures from PDF supplements"
            )

        supplement_markdown = free_text_supp_result.supplement_markdown
        downloaded_count = free_text_supp_result.downloaded_count
        self._record_supplement_results(artifacts, free_text_supp_result.file_results)
        artifacts.record_supplement_links(captions, source="publisher_html")
        self._record_supplement_gap(artifacts)
        source = source_from_free_text_flags(
            used_elsevier_api=used_elsevier_api,
            used_wiley_api=used_wiley_api,
        )
        artifacts.record_main_text(
            source=source.status_source,
            chars=len(main_markdown or ""),
            figure_captions=len(captions.figures),
            table_captions=len(captions.tables),
            supplement_descriptions=len(captions.supplements),
        )
        output_file, unified_content = write_free_text_output(
            output_dir=self.output_dir,
            success_log=self.success_log,
            pmid=pmid,
            main_markdown=main_markdown,
            supplement_markdown=supplement_markdown,
            downloaded_count=downloaded_count,
            source=source,
            log_paywalled=self._log_paywalled,
            captions_markdown=captions_md,
        )
        artifacts.save()

        # Handle validation failure
        if output_file is None:
            return (
                False,
                unified_content,
                None,
            )  # unified_content contains error message
        return True, str(output_file), unified_content

    def _try_elsevier_api(
        self, doi: str, pmid: str
    ) -> Tuple[Optional[str], Optional[str]]:
        """
        Try to fetch full text via Elsevier API if applicable.

        Args:
            doi: Digital Object Identifier
            pmid: PubMed ID (for logging)

        Returns:
            Tuple of (markdown_content, error_message)
            - markdown_content: Full text as markdown if successful, None otherwise
            - error_message: Error description if failed, None if successful
        """
        if not self.elsevier_api.is_available:
            return None, "Elsevier API key not configured"

        if not doi or not self.elsevier_api.is_elsevier_doi(doi):
            return None, "Not an Elsevier DOI"

        print(f"  Trying Elsevier API (with circuit breaker) for DOI: {doi}")

        try:
            markdown, error = self.elsevier_client.fetch_fulltext(doi=doi)

            if markdown:
                print(
                    f"  ✓ Full text retrieved via Elsevier API ({len(markdown)} characters)"
                )
                return markdown, None
            else:
                print(f"  - Elsevier API: {error}")
                return None, error
        except Exception as e:
            if "circuit breaker" in str(e).lower():
                print(f"  ⚠ Circuit breaker protection activated: {e}")
            return None, str(e)

    def _try_wiley_api(
        self, doi: str, pmid: str
    ) -> Tuple[Optional[str], Optional[str]]:
        """
        Try to fetch full text via Wiley TDM API if applicable.

        Args:
            doi: Digital Object Identifier
            pmid: PubMed ID (for logging)

        Returns:
            Tuple of (markdown_content, error_message)
            - markdown_content: Full text as markdown if successful, None otherwise
            - error_message: Error description if failed, None if successful
        """
        if not self.wiley_api.is_available:
            return None, "Wiley API key not configured"

        if not doi or not self.wiley_api.is_wiley_doi(doi):
            return None, "Not a Wiley DOI"

        print(f"  Trying Wiley API (with circuit breaker) for DOI: {doi}")

        try:
            markdown, error = self.wiley_client.fetch_fulltext(doi=doi)

            if markdown:
                print(
                    f"  ✓ Full text retrieved via Wiley API ({len(markdown)} characters)"
                )
                return markdown, None
            else:
                print(f"  - Wiley API: {error}")
                return None, error
        except Exception as e:
            if "circuit breaker" in str(e).lower():
                print(f"  ⚠ Circuit breaker protection activated: {e}")
            return None, str(e)

    def _try_springer_api(
        self, doi: str, pmid: str
    ) -> Tuple[Optional[str], Optional[str]]:
        """
        Try to fetch full text via Springer Nature OpenAccess API if applicable.

        Args:
            doi: Digital Object Identifier
            pmid: PubMed ID (for logging)

        Returns:
            Tuple of (markdown_content, error_message)
            - markdown_content: Full text as markdown if successful, None otherwise
            - error_message: Error description if failed, None if successful
        """
        if not self.springer_api.is_available:
            return None, "Springer API key not configured"

        if not doi or not self.springer_api.is_springer_doi(doi):
            return None, "Not a Springer/Nature/BMC DOI"

        print(f"  Trying Springer OpenAccess API (with circuit breaker) for DOI: {doi}")

        try:
            markdown, metadata, error = self.springer_client.fetch_article(doi)

            if markdown:
                print(
                    f"  ✓ Full text retrieved via Springer API ({len(markdown)} characters)"
                )
                return markdown, None
            elif metadata:
                # Got metadata but no full text - article may not be open access
                print("  - Springer API: Full text unavailable (not OpenAccess)")
                return None, "Article not available in OpenAccess"
            else:
                print(f"  - Springer API: {error}")
                return None, error
        except Exception as e:
            if "circuit breaker" in str(e).lower():
                print(f"  ⚠ Circuit breaker protection activated: {e}")
            return None, str(e)

    def harvest(
        self,
        pmids: List[str],
        delay: float = 2.0,
        manifest_path: Optional[str] = None,
    ):
        """
        Harvest full-text and supplements for a list of PMIDs.

        Downloads only; the data scout is a separate step
        (cli.scout.run_scout).

        Args:
            pmids: List of PubMed IDs to process
            delay: Delay in seconds between processing each PMID
            manifest_path: Path to write manifest.json. If None, defaults to
                          {output_dir}/manifest.json

        Raises:
            ValidationError: If input validation fails
        """
        # Validate inputs and filter to valid PMIDs only
        valid_pmids = validate_harvest_inputs(pmids, self.output_dir)

        if len(valid_pmids) < len(pmids):
            print(f"⚠ Filtered {len(pmids) - len(valid_pmids)} invalid PMIDs")

        print(f"Starting harvest for {len(valid_pmids)} PMIDs")
        print(f"Output directory: {self.output_dir.absolute()}\n")

        # Use validated PMIDs for processing
        pmids = valid_pmids

        # Initialize manifest for tracking download outcomes
        manifest = Manifest(stage=Stage.DOWNLOAD, gene=self.gene_symbol)
        if manifest_path is None:
            manifest_path = self.output_dir / "manifest.json"
        else:
            manifest_path = Path(manifest_path)

        # ============================================
        # PHASE 1: DOWNLOAD ALL PAPERS (with resume support)
        # ============================================
        # Skip PMIDs that already have usable FULL_CONTEXT.md (enables resume
        # after crash), but retry abstract-only fallbacks and publisher shells.
        requested_pmids = {str(p) for p in pmids}
        already_downloaded = set()
        retryable_existing = set()
        for f in self.output_dir.glob("*_FULL_CONTEXT.md"):
            existing_pmid = f.name.replace("_FULL_CONTEXT.md", "")
            if existing_pmid not in requested_pmids:
                continue
            if full_context_needs_retry(f, self.output_dir):
                retryable_existing.add(existing_pmid)
            else:
                already_downloaded.add(existing_pmid)

        remaining_pmids = [p for p in pmids if str(p) not in already_downloaded]

        print(f"{'=' * 60}")
        print(
            f"DOWNLOAD PHASE: {len(pmids)} total, {len(already_downloaded)} already done, {len(remaining_pmids)} to download"
        )
        if retryable_existing:
            print(
                f"Retrying {len(retryable_existing)} existing abstract-only/thin FULL_CONTEXT artifacts"
            )
        print(f"{'=' * 60}")

        download_successful = len(already_downloaded)
        download_failed = 0

        for idx, pmid in enumerate(remaining_pmids, 1):
            print(f"[{idx}/{len(remaining_pmids)}]", end=" ")

            try:
                success, result, content = self.download_pmid(pmid)
            except Exception as e:
                logger.error(f"Unexpected error downloading PMID {pmid}: {e}")
                success = False
                result = str(e)
                content = None

            if success:
                download_successful += 1
                # Track files created for this PMID
                files_created = []
                full_context = self.output_dir / f"{pmid}_FULL_CONTEXT.md"
                if full_context.exists():
                    files_created.append(str(full_context.name))
                # Check for supplements directory
                supp_dir = self.output_dir / f"{pmid}_supplements"
                if supp_dir.exists():
                    files_created.extend(
                        [f.name for f in supp_dir.iterdir() if f.is_file()]
                    )
                # Check for figures directory
                fig_dir = self.output_dir / f"{pmid}_figures"
                if fig_dir.exists():
                    files_created.extend(
                        [f.name for f in fig_dir.iterdir() if f.is_file()]
                    )

                manifest.add_entry(
                    ManifestEntry(
                        pmid=pmid,
                        status=Status.SUCCESS,
                        files_created=files_created,
                    )
                )
            else:
                download_failed += 1
                # Map error messages to Status enum
                error_msg = result.lower() if result else ""
                if "timeout" in error_msg:
                    status = Status.TIMEOUT
                elif "captcha" in error_msg:
                    status = Status.CAPTCHA
                elif any(
                    kw in error_msg
                    for kw in ["paywall", "full-text", "access", "no pmcid"]
                ):
                    status = Status.PAYWALL
                else:
                    status = Status.FAILED

                manifest.add_entry(
                    ManifestEntry(
                        pmid=pmid,
                        status=status,
                        error_message=result,
                    )
                )

            if idx < len(remaining_pmids):
                time.sleep(delay)

        # Save manifest after download phase
        manifest.save(manifest_path)
        print(f"\n  📋 Manifest saved: {manifest_path}")

        print(f"\n{'=' * 60}")
        print("Download phase complete!")
        print(f"  ✅ Downloaded: {download_successful}")
        print(f"  ❌ Failed: {download_failed}")
        print(f"{'=' * 60}")

        # Close Tier 3.5 browser pool if it was opened during this run.
        if self.browser_html is not None:
            try:
                self.browser_html.close()
            except Exception as e:
                logger.debug(f"BrowserHTMLFetcher close failed: {e}")

        # ============================================
        # FINAL SUMMARY
        # ============================================
        print(f"\n{'=' * 60}")
        print("Harvest complete!")
        print(f"  ✅ Successful: {download_successful}")
        print(f"  ❌ Failed: {download_failed}")
        print(f"  Output directory: {self.output_dir.absolute()}")
        print(f"  Success log: {self.success_log}")
        print(f"  Paywalled log: {self.paywalled_log}")
        if self.browser_html is not None and self.browser_html.attempts_made > 0:
            print(
                f"  Tier 3.5 attempts: {self.browser_html.attempts_made}"
                f" (log: {self.browser_html.log_path})"
            )
        print(f"{'=' * 60}")
