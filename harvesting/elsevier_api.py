"""
Elsevier API Module

Provides access to Elsevier/ScienceDirect full-text content via the official API.
This is used as a preferred method for fetching Elsevier articles when an API key
is available, before falling back to web scraping.

API Documentation: https://dev.elsevier.com/documentation/ArticleRetrievalAPI.wadl
"""

import logging
import re
import time
from pathlib import Path
from typing import List, Optional, Tuple
from urllib.parse import quote, urlparse
from xml.etree import ElementTree as ET

import requests

from harvesting.table_grid import Cell, span, spread_rows

logger = logging.getLogger(__name__)


# DOI prefixes known to be Elsevier
ELSEVIER_DOI_PREFIXES = (
    "10.1016/",  # ScienceDirect (main)
    "10.1053/",  # Some Elsevier journals
    "10.1067/",  # Mosby (Elsevier)
    "10.1054/",  # Academic Press (Elsevier)
    "10.1006/",  # Academic Press (Elsevier)
)

# Domains that indicate Elsevier publisher
ELSEVIER_DOMAINS = (
    "sciencedirect.com",
    "elsevier.com",
    "linkinghub.elsevier.com",
    "gimjournal.org",
    "cell.com",
)


class ElsevierAPIClient:
    """Client for the Elsevier Article Retrieval API."""

    BASE_URL = "https://api.elsevier.com/content/article"

    def __init__(
        self,
        api_key: Optional[str] = None,
        insttoken: Optional[str] = None,
        session: Optional[requests.Session] = None,
    ):
        """
        Initialize the Elsevier API client.

        Args:
            api_key: Elsevier API key (from dev.elsevier.com)
            insttoken: Elsevier institution token for subscription access
            session: Optional requests session to use (for connection pooling)
        """
        self.api_key = api_key
        self.insttoken = insttoken
        self.session = session or requests.Session()
        self._last_request_time = 0
        self._min_request_interval = 0.2  # Rate limiting: max 5 req/sec

    @property
    def is_available(self) -> bool:
        """Check if the API client is configured with a valid API key."""
        return bool(self.api_key and self.api_key.strip())

    @staticmethod
    def is_elsevier_doi(doi: str) -> bool:
        """
        Check if a DOI belongs to an Elsevier publication.

        Args:
            doi: Digital Object Identifier

        Returns:
            True if the DOI is from Elsevier, False otherwise
        """
        if not doi:
            return False
        return doi.lower().startswith(ELSEVIER_DOI_PREFIXES)

    @staticmethod
    def is_elsevier_url(url: str) -> bool:
        """
        Check if a URL is from an Elsevier domain.

        Args:
            url: URL to check

        Returns:
            True if the URL is from Elsevier, False otherwise
        """
        if not url:
            return False
        domain = urlparse(url).netloc.lower()
        return any(elsevier_domain in domain for elsevier_domain in ELSEVIER_DOMAINS)

    @staticmethod
    def extract_pii_from_url(url: str) -> Optional[str]:
        """
        Extract PII (Publisher Item Identifier) from a ScienceDirect URL.

        Args:
            url: ScienceDirect URL

        Returns:
            PII string if found, None otherwise
        """
        # Pattern: /pii/S0000000000000000
        pii_match = re.search(r"/pii/([A-Z0-9]+)", url, re.IGNORECASE)
        if pii_match:
            return pii_match.group(1)
        return None

    def _rate_limit(self):
        """Enforce rate limiting between API requests."""
        elapsed = time.time() - self._last_request_time
        if elapsed < self._min_request_interval:
            time.sleep(self._min_request_interval - elapsed)
        self._last_request_time = time.time()

    def get_fulltext_by_doi(self, doi: str) -> Tuple[Optional[str], Optional[str]]:
        """
        Fetch full-text content from Elsevier API using DOI.

        Args:
            doi: Digital Object Identifier

        Returns:
            Tuple of (xml_content, error_message)
            - xml_content: Full-text XML if successful, None otherwise
            - error_message: Error description if failed, None otherwise
        """
        if not self.is_available:
            return None, "Elsevier API key not configured"

        self._rate_limit()

        # URL-encode the DOI (can contain special characters like <, >, parentheses)
        encoded_doi = quote(doi, safe="/:")
        url = f"{self.BASE_URL}/doi/{encoded_doi}"
        headers = {
            "X-ELS-APIKey": self.api_key,
            "Accept": "application/xml",
        }
        if self.insttoken:
            headers["X-ELS-Insttoken"] = self.insttoken

        try:
            logger.info(f"Fetching full text from Elsevier API for DOI: {doi}")
            response = self.session.get(url, headers=headers, timeout=30)

            if response.status_code == 200:
                return response.text, None
            elif response.status_code == 401:
                return None, "Invalid or unauthorized API key"
            elif response.status_code == 403:
                return (
                    None,
                    "Access forbidden - API key may lack permissions or article not available",
                )
            elif response.status_code == 404:
                return None, "Article not found via Elsevier API"
            elif response.status_code == 429:
                return None, "Rate limit exceeded"
            else:
                return None, f"HTTP {response.status_code}: {response.reason}"

        except requests.exceptions.Timeout:
            return None, "Request timed out"
        except requests.exceptions.RequestException as e:
            return None, f"Request failed: {str(e)}"

    # ------------------------------------------------------------------
    # Supplement (mmc) discovery + download
    #
    # The authenticated full-text XML references supplement files by their
    # ScienceDirect CDN basename, e.g.
    #   1-s2.0-S1547527118300146-mmc1.docx
    # which maps to the (publicly served) URL
    #   https://ars.els-cdn.com/content/image/<basename>
    # The body-only ``xml_to_markdown`` drops these, so a paper recovered via the
    # API lands without its supplement mutation tables. These helpers recover them.
    # ------------------------------------------------------------------

    CDN_BASE = "https://ars.els-cdn.com/content/image"
    _MMC_REF_RE = re.compile(
        r"1-s2\.0-[A-Za-z0-9]+-mmc\d+\.(?:pdf|docx?|xlsx?|pptx?|csv|txt|zip)",
        re.IGNORECASE,
    )

    @classmethod
    def extract_supplement_refs(cls, xml_content: str) -> List[str]:
        """Return unique ScienceDirect supplement basenames referenced in *xml*.

        Pure/deterministic (no network): scans for ``1-s2.0-<PII>-mmc<N>.<ext>``
        tokens. Order-preserving + de-duplicated.
        """
        if not xml_content:
            return []
        seen: dict[str, None] = {}
        for m in cls._MMC_REF_RE.findall(xml_content):
            seen.setdefault(m, None)
        return list(seen)

    @staticmethod
    def supplement_local_name(ref: str) -> str:
        """Map a ScienceDirect supplement reference to its stable local name."""
        return re.sub(r"^1-s2\.0-[A-Za-z0-9]+-", "", ref)

    def download_supplements(self, xml_content: str, dest_dir: Path) -> List[Path]:
        """Download every mmc supplement referenced in *xml_content* into *dest_dir*.

        Returns the list of saved file paths. The CDN serves supplements without
        auth, but we retry with the API key + insttoken headers if a plain GET is
        rejected. Files that come back as HTML (paywall/error pages) or are tiny
        are skipped. Idempotent: an already-present file is not re-downloaded.
        """
        refs = self.extract_supplement_refs(xml_content)
        if not refs:
            return []
        dest_dir.mkdir(parents=True, exist_ok=True)
        auth_headers = {}
        if self.api_key:
            auth_headers["X-ELS-APIKey"] = self.api_key
        if self.insttoken:
            auth_headers["X-ELS-Insttoken"] = self.insttoken

        saved: List[Path] = []
        for ref in refs:
            # local name is the mmc tail (mmc1.docx), not the full CDN basename
            local = self.supplement_local_name(ref)
            out = dest_dir / local
            if out.exists() and out.stat().st_size > 1000:
                saved.append(out)
                continue
            url = f"{self.CDN_BASE}/{ref}"
            data = None
            for headers in ({}, auth_headers):
                try:
                    self._rate_limit()
                    resp = self.session.get(url, headers=headers, timeout=60)
                except requests.exceptions.RequestException as exc:
                    logger.warning(
                        "Elsevier supplement GET failed for %s: %s", url, exc
                    )
                    continue
                if resp.status_code == 200 and len(resp.content) > 1000:
                    head = resp.content[:512].lstrip().lower()
                    if head.startswith(b"<!doctype html") or head.startswith(b"<html"):
                        continue  # paywall/error HTML, not the file
                    data = resp.content
                    break
            if data is None:
                logger.info("Elsevier supplement not recoverable: %s", ref)
                continue
            out.write_bytes(data)
            saved.append(out)
            logger.info(
                "downloaded Elsevier supplement %s (%d bytes)", local, len(data)
            )
        return saved

    def get_fulltext_by_pii(self, pii: str) -> Tuple[Optional[str], Optional[str]]:
        """
        Fetch full-text content from Elsevier API using PII.

        Args:
            pii: Publisher Item Identifier

        Returns:
            Tuple of (xml_content, error_message)
            - xml_content: Full-text XML if successful, None otherwise
            - error_message: Error description if failed, None otherwise
        """
        if not self.is_available:
            return None, "Elsevier API key not configured"

        self._rate_limit()

        url = f"{self.BASE_URL}/pii/{pii}"
        headers = {
            "X-ELS-APIKey": self.api_key,
            "Accept": "application/xml",
        }
        if self.insttoken:
            headers["X-ELS-Insttoken"] = self.insttoken

        try:
            logger.info(f"Fetching full text from Elsevier API for PII: {pii}")
            response = self.session.get(url, headers=headers, timeout=30)

            if response.status_code == 200:
                return response.text, None
            elif response.status_code == 401:
                return None, "Invalid or unauthorized API key"
            elif response.status_code == 403:
                return (
                    None,
                    "Access forbidden - API key may lack permissions or article not available",
                )
            elif response.status_code == 404:
                return None, "Article not found via Elsevier API"
            elif response.status_code == 429:
                return None, "Rate limit exceeded"
            else:
                return None, f"HTTP {response.status_code}: {response.reason}"

        except requests.exceptions.Timeout:
            return None, "Request timed out"
        except requests.exceptions.RequestException as e:
            return None, f"Request failed: {str(e)}"

    def xml_to_markdown(self, xml_content: str) -> Optional[str]:
        """
        Convert Elsevier full-text XML to markdown format.

        The Elsevier API returns XML in their proprietary format. This method
        extracts the article content and converts it to markdown suitable for
        LLM processing.

        Args:
            xml_content: Raw XML from Elsevier API

        Returns:
            Markdown string if conversion successful, None otherwise
        """
        if not xml_content:
            return None

        try:
            # Remove ALL XML namespace prefixes for easier parsing
            # First strip xmlns declarations, then strip prefixes from tags
            # Use case-insensitive match to catch all prefix styles (ce:, xocs:, etc.)
            xml_content = re.sub(r'\s+xmlns[^=]*="[^"]*"', "", xml_content)
            xml_content = re.sub(r"<([a-zA-Z][\w.-]*):", r"<", xml_content)
            xml_content = re.sub(r"</([a-zA-Z][\w.-]*):", r"</", xml_content)
            # Also strip stray namespace-prefixed attributes (e.g., xlink:href)
            xml_content = re.sub(
                r'\s+[a-zA-Z][\w.-]*:[a-zA-Z][\w.-]*="[^"]*"', "", xml_content
            )

            try:
                root = ET.fromstring(xml_content)
            except ET.ParseError:
                # Last resort: wrap in a root element to handle fragments
                root = ET.fromstring(f"<wrapper>{xml_content}</wrapper>")
            markdown = "# MAIN TEXT\n\n"

            # Extract title
            title_elem = root.find(
                ".//dc:title", {"dc": "http://purl.org/dc/elements/1.1/"}
            )
            if title_elem is None:
                title_elem = root.find(".//title")
            if title_elem is None:
                title_elem = root.find(".//{*}title")
            if title_elem is not None and title_elem.text:
                markdown += f"## {title_elem.text.strip()}\n\n"

            # Extract abstract
            abstract_elem = root.find(".//abstract")
            if abstract_elem is None:
                abstract_elem = root.find(".//{*}abstract")
            if abstract_elem is not None:
                abstract_text = self._extract_text(abstract_elem)
                if abstract_text:
                    markdown += f"### Abstract\n\n{abstract_text}\n\n"

            # Extract body/sections
            body_elem = root.find(".//body")
            if body_elem is None:
                body_elem = root.find(".//{*}body")
            if body_elem is None:
                # Try to find raw-text or originalText
                body_elem = root.find(".//rawtext")
                if body_elem is None:
                    body_elem = root.find(".//{*}rawtext")
                if body_elem is None:
                    body_elem = root.find(".//originalText")
                if body_elem is None:
                    body_elem = root.find(".//{*}originalText")

            if body_elem is not None:
                # Render body in document order, preserving direct <para>/<p>
                # children of <body>/<sections> (common in letters/short reports)
                # alongside <section>/<sec> nodes without duplicating nested ones.
                seen_sections: set[ET.Element] = set()
                body_chunks: List[str] = []

                def _local_tag(elem: ET.Element) -> str:
                    tag = elem.tag
                    if "}" in tag:
                        tag = tag.rsplit("}", 1)[1]
                    return tag.lower()

                def _render_container(container: ET.Element) -> None:
                    emitted_top_para = False
                    for child in list(container):
                        tag = _local_tag(child)
                        if tag in ("para", "p", "simple-para"):
                            ptxt = self._extract_text(child)
                            if ptxt:
                                if not emitted_top_para:
                                    body_chunks.append("### Content\n\n")
                                    emitted_top_para = True
                                body_chunks.append(f"{ptxt}\n\n")
                        elif tag in ("section", "sec"):
                            smd = self._process_section(child, seen=seen_sections)
                            if smd:
                                body_chunks.append(smd)
                        elif tag == "sections":
                            _render_container(child)

                _render_container(body_elem)

                # Safety net: pick up any deeper sections not yet rendered
                sections = body_elem.findall(".//section")
                if not sections:
                    sections = body_elem.findall(".//{*}section")
                if not sections:
                    sections = body_elem.findall(".//sec")
                if not sections:
                    sections = body_elem.findall(".//{*}sec")
                for section in sections:
                    section_md = self._process_section(section, seen=seen_sections)
                    if section_md:
                        body_chunks.append(section_md)

                if body_chunks:
                    markdown += "".join(body_chunks)
                else:
                    # No sections found, extract all text from body
                    body_text = self._extract_text(body_elem)
                    if body_text:
                        markdown += f"### Content\n\n{body_text}\n\n"

            table_markdown = self._extract_tables_markdown(root)
            if table_markdown:
                markdown += "## TABLES\n\n" + table_markdown

            # If we got very little content, try to extract from full-text-retrieval-response
            if len(markdown) < 500:
                # Try originalText element (common in Elsevier responses)
                original_text = root.find(".//originalText")
                if original_text is None:
                    original_text = root.find(".//{*}originalText")
                if original_text is not None:
                    full_text = self._extract_text(original_text)
                    if full_text and len(full_text) > len(markdown):
                        markdown = f"# MAIN TEXT\n\n{full_text}\n\n"

            return markdown if len(markdown) > 200 else None

        except ET.ParseError as e:
            logger.error(f"Failed to parse Elsevier XML: {e}")
            return None
        except Exception as e:
            logger.error(f"Error converting Elsevier XML to markdown: {e}")
            return None

    def _extract_tables_markdown(self, root: ET.Element) -> str:
        """Render Elsevier XML table bodies as markdown tables.

        Elsevier article XML keeps variant compendium rows in ``table/tgroup``
        structures. Plain text extraction preserves only surrounding prose, so
        large clinical mutation tables silently disappear unless we render the
        row/entry cells explicitly.
        """
        rendered: list[str] = []
        tables = root.findall(".//table")
        if not tables:
            tables = root.findall(".//{*}table")
        for table in tables:
            table_md = self._process_table(table)
            if table_md:
                rendered.append(table_md)
        return "\n\n".join(rendered) + ("\n\n" if rendered else "")

    def _process_table(self, table_elem: ET.Element) -> str:
        label_elem = table_elem.find("./label")
        if label_elem is None:
            label_elem = table_elem.find("./{*}label")
        caption_elem = table_elem.find("./caption")
        if caption_elem is None:
            caption_elem = table_elem.find("./{*}caption")
        label = self._extract_text(label_elem) if label_elem is not None else ""
        caption = self._extract_text(caption_elem) if caption_elem is not None else ""
        title = " ".join(part for part in (label, caption) if part).strip()

        rows = self._cals_rows(table_elem)

        if not rows:
            return title

        width = max(len(row) for row in rows)
        normalized_rows = [row + [""] * (width - len(row)) for row in rows]
        lines = [title] if title else []
        lines.append("| " + " | ".join(normalized_rows[0]) + " |")
        lines.append("| " + " | ".join(["---"] * width) + " |")
        for row in normalized_rows[1:]:
            lines.append("| " + " | ".join(row) + " |")
        return "\n".join(lines)

    def _cals_rows(self, table_elem: ET.Element) -> list[list[str]]:
        """Rows of a CALS table; ``namest``/``nameend``/``morerows`` cells laid out."""
        rows: list[list[str]] = []
        columns: dict[str, int] = {}
        for parent in table_elem.iter():
            local = [(str(child.tag).split("}")[-1], child) for child in parent]
            specs = [child for tag, child in local if tag == "colspec"]
            if specs:
                columns = {
                    spec.get("colname", ""): index for index, spec in enumerate(specs)
                }
            group = []
            for tag, row in local:
                if tag != "row":
                    continue
                cells = []
                for entry in row:
                    if str(entry.tag).split("}")[-1] != "entry":
                        continue
                    start = columns.get(entry.get("namest") or entry.get("colname", ""))
                    end = columns.get(entry.get("nameend", ""), start)
                    width = end - start + 1 if start is not None else 1
                    cells.append(
                        Cell(
                            self._clean_table_markdown_cell(self._extract_text(entry)),
                            max(1, width),
                            span(entry.get("morerows", 0)) + 1,
                            start,
                        )
                    )
                group.append(cells)
            rows += spread_rows(group)
        return [row for row in rows if any(row)]

    @staticmethod
    def _clean_table_markdown_cell(value: str) -> str:
        return (
            (value or "")
            .replace("|", "/")
            .replace("→", ">")
            .replace("–", "-")
            .replace("−", "-")
            .strip()
        )

    def _process_section(
        self,
        section_elem: ET.Element,
        level: int = 3,
        *,
        seen: Optional[set[ET.Element]] = None,
    ) -> str:
        """
        Process a section element and convert to markdown.

        Args:
            section_elem: XML element representing a section
            level: Heading level for this section (default: 3)
            seen: Optional set of already-rendered section elements to prevent
                duplicate output across nested ``.//section`` traversals.

        Returns:
            Markdown string for this section
        """
        if seen is not None:
            if section_elem in seen:
                return ""
            seen.add(section_elem)
        markdown = ""

        # Get section title
        title_elem = section_elem.find("./section-title")
        if title_elem is None:
            title_elem = section_elem.find("./title")
        if title_elem is None:
            title_elem = section_elem.find("./{*}section-title")
        if title_elem is None:
            title_elem = section_elem.find("./{*}title")

        if title_elem is not None and title_elem.text:
            heading_prefix = "#" * min(level, 6)
            markdown += f"{heading_prefix} {title_elem.text.strip()}\n\n"

        # Extract paragraphs
        paragraphs = section_elem.findall("./para")
        if not paragraphs:
            paragraphs = section_elem.findall("./{*}para")
        if not paragraphs:
            paragraphs = section_elem.findall("./p")
        if not paragraphs:
            paragraphs = section_elem.findall("./{*}p")

        for para in paragraphs:
            para_text = self._extract_text(para)
            if para_text:
                markdown += f"{para_text}\n\n"

        # Process nested sections
        nested_sections = section_elem.findall("./section")
        if not nested_sections:
            nested_sections = section_elem.findall("./{*}section")
        if not nested_sections:
            nested_sections = section_elem.findall("./sec")
        if not nested_sections:
            nested_sections = section_elem.findall("./{*}sec")

        for nested in nested_sections:
            markdown += self._process_section(nested, level + 1, seen=seen)

        return markdown

    def _extract_text(self, elem: ET.Element) -> str:
        """
        Extract all text content from an XML element, including nested elements.

        Args:
            elem: XML element to extract text from

        Returns:
            Concatenated text content
        """
        if elem is None:
            return ""

        # Get all text including from child elements
        text_parts = []

        if elem.text:
            text_parts.append(elem.text.strip())

        for child in elem:
            child_text = self._extract_text(child)
            if child_text:
                text_parts.append(child_text)
            if child.tail:
                text_parts.append(child.tail.strip())

        return " ".join(filter(None, text_parts))

    def fetch_fulltext(
        self,
        doi: Optional[str] = None,
        pii: Optional[str] = None,
        url: Optional[str] = None,
    ) -> Tuple[Optional[str], Optional[str]]:
        """
        Fetch full-text content and convert to markdown.

        Tries to fetch using DOI first, then PII if DOI fails.
        If a URL is provided, extracts PII from it as fallback.

        Args:
            doi: Digital Object Identifier
            pii: Publisher Item Identifier
            url: URL (used to extract PII if not provided)

        Returns:
            Tuple of (markdown_content, error_message)
            - markdown_content: Markdown text if successful, None otherwise
            - error_message: Error description if failed, None otherwise
        """
        if not self.is_available:
            return None, "Elsevier API key not configured"

        # Try DOI first
        if doi:
            xml_content, error = self.get_fulltext_by_doi(doi)
            if xml_content:
                markdown = self.xml_to_markdown(xml_content)
                # Check for sufficient content - abstracts are typically 200-400 words
                # Full articles should be at least 2000 characters (roughly 350+ words)
                # Also check for section headings beyond just Abstract
                MIN_FULLTEXT_LENGTH = 2000
                has_body_sections = markdown and any(
                    section in markdown.lower()
                    for section in [
                        "### introduction",
                        "### methods",
                        "### results",
                        "### discussion",
                        "### materials",
                        "### content",
                    ]
                )
                if markdown and (
                    len(markdown) > MIN_FULLTEXT_LENGTH or has_body_sections
                ):
                    logger.info(f"Successfully fetched Elsevier article via DOI: {doi}")
                    return markdown, None
                elif markdown and len(markdown) > 500:
                    # Got some content but likely just abstract
                    error = (
                        "XML conversion produced insufficient content (abstract only)"
                    )
                elif not error:
                    error = "XML conversion produced insufficient content"

        # Try PII
        if not pii and url:
            pii = self.extract_pii_from_url(url)

        if pii:
            xml_content, pii_error = self.get_fulltext_by_pii(pii)
            if xml_content:
                markdown = self.xml_to_markdown(xml_content)
                # Check for sufficient content
                MIN_FULLTEXT_LENGTH = 2000
                has_body_sections = markdown and any(
                    section in markdown.lower()
                    for section in [
                        "### introduction",
                        "### methods",
                        "### results",
                        "### discussion",
                        "### materials",
                        "### content",
                    ]
                )
                if markdown and (
                    len(markdown) > MIN_FULLTEXT_LENGTH or has_body_sections
                ):
                    logger.info(f"Successfully fetched Elsevier article via PII: {pii}")
                    return markdown, None
                elif markdown and len(markdown) > 500:
                    pii_error = (
                        "XML conversion produced insufficient content (abstract only)"
                    )
                elif not pii_error:
                    pii_error = "XML conversion produced insufficient content"
            # Use PII error if DOI wasn't tried or also failed
            if not doi:
                error = pii_error

        return None, error or "No valid DOI or PII available"
