#!/usr/bin/env python3
"""
Deterministic pre-processor for FULL_CONTEXT.md files.
Runs BEFORE any LLM extraction. Cheap, fast, no API calls.

Purpose:
1. Strip excessive XML/HTML tags
2. Remove reference lists (bibliographies)
3. Remove boilerplate lines (copyright and publisher notices, API URLs, DOI lines)
4. Inject PubMed abstract as guaranteed baseline
5. Flag file quality (empty, abstract-only, full-text, garbled)

Output: {pmid}_CLEANED.md, written by pipeline.steps.preprocess_papers — ready
for LLM extraction
"""

import os
import re


# Real markup only. ``<`` and ``>`` are also comparison signs: the former
# ``<[^>]{1,200}>`` removed everything from "<10%" to the next ">50%", across
# cells and rows, and with it the counts between them. A tag here is a comment, a
# known element name, a namespaced name, or any name followed by attr="value".
_ELEMENTS = (
    "a|abbr|abstract|article|aside|b|big|blockquote|body|bold|br|button|caption|"
    "center|cite|code|col|colgroup|dd|div|dl|dt|em|fig|figcaption|figure|fn|font|"
    "footer|form|h[1-6]|head|header|hr|html|i|iframe|img|input|italic|label|li|"
    "link|main|math|meta|monospace|nav|noscript|ol|option|p|para|pre|q|ref|s|"
    "script|sc|sec|section|select|small|span|strike|strong|style|sub|sup|svg|"
    "table|table-wrap|tbody|td|textarea|tfoot|th|thead|time|title|tr|tt|u|ul|"
    "underline|video|xref"
)
_ATTRIBUTE = r"\s+[\w:.-]+\s*=\s*(?:\"[^\"<>]{0,2000}\"|'[^'<>]{0,2000}'|[^\s\"'<>]+)"
MARKUP_TAG = (
    r"<!--(?:(?!-->).){0,200}-->"
    rf"|</?(?i:{_ELEMENTS})(?:{_ATTRIBUTE})*\s*/?>"
    rf"|</?[A-Za-z][\w.-]*:[\w.-]+(?:{_ATTRIBUTE})*\s*/?>"
    rf"|<[A-Za-z][\w.-]*(?:{_ATTRIBUTE})+\s*/?>"
    r"|</[A-Za-z][\w.-]*\s*>"
)


class PaperPreprocessor:
    """Clean and categorize downloaded paper content."""

    # XML/HTML patterns to clean
    XML_PATTERNS = [
        (r"<ce:para[^>]*>", ""),
        (r"</ce:para>", "\n"),
        (r"<ce:section[^>]*>", ""),
        (r"</ce:section>", ""),
        (r"<ce:section-title[^>]*>(.*?)</ce:section-title>", r"## \1"),
        (r"<ce:italic>(.*?)</ce:italic>", r"\1"),
        (r"<ce:bold>(.*?)</ce:bold>", r"**\1**"),
        (r"<ce:sup>(.*?)</ce:sup>", r"\1"),
        (r"<ce:sub>(.*?)</ce:sub>", r"\1"),
        (r"<ce:cross-ref[^>]*>(.*?)</ce:cross-ref>", r"\1"),
        (r"<ce:inter-ref[^>]*>(.*?)</ce:inter-ref>", r"\1"),
        (r"<xocs:[^>]*/?>", ""),
        (r"</xocs:[^>]*>", ""),
        (r"<ja:[^>]*/?>", ""),
        (r"</ja:[^>]*>", ""),
        (r"<sb:[^>]*>(.*?)</sb:[^>]*>", r"\1"),
        (r"<mml:[^>]*>(.*?)</mml:[^>]*>", r"\1"),
        # Generic cleanup
        (MARKUP_TAG, ""),
        (r"&lt;", "<"),
        (r"&gt;", ">"),
        (r"&amp;", "&"),
        (r"&nbsp;", " "),
        (r"&#\d+;", ""),
    ]

    # Lines that are just noise
    NOISE_PATTERNS = [
        r"^\s*https?://api\.(elsevier|springer|wiley)\.com/.*$",
        r"^\s*doi:.*$",
        r"^\s*\d+-s\d+\.\d+-\S+$",  # Elsevier PII
        r"^\s*text/plain\s*$",
        r"^\s*Copyright ©.*$",
        r"^\s*All rights reserved\.?\s*$",
        r"^\s*Published by .*$",
        r"^\s*\[Wiley PDF content for.*\]$",
        r"^\s*Received \d+.*Accepted \d+.*$",
        r"^\s*Available online.*$",
    ]

    def __init__(self, abstracts_dir=None):
        self.abstracts_dir = abstracts_dir

    def classify(self, text):
        """Classify file content quality."""
        size = len(text)
        if size < 200:
            return "empty"
        if size < 3000:
            return "abstract_only"

        # Check for garbled/XML content
        tag_count = len(re.findall(MARKUP_TAG, text, re.DOTALL))
        text_chars = len(re.sub(MARKUP_TAG, "", text, flags=re.DOTALL).strip())
        if tag_count > 0 and tag_count / max(1, text_chars) > 0.1:
            return "garbled_xml"

        # Check for section headers
        sections = re.findall(
            r"(?i)(introduction|methods|results|discussion|conclusion|background|patients)",
            text,
        )
        if len(sections) >= 3:
            return "full_text"

        if size > 10000:
            return (
                "content_no_sections"  # Probably a real paper, just no standard headers
            )

        return "partial"

    def clean(self, text):
        """Apply deterministic cleaning to paper text."""
        # Step 1: Strip XML/HTML tags
        for pattern, replacement in self.XML_PATTERNS:
            text = re.sub(pattern, replacement, text, flags=re.DOTALL)

        # Step 2: Remove noise lines
        lines = text.split("\n")
        cleaned_lines = []
        for line in lines:
            skip = False
            for pattern in self.NOISE_PATTERNS:
                if re.match(pattern, line):
                    skip = True
                    break
            if not skip:
                cleaned_lines.append(line)
        text = "\n".join(cleaned_lines)

        # Step 3: Strip the reference list, up to the next heading or table.
        # Captions and supplements often follow it.
        ref_match = re.search(
            r"\n##?\s*(?:References|Bibliography|REFERENCES)\s*\n", text
        )
        if ref_match:
            after = re.search(r"\n(?=#{1,6} |[ \t]*\|)", text[ref_match.end() - 1 :])
            end = ref_match.end() - 1 + after.start() if after else len(text)
            refs = text[ref_match.start() : end]
            if len(re.findall(r"^\s*\d+[\.\)]\s+", refs, re.MULTILINE)) > 3:
                text = (
                    text[: ref_match.start()]
                    + "\n\n[References section removed]\n"
                    + text[end:]
                )

        # Step 4: Collapse excessive whitespace
        text = re.sub(r"\n{4,}", "\n\n\n", text)
        text = re.sub(r" {3,}", " ", text)

        # Step 5: Remove rebuild_full_context.py metadata comment (keep it but trim)
        # Keep the PMID/source info, strip the rest

        return text.strip()

    def inject_abstract(self, text, pmid):
        """Inject PubMed abstract at the top if available and not already present.

        Deduplication: Check if the abstract text is already in the document
        (full-text papers often include their own abstract). Only inject if
        the abstract content is NOT found in the existing text.
        """
        if not self.abstracts_dir:
            return text

        abs_file = os.path.join(self.abstracts_dir, f"{pmid}.txt")
        if not os.path.exists(abs_file):
            return text

        with open(abs_file, "r") as f:
            abstract = f.read().strip()

        if not abstract:
            return text

        # Deduplication check: if the first 200 chars of abstract are already
        # present in the text (fuzzy match), skip injection to avoid doubling
        abstract_sample = abstract[:200].lower().replace("\n", " ").replace("  ", " ")
        text_lower = (
            text[:10000].lower().replace("\n", " ").replace("  ", " ")
        )  # Check first 10K chars

        if abstract_sample in text_lower:
            # Abstract already present in document
            return text

        header = "## PUBMED ABSTRACT (Authoritative Source)\n\n"
        return header + abstract + "\n\n---\n\n## FULL TEXT CONTENT\n\n" + text
