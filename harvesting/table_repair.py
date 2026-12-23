"""Find papers whose main tables are missing and add them back from PMC.

A saved article can print "Table 1" and its title with no rows below. Its text
looks complete, so it counts as usable and is reused on every later run, and the
patient counts in the table never reach the reader. ``missing_tables`` finds such
a paper. ``repair_missing_tables`` downloads the PMC XML and inserts the missing
tables. It only ever adds: every character of the saved text stays.

When PMC has nothing to add (the table is a picture, or the publisher does not
release the text) that answer is written into the paper as a comment, so the same
download is not repeated on every run. A failed lookup is not written down.
"""

from __future__ import annotations

import logging
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path

logger = logging.getLogger(__name__)

TABLE_STATUS_MARKER = "GVF_TABLE_STATUS:"
_MARKER = re.compile(rf"<!-- {TABLE_STATUS_MARKER} (\w+) -->")

PRESENT = "present"
MISSING = "missing"
IMAGE_ONLY = "image_only"
NOT_RELEASED = "not_released"
NOT_IN_ARTICLE = "not_in_article"
NOTHING_TO_ADD = "nothing_to_add"

_SUPPLEMENT = re.compile(
    r"(?im)^[ \t]*(?:<!-- GVF_FOLDED_SUPPLEMENTS_BEGIN"
    r"|#{1,6}\s*(?:supplemental file|folded supplements|recovered supplement"
    r"|supplementary material \(recovered|supplement descriptions[ \t]*$))"
)
_CAPTIONS = re.compile(r"(?im)^[ \t]*#{1,6}[ \t]*(?:figure|table) captions[ \t]*$")
_REFERENCES = re.compile(
    r"(?im)^[ \t]*(?:#{1,6}[ \t]*)?(?:references|bibliography|literature cited|"
    r"reference list)[ \t]*$"
)
# A table title stands on its own line: "### Table 1", "**Table 2.** Carriers".
# "Table 1 shows ..." is a sentence.
_TITLE = re.compile(
    r"(?i)^[ \t]*(?:#{1,6}[ \t]*)?(?:\*\*)?table[ \t]*\.?[ \t]*(\d{1,2}|[IVX]{1,5})\b"
    r"(?![ \t]+(?:and|or|shows?|presents?|describes?|gives?|provides?|lists?|"
    r"summari[sz]es?|demonstrates?|contains?|displays?|reports?|includes?|in|of|is|"
    r"was)\b)(?![ \t]*[),;])"
)
_CITATION = re.compile(r"(?i)\btables?[ \t]*(?:\d{1,2}|[IVX]{1,5})\b")
_SUPPLEMENT_BEFORE = re.compile(
    r"(?i)\b(?:supp\w*\.?|si|online|supporting|appendix|additional|extended data|web)"
    r"(?:\s+(?:material|data|online|file))?[\s,.:]*$"
)
_SUPPLEMENT_AFTER = re.compile(
    r"(?i)^[\s,]*(?:(?:of|in|from)\s+(?:the\s+)?)?(?:supp\w*|online appendix|"
    r"appendix|supporting information)\b"
)


def _is_row(line: str) -> bool:
    if "\t" not in line and line.count("|") < 2:
        return False  # "f(x|y)" is a formula
    cells = line.strip().strip("|")
    if not cells.strip(" \t|:-"):
        return False
    mark = "\t" if "\t" in cells else "|"
    return sum(bool(cell.strip()) for cell in cells.split(mark)) >= 2


def _is_rule(line: str) -> bool:
    return "|" in line and not line.strip(" \t|:-")


def main_part(text: str) -> str:
    """The packet before its supplement block."""
    match = _SUPPLEMENT.search(text)
    return text[: match.start()] if match else text


def missing_tables(text: str) -> bool:
    """True when the article names a main table that the packet has no rows for."""
    main = main_part(text)
    titled: dict[str, bool] = {}
    tables = run = 0
    current = ""
    for line in main.splitlines():
        if _is_row(line):
            run += 1
            if run == 2:
                tables += 1
                if current:
                    titled[current] = True
            continue
        if _is_rule(line):
            continue
        run = 0
        title = _TITLE.match(line)
        if title and not _SUPPLEMENT_AFTER.match(line[title.end() :]):
            current = title[1].upper()
            titled.setdefault(current, False)
        elif line.lstrip().startswith("#"):
            current = ""
    if re.search(r"(?i)<tr\b[^>]*>\s*<t[hd]\b", main):
        tables = max(tables, len(titled), 1)
    if titled:
        # Some routes print a table away from its title, so a title without rows
        # counts only when there are fewer tables than titles.
        return not all(titled.values()) and tables < len(titled)
    if tables:
        return False
    refs = _REFERENCES.search(main)
    prose = main[: refs.start()] if refs else main
    return any(
        not _SUPPLEMENT_BEFORE.search(prose[max(0, m.start() - 56) : m.start()])
        and not _SUPPLEMENT_AFTER.match(prose[m.end() : m.end() + 56])
        for m in _CITATION.finditer(prose)
    )


def table_state(text: str) -> str:
    """``present``, ``missing``, or why PMC could not supply the missing tables."""
    if not missing_tables(text):
        return PRESENT
    marker = _MARKER.search(text[:8192])
    return marker[1] if marker else MISSING


def _squash(text: str) -> str:
    return re.sub(r"[\W_]+", "", text.lower())


def _already_there(block: str, main: str) -> bool:
    """True when most cells of a table are already in the saved table rows."""
    have = {
        _squash(cell)
        for line in main.splitlines()
        if _is_row(line)
        for cell in re.split(r"(?<!\\)\||\t", line)
    }
    cells = {
        _squash(cell)
        for line in block.splitlines()
        if line.startswith("|")
        for cell in re.split(r"(?<!\\)\|", line)
    }
    cells = {cell for cell in cells if len(cell) > 2}
    return bool(cells) and len(cells & have) >= 0.7 * len(cells)


def insert_tables(text: str, blocks: list[str]) -> str:
    """Add table blocks ahead of the references, captions and supplements."""
    at = min(
        [
            m.start()
            for p in (_REFERENCES, _CAPTIONS, _SUPPLEMENT)
            if (m := p.search(text))
        ]
        or [len(text)]
    )
    head = text[:at]
    gap = "" if head.endswith("\n\n") or not head else "\n\n"
    return f"{head}{gap}## TABLES\n\n{''.join(blocks)}{text[at:]}"


def _with_marker(text: str, status: str) -> str:
    return f"<!-- {TABLE_STATUS_MARKER} {status} -->\n\n{text}"


def _local(element: ET.Element) -> str:
    return element.tag.split("}")[-1] if isinstance(element.tag, str) else ""


def _same_paper(article: ET.Element, pmid: str, text: str) -> bool:
    front = next((child for child in article if _local(child) == "front"), article)
    for element in front.iter():
        if _local(element) == "article-id" and element.get("pub-id-type") == "pmid":
            return "".join(element.itertext()).strip() == pmid
    title = next((e for e in front.iter() if _local(e) == "article-title"), None)
    words = _squash("".join(title.itertext())) if title is not None else ""
    return len(words) > 20 and words in _squash(text)


def repaired_text(text: str, pmid: str, xml: str, converter) -> tuple[str, str]:
    """Return ``(status, new text)`` for one paper and its PMC XML. No network."""
    try:
        article = converter._jats_main_article(ET.fromstring(xml))
    except ET.ParseError:
        return "bad_xml", text
    if article is None or not _same_paper(article, pmid, text):
        return "different_paper", text
    main = main_part(text)
    blocks = [
        block
        for block in converter.jats_table_blocks(article)
        if not _already_there(block, main)
    ]
    if blocks:
        new = insert_tables(text, blocks)
        if missing_tables(new):
            new = _with_marker(new, NOTHING_TO_ADD)
        return "restored", new
    if "does not allow downloading of the full text" in xml:
        status = NOT_RELEASED
    else:
        wraps = [e for e in article.iter() if _local(e) == "table-wrap"]
        drawn = any(
            _local(e) in {"graphic", "inline-graphic", "media"}
            for wrap in wraps
            for e in wrap.iter()
        ) or any(
            _local(e) in {"label", "caption"}
            and _TITLE.match("".join(e.itertext()).strip())
            for fig in article.iter()
            if _local(fig) == "fig"
            for e in fig
        )
        status = IMAGE_ONLY if drawn else NOTHING_TO_ADD if wraps else NOT_IN_ARTICLE
    return status, _with_marker(text, status)


def repair_missing_tables(path: Path, pmid: str, pmc_api, converter) -> str:
    """Repair one saved paper in place; returns its resulting table state."""
    raw = path.read_bytes()
    text = raw.decode("utf-8", errors="replace")
    state = table_state(text)
    if state != MISSING or text.encode("utf-8") != raw:
        return state
    pmcid = pmc_api.pmid_to_pmcid(pmid)
    xml = pmc_api.get_fulltext_xml(pmcid) if pmcid else None
    if not xml:
        return MISSING  # no PMC copy, or the lookup failed: ask again next run
    status, new = repaired_text(text, pmid, xml, converter)
    if new == text:
        logger.warning("PMID %s: missing tables not repaired (%s)", pmid, status)
        return MISSING
    partial = path.with_name(path.name + ".tmp")
    partial.write_bytes(new.encode("utf-8"))
    os.replace(partial, path)
    return status
