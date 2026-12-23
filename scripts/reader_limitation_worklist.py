#!/usr/bin/env python3
"""Turn what the whole-paper reader could not see into an acquisition work list.

The reader returns ``source_limitations``: sentences naming a supplement, a
table or a graphic the packet did not contain. The adapter stores them as the
extraction's ``challenges``. Nothing acted on them. This script reads them
back, checks each paper's corpus folder with deterministic checks, and lists
the papers whose missing piece is a supplement, a table body or the article
itself, with what is on disk and which existing fetcher can take the paper.

    .venv/bin/python scripts/reader_limitation_worklist.py \\
        --reader-run results/<run>/run_dir --out tmp/reader_worklist.csv

It reads only. It makes no network request and no model call, uses no
reference file, and writes nothing unless ``--out`` or ``--emit-inputs`` names
a destination. Without either it prints the summary and stops.

Most reader statements are about graphics: the reader is sent text, so almost
every paper says a figure was not supplied. Those are counted and left out of
the list unless ``--include-figures`` is given.

Each row carries an expected route and how much of it runs unattended:
``automated`` (an existing command can take the paper now) or
``semi-automated`` (it needs a signed-in browser session or a person to start
it). No row is called manual: every paper has a PMID a fetcher accepts, and
this script cannot see whether the unattended routes are already exhausted.
That is the acquisition ledger's record. These are routing estimates from
what is on disk, not outcomes.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sqlite3
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Iterator, Optional

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from harvesting.supplement_fold import CONVERTIBLE_SUFFIXES  # noqa: E402
from harvesting.supplement_integrity import (  # noqa: E402
    MARKUP_NOT_DOCUMENT,
    SERVICE_ERROR_RESPONSE,
    audit_supplement_dir,
)
from pipeline.whole_paper_jobs import (  # noqa: E402
    SCREEN_BYTES,
    body_screen,
    is_non_article_packet,
)
from scripts.fetch_linked_supplements import (  # noqa: E402
    _read_artifacts,
    discover_targets,
)
from scripts.reader_source_screen import (  # noqa: E402
    folded_supplement_text,
    screen_packet,
    table_row_count,
)
from scripts.recall_audit.common import (  # noqa: E402
    unresolved_variant_supplement_refs,
)

SUPPLEMENT, TABLE, FIGURE, FULL_TEXT = "supplement", "table", "figure", "full_text"
ACQUISITION_KINDS = (FULL_TEXT, SUPPLEMENT, TABLE)
IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg", ".gif", ".tif", ".tiff", ".webp", ".bmp"}
# Supplement files that carry no text to fold: figures, video, slide decks and
# the archives that hold them. A usable file outside this set and outside the
# fold's document types is usually a web page saved in place of the file.
MEDIA_SUFFIXES = IMAGE_SUFFIXES | {
    ".zip", ".gz", ".tgz", ".tar", ".mov", ".mp4", ".avi", ".mpg", ".mpeg",
    ".wmv", ".flv", ".mp3", ".eps", ".svg", ".emf", ".wmf", ".ppt", ".pptx",
}  # fmt: skip

# --- what the reader said -------------------------------------------------

_SUPP = r"\bsupp(?:l(?:ement(?:al|ary)?)?)?\.?"
_SUPPLEMENT_TABLE = re.compile(
    rf"(?i)(?:{_SUPP}|\bsupporting|\bonline(?:-only)?|\bappendix|\badditional"
    r"|\bextended data|\bweb)\s+(?:(?:data|appendix|information|material)\s+)?"
    r"tables?\s*(?:s?\d+[a-z]?|s?[ivx]+\b|[a-z]\d+)"
    r"|\b(?:e-?)?tables?\s+[se]\d+[a-z]?|\btables?\s+s[ivx]+\b|\betables?\s*\d+"
)
_SUPPLEMENT_FIGURE = re.compile(
    rf"(?i)(?:{_SUPP}|\bonline|\bappendix|\bextended data)\s+fig(?:ure|s)?\.?"
    r"(?:\s*[a-z]?\.?\d+[a-z]?)?"
    r"|\bfig(?:ure|s)?\.?\s+s\d+[a-z]?|\befigures?\s*\d*"
)
_SUPPLEMENT = re.compile(
    rf"(?i){_SUPP}(?!\w)|\bsupplements\b|\bsupporting[- ](?:information|data)"
    r"|\bappendi(?:x|ces)\b|\bonline[- ](?:only|data|resource)"
    r"|\badditional (?:file|data)|\bmmc\d|\be(?:appendix|methods)s?\b"
    r"|\b(?:files?|datasets?)\s+s\d"
)
# The file itself is not there. An image placeholder inside a supplement that
# was supplied is a graphic gap, so those words are deliberately not here.
_FILE_ABSENT = re.compile(
    r"(?i)\bnot (?:supplied|provided|included|available|present|reproduced"
    r"|recovered|attached)\b|\babsent\b|\bmissing\b|\bomitted\b|\bunavailable\b"
    r"|\bwithout (?:its |their )?contents\b|\bonly the (?:archive|file) name\b"
    r"|\b(?:path|name|title|link|filename) only\b|\blisted (?:only|by)\b"
    r"|\b(?:does|do|did) not (?:supply|include|provide|contain)\b"
    r"|\bno\b[^.;]{0,120}\b(?:is|are|was|were) (?:supplied|included|provided)\b"
)
_MAIN_TABLE = re.compile(r"(?i)\btables?\s+(?:\d+|[ivx]+\b)")
_TABLE_ABSENT = re.compile(
    r"(?i)\bcaptions? only\b|\bonly (?:the|its|their|a) captions?\b"
    r"|\b(?:only )?as (?:a )?captions?\b|\bcaption alone\b"
    r"|\bnot (?:supplied|provided|included|reproduced|present|available"
    r"|rendered)\b"
    r"|\b(?:is|are|was|were) (?:absent|missing|omitted|unavailable)\b"
    r"|\bmissing rows\b|\brows? (?:are|is) (?:unavailable|missing|absent)\b"
    r"|\bno (?:tabular|table) (?:rows|body|data)\b"
    r"|\bwithout (?:rows|a body|its body|their bodies)\b"
)
# A missing footnote or colour key is not a missing table body.
_TABLE_DETAIL = re.compile(
    r"(?i)\bfootnotes?\b|\bnotes?\b|\bmarkers?\b|\babbreviations?\b|\basterisks?\b"
    r"|\bdefinitions?\b|\bsuperscripts?\b|\bsymbols?\b|\blegends?\b|\bformatting\b"
    r"|\bcolou?rs?\b|\bshading\b|\bheader\b"
)
_FIGURE = re.compile(
    r"(?i)\bfig(?:ure|s)?\b\.?|\bpedigrees?\b|\bgraphics?\b|\bchromatograms?\b"
    r"|\belectropherograms?\b|\bpanels?\b|\bschematic\b|\bimages?\b"
    r"|\bplaceholders?\b|\btracings?\b|\bartwork\b"
)
_FULL_TEXT = re.compile(
    r"(?i)\bfull[- ]text\b|\bfull (?:article|paper|methods|results)\b"
    r"|\babstract[- ]only\b|\bonly (?:the |an )?abstract\b"
    r"|\bcontains (?:only )?the abstract\b|\barticle body\b"
    r"|\b(?:main|article) text is (?:not|absent|missing)\b"
    r"|\bno (?:article|main) (?:text|body)\b"
)
# Sentence or clause ends, without breaking "Fig. 1" or "et al. 2004".
_CLAUSE_END = re.compile(
    r"(?<!Fig\.)(?<!Figs\.)(?<!fig\.)(?<!figs\.)(?<!No\.)(?<!al\.)(?<!vs\.)"
    r"(?<=[.;])\s+"
)


def limitation_kinds(statement: str) -> list[str]:
    """Which missing piece one reader sentence names. A sentence can name several.

    Each clause is read on its own. A supplement counts when the clause names
    one and says the file or its contents are not there; a supplementary
    figure shown as a placeholder is a graphic, not a missing file. A
    supplementary table is ``supplement``, never ``table``: its body lives in
    a file the supplement fetcher asks for. A main table counts when the
    clause names it and then says it is absent or caption-only, and is not
    about a footnote or colour key.
    """
    kinds: set[str] = set()
    if _FULL_TEXT.search(statement):
        kinds.add(FULL_TEXT)
    if _FIGURE.search(statement):
        kinds.add(FIGURE)
    for clause in _CLAUSE_END.split(statement):
        files = _SUPPLEMENT_FIGURE.sub(" ", clause)
        if (
            _SUPPLEMENT_TABLE.search(files) or _SUPPLEMENT.search(files)
        ) and _FILE_ABSENT.search(files):
            kinds.add(SUPPLEMENT)
        main = _SUPPLEMENT_TABLE.sub(" ", files)
        table = _MAIN_TABLE.search(main)
        if (
            table
            and _TABLE_ABSENT.search(main, table.start())
            and not _TABLE_DETAIL.search(main)
        ):
            kinds.add(TABLE)
    return [k for k in (FULL_TEXT, SUPPLEMENT, TABLE, FIGURE) if k in kinds]


def read_reader_run(run_dir: Path) -> Iterator[tuple[str, str, list[str]]]:
    """Yield ``(gene, pmid, source_limitations)`` from ``<run>/<GENE>/<PMID>.json``."""
    for gene_dir in sorted(p for p in run_dir.iterdir() if p.is_dir()):
        for path in sorted(gene_dir.glob("*.json")):
            try:
                result = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                continue
            if not isinstance(result, dict) or "source_limitations" not in result:
                continue
            statements = [
                str(s) for s in result.get("source_limitations") or [] if str(s).strip()
            ]
            yield (
                str(result.get("gene") or gene_dir.name).upper(),
                str(result.get("pmid") or path.stem),
                statements,
            )


def read_run_db(db_path: Path, gene: str) -> Iterator[tuple[str, str, list[str]]]:
    """Yield ``(gene, pmid, challenges)`` from a run DB's ``extraction_metadata``."""
    connection = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        rows = connection.execute(
            "SELECT pmid, challenges FROM extraction_metadata"
        ).fetchall()
    finally:
        connection.close()
    merged: dict[str, list[str]] = defaultdict(list)
    for pmid, raw in rows:
        try:
            values = json.loads(raw) if raw else []
        except json.JSONDecodeError:
            values = [raw]
        if not isinstance(values, list):
            values = [values]
        for value in values:
            text = str(value).strip()
            if text and text not in merged[str(pmid)]:
                merged[str(pmid)].append(text)
    for pmid in sorted(merged):
        yield gene.upper(), pmid, merged[pmid]


# --- what the packet shows ------------------------------------------------

_TABLE_ANCHOR = re.compile(
    r"(?i)^[ \t]*(?:[#>*_`]+[ \t]*)*(?:figure:[ \t]*)?(?:\*\*)?"
    r"table[ \t]+(\d+[a-z]?)\b"
    r"(?![ \t]+(?:shows?|presents?|describes?|gives?|provides?|lists?"
    r"|summari[sz]es?|demonstrates?|contains?|displays?|and|or|in|of)\b)"
)
_ALIGNED_ROW = re.compile(r"\S {2,}\S.* {2,}\S")
_HEADING = re.compile(r"^[ \t]*#{1,6}[ \t]")
ANCHOR_WINDOW_LINES = 60
ALIGNED_ROWS_MIN = 3
CELL_LINES_MIN = 6
CELL_LINE_MAX_CHARS = 30


def _has_table_body(lines: list[str]) -> bool:
    """Whether the lines after a caption hold a table in any rendering we produce."""
    segment = "\n".join(lines)
    if table_row_count(segment) >= 2:
        return True
    if sum(bool(_ALIGNED_ROW.search(line)) for line in lines) >= ALIGNED_ROWS_MIN:
        return True
    # A PDF text layer can put each cell on its own line.
    cells = [
        line
        for line in lines
        if line.strip()
        and len(line.strip()) <= CELL_LINE_MAX_CHARS
        and not _HEADING.match(line)
        and not _TABLE_ANCHOR.match(line)
    ]
    return len(cells) >= CELL_LINES_MIN


def caption_only_tables(text: str) -> list[str]:
    """Main-table labels whose caption is in the packet and whose body is not.

    A label is reported when every line that opens with it ("Table 2.",
    "### Table 2", "*Figure: TABLE 2. ...*") is followed by prose rather than
    rows. One caption with a body clears the label, so a packet that lists
    captions in one section and bodies in another is not reported.
    """
    main = text[: len(text) - len(folded_supplement_text(text))]
    lines = main.splitlines()
    anchors = [
        (index, match.group(1).upper())
        for index, line in enumerate(lines)
        if (match := _TABLE_ANCHOR.match(line))
    ]
    with_body: set[str] = set()
    seen: list[str] = []
    for position, (index, label) in enumerate(anchors):
        if label not in seen:
            seen.append(label)
        if label in with_body:
            continue
        stop = min(len(lines), index + 1 + ANCHOR_WINDOW_LINES)
        for later_index, later_label in anchors[position + 1 :]:
            if later_label != label:
                stop = min(stop, later_index)
                break
        if _has_table_body(lines[index + 1 : stop]):
            with_body.add(label)
    return [f"Table {label}" for label in seen if label not in with_body]


def packet_limitations(text: str, gene: str) -> dict:
    """Deterministic source gaps of one packet, from checks the repo already has.

    ``screen_packet`` supplies the packet-wide table test the reader release
    screen uses, and ``unresolved_variant_supplement_refs`` the recall audit's
    test for a variant supplement that is cited and not present. This adds only
    the per-table caption test and the "supplement cited, none folded" test.
    """
    screen = screen_packet(text)
    reasons = set(filter(None, screen["reason"].split("|")))
    no_rows = bool(
        reasons & {"table_reference_without_rows", "table_heading_without_rows"}
    )
    captions = caption_only_tables(text)
    unresolved = unresolved_variant_supplement_refs(text, gene)
    has_fold = bool(folded_supplement_text(text).strip())
    cited_no_fold = bool(
        (screen["supplement_table_refs"] or unresolved) and not has_fold
    )
    flags: list[str] = []
    if no_rows:
        flags.append("table_cited_no_rows_in_packet")
    if captions:
        flags.append("table_caption_only:" + ";".join(captions))
    if cited_no_fold:
        flags.append("supplement_cited_none_folded")
    if unresolved:
        flags.append("variant_supplement_unresolved:" + ";".join(unresolved))
    return {
        "flags": flags,
        "table_rows_absent": no_rows,
        "caption_only_tables": captions,
        "supplement_cited_none_folded": cited_no_fold,
        "has_folded_supplement": has_fold,
        "screen_action": screen["action"],
        "screen_reason": screen["reason"],
    }


def deterministic_statements(packet: dict, stubs: list[dict]) -> list[str]:
    """The deterministic gaps as sentences, in the reader's ``source_limitations`` shape."""
    out: list[str] = []
    if packet["caption_only_tables"]:
        labels = ", ".join(packet["caption_only_tables"])
        out.append(f"{labels}: caption present in the packet, no table rows follow.")
    elif packet["table_rows_absent"]:
        out.append("Main tables are cited; the packet holds no table rows.")
    if packet["supplement_cited_none_folded"]:
        out.append("Supplementary tables are cited; no supplement is folded in.")
    for stub in stubs:
        out.append(
            f"Supplement file {stub['file']} is a download stub ({stub['reason']})."
        )
    return out


# --- what is on disk and who can fetch it ---------------------------------

_AUTHOR_MANUSCRIPT = re.compile(r"(?i)nihms|/articles/instance/|not open access")
# DOI prefixes whose publisher has a full-text API wired into fetch_paywalled.
_API_DOI_PREFIXES = ("10.1016/", "10.1002/", "10.1111/", "10.1007/", "10.1186/")


def on_disk(corpus: Path, gene: str, pmid: str) -> dict:
    """Everything the route decision needs about one paper's corpus folder."""
    paper_dir = corpus / gene / pmid
    packet = paper_dir / f"{pmid}_FULL_CONTEXT.md"
    state: dict = {
        "packet_bytes": 0,
        "body_screen": "packet_missing",
        "non_article": True,
        "packet": None,
    }
    if packet.is_file():
        raw = packet.read_bytes()
        text = raw.decode("utf-8", "replace")
        head = raw[:SCREEN_BYTES].decode("utf-8", "replace")
        screen = body_screen(head)
        state.update(
            packet_bytes=len(raw),
            body_screen=screen,
            non_article=is_non_article_packet(screen, head, len(raw)),
            packet=packet_limitations(text, gene),
        )
    usable, stubs = audit_supplement_dir(paper_dir / f"{pmid}_supplements")
    artifacts = _read_artifacts(paper_dir, pmid)
    failed = [
        entry
        for entry in artifacts.get("supplements") or []
        if isinstance(entry, dict)
        and (entry.get("error") or not entry.get("size_bytes"))
    ]
    figures_dir = paper_dir / f"{pmid}_figures"
    doi = artifacts.get("doi")
    state.update(
        supplement_usable=[p.name for p in usable],
        supplement_documents=sum(
            p.suffix.lower() in CONVERTIBLE_SUFFIXES for p in usable
        ),
        supplement_pages=sum(
            p.suffix.lower() not in CONVERTIBLE_SUFFIXES
            and p.suffix.lower() not in MEDIA_SUFFIXES
            for p in usable
        ),
        supplement_stubs=stubs,
        failed_downloads=[
            {
                "file": str(entry.get("filename") or ""),
                "url": str(entry.get("url") or ""),
                "error": str(entry.get("error") or "empty"),
            }
            for entry in failed
        ],
        n_figures_on_disk=sum(
            1
            for p in (figures_dir.rglob("*") if figures_dir.is_dir() else ())
            if p.is_file() and p.suffix.lower() in IMAGE_SUFFIXES
        ),
        pmcid=str(artifacts.get("pmcid") or ""),
        doi=doi.strip() if isinstance(doi, str) else "",
        main_text_source=str((artifacts.get("main_text") or {}).get("source") or ""),
    )
    return state


def route(
    needs: list[str], state: dict, advertised_missing: int
) -> tuple[str, str, str]:
    """``(route, automation, why)`` for the first need that blocks reading."""
    doi, pmcid = state["doi"], state["pmcid"]
    stubs = state["supplement_stubs"]
    lookup = "no DOI on record: the fetcher looks it up from the PMID, then "
    if FULL_TEXT in needs:
        if doi.startswith(_API_DOI_PREFIXES):
            return "fetch_paywalled", "automated", "publisher API by DOI"
        return (
            "fetch_paywalled",
            "semi-automated",
            ("" if doi or pmcid else lookup)
            + "browser strategies with the signed-in session",
        )
    if SUPPLEMENT in needs:
        evidence = " ".join(
            [s["detail"] for s in stubs]
            + [f"{f['file']} {f['url']}" for f in state["failed_downloads"]]
        )
        fetcher = (
            "fetch_linked_supplements" if advertised_missing else "fetch_paywalled"
        )
        if _AUTHOR_MANUSCRIPT.search(evidence):
            return (
                fetcher,
                "semi-automated",
                "PMC author-manuscript files have no unattended route; "
                "needs the browser session",
            )
        if any(s["reason"] == MARKUP_NOT_DOCUMENT for s in stubs):
            return (
                fetcher,
                "semi-automated",
                "an earlier attempt saved a login page; sign in, then it retries",
            )
        if advertised_missing:
            return (
                "fetch_linked_supplements",
                "automated",
                f"{advertised_missing} advertised file(s) not on disk",
            )
        if state["supplement_usable"] and not stubs and not state["failed_downloads"]:
            on_disk_n = len(state["supplement_usable"])
            if not state["supplement_documents"] and state["supplement_pages"]:
                return (
                    "fetch_paywalled",
                    "semi-automated",
                    f"{state['supplement_pages']} file(s) on disk are saved web "
                    "pages, not supplement files; re-harvest the article page",
                )
            if not state["supplement_documents"]:
                return (
                    "no_fetch_images_only",
                    "",
                    f"{on_disk_n} file(s) on disk, all figures, media or "
                    "archives of them; the packet names the archive and "
                    "nothing is missing",
                )
            if not (state["packet"] or {}).get("has_folded_supplement"):
                return (
                    "fold_supplements",
                    "automated",
                    f"{state['supplement_documents']} document(s) on disk are "
                    "not folded into the packet",
                )
            return (
                "review_on_disk",
                "semi-automated",
                "supplement documents are on disk and folded; the reader still "
                "names a missing item",
            )
        return (
            "fetch_paywalled",
            "semi-automated",
            ("" if doi or pmcid else lookup)
            + "re-harvest the article page to record supplement links",
        )
    if TABLE in needs:
        if doi.startswith(_API_DOI_PREFIXES):
            return (
                "fetch_paywalled",
                "automated",
                "publisher API returns the tables as markup",
            )
        return (
            "fetch_paywalled",
            "semi-automated",
            ("" if doi or pmcid else lookup)
            + "table bodies need another rendering (publisher page or PDF)",
        )
    return "none", "", ""


FIELDS = [
    "gene",
    "pmid",
    "needs",
    "route",
    "automation",
    "route_reason",
    "reader_kinds",
    "confirmed",
    "confirmed_stub",
    "confirmed_caption_only",
    "confirmed_supplement_absent",
    "packet_flags",
    "packet_bytes",
    "body_screen",
    "supplement_usable",
    "supplement_stubs",
    "failed_downloads",
    "advertised_links_missing",
    "n_figures_on_disk",
    "pmcid",
    "doi",
    "main_text_source",
    "n_reader_statements",
    "reader_statements",
    "deterministic_statements",
]


def build_worklist(
    papers: Iterable[tuple[str, str, list[str]]],
    corpus: Path,
    *,
    include_figures: bool = False,
    include_unflagged: bool = False,
) -> tuple[list[dict], dict]:
    """Rows for papers with a supplement, table-body or article gap, and a summary.

    ``papers`` is ``(gene, pmid, statements)`` from ``read_reader_run`` or
    ``read_run_db``. A paper the reader did not flag is listed only with
    ``include_unflagged``, and then only when a deterministic check fires.
    """
    papers = list(papers)
    wanted: dict[str, set[str]] = defaultdict(set)
    for gene, pmid, _ in papers:
        wanted[gene].add(pmid)
    advertised: dict[tuple[str, str], int] = {}
    for gene, pmids in wanted.items():
        for target in discover_targets(
            corpus, genes={gene}, wanted_pmids=pmids, include_partial=True
        ):
            advertised[(target.gene, target.pmid)] = len(target.links)

    rows: list[dict] = []
    counts: Counter = Counter()
    statement_kinds: Counter = Counter()
    for gene, pmid, statements in papers:
        counts["papers"] += 1
        kinds_by_statement = [limitation_kinds(s) for s in statements]
        reader_kinds = sorted({k for kinds in kinds_by_statement for k in kinds})
        for kinds in kinds_by_statement:
            statement_kinds.update(kinds or ["other"])
        if statements:
            counts["reader_flagged"] += 1
        for kind in reader_kinds:
            counts[f"reader_named_{kind}"] += 1
        reader_acquisition = [k for k in ACQUISITION_KINDS if k in reader_kinds]
        if reader_acquisition:
            counts["reader_named_supplement_table_or_article"] += 1
        elif statements:
            counts["reader_named_graphics_or_other_only"] += 1
        figure_only = not reader_acquisition and FIGURE in reader_kinds
        if not reader_acquisition and not include_unflagged:
            if not (figure_only and include_figures):
                continue

        state = on_disk(corpus, gene, pmid)
        packet = state["packet"] or {
            "flags": [],
            "table_rows_absent": False,
            "caption_only_tables": [],
            "supplement_cited_none_folded": False,
        }
        stubs = state["supplement_stubs"]
        confirmed_stub = bool(stubs)
        confirmed_caption = bool(
            packet["table_rows_absent"] or packet["caption_only_tables"]
        )
        confirmed_supplement = bool(
            packet["supplement_cited_none_folded"]
            or (state["failed_downloads"] and not state["supplement_usable"])
        )
        deterministic_needs = []
        if state["non_article"]:
            deterministic_needs.append(FULL_TEXT)
        if confirmed_stub or confirmed_supplement:
            deterministic_needs.append(SUPPLEMENT)
        if confirmed_caption:
            deterministic_needs.append(TABLE)
        needs = [
            k
            for k in ACQUISITION_KINDS
            if k in reader_acquisition or k in deterministic_needs
        ]
        if not needs and not (figure_only and include_figures):
            continue
        if not reader_acquisition:
            counts["listed_on_deterministic_check_alone"] += 1
        else:
            counts["listed_reader_named"] += 1
            if confirmed_stub:
                counts["reader_named_and_stub_confirmed"] += 1
            if confirmed_caption:
                counts["reader_named_and_caption_only_confirmed"] += 1
            if confirmed_supplement:
                counts["reader_named_and_supplement_absent_confirmed"] += 1
            if confirmed_stub or confirmed_caption:
                counts["reader_named_and_stub_or_caption_only_confirmed"] += 1
            if confirmed_stub or confirmed_caption or confirmed_supplement:
                counts["reader_named_and_any_check_confirmed"] += 1
        missing_links = advertised.get((gene, pmid), 0)
        where, automation, why = route(needs, state, missing_links)
        if not needs:
            where, automation, why = (
                "figure_read",
                "automated" if state["n_figures_on_disk"] else "semi-automated",
                "graphic only: image on disk for a figure read"
                if state["n_figures_on_disk"]
                else "graphic only: image not on disk",
            )
        counts[f"route_{where}"] += 1
        counts[f"automation_{automation or 'none'}"] += 1
        rows.append(
            {
                "gene": gene,
                "pmid": pmid,
                "needs": "|".join(needs) or FIGURE,
                "route": where,
                "automation": automation,
                "route_reason": why,
                "reader_kinds": "|".join(reader_kinds),
                "confirmed": confirmed_stub
                or confirmed_caption
                or confirmed_supplement,
                "confirmed_stub": confirmed_stub,
                "confirmed_caption_only": confirmed_caption,
                "confirmed_supplement_absent": confirmed_supplement,
                "packet_flags": "|".join(packet["flags"]),
                "packet_bytes": state["packet_bytes"],
                "body_screen": state["body_screen"],
                "supplement_usable": len(state["supplement_usable"]),
                "supplement_stubs": "; ".join(
                    f"{s['file']} ({s['reason']})" for s in stubs
                ),
                "failed_downloads": "; ".join(
                    f"{f['file']} ({f['error']})" for f in state["failed_downloads"]
                ),
                "advertised_links_missing": missing_links,
                "n_figures_on_disk": state["n_figures_on_disk"],
                "pmcid": state["pmcid"],
                "doi": state["doi"],
                "main_text_source": state["main_text_source"],
                "n_reader_statements": len(statements),
                "reader_statements": " || ".join(statements),
                "deterministic_statements": " || ".join(
                    deterministic_statements(packet, stubs)
                ),
            }
        )
    summary = dict(sorted(counts.items()))
    summary["reader_statements_by_kind"] = dict(sorted(statement_kinds.items()))
    summary["rows"] = len(rows)
    return rows, summary


def emit_inputs(rows: list[dict], directory: Path) -> list[Path]:
    """Write the lists the two fetchers take. Returns the files written.

    ``fetch_linked_supplements.<GENE>.pmids.txt`` is the comma-separated value
    for ``--gene <GENE> --pmids``; ``fetch_paywalled.input.csv`` is the
    ``PMID,DOI`` file for ``--input``. Rows on other routes need no fetch.
    """
    directory.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    linked: dict[str, list[str]] = defaultdict(list)
    for row in rows:
        if row["route"] == "fetch_linked_supplements":
            linked[row["gene"]].append(row["pmid"])
    for gene, pmids in sorted(linked.items()):
        path = directory / f"fetch_linked_supplements.{gene}.pmids.txt"
        path.write_text(",".join(sorted(set(pmids))) + "\n", encoding="utf-8")
        written.append(path)
    chosen = [row for row in rows if row["route"] == "fetch_paywalled"]
    if chosen:
        path = directory / "fetch_paywalled.input.csv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(("PMID", "DOI", "gene", "needs"))
            for row in chosen:
                writer.writerow([row["pmid"], row["doi"], row["gene"], row["needs"]])
        written.append(path)
    return written


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--reader-run",
        type=Path,
        help="Reader result directory holding <GENE>/<PMID>.json.",
    )
    source.add_argument(
        "--db", type=Path, help="Run DB; reads extraction_metadata.challenges."
    )
    parser.add_argument("--gene", help="Gene of --db (default: the DB file's stem).")
    parser.add_argument(
        "--corpus",
        type=Path,
        default=Path(os.environ.get("GVF_CORPUS_DIR", "").strip() or REPO / "corpus"),
        help="Corpus dir (default: GVF_CORPUS_DIR, else <repo>/corpus). Read only.",
    )
    parser.add_argument(
        "--include-figures",
        action="store_true",
        help="Also list papers whose only named gap is a graphic.",
    )
    parser.add_argument(
        "--include-unflagged",
        action="store_true",
        help="Also list papers the reader did not flag when a deterministic check fires.",
    )
    parser.add_argument("--out", type=Path, help="Write the work list CSV here.")
    parser.add_argument(
        "--emit-inputs",
        type=Path,
        help="Write per-fetcher input lists into this directory.",
    )
    args = parser.parse_args(argv)
    if not args.corpus.is_dir():
        print(
            f"No corpus at {args.corpus}. If corpus/ is the link to the external "
            "volume, mount it and run again.",
            file=sys.stderr,
        )
        return 2
    if args.reader_run is not None:
        papers = read_reader_run(args.reader_run)
    else:
        papers = read_run_db(args.db, args.gene or args.db.stem)
    rows, summary = build_worklist(
        papers,
        args.corpus,
        include_figures=args.include_figures,
        include_unflagged=args.include_unflagged,
    )
    print(json.dumps(summary, indent=2))
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        print(f"wrote {len(rows)} rows -> {args.out}")
    else:
        print("DRY-RUN: nothing written (pass --out and/or --emit-inputs).")
    if args.emit_inputs is not None:
        for path in emit_inputs(rows, args.emit_inputs):
            print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
