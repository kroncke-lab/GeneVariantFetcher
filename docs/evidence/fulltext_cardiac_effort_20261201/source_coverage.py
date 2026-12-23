"""Audit local manuscripts without importing targets, predictions or any model client.

Run from the repository root. The queue contains source pointers only.
"""

import argparse
import collections
import csv
import hashlib
import json
import re
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CORPUS = Path("corpus")
GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
FOLD = re.compile(
    r"(?im)^(?:# SUPPLEMENTAL FILE\s+\d+:|# FOLDED SUPPLEMENTS\b|# RECOVERED SUPPLEMENT\b|## Recovered Supplemental Data\b|## SUPPLEMENTARY MATERIAL \(recovered)"
)
BOUNDARY = re.compile(
    r"(?im)^\s*(?:#{1,6}\s*)?(?:references|bibliography|cited by|articles citing this|similar articles|related articles|recommended articles|article preview|FIGURE CAPTIONS|TABLE CAPTIONS|SUPPLEMENT DESCRIPTIONS)\s*$"
)
SECTION = re.compile(
    r"(?im)^\s*(?:#{1,6}\s*)?(?:\d[.\d]*\.?\s+)?(materials? and methods?|patients? and methods?|methods?|results?|findings|discussion|conclusions?|case (?:report|presentation|description|history)|clinical (?:presentation|evaluation|report|findings)|family (?:history|studies)|study population)(?:\s+and\s+\w+)?\s*$"
)
ABSTRACT = re.compile(r"(?im)^(?:#{1,4}\s*)?abstract\s*$")
WALL = re.compile(
    r"(?im)^(?:#{1,4}\s*)?(?:access this article|buy now|sign in|article preview|sign in to access|purchase this article|preview of subscription content)\s*$"
)
PLACEHOLDER = {
    "24581105",
    "28491547",
    "31899541",
    "30036649",
    "25616976",
    "34393635",
    "28491738",
    "24227891",
    "23840796",
    "30116708",
    "23193492",
    "21138517",
    "21908450",
    "29672598",
    "30371189",
    "16627448",
    "27868350",
    "25835811",
}
OTHER = {
    "25051102": "publisher_form_or_page",
    "25087618": "publisher_form_or_page",
    "23995044": "publisher_form_or_page",
    "28720088": "article_copy_only",
    "33686871": "article_copy_only",
    "15973763": "article_copy_only",
    "29497013": "article_copy_and_publisher_page",
    "27256466": "article_copy_and_publisher_page",
    "28018021": "article_copy_only",
    "12205113": "article_copy_only",
    "23714088": "article_copy_only",
    "23684427": "figure_labels_or_captions",
    "19216760": "figure_labels_or_captions",
    "32164657": "figure_labels_or_captions",
}
# These fold sections were inspected for article-specific, readable supplemental material.
READABLE = set(
    "27566755 29622001 33141630 33315912 30403697 34597909 24815523 23571586 26066609 30878014 32145446 30170673 33664273 19841300 34730774 25844899 33500567 35245853 20541041 28104484 23085483 24973560 29688407 34130155 32893267 27756708 34110090 26164358 28404607 24978818 25041964".split()
)
PIPE_ROW = re.compile(r"(?m)^[ \t]{0,3}\|[^\n]+\|[ \t]*$")
PIPE_BLOCK = re.compile(r"(?m)(?:^[ \t]{0,3}\|[^\n]+\|[ \t]*(?:\n|\Z)){2,}")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_csv(path, rows):
    with path.open("w") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, payload):
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def tables(text):
    """Contiguous Markdown pipe rows with >=2 occupied cells on >=2 lines."""
    count = 0
    for block in PIPE_BLOCK.finditer(text):
        rows = block[0].splitlines()
        usable = sum(
            sum(bool(re.search(r"\w", v)) for v in row.strip().strip("|").split("|"))
            >= 2
            for row in rows
        )
        count += usable >= 2
    return count


def captions(text, section):
    start = re.search("(?im)^## " + section + r"\s*$", text)
    if not start:
        return 0
    rest = text[start.end() :]
    following = re.search(r"(?m)^#{1,2}\s+|^<!-- GVF_FOLDED", rest)
    return len(
        re.findall(
            r"(?m)^### [^#\n]+", rest[: following.start()] if following else rest
        )
    )


def file_kind(path):
    """Identify common source assets by bytes. Check zip central directory without extracting members."""
    try:
        with path.open("rb") as stream:
            start = stream.read(1024)
        if not start:
            return "empty"
        if start.startswith(
            (
                b"\xff\xd8\xff",
                b"\x89PNG\r\n\x1a\n",
                b"GIF87a",
                b"GIF89a",
                b"II*\0",
                b"MM\0*",
            )
        ) or (start.startswith(b"RIFF") and start[8:12] == b"WEBP"):
            return "image"
        if (
            start.lstrip().lower().startswith((b"<html", b"<!doctype html"))
            or b"<html" in start.lower()
        ):
            return "html"
        if b"%PDF-" in start[:200]:
            return "pdf"
        if start.startswith(b"PK"):
            with zipfile.ZipFile(path) as arc:
                if not any(
                    not item.is_dir() and item.file_size for item in arc.infolist()
                ):
                    return "empty_zip"
                return (
                    "office"
                    if path.suffix.lower() in {".xlsx", ".pptx", ".docx"}
                    else "archive"
                )
        if start.startswith(b"\xd0\xcf\x11\xe0"):
            return "office"
        return "other"
    except (OSError, zipfile.BadZipFile):
        return "unreadable"


def local_files(folder):
    return [
        p
        for p in folder.rglob("*")
        if p.is_file()
        and not any(
            s.startswith(".") or s == "__MACOSX" for s in p.relative_to(folder).parts
        )
    ]


def panels():
    entries = (
        json.loads((HERE / "previous100.json").read_text())["papers"]
        + json.loads((HERE / "third50.json").read_text())["papers"]
    )
    rows = []
    for paper in entries:
        path = Path(paper["source"])
        pmid = paper["pmid"]
        assert sha(path) == paper["source_sha256"], path
        text = path.read_text()
        marker = FOLD.search(text)
        supp_status = "no_marked_fold"
        if marker:
            if pmid in READABLE:
                supp_status = "readable_study_supplement"
            elif pmid in PLACEHOLDER:
                supp_status = "placeholder_or_invalid"
            else:
                supp_status = OTHER[pmid]
        else:
            assert pmid not in READABLE | PLACEHOLDER | set(OTHER), pmid
        base = text[: marker.start()] if marker else text
        figs = collections.Counter(
            file_kind(p) for p in local_files(path.parent / (pmid + "_figures"))
        )
        files = local_files(path.parent / (pmid + "_supplements"))
        suppl = collections.Counter(file_kind(p) for p in files)
        zipped = collections.Counter()
        for item in files:
            if file_kind(item) != "archive":
                continue
            with zipfile.ZipFile(item) as archive:
                for member in archive.infolist():
                    if (
                        member.is_dir()
                        or not member.file_size
                        or "__MACOSX/" in member.filename
                    ):
                        continue
                    suffix = Path(member.filename).suffix.lower()
                    if suffix in {
                        ".jpg",
                        ".jpeg",
                        ".png",
                        ".tif",
                        ".tiff",
                        ".svg",
                        ".emf",
                        ".gif",
                    }:
                        zipped["image"] += 1
                    if suffix in {
                        ".pdf",
                        ".xls",
                        ".xlsx",
                        ".doc",
                        ".docx",
                        ".ppt",
                        ".pptx",
                        ".csv",
                        ".tsv",
                    }:
                        zipped["document"] += 1
        rows.append(
            dict(
                panel=paper["panel"],
                gene=paper["gene"],
                pmid=pmid,
                source=paper["source"],
                source_sha256=paper["source_sha256"],
                source_bytes=path.stat().st_size,
                fold_status=supp_status,
                fold_start_line=1 + text[: marker.start()].count("\n")
                if marker
                else "",
                body_pipe_table_blocks=tables(base),
                packet_pipe_table_blocks=tables(text),
                figure_captions=captions(base, "FIGURE CAPTIONS"),
                table_captions=captions(base, "TABLE CAPTIONS"),
                supplement_descriptions=captions(base, "SUPPLEMENT DESCRIPTIONS"),
                figure_directory_image_files=figs["image"],
                supplement_directory_files=sum(suppl.values()),
                supplement_image_files=suppl["image"],
                supplement_document_files=suppl["pdf"] + suppl["office"],
                supplement_nonempty_archives=suppl["archive"],
                supplement_empty_archives_or_files=suppl["empty_zip"] + suppl["empty"],
                supplement_html_or_other_files=suppl["html"]
                + suppl["other"]
                + suppl["unreadable"],
                archived_image_members_by_name=zipped["image"],
                archived_document_members_by_name=zipped["document"],
            )
        )
    assert len(rows) == 150 and len({r["pmid"] for r in rows}) == 150
    write_csv(HERE / "source_panels.csv", rows)
    summary = {}
    for panel in ("first", "second", "third"):
        part = [r for r in rows if r["panel"] == panel]
        keys = list(part[0])[list(part[0]).index("body_pipe_table_blocks") :]
        summary[panel] = {
            "papers": len(part),
            "source_bytes": sum(r["source_bytes"] for r in part),
            "fold_status": dict(collections.Counter(r["fold_status"] for r in part)),
            "papers_with": {key: sum(r[key] > 0 for r in part) for key in keys},
            "asset_or_block_totals": {key: sum(r[key] for r in part) for key in keys},
        }
    write_json(HERE / "source_panel_summary.json", summary)


def body_screen(path):
    if not path.is_file():
        return "missing"
    with path.open("rb") as stream:
        head = stream.read(2_000_000).decode("utf8", "replace")
    if len(head.strip()) < 300:
        return "empty_or_short"
    if any(
        x in head[:4096].lower()
        for x in ("# abstract-only fallback", "contains only the pubmed abstract")
    ):
        return "abstract_fallback"
    fold = FOLD.search(head)
    main = head[: fold.start()] if fold else head
    stop = BOUNDARY.search(main)
    if stop:
        main = main[: stop.start()]
    if WALL.search(main[:6000]):
        return "review_access"
    # Ignore IMRAD labels embedded in a short abstract. Require substantive body after
    # its first heading plus multiple structural cues, or a long standalone case report.
    matches = list(SECTION.finditer(main))
    if not matches:
        return "review_unstructured"
    first = matches[0].start()
    if (
        ABSTRACT.search(main[:first])
        and first < 1000
        and len(main[:first].split()) < 130
    ):
        after = [m for m in matches if m.start() > 1700]
        if not after:
            return "review_abstract_or_short"
        first = after[0].start()
    if len(main[first:].split()) < 240:
        return "review_abstract_or_short"
    classes = {m[1].lower() for m in matches if m.start() >= first}
    if len(classes) >= 2 or (
        any(x.startswith("case ") for x in classes) and len(main[first:].split()) >= 320
    ):
        return "structured_body_candidate"
    return "review_unstructured"


def inventory(queue_path):
    index = {
        (r["gene"], r["pmid"]): r
        for r in csv.DictReader((CORPUS / "INDEX.csv").open())
        if r["gene"] in GENES
    }
    folders = {
        (g, p.name)
        for g in GENES
        for p in (CORPUS / g).iterdir()
        if p.is_dir() and p.name.isdigit()
    }
    verified = {}
    for name in ("previous100.json", "third50.json"):
        for r in json.loads((HERE / name).read_text())["papers"]:
            verified[r["gene"], r["pmid"]] = (Path(r["source"]), r["source_sha256"])
    rows = []
    for gene, pmid in sorted(set(index) | folders):
        current = index.get((gene, pmid), {})
        base = CORPUS / gene / pmid
        full = base / (pmid + "_FULL_CONTEXT.md")
        chosen = full
        state = body_screen(full)
        if state != "structured_body_candidate":
            for suffix in ("_CLEANED.md", "_DATA_ZONES.md"):
                sibling = base / (pmid + suffix)
                if body_screen(sibling) == "structured_body_candidate":
                    chosen = sibling
                    state = "structured_body_candidate"
                    break
        verified_source = verified.get((gene, pmid))
        verified_here = False
        if (
            verified_source
            and verified_source[0].is_file()
            and sha(verified_source[0]) == verified_source[1]
        ):
            chosen = verified_source[0]
            verified_here = True
        hexhash = sha(chosen) if chosen.is_file() else ""
        rows.append(
            dict(
                gene=gene,
                pmid=pmid,
                source=str(chosen),
                sha256=hexhash,
                source_bytes=chosen.stat().st_size if hexhash else 0,
                screen=state,
                panel_body_verified=verified_here,
                index_status=current.get("full_text_status", "unindexed"),
                index_source_sha_matches=(
                    (hexhash if chosen == full else sha(full) if full.is_file() else "")
                    == current["source_sha256"]
                )
                if current
                else "",
            )
        )
    selected = [
        r
        for r in rows
        if r["screen"] == "structured_body_candidate" or r["panel_body_verified"]
    ]
    queue_path.parent.mkdir(parents=True, exist_ok=True)
    with queue_path.open("w") as out:
        for r in selected:
            out.write(
                json.dumps(
                    {
                        k: r[k]
                        for k in ("gene", "pmid", "source", "sha256", "source_bytes")
                    },
                    sort_keys=True,
                )
                + "\n"
            )
    write_csv(queue_path.with_suffix(".audit.csv"), rows)

    def stats(part):
        return dict(
            jobs=len(part),
            pmids=len({r["pmid"] for r in part}),
            source_bytes=sum(r["source_bytes"] for r in part),
            sibling_selected=sum(
                not r["source"].endswith("_FULL_CONTEXT.md") for r in part
            ),
            over_1MB=sum(r["source_bytes"] > 1_000_000 for r in part),
            over_4MB=sum(r["source_bytes"] > 4_000_000 for r in part),
            largest_source_bytes=max((r["source_bytes"] for r in part), default=0),
        )

    status = collections.Counter(r["index_status"] for r in rows)
    summary = dict(
        index_sha256=sha(CORPUS / "INDEX.csv"),
        indexed_jobs=len(index),
        indexed_unique_pmids=len({k[1] for k in index}),
        local_numeric_directories=len(folders),
        unindexed_local_jobs=len(folders - set(index)),
        indexed_without_directory=len(set(index) - folders),
        local_full_context_files=sum(
            (CORPUS / g / p / (p + "_FULL_CONTEXT.md")).is_file() for g, p in folders
        ),
        index_status=dict(status),
        index_digest_mismatches=sum(
            r["index_source_sha_matches"] is False for r in rows
        ),
        body_screen=dict(collections.Counter(r["screen"] for r in rows)),
        queue=stats(selected),
        separately_verified_sources=sum(r["panel_body_verified"] for r in selected),
        verified_sources_added_to_queue=sum(
            r["panel_body_verified"] and r["screen"] != "structured_body_candidate"
            for r in selected
        ),
        queue_by_gene={
            gene: stats([r for r in selected if r["gene"] == gene]) for gene in GENES
        },
        queue_by_index_class=dict(
            collections.Counter(r["index_status"] for r in selected)
        ),
        queue_sha256=sha(queue_path),
        audit_sha256=sha(queue_path.with_suffix(".audit.csv")),
    )
    write_json(HERE / "corpus_queue_summary.json", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--queue",
        type=Path,
        help="Also screen local corpus and write source-only JSONL and sibling audit CSV here.",
    )
    args = parser.parse_args()
    panels()
    if args.queue:
        inventory(args.queue)
