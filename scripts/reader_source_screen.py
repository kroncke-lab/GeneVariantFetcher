"""Screen local reader packets without fetching articles or modifying releases.

Run from the checkout with --dispositions, --remaining and a new --out
directory. A pass means only that this screen found no requested warning.
It does not clear existing exclusions, assert eligibility or authorize a call.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from harvesting.content_validation import (
    has_substantive_supplement_content,
    validate_content_quality,
)
from pipeline.whole_paper_jobs import (
    SCREEN_BYTES,
    SENT_STATUSES,
    body_screen,
    is_non_article_packet,
    live_status,
)

_FOLD = re.compile(
    r"(?im)^[ \t]*(?:<!-- GVF_FOLDED_SUPPLEMENTS_BEGIN -->"
    r"|#{1,6}\s*(?:supplemental file|folded supplements|recovered supplement"
    r"|supplementary material \(recovered))"
)
_END_PROSE = re.compile(
    r"(?im)^[ \t]*(?:#{1,6}[ \t]*)?(?:references|bibliography|cited by|"
    r"figure captions|table captions|tables|supplement descriptions)[ \t]*$"
)
_CITE = re.compile(r"(?i)\btables?\s*(?P<supp>[se]\s*)?\d+[a-z]?\b")
_BEFORE = re.compile(
    r"(?i)\b(?:supp(?:l(?:ement(?:al|ary)?)?)?\.?|online|supporting|"
    r"appendix|additional|extended data|web)(?:\s+(?:material|data|online))?[\s,.:]*$"
)
_AFTER = re.compile(
    r"(?i)^[\s,]*(?:(?:of|in|from)\s+(?:the\s+)?)?"
    r"(?:supplement(?:ary|al)?|online appendix|appendix|supporting information)\b"
)
_TAB_SECTION = re.compile(
    r"(?im)^[ \t]*(?:#{1,6}[ \t]*)?tables?[ \t]*(?:\d+[a-z]?\b|$)"
    r"(?![ \t]+(?:shows?|presents?|describes?|gives?|provides?|lists?|"
    r"summari[sz]es?|demonstrates?|contains?|displays?)\b)"
)
_ARTICLE = re.compile(
    r"(?im)^[ \t]*(?:#{1,6}[ \t]*)?(?:discussion|case report|case presentation|"
    r"materials and methods|introduction)[ \t]*$"
)
_CONSENT = re.compile(
    r"(?i)\buse precise geolocation data\.\s*actively scan device characteristics"
)
_ENDNOTE = re.compile(
    r"(?i)\(compatible with EndNote,\s*Reference Manager,\s*ProCite,\s*RefWorks\)"
)
_STRUCTURED_SUMMARY = re.compile(
    r"(?im)^[ \t]*(?:background|methods(?:\s+and\s+results)?|results|conclusions?)\s*:"
)
_ISSUES = (
    ("KCNH2", "17905336"),
    ("KCNQ1", "32470535"),
    ("KCNQ1", "21131640"),
    ("SCN5A", "28781330"),
    ("SCN5A", "12835534"),
)


def _rows(text: str) -> int:
    """Count lines in table-like runs, including headers but excluding rules."""
    total = run = 0
    previous = ""
    for line in text.splitlines():
        clean = line.strip().strip("|")
        kind = "\t" if "\t" in clean else "|"
        if kind not in clean or kind != previous:
            if run >= 2:
                total += run
            run = 0
        previous = kind
        if kind not in clean or not clean.strip(" \t|:-"):
            continue
        if sum(bool(cell.strip()) for cell in clean.split(kind)) >= 2:
            run += 1
    if run >= 2:
        total += run
    return total + len(re.findall(r"(?i)<tr\b[^>]*>\s*<t[hd]\b", text))


def table_row_count(text: str) -> int:
    """Lines in pipe, tab or ``<tr>`` table runs: the count ``screen_packet`` uses."""
    return _rows(text)


def _references(prose: str) -> tuple[int, int]:
    primary = supplement = 0
    for match in _CITE.finditer(prose):
        before = prose[max(0, match.start() - 56) : match.start()]
        after = prose[match.end() : match.end() + 56]
        if match["supp"] or _BEFORE.search(before) or _AFTER.match(after):
            supplement += 1
        else:
            primary += 1
    return primary, supplement


def _access_reason(prose: str) -> str:
    # Explicit paywall calls after a structured abstract override its embedded
    # Results/Methods labels. A login widget by itself is common on open papers.
    low = " ".join(prose.lower().split())
    if (
        "get full text access" in low
        and "log in, subscribe or purchase for full access" in low
        and not _ARTICLE.search(prose)
        and len(prose) < 12_000
    ):
        return "login_abstract"
    consent = _CONSENT.search(prose)
    if (
        consent
        and "list of partners (vendors)" in low
        and consent.start() < min(3000, len(prose) // 2)
        and not _ARTICLE.search(prose)
    ):
        return "consent_dominated"
    exporter = _ENDNOTE.search(prose)
    if exporter:
        tail = prose[exporter.end() :]
        if (
            len(tail) < 3500
            and len(_STRUCTURED_SUMMARY.findall(tail)) >= 2
            and not _ARTICLE.search(prose)
        ):
            return "export_abstract"
    return ""


def _binary(text: str) -> bool:
    # Ordinary Japanese and other printable Unicode scripts are valid text.
    sample = text[:1000]
    bad = sum((ord(c) < 32 and c not in "\n\r\t") or c == "\ufffd" for c in sample)
    return (
        sample.lstrip("\ufeff \t\r\n").startswith("%PDF")
        or "\0" in sample
        or bad > len(sample) * 0.1
    )


def folded_supplement_text(text: str) -> str:
    """The folded or recovered supplement block of a packet, ``""`` without one.

    A recovered PDF text layer aligns its columns with spaces, so the block can
    hold a whole variant table and still count zero ``folded_table_rows``.
    Callers that must not lose the block measure this text, not the rows.
    """
    parts = _FOLD.split(text, maxsplit=1)
    return parts[1] if len(parts) > 1 else ""


def screen_packet(text: str) -> dict:
    """Classify Markdown and expose structural evidence independently of metadata."""
    parts = _FOLD.split(text, maxsplit=1)
    main = parts[0]
    folded = parts[1] if len(parts) > 1 else ""
    prose = _END_PROSE.split(main, maxsplit=1)[0]
    refs, supplemental = _references(prose)
    rows, folded_rows = _rows(main), _rows(folded)
    evidence = dict(
        main_table_refs=refs,
        supplement_table_refs=supplemental,
        main_table_rows=rows,
        folded_table_rows=folded_rows,
        main_table_heading=any(
            not _AFTER.match(main[m.end() : m.end() + 56])
            for m in _TAB_SECTION.finditer(main)
        ),
    )

    raw = text.encode("utf-8")
    head = raw[:SCREEN_BYTES].decode("utf-8", "replace")
    legacy = body_screen(head)
    denied = is_non_article_packet(legacy, head, len(raw))
    access = _access_reason(prose)
    has_fold = has_substantive_supplement_content(text) or folded_rows >= 2
    hold, review = [], []
    if _binary(text):
        hold.append("binary_or_corrupt")
    elif not text.strip():
        hold.append("empty")
    elif access:
        (review if has_fold or rows else hold).append(access)
    elif legacy in {"abstract_fallback", "database_navigation", "publisher_login"}:
        (review if has_fold else hold).append(legacy)
    elif denied:
        # A short report or a long paper with unusual headings may be real.
        # Keep its existing acquisition flag without asserting an access failure.
        review.append(legacy)
    elif has_fold and legacy not in {"structured_body", "unstructured"}:
        review.append("check_main_body")
    if "\0" in text[1000:] and not hold:
        review.append("embedded_null")
    if (refs or evidence["main_table_heading"]) and not rows:
        review.append(
            "table_heading_without_rows"
            if evidence["main_table_heading"]
            else "table_reference_without_rows"
        )
    if access and has_fold:
        review.append("folded_evidence")
    return dict(
        action="hold" if hold else ("review" if review else "pass"),
        reason="|".join(hold + review),
        **evidence,
    )


def _hash(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _key(row):
    return row["gene"], str(row["pmid"])


def _inspect(row: dict, index: dict) -> dict:
    from harvesting.orchestrator import full_context_needs_retry

    gene, pmid = _key(row)
    path = Path(row["source"])
    expected = row["source_sha256"]
    record = dict(
        gene=gene,
        pmid=pmid,
        reference_rows=int(row["reference_rows"]),
        disposition=row["disposition"],
        previous_flags=row["old_or_current_flags"],
        source=str(path),
        source_sha256=expected,
    )
    if not path.is_file():
        if expected:
            raise ValueError(f"Bound source is missing: {path}")
        return dict(record, action="hold", reason="missing", legacy_retry=True)
    data = path.read_bytes()
    observed = _hash(data)
    if expected and observed != expected:
        raise ValueError(f"Source digest changed: {path}")
    text = data.decode("utf-8", "replace")
    report = screen_packet(text)
    if not expected:
        report.update(action="hold", reason="unbound_source")
    if "\ufffd" in text:
        try:
            data.decode("utf-8")
        except UnicodeDecodeError:
            report.update(action="hold", reason="invalid_utf8")

    # Report the older checks separately. Browser admission, initial content
    # validation, stored corpus status and the reader's body check differ.
    entry = index.get(gene, {}).get(pmid, {})
    is_canonical = path == Path("corpus") / gene / pmid / f"{pmid}_FULL_CONTEXT.md"
    builder_admits = ""
    head = data[:SCREEN_BYTES].decode("utf-8", "replace")
    legacy = body_screen(head)
    if is_canonical and entry:
        status = (
            entry["full_text_status"]
            if entry["source_sha256"] == observed
            else live_status(path)
        )
        builder_admits = status in SENT_STATUSES and not is_non_article_packet(
            legacy, head, len(data)
        )
    meta = path.with_name(f"{pmid}_artifacts.json")
    raw_meta = meta.read_bytes() if meta.is_file() else b""
    metadata = json.loads(raw_meta) if raw_meta else {}
    origin = (metadata.get("main_text") or {}).get("source") or metadata.get("source")
    ok, why = validate_content_quality(text)
    record.update(
        **report,
        packet_bytes=len(data),
        observed_sha256=observed,
        artifact_source=origin or "unknown",
        artifact_sha256=_hash(raw_meta) if raw_meta else "",
        legacy_content_ok=ok,
        legacy_content_reason=why,
        legacy_retry=full_context_needs_retry(path, path.parent),
        legacy_body_screen=legacy,
        builder_admits=builder_admits,
        literal_table_gap=bool(
            re.search(r"(?i)\btable\s*\d", text)
            and "## TABLES" not in text
            and not re.search(r"(?m)^\|.*\|", text)
        ),
    )
    return record


def _size(rows: list[dict]) -> dict:
    return {
        "jobs": len(rows),
        "pmids": len({r["pmid"] for r in rows}),
        "reference_rows": sum(r["reference_rows"] for r in rows),
    }


def _summary(rows: list[dict]) -> dict:
    def has(r, reason):
        return reason in r["reason"].split("|")

    api = [r for r in rows if r.get("artifact_source") == "elsevier-api"]
    gaps = [r for r in rows if has(r, "table_reference_without_rows")]
    return dict(
        all=_size(rows),
        by_action={
            key: _size([r for r in rows if r["action"] == key])
            for key in ("pass", "review", "hold")
        },
        warning_counts=dict(
            Counter(k for r in rows for k in r["reason"].split("|") if k)
        ),
        prose_references_without_rows=_size(gaps),
        headings_without_rows=_size(
            [r for r in rows if has(r, "table_heading_without_rows")]
        ),
        elsevier_api=_size(api),
        elsevier_literal_table_gap=_size([r for r in api if r["literal_table_gap"]]),
        elsevier_prose_references_without_rows=_size(
            [r for r in gaps if r["artifact_source"] == "elsevier-api"]
        ),
        elsevier_prose_gap_with_folded_rows=_size(
            [
                r
                for r in gaps
                if r["artifact_source"] == "elsevier-api" and r["folded_table_rows"]
            ]
        ),
    )


def _write(path: Path, rows: list[dict]):
    with path.open("x", newline="", encoding="utf-8") as stream:
        cols = list(dict.fromkeys(k for r in rows for k in r))
        writer = csv.DictWriter(stream, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)


def audit(dispositions: Path, remaining: Path, out: Path):
    """Match frozen packet identities before screening. Write only to a new directory."""
    from harvesting.browser_html.content_quality import validate_article_content

    index_path = Path("corpus/INDEX.json")
    with dispositions.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    by_key = {_key(r): r for r in rows}
    if len(by_key) != len(rows):
        raise ValueError("Duplicate disposition")
    jobs = [json.loads(line) for line in remaining.read_text().splitlines()]
    if len({_key(j) for j in jobs}) != len(jobs):
        raise ValueError("Duplicate manifest job")
    pending = []
    for job in jobs:
        r = by_key[_key(job)]
        if (
            r["disposition"] != "unread"
            or r["source"] != job["source"]
            or not job["source_sha256"]
            or r["source_sha256"] != job["source_sha256"]
        ):
            raise ValueError(f"Manifest mismatch: {_key(job)}")
        pending.append(r)
    index = json.loads(index_path.read_bytes())["genes"]
    groups = {
        "source_review": [r for r in rows if r["disposition"] == "source_review"],
        "remaining410": pending,
    }
    data = {k: [_inspect(r, index) for r in group] for k, group in groups.items()}
    checks = []
    for gene, pmid in (*_ISSUES, ("SCN5A", "17905336")):
        if (gene, pmid) not in by_key:
            continue
        source = Path("corpus") / gene / pmid / f"{pmid}_FULL_CONTEXT.md"
        supplied = by_key[gene, pmid]
        raw = {
            **supplied,
            "source": str(source),
            "source_sha256": _hash(source.read_bytes()),
        }
        for label, row in [("corpus", raw), ("released", supplied)]:
            if label == "released" and source == Path(row["source"]):
                continue
            check = _inspect(row, index)
            ok, reason = validate_article_content(Path(row["source"]).read_text())
            checks.append(
                dict(
                    packet=label,
                    **check,
                    browser_ok=ok,
                    browser_reason=reason,
                )
            )
    summary = {k: _summary(table) for k, table in data.items()}
    summary["inputs"] = {
        str(p): _hash(p.read_bytes())
        for p in [dispositions, remaining, index_path, Path(__file__)]
    }
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    for name, records in data.items():
        _write(out / f"{name}.csv", records)
    _write(out / "checks.csv", checks)
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dispositions", type=Path, required=True)
    parser.add_argument("--remaining", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not Path("corpus").is_dir():
        parser.error("Run from the repository root with the local corpus mounted")
    print(json.dumps(audit(args.dispositions, args.remaining, args.out), indent=2))


if __name__ == "__main__":
    main()
