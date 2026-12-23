"""Build a run's offline manual article queue and issue one volunteer batch."""

from __future__ import annotations

import csv
import json
import math
import os
import re
import shlex
import stat
import tempfile
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlsplit
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile

from openpyxl import Workbook, load_workbook
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.utils.exceptions import InvalidFileException
from openpyxl.worksheet.datavalidation import DataValidation

from harvesting.doi_resolver import encode_doi_for_url
from harvesting.content_validation import FOLDED_SUPPLEMENT_MARKERS
from harvesting.manual_downloads import (
    validate_manual_article_text,
    validated_manual_doi,
)
from harvesting.orchestrator import _doi_from_text
from utils.local_storage import recorded_storage_path
from utils.paper_scope import metadata_paper_scope_exclusion_reason
from utils.pmid_utils import is_valid_pmid

MANUAL_QUEUE_CSV = Path("source_qc") / "manual_downloads.csv"
FIELDS = (
    "PMID",
    "Title",
    "Reason",
    "DOI",
    "URL",
    "PubMed_URL",
    "Save_As",
    "Status",
    "Access_Route",
    "Next_Step",
)
_ACCESS_ROUTES = {
    "library": {"Library access"},
    "browser": {"Browser verification", "Request denied"},
}
_BATCH_SUBJECT = "GVF manual download access: "

BATCH_COLUMNS = (
    "PMID",
    "Paper and access instructions",
    "Article",
    "PubMed",
    "Save PDF as",
    "Outcome",
    "Notes",
    "Minutes",
    "DOI",
)


@contextmanager
def queue_lock(csv_path: Path):
    """Serialize a short read/replace of a CSV, including across process restarts."""
    # Lock a stable sibling: replacing the CSV itself would release inode-based locking.
    with csv_path.with_name(f".{csv_path.name}.lock").open("a+b") as lock:
        if os.name == "nt":  # msvcrt locks a byte range from the file position
            import msvcrt

            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl

            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            if os.name == "nt":
                lock.seek(0)
                msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


def safe_article_url(value: object) -> str:
    url = str(value or "").strip()
    if not url or any(c.isspace() or ord(c) < 32 for c in url) or "\\" in url:
        return ""
    try:
        parts = urlsplit(url)
        if (
            parts.scheme in {"http", "https"}
            and parts.hostname
            and parts.username is None
        ):
            return url
    except ValueError:
        pass
    return ""


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def _read_json(path: Path) -> dict:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def has_manual_article_body(path: Path) -> bool:
    """Check the article portion alone; folded supplements can be usable on their own."""
    try:
        with path.open(encoding="utf-8", errors="replace") as handle:
            article = handle.read(64 * 1024)
        for marker in FOLDED_SUPPLEMENT_MARKERS:
            article = article.partition(marker)[0]
        if "No usable article body recovered; supplement-only recovery." in article:
            return False
        validate_manual_article_text(article)
        return True
    except (OSError, ValueError):
        return False


def _recorded_article(run_dir: Path, pmid: str, raw: object) -> bool:
    if not isinstance(raw, str) or not raw.strip():
        return False
    path = recorded_storage_path(raw)
    if path.name == f"{pmid}_DATA_ZONES.md":
        # Scout views contain selected excerpts. Check the underlying article
        # in the same recovered directory when the extraction bound its scout.
        path = path.with_name(f"{pmid}_FULL_CONTEXT.md")
    if path.name in {"FULL_CONTEXT.md", "CLEANED.md"}:
        if path.parent.name != pmid:
            return False
    elif path.name not in {f"{pmid}_FULL_CONTEXT.md", f"{pmid}_CLEANED.md"}:
        return False
    return any(
        has_manual_article_body(p) for p in dict.fromkeys((run_dir / path, path))
    )


def _article_doi(candidates: tuple[object, ...], abstract_text: object) -> str:
    # Old Wiley SICI identifiers can contain literal angle brackets. A DOI
    # truncated at the first bracket would link to a different, unusable ID.
    citation = str(abstract_text or "").strip().partition("\n\n")[0]
    citation_doi = ""
    if citation.startswith("1. ") and "doi:" in citation.lower():
        labelled = re.search(r"\bdoi:\s*(\S+)", citation, flags=re.I)
        citation_doi = validated_manual_doi(labelled[1]) if labelled else ""
        if not citation_doi:
            citation_doi = _doi_from_text(citation)
    for value in (*candidates, citation_doi):
        if not value:
            continue
        if safe_article_url(value):
            parsed = urlsplit(str(value))
            if parsed.hostname not in {"doi.org", "dx.doi.org"}:
                continue
            value = parsed.path.lstrip("/")
        if doi := validated_manual_doi(value):
            return doi
    return ""


_ACCESS_STEPS = {
    "Browser verification": "Open Article in your browser and follow the publisher’s verification prompt.",
    "Request denied": "Open Article in your browser. If it requests access, use your library’s sign-in.",
    "Library access": "Choose your own library at the publisher sign-in or request the article from your library.",
    "Article lookup": "Check Article or PubMed for the full PDF. Your library can help locate a copy.",
}
_ROUTE_PRIORITY = {
    "Browser verification": 0,
    "Request denied": 0,
    "Library access": 1,
    "Article lookup": 2,
}


def _access_evidence(stage: str, outcome: str, reason: str) -> tuple[str, str] | None:
    """Summarize one failed per-paper attempt without exporting raw diagnostics."""
    code = outcome.strip().lower()
    if code in {"skipped", "pending", "not_attempted", "queued", "supplement_only"}:
        return None
    # Links and query strings in a raw exception are neither clinical metadata
    # nor evidence of the failure type. They may carry credentials.
    detail = re.sub(r"https?://\S+", "", reason.lower())
    if re.search(
        r"\b(captcha|recaptcha|hcaptcha|turnstile)\b|cloudflare.{0,25}challenge|verify (?:that )?you are human|checking your browser|anti[- ]bot|bot protection",
        detail,
    ) or code in {"captcha", "free_but_blocked"}:
        return (
            "Browser verification",
            f"{stage} encountered a browser verification check.",
        )
    if code in {"institutional_access", "truly_paywalled"} or re.search(
        r"\b(subscrib(?:e|er)|subscription|paywalled|entitlement|ezproxy|shibboleth)\b|institutional (?:access|log.?in|sign.?in)|log in.{0,32}(?:access|purchase)|sign in to access|get full access|requires? (?:login|authentication)|purchase (?:this |the )?article",
        detail,
    ):
        return (
            "Library access",
            f"{stage} reported a subscription or institutional sign-in requirement.",
        )
    if code == "captcha_blocked" or re.search(
        r"\b403\b|access denied|request (?:was )?(?:blocked|denied)", detail
    ):
        return (
            "Request denied",
            f"{stage} recorded a publisher refusal; the cause was unspecified.",
        )
    if re.search(
        r"(?:timed?\s*out|timeout|\b429\b|rate limit|no doi|no matching strategy|doi resolution failed|connection (?:error|refused))",
        detail,
    ) or code in {"api_limit", "timeout"}:
        return "Article lookup", f"{stage} could not complete the lookup or download."
    if code in {"paywall", "paywalled", "likely_paywalled"} or detail.strip() in {
        "paywall",
        "paywalled",
    }:
        return "Library access", f"{stage} flagged a possible paywall."
    if code == "success_supplement_only":
        return "Article lookup", f"{stage} recovered supplements only."
    return "Article lookup", f"{stage} did not yield a usable article."


def _report_rows(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    payload = json.loads(path.read_text(encoding="utf-8-sig"))
    if isinstance(payload, dict):
        payload = payload.get("rows", payload.get("results", []))
    if not isinstance(payload, list):
        raise ValueError(f"Expected per-paper results in {path}")
    return [r for r in payload if isinstance(r, dict)]


def _available_corpus_pmids(run_dir: Path, pmids: set[str]) -> set[str]:
    """Verify readable article bytes at canonical gene/PMID locations, including shared papers."""
    from pipeline.steps import _resolve_corpus_dir

    if not pmids or (corpus := _resolve_corpus_dir()) is None:
        return set()
    available = set()

    def check(gene: str, candidates) -> None:
        if not isinstance(gene, str) or not re.fullmatch(
            r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", gene
        ):
            return
        for pmid in candidates:
            directory = corpus / gene / pmid
            if any(
                has_manual_article_body(directory / f"{pmid}_{suffix}.md")
                for suffix in ("FULL_CONTEXT", "CLEANED")
            ):
                available.add(pmid)

    run_gene = (
        _read_json(run_dir / "run_manifest.json").get("gene_symbol")
        or run_dir.parent.name.upper()
    )
    check(run_gene, pmids)
    if available != pmids:
        # The index locates shared papers. Its status/size/path can be stale, so
        # only the actual FULL_CONTEXT or CLEANED in that gene's directory counts.
        holdings = _read_json(corpus / "INDEX.json").get("genes")
        if isinstance(holdings, dict):
            for gene, entries in holdings.items():
                if gene != run_gene and isinstance(entries, dict):
                    check(gene, (pmids - available).intersection(entries))
        else:
            for row in _read_csv(corpus / "INDEX.csv"):
                pmid, gene = row.get("pmid"), row.get("gene")
                if gene != run_gene and pmid in pmids and pmid not in available:
                    check(gene, (pmid,))
    return available


def _queue_rows(run_dir: Path, abstract_only_pmids: list[str]) -> list[dict[str, str]]:
    harvest = run_dir / "pmc_fulltext"
    qc = run_dir / "source_qc"
    # The QC worklist already ranks papers by prospective acquisition priority.
    worklist = {r["pmid"]: r for r in _read_csv(qc / "source_acquisition_worklist.csv")}
    evidence = defaultdict(list)

    def record(pmid, stage, code, reason):
        assessment = _access_evidence(stage, str(code or ""), str(reason or ""))
        if assessment is not None:
            evidence[str(pmid or "").strip()].append(assessment)

    # Older runs may retain only the end-of-run list of verified stubs.
    for item in _read_csv(qc / "not_acquired.csv"):
        record(item.get("pmid"), "The source audit", "", item.get("reason"))

    manifest = _read_json(harvest / "manifest.json")
    for item in manifest.get("entries", []):
        if isinstance(item, dict) and item.get("status") in {
            "CAPTCHA",
            "PAYWALL",
            "FAILED",
            "TIMEOUT",
        }:
            record(
                item.get("pmid"),
                "The bulk download",
                item["status"],
                item.get("error_message"),
            )
    priority = {}
    logged_links = {}
    for log in ("paywalled_missing.csv", "abstract_only_fallback.csv"):
        for row in _read_csv(harvest / log):
            if (row.get("Classification") or "").strip().upper() == "SUPPLEMENT_ONLY":
                continue
            pmid = (row.get("PMID") or "").strip()
            if row.get("URL"):
                logged_links[pmid] = row["URL"]
            try:
                score = float(row.get("Priority_Score") or "")
                if math.isfinite(score):
                    priority[pmid] = score
            except ValueError:
                pass
            record(
                pmid, "The bulk download", row.get("Classification"), row.get("Reason")
            )
    for audit_path in (
        harvest / "paywall_audit.json",
        qc / "paywall_audit.json",
        run_dir / "paywall_audit" / "paywall_audit.json",
    ):
        for item in _report_rows(audit_path):
            record(item.get("pmid"), "The access audit", item.get("classification"), "")
    for browse_log in (
        harvest / "browser_html_log.csv",
        qc / "fetch" / "browser_html_log.csv",
    ):
        for item in _read_csv(browse_log):
            if item.get("outcome") in {
                "error",
                "empty",
                "rejected",
                "failed",
                "paywall_or_stub",
            }:
                record(
                    item.get("pmid"),
                    "The browser download",
                    item["outcome"],
                    item.get("reason"),
                )
    summary_path = qc / "fetch" / "summary.json"
    final_fetch = {
        str(r.get("pmid") or r.get("PMID") or "").strip(): r
        for r in _report_rows(summary_path)
    }
    recovered = set()
    for pmid, result in final_fetch.items():
        outcome = str(result.get("outcome") or "")
        if outcome.startswith("success") and outcome != "success_supplement_only":
            path = (
                result.get("canonical_path")
                or result.get("path")
                or result.get("canonical_full_context_path")
                or str(qc / "fetch" / f"{pmid}_FULL_CONTEXT.md")
            )
            if (
                outcome != "success_via_scholar_pdf"
                or result.get("source_identity_verified") is True
            ) and _recorded_article(run_dir, pmid, path):
                recovered.add(pmid)
            else:
                evidence[pmid] = [
                    (
                        "Article lookup",
                        "Source recovery reported a copy, but a usable article could not be verified locally.",
                    )
                ]
            continue
        if outcome:
            record(
                pmid,
                "Source recovery",
                outcome,
                f"{result.get('reason') or ''} {result.get('notes') or ''}",
            )
    candidates = set(abstract_only_pmids) | set(evidence)
    extraction_files = {
        match[1]: path
        for path in (run_dir / "extractions").glob("*_PMID_*.json")
        if (match := re.search(r"_PMID_([0-9]+)\.json$", path.name))
    }
    candidates.update(
        p.name.removesuffix("_FULL_CONTEXT.md")
        for p in harvest.glob("*_FULL_CONTEXT.md")
    )
    candidates.update(
        pmid
        for pmid, row in worklist.items()
        if row.get("source_status")
        in {
            "abstract_only",
            "paywall_stub",
            "recovered_supplement_only",
        }
    )
    # The recovery stage may leave a rejected HTML shell in its fetch directory.
    # Only its validated source overrides qualify as recovered papers.
    overrides = _read_csv(qc / "fetched_source_override.csv")
    candidates.update(
        r["pmid"]
        for r in overrides
        if r.get("fetch_outcome") == "success_supplement_only"
    )
    recovered.update(
        row["pmid"]
        for row in overrides
        if not summary_path.exists()
        and row.get("fetch_outcome") != "success_supplement_only"
        and (path := row.get("available_context_path"))
        and _recorded_article(run_dir, row["pmid"], path)
    )
    eligible = {p for p in candidates if p.isascii() and is_valid_pmid(p)} - recovered
    ordered = [p for p in worklist if p in eligible]
    ordered.extend(
        sorted(
            eligible.difference(ordered), key=lambda p: (-priority.get(p, 0), int(p))
        )
    )
    rows = []
    for pmid in ordered:
        source = worklist.get(pmid, {})
        if source.get("route") == "paper_scope_excluded":
            continue
        if any(
            has_manual_article_body(harvest / f"{pmid}_{suffix}.md")
            for suffix in ("FULL_CONTEXT", "CLEANED")
        ):
            continue
        extraction = (
            _read_json(extraction_files[pmid]) if pmid in extraction_files else {}
        )
        recorded = extraction.get("extraction_metadata")
        if isinstance(recorded, dict) and (
            metadata_paper_scope_exclusion_reason(recorded)
            or _recorded_article(run_dir, pmid, recorded.get("source_file"))
        ):
            continue
        latest = final_fetch.get(pmid, {})
        artifacts = _read_json(harvest / f"{pmid}_artifacts.json")
        abstract = _read_json(run_dir / "abstract_json" / f"{pmid}.json")
        metadata = abstract.get("metadata")
        metadata = metadata if isinstance(metadata, dict) else {}
        doi = _article_doi(
            (
                latest.get("doi"),
                artifacts.get("doi"),
                source.get("doi"),
                metadata.get("doi"),
                logged_links.get(pmid),
            ),
            abstract.get("abstract"),
        )
        pmcid = (
            str(
                latest.get("pmcid")
                or artifacts.get("pmcid")
                or metadata.get("pmcid")
                or ""
            )
            .strip()
            .upper()
        )
        pubmed = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
        url = pubmed
        if doi:
            url = f"https://doi.org/{encode_doi_for_url(doi)}"
        if re.fullmatch(r"PMC[0-9]+", pmcid):
            url = f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
        # The last specific observation wins. A generic final failure cannot
        # erase an observed challenge or sign-in request from an earlier attempt.
        history = evidence.get(pmid) or [
            ("Article lookup", "The saved run contains no usable main article.")
        ]
        route, reason = next(
            (r for r in reversed(history) if r[0] != "Article lookup"), history[-1]
        )
        rows.append(
            {
                "PMID": pmid,
                "Title": str(metadata.get("title") or artifacts.get("title") or ""),
                "Reason": reason,
                "Access_Route": route,
                "Next_Step": _ACCESS_STEPS[route],
                "DOI": doi,
                "URL": url,
                "PubMed_URL": pubmed,
                "Save_As": f"{pmid}.pdf",
                "Status": "",
            }
        )
    cached = _available_corpus_pmids(run_dir, {row["PMID"] for row in rows})
    return sorted(
        (row for row in rows if row["PMID"] not in cached),
        key=lambda row: _ROUTE_PRIORITY[row["Access_Route"]],
    )


def _save_queue(path: Path, rows: list[dict[str, str]]) -> None:
    """Keep the collector's status and any operator-added columns for pending papers."""
    fields = list(FIELDS)
    if path.exists():
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames or "PMID" not in reader.fieldnames:
                raise ValueError(
                    f"Missing PMID column in {path}. Check the existing queue."
                )
            extra = [k for k in reader.fieldnames if k not in FIELDS]
            fields += extra
            existing = {r["PMID"]: r for r in reader}
        for row in rows:
            prior = existing.get(row["PMID"], {})
            row.update({k: prior.get(k, "") for k in ["Status", *extra]})
        # A converter can publish the body and then fail before it checkpoints the
        # override or finishes scouting. Keep that raw-file checkpoint retryable.
        present = {r["PMID"] for r in rows}
        rows.extend(
            old
            for p, old in existing.items()
            if p not in present
            and (old.get("Status") or "").strip().lower() == "downloaded"
        )
        if fields == reader.fieldnames and rows == list(existing.values()):
            return
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        staging = Path(handle.name)
    try:
        with staging.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        if path.exists():
            staging.chmod(stat.S_IMODE(path.stat().st_mode))
        staging.replace(path)
    finally:
        staging.unlink(missing_ok=True)


def _write_workbook(
    path: Path, run_dir: Path, rows: list[dict[str, str]], *, access: str = "all"
) -> None:
    book = Workbook()
    book.properties.subject = _BATCH_SUBJECT + access
    sheet = book.active
    sheet.title = "Downloads"
    sheet.append([f"Manual article downloads · {run_dir.parent.name} / {run_dir.name}"])
    sheet.append(
        [
            "Open Article or PubMed and check the title. Save the full article PDF with the filename shown."
        ]
    )
    sheet.append(
        [
            "Optional supplements: use <PMID>_S1.pdf, <PMID>_S2.xlsx, etc. Keep each original file extension."
        ]
    )
    sheet.append(
        [
            "Choose Downloaded or Blocked, add any notes, and return this workbook and the files together."
        ]
    )
    for n in range(1, 5):
        sheet.merge_cells(
            start_row=n, end_row=n, start_column=1, end_column=len(BATCH_COLUMNS)
        )
    sheet["A1"].font = Font(name="Calibri", size=15, bold=True, color="204653")
    sheet.append(BATCH_COLUMNS)
    for cell in sheet[5]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="245065")
    for row in rows:
        title = ILLEGAL_CHARACTERS_RE.sub("", row["Title"]) or f"PMID {row['PMID']}"
        guidance = (
            f"{title}\n\n{row['Access_Route']} — {row['Reason']}\n{row['Next_Step']}"
        )
        sheet.append(
            [
                row["PMID"],
                guidance,
                "Open article",
                "PubMed",
                row["Save_As"],
                "Untried",
                None,
                None,
                row["DOI"] or None,
            ]
        )
        index = sheet.max_row
        # Bibliographic titles are untrusted text, including titles beginning '='.
        sheet.cell(index, 2).data_type = "s"
        sheet.cell(index, 2).alignment = Alignment(wrap_text=True, vertical="center")
        for col, field in ((3, "URL"), (4, "PubMed_URL")):
            cell = sheet.cell(index, col)
            cell.hyperlink = row[field]
            cell.style = "Hyperlink"
        for col in (6, 7, 8):
            sheet.cell(index, col).fill = PatternFill("solid", fgColor="FFF1CA")
        sheet.row_dimensions[index].height = min(
            300, 16 * sum(1 + len(line) // 45 for line in guidance.splitlines())
        )
    choices = DataValidation(
        type="list",
        formula1='"Untried,Downloaded,Blocked"',
        allow_blank=True,
        showErrorMessage=True,
    )
    choices.error = "Select Untried, Downloaded, or Blocked."
    sheet.add_data_validation(choices)
    choices.add(f"F6:F{sheet.max_row}")
    sheet.freeze_panes = "C6"
    sheet.auto_filter.ref = f"A5:I{sheet.max_row}"
    for n, width in enumerate((13, 56, 15, 12, 17, 15, 32, 10, 38), 1):
        sheet.column_dimensions[get_column_letter(n)].width = width
    with tempfile.NamedTemporaryFile(
        dir=path.parent, suffix=".xlsx", delete=False
    ) as handle:
        staging = Path(handle.name)
    try:
        book.save(staging)
        # Publish only a complete file; never overwrite a volunteer's edited workbook.
        os.link(staging, path)
    finally:
        staging.unlink(missing_ok=True)
        book.close()


def _read_batch(path: Path) -> tuple[dict[str, str], str]:
    book = None
    try:
        book = load_workbook(path, read_only=True, data_only=False)
        rows = book["Downloads"].values
        header = next(
            (r for r in rows if {"PMID", "Save PDF as", "Outcome"}.issubset(r)), None
        )
        if not header:
            raise ValueError(f"Missing download columns in {path}")
        outcomes = {}
        for row in rows:
            if not any(value is not None for value in row):
                continue
            name = str(row[header.index("Save PDF as")]).strip()
            match = re.fullmatch(r"([0-9]+)\.pdf", name)
            if not match or match[1] in outcomes:
                raise ValueError(
                    f"Expected a unique <PMID>.pdf filename in {path}, found {name!r}"
                )
            if match[1] != str(row[header.index("PMID")]).strip():
                raise ValueError(f"The PMID and filename {name!r} disagree in {path}")
            outcome = str(row[header.index("Outcome")] or "untried").strip().lower()
            if outcome not in {"untried", "downloaded", "blocked"}:
                raise ValueError(f"Unknown outcome {outcome!r} for {name} in {path}")
            outcomes[match[1]] = outcome
        if not outcomes:
            raise ValueError(f"No paper rows in {path}. Check the returned workbook.")
        subject = book.properties.subject or ""
        scope = (
            subject.removeprefix(_BATCH_SUBJECT)
            if subject.startswith(_BATCH_SUBJECT)
            else "all"
        )
        return outcomes, scope
    except (
        BadZipFile,
        InvalidFileException,
        KeyError,
        IndexError,
        ParseError,
        SyntaxError,
        ValueError,
    ) as exc:
        raise ValueError(
            f"Could not read {path}: {exc}. Check the returned workbook."
        ) from exc
    finally:
        if book is not None:
            book.close()


def _outcomes(path: Path) -> dict[str, str]:
    return _read_batch(path)[0]


@dataclass(frozen=True)
class DownloadHandoff:
    queue_csv: Path
    total: int
    workbook: Path | None
    message: str


def prepare_manual_downloads(
    run_dir: Path,
    *,
    batch_size: int = 7,
    abstract_only_pmids: list[str] | None = None,
    retry_blocked: bool = False,
    access: str = "all",
) -> DownloadHandoff:
    """Issue or resume a primary batch, or reassign blocked papers to a second helper."""
    if access != "all" and access not in _ACCESS_ROUTES:
        raise ValueError("Access must be all, library, or browser")
    if batch_size < 1:
        raise ValueError("Batch size must be positive")
    if not run_dir.is_dir():
        raise ValueError(f"Run directory does not exist: {run_dir}")
    if abstract_only_pmids is None:
        from cli.institutional_preflight import audit_source_integrity

        abstract_only_pmids = audit_source_integrity(run_dir).abstract_only_pmids
    path = run_dir / MANUAL_QUEUE_CSV
    path.parent.mkdir(parents=True, exist_ok=True)
    with queue_lock(path):
        rows = _queue_rows(run_dir, abstract_only_pmids)
        _save_queue(path, rows)
        directory = path.with_suffix("")
        retry = [r["PMID"] for r in rows if r["Status"].strip().lower() == "downloaded"]
        details = ""
        if retry:
            command = shlex.join(
                [
                    "python",
                    "-m",
                    "cli.fetch_manager",
                    str(path),
                    "--process-only",
                    "--convert",
                ]
            )
            details = f" Retry processing saved files for PMID {', '.join(retry)} with {command}."
        pending = {
            r["PMID"]: r
            for r in rows
            if r["Status"].strip().lower() not in {"done", "skipped", "downloaded"}
            and (access == "all" or r.get("Access_Route") in _ACCESS_ROUTES[access])
        }
        if not pending:
            return DownloadHandoff(
                path,
                len(rows),
                None,
                (
                    "No articles need to be assigned for download."
                    if access == "all"
                    else f"No pending articles match --access {access}."
                )
                + details,
            )
        batches = sorted(
            (int(m[1]), p)
            for p in directory.glob("batch_*.xlsx")
            if (m := re.fullmatch(r"batch_([0-9]+)\.xlsx", p.name))
        )
        assignments: dict[str, int] = {}
        latest = {}
        active = set()
        waiting_for_files = set()
        open_batches = []
        for _, batch in batches:
            outcomes, batch_access = _read_batch(batch)
            # A reassignment contains only PMIDs already issued in earlier workbooks.
            # Old and new workbooks therefore carry their own assignment history.
            reassignment = all(p in assignments for p in outcomes)
            open_pmids = [
                p
                for p, status in outcomes.items()
                if p in pending and status == "untried"
            ]
            if open_pmids:
                active.update(open_pmids)
                open_batches.append((batch, open_pmids, reassignment, batch_access))
            for p, status in outcomes.items():
                assignments[p] = assignments.get(p, 0) + 1
                latest[p] = status
                if p in pending and status == "downloaded":
                    waiting_for_files.add(p)

        if waiting_for_files:
            filenames = [
                row["Save_As"] for p, row in pending.items() if p in waiting_for_files
            ]
            details += f" Awaiting import of {', '.join(filenames)}."
        continuing = None
        for batch, pmids, reassignment, batch_access in open_batches:
            remaining = [p for p in pmids if p not in waiting_for_files]
            if not remaining:
                continue
            if (
                reassignment == retry_blocked
                and batch_access == access
                and continuing is None
            ):
                continuing = batch, remaining
            elif not retry_blocked or reassignment:
                details += f" Already assigned in {batch}: PMID {', '.join(remaining)}."
        if continuing:
            batch, remaining = continuing
            return DownloadHandoff(
                path,
                len(rows),
                batch,
                f"Continue {batch} for PMID {', '.join(remaining)}.{details}",
            )

        blocked = [
            p
            for p in pending
            if latest.get(p) == "blocked"
            and p not in active
            and p not in waiting_for_files
        ]
        if blocked:
            details += f" {len(blocked)} marked Blocked."
        if retry_blocked:
            # Let every blocked paper reach a second helper before asking a third
            # helper to repeat the same top-ranked papers.
            new = [pending[p] for p in sorted(blocked, key=assignments.__getitem__)]
        else:
            new = [row for p, row in pending.items() if p not in assignments]
        if not new:
            message = (
                "No blocked papers need reassignment."
                if retry_blocked
                else "All matching articles have been assigned."
                if access != "all"
                else "All pending articles have been assigned."
            )
            return DownloadHandoff(path, len(rows), None, message + details)
        directory.mkdir(exist_ok=True)
        number = batches[-1][0] + 1 if batches else 1
        batch = directory / f"batch_{number:03}.xlsx"
        _write_workbook(batch, run_dir, new[:batch_size], access=access)
        action = "Another library helper can retry" if retry_blocked else "Download"
        return DownloadHandoff(
            path,
            len(rows),
            batch,
            f"{action} {min(len(new), batch_size)} article(s) using {batch}.{details}",
        )
