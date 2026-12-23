"""Detect and import operator-selected article and supplement downloads."""

import filecmp
import logging
import os
import re
import shutil
import stat
import tempfile
import unicodedata
import zipfile
from itertools import count
from pathlib import Path
from typing import Literal
from urllib.parse import unquote

from utils.doi import DOI_RE, clean_doi

logger = logging.getLogger(__name__)
_SUPPLEMENT_STEMS = {
    ".pdf": "Supplement",
    ".xlsx": "Supp_Data",
    ".xls": "Supp_Data",
    ".csv": "Supp_Data",
    ".tsv": "Supp_Data",
    ".docx": "Supplement_Doc",
    ".doc": "Supplement_Doc",
    ".txt": "Supplement_Text",
    ".zip": "Supplement_Archive",
    ".rar": "Supplement_Archive",
    ".gz": "Supplement_Archive",
}
ALL_TRACKED_EXTENSIONS = frozenset(_SUPPLEMENT_STEMS)
_FileStamp = tuple[int, int, int]


def _file_stamp(path: Path) -> _FileStamp:
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode):
        raise OSError(f"{path.name} is not a regular file")
    return info.st_ino, info.st_size, info.st_mtime_ns


def get_downloads_snapshot(downloads_dir: Path) -> dict[Path, _FileStamp]:
    """Include completed file types and record replacements at existing paths."""
    snapshot = {}
    for path in downloads_dir.iterdir():
        if (
            path.name.startswith(".")
            or path.suffix.lower() not in ALL_TRACKED_EXTENSIONS
        ):
            continue
        try:
            snapshot[path] = _file_stamp(path)
        except OSError:
            # The browser may rename or remove a temporary file during the scan.
            continue
    return snapshot


def identify_new_files(before: dict, after: dict) -> list[Path]:
    return sorted(
        (path for path, stamp in after.items() if before.get(path) != stamp),
        key=lambda path: (after[path][2], path.name),
    )


def generate_new_filename(pmid: str, original_file: Path, file_index: int = 0) -> str:
    suffix = original_file.suffix.lower()
    if suffix == ".pdf" and file_index == 0:
        return f"{pmid}_Main_Text.pdf"
    stem = _SUPPLEMENT_STEMS.get(suffix, "file")
    number = f"_{file_index}" if file_index or stem == "file" else ""
    return f"{pmid}_{stem}{number}{suffix}"


def _title_key(value: str) -> str:
    # PDF title layout varies in whitespace, ligatures, punctuation and accents.
    return "".join(
        c for c in unicodedata.normalize("NFKD", value).casefold() if c.isalnum()
    )


# Browser markup uses angle brackets as boundaries; in printed and queued
# Wiley SICI DOIs the balanced bracket pair is part of the identifier.
_DOI_PART = r"""[^\s\x00-\x1f\x7f-\x9f"'<>]+"""
_MANUAL_DOI_TOKEN = re.compile(
    rf"10\.\d{{4,9}}/{_DOI_PART}(?:<{_DOI_PART}>{_DOI_PART})?", re.I
)
_SICI_PREFIX = re.compile(
    r"10\.(?:\d{4,9}/\(SICI\)|1002/\d{4}-\d{3}[0-9X]\(\d{4,8}\)\d+:)", re.I
)


def validated_manual_doi(value: object) -> str:
    """Validate an entire DOI field, including the article component of a SICI."""
    raw = re.sub(r"^doi\s*:\s*", "", str(value or "").strip(), flags=re.I)
    doi = clean_doi(raw).rstrip("⟩〉»”’")
    if not doi.isprintable() or any(char in doi for char in "?#\\"):
        return ""
    if _SICI_PREFIX.match(doi):
        return doi if "<" in doi and _MANUAL_DOI_TOKEN.fullmatch(doi) else ""
    return doi if DOI_RE.fullmatch(doi) else ""


def _check_main_identity(pages: list[str], title: str, doi: str) -> None:
    from harvesting.repository_pdf_fallback import is_repository_cover_page

    # HAL and university repositories may prepend citation and rights sheets.
    # Only the attached article can confirm the queued identity.
    first = next(
        (
            page
            for page in pages[:4]
            if page.strip() and not is_repository_cover_page(page)
        ),
        "",
    )
    article_page = re.split(
        r"(?im)^\s*(?:references|bibliography)\s*[:.]?\s*$", first, maxsplit=1
    )[0]
    if not article_page.strip():
        raise ValueError(
            "could not identify an article page after repository covers or references"
        )
    header = re.split(
        r"(?im)^\s*(?:abstract|introduction|methods)\s*(?:[.:]\s*|$)",
        article_page,
        maxsplit=1,
    )[0][:4000]
    expected_doi = validated_manual_doi(doi).casefold()

    # Repository PDFs can wrap DOI tokens in typographic angle brackets.
    def printed_dois(text: str) -> set[str]:
        return {
            identifier.casefold()
            for m in _MANUAL_DOI_TOKEN.finditer(unquote(text))
            if (identifier := validated_manual_doi(m.group()))
        }

    found = printed_dois(header)
    if expected_doi and expected_doi in found:
        return
    titles = [_title_key(title)]
    if ":" in title and len(main_title := _title_key(title.partition(":")[0])) >= 40:
        titles.append(main_title)
    compact_header = _title_key(header)
    title_match = any(key and key in compact_header for key in titles)
    if expected_doi and found:
        # An editorial DOI can precede the title; the article DOI may instead
        # be printed in the footer of that same independently titled page.
        if title_match and expected_doi in printed_dois(article_page):
            return
        raise ValueError(f"PDF header DOI differs from {expected_doi}")
    if title_match:
        return
    if title or doi:
        raise ValueError("could not verify the queued title or DOI in the PDF header")


def validate_manual_article_text(body: str) -> None:
    """Require the same usable body for raw import and converted extraction."""
    from harvesting.content_validation import validate_content_quality
    from pipeline.source_quality import is_abstract_only_fallback_text

    # Some publisher packets expose one long structured abstract with inline
    # "Methods"/"Results" labels but no body or references section. Size and
    # full-text keywords alone also score this as a complete paper.
    abstract = re.search(r"(?im)^(?:#{1,6}[ \t]+)?abstract[ \t]*$", body)
    if abstract:
        tail = body[abstract.end() :].strip()
        if (
            len(tail) < 4500
            and not re.search(r"\n[ \t]*\n", tail)
            and not re.search(
                r"(?im)^(?:#{1,6}[ \t]+|(?:introduction|methods|results|discussion|case report)[ \t]*$)",
                tail,
            )
        ):
            raise ValueError("unusable article: only an Abstract section")
    usable, reason = validate_content_quality(body)
    if not usable:
        raise ValueError(f"unusable article: {reason}")
    if is_abstract_only_fallback_text(body):
        raise ValueError("unusable article: abstract-only fallback")


def _manual_pdf_pages(path: Path, *, read_text: bool) -> list[str]:
    import fitz

    try:
        with fitz.open(path) as doc:
            if doc.needs_pass or not doc.page_count:
                raise ValueError("PDF is locked or has no pages")
            return [page.get_text() for page in doc] if read_text else []
    except (RuntimeError, fitz.FileDataError) as exc:
        raise ValueError(f"unreadable PDF: {exc}") from exc


def extract_manual_pdf_text(path: Path) -> str:
    """Return the selectable text used at import for a conversion fallback."""
    return "\n\n".join(_manual_pdf_pages(path, read_text=True))


def _validate_download(path: Path, main: bool, title: str, doi: str) -> None:
    with path.open("rb") as handle:
        header = handle.read(1024)
    if not header.strip():
        raise ValueError("empty download")
    suffix = path.suffix.lower()
    if suffix == ".pdf":
        if not header.startswith(b"%PDF-"):
            raise ValueError("missing PDF signature")
        pages = _manual_pdf_pages(path, read_text=main)
        if main:
            validate_manual_article_text("\n\n".join(pages))
            _check_main_identity(pages, title, doi)
    elif suffix in {".zip", ".docx", ".xlsx"}:
        required = {".docx": "word/document.xml", ".xlsx": "xl/workbook.xml"}.get(
            suffix
        )
        try:
            with zipfile.ZipFile(path) as archive:
                if required and required not in archive.namelist():
                    raise ValueError(f"missing {suffix} document data")
        except zipfile.BadZipFile as exc:
            raise ValueError(f"invalid or incomplete {suffix} download") from exc
    elif suffix == ".gz" and not header.startswith(b"\x1f\x8b"):
        raise ValueError("missing gzip signature")
    elif suffix == ".rar" and not header.startswith(b"Rar!\x1a\x07"):
        raise ValueError("missing RAR signature")
    elif header.lstrip().lower().startswith((b"<!doctype html", b"<html")):
        raise ValueError(f"HTML page saved as {suffix}")


def _same_content(staged: Path, existing: Path) -> bool:
    return (
        existing.is_file()
        and not existing.is_symlink()
        and filecmp.cmp(staged, existing, shallow=False)
    )


def _publish(staged: Path, pmid: str, target: Path, main: bool) -> Path:
    """Link the complete staged copy without replacing any existing source."""
    suffix = staged.suffix.lower()
    if main:
        for other in target.glob("*_Main_Text.pdf"):
            if other.name != f"{pmid}_Main_Text.pdf" and _same_content(staged, other):
                raise ValueError(f"identical main PDF already belongs to {other.name}")
        indices = [0]
        directories = [target]
    else:
        supplements = target / f"{pmid}_supplements"
        if supplements.is_symlink():
            raise ValueError(f"refusing symlinked supplement directory {supplements}")
        directories = [target, supplements]
        # Older imports sometimes shared counters across extensions or used a
        # timestamp for collisions. Check all prior slots before filling a gap.
        for directory in directories:
            for existing in directory.glob(
                f"{pmid}_{_SUPPLEMENT_STEMS[suffix]}*{suffix}"
            ):
                if _same_content(staged, existing):
                    return existing
        indices = count(1 if suffix == ".pdf" else 0)
    for index in indices:
        name = generate_new_filename(pmid, staged, index)
        if any(os.path.lexists(directory / name) for directory in directories[1:]):
            continue
        destination = target / name
        try:
            os.link(staged, destination)
            return destination
        except FileExistsError:
            if _same_content(staged, destination):
                return destination
    raise ValueError(
        f"a different main file already exists at {destination}; "
        "review it and move it aside before importing a replacement"
    )


def move_and_rename_files(
    new_files: list[Path],
    pmid: str,
    target_dir: Path,
    *,
    main_pdf: Path | None | Literal["first"] = "first",
    expected_title: str = "",
    expected_doi: str = "",
    keep_source: bool = False,
) -> list[tuple[Path, Path]]:
    """Import selected sources. Failures stay in place; identical retries succeed.

    Pass the chosen main PDF, or None for a supplement-only delivery. Omitting
    main_pdf preserves the original first-PDF convention for direct callers.
    """
    if not re.fullmatch(r"[0-9]+", pmid):
        raise ValueError(f"invalid PMID {pmid!r}")
    if main_pdf == "first":
        main_pdf = next((f for f in new_files if f.suffix.lower() == ".pdf"), None)
    if main_pdf is not None and (
        main_pdf not in new_files or main_pdf.suffix.lower() != ".pdf"
    ):
        raise ValueError("main PDF must be a selected PDF")
    target_dir.mkdir(parents=True, exist_ok=True)
    imported = {}
    ordered = sorted(new_files, key=lambda source: source != main_pdf)
    for source in ordered:
        try:
            if source.suffix.lower() not in ALL_TRACKED_EXTENSIONS:
                raise ValueError(f"unsupported download type {source.suffix}")
            original = _file_stamp(source)
            with tempfile.TemporaryDirectory(
                dir=target_dir, prefix=".gvf-import-"
            ) as staging:
                staged = Path(staging) / source.name
                shutil.copyfile(source, staged)
                if original != _file_stamp(source):
                    raise ValueError("download changed while being copied")
                main = source == main_pdf
                _validate_download(
                    staged, main, expected_title or "", expected_doi or ""
                )
                destination = _publish(staged, pmid, target_dir, main)
            if not keep_source and not source.samefile(destination):
                if original != _file_stamp(source):
                    raise ValueError("download changed after copying; source preserved")
                source.unlink()
            imported[source] = destination
        except (OSError, ValueError) as exc:
            logger.error("Could not import %s for PMID %s: %s", source.name, pmid, exc)
            if source == main_pdf:
                # Its companions cannot be bound to this PMID until the main
                # article supplied with them has passed its identity checks.
                break
    return [(source, imported[source]) for source in new_files if source in imported]
