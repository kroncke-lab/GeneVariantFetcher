"""Tell a downloaded supplement from a download stub, without touching either.

A supplement folder can hold files that are not the supplement: a service
error saved under the archive's name, an archive with nothing in it, a login
page saved as ``.pdf``. Counting those as supplements hides the gap. Europe
PMC, for one, answers a non-open-access article with HTTP 200 and a 164-byte
XML ``errorBean``, which older harvests stored as ``<PMCID>_supplements.zip``.

``classify_supplement_file`` reads a file's size and leading bytes and returns
why it is not usable, or ``""`` when nothing says so. It never deletes, moves
or rewrites a file: the stub stays on disk as the record of the failed attempt,
and callers treat the supplement as absent so recovery asks for it again.

The checks are deliberately narrow. A file is called a stub only when its bytes
contradict what its name claims. An ``.xls`` that is really an HTML table, or a
file with no extension, is left alone: publishers ship both on purpose.
"""

from __future__ import annotations

import re
import zipfile
from pathlib import Path

from harvesting.supplement_link_resolver import ZIP_MAGIC

# Reason codes, stable for reports and tests.
ZERO_BYTES = "zero_bytes"
SERVICE_ERROR_RESPONSE = "service_error_response"
NOT_AN_ARCHIVE = "not_an_archive"
EMPTY_ARCHIVE = "empty_archive"
CORRUPT_ARCHIVE = "corrupt_archive"
MARKUP_NOT_DOCUMENT = "markup_saved_as_document"

HEAD_BYTES = 2048
GZIP_MAGIC = b"\x1f\x8b"
_ZIP_FAMILY_MAGIC = (ZIP_MAGIC, b"PK\x05\x06", b"PK\x07\x08")
# Names whose content must be a ZIP container.
_ZIP_SUFFIXES = frozenset({".zip", ".docx", ".xlsx", ".xlsm", ".pptx"})
_GZIP_SUFFIXES = frozenset({".gz", ".tgz"})
# Names whose content is binary, so an HTML or XML body is a saved web page.
# ``.xls`` and ``.doc`` are absent on purpose: both are legitimately served as
# HTML tables under those names.
_BINARY_SUFFIXES = _ZIP_SUFFIXES | _GZIP_SUFFIXES | frozenset({".pdf", ".ppt"})
_ERROR_BEAN = re.compile(rb"<errorBean\b", re.IGNORECASE)
_ERROR_MESSAGE = re.compile(rb"<errMsg>(.*?)</errMsg>", re.IGNORECASE | re.DOTALL)
_MARKUP_HEAD = re.compile(rb"^(?:<\?xml\b|<!doctype\s+html\b|<html\b)", re.IGNORECASE)


def _suffix(path: Path) -> str:
    name = path.name.lower()
    return ".tgz" if name.endswith(".tar.gz") else path.suffix.lower()


def classify_supplement_file(path: Path) -> tuple[str, str]:
    """Return ``(reason, detail)``; ``reason`` is ``""`` for a usable file.

    ``detail`` carries what the bytes say, such as the service's own error
    message, so a report can show why without reopening the file.
    """
    try:
        size = path.stat().st_size
        if not size:
            return ZERO_BYTES, ""
        with path.open("rb") as stream:
            head = stream.read(HEAD_BYTES)
    except OSError as exc:
        return ZERO_BYTES, f"unreadable: {exc.__class__.__name__}"

    lead = head.lstrip(b"\xef\xbb\xbf \t\r\n")
    suffix = _suffix(path)
    if _ERROR_BEAN.search(head):
        message = _ERROR_MESSAGE.search(head)
        text = message.group(1).decode("utf-8", "replace") if message else ""
        return SERVICE_ERROR_RESPONSE, " ".join(text.split())
    if suffix in _BINARY_SUFFIXES and _MARKUP_HEAD.match(lead):
        return MARKUP_NOT_DOCUMENT, f"{suffix} name, markup content"
    if suffix in _ZIP_SUFFIXES:
        if not head.startswith(_ZIP_FAMILY_MAGIC):
            return NOT_AN_ARCHIVE, f"{suffix} name, no ZIP signature"
        try:
            with zipfile.ZipFile(path) as archive:
                members = archive.infolist()
        except (OSError, zipfile.BadZipFile):
            return CORRUPT_ARCHIVE, "ZIP signature, unreadable directory"
        if not any(not item.is_dir() and item.file_size > 0 for item in members):
            return EMPTY_ARCHIVE, f"{len(members)} member(s), none with content"
    elif suffix in _GZIP_SUFFIXES and not head.startswith(GZIP_MAGIC):
        return NOT_AN_ARCHIVE, f"{suffix} name, no gzip signature"
    return "", ""


def audit_supplement_dir(directory: Path | None) -> tuple[list[Path], list[dict]]:
    """Split a supplement folder into usable files and classified stubs.

    Returns ``(usable, stubs)``. Each stub is ``{"file", "bytes", "reason",
    "detail"}`` with ``file`` relative to ``directory``. Hidden files are
    ignored, as the linked-supplement fetcher ignores them. A missing folder
    gives two empty lists.
    """
    usable: list[Path] = []
    stubs: list[dict] = []
    if directory is None or not directory.is_dir():
        return usable, stubs
    for path in sorted(directory.rglob("*")):
        if not path.is_file() or path.name.startswith("."):
            continue
        reason, detail = classify_supplement_file(path)
        if not reason:
            usable.append(path)
            continue
        try:
            size = path.stat().st_size
        except OSError:
            size = 0
        stubs.append(
            {
                "file": path.relative_to(directory).as_posix(),
                "bytes": size,
                "reason": reason,
                "detail": detail,
            }
        )
    return usable, stubs


def count_usable_supplements(directory: Path | None) -> int:
    """How many files in a supplement folder are supplements, not stubs."""
    return len(audit_supplement_dir(directory)[0])
