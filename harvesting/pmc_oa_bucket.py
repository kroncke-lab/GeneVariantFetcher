"""Supplement files from NCBI's public PMC article bucket on AWS.

``pmc.ncbi.nlm.nih.gov`` and ``europepmc.org/articles/.../bin/`` answer 403 to
unattended clients. NCBI publishes the same files for scripts in a public
bucket, so the normal download asks there first. The bucket holds a paper's
supplements only when its license allows it: open-access articles have them,
author manuscripts have text only.

``scripts/fetch_pmc_oa_supplement.py`` stages one named file with the same
functions. Format reference: https://pmc-oa-opendata.s3.amazonaws.com/README.txt
"""

from __future__ import annotations

import hashlib
import json
import logging
import re
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple, TypeVar
from urllib.parse import quote, unquote, urlencode, urlsplit

import requests

from .supplement_link_resolver import SUPPLEMENT_EXTENSIONS

logger = logging.getLogger(__name__)

BUCKET = "pmc-oa-opendata"
HOST = BUCKET + ".s3.amazonaws.com"
ROOT = "https://" + HOST + "/"
META_LIMIT = 2 * 1024 * 1024
XML_LIMIT = 64 * 1024 * 1024
MEDIA_LIMIT = 256 * 1024 * 1024

# Lookup outcomes. NOT_OPEN_ACCESS is an answer (NCBI holds the text but may
# not redistribute the files); ABSENT only means the bucket does not carry it.
OPEN_ACCESS = "open_access"
NOT_OPEN_ACCESS = "not_open_access"
ABSENT = "absent"

# Never hold variant tables, and can be hundreds of MB.
_AUDIO_VIDEO = (
    ".mp4 .m4v .mov .avi .wmv .mpg .mpeg .flv .webm .mkv .mp3 .wav .m4a".split()
)
_DOCUMENTS = (*SUPPLEMENT_EXTENSIONS, ".xlsm", ".pptx", ".ppt")
_ARTICLE_FILE_RE = re.compile(r"PMC\d+(?:\.\d+)?\.\w+", re.IGNORECASE)

T = TypeVar("T")


class BucketHTTPError(ValueError):
    """The bucket answered with something other than a direct 200."""

    def __init__(self, status: int):
        super().__init__(f"PMC HTTP {status}")
        self.status = status


@dataclass(frozen=True)
class BucketFile:
    """One supplement; ``url`` carries NCBI's checksum as ``?md5=``."""

    name: str
    url: str
    description: str = ""
    advertised: bool = False


@dataclass
class BucketArticle:
    pmcid: str
    status: str
    is_manuscript: bool = False
    files: List[BucketFile] = field(default_factory=list)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(url: str, limit: int) -> bytes:
    """Only accept a direct HTTPS 200 from the fixed public bucket."""
    require(url.startswith(ROOT), "Unknown bucket")
    with requests.get(url, timeout=(10, 45), stream=True, allow_redirects=False) as r:
        if r.status_code != 200:
            raise BucketHTTPError(r.status_code)
        require(int(r.headers.get("Content-Length", 0)) <= limit, "Object too large")
        data = bytearray()
        for part in r.iter_content(65536):
            require(len(data) + len(part) <= limit, "Object too large")
            data.extend(part)
        require(data, "Empty response")
        return bytes(data)


def list_versions(pmcid: str) -> Tuple[List[str], bytes]:
    """``["PMC123.1", "PMC123.2"]`` for one article, plus the raw listing."""
    query = urlencode({"list-type": "2", "prefix": pmcid + ".", "delimiter": "/"})
    data = read(ROOT + "?" + query, META_LIMIT)
    require(b"<!DOCTYPE" not in data.upper(), "Unexpected XML")
    root = ET.fromstring(data)
    require(root.findtext("{*}IsTruncated") == "false", "Incomplete version list")
    keys = [p.text for p in root.findall("{*}CommonPrefixes/{*}Prefix")]
    require(
        all(re.fullmatch(pmcid + r"\.[1-9]\d*/", k or "") for k in keys),
        "Invalid prefix",
    )
    return [k[:-1] for k in keys], data


def read_metadata(pmcid: str, key: str) -> Tuple[dict, str, bytes]:
    """One version's metadata, checked to describe that version."""
    url = ROOT + key + "/" + key + ".json"
    raw = read(url, META_LIMIT)
    meta = json.loads(raw)
    require(
        meta.get("pmcid") == pmcid and str(meta.get("version")) == key.split(".")[1],
        "Metadata mismatch",
    )
    return meta, url, raw


def media_path(value: str) -> str:
    return unquote(urlsplit(value or "").path)


def media_md5(value: str) -> str:
    """Check one ``media_urls`` entry and return the checksum it carries."""
    parsed = urlsplit(value)
    require(
        (parsed.scheme, parsed.netloc) in {("s3", BUCKET), ("https", HOST)}
        and parsed.path.count("/") == 2
        and not parsed.fragment
        and re.fullmatch(r"md5=[0-9a-fA-F]{32}", parsed.query),
        "Invalid media URL or checksum",
    )
    return parsed.query[4:].lower()


def media_url(key: str, filename: str) -> str:
    return ROOT + key + "/" + quote(filename, safe="")


def read_media(url: str, md5: str, limit: int) -> bytes:
    """Download one file and refuse it unless it matches NCBI's checksum."""
    data = read(url, limit)
    require(
        hashlib.md5(data, usedforsecurity=False).hexdigest() == md5,
        "Checksum mismatch",
    )
    return data


# ---------------------------------------------------------------------------
# Whole-article lookup for the normal download
# ---------------------------------------------------------------------------


def _once_more(call: Callable[[], T]) -> T:
    """Repeat a call once after a dropped connection or a server error."""
    try:
        return call()
    except (requests.ConnectionError, requests.Timeout):
        pass
    except BucketHTTPError as exc:
        if exc.status < 500:
            raise
    time.sleep(1.0)
    return call()


def _advertised(key: str, meta: dict) -> Dict[str, str]:
    """Supplement filename -> label, from the article's own markup."""
    try:
        require(media_path(meta.get("xml_url")) == f"/{key}/{key}.xml", "No XML")
        root = ET.fromstring(
            _once_more(lambda: read(ROOT + key + "/" + key + ".xml", XML_LIMIT))
        )
    except (ValueError, ET.ParseError, requests.RequestException) as exc:
        logger.warning("%s: supplement markup not read (%s)", key, exc)
        return {}
    found: Dict[str, str] = {}
    for element in root.iter("supplementary-material"):
        label = (
            " ".join("".join(element.find("label").itertext()).split())
            if (element.find("label") is not None)
            else ""
        )
        for child in element.iter():
            for attribute, value in child.attrib.items():
                if attribute.endswith("}href"):
                    name = Path(media_path(value)).name
                    if name:
                        found.setdefault(name, label)
    return found


def _supplement_files(key: str, meta: dict) -> List[BucketFile]:
    """The article's supplements: what its markup names, plus any document.

    Article figures share ``media_urls``, so an image counts only when the
    markup lists it as supplementary material.
    """
    media = {}
    for value in meta.get("media_urls") or []:
        path = media_path(value)
        name = Path(path).name
        try:
            require(path == f"/{key}/{name}", "Invalid media URL or checksum")
            media[name] = media_md5(value)
        except ValueError as exc:
            logger.warning("%s: ignoring media entry %r (%s)", key, value, exc)
    if not media:
        return []
    main_pdf = Path(media_path(meta.get("pdf_url"))).name
    advertised = _advertised(key, meta)
    files = []
    for name, md5 in media.items():
        suffix = Path(name).suffix.lower()
        if name == main_pdf or _ARTICLE_FILE_RE.fullmatch(name):
            continue
        if suffix in _AUDIO_VIDEO:
            continue
        if name not in advertised and suffix not in _DOCUMENTS:
            continue
        files.append(
            BucketFile(
                name=name,
                url=f"{media_url(key, name)}?md5={md5}",
                description=advertised.get(name, ""),
                advertised=name in advertised,
            )
        )
    return files


def lookup_article(pmcid: str, pmid: Optional[str] = None) -> BucketArticle:
    """What the bucket holds for one article, newest open-access version first.

    Raises ``ValueError``, ``ET.ParseError`` or ``requests.RequestException``
    when the bucket gives no trustworthy answer.
    """
    require(re.fullmatch(r"PMC[1-9]\d*", pmcid), "Invalid PMCID")
    keys, _ = _once_more(lambda: list_versions(pmcid))
    if not keys:
        return BucketArticle(pmcid, ABSENT)
    is_manuscript = False
    for key in sorted(keys, key=lambda k: int(k.split(".")[1]), reverse=True):
        meta, _, _ = _once_more(lambda: read_metadata(pmcid, key))
        # Some articles have no PMID on record; a different one is a mix-up.
        recorded = str(meta.get("pmid") or "")
        require(not pmid or not recorded or recorded == str(pmid), "PMID mismatch")
        if meta.get("is_pmc_openaccess") is True:
            if meta.get("is_retracted"):
                logger.warning("%s is marked as retracted", key)
            return BucketArticle(pmcid, OPEN_ACCESS, files=_supplement_files(key, meta))
        is_manuscript = is_manuscript or meta.get("is_manuscript") is True
    return BucketArticle(pmcid, NOT_OPEN_ACCESS, is_manuscript=is_manuscript)


def is_bucket_url(url: str) -> bool:
    return (url or "").startswith(ROOT)


def download(url: str) -> bytes:
    """Fetch a :class:`BucketFile` address and verify its checksum."""
    md5 = media_md5(url)
    return _once_more(lambda: read_media(url.split("?", 1)[0], md5, MEDIA_LIMIT))
