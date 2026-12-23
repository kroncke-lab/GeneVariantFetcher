"""Stage one locally advertised PMC Open Access supplement, never the article.

Offline by default. --fetch lists version prefixes, verifies the NIH NLM PMC
metadata for a single version and fetches one matching media object. No browser,
credentials, archive extraction, corpus update or listing outside that PMCID.
Format reference: https://pmc-oa-opendata.s3.amazonaws.com/README.txt
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote, unquote, urlencode, urlsplit

import requests

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from harvesting.supplement_link_resolver import (
    links_from_artifacts,
    parse_links_from_markdown,
)

BUCKET = "pmc-oa-opendata"
HOST = BUCKET + ".s3.amazonaws.com"
ROOT = "https://" + HOST + "/"
LIMIT = 32 * 1024 * 1024
META_LIMIT = 2 * 1024 * 1024
ALLOWED = {".pdf", ".docx", ".xlsx", ".doc", ".xls", ".zip", ".csv", ".tsv"}


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _read(url, limit):
    """Only accept a direct HTTPS 200 from the fixed public bucket."""
    _require(url.startswith(ROOT), "Unknown bucket")
    with requests.get(url, timeout=(10, 45), stream=True, allow_redirects=False) as r:
        _require(r.status_code == 200, f"PMC HTTP {r.status_code}")
        _require(int(r.headers.get("Content-Length", 0)) <= limit, "Object too large")
        data = bytearray()
        for part in r.iter_content(65536):
            _require(len(data) + len(part) <= limit, "Object too large")
            data.extend(part)
        _require(data, "Empty response")
        return bytes(data)


def _advertisement(gene, pmid, filename):
    _require(re.fullmatch(r"[A-Z][A-Z0-9-]{0,24}", gene), "Invalid gene")
    _require(re.fullmatch(r"[1-9]\d{0,10}", pmid), "Invalid PMID")
    _require(
        re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.()+ -]{0,198}", filename)
        and Path(filename).suffix.lower() in ALLOWED
        and not re.fullmatch(r"PMC\d+(?:\.\d+)?\.\w+", filename, re.I),
        "Unsafe or unsupported supplement name",
    )
    paper = Path("corpus") / gene / pmid
    raw = (paper / f"{pmid}_artifacts.json").read_bytes()
    meta = json.loads(raw)
    pmcid = str(meta.get("pmcid"))
    _require(
        str(meta.get("pmid")) == pmid
        and meta.get("gene_symbol", gene) == gene
        and re.fullmatch(r"PMC[1-9]\d*", pmcid),
        "Local article identifiers do not match",
    )
    packet = (paper / f"{pmid}_FULL_CONTEXT.md").read_bytes()
    links = links_from_artifacts(meta) + parse_links_from_markdown(
        packet.decode("utf-8")
    )
    matches = [
        link
        for link in links
        if unquote(urlsplit(link.href).path.split("/")[-1]) == filename
    ]
    _require(matches, "Supplement not advertised by this paper")
    return dict(
        gene=gene,
        pmid=pmid,
        pmcid=pmcid,
        filename=filename,
        packet_sha256=_sha(packet),
        artifacts_sha256=_sha(raw),
        link_sha256=_sha(matches[0].href.encode()),
        link_source=matches[0].source,
    )


def _version(pmcid, version):
    query = urlencode({"list-type": "2", "prefix": pmcid + ".", "delimiter": "/"})
    data = _read(ROOT + "?" + query, META_LIMIT)
    _require(b"<!DOCTYPE" not in data.upper(), "Unexpected XML")
    root = ET.fromstring(data)
    _require(root.findtext("{*}IsTruncated") == "false", "Incomplete version list")
    keys = [p.text for p in root.findall("{*}CommonPrefixes/{*}Prefix")]
    _require(
        all(re.fullmatch(pmcid + r"\.[1-9]\d*/", k or "") for k in keys),
        "Invalid prefix",
    )
    if version is not None:
        keys = [k for k in keys if k == f"{pmcid}.{version}/"]
    _require(len(keys) == 1, "Absent or ambiguous version, specify --version")
    return keys[0][:-1], _sha(data)


def _resolve(item, version):
    pmcid, filename = item["pmcid"], item["filename"]
    key, listing_sha = _version(pmcid, version)
    url = ROOT + key + "/" + key + ".json"
    raw = _read(url, META_LIMIT)
    meta = json.loads(raw)
    _require(
        meta.get("pmcid") == pmcid
        and str(meta.get("pmid")) == item["pmid"]
        and str(meta.get("version")) == key.split(".")[1]
        and meta.get("is_pmc_openaccess") is True
        and meta.get("is_retracted") is False,
        "Metadata mismatch, non-OA or retracted",
    )
    path = "/" + key + "/" + filename
    for name in ("pdf_url", "xml_url", "text_url"):
        _require(unquote(urlsplit(meta.get(name) or "").path) != path, "Main article")
    media = meta.get("media_urls")
    _require(isinstance(media, list), "No advertised media")
    candidates = []
    for value in media:
        parsed = urlsplit(value)
        if unquote(parsed.path) == path:
            _require(
                (parsed.scheme, parsed.netloc) in {("s3", BUCKET), ("https", HOST)}
                and parsed.path.count("/") == 2
                and not parsed.fragment
                and re.fullmatch(r"md5=[0-9a-fA-F]{32}", parsed.query),
                "Invalid media URL or checksum",
            )
            candidates.append(parsed.query[4:].lower())
    _require(len(candidates) == 1, "Absent or ambiguous supplement")
    return dict(
        version=meta["version"],
        license_code=meta.get("license_code"),
        listing_sha256=listing_sha,
        metadata_url=url,
        metadata_sha256=_sha(raw),
        media_url=ROOT + key + "/" + quote(filename, safe=""),
        md5=candidates[0],
    )


def _valid_type(filename, data):
    ext = Path(filename).suffix.lower()
    if ext == ".pdf":
        return data.startswith(b"%PDF-") and b"%%EOF" in data[-2048:]
    if ext in {".xls", ".doc"}:
        return data.startswith(bytes.fromhex("d0cf11e0a1b11ae1"))
    if ext in {".xlsx", ".docx", ".zip"}:
        if not data.startswith(b"PK\x03\x04") or not zipfile.is_zipfile(
            io.BytesIO(data)
        ):
            return False
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            names = z.namelist()
            if not names or any(
                n.startswith("/") or "\\" in n or ".." in n.split("/") for n in names
            ):
                return False
            required = {".xlsx": "xl/workbook.xml", ".docx": "word/document.xml"}
            return ext == ".zip" or (
                required[ext] in names and "[Content_Types].xml" in names
            )
    text = data.decode("utf-8-sig").strip()
    lines = text.splitlines()
    delimiter = "," if ext == ".csv" else "\t"
    return (
        len(lines) > 1
        and not text.startswith("<")
        and "\0" not in text
        and all(delimiter in line for line in lines[:2])
    )


def stage(gene, pmid, filename, out: Path, *, version=None, fetch=False):
    """Stage one verified object in a fresh private subdirectory of tmp/working."""
    base = Path("tmp/working").resolve(strict=True)
    _require(
        out.resolve().is_relative_to(base)
        and not out.exists()
        and not out.is_symlink()
        and out.parent.is_dir(),
        "Choose a new directory inside tmp/working",
    )
    item = _advertisement(gene, pmid, filename)
    if not fetch:
        return {**item, "status": "offline_only", "requested_version": version}
    resolved = _resolve(item, version)
    data = _read(resolved["media_url"], LIMIT)
    md5 = hashlib.md5(data, usedforsecurity=False).hexdigest()
    _require(md5 == resolved["md5"], "Checksum mismatch")
    _require(_valid_type(filename, data), "File type mismatch")
    receipt = dict(
        **item,
        **resolved,
        source="NIH NLM NCBI PubMed Central Open Access Subset",
        status="staged",
        retrieved_utc=datetime.now(timezone.utc).isoformat(),
        bytes=len(data),
        sha256=_sha(data),
    )
    out.mkdir(mode=0o700)
    with (out / filename).open("xb") as f:
        f.write(data)
    with (out / "receipt.json").open("x", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
        f.write("\n")
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("gene", "pmid", "filename"):
        parser.add_argument("--" + field, required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--version", type=int)
    parser.add_argument(
        "--fetch", action="store_true", help="Enable one verified download"
    )
    try:
        print(json.dumps(stage(**vars(parser.parse_args())), indent=2))
    except (
        ValueError,
        ET.ParseError,
        requests.RequestException,
        OSError,
        zipfile.BadZipFile,
    ) as e:
        parser.error(str(e))
