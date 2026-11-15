"""Abstract harvesting utilities.

This module fetches PubMed metadata and abstracts for a list of PMIDs and
persists them to JSON files for downstream processing. Each output file follows
this schema:

```
{
  "metadata": {
    "pmid": str,
    "title": str | null,
    "authors": [str],
    "journal": str | null,
    "year": str | null
  },
  "abstract": str | null
}
```
"""

import json
import logging
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from Bio import Entrez

from utils.pubmed_utils import (
    _RETRYABLE_EXCEPTIONS,
    _set_entrez_email,
    batch_fetch_metadata,
    fetch_paper_abstract,
)
from utils.retry_utils import get_standard_retry_decorator

logger = logging.getLogger(__name__)

# NCBI accepts up to 200 ids in one EFetch request.
EFETCH_BATCH_SIZE = 200

# Each record of a PubMed text reply carries its own "PMID: <id>" line.
_RECORD_PMID = re.compile(r"^PMID: *(\d+)", re.MULTILINE)

# Same retry policy as the single-PMID abstract fetch in utils.pubmed_utils.
_batch_retry = get_standard_retry_decorator(
    retry_exceptions=_RETRYABLE_EXCEPTIONS,
    max_attempts=3,
    multiplier=1.5,
    min_wait=1.0,
    max_wait=15.0,
)


@_batch_retry
def _efetch_abstract_text(pmids: Sequence[str], email: Optional[str] = None) -> str:
    """One EFetch request for the PubMed text records of ``pmids``."""
    _set_entrez_email(email)
    handle = Entrez.efetch(
        db="pubmed", id=",".join(pmids), rettype="abstract", retmode="text"
    )
    try:
        return handle.read()
    finally:
        handle.close()


def split_abstract_records(
    reply: str, pmids: Sequence[str]
) -> Optional[Dict[str, str]]:
    """Split a multi-record PubMed text reply into each PMID's own record.

    PubMed numbers the records of one reply ``1.``, ``2.``, ... at the start of
    a line after a blank line, and each record has one ``PMID:`` line. Every
    record is returned as a one-PMID request returns it: numbered ``1.`` and
    wrapped in the reply's own leading and trailing whitespace. Returns None
    when the reply cannot be split unambiguously (it does not open with record
    1, or a record does not hold exactly one ``PMID:`` line naming a requested,
    not yet seen PMID); the caller then fetches those PMIDs one at a time.
    PMIDs the reply omits are simply absent from the result.
    """
    body = reply.strip()
    if not body.startswith("1. "):
        return None
    lead = reply[: len(reply) - len(reply.lstrip())]
    trail = reply[len(reply.rstrip()) :]
    starts = [0]
    while True:
        marker = f"\n\n{len(starts) + 1}. "
        found = body.find(marker, starts[-1])
        if found < 0:
            break
        starts.append(found + 2)

    wanted = set(pmids)
    records: Dict[str, str] = {}
    for number, start in enumerate(starts, start=1):
        end = starts[number] if number < len(starts) else len(body)
        record = body[start:end].rstrip()
        record_pmids = _RECORD_PMID.findall(record)
        if len(record_pmids) != 1:
            return None
        pmid = record_pmids[0]
        if pmid not in wanted or pmid in records:
            return None
        records[pmid] = lead + "1. " + record[len(f"{number}. ") :] + trail
    return records


def fetch_abstract_texts(
    pmids: Sequence[str], email: Optional[str] = None
) -> Dict[str, Optional[str]]:
    """PubMed text record (citation + abstract) per PMID, None when unavailable.

    One EFetch request per ``EFETCH_BATCH_SIZE`` PMIDs. A PMID its batch reply
    does not supply — the request failed after retries, the reply could not be
    split unambiguously, or it omitted that PMID — is fetched on its own exactly
    as a single-PMID run would, so each PMID still succeeds or fails, and is
    logged, individually.
    """
    texts: Dict[str, Optional[str]] = {}
    batched = 0
    for offset in range(0, len(pmids), EFETCH_BATCH_SIZE):
        batch = [str(pmid) for pmid in pmids[offset : offset + EFETCH_BATCH_SIZE]]
        records: Dict[str, str] = {}
        try:
            reply = _efetch_abstract_text(batch, email=email)
        except Exception as exc:  # noqa: BLE001 - fall back to per-PMID requests
            logger.warning(
                "Batched abstract EFetch failed for %d PMIDs starting at %s (%s); "
                "fetching them one at a time.",
                len(batch),
                batch[0],
                exc,
            )
        else:
            split = split_abstract_records(reply or "", batch)
            if split is None:
                logger.warning(
                    "Could not split the batched abstract reply for %d PMIDs "
                    "starting at %s; fetching them one at a time.",
                    len(batch),
                    batch[0],
                )
            else:
                records = split
        batched += len(records)
        for pmid in batch:
            texts[pmid] = (
                records[pmid]
                if pmid in records
                else fetch_paper_abstract(pmid, email=email)
            )
    logger.info(
        "Fetched %d of %d abstracts in batched requests; %d fetched one at a "
        "time, %d unavailable.",
        batched,
        len(texts),
        len(texts) - batched,
        sum(1 for text in texts.values() if not text),
    )
    return texts


def _normalize_authors(raw_authors: Optional[List[Any]]) -> List[str]:
    """Convert Entrez author list into plain strings."""

    authors: List[str] = []

    if not raw_authors:
        return authors

    for author in raw_authors:
        if isinstance(author, dict):
            name = author.get("Name")
            if not name:
                name = " ".join(
                    part
                    for part in [author.get("ForeName"), author.get("LastName")]
                    if part
                )
            if name:
                authors.append(str(name))
        else:
            authors.append(str(author))

    return authors


def _extract_year(metadata: Dict[str, str]) -> Optional[str]:
    """Derive publication year from common PubMed metadata fields."""

    for field in ("PubDate", "EPubDate", "SortPubDate"):
        date_value = metadata.get(field)
        if not date_value:
            continue

        year = str(date_value).strip().split(" ")[0]
        if year and year[:4].isdigit():
            return year[:4]

    return None


def fetch_and_save_abstracts(
    pmids: List[str], output_dir: str, email: Optional[str] = None
) -> Dict[str, Path]:
    """Fetch metadata and abstracts for PMIDs and persist them to JSON files."""

    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    saved_files: Dict[str, Path] = {}

    pmids_to_fetch: List[str] = []
    for pmid in pmids:
        cached = output_path / f"{pmid}.json"
        if cached.exists() and cached.stat().st_size > 0:
            saved_files[pmid] = cached
        else:
            pmids_to_fetch.append(pmid)

    if not pmids_to_fetch:
        logger.info("All %d abstracts already cached; skipping fetch.", len(pmids))
        return saved_files

    if len(saved_files):
        logger.info(
            "Reusing %d cached abstracts; fetching %d new.",
            len(saved_files),
            len(pmids_to_fetch),
        )

    all_metadata = batch_fetch_metadata(pmids_to_fetch, email=email)
    logger.info("Fetched metadata for %d PMIDs.", len(all_metadata))
    abstracts = fetch_abstract_texts(pmids_to_fetch, email=email)

    for pmid in pmids_to_fetch:
        logger.info("Processing PMID %s", pmid)

        metadata = all_metadata.get(pmid, {})
        abstract = abstracts.get(pmid)

        record = {
            "metadata": {
                "pmid": pmid,
                "title": metadata.get("Title"),
                "authors": _normalize_authors(metadata.get("AuthorList")),
                "journal": metadata.get("FullJournalName") or metadata.get("Source"),
                "year": _extract_year(metadata),
            },
            "abstract": abstract,
        }

        output_file = output_path / f"{pmid}.json"
        with output_file.open("w", encoding="utf-8") as f:
            json.dump(record, f, indent=2)

        saved_files[pmid] = output_file
        logger.info("Saved abstract JSON to %s", output_file)

    return saved_files
