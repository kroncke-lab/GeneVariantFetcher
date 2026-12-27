"""Article-level separation for development and the locked cardiac evaluation.

Only PMID membership is needed during development. Never import gold here.
The hashes reduce accidental exposure. They are not a confidentiality boundary.
"""

from __future__ import annotations

import hashlib
import json
import re
from functools import lru_cache
from pathlib import Path

MANIFEST = Path(__file__).resolve().parents[1] / "benchmarks/carrier_holdout/v1.json"
PIN = "f361e897efe0991e10a8a3d487b730a19243e0ed4f85b3622e5736572cc9aff2"


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def signature(rows) -> str:
    return digest("".join("\t".join(r) + "\n" for r in sorted(rows)).encode())


@lru_cache(maxsize=1)
def manifest():
    data = MANIFEST.read_bytes()
    if digest(data) != PIN:
        raise ValueError("Cardiac holdout manifest changed. Stop before evaluation.")
    return json.loads(data)


@lru_cache(maxsize=1)
def tokens():
    return frozenset(manifest()["pmid_sha256"])


def held_out(pmid) -> bool:
    """Use the same article ID across genes, including legacy Excel numeric IDs."""
    value = str(pmid).strip()
    match = re.fullmatch(r"(?:pmid\s*:?\s*)?0*(\d+)(?:\.0+)?", value, re.I)
    if not match:
        return False
    return digest(("cardiac-v1/" + match[1]).encode()) in tokens()


def verify_panel(jobs, *, test: bool) -> None:
    """Reject mixed plans and incomplete or changed test packets before scoring."""
    if not test:
        if any(held_out(j["pmid"]) for j in jobs):
            raise ValueError(
                "Reserved papers in development plan. Rebuild development jobs."
            )
        return
    keys = [(str(j["gene"]), str(j["pmid"])) for j in jobs]
    if signature(keys) != manifest()["jobs_sha256"]:
        raise ValueError(
            "Test scoring requires the complete frozen gene and paper set."
        )
    if (
        signature([(*k, j["source_sha256"]) for k, j in zip(keys, jobs)])
        != manifest()["sources_sha256"]
    ):
        raise ValueError("Test packet content changed. Use the frozen sources.")


def check_gold(gene: str, path: Path) -> None:
    if digest(path.read_bytes()) != manifest()["gold_sha256"][gene]:
        raise ValueError(
            "Cardiac reference changed. Reconcile the holdout before test scoring."
        )
