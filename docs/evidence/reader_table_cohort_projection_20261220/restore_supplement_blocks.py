#!/usr/bin/env python3
"""Stage merged packets for three papers whose recovered supplement text was lost.

A 2026-12-16 re-acquisition from PMC XML replaced three corpus packets with a
better main text and no supplement. The supplement text they had held (recovered
from the supplement PDFs earlier) survives only in older run copies. This script
appends that block to the current corpus packet and writes the result as a
candidate under ``results/``; it never writes to ``corpus/``. The corpus builder
then adopts the candidates through its own scoped path:

    scripts/build_source_corpus.py --roots <out>/candidates --gene SCN5A [--apply]
    scripts/build_source_corpus.py --roots <out>/candidates --gene RYR2  [--apply]

The packet each paper had when the Cardiac4 reader read it is copied to
``<out>/as_read/`` under a name the builder ignores, so a $0 replay of the
saved readings can still find the hashed text (see ``replay_projection.py``).

Usage: restore_supplement_blocks.py <repo_root> <out_dir>
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(sys.argv[1])
OUT = Path(sys.argv[2])
JOBS = REPO / "results/cardiac4_sol62_high_20261218/jobs_gold4_complete.jsonl"
BLOCK_START = re.compile(
    r"(?m)^(?:# RECOVERED SUPPLEMENT\b.*|## Recovered Supplemental Data\b.*)$"
)
PAPERS = (
    (
        "SCN5A",
        "27566755",
        "results/vb_reviewer8_20260829/SCN5A/20260829_161649/pmc_fulltext",
    ),
    (
        "SCN5A",
        "25904541",
        "results/vb_reviewer8_20260829/SCN5A/20260829_161649/pmc_fulltext",
    ),
    (
        "RYR2",
        "28404607",
        "results/vb_reviewer8_20260829/RYR2/20260829_174317/pmc_fulltext",
    ),
)


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    if OUT.exists():
        raise SystemExit(f"refusing to reuse {OUT}")
    read_hash = {}
    for line in JOBS.read_text(encoding="utf-8").splitlines():
        if line.strip():
            job = json.loads(line)
            read_hash[(str(job["gene"]).upper(), str(job["pmid"]))] = job[
                "source_sha256"
            ]
    records = []
    for gene, pmid, old_dir in PAPERS:
        name = f"{pmid}_FULL_CONTEXT.md"
        current_path = REPO / "corpus" / gene / pmid / name
        old_path = REPO / old_dir / name
        current = current_path.read_bytes()
        old = old_path.read_text(encoding="utf-8", errors="replace")
        assert sha(current) == read_hash[(gene, pmid)], (
            gene,
            pmid,
            "corpus packet is not the one read",
        )
        current_text = current.decode("utf-8")
        assert not BLOCK_START.search(current_text), (
            gene,
            pmid,
            "packet already has a block",
        )
        start = BLOCK_START.search(old)
        assert start, (gene, pmid, "older copy has no recovered block")
        block = old[start.start() :].rstrip() + "\n"
        merged = (current_text.rstrip() + "\n\n" + block).encode("utf-8")
        assert merged.startswith(current.rstrip()), (gene, pmid)

        dest = OUT / "candidates" / gene / pmid
        dest.mkdir(parents=True)
        (dest / name).write_bytes(merged)
        as_read = OUT / "as_read" / gene / f"{name}.as_read"
        as_read.parent.mkdir(parents=True, exist_ok=True)
        as_read.write_bytes(current)

        record = {
            "gene": gene,
            "pmid": pmid,
            "packet_read_by_cardiac4_sha256": sha(current),
            "packet_read_by_cardiac4_bytes": len(current),
            "block_source": str(old_path.relative_to(REPO)),
            "block_source_sha256": sha(old_path.read_bytes()),
            "block_heading": start.group(0),
            "block_chars": len(block),
            "merged_sha256": sha(merged),
            "merged_bytes": len(merged),
        }
        artifacts_path = current_path.with_name(f"{pmid}_artifacts.json")
        artifacts = json.loads(artifacts_path.read_text(encoding="utf-8"))
        artifacts.setdefault("notes", []).append(
            f"{datetime.now(timezone.utc).date().isoformat()}: appended {len(block)} "
            f"characters of recovered supplement text from {record['block_source']} "
            f"(sha256 {record['block_source_sha256'][:12]}); the 2026-12-16 PMC XML "
            "re-acquisition had replaced the packet without it."
        )
        artifacts["restored_supplement_text"] = {
            k: record[k] for k in ("block_source", "block_source_sha256", "block_chars")
        }
        (dest / artifacts_path.name).write_text(
            json.dumps(artifacts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        records.append(record)
        print(
            f"{gene} {pmid}: {len(current):,} -> {len(merged):,} bytes "
            f"(+{len(block):,} chars, {record['block_heading']!r})"
        )
    shutil.copy2(Path(__file__), OUT / Path(__file__).name)
    (OUT / "restore_manifest.json").write_text(
        json.dumps(records, indent=1) + "\n", encoding="utf-8"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
