#!/usr/bin/env python3
"""Build the whole-paper reader job list from the corpus index.

    .venv/bin/python scripts/build_reader_jobs.py \\
        --genes KCNH2 KCNQ1 RYR2 SCN5A \\
        --output validation_runs/reader_scale/jobs

Writes three files to ``--output``:

* ``jobs.jsonl``: one line per (gene, PMID) packet the reader will be sent,
  with the live SHA-256 and byte count, the index status and a body-screen
  label for sampling;
* ``acquisition.jsonl``: papers that are not sent because the corpus holds no
  article text for them (abstract-only fallback, empty, missing, or a folder
  the index does not list), and papers sent with an incomplete supplement;
* ``summary.json``: counts and the digests of the index and both lists.

It reads the corpus and makes no model call. ``--tokens`` adds an input-token
estimate per job and marks packets over the single-request limit; it tokenizes
every packet, so it takes minutes.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from utils.carrier_holdout import held_out
from pipeline.whole_paper_jobs import build_jobs, write_job_list  # noqa: E402

# Largest estimated input the 2026-12-01 evaluation sent in one request.
INPUT_LIMIT_TOKENS = 922_000


def token_estimator():
    """Estimate request input tokens with the bundled o200k vocabulary."""
    from benchmarks.codex_paper_eval.whole_paper import render_prompt
    from pipeline.whole_paper_runner import o200k_encoding

    encoding = o200k_encoding()
    by_packet: dict[Path, int] = {}

    def estimate(gene: str, pmid: str, path: Path) -> int:
        if path not in by_packet:
            total = 0
            batch = bytearray()
            with path.open("rb") as stream:
                for line in stream:
                    batch.extend(line)
                    if len(batch) >= 262_144:
                        total += len(
                            encoding.encode_ordinary(batch.decode("utf-8-sig"))
                        )
                        batch.clear()
            total += len(encoding.encode_ordinary(batch.decode("utf-8-sig")))
            by_packet[path] = total
        frame = render_prompt(gene, pmid, path, b"")
        return by_packet[path] + len(encoding.encode_ordinary(frame)) + 6

    return estimate


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--genes", nargs="+", help="Gene symbols (default: every gene in the index)."
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--corpus",
        type=Path,
        default=Path(os.environ.get("GVF_CORPUS_DIR", "").strip() or REPO / "corpus"),
        help="Corpus dir (default: GVF_CORPUS_DIR, else <repo>/corpus).",
    )
    parser.add_argument(
        "--tokens", action="store_true", help="Estimate input tokens per job."
    )
    parser.add_argument(
        "--include-non-article-screens",
        action="store_true",
        help="Include access_page and abstract_or_short packets in jobs instead of acquisition.",
    )
    parser.add_argument(
        "--filter-non-clinical",
        action="store_true",
        help="Route nonhuman ortholog, veterinary, and zero-clinical-signal packets to filtered.jsonl.",
    )
    parser.add_argument(
        "--compact-large-tables",
        action="store_true",
        help=(
            "Losslessly compact padded Markdown pipe tables & empty Excel banners "
            "for packets >= 1 MB into <output>/compacted/ (never modifies corpus/) "
            "so wide tables avoid Azure chars/4 TPM 429s."
        ),
    )
    parser.add_argument(
        "--scope",
        choices=("development", "corpus"),
        default="development",
        help="Development excludes reserved articles before opening packets. Corpus is for operational inventory only.",
    )
    args = parser.parse_args()
    if not (args.corpus / "INDEX.json").is_file():
        print(
            f"No corpus index at {args.corpus}/INDEX.json. If corpus/ is the link "
            "to an external volume, mount it and run again.",
            file=sys.stderr,
        )
        return 2
    result = build_jobs(
        args.corpus,
        args.genes,
        estimate_tokens=token_estimator() if args.tokens else None,
        input_limit_tokens=INPUT_LIMIT_TOKENS if args.tokens else None,
        exclude_non_article_screens=not args.include_non_article_screens,
        filter_non_clinical=args.filter_non_clinical,
        include_pmid=(lambda p: not held_out(p))
        if args.scope == "development"
        else None,
    )
    result.summary["evaluation_scope"] = args.scope
    if args.compact_large_tables:
        import hashlib
        from pipeline.packet_compaction import compact_markdown_tables

        comp_dir = args.output / "compacted"
        compacted_n = 0
        for job in result.jobs:
            if int(job.get("bytes") or 0) < 1_000_000:
                continue
            src = REPO / job["source"]
            if not src.is_file():
                continue
            raw_text = src.read_text(encoding="utf-8", errors="replace")
            comp_text, stats = compact_markdown_tables(raw_text)
            if stats["bytes_saved"] <= 0:
                continue
            comp_dir.mkdir(parents=True, exist_ok=True)
            dst = comp_dir / f"{job['gene']}_{job['pmid']}_FULL_CONTEXT.md"
            data = comp_text.encode("utf-8")
            dst.write_bytes(data)
            try:
                job["source"] = str(dst.resolve().relative_to(REPO.resolve()))
            except ValueError:
                job["source"] = str(dst.resolve())
            job["bytes"] = len(data)
            job["source_sha256"] = hashlib.sha256(data).hexdigest()
            job["compacted_from_bytes"] = stats["original_bytes"]
            compacted_n += 1
        if compacted_n:
            print(
                f"Compacted {compacted_n} large-table packet(s) into {comp_dir}",
                file=sys.stderr,
            )
    print(json.dumps(write_job_list(result, args.output), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
