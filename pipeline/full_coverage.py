"""Walk-to-taper extraction for full literature coverage.

Drives ``scripts/run_priority_extraction.py`` in fixed offset batches until the
per-batch variant yield tapers (DB ``COUNT(DISTINCT variant_id)`` growth below a
threshold for ``patience`` consecutive batches), instead of a single bounded
top-N priority pass. Extraction is idempotent (already-extracted PMIDs are
reused), so re-covering early ranks is cheap and closes gaps.

Used by ``gvf-run --full-coverage``. Self-contained: no edits to the extraction
pipeline — it composes the existing priority-extraction entry point and reads
the run DB for the taper signal. Sets ``TIER3_MODELS``/``MAX_WORKERS`` for the
batch subprocess so the walk runs on the model its caller resolved (``gvf-run``
passes ``Settings.get_full_coverage_model()`` unless an extraction model was
given) without changing global config.
"""

from __future__ import annotations

import os
import json
import sqlite3
import subprocess
import sys
from pathlib import Path
from typing import Any, Optional

ROOT = Path(__file__).resolve().parent.parent
PRIORITY = ROOT / "scripts" / "run_priority_extraction.py"


def _distinct_variants(db: Path) -> int:
    if not db.exists():
        return 0
    con = sqlite3.connect(str(db))
    try:
        return int(
            con.execute(
                "SELECT COUNT(DISTINCT variant_id) FROM variant_papers"
            ).fetchone()[0]
            or 0
        )
    except Exception:
        return 0
    finally:
        con.close()


def _priority_summary(run_dir: Path) -> dict[str, Any]:
    """The summary the latest priority-extraction batch wrote, or ``{}``."""
    path = run_dir / "extraction_priority" / "priority_extraction_summary.json"
    try:
        summary = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return summary if isinstance(summary, dict) else {}


def _own_batch_stats(
    run_dir: Path, offset: int, before: dict[str, Any]
) -> dict[str, Any]:
    """The stats of the summary the batch at ``offset`` wrote, or ``{}``.

    ``run_priority_extraction.py`` writes its summary (stamped
    ``completed_at``) only once it reaches the import, so a batch that stops
    earlier leaves the previous batch's summary on disk. Only a summary this
    batch wrote counts: one for this offset that differs from ``before``, the
    summary on disk when the batch started.
    """
    summary = _priority_summary(run_dir)
    if not summary or summary == before:
        return {}
    if summary.get("priority_offset") != offset:
        return {}
    stats = summary.get("stats")
    return stats if isinstance(stats, dict) else {}


def _batch_import_was_partial(
    run_dir: Path, offset: int, before: dict[str, Any]
) -> bool:
    """True when the batch at ``offset`` finished but some extraction files
    failed to import.

    ``run_priority_extraction.py`` exits nonzero for a partial import, for a
    crashed import, for a failed extraction and when it stops before starting.
    Only the first leaves a database that further batches can extend, and only
    a batch that reached its import has stats of its own (see
    ``_own_batch_stats``).
    """
    stats = _own_batch_stats(run_dir, offset, before)
    if not stats or stats.get("migration_error"):
        return False
    try:
        return int(stats.get("migration_failed") or 0) > 0
    except (TypeError, ValueError):
        return False


def _paper_count(stats: dict[str, Any], key: str) -> Optional[int]:
    """``stats[key]`` as a paper count, or None when absent or unreadable."""
    try:
        return int(stats[key])
    except (KeyError, TypeError, ValueError):
        return None


def run_walk_to_taper(
    gene: str,
    run_dir: Path,
    *,
    model: str,
    max_workers: int = 10,
    step: int = 1000,
    start_offset: int = 0,
    min_new_variants: int = 8,
    patience: int = 2,
    triage_mode: str = "deterministic",
    logger: Optional[Any] = None,
) -> dict:
    run_dir = Path(run_dir)
    db = run_dir / f"{gene}.db"
    cand_tsv = run_dir / "extraction_priority" / "priority_candidates.tsv"
    try:
        max_cand = sum(1 for _ in cand_tsv.open()) - 1
    except Exception:
        max_cand = 0
    if max_cand <= 0:
        if logger:
            logger.warning(
                "full-coverage walk: no candidate ranking at %s; skipping",
                cand_tsv,
            )
        return {"walked": False, "reason": "no_candidates"}

    env = dict(
        os.environ,
        TIER3_MODELS=model,
        MAX_WORKERS=str(max_workers),
        AZURE_MAX_WORKERS=str(max_workers),
    )
    prev = _distinct_variants(db)
    seen_yield = False
    low = 0
    offset = max(0, start_offset)
    batches = 0
    batch_results: list[dict[str, Any]] = []
    while offset < max_cand:
        cmd = [
            sys.executable,
            str(PRIORITY),
            "--gene",
            gene,
            "--run-dir",
            str(run_dir),
            "--top-n",
            str(step),
            "--priority-offset",
            str(offset),
            "--max-workers",
            str(max_workers),
            "--skip-preprocess",
            "--triage-mode",
            triage_mode,
        ]
        before = _priority_summary(run_dir)
        rc = subprocess.run(cmd, cwd=str(ROOT), env=env).returncode
        import_incomplete = rc != 0 and _batch_import_was_partial(
            run_dir, offset, before
        )
        # Per-paper extraction failures do not change the batch's exit code, so
        # the batch's own counts are the only record of them.
        own_stats = _own_batch_stats(run_dir, offset, before)
        batches += 1
        now = _distinct_variants(db)
        dv = now - prev
        batch_results.append(
            {
                "offset": offset,
                "top_n": step,
                "returncode": rc,
                "import_incomplete": import_incomplete,
                "papers_extracted": _paper_count(own_stats, "papers_extracted"),
                "papers_extraction_failed": _paper_count(
                    own_stats, "papers_extraction_failed"
                ),
                "new_distinct_variants": dv,
                "distinct_variants": now,
            }
        )
        if logger:
            logger.info(
                "full-coverage walk: offset=%d rc=%d dVariants=%d cum=%d",
                offset,
                rc,
                dv,
                now,
            )
        if import_incomplete and logger:
            logger.warning(
                "full-coverage walk: batch at offset %d imported incompletely; "
                "continuing with the next batch",
                offset,
            )
        failed_papers = batch_results[-1]["papers_extraction_failed"]
        if failed_papers and logger:
            logger.warning(
                "full-coverage walk: extraction failed for %d paper(s) in the "
                "batch at offset %d (%s extracted)",
                failed_papers,
                offset,
                batch_results[-1]["papers_extracted"],
            )
        if rc != 0 and not import_incomplete:
            if logger:
                logger.warning(
                    "full-coverage walk: batch rc=%d at offset %d; stopping",
                    rc,
                    offset,
                )
            summary = {
                "walked": True,
                "batches": batches,
                "variants": now,
                "stopped": "error",
                "start_offset": start_offset,
                "min_new_variants": min_new_variants,
                "batch_results": batch_results,
            }
            _write_summary(run_dir, gene, summary)
            return summary
        if dv >= min_new_variants:
            seen_yield = True
            low = 0
        elif seen_yield:
            low += 1
        if seen_yield and low >= patience:
            if logger:
                logger.info(
                    "full-coverage walk: taper reached at offset=%d (%d batches)",
                    offset,
                    batches,
                )
            summary = {
                "walked": True,
                "batches": batches,
                "variants": now,
                "stopped": "taper",
                "start_offset": start_offset,
                "min_new_variants": min_new_variants,
                "batch_results": batch_results,
            }
            _write_summary(run_dir, gene, summary)
            return summary
        prev = now
        offset += step
    summary = {
        "walked": True,
        "batches": batches,
        "variants": _distinct_variants(db),
        "stopped": "candidate_cap",
        "start_offset": start_offset,
        "min_new_variants": min_new_variants,
        "batch_results": batch_results,
    }
    _write_summary(run_dir, gene, summary)
    return summary


def _write_summary(run_dir: Path, gene: str, summary: dict[str, Any]) -> None:
    outdir = run_dir / "extraction_priority"
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "full_coverage_walk_summary.json").write_text(
        json.dumps({"gene": gene, **summary}, indent=2),
        encoding="utf-8",
    )
