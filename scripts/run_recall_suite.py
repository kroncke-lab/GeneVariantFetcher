#!/usr/bin/env python3
"""Run extraction-vs-gold recall scoring across all available GVF genes."""

from __future__ import annotations

import argparse
import json
import logging
import math
import os
import sqlite3
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

BASE_DIR = Path(__file__).resolve().parents[1]
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

from cli.compare_variants import (  # noqa: E402
    aggregate_excel_data,
    aggregate_sqlite_data,
    apply_adjudication_overlay,
    compare_data,
    extract_sqlite_data,
    generate_outputs,
    introspect_sqlite,
    load_adjudication_overlay,
    load_adjudication_overlay_db,
    load_excel_data,
)
from scripts.recall_audit.common import write_csv_rows  # noqa: E402
from scripts.recall_audit.paper_disagreement_report import (  # noqa: E402
    REPORT_FIELDS,
    build_paper_disagreement_rows,
    select_regression_cases,
    write_markdown as write_regression_cases_markdown,
)
from utils.carrier_holdout import held_out
from utils.source_layers import normalize_source_layer  # noqa: E402
from utils.local_storage import recorded_storage_path

DEFAULT_GOLD_DIR = BASE_DIR / "gene_variant_fetcher_gold_standard"
DEFAULT_RESULTS_DIR = BASE_DIR / "results"
METRICS_DIR = BASE_DIR / "recall_metrics"
HISTORY_FILE = METRICS_DIR / "history.jsonl"
TARGET_RECALL = 0.90
DEFAULT_REVIEW_GOLD_URL = "https://variantbrowser.org/review/api/gold-standard/"
DEFAULT_REVIEW_GOLD_DB = DEFAULT_GOLD_DIR / "adjudications" / "review_gold.sqlite3"

RECALL_METRICS = (
    "pmids",
    "variant_rows",
    "unique_variants",
    "patients",
    "affected",
    "unaffected",
)

logger = logging.getLogger(__name__)


def discover_gold_inputs(gold_dir: Path) -> dict[str, Path]:
    """Discover normalized per-gene recall CSVs."""
    normalized_dir = gold_dir / "normalized"
    if not normalized_dir.exists():
        return {}
    inputs: dict[str, Path] = {}
    for path in sorted(normalized_dir.glob("*_recall_input.csv")):
        gene = path.name.removesuffix("_recall_input.csv").upper()
        inputs[gene] = path
    return inputs


def load_manifest(gold_dir: Path) -> dict[str, Any]:
    """Load optional gold-standard package manifest."""
    manifest_path = gold_dir / "manifest.json"
    if not manifest_path.exists():
        return {}
    with manifest_path.open() as f:
        return json.load(f)


def parse_gene_list(value: str | None) -> list[str] | None:
    if not value:
        return None
    genes = [g.strip().upper() for g in value.split(",") if g.strip()]
    return genes or None


def parse_db_overrides(items: list[str] | None) -> dict[str, Path]:
    """Parse repeated --db GENE=/path/to/db.sqlite arguments."""
    overrides: dict[str, Path] = {}
    for item in items or []:
        if "=" not in item:
            raise ValueError(f"--db must be GENE=/path/to/db, got {item!r}")
        gene, raw_path = item.split("=", 1)
        gene = gene.strip().upper()
        if not gene:
            raise ValueError(f"--db must include a gene name, got {item!r}")
        overrides[gene] = Path(raw_path).expanduser()
    return overrides


def parse_gold_pmid_overrides(items: list[str] | None) -> dict[str, Path]:
    """Parse repeated ``--gold-pmids GENE=/path/to/pmids.txt`` arguments."""
    overrides: dict[str, Path] = {}
    for item in items or []:
        if "=" not in item:
            raise ValueError(f"--gold-pmids must be GENE=/path/to/file, got {item!r}")
        gene, raw_path = item.split("=", 1)
        gene = gene.strip().upper()
        if not gene:
            raise ValueError(f"--gold-pmids must include a gene name, got {item!r}")
        overrides[gene] = Path(raw_path).expanduser()
    return overrides


def load_pmid_scope(path: Path) -> set[str]:
    """Read a newline-delimited exhaustive PMID scope, ignoring comments."""
    if not path.exists():
        raise FileNotFoundError(f"gold PMID scope does not exist: {path}")
    pmids: set[str] = set()
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        value = raw_line.split("#", 1)[0].strip()
        if not value:
            continue
        if not value.isdigit():
            raise ValueError(f"invalid PMID {value!r} in {path}")
        pmids.add(value)
    if not pmids:
        raise ValueError(f"gold PMID scope is empty: {path}")
    return pmids


def _db_sort_key(path: Path) -> tuple[float, int, str]:
    """Prefer newest DB, and within a run prefer the highest vN suffix."""
    mtime = path.stat().st_mtime
    match = path.stem.rsplit("_v", 1)
    version = 0
    if len(match) == 2 and match[1].isdigit():
        version = int(match[1])
    return (mtime, version, str(path))


def find_latest_db(gene: str, results_dir: Path) -> Path | None:
    """Find the newest extraction SQLite database for a gene."""
    gene_dir = results_dir / gene
    if not gene_dir.exists():
        return None
    candidates = [p for p in gene_dir.glob(f"**/{gene}*.db") if p.is_file()]
    if not candidates:
        return None
    return max(candidates, key=_db_sort_key)


def _maybe_adjudication_overlay(
    gene: str,
    live_db: Path | None = None,
    tier: str = "cardiac",
) -> dict[Any, Any]:
    """Load a freshly synced DB overlay, or the legacy opt-in CSV fallback.

    The live database is passed only after a successful sync. The older
    ``GVF_APPLY_ADJUDICATIONS=1`` fallback remains opt-in and defaults to
    ``gene_variant_fetcher_gold_standard/adjudications`` and is overridable with
    ``GVF_ADJUDICATIONS_DIR``. Returns an empty map (a no-op) when disabled or
    the file is absent.
    """
    if live_db is not None:
        overlay = load_adjudication_overlay_db(live_db, gene, tier=tier)
        if overlay:
            print(
                f"[{gene}] applying live Azure adjudication overlay "
                f"({len(overlay)} entries; tier={tier})"
            )
        return overlay
    if os.environ.get("GVF_APPLY_ADJUDICATIONS", "").strip().lower() not in {
        "1",
        "true",
        "yes",
    }:
        return {}
    default_dir = BASE_DIR / "gene_variant_fetcher_gold_standard" / "adjudications"
    adj_dir = recorded_storage_path(
        os.environ.get("GVF_ADJUDICATIONS_DIR") or default_dir
    )
    overlay = load_adjudication_overlay(adj_dir / f"{gene}_review_adjudications.csv")
    if overlay:
        print(f"[{gene}] applying adjudication overlay ({len(overlay)} entries)")
    return overlay


def run_gene_compare(
    *,
    gene: str,
    gold_path: Path,
    db_path: Path,
    outdir: Path,
    variant_match_mode: str = "fuzzy",
    fuzzy_threshold: float = 0.80,
    adjudication_db: Path | None = None,
    adjudication_tier: str = "cardiac",
    trust_tier: str = "trusted",
    curated_pmids: set[str] | None = None,
    paper_exhaustive: bool = False,
) -> dict[str, Any]:
    """Compare one gene's normalized gold input against one extraction DB."""
    gene_outdir = outdir / gene
    excel_df, detected_columns = load_excel_data(gold_path, None, None)

    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        table_info = introspect_sqlite(conn)
        sqlite_df = extract_sqlite_data(conn, table_info, trust_mode=trust_tier)
    finally:
        conn.close()

    gold_aggregated = aggregate_excel_data(excel_df, detected_columns)
    sqlite_aggregated = aggregate_sqlite_data(sqlite_df)
    # Remove both sides. Otherwise withheld predictions become false positive extras.
    if curated_pmids is not None and any(map(held_out, curated_pmids)):
        raise ValueError("Explicit recall scope includes reserved articles")
    rows = compare_data(
        {k: v for k, v in gold_aggregated.items() if not held_out(k[0])},
        {k: v for k, v in sqlite_aggregated.items() if not held_out(k[0])},
        variant_match_mode,
        fuzzy_threshold,
    )
    rows = apply_adjudication_overlay(
        rows,
        _maybe_adjudication_overlay(gene, adjudication_db, adjudication_tier),
    )
    summary = generate_outputs(
        [r for r in rows if not held_out(r.pmid)],
        gene_outdir,
        gold_path,
        db_path,
        curated_pmids=curated_pmids,
        paper_exhaustive=paper_exhaustive,
    )
    return {
        "gene": gene,
        "status": "scored",
        "gold_path": str(gold_path),
        "db_path": str(db_path),
        "outdir": str(gene_outdir),
        "summary": summary,
    }


def combine_recall(scored: list[dict[str, Any]]) -> dict[str, Any]:
    """Sum matched/gold counts over genes for each recall dimension."""
    aggregate: dict[str, Any] = {}
    for metric_name in RECALL_METRICS:
        matched = 0
        gold = 0
        for item in scored:
            metric = item["summary"].get("recall", {}).get(metric_name, {})
            matched += int(metric.get("matched") or 0)
            gold += int(metric.get("gold") or 0)
        aggregate[metric_name] = {
            "matched": matched,
            "gold": gold,
            "recall": matched / gold if gold else None,
        }
    return aggregate


MAE_FIELDS = ("carriers", "affected", "unaffected")


def combine_mae(scored: list[dict[str, Any]]) -> dict[str, Any]:
    """Aggregate rows-mode MAE across genes by summing |err| and N."""
    aggregate: dict[str, Any] = {}
    for field_name in MAE_FIELDS:
        total = 0
        n = 0
        for item in scored:
            mae_block = item.get("summary", {}).get("mae", {}).get(field_name, {})
            total += int(mae_block.get("sum_abs_error") or 0)
            n += int(mae_block.get("n_matched") or 0)
        aggregate[field_name] = {
            "sum_abs_error": total,
            "n_matched": n,
            "mae": (total / n) if n else None,
        }
    return aggregate


def combine_count_error_end_to_end(scored: list[dict[str, Any]]) -> dict[str, Any]:
    """Pool the end-to-end count error (misses=0) across genes.

    Sums |err| and N over every gold row (matched or missed) so the aggregate
    ``mae`` is the honest end-to-end error, not the matched-only MAE. Median/p95
    cannot be recomputed from per-gene summaries without the raw error lists, so
    only the pooled mean, counts, and max-of-maxes are aggregated here; the full
    per-gene distribution stays in each gene's summary.json. Genes whose
    summaries predate this metric contribute nothing.
    """
    aggregate: dict[str, Any] = {}
    for field_name in MAE_FIELDS:
        total = 0
        n = 0
        n_missed = 0
        max_err: int | None = None
        for item in scored:
            block = (
                item.get("summary", {})
                .get("count_error_end_to_end", {})
                .get(field_name, {})
            )
            total += int(block.get("sum_abs_error") or 0)
            n += int(block.get("n") or 0)
            n_missed += int(block.get("n_missed") or 0)
            block_max = block.get("max")
            if block_max is not None:
                max_err = block_max if max_err is None else max(max_err, block_max)
        aggregate[field_name] = {
            "n": n,
            "n_missed": n_missed,
            "sum_abs_error": total,
            "mae": (total / n) if n else None,
            "max": max_err,
        }
    return aggregate


def combine_precision(scored: list[dict[str, Any]]) -> dict[str, Any]:
    """Aggregate the curated-PMID-restricted precision metric across genes.

    Sums the per-gene numerator (matched DB rows) and denominator components
    (matched DB rows + extra DB rows on gold PMIDs), then recomputes the
    ratio. It is clean precision only when every contributing block is marked
    paper-exhaustive; otherwise it remains an extra-rows-relative-to-gold rate
    / false-positive upper bound. Genes whose summaries predate this metric
    contribute nothing.
    """
    matched_db = 0
    extra_on_gold_pmids = 0
    counted_extra_on_gold_pmids = 0
    curated_pmids = 0
    by_layer: dict[str, dict[str, int]] = {}
    precision_blocks: list[dict[str, Any]] = []
    for item in scored:
        block = item.get("summary", {}).get("precision", {})
        if block:
            precision_blocks.append(block)
        curated_pmids += int(block.get("curated_pmids") or 0)
        matched_db += int(block.get("matched_db") or 0)
        extra_on_gold_pmids += int(block.get("extra_on_gold_pmids") or 0)
        counted_extra_on_gold_pmids += int(
            block.get("counted_extra_on_gold_pmids") or 0
        )
        for raw_layer, layer_block in (block.get("by_source_layer") or {}).items():
            layer = normalize_source_layer(raw_layer) or "llm_text"
            acc = by_layer.setdefault(
                layer,
                {
                    "matched_db": 0,
                    "extra_on_gold_pmids": 0,
                    "counted_extra_on_gold_pmids": 0,
                },
            )
            acc["matched_db"] += int(layer_block.get("matched_db") or 0)
            acc["extra_on_gold_pmids"] += int(
                layer_block.get("extra_on_gold_pmids") or 0
            )
            acc["counted_extra_on_gold_pmids"] += int(
                layer_block.get("counted_extra_on_gold_pmids") or 0
            )
    denominator = matched_db + extra_on_gold_pmids
    counted_denominator = matched_db + counted_extra_on_gold_pmids
    layer_out: dict[str, dict[str, Any]] = {}
    for layer, block in sorted(by_layer.items()):
        layer_matched = block["matched_db"]
        layer_extra = block["extra_on_gold_pmids"]
        layer_counted = block["counted_extra_on_gold_pmids"]
        layer_out[layer] = {
            **block,
            "precision_vs_gold_pmids": (
                layer_matched / (layer_matched + layer_extra)
                if layer_matched + layer_extra
                else None
            ),
            "precision_vs_counted_gold_pmids": (
                layer_matched / (layer_matched + layer_counted)
                if layer_matched + layer_counted
                else None
            ),
        }
    paper_exhaustive = bool(precision_blocks) and all(
        block.get("paper_exhaustive") is True for block in precision_blocks
    )
    return {
        "curated_pmids": curated_pmids,
        "paper_exhaustive": paper_exhaustive,
        "matched_db": matched_db,
        "extra_on_gold_pmids": extra_on_gold_pmids,
        "counted_extra_on_gold_pmids": counted_extra_on_gold_pmids,
        "precision_vs_gold_pmids": (matched_db / denominator) if denominator else None,
        "precision_vs_counted_gold_pmids": (
            matched_db / counted_denominator if counted_denominator else None
        ),
        "by_source_layer": layer_out,
        "note": (
            (
                "Paper-exhaustive precision restricted to the explicit curated "
                "PMID sets. Every unmatched DB row on those papers is an extra, "
                "including rows on papers curated as NONE. "
            )
            if paper_exhaustive
            else (
                "Upper bound on false-positive rate, restricted to gold-curated "
                "PMIDs. Gold is a curator-selected subset, not paper-exhaustive, "
                "so 'extra' DB rows on gold PMIDs may still be true positives the "
                "curator omitted. "
            )
        )
        + (
            "counted_extra_on_gold_pmids is a secondary view restricted to extra "
            "rows carrying extracted counts."
            if paper_exhaustive
            else (
                "counted_extra_on_gold_pmids restricts that denominator to extra "
                "rows carrying extracted counts. These are extra-rows-relative-to-"
                "gold rates, NOT clean precision."
            )
        ),
    }


def combine_fbeta(
    aggregate_recall: dict[str, Any],
    aggregate_precision: dict[str, Any] | None,
    *,
    metric: str = "unique_variants",
    beta: float = 2.0,
) -> dict[str, Any]:
    """F-beta for the headline metric from aggregate recall + the precision proxy.

    A flat recall target invites Goodhart's Law — a pipeline can hit it by
    over-extracting and tanking precision. Pairing recall with precision via an
    F-beta (beta=2 weights recall 2x precision) is the more defensible
    north-star. Precision here is either paper-exhaustive or the
    gold-PMID-restricted proxy. In proxy mode it is a LOWER bound on true
    precision (some "extra" rows are real positives the curator omitted), so
    ``fbeta_vs_gold_pmids`` is a CONSERVATIVE lower bound.
    Returns ``{}`` when either input is unavailable.
    """
    recall_block = (aggregate_recall or {}).get(metric) or {}
    recall = recall_block.get("recall")
    precision = (aggregate_precision or {}).get("precision_vs_gold_pmids")
    if recall is None or precision is None:
        return {}
    b2 = beta * beta
    denom = (b2 * precision) + recall
    fbeta = ((1 + b2) * precision * recall / denom) if denom else None
    return {
        "metric": metric,
        "beta": beta,
        "recall": recall,
        "precision_vs_gold_pmids": precision,
        "fbeta_vs_gold_pmids": fbeta,
        "paper_exhaustive": bool((aggregate_precision or {}).get("paper_exhaustive")),
        "note": (
            f"F-beta (beta={beta:g}) on the headline metric. "
            + (
                "Precision is paper-exhaustive."
                if (aggregate_precision or {}).get("paper_exhaustive")
                else (
                    "Precision is the gold-PMID-restricted proxy — a LOWER bound "
                    "on true precision — so this F-beta is a CONSERVATIVE lower "
                    "bound."
                )
            )
            + " Pairs recall with a false-positive guard (anti-Goodhart)."
        ),
    }


def target_gap(metric: dict[str, Any], target: float) -> int | None:
    """Rows needed to reach target recall for one metric."""
    gold = int(metric.get("gold") or 0)
    matched = int(metric.get("matched") or 0)
    if gold == 0:
        return None
    needed = math.ceil(gold * target)
    return max(0, needed - matched)


def build_run_summary(
    *,
    gene_results: list[dict[str, Any]],
    aggregate_recall: dict[str, Any],
    aggregate_mae: dict[str, Any] | None = None,
    aggregate_count_error_end_to_end: dict[str, Any] | None = None,
    aggregate_precision: dict[str, Any] | None = None,
    aggregate_f1: dict[str, Any] | None = None,
    aggregate_fbeta: dict[str, Any] | None = None,
    manifest: dict[str, Any],
    target: float,
) -> dict[str, Any]:
    return {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "target_recall": target,
        "aggregate_recall": aggregate_recall,
        "aggregate_target_gaps": {
            name: target_gap(metric, target)
            for name, metric in aggregate_recall.items()
        },
        "aggregate_mae": aggregate_mae or {},
        "aggregate_count_error_end_to_end": aggregate_count_error_end_to_end or {},
        "aggregate_precision": aggregate_precision or {},
        "aggregate_f1": aggregate_f1 or {},
        "aggregate_fbeta": aggregate_fbeta or {},
        "gene_results": gene_results,
        "gold_manifest_generated_at_utc": manifest.get("generated_at_utc"),
    }


def write_run_summary(summary: dict[str, Any], outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / "summary.json").open("w") as f:
        json.dump(summary, f, indent=2)
    write_markdown_summary(summary, outdir / "report.md")


def write_disagreement_artifacts(
    *,
    outdir: Path,
    gene_results: list[dict[str, Any]],
    results_dir: Path,
    gold_dir: Path,
) -> dict[str, Any]:
    """Write paper-level disagreement artifacts used to choose replay fixtures."""
    db_paths = {
        str(item["gene"]).upper(): Path(item["db_path"])
        for item in gene_results
        if item.get("status") == "scored" and item.get("db_path")
    }
    rows = build_paper_disagreement_rows(
        recall_score=outdir,
        db_paths_by_gene=db_paths,
        gold_dir=gold_dir / "normalized",
        results_dir=results_dir,
    )
    report_path = outdir / "paper_disagreement_report.csv"
    selected_path = outdir / "extraction_regression_cases.csv"
    markdown_path = outdir / "extraction_regression_cases.md"
    rows = [r for r in rows if not held_out(r["pmid"])]
    selected = select_regression_cases(rows)

    write_csv_rows(rows, REPORT_FIELDS, report_path)
    write_csv_rows(selected, REPORT_FIELDS, selected_path)
    write_regression_cases_markdown(
        selected,
        markdown_path,
        title="Available-Source Extraction Regression Cases",
    )
    return {
        "paper_disagreement_report": str(report_path),
        "extraction_regression_cases": str(selected_path),
        "extraction_regression_cases_markdown": str(markdown_path),
        "paper_disagreement_rows": len(rows),
        "selected_regression_cases": len(selected),
    }


def _format_pct(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.1%}"


def write_markdown_summary(summary: dict[str, Any], output_path: Path) -> None:
    lines = [
        "# Multi-Gene Recall Report",
        "",
        f"Evaluation scope is {summary.get('evaluation_scope', 'unspecified')}.",
        "",
        f"- Generated: `{summary['generated_at_utc']}`",
        f"- Target recall: `{summary['target_recall']:.0%}`",
        f"- Count projection: `{summary.get('trust_tier', 'trusted')}`",
        f"- Review gold sync: `{(summary.get('review_gold_sync') or {}).get('status', 'not_recorded')}`",
        "",
        "## Aggregate Recall",
        "",
        "| Metric | Matched / Gold | Recall | Gap to Target |",
        "|--------|----------------|--------|---------------|",
    ]
    gaps = summary.get("aggregate_target_gaps", {})
    for name, metric in summary.get("aggregate_recall", {}).items():
        lines.append(
            f"| {name} | {metric.get('matched', 0)}/{metric.get('gold', 0)} | "
            f"{_format_pct(metric.get('recall'))} | {gaps.get(name, 'n/a')} |"
        )

    mae = summary.get("aggregate_mae") or {}
    if any(block.get("n_matched") for block in mae.values()):
        lines.extend(
            [
                "",
                "## Aggregate Rows-Mode MAE",
                "",
                "Mean absolute error on matched-variant rows (lower is better; target → 0).",
                "",
                "| Field | sum \\|err\\| / N matched | MAE |",
                "|-------|---------|-----|",
            ]
        )
        for field_name in MAE_FIELDS:
            block = mae.get(field_name, {})
            mae_val = block.get("mae")
            lines.append(
                f"| {field_name} | {block.get('sum_abs_error', 0)} / {block.get('n_matched', 0)} | "
                f"{'n/a' if mae_val is None else f'{mae_val:.3f}'} |"
            )

    e2e = summary.get("aggregate_count_error_end_to_end") or {}
    if any(block.get("n") for block in e2e.values()):
        lines.extend(
            [
                "",
                "## Aggregate End-to-End Count Error",
                "",
                "Error over EVERY gold row with a missed variant counted as an "
                "extracted 0 (not just matched rows). Reads higher than rows-mode "
                "MAE above by design — it is not flattered by skipping hard "
                "variants. Per-gene median/p95 live in each gene's summary.json.",
                "",
                "| Field | sum \\|err\\| / N gold | end-to-end MAE | of which missed | max |",
                "|-------|---------|-----|-----|-----|",
            ]
        )
        for field_name in MAE_FIELDS:
            block = e2e.get(field_name, {})
            mae_val = block.get("mae")
            max_val = block.get("max")
            lines.append(
                f"| {field_name} | {block.get('sum_abs_error', 0)} / {block.get('n', 0)} | "
                f"{'n/a' if mae_val is None else f'{mae_val:.3f}'} | "
                f"{block.get('n_missed', 0)} | {'n/a' if max_val is None else max_val} |"
            )

    precision = summary.get("aggregate_precision") or {}
    if precision.get("matched_db") or precision.get("extra_on_gold_pmids"):
        pvg = precision.get("precision_vs_gold_pmids")
        pcg = precision.get("precision_vs_counted_gold_pmids")
        lines.extend(
            [
                "",
                (
                    "## Aggregate Paper-Exhaustive Precision"
                    if precision.get("paper_exhaustive")
                    else "## Aggregate Precision (counted extras vs gold PMIDs)"
                ),
                "",
                (
                    "Raw paper-exhaustive precision over every explicitly curated "
                    "PMID is the headline. Counted-extra precision is a secondary "
                    "count-bearing view."
                    if precision.get("paper_exhaustive")
                    else (
                        "Extra-rows-relative-to-gold rate, restricted to gold-curated "
                        "PMIDs. Headline precision uses only count-bearing extra rows; "
                        "the raw gold-PMID rate is a loose false-positive upper bound "
                        "dominated by zero-count variant mentions."
                    )
                ),
                "",
                (
                    "| Matched DB rows | Counted extra rows | "
                    "precision_vs_counted_gold_pmids | Extra DB rows on gold PMIDs | "
                    + (
                        "paper-exhaustive precision_vs_gold_pmids |"
                        if precision.get("paper_exhaustive")
                        else "loose precision_vs_gold_pmids |"
                    )
                ),
                "|-----------------|--------------------|--------------------------------|-----------------------------|-------------------------------|",
                f"| {precision.get('matched_db', 0)} | "
                f"{precision.get('counted_extra_on_gold_pmids', 0)} | "
                f"{_format_pct(pcg)} | "
                f"{precision.get('extra_on_gold_pmids', 0)} | {_format_pct(pvg)} |",
            ]
        )
        by_layer = precision.get("by_source_layer") or {}
        if by_layer:
            lines.extend(
                [
                    "",
                    "| Source layer | Matched DB rows | Extra rows | Counted extra rows | precision_vs_gold_pmids | precision_vs_counted_gold_pmids |",
                    "|--------------|-----------------|------------|--------------------|-------------------------|--------------------------------|",
                ]
            )
            for layer, block in sorted(by_layer.items()):
                lines.append(
                    f"| {layer} | {block.get('matched_db', 0)} | "
                    f"{block.get('extra_on_gold_pmids', 0)} | "
                    f"{block.get('counted_extra_on_gold_pmids', 0)} | "
                    f"{_format_pct(block.get('precision_vs_gold_pmids'))} | "
                    f"{_format_pct(block.get('precision_vs_counted_gold_pmids'))} |"
                )

    f1 = summary.get("aggregate_f1") or {}
    f2 = summary.get("aggregate_fbeta") or {}
    if f1 or f2:
        lines.extend(
            [
                "",
                "## Aggregate F-Scores",
                "",
                "| Metric | Value |",
                "|--------|-------|",
                f"| F1 | {_format_pct(f1.get('fbeta_vs_gold_pmids'))} |",
                f"| F2 | {_format_pct(f2.get('fbeta_vs_gold_pmids'))} |",
            ]
        )

    lines.extend(["", "## Genes", ""])
    for item in summary.get("gene_results", []):
        status = item.get("status")
        gene = item.get("gene")
        if status != "scored":
            note = item.get("note") or item.get("error") or ""
            lines.append(f"- `{gene}`: `{status}` - {note}")
            continue
        recall = item.get("summary", {}).get("recall", {})
        parts = []
        for metric_name in RECALL_METRICS:
            metric = recall.get(metric_name, {})
            parts.append(f"{metric_name} {_format_pct(metric.get('recall'))}")
        lines.append(
            f"- `{gene}`: scored from `{item.get('db_path')}`; " + ", ".join(parts)
        )
    lines.append("")

    artifacts = summary.get("disagreement_artifacts")
    if artifacts:
        lines.extend(
            [
                "## Paper-Level Disagreement",
                "",
                f"- Full report: `{artifacts.get('paper_disagreement_report')}`",
                f"- Regression cases: `{artifacts.get('extraction_regression_cases')}`",
                f"- Markdown review table: `{artifacts.get('extraction_regression_cases_markdown')}`",
                f"- Selected cases: `{artifacts.get('selected_regression_cases')}`",
                "",
            ]
        )
    elif summary.get("disagreement_artifacts_error"):
        lines.extend(
            [
                "## Paper-Level Disagreement",
                "",
                f"- Report generation failed: `{summary['disagreement_artifacts_error']}`",
                "",
            ]
        )

    with output_path.open("w") as f:
        f.write("\n".join(lines))


def print_scorecard(summary: dict[str, Any]) -> None:
    print()
    print("GVF MULTI-GENE RECALL")
    print("Evaluation scope", summary.get("evaluation_scope", "unspecified"))
    print(f"Generated: {summary['generated_at_utc']}")
    print(f"Target: {summary['target_recall']:.0%}")
    review_sync = summary.get("review_gold_sync") or {}
    print(
        "Review gold: "
        f"{review_sync.get('status', 'not_recorded')}"
        + (
            f" ({review_sync.get('record_count')} records, "
            f"revision {str(review_sync.get('dataset_revision') or '')[:12]})"
            if review_sync.get("status") == "synced"
            else ""
        )
    )
    print()
    print("Aggregate")
    for name, metric in summary.get("aggregate_recall", {}).items():
        gap = summary.get("aggregate_target_gaps", {}).get(name)
        gap_text = "n/a" if gap is None else str(gap)
        print(
            f"  {name:16s} "
            f"{metric.get('matched', 0):>5}/{metric.get('gold', 0):<5} "
            f"{_format_pct(metric.get('recall')):>7} "
            f"gap_to_target={gap_text}"
        )
    f1 = summary.get("aggregate_f1") or {}
    f2 = summary.get("aggregate_fbeta") or {}
    if f1 or f2:
        print(
            f"  F1={_format_pct(f1.get('fbeta_vs_gold_pmids'))} "
            f"F2={_format_pct(f2.get('fbeta_vs_gold_pmids'))}"
        )

    mae = summary.get("aggregate_mae") or {}
    if any(block.get("n_matched") for block in mae.values()):
        print()
        print("MAE (rows-mode, matched only; lower is better)")
        for field_name in MAE_FIELDS:
            block = mae.get(field_name, {})
            mae_val = block.get("mae")
            mae_text = "n/a" if mae_val is None else f"{mae_val:.3f}"
            print(
                f"  {field_name:16s} "
                f"sum|err|={block.get('sum_abs_error', 0):>5}  "
                f"n={block.get('n_matched', 0):<5} "
                f"MAE={mae_text}"
            )

    precision = summary.get("aggregate_precision") or {}
    if precision.get("matched_db") or precision.get("extra_on_gold_pmids"):
        print()
        print(
            "Precision (raw paper-exhaustive headline; counted-extra secondary)"
            if precision.get("paper_exhaustive")
            else "Precision (counted extras headline; raw gold-PMID rate is loose)"
        )
        print(
            f"  matched_db={precision.get('matched_db', 0):>5}  "
            f"counted_extra_on_gold_pmids="
            f"{precision.get('counted_extra_on_gold_pmids', 0):<5} "
            f"precision_vs_counted_gold_pmids="
            f"{_format_pct(precision.get('precision_vs_counted_gold_pmids'))}"
            f" loose_precision_vs_gold_pmids="
            f"{_format_pct(precision.get('precision_vs_gold_pmids'))}"
            f" extra_on_gold_pmids={precision.get('extra_on_gold_pmids', 0):<5} "
        )
    print()
    print("Genes")
    for item in summary.get("gene_results", []):
        gene = item.get("gene")
        status = item.get("status")
        if status != "scored":
            print(f"  {gene:8s} {status}: {item.get('note') or item.get('error')}")
            continue
        recall = item.get("summary", {}).get("recall", {})
        row_recall = recall.get("variant_rows", {}).get("recall")
        unique_recall = recall.get("unique_variants", {}).get("recall")
        pmid_recall = recall.get("pmids", {}).get("recall")
        print(
            f"  {gene:8s} scored "
            f"pmids={_format_pct(pmid_recall)} "
            f"variant_rows={_format_pct(row_recall)} "
            f"unique_variants={_format_pct(unique_recall)}"
        )
    print()


def log_metrics(summary: dict[str, Any], notes: str = "") -> None:
    METRICS_DIR.mkdir(exist_ok=True)
    entry = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "notes": notes,
        "summary": summary,
    }
    with HISTORY_FILE.open("a") as f:
        f.write(json.dumps(entry) + "\n")
    print(f"Metrics logged to {HISTORY_FILE}")


def run_tests() -> int:
    """Run the offline bounded end-to-end wiring test under tests/recall/."""
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "tests/recall/", "-v", "--tb=short"],
        cwd=str(BASE_DIR),
        check=False,
    )
    return result.returncode


def selected_genes(
    requested: list[str] | None,
    gold_inputs: dict[str, Path],
    manifest: dict[str, Any],
) -> list[str]:
    if requested:
        return requested
    genes = set(gold_inputs)
    genes.update((manifest.get("genes") or {}).keys())
    return sorted(g.upper() for g in genes)


def build_gene_results(
    *,
    genes: list[str],
    gold_inputs: dict[str, Path],
    db_overrides: dict[str, Path],
    results_dir: Path,
    outdir: Path,
    manifest: dict[str, Any],
    variant_match_mode: str,
    fuzzy_threshold: float,
    adjudication_db: Path | None = None,
    adjudication_tier: str = "cardiac",
    trust_tier: str = "trusted",
    gold_pmid_overrides: dict[str, Path] | None = None,
    paper_exhaustive: bool = False,
) -> list[dict[str, Any]]:
    gene_results: list[dict[str, Any]] = []
    manifest_genes = manifest.get("genes") or {}
    gold_pmid_overrides = gold_pmid_overrides or {}

    for gene in genes:
        gold_path = gold_inputs.get(gene)
        if gold_path is None:
            note = (manifest_genes.get(gene) or {}).get(
                "note", "No normalized per-PMID recall input found."
            )
            gene_results.append({"gene": gene, "status": "missing_gold", "note": note})
            continue

        db_path = db_overrides.get(gene) or find_latest_db(gene, results_dir)
        if db_path is None:
            gene_results.append(
                {
                    "gene": gene,
                    "status": "missing_db",
                    "gold_path": str(gold_path),
                    "note": f"No {gene}*.db found under {results_dir / gene}",
                }
            )
            continue
        if not db_path.exists():
            gene_results.append(
                {
                    "gene": gene,
                    "status": "missing_db",
                    "gold_path": str(gold_path),
                    "db_path": str(db_path),
                    "note": "Configured DB path does not exist.",
                }
            )
            continue

        try:
            gene_results.append(
                run_gene_compare(
                    gene=gene,
                    gold_path=gold_path,
                    db_path=db_path,
                    outdir=outdir,
                    variant_match_mode=variant_match_mode,
                    fuzzy_threshold=fuzzy_threshold,
                    adjudication_db=adjudication_db,
                    adjudication_tier=adjudication_tier,
                    trust_tier=trust_tier,
                    curated_pmids=(
                        load_pmid_scope(gold_pmid_overrides[gene])
                        if gene in gold_pmid_overrides
                        else None
                    ),
                    paper_exhaustive=paper_exhaustive,
                )
            )
        except Exception as exc:  # noqa: BLE001
            logger.exception("Recall comparison failed for %s", gene)
            gene_results.append(
                {
                    "gene": gene,
                    "status": "error",
                    "gold_path": str(gold_path),
                    "db_path": str(db_path),
                    "error": str(exc),
                }
            )

    return gene_results


def main() -> int:
    parser = argparse.ArgumentParser(description="GVF multi-gene recall suite")
    parser.add_argument(
        "--gold-dir",
        type=Path,
        default=DEFAULT_GOLD_DIR,
        help="Gold-standard package root containing normalized/*_recall_input.csv",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR,
        help="Root results directory to search for GENE*.db files",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=METRICS_DIR / "current",
        help="Output directory for recall reports",
    )
    parser.add_argument(
        "--genes",
        help="Comma-separated gene list. Default: genes from gold inputs and manifest.",
    )
    parser.add_argument(
        "--db",
        action="append",
        help="Override a gene DB path, e.g. --db KCNQ1=/path/KCNQ1.db",
    )
    parser.add_argument(
        "--gold-pmids",
        action="append",
        help=(
            "Explicit curated PMID scope, e.g. --gold-pmids "
            "BRCA2=/path/BRCA2_pmids.txt. Required to keep NONE papers in the "
            "precision denominator."
        ),
    )
    parser.add_argument(
        "--gold-paper-exhaustive",
        action="store_true",
        help=(
            "Declare that every target variant was curated on each PMID in "
            "--gold-pmids, so the raw gold-PMID rate is clean precision."
        ),
    )
    parser.add_argument(
        "--variant-match-mode",
        choices=["exact", "fuzzy"],
        default="fuzzy",
        help="Variant matching mode passed to cli.compare_variants",
    )
    parser.add_argument(
        "--fuzzy-threshold",
        type=float,
        default=0.80,
        help="Minimum fuzzy similarity passed to cli.compare_variants",
    )
    parser.add_argument(
        "--target",
        type=float,
        default=TARGET_RECALL,
        help="Target recall used for gap calculations",
    )
    parser.add_argument(
        "--trust-tier",
        choices=["trusted", "all"],
        default="trusted",
        help=(
            "Score the trusted field projection or raw counts for diagnostics "
            "(default: %(default)s)."
        ),
    )
    parser.add_argument(
        "--skip-disagreement-artifacts",
        action="store_true",
        help=(
            "Skip source-backed paper disagreement reports for a hermetic "
            "metric-only rescore; aggregate scoring is unchanged."
        ),
    )
    parser.add_argument("--score", action="store_true", help="Score only; skip pytest")
    parser.add_argument(
        "--review-gold-sync",
        choices=["auto", "required", "off"],
        default="auto",
        help=(
            "Pull current lead-approved adjudications from Azure before scoring. "
            "auto syncs when GVF_REVIEW_GOLD_TOKEN is set; required fails closed "
            "without a fresh sync; off disables the live source (default: %(default)s)."
        ),
    )
    parser.add_argument(
        "--review-gold-url",
        default=os.environ.get("GVF_REVIEW_GOLD_URL", DEFAULT_REVIEW_GOLD_URL),
        help="Variant Browser live-gold endpoint (default: %(default)s).",
    )
    parser.add_argument(
        "--review-gold-db",
        type=Path,
        default=DEFAULT_REVIEW_GOLD_DB,
        help="Local SQLite cache populated by the live sync (default: %(default)s).",
    )
    parser.add_argument(
        "--review-gold-tier",
        default="cardiac",
        help=(
            "Named gold tier used for gene selection and adjudication overlays. "
            "Built-ins: cardiac, all, noncardiac; custom tiers live in the cache "
            "(default: %(default)s)."
        ),
    )
    parser.add_argument(
        "--review-gold-timeout",
        type=int,
        default=30,
        help="Live gold request timeout in seconds (default: %(default)s).",
    )
    parser.add_argument("--log", action="store_true", help="Append score to history")
    parser.add_argument("--notes", default="", help="Notes for --log")
    parser.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        default="INFO",
    )
    args = parser.parse_args()

    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
    )

    try:
        db_overrides = parse_db_overrides(args.db)
        gold_pmid_overrides = parse_gold_pmid_overrides(args.gold_pmids)
        if any(
            held_out(p)
            for scope in gold_pmid_overrides.values()
            for p in load_pmid_scope(scope)
        ):
            parser.error("Explicit recall scope includes reserved articles")
    except ValueError as exc:
        parser.error(str(exc))
    if args.gold_paper_exhaustive and not gold_pmid_overrides:
        parser.error("--gold-paper-exhaustive requires at least one --gold-pmids")

    gold_dir = args.gold_dir.expanduser()
    results_dir = args.results_dir.expanduser()
    outdir = args.outdir.expanduser()

    review_gold_sync: dict[str, Any] = {"mode": args.review_gold_sync}
    adjudication_db: Path | None = None
    if args.review_gold_sync != "off":
        token = os.environ.get("GVF_REVIEW_GOLD_TOKEN", "")
        if token:
            from scripts.ingest_review_adjudications import (
                GoldSyncError,
                sync_live_gold,
            )

            try:
                state = sync_live_gold(
                    source_url=args.review_gold_url,
                    token=token,
                    cache_db=args.review_gold_db.expanduser(),
                    results_dir=results_dir,
                    db_overrides=db_overrides,
                    timeout_s=args.review_gold_timeout,
                )
            except GoldSyncError as exc:
                review_gold_sync.update({"status": "failed", "error": str(exc)})
                if args.review_gold_sync == "required":
                    parser.error(f"required review-gold sync failed: {exc}")
                logger.warning(
                    "Live review-gold sync failed; adjudications will not be applied: %s",
                    exc,
                )
            else:
                adjudication_db = args.review_gold_db.expanduser()
                review_gold_sync.update(
                    {
                        "status": "synced",
                        "source_url": state["source_url"],
                        "dataset_revision": state["dataset_revision"],
                        "record_count": state["record_count"],
                        "generated_at": state["generated_at"],
                        "cache_db": state["cache_db"],
                        "tier_counts": state["tier_counts"],
                        "excluded_record_count": state["excluded_count"],
                        "changes": {
                            "added": state["added_count"],
                            "updated": state["updated_count"],
                            "removed": state["removed_count"],
                        },
                    }
                )
        elif args.review_gold_sync == "required":
            parser.error("--review-gold-sync required needs GVF_REVIEW_GOLD_TOKEN")
        else:
            review_gold_sync["status"] = "skipped_no_token"
    else:
        review_gold_sync["status"] = "disabled"

    gold_inputs = discover_gold_inputs(gold_dir)
    manifest = load_manifest(gold_dir)
    genes = selected_genes(parse_gene_list(args.genes), gold_inputs, manifest)

    from scripts.ingest_review_adjudications import (  # noqa: PLC0415
        GoldSyncError,
        _tier_includes_gene,
        read_gold_tier_definition,
    )

    review_gold_db_path = args.review_gold_db.expanduser()
    try:
        tier_definition = read_gold_tier_definition(
            review_gold_db_path if review_gold_db_path.exists() else None,
            args.review_gold_tier,
        )
        genes_before_tier = list(genes)
        genes = [gene for gene in genes if _tier_includes_gene(tier_definition, gene)]
    except GoldSyncError as exc:
        parser.error(str(exc))
    review_gold_sync.update(
        {
            "tier": tier_definition["name"],
            "tier_description": tier_definition["description"],
            "genes_excluded_by_tier": sorted(set(genes_before_tier) - set(genes)),
        }
    )

    if not genes:
        parser.error(
            f"No genes remain in review-gold tier {tier_definition['name']!r}. "
            f"Expected matching CSVs under {gold_dir / 'normalized'}"
        )

    gene_results = build_gene_results(
        genes=genes,
        gold_inputs=gold_inputs,
        db_overrides=db_overrides,
        results_dir=results_dir,
        outdir=outdir,
        manifest=manifest,
        variant_match_mode=args.variant_match_mode,
        fuzzy_threshold=args.fuzzy_threshold,
        adjudication_db=adjudication_db,
        adjudication_tier=tier_definition["name"],
        trust_tier=args.trust_tier,
        gold_pmid_overrides=gold_pmid_overrides,
        paper_exhaustive=args.gold_paper_exhaustive,
    )
    scored = [item for item in gene_results if item.get("status") == "scored"]
    aggregate_recall = combine_recall(scored)
    aggregate_precision = combine_precision(scored)
    summary = build_run_summary(
        gene_results=gene_results,
        aggregate_recall=aggregate_recall,
        aggregate_mae=combine_mae(scored),
        aggregate_count_error_end_to_end=combine_count_error_end_to_end(scored),
        aggregate_precision=aggregate_precision,
        aggregate_f1=combine_fbeta(aggregate_recall, aggregate_precision, beta=1.0),
        aggregate_fbeta=combine_fbeta(aggregate_recall, aggregate_precision),
        manifest=manifest,
        target=args.target,
    )
    summary["evaluation_scope"] = "development_excluding_cardiac_v1"
    summary["review_gold_sync"] = review_gold_sync
    summary["trust_tier"] = args.trust_tier
    summary["gold_paper_exhaustive"] = args.gold_paper_exhaustive
    summary["gold_pmid_scopes"] = {
        gene: str(path) for gene, path in sorted(gold_pmid_overrides.items())
    }
    if args.skip_disagreement_artifacts:
        summary["disagreement_artifacts_skipped"] = True
    else:
        try:
            summary["disagreement_artifacts"] = write_disagreement_artifacts(
                outdir=outdir,
                gene_results=gene_results,
                results_dir=results_dir,
                gold_dir=gold_dir,
            )
        except Exception as exc:  # noqa: BLE001
            logger.exception("Paper-level disagreement report generation failed")
            summary["disagreement_artifacts_error"] = str(exc)
    write_run_summary(summary, outdir)
    print_scorecard(summary)

    if args.log:
        log_metrics(summary, args.notes)

    if args.score:
        return 0

    return run_tests()


if __name__ == "__main__":
    sys.exit(main())
