#!/usr/bin/env python3
"""One-shot driver: apply every gene-agnostic recall recovery layer in order.

Layers run from DB-observed PMIDs by default. If ``--gold`` is supplied, each
layer is scored so per-layer yield is visible; without gold, recovery still
runs and writes progression/QC artifacts.

  0. baseline    — score the DB as-is (after main extraction + migration)
  1. clinvar     — ingest ClinVar variants citing PMIDs already in the DB
  2. pubtator    — ingest NCBI PubTator3 mutations for PMIDs already in the DB
  3. figures     — vision-LLM figure reader over every PMID with images on disk;
                   with ``EXTRACT_PEDIGREES`` on, pedigree-captioned images go to
                   the pedigree roster reader instead (``--pedigrees``). A
                   harvest with no figure images is a successful empty pass.
  4. v12_merge   — OPT-IN ONLY (``--with-v12 PATH``): copy variants from an
                   older manually-curated DB. Refuses by default because the
                   v12 baseline was only ever produced for KCNH2 and is NOT
                   cold-start capability.

A child step that fails (a layer script or its scoring run exits nonzero, or a
requested v12 merge is refused) is recorded under ``failures`` in
progression.json, and the driver exits ``EXIT_LAYER_FAILURES`` after writing
every progression artifact, so callers keep the partial progression but never
read it as a complete recovery pass.

Usage::

    # KCNH2 — opt in to the consolidated baseline merge
    python scripts/recall_recovery/run_all_layers.py \\
        --gene KCNH2 \\
        --db /path/to/new-run/KCNH2.db \\
        --gold gene_variant_fetcher_gold_standard/normalized/KCNH2_recall_input.csv \\
        --pmc-dir corpus/KCNH2 \\
        --with-v12 validation_runs/canonical_baseline/KCNH2.db

    # Cold-start/no-gold gene — no v12 path, just runs gene-agnostic layers
    python scripts/recall_recovery/run_all_layers.py \\
        --gene MYGENE \\
        --db results/MYGENE/<timestamp>/MYGENE.db \\
        --pmc-dir results/MYGENE/<timestamp>/pmc_fulltext
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Optional

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from utils.redact import redact_sensitive_text  # noqa: E402

logger = logging.getLogger("run_all_layers")

# Exit status after every progression artifact was written but at least one
# child step failed; progression.json lists them under "failures".
EXIT_LAYER_FAILURES = 3

LAYERS = ("clinvar", "pubtator", "figures")


CHILD_OUTPUT_TAIL_CHARS = 2000
CHILD_SUMMARY_MAX_CHARS = 300


def _exit_error(script: str, result: subprocess.CompletedProcess) -> Optional[str]:
    """Describe a nonzero child exit, or None when the child succeeded."""
    if result.returncode == 0:
        return None
    return f"{script} exited {result.returncode}"


def _summarize_child_output(
    stderr: str, stdout: str, max_chars: int = CHILD_SUMMARY_MAX_CHARS
) -> str:
    """Return the last non-empty line of child stderr (or stdout fallback)."""
    for stream in (stderr, stdout):
        lines = [line.strip() for line in (stream or "").splitlines() if line.strip()]
        if lines:
            line = lines[-1]
            if len(line) > max_chars:
                return "..." + line[-(max_chars - 3) :]
            return line
    return ""


def _child_failure_detail(
    layer: str,
    script: str,
    result: subprocess.CompletedProcess,
    *,
    error: Optional[str] = None,
    tail_chars: int = CHILD_OUTPUT_TAIL_CHARS,
    include_stdout: bool = True,
) -> dict:
    """Build a redacted structured failure record from a failed child subprocess."""
    stderr = redact_sensitive_text((getattr(result, "stderr", "") or "").strip())
    stdout = (
        redact_sensitive_text((getattr(result, "stdout", "") or "").strip())
        if include_stdout
        else ""
    )
    safe_error = redact_sensitive_text(error or f"{script} exited {result.returncode}")
    return {
        "layer": layer,
        "script": script,
        "returncode": result.returncode,
        "error": safe_error,
        "summary": _summarize_child_output(stderr, stdout),
        "stderr_tail": stderr[-tail_chars:],
        "stdout_tail": stdout[-tail_chars:],
        "_stderr": stderr,
        "_stdout": stdout,
    }


def _persist_failure_detail(outdir: Path, detail: dict) -> dict:
    """Persist redacted full captured child output to disk and strip internal keys."""
    record = {k: v for k, v in detail.items() if not k.startswith("_")}
    full_stderr = redact_sensitive_text(detail.get("_stderr") or "")
    full_stdout = redact_sensitive_text(detail.get("_stdout") or "")
    if full_stderr or full_stdout:
        err_dir = outdir / "layer_errors"
        safe_layer = "".join(
            ch if ch.isalnum() or ch in ("-", "_") else "_"
            for ch in str(record.get("layer") or "layer")
        )
        safe_script = "".join(
            ch if ch.isalnum() or ch in ("-", "_") else "_"
            for ch in Path(str(record.get("script") or "child")).stem
        )
        log_path = err_dir / f"{safe_layer}_{safe_script}.log"
        parts: list[str] = []
        if full_stderr:
            parts.append("=== STDERR ===\n" + full_stderr + "\n")
        if full_stdout:
            parts.append("=== STDOUT ===\n" + full_stdout + "\n")
        try:
            err_dir.mkdir(parents=True, exist_ok=True)
            log_path.write_text("\n".join(parts), encoding="utf-8")
            record["log"] = str(log_path)
        except OSError as exc:
            logger.warning("Could not write %s: %s", log_path, exc)
    return record


# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------


def score_layer(
    gene: str,
    db: Path,
    gold: Path,
    outdir: Path,
    *,
    label: str = "scoring",
    failure_details: Optional[list[dict]] = None,
) -> tuple[dict, Optional[str]]:
    """Run the recall suite; return (aggregate-recall dict, error or None)."""
    outdir.mkdir(parents=True, exist_ok=True)
    # The recall suite's --gold-dir is the PACKAGE ROOT (parent of normalized/),
    # not the normalized dir itself.
    if gold.parent.name == "normalized":
        gold_dir = gold.parent.parent
    else:
        gold_dir = gold.parent
    cmd = [
        sys.executable,
        str(REPO_ROOT / "scripts" / "run_recall_suite.py"),
        "--score",
        "--genes",
        gene,
        "--db",
        f"{gene}={db}",
        "--gold-dir",
        str(gold_dir),
        "--outdir",
        str(outdir),
        # Intermediate recovery DBs have not run the canonical trust protocol;
        # compare raw counts so layer deltas do not depend on stale/default tiers.
        "--trust-tier",
        "all",
        # The caller already selected an explicit gene/gold CSV. Production's
        # default "cardiac" review tier would incorrectly reject non-cardiac
        # genes and synthetic fixtures here.
        "--review-gold-tier",
        "all",
        "--review-gold-sync",
        "off",
    ]
    logger.info("score → %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    error = _exit_error("run_recall_suite.py", result)
    if error:
        # Omit scorer stdout from persisted failure artifacts so recall/gold
        # output cannot leak into recovery diagnostics.
        detail = _child_failure_detail(
            label,
            "run_recall_suite.py",
            result,
            error=error,
            include_stdout=False,
        )
        logger.error(
            "run_recall_suite.py failed: %s",
            detail["stderr_tail"] or error,
        )
        if failure_details is not None:
            failure_details.append(detail)
        return {}, error
    summary_path = outdir / "summary.json"
    if not summary_path.exists():
        logger.error("no summary.json under %s", outdir)
        return {}, f"run_recall_suite.py wrote no summary.json under {outdir}"
    data = json.loads(summary_path.read_text())
    agg = data.get("aggregate_recall", {})
    return {k: v.get("recall") for k, v in agg.items() if isinstance(v, dict)}, None


# ---------------------------------------------------------------------------
# Layer runners. Each returns its parsed summary; a failed child also carries
# an "error" string so main() can record it.
# ---------------------------------------------------------------------------


def run_clinvar(gene: str, db: Path, gold: Optional[Path], pmid_source: str) -> dict:
    cmd = [
        sys.executable,
        str(REPO_ROOT / "scripts" / "recall_recovery" / "ingest_clinvar.py"),
        "--gene",
        gene,
        "--db",
        str(db),
        "--pmid-source",
        pmid_source,
    ]
    if gold:
        cmd.extend(["--gold", str(gold)])
    logger.info("clinvar → %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    logger.debug("stdout: %s", redact_sensitive_text(result.stdout))
    error = _exit_error("ingest_clinvar.py", result)
    if error:
        detail = _child_failure_detail(
            "clinvar", "ingest_clinvar.py", result, error=error
        )
        logger.error(
            "ingest_clinvar failed: %s",
            detail["stderr_tail"] or detail["stdout_tail"] or error,
        )
        return {"added": None, "error": error, "failure_detail": detail}
    try:
        return json.loads(result.stdout.strip().splitlines()[-1])
    except Exception:
        return {"added": None}


def run_pubtator(gene: str, db: Path, gold: Optional[Path], pmid_source: str) -> dict:
    cmd = [
        sys.executable,
        str(REPO_ROOT / "scripts" / "recall_recovery" / "ingest_pubtator.py"),
        "--gene",
        gene,
        "--db",
        str(db),
        "--pmid-source",
        pmid_source,
    ]
    if gold:
        cmd.extend(["--gold", str(gold)])
    logger.info("pubtator → %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    logger.debug("stdout: %s", redact_sensitive_text(result.stdout))
    error = _exit_error("ingest_pubtator.py", result)
    if error:
        detail = _child_failure_detail(
            "pubtator", "ingest_pubtator.py", result, error=error
        )
        logger.error(
            "ingest_pubtator failed: %s",
            detail["stderr_tail"] or detail["stdout_tail"] or error,
        )
        return {"added": None, "error": error, "failure_detail": detail}
    try:
        return json.loads(result.stdout.strip().splitlines()[-1])
    except Exception:
        return {"added": None}


def _pedigree_lane_enabled() -> bool:
    """Whether ``EXTRACT_PEDIGREES`` sends pedigree figures to the roster reader.

    Reads the validated setting; falls back to the raw variable (default off)
    only when settings cannot be constructed, so an unrelated invalid setting
    cannot switch a paid vision lane on.
    """
    try:
        from config.settings import get_settings

        return bool(get_settings().extract_pedigrees)
    except Exception:  # noqa: BLE001 - fall back to the raw flag
        from utils.env_utils import get_env_bool

        return get_env_bool("EXTRACT_PEDIGREES", False)


def run_figures(gene: str, db: Path, pmc_dir: Optional[Path], out: Path) -> dict:
    if not pmc_dir or not pmc_dir.is_dir():
        logger.warning("Skipping figures layer — pmc_dir missing: %s", pmc_dir)
        return {"added": None, "skipped": True}
    out.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable,
        str(REPO_ROOT / "scripts" / "extract_figure_variants.py"),
        "--gene",
        gene,
        "--pmc-dir",
        str(pmc_dir),
        "--auto-pmids",
        "--out",
        str(out),
        "--db",
        str(db),
    ]
    if _pedigree_lane_enabled():
        cmd.append("--pedigrees")
    logger.info("figures → %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    logger.debug("stdout (tail): %s", redact_sensitive_text(result.stdout[-600:]))
    error = _exit_error("extract_figure_variants.py", result)
    detail = None
    if error:
        detail = _child_failure_detail(
            "figures", "extract_figure_variants.py", result, error=error
        )
        logger.error(
            "extract_figure_variants failed: %s",
            detail["stderr_tail"] or detail["stdout_tail"] or error,
        )
    summary_path = out / "summary.json"
    info = (
        json.loads(summary_path.read_text())
        if summary_path.exists()
        else {"added": None}
    )
    if error:
        info["error"] = error
        info["failure_detail"] = detail
    return info


def run_v12_merge(gene: str, db: Path, gold: Path, v12_db: Path) -> dict:
    if gene.upper() != "KCNH2":
        logger.error(
            "v12 merge refused for %s — the v12 manually-curated baseline only "
            "exists for KCNH2. Counting it as recall for a different gene would "
            "be mis-leading.",
            gene,
        )
        return {"refused": True, "error": f"v12 merge refused for {gene}"}
    if not v12_db.exists():
        logger.error("v12 db not found: %s", v12_db)
        return {"refused": True, "error": f"v12 db not found: {v12_db}"}
    # Build the gold pmids file the merger expects
    gold_pmids = sorted(
        {r["pmid"] for r in csv.DictReader(open(gold)) if r.get("pmid")}
    )
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tmp:
        tmp.write("\n".join(gold_pmids))
        gold_pmids_path = tmp.name
    cmd = [
        sys.executable,
        str(REPO_ROOT / "scripts" / "recall_recovery" / "merge_v12_db.py"),
        "--v12-db",
        str(v12_db),
        "--target-db",
        str(db),
        "--gold-pmids",
        gold_pmids_path,
    ]
    logger.info("v12_merge → %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    Path(gold_pmids_path).unlink(missing_ok=True)
    info = {"stdout_tail": redact_sensitive_text(result.stdout[-400:])}
    error = _exit_error("merge_v12_db.py", result)
    if error:
        detail = _child_failure_detail(
            "v12_merge", "merge_v12_db.py", result, error=error
        )
        logger.error(
            "merge_v12_db failed: %s",
            detail["stderr_tail"] or detail["stdout_tail"] or error,
        )
        info["error"] = error
        info["failure_detail"] = detail
    return info


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--gene", required=True, help="Gene symbol (e.g. KCNH2, KCNQ1)")
    p.add_argument("--db", required=True, help="Path to the recall SQLite DB")
    p.add_argument(
        "--gold",
        default=None,
        help=(
            "Path to the gold-standard recall CSV. Optional in DB-PMID mode; "
            "when omitted, recovery layers run but per-layer recall scoring is skipped."
        ),
    )
    p.add_argument(
        "--pmc-dir",
        default=None,
        help="pmc_fulltext directory for the figure-reader layer. If omitted, "
        "the figures layer is skipped.",
    )
    p.add_argument(
        "--with-v12",
        default=None,
        help="Path to a v12-style manually-curated DB to merge in. KCNH2-only "
        "and rejected for any other gene. Default: not applied.",
    )
    p.add_argument(
        "--backup",
        action="store_true",
        help="Snapshot the input DB to <DB>.before_layers.db before mutating it.",
    )
    p.add_argument(
        "--outdir",
        default=None,
        help="Where to put per-layer recall reports + summary. Default: "
        "recall_metrics/run_all_layers_{gene}_{timestamp}/",
    )
    p.add_argument(
        "--skip",
        action="append",
        default=[],
        choices=LAYERS,
        help="Layer to skip: clinvar, pubtator, figures",
    )
    p.add_argument(
        "--allow-gold-pmid-enrichment",
        action="store_true",
        help=(
            "Use gold PMIDs as the ClinVar/PubTator query set. This is "
            "evaluation-aided and should not be used for cold-start recall claims."
        ),
    )
    p.add_argument(
        "--no-score",
        action="store_true",
        help="Skip per-layer recall scoring even when --gold is supplied.",
    )
    p.add_argument("--verbose", "-v", action="store_true")
    return p


def main() -> int:
    args = build_parser().parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )

    gene = args.gene.upper()
    db = Path(args.db)
    gold = Path(args.gold) if args.gold else None
    pmc_dir = Path(args.pmc_dir) if args.pmc_dir else None
    v12 = Path(args.with_v12) if args.with_v12 else None
    skip = {s.lower() for s in args.skip}
    pmid_source = "gold" if args.allow_gold_pmid_enrichment else "db"

    if not db.exists():
        sys.exit(f"DB not found: {db}")
    if args.allow_gold_pmid_enrichment and not gold:
        sys.exit("--gold is required with --allow-gold-pmid-enrichment")
    if gold and not gold.exists():
        sys.exit(f"Gold CSV not found: {gold}")
    scoring_enabled = bool(gold and not args.no_score)

    if args.backup:
        backup = db.with_suffix(db.suffix + ".before_layers.db")
        shutil.copy2(db, backup)
        logger.info("Backed up DB → %s", backup)
    else:
        logger.warning(
            "Mutating %s in place without a backup. Pass --backup for turnkey runs.",
            db,
        )

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    outdir = (
        Path(args.outdir)
        if args.outdir
        else (REPO_ROOT / "recall_metrics" / f"run_all_layers_{gene}_{timestamp}")
    )
    outdir.mkdir(parents=True, exist_ok=True)

    progression: list[dict] = []
    failures: list[str] = []
    failure_details: list[dict] = []

    def layer_failed(name: str, info: dict) -> None:
        if info.get("error"):
            failures.append(f"{name} layer: {info['error']}")
            detail = info.get("failure_detail")
            if isinstance(detail, dict):
                failure_details.append(_persist_failure_detail(outdir, detail))

    def record(label: str, extra: Optional[dict] = None) -> None:
        recall: dict = {}
        if scoring_enabled and gold:
            score_details: list[dict] = []
            recall, error = score_layer(
                gene,
                db,
                gold,
                outdir / f"score_{label}",
                label=label,
                failure_details=score_details,
            )
            if error:
                failures.append(f"{label} scoring: {error}")
                for detail in score_details:
                    failure_details.append(_persist_failure_detail(outdir, detail))
        row = {
            "layer": label,
            **{
                k: round(v * 100, 2) if v is not None else None
                for k, v in recall.items()
            },
        }
        if extra:
            row.update(extra)
        progression.append(row)
        logger.info(
            "[%s] %s",
            label,
            {
                k: row[k]
                for k in ("pmids", "variant_rows", "unique_variants")
                if k in row
            },
        )

    record("0_baseline")

    if "clinvar" not in skip:
        info = run_clinvar(gene, db, gold, pmid_source)
        layer_failed("clinvar", info)
        record("1_clinvar", extra={"clinvar_added": info.get("added")})
    if "pubtator" not in skip:
        info = run_pubtator(gene, db, gold, pmid_source)
        layer_failed("pubtator", info)
        record("2_pubtator", extra={"pubtator_added": info.get("added")})
    if "figures" not in skip:
        info = run_figures(gene, db, pmc_dir, outdir / "figure_reads")
        layer_failed("figures", info)
        record("3_figures", extra={"figures_added": info.get("total_db_added")})
    if v12:
        if not gold:
            logger.error("Skipping v12 merge because --gold is required for gold PMIDs")
            failures.append("v12_merge layer: --with-v12 requires --gold")
        else:
            info = run_v12_merge(gene, db, gold, v12)
            layer_failed("v12_merge", info)
            record("4_v12_merge", extra={"v12": str(v12)})

    summary = {
        "gene": gene,
        "db": str(db),
        "gold": str(gold) if gold else None,
        "pmc_dir": str(pmc_dir) if pmc_dir else None,
        "v12_db": str(v12) if v12 else None,
        "skipped": sorted(skip),
        "enrichment_pmid_source": pmid_source,
        "scoring_enabled": scoring_enabled,
        "progression": progression,
        "failures": failures,
        "failure_details": failure_details,
    }
    (outdir / "progression.json").write_text(json.dumps(summary, indent=2))

    # Also dump a CSV
    with (outdir / "progression.csv").open("w", newline="") as f:
        fieldnames = [
            "layer",
            "pmids",
            "variant_rows",
            "unique_variants",
            "patients",
            "affected",
            "unaffected",
            "clinvar_added",
            "pubtator_added",
            "figures_added",
        ]
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for row in progression:
            w.writerow(row)

    print(json.dumps(summary, indent=2))
    if failures:
        for failure in failures:
            logger.error("recovery layer failure: %s", failure)
        return EXIT_LAYER_FAILURES
    return 0


if __name__ == "__main__":
    sys.exit(main())
