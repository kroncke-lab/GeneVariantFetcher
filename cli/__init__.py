"""
CLI tools for GeneVariantFetcher.

Typer commands are registered below. Run `gvf --help` for the current command
list, including extraction, discovery, recovery and dashboard entry points.

Internal helpers (not exposed as Typer commands):
- automated_workflow: Full pipeline runner used by `extract` and `gvf-run`.
- fetch_manager: Post-fetch markdown conversion + Data Scout, available as
  `python -m cli.fetch_manager <paywalled_missing.csv>` for manual work.
"""

import os
from pathlib import Path
from typing import Annotated, Optional

import typer

from cli.automated_workflow import (
    EXIT_INCOMPLETE_IMPORT,
    automated_variant_extraction_workflow,
    migration_failure_message,
)
from cli.audit_paywalls import run_paywall_audit
from cli.discover import discover_command, run_discover
from cli.extract import run_extraction
from cli.gvf_run import (
    SKIP_TOKENS,
    error_text,
    extract_model_problems,
    hide_validation_input,
)
from cli.reharvest import reharvest_command
from cli.scout import run_scout
from utils.bootstrap import initialize_runtime
from utils.local_storage import recorded_storage_path

__all__ = [
    "automated_variant_extraction_workflow",
    "run_scout",
    "run_paywall_audit",
    "run_extraction",
    "run_discover",
    "reharvest_command",
    "app",
]

app = typer.Typer(
    help="GeneVariantFetcher CLI - Tools for extracting genetic variant data from literature"
)


def _read_pmid_file(path: Path) -> list[str]:
    """Read PMIDs from a file, one per line. '#' comments and blank lines ignored."""
    if not path.exists():
        raise typer.BadParameter(f"PMID list file not found: {path}")
    tokens: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        # Allow trailing comments after the PMID (e.g. "12345 # paper title")
        token = line.split("#", 1)[0].strip()
        if token:
            tokens.append(token)
    return tokens


@app.command("manual-downloads")
def manual_downloads_command(
    run_dir: Annotated[
        Path,
        typer.Argument(exists=True, file_okay=False, help="Existing GVF run directory"),
    ],
    incoming: Annotated[
        Optional[Path],
        typer.Option(
            exists=True,
            file_okay=False,
            help="Folder of returned <PMID>.pdf files and optional <PMID>_S1.* supplements",
        ),
    ] = None,
    batch_size: Annotated[
        int, typer.Option(min=1, help="Papers per new volunteer workbook")
    ] = 7,
    access: Annotated[
        str,
        typer.Option(
            help="Choose all, library (institutional access), or browser (publisher verification or denial)"
        ),
    ] = "all",
    retry_blocked: Annotated[
        bool,
        typer.Option(
            "--retry-blocked",
            help="Prepare a batch of previously blocked papers for a helper with different library access",
        ),
    ] = False,
) -> None:
    """Hand articles missed by bulk downloading to a helper, or import their returns."""
    from cli.manual_downloads import MANUAL_QUEUE_CSV, prepare_manual_downloads

    if access not in {"all", "library", "browser"}:
        raise typer.BadParameter(
            "Choose all, library, or browser", param_hint="--access"
        )
    run_dir = run_dir.resolve()
    if not (run_dir / "pmc_fulltext").is_dir():
        raise typer.BadParameter(
            "Expected a GVF run directory containing pmc_fulltext/"
        )
    try:
        result = 0
        if incoming is not None:
            from cli.fetch_manager import run_fetch_manager

            queue = run_dir / MANUAL_QUEUE_CSV
            if not queue.exists():
                prepare_manual_downloads(
                    run_dir,
                    batch_size=batch_size,
                    retry_blocked=retry_blocked,
                    access=access,
                )
            result = run_fetch_manager(queue, incoming=incoming)
        handoff = prepare_manual_downloads(
            run_dir, batch_size=batch_size, retry_blocked=retry_blocked, access=access
        )
        typer.echo(handoff.message)
        receipt = handoff.queue_csv.with_name("manual_source_override.csv")
        if incoming is not None and receipt.is_file():
            typer.echo(f"Converted papers for staged extraction refresh: {receipt}")
    except (OSError, ValueError) as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(1) from exc
    if result:
        raise typer.Exit(result)


def _parse_pmid_arg(arg: str) -> list[str]:
    """Parse a --pmids argument: '@path/to/file.txt' or 'pmid1,pmid2,...'.

    Returns a deduplicated list preserving first-seen order. PMIDs are validated
    as all-digit tokens; non-digit tokens are dropped with no warning so that
    file headers and stray whitespace pass through cleanly.
    """
    if arg.startswith("@"):
        raw_tokens = _read_pmid_file(recorded_storage_path(Path(arg[1:]).expanduser()))
    else:
        raw_tokens = [tok.strip() for tok in arg.split(",")]

    seen: set[str] = set()
    pmids: list[str] = []
    for tok in raw_tokens:
        if tok.isdigit() and tok not in seen:
            seen.add(tok)
            pmids.append(tok)
    return pmids


@app.command("extract")
def extract_command(
    gene: Annotated[str, typer.Argument(help="Gene symbol (e.g., BRCA1, SCN5A, TP53)")],
    email: Annotated[
        str, typer.Option("--email", "-e", help="Your email for NCBI E-utilities")
    ],
    output: Annotated[
        str,
        typer.Option(
            "--output", "-o", help="Output directory for all data and analyses"
        ),
    ],
    max_pmids: Annotated[
        Optional[int],
        typer.Option(
            "--max-pmids",
            help="Cap on the merged discovery PMID set (default: MAX_PAPERS_PER_SOURCE)",
        ),
    ] = None,
    max_downloads: Annotated[
        Optional[int],
        typer.Option(
            "--max-downloads",
            help="Maximum papers to download (default: no limit)",
        ),
    ] = None,
    tier_threshold: Annotated[
        int,
        typer.Option(
            "--tier-threshold",
            help="Threshold for trying next model if first finds fewer variants",
        ),
    ] = 1,
    clinical_triage: Annotated[
        bool,
        typer.Option(
            "--clinical-triage",
            help="Use ClinicalDataTriageFilter for Tier 2 filtering",
        ),
    ] = False,
    auto_synonyms: Annotated[
        bool,
        typer.Option(
            "--auto-synonyms/--no-auto-synonyms",
            help="Automatically discover and use gene synonyms (default: on)",
        ),
    ] = True,
    synonyms: Annotated[
        list[str],
        typer.Option(
            "--synonym",
            help="Manually specify gene synonym (can be used multiple times)",
        ),
    ] = None,
    scout_first: Annotated[
        bool,
        typer.Option(
            "--scout-first",
            help=(
                "Run Data Scout before extraction and write high-value data "
                "zones to <run>/scout_output. Extraction does not read that "
                "directory."
            ),
        ),
    ] = False,
    disease: Annotated[
        str,
        typer.Option(
            "--disease",
            "-d",
            help=(
                "Optional disease term (e.g. 'atrial fibrillation'). When set, "
                "disease clause is appended to PubMed queries and Tier-2 filter "
                "prompt prioritizes original patient/functional data. When omitted, "
                "every ClinGen disease label for the gene scopes the run instead."
            ),
        ),
    ] = None,
    include_all_clinigen_phenotypes: Annotated[
        bool,
        typer.Option(
            "--include-all-clinigen-phenotypes/--target-disease-only",
            help=(
                "Include every ClinGen disease label for the gene in the run "
                "context, even when --disease is set. Use this for phenotype-broad "
                "cold starts where weak or unsupported associations should still "
                "be collected for later adjudication."
            ),
        ),
    ] = False,
    pmids: Annotated[
        str,
        typer.Option(
            "--pmids",
            help=(
                "Skip PubMed/PubMind/EuropePMC discovery AND Tier 1/2 filtering, "
                "running the pipeline on an explicit PMID list (the paper-scope "
                "gate still drops non-human-ortholog papers). Accepts a "
                "comma-separated list (e.g. 12345,67890) or a file path "
                "prefixed with '@' (e.g. @tests/fixtures/pmids/example_pmids.txt). "
                "Lines starting with '#' and blank lines are ignored in files."
            ),
        ),
    ] = None,
    pmid_file: Annotated[
        Path,
        typer.Option(
            "--pmid-file",
            help=(
                "Same effect as '--pmids @file' but as a dedicated flag for "
                "clarity. One PMID per line; lines starting with '#' and blank "
                "lines are ignored. Trailing '# comment' is allowed on PMID "
                "lines. May be combined with --pmids; the union (deduped) is used."
            ),
        ),
    ] = None,
    extraction_top_n: Annotated[
        Optional[int],
        typer.Option(
            "--extraction-top-n",
            help=(
                "Score full-text/abstract candidates before LLM extraction and "
                "submit only the top N first. Use 0 or omit for no priority cap."
            ),
        ),
    ] = None,
    extraction_priority_offset: Annotated[
        int,
        typer.Option(
            "--extraction-priority-offset",
            help=(
                "Skip this many priority-ranked candidates before applying "
                "--extraction-top-n. Use 500 for the next band after a top-500 pilot."
            ),
        ),
    ] = 0,
    extraction_triage_mode: Annotated[
        Optional[str],
        typer.Option(
            "--extraction-triage-mode",
            help=(
                "Optional cheap pre-extraction triage after priority ranking: "
                "'deterministic', 'hybrid', or 'llm'."
            ),
        ),
    ] = None,
    extraction_triage_model: Annotated[
        Optional[str],
        typer.Option(
            "--extraction-triage-model",
            help=(
                "Model for LLM triage, e.g. anthropic/claude-haiku-4-5-20251001. "
                "Defaults to the Tier-2 model."
            ),
        ),
    ] = None,
    extraction_triage_include_defer: Annotated[
        bool,
        typer.Option(
            "--extraction-triage-include-defer/--no-extraction-triage-include-defer",
            help="Also submit triage 'defer' papers to expensive extraction.",
        ),
    ] = False,
    extraction_triage_max_llm: Annotated[
        Optional[int],
        typer.Option(
            "--extraction-triage-max-llm",
            help="Optional cap on LLM triage calls; remaining papers use deterministic triage.",
        ),
    ] = None,
    browser_html_fallback: Annotated[
        Optional[bool],
        typer.Option(
            "--browser-html-fallback/--no-browser-html-fallback",
            help=(
                "Toggle Tier 3.5 browser-based HTML fallback (Playwright) for"
                " papers that fail the publisher-API path but are freely"
                " readable post-embargo. ON by default; pass"
                " --no-browser-html-fallback to disable. When omitted, the"
                " ENABLE_BROWSER_HTML_FALLBACK env var / settings default wins."
            ),
        ),
    ] = None,
    model_provider: Annotated[
        str,
        typer.Option(
            "--model-provider",
            help=(
                "LLM provider for all tiers: 'anthropic', 'azure', or 'openai'."
                " Default: MODEL_PROVIDER, else the provider of the only"
                " configured API key, else 'anthropic'. Per-tier env vars"
                " (TIER2_MODEL, TIER3_MODELS, TABLE_ROUTER_MODEL, VISION_MODEL)"
                " still win."
            ),
        ),
    ] = None,
    verbose: Annotated[
        bool, typer.Option("--verbose", "-v", help="Enable verbose logging")
    ] = False,
):
    """Run the complete automated workflow from gene symbol to extracted variant data."""
    import logging

    from utils.logging_utils import setup_logging

    initialize_runtime()

    if browser_html_fallback is not None:
        os.environ["ENABLE_BROWSER_HTML_FALLBACK"] = (
            "true" if browser_html_fallback else "false"
        )
        # Clear cached settings so the new env var is picked up.
        try:
            from config.settings import get_settings as _get_settings

            _get_settings.cache_clear()
        except Exception:
            pass

    if verbose:
        setup_logging(level=logging.DEBUG)
    else:
        setup_logging(level=logging.INFO)

    # If --model-provider was supplied, push it into the env BEFORE the
    # workflow runs so settings.get_*_model() picks the right tier defaults.
    # Reset any cached Settings so the next get_settings() re-reads env.
    if model_provider:
        provider_normalized = model_provider.strip().lower()
        valid_providers = {"azure", "anthropic", "openai"}
        if provider_normalized not in valid_providers:
            typer.echo(
                f"⚠️  ERROR: --model-provider must be one of {sorted(valid_providers)},"
                f" got '{model_provider}'",
                err=True,
            )
            raise typer.Exit(1)
        os.environ["MODEL_PROVIDER"] = provider_normalized
        from config.settings import reset_settings_cache

        reset_settings_cache()

    # The provider and each stage's model resolve as they do for the gvf-run
    # doctor: MODEL_PROVIDER (or --model-provider), else the only configured
    # provider, else Anthropic. Every stage this command runs (Tier 2 filtering
    # unless PMIDs are given, LLM triage of a priority pass, extraction) must
    # have its provider's credentials. --email is this run's NCBI_EMAIL, as in
    # gvf-run, so the configuration validates with the address given here.
    os.environ["NCBI_EMAIL"] = email
    from config.settings import reset_settings_cache

    reset_settings_cache()
    problems = extract_model_problems(
        explicit_pmids=bool(pmids or pmid_file),
        extraction_top_n=extraction_top_n,
        triage_mode=extraction_triage_mode,
        triage_model=extraction_triage_model,
        triage_max_llm=extraction_triage_max_llm,
    )
    for problem in problems:
        typer.echo(f"⚠️  ERROR: {problem}", err=True)
    if problems:
        raise typer.Exit(1)

    explicit_pmids: list[str] | None = None
    if pmids or pmid_file:
        merged: list[str] = []
        seen: set[str] = set()
        if pmids:
            for p in _parse_pmid_arg(pmids):
                if p not in seen:
                    seen.add(p)
                    merged.append(p)
        if pmid_file:
            for tok in _read_pmid_file(pmid_file.expanduser()):
                if tok.isdigit() and tok not in seen:
                    seen.add(tok)
                    merged.append(tok)
        explicit_pmids = merged
        if not explicit_pmids:
            sources = []
            if pmids:
                sources.append(f"--pmids={pmids!r}")
            if pmid_file:
                sources.append(f"--pmid-file={str(pmid_file)!r}")
            typer.echo(
                f"⚠️  ERROR: explicit PMID list is empty after parsing "
                f"{', '.join(sources)}",
                err=True,
            )
            raise typer.Exit(1)
        typer.echo(
            f"📋 Using {len(explicit_pmids)} explicit PMIDs; discovery and "
            f"Tier 1/2 filtering will be skipped."
        )

    try:
        summary = automated_variant_extraction_workflow(
            gene_symbol=gene,
            email=email,
            output_dir=output,
            max_pmids=max_pmids,
            max_papers_to_download=max_downloads,
            tier_threshold=tier_threshold,
            use_clinical_triage=clinical_triage,
            auto_synonyms=auto_synonyms,
            synonyms=synonyms or [],
            scout_first=scout_first,
            disease=disease,
            include_all_clinigen_phenotypes=include_all_clinigen_phenotypes,
            pmids=explicit_pmids,
            extraction_top_n=extraction_top_n,
            extraction_priority_offset=extraction_priority_offset,
            extraction_triage_mode=extraction_triage_mode,
            extraction_triage_model=extraction_triage_model,
            extraction_triage_include_defer=extraction_triage_include_defer,
            extraction_triage_max_llm=extraction_triage_max_llm,
        )
    except KeyboardInterrupt:
        typer.echo("\n⚠️  Workflow interrupted by user", err=True)
        raise typer.Exit(1)
    except Exception as e:
        typer.echo(f"\n❌ Workflow failed with error: {error_text(e)}", err=True)
        raise typer.Exit(1)

    # A failed or incomplete SQLite import exits 3, as it does for gvf-run and
    # the migration CLI, whether the workflow then reported failure or not; 1
    # stays "the workflow failed or crashed".
    import_failure = migration_failure_message(summary)
    if import_failure:
        typer.echo(f"\n⚠️  {hide_validation_input(import_failure)}", err=True)
        raise typer.Exit(EXIT_INCOMPLETE_IMPORT)
    if isinstance(summary, dict) and summary.get("success") is False:
        error = str(summary.get("error") or "workflow reported failure")
        typer.echo(
            f"\n❌ Workflow failed with error: {hide_validation_input(error)}",
            err=True,
        )
        raise typer.Exit(1)


app.command("discover")(discover_command)
app.command("reharvest")(reharvest_command)


@app.command("gvf-run")
def gvf_run_command(
    gene: Annotated[str, typer.Argument(help="Gene symbol (e.g., KCNQ1, SCN5A)")],
    email: Annotated[
        str, typer.Option("--email", "-e", help="Your email for NCBI E-utilities")
    ],
    output: Annotated[
        str,
        typer.Option(
            "--output", "-o", help="Output root (gene subdir will be created)"
        ),
    ],
    disease: Annotated[
        Optional[str],
        typer.Option(
            "--disease",
            "-d",
            help=(
                "Optional disease/phenotype term (e.g. 'long QT syndrome'). When "
                "set, the disease clause is appended to PubMed discovery queries "
                "and the Tier-2 relevance filter prioritizes original "
                "patient/functional data for that condition — i.e. the "
                "'gene-disease pair' mode. When omitted, every ClinGen disease "
                "label for the gene scopes the run instead."
            ),
        ),
    ] = None,
    include_all_clinigen_phenotypes: Annotated[
        bool,
        typer.Option(
            "--include-all-clinigen-phenotypes/--target-disease-only",
            help=(
                "Include every ClinGen disease label for the gene in the run "
                "context, even when --disease is set."
            ),
        ),
    ] = False,
    pmid_file: Annotated[
        Optional[Path],
        typer.Option(
            "--pmid-file",
            help=(
                "Optional explicit PMID list (calibrated mode). When set, skips "
                "discovery + Tier 1/2 filtering and runs the pipeline against "
                "these PMIDs, minus any the paper-scope gate drops as "
                "non-human-ortholog papers. Useful when measuring against a "
                "known gold standard."
            ),
        ),
    ] = None,
    max_pmids: Annotated[
        Optional[int],
        typer.Option(
            "--max-pmids",
            help=(
                "Cap on the merged discovery PMID set (default: "
                "MAX_PAPERS_PER_SOURCE; ignored when --pmid-file is set)"
            ),
        ),
    ] = None,
    resume_dir: Annotated[
        Optional[Path],
        typer.Option(
            "--resume-dir",
            help=(
                "Resume an existing timestamped run dir (takes precedence over "
                "GVF_RESUME_DIR, which is left unchanged). "
                "Reuses pmc_fulltext + extractions already on disk; only "
                "missing PMIDs get re-fetched."
            ),
        ),
    ] = None,
    skip: Annotated[
        Optional[list[str]],
        typer.Option(
            "--skip",
            help=(
                "Skip a pipeline step. Composable, e.g. --skip doctor --skip extract. "
                f"Tokens: {', '.join(SKIP_TOKENS)}. An unknown token stops the run "
                "before any work starts."
            ),
        ),
    ] = None,
    source_recovery: Annotated[
        bool,
        typer.Option(
            "--source-recovery/--no-source-recovery",
            help=(
                "After source-qc, run the no-gold acquisition loop: "
                "fetch_paywalled.py on source_qc/fetch_input.csv, summarize "
                "selected-vs-successful full text, and staged-refresh accepted "
                "sources. ON by default so the turnkey run acquires "
                "paywalled/supplementary full text (~70% of the corpus). Pass "
                "--no-source-recovery to omit this later recovery stage for a "
                "faster pass (the extract step still uses its cache, publisher "
                "APIs and browser fallback, so this is not a PMC-only switch) or "
                "for calibrated --pmid-file measurement runs where you don't "
                "want the DB mutated by staged refresh."
            ),
        ),
    ] = True,
    source_recovery_timeout_s: Annotated[
        int,
        typer.Option(
            "--source-recovery-timeout-s",
            help="Per-paper timeout passed to fetch_paywalled.py during --source-recovery.",
        ),
    ] = 120,
    allow_degraded_institutional: Annotated[
        bool,
        typer.Option(
            "--allow-degraded-institutional/--require-institutional",
            help=(
                "Override the institutional-access preflight. With an EZproxy "
                "configured (GVF_EZPROXY_PREFIX / GVF_EZPROXY_HOST), a "
                "full-dataset run (source recovery on, no --pmid-file) HALTS if a "
                "live paywall-access check through that proxy fails, so it can't "
                "silently harvest abstract-only. Pass "
                "--allow-degraded-institutional to proceed anyway (the run is "
                "then flagged degraded). With no proxy configured the run is "
                "open-access and is not checked; fast/calibration runs "
                "(--no-source-recovery / --pmid-file) skip the check entirely."
            ),
        ),
    ] = False,
    extraction_top_n: Annotated[
        Optional[int],
        typer.Option(
            "--extraction-top-n",
            help=(
                "Score full-text/abstract candidates before LLM extraction and "
                "submit only the top N first. Use 0 or omit for no priority cap."
            ),
        ),
    ] = None,
    extraction_priority_offset: Annotated[
        int,
        typer.Option(
            "--extraction-priority-offset",
            help=(
                "Skip this many priority-ranked candidates before applying "
                "--extraction-top-n. Use 500 for the next band after a top-500 pilot."
            ),
        ),
    ] = 0,
    extraction_triage_mode: Annotated[
        Optional[str],
        typer.Option(
            "--extraction-triage-mode",
            help=(
                "Optional cheap pre-extraction triage after priority ranking: "
                "'deterministic', 'hybrid', or 'llm'."
            ),
        ),
    ] = None,
    extraction_triage_model: Annotated[
        Optional[str],
        typer.Option(
            "--extraction-triage-model",
            help=(
                "Model for LLM triage, e.g. anthropic/claude-haiku-4-5-20251001. "
                "Defaults to the Tier-2 model."
            ),
        ),
    ] = None,
    extraction_triage_include_defer: Annotated[
        bool,
        typer.Option(
            "--extraction-triage-include-defer/--no-extraction-triage-include-defer",
            help="Also submit triage 'defer' papers to expensive extraction.",
        ),
    ] = False,
    extraction_triage_max_llm: Annotated[
        Optional[int],
        typer.Option(
            "--extraction-triage-max-llm",
            help="Optional cap on LLM triage calls; remaining papers use deterministic triage.",
        ),
    ] = None,
    corpus_sync: Annotated[
        bool,
        typer.Option(
            "--corpus-sync/--no-corpus-sync",
            help=(
                "After fetching, fold new source into the consolidated corpus "
                "cache (corpus/<GENE>/<PMID>/) so the next run reuses it instead "
                "of re-downloading. On by default; incremental + idempotent."
            ),
        ),
    ] = True,
    with_v12: Annotated[
        bool,
        typer.Option(
            "--with-v12/--no-with-v12",
            help=(
                "KCNH2 only: merge the consolidated canonical baseline during "
                "scoring. Off by default because it is not cold-start behavior."
            ),
        ),
    ] = False,
    gold_free_run: Annotated[
        bool,
        typer.Option(
            "--gold-free-run/--allow-gold-metrics",
            help=(
                "Disable automatic gold discovery for the entire gvf-run, including "
                "recovery-layer scoring and source-recovery diagnostics. Required "
                "for extraction-blinded evaluations; incompatible with --with-v12."
            ),
        ),
    ] = False,
    publish_review: Annotated[
        bool,
        typer.Option(
            "--publish-review/--no-publish-review",
            help=(
                "After the run, publish the scored DB into the Variant_Browser "
                "review database (Azure 'vb-curation') via gvf_publish.sh so "
                "collaborators can adjudicate it. OFF by default (opt-in). "
                "Refused without a pinned --pmid-file manifest (or "
                "GVF_FULL_DB_REPLACE=1 for a full replacement) and after any "
                "required stage failure. "
                "Best-effort: a publish failure warns but does not fail the run. "
                "Requires a sibling Variant_Browser checkout (or --review-repo)."
            ),
        ),
    ] = False,
    review_repo: Annotated[
        Optional[Path],
        typer.Option(
            "--review-repo",
            help=(
                "Path to the Variant_Browser checkout that owns gvf_publish.sh. "
                "Only used with --publish-review. Defaults to GVF_REVIEW_REPO / "
                "VARIANT_BROWSER_DIR, then the sibling '../Variant_Browser'."
            ),
        ),
    ] = None,
    full_coverage: Annotated[
        bool,
        typer.Option(
            "--full-coverage/--no-full-coverage",
            help=(
                "Run the full-coverage workflow: after the bounded extraction, walk "
                "priority extraction to variant-yield taper (high-TPM model), then apply "
                "the carrier-count guard and variantFeatures enrichment + wrong-gene "
                "false-positive quarantine before report/publish. OFF by default. Pair "
                "with --publish-review for the browseable pipeline."
            ),
        ),
    ] = False,
    extraction_model: Annotated[
        Optional[str],
        typer.Option(
            "--extraction-model",
            help=(
                "LiteLLM model id for the full-coverage walk's extraction "
                "(default: azure_ai/gpt-5.4 on Azure, otherwise the first Tier 3 "
                "model). Only used with --full-coverage."
            ),
        ),
    ] = None,
    extraction_workers: Annotated[
        Optional[int],
        typer.Option(
            "--extraction-workers",
            help="Concurrency for the full-coverage walk (default 10). Only with --full-coverage.",
        ),
    ] = None,
    taper_min_variants: Annotated[
        int,
        typer.Option(
            "--taper-min-variants",
            help=(
                "Stop full-coverage walking after the configured patience once a "
                "batch adds fewer than this many distinct variants. Only used "
                "with --full-coverage."
            ),
        ),
    ] = 8,
    carrier_guard: Annotated[
        bool,
        typer.Option(
            "--carrier-guard/--no-carrier-guard",
            help=(
                "Run the post-migration carrier-count sanity guard during "
                "--full-coverage. On by default for full coverage."
            ),
        ),
    ] = True,
    vf_enrich: Annotated[
        bool,
        typer.Option(
            "--vf-enrich/--no-vf-enrich",
            help=(
                "Run variantFeatures enrichment and wrong-gene FP quarantine "
                "with --full-coverage or whenever a variantFeatures DB is "
                "readable. On by default."
            ),
        ),
    ] = True,
    require_vf_enrich: Annotated[
        bool,
        typer.Option(
            "--require-vf-enrich/--allow-missing-vf-enrich",
            help=(
                "Fail run acceptance when variantFeatures enrichment or the "
                "wrong-gene quarantine is unavailable. Automatically enabled "
                "by --publish-review; use it for collaborator-facing runs."
            ),
        ),
    ] = False,
):
    """One-shot end-to-end driver: cold start → scored variant DB.

    Wraps extract → migrate → source acquisition (paywall/supplement
    recovery, on by default) → recovery layers → scoring + report into one
    command. Pass `--disease` to scope discovery and Tier-2 filtering to a
    gene-disease pair. Auto-detects gold standard CSVs; KCNH2 canonical baseline
    merging is available only when explicitly requested with `--with-v12`.
    See cli/gvf_run.py for the per-step breakdown.
    """
    from cli.gvf_run import run_gvf_pipeline

    exit_code = run_gvf_pipeline(
        gene=gene,
        email=email,
        output=Path(output),
        pmid_file=pmid_file,
        max_pmids=max_pmids,
        resume_dir=resume_dir,
        include_v12=with_v12,
        gold_free_run=gold_free_run,
        skip=list(skip) if skip else None,
        source_recovery=source_recovery,
        source_recovery_timeout_s=source_recovery_timeout_s,
        allow_degraded_institutional=allow_degraded_institutional,
        disease=disease,
        include_all_clinigen_phenotypes=include_all_clinigen_phenotypes,
        corpus_sync=corpus_sync,
        publish_review=publish_review,
        review_repo=review_repo,
        extraction_top_n=extraction_top_n,
        extraction_priority_offset=extraction_priority_offset,
        extraction_triage_mode=extraction_triage_mode,
        extraction_triage_model=extraction_triage_model,
        extraction_triage_include_defer=extraction_triage_include_defer,
        extraction_triage_max_llm=extraction_triage_max_llm,
        full_coverage=full_coverage,
        extraction_model=extraction_model,
        extraction_workers=extraction_workers,
        taper_min_variants=taper_min_variants,
        carrier_guard=carrier_guard,
        vf_enrich=vf_enrich,
        require_vf_enrich=require_vf_enrich,
    )
    if exit_code != 0:
        raise typer.Exit(exit_code)


@app.command("dashboard")
def dashboard_command(
    genes: Annotated[
        Optional[list[str]],
        typer.Option(
            "--gene",
            "-g",
            help="Gene(s) to include (repeatable). Default: all genes in the corpus.",
        ),
    ] = None,
    out: Annotated[
        str,
        typer.Option(
            "--out",
            "-o",
            help="Output dir (default: <resolved corpus>/dashboard).",
        ),
    ] = "",
    corpus: Annotated[
        str,
        typer.Option(
            "--corpus", help="Corpus dir (default: GVF_CORPUS_DIR or ./corpus)."
        ),
    ] = "",
    db: Annotated[
        Optional[list[str]],
        typer.Option(
            "--db",
            help="Override scored DB per gene as GENE=path (repeatable). Else auto-find latest.",
        ),
    ] = None,
    max_papers: Annotated[
        int,
        typer.Option(
            "--max-papers", help="Max per-paper adjudication pages per gene (0 = all)."
        ),
    ] = 400,
    score: Annotated[
        bool,
        typer.Option(
            "--score/--no-score",
            help="Compute gold-standard recall (runs run_recall_suite) for genes with a gold set. On by default; --no-score for a faster build.",
        ),
    ] = True,
    review_gold_sync: Annotated[
        bool,
        typer.Option(
            "--review-gold-sync/--no-review-gold-sync",
            help=(
                "Before scoring, sync lead-approved adjudications from the "
                "Variant_Browser review DB (network; needs GVF_REVIEW_GOLD_TOKEN; "
                "rewrites the local review-gold cache). Off by default; without "
                "it the scores omit live adjudications."
            ),
        ),
    ] = False,
):
    """Generate a static status / coverage / missingness / provenance dashboard.

    Reads the consolidated corpus (corpus/INDEX.csv + corpus/<GENE>/<PMID>/) and
    the scored DB(s) and writes self-contained HTML to --out: an overview, a
    per-gene funnel/coverage page, per-paper ADJUDICATION pages (PubMed/DOI/PMC
    links + exact on-disk full text with click-to-highlight provenance), and a
    searchable stage-by-stage process trail for every rendered paper.
    """
    import os as _os
    from datetime import datetime
    from pathlib import Path as _Path

    from cli.dashboard import generate_dashboard

    corpus_dir = _Path(
        corpus or _os.environ.get("GVF_CORPUS_DIR") or (_Path.cwd() / "corpus")
    ).expanduser()
    corpus_dir = recorded_storage_path(corpus_dir)
    if not corpus_dir.is_dir():
        typer.echo(f"⚠️  corpus dir not found: {corpus_dir}", err=True)
        raise typer.Exit(1)
    db_map: dict[str, _Path] = {}
    for spec in db or []:
        if "=" not in spec:
            typer.echo(f"⚠️  --db must be GENE=path, got {spec!r}", err=True)
            raise typer.Exit(1)
        g, p = spec.split("=", 1)
        db_map[g.upper()] = recorded_storage_path(_Path(p).expanduser())

    out_dir = (
        recorded_storage_path(_Path(out).expanduser())
        if out
        else corpus_dir / "dashboard"
    )
    stats = generate_dashboard(
        out_dir=out_dir,
        corpus_dir=corpus_dir,
        db_map=db_map,
        genes=[g.upper() for g in genes] if genes else None,
        max_papers=max_papers,
        generated=datetime.now().strftime("%Y-%m-%d %H:%M"),
        score=score,
        review_gold_sync=review_gold_sync,
    )
    typer.echo(
        f"✅ dashboard: {stats['genes']} gene page(s), {stats['paper_pages']} paper page(s), "
        f"{stats.get('paper_process_pages', 0)} paper process page(s), "
        f"{stats.get('artifact_files', 0)} process artifact(s), "
        f"{stats.get('scored', 0)} gene(s) gold-scored -> {out_dir / 'index.html'}"
    )


@app.command("audit-paywalls")
def audit_paywalls_command(
    harvest_dir: Annotated[
        str,
        typer.Option(
            "--harvest-dir",
            help="Harvest directory containing paywalled_missing.csv (typically .../pmc_fulltext)",
        ),
    ],
    out_dir: Annotated[
        str,
        typer.Option(
            "--out-dir",
            help="Output directory for audit report/json",
        ),
    ],
    limit: Annotated[
        int,
        typer.Option("--limit", help="Optional limit for quick tests"),
    ] = 0,
):
    """Audit paywalled_missing.csv to distinguish true paywalls from captcha/blocked or missed OA."""
    paywalled_csv = Path(harvest_dir) / "paywalled_missing.csv"
    out_base = Path(out_dir)
    result = run_paywall_audit(
        paywalled_csv=paywalled_csv,
        out_json=out_base / "paywall_audit.json",
        out_md=out_base / "paywall_audit.md",
        limit=limit or None,
    )
    typer.echo(f"Wrote: {result['out_md']}")
    typer.echo(f"Wrote: {result['out_json']}")


@app.command("scout")
def scout_command(
    input_path: Annotated[
        str,
        typer.Argument(
            help="Input directory with downloaded papers or manifest.json file"
        ),
    ],
    output_dir: Annotated[
        str, typer.Argument(help="Output directory for scout results")
    ],
    gene: Annotated[str, typer.Argument(help="Gene symbol (e.g., BRCA1, SCN5A)")],
    manifest_out: Annotated[
        str, typer.Option("--manifest-out", help="Custom path for output manifest")
    ] = None,
    min_relevance: Annotated[
        float,
        typer.Option(
            "--min-relevance", help="Minimum relevance score for TEXT zones (0.0-1.0)"
        ),
    ] = 0.1,
    max_zones: Annotated[
        int, typer.Option("--max-zones", help="Maximum zones per paper")
    ] = 30,
    verbose: Annotated[
        bool, typer.Option("--verbose", "-v", help="Enable debug logging")
    ] = False,
):
    """Run the Data Scout stage to identify high-value data zones in papers."""
    import logging

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)
    else:
        logging.getLogger().setLevel(logging.INFO)

    try:
        manifest = run_scout(
            input_path=input_path,
            output_dir=output_dir,
            gene=gene,
            manifest_out=manifest_out,
            min_relevance=min_relevance,
            max_zones=max_zones,
        )

        # Exit with error if all failed
        if hasattr(manifest, "entries"):
            from utils.manifest import Status

            if all(e.status != Status.SUCCESS for e in manifest.entries):
                raise typer.Exit(1)

    except Exception as e:
        typer.echo(f"Fatal error: {error_text(e)}", err=True)
        raise typer.Exit(1)


@app.command("extract-folder")
def extract_folder_command(
    input_path: Annotated[
        str,
        typer.Argument(help="Input directory with scout outputs or manifest.json file"),
    ],
    output_dir: Annotated[
        str, typer.Argument(help="Output directory for extraction JSON files")
    ],
    gene: Annotated[str, typer.Argument(help="Gene symbol (e.g., KCNH2, BRCA1)")],
    manifest_out: Annotated[
        str,
        typer.Option("--manifest-out", help="Custom path for output manifest"),
    ] = None,
    model: Annotated[
        list[str],
        typer.Option(
            "--model",
            help="Model for extraction (repeatable for tiered fallback)",
        ),
    ] = None,
    tier_threshold: Annotated[
        int,
        typer.Option(
            "--tier-threshold",
            help="If first model finds fewer variants, try next model",
        ),
    ] = 1,
    full_text: Annotated[
        bool,
        typer.Option(
            "--full-text",
            help="Use FULL_CONTEXT.md files instead of DATA_ZONES.md",
        ),
    ] = False,
    verbose: Annotated[
        bool, typer.Option("--verbose", "-v", help="Enable debug logging")
    ] = False,
):
    """Extract variants from pre-downloaded papers (DATA_ZONES or FULL_CONTEXT files)."""
    import logging

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)
    else:
        logging.getLogger().setLevel(logging.INFO)

    try:
        from cli.extract import ValidationError

        manifest = run_extraction(
            input_path=Path(input_path),
            output_dir=Path(output_dir),
            gene=gene,
            manifest_out=Path(manifest_out) if manifest_out else None,
            models=model or None,
            tier_threshold=tier_threshold,
            use_full_text=full_text,
        )

        # Exit with error if all failed
        if manifest.entries:
            from utils.manifest import Status

            if all(e.status != Status.SUCCESS for e in manifest.entries):
                raise typer.Exit(1)

    except ValidationError as e:
        typer.echo(f"Input validation failed: {error_text(e)}", err=True)
        raise typer.Exit(2)
    except Exception as e:
        typer.echo(f"Fatal error: {error_text(e)}", err=True)
        raise typer.Exit(1)
