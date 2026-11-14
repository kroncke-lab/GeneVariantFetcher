# Changelog

All notable changes to GeneVariantFetcher will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- A `gvf-run --gold-free-run` boundary for extraction-blinded evaluation. It
  disables automatic gold discovery in recovery and reporting and refuses the
  gold-dependent v12 merge.
- A fail-closed collaborator-readiness audit covering exact PMID manifests,
  extraction payloads, source integrity, active-run identity, nonempty verified
  traces, species scope, VariantFeatures coverage, and publishable identities.
- A production evaluation harness that binds each paper prediction to one
  completed `RUN_STATUS.active_db` and its write-time-verified extraction trace.
- Repository freshness checks for local Markdown links, dashboard status, the
  single active task checklist, and retired runtime model references.
- Installed-layout wheel coverage for runtime data and paywall-session helpers.
- An AST-backed configuration-documentation gate covering direct environment
  reads in runtime modules and operator scripts.

### Changed
- Publication now uses a trusted count-and-identity projection. Ambiguous
  VariantFeatures classes are retained for audit but held out of collaborator
  staging; missing PMIDs, pre-trust databases, and stale run databases fail.
- SCN5A Q1077/Q1077del isoform handling is an explicit, reference-proven,
  lookup-only identity class for simple missense/stop calls. Exact matches win,
  emitted literature identity is preserved, and structural/generic offsets stay
  held.
- Consolidated the repository onto one authoritative `main` branch and one
  checkout. `TASKS.md` is now the only active checklist; the documentation map
  distinguishes current authorities from dated evidence.
- Deterministic count parsing preserves SQL NULL for unobserved phenotype
  partitions while retaining explicit source zeros. The scorer carries count
  presence through aggregation and adjudication.
- Figure observations enrich compatible variant-paper links, fail closed on
  ambiguous cohorts, and retain structured count provenance pending trust review.
- Recall-audit reports keep ALL GOLD as the primary denominator and can run
  hermetically without reading the local corpus.

### Fixed
- Wheel validation rejects deleted or changed source/data files retained by a
  stale local build cache; clean builds are checked outside the checkout.
- Extraction summaries count actual rows instead of malformed model totals.
  Workflow CLIs propagate returned failures, and `gvf-run` attributes extraction
  failures to the exact allocated/resumed directory rather than a newer sibling.
- Fresh-checkout calibration tests use pinned usage-only receipts instead of
  ignored workstation traces. Isolated-wheel CI verifies installed CLI entry
  points; setup/testing and deprecated-helper guidance reflect current behavior.
- Bare uppercase proline in forms such as `P1730H` is no longer consumed as an
  HGVS `p` prefix.
- Gold-free run provenance is explicit instead of relying on a conservative
  schema-v1 scoring fallback.
- Scholar fallback identity checks require exact DOI or PMID tokens, preventing
  DOI-prefix and concatenated-digit false matches.
- Paper-scope exclusions now survive every recovery path, so a non-human target
  gene ortholog paper cannot be reattached by PubTator, ClinVar, figure, or
  source replay after extraction declines it.
- Resumed runs honor `RUN_STATUS.json.active_db` before filename heuristics.
- Packaged wheels include required alias/reference assets and avoid scanning the
  external corpus.
- Explicit gene assignment wins over ambiguous PMID-based corpus reuse.
- CI uses the pinned Ruff version, Node-24-compatible actions, and a built-wheel
  smoke test.
- Offline tests now live under `tests/unit`; opt-in network/API tests live under
  `tests/integration`. Project deprecations fail tests instead of being hidden by
  blanket warning suppression.
- Removed obsolete embedded demo/command runners while retaining their tested
  importable implementations.
- Documentation drift audit: current-facing docs no longer copy retired cohort
  counts (`README.md`, `benchmarks/curated_extraction_eval/README.md` now defer
  to `benchmarks/evaluation_tiers/registry.json` as the count authority);
  `OUTPUT_FORMAT.md` publishes the real four-column variant `UNIQUE` key;
  `ARCHITECTURE.md` extension points name the live publisher-client attributes
  and `EXTRACTION_SYSTEM_PROMPT`/`EXTRACTION_USER_PROMPT` instead of a
  nonexistent `self.publishers` list and `EXTRACTION_PROMPT`; `CONTRIBUTING.md`
  brings a new gene up with `gvf-run` rather than the debug `extract` command;
  `manifest-schema.md` includes the `refetch` stage. Dated records that still
  read as current are now scoped in place rather than moved: the descoped
  150-paper curation step and the 2026-08-13 rollout sizes in
  `PROTOCOL_COST_EVAL.md`, the stale baseline DBs behind `TESTING.md`, and the
  schema/`*.db`-in-git advice in `SQLITE_MIGRATION_GUIDE.md`. Also dropped a
  `ruff.toml` exclude for a directory that does not exist and catalogued
  `scripts/audit_split_firewall.py`.
- The workflow summary now records the LLM trace report path and its
  `llm_trace` integrity block. Trace finalization wrote to a `files` key the
  summary never had, so every traced run logged a warning and dropped both.

### Removed
- Dead code found by a three-model audit and re-proved unreferenced: unused
  constants in `config/constants.py`; the read side of `pipeline/checkpoint.py`
  (the workflow only ever wrote checkpoints); `PubMedClient.fetch_metadata` and
  its XML helpers; the PubMind variant search and module-level convenience
  functions; unused supplement-fetcher methods (`list_supplements`,
  `download_file`, `fetch_tier2`, `download_all`); the embedded CLI in
  `utils/run_manifest.py`; `BaseLLMCaller.call_llm_text`; `standard_retry` and
  `scraping_retry`; and single-use wrappers across `harvesting/`, `utils/` and
  `scripts/`.
- The fuzzy and baseline matchers in `utils/variant_normalizer.py`
  (`match_variants_fuzzy`, `match_variants_to_baseline`, `normalize_frameshift`,
  `normalize_nonsense`, `normalize_deletion`, `get_canonical_form`). Only tests
  called them; scoring uses `cli/compare_variants.py` and extraction uses
  `normalize_variant`.
- `utils/deprecations.py`, left empty when the deprecated helpers were removed.

## Historical development snapshot — 2026-07-10

### Added
- Per-fact **trust gate** (`pipeline/trust_gate.py`): gold-free structural rules
  (arithmetic inconsistency, count-is-cohort-total, population-scale, per-paper
  outlier) soft-quarantine implausible count facts into a two-tier
  (trusted/quarantine) DB. New `penetrance_data` columns `trust_tier` /
  `trust_reasons` / `trust_rule_version`; default-on in `gvf-run` (Step 3.7).
  `scripts/trust_report.py` inspects the tiers.
- Run **provenance** in `run_manifest.json` (git SHA, prompt/extractor +
  dependency hashes, resolved model routing) and a committed `requirements.lock`.
- Honest **count-accuracy** metric (`compute_end_to_end_count_error`, misses as
  zero) and an adjudicated-precision calibration sampler
  (`scripts/precision_sample.py`, Wilson CI).
- Clean-room **cold-start** benchmark (`benchmarks/cold_start_eval/`) and a
  fail-closed benchmark regression gate (`make regression-gate`).
- **Institutional-access preflight guard** for `gvf-run`
  (`cli/institutional_preflight.py`): a full-dataset run now HALTS before
  harvesting if a *live* EZproxy full-text probe fails (login/SSO redirect,
  Cloudflare wall, or missing/expired session cookie), instead of silently
  degrading paywalled papers to abstract-only stubs and still reporting success.
  Block-by-default; override a deliberate partial run with
  `--allow-degraded-institutional` (or `GVF_PREFLIGHT_SKIP=1`), and
  `--no-source-recovery` / `--pmid-file` runs skip the check. Paired with a
  post-run **source-integrity audit** that flags a run degraded in
  `RUN_STATUS.json` (`source_integrity`) when the abstract-only stub ratio is
  near-total. New exit code `5` (institutional block).

### Changed
- **Positioning reframed** to autonomous operation at scale: automated quality
  gates are the primary control; human adjudication is an exception-only escape
  hatch (README + docs).
- **Fleet honesty**: `gvf-run` returns a non-zero exit and writes a
  machine-readable `RUN_STATUS.json` when a completeness stage fails (was a silent
  exit 0); per-file `SAVEPOINT` rollback in SQLite migration.
- The recall scorer consumes the adjudication overlay opt-in
  (`GVF_APPLY_ADJUDICATIONS=1`).

### Fixed
- Curated extract-mode benchmarks now score a finalized DB from a fresh
  `RUN_STATUS.json` when `gvf-run` completes with exit 3 warnings, while marking
  the result degraded and refusing partial gene sets or degraded baseline
  updates. `RUN_STATUS.json` now records `severity` and the finalized
  `active_db` explicitly.
- Curated benchmark baselines are keyed by the exact gene scope, preventing a
  filtered cardiac run from being compared with the eight-gene baseline.
- Strict protein-notation validation preserves exact legacy splice labels such
  as `p.Q376splice`, `p.L799splice`, and `M159sp` without accepting trailing
  junk.

## Historical development snapshot — 2026-06-03

### Changed
- `CODEX.md` reduced to a pointer stub; `CLAUDE.md` is the canonical agent
  handoff (`AGENTS.md` mirrors the same pointers).
- `gvf gvf-run` now runs source recovery (paywall + supplement acquisition) by
  default; pass `--no-source-recovery` for a fast PMC/free-text-only pass. New
  `--disease` flag scopes discovery and Tier-2 filtering to a gene-disease pair.

## Historical development snapshot — 2026-05-22

### Added
- `scripts/discover_recall.py` — PMID-level recall harness comparing the
  Tier-1 keyword filter + Tier-2 LLM filter against the gold-standard PMID
  list. Auto-discovers the most-complete `filter_progress.jsonl` per gene,
  or accepts explicit `--filter-progress GENE=PATH` overrides. Emits
  per-gene JSON + an aggregate Markdown summary that breaks losses into
  search-coverage / Tier-1 drops / Tier-2 drops.
- `Settings.filter_max_workers` (env `FILTER_MAX_WORKERS`, default 20).
  Separates filter-stage concurrency from extraction concurrency so the
  Tier-2 LLM filter runs fast even when `MAX_WORKERS=1` is set for
  extraction-side reasons.

### Fixed
- **`utils/llm_utils.RateLimiter.wait_if_needed`**: sleep now happens outside
  the lock. The prior implementation slept *inside* `self._lock`, which
  forced N parallel workers to serialize through ~`min_interval` each and
  collapsed effective throughput.
- **Filter-stage concurrency default**: at default `ANTHROPIC_MAX_WORKERS=10`
  the Tier-2 filter hit a sustained ~21 RPM ceiling (Anthropic
  burst→sustained throttle). Filter step now uses `filter_max_workers`
  (default 20) → measured **354 RPM** on the same 100-PMID workload
  (16.9× speedup at defaults; KCNQ1 full universe drops from ~3.7 hr to
  ~15 min).

### Removed
- `docs/DOWNLOAD_PROTOCOL.md` (no incoming references; superseded by
  Elsevier insttoken + Playwright recovery stack).
- `docs/vanderbilt_api_access.md` (overlapping with `docs/API_KEYS.md`).
- `CODEX.md` is now a thin pointer stub to `CLAUDE.md` (the single canonical
  agent handoff), avoiding drift between three parallel agent files.

## Historical development snapshot — 2026-05-21

### Added
- `scripts/test_insttoken_unlock.py` probes paywalled Elsevier DOIs through
  `ElsevierAPIClient` with the institutional token and writes unlocked bodies
  as `{PMID}_FULL_CONTEXT.md` into each run's existing `pmc_fulltext/`
  directory. Pre-existing stub files preserved as `*.pre_insttoken_bak`.

### Changed
- `ELSEVIER_INSTTOKEN` is now active in `.env` (issued 2026-05-21 by Elsevier
  Data Support against the Vanderbilt-registered API key). Unlock probe across
  KCNH2/KCNQ1/RYR2/SCN5A/KCNE1 paywalled lists: **242/246 (98.4%) full text**.
- `docs/RECALL_STATUS.md` adds a "2026-05-21 Elsevier Insttoken Activation"
  section with the probe table, file-landing inventory, and a measured
  pre-re-extraction PMID-recall baseline (KCNH2 87.8%, KCNQ1 80.3%, RYR2 68.0%,
  SCN5A 70.9%, aggregate 75.4%). The "Next Run Plan" now leads with
  re-extraction rather than acquisition.
- `docs/vanderbilt_api_access.md`, `CLAUDE.md`, and `TASKS.md` updated to
  reflect the insttoken activation and the new highest-ROI step (re-extraction).

## Historical pre-insttoken snapshot — 2026-05-20

### Added
- `gvf gvf-run` turnkey driver for doctor checks, extraction, deterministic
  recovery layers, and recall/report handoff.
- `gvf audit-paywalls` for acquisition blocker review.
- Deterministic recall-recovery layers under `scripts/recall_recovery/` for
  ClinVar, PubTator, paywall/OA recovery, and historical KCNH2 v12 merging.
- Current recall source of truth:
  `docs/RECALL_STATUS.md`.
- Recall-audit scripts under `scripts/recall_audit/` for PMID side-by-side
  review, failure taxonomy, gene-leakage checks, study-wide N detection,
  multi-cohort collapse review, PMID replay, and acquisition status summaries.

### Changed
- Browser/Playwright paywall recovery is now part of the documented acquisition
  stack.
- Elsevier documentation now distinguishes `ELSEVIER_API_KEY` from the
  institutional `ELSEVIER_INSTTOKEN`, the current highest-yield missing
  credential.
- Recall docs now defer live metrics to `docs/RECALL_STATUS.md` instead of
  repeating potentially stale extraction-statistics artifacts.

### Fixed
- Table-router parsing now drops rows that explicitly name an off-target gene
  when the router forgot to map the gene column.
- Extraction artifact filtering has test coverage for bare numeric variant
  names such as `378`.

## [2.1.0] - 2026-02-10

### Added
- Comprehensive variant scanner (regex across all text, not just tables)
- KCNH2 variant alias dictionary (4,766 aliases → 856 canonical variants)
- PDF table extraction from supplements (pdfplumber + openpyxl)
- Springer HTML downloader (bypasses OA-only API via institutional proxy)
- Fuzzy variant matching (frameshift, nonsense, deletion, duplication, position ±1)
- `--scout-first` CLI flag for improved extraction context
- FULL_CONTEXT rebuild script (intelligent source selection with quality scoring)
- Artifact filtering (rejects p.XXX, p.unknown, position validation)
- Broader table parser headers (cDNA, protein, HGVS, AAChange, etc.)

### Changed
- Consolidated variant normalizers into single canonical module
- Excel processing limit increased from 100 to 10,000 rows
- Table regex re-enabled with normalizer-based validation
- Aggregation now normalizes variants before grouping

### Fixed
- Excel truncation bug (silently dropping data after 100 rows)
- Springer API returning metadata-only JATS files
- FULL_CONTEXT.md garbled/truncated from poor source selection
- Extraction JSON parsing (protein_notation field mismatch)
- SyntaxError in vandy_access.py
- Competing normalizer imports across pipeline

### Removed
- `build/` artifacts from git tracking
- Dead test scripts (test_playwright_v*, etc.)
- Stray files (=, 1, egg-info)
- Duplicate normalizer (improved_variant_normalizer.py)

### Performance
- Unique variant recall: 19.4% → 59.1% (+205%)
- Carrier recall: 71.3%
- Affected individual recall: 67.6%

## [2.0.0] - 2026-01-28

### Added
- SQLite-based paper storage (replacing flat file outputs)
- Multi-format harvesting (PDF, DOCX, XLSX, HTML, XML)
- Publisher API integrations (Elsevier, Springer, Wiley, PMC)
- LLM-powered extraction pipeline with structured outputs
- Pydantic models for variant data validation
- CLI with Typer framework
- FastAPI web interface for browsing results

### Changed
- Complete architecture rewrite from single-script to modular pipeline
- Moved from regex-only extraction to hybrid LLM + regex approach

## [1.0.0] - 2025-12-01

### Added
- Initial release
- Basic PubMed search and paper discovery
- Simple regex-based variant extraction
- CSV output format
