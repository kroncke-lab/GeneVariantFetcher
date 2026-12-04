# GeneVariantFetcher (GVF)

[![Python 3.11+](https://img.shields.io/badge/python-3.11+-2E6F9E.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-21867A.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-2.1.0-17324D.svg)](CHANGELOG.md)
[![Scope: Research Use Only](https://img.shields.io/badge/scope-research%20use%20only-C97A2B.svg)](#scope-and-intended-use)

**Autonomous, provenance-backed extraction of genetic variants, carrier counts, and clinical phenotypes from biomedical literature.**

Given a target gene, GVF discovers relevant publications, acquires full text and supplements into a reusable local corpus, extracts variant-level carrier and phenotype evidence, applies a gold-free structural trust gate, and builds a queryable SQLite database where every emitted count traces back to its exact source table, row, and verbatim quote.

![GeneVariantFetcher Architecture Overview](docs/figures/gvf_architecture_overview.png)
*Pipeline architecture (`scripts/build_public_readme_figures.py`). The multi-stage `gvf-run` workflow is the current production default; the single-call whole-paper reader is the benchmarked candidate for Step 5 pending the corpus readiness gates in [`TASKS.md`](TASKS.md).*

---

## Key Capabilities

- **Designed to run autonomously at scale:** Automated source QC, deterministic table parsers, count guards, and per-fact provenance decide what to trust without requiring human review in the per-paper loop. Optional exception adjudication integrates with [Variant_Browser](docs/VARIANT_BROWSER_INTEGRATION.md).
- **Verbatim provenance on every claim:** Extracted variants and counts carry source locators (table, column, row, or section) and verbatim text quotes checked against the normalized article packet.
- **Safe abstention (`NULL` over inference):** Missing diagnostic evidence stays `NULL` in SQLite—counts are never inferred from silence, cohort enrollment alone, or arithmetic subtraction (`unaffected = carriers - affected` is forbidden). See [`docs/EXTRACTION_CONTRACT.md`](docs/EXTRACTION_CONTRACT.md).
- **Reversible, gold-free trust gate:** [`pipeline/trust_gate.py`](pipeline/trust_gate.py) sorts extracted count facts into **trusted** and **quarantine** tiers using deterministic arithmetic, denominator, cohort, species, and somatic-vs-germline checks without deleting raw evidence.
- **Reproducible source caching & coverage QC:** Acquired full texts and supplements are cached under `corpus/` and reused across runs; unacquired articles are recorded in `<run>/source_qc/not_acquired.csv` for targeted recovery.

---

## Benchmark Progress & Evaluation

All headline recall and precision measurements are evaluated against the four manually curated cardiac gold standards (**`KCNH2`**, **`KCNQ1`**, **`SCN5A`**, **`RYR2`**). Authoritative live metrics, denominators, and audit trails live in [`docs/RECALL_STATUS.md`](docs/RECALL_STATUS.md).

### Full-Text Whole-Paper Reader Progress (150 Cardiac Papers)

Across 150 source-verified full-text cardiac papers (1,269 historical variant rows; 139 independently checked carrier targets), a single-call whole-paper **GPT-6.2 Sol max** reader matches **Astra max** accuracy at **6.2× lower inference cost** (`$29.66` vs. `$182.88` metered across all 150 papers; median `$0.14`/paper), with **99.9%** (1,385/1,387) of identity quotes and **99.7%** (1,926/1,932) of count quotes verified verbatim in the source packets:

| Reader (identical 150 full-text papers) | Valid papers | Identity recall (n=1,269) | Precision vs. ref | Exact verified carriers (n=139) | Carrier MAE (supplied) | Metered USD |
|---|---:|---:|---:|---:|---:|---:|
| Deterministic pipe-table parser only | 150/150 | 34.3% (435) | 61.4% | 5.0% (7) | 0.55 | `$0.00` |
| Whole-paper Astra low | 147/150 | 48.6% (617) | 82.7% | 92.8% (129) | 0.02 | `$49.75` |
| Whole-paper Astra medium | 148/150 | 55.1% (699) | 85.0% | 92.8% (129) | 0.04 | `$52.43` |
| Whole-paper Astra max | 150/150 | 93.0% (1,180) | 86.3% | 95.0% (132) | 0.04 | `$182.88` |
| **Whole-paper Sol max** | **150/150** | **93.1% (1,182)** | **85.6%** | **95.0% (132)** | **0.02** | **`$29.66`** |

![Benchmark Progress on Complete Full-Text Cardiac Papers](docs/figures/gvf_benchmark_progress.png)
*Reproduced directly from tracked evaluation outputs (`scripts/build_public_readme_figures.py`; provenance in `docs/figures/data/gvf_benchmark_progress.json`). Error bars show 95% paper-cluster bootstrap intervals (10,000 draws). Panel D shows every reference row in the 150 papers: carrier (95.5% exact when supplied) and affected (90.8% exact when supplied) counts are accurate when emitted, while unaffected-carrier supply (40/117 rows with reference > 0) remains the primary penetrance bottleneck.*

### Production Harness Phenotype-Count Recovery

The production `gvf-run` harness remains the default CLI workflow while the whole-paper reader completes its rollout gates. On the locked cardiac `gold-118` benchmark (paper-derived lane, excluding external ClinVar/PubTator linkage), `gvf-run` reaches **81.0%** identity recall (`512/632`), **80.4%** raw precision, and **94.6%** conventional count-bearing precision (`210/(210+12)`). Below is the canonical stratified phenotype-count agreement view across the historical `gold-118` evaluation and 458 opened mixed-gold candidate attempts ([`docs/PHENOTYPE_COUNT_FIGURE_POLICY.md`](docs/PHENOTYPE_COUNT_FIGURE_POLICY.md)):

![Automated versus reference phenotype counts across evaluated cohorts](docs/figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.png)
*Canonical stratified agreement figure (`scripts/build_stratified_phenotype_count_recovery.py`). Cohorts with distinct sampling frames remain unpooled. For display and evaluation only, matched rows whose automated count is `NULL` are plotted at zero while remaining `NULL` in storage.*

### Current Limitations & Active Gates

The whole-paper reader is **not yet enabled in `gvf-run`**. Active pre-rollout gates tracked in [`TASKS.md`](TASKS.md):

1. **Unaffected & person-level phenotype export (V3):** On a blinded 16-paper fresh cardiac evaluation, the raw V3 whole-paper reader eliminated all 7 of V2's clearly unsupported primary counts and recovered 35/41 person–allele classifications, but deterministic adapter verification over-rejected pedigree and group-level negative records—now being repaired via zero-cost replay before a fresh holdout retest.
2. **Unselected, unstructured & negative full-text papers (Gates 3–4):** The 150-paper benchmark was screened for structured full text with a locatable clinical count. Performance on unstructured full text (~15% of corpus reference rows) and irrelevant/functional/animal papers remains to be measured before full-corpus runs.
3. **Curator audit of unmatched rows (Gate 6):** Reference precision (85.6%) counts every variant absent from incomplete historical gold as false; a hash-ordered curator audit of unmatched rows and no-count referral catalogs is queued.

*(Note: The legacy static [status dashboard](https://kroncke-lab.github.io/GeneVariantFetcher/dashboard/) on GitHub Pages is an archived pre-correction snapshot and is intentionally frozen until a corpus rescore passes acceptance.)*

---

## Quick Start

### 1. Install

Requires **Python 3.11+**. Follow [`docs/QUICKSTART.md`](docs/QUICKSTART.md) for full setup and [`docs/API_KEYS.md`](docs/API_KEYS.md) for provider credentials.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[browser,dev]"
cp .env.example .env
# Add your LLM API key and NCBI_EMAIL in .env
```

*(A pinned Python 3.13 environment snapshot is also committed as [`requirements.lock`](requirements.lock) for `uv pip install -r requirements.lock`.)*

### 2. Run on a Gene

```bash
gvf gvf-run KCNH2 \
  --email you@example.org \
  --output ./results \
  --disease "Long QT Syndrome"
```

### 3. Inspect Outputs

```text
results/KCNH2/<timestamp>/
├── KCNH2.db                      # Queryable SQLite database with trust tiers & provenance
├── KCNH2_workflow_summary.json   # Run summary, counts, and stage statuses
├── abstract_json/                # Fetched PubMed/PubMind metadata and abstracts
├── pmc_fulltext/                 # Normalized Markdown full-text packets and supplements
├── extractions/                  # Per-paper structured extraction JSON
└── source_qc/                    # Coverage diagnostics & not_acquired.csv
```

See [`docs/OUTPUT_FORMAT.md`](docs/OUTPUT_FORMAT.md) and [`docs/SQLITE_MIGRATION_GUIDE.md`](docs/SQLITE_MIGRATION_GUIDE.md) for the SQLite schema.

---

## Main Commands

| Command | Purpose |
|---------|---------|
| `gvf gvf-run` | Turnkey workflow: doctor checks, discovery, full-text/supplement acquisition, extraction, SQLite migration, trust gating, source recovery, and corpus sync |
| `gvf extract` | Core discovery-to-SQLite workflow without `gvf-run`'s doctor, recovery, trust-gate, and scoring stages |
| `gvf scout` | Run Data Scout triage on locally downloaded papers |
| `gvf audit-paywalls` | Summarize blocked full-text and supplement acquisition across a run |
| `gvf dashboard` | Generate a static HTML coverage, provenance, and adjudication dashboard |

Use `gvf gvf-run` for standard runs. Pass `--no-source-recovery` to skip post-extraction paywall/supplement recovery for a fast open-access pass or calibrated measurement run.

---

## Pipeline Overview

The default `gvf-run` workflow executes in order:

1. **Discover** PMIDs via PubMind, PubMed, and optionally Europe PMC (`USE_EUROPEPMC=1`), with gene synonym expansion and deduplication.
2. **Triage** abstracts with Tier 1 / Tier 2 relevance filters.
3. **Acquire & Cache** full text and linked supplements from PMC, Unpaywall, publisher APIs, and optional authenticated institutional routes, normalizing PDF/XML/Office files into Markdown packets under `corpus/`.
4. **Extract** variants, carrier counts, affected/unaffected splits, and provenance via deterministic table parsers, table routing, and LLM extraction. *(Single-call whole-paper reading is benchmarked separately and queued behind the gates in [`TASKS.md`](TASKS.md).)*
5. **Migrate** per-paper JSON extractions into `<GENE>.db` SQLite with normalized HGVS identities and per-fact provenance records.
6. **Verify & Gate** with DB-observed recovery layers and the always-on gold-free trust gate (`pipeline/trust_gate.py`). The optional per-paper LLM final check (Steps 3.8–3.9) is parked by default (`PAPER_FINAL_CHECK_ENABLED=0`); see [`docs/EXTRACTION_CONTRACT.md`](docs/EXTRACTION_CONTRACT.md).
7. **Report & Publish** optional recall scoring, static HTML audit views, and exception-only review export to [Variant_Browser](docs/VARIANT_BROWSER_INTEGRATION.md).

Full module layout and provider routing live in [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md).

---

## Documentation Map

| Topic | Reference |
|-------|-----------|
| Authority map (current docs vs. dated evidence) | [`docs/README.md`](docs/README.md) |
| Live recall/precision numbers & blockers | [`docs/RECALL_STATUS.md`](docs/RECALL_STATUS.md) |
| Active roadmap & corpus readiness gates | [`TASKS.md`](TASKS.md) |
| Extraction rules & trust-gate enforcement map | [`docs/EXTRACTION_CONTRACT.md`](docs/EXTRACTION_CONTRACT.md) |
| Local setup & first run | [`docs/QUICKSTART.md`](docs/QUICKSTART.md) |
| API keys & publisher credentials | [`docs/API_KEYS.md`](docs/API_KEYS.md) |
| Running a new gene-disease pair without gold | [`docs/NEW_GENE_RUNBOOK.md`](docs/NEW_GENE_RUNBOOK.md) |
| Re-running recall benchmarks | [`docs/RECALL_REFRESH_RUNBOOK.md`](docs/RECALL_REFRESH_RUNBOOK.md) · [`docs/END_TO_END_RECALL_RUN.md`](docs/END_TO_END_RECALL_RUN.md) |
| Pipeline architecture & model settings | [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) |
| SQLite output schema | [`docs/OUTPUT_FORMAT.md`](docs/OUTPUT_FORMAT.md) · [`docs/SQLITE_MIGRATION_GUIDE.md`](docs/SQLITE_MIGRATION_GUIDE.md) |
| Phenotype figure policy | [`docs/PHENOTYPE_COUNT_FIGURE_POLICY.md`](docs/PHENOTYPE_COUNT_FIGURE_POLICY.md) |
| Evaluation cohorts & curated regression suite | [`benchmarks/evaluation_tiers/`](benchmarks/evaluation_tiers/README.md) · [`benchmarks/curated_extraction_eval/`](benchmarks/curated_extraction_eval/README.md) |
| Support scripts & Variant Browser handoff | [`scripts/README.md`](scripts/README.md) · [`docs/VARIANT_BROWSER_INTEGRATION.md`](docs/VARIANT_BROWSER_INTEGRATION.md) |

---

## Scope and Intended Use

- **Research use only.** GVF is not a patient-facing or clinical-decision system. Do not treat extracted variants, carrier counts, or phenotype summaries as clinical-grade without independent curation.
- **Validation surface:** Metrics are strongest on the four manually curated cardiac genes (`KCNH2`, `KCNQ1`, `SCN5A`, `RYR2`). Generalization to other gene classes (e.g., `BRCA1`/`BRCA2`, `APOE`, `MYBPC3`) and cold-start genes is tracked separately ([`benchmarks/cold_start_eval/`](benchmarks/cold_start_eval/README.md)) and never pooled into cardiac headlines.
- **Source access and browser cookies:** Default source recovery (`scripts/fetch_paywalled.py`) can load cookies from a local Chrome profile so institutional library subscriptions carry into retrieval. Run this only on a machine and account you control and where your institution's license terms permit programmatic text/supplement retrieval. Pass `--no-cookies` to disable cookie loading or `--no-source-recovery` for open-access runs; when an institutional EZproxy is configured, `gvf-run` verifies live session access before starting (`--allow-degraded-institutional` overrides).
- **Local corpus cache:** Downloaded full text and supplements are stored in the gitignored `corpus/` directory (or a custom path via `GVF_CORPUS_DIR`). Fresh checkouts opt into a plain local directory with `GVF_ALLOW_LOCAL_CORPUS=1` (already set in `.env.example`); workstations storing the corpus on an external volume can symlink `corpus/` to that mount so GVF refuses accidental writes when the drive is unmounted.

---

## Development & Testing

```bash
# Offline unit test suite (no live network or LLM calls)
.venv/bin/python -m pytest tests/unit -q

# Opt-in live network / institutional checks
.venv/bin/python -m pytest -m requires_network tests/integration -q
```

- Runtime reference data lives in [`gvf_data/`](gvf_data/README.md).
- Do not commit `.env`, `results/`, SQLite databases, `recall_metrics/`, `validation_runs/`, or `corpus/` (all gitignored).
- See [`CONTRIBUTING.md`](CONTRIBUTING.md) for contributor guidelines and [`CHANGELOG.md`](CHANGELOG.md) for release history.

---

## Citation

If you use GeneVariantFetcher in your research, please cite:

```bibtex
@software{genevariantfetcher,
  title   = {GeneVariantFetcher: Automated Extraction of Genetic Variant Carriers from Biomedical Literature},
  author  = {Kroncke, Brett M. and Roden, Dan M.},
  year    = {2026},
  version = {2.1.0},
  url     = {https://github.com/kroncke-lab/GeneVariantFetcher}
}
```

## License

MIT License — see [`LICENSE`](LICENSE).
