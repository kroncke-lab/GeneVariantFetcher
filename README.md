# GeneVariantFetcher (GVF)

[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-2.1.0-orange.svg)](CHANGELOG.md)

Builds an auditable evidence database from gene-focused biomedical literature,
designed to run **autonomously at scale** — hundreds of genes and hundreds of
thousands of papers — with automated quality gates, not human review, as the
primary control.

## What GVF Does

Given a gene, GVF discovers relevant papers, downloads full text and
supplements, extracts variants and carrier/count evidence with an LLM-backed
pipeline, and writes a queryable SQLite database with per-fact provenance so
every extracted count is auditable back to its source table, row, and quote.

The design target is unattended operation across many genes: automated source
QC, acceptance gates, count guards, non-regression checks, and per-fact
provenance decide what to trust, so runs scale without a human in the per-paper
loop. Human adjudication is an **exception-only escape hatch** for the rare
marginal case — routed through
[Variant_Browser](docs/VARIANT_BROWSER_INTEGRATION.md), off the per-paper and
per-run critical path, never a required step. A per-fact **trust gate** sorts
every extracted fact into a **trusted** or **quarantine** tier using gold-free
structural checks (`pipeline/trust_gate.py`, default-on in `gvf-run`;
`scripts/trust_report.py` inspects the tiers). Its within-paper outlier rule is
a triage fallback: an explicitly labelled
per-variant count read by the deterministic table parser remains trusted, while
prose-derived, model-authored, and unlabelled outliers remain quarantined. The
optional source-grounded
final-check composer (`pipeline/paper_final_check_gate.py`) adds exact
model-found contradictions on top, and is currently parked — see
[`docs/EXTRACTION_CONTRACT.md`](docs/EXTRACTION_CONTRACT.md). The comparison scorer
now defaults to the trusted field projection while preserving raw counts and
variant identity, and the Variant_Browser publish path reads the same
projection; moving the remaining report consumers and calibrating the gate per
gene class are still in progress.

The current production entry point is:

```bash
gvf gvf-run <GENE> --email you@example.org --output ./results [--disease "<phenotype>"]
```

Source recovery, including paywall and supplement acquisition, runs by default.
With no library proxy configured the run is an open-access run and lists the
papers it could not acquire in `<run>/source_qc/not_acquired.csv`. When an
institutional (EZproxy) proxy is configured, a run with source recovery on and
no `--pmid-file` first verifies live access through it and stops with exit code
5 when the session is dead; `--allow-degraded-institutional` overrides that
check.
Pass `--no-source-recovery` only to skip the later recovery stage for a fast
pass or a controlled measurement run; ordinary harvesting still uses its
configured full-text routes.

## Scope and Intended Use

- **Operating model:** unattended, high-throughput extraction across many genes
  and hundreds of thousands of papers. Automated quality gates are the primary
  control; human adjudication is an exception-only escape hatch for the rare
  marginal case, not a per-record or per-run step.
- **Research use only.** GVF is not a patient-facing or clinical-decision
  system. Do not treat extracted variants, carrier counts, or classifications as
  clinical-grade.
- **Validation surface:** metrics are strongest on the four cardiac gold genes
  (KCNH2, KCNQ1, SCN5A, RYR2), which are in-distribution from repeated tuning.
  Generalization to other gene classes — e.g. BRCA1/BRCA2, whose truncating and
  case-control evidence differs structurally from cardiac missense — and
  arbitrary-gene cold start are exercised separately by
  [`benchmarks/cold_start_eval/`](benchmarks/cold_start_eval/README.md); report
  cardiac-gold, generalization, and cold-start numbers distinctly.

## Source Access and Browser Cookies

Default source recovery loads cookies from your local Chrome profile
(`scripts/fetch_paywalled.py`) so authenticated/institutional publisher access
carries into the fetch. This reads your browser session — only run it on a
machine and account you control, and only where your institution's access terms
permit programmatic full-text/supplement retrieval. To disable cookie loading,
pass `--no-cookies` to `scripts/fetch_paywalled.py`; for a fast run that skips
this cookie-loading recovery stage, use `gvf gvf-run --no-source-recovery`
(the ordinary harvest still uses its configured publisher routes).

## Local Corpus Storage

On Brett's current macOS workstation, GVF's large paper corpus is stored on the
external APFS volume `Ezekers`:

| Stable repo path | Physical storage |
|---|---|
| `corpus/` | `/Volumes/Ezekers/ResearchData/GeneVariantFetcher/corpus` |

`corpus/` is an absolute, local-only symlink, so normal GVF commands should
continue to use the repo-relative path. The symlink is untracked and must be
recreated in a fresh checkout on this workstation after verifying that its
external target exists. `GVF_CORPUS_DIR` remains available for a deliberate
override. Before any job that reads or writes the corpus, verify the link and
mounted target:

```bash
test -L corpus && test -d corpus
test "$(readlink corpus)" = "/Volumes/Ezekers/ResearchData/GeneVariantFetcher/corpus"
```

If either check fails, mount the volume at `/Volumes/Ezekers` before continuing.
Do not rename the volume, replace the broken link, or create a fallback local
`corpus/`; doing so would split the canonical corpus across disks. The corpus
remains untracked by Git.

## Current Status

Live recall metrics and blockers live in
[`docs/RECALL_STATUS.md`](docs/RECALL_STATUS.md). The published
[status dashboard](https://kroncke-lab.github.io/GeneVariantFetcher/dashboard/)
is an archived pre-correction snapshot until that file records an accepted
rescore. The active forward checklist lives in [`TASKS.md`](TASKS.md), and the
[documentation map](docs/README.md) identifies current authorities versus dated
evidence. Do not copy recall numbers into new docs; they drift.

The accepted cardiac headline is limited to KCNH2, KCNQ1, SCN5A and RYR2.
Separately labelled mixed-gold evaluations also report identity/count metrics
for APOE, BRCA1, BRCA2 and MYBPC3 using their registered curator/derived
references. Those exploratory comparisons do not enter the cardiac headline.
See [RECALL_STATUS.md](docs/RECALL_STATUS.md) for the current scopes, provenance
and acceptance decisions.

Lead-approved Variant_Browser adjudications are pulled directly from its live
Azure review database into GVF's versioned `review_gold.sqlite3` cache. Every
source revision and added/updated/removed record is retained. Release scoring
defaults to the cardiac-only tier; use `--review-gold-tier all` for an analysis
that includes non-cardiac genes. Inspect snapshots or make audited reversible
exclusions with `scripts/manage_review_gold.py`. Release scoring uses
`scripts/run_recall_suite.py --review-gold-sync required`; see
[`docs/VARIANT_BROWSER_INTEGRATION.md`](docs/VARIANT_BROWSER_INTEGRATION.md).

For protocol rollout, use only the manifests in
[`benchmarks/evaluation_tiers/`](benchmarks/evaluation_tiers/README.md). That
README and its `registry.json` are the authority for which tiers are active and
for their exact attempt counts; do not copy those counts into other documents.
The strategy-diverse
[`curated_extraction_eval/`](benchmarks/curated_extraction_eval/README.md)
remains a specialized regression fixture, not a fourth rollout cohort. Confirm
headline changes with the full recall scorer before claiming a metric.

## Start Here

| Need | Start here |
|------|------------|
| Distinguish current instructions from historical evidence | [`docs/README.md`](docs/README.md) |
| Choose the active paper-evaluation cohort | [`benchmarks/evaluation_tiers/`](benchmarks/evaluation_tiers/README.md) |
| Install locally and run once | [`docs/QUICKSTART.md`](docs/QUICKSTART.md) |
| Configure credentials | [`docs/API_KEYS.md`](docs/API_KEYS.md) |
| Run a new gene-disease pair with no gold standard | [`docs/NEW_GENE_RUNBOOK.md`](docs/NEW_GENE_RUNBOOK.md) |
| Re-run recall after new papers, credentials, or recovery code | [`docs/RECALL_REFRESH_RUNBOOK.md`](docs/RECALL_REFRESH_RUNBOOK.md) |
| Run the portable recall workflow on another machine | [`docs/END_TO_END_RECALL_RUN.md`](docs/END_TO_END_RECALL_RUN.md) |
| Understand pipeline internals | [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) |
| Know what extraction must capture and must refuse | [`docs/EXTRACTION_CONTRACT.md`](docs/EXTRACTION_CONTRACT.md) |
| Inspect output schema | [`docs/OUTPUT_FORMAT.md`](docs/OUTPUT_FORMAT.md) |
| Publish/adjudicate with Variant_Browser | [`docs/VARIANT_BROWSER_INTEGRATION.md`](docs/VARIANT_BROWSER_INTEGRATION.md) |
| Understand which support scripts to use | [`scripts/README.md`](scripts/README.md) |

## Minimal First Run

Follow [`docs/QUICKSTART.md`](docs/QUICKSTART.md) for the canonical install and
`.env` setup. Then:

```bash
source .venv/bin/activate
gvf gvf-run KCNH2 --email you@example.org --output ./results --disease "Long QT Syndrome"
```

The primary output is:

```text
./results/KCNH2/<timestamp>/KCNH2.db
```

## Main Commands

| Command | Purpose |
|---------|---------|
| `gvf gvf-run` | Turnkey run: doctor checks, extraction, source QC, source recovery, recovery layers, scoring/report handoff, and corpus sync |
| `gvf extract` | The discovery-to-SQLite workflow on its own (discovery, filtering, download, extraction, migration), without `gvf-run`'s doctor, recovery, trust-gate and scoring stages |
| `gvf scout` | Data Scout on existing downloaded papers |
| `gvf audit-paywalls` | Summarize blocked full-text and supplement acquisition |
| `gvf dashboard` | Static HTML coverage, provenance, and adjudication dashboard |

Prefer `gvf gvf-run` for normal work. Use lower-level commands when debugging
or replaying a specific stage.

## Pipeline Shape

GVF's default workflow is:

1. Discover PMIDs from PubMind and PubMed (and Europe PMC when `USE_EUROPEPMC=1`).
2. Fetch abstracts and apply Tier 1/Tier 2 relevance filtering.
3. Download full text and supplements from PMC, publisher APIs, Unpaywall, and
   authenticated recovery routes when configured.
4. Reuse or update the local source corpus under `corpus/`.
5. Extract variants, carrier counts, phenotypes, provenance, and evidence.
6. Migrate extraction JSON to SQLite.
7. Run DB-observed recovery layers and the default-on per-fact trust gate. Its
   within-paper median rule yields to an explicitly labelled per-variant cell
   from the deterministic table parser, but still quarantines prose-derived,
   model-authored, and unlabelled outliers.
8. Optionally run the `azure_ai/gpt-5.6-sol`/`xhigh` final per-paper sniff test
   (Step 3.8). **Parked — default off since 2026-07-26**; the cost and latency of
   an `@xhigh` call per paper were not justified by its measured effect on a step
   that only records findings. Revive with `PAPER_FINAL_CHECK_ENABLED=1` together
   with `PAPER_FINAL_CHECK_GATE_ENABLED=1`.
9. Compose high-severity, source-quoted objective contradictions (wrong column,
   cohort total, population count, arithmetic or phenotype contradiction, wrong
   gene, or a count the source credits to another publication) into the trusted
   count-field projection (Step 3.9) — **parked with Step 3.8**. When enabled,
   weak/absent-support findings remain advisory, raw counts and variant
   identities remain auditable, and grounded completeness gaps make run
   acceptance nonzero and require replay.
10. Produce optional recall scoring and report handoff artifacts.

Technical details live in [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md).

## Output

A run directory contains the SQLite database, workflow logs, per-paper
extraction JSON, downloaded source, source-QC artifacts, and reports:

```text
results/<GENE>/<timestamp>/
├── <GENE>.db
├── <GENE>_workflow_summary.json
├── abstract_json/
├── extractions/
├── pmc_fulltext/
└── source_qc/
```

See [`docs/OUTPUT_FORMAT.md`](docs/OUTPUT_FORMAT.md) and
[`docs/SQLITE_MIGRATION_GUIDE.md`](docs/SQLITE_MIGRATION_GUIDE.md) for schema
details.

## Development

Use the project `.venv`:

```bash
source .venv/bin/activate
.venv/bin/python -m pytest tests/unit -q
```

Live network and institutional-access checks are opt-in:

```bash
.venv/bin/python -m pytest -m requires_network tests/integration -q
```

Project dependencies are defined in [`pyproject.toml`](pyproject.toml). Install
with `pip install -e ".[browser,dev]"` (Python 3.11 or newer). A pinned snapshot
of a known-good environment, frozen from Python 3.13, is committed as
[`requirements.lock`](requirements.lock) (`uv pip install -r requirements.lock`);
its numpy and scipy pins need Python 3.12 or newer, so on 3.11 install from
`pyproject.toml` instead. Each run records a combined hash of
that lock and `pyproject.toml`, the git SHA, versioned extractor code/config hashes, the legacy raw digest, and the
resolved model routing in its `run_manifest.json` under `provenance`.

## Repository Hygiene

Do not commit `.env`, local `results/`, SQLite DBs, generated `recall_metrics/`,
`validation_runs/`, the fetched `corpus/`, or agent scratch files. These are
intentionally gitignored.

Tracked runtime data lives in [`gvf_data/`](gvf_data/README.md): variant aliases and
reference protein sequences used by validation code.

## Citation

```bibtex
@software{genevariantfetcher,
  title = {GeneVariantFetcher: Automated Extraction of Genetic Variant Carriers from Biomedical Literature},
  author = {Kronck, Brett M. and Roden, Dan M.},
  year = {2026},
  version = {2.1.0},
  url = {https://github.com/kroncke-lab/GeneVariantFetcher}
}
```

MIT License; see [`LICENSE`](LICENSE).
