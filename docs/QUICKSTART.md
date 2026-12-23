# GeneVariantFetcher — Quick Start Guide

Install GVF and run extraction against gene-focused literature.
This is the canonical local setup and first-run guide; README and agent
handoff files should link here instead of duplicating install or `.env` blocks.

Scope: use this for local installation and a first single-gene run. Use
`NEW_GENE_RUNBOOK.md` for no-gold production runs, `RECALL_REFRESH_RUNBOOK.md`
for existing scored runs, and `END_TO_END_RECALL_RUN.md` for portable recall
runs on another machine.

## Prerequisites

- **Python 3.11+** (required; check with `python3 --version`)
- **pip** (Python package manager)
- **LLM provider API key** (Anthropic, OpenAI, or Azure AI; required for extraction)
- **Email address** (required for NCBI API compliance)

That is the whole minimum for a first run: one LLM provider key plus the email
you pass as `--email`. With only one provider key set, GVF uses that provider
for every stage; `MODEL_PROVIDER` is needed only to choose between several. No
library proxy, publisher key or Vanderbilt account is needed; each optional
credential below only widens which papers arrive as full text.

| Optional credential | What it adds |
|---|---|
| `NCBI_API_KEY` | Higher NCBI rate limits (faster discovery and metadata) |
| `ELSEVIER_API_KEY` (+ `ELSEVIER_INSTTOKEN`) | Elsevier full text and supplements; the insttoken unlocks your institution's subscriptions |
| `SPRINGER_API_KEY`, `WILEY_API_KEY` | Springer Nature and Wiley API routes, where your access plan allows |
| `GVF_EZPROXY_HOST` / `GVF_EZPROXY_PREFIX` (+ a proxy session) | Subscription publishers behind Cloudflare (Wiley, AHA, Karger, Sage, NEJM) through your library proxy |
| `VARIANTFEATURES_DB` | A local variantFeatures SQLite warehouse: canonical names, in-silico scores and the wrong-gene false-positive quarantine (Step 3.6); required for `--publish-review`. Without it the run says Step 3.6 did not run, and variants whose residue cannot exist in the gene stay in the database |

Details and how to obtain each: [API_KEYS.md](API_KEYS.md).

## Installation

```bash
# Clone the repository
git clone https://github.com/kroncke-lab/GeneVariantFetcher.git
cd GeneVariantFetcher

# Create and activate a virtual environment
python3 -m venv .venv
source .venv/bin/activate  # On Windows: .venv\Scripts\activate

# Install GVF in development mode
pip install -e ".[browser,dev]"
python -m playwright install chromium
```

On Linux, if Chromium later fails to start, install its system libraries with
`python -m playwright install-deps chromium` (needs sudo).

`requirements.lock` pins a known-good environment frozen from Python 3.13; its
numpy and scipy pins need Python 3.12 or newer. On Python 3.11 install from
`pyproject.toml` as above. On 3.12+ you can instead install the pinned set with
`uv pip install -r requirements.lock` (the lock omits GVF itself, so follow it
with `uv pip install -e . --no-deps` for the `gvf` command).

### Verify the installation

Run this after installation and after rebuilding the virtual environment:

```bash
.venv/bin/gvf --help
.venv/bin/python -m cli --help
```

A repository-root test run can import local source even when the console entry
point is no longer installed, so green unit tests alone do not prove that the
editable install survived a virtual-environment rebuild.

If `gvf` is missing, restore the editable install with
`.venv/bin/python -m pip install -e ".[browser,dev]"`. A uv-managed environment
may omit pip; use `uv pip install --python .venv/bin/python -e ".[browser,dev]"`
in that case. The console entry is `cli:app`; do not point it at `cli:main`.

## Configuration

Start from the template and fill in your own values:

```bash
cp .env.example .env
```

The lines that matter for a first run:

```bash
# Your address for NCBI (gvf-run --email overrides it for the run)
NCBI_EMAIL=you@example.org

# One provider's credentials. With only one key set, MODEL_PROVIDER can stay
# unset: that provider is selected and every stage's default model follows it.
ANTHROPIC_API_KEY=your-anthropic-key
# or:  OPENAI_API_KEY=sk-your-openai-key
# or:  AZURE_AI_API_KEY=your-azure-ai-key
#      AZURE_AI_API_BASE=https://your-resource.services.ai.azure.com
# With several keys set, Anthropic is used unless you set, for example:
# MODEL_PROVIDER=openai

# Keep fetched papers in a local corpus/ cache (already set in .env.example)
GVF_ALLOW_LOCAL_CORPUS=1
```

Publisher keys (`ELSEVIER_API_KEY`, `ELSEVIER_INSTTOKEN`, `SPRINGER_API_KEY`,
`WILEY_API_KEY`) and `NCBI_API_KEY` are optional; leave them empty if you do not
have them. See [API_KEYS.md](API_KEYS.md) for how to obtain each key.

**Azure:** the Azure model names GVF uses by default (`gpt-5.4`, `Kimi-K2.6-1`,
`grok-4.3`, `gpt-5.6-sol`) are deployment names on the project's own AI
Foundry resource. Set `AZURE_DEPLOYMENT_GPT54`, `AZURE_DEPLOYMENT_KIMI`,
`AZURE_DEPLOYMENT_GROK`, `AZURE_DEPLOYMENT_GPT56_SOL` or the stage variables
(`TIER2_MODEL`, `TIER3_MODELS`, `TIER3_ADJUDICATOR_MODELS`,
`TABLE_ROUTER_MODEL`, `VISION_MODEL`) to deployments on your resource, and check
the stage models, vision included, with
`.venv/bin/python scripts/smoke_azure_models.py` (live calls). The
figure reader uses your GPT-5.4 deployment; with `MODEL_PROVIDER=azure` set it
keeps the project's `gpt-5.3-codex-1` instead, so set `VISION_MODEL` as well.
Step 1 lists any stage still pointed at a default deployment that no
`AZURE_DEPLOYMENT_*` variable names.

## Local Source Cache

`gvf-run` folds every paper it fetches into `corpus/<GENE>/<PMID>/` so the next
run reuses it instead of downloading it again. With `GVF_ALLOW_LOCAL_CORPUS=1`
(as in `.env.example`) the first run creates `corpus/` as a plain directory in
the repository. To keep the cache elsewhere, set `GVF_CORPUS_DIR=/path/to/corpus`
or make `corpus/` an absolute symlink to your storage.

Without `GVF_ALLOW_LOCAL_CORPUS=1`, GVF refuses to create a local `corpus/`:
the doctor notes this at Step 1, the run still completes, and corpus sync
(Step 4.5) records a warning instead of caching anything. A real local
`corpus/` directory without the flag stops the next run at Step 1.

### On the project owner's workstation

On Brett's workstation the repo's `corpus/` path is an absolute symlink to
`/Volumes/SanDisk Research/Source Copies/Ezekers/ResearchData/GeneVariantFetcher/corpus`, and his `.env` does
not set `GVF_ALLOW_LOCAL_CORPUS`. Before the first run or any corpus maintenance
job:

```bash
test -L corpus && test -d corpus
test "$(readlink corpus)" = "/Volumes/SanDisk Research/Source Copies/Ezekers/ResearchData/GeneVariantFetcher/corpus"
```

If a check fails, mount the APFS volume named `SanDisk Research` at `/Volumes/SanDisk Research`.
Do not replace the broken symlink or create a local `corpus/`, because that
would send new papers to a second corpus on the internal disk. The workstation
symlink is local-only and untracked; a fresh checkout must recreate it after
verifying that the external target exists.

`gvf-run`'s doctor step enforces this: a **dangling** `corpus/` symlink (the drive
was expected and is not attached) stops the run at Step 1 rather than silently
re-fetching the whole corpus over the network. It names the volume from the link
itself, so the message is correct on any machine. `--skip doctor` overrides.

## First Run

`gvf gvf-run` is the one command you need. Point it at **your own gene** — any
HGNC symbol works, and no gold standard is required:

```bash
gvf gvf-run <YOUR_GENE> --email you@example.org --output ./results [--disease "<phenotype>"]
```

`gvf-run` runs the regular end-to-end path (discovery → triage → full-text and
supplement acquisition → extraction → SQLite → recovery layers), with source
recovery on by default. The `--email` flag is used for NCBI compliance; it is
applied automatically, so you do not need an `NCBI_EMAIL` line in `.env` just to
run (you do still need one LLM provider key).

Step 1 (the doctor) logs the model provider it selected and why, and the model
each stage will call. It stops the run before any work, naming the variable to
set, when a stage this run will execute has no credentials for its model (for
example a `TABLE_ROUTER_MODEL` left pointing at another provider). Stages the
command line leaves out (`--skip` tokens, Tier 2 under `--pmid-file`) are not
checked. An optional stage that cannot run is listed as not run in the closing
run summary.

Discovery reads every PubMed hit for the gene (capped at 10,000 PMIDs), so a
well-studied gene can mean thousands of papers and a long, paid run. For a
first test, cap it: add `--max-pmids 50`.

Institutional access is optional. With no library proxy configured
(`GVF_EZPROXY_HOST` / `GVF_EZPROXY_PREFIX` unset) the run says so at the start,
uses open-access copies and whatever publisher API keys you set, runs to the
end, and lists every paper it could not acquire, with the reason, in
`<run>/source_qc/not_acquired.csv`. If you do configure a proxy, the run first
checks it live: when the proxy session is missing or expired it stops before
extraction with exit code 5 and prints the commands that refresh the session
(sign in through the proxy in Chrome, or `scripts/ezproxy_relogin.py`, then
`scripts/check_ezproxy.py`). To proceed anyway, pass
`--allow-degraded-institutional` (the run is recorded as degraded) or remove the
proxy setting from `.env` to run in open-access mode.

For articles blocked during bulk download, `gvf manual-downloads RUN_DIR` prints a workbook a helper can use in their own browser or library account. To import returned PDFs, run `gvf manual-downloads RUN_DIR --incoming RETURNED_FILES_DIR`. [Volunteer instructions and staged extraction refresh](NEW_GENE_RUNBOOK.md#manual-paper-downloads).

An unknown `--skip` token (a typo such as `--skip trustgate`) stops the run
before any work starts and lists the valid tokens.

To reproduce a known result first, KCNH2 (a well-studied cardiac gene) is a good
validation target:

```bash
gvf gvf-run KCNH2 --email you@example.org --output ./results --disease "Long QT Syndrome"
```

The lower-level `gvf extract` command runs discovery, filtering, download,
extraction and the SQLite migration as one workflow, without the doctor checks,
source recovery, recovery layers, trust gate and scoring that `gvf gvf-run`
adds; prefer `gvf gvf-run` for normal work.

### What This Does

1. **Discovers papers** — Searches PubMind and PubMed for KCNH2-related literature
2. **Downloads full-text** — Retrieves papers from PMC and publisher APIs
3. **Extracts variants** — Uses the configured LLM provider to identify genetic variants and patient data
4. **Aggregates results** — Combines findings across papers
5. **Creates database** — Migrates everything to a queryable SQLite database

### Command Options

```bash
# Cap discovery for a quick end-to-end test
gvf gvf-run KCNH2 --email you@example.org --output ./results --max-pmids 20

# Lower-level extraction with a download cap. `gvf extract` selects the
# provider the same way; --model-provider chooses it explicitly.
gvf extract KCNH2 --email you@example.org --output ./results --max-pmids 20 --max-downloads 10

# Verbose output
gvf extract KCNH2 --email you@example.org --output ./results --verbose

# Custom output directory
gvf extract KCNH2 --email you@example.org --output /path/to/results

# Publish the scored run into the Variant_Browser review DB for collaborator
# adjudication (opt-in; needs a sibling Variant_Browser checkout and a pinned
# --pmid-file manifest, or GVF_FULL_DB_REPLACE=1 for a full replacement)
gvf gvf-run KCNH2 --email you@example.org --output ./results --pmid-file <pmids.txt> --publish-review
```

To pull collaborator adjudications directly from the live Azure review database
into GVF's local gold SQLite cache, see
[docs/VARIANT_BROWSER_INTEGRATION.md](VARIANT_BROWSER_INTEGRATION.md)
(`scripts/ingest_review_adjudications.py`).

## What to Expect

### Illustrative timing (not a benchmark or runtime guarantee)

Duration scales with the number of papers discovery returns, which ranges from
a few hundred for a rarely studied gene to thousands for a well-studied one.
A `--max-pmids 50` test run takes minutes; an uncapped run on a well-studied
gene can take many hours and is best left overnight.

| Stage | What sets its duration |
|-------|------------------------|
| Paper discovery and abstracts | Number of PubMed hits; NCBI rate limits (`NCBI_API_KEY` raises them) |
| Relevance filtering (Tier 2) | One model call per abstract |
| Full-text download and source recovery | Access route, publisher and cache |
| Variant extraction | Papers passing the filters; provider rate limits |
| Aggregation + DB | Fast |

### Did the run succeed?

`gvf-run` ends with a `GVF RUN SUMMARY` block in the log: papers discovered,
passing the filters, landing full text, extracted and in the database, the
institutional-access mode, every stage failure and warning, and the files to
look at. `RUN_REPORT.md` opens with the same counts, and `RUN_STATUS.json`
carries them as `summary`. Exit codes: `0` complete; `3` incomplete:
extraction or its SQLite import failed, or a completeness-affecting stage
failed (for example a recovery layer), so the database may be missing data;
`1` crashed or interrupted; `2` refused to start (bad flags, an unknown
`--skip` token, a failed doctor check); `4` no database was produced; `5` a
configured proxy has no live session. `gvf extract` and
`python -m harvesting.migrate_to_sqlite` also exit `3` for a failed or
incomplete import.

### Output Files

After completion, you'll find:

```
./results/KCNH2/<RUN_TIMESTAMP>/
├── KCNH2.db                        # ← SQLite database (query this!)
├── RUN_REPORT.md                   # What happened, per stage
├── RUN_STATUS.json                 # Machine-readable status + summary
├── KCNH2_pmids.txt                 # Discovered PMIDs
├── KCNH2_penetrance_summary.json   # Aggregated penetrance data
├── KCNH2_workflow_summary.json     # Run statistics
├── extractions/                    # Per-paper extraction JSONs
│   ├── KCNH2_PMID_12345678.json
│   └── ...
├── source_qc/
│   └── not_acquired.csv            # Papers left abstract-only, with the reason
└── pmc_fulltext/                   # Downloaded papers
    ├── 12345678_FULL_CONTEXT.md
    └── ...
```

See [OUTPUT_FORMAT.md](OUTPUT_FORMAT.md) for detailed format specifications.

### Sample Output

```
================================================================================
WORKFLOW COMPLETE!
================================================================================
Gene: KCNH2
PMIDs discovered: 245
Papers downloaded: 78
Papers with extractions: 72
Total variants found: 234
Success rate: 32%

SQLite database: ./results/KCNH2/<RUN_TIMESTAMP>/KCNH2.db
================================================================================
```

## Quick Database Queries

```bash
# Open the database
sqlite3 ./results/KCNH2/<RUN_TIMESTAMP>/KCNH2.db

# Count variants
sqlite> SELECT COUNT(*) FROM variants;

# List pathogenic variants
sqlite> SELECT protein_notation, clinical_significance
        FROM variants
        WHERE clinical_significance = 'pathogenic';

# Get penetrance data that passed the trust gate
sqlite> SELECT v.protein_notation, p.total_carriers_observed, p.affected_count
        FROM variants v
        JOIN penetrance_data p ON v.variant_id = p.variant_id
        WHERE p.trust_tier = 'trusted'
        ORDER BY p.total_carriers_observed DESC
        LIMIT 10;
```

Counts the trust gate quarantined stay in `penetrance_data` with
`trust_tier = 'quarantine'` and their reasons in `trust_reasons`; see
[OUTPUT_FORMAT.md](OUTPUT_FORMAT.md).

## Run without live source recovery

Extraction still requires a configured LLM provider. To skip the additional
paywall/cookie recovery pass, use:

```bash
# Works without publisher keys; skips live paywall recovery
gvf gvf-run KCNH2 --email you@example.org --output ./results --no-source-recovery
```

`--no-source-recovery` is not a strict PMC-only switch: normal harvesting can
still use cached source and its configured free-text/publisher routes. It skips
the later recovery pass, so inaccessible bodies or missing supplements can
remain unresolved. Publisher coverage and credentials are described in
[API_KEYS.md](API_KEYS.md).

## Troubleshooting

### "No PMIDs found"
- Check your internet connection
- Verify the gene symbol is correct
- Some rare genes have limited literature

### "LLM API error"
- Read the `model provider` and `stage -> model` lines at the start of the
  `gvf-run` log: they name the provider GVF selected and the model each stage
  calls. Each model must be one your account can use (on Azure, a deployment
  name on your resource).
- Check the selected provider account has credits or quota
- Rate limits may require waiting

### "Few papers downloaded"
- Inspect whether the source is absent, abstract-only, or missing a required supplement
- `source_qc/not_acquired.csv` lists every paper that ended abstract-only, with the reason
- Add publisher API keys (or a library proxy) for better coverage
- Check `pmc_fulltext/paywalled_missing.csv` for the harvest-time failures

### Extraction seems slow
- LLM calls take time; this is normal
- For a bounded test, cap discovery with `gvf gvf-run ... --max-pmids 50`, or
  cap downloads with `gvf extract ... --output ./results --max-downloads 10`
  (`gvf-run` does not expose a download limit)
- Check `--verbose` output for progress (a `gvf extract` option)

## Next Steps

- **[ARCHITECTURE.md](ARCHITECTURE.md)** — Understand the pipeline
- **[API_KEYS.md](API_KEYS.md)** — Get publisher API keys
- **[OUTPUT_FORMAT.md](OUTPUT_FORMAT.md)** — Work with results
- **[RECALL_STATUS.md](RECALL_STATUS.md)** — Current recall metrics and blockers

## Getting Help

1. Check the troubleshooting section above
2. Review error logs in `{gene}_workflow.log`
3. Open an issue on GitHub with:
   - Gene symbol you tried
   - Error message
   - Contents of `{gene}_workflow.log`
