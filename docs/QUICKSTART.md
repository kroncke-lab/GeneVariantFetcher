# GeneVariantFetcher — Quick Start Guide

Install GVF and run extraction against gene-focused literature.
This is the canonical local setup and first-run guide; README and agent
handoff files should link here instead of duplicating install or `.env` blocks.

Scope: use this for local installation and a first single-gene run. Use
`NEW_GENE_RUNBOOK.md` for no-gold production runs, `RECALL_REFRESH_RUNBOOK.md`
for existing scored runs, and `END_TO_END_RECALL_RUN.md` for portable recall
runs on another machine.

## Prerequisites

- **Python 3.11+** (required)
- **pip** (Python package manager)
- **LLM provider API key** (Anthropic, OpenAI, or Azure AI; required for extraction)
- **Email address** (required for NCBI API compliance)

That is the whole minimum for a first run: one LLM provider key with its
matching `MODEL_PROVIDER`, plus the email you pass as `--email`. No library
proxy, publisher key or Vanderbilt account is needed; each optional credential
below only widens which papers arrive as full text.

| Optional credential | What it adds |
|---|---|
| `NCBI_API_KEY` | Higher NCBI rate limits (faster discovery and metadata) |
| `ELSEVIER_API_KEY` (+ `ELSEVIER_INSTTOKEN`) | Elsevier full text and supplements; the insttoken unlocks your institution's subscriptions |
| `SPRINGER_API_KEY`, `WILEY_API_KEY` | Springer Nature and Wiley API routes, where your access plan allows |
| `GVF_EZPROXY_HOST` / `GVF_EZPROXY_PREFIX` (+ a proxy session) | Subscription publishers behind Cloudflare (Wiley, AHA, Karger, Sage, NEJM) through your library proxy |
| `VARIANTFEATURES_DB` | The wrong-gene false-positive quarantine (Step 3.6); required for `--publish-review` |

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

Create a `.env` file in the repository root:

```bash
# Required
NCBI_EMAIL=brett.kroncke@gmail.com

# Required: select a provider and configure its matching credentials.
# Azure is preferred for this workstation's recurring allocation.
MODEL_PROVIDER=azure
AZURE_AI_API_KEY=your-azure-ai-key
AZURE_AI_API_BASE=https://your-resource.services.ai.azure.com
# Alternative (the shipped default when MODEL_PROVIDER is unset):
# MODEL_PROVIDER=anthropic
# ANTHROPIC_API_KEY=your-anthropic-key
# MODEL_PROVIDER=openai
# OPENAI_API_KEY=sk-your-openai-key-here

# Optional: Publisher APIs for better paper coverage
ELSEVIER_API_KEY=your-elsevier-key
ELSEVIER_INSTTOKEN=your-elsevier-insttoken
SPRINGER_API_KEY=your-springer-key
WILEY_API_KEY=your-wiley-key

# Optional: Higher rate limits with NCBI API key
NCBI_API_KEY=your-ncbi-key
```

See [API_KEYS.md](API_KEYS.md) for instructions on obtaining each key.

## Local Corpus Preflight

On Brett's current workstation, the repo's `corpus/` path is an absolute
symlink to
`/Volumes/Ezekers/ResearchData/GeneVariantFetcher/corpus`. Before the first run
or any corpus maintenance job:

```bash
test -L corpus && test -d corpus
test "$(readlink corpus)" = "/Volumes/Ezekers/ResearchData/GeneVariantFetcher/corpus"
```

If a check fails, mount the APFS volume named `Ezekers` at `/Volumes/Ezekers`.
Do not replace the broken symlink or create a local `corpus/`, because that
would send new papers to a second corpus on the internal disk. The workstation
symlink is local-only and untracked; a fresh checkout must recreate it after
verifying that the external target exists.

`gvf-run`'s doctor step enforces this: a **dangling** `corpus/` symlink (the drive
was expected and is not attached) stops the run at Step 1 rather than silently
re-fetching the whole corpus over the network. It names the volume from the link
itself, so the message is correct on any machine. `--skip doctor` overrides.

### On a collaborator's machine

You do **not** need Brett's drive. `corpus/` is only a cache of already-fetched
source, so an **absent** `corpus/` never blocks a run — it just starts cold. Pick
one of:

```bash
mkdir corpus                      # plain local cache (needs the flag below)
ln -s /path/to/your/storage corpus   # or your own external storage
export GVF_CORPUS_DIR=/path/to/corpus   # or point at it without a symlink
```

A plain local `corpus/` on the internal disk is a deliberate choice, so confirm it
with `GVF_ALLOW_LOCAL_CORPUS=1` (otherwise corpus-writing jobs refuse, to protect
against an accidentally-detached drive). What you actually need for a first run is
API keys — see [API_KEYS.md](API_KEYS.md).

## First Run

`gvf gvf-run` is the one command you need. Point it at **your own gene** — any
HGNC symbol works, and no gold standard is required:

```bash
gvf gvf-run <YOUR_GENE> --email brett.kroncke@gmail.com --output ./results [--disease "<phenotype>"]
```

`gvf-run` runs the regular end-to-end path (discovery → triage → full-text and
supplement acquisition → extraction → SQLite → recovery layers), with source
recovery on by default. The `--email` flag is used for NCBI compliance; it is
applied automatically, so you do not need an `NCBI_EMAIL` line in `.env` just to
run (you do still need one LLM provider key).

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

An unknown `--skip` token (a typo such as `--skip trustgate`) stops the run
before any work starts and lists the valid tokens.

To reproduce a known result first, KCNH2 (a well-studied cardiac gene) is a good
validation target:

```bash
gvf gvf-run KCNH2 --email brett.kroncke@gmail.com --output ./results --disease "Long QT Syndrome"
```

The lower-level `gvf extract` command exists for debugging individual stages;
prefer `gvf gvf-run` for normal work.

### What This Does

1. **Discovers papers** — Searches PubMind and PubMed for KCNH2-related literature
2. **Downloads full-text** — Retrieves papers from PMC and publisher APIs
3. **Extracts variants** — Uses the configured LLM provider to identify genetic variants and patient data
4. **Aggregates results** — Combines findings across papers
5. **Creates database** — Migrates everything to a queryable SQLite database

### Command Options

```bash
# Limit papers for faster testing
gvf extract KCNH2 --email brett.kroncke@gmail.com --output ./results --max-pmids 20 --max-downloads 10

# Verbose output
gvf extract KCNH2 --email brett.kroncke@gmail.com --output ./results --verbose

# Custom output directory
gvf extract KCNH2 --email brett.kroncke@gmail.com --output /path/to/results

# Publish the scored run into the Variant_Browser review DB for collaborator
# adjudication (opt-in; needs a sibling Variant_Browser checkout and a pinned
# --pmid-file manifest, or GVF_FULL_DB_REPLACE=1 for a full replacement)
gvf gvf-run KCNH2 --email brett.kroncke@gmail.com --output ./results --pmid-file <pmids.txt> --publish-review
```

To pull collaborator adjudications directly from the live Azure review database
into GVF's local gold SQLite cache, see
[docs/VARIANT_BROWSER_INTEGRATION.md](VARIANT_BROWSER_INTEGRATION.md)
(`scripts/ingest_review_adjudications.py`).

## What to Expect

### Illustrative timing (not a benchmark or runtime guarantee)

| Stage | Typical Duration | Notes |
|-------|-----------------|-------|
| Paper discovery | 1-2 min | ~150-300 PMIDs found |
| Full-text download | 5-15 min | Depends on access, publisher and cache |
| Variant extraction | 10-30 min | Depends on paper count |
| Aggregation + DB | 1-2 min | Fast |
| **Total** | **20-50 min** | Varies by gene |

### Did the run succeed?

`gvf-run` ends with a `GVF RUN SUMMARY` block in the log: papers discovered,
passing the filters, landing full text, extracted and in the database, the
institutional-access mode, every stage failure and warning, and the files to
look at. `RUN_REPORT.md` opens with the same counts, and `RUN_STATUS.json`
carries them as `summary`. Exit codes: `0` complete; `3` finished but a
completeness-affecting stage failed (for example a recovery layer, or
extraction files that failed to import into SQLite), so the database may be
missing data; `2` refused to start (bad flags, an unknown `--skip` token, a
failed doctor check); `4` no database was produced; `5` a configured proxy has
no live session.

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

# Get penetrance data
sqlite> SELECT v.protein_notation, p.total_carriers_observed, p.affected_count
        FROM variants v
        JOIN penetrance_data p ON v.variant_id = p.variant_id
        ORDER BY p.total_carriers_observed DESC
        LIMIT 10;
```

## Run without live source recovery

Extraction still requires a configured LLM provider. To skip the additional
paywall/cookie recovery pass, use:

```bash
# Works without publisher keys; skips live paywall recovery
gvf gvf-run KCNH2 --email brett.kroncke@gmail.com --output ./results --no-source-recovery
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
- Verify the selected provider's credential is present without printing it;
  use the configuration/status checks in [TESTING.md](TESTING.md).
- Check the selected provider account has credits or quota
- Rate limits may require waiting

### "Few papers downloaded"
- Inspect whether the source is absent, abstract-only, or missing a required supplement
- `source_qc/not_acquired.csv` lists every paper that ended abstract-only, with the reason
- Add publisher API keys (or a library proxy) for better coverage
- Check `pmc_fulltext/paywalled_missing.csv` for the harvest-time failures

### Extraction seems slow
- LLM calls take time; this is normal
- For a bounded fetch test, run `gvf extract ... --output ./results --max-downloads 10`; `gvf-run` does not expose that limit
- Check `--verbose` output for progress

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
