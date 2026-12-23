# New Gene Turn-Key Runbook

This is the cold-start flow for a gene with no manually curated gold standard.
The turnkey entry point is:

```bash
gvf gvf-run <GENE> --email you@example.org --output ./results [--disease "<phenotype>"]
```

Source recovery (paywall + supplement acquisition) runs by default in
`gvf-run`. Add `--no-source-recovery` for a fast pass that skips that later
recovery stage; ordinary harvesting still uses its configured free-text and
publisher routes. The optional `--disease` flag scopes discovery and Tier 2
filtering to a gene-disease pair. The steps below detail what `gvf-run` runs.

Scope: use this for a new gene-disease pair where recall cannot be scored yet.
Use `RECALL_REFRESH_RUNBOOK.md` for an existing scored run and
`END_TO_END_RECALL_RUN.md` when recreating the recall workflow on another
machine.

## 1. Prepare

Use the project virtual environment. Local setup lives in `docs/QUICKSTART.md`;
credential details live in `docs/API_KEYS.md`.

```bash
source .venv/bin/activate
```

Required for any run:

- One LLM provider's credentials (`ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, or
  Azure's `AZURE_AI_API_KEY` with `AZURE_AI_API_BASE`; with one provider
  configured, it is selected; `MODEL_PROVIDER` chooses among several):
  table/figure extraction and Tier 2 triage.
- An NCBI email, passed as `--email` (it sets `NCBI_EMAIL` for the run).

Optional, each widening which papers arrive as full text:

- `NCBI_API_KEY`: higher rate limits for PubMed, ClinVar, and metadata calls.
- `ELSEVIER_API_KEY` + `ELSEVIER_INSTTOKEN`: Elsevier-hosted full text,
  supplements and figures when institutional access is allowed.
- `WILEY_API_KEY` and `SPRINGER_API_KEY`: publisher full-text and supplement
  recovery.
- A library EZproxy (`GVF_EZPROXY_HOST`): Cloudflare-fronted subscription
  publishers. See the EZproxy section of `docs/API_KEYS.md`.
- `VARIANTFEATURES_DB`: the wrong-gene false-positive quarantine (Step 3.6).

Do not use SSO cookie scraping or institutional paywall credentials unless the run policy explicitly allows it.

## 2. Run The Turnkey Workflow From Scratch

Run without `--pmid-file`; explicit PMID lists are for validation against known gold standards and bypass the discovery/filtering behavior that matters for a new gene.

Prefer the `gvf <command>` console script. When it is not on `PATH`, use
`.venv/bin/python -m cli <command>` as the fallback.
The lower-level `extract` command runs the discovery-to-SQLite workflow
without `gvf-run`'s doctor, recovery, trust-gate and scoring stages; the
production path is `gvf-run`.

```bash
gvf gvf-run GENE --email "$NCBI_EMAIL" --output results/
```

With no library proxy configured, the run is an open-access run: it logs that
at the start, does not probe, completes, and lists every paper left
abstract-only, with the reason, in `results/GENE/<timestamp>/source_qc/not_acquired.csv`.
When the run policy excludes institutional access, leave `GVF_EZPROXY_HOST` /
`GVF_EZPROXY_PREFIX` unset. With a proxy configured, source recovery on and no
`--pmid-file`, `gvf-run` first checks the proxy live and stops with exit code 5
before extraction when its session cookie is missing or expired, printing the
commands that refresh it; `--allow-degraded-institutional` proceeds anyway and
records the run as degraded.

A misspelled `--skip` token stops the run before any work starts.

The workflow should discover PMIDs through PubMind and PubMed (Europe PMC is added only when `USE_EUROPEPMC=1`), then write `results/GENE/<timestamp>/GENE_pmids.txt`.

## 3. Inspect Automatic Triage

Use Tier 1 keyword filtering and Tier 2 clinical LLM triage with the default thresholds first. Do not tune thresholds until you inspect false positives and false negatives from the new gene's first run.

Key outputs to inspect:

- `pmid_status/filtered_out.csv`: top reasons papers were removed.
- Tier 2 logs: malformed or low-confidence decisions should fail open or be reviewed.
- `GENE_pmids.txt` versus filtered PMID count: a very small retained fraction is a warning sign.

## 4. Resume Harvesting And Extraction

If resuming, point `--resume-dir` at the existing timestamped run directory.

```bash
gvf gvf-run GENE --email "$NCBI_EMAIL" --output results/ \
  --resume-dir results/GENE/<timestamp>
```

The harvester should reuse non-empty `pmc_fulltext/*_FULL_CONTEXT.md` files and retry only empty, abstract-only, thin, or publisher-shell artifacts. Avoid re-downloading already valid content.

### Manual paper downloads

When bulk acquisition misses an article, `gvf-run` reports a volunteer workbook with up to seven papers. Before assigning work, GVF checks the run and the configured corpus for a readable article, including indexed copies held under another gene. Each row gives the recorded access issue, a next step, article and PubMed links, and the filename for the returned PDF.

**Coordinator.** Set `RUN` to the timestamped GVF run directory. To issue or resume a batch, choose the command that fits the helper.

| Helper | Command |
| --- | --- |
| Any helper | `gvf manual-downloads "$RUN"` |
| Someone who can try a different library subscription | `gvf manual-downloads "$RUN" --access library` |
| Someone who can try publisher verification or a denied request in their browser | `gvf manual-downloads "$RUN" --access browser` |

Give the helper the numbered workbook printed by the command. GVF preserves existing assignments and workbook edits.

**Helper.** Open the article in your regular browser and complete the publisher’s verification prompt if one appears. For a subscription article, sign in through your own library and search its catalogue by DOI or title. Check the title against PubMed. Save the article as the exact `<PMID>.pdf` shown and any supplements as `<PMID>_S1.pdf`, `<PMID>_S2.xlsx`, etc., preserving the original extensions. Record **Downloaded** or **Blocked** and add a short note such as “journal outside our subscription.” Return the workbook and files to the coordinator.

**Coordinator.** Put the edited workbook back under its original path and name. Put the PDFs and supplements together in a folder, then pass that folder to the importer. For example, if the returns are in `$RUN/incoming`, run

```bash
gvf manual-downloads "$RUN" --incoming "$RUN/incoming"
```

GVF keeps the originals in that folder, checks each article against available title or DOI metadata, and writes accepted sources into `pmc_fulltext/`. A rejected return produces a nonzero exit and a reason. Correct it and rerun the same command. Later supplements can be returned the same way.

To give papers marked **Blocked** to another helper, run `gvf manual-downloads "$RUN" --retry-blocked`. The new assignment retains the previous helper’s workbook and notes.

After successful imports, replay the converted sources in a staged copy of the extractions. Set `GENE` to the run’s gene symbol before running this command. This step runs extraction and can incur model costs.

```bash
.venv/bin/python scripts/refresh_run_db.py --gene "$GENE" --run-dir "$RUN" \
  --stage-extractions --only-forced-pmids \
  --source-override-csv "$RUN/source_qc/manual_source_override.csv"
```

To collect individual papers interactively, run `python -m cli.fetch_manager "$RUN/source_qc/manual_downloads.csv"`. Review the detected filenames and select the main PDF. For a custom CSV, use `--target-dir` to choose the harvest folder and `--convert` to build extraction sources.

Returns that belong to no single run, such as a queue spanning several genes, go under `results/manual_downloads/<batch>/`. Import them per gene with `python -m cli.fetch_manager <GENE>/import_queue.csv --incoming <batch>/returned --target-dir <batch>/<GENE>`. Then fold them into the corpus with `scripts/build_source_corpus.py --gene <GENE> --roots results/manual_downloads/<batch>/<GENE>`: run it once without flags as a dry run, then again with `--apply`. Every later `gvf-run` for that gene then reuses them. `results/manual_downloads/devyn_20261210/README.md` is a worked example.

## 5. Verify Migration And Refresh Recovered Source

`gvf-run` performs extraction, aggregation, migration, recovery layers, trust,
and reporting. It ends with a `GVF RUN SUMMARY` block (also at the top of
`RUN_REPORT.md` and under `summary` in `RUN_STATUS.json`): papers discovered,
passing the filters, landing full text, extracted and in the database, every
stage failure and warning, and where to look. Exit code 3 means the run is
incomplete: extraction or its SQLite import failed, or a
completeness-affecting stage failed (a recovery layer, say), so the database
may be missing data. Exit code 1 means it crashed or was interrupted.
`gvf extract` and `python -m harvesting.migrate_to_sqlite` also exit 3 for a
failed or incomplete import. Check that the final DB has non-zero `papers`,
`variants`, `variant_papers`, and, for clinical papers, `individual_records` or
`penetrance_data`.

If source recovery lands after the initial run, do not patch SQLite rows
directly. Refresh from source artifacts so the run remains reproducible:

```bash
python scripts/refresh_run_db.py \
  --gene GENE \
  --run-dir results/GENE/<timestamp> \
  --replace-db
```

This selects stale or under-counted PMIDs from reusable source files, rewrites
canonical extraction JSONs, rebuilds a fresh DB from the complete extraction
directory, then runs DB-observed recovery layers. A gold standard is optional;
without one, recall scoring is skipped but the same ClinVar, PubTator, and
figure recovery layers still run. When an extraction file fails to import or a
recovery layer fails, the refresh exits 3, lists why under `incomplete` in its
`refresh_summary.json`, and `--replace-db` leaves the run's DB untouched.

`gvf-run` also writes a no-gold source QC bundle under
`results/GENE/<timestamp>/source_qc/`:

- `source_acquisition_worklist.csv`: every run PMID classified as `fetch`,
  `fetch_supplement_only`, `refresh_replay`, `manual_or_blocked`, `inspect`, or
  `none`.
- `fetch_input.csv`: PMIDs without usable run-local full text; pass this to
  `scripts/fetch_paywalled.py`. Known blocked publisher cases are kept out of
  this file and remain in the worklist as `manual_or_blocked`. This also
  includes papers whose main text explicitly points target-gene variants to a
  missing supplemental table/body (`missing_variant_supplement` in the worklist),
  except Elsevier ones.
- `supplement_input.csv`: the `fetch_supplement_only` PMIDs — Elsevier papers
  with usable main text and a missing variant supplement; pass this to
  `scripts/fetch_elsevier_supplements.py --input`.
- `source_override.csv`: PMIDs with usable source text that should be replayed
  with `refresh_run_db.py --source-override-csv`.
- `linked_supplement_report.csv` (source recovery): per-paper outcome of
  linked-supplement recovery. A paper that already holds some supplements but
  lacks other advertised files is listed as `partial_set_not_topped_up` and
  counted in the run summary; `scripts/fetch_linked_supplements.py
  --include-partial` fetches the rest, but can fetch a file already present
  under another name, so review the fold before re-extracting.
- `source_acquisition_summary.json`: coverage for usable full text, selected
  fetch PMIDs, selected source-refresh PMIDs, manual/blocked PMIDs, and
  zero-variant full-text PMIDs. It also counts
  `pmid_coverage.missing_variant_supplement`, which is a source-acquisition
  bucket rather than a generic extractor miss.

The default source QC denominator is the harvest/extraction surface, not raw
PubMed discovery. Pass `--include-discovery-pmids` only for diagnostic audits
that intentionally include every discovered PMID.

The no-gold acquisition and staged refresh loop runs by default as part of
`gvf-run`:

```bash
gvf gvf-run GENE --email you@example.org --output results/
```

This runs `source-qc`, fetches `source_qc/fetch_input.csv` with
`scripts/fetch_paywalled.py`, writes
`source_qc/acquisition_outcome_summary.json`, emits
`source_qc/fetched_source_override.csv`, and calls
`scripts/refresh_run_db.py --stage-extractions --only-forced-pmids` with both
existing-source and fetched-source override CSVs. Recovery layers run against the
refreshed DB unless `--skip layers` is also supplied.

For a fast pass without that later recovery stage, skip source recovery
(ordinary harvesting still uses its configured free-text and publisher routes):

```bash
gvf gvf-run GENE --email you@example.org --output results/ --no-source-recovery
```

For a manual no-gold audit on an existing run:

```bash
python scripts/recall_audit/source_acquisition_audit.py \
  --gene GENE \
  --run-dir results/GENE/<timestamp> \
  --out results/GENE/<timestamp>/source_qc/source_acquisition_worklist.csv \
  --summary-out results/GENE/<timestamp>/source_qc/source_acquisition_summary.json \
  --fetch-input-out results/GENE/<timestamp>/source_qc/fetch_input.csv \
  --source-override-out results/GENE/<timestamp>/source_qc/source_override.csv
```

After running `fetch_paywalled.py`, summarize selected-vs-successful
acquisition. With no gold, this reports worklist coverage; with `--gold` or
`--report`, it also reports PMID recall:

```bash
python scripts/recall_audit/summarize_acquisition_outcome.py \
  --gene GENE \
  --worklist results/GENE/<timestamp>/source_qc/source_acquisition_worklist.csv \
  --fetch-summary results/GENE/<timestamp>/source_qc/fetch/summary.json \
  --out results/GENE/<timestamp>/source_qc/acquisition_outcome_summary.json \
  --source-override-out results/GENE/<timestamp>/source_qc/fetched_source_override.csv
```

Replay successful acquisitions and existing refresh candidates without mutating
the canonical extraction directory:

```bash
python scripts/refresh_run_db.py \
  --gene GENE \
  --run-dir results/GENE/<timestamp> \
  --source-override-csv results/GENE/<timestamp>/source_qc/source_override.csv \
  --source-override-csv results/GENE/<timestamp>/source_qc/fetched_source_override.csv \
  --only-forced-pmids \
  --stage-extractions
```

After replay, rerun the outcome summary with the refresh summary attached to
record the PMIDs that were actually accepted into refreshed extraction JSON:

```bash
python scripts/recall_audit/summarize_acquisition_outcome.py \
  --gene GENE \
  --worklist results/GENE/<timestamp>/source_qc/source_acquisition_worklist.csv \
  --fetch-summary results/GENE/<timestamp>/source_qc/fetch/summary.json \
  --refresh-summary results/GENE/<timestamp>/refresh_<timestamp>/refresh_summary.json \
  --out results/GENE/<timestamp>/source_qc/acquisition_outcome_summary.json \
  --source-override-out results/GENE/<timestamp>/source_qc/fetched_source_override.csv
```

## 6. Cold-Start Recovery Layers

Run only layers that are gene-agnostic. `gvf-run` and `refresh_run_db.py` call
the combined layer driver automatically; for manual runs use:

```bash
python scripts/recall_recovery/run_all_layers.py \
  --gene GENE \
  --db results/GENE/<timestamp>/GENE.db \
  --pmc-dir results/GENE/<timestamp>/pmc_fulltext \
  --backup
```

When a layer script or its scoring fails, the driver still writes its
progression files, lists the failure under `failures` in `progression.json`,
and exits 3; `gvf-run` records each one as a stage failure.

The layer driver uses DB-observed PMIDs by default:

1. ClinVar PMID-citation recovery with `--pmid-source db`.
2. PubTator recovery with `--pmid-source db`; override `--gene-id` only if auto-resolution is wrong.
3. Figure reader on every PMID with a `*_figures/` directory.

Do not use `--pmid-source gold` for cold-start claims. That mode is diagnostic
only because it uses the target answer set to choose enrichment PMIDs.

Do not apply KCNH2's v12 manual recovery DB to a new gene. That layer is a curated KCNH2 artifact, not turn-key pipeline behavior.

## 7. QC Without a Gold Standard

Use internal signals instead of recall:

- Article coverage: downloaded plus reused full-context PMIDs divided by filtered PMIDs.
- Abstract-only fallback rate: should be reviewed when high, especially for high-priority papers.
- Zero-variant papers: inspect papers with good full text but no extracted variants.
- Supplement coverage: count expected supplement links, downloaded supplements, converted tables, and failed conversions.
- Figure coverage: count PMIDs with figure directories and distinct variants found by figure reader.
- Extraction density: variants per full-text paper and clinical count rows per variant-bearing paper.
- Source mix: distinguish PMC, publisher-free, API, abstract-only, and paywalled records.
- DB integrity: no duplicate canonical variants for the same gene/PMID; `variant_papers` rows should connect to valid `papers` and `variants`.

When a gold standard exists, distinguish PMID recall for PMIDs selected for
acquisition from PMID recall for PMIDs that actually landed usable full text.
`summarize_acquisition_outcome.py` reports both under
`pmid_recall.selected_for_fetch_download` and
`pmid_recall.usable_fulltext_downloaded`. After replay, pass
`--refresh-summary` as well; this adds `pmid_recall.source_refresh_attempted`
and `pmid_recall.source_refresh_successful`, the strict count of PMIDs accepted
into refreshed extraction JSON.

## 8. Expected First-Pass Behavior

For a genuinely new gene with no manual recovery DB, expect article/source
coverage to be better than variant-row and count recall. The current validation
status is summarized in `docs/RECALL_STATUS.md`, but do not
use those scored genes as hard expectations for a new disease area.

For no-gold runs, judge progress by internal QC: source completeness, supplement
coverage, zero-variant full-text papers, variant density, count plausibility,
and whether high-priority paywalled papers are represented by real full text
rather than abstract/paywall stubs.

## 9. Publish for Review and Ingest Adjudications (optional round-trip)

Once a run is scored, you can push it into the Variant_Browser review database so
collaborators can adjudicate it, then pull their verdicts back into the gold
standard. Both directions are opt-in.

Publish on the run. The publish step needs a pinned PMID manifest
(`--pmid-file`); without one it refuses unless `GVF_FULL_DB_REPLACE=1`
explicitly requests a full replacement. A failed publish warns but does not
fail the run, but `--publish-review` makes Step 3.6 VariantFeatures enrichment
required, and any required stage failure exits nonzero and refuses the publish:

```bash
gvf gvf-run GENE --email you@example.org --output results/ \
  --pmid-file <pmids.txt> --disease "<phenotype>" --publish-review
```

Have a lead approve submitted calls in the Variant_Browser adjudication inbox,
then sync the approved gold directly from the Azure-backed review database:

```bash
export GVF_REVIEW_GOLD_TOKEN='<machine credential>'
python scripts/ingest_review_adjudications.py \
  --source-url https://variantbrowser.org/review/api/gold-standard/
```

For a release metric run, use `scripts/run_recall_suite.py
--review-gold-sync required`; it refuses to score without a fresh authenticated,
checksum-valid sync. The cache retains reviewer and approving-lead identities.

The gene-disease pair must already exist in the browser (created upstream from
variantFeatures). See `docs/VARIANT_BROWSER_INTEGRATION.md` for the full contract,
the round-trip key, and the verdict→action mapping.
