# Variant_Browser Review Integration

GeneVariantFetcher round-trips with the sibling **Variant_Browser** curation app
(Azure SQL `vb-curation` on `variantbrowser-prod-sql.database.windows.net`). The two halves:

1. **Publish** — push a finished GVF run into the review database so collaborators
   can adjudicate it.
2. **Ingest adjudications** — pull collaborator verdicts back into GVF's gold
   standard as a durable correction overlay.

Both endpoints are **owned by Variant_Browser** (`scripts/gvf_publish.sh` and
the bearer-authenticated `/review/api/gold-standard/` read API). GVF calls the
contract rather than querying Azure SQL tables directly, so the browser remains
responsible for excluding raw, stale, disputed, withheld, and archived calls.

The canonical private-review population is pinned in
`benchmarks/evaluation_tiers/tier3_reviewer_545.tsv`: 545 gene–paper attempts
across all 11 populated reviewer workspaces, representing 506 unique PMIDs.
BMPR2 keeps its existing 50-paper cohort; LMNA and TTN use ranked 50-paper
subsets of their former 99-paper temporal snapshots.

```
  GVF run (<GENE>.db)                              Variant_Browser (Azure vb-curation)
        │                                                       │
        │  gvf-run --publish-review                             │
        │  → gvf_publish.sh GENE DB [DISEASE]                   │
        ├──────────────────────────────────────────────────────▶  papers + carrier
        │                                                       │  evidence + individuals
        │                                                       │        │
        │                                                       │   collaborators adjudicate
        │                                                       │        │
        │  ingest_review_adjudications.py                       │
        │  ◀── authenticated JSON from live Azure DB ───────────┤
        ▼                                                       │
  review_gold.sqlite3   (current view + immutable snapshots + tiers + audit)
```

---

## 1. Publish a run (GVF → review DB)

Opt-in final step of a run. OFF by default. It requires a pinned PMID manifest
(`--pmid-file`); without one the step refuses to publish unless
`GVF_FULL_DB_REPLACE=1` explicitly requests a full replacement.

```bash
gvf gvf-run KCNH2 --email you@example.com --output results/ \
  --pmid-file <pmids.txt> --disease "Long QT type 2" --publish-review
```

What it does:

- After the scored `<GENE>.db` is final (including any source-recovery DB), GVF
  shells out to `Variant_Browser/scripts/gvf_publish.sh <GENE> <db> [DISEASE]`.
- The browser script pushes the gene's run into `vb-curation`: papers, per-
  (variant, paper) carrier evidence (counts + source location + verbatim quotes),
  and per-patient phenotype/individual records. It matches GVF `protein_notation`
  to browser variant identities; non-missense (frameshift/nonsense/indel) become
  carrier-only entries only when the trusted identity projection clears them.
  Cross-gene, unparseable, residue-unverified, residue-offset-suspect, and
  no-notation-suspect rows stay in GVF for audit but are held out of staging.
- `DISEASE` is optional (resolved from the gene's review pair if omitted). **The
  gene-disease pair must already exist** in the browser — it is created upstream
  from variantFeatures; `gvf_publish.sh` errors clearly if not.
- Idempotent on the browser side: re-running replaces that gene's carrier data on
  the current snapshot.

`gvf_publish.sh` always uses the trusted projection. It requires the exact
`RUN_STATUS.active_db` from a completed run, a nonempty write-time-verified LLM
trace, count-trust columns, complete requested PMID membership, and a
VariantFeatures audit row for every evidence identity. Masked count fields are
imported as null while raw values remain in GVF. Matched identities, truly
novel in-range protein alleles, and cDNA-only unmatched alleles may enter
review; ambiguous identity classes are recorded as holds in `SourceRun`
metadata and do not enter staging. Pre-trust DBs and missing-PMID imports are
refused by this publication path.

**Best-effort:** a missing repo, a non-zero exit, or a timeout is logged and
warned — it never fails the GVF run. So a run that scored fine still produces its
report even if the review DB is unreachable. The publish is not attempted at
all when the run recorded a required stage failure, and `--publish-review`
makes the Step 3.6 VariantFeatures enrichment required: without a readable
`VARIANTFEATURES_DB` the run exits nonzero and does not publish.

### Resolving the Variant_Browser checkout

`--publish-review` needs to find `gvf_publish.sh`. Resolution order:

1. `--review-repo /path/to/Variant_Browser`
2. `GVF_REVIEW_REPO` or `VARIANT_BROWSER_DIR` environment variable
3. The conventional sibling checkout `../Variant_Browser`

If none contains `scripts/gvf_publish.sh`, the step warns and skips.

GVF needs **no** Azure credentials for this — `gvf_publish.sh` loads them from
`Variant_Browser/.env` itself.

Wired in `cli/gvf_run.py` (`step_publish_review`, `_find_review_repo`).

### Curated-fixture staging publish

The historical curated benchmark contains eight BRCA2 papers, but active
curated review publishing excludes six without lead-approved collaborator gold;
`benchmarks/curated_extraction_eval/review_scope_exclusions.tsv` is applied by
the helper. The broader active operational BRCA2 queue is separately pinned at 45
papers in
`benchmarks/curated_extraction_eval/review_pmids_20260811_brca2_provenance/`.
PMID 19944633 is retained only as a wrong-species negative control. Do not
publish the historical `review_pmids_50/BRCA2.txt` again.

### Current-system collaborator refresh (2026-08-13)

The fixed experimental outputs were imported to the live review database under
dataset label `collaborator_reextract_current_system_20260813`:

| Gene | Pinned papers | Live evidence | Individuals | Exact fact sources |
| --- | ---: | ---: | ---: | ---: |
| BMPR2 | 50 | 482 | 470 | 3,871 |
| BRCA1 | 50 | 7,260 | 3,663 | 27,172 |
| BRCA2 | 46 | 2,346 | 591 | 4,920 |

All three live paper lists and review positions match their permanent manifests
exactly. BRCA2 retained all 111 historical adjudication and gold keys, but all
prior calls are detached and marked for re-review; no stale call is returned by
the default adjudication or gold export. Before/after exports, input hashes, and
the reversible legacy-identity reconciliation are recorded in
`benchmarks/codex_paper_eval/runs/20260813_experimental_146/VARIANT_BROWSER_PUBLICATION.md`.
This was a staging-only refresh; `publish_annotations` was not run.

### Reviewer-queue refresh, remaining eight genes (2026-08-29)

The eight reviewer workspaces still carrying May--July extractions (APOE,
KCNH2, KCNQ1, LMNA, MYBPC3, RYR2, SCN5A, TTN) were re-extracted on the current
protocol (git `7a484f9`, gold-free, `--no-source-recovery`, corpus-fed) against
their pinned `tier3_reviewer_545.tsv` rosters (ranked
`reviewer_pmids_50_20260811` order for LMNA/TTN) and imported under dataset
label `collaborator_reviewer50_20260829`. Runs live in
`results/vb_reviewer8_20260829/`. Every import preflighted 50 -> 50 papers
(add 0, remove 0) and disturbed no adjudications. `publish_annotations` was
again deliberately not run.

| Gene | Papers | Live evidence | Individuals | Exact fact sources |
| --- | ---: | ---: | ---: | ---: |
| APOE | 50 | 71 | 48 | 254 |
| KCNH2 | 50 | 13,115 | 12,416 | 83,285 |
| KCNQ1 | 50 | 2,242 | 1,127 | 6,604 |
| LMNA | 50 | 287 | 141 | 750 |
| MYBPC3 | 50 | 1,758 | 858 | 7,653 |
| RYR2 | 50 | 2,836 | 1,193 | 9,635 |
| SCN5A | 50 | 4,169 | 2,784 | 15,391 |
| TTN | 50 | 2,334 | 126 | 625 |

Evidence volumes moved in both directions by design: KCNH2 rose 5,167 ->
13,115 while SCN5A (10,268 -> 4,169) and RYR2 (26,130 -> 2,836) shrank because
the current trusted projection and per-fact trust gate refuse unverified
identities and inferred counts the May-era imports still carried. APOE fell
374 -> 71: its literature reports e2/e3/e4 genotype frequencies, which the
no-inference contract will not convert into carrier counts, and 23 of its old
variants were provably wrong-gene. One RYR2 paper (PMID 32508047, a WES study
with a ~20 MB genome-wide folded supplement) wedged the data-zone scanner; its
run-local context was restored to the paper-only pre-fold text and the corpus
copy left untouched.

For the fixed curated benchmark, publish the benchmark DBs only to the
Variant_Browser staging/review surface, not the public site:

```bash
python scripts/publish_curated_review_set.py \
  --run-root validation_runs/curated_fixture_YYYYMMDD \
  --dataset-label gvf_curated_fixture_YYYYMMDD \
  --create-pairs
```

Use `--dry-run` first to confirm the per-gene DBs and PMID manifests:

```bash
python scripts/publish_curated_review_set.py \
  --run-root validation_runs/curated_fixture_YYYYMMDD \
  --dataset-label gvf_curated_fixture_YYYYMMDD \
  --dry-run
```

The helper accepts repeatable `--db GENE=/path/to.db` overrides, or
`--extract-root` when the extraction directory is not under `RUN_ROOT/extract`.
An extraction root must resolve to exactly one completed active run per gene;
history is never selected by filename or modification time.
It still calls `Variant_Browser/scripts/gvf_publish.sh`; staging dataset labels,
PMID restrictions, and optional pair creation are passed through environment
variables consumed by the browser repo.

---

## 2. Sync adjudications (live Azure review DB → GVF gold DB)

The normal path pulls the complete current lead-approved dataset directly from
the live Azure-backed review database. There is no browser download and no CSV
transport:

```bash
export GVF_REVIEW_GOLD_TOKEN='<machine credential>'
python scripts/ingest_review_adjudications.py \
  --source-url https://variantbrowser.org/review/api/gold-standard/
```

The token lives in the Variant Browser App Service setting and the GVF GitHub
Actions secret named `GVF_REVIEW_GOLD_TOKEN`; never put it in a URL, log, or
tracked file. The endpoint is HTTPS-only, read-only, `Cache-Control: no-store`,
and uses a SHA-256 dataset revision that GVF independently recomputes before
committing the cache. Redirects are rejected so the bearer token cannot be
forwarded to another host.

For offline recovery only, `--export-csv` still accepts a lead-approved
`export_gold_standard` file. Raw multi-reviewer `export_adjudications` files and
disputed/withheld rows fail closed on both paths.

### The round-trip key

`(gene, source_notation, pmid)`. `source_notation` **is** the GVF
`variants.protein_notation` (e.g. `p.Ser818Leu`). The ingest matches each export
row against a run DB's extracted `(variant, paper)` rows using the *same* canonical
notation bridging the recall scorer uses (`cli/compare_variants.to_canonical_form`),
so `p.Ser818Leu` and `S818L` resolve to the same bucket — and a match here means a
match in scoring.

Run DBs are taken from `--db GENE=path` (repeatable), else auto-discovered as the
newest `<GENE>.db` under `--results-dir` (default `results/`). With `--no-db`, or
when no DB is found for a gene, the overlay still records the adjudication with
`match_status=no_db` (the export is a valid correction record on its own).

### Verdict → action mapping

| Export `verdict`  | Overlay `action`   | Meaning                                            |
|-------------------|--------------------|----------------------------------------------------|
| `confirm`         | `gold_confirmed`   | Extracted (variant, paper) record is correct.      |
| `correct_counts`  | `count_override`   | Use the `corrected_affected/unaffected/total`.     |
| `wrong_variant`   | `false_positive`   | Extracted variant identity is wrong.               |
| `wrong_paper`     | `excluded`         | Variant/paper association is wrong; exclude it.    |
| `missing`         | `followup_missing` | GVF missed it — queue for a human.                 |
| `other`           | `followup_other`   | Free-text `comment` — queue for a human.           |

### Versioned outputs and tier management

The live path updates the current view in
`gene_variant_fetcher_gold_standard/adjudications/review_gold.sqlite3` without
deleting prior source revisions:

- `review_gold_records` — exact accepted Azure records, including browser
  `record_key`, revision/status, source-reviewer account, approving-lead account,
  and the full contract payload.
- `review_gold_overlays` — the resolved correction overlay keyed by
  `(gene, source_notation, pmid)`, with extracted and corrected counts side by
  side for recall, precision, MAE, and RMSE/RMSD.
- `review_gold_sync_state` — source URL, schema version, dataset checksum,
  record count, Azure generation time, and local sync time.
- `review_gold_snapshots` / `review_gold_snapshot_records` — immutable copies of
  every distinct authenticated Azure dataset revision and all of its records.
- `review_gold_sync_runs` — one row per pull, including cardiac/non-cardiac and
  added/updated/removed counts. Repeated pulls of an unchanged revision remain
  auditable without duplicating snapshot records.
- `review_gold_record_changes` — record-level added, updated, and removed events;
  removal retains the prior payload so it can still be audited.
- `review_gold_tiers` — built-in `cardiac`, `all`, and `noncardiac` definitions,
  plus custom gene tiers.
- `review_gold_exclusions` / `review_gold_exclusion_events` — current and
  append-only audit state for reversible local removal from metric calculations.
- `review_followup_queue.csv` — everything needing a human: `missing`/`other`,
  plus any actionable verdict whose round-trip key didn't resolve to an extracted
  row (`unmatched`) or that had no DB to verify against (`no_db`).
- `review_adjudications_summary.json` — per-gene counts by action and match status,
  plus net adjudicated count deltas (`net_affected_delta`, `net_unaffected_delta`).
  Summary contract v2 reports the sum over measurable rows whenever at least
  one baseline is known and uses `null` only when every corrected baseline is
  unknown. Companion `*_delta_known_rows` / `*_delta_unknown_rows` fields expose
  coverage, while `*_delta_is_complete` prevents a partial net from being read
  as complete. With no corrected rows the net is zero and complete.

The built-in cardiac tier contains `KCNH2`, `KCNQ1`, `RYR2`, and `SCN5A`.
The cache always retains all genes; a tier changes only which records and genes
the scorer reads. Inspect the database without producing CSVs:

```bash
python scripts/manage_review_gold.py summary
python scripts/manage_review_gold.py snapshots
python scripts/manage_review_gold.py syncs
python scripts/manage_review_gold.py changes
python scripts/manage_review_gold.py records --tier cardiac
python scripts/manage_review_gold.py records --tier all --snapshot f739a470406f
```

Reversibly remove one record from active metrics, with an actor and reason kept
in the audit ledger:

```bash
python scripts/manage_review_gold.py exclude \
  --record-key RECORD_KEY --actor kronckbm --reason "misassigned table"
python scripts/manage_review_gold.py restore \
  --record-key RECORD_KEY --actor kronckbm --reason "source rechecked"
```

`--gene BRCA2` can be used instead of individual record keys for a bulk local
exclusion. Normally, use tiers instead so the all-gene dataset remains available:

```bash
python scripts/manage_review_gold.py define-tier potassium \
  --include-genes KCNH2,KCNQ1 --actor kronckbm \
  --description "Potassium-channel gold"
```

An exclusion never deletes source history and survives later syncs. Removing an
approval in Variant Browser is still the authoritative upstream action; the next
sync records that disappearance as `removed` while retaining the older snapshot.

### Scoring and freshness

Approved gold calls are a **correction overlay**: the extracted value and the adjudicated
value are kept side by side. Nothing rewrites the raw extraction JSON or the run DB.

`scripts/run_recall_suite.py` defaults to `--review-gold-sync auto` and
`--review-gold-tier cardiac`: when
`GVF_REVIEW_GOLD_TOKEN` is configured it pulls a fresh snapshot before scoring
and reads the SQLite overlay directly. For release/headline measurements use:

```bash
python scripts/run_recall_suite.py \
  --review-gold-sync required --review-gold-tier cardiac --score
python scripts/run_recall_suite.py \
  --review-gold-sync required --review-gold-tier all --score
```

`required` fails before scoring if authentication, network access, schema,
status gating, record count, or checksum validation fails. It never falls back
to a stale cache. `off` gives an explicit unadjudicated baseline.

The scheduled **Azure review gold sync** GitHub Action exercises the live
contract daily and on demand. Its ephemeral smoke cache is not a replacement
for the local canonical run DBs; the required sync immediately before a metric
run is the freshness guarantee.

The ingester verifies that the file contains gold approval metadata and only
accepted `gold_standard`/legacy `adjudicated` statuses. `disputed` and `withheld`
audit rows fail closed so they cannot silently alter evaluation metrics.

Approved gold remains a correction overlay: raw extraction JSON and run DB rows
are not rewritten. This keeps model output and human truth separately auditable.

---

## Files

| File | Role |
|------|------|
| `cli/gvf_run.py` (`step_publish_review`) | The opt-in publish step. |
| `cli/__init__.py` (`gvf-run --publish-review`) | CLI flags. |
| `scripts/ingest_review_adjudications.py` | Authenticated pull, validation, matching, transactional current-view update, and immutable snapshots. |
| `scripts/manage_review_gold.py` | Snapshot/change inspection, custom tiers, and audited reversible exclusions. |
| `scripts/run_recall_suite.py` | Fresh-sync gate and live overlay consumer. |
| `gene_variant_fetcher_gold_standard/adjudications/review_gold.sqlite3` | Local gold DB + correction overlay + sync audit. |
| `.github/workflows/review-gold-sync.yml` | Daily/on-demand live contract smoke. |
| `Variant_Browser/scripts/gvf_publish.sh` | Publish endpoint (owned by the browser). |
| `Variant_Browser/review/api.py` (`live_gold_standard`) | Machine-authenticated Azure read contract. |

## Coverage

The review DB now includes carrier evidence for KCNH2, KCNQ1, SCN5A, RYR2,
BMPR2, BRCA1, and BRCA2.
TTR / ALPL / N4BP2L1 have no GVF extraction yet.
