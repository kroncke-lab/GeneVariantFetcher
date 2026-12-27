# GVF Handoff Tasks

Last reviewed 2026-12-27.

## Whole-paper reader scale-up — 2026-12-01

One GPT-6.2 Sol max request per gene and paper, over the whole local packet,
is the candidate replacement for the model stages of extraction: tier filters,
table router, tiered extraction, claim verification and count recovery.
Discovery, acquisition, source conversion, the corpus, SQLite migration, the
trust gate and review publishing stay. `gvf-run` remains the code default until
the gates below pass. Thresholds marked "proposed" are for Brett to set.
[Reader evaluation](docs/evidence/fulltext_cardiac_effort_20261201/README.md) ·
[Readiness checks and reviews](docs/evidence/fulltext_cardiac_effort_20261201/SCALE_READINESS.md)

**Next work.** Check that the reader can access the source material (Gate 1)
and resolve unmatched variants and missing phenotype counts with curators
(Gate 6). Verify study arm, diagnosis and assessment status before using
counts in penetrance estimates. See [setup](docs/QUICKSTART.md) and
[current results](docs/RECALL_STATUS.md).

**Before tuning,** follow the [carrier holdout](benchmarks/carrier_holdout/README.md).
Use only development papers for tuning and error analysis, including when
replaying saved responses. Keep test paper identities, outcomes and error
examples out of prompts and fixtures. These papers have been exposed in
earlier work. This freeze limits further tuning. Independent validation still
requires fresh papers.

### Reference review before further tuning

Use the development queue only. Confirm the counting unit before treating a
missing affected count as a reader error. In KCNQ1 PMID 17192539, keep
pedigrees separate from people. Check the G186R label against the source
DNA in PMID 20186784. For KCNH2 PMID 26173150 compare the stated carrier
total with the phenotype-derived total before revising extraction.
Record approved corrections through the [review process](docs/VARIANT_BROWSER_INTEGRATION.md).
Preserve the historical answer keys and report sensitivity analyses separately.

### Measured so far

- [x] Compare full-source Azure Sol max and Astra low, medium and max on the same 150 previously annotated cardiac papers, including 50 additional source-verified papers. [Evaluation and scale inventory](docs/evidence/fulltext_cardiac_effort_20261201/README.md).
- [x] Verify an original clinical observation and a prior human count annotation in each of 50 full-text cardiac papers. Preserve source locations, count roles and paper hashes in the [benchmark evidence](docs/evidence/fulltext_cardiac_20261130/README.md).
- [x] Compare the production reader before and after the table changes using identical saved responses for identical requests. Measure source recovery separately with the published SCN5A supplement.
- [x] Use the two BRCA2 publications with VariantBrowser adjudications. The Chinese paper enters the full-text comparison, and the accessible Danish publisher table supports a separate four-variant check.
- [x] Recheck the Sol result at no cost (2026-12-01): the score reproduces from
      raw responses (1,182 matched, 199 unmatched, 87 missed); all 150 packets
      render to the stored prompt hash; 1,385 of 1,387 identity quotes and 1,926
      of 1,932 count quotes are verbatim in the packet; local token estimates
      equal billed input within 0.01%. Grok 4.7 and Gemini 4 Neon reviewed the
      decision. [Readiness checks](docs/evidence/fulltext_cardiac_effort_20261201/SCALE_READINESS.md)

### Gates before the corpus run, in order

**December 15 local preflight.** See `results/gvf_execution_readiness_20261215/README.md`.
The body and token screens, staged sources and reversible packet compaction
bring nominal reference access above the December 4 target. Gate 1 remains
open pending source checks and integration. For Gate 6, use the blinded draw
in `unmatched_review/reviewer/` separately from the count and figure queues.
The evening offline audit is in `results/gvf_release_audit_20261215/`.
Use `queue/screened_v1.jsonl` only for a separately approved, screened
benchmark. It is a subset of the remaining plan. Never submit both. Check
the publication holds and alternate local packets before publisher retrieval.
Keep archive cohorts in separate databases. Review the import-order test
in `validation/proposed/` before combining conflicting cDNA-only identities.
The control-table safeguard currently applies to the offline scorer only.

The authorized balanced v1 pilot subsequently passed Gate 7. Do not resend
`operations/balanced100_v1.jsonl`. The 410 other jobs are still unsent.
See `results/gvf_paired_experiment_20261215/README.md` and the measured
results in `docs/RECALL_STATUS.md`. Keep the other gates separate.

- [ ] Before interpreting phenotype pairs, separate study arm, symptoms,
      assessed target disease and unknown status. Test control-table and
      genotype-negative relative handling on the saved packets. Require
      independent source review of diagnosis and ascertainment before any
      estimate. Keep unsigned or complement-derived counts out of fitting.

- [ ] **Gate 1, admission ($0).** Measured 2026-12-04 with
      `scripts/build_reader_jobs.py`: 4,570 jobs reach 5,961 of the 6,971
      reference rows (85.5%) in 1,126 reference papers. The earlier 89.4%
      estimate counted 334 packets that the body screen now sends to
      acquisition: 296 publisher access pages and 38 abstract-or-short
      records, holding 215 reference rows. The target was reset from 89% to
      86.5% (Brett, 2026-12-04) when the list stood at 4,609 jobs and 6,031
      rows. A screen for publisher landing pages added later that day moved
      13 more reference papers (70 rows) to acquisition; a landing page whose
      folded supplement prints variants is still read
      ([check](docs/evidence/independent_check_20261204/README.md)). The
      measured 85.5% is one point under the reset target: confirm the target.
      The rest is an acquisition gap, not an admission one. Papers with no
      article text are scored in a separate lane and stay out of the headline.
      Remaining: commit the builder and `pipeline/whole_paper_jobs.py`, so the
      job list comes from a tracked command.
- [x] **Gate 2, database path ($0).** Passed 2026-12-04 on the 150 saved Sol
      results. No paper matches fewer reference rows from the database than
      from the raw response, except one row rejected by the quote check: 1,189
      against 1,182 by maximum one-to-one matching. The first-fit total the
      gate first named depends on row order, so the criterion is now stated
      per paper. Every masked value names its rule; a second load inserts
      nothing; a row whose identity quote is absent from the packet is
      rejected. Trusted export: 1,179 matched, 149 unmatched, 90 missed;
      carrier error with a missing count scored as zero is 0.689, against
      0.636 for the raw response and 0.920 before the trust-gate repair.
      [Evidence](docs/evidence/reader_db_path_20261204/README.md)
- [x] **Gate 3, unselected reference papers (about $15 to $20).** Passed
      2026-12-04 on 100 unseen reference papers (`100/100` complete, `$8.88`
      metered against a `$40` ceiling; one transient retry). Proposed criteria
      met: `structured_body` matched `64/70` (`91.4%`) raw and `63/70`
      (`90.0%`) trusted (target ≥ 85%); `abstract_only` returned `17` counts
      across 15 papers, all `17/17` with verbatim packet quotes (`0` withheld).
      Full-text headline (70 papers, 112 ref rows): `95/35/17` (`84.8%`
      recall, `73.1%` precision) raw; `93/28/19` (`83.0%` recall, `76.9%`
      precision) trusted; `unstructured` `31/42` (`73.8%`) raw / `30/42`
      (`71.4%`) trusted; `access_or_short_page` `29/35` (`82.9%`);
      `abstract_only` `14/27` (`51.9%`, `100%` precision). Exposed one `$0`
      adapter bug: position-free `ΔKPQ` (`SCN5A 8917568`, `11333173`) lost all
      DB identity slots and accounted for both rows dropped between raw and
      database. [Evidence](docs/evidence/reader_gate3_20261204/README.md)
- [x] **Gate 4, papers that should return nothing (about $10).** Passed
      2026-12-04 under Brett's ruling that day: a patient variant studied only
      in cells or animals keeps its row with no count, so what counts against a
      paper is a row credited to other studies or an engineered construct.
      First sample, groups 1 and 2 (40 papers), frozen prompt and current
      adapter: one audited real carrier, five kept patient variants, four
      engineered constructs and no review row (the adapter removes those in
      code). That is 1.0 per 10 papers, at the threshold. With `v2_clinical`:
      none in 52 papers (the 13 first-sample papers re-read and 39 new review
      and cell-based papers). No count came back from a non-clinical paper in
      any reading. Row classes were assigned from each row's quote, not by a
      curator ([first sample](docs/evidence/reader_gate4_20261204/returned_rows.csv),
      [second sample](docs/evidence/independent_check_20261204/gate4_fresh_rows.csv)).
      Spent `$6.78` in three runs. The earlier closure at `0.75` per 10 divided
      3 rows by 40 papers, 27 of them never re-read.
      [Gate 4 audit](docs/evidence/reader_gate4_20261204/README.md) ·
      [closure run](docs/evidence/cardiac_fulltext_improvements_20261204/README.md) ·
      [independent check and ruling](docs/evidence/independent_check_20261204/README.md)
- [x] **Gate 5, second generation (about $10 to $15).** Passed 2026-12-04
      (`$3.52` metered against a `$12` ceiling; Brett sign-off on 21/21
      single-call pass): `21/21` sent requests returned valid second readings
      (`20` on attempt 1; `RYR2 28404607` on attempt 2 after truncating at 32k
      output tokens), median per-paper identity overlap `1.0000` (pooled
      `0.9940`, 20/21 identical; the 1 paper at `0.7778` rephrased one splice
      variant `G to C` vs `G>C`), and `34/34` (`100.0%`) previously exact
      verified cells unchanged (targets ≥ 0.90 and ≥ 95%). `KCNQ1 32893267`
      (801,329 tokens) was held before sending (`held_input_limit`, over the
      350k runner cap and current 400k TPM deployment) and is tracked under the
      oversize-packet lane below.
      [Evidence](docs/evidence/reader_gate5_20261204/README.md)
- [ ] **Gate 6, curator review (curator time).** Adjudicate a hash-ordered 60
      of the 199 unmatched rows and the figure-versus-text disagreements
      ([image example](docs/evidence/fulltext_cardiac_effort_20261201/FIGURES.md)).
      Review count abstentions on affected and unaffected fields: Sol supplied
      unaffected on 40 of the 117 reference rows that record one. Three
      curation rulings settled by Brett on 2026-12-04 (recorded in
      [EXTRACTION_CONTRACT.md](docs/EXTRACTION_CONTRACT.md#curation-rulings--december-4-2026)):
      (1) a listed clinical variant row with no printed count counts as 1
      carrier (e.g., `RYR2 28404607`); (2) drug-induced QT prolongation does
      not count as affected for inherited LQTS, and must be explicitly noted as
      `diLQTS`; (3) patients in a genetic-testing referral series are judged
      per cohort from the study's cohort characteristics rather than by a
      blanket rule (previously on the 150 papers the adapter withheld 31 and
      kept 143 exact affected counts from the same two tables,
      [counts](docs/evidence/reader_db_path_20261204/referral_table_counts.csv)).
      A fourth ruling the same day: a patient the paper itself reports is at
      least one carrier, and a variant only expressed in cells or animals, or
      hypothetical, keeps its row with no count. It is carried by prompt
      version `v2_clinical_patient`. On 40 papers (`$8.20`) all 28 patient
      rows that had no count now carry one and 21 match the reference; it also
      gives one carrier to six variants of `KCNH2 29752375` that the reference
      holds at zero, and nine more unmatched rows carry a count.
      Remaining: curator adjudication of the 60 unmatched rows, figure-vs-text
      disagreements, and unaffected abstentions. The rulings, the notation and
      landing-page repairs and the `v2_clinical` and `v2_clinical_patient`
      prompts are in the working tree; `v1` stays the default prompt
      ([changes](docs/evidence/cardiac_fulltext_improvements_20261204/README.md)).
      An [independent check](docs/evidence/independent_check_20261204/README.md)
      reproduced every number and found the new count rules changed two
      papers, both in the 150-paper panel; on 40 papers never used before the
      adapter changes moved nothing and `v2_clinical` cut unmatched rows from
      30 to 22 with recall unchanged.
- [x] **Gate 7, pilot through the production path (passed 2026-12-15).** One
      hundred jobs, 25 per gene, with the runner, ledger and stop rules below.
      Pass: at least 97% valid within two attempts; cost within 1.3 times the
      size-band projection; RUN_STATUS records every failure.
- [ ] **Corpus run.** After gates 1 to 7. Projection for the 3,577 single-call
      jobs was $781; the rebuilt job list adds smaller packets. Score the
      resulting databases against all reference rows with
      `scripts/run_recall_suite.py` and record the result in
      `docs/RECALL_STATUS.md` as the first end-to-end reader measurement.
      The curated papers can be read first:
      `docs/evidence/reader_curated_fulltext_20261204/select.py` lists them
      without a model call (1,126 papers; 907 not yet read under the frozen
      prompt, 13.7 million input tokens; nothing frozen or sent yet).

### Build before the corpus run

- [x] Carry the [target-disease and adjacent-phenotype ruling](docs/EXTRACTION_CONTRACT.md#target-disease-and-adjacent-phenotypes)
      through the V3 whole-paper reader, database adapter and trusted export.
      Verify both SCN5A p.Arg376His brothers' Brugada assessments, exact
      findings and timing, the published disease partition, and abstention on
      the primary unaffected count. [Family verification](docs/evidence/scn5a_family_v3_20261203/README.md).
- [x] Ran the [blinded four-gene comparison](docs/evidence/blinded_cardiac_v3_20261203/README.md)
      on 16 fresh papers. Against frozen V2, V3 trusted exact affected counts
      fell from 9/10 to 8/10 and unaffected counts from 1/2 to 0/2. V3's
      35/41 correct raw person–allele classifications became 0/41 in the
      trusted export.
- [x] Repair pedigree and table-row linkage and explicit negative subgroup
      verification by replaying the frozen December 3 responses. The V3
      trusted export keeps 32 of 41 reference person–allele observations, 20
      in the right class (none before); affected counts 9/10 and unaffected
      2/2 exact. Measured on the papers the repair was developed on.
      [Replay](docs/evidence/phenotype_repair_20261204/README.md)
- [ ] Repeat the blinded test on a fresh, curator-reviewed set with
      individually assessed unaffected and adjacent-only carriers.
      Decide how an rsID-only observation is exported. Classify the
      12 linked affected people that the export still reports as unknown or
      other.
- [ ] Choose the corpus prompt (Brett). The frozen `v1` keeps every row and
      leaves 20 of 175 matched patient rows without a carrier count on the
      Gate 3 and unused-40 papers. `v2_clinical_patient` fills those and drops
      review and engineered rows, but also drops patients the paper re-describes
      from earlier reports, which the reference counts in `RYR2 34546788`.
      Confirm first whether a patient credited to an earlier report counts
      again in the citing paper (applied as no).
      [Check](docs/evidence/independent_check_20261204/README.md#the-ruling-on-patients-and-cell-only-rows)
- [ ] Before any prompt that labels study design is used: the trust gate's
      `study_type_mismatch` rule removes the one-carrier count of a patient
      reported by a cell-based paper (`RYR2 23684427`, donor of the studied
      cells). Add a narrow exception with a test.
- [x] Production runner outside `benchmarks/`: `scripts/run_reader_jobs.py`
      on `pipeline/whole_paper_runner.py`. One result per gene and PMID,
      resume from receipts, every packet digest and prompt checked before the
      first call, and the run stops if the served model changes. Unit-tested
      with a stand-in reader; ten deliberate breakages each fail a test.
- [ ] Verify live digests with `scripts/build_reader_jobs.py` (Gate 1).
      Recheck the two earlier index discrepancies for KCNH2 36961397 and RYR2
      32508047.
- [x] Adapter and deterministic checks (gate 2): quote present in the packet;
      affected plus unaffected no greater than carriers; rows from a table
      captioned as an external database excluded; then the trust gate, so
      reports read the trusted projection.
- [x] Spend ledger and stop rules, in the same runner: list-price USD from
      receipts, a required ceiling that each request's worst case is reserved
      against, and stops on the share of unusable responses and of
      rate-limited requests. A request that times out leaves no usage to
      price.
- [ ] Capacity. The Sol deployment is back at 400,000 tokens per minute after
      running the benchmark at 4.8 million. A long-context packet needs more
      than 400,000 to be admitted at all; give those jobs their own batches.
- [ ] Schema failures on catalogs fall back to the typed output in
      `benchmarks/codex_paper_eval/structured_azure.py`; a second failure goes
      to the curator list.
- [ ] The 28 packets over the input limit (22 after trimming): table-aware
      segments with headers, footnotes and gene scope repeated, or the
      deterministic table parser alone. Separate budget.
- [ ] The 542 jobs that share a PMID with another gene: flag one quoted row
      claimed by two genes.
- [ ] Verify `scripts/reader_limitation_worklist.py` routes missing supplements
      and figures to acquisition and sends schema failures and partial
      coverage notes for curator review.

### Older sections under this direction

Raised, because the reader can only read what was acquired and converted: the
discovery items (disease clause, alias vetting, Europe PMC paging), the
partial linked-supplement top-up, "2. Recover missing source before adding
inference", table-aware PDF conversion and the giant-packet policy.

Unchanged: curator and reference decisions, the scorer and matcher items,
Variant Browser publishing, and the grant analysis sections.

The [December reader projection study](docs/evidence/reader_table_cohort_projection_20261220/README.md)
records a separate experiment. It does not activate that rule for the production pipeline.

The following production work remains parked because the whole-paper
reader bypasses these steps. This includes table router and Markdown
parser defects, the pre-scan and short-circuit items,
count recovery (Step 3.55) and claim verification, the pedigree lane, the
title tier and the table-cohort projection, and the phenotype-header owner
decisions (2) to (22) other than (1), (3), (10), (11), (20) and (21), which
are contract or operations rulings the reader inherits. Do not delete these
items or their code on the strength of the benchmark: the table parser is
the current answer for catalog counts and oversize packets.

## Turnkey literature phenotype/genotype pipeline, second round — 2026-11-15

On `main` since 2026-11-16 (not pushed to the remote). GPT-6 Astra, Grok 4.7
and Opus 5.5 reviewed the round (54 findings); the fixes landed 2026-11-16. A
second three-model debris audit and its cleanup landed 2026-11-17.

### November protocol work

- [x] Row-level phenotype cells: one gold-free reader
      (`pipeline/phenotype_cells.py`) for the Markdown parser and the table
      router; explicit unaffected headers shared with the phenotype guard;
      Step 3.65 somatic-versus-germline labels with trust rule tg7.
- [x] Pedigree lane reachable behind `EXTRACT_PEDIGREES` (now default off);
      figure-fill corroboration audit always recorded, promotion opt-in.
- [x] One provider key runs every stage; the doctor checks each stage's model
      before any work; configuration errors never echo credential values
      (`Settings` hides its input in errors); abstracts fetched 200 PMIDs per
      EFetch; tests isolated from the developer's `.env`.
- [x] Review fixes (2026-11-16): both parsers choose and read phenotype columns
      through one rule; negated, hedged and contradicted negatives are null;
      allele pairing by position or codon; carrier totals exclude
      phenotype-named and earlier-report counts; the somatic label needs an
      explicit somatic statement or a same-patient normal comparison, with
      evidence attached by record; figure promotion decided at gate time;
      stage defaults keep every earlier configuration; the doctor judges the
      stages the invocation runs; PubMed reads held to the count measured
      before them; a walk whose papers all fail extraction fails the run.
- [x] Debris cleanup (2026-11-17) after a second Opus 5.5 / GPT-6 Astra /
      Grok 4.7 audit: superseded entry points, an unreachable synonym-relevance
      lane, the harvester's unused in-process scout, a write-only acquisition
      queue, test-only compatibility wrappers and about 60 stale statements
      removed or rewritten; the protocol fingerprint now covers the phenotype
      reader and the other modules that decide identities or counts.
- [ ] **Raise count supply in the harness (parked, see the first section).** Step 3.55 count
      recovery is off by default while `docs/ARCHITECTURE.md` records carriers
      NULL on 58.4% of correctly identified gold variants, and the held-out set
      supplied unaffected counts for 20 of 348 variants. Fix the quote binding
      (item below), dry-run it on opened locks, then decide the default.
      `pipeline/table_phenotype_coverage.py` already lists clinical tables whose
      affected/unaffected fields stayed empty, but only inside extraction JSON:
      surface that list in RUN_STATUS and RUN_REPORT.
- [ ] `pipeline/patient_row_phenotype.py` is a third reader of phenotype cells.
      It runs on every extraction, never overwrites a value, but counts a bare
      "no" / "none" / "normal" under a symptom header toward unaffected where
      `pipeline/phenotype_cells.py` abstains, and the trust gate treats its
      stamp as audited. Route it through the shared reader or record why it
      differs (owner decision (1)).
- [ ] Found by the 2026-11-17 audit (behaviour, not debris):
      Europe PMC is read one page of at most 1,000 and an outage aborts
      discovery instead of being listed (`utils/pubmed_utils.py::query_europepmc`,
      `gene_literature/discovery.py`);
      `gvf discover` and `python -m cli.automated_workflow` do not export
      `--email` as `NCBI_EMAIL` the way `gvf extract` does;
      `scripts/recover_counts.py` reads the raw `count_recovery_model` instead
      of `get_count_recovery_model()`;
      failed figure reads are cached and exit 0
      (`scripts/extract_figure_variants.py`), and PubTator / ClinVar fetch
      failures become skipped batches with exit 0;
      a missing Chromium does not fail the doctor on a full-recovery run;
      the supplement-gap warning always says "extraction found only 0"
      (`harvesting/orchestrator.py` passes 0);
      `scripts/discover_recall.py::find_default_filter_progress` guesses local
      data paths without `local_data_discovery_disabled()`;
      `pipeline/count_recovery.py::corpus_root` is a second corpus resolver
      beside `pipeline/steps.py::_resolve_corpus_dir`;
      the fingerprint still omits `tier3_verifier_reasoning_effort`, the
      scanner limits, and the modules that choose what text extraction reads
      (`pipeline/data_scout.py`, `preprocessor.py`, `source_quality.py`,
      `harvesting/content_validation.py`);
      `docs/RECALL_STATUS.md` line "Current local scored artifact" is the
      default input of the recall-audit tools but sits under a historical
      heading;
      `gvf reharvest` (`harvesting/html_body_fetcher.py`) is registered,
      undocumented and untested: document it or remove it;
      `scripts/prepare_review_cohort.py` writes BMPR2 and a home-directory path
      into every cohort README.
- [ ] Off-target gene guard false positive: `table_router._gene_symbol_tokens`
      upper-cases every 3-12-letter word, so ordinary words (Syncope, Trio,
      Maternal) read as other genes' symbols and a clinical table with no gene
      column loses every row (RYR2 33606749 and 26114861 Table 1, 36 probands
      each). Count only tokens upper-case in the source or known symbols;
      replay the corpus.
- [x] Bind explicit LQT subtype labels in a Markdown genotype column to
      the target gene. On PMID 18452873, the updated reader removed three
      off-target KCNQ1 rows and five off-target SCN5A rows.
      [Development replay](docs/evidence/fulltext_gvf_20261130/README.md)
- [ ] Router mapping defects seen in the phenotype hand-check: 34860437
      `Gene/NM` mapped as the protein column; 22682623 `No. Observations` not
      read as carriers (E1308X has 4, stored 1); 28438721 rowspan continuation
      rows shifted one column left.
- [x] Bind control status to evidence about the participant. Replays on
      SCN5A 16712702 and BRCA2 24372583 removed four unsupported phenotype
      splits. The explicit control table in SCN5A 20129283 retained its rows.
- [ ] Run one BRCA2 database through Step 3.65 before relying on the somatic
      mask; it is unmeasured on cancer-gene runs.
- [ ] Paired `EXTRACT_PEDIGREES` run on gold-118 to measure the pedigree lane.
- [ ] Step 3.55 count recovery (default off) still binds a quote on the exact
      notation when its variant scan is incomplete and accepts another change at
      the same residue; Step 3.45 no longer does. In
      `pipeline/count_recovery.py::quote_binds_variant` replace the
      residue-number test with `count_repair.scan_names_only_target` (import
      inside the function; probe `tmp/fix_C/probe_recovery_binding.py`).
- [ ] One live 3-PMID check that batched abstracts match single-PMID replies.
- [ ] `_paper_check_reachable` (cli/gvf_run.py) now uses the
      `config/settings.py` credential helpers, but still counts an `openai/`
      model as reachable with an Azure key alone, which `utils/llm_utils.py`
      does not route to Azure. Decide and fix.
- [ ] One live PubMed search of a query over 9,999 hits (SCN5A with its NCBI
      aliases, about 39,825) to confirm the whole-query tolerance of 10 causes
      no spurious failed queries; decide whether a shortfall within tolerance
      should surface in RUN_STATUS.
- [ ] `scripts/run_priority_extraction.py` exits 0 when every selected paper
      fails extraction, so a full-coverage walk runs to its cap before gvf-run
      reports the stage failure; RUN_STATUS `summary.papers` counts Step 2
      only. Stop early and fold walk counts into the summary.
- [ ] Figure pass: a per-PMID report cached with the pedigree lane on is
      re-read in full when `EXTRACT_PEDIGREES` flips and the paper has a
      pedigree-captioned image (one vision call per figure). Rebuild
      per-figure results from the cached JSON instead.
- [ ] Somatic check: a somatic statement about another gene whose symbol is
      written with a space ("AKT 1 E17K") is not excluded by the gene scope.
- [ ] BRCA1 16455195-style cells ("E (1)", "F 4 (2)") are not parsed as
      counts; the row gets one carrier from the one-carrier-per-row rule.
- [ ] Count cells that print several numbers ("1/2/12" cases / total found /
      tested in BRCA2 19476645; "23/75") are not parsed; the row now abstains
      on carriers instead of taking 1 (86 Markdown rows in 7 BRCA papers).
      Parse the labelled parts when the header names them.
- [ ] Somatic check: when two observations of one variant in one paper carry
      identical counts, neither reads the count records, so a tumour-only one
      stays unlabelled. Store the penetrance row id on each count fact at
      insert and attach evidence by that id.
- [ ] Pedigree legend entries that differ only after the shape word
      ("half-filled square (upper half)" versus "(lower half)") collapse to one
      symbol, so an exact match stays uncertain. Prefer an exact normalized
      symbol match before reducing the description (lane is off by default).
- [ ] Phenotype columns named for a condition ("Clinical lipoatrophy", LMNA
      22938045, 13 patients) or headed only "Events" (MYBPC3 35004917) are not
      read. A safe rule needs the run's disease phrase, not the header alone.
- [ ] Vertical parser: BRCA1 21735045 emits nine cDNAs from a primer table
      (null counts) and BRCA1 12677558 reads the legacy name "T300G" as a
      protein change; confirm against the papers.
- [ ] Expose `pipeline/steps.py::_resolve_corpus_dir` as a public helper with a
      quiet mode; the parked final check calls it per paper and warns each time
      the corpus is unreachable.
- [ ] Spreadsheet continuation rows with `nan` cells are not forward-filled
      (RYR2 38551768 now abstains instead of inheriting the proband's row).
- [ ] MYBPC3 11499719: an explicit "No clinical phenotype" sits in a bare
      "Age at Onset" column neither parser reads; needs the Markdown column
      selection to read negatives there.
- [ ] **Brett decides:**
      (1) symptom-free rows — a bare "No"/"Neg" under Symptoms or Clinical
      features is now null; gold reads 28438721's as unaffected, but 34860437's
      are diagnosed LQTS patients, and `pipeline/prompts.py` lines 74 and 77-79
      disagree on which rule holds;
      (2) cohort-ascertained values — 18 router rows were affected only through
      how the study was ascertained; should a cohort-level lane restore them?
      (3) whether "Age at onset of <condition>" counts for any condition or only
      "Age at diagnosis of ...";
      (4) BRCA1 26681312 "Clinical history: None" (16 rows, now null);
      (5) "Clinical criteria" columns not read as phenotype (BRCA1 24884479,
      15 rows); (6) bare "Age at diagnosis" columns (BMPR2 21801371, 36 rows of
      PAH patients now null);
      (7) pedigree rule (b): may the stored text-extraction carrier count serve
      as the roster's carrier total (recommendation: no);
      (8) done: a trust-gate failure is a stage failure when Step 3.65
      labelled any tumour-only observation in this run; open: whether labels a
      skipped check left from an earlier run should count too;
      (9) whether RUN_REPORT shows count-recovery status;
      (10) LiteLLM's import-time `.env` walk-up makes a run started in a
      worktree load the main checkout's `.env` (`LITELLM_MODE=PRODUCTION`
      would stop it);
      (11) history columns — the carrier's own clinical/personal/cancer
      history is read as phenotype (BRCA1 26681312, 28495237, 31076742); a
      bare "None" there stays null as in (4): say if history columns should be
      excluded outright;
      (12) a dated-diagnosis header with " or " is accepted only when every
      alternative names a disease;
      (13) a Markdown table with a family count beside affected/unaffected
      people columns now gives the family count as carriers (2,5,3) where the
      router gives the people sum (8,5,3);
      (14) earlier-report count tokens (`literature`, `database`, `entries`)
      are broad: a study's own "patients in our database" column would lose
      its count;
      (15) with `MODEL_PROVIDER=azure` and `VISION_MODEL` unset, figure vision
      stays on `gpt-5.3-codex-1` with a run warning, rather than moving to the
      GPT-5.4 deployment as a sole Azure key does;
      (16) an explicit provider keeps the long-standing cross-provider stage
      defaults while their keys are present, instead of owning every stage;
      (17) `get_settings()` now initializes the runtime, so every script loads
      the repo `.env` and `GVF_EXTRA_ENV_FILE`;
      (18) a full-coverage walk that raises is a stage failure, and a partial
      batch import that a later batch repairs stays a warning;
      (19) re-gating alone cannot turn figure promotion on for an existing
      database (Step 3.45 must be replayed), and the trust rule prefix is now
      tg9 (bumped 2026-11-30; tg8 hashes in kept databases predate it);
      (20) a measurement beside "asymptomatic" reads null whatever its value
      ("QTc 400 ms, asymptomatic" as well as "QTc 520 ms, asymptomatic"), and
      a denial beside a negative in one clause ("No syncope - asymptomatic")
      reads null: part of decision (1);
      (21) any cancer in a "Personal history of cancer" column counts as
      affected for the carrier ("Yes (colorectal)" in a BRCA1 carrier);
      (22) the somatic label abstains when a doubt sits in the same statement
      or in one about the origin, and when an aim precedes the phrase ("We
      sought somatic mutations and identified ..." stays unlabelled).

## Recall/precision plan from the GCF brief — 2026-10-17

- [x] Review the GCF-written brief against the code and record the $0
      measurements it asked for on the seven opened locks (no lock opened, no
      gold read beyond opened locks, no LLM calls). Evidence and the resulting
      priority order: [`docs/evidence/zero_cost_measurements_20261017/README.md`](docs/evidence/zero_cost_measurements_20261017/README.md).
      Corrected plan draft awaiting review: `tmp/gvf_recall_plan_draft_20261016.md`.
      Routing for `grok-4.7` / `gpt-6.1-sol` landed in `utils/llm_utils.py`;
      no arm has run.
- [ ] **Brett decides (plan §0):** commit or split the uncommitted 2026-09-27
      iteration and the 2026-10-17 dead-code removal; gitignore or relocate the
      untracked `reports/` tree that this file links into; choose which of
      cont120 06–11 any confirmation may burn, since `TASKS.md` reserves them
      for the projection confirmation below; whether the guard's two copy
      rules (`copied_carriers_onto_affected`, `figure_copied_phenotype`) stay
      "clear" or become "flag" now that opened locks show ~3 gold-exact values
      destroyed per wrong value killed.
      2026-11-14: the first two are settled — the uncommitted work is
      committed and `reports/` is git-ignored, with links into local-only
      trees turned into code paths (the link gate now requires tracked
      targets). The cont120 choice and the copy-rule choice are still open.
- [x] Deterministic short-circuit replay (2026-10-17): of the 101
      "condensing" rows, 63 are per-centre duplicate gold rows on SCN5A
      20129283 that the predictions already contain, 26 are `IVS`-named gold
      rows on RYR2 28404607, 5 are unpairable notations, and 7 on three papers
      are real (all found by the regex pre-scan; the parser skipped Tier 3, or
      the 350-char condensed text tripped the 500-char floor on KCNH2
      19157587). Not a lever. Decomposition and the Tier 3 probe:
      [`docs/evidence/zero_cost_measurements_20261017/README.md`](docs/evidence/zero_cost_measurements_20261017/README.md).
- [x] **Fix before committing the 2026-09-27 parser changes:** on KCNQ1
      19841300 the new paired-HGVS logic emits 51 `c.` identities from a
      header-less table whose "nucleotide change" column holds gene-relative
      genomic positions (`101352 G>A` → `c.101355G>A`); KCNQ1's CDS is ~2 kb.
      Add a plausibility bound (cDNA position ≤ transcript length from
      `utils/gene_metadata.py`) or refuse the cDNA label when the header is
      inferred from a data row. Regression: replay the frozen source with
      `scripts/replay_structured_tables.py`.
      Done 2026-11-14: `parse_routed_table` now drops a `c.` label whose
      exonic position exceeds the gene's coding sequence
      (`utils/gene_metadata.py::max_cdna_position`, skipped when no length is
      known) or, for a bare number the parser prefixed itself, whose codon
      disagrees with the row's protein change, keeping the protein; the replay
      now emits 3 `c.` identities (all intronic and correct) instead of 67.
      The diagnosis above was wrong in three ways: the numbers are exon
      numbers fused onto cDNA positions by PDF table extraction (exon 10 +
      `1352 G>A` → `101352 G>A`, i.e. R451Q), the pre-iteration router emits
      the same strings, and the apparent off-by-three is simply the next row —
      the first data row sits in the header slot and is never emitted.
- [ ] Header-less routed tables lose their first data row (it is taken as the
      header). On KCNQ1 19841300 that drops P73T, V288fs/60, R451Q, R518X and
      L619M. When the header cell over the mapped cDNA or protein column itself
      parses as notation, parse the header line as data row 0 under the same
      guards; replay the corpus before enabling.
- [ ] `pipeline/table_router.py::_AA_TOKEN` accepts any three letters as a
      residue code, so `SCN5A` or `HbA1c` normalize as protein changes and a
      Gene column can be mapped as the protein column (SCN5A 22840528 Table 2
      gives every row the protein "SCN5A"). List the real three-letter codes.
- [ ] Carry unmatched pre-scan identities forward as identity-only rows when
      the deterministic parser short-circuits (the forced Tier 3 probe on RYR2
      28237968 recovered 0 of 5 and hit the 15,000-token Grok output cap on a
      137k-char body), and send FULL_CONTEXT when the condensed text is under
      the 500-char floor (KCNH2 19157587 was skipped at 350 chars with a
      7,505-char body on disk; Tier 3 on the full text returns Q738X). Small,
      cheap; measure counted extras on the same replay before enabling.
- [ ] Per-deployment request pacing for the Grok deployment (52 retried 429s
      across the seven locks; cost and wall-clock, not recall).
- [x] Discovery ($0): the production query set returns 82.3% of the 1,534
      gold PMIDs without synonyms and the 1,500-per-source recency cut then
      drops 128 of those (KCNQ1 62, RYR2 43). Rerun
      `scripts/recall_audit/discovery_gold_coverage.py` with the synonyms
      `gvf-run` resolves, then replace the cut with paging through all hits and
      re-measure. Do not switch to a relevance sort (worse on SCN5A) and do not
      add Europe PMC as wired (+1 PMID).
      Review round 2 (2026-11-16): each PubMed read is held to the count
      measured before it, and the whole query to its first count within 10; the
      request ceiling counts transport retries.
      Done 2026-11-14: every query is read to its last hit and the string-sorted
      cuts are gone; one ceiling (`MAX_PAPERS_PER_SOURCE`, default 10,000)
      applies to the merged set and warns when it removes PMIDs. Gold PMIDs
      found, of 1,502, no cap: gene-only 1,184 → 1,268; `gvf-run` synonyms
      939 → 1,384; synonyms + manual disease clause 1,165 → 1,188.
- [ ] Discovery, next ($0): the disease clause `gvf-run` appends to every
      PubMed query drops reachable gold PMIDs from 1,368 to 1,068, and
      ambiguous NCBI Gene aliases go into queries verbatim (SCN5A's `IVF`,
      `HB1`, `VF1` take the base query from 2,424 to 39,825 hits). Union an
      unrestricted gene/carrier lane with the disease lane, and vet aliases
      before they reach a query. Measure with
      `scripts/recall_audit/discovery_gold_coverage.py`.
- [ ] Score the title tier through the production path once the results
      volume is mounted: `scripts/replay_table_cohort_phenotype.py --run-dir
      <locked cardiac cont120 runs> --title-tier` against the same replay
      without it ($0). The effect of the real title in the model prompt needs
      a paid re-extraction.
- [ ] Safe partial linked-supplement top-up: 220 papers across BRCA1, KCNH2,
      KCNQ1, LMNA and SCN5A hold a partial set missing 659 advertised files.
      `--include-partial` as written re-folds files already on disk (a PMC
      top-up downloads the whole archive). Top up per file, dedupe by content
      digest before folding, then measure one fold.

## Active grant continuation — 2026-09-19

### BRCA2 repair continuation — 2026-09-27

- [ ] Finish the remaining source/count/sex/endpoint adjudications, resolve
      consortium participant overlap and align recovered table denominators
      before a pooled BRCA2 release. Keep raw databases and historical figures
      frozen. Do not promote G2508S as a validated high-penetrance example.

- [ ] Before promoting a 3D clinical-utility claim, reconcile the audit's
      age/endpoint/compound-genotype findings and define independent cohorts
      plus matched sequence/domain baselines. Existing maps remain descriptive;
      no clinical calibration or held-out performance evaluation was added.
- [ ] Before a disease-specific release, resolve the additional source
      findings in the divergence source review (`reports/figure_build_20260919/codex_resume/brca2_divergence_20260921/SOURCE_REVIEW.md`):
      LDLR W443C/G343S and other PMID24916650 negatives concern CHD absence in
      FH carriers; G663E omits an affected mother and has a splice mechanism;
      L479P's negative is unresolved. Do not silently repair frozen inputs.
      GCK V455E needs explicit endpoint/clinical-evidence handling, not a claim
      that its population-only selected zero establishes benignity.
- [ ] Reconcile the additional HNF1A/LDLR phenotype and carrier-ownership
      conflicts documented in the example source review (`reports/figure_build_20260919/codex_resume/noncardiac_residue_density_20260920/EXAMPLE_REVIEW.md`)
      before disease-specific release, in a separate version. Do not silently
      repair frozen inputs. R272H's current A4/U1 source contribution is verified.
- [ ] Before estimating a KCNQ1 predictive ceiling, reconcile source endpoints,
      unknown phenotypes and cohort duplication; register matched model/data
      arms and an admissible independent outcome cohort. Preserve existing
      freezes and do not recycle the exposed WP8 split or gold_120b.
- [ ] Before disease-specific release, resolve the confirmed KCNQ1 AF/SQTS
      source contributions and repeated family in a separately versioned
      analysis; do not edit frozen shards or rerun gold_120b. GCK's existing
      bins are contiguous sequence regions, not its discontinuous structural
      domains. See the dated biological appraisal for exact provenance.

This is the only active GVF checklist. Completed items from the sections
below this point were moved verbatim to
[`docs/TASKS_COMPLETED.md`](docs/TASKS_COMPLETED.md) on 2026-12-01. Current measurements and caveats live in
[`docs/RECALL_STATUS.md`](docs/RECALL_STATUS.md); completed benchmark history
lives in [`docs/RECALL_HISTORY.md`](docs/RECALL_HISTORY.md); protocol changes
are append-only in
[`docs/PROTOCOL_CHANGELOG.md`](docs/PROTOCOL_CHANGELOG.md). How to raise
gold-120 **identity** precision and cut cost (which denominator, which *lane*,
the 12 counted extras, Sol/Grok/Kimi shares, $0 vs paid) lives in
[`docs/PRECISION_COST_LEVERS.md`](docs/PRECISION_COST_LEVERS.md). How to raise
**affected/unaffected value** exact-match precision (not Gate 2; no one-off
aliases) lives in
[`docs/AFFECTED_UNAFFECTED_PRECISION.md`](docs/AFFECTED_UNAFFECTED_PRECISION.md).
Dated reports and benchmark run directories are evidence, not competing plans.

Execute the acceptance gates in order. Do not publish a new headline, update the
dashboard, enable a default-off recovery stage, or advance to a larger cohort
until the preceding gate passes and its artifact is recorded.
Every scored candidate arm regenerates the per-protocol-change figure
(`docs/figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.*`,
recipe `scripts/build_stratified_phenotype_count_recovery.py`) and every scored
run writes the companion difference view `figures/gold_difference.*` (automated
minus reference over every asserted gold row, candidate over frozen baseline;
`compare` re-renders it with the registered bounds). Link the figure from the
`docs/PROTOCOL_CHANGELOG.md` row for every protocol change. The hierarchy,
zero-imputation semantics, provenance, and visual QA requirements are defined in
`docs/PHENOTYPE_COUNT_FIGURE_POLICY.md`.

## Grant penetrance interpretation and next analysis gate

- [ ] **Next: extend BRCA2 female source coverage.** The nine-study result is
      a restricted descriptive subset, not a complete clinical curation or
      lifetime-risk model. Resolve unknown sex/endpoint/germline evidence,
      participant overlap, 22 Japanese SD1 identity/count ambiguities and
      canonical identity exclusions. Do not guess missing sex or treat another
      cancer endpoint as U. Refresh archived extraction through the reviewed
      workflow; keep the dated raw databases immutable. Audit the other genes'
      type joins before applying this newly identified indel/point-label fix
      to their empirical priors.
- [ ] **Next: compare empirical-prior estimators.** The historical singleton
      weight and M-normalized weighted variance produce excessive shrinkage
      in sparse variants. The accepted next design is a proper gene-by-type
      beta-binomial marginal-likelihood fit, followed by evaluation of a
      near-zero/higher-risk mixture if supported. Normalizing MSE alone is a
      diagnostic, not a validated replacement. Compare held-out counts and
      outcomes with priors/features fitted within validation folds; preserve
      the descriptive baseline with its full-dataset prior. The numerical
      diagnostic and rationale are saved in the BRCA2 sex/endpoint audit.
- [ ] **Next: validate the corrected posterior and count features.**
      Keep the corrected baseline, raw variant fractions and raw-kernel
      pooled-count/one-prior features under the same variant-only LOO;
      retain same-residue alternatives and report support. Zero observed
      cases can yield a zero descriptive fraction, but do not force a ≤0.1%
      disease probability from sparse observations.
      Complete source/endpoint and person/family ownership curation before
      clinical calibration claims. Refresh archived extraction through the
      source-reviewed workflow and run the registered scored comparison with
      canonical/companion figures before claiming extraction recall/MAE gains;
      current source DBs and old scored-arm artifacts were not rewritten.
- [ ] **Next: finish GCK identity/endpoints and repeat the fixed comparison.**
      Resolve 19 canonical-WT mismatches against source/transcript evidence;
      resolve ambiguous protein-key/genomic-allele identities and the W99R
      nucleotide notation conflict. Known reviewed W99R/V389L and other
      activating/hypoglycemia contributions are already excluded in the new
      primary; retain their original evidence and do not reintroduce unknowns
      as unaffected. Continue source review beyond the bounded corrected rows,
      preserving mild hyperglycemia versus diagnosed diabetes and family
      ownership. The new `residue_density_refresh_20260914/source/GCK/`
      folder owns these source decisions and remaining queues.
      Other review queues are in the original pilot's `eligibility/` folder
      and the redo's complete clinical join ledger.
- [ ] **Follow through on the structural comparisons.** Extend HNF1A, LDLR and
      KCNQ1 disease-specific endpoint/count curation beyond the reviewed sources,
      then repeat the fixed
      variant-only LOO comparisons with AM plus sequence as a required control.
      Test GPN-Star/AVI after source curation; obtain validated full-unit
      geometry for currently incomplete proteins before whole-gene claims.
      Reuse the now-frozen population-inclusive variant inventory, and resolve
      BRCA2 AlphaMissense version conflicts before its predictor comparison.
      Before outcome validation, freeze gene-specific endpoint, age/sex/time
      horizon, ascertainment and independent people/family/cohort ownership.
      Begin with HNF1A/GCK PMID 36257325 and GCK PMID 36208030 source/supplements;
      totals without a split remain unknown. Label gnomAD unaffected counts as
      the adopted assumption; preserve release/QC/AC/AN/homozygote
      and transcript/allele provenance. Correct consequence/annotation
      inconsistencies through reviewed source, not a target histogram shape.
- [ ] **Then validate on independent genotype-first outcomes.** Inventory
      population-only/common/benign/synonymous variants and keep unsupported
      risks unestimated. Compare a coherent cohort-aware model or independently
      trained prior with the historical S=10 arm; prespecify prior/common-allele
      influence sensitivity. Use identical held-out rows and cohort/family
      splits for calibration, interval coverage and predictive scores.
      KCNQ1 browser concordance and the synthetic common-variant check are not
      population calibration. No grant-ready penetrance headline until this
      analysis gate passes. Detailed acceptance sequence is in the audit.

This analysis lane does not replace the extraction/derived-count gates below.

## Completed $150 model-routing tests; derived-count acceptance gate

- [ ] **Next acceptance gate: integrate and validate the derived-count contract.**
      Freeze person/cohort/variant ownership, source coordinates, genotype,
      endpoint/timepoint, blank-versus-merged cells and duplicate/index-case rules
      before testing. The opened source diagnostics do not justify routine
      Astra use: cheaper Grok can produce the same derived counts, and the
      harder-panel Astra-only candidates are already in the retained baseline
      or answer different cohort/endpoint questions. Astra low remains an
      untested option for manual investigation; medium had no count benefit.
      Prefer structured table parsing and strict source-ID schemas. Resolve
      relatives outside the main table before promoting a packet sum to a
      paper-wide count, and preserve valid evidence through model failures.
      Compare source-validated derived values with both source adjudication and
      existing references; retain ambiguities, count-bearing identity extras and
      failed papers. A model timeout must not silently erase independently valid
      evidence. Keep the existing literal validator unchanged until a separate
      derived-count path passes. Design:
      `docs/evidence/model_routing_20260906/roster_followup_design.md`.
      The follow-ups used the original $150 allowance; the latest audit is
      `docs/evidence/astra_value_20260906/budget_summary.json` and retains
      unknown charges. Reconcile billing or establish a fresh envelope
      before a larger campaign. Only a passing fixed implementation advances to the
      unopened discovery/confirmation sequence.
- [~] **Table-cohort phenotype projection (2026-09-07, commit `e85dcff6`,
      default on).** The affected-count gap was supply, not accuracy: on the two
      locked cont120_02/03 candidates 477 of the 1,118 positive-gold affected
      values were NULL while the pipeline's carrier count on the same
      deterministic table row already equalled gold. `pipeline/table_cohort_phenotype.py`
      projects a case-series count column onto `affected` and a people-counted
      control table onto `unaffected` + closed `affected = 0`, from the table's
      own caption and header only; the paper-ascertainment tier is off. Free
      replay (`scripts/replay_table_cohort_phenotype.py`): cardiac-four
      positive-gold affected exact recovery 203→567 / 1,118 (18.2%→50.7%),
      364 new exact / 46 new wrong (all SCN5A 20129283; 45 on duplicate
      reference variants and one K1493X source/reference count discrepancy), 0 on gold
      real-split rows, identity/carriers/unaffected/counted-extras unchanged.
      agy and grok reviewed the plan first (dispositions in the evidence README).
      **Tranche 04 opened and scored** as the registry `baseline` arm running
      current main with the projection (`20260907_protocol_cont120_04_baseline`,
      identity 491/145/231, $7.75 API proxy, PLAN preregistered before opening).
      The within-arm strip ablation is a **null with a reason**: the lane ran on
      all 120 papers and classified no table, because the tranche has no
      compendium-style count table (321 per-person clinical rows, 247 model
      rows); rules 1 and 4 uninformative, 2 and 3 pass, no tranche-05 arm spent.
      **Gold flag:** RYR2 28404607 is a WES background-frequency compendium
      (6,517 clinical exomes, 97.7% VUS) whose 263 rows gold stores as 1/1/0
      affected; the lane refuses it by design and a curator must decide.
      **Fixed after the lock:** a count label pooling cases with controls
      ("BrS + LQT + Control", SCN5A 25904541) now refuses. **Open:** adjudicate
      the 20129283 per-centre gold rows (`gold_20129283_per_centre_rows.csv`);
      a per-person extension for diagnosed-subject tables (29925740-shaped,
      41 rows here) is a documented candidate, not shipped. The later source audit
      below corrects the reviewers’ identity-only fast-path diagnosis (30059973).
      **Pre-push review:** control tables now pass the caption, clinical-header,
      mixed-cohort and people-count exclusions; bare labels resolve inline
      captions. Replay restores audited prior counts and uses the scorer's
      one-to-one reference assignment. See the evidence README's review
      addendum for corrections to the original row audit and verification.
      Evidence: `docs/evidence/table_cohort_phenotype_20260907/`.

- [ ] **Confirm the projection on a gold-free, source-selected cohort, not on
      whole mixed tranches.** Two consecutive tranches (241 attempts) held no
      table the lane classifies while the opened locks held several. Before
      reading any score, select from the still-unopened tranches (06–11) every
      attempt whose frozen source contains a deterministic count table or a
      one-proband-per-row catalogue, by running the parsers and the lane's
      classifier on source only; preregister the rule, run one arm, and apply
      rules 1–6 of `docs/evidence/phenotype_supply_20260908/PLAN.md`. Record
      the selection as an abandonment-free side cohort if the registry cannot
      express it, and say so.
- [ ] **Next phenotype step:** the derived-count contract at the top of this
      file owns the remaining gap, which is 146 model-authored rows without an
      affected value on the opened locks. Per-person clinical rosters
      (29925740-shaped "Clinical diagnosis" columns) need a reader of the
      row's own status cell, never a projection. Fold the curator's answers on
      20129283 and 30059973 into gold before the next scored arm; do not
      silently rewrite either gold or source facts to pass a benchmark.

## Previous $100 improvement campaign

New implementation authorization: 2026-09-05.

Budget preference clarified 2026-09-05: count API charges only. Prefer Azure
for routine extraction, experiments and repeat runs because its allocation
recurs. Use finite Anthropic credits sparingly, for bounded reviews or hard
cases where they materially improve the decision. A CLI's reported dollar
estimate is not an additional budget charge unless it represents API spend.

**Previous $100 campaign and follow-up evidence**

- [ ] **Make source-component acquisition reliable before another extraction
      candidate.** Follow the 22-paper audit alongside
      `docs/evidence/current_protocol_diagnostic_20260904/problem_papers.csv`.
      Distinguish actual bodies/tables/figures from shells and wrong supplement
      HTML; bind article identity, asset URL/hash and converted component.
      Resolve Online Table references to embedded PDF pages or linked assets,
      not a table-count versus file-count gap. Prioritize 14678125's body,
      19398665's clinical table bodies, and component validation across the
      remaining backlog. 25163546's roster is now verified and cached, but
      does not contain per-variant counts. Let validated article/component
      quality outrank file-count ties when updating the corpus. Freeze source
      before measuring a new candidate.
- [ ] **Continue phenotype reading after deterministic identity extraction.**
      Use already-acquired 30059973 Tables 11/14 to validate a general bounded
      clinical-component continuation and table-aware PDF conversion. Preserve
      hierarchical headers, orientation, footnotes and endpoint labels; carrier
      N is not automatically affected N. Do not optimize toward legacy gold's
      carrier/affected equality.
- [ ] **Bind retained counts to units and source-cohort ownership.**
      Adjudicate SCN5A 20129283 H558R's Number = 408 under the table's
      reference-allele caption and prior-control-cohort context. Retain raw
      evidence without treating a structural table stamp as proof of people
      or clinical status. Keep official gold/locked scores unchanged.
- [ ] **Abstain independently by count field.** Preserve explicit carrier
      counts when A/U is unknown; RYR2 18929323's 13/6 counts are the concrete
      regression case. Require complete endpoint partitions before subtraction.
- [ ] **Separate model capability from workflow effects on opened papers.**
      After component validation, cross the current/stronger Azure primary
      reader with current/defined clinical-completeness workflow on a bounded
      12–16-paper calibration panel. Keep source bytes and counting rules
      fixed, include fresh baselines and exact/negative controls, and report
      ambiguous endpoint cases separately without changing official gold.
      Size an API cap from a pilot receipt; repeat arms if affordable. This
      tests a workflow/representation bundle, not representation alone. It is
      not a new promotion gate or permission to open tranche 04. Design and
      limitations: `docs/evidence/model_ceiling_assessment_20260906/README.md`.
- [ ] **Prototype audited patient joins and consistent endpoint projection.**
      Use 21302287's explicit patient-ID lists and 30403697's two variant
      columns; retain per-person genotype, phenotype/timepoint and unknowns,
      with explicit ownership for related prose. Apply one ascertainment rule
      across 33673806's singleton and multi-person suspected-HCM groups.
      Preserve the two exact controls and reject ambiguous joins, duplicated
      IDs, missing genotypes and unsupported A/U complements. Keep source-only
      gold conflicts visible; this panel is calibration evidence, never the
      confirmation cohort. Existing acceptance gates and cost limits stand.
- [~] **DESCOPED 2026-08-25 (Brett): do not curate the BRCA1/BRCA2/BMPR2 150.**
      The 90-calibration + 60-holdout human curation effort is not being run.
      The cardiac **gold-120** set is the human-curated standard to work
      against. The amended packets and the firewall audit remain on disk as
      correct, parked artifacts; the split-lock/canonical-source support in
      `build_curation_packet.py` and `scripts/audit_split_firewall.py` are kept
      because they are general packet infrastructure, not 150-specific. Do not
      spend human curation time here without Brett reopening it.
      Exact-150 P/R/F-score/MAE stay **undefined**, not zero.
- [ ] Obtain the missing KCNH2 PMID 29650123 mutation roster from an author or
      other provenance-valid source. The publisher's only supplement has no
      roster; never infer its 20 missing singleton identities from gold.
- [ ] **Remove gold-derived data from the runtime path.**
      `gvf_data/kcnh2_variant_aliases.json` declares
      `"source": "Gold standard Excel + generated forms"` (856 variants / 4,766
      aliases) and is loaded at runtime by `_lookup_alias`
      (`utils/variant_normalizer.py`) whenever the gene is KCNH2; the lookup
      runs for every gene, each loading only its own
      `<gene>_variant_aliases.json`. KCNH2 is a gold-120
      gene, so KCNH2 normalization has access to the answer key. Re-matching all
      554 locked pairs with the lookup stubbed out gives 554/554, so the current
      score is **not** manufactured by score-time lookup — but extraction-time
      influence cannot be recovered from normalized predictions. Rebuild the map
      from public notation resources, or gate it out of production and keep it as
      a benchmark-only input. Details:
      `docs/evidence/generalization_consult_20260825.md` §1.
      **Evaluation containment landed 2026-09-03:** `--gold-free-run` now disables
      all file-backed alias maps (even a warm in-process cache), records that in
      `RUN_STATUS.json`, and the paper-primary projector refuses a run without
      that proof. Rebuilding/removing the map for ordinary production remains
      open.
- [ ] **Ship the ranked $0 generality fixes** in
      `docs/evidence/generalization_consult_20260825.md` §8, in order: HGVS
      range-separator repair (`c.2550-2551insTG` vs `c.2550_2551insTG` currently
      does not match), malformed-protein-range refusal, reference-backed 3'
      shift (predicted 555/279/77), the provenance-lane scorecard, and end-to-end
      count loss in place of conditional MAE as the decision metric. Neither
      external reviewer authorized another paid gold-118 extraction.

Budget: **$44.51906260 used / $55.48093740 remaining**. The final AHA
source-bound lock cost $11.24050705 by the established public-price proxy and
is promoted. No further paid gold-118 best-replicate run is authorized. The
remaining envelope is reserved for a calibration-informed exact-150 candidate
or one post-freeze holdout extraction if the existing frozen DB cannot serve as
the candidate.

## 1. Re-establish the scientific baseline

The paired live cardiac rescore and Gate 1 review were recorded on 2026-08-13.
The lead approved advancement from Gate 1 without changing the published
headline. The requested 100--150-paper scale applies to comparison against the
already manually curated cardiac gold standard. Gate 2 is therefore the fixed,
gold-value-blinded `gold_120` sample: originally 30 source-available,
count-eligible papers per cardiac gene (seed 2026081301). Live membership is
118 attempts / 114 unique PMIDs after the non-genetics KCNH2 PMIDs 10086972
and 14642689 were quarantined. It does not widen the experimental genes.

The last completed Gate 2 **passed** under the 2026-08-20 no-inference
contract. The extraction-blinded lock is
`benchmarks/codex_paper_eval/runs/20260820_gold119_noinference`: counted-extra
precision is 97.51%, above the 77.3% floor; the distinct count-bearing-only
diagnostic is 93.30%. Variant recall is 86.57% (548/633), up from 84.09% on the
accepted 2026-08-13 run. Carrier coverage is 30.49%, but conditional carrier
MAE regressed to 0.425 from 0.308. Affected and unaffected coverage deliberately
fell to 7.58% and 5.06% because the pipeline now refuses to infer partitions
from diagnoses, enrollment totals, or arithmetic. This is an identity
recall/precision pass, not a new penetrance or phenotype-count baseline. The
run retained all 42 PMID 26746457 classification identities with null counts
and recorded circuit-breaker empties rather than silently dropping them.

The clean candidate-local replacement is locked at
`benchmarks/codex_paper_eval/runs/20260821_candidate_local_gold119`. It was run
gold-free over the then-live 119-attempt manifest and scored only after a
hash lock: 546 TP / 290 FP / 87 FN (86.26% recall, 65.31% raw precision),
98.03% counted-extra precision, 94.44% count-bearing-only precision, and
carrier MAE 0.255. All four production traces are write-time verified and
bound into the lock (578 LLM calls / 2.552M tokens). The blind circuit breaker
correctly returned no KCNH2 result for unrelated PMID 14642689; PubMed
adjudication then quarantined that record from the live tier without rewriting
the lock or underlying gold snapshot. New Gate 2 runs therefore use 118
attempts, while this immutable run remains the accepted evidence for the code
change.

- [ ] **(superseded, kept for the staging half) Stage the 50/50/50 review
      set.** The batch itself (cruft sweep, prompt-caching split +
      verifier-effort fix, figure-vision cost controls, acquisition
      fail-open closures, eight generic notation/scanner FN fixes) is
      recorded in `docs/PROTOCOL_CHANGELOG.md` 2026-08-22 rows with
      evidence in `docs/evidence/strategy_consult_20260822.md`. Remaining,
      in order: (1) Sol + Grok adversarial review of the full diff, fix
      findings, commit; (2) paid blind proof run
      (`setup_production_eval.py create --run-id 20260822_postfix_gold118`,
      118 attempts — the manifest already excludes 14642689 — then
      `run_extraction.sh` and `lock_and_score.sh`), compared to the
      2026-08-21 candidate-local lock (546/633, 98.03% counted-extra,
      carrier MAE 0.255, ~$9.77) on recall, counted-extra precision, MAE,
      and $ (vision usage is now captured); budget ceiling $100, expected
      ~$6-10; (3) only if the cardiac metrics hold or improve, stage the
      50/50/50 BRCA1/BRCA2/BMPR2 candidates into the login-gated Variant
      Browser reviewer surface (NOT public publish), re-running the
      contamination audit (canine PMID, wrong-gene rows, paper membership,
      fixed-code residue QC; the 2026-08-22 pre-audit found only one
      curator-visible BRCA1 boundary flag, p.Asp1864Tyrfs at the stop
      position) against the exact DB imported, and deciding BRCA2 final5
      vs the staged 3-PMID refresh rebuild explicitly.
- [ ] Finish Gate 3, `reviewer_545`: 545 attempts across 506
      unique PMIDs in the 11 populated reviewer workspaces. The first approved
      experimental strata remain BMPR2 50, BRCA1 50, and corrected BRCA2 50;
      do not expand them to 100 papers per gene. **The complete blind extraction
      and replay process is now staged for exactly 50/50/50 papers.** Pinned
      manifest membership, staged JSON membership, and final DB paper membership
      agree exactly for every gene. PMID 19944633 (the canine BRCA2 paper) is
      absent from all three surfaces. The final local candidate DBs are BRCA1
      `BRCA1.final6_20260821.db`, BRCA2 `BRCA2.final5_20260821.db`, and BMPR2
      `BMPR2.final5_20260821.db`; they contain 3,582 / 722 / 260 live variants
      after mandatory VariantFeatures enrichment and high-confidence
      out-of-range/wrong-gene quarantine. Structural audit: zero placeholder
      titles, wrong-gene live rows, nameless identities, negative counts,
      impossible unquarantined partitions, or duplicate penetrance strata.
      Typed family-count evidence remains raw: 168 / 154 / 3 links carry family
      provenance, and 147 / 142 / 3 of those links carry a raw value. The trust
      gate masks those values from carrier-facing totals where the role is
      `family_count`.

      The refresh path now has an independent, default-on source-evidence gate:
      selection and matching use source identity/provenance only, never gold.
      It fills only a unique identity with a null or identical untyped value,
      restores the backup on absent/ambiguous/conflicting untyped evidence, never
      aliases BIC digits to cDNA, and never matches by codon position. A shared
      ref+position+alt rule folds a truncated `V340G` representation into
      `p.Val340Glyfs*6` across regex/table merge, replay, and same-cDNA SQLite
      migration; protein-only-to-cDNA matching stays fail-closed because
      streaming uniqueness is order-dependent. Grok 4.6 `xhigh` found and then
      cleared the prior P0 replay/migration blockers; its final live-path finding
      (regex had retained the rich frameshift only in `source_notation`) is now a
      regression test. Details and remaining explicit conflicting-protein groups:
      `docs/evidence/brca_bmpr2_full150_audit_20260821.md`.

      **Still HOLD for public publication.** Source-ground the collaborator
      precision sample, re-review the 111 detached BRCA2 subjects, and run a
      disjoint pre-registered cardiac/SCN5A validation before public promotion.
      The trusted Variant Browser import/publish path is fail-closed, but no
      public annotations were changed. The requested Claude desktop adversarial
      pass remains blocked because macOS is locked; Grok CLI review is complete.

      The set is not a complete gold standard: only 3/150 papers overlap the
      approved curated fixture and BMPR2 contributes zero. Before any claim of
      150-paper precision, recall, or MAE, seal a human source-adjudicated
      calibration/holdout design (recommended 60/40 within gene), report each
      gene separately, and retain a never-tuned holdout. LLM review may prepare
      evidence cards but may not define the answer key.
- [ ] After an accepted rescore, update `docs/RECALL_STATUS.md`, append
      `docs/RECALL_HISTORY.md` and `docs/PROTOCOL_CHANGELOG.md`, and regenerate
      the dashboard. Until then, the public dashboard remains an archived
      pre-correction snapshot.
- [ ] **Gold-120 refinement follow-through.** Ranking and “do not”
      constraints: [`docs/PRECISION_COST_LEVERS.md`](docs/PRECISION_COST_LEVERS.md).
      Paper-level evidence:
      `benchmarks/codex_paper_eval/runs/20260813_gold120_verticalfix/diagnostics/current_gold_matcher_20260815/`
      (`PRECISION_AND_COST.md`, `NOTES.md`, `remaining_fn.tsv`) — that
      2026-08-15 diagnostic (545/633, raw 40.85%, counted-extra 98.55%, carrier
      MAE 0.292) is **superseded** and must not be quoted as current. The
      authoritative lock is `20260824_aha_table_sourcebound_gold118`: **554 TP /
      283 FP / 78 FN**, recall 87.658%, raw precision 66.189%, counted-extra
      **97.880% (12 counted extras)**, conventional count-bearing 94.595%,
      carrier MAE 0.193. Read
      [`docs/evidence/generalization_consult_20260825.md`](docs/evidence/generalization_consult_20260825.md)
      before proposing any change here: gold-118 is now a calibration set, and
      the headline mixes paper extraction with ClinVar/PubTator linkage
      (paper-only lane is 512/125/120, P 80.38%).
      Remaining, in this order — **do not start the paid 119-paper re-extract
      to chase counted-extra precision**:
      1. Curate the **8 remaining counted extras** (only Gate 2 FP surface
         left, and now all curator work rather than code). List and classes in
         `PRECISION_AND_COST.md` §2a and
         `docs/GOLD_CURATION_QUEUE_2026-08-14.md` §8: two synonymous counted
         rows, four identity TPs against gold `0/0/0`, and the
         `GOLD_GAP_REAL_VARIANT` identities. Do **not** drop synonymous rows
         as a class — gold carries them with real counts (KCNQ1 `A344A`, 23
         carriers on 30758498). The other-gene `L187P` and the `c.693delCA`
         near-twin are closed in code (2026-08-16).
      2. Remaining gold-queue items (`docs/GOLD_CURATION_QUEUE_2026-08-14.md`):
         locate the intended source for quarantined 14642689 before any
         restoration, adjudicate 11 editorial rows, and resolve compound
         `W248F + L347R`. Do **not**
         collapse the 19216760/24394973 exon-3 family pairs (two families).
         Do **not** delete the identity-only extras to raise raw precision —
         on the current lock **237 of the 283 extras (83.7%)** sit on papers
         that already matched every gold row, and 95 of the 162 on the five
         largest are ClinVar linkage rows rather than paper extractions. If raw
         precision is the target, expand gold (26746457 first; 24
         source-confirmed).
      3. Scorer-only generic bridges. `c.693delCA` ↔ `c.692_693delCA` is
         **done** in both scorers and in twin identity (endpoint match on
         identical deleted bases; ambiguity refused; single-base deletions
         never bridge). RYR2 `c.169-198_273+820del` ↔ EXON 3 is still open.
         Port the remaining 2026-08-14 matcher rules (arrows, stop/fs,
         splice/translation, twin-merge) from `run_eval.py` to
         `cli/compare_variants.py`. Structural alleles already match via
         `utils/structural_alleles.py`; the rescore added 0 structural TPs
         (those identities were not extracted). No per-variant aliases.
      4. **DONE 2026-08-22:** $0 Sol audit of the 244 locked figure-vision
         calls: 229 (93.9%) added no identity the text extract already had
         (replicated 92.2% on the 08-21 lock); 47 were byte-identical
         re-reads. Redundant-call cost ≈ $2.34/pass. Countermeasures shipped
         (SHA dedup + fail-open caption triage + cap-retry); see
         `docs/evidence/strategy_consult_20260822.md` §A1.
      5. **DONE 2026-08-21:** paid blind re-extract over the then-live
         119-attempt tier. The candidate-local lock records 546/633 recall and
         98.03% counted-extra precision. The unrelated 14642689 paper was
         quarantined afterward, so future live runs contain 118 attempts.
      6. Targeted acquisition: caption-stub table bodies (RYR2
         19926015, KCNQ1 14678125, 31520628, 24667783), abstract-only
         stratum from the 2026-08-14 analysis.
         **CORRECTION 2026-08-17 — KCNH2 29650123 is NOT a figure-OCR item.**
         This entry, and the "20 FNs / source not readable as text (TIFF
         tables) / needs figure OCR" row in
         `runs/20260813_gold120_verticalfix/diagnostics/current_gold_matcher_20260815/NOTES.md`,
         were inferred from "`mmc1.docx` converts to text with zero variant
         tokens" without opening the images. The three embedded TIFFs were
         rendered and inspected: they are a stacked bar chart of patients per
         decade of presentation and two hazard-ratio-vs-baseline-QTc curves
         (restricted cubic spline + linear). There is **no mutation table in
         any image**. `document.xml` holds only "Online Table 1.
         Characteristics of the study population". Gold expects 22 rows for
         this PMID (all `carriers=1`); the acquired `_FULL_CONTEXT.md` contains
         exactly one of them (G628S). The mutation list was **never acquired** —
         this is an acquisition gap, not an OCR gap, and figure vision on those
         TIFFs would return zero variants. Reclassify the 20 FNs and re-derive
         the "figure OCR → ~91%" rung of the gold-120 ceiling ladder, which
         inherited the same error.
      7. Deterministic `regex_table` count-column binder (26496715
         wrapped-header; 114 gold assertions). That paper has 0 counted
         extras — this is MAE / count-recall, not Gate 2. Short-circuit
         refuse already landed; binder is not done. Only after the binder:
         Luna-max post-layer count-ambiguity cards.
         **PARTLY LANDED 2026-08-17 — the diagnosis was wrong and the real
         cause was worse.** The blocker was never a wrapped header alone.
         `26496715_FULL_CONTEXT.md` (a `.doc` supplement converted to text)
         contains **zero** `|---|` separator rows, and
         `enumerate_markdown_tables` required one, so all three mutation tables
         were invisible — the router literally never saw them and the paper
         scored "no usable variant tables". Two deterministic fixes landed in
         `pipeline/table_router.py`:
         (a) a separator-less ("borderless") pipe-block branch that also
         rejoins a header wrapped across physical lines (`No. of` + `patient` +
         `s`), claiming only runs that contain no separator so bordered tables
         are still owned by the existing path and never emitted twice; and
         (b) a caption-scope exemption for the row-level off-target-gene guard.
         (b) was necessary because `_gene_symbol_tokens` accepts any 3–12
         character uppercase token, so `Missense`, `N-Terminal`, `CNBD`, `DII`,
         `DI-S6`, `PAC`, `FRAME`, `SHIFT`, `SITE` and even the raw nucleotide
         run `CGGGGCGAC` all read as "some other gene" and
         `_row_has_off_target_gene_without_target` deleted **every row**. Any
         variant table with a mutation-type or protein-domain column but no
         mapped Gene column lost all of its rows. That vocabulary is open-ended
         and an ignore-list does not converge on it (extending the list by name
         still left 33/99 rows dead), so the guard is now skipped when the
         caption already scopes the table to the target gene — a stronger
         signal, and the misrouted-panel case it was written for (unscoped
         caption) still runs it.
         **$0 measurement, no model calls, source already on disk:** tables
         visible to the router on 26496715 went **0 → 5**, and gold rows
         recovered with an identity *and* an exactly-correct carrier count went
         **0/99 → 87/99 (87.9%)** — KCNH2 48/53, KCNQ1 39/42, SCN5A 0/4, and
         100% of supplied counts exact. Scored with
         `utils/variant_normalizer.normalize_to_single_letter`, not
         `cli/compare_variants.py`, so some of the 12 misses may be matcher
         rather than extraction gaps. 12 new pinning tests; offline suite
         1978 passed / 1 skipped. Still open: the SCN5A arm (0/4), an
         end-to-end re-extract to confirm the short-circuit refuse stops firing
         and the counts actually ship, and a corpus sweep — **132 of 22,148
         `_FULL_CONTEXT.md` files are in this borderless class** (6,846 have
         separators), several with 77 pipe rows.
      8. Residual extraction misses: RYR2 28798025 G1885E (in source, still
         missed), KCNQ1 31293497 A590T (absent from acquirable source —
         gold provenance).

- [ ] **Affected/unaffected value precision (active goal).** Metric and
      rejected wider-NULL rules:
      [`docs/AFFECTED_UNAFFECTED_PRECISION.md`](docs/AFFECTED_UNAFFECTED_PRECISION.md).
      Exact-match among supplied values on the locked gold-120 predictions,
      not Gate 2. Baseline 51/74 affected (68.9%) and 37/56 una (66.1%).
      The always-on guard (`pipeline/phenotype_count_guard.py`) raises that to
      **40/51 affected (78.4%)** and 27/40 una (67.5%) on the same lock, and
      applies on the next extract. Four rules: family copy, figure copy, a
      non-closing partition (`affected + unaffected != carriers`), and an
      unsourced `affected = 0`. The last two are field-scoped to `affected`
      and destroyed **0** exact rows. Measure any new candidate for free with
      `scripts/phenotype_value_precision.py --compare` and quote
      `kills / destroys`, never a bare percentage — every obvious predicate
      (`pred == 1`, `unaffected == 0`, `layer == figure`) is majority-correct.
      Remaining work, in this order — **no per-variant / per-paper aliases**:
      1. Pedigree / figure: count filled vs empty symbols separately; if
         the image is not a counted split, emit carriers only. Largest
         leftover MAE is SCN5A 15671429 (figure 23/2 vs gold 7/15).
      2. Move compact count-semantics verification after merge (already
         §3 below). Target: symptoms ⊂ phenotype (KCNH2 25819988 6
         “cardiac symptoms” vs gold 9/4) and off-by-one splits. **Prerequisite
         (met in code):** `pipeline/claim_verifier.py` no longer contains
         `_apply_count_identity_guard`, and `_apply_consistency_guards` now
         clears both `affected` and `unaffected` instead of writing
         `affected = total` with `unaffected = 0`, leaving the carrier total
         in place — the keep-carriers, null-the-split action this item asked
         for on 25819988.
         Free first step: count how many locked cards that rewrite touched.
      3. Do **not** refuse every n=1 `affected=1` from a short evidence
         quote — that dropped 49 exact case reports and lowered
         affected precision. Prompt already forbids defaulting undescribed
         status; enforce with a real quote, not the prediction stub.
      4. Paid re-extract only after 1–2, as a measurement of those
         general rules. It does not by itself fix 15671429.

The three manifests in
[`benchmarks/evaluation_tiers/`](benchmarks/evaluation_tiers/README.md) are the
only rollout cohorts. The curated extraction fixture and dated benchmark runs
remain specialized or historical evidence, not extra gates.

## 2. Recover missing source before adding inference

- [ ] Fetch the 44 never-acquired gold-120 FN rows concentrated in 7 papers
      (routes per paper in `docs/evidence/strategy_consult_20260822.md` §A2:
      JACC/Elsevier online tables for 29650123, Elsevier AJOG supplements for
      31520628 after the mis-bound CDC PDFs were gated, Wiley TDM for
      14678125, AHA/EZproxy for 27114410 and 15466642, Karger/EZproxy for
      17971661, Table 2 body for 19926015), then targeted
      `scripts/refresh_run_db.py` on those PMIDs — not a full re-extract.
- [ ] Complete the one-time EZproxy profile bootstrap with
      `.venv/bin/python scripts/ezproxy_relogin.py --bootstrap`, then rerun
      paywall recovery and `refresh_run_db.py` for the BMPR2 stub backlog.
- [ ] Validate automatic headless EZproxy refresh against the next real session
      expiry; unit tests currently cover only the simulated browser path.
- [ ] Rebuild the two source cards that still lack decisive evidence: RYR2 PMID
      28237968 `c.13352del` and KCNH2 PMID 10862094 `c.526C>T`. Review the other
      seven untested variants in RYR2 PMID 33606749.
- [ ] Work the current source-audit ranking, beginning with blocked SCN5A
      supplements such as PMID 29325976. Use manual PDF acquisition only after
      the current audit confirms the artifact is still missing, then ingest the
      real PDF through `harvesting/format_converters.py`.
- [ ] Re-run the Karger and Sage/Liebert access probes only when credentials or
      publisher access change; the last recorded attempts remained blocked.
- [ ] Decide a policy for the ~15 giant legitimate FULL_CONTEXT folds found by
      the 2026-08-31 corpus audit (largest: APOE 10599054 and 15538542 at
      4.28 GB each — identical sizes, likely the same runaway supplement —
      then LMNA 39468056 505 MB, SCN5A 27063795 412 MB, LMNA 29970176 379 MB,
      MYBPC3 33757590 325 MB; all >2 MB files were scanned and these are NOT
      binary garbage, so `scripts/strip_binary_garbage_blocks.py` must not
      touch them). They predate the new `GVF_FOLD_MAX_TOTAL_CHARS` cap, which
      only prevents new ones. Options: re-fold under the cap (drops real rows
      — needs a per-paper look at what the oversized supplement is), a
      gene-scoped trim, or leave-and-rely-on-the-scout-budget. Do not delete
      or blind-truncate hard-won source.
      2026-09-04 reviewer note at the PR #183 merge (grok 4.6 xhigh): after
      the merge, `_expand_pending_archives` feeds nested-zip members through
      the same per-file/total caps, and a cap skip is recorded only as an
      omitted label, so a re-fold may legally drop previously folded text
      (placeholder skips carry the old block forward; cap skips do not).
      Before re-folding any giant paper, decide whether cap skips should
      carry forward or refuse the re-fold, and add a nested-archive + cap +
      re-fold test; neither side has one.

Source acquisition is still the dominant recall opportunity. Do not replace a
missing paper or table with speculative count arithmetic.

## 3. Measure count semantics and recovery

- [ ] Join `claim_verification_field_changes` on the locked runs to
      gold-matched exactness ($0): the verify layer changed 80.4% of its
      decisions' emitted values, but changed-vs-CORRECT is unmeasured.
      Required before any verifier threshold, batching, or model change.
- [ ] Move compact count-semantics verification after all extraction and
      recovery layers so it evaluates the final winning observation rather than
      only the early `ExpertExtractor` result.
- [ ] Route only count-bearing multi-cohort or large-count ambiguities. Keep
      broad missing-slot recovery off; its 162-gap probe grounded no additions.
- [ ] Recreate clean DB copies from
      `benchmarks/codex_paper_eval/runs/20260726_fixed48_production`, run the
      hardened carrier-only count-recovery path through the current
      `run_eval.py` validation/lock workflow, and inspect rejections by gene.
- [ ] Treat RYR2 as its own acceptance stratum. Resolve curator questions for
      PMID 29622001 `c.453delC` (24 versus gold 0) and `p.L552S` (73 versus 74)
      before classifying them as recovery defects.
- [ ] Enable `COUNT_RECOVERY_ENABLED` only if the clean measurement improves
      count recall without unacceptable MAE, attribution, or RYR2 regression.
      Keep `COUNT_RECOVERY_FIELDS=carriers`; affected/unaffected widening needs
      a separate benchmark.
- [ ] Resolve the two active BRCA2 gold-scope limitations: family-versus-carrier
      semantics for PMID 26833046 and whether PMID 26848529 is exhaustive
      paper-level gold.
- [ ] Remove the known PMID 33013630 population-annotation contamination from
      canonical data through a reversible, backed-up refresh; its gnomAD and
      predictor columns are not patient carriers.

## 4. Finish the trust and fleet boundary

- [ ] Move report, publish, and other downstream count consumers to the trusted
      projection while keeping raw observations visible for audit. Publish
      already reads it (`gvf_publish.sh` always passes `--trusted-projection`);
      report consumers remain. Report
      trusted-tier precision and quarantine rates.
- [ ] Promote count role/evidence type to a first-class persisted axis and have
      the trust gate distinguish patient, cohort-total, control, and population
      observations.
- [ ] Calibrate the trust gate separately on cardiac, BRCA, and one cold-gene
      stratum with `scripts/precision_sample.py`; do not use a pooled result to
      hide a weak stratum.
- [ ] Fail closed for unknown-gene position validation, expand BRCA notation by
      class, and build a BRCA silver standard before claiming generalization.
- [ ] Design a corroboration path that promotes `figure_count_unverified`
      fills in the trusted projection: the masked fills measured 90/91 exact
      (`pipeline/count_repair.py`), far above every destroyed/killed
      break-even. Measure before changing the mask.
      2026-11-15: the path exists and is off. Step 3.45 audits every figure
      fill and stores `{field}_corroboration`; `FIGURE_COUNT_PROMOTION_ENABLED`
      (default off) stamps corroborated fills, and trust rule tg8 trusts them
      only with a valid audit record. Still to do: the opened-lock 3.45 + 3.7
      replay in `docs/ARCHITECTURE.md` (needs the results volume), then decide
      the default.
- [ ] Variant Browser publish path: one blocked label currently aborts the
      whole publish run with no unblock/skip-and-continue path, and a bare
      legacy label can still merge into a genuine HGVS identity via the
      historical alias keys when both exist. Fix both fail-closed.
- [ ] Fold destructive legacy guards into the trust record so raw values remain
      recoverable, then define and schedule a self-hosted nightly regression
      gate with per-stratum acceptance metrics.
- [ ] Create or import a source-reconciled KCNE1 per-PMID gold input before
      making KCNE1 recall claims.

## 4a. Shared pipeline reliability (landed 2026-09-02)

Seven shared, gene-agnostic defects found by auditing one 50-paper BMPR2 cohort.
Full evidence, measurements, and three Grok 4.6 `xhigh` adversarial reviews:
`docs/evidence/shared_pipeline_reliability_20260902.md`. The cardiac gold gate
is bit-identical before and after. This work adds 157 tests; the current working
tree passes all 2692 tests, including a concurrent change set.

A gold-free 50-paper BMPR2 validation run was completed on this protocol
(`results/bmpr2_shared_fixes_20260902/BMPR2/20260902_074142`, fingerprint
`f6787618`). Its own artifacts validate: source ledger 10/10 checks, 50/50 full
text, zero unverified, zero class discrepancies, zero chimeric identities, zero
cross-gene rows, 31/31 archives expanded, and the known source contradictions
still held rather than merged. Foldable spelling duplicates over the same
roster fell 87 → 5. Numbers and caveats: `docs/RECALL_STATUS.md`.

Remaining, in order:

- [ ] **Move the remaining count consumers onto the role columns.** The trust
      gate now reads them; the scorer (default `--trust-tier trusted`) and
      `gvf_publish.sh` read its trusted projection rather than the role
      columns, and report consumers still read the raw integers, so outside
      that projection a family count and an individual count remain
      indistinguishable to a downstream reader.
- [ ] **Re-run the 50-paper BMPR2 cohort under the current fingerprint** if a
      zero-residual artifact is wanted. The coordinate and DOI fixes postdate
      the validation run, so its database still contains the five characterized
      foldable pairs. Extraction output is unaffected by either fix, so this is
      a presentation choice rather than a correctness gate; do not splice a new
      migration onto that run's extractions.
      Command:
      `gvf gvf-run BMPR2 --email <addr> --output ./results/<new> --pmid-file benchmarks/curated_extraction_eval/review_pmids_50_20260824_curated/BMPR2.txt --disease "pulmonary arterial hypertension" --gold-free-run`
- [ ] **Close the mid-suffix DOI glue hole.** The trim is end-anchored, so
      `...34Submissionreceived:6` would still pass through as a bad identifier.
      Fetch-queue robustness only; it does not affect bound source.
- [ ] **Run the nested-archive path on a second gene.** The recall gain is
      measured on exactly one paper. Until a second gene exercises it, the
      repair is correct-by-test but narrow-by-evidence.
- [ ] **Route `scripts/extract_figure_variants.py` and
      `scripts/recall_recovery/merge_v12_db.py` through the shared resolver.**
      Both still raw-insert. The figure path has its own private-to-paper guard
      and contributed 8 variants in the audited database; `merge_v12_db` is off
      the live `gvf-run` path. Neither is urgent; both are identity writers that
      have never seen `fold_decision`.
- [ ] **Work the 51 identity conflicts** the detector surfaced on the audited
      database. These are genuine source contradictions (a nucleotide change
      reported with two different protein consequences, a consequence reported
      against two different nucleotide changes). They need curator adjudication;
      the pipeline must not choose.
- [ ] Retire `_point_alias_candidate`'s sparse/rich completion, or prove it
      safe. It is pre-existing and guarded, but it is the one remaining
      order-dependent fold in migration.
- [ ] Parse intronic `delins`; teach `split_glued_notation`'s callers to emit
      two observations rather than refusing a two-allele cell. Both are yield
      gaps, not correctness risks.

## 4b. Measurement-artifact integrity (opened 2026-08-17, all $0)

These are defects in the *map*, not the pipeline. They matter because the whole
lever ranking is derived from them.

- [ ] **Regenerate the disagreement artifacts.** `recall_metrics/current/` is
      internally inconsistent: `summary.json` / `report.md` are 2026-08-08 and
      reproduce the published headline (5546/6833 rows, 2596/3010 unique, MAE
      0.6133), but `paper_disagreement_report.csv` in the same "current"
      directory is **2026-07-21** and sums to 2918 matched / 3915 missing rows —
      42.7% row recall, not 81.2%. Root cause is recorded in the summary itself:
      `"disagreement_artifacts_skipped": true`. Consequence: the **failure split
      published in `docs/RECALL_STATUS.md` cannot be regenerated from the
      artifact it cites.** Its classes (568 / 250 / 248 / 184 / 82 / 36 / 8 =
      1,376) do not appear in the on-disk CSV at all, whose classes are
      dominated by `source_missing_or_stub` at 1,251 papers with
      `context_bytes=0` — an unbound run. The 72.8%-acquisition framing that
      anchors the strategy rests on this table, so re-derive it before ranking
      any more work off it. Note also 1,376 ≠ the 1,287 row-recall gap.
- [ ] **Reconcile the per-layer precision table with its artifact.**
      `docs/RECALL_STATUS.md` publishes `regex_table` at **929** counted extras
      / **57.5%** counted precision; `recall_metrics/current/summary.json`
      (2026-08-08) says **899** / **61.60%**, with `matched_db` 1442 vs the
      doc's 1256. Aggregate drifts too: summary has
      `counted_extra_on_gold_pmids` 1637 and
      `precision_vs_counted_gold_pmids` 0.7721, versus the doc's 1,629 and
      77.3% (and a separate prose claim of 1,631). The per-layer column also
      sums to 1,660, not 1,629/1,631/1,637. `regex_table` is the single
      diagnostic that decides where count-attribution work starts, so a 4-point
      drift on it is load-bearing. Grok's 2026-08-17 review additionally flags
      that all of these predate the vertical-table fix and so may be fossils.
- [ ] **Close the open-vocabulary hole in `_gene_symbol_tokens`.** The
      2026-08-17 caption-scope exemption fixes scoped tables only. A table whose
      caption names **no** gene still runs the row-level guard, and that guard
      still reads `CNBD`, `DII`, `PAC`, `FRAME`, `SHIFT`, `SITE` and raw
      nucleotide runs as off-target gene symbols. Note `_caption_gene_scope`
      resolves against the 14-gene built-in roster only (BRCA2 is now on
      it), so an off-roster
      symbol (LMNA, TTN, ENG) produces an **empty** scope and its table
      reads as unscoped. The durable fix is column-level: treat a token as
      gene evidence only when its whole column looks like gene names. Do not
      extend the ignore-list further — it demonstrably does not converge.
- [ ] **Remove the agent worktrees.** The three first listed here
      (`.claude/worktrees/code-review-max-e46bda`,
      `gold-standard-precision-ad637f`, and
      `review-works-improvements-inefficiencies-1cad7f`) are gone, but
      `git worktree list` still shows other `.claude/worktrees/*` checkouts on
      `claude/*` branches.
      The handoff policy is one checkout on `main` with no worktrees; branch
      sprawl was previously flagged as a major failure. Confirm nothing is
      unmerged before pruning.

## 4c. Cross-gene attribution: re-extract and republish (opened 2026-08-18)

Code is fixed (`cc86a5e`, `eb6666b`; see `docs/PROTOCOL_CHANGELOG.md`). What
remains is data. Contamination is measured per paper in
`docs/evidence/crossgene_contamination_20260818.{md,json}`: BRCA1 259/7,346
(3.5%, 15 papers), BRCA2 113/1,426 (7.9%, 6 papers), **BMPR2 0/5,838 (clean)**.

Both contaminated run dirs already carry a `QUARANTINE.md` (gitignored, so a
tracked companion lives in `docs/evidence/`); nothing was deleted and `corpus/`
source is unaffected.

- [ ] **Re-extract BRCA2 50 + BRCA1 50 on the fixed code, then BMPR2 50 as a
      control** (`results/vb_reextract_20260818/`, publication OFF). BMPR2 is
      expected to show no change; if it does, the fix is not inert on clean data
      and that is a finding in itself. All 150 papers are cached, so ~$24 and no
      fetching.
- [ ] **Review the old-vs-new diff before touching Variant Browser.** Decided
      2026-08-18: no detach, no banner, no republish until the per-paper diff is
      read. The wrong calls are live on collaborator staging until then.
- [ ] **Then decide VB isolation and replacement in one step.** PMID 26848529
      (44/124 wrong) is one of only two lead-approved BRCA2 collaborator papers,
      so the BRCA2 gold provenance needs review, not just the staged evidence.
- [ ] **Measure the four-gene headline and gold-120 Gate 2** against this change
      set. Unmeasured. The change set both closes leaks and adds rejections, so
      precision and recall can move either way.
- [ ] **Decide whether to clean stored rows in the canonical DBs.** They hold
      1,783 rows (BRCA1) and 479 rows (BRCA2) on the affected PMIDs, and
      `BRCA1.db` stores BRCA2-only `c.5291C>G` for 21232165. The fix prevents
      new occurrences but does not retroactively remove stored rows.

## 5. Engineering handoff follow-ups

- [ ] `harvesting/migrate_to_sqlite.py` repair gap: the fabricated-c repair
      proof now strips spaces, tabs and newlines, but it still repairs only the
      first matching row (`LIMIT 1`), leaving later duplicates as distinct
      fabricated identities.
- [ ] Enable run-scoped LLM tracing for standalone extraction, discovery,
      targeted landing, figure extraction, and recall-audit entry points.
- [ ] Give `scripts/smoke_azure_models.py` a normalized, scoped connectivity
      decision event.
- [ ] Move reusable metadata-backfill, dashboard trust-reader, and EZproxy
      self-heal code out of `scripts.*` so installed-package behavior matches a
      source checkout.
- [ ] Add accepted-link tests for clinical triage, extraction-priority triage,
      claim verification, final check, source-grounded summary, and synonym
      relevance.
- [ ] Perform desktop and mobile interaction/visual QA on a completed production
      trace report in an approved browser surface.
- [ ] Extend matcher coverage for indels, isoform offsets, compound variants,
      frameshifts, splice/IVS notation, and structural/CNV events; keep structural
      rows out of precision claims until they are matchable or explicitly
      excluded.
- [ ] Investigate the residual `regex_table` count-role omissions and column
      confusion without reintroducing source-free phenotype zeros.
- [ ] Establish the Friday recall rerun/compare cadence only after the new
      explicit-zero baseline is accepted.
## Deliberate decisions and non-goals

- **One checkout, one branch.** `main` is the handoff branch. Do not create local
  feature branches or experimental worktrees unless the repository owner
  explicitly changes this policy.
- **No `unassessed_count` schema.** The partial experiment was reviewed and
  retired during the 2026-08-12 consolidation. GVF records observed carrier,
  affected, unaffected, and uncertain counts; an unobserved phenotype partition
  remains SQL NULL. It must not be inferred as a residual. A future proposal
  would need end-to-end aggregation, migration, trust/final-check/guard support,
  adjudication and Variant_Browser compatibility, provenance versioning, and a
  paired benchmark before changing the schema.
- **Count recovery stays default off** until the clean carrier-only evaluation
  passes.
- **The per-paper final check and composer stay default off**; their measured
  cost/latency did not justify default-on use.
- **Historical artifacts are immutable.** Correct them with an erratum or a new
  run; do not rewrite locked predictions, historical manifests, or append-only
  recall/protocol history.
