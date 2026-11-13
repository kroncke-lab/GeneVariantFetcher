# Current-code gold_120b production evaluation

This scaffold is pinned to `tier4_gold_120b.tsv` at
`5265761e59a637f38130962dab2c9ff138029da9f075d4dc84e33eb76203a913`: **125 gene-paper attempts** /
**124 unique PMIDs** (BRCA2 5, KCNH2 30, KCNQ1 30, RYR2 30, SCN5A 30).

## 1. Extract without opening gold values

```bash
/Users/kronckbm/GitRepos/GeneVariantFetcher/benchmarks/codex_paper_eval/runs/20260919_gold_120b_untouched_evaluation/run_extraction.sh
```

The 5 commands use production `gvf-run` with exact PMID files. Source
recovery and corpus sync are disabled so this is a calibrated comparison over
the frozen source-available cohort; publication is explicitly disabled. The
gold-free wrapper also disables file-based alias maps whose provenance includes
benchmark gold. The gene processes run concurrently; each writes a separate
`operator_logs/<GENE>.log`, and the launcher fails if any
gene process fails.

## 2. Inspect production completion

Require one successful `RUN_STATUS.json`, final database, and finalized
write-time-verified trace manifest for every gene before proceeding.

## 3. Rebind exact inputs, project, lock, then score

```bash
/Users/kronckbm/GitRepos/GeneVariantFetcher/benchmarks/codex_paper_eval/runs/20260919_gold_120b_untouched_evaluation/lock_and_score.sh
```

This second script binds the exact run-local source material and production
trace manifests into `predictions.json`, applies the collaborator-facing trusted
count and identity projection, and makes **paper-derived rows the primary
score**. ClinVar/PubTator citation-linkage rows stay in the same locked artifact
as an `external_linkage_variants` audit lane and a secondary
`linkage_assisted` comparison. Both views are locked before any gold value is
read. A raw (`--trust-mode all --identity-mode all`) projection may be generated
later only as a clearly labeled diagnostic; it must not replace the locked
primary.
