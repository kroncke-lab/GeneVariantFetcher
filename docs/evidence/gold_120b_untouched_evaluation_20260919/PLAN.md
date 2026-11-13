# gold_120b untouched evaluation — preregistered plan (2026-09-19)

Written before the scaffold was created and before any extraction call.

- **Cohort:** registry tier `gold_120b` (`benchmarks/evaluation_tiers/tier4_gold_120b.tsv`,
  125 gene-paper attempts / 124 PMIDs; KCNH2 30, KCNQ1 30, RYR2 30, SCN5A 30, BRCA2 5;
  seed 2026082501), article-disjoint from every scored, tuned or staged surface.
  Answer key: `benchmarks/evaluation_tiers/gold_120b_answer_key/` (frozen 2026-08-26).
- **cohort_role:** `untouched_evaluation`. Never opened, never scored, never inspected
  before this run.
- **Protocol:** current main, HEAD `db71b6aca6d3b657479b3ea1ff5081cc475d8532`, runtime trees
  (cli/config/gene_literature/harvesting/pipeline/scripts/utils + lock files) with
  0 uncommitted changes. Route = registry-aware production scaffold
  (`setup_production_eval.py create`): `gvf-run` per gene with exact PMID files,
  `--gold-free-run`, no source recovery, no corpus sync, no publish; primary score lane =
  trusted paper-derived identity and counts (`--trust-mode trusted --identity-mode trusted
  --paper-primary`).
- **Run discipline:** ONE extraction, ONE lock, ONE score. No rerun of any gene or paper,
  no inspection of individual failures, no protocol change afterwards. If a gene process
  fails outright the failure is reported as such and the arm is not repaired.
- **Reported (overall and per gene, both score lanes):** TP / FP / FN, precision, recall,
  counted extras (FP rows carrying a count), quarantined production rows
  (`trust_tier` rejections and VF identity false-positive rows), and count supply per
  measure (carriers, affected, unaffected: supplied / gold-asserted, exact, conditional MAE).
  BRCA2 (5 attempts, gold from the 2026-07-06 `gold_overrides` reconciliation) is reported
  separately and never folded into the cardiac headline.
- **Downstream use:** one row per (lane x stratum) appended to
  `panelB_identity_precision_recall.csv` for the R01 Figure 2B; plotted as the black star.
- **Cost expectation:** ~$13 (registry cost calibration); ~2 h wall clock.
