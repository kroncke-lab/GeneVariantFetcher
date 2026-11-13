# gold_120b untouched evaluation — result (2026-09-19)

First and only opening of registry tier `gold_120b` (125 gene-paper attempts / 124 PMIDs;
KCNH2 30, KCNQ1 30, RYR2 30, SCN5A 30, BRCA2 5; article-disjoint from every scored, tuned or
staged surface). Run per [`PLAN.md`](PLAN.md): current main HEAD `db71b6ac`, clean runtime
trees, `setup_production_eval.py create --tier-id gold_120b --seed 2026082501 --gold-root
benchmarks/evaluation_tiers/gold_120b_answer_key`, one extraction (07:01-07:55 local, five
concurrent gene processes, all `RUN_STATUS.status = completed`), one lock, one score.
Run directory: `benchmarks/codex_paper_eval/runs/20260919_gold_120b_untouched_evaluation/`.
`cohort_role = untouched_evaluation`. Nothing was inspected, rerun or changed afterwards.

## Paper-derived lane (primary)

| Stratum | Attempts | TP | FP | FN | Precision | Recall | Counted extras | Carriers supplied | Affected supplied | Unaffected supplied |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| overall | 125 | 217 | 163 | 131 | 0.571 | 0.624 | 14 | 119/348 | 87/348 | 20/348 |
| human-curated cardiac (4 genes) | 120 | 175 | 159 | 111 | 0.524 | 0.612 | 13 | 87/286 | 61/286 | 17/286 |
| BRCA2 (gold_overrides provenance) | 5 | 42 | 4 | 20 | 0.913 | 0.677 | 1 | 32/62 | 26/62 | 3/62 |
| KCNH2 | 30 | 40 | 11 | 21 | 0.784 | 0.656 | 2 | 23/61 | 14/61 | 1/61 |
| KCNQ1 | 30 | 39 | 28 | 9 | 0.582 | 0.813 | 4 | 18/48 | 13/48 | 6/48 |
| RYR2 | 30 | 28 | 86 | 57 | 0.246 | 0.329 | 4 | 19/85 | 10/85 | 5/85 |
| SCN5A | 30 | 68 | 34 | 24 | 0.667 | 0.739 | 3 | 27/92 | 24/92 | 5/92 |

Conditional MAE when supplied (overall): carriers 0.538, affected 0.379, unaffected 1.200.
Production databases: 154 penetrance rows, 25 quarantined by the trust gate, 25 VF identity
false-positive rows. Linkage-assisted secondary lane (diagnostic only): 247/279/101,
P 0.470, R 0.710.

Numbers re-derived independently from `report.json` by codex (`gpt-5.6-sol`) and grok
(`grok-4.6`) on 2026-09-19: both `COUNTS_REPRODUCE` (outputs in the grant folder,
`03_Preliminary_Data/Data/figure_build_20260919/reviews/`).

## Reading

This is the first metric on a set never opened before. It sits below every first-opening
tranche baseline (recall 0.64-0.88, precision 0.66-0.85) and far below the development lock
(recall 0.877 linkage lane). RYR2 (P 0.25 / R 0.33) drives most of the gap; KCNQ1 recall
(0.81) and BRCA2 precision (0.91) are in the range of earlier tranches. Count supply
(affected 25%, unaffected 6% of asserted rows) is in the same band as the first-opening
tranches. The gold_120b answer key is the 2026-08-26 frozen key; the 2026-09-08 gold_v2
adjudications are not applied to it (they postdate the registry version).

Do not inspect the per-paper failures of this run to change the protocol: doing so burns the
set. Continuation tranches 06-11 remain unopened.
