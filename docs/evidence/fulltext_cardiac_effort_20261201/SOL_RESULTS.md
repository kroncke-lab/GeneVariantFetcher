# Sol maximum effort compared with Astra

The three settings read the same 150 paper–gene packets and use the same frozen matcher and target cells. Each missed identity and each incomplete paper stays in the roster denominators. The previous 100 include historical Astra max runs. All three settings ran during the current experiment on the third 50.

| Panel | Model and effort | Complete | Historical recall | Reference precision | Exact verified carriers | Verified carriers supplied | Supplied / identity-matched verified carriers | MAE when supplied |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Previous 100 | Sol max | 100/100 | 580/615 (94.3%) | 86.1% | 88/93 | 90/93 | 90/90 | 0.02 |
| Previous 100 | Astra medium | 100/100 | 578/615 (94.0%) | 88.4% | 87/93 | 90/93 | 90/90 | 0.04 |
| Previous 100 | Astra max | 100/100 | 580/615 (94.3%) | 88.0% | 87/93 | 90/93 | 90/90 | 0.04 |
| Third 50 | Sol max | 50/50 | 602/654 (92.0%) | 85.1% | 44/46 | 45/46 | 45/46 | 0.02 |
| Third 50 | Astra medium | 48/50 | 121/654 (18.5%) | 72.0% | 42/46 | 43/46 | 43/44 | 0.02 |
| Third 50 | Astra max | 50/50 | 600/654 (91.7%) | 84.6% | 45/46 | 46/46 | 46/46 | 0.02 |
| Third, excluding two large catalogs | Sol max | 48/48 | 124/133 (93.2%) | 72.5% | 42/44 | 43/44 | 43/44 | 0.02 |
| Third, excluding two large catalogs | Astra medium | 48/48 | 121/133 (91.0%) | 72.0% | 42/44 | 43/44 | 43/44 | 0.02 |
| Third, excluding two large catalogs | Astra max | 48/48 | 125/133 (94.0%) | 73.1% | 43/44 | 44/44 | 44/44 | 0.02 |
| Pooled 150 | Sol max | 150/150 | 1182/1269 (93.1%) | 85.6% | 132/139 | 135/139 | 135/136 | 0.02 |
| Pooled 150 | Astra medium | 148/150 | 699/1269 (55.1%) | 85.0% | 129/139 | 133/139 | 133/134 | 0.04 |
| Pooled 150 | Astra max | 150/150 | 1180/1269 (93.0%) | 86.3% | 132/139 | 136/139 | 136/136 | 0.04 |

## Historical carrier counts

These values compare carrier counts with all historical human annotation rows that contain a number. The first coverage denominator includes missed identities, while the second restricts to identities matched by the frozen scorer. Conditional MAE measures the average absolute error in people where both the historical count and the extraction are numeric. Historical values can include older zero-encoding conventions. The verified counts above use one separately source-checked target per paper.

| Panel | Model and effort | Numeric / all eligible | Numeric / matched eligible | Exact / all eligible | Conditional MAE |
|---|---|---:|---:|---:|---:|
| Previous 100 | Sol max | 542/615 | 542/580 | 517/615 | 0.21 |
| Previous 100 | Astra medium | 563/615 | 563/578 | 537/615 | 0.21 |
| Previous 100 | Astra max | 562/615 | 562/580 | 536/615 | 0.21 |
| Third 50 | Sol max | 364/654 | 364/602 | 348/654 | 0.06 |
| Third 50 | Astra medium | 117/654 | 117/121 | 102/654 | 0.15 |
| Third 50 | Astra max | 364/654 | 364/600 | 347/654 | 0.07 |
| Third, excluding two large catalogs | Sol max | 119/133 | 119/124 | 104/133 | 0.15 |
| Third, excluding two large catalogs | Astra medium | 117/133 | 117/121 | 102/133 | 0.15 |
| Third, excluding two large catalogs | Astra max | 122/133 | 122/125 | 107/133 | 0.15 |
| Pooled 150 | Sol max | 906/1269 | 906/1182 | 865/1269 | 0.15 |
| Pooled 150 | Astra medium | 680/1269 | 680/699 | 639/1269 | 0.20 |
| Pooled 150 | Astra max | 926/1269 | 926/1180 | 883/1269 | 0.16 |

## Paired Sol minus Astra differences

Estimates and 95% percentile intervals are in percentage points. Each of 10,000 paired replicates resamples complete papers within panel and gene, reusing their multiplicities across settings.

| Panel | Reference | Historical recall | Reference precision | Verified carrier exactness |
|---|---|---:|---:|---:|
| Previous 100 | Astra medium | +0.3 [-0.4, +1.7] | -2.3 [-6.6, -0.2] | +1.1 [+0.0, +3.3] |
| Previous 100 | Astra max | +0.0 [+0.0, +0.0] | -2.0 [-6.2, +0.0] | +1.1 [+0.0, +3.3] |
| Third 50 | Astra medium | +73.5 [+0.0, +85.1] | +13.1 [-1.3, +22.5] | +4.3 [-4.3, +13.0] |
| Third 50 | Astra max | +0.3 [-1.2, +1.0] | +0.5 [-1.0, +0.9] | -2.2 [-6.7, +0.0] |
| Third, excluding two large catalogs | Astra medium | +2.3 [+0.0, +5.4] | +0.5 [-2.6, +3.8] | +0.0 [-6.7, +6.7] |
| Third, excluding two large catalogs | Astra max | -0.8 [-1.8, +0.0] | -0.6 [-1.5, +0.0] | -2.3 [-7.0, +0.0] |
| Pooled 150 | Astra medium | +38.1 [+0.2, +61.0] | +0.6 [-3.1, +4.9] | +2.2 [-0.7, +5.2] |
| Pooled 150 | Astra max | +0.2 [-0.3, +0.5] | -0.7 [-3.3, +0.5] | +0.0 [-2.1, +2.1] |

## Extraction cost

Estimates apply Global Standard list rates to all retained attempts with usage, including reasoning tokens in output. Fresh-cache costs price reported cache reads as 30-minute writes at each call’s input-size tier. The probe and unmetered attempts carry no amount in the extraction estimate. [Microsoft Foundry rates](https://techcommunity.microsoft.com/blog/azure-ai-foundry-blog/gpt-6-2-astra-and-gpt-6-2-sol-now-generally-available-in-microsoft-foundry/4574122) · [Sol context-tier rule](https://developers.openai.com/api/docs/models/gpt-6.2-sol)

| Panel | Model and effort | Attempts | Without telemetry | Billed output tokens | Metered USD | Fresh-cache USD | No-cache USD |
|---|---|---:|---:|---:|---:|---:|---:|
| Previous 100 | Sol max | 100 | 0 | 1,216,430 | 16.49 | 16.49 | 15.63 |
| Previous 100 | Astra medium | 133 | 33 | 210,776 | 25.74 | 25.74 | 22.28 |
| Previous 100 | Astra max | 114 | 6 | 2,311,316 | 109.64 | 110.94 | 107.24 |
| Third 50 | Sol max | 52 | 0 | 697,830 | 13.17 | 17.07 | 15.15 |
| Third 50 | Astra medium | 64 | 14 | 105,494 | 26.69 | 26.69 | 22.24 |
| Third 50 | Astra max | 69 | 17 | 1,206,467 | 73.23 | 88.91 | 81.21 |
| Third, excluding two large catalogs | Sol max | 48 | 0 | 523,743 | 6.74 | 6.74 | 6.44 |
| Third, excluding two large catalogs | Astra medium | 58 | 10 | 78,562 | 9.14 | 9.14 | 7.94 |
| Third, excluding two large catalogs | Astra max | 61 | 13 | 1,028,869 | 47.08 | 47.16 | 45.96 |
| Pooled 150 | Sol max | 152 | 0 | 1,914,260 | 29.66 | 33.56 | 30.77 |
| Pooled 150 | Astra medium | 197 | 47 | 316,270 | 52.43 | 52.43 | 44.52 |
| Pooled 150 | Astra max | 183 | 23 | 3,517,783 | 182.88 | 199.85 | 188.45 |

All four genes and individual 50-paper panels appear in the machine-readable tables. [All metrics and denominators](sol_metrics.csv) · [Paired comparisons](sol_paired_deltas.csv) · [Per-paper results](sol_per_paper.csv) · [Source-checked cells](sol_verified_cells.csv) · [Costs](sol_cost_summary.csv) · [Verified response receipts](sol_score_lock.json)

Run `score_sol.py` and then `render_sol_results.py` with the repository’s Python environment from its root. If the Sol run has terminal exceptions, give the scorer the path recorded under `terminal_failures` in its receipt seal.
