# Paired Azure effort results

The comparison includes 150 distinct local papers, each assigned to three reasoning settings. The first and second panels contain previously validated maximum-effort responses. The third panel supplies independent papers for all three settings. Each setting scores against the same historical variant list and the same source-verified target per paper.

## Reference agreement and source-verified carrier counts

Carrier exactness uses all eligible cells, including missed identities and missing counts. Mean absolute error (MAE) uses only numeric carrier predictions and is measured in people. Reference precision is the fraction of reported identities that match the historical list.

| Panel | Effort | Completed | Reference recall | Reference precision | Exact carriers | Carrier coverage | Carrier MAE |
|---|---|---:|---:|---:|---:|---:|---:|
| First 50 | low | 50/50 | 278/295 (94.2%) | 90.8% | 45/47 | 47/47 | 0.04 |
| First 50 | medium | 50/50 | 278/295 (94.2%) | 90.8% | 44/47 | 47/47 | 0.09 |
| First 50 | max | 50/50 | 278/295 (94.2%) | 90.8% | 44/47 | 47/47 | 0.09 |
| Second 50 | low | 49/50 | 214/320 (66.9%) | 79.3% | 42/46 | 42/46 | 0.00 |
| Second 50 | medium | 50/50 | 300/320 (93.8%) | 86.2% | 43/46 | 43/46 | 0.00 |
| Second 50 | max | 50/50 | 302/320 (94.4%) | 85.6% | 43/46 | 43/46 | 0.00 |
| Third 50 | low | 48/50 | 125/654 (19.1%) | 73.5% | 42/46 | 43/46 | 0.02 |
| Third 50 | medium | 48/50 | 121/654 (18.5%) | 72.0% | 42/46 | 43/46 | 0.02 |
| Third 50 | max | 50/50 | 600/654 (91.7%) | 84.6% | 45/46 | 46/46 | 0.02 |
| Previous 100 | low | 99/100 | 492/615 (80.0%) | 85.4% | 87/93 | 89/93 | 0.02 |
| Previous 100 | medium | 100/100 | 578/615 (94.0%) | 88.4% | 87/93 | 90/93 | 0.04 |
| Previous 100 | max | 100/100 | 580/615 (94.3%) | 88.0% | 87/93 | 90/93 | 0.04 |
| Pooled 150 | low | 147/150 | 617/1269 (48.6%) | 82.7% | 129/139 | 132/139 | 0.02 |
| Pooled 150 | medium | 148/150 | 699/1269 (55.1%) | 85.0% | 129/139 | 133/139 | 0.04 |
| Pooled 150 | max | 150/150 | 1180/1269 (93.0%) | 86.3% | 132/139 | 136/139 | 0.04 |

## Influence of two large third-panel catalogs

RYR2 PMID 28404607 and KCNQ1 PMID 32893267 together contribute 521 of 654 third-panel historical identities. This post-hoc sensitivity preserves every other paper. Micro recall weights historical identities equally. Mean paper recall gives each paper equal weight and assigns zero to incomplete papers.

| Subset | Effort | Historical recall | Mean paper recall | Reference precision | Exact verified carriers |
|---|---|---:|---:|---:|---:|
| Third 50 | low | 125/654 (19.1%) | 91.9% | 73.5% | 42/46 |
| Third 50 | medium | 121/654 (18.5%) | 91.5% | 72.0% | 42/46 |
| Third 50 | max | 600/654 (91.7%) | 95.5% | 84.6% | 45/46 |
| Third, 48 excluding two large catalogs | low | 125/133 (94.0%) | 95.7% | 73.5% | 42/44 |
| Third, 48 excluding two large catalogs | medium | 121/133 (91.0%) | 95.4% | 72.0% | 42/44 |
| Third, 48 excluding two large catalogs | max | 125/133 (94.0%) | 95.7% | 73.1% | 43/44 |

## Paired differences from maximum effort

Values are percentage-point differences with 95% percentile intervals from 10,000 paired draws. Each draw resamples papers within their panel and gene. The same paper multiplicities apply to all three settings and all of the paper’s variants and count cells. The lower confidence bound can be compared with the preregistered −2 percentage-point decision aid.

| Panel | Effort | Reference recall | Reference precision | Exact carriers, all eligible |
|---|---|---:|---:|---:|
| Previous 100 | low | -14.3 [-36.0, +0.2] | -2.6 [-8.0, +0.6] | +0.0 [-3.1, +3.2] |
| Previous 100 | medium | -0.3 [-1.7, +0.4] | +0.4 [+0.0, +0.8] | +0.0 [+0.0, +0.0] |
| Third 50 | low | -72.6 [-84.3, +0.0] | -11.1 [-22.7, +0.8] | -6.5 [-14.0, +0.0] |
| Third 50 | medium | -73.2 [-84.4, +0.0] | -12.6 [-21.8, +1.3] | -6.5 [-14.0, +0.0] |
| Third, 26 outside opened tranches | low | -71.1 [-87.9, +0.0] | -12.3 [-30.4, +1.9] | -4.5 [-14.3, +0.0] |
| Third, 26 outside opened tranches | medium | -72.3 [-88.0, +0.0] | -14.7 [-28.5, +3.0] | -4.5 [-14.3, +0.0] |
| Third, 48 excluding two large catalogs | low | +0.0 [+0.0, +0.0] | +0.4 [+0.0, +1.6] | -2.3 [-7.0, +0.0] |
| Third, 48 excluding two large catalogs | medium | -3.0 [-7.1, +0.0] | -1.1 [-5.3, +2.6] | -2.3 [-7.0, +0.0] |
| Pooled 150 | low | -44.4 [-64.8, -0.9] | -3.5 [-9.3, +0.4] | -2.2 [-5.1, +0.7] |
| Pooled 150 | medium | -37.9 [-60.7, -0.2] | -1.2 [-5.1, +0.9] | -2.2 [-4.5, +0.0] |

## Phenotype counts

| Panel | Effort | Exact affected | Supplied affected | Affected MAE | Exact unaffected | Supplied unaffected | Unaffected MAE |
|---|---|---:|---:|---:|---:|---:|---:|
| Previous 100 | low | 37/43 | 40/43 | 0.12 | 6/10 | 6/10 | 0.00 |
| Previous 100 | medium | 38/43 | 41/43 | 0.12 | 7/10 | 7/10 | 0.00 |
| Previous 100 | max | 37/43 | 40/43 | 0.12 | 7/10 | 7/10 | 0.00 |
| Third 50 | low | 34/37 | 34/37 | 0.00 | 4/4 | 4/4 | 0.00 |
| Third 50 | medium | 34/37 | 34/37 | 0.00 | 4/4 | 4/4 | 0.00 |
| Third 50 | max | 35/37 | 35/37 | 0.00 | 4/4 | 4/4 | 0.00 |
| Pooled 150 | low | 71/80 | 74/80 | 0.07 | 10/14 | 10/14 | 0.00 |
| Pooled 150 | medium | 72/80 | 75/80 | 0.07 | 11/14 | 11/14 | 0.00 |
| Pooled 150 | max | 72/80 | 75/80 | 0.07 | 11/14 | 11/14 | 0.00 |

## Where exact counts were lost

| Pooled 150 | Eligible cells | Exact | Wrong number | Number missing | Conflicting numbers | Identity missing | Paper missing |
|---|---:|---:|---:|---:|---:|---:|---:|
| low | 233 | 210 | 6 | 7 | 0 | 6 | 4 |
| medium | 233 | 212 | 7 | 5 | 0 | 6 | 3 |
| max | 233 | 215 | 7 | 4 | 0 | 7 | 0 |

Largest absolute changes in reference-matched identities per paper, relative to maximum effort. A negative value means fewer historical identities recovered at the listed setting.

- Low effort. KCNQ1 PMID 32893267 (-239), RYR2 PMID 28404607 (-236), KCNH2 PMID 15840476 (-83).
- Medium effort. KCNQ1 PMID 32893267 (-239), RYR2 PMID 28404607 (-236), SCN5A PMID 20541041 (-4).

## Incomplete paper assignments

These papers contribute all historical identities to the recall denominator and all eligible cells to the exact-count denominator.

| Panel | Gene | PMID | Effort | Historical identities | Eligible count cells | Retained outcome |
|---|---|---:|---|---:|---:|---|
| second | KCNH2 | 15840476 | low | 89 | 1 | The provider returned a completed extraction containing 90 variant objects. Of these, 89 omitted the required unaffected field. The prespecified validator rejected the paper. |
| third | KCNQ1 | 32893267 | low | 252 | 2 | After the transient quota errors, the provider returned 275 positional arrays of six elements each. The registered schema requires named variant objects. |
| third | KCNQ1 | 32893267 | medium | 252 | 2 | After the transient quota errors, the provider returned a completed extraction containing 275 positional arrays. Of those, 149 had seven elements and 126 had eight. The registered schema requires named variant objects. |
| third | RYR2 | 28404607 | low | 269 | 1 | The completed response contained 268 positional arrays. Of those, 255 had two elements and 13 had three. The registered schema requires a named variant object for each result. |
| third | RYR2 | 28404607 | medium | 269 | 1 | The provider returned a completed extraction containing 268 positional arrays of 12 elements each. The registered schema requires a named variant object for each result. |

## Price applied to recorded usage

USD amounts apply the dated Global Standard list rates to recorded token usage. Totals include retained extraction retries and malformed responses. Operational capacity probes, human review and acquisition fall outside the extraction totals. Reasoning tokens are included in output. The fresh-cache scenario prices every cache read as a write at the request’s original input-size tier. The no-cache scenario prices all input at the standard input rate for the tier. Errors without token telemetry are counted as unmetered attempts. The resulting estimates can differ from the invoice. [Rate ledger](../fulltext_cardiac_replication_20261130/cost_rates.json)

| Panel | Effort | Attempts | Unmetered | Metered USD | Fresh-cache USD | No-cache USD | Fresh-cache USD per 1,000 papers |
|---|---|---:|---:|---:|---:|---:|---:|
| Previous 100 | low | 130 | 30 | 24.03 | 24.46 | 21.00 | 244.60 |
| Previous 100 | medium | 133 | 33 | 25.74 | 25.74 | 22.28 | 257.43 |
| Previous 100 | max | 114 | 6 | 109.64 | 110.94 | 107.24 | 1,109.41 |
| Third 50 | low | 61 | 11 | 25.71 | 25.71 | 21.26 | 514.30 |
| Third 50 | medium | 64 | 14 | 26.69 | 26.69 | 22.24 | 533.77 |
| Third 50 | max | 69 | 17 | 73.23 | 88.91 | 81.21 | 1,778.18 |
| Pooled 150 | low | 191 | 41 | 49.75 | 50.17 | 42.26 | 334.50 |
| Pooled 150 | medium | 197 | 47 | 52.43 | 52.43 | 44.52 | 349.55 |
| Pooled 150 | max | 183 | 23 | 182.88 | 199.85 | 188.45 | 1,332.33 |

Per-gene rows, all paired comparisons, every effort–PMID result and count-level disagreement are available in the supporting tables. Sparse unaffected cells give wide intervals. Recall and precision are indexed to the historical annotation, whose omissions were demonstrated by the prior source audit. All 150 papers were selected for a directly locatable numeric target, so whole-corpus performance may differ. [Metrics](metrics.csv) · [Paired intervals](paired_deltas.csv) · [Paper outcomes](per_paper.csv) · [Verified counts](verified_cells.csv) · [Failure census](failure_census.csv) · [Largest paper changes](largest_paper_changes.csv) · [All cost groups](cost_summary.csv) · [Attempt ledger](cost_attempts.csv) · [Receipt seal](score_lock.json)

## Reproduce from retained local records

Run from the repository root with the frozen source packets, prior annotations and original response receipts mounted. The first command validates the returned model, effort, prompt, source, prediction and metering receipts, then checks the frozen scores. The second builds all metrics and intervals. The third renders this document.

```sh
audit_dir=docs/evidence/fulltext_cardiac_effort_20261201
.venv/bin/python "$audit_dir/score_efforts.py" --terminal-failures "$audit_dir/terminal_failures.json"
.venv/bin/python "$audit_dir/summarize_efforts.py"
.venv/bin/python "$audit_dir/render_effort_results.py"
```
