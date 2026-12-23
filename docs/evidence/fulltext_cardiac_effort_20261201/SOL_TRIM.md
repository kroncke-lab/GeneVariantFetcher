# Matched source trimming with Azure Sol max

Both methods returned **150/150 papers**. Trimming reduced standalone cost from **$29.66 to $25.09**. It recovered five fewer historical identities and missed one additional exact carrier count. At the prespecified decision aid of a two-percentage-point loss, the paired interval for exact carrier counts extends to a 2.21-point loss.

## Extraction quality

| Pooled outcome | Full Sol max | Trimmed Sol max | Paired change, 95% interval |
|---|---:|---:|---:|
| Historical recall | 1,182/1,269 (93.14%) | 1,177/1,269 (92.75%) | −0.39 pp (−0.80 to 0.00) |
| Precision against historical annotation | 1,182/1,381 (85.59%) | 1,177/1,381 (85.23%) | −0.36 pp (−0.73 to 0.00) |
| Mean per-paper historical recall | 92.96% | 92.94% | −0.02 pp (−0.06 to 0.00) |
| Verified identity recovered | 146/150 | 146/150 | 0.00 pp (0.00 to 0.00) |
| Exact carrier count across all eligible papers | 132/139 | 131/139 | −0.72 pp (−2.21 to 0.00) |
| Exact affected count | 72/80 | 72/80 | 0.00 pp (0.00 to 0.00) |
| Exact unaffected count | 11/14 | 11/14 | 0.00 pp (0.00 to 0.00) |
| All verified fields supplied | 221/233 | 221/233 | 0.00 pp (0.00 to 0.00) |
| All verified fields exact | 215/233 | 214/233 | −0.43 pp (−1.32 to 0.00) |
| MAE on 221 commonly supplied counts, people | 9/221 = 0.0407 | 11/221 = 0.0498 | +0.0090 (0.0000 to +0.0280) |

The additional numeric error was the carrier count for KCNH2 R176W in PMID 29622001. The human annotation and the full Sol read gave 86, while the trimmed read gave 88. The registered evidence lines survived. One fresh model response per change does not establish why the answer changed. On the large KCNQ1 catalogue (PMID 32893267), full Sol matched 242 of 252 historical identities and trimmed Sol matched 239. [Per-paper identities](sol_trim_per_paper.csv) · [Verified cell values](sol_trim_verified_cells.csv) · [All intervals and common-cell estimates](sol_trim_paired.csv)

## Cost and usage

| Extraction cost or usage | Full Sol max | Trimmed Sol max |
|---|---:|---:|
| First 50 papers | $7.99 | $7.82 |
| Second 50 papers | $8.50 | $8.42 |
| Third 50 papers | $13.17 | $8.85 |
| Standalone metered total | $29.6643565 | $25.0911452 |
| Mean per intended paper | $0.1978 | $0.1673 |
| Total with fresh-cache pricing | $33.5649565 | $25.6030580 |
| Total with no-cache pricing | $30.7741540 | $24.3744680 |
| Input tokens across logged attempts | 3,979,409 | 2,457,639 |
| Output tokens including reasoning | 1,914,260 | 1,945,919 |
| Logged standalone attempts | 152 | 153 |

The observed saving was **$4.5732 (15.4%)**, or $0.03049 per paper. The paired interval for mean savings ranges from a $0.00153 increase to a $0.08852 reduction. Under identical fresh-cache assumptions, the saving is **23.7%**. The no-cache estimate gives a **20.8%** reduction. PMID 32893267 alone saved $4.17, about 91% of the observed total. Across the other 149 papers, the reduction was about 1.7%.

The incremental experiment spent **$15.4531924 on 78 changed prompts**. These produced 80 recorded requests. Two responses reached the initial 32,000-output-token cap, for PMIDs 15840476 and 32893267. Both succeeded when retried with the registered 96,000-token allowance. Their incomplete responses cost $0.3571360 and $0.7596235, both included. [Cost summaries](sol_trim_cost_summary.csv) · [Attempt-level ledger](sol_trim_cost_attempts.csv) · [Validated source and response receipts](sol_trim_receipts.csv)

## Method

Both arms use GPT-6.2 Sol on Azure at maximum reasoning effort, with the same extraction contract and the same 150 cardiac papers. This follow-up was requested after the Astra medium comparison. The trimming rules, original sources and verified target fields were already frozen. It changes the prompt for 78 papers and reuses the exact, source-bound full Sol receipts for the 72 identical prompts. All 1,035 registered primary and alias source lines remain verbatim or cell-equivalent after trimming. Quality is graded against the same historical variant catalogue and the same 233 source-verified clinical count cells as the Astra comparison. [Frozen source transformation](TRIM_PROTOCOL.md) · [Independent witness audit](trim_witness_check.csv)

Costs use the Sol Global Standard list price applicable to each individual request and its actual context length. The measured extraction total includes retained incomplete output and retry usage. The standalone counterfactual charges identical prompts at their original Sol cost. Incremental experiment cost counts fresh requests on the changed packets. The fresh-cache scenario converts cache reads into writes, while the no-cache scenario uses ordinary input pricing for the whole prompt. Inputs and outputs come from provider token receipts. The estimates exclude prior tracing, paper acquisition, curation and hardware. [Microsoft Sol rates and meter source](sol_rates.json)

Run the local analysis from the repository root with `.venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/score_sol_trim.py`. The scorer checks the existing full Sol seal, response IDs, prediction and request hashes, model, effort, reference files and input source hashes. Paired confidence intervals resample papers within gene and panel 10,000 times. [Scoring and metering program](score_sol_trim.py)

[Immutable input and score lock](sol_trim_lock.json) · [Complete metrics](sol_trim_metrics.csv)
