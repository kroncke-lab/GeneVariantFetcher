# Single-turn Codex Astra ultra on the third 50

The signed-in desktop CLI returned **49 of 50 papers**. Against all 654 historical identities it recovered **361 (55.2%)**, and 361 of its 438 identities matched the reference **(82.4% precision)**. The excluded-by-transport paper alone contains 252 reference identities. Among the 49 completed papers, recall was 361/402 (89.8%). Giving each of the 50 papers equal weight, mean recall was 93.6%. An unmatched prediction can reflect an omission from the historical annotation.

| Outcome across all 50 papers | Result | 95% paper-bootstrap interval |
|---|---:|---:|
| Historical identity recall | 361/654 (55.2%) | 15.4%–95.3% |
| Historical identity precision | 361/438 (82.4%) | 62.4%–87.3% |
| Mean per-paper historical recall | 93.6% | 88.4%–97.9% |
| Source-verified identity found | 49/50 (98.0%) | 94.0%–100% |
| Source-verified carrier count exact | 44/46 (95.7%) | 89.1%–100% |
| Source-verified affected count exact | 34/37 (91.9%) | 82.9%–100% |
| Source-verified unaffected count exact | 4/4 | 100%–100% on estimable replicates |
| All verified fields supplied | 83/87 (95.4%) | 89.9%–100% |
| All verified fields exact | 82/87 (94.3%) | 88.4%–98.9% |
| Mean absolute error on supplied verified counts | 1/83 (0.012 people) | 0–0.038 |

One supplied carrier count differed by one person. Two carrier/affected targets belonged to the rejected paper. The other two omissions were affected counts. The unaffected comparison has four eligible observations. Intervals resample whole papers within gene 10,000 times and reflect the size imbalance of the study catalogues. [Metrics](cli_third_metrics.csv) · [Per-paper identities](cli_third_per_paper.csv) · [Verified count fields](cli_third_verified_cells.csv)

## Comparison on the identical third 50

| Reader | Valid papers | Historical recall | Precision vs. annotation | Exact verified carrier fields | Standalone extraction USD |
|---|---:|---:|---:|---:|---:|
| Codex Astra ultra | 49 | 361/654 | 361/438 | 44/46 | $14.51 Enterprise equivalent |
| Azure Astra low | 48 | 125/654 | 125/170 | 42/46 | $25.71 |
| Azure Astra medium | 48 | 121/654 | 121/168 | 42/46 | $26.69 |
| Azure Astra max | 50 | 600/654 | 600/709 | 45/46 | $73.23 |
| Azure Sol max | 50 | 602/654 | 602/707 | 44/46 | $13.17 |

Against Azure Astra max, the CLI's historical recall was 36.5 percentage points lower (95% paired interval −79.3 to 0.0). Against Sol max it was 36.9 points lower (−80.2 to +1.2). The CLI and Sol returned the same number of exact verified carrier fields. At the observed prices, Sol max completed the third panel for $1.34 less than the CLI's Enterprise equivalent. The protocols differ in reasoning setting and transport. A small number of large catalogues accounts for much of the recall difference. On fields with counts reported by both methods, the mean paired absolute-error difference was zero in each of the four comparisons. [Paired estimates and common-cell denominators](cli_third_paired_vs_azure.csv) · [Azure Astra prices](cost_summary.csv) · [Azure Sol prices](sol_cost_summary.csv)

## Protocol and usage

The reader used the same signed-in desktop binary, frozen full-packet prompt and tool-disabled single-turn procedure as the previous replication. The effective runtime identified GPT-6.2 Astra with ultra reasoning and the OpenAI provider. The pre-run Homebrew model probe failed before submitting any papers. The desktop executable matched the earlier SHA-256. Its probe succeeded. Raw events, parsed response, source and prompt hashes were checked for every accepted result. The third panel received 50 new single-turn extraction attempts. PMID 32893267 failed at the transport boundary because the full prompt had 8,393,963 characters and the CLI permits 1,048,576. This paper remains in the recall and eligible count denominators. [Runtime, input and scorer bindings](cli_third_summary.json) · [Per-paper receipts](cli_third_receipts.csv)

The 49 completed extractions reported 1,347,875 input tokens, including 538,112 cached, and 195,472 output tokens, including 78,166 reasoning tokens. At the preceding replication's Standard-speed Enterprise reference rates the run represents **$14.5122288 total**, **$0.29024 per intended paper**, or **362.80572 credits**. Pricing all input as uncached gives $18.60188. The rejected request has no completed-turn token receipt. Account-level invoicing and the two setup probes lack category-level usage. The equivalent covers extraction from locally stored packets and excludes acquisition, human review and hardware. [Per-attempt ledger](cli_third_attempts.csv) · [Reference rates and public pricing sources](../fulltext_cardiac_replication_20261130/COSTS.md)

Run the offline scorer from the repository root with `.venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/score_cli_third.py`. Adding `--compare-azure` verifies the sealed full-source Azure receipts and computes matched paper-bootstrap differences for all three Astra efforts and Sol max, including conditional MAE over the commonly supplied cells. [Scoring and validation program](score_cli_third.py)
