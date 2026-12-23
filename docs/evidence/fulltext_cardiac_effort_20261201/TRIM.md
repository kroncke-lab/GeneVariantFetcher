# Shortening full-text packets at Azure Astra medium effort

On the 150-paper panel, trimming reduced Azure medium extraction cost from **$52.43 to $35.22**, a **32.8% saving**. Both methods returned 148 valid papers. Trimming matched one more historical variant and supplied one more exact carrier count. Most of the saving came from one unusually large paper. With that paper removed, trimming saved 8.4%.

## Extraction results

The primary comparison counts both invalid medium responses as missing. The third panel included two catalogues with large historical variant lists, so the pooled identity recall is much lower than mean per-paper recall. An unmatched prediction can represent a historical annotation omission.

| Pooled result | Full medium | Trimmed medium | Paired change, 95% interval |
|---|---:|---:|---:|
| Historical recall | 699/1,269 (55.08%) | 700/1,269 (55.16%) | +0.08 pp (−0.73 to +0.98) |
| Precision against historical annotation | 699/822 (85.04%) | 700/821 (85.26%) | +0.23 pp (−0.62 to +1.40) |
| Mean paper recall | 91.99% | 91.60% | −0.40 pp (−1.50 to +0.21) |
| Source-verified identities | 145/150 | 145/150 | 0.00 pp (0.00 to 0.00) |
| Exact carrier count, all eligible | 129/139 | 130/139 | +0.72 pp (0.00 to +2.19) |
| Exact affected count, all eligible | 72/80 | 72/80 | 0.00 pp (0.00 to 0.00) |
| Exact unaffected count, all eligible | 11/14 | 11/14 | 0.00 pp (0.00 to 0.00) |
| All verified fields supplied | 219/233 | 220/233 | +0.43 pp (0.00 to +1.32) |
| All verified fields exact | 212/233 | 213/233 | +0.43 pp (0.00 to +1.32) |
| MAE on supplied counts, people | 10/219 = 0.04566 | 10/220 = 0.04545 | −0.00021 (−0.00081 to 0.00000) |
| MAE change on the 219 fields both supplied | | | 0.00000 (0.00000 to 0.00000) |

Intervals use 10,000 paired bootstrap samples of papers, stratified by panel and gene. One fresh extraction per changed packet includes ordinary model variability. Seventy-two papers have identical predictions by construction because the entire prompts matched. The largest KCNQ1 catalogue and one RYR2 catalogue failed validation in both arms. Their historical rows and eligible count fields remain in the denominators. On the first two panels alone, full medium recovered 578/615 historical identities and trimming recovered 575/615. Both got 132/146 verified fields exactly right there. On the third panel the corresponding historical counts were 121/654 and 125/654. [Paired intervals](trim_paired.csv) · [Full metric tables](trim_metrics.csv) · [Per-paper results](trim_per_paper.csv) · [Verified count values and missingness](trim_verified_cells.csv)

## Extraction cost

| Cost or usage | Full medium | Trimmed medium | Trim with full-source fallback |
|---|---:|---:|---:|
| Original 50 | $12.45 | $11.36 | $11.36 |
| Second 50 | $13.29 | $11.95 | $11.95 |
| Third 50 | $26.69 | $11.91 | $28.58 |
| **Standalone total, 150** | **$52.431774** | **$35.216110** | **$51.884078** |
| Mean per intended paper | $0.3495 | $0.2348 | $0.3459 |
| Fresh-cache equivalent total | $52.431774 | $35.216110 | $51.884078 |
| No-cache equivalent total | $44.519064 | $30.728344 | $44.191008 |
| Provider input tokens | 3,155,479 | 2,244,333 | 3,045,662 |
| Provider output tokens including reasoning | 316,270 | 319,342 | 330,032 |

Mean paired savings were **$0.1148 per paper** (95% interval $0.0121–$0.3088). Saving $14.19 on PMID 32893267 accounts for 82.5% of the total $17.22 difference. Its shorter prompt also qualified for the ordinary-context tariff. The four rate-limit failures retained for the full-source catalogue had no token meter. Fresh-cache pricing converts read tokens to writes. No-cache pricing assigns every input token to ordinary input within its applicable context tariff. All rates and outputs are identical between these pricing scenarios. These are public-list-price estimates from provider token meters, without acquisition, hardware or human curation. [Costs by panel and meter](trim_cost_summary.csv) · [Logged and reused attempts](trim_cost_attempts.csv) · [Provider response hashes](trim_receipts.csv)

The exploratory fallback triggered once. It reused the full-medium response for the failed changed catalogue, which was also invalid: Azure returned 275 positional arrays where the schema requires named variant objects. This added **$16.667968** at standalone prices and recovered **zero** papers, identities or count fields. The empirical comparison reused this already available response. The incremental experiment spend for the 78 new requests was $23.377322.

## Source preservation

The transformation retained **all 1,035 registered source and alias lines** from the three disjoint cardiac panels. Of these, 842 lines survived verbatim and 193 retained the same ordered table cells after padding was removed. The independent witness check covered 960 source-locator lines and 75 alias-locator lines. No annotation or prediction enters the transformation.

| Source coverage | First 50 | Second 50 | Third 50 | All 150 |
|---|---:|---:|---:|---:|
| Changed prompts | 24 | 22 | 32 | 78 |
| Identical prompts | 26 | 28 | 18 | 72 |
| Original bytes | 2,753,491 | 4,364,171 | 10,158,230 | 17,275,892 |
| Trimmed bytes | 2,141,765 | 2,243,184 | 1,993,546 | 6,378,495 |

The global rules removed 950 recognizable, individually delimited bibliography entries and 25 publisher interface lines. They mapped 11,485 repeated supplemental lines to a retained exact copy and removed padding from 8,431 retained Markdown table lines. Cases, tables, figures, captions, footnotes and ambiguous prose remain in place or have an equivalent retained copy. The final text is 63.1% smaller by byte count. Pricing below uses actual input and output token meters.

Every replacement carries an omission marker. The JSONL line map identifies the original inclusive line span, first corresponding trimmed line (zero for a removed citation or navigation element), and operation. Within matched spans, subsequent original lines map to successive output lines. A duplicate maps to the retained first copy. The canonical raw packets remain available at the digests in the source audit. [Preregistered transformation and analysis](TRIM_PROTOCOL.md) · [Per-paper source hashes](trim_audit.csv) · [Compact line map](trim_line_map.jsonl) · [Witness checks](trim_witness_check.csv)

## Transport and validation

The 78 changed prompts received fresh calls to the same Azure GPT-6.2 Astra medium endpoint and extraction contract. The 72 identical prompts reuse the original medium attempts and their associated standalone costs. Across the 78 fresh requests, Azure reported **$23.377322** for 1,487,343 input and 212,609 output tokens. Each changed prompt has one recorded request attempt.

The largest KCNQ1 packet (PMID 32893267) fell from 8,381,006 bytes to 425,802. The trimmed prompt used 175,850 input tokens. Azure completed a response with 275 variants, putting shared fields under top-level `row_defaults`. Each row omitted the required `source_location`. The unchanged validator rejected the response for the primary trim comparison. Its metered cost and all 252 historical identities stay in the primary analysis. The separately labelled fallback uses the full medium endpoint after a terminal validation failure on a changed packet. Its standalone cost includes both requests. [Terminal receipt policy](trim_terminal.json) · [Exploratory fallback rule](TRIM_FALLBACK.md)

## Reproduction

Run `.venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/trim_packets.py` from the repository root to regenerate the transformed files and validate evidence retention. The extractor reads only the public source manifest, contract and one packet per invocation. Its changed-source run used `.venv/bin/python -m benchmarks.codex_paper_eval.effort_panel docs/evidence/fulltext_cardiac_effort_20261201/trim_changed.json validation_runs/fulltext_effort150/trim150 --efforts medium --workers 14`. Rebuild the offline score with `.venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/score_trim.py --terminal docs/evidence/fulltext_cardiac_effort_20261201/trim_terminal.json`. It uses the frozen historical matcher. The immutable result lock records both model sources, the three scored outputs and their implementation digests. [Result lock](trim_lock.json). [Transformer](trim_packets.py) · [Validation and grading](score_trim.py)
