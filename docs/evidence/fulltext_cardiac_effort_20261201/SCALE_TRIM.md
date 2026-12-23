# Local queue sizing after conservative source trimming

All 3,605 cardiac gene–paper jobs were measured. The frozen trim altered 1,827 job packets and brought **6 of the 28 originally over-limit jobs** inside the 922,000-input-token window. The queue gains six single-request jobs while the Sol fresh input estimate for all runnable jobs falls from **$221.28 to $204.39**. On the same 3,577 jobs the trimmed input estimate is **$181.92**, a 17.8% saving. These are modeled costs from local token counts. No corpus inference was run.

## Measured input volume

| Pricing or capacity group | Original jobs | Original tokens | Trimmed jobs | Trimmed tokens |
|---|---:|---:|---:|---:|
| Short, up to 272,000 | 3,549 | 61,676,904 | 3,560 | 58,943,581 |
| Long, 272,001–922,000 | 28 | 13,417,102 | 23 | 11,406,676 |
| Over the model input limit | 28 | 188,560,576 | 22 | 132,595,208 |
| **Entire queue** | **3,605** | **263,654,582** | **3,605** | **202,945,465** |

The full queue loses 60.71 million input tokens (23.0%). Source bytes fall from 1.64 GB to 0.46 GB (71.8%). Long padding runs already compress into comparatively few tokens. Eleven originally runnable long-context jobs move into the short tier. Six newly runnable jobs enter the long tier and cost $22.47 in combined fresh input. The remaining 22 jobs account for 65.3% of all trimmed tokens. One publication can contribute separately to more than one gene. [Per-job measurements](scale_trim_jobs.csv)

## Sol maximum-effort budget

The input-only columns price one pass per runnable job. Fresh input uses the 30-minute write price, while uncached input uses the standard input rate. The remaining columns use observed Sol output and repeat-input volume by input-size band, including cap retries. Output includes reasoning tokens. [Pricing ledger](sol_rates.json) · [Calibration by size](scale_trim_budget.json)

| Scenario | Jobs | Fresh input only | Uncached input only | Fresh input incl. retries | Output incl. retries | Combined estimate | Input share of combined estimate |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original, all runnable | 3,577 | $221.28 | $177.02 | $289.88 | $490.84 | $780.72 | 37.1% |
| Trimmed, same original jobs | 3,577 | $181.92 | $145.54 | $231.00 | $504.71 | $735.71 | 31.4% |
| Trimmed, all runnable | 3,583 | $204.39 | $163.51 | $275.95 | $513.12 | $789.07 | 35.0% |

The original row uses full-packet Sol readings. The trimmed rows use measured output and repeat-input volumes from the separately sealed trimmed Sol run for the three bands through 272,000 tokens. Its largest input had 175,850 tokens. For the 23 trimmed jobs above 272,000, the table retains the full-packet long-band observation from one paper. Applying the highest observed trimmed short-band behavior to those 23 long jobs, at their long-tier prices, yields $724.99 for the 3,583 jobs. Applying the original full-packet behavior to every band gives $742.28. [Trimmed reader receipts](sol_trim_lock.json)

One long-context benchmark paper sets the long-tier output and repeat-input estimate. The measured input-only columns require no output assumptions. Actual admission also depends on provider throughput. Image reads, clinical curation and nonclinical sources in the structurally screened queue require separate assessment.

Processing all 3,605 jobs would require splitting oversized packets. As an input-volume sensitivity, charging every remaining token once at the short or long fresh-input rate gives **$535.88 or $867.37** across the trimmed queue. The original-volume equivalents are $692.68 and $1,164.08. These scenarios omit extra instructions, overlap, outputs and retries from segmentation. No segmented reader was evaluated.

## Newly runnable and still oversized

| Gene | PMID | Original tokens | Trimmed tokens |
|---|---:|---:|---:|
| KCNH2 | 38370760 | 987,566 | 786,492 |
| KCNQ1 | 24183960 | 1,040,427 | 499,625 |
| KCNQ1 | 31869513 | 1,060,778 | 803,825 |
| KCNQ1 | 41505221 | 1,093,538 | 760,380 |
| RYR2 | 30075702 | 1,084,252 | 881,229 |
| RYR2 | 32508047 | 1,016,336 | 762,987 |

All 22 remaining over-limit gene–paper jobs, in descending trimmed input size.

| Gene | PMID | Original tokens | Trimmed tokens |
|---|---:|---:|---:|
| KCNQ1 | 32641720 | 82,508,154 | 64,850,365 |
| KCNQ1 | 31123324 | 16,436,666 | 12,240,410 |
| KCNQ1 | 36109624 | 13,658,357 | 9,966,477 |
| RYR2 | 36865150 | 11,067,292 | 6,885,313 |
| SCN5A | 27063795 | 8,327,412 | 4,945,101 |
| KCNQ1 | 28600177 | 6,369,108 | 4,292,194 |
| RYR2 | 40791945 | 4,587,983 | 3,577,208 |
| KCNH2 | 39394151 | 3,410,547 | 2,945,512 |
| KCNH2 | 38876300 | 8,411,933 | 2,856,673 |
| KCNQ1 | 35590255 | 3,904,066 | 2,695,514 |
| RYR2 | 34136393 | 2,499,044 | 2,483,027 |
| KCNQ1 | 37748809 | 3,062,669 | 2,150,357 |
| KCNQ1 | 38857404 | 2,397,990 | 1,662,038 |
| KCNQ1 | 41445606 | 2,621,287 | 1,649,413 |
| KCNQ1 | 36528109 | 2,268,229 | 1,616,330 |
| KCNQ1 | 34285340 | 1,482,195 | 1,477,588 |
| KCNQ1 | 24713161 | 1,817,004 | 1,203,472 |
| KCNQ1 | 36959629 | 1,567,835 | 1,144,472 |
| RYR2 | 40562874 | 1,321,171 | 1,051,735 |
| KCNQ1 | 41353348 | 1,339,235 | 994,503 |
| KCNH2 | 25967940 | 1,609,751 | 953,753 |
| KCNQ1 | 25967940 | 1,609,751 | 953,753 |

## Reproduce locally

The original 3,605 jobs have 3,241 distinct source digests. Each source was checked against its frozen digest. Files up to 10 MB used the original transformer. The 16 larger files used two line-bounded passes, first locating duplicate supplement spans and then emitting the frozen omission markers and compacted rows directly to the tokenizer. The transformed output for each of the 150 benchmark papers matched the frozen source digest and byte length. Three additional 10–15 MB packets matched the original transformer in output digest, bytes and token count. The run applied the original o200k tokenizer, 256 KiB newline-bounded batches and six estimated API framing tokens. No article copies or new annotations were saved. [Frozen policy](TRIM_PROTOCOL.md) · [Measurement receipt](scale_trim_measurement.json) · [Sizing code](measure_scale_trim.py) · [Budget code](report_scale_trim.py)

```sh
audit_dir=docs/evidence/fulltext_cardiac_effort_20261201
.venv/bin/python "$audit_dir/measure_scale_trim.py" --workers 5
.venv/bin/python "$audit_dir/report_scale_trim.py" --trim-receipts
```
