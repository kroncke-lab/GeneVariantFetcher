# Four-gene scale preparation

The local source screen identified 3,605 gene–paper jobs across 3,063 distinct publications. The same article can contain observations for multiple genes. One hundred fifty jobs have a source-located clinical witness and a human reference. The remaining 3,455 have a plausible article body under a structural screen. The proportion with an extractable human count in that group is unknown. All source material came from existing local storage. [Source inventory](SOURCE_COVERAGE.md)

## What can run as a whole paper

Using a local tokenizer on each complete packet and the actual prompt gives 3,577 jobs within Azure’s documented 922,000-input-token limit. Of these, 3,549 fall into the short-context price tier and 28 into the long-context tier. Another 28 exceed the input limit. The largest is approximately 82.5 million tokens. Depending on source size and output allowance, Azure’s throughput admission limit can bind well below the model’s context limit. Token counts are estimates using the local o200k vocabulary, line-bounded streaming for very large packets and six estimated API framing tokens. [Microsoft model limits](https://learn.microsoft.com/en-us/azure/foundry/foundry-models/concepts/models-sold-directly-by-azure) · [Size estimator](scale_tokens.py)

The 3,577 runnable jobs are bound to their original source and rendered-prompt hashes in 186 locally generated manifests. Ordinary batches have at most 25 jobs. Each very large source has its own batch. Gene-specific paths keep multi-gene articles distinct. The 28 oversize jobs are in a separate manifest for complete, table-aware segmentation or source repair. No full-corpus inference was started. Local batch index (`tmp/effort_20261201_screen/shards/index.json`) · Oversize source inventory (`tmp/effort_20261201_screen/shards/over_input_limit.json`) · [Batch builder](prepare_scale.py)

## Budget from the actual queue

The runnable set contains approximately **61.68 million short-tier input tokens** and **13.42 million long-tier input tokens**. At Astra Global Standard 30-minute cache-write prices, one fresh request per job costs about **$885 in input**. The corresponding Sol input estimate is **$221**. The output meter includes both visible extraction and internal reasoning. The Astra scenarios below cover those 3,577 jobs with no repeat requests. They exclude human review, the 28 oversize jobs and clinical verification. [Budget arithmetic](scale_budget.json) · [Microsoft’s Global Standard rates](https://techcommunity.microsoft.com/blog/azure-ai-foundry-blog/gpt-6-2-astra-and-gpt-6-2-sol-now-generally-available-in-microsoft-foundry/4574122)

| Assumed billed output per job | Combined input and output USD |
|---:|---:|
| 1,000 tokens | $1,029 |
| 5,000 tokens | $1,603 |
| 20,000 tokens | $3,758 |

Using the actual output and repeat-input token usage by benchmark input-size band gives a working extraction budget of **$781 for full-text Sol max**, **$4,686 for Astra max**, **$1,213 for Astra medium** and **$1,155 for Astra low**. These are fresh-cache projections for the 3,577 jobs whose source fits in one call. The estimator uses actual local input lengths, observed repeated-input multipliers and the average billed output tokens in each band, including retained cap retries. The four bands contained 55, 84, 10 and one benchmark paper. That last paper supplies the output/redo estimate for all 28 runnable long-context jobs, so its contribution to the Sol projection ($173) has substantial uncertainty. The 28 additional beyond-limit sources, full-scale source triage, image review and curation require separate budgets. [Per-band calculations](scale_projections.csv) · [Budget estimator](project_cost.py)

A local serialization test removed exterior ASCII padding from individual Markdown table cells, preserving column order, cell contents, table rows and prose. Across the same 150 benchmark packets, estimated input fell from 3,155,479 to 2,884,557 tokens (8.6%). The 8.4 MB packet alone fell from 801,329 to 626,831. Estimated fresh input cost across the benchmark fell by $4.45. The primary model comparison used the original bytes. The matched trimming experiment includes this padding rule alongside three other transformations. [Per-paper estimates](table_padding.csv) · [Transformation and cell-preservation checks](table_padding.py)

## Operating the prepared batches

Each manifest can run through the tested Azure reader with its own output directory. For example, the command below would process one batch with the full-source Sol max reader after the operator elects to start inference. The saved result binds the model, effort, packet, prompt and output limit. A repeated invocation checks the existing provider receipt.

```sh
.venv/bin/python -m benchmarks.codex_paper_eval.effort_panel \
  tmp/effort_20261201_screen/shards/KCNH2-normal-001.json \
  validation_runs/cardiac_scale/sol/KCNH2-normal-001 --model gpt-6.2-sol --efforts max --workers 2
```

For an initial release, route schema failures, incomplete tables, probable missing attachments and unsupported patient counts to curation. For manuscripts longer than the input window, preserve tables with their headings, footnotes, original row locators and gene scope in each segment. A count that appears on multiple segments must retain its study cohort and identity before aggregation. Clinical release and any additional gene families need evidence beyond this four-gene positive-paper benchmark.

Applying the frozen conservative trimmer to all 3,605 local jobs makes six of the 28 originally oversize inputs fit. Twenty-two still require separate source handling. All 150 benchmark transforms reproduced their frozen hashes in the bounded-memory implementation. [Corpus-wide trim and workload estimate](SCALE_TRIM.md).
