# Extraction costs for the two cardiac panels

The cost boundary starts with each frozen, locally available publication packet and ends with the extraction returned to the grader. USD totals apply public list rates to the token usage recorded for that paper. An Azure invoice or a workspace billing export would be needed to verify the actual cash charge. The two panels each contain 50 papers and share no PMIDs.

## New 50

| Method and scope | Responses with usage | USD at public rates | USD per roster paper |
| --- | ---: | ---: | ---: |
| GVF, fresh source-to-trusted run | 120 | 2.40 | 0.048 |
| Azure GPT-6.2 Astra max, selected complete responses | 50 | 50.68 | 1.014 |
| Azure GPT-6.2 Astra max, all retained attempts | 55 of 61 | 57.77 | 1.155 |
| Codex GPT-6.2 Astra ultra, primary single-turn protocol | 49 | 14.90 Enterprise equivalent | 0.298 |

GVF produced 50 trusted paper results. Of 191 physical HTTP attempts in the final run, 120 succeeded, 69 returned HTTP 429 and two ended in read errors without a usage receipt. All 120 provider response IDs matched the successful GVF traces. The initial network-blocked launch made a further 27 connection attempts without provider usage. The known charges comprise 62 GPT-5.6 Sol responses ($1.1993), 47 Grok 4.3 responses ($1.1337) and 11 Kimi K2.6 responses ($0.0642). Two papers had no model request. The total assumes ordinary input pricing for 2,587 Kimi tokens with an unknown cache status, a potential overstatement of at most $0.0021. Both read errors came from Grok. Pricing each lost response as if it used exactly the tokens recorded by its successful retry adds $0.03482, for a scenario total of $2.43205. The provider supplied no counters for the lost responses.

Azure completed 50 primary papers. At the original limit of 400,000 tokens per minute, it completed 49 papers for $55.18979 in known usage across 57 application attempts. The oversized paper, PMID 33500567, returned three 429 responses at that setting. The team temporarily doubled the quota for the same Global Standard deployment, source, model and effort. The later recovery sequence contributed $2.58381 in metered extraction usage and the deployment returned to its original allocation. [Azure capacity history](azure_capacity_verified_probe.json), [sealed paper receipts](azure_receipts.json).

Across all settings, 5 incomplete responses contributed $7.09425 above the $50.67936 for the selected responses. 6 rate-limit errors returned no usage. The largest metered input was 147,990 tokens. Every metered response qualified for short-context pricing. Total extraction usage was 24.1 times the fresh GVF usage and $1.155 per completed Azure extraction. The distinct quota probes added $0.001872 from 6 usage-bearing responses, for $57.775477 including operational diagnostics. Their metering is separate from the publication extraction costs above.

Codex completed 49 primary invocations. They reported 1,479,992 input tokens including 640,000 cache reads, and 198,151 output tokens including 77,320 reasoning tokens. At Standard speed this represents $14.901976 on the Enterprise USD schedule or 372.5494 on the published credit schedule. The 2.13 MB paper exceeded the CLI's single-message limit before a completed turn supplied usage. A separately run four-turn transport diagnostic on that paper used $1.7268128 in Enterprise-equivalent usage (43.17032 credits). The resumed CLI reports cumulative counters, so the diagnostic ledger bills only each turn's incremental tokens. The known Enterprise equivalent across the primary and diagnostic runs together is $16.6287888. [Replication request ledger](replication_cost_calls.csv), [per-paper costs](replication_cost_per_paper.csv), [replication rollup](replication_cost_summary.json).

## Previous 50

| Method and scope | Metered requests | USD at list | USD per roster paper |
| --- | ---: | ---: | ---: |
| GVF final extractor, pricing each model response once | 200 | 3.86 | 0.077 |
| Azure GPT-6.2 Astra max, selected complete responses | 50 | 49.47 | 0.989 |
| Azure GPT-6.2 Astra max, including other attempts | 53 | 51.87 | 1.037 |
| Codex GPT-6.2 Astra ultra | 50 CLI footers | Undetermined | Undetermined |

GVF's final pass used 136 GPT-5.6 Sol requests ($2.41), 49 Grok 4.3 requests ($1.29) and 15 Kimi K2.6 requests ($0.15). The $3.86 prices the exact provider responses used to produce the final output, including their observed cache usage. Most were replayed during development. Only two calls were newly issued for that final change, totaling $0.0365. The subsequent equivalent implementation check replayed all 200. The pre-change selected baseline had 198 responses with reported usage ($3.82) and 73 error traces without usage.

Across the 19 named prior GVF run folders, 391 distinct provider response IDs for these 50 papers carried $7.03 in known list-price usage. This historical subtotal includes responses reused by the final extractor. The historical trace schema also produced 189 logical errors with neither a provider response ID nor billable usage. It could not measure SDK retries individually. Each subtotal answers a different question about the same calls. For 12,319 Kimi input tokens in the final pass the provider omitted the cache partition. Pricing those tokens as ordinary input can overstate that pass by up to $0.010. One Kimi response reported 8,193 reasoning tokens against 8,192 total billed output tokens. The ledger preserves both provider counters and prices the 8,192-token total.

Azure returned 50 selected complete responses, two additional incomplete responses and one overlapping completed response. One incomplete response explicitly recorded zero tokens. The three additional attempts added $2.3981. The selected responses contained 830,726 input tokens, including 802,472 cache writes, and 1,035,893 output tokens, including 898,541 reasoning tokens. The prior Codex logs recorded 1,210,550 combined footer tokens across 50 successful invocations. Their input, cache and output breakdowns and corresponding plan charges are unavailable. [Prior request ledger](prior_cost_calls.csv), [per-paper costs](prior_cost_per_paper.csv), [prior rollup](prior_cost_summary.json).

## Public rates and accounting

The model deployments were Azure Global Standard. These are the East US consumption meters effective on November 30, 2026. “Input” denotes ordinary input excluding explicit reads and writes. Each dollar amount is per million tokens. [Selected Azure Retail Prices API meters, IDs, effective dates and exact queries](cost_rates.json).

| Azure model | Input | Cache read | 30-minute write | Output |
| --- | ---: | ---: | ---: | ---: |
| GPT-6.2 Astra | $8.00 | $0.40 | $10.00 | $40.00 |
| GPT-5.6 Sol | $4.00 | $0.40 | $5.00 | $20.00 |
| Grok 4.3 | $1.25 | $0.20 | — | $2.50 |
| Kimi K2.6 | $0.95 | $0.16 | — | $4.00 |

- Astra and Sol use the input length of each complete API request. Above 272,000 input tokens all input rates double and the output rate increases by 50% for the entire request. The Microsoft table includes optional 12-hour writes. These experiments used the default cache retention. The Sol promotion covered the November 30 benchmark. [Microsoft Astra pricing](https://techcommunity.microsoft.com/blog/azure-ai-foundry-blog/gpt-6-2-astra-and-gpt-6-2-sol-now-generally-available-in-microsoft-foundry/4574122), [Microsoft Sol pricing](https://azure.microsoft.com/en-us/blog/gpt-5-6-now-available-in-microsoft-foundry/), [Astra threshold](https://developers.openai.com/api/docs/models/gpt-6.2-astra), [Sol threshold](https://developers.openai.com/api/docs/models/gpt-5.6-sol).
- Grok doubles all three rates when a request reaches 200,000 input tokens. Its observed billed output includes the reasoning tokens reported outside visible completion tokens. The ledger calculates billed output as total tokens less input tokens where both are supplied. Kimi uses its served thinking-model rates. [Grok pricing rules](https://docs.x.ai/developers/pricing), [Microsoft Kimi rates](https://techcommunity.microsoft.com/blog/azure-ai-foundry-blog/introducing-kimi-k2-6-in-microsoft-foundry/4513125), [Azure meter records](cost_rates.json).
- The installed CLI reported an active ChatGPT sign-in. Subscription invoices, allowance consumption and purchased-credit balances were unavailable. Where token categories exist, a separate Standard-speed Enterprise reference prices ordinary input at $8, cached input at $0.40 and output at $40 per million. Its credit-based equivalent uses 200, 10 and 1,000 credits per million, respectively. The signed-in Codex rate card charges no separate cache write fee or long-context surcharge. These equivalents are alternatives for illustrating scale under known public plans. They cannot establish the account's billed amount. [OpenAI Codex USD rate card](https://help.openai.com/en/articles/20001415-chatgpt-rate-card-enterprise-token-based-pricing), [OpenAI Codex credit rate card](https://help.openai.com/en/articles/11481834-chatgpt-rate-card-business-enterpriseedu-credit-based-pricing).
- Paper acquisition, licensing, the lab's earlier annotation work, human review, local compute and storage, runtime probes and grading fall outside extraction. Only paper-scoped receipts enter the totals. Concurrent account activity enters neither the token sums nor the request counts. Cache hit rates reflect these particular runs. Ad hoc model consultations and fixed subscription costs fall outside the reported totals. New GVF physical-event metering captures the HTTP attempts made by its SDK. Azure retained each application attempt and its final response or error. Its SDK could retry a connection internally; missing responses from any such retries would carry no accessible usage receipt. Errors with no provider usage remain unpriced. Distinguishing a documented zero from missing metering matters for failed attempts.

## Reproduction

The published request CSVs contain opaque SHA-256 receipt and request keys, status, PMID, per-category token counts, active rate class and the derived expense. They contain no manuscript text or extracted patient records. Multiple scopes can refer to the same response. Each summary binds the manifest, rates and ledger by SHA-256. Rebuilding from provider data requires the preserved run receipts in the original workspace. The two audit commands need only the published files and independently check token arithmetic, rates, group totals, paper totals and file hashes.

```sh
python3 docs/evidence/fulltext_cardiac_replication_20261130/meter_costs.py prior
python3 docs/evidence/fulltext_cardiac_replication_20261130/meter_costs.py replication
python3 docs/evidence/fulltext_cardiac_replication_20261130/meter_costs.py prior --audit
python3 docs/evidence/fulltext_cardiac_replication_20261130/meter_costs.py replication --audit
```
