# Recovering catalog results with enforced structured output

The original whole-paper prompts asked the model to emit named JSON fields, including variant identity, quotation, source location and each nullable clinical count. In three catalog papers, a lower-effort response instead invented positional arrays, paper-wide defaults or a shared table location. Dropping invalid rows individually recovered no historical identities in the affected original responses. Most entries in each paper used the same nonconforming convention. [Row-level diagnostic](quarantined_rows.csv)

We made four additional calls with the same sources, models and effort settings as the selected failed requests. The new prompt describes a compact, fixed wire format. Azure Structured Outputs enforces its field types and required keys; a deterministic decoder expands the keys, preserves nulls and validates count-evidence coverage before calling the original validator. Each row must contain an identity quote and locator. Each numeric count requires its own evidence or an explicit shared proof. No human answer or prior failure text entered these calls. This was developed after observing the failure mode. [Schema and decoder](../../../benchmarks/codex_paper_eval/structured_azure.py) · [Source-bound test](typed_fallback.py)

| Paper and packet | Effort | Historical variants recovered | Unmatched | Verified cells exact | Extra USD |
|---|---|---:|---:|---:|---:|
| KCNH2 15840476, full | Low | 83/89 | 5 | 1/1 | $0.67 |
| RYR2 28404607, full | Low | 239/269 | 29 | 1/1 | $1.04 |
| RYR2 28404607, full | Medium | 236/269 | 30 | 1/1 | $0.97 |
| KCNQ1 32893267, compacted | Medium | 242/252 | 28 | 2/2 | $4.43 |

All four produced structurally valid extractions. The last one hit 32,000 output tokens and completed with the registered 96,000-token retry allowance; its price includes both attempts. On the RYR2 catalog the compacted and full prompts were byte-identical. A two-stage replay on all 150 thus uses the actual compacted-medium result on every successful paper and these last two typed responses on its two schema failures. It yields 1,178/1,269 reference identities (92.8%), 86.8% reference precision, 132/139 exact verified carrier cells and 216/233 exact across all verified fields for **$40.63**, including initial failed requests. Uniform Sol max on full papers cost $29.66 and recovered 1,182 reference identities. These four targeted rescues do not measure the effect of always forcing this schema. [Graded receipts and metrics](typed_fallback_metrics.csv) · [Base compacted results](TRIM.md)
