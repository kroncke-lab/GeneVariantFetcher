# Gate 5: second generation on 20 panel papers and both large catalogs

**Result, December 4, 2026.** Twenty-one of the 22 frozen Gate 5 requests were
sent a second time to `gpt-6.2-sol` at max reasoning effort with the identical
packet digest and prompt hash (`$3.52` metered against a `$12.00` ceiling). All
21 returned valid answers: 20 on the first attempt and the RYR2 28404607
catalog on the second attempt after truncating at the 32,000-token output cap.
The second large catalog, KCNQ1 32893267, was held before any request was sent
(`held_input_limit`, 801,329 estimated input tokens against the runner's
350,000-token cap and the deployment's 400,000 tokens-per-minute limit).
[Summary JSON](repeat.json) · [Per-paper table](by_paper.csv) ·
[Verified cells](verified_cells.csv) · [Sample manifest](selection.json)

## Gate criteria

| Criterion (proposed in `TASKS.md`) | Target | Measured | Status |
|---|---:|---:|---|
| Valid second readings | 22 / 22 | 21 / 21 sent (21 / 22 total; 1 held at input limit) | 1 oversize catalog held |
| Median per-paper identity overlap | ≥ 0.90 | 1.0000 (pooled 0.9940; min 0.7778) | Meets target |
| Previously exact verified cells unchanged | ≥ 95% | 34 / 34 (100.0%) | Meets target |

All 21 answered requests matched the first reading's `source_sha256`,
`prompt_sha256`, `requested_model` and `reasoning_effort` (`different_request: []`).

## Repeatability across the 21 answered papers

- **Identities:** 20 of 21 papers had identity overlap `1.0000`, including the
  266-variant RYR2 28404607 catalog (266/266 rows paired; 236 of 269 reference
  rows matched in both readings). Across all 21 answered papers, matched
  reference rows were identical: 284 in the first reading and 284 in the second
  (of 320 reference rows).
- **Single non-1.0 overlap (`KCNH2 7889573`, 0.7778):** both readings returned
  8 variants and matched the same 4 of 5 reference rows. Seven paired
  one-to-one; the eighth was the same splice variant written differently
  (`intron III splice-donor G to C substitution` in the first reading versus
  `intron III splice-donor G>C substitution` in the second).
- **Counts on paired variants:** 112 of 113 compared non-null cells were
  identical — carriers 54/54, unaffected 12/12, affected 46/47.
- **Single count difference (`KCNH2 19490267`, `G584S` affected):** both
  readings reported `carriers = 19` (verified exact). For `affected`, the first
  reading abstained (`null`) while the second emitted `6`, quoting
  `"Six of the 19 carriers have had 1 or more syncopal spells"` (the reference
  records 3 affected and 16 unaffected). Because the first reading had not
  supplied `affected`, this cell was not in the 34 verified exact cells.
- **Verified cells:** all 34 human-verified exact cells from the first Sol max
  reading were reproduced unchanged (`34/34`, `100.0%`).

## Run telemetry and oversize catalog

- **Runner state:** `incomplete` (`21 complete`, `1 held_input_limit`),
  `stop_reason: null`, served model `gpt-6.2-sol`.
- **Retries:** 20 of 21 sent papers completed on attempt 1; `RYR2 28404607`
  truncated at the 32,000-token output cap on attempt 1 and completed at the
  96,000-token cap on attempt 2 (`$0.7378`, 388.9 s).
- **Held job (`KCNQ1 32893267`):** 252 reference rows, 801,329 estimated input
  tokens (`$0` spent). Its original reading ran when the Azure deployment was
  provisioned at 4.8 million tokens per minute. Under the current 400,000 TPM
  deployment and 350,000-token single-call cap, this paper belongs to the
  oversize-packet lane rather than the single-call runner.

## Reproduce

Sample verification and repeat comparison make no model call:

```sh
.venv/bin/python docs/evidence/reader_gate5_20261204/select.py
.venv/bin/python docs/evidence/reader_gate5_20261204/compare.py
```

The live run used:

```sh
.venv/bin/python scripts/run_reader_jobs.py \
  docs/evidence/reader_gate5_20261204/jobs.jsonl \
  validation_runs/reader_gate5_20261204 \
  --ceiling-usd 12
```
