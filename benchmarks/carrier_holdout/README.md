# Cardiac paper holdout

Use the development partition for prompts, rules, examples, error analysis, threshold selection and model comparisons. Reserve this test for a single evaluation after the candidate and comparator are fixed. Never add test identities, article text, outcomes or error examples to guidance, fixtures or model inputs for development. The [active checklist](../../TASKS.md) and [measured results](../../docs/RECALL_STATUS.md) remain authoritative.

**All reserved articles have been read before.** This freeze separates future work from these articles. It cannot establish performance on unseen literature. Existing gold files, old scores and historical review queues contain test material. Hashes reduce accidental disclosure, but anyone with repository access could recover membership. Keep original archives and the private test run with the evaluation custodian. Use newly collected, independently adjudicated papers for fresh validation.

## What was frozen

The sampling unit is a whole publication across all genes. Weight is the sum of carrier observations on active paper–variant rows in the four normalized gold CSVs. Apply `gold_row_excluded` first and honor adjudicated nulls via `authoritative_gold_count`. An individual can appear on several rows or in multiple studies. These weights describe the reference workload and cannot be interpreted as unique patients. The historical gold contains known count-unit concerns. Preserve this version when correcting labels.

| Partition | Papers | Gene–paper pairs | Carrier observations |
| --- | ---: | ---: | ---: |
| All | 1,382 | 1,501 | 18,552 |
| Development | 1,096 | 1,202 | 17,559 |
| Reserved | 286 | 299 | 993 (5.35%) |

Held-out observations comprise 141 KCNH2, 473 KCNQ1, 120 RYR2 and 259 SCN5A. The 553 active rows include 100 papers without positive carrier weight. Keep these for coverage, but never infer confirmed negatives from missing counts. The sample favors smaller papers. The largest explicitly linked cohorts were already exposed. Report publication-level and observation-weighted results separately.

On 27 December 2026 the custodian froze **all** remaining eligible papers from the four-gene archive. Selection used source availability, exposure and cohort links. It did not rank papers by prediction error or choose among scores. Every gene–paper pair needed a frozen full-text input. Papers targeted for December rereading were removed. Other exclusions covered the four registered tiers, the curated registry, opened mixed tranches 01–02 and continuation 01–05, the checked reader panels including the 150 and Gates 3–5, the paper review queue, and examples identified in guidance, code, tests and the local audits. This inventory cannot detect every prior exposure.

Exclusions propagated across PMIDs connected by SCN5A overlap annotations, explicit reference PMIDs in selected curator comments and byte-identical source packets. These checks cannot resolve unrecorded shared cohorts or the same variant in different families. This is a paper holdout. It does not measure generalization to unseen variants.

The versioned [manifest](v1.json) is the frozen assignment. Do not redraw it. Its SHA-256 is pinned in [the membership helper](../../utils/carrier_holdout.py). The verification command checks reference digests, all assignments, carrier weights and annotated SCN5A overlap edges. With the December archive it also verifies the original inventory, all packet bytes, the exact test inputs and disjoint source digests. The earlier archive has a different RYR2 adjudication file. Use the pinned repository references for this version. After a gold revision, reconcile the same assignment under review and preserve both results.

## Development

Run these checks from the repository root. The first command needs only the repository. The second lists development jobs using the mounted corpus and makes no model calls.

```bash
.venv/bin/python benchmarks/carrier_holdout/verify.py
.venv/bin/python scripts/build_reader_jobs.py --output tmp/working/development-jobs
```

The builder skips held-out articles even in acquisition lists. Use `--scope corpus` only for operational inventory. The runner and scorer reject reserved papers in ordinary job lists. The recall suite filters both reference and prediction rows, including extras. Inventory scoring removes held-out jobs before replay. The paper benchmark excludes reserved IDs from new random draws and refuses explicit or archived panels with reserved papers. Leave older mixed tranches intact. Reproduce historical comparisons at their original commit, outside development. Use a fresh output directory. Label these results as development only. Historical full-cohort scores use different denominators.

Direct CSVs, raw databases, standalone legacy harnesses and older scripts are outside these safeguards. For custom analyses use `utils.carrier_holdout.held_out(pmid)` before reading articles, outcomes or error rows. Do not mine old all-paper discrepancy exports or inspect the test roster to select examples. Production discovery and curation should still cover every publication.

## Custodian procedure

Before opening test data, register the protocol commit, model and prompt settings, control projection policy, inference budget, comparator, missing-data rule and endpoints. Keep the four-gene cohorts unchanged. A recommended primary endpoint is exact affected counts over all reference-positive links, counting abstentions and missing links as failures. Report identity, carrier and unaffected agreement, unsupported positive calls, and coverage separately. Report differences against the frozen comparator with paired uncertainty resampled by study cluster. Record the first evaluation and retire this version from further tuning decisions once results are disclosed.

The following offline command prepares **source pointers only** at a new private path. Keep the path, packets, receipts and run directory outside version control. The input is the unpacked reference archive with `manifests/active_jobs.jsonl` and `packets/`. The command never reads saved responses.

```bash
.venv/bin/python benchmarks/carrier_holdout/verify.py --archive "$ARCHIVE" --stage-test "$PRIVATE/test.jsonl"
```

Follow the existing release procedure in [freeze_reader_jobs.py](../../scripts/freeze_reader_jobs.py). Pass `--carrier-holdout` when freezing the manifest and again with [run_reader_jobs.py](../../scripts/run_reader_jobs.py) and [score_reader_jobs.py](../../scripts/score_reader_jobs.py). Use a frozen release, approved spending ceiling, fixed model and the same prompt version. The explicit evaluation requires all reserved jobs with the original packet hashes. Scoring verifies receipts, the release and the reference files. Restrict logs, databases, run metadata and audit files to the custodian. Share only the aggregate and per-gene summaries. No test predictions were generated or rescored to make this split.
