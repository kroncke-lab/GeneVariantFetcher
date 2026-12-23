# Replication on 50 additional full-text cardiac papers

We froze 50 local full articles and their pre-existing human references before inference. The roster includes 13 KCNH2, 13 SCN5A, 12 KCNQ1 and 12 RYR2 papers. Every article contains a first-party study observation and at least one located, positive count or clinical-role cell. The readers saw only the publication packet and target gene. No papers or annotations were downloaded. [Protocol](PROTOCOL.md) · [Frozen roster](manifest.json) · [Source lines and count targets](count_evaluable.tsv) · [Human annotation provenance](provenance.tsv).

Azure Astra max recovered 302 of 320 historical rows, almost the same recall as the first 50-paper panel. Its reference precision fell from 90.8% to 85.6%. The revised repo recovered 237 rows. Its largest failure was assigning variants to the wrong gene in a multi-gene table. These results support a curator-reviewed release. The affected table route needs a repair before its gene assignments can be published automatically.

## Variant identification

| Method | Completed | Matched | Missed | Additional predictions | Recall | Precision against human list | Mean paper recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Revised GVF | 50/50 | 237 | 83 | 66 | 74.1% (237/320) | 78.2% (237/303) | 85.9% |
| Azure Astra max | 50/50 | 302 | 18 | 51 | 94.4% (302/320) | 85.6% (302/353) | 90.7% |
| Codex Astra ultra | 49/50 | 290 | 30 | 46 | 90.6% (290/320) | 86.3% (290/336) | 88.7% |

Historical recall counts all 320 rows, including references from a paper when a reader produces no result. Additional predictions can be genuine variants outside the historical human list, alternate names for a known variant, or extraction errors. Mean paper recall gives each of the 50 papers equal weight. [Paper-level results](paper_metrics.csv) · [Paper-cluster bootstrap intervals](metrics.csv) · [Paired differences](paired_differences.csv).

Eight unmatched predictions per method were sampled by a fixed hash and checked against the local sources after scoring. The Azure sample included four aliases of historical variants, two additional current-study target-gene observations and two ambiguous rows. Five of the eight repo rows belonged to another gene or an earlier study. These are source checks on selected disagreements. They do not establish an adjusted precision for the whole cohort. [Sampling protocol](unmatched_audit_protocol.md) · [All 24 audited rows](unmatched_audit_sample.tsv).

## Counts with an independently located source and matching human cell

| Method | Field | Supplied / eligible | Exact / eligible | MAE on supplied values, people |
| --- | --- | ---: | ---: | ---: |
| Revised GVF | carriers | 34/46 | 34/46 | 0.000 |
| Revised GVF | affected | 18/32 | 18/32 | 0.000 |
| Revised GVF | unaffected | 5/9 | 5/9 | 0.000 |
| Azure Astra max | carriers | 43/46 | 43/46 | 0.000 |
| Azure Astra max | affected | 29/32 | 27/32 | 0.103 |
| Azure Astra max | unaffected | 7/9 | 7/9 | 0.000 |
| Codex Astra ultra | carriers | 42/46 | 42/46 | 0.000 |
| Codex Astra ultra | affected | 30/32 | 28/32 | 0.100 |
| Codex Astra ultra | unaffected | 6/9 | 6/9 | 0.000 |

These targets comprise one prespecified variant per paper, with 46 eligible carrier counts, 32 affected counts and nine unaffected counts. Missing identities, blank fields and conflicting numbers earn no credit for completeness or exactness. The mean absolute error uses only returned numbers. [Individual count cells](verified_counts.csv).

## What drove the result

One KCNH2 compendium contributed 63 of the repo’s 83 historical misses. The local article labels its tables “Table 2 Summary of KCNQ1” and “Table 3 Summary of KCNH2”. The repo failed to recognize those gene labels without punctuation after the table number. Its fallback treated N-terminus and C-terminus location values as possible gene labels. It dropped KCNH2 A78P and D774Y and returned KCNQ1 E160K as KCNH2. Those errors reached the trusted output. The repo recovered 26/89 identities on this paper and 211/231 on the other 49. The other large compendium contributed 90 rows, of which the repo recovered 87. Local paper, PMID 15840476 (`corpus/KCNH2/15840476/15840476_FULL_CONTEXT.md`) · [Offline parser replay](gvf_catalogue_audit.json).

The single-turn CLI could not submit one 2.13 MB publication packet. A separately labeled multi-turn run delivered the full ordered text to one isolated conversation, recovered 7/9 historical identities, and found the verified carrier count. In three additional papers the primary matcher did not credit clinically corresponding alternate names, although the CLI returned the correct carrier counts of 7, 6 and 1. The official results above use the original matcher and keep the single-turn failure. [Transport receipts](cli_transport.json) · [Post-score review of all four missing carrier cells](cli_carrier_review.tsv).

None of the 50 PMIDs appeared in the preceding November full-paper evaluation or its development and draft lists. An older, separate benchmark registry covered much of the local corpus. Twenty-one of the new PMIDs appeared on historically opened tranches. Their presence limits a claim of independence from all previous lab development. The metrics CSV includes a sensitivity analysis of the other 29 papers. [Registry membership](prior_registry_overlap.tsv) · [Selection audit](screening.tsv).

## Azure operating conditions

The initial 400,000-token-per-minute allocation served 49 papers. The largest source was still rate-limited after the other requests cleared. A temporary allocation of 800,000 tokens per minute on the same Global Standard deployment admitted the identical request. That response recovered seven of nine historical identities and the located carrier count. All 50 inputs were scored, and the original allocation was restored and verified. [Results at the original quota](azure_at_400k.json) · [Quota receipts and restoration](azure_capacity_verified_probe.json) · [All Azure response receipts](azure_receipts.json).

## Cost and reproducibility

Cost is measured from the existing local paper packet through the delivered extraction, including retained billable retries and intermediate model passes. Service invoices, earlier source acquisition, human review and machine overhead are distinct from this per-paper inference estimate. [Price comparison and scopes](COSTS.md) · [November 30 rates](cost_rates.json).

Run the offline cohort audit with `.venv/bin/python docs/evidence/fulltext_cardiac_replication_20261130/verify.py` from the repo root. Rebuild the aggregate tables with `.venv/bin/python docs/evidence/fulltext_cardiac_replication_20261130/summarize.py validation_runs/fulltext_next50/scores`. An unrelated edit to a preparation command changed the working file fingerprint while extraction was active. The frozen scorer reconstructs the original file by SHA-256. It reproduced the existing GVF and CLI score reports byte-for-byte before we scored Azure. [Frozen scoring entry point](frozen_score.py). The scorer records prediction digests before computing metrics. [Cohort lock](cohort_lock.json) · [Score receipts](score_receipts.json).
