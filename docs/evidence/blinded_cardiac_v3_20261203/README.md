# Blinded four-gene whole-paper phenotype test

**Decision, December 3, 2026. Hold the full corpus and the production pilot.** Both arms completed all 16 papers. On identical reference alleles, V3 retained fewer exact affected and unaffected counts than frozen V2. No individually classified carrier survived the V3 trusted export on the 18 reviewed alleles. The frozen responses support diagnosing most of that loss offline. [Paired scores](scores.json) · [Raw-to-trusted audit](path_audit.json)

## Counts and people in the trusted export

| Target group | Evaluable allele counts | Frozen V2 exact | V3 exact | Identifiable reference observations (papers) | V3 correctly linked and classified |
|---|---:|---:|---:|---:|---:|
| Affected | 10 | 9 | 8 | 24 (7) | 0/24 |
| Unaffected | 2 | 1 | 0 | 0 (0) | Unmeasured |
| Other, related phenotype | 1 | No field | 0 | 3 (2) | 0/3 |
| Unknown, unresolved status | 5 | No field | 0 | 14 (4) | 0/14 |

Frozen V2 has no individual phenotype records for any group. For affected counts it supplied 10/10 values, with one wrong value (1 for 2). V3 supplied 8/10, both misses being abstentions. For unaffected counts V2 supplied the exact 7 and abstained on the explicit 0. V3 abstained on both. Both versions recovered 15/18 reviewed allele identities. V3 supplied no evaluable other or unknown total under the complete-roster rule. [Count-level ledger](cells.csv) · [Person-level ledger](people.csv) · [Allele matches](identities.csv)

| Gene (4 papers each) | Trusted allele matches, both arms | Affected exact, V2 → V3 | Unaffected exact, V2 → V3 | Reviewed person–allele observations |
|---|---:|---:|---:|---:|
| KCNH2 | 4/4 | 2/3 → 2/3 | 0/1 → 0/1 | 6 |
| KCNQ1 | 2/5 | 2/2 → 2/2 | No evaluable count | 11 |
| RYR2 | 7/7 | 3/3 → 2/3 | 1/1 → 0/1 | 15 |
| SCN5A | 2/2 | 2/2 → 2/2 | No evaluable count | 9 |

The RYR2 result includes the seven clinically negative carriers in PMID 39956048. Their aggregate is verifiable; their identities are unavailable in the packet. The other unaffected reference is KCNH2 PMID 32311972, which explicitly found no carriers among the tested unaffected subjects. [Paper-level results](by_paper.csv)

## Where the evidence was lost

V3 proposed 38 linked individuals on the reviewed alleles. Source-based matching credited 35/41 raw person–allele classifications (22/24 affected, 2/3 other, 11/14 unknown). The raw schema supplies target status and findings; the audit derives the raw group from those fields. The adapter rejected 35 of the 38 proposed records under `unverified_or_duplicate_person`. Three KCNQ1 rs2237895 tissue donors with unresolved LQTS status survived in SQLite. Their rsID-only allele lacked a notation accepted by the trusted exporter. Across all alleles, including those beyond the reference cap, 53 raw records became three in the adapter and zero after export. In RYR2 PMID 40606665 the raw reader also classified two clinically affected relatives as other. [Stage audit](path_audit.json)

* In the SCN5A papers, V3 read three Brugada-positive relatives in PMID 32824506 and six in PMID 30828344. Both trusted affected counts were exact; all nine individual records and their findings were lost at the adapter. This includes the asymptomatic mother whose ajmaline challenge was positive. [SCN5A source review](reference_SCN5A.json)
* V3's raw output contained both exact unaffected answers, 7 and 0. The adapter withheld both. In the RYR2 family, the paper explicitly gives a group count without naming all seven people. In the KCNH2 family the authors explicitly describe a negative subgroup screen. [RYR2 source review](reference_RYR2.json) · [KCNH2 source review](reference_KCNH2.json)
* Both arms exported one affected carrier for KCNH2 p.Arg356Cys in PMID 41816791. The paper describes reversible, drug-induced QT prolongation and uses the term drug-induced LQTS. The locked reference treats it as other for the inherited LQTS endpoint; the literal V3 prompt said “long QT syndrome.” If acquired LQTS were accepted as affected, both arms would gain one exact affected cell (V2 10/11, V3 9/11). The production decision is unchanged. [Endpoint adjudication](reference_KCNH2.json)

V3 removed four unsupported primary counts on reviewed alleles that V2 released, including seven asymptomatic KCNH2 A228V relatives assigned as LQTS-unaffected and five sudden arrhythmic deaths assigned as CPVT-affected. On the 18 reviewed alleles V2 emitted five primary counts on indeterminate cells, V3 one (the drug-induced case above). V2 also emitted three additional CPVT counts on variants beyond the reference's three-allele cap in a cyclic-vomiting study. Those extra rows are excluded from the head-to-head rate. Both versions exported two assay constructs from the KCNH2 screening paper, with no primary counts. The other four papers with no eligible allele returned empty exports in both arms. Across all 32 trusted exports the audit found seven clearly unsupported primary numbers in V2 and none in V3, alongside the shared endpoint-sensitive case. [Review of all trusted primary claims](TRUSTED_PRIMARY_ADJUDICATION.md)

## Readiness and next experiment

All pairs completed. V3 lost one exact affected and one exact unaffected cell relative to V2. Correct trusted person recovery was below the 80% criterion for affected, other and unknown. The panel also fell short of the minimum reference evidence for other (three observations in two papers) and unaffected (no individually identifiable observations). No wrong-person assignments survived; the empty export precludes a person-level precision estimate.

1. Use the saved responses to repair person-to-allele evidence checks for familial prose and table rows. Test the handling of repeated people, multiple variants in one paragraph and another relative's findings. Exercise the explicitly counted negative subgroup separately. Retain qualifying evidence through the trusted export and decide how to represent a source-grounded rsID-only observation.
2. Specify inherited LQTS versus acquired QT prolongation in the requested endpoint. Use the current panel as regression evidence after any change. Freeze a fresh, independently adjudicated holdout with at least five identifiable assessed-negative carriers and five adjacent-only carriers, each class spanning at least two papers. Include an explicit group-only count and an unassessed carrier, and retain negative controls.
3. Require a passing phenotype retest before the 100-paper production pilot (25 per gene). The broader admission, source-stratified, negative-control, repeatability, database-reconciliation and curator checks still apply. The tightened admission screen previously reached 6,031/6,971 reference rows (86.5%) against an 89% target. [Corpus gates](../../../TASKS.md) · Prior 150-paper reconciliation: `tmp/working/gate2_eval_150/gate2_150_report.json`

## Execution and offline replay

All 32 requests completed on the first attempt, and their metered usage valued at the frozen rate card was **$4.429592** (V2 $1.821726, V3 $2.607866). Both arms yielded 28 trusted rows across 16 papers. Each of the eight gene/arm databases passed the second-load idempotency and named-mask checks. The report uses the first responses and the existing phenotype adapter. Scores can be reproduced offline from the saved trusted JSON. [Receipts and export hashes](run_summary.json) · Run ledger: `validation_runs/blinded_cardiac_v3_20261203/ledger.json` · Trusted exports: `validation_runs/blinded_cardiac_v3_20261203/trusted`

```sh
LITELLM_LOCAL_MODEL_COST_MAP=True .venv/bin/python docs/evidence/blinded_cardiac_v3_20261203/score.py validation_runs/blinded_cardiac_v3_20261203
LITELLM_LOCAL_MODEL_COST_MAP=True .venv/bin/python docs/evidence/blinded_cardiac_v3_20261203/audit_path.py validation_runs/blinded_cardiac_v3_20261203
```

## Design and source reference

The unit of comparison is a paper. Four papers each from KCNH2, KCNQ1, RYR2 and SCN5A received both the frozen December 2 V2 prompt and V3. The paper bytes were identical across arms. V3 received the named disease (long QT syndrome, CPVT or Brugada syndrome); V2 received its original input. A hash-ordered schedule alternated which version went first. Both used Azure GPT-6.2 Sol at maximum effort. The protocol and all 32 rendered prompts were frozen before inference. [Protocol](PROTOCOL.md) · [Paper and prompt hashes](manifest.json)

The sampling frame was the four-gene corpus. We excluded 1,276 previously exposed PMIDs and used title strata to enrich for clinical and family reports within the 12–110 KB structured packets. The five papers without an eligible allele stayed in the study. The panel supports a paired comparison on these sources. A population estimate requires separate sampling across corpus source types. [Selection and exclusions](selection_metadata.json)

Source reviewers worked from the exact reader packets without access to either arm's predictions or historical answer keys. They reviewed up to three original target alleles per paper and eight identifiable carriers per allele. A second reviewer independently checked both SCN5A families, the RYR2 CPVT/CRDS family and the KCNQ1 case with an unnamed allele. The four reference files, protocol, manifest and scoring code were locked before predictions were opened. Every reference quote span and person anchor was checked against the packet. The annotations are model-assisted and await independent human adjudication. [Reference lock](reference_lock.json) · [KCNH2](reference_KCNH2.json) · [KCNQ1](reference_KCNQ1.json) · [RYR2](reference_RYR2.json) · [SCN5A](reference_SCN5A.json)

The source reference includes 18 paper–allele combinations from 11 papers. Its 41 person–allele observations include people who appear on more than one allele. For group-level primary counts, an explicitly supported zero is evaluable. An unreported value is left blank. For V3 other and unknown totals, the prespecified scorer requires a trusted roster of distinct classified people matching its exported carrier count. The person-level metric scores a linked individual on the right allele and in the right class. A missing individual is a miss even when the source class is unknown. V2 supports the two primary counts and has no person-level or other/unknown representation.
