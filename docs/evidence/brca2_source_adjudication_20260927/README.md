# BRCA2 source adjudication repair — 2026-09-27

The new intake in `scripts/build_source_adjudication.py` replaces a default
exclusion with explicit **unresolved** status. Decisions live in `decisions.json`
and require a scoped observation selector, reason, source hash and exact text
anchors or workbook cells. The original female ledger and extraction databases
are unchanged. No population input is read; gnomAD handling is unchanged.

The completed run is `results/brca2_repairs_20260927/adjudication/`. It inventories
all 3,853 observations across 575 unique PMIDs, including all 567 PMIDs previously
excluded by default. The 567 and nine previously retained sets overlap at Han
2006, so their sum is not the unique-paper total. The priority queue contains
91 P/LP variant–paper pairs in 74 papers. Forty-two scoped decisions touch 31
papers, including 22 priority papers. This is **not** a completed source review
of all 74 or all 567 papers: 559 papers still have at least one unresolved row.

## Confirmed corrections

| Source | Finding and disposition |
| --- | --- |
| PMID 35409996, N3124I | Seven female breast cases and six ovarian cases were stored as A7/U6. Retain breast A7; U is missing. The ovarian cases do not establish breast-negative controls. D2723H1 and R2336H1 are also explicit female breast cases. |
| PMID 31782247, R2336L | Two affected sisters and five clinically normal female carriers are explicit. The sixth normal carrier is male IV:10. Correct female family partition is A2/U5; family ascertainment and relatedness remain model requirements. |
| PMID 37664050, I2675V | Combined A6 comprises ovarian5 and TNBC1. Supplement ID673 explicitly identifies the female breast carrier. Retain A1, missing U, and a splice-mechanism flag. |
| PMID 32885271, L3101R/R2336P | Supplement IDs P0020/P3232 explicitly say FEMALE and UNAFFECTED, contradicting raw A1 for each. Candidate source partitions are A0/U1. Three other priority carriers have female breast disease. All five remain unresolved for germline specimen verification because the cached main text is a paywall stub. Candidate partitions cannot enter model counts. |
| PMID 39684352, I2627F/S3018G | Primary S2 workbooks give four distinct I2627F case IDs and one S3018G case ID. Complete S3 has only two BRCA2 truncating controls, neither missense allele. Verified A4/U0 and A1/U0 use 860 female cases/520 female controls; the cohort was genetically referred and matched by age/family history, so it is a separate ascertainment sensitivity. |
| PMID 41349144, V211I | Every double-mutation carrier also has c.7008-2A>T in cis. Excluded from isolated V211I evidence; R2336H remains unresolved because the comparison cohort mixes sex and cancer endpoints. |
| PMID 31742824, S2670L | Supplement says OC(2);FHx(1). Neither raw A2 nor U1 establishes a female breast partition. Both corrected model counts remain missing. |
| PMID 34296289, G2748D/R2659K | Index cases use FFPE tumors; relatives use blood. The paper reports no inherited pathogenic variant in the same family. Matched germline confirmation is required before these patient counts can be admitted. |
| PMID 37239058, N3124I | Three female breast cases are explicitly described in a germline study. Retained unpooled, with compound-genotype and Romanian overlap checks still required. |
| PMID 33278427, I247F/N1098Y/V1214L | Table 3 explicitly reports 9/5/2 cases. Extraction is faithful to the publication; this is not independent genotype validation. These are case-only observations with missing U and cannot directly estimate absolute risk. |
| PMID 37719058, R3052W | Three source-reported carriers are verified, but low-stringency calling and the extreme shared pathogenic-call spectrum remain unresolved. The observation is quarantined pending independent genotype confirmation. |

Clear male index-cohort and ovarian/tumor-only sources are excluded with source
evidence. Male studies containing tested relatives remain unresolved where
female-relative ownership has not been checked. Sex is never inferred solely
from the phrase “breast cancer.”

## Overlap and downstream use

Eight source-backed overlap records distinguish confirmed reuse, shared
recruitment and unresolved participant identity. Yamazawa quotes Momozawa's
S2616F counts, which cannot be added a second time; Yamazawa's own pedigrees are
not thereby proved to be the same people. Dorling 2022 explicitly reuses the
44-study BCAC/BRIDGES framework. Its roster includes MYBRCA with recruitment
windows overlapping the standalone MyBrCa report. Huang's clinical associations
reuse BRIDGES data; functional SGE scores remain a separate kind of evidence.
The 2015–2017 and 2015–2019 Oncosurg reports have nested recruitment frames.
Shanghai–BCAC participant mapping remains unresolved. The ledger does not
pretend that membership alone establishes the number of shared participants.

`included_observations_unpooled.csv` is machine-readable endpoint evidence,
not pooled model input. Read `female_breast_affected`,
`female_breast_unaffected`, `count_status`, `study_design`, `ascertainment`,
`overlap_status` and `pooling_block_reason`. `source_partition_*` may contain a
verified phenotype correction even when germline is unresolved; these fields
are deliberately separate from admitted clinical counts. Raw columns and old
eligibility fields remain for audit only. Case-only missing negatives are not
zero-imputed. Every `pooling_allowed` value is false. A model may analyze a
verified study as its own explicitly selected arm; global pooling is blocked.

Reproduce from the repository root:

```bash
.venv/bin/python scripts/build_source_adjudication.py \
  --observations docs/evidence/brca2_female_breast_20260914/observation_eligibility.csv.gz \
  --decisions docs/evidence/brca2_source_adjudication_20260927/decisions.json \
  --source-index reports/brca2_penetrance_investigation_20260926/coverage/fulltext_index.json \
  --priority-pairs reports/brca2_penetrance_investigation_20260926/coverage/plp_pair_funnel.csv \
  --output results/brca2_repairs_20260927/adjudication
.venv/bin/python -m pytest tests/unit/test_source_adjudication.py -q
```

The script fails on changed source bytes, missing anchors/cells, ambiguous
count overrides and conflicting decisions. Future reviews should append
scoped decisions and retain unresolved states until the relevant evidence
actually closes the gap. No external LLM source adjudication was performed.
