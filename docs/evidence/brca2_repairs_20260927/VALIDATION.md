# BRCA2 repair validation — 2026-09-27

## Scope and artifact boundaries

Shared extraction code is repaired for future conversions/extractions. Existing databases and cached Markdown are not rewritten automatically. New source replay, adjudication and research-model artifacts live in `results/brca2_repairs_20260927/`; each lane records source hashes and reproduction commands. There is no new gold score, clinical-risk release or replacement grant figure.

Three local agents independently handled extraction, source decisions and modeling, followed by cross-review. Grok 4.7, Gemini 3.1 Pro and Claude Haiku 4.5 supplied synthetic implementation advice; their scope and rejected suggestions are documented in the [consultation record](../../../results/brca2_repairs_20260927/consultations/REVIEW_DISPOSITION.md).

## Verification

- Shared extraction focused suite: 260 tests passed, including all-row retention beyond 10,000 rows, merged three-level headers, transcript/cDNA/protein notation, physical-row provenance, structured-candidate overflow, alternative count views, one-column performance, assay normalization rejection and null source classifications.
- Source-decision suite: 25 tests passed, including hash/anchor verification, unmatched and conflicting scopes, unresolved defaults, source-specific overrides and rejection of invalid count values.
- Modeling suite: 44 tests passed, including exact likelihood comparison to SciPy, analytic gradients, no-count and invalid-count cases, allele/sex/endpoint identity gates, source concordance, overlap rejection, train-only feature preprocessing, gnomAD/S=10 equivalence, missing-call bounds and Dorling noncarrier reference construction. Verification flags require actual boolean true; strings and integer flags cannot authorize pooling or calibration.
- Cross-gene audit: three tests passed; 7,298 historical extraction artifacts were inspected with zero read errors.
- Ruff checks pass for all changed implementation/test files; the ten new Python files pass formatting checks. `git diff --check` passes.
- Full offline unit suite: **3,156 passed in 124.02 seconds**. After that suite was collected, final boolean-verification hardening added six modeling regression cases; the current 44-case modeling suite passed separately. Logs: `offline_unit_tests_release.log` and `model_boundary_tests.log` in the run directory. Twenty-five input hash receipts were rechecked with no changes. The [validation manifest](../../../results/brca2_repairs_20260927/validation_manifest.json) records current source/code hashes and verification receipts.

Command for the full offline suite:

```sh
.venv/bin/python -m pytest tests/unit -q
```

The optional `modeling` dependency supplies SciPy; extraction itself does not import the new modeling module. The local modeling run used SciPy 1.18.1. All verification used the project virtualenv.

## Source-grounded recovery and correction

The [table replay](../../../results/brca2_repairs_20260927/table_recovery/README.md) recovered 12 BRCA2 S7 identities (43 affected / 4 unaffected), 1,222 S16 training identities (2,176 / 2,417), and 482 supported GEMO identities (1,520 probands). Final/training and GEMO/GGC views are separate and nonadditive. Literal NA counts remain null. Twelve structural/Alu GEMO rows with 22 probands remain unresolved. Negative controls from GCK, LDLR and the Yamazawa assay supplement produce no clinical counts.

The [source ledger](../brca2_source_adjudication_20260927/README.md) inventories every observed paper and replaces whitelist-based default exclusion with explicit unresolved status. It contains scoped decisions for 31 of 575 observed papers, including 22 of the 74 priority papers. Review coverage is partial. There are 312 endpoint-included, 77 excluded, one quarantined and 3,463 unresolved observation rows; none is automatically authorized for cross-study pooling.

Examples of source adjudication:

| Source | Correction or disposition |
| --- | --- |
| PMID 35409996, N3124I | Seven breast cases and six ovarian cases do not mean seven affected/six unaffected; breast-unaffected is null. |
| PMID 31782247, R2336L | A male family member is removed from the female partition; family ascertainment remains blocked from ordinary case/control fitting. |
| PMID 37664050, I2675V | Six cancers comprise five ovarian and one triple-negative breast case; female breast affected is one, unaffected null, with splice routing. |
| PMID 32885271 | Supplement rows distinguish female unaffected carriers from female breast cases; insufficient germline confirmation remains explicit. |
| PMID 33278427 | I247F, N1098Y and V1214L counts are supported by the paper's table, but case-only evidence does not identify penetrance. |
| PMID 37719058, R3052W | Low-stringency calling and the unusual spectrum warrant quarantine pending source-quality verification. |
| PMID 41349144, V211I | The allele is in cis with a splice variant; the compound observation does not identify its isolated effect. |

## Model findings

The [new model report](../../../results/brca2_repairs_20260927/model/README.md) contains 221 source-verified BBJ missense rows and two separate Russian referral-study sensitivity rows. BBJ uses the source's post-QC female sampling totals, 7,051 cases / 11,241 controls. Rounded-frequency carrier counts must be uniquely identifiable under the source-derived missing-genotype bounds. Of 76 truncating-control rows, 73 meet that requirement and three remain intervals without point estimates. Sixty-nine of the 73 identifiable controls have regularized odds ratios above one; every row, including discordant controls, remains visible.

The recovered S16 training analysis uses each variant's carriers against the published eligible noncarrier group, 33,006 cases / 36,517 controls. It reconciles all 1,222 variants and 2,176 / 2,417 carrier observations to the source table before fitting. These are unadjusted comparisons with a fixed neutral Normal(0, 2) log-odds prior, distinct from the paper's adjusted estimates and from lifetime risk. No overlapping source views are added together.

Whole-residue-held-out validation refits preprocessing and coefficients inside every training fold. Neither DBD nor SGE expansion improves prediction in this BBJ comparison:

| Feature arm | Held-out conditional log likelihood | Difference from neutral association |
| --- | ---: | ---: |
| AlphaMissense | −216.309 | −1.030 |
| AlphaMissense + DBD | −216.609 | −1.330 |
| AlphaMissense + DBD + SGE categories | −219.634 | −4.354 |
| AlphaMissense + DBD + SGE score | −220.812 | −5.533 |

Higher log likelihood is better. Only 41 of the 221 BBJ rows have SGE scores. This limited within-study comparison does not support promoting the feature expansion. SGE categories use an AlphaMissense-informed calibration prior and are not an independent AlphaMissense validation. Integrated clinical classifications are not predictors. G2508S is not forced into a high-risk class.

The old descriptive formula reproduces the historical reference to absolute tolerance 1e−12. GnomAD remains presumed unaffected, S stays 10, and the calibrated-risk API retains the same gnomAD term. It requires explicit endpoint/sex/horizon/population-compatible baseline evidence and verified ascertainment before evaluating absolute risk. The new run exports no lifetime-risk estimates.

## Remaining release gates

Remaining source/count/sex/endpoint adjudications, consortium participant overlap, ambiguous structural identities and missing sampling denominators remain visible in queues. A compatible age-specific risk calibration and external feature validation are still required before a pooled lifetime-risk release. Cross-gene omission metadata identifies affected historical runs, but a new end-to-end database refresh and held-out gold evaluation are needed to quantify changed recall or precision. These limitations are scientific/data requirements, not silently filled defaults.
