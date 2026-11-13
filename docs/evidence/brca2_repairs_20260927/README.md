# BRCA2 extraction and study-design repairs — 2026-09-27

This iteration repairs the software and creates new, source-adjudicated research artifacts in `results/brca2_repairs_20260927/`. Historical extraction databases, female ledgers, fitted estimates and grant figures remain frozen. The September 26 investigation is an input hypothesis; source replay and explicit decisions determine what is recovered.

## Shared extraction repairs

- Excel conversion preserves every worksheet row, locates headers after titles and spacer rows, reconstructs merged header hierarchies, and preserves literal missing-value labels. It fills merged header cells only; it does not fill patient data cells.
- Workbook SHA256, sheet, physical row and count-column locators travel with recovered observations.
- The table parser recognizes supplementary table captions, transcript-prefixed HGVS and a cDNA/protein pair in one cell. Gene and annotation guards still apply.
- Missing source classifications remain null. Assay normalization measurements cannot become unaffected patient counts.
- Source-bound structured table candidates survive the old 2,000-candidate ceiling. Weak regex candidates retain the existing budget; deterministic merging still runs in chunks.
- `scripts/replay_structured_tables.py` exposes each table and explicitly selected count view independently. Training/final, population/all-sample and overlapping consortium views must not be summed.

| Source view | Recovered identities | Carrier observations |
| --- | ---: | --- |
| Dorling S7 all training | 12 | 43 cases / 4 controls |
| Dorling S16 population training | 1,222 | 2,176 cases / 2,417 controls |
| Dorling S16 final | 1,222; 287 count-bearing | 2,031 cases / 2,134 controls; 935 literal NA pairs preserved |
| GEMO S2 GEMO view | 482 | 1,520 probands; sex and endpoint not inferred |
| GEMO S2 GGC view | 482; 461 count-bearing | 3,916 probands; overlapping alternative view |

Twelve GEMO structural/Alu rows, representing 22 probands, remain explicitly unresolved. The Yamazawa supplement is assay data and produces no clinical counts. GCK and LDLR cached assay/annotation controls also produce no clinical counts. Reproduction commands and physical-cell receipts are in [the table-recovery report](../../../results/brca2_repairs_20260927/table_recovery/README.md).

The historical cross-gene audit covers 7,298 extraction artifacts from the explicit grant shard tree. It finds recorded truncation in BRCA2 (15 artifacts), GCK (1) and LDLR (2), with none recorded in HNF1A. These are historical artifact counts, including repeated runs; omitted candidate counts are not unique variant misses or recall measurements. Complete output and input hashes are in `results/brca2_repairs_20260927/cross_gene_audit/`.

## Source decisions

[`../brca2_source_adjudication_20260927/decisions.json`](../brca2_source_adjudication_20260927/decisions.json) is a source-hashed decision ledger, consumed by `scripts/build_source_adjudication.py`. Missing review becomes **unresolved**, rather than excluded by a whitelist. Sex, breast-cancer endpoint, germline evidence, count verification, study design and participant overlap are separate fields. Eligibility does not grant permission to pool.

The source ledger preserves original counts beside corrected or unassessed counts. Ovarian cancer is not an unaffected breast-cancer control, and a case-only series does not establish zero unaffected carriers. Papers with unavailable sex, germline or endpoint partitions stay unresolved. The exported priority queue shows exactly which papers still need review.

All 575 observed PMIDs and 3,853 observation rows are inventoried. Source decisions currently cover 31 papers, including 22 of 74 priority papers; 312 observation rows are endpoint-included, 77 excluded, one quarantined and 3,463 unresolved. Endpoint inclusion alone does not verify counts or grant pooling permission. The unusual PMID 33278427 counts are source-supported case-only observations; PMID 37719058 R3052W remains quarantined for source-quality review.

## Study-design-aware analysis

`utils/study_design_model.py` implements the exact conditional case/control 2×2 likelihood, using the sampled case and control denominators. `scripts/repair_brca2_model.py` consumes the new adjudication ledger and reports per-study associations with explicit row exclusions. It does not label an ascertained case fraction as lifetime penetrance.

Recovered S16 training observations support a separate unadjusted association against the published BRCA2 noncarrier reference (33,006 cases / 36,517 controls). Each variant's comparison totals are its carriers plus these reference noncarriers. Source hashes and reconciliation to the paper's carrier-group totals are required; the analysis is distinct from the paper's adjusted model and is never pooled with overlapping views. BBJ counts inferred from rounded frequencies must be uniquely identifiable under missing-genotype bounds; ambiguous truncating-control counts remain null with bounds.

The analysis checks a DNA-binding-domain indicator and the Huang S3 functional scores/classes, with preprocessing and fitting confined to training folds. These additions did not improve held-out performance in the verified BBJ subset, so no feature expansion is promoted. S8 integrated clinical classifications are not predictors. Known splice-acting alleles are separated by nucleotide identity, and truncating variants are positive controls.

The established gnomAD-unaffected contribution and S=10 are preserved. Absolute-risk conversion requires a compatible baseline with endpoint, sex, time horizon and population evidence; no numerical target is imposed. Unresolved participant overlap blocks pooling.

## Reproduction and validation

Install the optional modeling dependency with `pip install -e '.[modeling]'` in the project virtualenv. Run commands and source SHA256 receipts are retained alongside each new artifact. The cross-gene inventory can be reproduced without API calls:

```sh
.venv/bin/python scripts/audit_extraction_table_loss.py \
  --root results/grant_e2e_20260909/shards \
  --output results/brca2_repairs_20260927/cross_gene_audit
```

The final run summary and verification results are recorded in [VALIDATION.md](VALIDATION.md). No new gold benchmark has been scored, so this iteration makes no changed recall/precision claim. The [canonical count figure](../../figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.png) and [its manifest](../../figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.json) remain prior scored evidence.

## External consultations

Grok 4.7, Gemini 3.1 Pro and Claude Haiku 4.5 completed bounded consultations on synthetic statistics, spreadsheet parsing and validation examples. The economical Haiku call handled generic validation rules. Responses were checked locally; unsafe header filling, contradictory decision-state advice and Python's boolean-as-integer trap were rejected. These consultations did not review real patient data, source counts or project code. Prompts, completion receipts, reported costs and advice dispositions are in [the consultation record](../../../results/brca2_repairs_20260927/consultations/REVIEW_DISPOSITION.md).

An earlier attempt containing project-specific findings was blocked by automatic approval review. The successful calls used a narrower synthetic/public scope; those original prompts were not sent through the approved route.
