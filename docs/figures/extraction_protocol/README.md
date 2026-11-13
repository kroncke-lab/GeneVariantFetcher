# GeneVariantFetcher extraction protocol figure

Dated design: **September 26, 2026**. This is an explanatory figure and a proposed
evaluation design, not a protocol change or a report of newly measured results.
[TASKS.md](../../../TASKS.md) remains the active plan;
[RECALL_STATUS.md](../../RECALL_STATUS.md) remains the metrics authority.

## Preferred: matched to the user's reference

This version follows the supplied `workflowimage.png`: six tall rounded cards,
colored caps, an enlarged blue Extract panel, nested table/text routes, one orange
recovery loop and a compact footer. It adapts the existing native pipeline SVG,
preserving precise text and an editable source. The footer now covers prompts,
performance, human adjudication and model replacement. The latest revision
removes stage numbers and trims repeated wording; model names remain in the
stage cards. The workflow applies to a fresh start as well as an ongoing project:
search literature databases and reference lists, deduplicate papers, collect
source material, try alternate sources when needed, and export an evidence
dataset with an audit trail. It assumes neither a pre-existing cache nor a
curated paper list or specific publishing integration.

![Reference-matched extraction workflow](extraction_protocol_reference.png)

- [Preferred PNG](extraction_protocol_reference.png): 3600 × 1875 pixels.
- [Preferred editable SVG](extraction_protocol_reference.svg).
- [Build script](../../../scripts/build_reference_extraction_protocol_figure.py).
- [Claude, Grok and Gemini consultation record](consultations_20260926/README.md).
- [Figure legend](figure_legend.txt).

The PNG, SVG and separate legend were delivered to the grant's OneDrive
`Penetrance-Scale-Up/03_Preliminary_Data/Figures` folder as
`extraction_workflow.png`, `extraction_workflow.svg` and
`extraction_workflow_legend.txt`. All three passed Finder readback and SHA256
comparison; see the [delivery record](onedrive_delivery.json).

The preferred figure now shows the **user-selected planned lineup**:
GPT-6 Luna for volume screening and extraction; GPT-6 Astra and Opus 5.5 as the
highest-capability tier for complex cases, figures and verification. Kimi K2.6
table routing and deterministic parsing remain. Model names express the requested
plan; endpoint availability and exact deployment identifiers are not established
by this artwork. Runtime settings have not been changed by the figure revision.

### Gemini-designed alternative

Gemini 3.1 Pro (High) also produced a complete vector design from the reference
description. This earlier alternative retains the previous model roster and
uses more whitespace and a lighter treatment of
the same six stages. We corrected a text overlap, model-role wording and the
distinction between current operation and planned evaluation before rendering.

- [Gemini alternative PNG](extraction_protocol_gemini.png): 3600 × 2000 pixels.
- [Gemini alternative editable SVG](extraction_protocol_gemini.svg).
- [Unmodified Gemini vector output](consultations_20260926/gemini_original.svg).

## Earlier illustrated revision

The earlier artwork uses an open four-stage diagram, matching outline icons,
Avenir typography, one model legend and two muted return loops.
It keeps 60 visible words, including the stage numbers.

![Illustrated extraction and evaluation workflow](extraction_protocol_styled.png)

- [Illustrated PNG](extraction_protocol_styled.png): 2960 × 1360 pixels.
- [Illustrated editable SVG](extraction_protocol_styled.svg).
- [Illustrated copy](styled_content.json) and
  [build script](../../../scripts/build_styled_extraction_protocol_figure.py).

Grok reviewed the supplied diagram description and compact copy, not the rendered
image or source papers. Its completed `grok-4.7-build-fast` critique recommended
removing stage badges and icon discs, consolidating the model legend, simplifying
the palette and using two restrained return paths. These changes were applied.
We retained readable text and the requested performance concepts rather than
adopting its suggested 8-point legend and approximately 40-word limit. Recovery
wording preserves distinct failure responses instead of implying a universal
serial retry policy. See [Grok's critique](grok_design_review.md).

## Compact reference

The earlier compact image is retained as a reference. Detailed definitions
remain below, outside the artwork. Model labels are the dated starting roster;
the final evaluation/improvement cycle is proposed. Review remains an enabled
workflow rather than a promise that every paper receives human approval.

![Compact extraction and evaluation workflow](extraction_protocol_compact.png)

- [Compact PNG](extraction_protocol_compact.png): 2880 × 1180 pixels.
- [Compact editable SVG](extraction_protocol_compact.svg).
- [Compact copy](compact_content.json) and
  [build script](../../../scripts/build_compact_extraction_protocol_figure.py).

The earlier compact reference was authored locally. Its original Grok request
was blocked by automatic approval review, and Gemini required authentication;
neither returned feedback for that version. The user subsequently authorized
sending the diagram brief to Grok for the illustrated revision. Its first
authorized call timed out; the shorter request completed with model-confirmed
feedback. Consultation records are retained under `tmp/extraction_protocol_v3/`
(ignored local scratch); the completed critique is linked above.

## Expanded reference

- [High-resolution PNG](extraction_protocol.png): 4800 × 3320 pixels.
- [Editable SVG](extraction_protocol.svg): selectable text, suitable for slides or print.
- [Editable copy](content.json): update wording or the dated model roster here.
- [Build script](../../../scripts/build_extraction_protocol_figure.py): deterministic
  SVG and PNG generation with Pillow; no network or model calls.

The artwork uses functional panel labels without an overall title, subtitle or
explanatory footnote. Existing approved grant figures are unchanged.

## Figure legend

[Copy-ready plain text](figure_legend.txt).

**Figure. Generalizable workflow for extracting variant evidence from biomedical literature.**

The proposed workflow connects literature discovery, relevance screening, source acquisition, extraction, evidence checks, and delivery. GPT-6 Luna supports screening and volume extraction; Kimi K2.6 routes tables to deterministic parsing; GPT-6 Astra and Opus 5.5 support complex cases, figures, and verification. Records retain variant identities, carrier counts, phenotype context, and source evidence. Unsupported fields remain null, distinct from observed zeros. The orange dashed loop indicates source recovery and re-extraction. Curators adjudicate flagged evidence and retain approved corrections alongside raw output. Planned evaluation measures precision and recall for variant–paper pairs, count error and coverage, review time, and cost against independently adjudicated reference data. Sources, prompts, and model settings are fixed before testing on unseen papers. The model lineup is configurable and subject to evaluation.

## What the image means operationally

1. **Find and screen.** Search literature databases and reference lists using
   gene names and synonyms. Deduplicate papers and apply scope rules, keyword
   filtering and model-assisted relevance screening.
2. **Assemble evidence.** Collect full text and linked components through
   open access, publisher access and verified repository copies. Missing
   supplements and blocked sources remain explicit work items. Abstract-only
   extraction is possible but must retain its source limitation.
3. **Extract.** Deterministic table extraction can finish without a full-text
   model call. Other sources use table routing, text extraction or figure/pedigree
   reading as needed. The figure does not imply every paper calls every model.
   Risk-triggered model claim QA likewise does not run on every extraction route.
4. **Verify.** Check target-gene identity, this-study ownership, count units,
   phenotype endpoint, source quotes and arithmetic. Families, alleles, screened
   totals, assay replicates and prior publications cannot silently become human
   carriers. Store explicit zeros separately from unknowns. Derived counts require
   the applicable deterministic source audit, not model arithmetic alone.
5. **Review and deliver.** Curators review flagged claims and sampled outputs,
   resolve disagreements and record approved corrections. Export structured
   evidence with an audit trail. Keep raw predictions, source provenance and
   reviewed corrections distinct.

This is a research workflow. The figure does not claim automatic clinical release
or that every downstream consumer consistently enforces trusted projections.
The [extraction contract](../../EXTRACTION_CONTRACT.md#open-blockers-to-the-clinical-grade-claim)
records remaining safeguards and calibration limits.

## Prompt format and model changes

The live prompt separates a reusable **system contract and JSON schema** from a
**user message containing the target gene, PMID/title and source**. A compact
schema serves large catalogues. This readable outline is not a replacement prompt:

```text
SYSTEM
Extract the target gene's evidence from this study.
Retain exact source notation and provenance; distinguish people from other units.
Apply the count and phenotype rules. Unsupported fields are null.
Return only the prescribed JSON schema.

USER
TARGET GENE: {gene_symbol}
PMID: {pmid}
Paper Title: {title}
Full Text (including tables): {full_text}
Extract all target-gene variants under the system rules.
```

Each count needs its meaning, column/quote and source locator. Phenotype and
cohort context must establish which carriers a claim concerns. Extraction may
retain a paper's explicitly stated variant-specific penetrance but never
calculates penetrance. A source packet or table subset cannot be promoted to a
whole-paper total without resolving cohort ownership, relatives and overlap.
The fuller derived-count extension still has an acceptance gate in TASKS.md.

The preferred image's planned roster supersedes the earlier model labels. Exact
deployment identifiers, effort settings and the choice of one or both escalation
models require implementation and evaluation; the graphic does not prescribe
calling both on every difficult case.

For comparison, the **earlier active local Azure configuration** was checked
through an allowlist of resolved `Settings()` model/flag getters, without
exposing credentials. It is retained here as a configuration snapshot, not the
preferred figure's planned lineup:

| Role | Resolved deployment |
| --- | --- |
| Relevance | `azure_ai/gpt-5.6-luna`, effort `xhigh` |
| Table routing | `azure_ai/Kimi-K2.6-1` |
| Primary extraction | `azure_ai/grok-4.3` |
| Vision; risk-triggered claim QA | `azure_ai/gpt-5.6-sol` |

These are local settings, not universal shipped defaults. The primary extraction
list contains **one** model. Code supports next-model fallback for failure or low
yield only when more models are configured; a prior successful result can survive
a later model failure. Claim-QA fallback may use a different prompt with the same
adjudicator. Targeted count recovery and the separate paper-wide final check are
disabled. At that configuration snapshot, Astra was a manual investigation
option, not automatic escalation. The user's subsequent request selects the
planned GPT-6 Luna / GPT-6 Astra / Opus 5.5 lineup above; this figure revision
does not itself deploy that change.

For a model or prompt comparison, change one component at a time. Freeze source
bytes, article manifest, prompt/schema, code, provider deployment, reasoning effort,
token limits, retry policy and enabled stages. Lock predictions before reading
reference values; record successful and failed attempts, latency and known/unknown
usage. A larger model must improve accepted evidence under the same rules to earn
a routine role. This figure initiates no new experiment or paid run.

## Performance definitions

Use the **variant–paper** unit for identity. Current reference data do not uniformly
support the finer variant–cohort–phenotype grain; that is a proposed annotation
extension, not an established evaluation unit.

| Measure | Denominator or rule |
| --- | --- |
| Identity recall | Matched reference variant–paper rows / all eligible reference rows: `TP/(TP+FN)`. |
| Identity precision | Matched extracted rows / all extracted rows in reference-paper scope: `TP/(TP+FP)`. Exhaustive source adjudication is needed to classify apparent extras reliably. |
| Count exact agreement | Equal integers / matched rows where both reference and extraction supply the field. Report carriers, affected and unaffected separately. |
| Conditional count MAE | Mean absolute difference over those same paired integers. |
| Count coverage | Paired integers / all reference rows asserting that field, including identity misses in the denominator. |
| End-to-end count error | For each field, MAE over all reference rows asserting that field; the existing diagnostic scores missing predictions as zero. This evaluation convention never changes stored nulls and is not a clinical interpretation of missingness. |
| Operational burden | Failed papers / attempted papers; source-access gaps, fallback use, latency and total API cost / attempted paper. Retain failed attempts and identify incomplete cost telemetry. |

Also report explicit-zero versus unreported disagreements and count-bearing
identity extras. Do not relabel the repository's mixed-denominator Gate-2
counted-extra score as conventional precision. Pair conditional accuracy with
coverage and end-to-end error so abstention cannot conceal missing evidence.

Paper-derived extraction is primary; ClinVar/PubTator linkage and unknown source
attribution remain separate. Stratify by gene, source availability/type and
reference provenance. Score automated output before human correction separately
from the corrected database; correction of the answer key must be versioned and
applied consistently to both comparison arms.

## Proposed human validation and learning loop

- Two independent curators read source evidence without seeing the model answer
  first; adjudicate disagreements and retain both initial annotations. This is
  a proposed expansion, not a claim about current staffing or completed review.
- Build the reference by reading whole papers and supplements, not only model
  outputs, so missed variants and false relevance exclusions remain detectable.
  Operational audits should include flagged claims and stratified random samples
  of accepted records and rejected papers. Sampling rates require preregistration;
  do not pool enriched difficult cases into an unweighted production estimate.
- Record variant, person/cohort ownership, endpoint/timepoint, count units,
  explicit zero versus unreported, source coordinates and overlap across papers.
  Measure pre-adjudication agreement, correction rate and reviewer minutes per
  paper; record residual uncertainty rather than forcing a consensus count.
- Develop on opened papers, freeze the candidate, then compare with the frozen
  baseline on the same unopened sources. Split by article, including articles
  shared across genes, and prevent known repeated cohorts crossing splits.
  Use paper-clustered uncertainty and the applicable preregistered acceptance
  gates. Failure categories feed general fixes and the next development version.

`gold_120` is development/calibration. `gold_120b` was opened once on September 19,
2026 and must not be reused as an untouched holdout or rerun for this task.
Further evaluation requires an eligible unopened cohort under the active plan.
The lower band is a design summary, not authorization to open a cohort, start a
curation campaign or change promotion thresholds.

## Sources and reproduction

- [Extraction contract](../../EXTRACTION_CONTRACT.md), [live prompts](../../../pipeline/prompts.py),
  [extraction routes](../../../pipeline/extraction.py) and [model settings](../../../config/settings.py).
- [Architecture](../../ARCHITECTURE.md), [new-gene runbook](../../NEW_GENE_RUNBOOK.md),
  [trace/adjudication contract](../../LLM_TRACING.md) and [review integration](../../VARIANT_BROWSER_INTEGRATION.md).
- [Identity precision definitions](../../PRECISION_COST_LEVERS.md),
  [count precision definitions](../../AFFECTED_UNAFFECTED_PRECISION.md),
  [count agreement and proposed human study](../r01_panel_c_count_agreement_notes.md),
  [current status](../../RECALL_STATUS.md) and [active tasks](../../../TASKS.md).
- Prior visual references: [simplified pipeline](../gene_variant_fetcher_pipeline_simplified.svg)
  and [validation scaffold](../r01_evidence_recovery_penetrance_validation_scaffold.svg).

```bash
.venv/bin/python scripts/build_reference_extraction_protocol_figure.py
.venv/bin/python scripts/build_styled_extraction_protocol_figure.py
.venv/bin/python scripts/build_compact_extraction_protocol_figure.py
.venv/bin/python scripts/build_extraction_protocol_figure.py
```

The build checks text widths and panel limits. Final PNG and SVG require visual
inspection after wording or font changes. No recall data, runtime settings,
extraction code, existing figures, or frozen benchmark artifacts were changed.
