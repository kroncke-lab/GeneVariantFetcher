# GVF Documentation Map

Last reviewed: 2026-12-01.

Use this page to distinguish current operating instructions from dated evidence.
When two documents disagree, use the authority order below rather than choosing
the newest-looking filename.

## Current authorities

| Question | Authority |
| --- | --- |
| What should be done next? | [`../TASKS.md`](../TASKS.md) |
| What did the whole-paper reader score, and is it ready to run on the corpus? | [Reader evaluation](evidence/fulltext_cardiac_effort_20261201/README.md) and [readiness checks](evidence/fulltext_cardiac_effort_20261201/SCALE_READINESS.md). [Database path result](evidence/reader_db_path_20261204/README.md) (Gate 2) and [person-linkage replay](evidence/phenotype_repair_20261204/README.md). The reader is the candidate for extraction; `gvf-run` is the code default until the gates in `TASKS.md` pass. |
| Which Figure 2 should the grant application use? | [Approved September 27 Figure 2 and application handoff](evidence/grant_figure2_reduced_penetrance_20260927/README.md): canonical OneDrive artwork, insertion caption, four reduced-penetrance examples, recipe and verified delivery; frozen source-count caveat retained. |
| What repairs address the BRCA2 investigation? | [September 27 repair evidence](evidence/brca2_repairs_20260927/README.md): shared table recovery, source decisions and separate case/control associations. Absolute-risk calibration and full source adjudication remain incomplete; historical plots are not recalibrated. |
| Which residue-density analysis is current? | [Five-gene source refresh](evidence/residue_density_refresh_20260914/README.md) for HNF1A, GCK, LDLR and KCNQ1; [BRCA2 female breast-cancer subset](evidence/brca2_female_breast_20260914/README.md) for BRCA2. These are descriptive features; earlier BRCA2 all-sex plots remain historical. |
| How to raise gold-120 identity precision and cut cost in the harness? | [`PRECISION_COST_LEVERS.md`](PRECISION_COST_LEVERS.md) (ranking); paper-level evidence in `benchmarks/codex_paper_eval/runs/20260813_gold120_verticalfix/diagnostics/current_gold_matcher_20260815/` |
| How to raise affected/unaffected *value* precision in the harness? | [`AFFECTED_UNAFFECTED_PRECISION.md`](AFFECTED_UNAFFECTED_PRECISION.md) (exact-match of emitted integers; not Gate 2) |
| What are the current measured metrics and caveats? | [`RECALL_STATUS.md`](RECALL_STATUS.md) |
| How should phenotype-count progress and protocol deltas be plotted? | [`PHENOTYPE_COUNT_FIGURE_POLICY.md`](PHENOTYPE_COUNT_FIGURE_POLICY.md): the stratified automated-versus-reference figure is canonical; the all-row paired difference figure is its companion. Outputs: [`figures/evaluated_phenotype_counts/`](figures/evaluated_phenotype_counts/) and [`figures/gold_difference/`](figures/gold_difference/README.md). |
| How does the current pipeline work? | [`ARCHITECTURE.md`](ARCHITECTURE.md) and [`EXTRACTION_CONTRACT.md`](EXTRACTION_CONTRACT.md) |
| What is the target operating model and its design boundaries? | [`AUTONOMY_ROADMAP.md`](AUTONOMY_ROADMAP.md) — not a task list; executable follow-ups stay in `TASKS.md` |
| How do I install and run it? | [`QUICKSTART.md`](QUICKSTART.md) |
| How do I refresh an existing run? | [`RECALL_REFRESH_RUNBOOK.md`](RECALL_REFRESH_RUNBOOK.md) |
| How do I run a new gene or move to another machine? | [`NEW_GENE_RUNBOOK.md`](NEW_GENE_RUNBOOK.md) and [`END_TO_END_RECALL_RUN.md`](END_TO_END_RECALL_RUN.md) |
| What files and schema are produced? | [`OUTPUT_FORMAT.md`](OUTPUT_FORMAT.md); executable schema in `harvesting/migrate_to_sqlite.py`, plus the origin columns and count log tables that the post-extraction steps add (`pipeline/somatic_germline_qc.py`, `pipeline/count_repair.py`, `pipeline/count_recovery.py`). [`SQLITE_MIGRATION_GUIDE.md`](SQLITE_MIGRATION_GUIDE.md) is the rebuild/replay CLI reference and query cookbook, not a schema authority |
| How does review-gold exchange work? | [`VARIANT_BROWSER_INTEGRATION.md`](VARIANT_BROWSER_INTEGRATION.md) |
| Which evaluation cohorts are active? | [`../benchmarks/evaluation_tiers/README.md`](../benchmarks/evaluation_tiers/README.md) — its `registry.json` is the count authority |
| Which credentials do I need, and what works without them? | [`API_KEYS.md`](API_KEYS.md) |
| How are per-call prompts, responses, and decisions traced? | [`LLM_TRACING.md`](LLM_TRACING.md) |
| What is the stage-manifest JSON contract? | [`manifest-schema.md`](manifest-schema.md) — executable authority is `utils/manifest.py` |
| How do I smoke-test a fresh checkout? | [`TESTING.md`](TESTING.md) — installation, offline checks and separately bounded live validation |
| Which support script does a job? | [`../scripts/README.md`](../scripts/README.md), with [`../scripts/recall_audit/README.md`](../scripts/recall_audit/README.md) and [`../scripts/recall_recovery/README.md`](../scripts/recall_recovery/README.md) for the audit and recovery-layer tools — indexes of entry points, not protocol authorities |

`CLAUDE.md` is the canonical agent handoff. `AGENTS.md` and `CODEX.md` are
pointer files only. The handoff may summarize stable operating constraints, but
it must defer tasks and metrics to the authorities above.

## Append-only history

- [`RECALL_HISTORY.md`](RECALL_HISTORY.md) records benchmark and metric changes.
- [`PROTOCOL_CHANGELOG.md`](PROTOCOL_CHANGELOG.md) records protocol-affecting
  changes.
- [`../CHANGELOG.md`](../CHANGELOG.md) records release-level changes.
- [`TASKS_COMPLETED.md`](TASKS_COMPLETED.md) holds checklist items closed in
  `TASKS.md`, moved unchanged.

Append new entries. Do not rewrite older measurements to make them resemble the
current protocol.

## Dated or historical evidence

The [extraction protocol overview](figures/extraction_protocol/README.md) is a
September 26, 2026 schematic of extraction, recovery, prompts, a dated local model
roster, and a proposed human evaluation cycle. It includes editable SVG and PNG
artwork; it does not replace the current authorities or report new measurements.

`PROTOCOL_COST_EVAL.md`, `RECALL_SOURCE_STRATIFIED.md`,
`SUPPLEMENT_ACQUISITION_PLAN.md`, `REPO_AUDIT_2026-08-12.md`,
`GOLD_CURATION_QUEUE_2026-08-14.md`, files under
`docs/reviews/`, dated files under `docs/evidence/`, and dated benchmark run
directories describe the protocol and data available when they were produced.
Their measurements remain useful, but their commands, model routes, checklists,
and status statements are not the current operating plan unless a current
authority links to them for a specific step. `TASKS.md` and
`PRECISION_COST_LEVERS.md` link the gold curation queue that way, for the
gold-label decisions it lists as still unapplied.

The published dashboard is also historical until `RECALL_STATUS.md` says it was
regenerated from an accepted rescore.

One dated evidence file is an exception worth naming, because it constrains how
the current numbers may be reported rather than only recording a past
measurement:
[`evidence/generalization_consult_20260825.md`](evidence/generalization_consult_20260825.md).
It records the two-model generality audit of the 2026-08-24 lock — the
paper-versus-linkage lane split, the counted-extra naming correction, the
gold-derived alias map in the runtime path, and seven hypotheses that were
falsified on measurement. `RECALL_STATUS.md` and `PRECISION_COST_LEVERS.md` both
carry its conclusions; read it before proposing a precision or MAE change.

## Maintenance rule

Keep one live checklist and one live metrics file. New current-facing Markdown
must link to the relevant authority instead of copying task lists or recall
tables. Label frozen cohorts, dated experiments, and superseded instructions at
the top of their own document.
