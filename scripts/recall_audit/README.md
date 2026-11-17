# Recall Audit Scripts

Small tools for inspecting scored recall failures without re-running the full
pipeline. Score-backed scripts default to the `Current local scored artifact`
directory named in `docs/RECALL_STATUS.md`. DB-backed scripts default to a
database only when that doc lists one under a `## Current Canonical Baseline`
heading; otherwise they stop and ask for the path. Override an individual input
with `--db` or `--recall-score`; use `--run-dir` or `GVF_RECALL_RUN_DIR` when
auditing a different self-contained run.

An explicit run directory must contain `dbs/{GENE}.db` and `recall_score/`.

Not every tool here inspects scored failures:

- `source_acquisition_audit.py` and `summarize_acquisition_outcome.py` are the
  gold-free source-QC and acquisition-outcome steps that `gvf-run` runs as
  subprocesses (see `docs/NEW_GENE_RUNBOOK.md`).
- `rank_manual_acquisition.py` ranks papers for manual source acquisition,
  `supplement_fold_gap.py` counts papers whose on-disk supplements are missing
  from FULL_CONTEXT, and `evaluate_repository_fallback.py` is a live
  source-only evaluation on an explicit PMID panel.
- `tier_source_reachability.py` scores a rollout tier on all gold and on gold
  the source could support; `fn_root_cause.py` and
  `gold_source_presence_sweep.py` import it.
- `discovery_gold_coverage.py` measures how much of the mixed-gold inventory
  PubMed discovery finds, `phenotype_failure_panel.py` builds the read-only
  phenotype failure panel from opened locks, and `trace_output_caps.py` and
  `trace_vision_redundancy.py` read locked LLM traces.

## Examples

```bash
.venv/bin/python scripts/recall_audit/paper_disagreement_report.py --run-dir /path/to/scored_run \
  --out /path/to/paper_disagreement_report.csv
.venv/bin/python scripts/recall_audit/source_stratified_metrics.py \
  --metrics-dir /path/to/recall_score --genes RYR2
.venv/bin/python scripts/recall_audit/build_acquisition_worklist.py --gene SCN5A \
  --report /path/to/paper_disagreement_report.csv --out /path/to/acquisition_worklist.csv
```

Claim-verification pilots compare against adjudicated `gold_v2_*` columns when
present and otherwise fall back to the original gold values. Use
`--gold-value-set original` to reproduce the original-gold comparison. The
escalation-queue builder can also consume direct verification records so
high-risk trusted-consensus cases are queued even when debate agrees:

```bash
.venv/bin/python scripts/recall_audit/run_claim_verification_pilot.py \
  --cases-csv /path/to/paper_disagreement_report.csv \
  --run-dir /path/to/scored_run \
  --out-dir /tmp/claim_verify_azure \
  --model azure_ai/gpt-5.4
.venv/bin/python scripts/recall_audit/run_claim_debate_pilot.py \
  --baseline-records /tmp/claim_verify_rescore_v2/claim_verification_records.jsonl \
  --out-dir /tmp/claim_debate_azure
.venv/bin/python scripts/recall_audit/build_claim_debate_escalation_queue.py \
  --debate-records /path/to/claim_debate_records.jsonl \
  --verification-records /path/to/claim_verification_records.jsonl \
  --out-csv /tmp/escalation_queue.csv
.venv/bin/python scripts/recall_audit/run_claim_debate_pilot.py \
  --baseline-records /tmp/claim_verify_rescore_v2/claim_verification_records.jsonl \
  --queue-csv /tmp/escalation_queue.csv \
  --final-adjudicator \
  --out-dir /tmp/final_adjudication_sonnet
.venv/bin/python scripts/recall_audit/run_claim_debate_pilot.py \
  --baseline-records /tmp/claim_verify_rescore_v2/claim_verification_records.jsonl \
  --queue-csv /tmp/escalation_queue.csv \
  --final-arbiter \
  --out-dir /tmp/final_arbiter_opus
```

The provider is `MODEL_PROVIDER` when set; with it unset, the only provider
whose credentials are configured is selected, and Anthropic applies when none
or several are. The measured Azure audit route below is therefore selected by
`MODEL_PROVIDER=azure` or by Azure being the only configured provider; explicit
per-tier model variables still win. GPT-5.6 is used only when the parked final
sniff-test experiment or the default-off count recovery (Step 3.55) is enabled,
and Anthropic exception queues are separately configurable:

- Routine triage: `azure_ai/gpt-5.4` (`azure_ai/gpt-5.4-nano` only if deployed on the same endpoint)
- Table routing: `azure_ai/Kimi-K2.6-1`
- Main extraction: `azure_ai/grok-4.3`
- Internal claim verification / debate: `azure_ai/gpt-5.4`,
  `azure_ai/DeepSeek-V4-Pro`, and `azure_ai/Kimi-K2.6-1`
- Parked final per-paper sniff test (Step 3.8):
  `azure_ai/gpt-5.6-sol` at `xhigh`, default-off since 2026-07-26; re-enable
  together with the companion gate only for a measured experiment
- Optional exception adjudication: `FINAL_ADJUDICATOR_MODELS`, defaulting to
  `anthropic/claude-sonnet-5`
- Optional hard-case escalation: `FINAL_ARBITER_MODEL`, defaulting to
  `anthropic/claude-opus-4-8`

For a targeted single-PMID replay after a prompt/parser change, use the
production path rather than a bespoke script — it is the one that stays in
sync with the pipeline, and it re-uses already-acquired source:

```bash
echo 24973560 > /path/to/pmids.txt
.venv/bin/python scripts/refresh_run_db.py --gene KCNH2 \
  --run-dir /path/to/results/KCNH2/<timestamp> \
  --pmids-file /path/to/pmids.txt --only-forced-pmids --dry-run
```

## `gold_source_presence_sweep.py` — acquisition ceiling, blind to predictions

Classifies every gold row of the mixed-gold inventory against everything on
disk for its paper: the article body, every supplement after conversion
(`.docx`/`.xlsx`/`.doc`/`.pptx`/`.zip` through the production
`FormatConverter`, cached outside `corpus/`), and article PDFs. Classes:
`present_in_body`, `present_in_supplement_only`, `present_in_pdf_only`,
`source_absent`, `text_absent_stub_body`, `text_absent_garbled_body`,
`text_absent_figures_present`, `text_absent_notation_inconclusive`,
`text_absent_substitution`. The first four "absent" classes are the hard
acquisition ceiling a recall denominator may exclude; the two unknown classes
must stay penalized. Reads gold rows and source bytes only; never a
prediction or score.

```bash
.venv/bin/python scripts/recall_audit/gold_source_presence_sweep.py \
  --include-unavailable --cache-dir /path/outside/corpus --out-dir <dir>
```

Latest result and interpretation:
`docs/evidence/gold_source_presence_sweep_20260903.md`.

## `fn_root_cause.py` — where did each scored miss disappear?

For a scored `codex_paper_eval` production run, walks every gold row in
`report.json` `missed_gold` through the stages the run left on disk: the
sweep class (corpus), the run-local text, the LLM request (what the model
saw), the LLM response, the extraction JSON, the DB row with its source
layers, and the scored / linkage lanes of `predictions.json`. The output reads
`primary_score_lane` from `report.json`; reports without that field are labelled
as the legacy trusted projection rather than paper-derived. The leaf
names the owner: `acquisition`, `unknown_notation`, `source_selection`,
`condensing`, `model_missed`, `parser_dropped`, `postprocess_dropped`,
`paper_row_lost_to_linkage_origin`, `projection_dropped`, `matcher`.

```bash
.venv/bin/python scripts/recall_audit/fn_root_cause.py \
  --run-dir benchmarks/codex_paper_eval/runs/<run_id>
```

Writes `diagnostics/fn_root_cause/{summary.md,summary.json,fn_root_cause.tsv}`
inside the run directory. Run it only after the run is locked and scored; it
reads gold via the report.

## `current_protocol_diagnostic.py` — compare current locks by failure mode

Builds a reproducible diagnostic across the current completed cohorts near the
120-attempt scale. It preserves each report's score lane, recomputes end-to-end
carrier MAE, decomposes false negatives and absolute-error units, ranks problem
papers, collects the locked paper-agnostic candidate comparisons, and reports
whether the registered `gold_120b` tier has a matching scored report. With
`--replay-trust-gate`, it copies each active database to a temporary directory
and measures the current trust gate without mutating a lock.

Generate the current evidence bundle after creating both root-cause inputs:

```bash
.venv/bin/python scripts/recall_audit/current_protocol_diagnostic.py \
  --out-dir docs/evidence/current_protocol_diagnostic_20260904 \
  --generated-at 2026-09-04T16:45:00Z \
  --replay-trust-gate
```

The two current identity scores are not an apples-to-apples comparison: Gold
118 uses its legacy trusted projection, while Mixed 120 uses the paper-derived
primary lane. The diagnostic makes that distinction explicit.
