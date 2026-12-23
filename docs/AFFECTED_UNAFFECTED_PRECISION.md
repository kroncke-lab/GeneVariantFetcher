# Affected / unaffected value precision (agent briefing)

Last reviewed: 2026-08-25.

Scope: the `gvf-run` extraction harness. The whole-paper reader measured on
2026-12-01 does not run these guards; its affected and unaffected results and
the open curator review are in `docs/RECALL_STATUS.md` and `TASKS.md`.

> **The identity numbers in §2 are from the 2026-08-15 diagnostic rescore over
> the `20260813_gold120_verticalfix` predictions and are superseded.** The
> authoritative lock is `20260824_aha_table_sourcebound_gold118`: 554 TP / 283
> FP / 78 FN, recall 87.658%, raw precision 66.189%, counted-extra 97.880% (12
> counted extras), carrier MAE 0.193. See
> [`RECALL_STATUS.md`](RECALL_STATUS.md). The affected/unaffected guard
> measurements below remain valid for what they measured — a paired guarded /
> unguarded comparison on one fixed prediction set — and that comparison is the
> point of this document. Do not quote its identity row as a current metric.

Current-facing ranking of how to raise **exact-match precision of emitted
affected and unaffected integers** on gold-120. This is not Gate 2
counted-extra identity precision and not carrier MAE.

`TASKS.md` owns what to do next. Dated paper-level tables live in
`benchmarks/codex_paper_eval/runs/20260813_gold120_verticalfix/diagnostics/current_gold_matcher_20260815/`.

If another note says "improve precision" without naming a denominator, ignore
it. Identity precision is [`PRECISION_COST_LEVERS.md`](PRECISION_COST_LEVERS.md).
This file is the phenotype-value denominator.

## 1. The metric

On a matched gold row, when **both** gold and the prediction supply a value for
the field:

```
exact-match precision = exact / supplied
```

MAE is the same pairs. Null vs gold-0 is **not** an error here (gold encodes
"none reported" as 0; the pipeline abstains with NULL). That convention gap is
count-recall, not this precision number.

**Gold never abstains.** All 6971 rows in `*_recall_input.csv` supply
`carriers`, `affected` and `unaffected` — 865 / 1493 / 6126 of them are an
explicit `0`. So `supplied` is decided entirely by the pipeline: every integer
it emits on a matched row enters the denominator, and abstaining on a row costs
this metric nothing.

**That does not make "abstain more" free.** Nulling a bucket that is *more*
accurate than the field average lowers precision. Break-even for a candidate
rule is `destroyed / killed < exact / errors`:

| Field | Current | Break-even destroyed-per-killed |
| --- | --- | ---: |
| affected | 40/51 | 3.64 |
| unaffected | 27/40 | 2.08 |
| carriers | 135/161 | 5.19 |

A rule can therefore raise this number while throwing away correct counts. Such
a rule is rejected below as a **product** regression (count recall), not because
the arithmetic disfavours it. Say which one you mean.

## 2. Where it stands

Free rescore of the locked `20260813_gold120_verticalfix` predictions against
live gold and the current matcher — **no new extraction, no LLM calls**:

```bash
scripts/phenotype_value_precision.py \
  --run-dir benchmarks/codex_paper_eval/runs/20260813_gold120_verticalfix/diagnostics/current_gold_matcher_20260815 \
  --compare --errors-out tmp/working/value_errors.tsv
```

| Field | Unguarded | Guarded (current) |
| --- | --- | --- |
| affected | 51/74 — 68.92%, MAE 0.905 | **40/51 — 78.43%**, MAE 0.549 |
| unaffected | 37/56 — 66.07%, MAE 0.964 | **27/40 — 67.50%**, MAE 0.750 |
| carriers | 135/161 — 83.85%, MAE 0.292 | 135/161 — 83.85%, MAE 0.292 |

Identity on the same rescore: TP 545, FN 88, recall 86.10%, raw precision
40.85%, counted-extra precision 98.55% (8 counted extras). The guard itself
removes one counted extra by nulling the counts that made it counted.
**These identity figures are historical** — they describe the 2026-08-15
diagnostic, not the current lock (see the banner at the top of this file).

Locked parent `report.json` was not rewritten. This is not a new Gate 2 lock.

## 3. What the guard does

[`pipeline/phenotype_count_guard.py`](../pipeline/phenotype_count_guard.py),
always-on, gold-free, no PMID/variant/gene special cases. Wired in
`pipeline/steps.py` (both persist sites) and
`harvesting/figure_variant_reader._parse_response_status`. Not behind
`COUNT_CLASSIFIER_POLICY`.

1. **Family copy.** `affected == carriers >= 2`, `unaffected in {0, None}`, and
   an unsourced `affected` → clear affected and the implied `una=0`. A count is
   sourced, and survives, when a distinct phenotype column, a supported
   claim-verification verdict, a matching source-verified claim, an audited
   patient-row or source-bound closed partition, or a cohort count type
   (`case` / `proband_count` for affected, `control` / `unaffected_control` for
   unaffected) backs it.
2. **Figure copy.** Same pattern on `source_layer=figure` for any N, plus a
   figure `affected` with no carrier total. Vision copies pedigree symbols onto
   affected (16/16/0, 7/7/0, 4/4/0).
3. **Partition does not close.** All three integers emitted,
   `affected + unaffected + uncertain != carriers` (an absent `uncertain`
   counts as 0) and an unsourced `affected` → clear **affected only**. Kills 3,
   destroys 0. The contract already asks the model to run this self-check;
   this enforces it on the emitted integers. Overflow *and* underfill both
   fire unless the extractor populated the `uncertain` slot: without it a short
   partition is indistinguishable from a miscount.
4. **Unsourced zero affected.** `affected == 0` that is unsourced in the same
   sense → clear affected. A counted zero is a positive clinical claim ("this
   family is entirely non-penetrant"), not an abstention. Kills 1, destroys 0.
5. **Leave real splits alone.** `affected != carriers` with a closing partition,
   or a positive sourced `unaffected`, is a counted partition.
6. **Leave one-proband 1/1/0 text/table rows alone.** Often true case reports;
   wiping them moves this metric the wrong way.

Rules 3 and 4 are deliberately **field-scoped to `affected`**. On the lock the
companion `unaffected` is exact on two of the three failing triples, so nulling
the pair destroys counted values the paper really did report. `unaffected = 0`
is likewise never refused by rule 4: it is the ordinary single-proband shape
and is 16/20 exact.

## 4. Rules that look attractive and fail

Measured on the same lock. Do **not** re-land these:

| Candidate | What happened |
| --- | --- |
| Clear every implied `una=0` including n=1 case reports | Lost 30 exact zeros; una only 66.1%→66.7% |
| Clear **all** figure affected/unaffected | Affected **fell** (lost real 2/1/1 splits). After the copy guard the remaining figure affected is 4/6 — the rejection reason is now "it deletes the only correct pedigree splits", not the old 68.4% number |
| Clear figure `unaffected` only | Kills 4, destroys 3. Precision-positive, but strips una off correct `2/1/1` rows |
| Clear n=1 `affected=1` unless the quote has status words | Affected **fell** 68.9%→68.0%, lost 49 exacts. Lock quotes are too short to be a status oracle |
| Null on a functional/`in vitro`/resource `source_location` | Kills 6, destroys 5 — and it cannot work: KCNH2 18675227 "Electrophysiologic characterization" holds both an exact `3/1/2` and an error `2/1/1`. A section heading is not a study-type classifier |
| Null carriers on `source_location == "Abstract"` | Kills 6, destroys 17. Abstracts are majority-correct n=1 case reports |
| `unaffected = carriers - affected` | Permanently forbidden ([`pipeline/count_repair.py`](../pipeline/count_repair.py)) |

Note the shape of the trap: every simple predicate you would reach for
(`pred == 1`, `unaffected == 0`, `layer == figure`) is **majority-correct**.

## 5. The remaining errors

11 affected, 13 unaffected, 26 carriers. Classes, with the general lever:

| Class | Examples | Next general lever |
| --- | --- | --- |
| Status default: gold `affected=0`, predicted always 1 | 18675227 R954C/L955V, 21779290 K897T, 30246897 C566R, 29677589 R190W/R594Q | The `1/1/0` case-report default is indistinguishable by shape from these. Needs a status read, not a wider NULL |
| Identity TP against gold `0/0/0` | 29016797 N588K/S631A, 28739325 D242N, 16301357 L1825P | Gold lists the variant with no patients. Curator question, not a split mistake |
| Figure **split** still wrong | SCN5A 15671429 D1275N 23/2 vs gold 7/15 | Pedigree symbol counting (`pipeline/pedigree_extractor.py`); do not refuse every figure split |
| Symptoms ≠ diagnosis | KCNH2 25819988: one sentence holds symptoms 6, diagnosis 9, carriers 13 | Correct action is keep `carriers=13` and **null the split** — not rewrite it. See §6 |
| Abstract "a patient" vs family N | 22882672 1 vs 8, 22222782 ×3, 23917959 | Source selection, not a location rule |
| Off-by-one / partial pedigree | 24667783, 32866913, 25171853, 19406494 | Better read |

## 6. Ranked work (no one-off aliases)

1. **Do not** add per-paper or per-variant phenotype patches.
2. Keep the guard. The next paid extract inherits all four rules for free.
3. The `pipeline/claim_verifier.py` prerequisite for verify-after-merge work
   (`TASKS.md` §3) is met in code. `_apply_count_identity_guard`, which
   implemented the forbidden `unaffected = carriers - affected`, no longer
   exists, and `_apply_consistency_guards` now clears both `affected` and
   `unaffected` instead of writing `affected = total` with `unaffected = 0`,
   so it can no longer *manufacture* the pattern the copy guard then wipes;
   the carrier total is left in place.
4. Pedigree / figure: count filled vs empty symbols separately; if you cannot,
   emit carriers only (already the prompt; the extractor still sometimes emits
   a fake split). Free check first: open the four error figures and the four
   exact ones and ask whether a deterministic legend separates them.
5. Deterministic `regex_table` column binder — MAE / count-recall, not this
   denominator, but the other half of "get the number right".
6. Paid gold-120 re-extract only after 3–5, and only as a measurement of those
   general rules. It will not make 15671429 correct by itself.

## 7. House constraints

- One checkout, `main`. No per-variant aliases (`ΔKPQ`, hard-coded exon maps,
  "K897T is never affected").
- Do not rewrite locked `20260813_gold120_verticalfix/report.json`.
- Do not enable `COUNT_RECOVERY_ENABLED` or un-park the per-paper final check
  to chase this number.
- Offline tests: `.venv/bin/python -m pytest tests/unit -q`.

## 8. The supply lever (2026-09-07): table-cohort projection

The metric in §1 is conditional on a value being emitted, and on the two
locked `cont120_02/03` candidate runs that condition was the whole problem: the
pipeline supplied an affected value on 221 of the 1,118 positive-gold rows
(18.2% exact recovery) although 477 of the missing values were the carrier
count already sitting on a deterministic table row, in tables whose caption or
count-column header named the disease case series ("No. of patients",
"Compendium of Brugada syndrome-associated SCN5A mutations" / "No. of unrelated
individuals", "... in 406 LQT3 Patients"). Gold treats disease-ascertained
probands as affected (affected == carriers on 1,018 / 1,118 positive rows).

`pipeline/table_cohort_phenotype.py` (commit `e85dcff6`) closes that gap with a
code-owned projection described in `docs/EXTRACTION_CONTRACT.md` and
`docs/ARCHITECTURE.md`. Zero-LLM replay on the two locks
(`scripts/replay_table_cohort_phenotype.py`, evidence in
`docs/evidence/table_cohort_phenotype_20260907/replay_tier1/`):

| Cardiac four | off | on |
| --- | --- | --- |
| affected supplied on positive gold | 221 | 631 |
| affected exact on positive gold | 203 / 1,118 (18.2%) | 567 / 1,118 (50.7%) |
| affected wrong (all supplied) | 44 | 90 |
| affected conditional exactness (all supplied) | 82.3% | 86.3% |
| carriers, unaffected, identity, counted extras | unchanged | unchanged |

The corrected one-to-one row audit supplies 364 new exact and 46 new wrong
values. All 46 disagreements are SCN5A 20129283: 45 match variants with repeated
gold rows, while K1493X has one gold row with count 2 against Table 4's printed
count 1. The pooled table versus per-centre reference granularity explains many
of the repeated-row disagreements, but some reference totals also differ.
Excluding duplicate-reference variants removes 45 wrong and one exact value,
leaving 363 / 364 exact; no new affected
value lands on a gold real-split row. These are curator questions, not reasons
for paper-specific code. The original 366 / 367 row audit counted two unscored
notations; the aggregate recovery table above was already correct. See the
evidence README's pre-push review addendum. The paper-ascertainment tier
(title/abstract sentences) adds 18 rows on the
same locks and stays off; the separate title tier
(`GVF_TABLE_COHORT_TITLE_ASCERTAINMENT`) is on by default since 2026-09-08.
Confirmation on the unopened tranche 04 and the
reviewer dispositions are in the evidence README.
