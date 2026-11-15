# Acquisition Expected-Value (EV) prototype

Predict, from a paper's **abstract alone**, whether it is worth acquiring — i.e.
how many phenotyped carriers and distinct genetic variants a full extraction would
likely yield — so the un-downloaded tail can be ranked and manual acquisition
effort spent on the highest-payoff papers first.

This is the dated design and evaluation record for deterministic **v1**. It
established that abstract-level signal ranks true full-paper yield above chance;
`scripts/recall_audit/source_acquisition_audit.py` now consumes the score for
worklist ranking. It is not a second active task list.

## What it does

`predict_yield.py`:

1. Loads the **true full-paper gold counts** (unique variants, carriers) per PMID
   from `gene_variant_fetcher_gold_standard/normalized/<GENE>_recall_input.csv`.
2. Fetches each paper's **abstract + title + metadata** from PubMed (cached under
   `.cache/`, gitignored). No full text, no LLM.
3. Computes deterministic features (regex signals mirroring
   `pipeline/extraction_priority.py`) and a **fixed, unfit** score with three
   exposed pieces:
   - `p_relevant` — probability the paper has phenotyped individuals *with* variant
     identities;
   - `est_carriers`, `est_variants` — volume floors;
   - `ev_score` — the combined ranking value.
4. Evaluates the score against the true counts: Spearman rank correlation and a
   **yield-capture curve** (acquire the top-K% by score → what fraction of all gold
   carriers/variants is captured), vs a random baseline and an oracle ceiling.

Because the score is a fixed formula with no fitting, a win here cannot be
overfitting.

```bash
python scripts/acquisition_ev/predict_yield.py --email you@example.com
# --genes KCNH2,SCN5A to subset;  --refresh to ignore the abstract cache
```

Artifacts: `eval_output/metrics.json` and `eval_output/per_paper_scores.csv`,
written beside the script on each run and not tracked by Git. Exit code is 0
when the score beats the noise thresholds, 2 otherwise.

## Result on the cardiac ion-channel gold standards (n=1502)

(Numbers include the population/GWAS down-weighting described below.)

| Set | Spearman(EV, carriers) | Spearman(EV, variants) | carriers capture@20% | variants capture@20% |
| --- | ---: | ---: | ---: | ---: |
| **Pooled** | **+0.44** | **+0.34** | **0.54** (random 0.20, oracle 0.85) | **0.53** (random 0.20, oracle 0.76) |
| KCNH2 | +0.29 | +0.41 | 0.39 | 0.41 |
| KCNQ1 | +0.39 | +0.22 | 0.53 | 0.54 |
| SCN5A | +0.48 | +0.30 | 0.65 | 0.55 |
| RYR2  | +0.56 | +0.54 | 0.48 | 0.52 |

All correlations are positive and significant (p ≤ 5e-5 per gene, p≈0 pooled).
Acquiring the top 20% of papers by score recovers roughly **half of all carriers
and variants** — a **~2.5–2.7× lift** over random, and it beats a naive
abstract-length baseline (~0.28 capture) by ~2×.

**Verdict: signal, not noise.** Abstract-level ranking is good enough to prioritize
the acquisition tail.

## What carries the signal (and what doesn't)

Raw per-signal Spearman vs true carriers (pooled):

- `carrier_mentions` (people-noun density) **+0.51** — strongest single signal
- `cohort_size` (largest integer next to a people/family noun, or `n=`) **+0.37**
- `original_data` (mutation/genotype/cohort vocabulary) **+0.34**
- `variant_mentions` (c./p./rs notation in the abstract) **−0.16** — *anti-correlated*

The negative `variant_mentions` correlation is the key finding: abstracts that spell
out specific variants tend to be **single-variant case reports / functional
studies** (low carrier count), while high-yield cohort papers say "we screened N
patients" and list the variants only in a **supplement the abstract never shows**.
This confirms the anticipated risk — abstracts under-represent exactly the
supplement-heavy papers that matter most — and it means the useful predictor is
**"large phenotyped cohort" (people/cohort signals), not "counts variants in the
abstract."** The `est_variants = variant_mentions` proxy is therefore weak; treat it
as a floor only.

## Population / GWAS down-weighting (persisted)

The score's main failure mode was **population-frequency / GWAS / association**
papers: huge N, but they report variant frequencies in a background population, not
phenotyped carriers, so they floated to the top on `cohort_size` with ~0 real yield
(e.g. PMID 23465283 — NHLBI Exome Sequencing Project, 0–3 gold carriers). These are
now detected (`POPULATION_STUDY_RE`) and their `ev_score` is multiplied by
`POPULATION_PENALTY` (0.3 — down-weight, don't drop).

The detector keys on the paper's **subject** — "background/general population",
"Exome Sequencing Project / NHLBI", "genome-wide association / GWAS", "genomic
epidemiology / CHARGE", "associated with PR/QRS/QT interval" — and deliberately does
**not** fire on tooling references like `gnomAD` / `MAF` that genuine clinical
cohorts cite for annotation (keying on those over-flagged real high-carrier papers,
e.g. KCNQ1 32893267 with 722 carriers). On cardiac gold it flags 4.0% of papers,
whose mean true carriers is **5.2 vs 12.8** for the rest — it concentrates on
low-yield papers. Applying it removed all three known GWAS papers from the top-10 and
nudged pooled carrier capture up (lift 2.66 → 2.71×).

**The reason persists.** Every flagged paper carries `population_flag=1` and a
human-readable `note` in `per_paper_scores.csv` (and in the `score()` output a
downstream consumer / Variant Browser would surface), e.g. `"likely GWAS/big-
population study (down-weighted x0.3); cues: Exome Sequencing Project, NHLBI,
background population"`. A curator sees *why* a paper was demoted and can override it.

## Known limitations (→ v2 levers)

- **Residual population borderline flags.** A few papers merely citing "genome-wide
  association" get the 0.3× penalty they may not fully deserve (e.g. SCN5A 24613995,
  13 carriers). The persisted `note` makes every such case visible for a curator to
  override, which is why the penalty down-weights rather than drops.
- **No-abstract papers can't be scored.** 116/1502 (7.7%) have no PubMed abstract
  and default to the bottom — but they hold only 1.7% of gold carriers, so the cost
  is small. A title/journal-only fallback would recover them.
- **Relevance (`p_relevant`) is not yet tested against negatives.** The gold set is
  all-positive, so this eval only validates *volume ranking*. Testing whether
  `p_relevant` separates data papers from reviews/irrelevant needs a negative set
  (`benchmarks/curated_extraction_eval/negative_cases/` or filter-dropped papers).
- **`est_carriers`/`est_variants` are ordinal, not calibrated.** To publish real
  expected counts (not just a rank), fit/calibrate them against these gold labels.

## Unshipped research directions

These are historical design options, not scheduled work; `TASKS.md` is the
active checklist.

1. Optional LLM abstract-scorer for a sharper `p_relevant` + count estimate on the
   promising tail (Tier1→Tier2 style two-stage).
2. Run the scorer over the **full PubMed candidate universe** (via `cli/discover.py`),
   not just gold PMIDs, to surface the ranked manual-acquisition list.
3. Surface `p_relevant` / `est_carriers` / `ev_score` per paper in Variant Browser
   (see `docs/VARIANT_BROWSER_INTEGRATION.md`) so the to-acquire list is sortable
   there.
