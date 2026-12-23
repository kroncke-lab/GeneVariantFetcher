# Reader-lane table-cohort projection: replay of the Cardiac4 readings (2026-12-20)

**Question.** The Cardiac4 whole-paper run (GPT-6.2 Sol, high effort, 1,387
papers, stage 04 standalone) left `affected` empty on many rows where it had a
carrier count. Is that a code defect, and what does filling it do?

**Answer.** Partly. The reader prompt tells the model that code owns the
case-table projection, and the reader adapter had no such code. Adding it, with
the existing table classifier and four reader-lane refusals, fills 296
reference rows with no over-count; letting a same-disease title certify a
"disease-associated mutations" compendium fills 289 more with one over-count.
The larger part of the gap sits in registry, family and genotype-ascertained
cohorts where a carrier count is not a count of affected people, and reading
those counts as affected adds about as many affected individuals beyond the
reference as it recovers. Re-reading three papers whose supplement text had
been lost finds 289 more reference variants and no affected count.

## Method

No model call. The saved reader replies in
`results/cardiac4_sol62_high_20261218/run_gold4_sol62_high/` were adapted,
loaded, gated (`asymmetric_gnomad`) and scored with
`scripts/run_recall_suite.py --trust-tier trusted`, once per arm, from one copy
of the code (`replay_projection.py`). The projection-off arm reproduces the
frozen stage-04 scores row for row: 6,832 reference rows, 5,626 identity
matches, 1,938 unmatched emissions, 0 rows differing in any count.

Output is in `results/cardiac4_reader_projection_replay_20261220/`.
`comparison.json` here is the scored comparison of the measurement arms
(`compare_arms.py`) and `comparison_all_arms.json` that of the adopted changes
in the order they were added (`compare_all_arms.py`); intervals are 95%
percentile intervals from 4,000 bootstrap resamples of publications, paired
across arms.

## Result

Adopted, in the order added (`comparison_all_arms.json`):

| Arm | Reference rows with exact affected | Reference affected captured | Affected beyond the reference |
| --- | --- | --- | --- |
| Reader as run | 1,870 of 6,658 | 4,230 of 11,930 (35.5%) | 1,108 |
| Code-owned projection | 2,164 (+294) | 4,823 (40.4%, +593) | 1,108 (+0) |
| ...with the three false-high fixes | 2,161 (+291) | 4,797 (40.2%, +567) | 1,078 (-30) |
| ...with the same-disease title rule for compendium captions | 2,449 (+579) | 5,245 (44.0%, +1,015) | 1,079 (-29) |
| ...with three papers re-read from restored supplement text | 2,449 (+579) | 5,245 (44.0%, +1,015) | 1,079 (-29) |

Measured and not adopted (`comparison.json`, on the projection arm without the
false-high fixes):

| Arm | Reference rows with exact affected | Reference affected captured | Affected beyond the reference |
| --- | --- | --- | --- |
| Projection, plus every disease-associated compendium caption | 2,452 (+582) | 5,271 (44.2%, +1,041) | 1,109 (+1) |
| Projection, without the registry refusal | 2,164 (+294) | 4,823 (+593) | 1,208 (+100) |
| Every abstained carrier count read as affected | 3,240 (+1,370) | 7,819 (65.5%, +3,589) | 3,280 (+2,172) |

"Captured" caps each row at the reference count. Identity matches (5,626) and
unmatched emissions (1,938) are the same in every arm but the last, where the
three new readings raise them to 5,915 and 2,341 (see the re-read section). The
paired interval on
the full adopted gain is -20 to +2,493 affected: ten gene-publications change
and three carry nearly all of it.

- **This change** projects 318 reader rows in four gene-papers, all but two
  under the title tier: KCNQ1 and SCN5A 19716085 (2,500 consecutive referrals
  for long QT testing), SCN5A 17697823 and SCN5A 22840528. Of the 296 that match
  a reference row, 294 are exact and 2 are below the reference; none is above.
  Nineteen projected rows have no reference row (31 affected). The whole gain
  comes from two publications, so its paired interval is 0 to 1,773.
- **Compendium captions.** SCN5A 20129283 ("Compendium of Brugada
  syndrome-associated SCN5A mutations", 2,111 referrals) is refused by
  `variant_association_without_case_ascertainment`: an association printed for
  an allele does not diagnose the people in its row. Dropping that refusal
  outright projects 289 reference rows, 288 exact and 1 above. The adopted rule
  is narrower. In the reader lane only, the refusal gives way when the paper's
  title ascertains its cohort for the same disease the caption attaches to the
  variants, and then only the title tier may certify the table
  (`title_outranks_variant_association`). On these 1,387 readings it admits
  that one paper and nothing else (293 rows, 451 carriers); one association
  refusal remains. The deterministic table lane keeps the refusal unchanged.
- **Registry refusal.** Removing "registry" from the reader study-description
  refusal projects six more rows, all in KCNQ1 18713323 and all above the
  reference (100 affected beyond it). The refusal stays.
- **Reading every abstained carrier count as affected** changes 164
  publications. Rows above the reference go from 375 to 690.

`abstained_papers_if_promoted_top40.csv` lists, for the 40 gene-papers with the
most abstained carriers, how many would agree with the reference, how many
would exceed it, the reason code refused, and the reader's own study
description. Across all 187 gene-papers with an abstained row the split is
3,589 agreeing and 2,453 beyond (2,172 on rows where the reference gives an
affected count). No word in the reader's study description separates the two
groups: KCNQ1 19490272 and 26496715 are registry cohorts where every row
agrees; KCNQ1 30758498, 23153844 and 18713323 are registry cohorts where most
rows exceed the reference.

## Figures

![Strategy trade-off](strategy_tradeoff.png)

**Change from the reader as run, by projection rule.** Blue: reference affected
individuals newly captured. Red: affected individuals added beyond the
reference count. Lines: 95% intervals from a paired bootstrap over 1,382
publications. Labels give the point values.

![Abstained papers](abstained_papers_if_promoted.png)

**The 24 gene-papers with the most abstained carriers, if each carrier count
were read as affected.** Blue: individuals that would agree with the reference.
Red: individuals beyond the reference count. Dark blue with a dot: projected by
this change. Light blue: left empty by this change.

## Penetrance comparison, rerun

The three scripts behind the published comparison
(`results/cardiac4_penetrance_handoff_20261220/build_penetrance_handoff.py`,
and `run_stage_b_penetrance_density.py` and `run_stage_c_bayesian_penetrance.py`
under `results/cardiac4_penetrance_e2e_20261220/`) live outside git. They were
corrected in place; the originals are kept with checksums in
`results/cardiac4_penetrance_rerun_20261220/original_scripts_backup/`, and
`penetrance_rerun/fix_penetrance_scripts.py` holds every edit and rebuilds the
corrected scripts from those originals. This rerun is in
`results/cardiac4_penetrance_rerun_20261220/v3/`; the published folders were
regenerated from the same scripts on 2026-12-21 (next section).

Same model, seed and prior strength as published (PyMC NUTS, four chains, seed
42, S = 10); no fit diverged and the largest R-hat is 1.02. Universe and metric
are those of the published dot-plot audit: reference-literature missense
variants aligned to structure, missense-only model, error against the reference
stage of the same run. `penetrance_rerun/compare_penetrance.py` scores the arms;
intervals are 95% from 4,000 bootstrap resamples of variants within gene, and a
change between arms is paired on the variants both hold.

![Penetrance by arm](penetrance_rerun/penetrance_by_arm.png)

**Automated against reference penetrance.** Left: mean absolute error, with 95%
interval. Right: variants more than 20 percentage points from the reference;
blue, automated estimate lower; red, higher; lines, 95% intervals.

1. **Control.** With `PEN_ALLELE_RESOLVER=original` the corrected handoff script
   writes the published stage 00 and stage 04 tables cell for cell (24 tables),
   and the density and Bayesian scripts then give the published stage 04 result
   with no difference in any count or any final penetrance: mean absolute error
   9.92 points, 314 of 2,019 variants more than 20 points off (305 below, 9
   above).
2. **Allele mapping fixed.** Three things were wrong, all in how a variant was
   tied to gnomAD alleles.
   - *Two sides, two lookups.* The published handoff gave the reference the
     most-carried allele for a protein change and gave each automated stage
     whatever variant id its own database held, so the two sides of one variant
     could carry different gnomAD counts (85 of the 2,019; SCN5A S1103Y 6,727
     against 1, KCNQ1 K393N 1,253 against 0). A simple protein change is now
     resolved from its label alone, the same way on both sides, every allele
     that encodes it is summed, and the SCN5A Q1077 numbering proof is applied.
     The rule is `protein_label_alleles` in
     `scripts/enrich_from_variantfeatures.py`, with unit tests.
   - *Crosswalk.* A reference variant the reader has no row for took the gnomAD
     count of one allele from the stage's gnomAD-only pool (6 RYR2 variants, up
     to 17 carriers apart); it now takes the count of the variant itself. A
     reader row is no longer credited to a reference variant by cDNA string when
     both are missense labels at different residues that resolve to different
     alleles: the reader's SCN5A E1780G row had been credited to reference
     E1781G as well as to E1780G.
   - *One allele, two labels.* SCN5A papers number past residue 1077 on either
     isoform, so one allele arrives as A1427S and as A1428S, and the tables held
     two variants with the counts split between them: 2 such pairs in the
     reference (A1427S/A1428S, P2005A/P2006A), 14 or 15 in the reader's tables (among
     them R1192Q/R1193Q, S1102Y/S1103Y and P1089L/P1090L) and 306 in the
     `gvf-run` stage. Labels that resolve to the same alleles are now one
     variant, under the higher-numbered label. The universe is therefore 2,017
     variants.

   No variant now differs in gnomAD count between the reference and any reader
   stage (85 as published). Effect on its own: 9.92 to 9.72 points (-0.21 on the
   2,017 shared variants, interval -0.29 to -0.15), 314 to 303 variants.
3. **Case-table projection.** 8.85 points (-0.87 from the fixed mapping, -0.96
   to -0.79), 255 variants.
4. **Compendium rule and false-high fixes.** 7.79 points (-1.93 from the fixed
   mapping, -2.07 to -1.77), 181 variants (174 below, 7 above); 71.5% of
   variants within 10 points, from 63.9%.
5. **Three papers re-read.** 7.80 points, 182 variants (+0.01 points, interval
   0.01 to 0.01; +1 variant, 0 to 3). The new readings add variants and carrier
   counts and no affected count, so the estimates do not move; the one variant
   that crosses the line is RYR2 D3973E, from 19.7 to 20.1 points below.

The gain is in the two genes the projected papers cover: KCNQ1 9.59 to 7.07
points, SCN5A 11.38 to 7.41; KCNH2 (8.89) and RYR2 (8.15) do not move. The error
shrinks by five points or more for 304 variants and grows by that much for 4
(KCNQ1 R533W, I567T and R231H, SCN5A P1438L: the reference holds unaffected
carriers there that the reader has not supplied, so added affected carriers push
the estimate further up). SCN5A S1074R shows the false-high fixes: 29 affected
carriers as run, none after. For comparison, the patched `gvf-run` stage is at
15.72 points and 668 variants under the same mapping.

Of the 175 variants still more than 20 points below the reference (RYR2 64,
SCN5A 59, KCNH2 35, KCNQ1 17), the reader has no affected carrier for 78 and
fewer than the reference for 72. The largest single source is SCN5A 27566755,
the LQT3 registry paper: it supplies 194 of the 668 reference affected carriers
on the 59 SCN5A variants, on 17 of them, and at least half of the reference
count on 12. The 7 still above are KCNH2 R752P, R752W, R752Q and W563G and KCNQ1
S140G, I235N and T309I; five of them are variants where the reference records
unaffected carriers the reader has not supplied.

## Published penetrance folders regenerated (2026-12-21)

`results/cardiac4_penetrance_handoff_20261220/` and
`results/cardiac4_penetrance_e2e_20261220/` were regenerated in place with the
corrected mapping: handoff tables, densities, 48 Bayesian fits, the papers-only
ablation (32 fits) and all ten figures, for the six published stages. What the
folders held before is kept, with checksums, in
`results/cardiac4_penetrance_rerun_20261220/published_outputs_original_mapping/`;
`REGENERATED_20261221.md` in each folder says how to rerun and how to reproduce
the earlier numbers. The projection, compendium and re-read arms above are not
part of the published folders and stay in `v3/`.

![Published stages before and after](penetrance_rerun/published_before_after.png)

**The five published stages under the original and the corrected allele
mapping.** Left: mean absolute error against the reference stage, with 95%
interval. Right: variants more than 20 percentage points from the reference,
with 95% interval. Open marker, original mapping (2,019 variants); filled,
corrected (2,017). `penetrance_rerun/compare_regenerated.py` makes the figure
and `published_before_after.json`.

Every stage improves a little, because the reference and the stage now carry
the same gnomAD count for the same variant. The change is largest where the two
sides disagreed most: reader plus external layers 10.20 to 9.72 points (-0.49 on
the shared variants, interval -0.58 to -0.42; 336 to 305 variants), patched
`gvf-run` 16.11 to 15.72 (-0.41, -0.46 to -0.36; 691 to 668), reader standalone
9.92 to 9.72 (-0.21, -0.29 to -0.15; 314 to 303). The reader's lead over
`gvf-run` is 6.0 points (6.2 before). The published deficit of the external
layers against the standalone reader mostly goes: missense 9.72 against 9.72
(was 10.20 against 9.92), all classes 11.96 against 11.53 (was 12.84 against
11.97).

The ablation script paired reference and stage variants with its own copy of
the density step's matching; it has the same cDNA guard now, and
`penetrance_rerun/fix_downstream_scripts.py` holds that edit and those to the
two figure builders. The builders typed counts, percentages and ratios into
titles and footers; each is now read from the table row it described. Checks:

- Reading the 2026-12-20 tables, the corrected ablation script reproduces all 56
  published ablation tables with no difference, and the corrected builders
  reproduce 1,056 of the 1,063 text strings in the ten published figures.
- The seven strings that differ did not match their own table: "cuts error
  ~40-48% at every stage" (24 to 48%), four strings with a value off by 0.1,
  "89/91 common polymorphisms sit <0.1 pp from Gold" (86 within 0.1
  point, 89 within 1), and in the ablation deck "3-tier 65% -> 79%" (91% and
  78%). Regenerated, all 91 common variants sit within 1 point of the
  reference; the two that did not were SCN5A A29A and S1103Y, split by the
  mapping.
- The regenerated handoff tables and per-variant results of stages 00, 02 and
  04 equal the `v3/` rerun with no difference. No fit diverged; largest R-hat
  1.01.
- The ablation pairs every reference variant with the same stage row as the
  density step.

## Supplement text restored for three papers

The 2026-12-16 re-acquisition from PMC XML replaced three corpus packets with a
better main text and no supplement. The supplement folders for these papers hold
only a 164-byte Europe PMC error page, so nothing could be folded back from
disk; the text existed only in older run copies, where it had been recovered
from the supplement PDFs.

| Paper | Restored text | Holds |
| --- | --- | --- |
| SCN5A 27566755 | 10,252 characters | Table S1, mutations by coding effect, location and count in 406 LQT3 patients |
| SCN5A 25904541 | 89,941 characters | supplemental methods and the per-variant case and control tables |
| RYR2 28404607 | 25,069 characters | Supplemental Table 1, the RYR2 and CASQ2 variant compendium |

`restore_supplement_blocks.py` appends the old block to the current packet and
stages the result under `results/supplement_block_restore_20261220/candidates/`;
`scripts/build_source_corpus.py --roots <candidates> --gene <GENE> --apply`
adopted the three packets and updated `corpus/INDEX.*` and `MANIFEST.sha256`
(three upgrades, no other entry touched). The packets the reader was sent are
kept, by hash, under `results/supplement_block_restore_20261220/as_read/`, and
the replay scripts fall back to them (`packet_as_read`), so the frozen readings
still replay.

### The three papers, re-read

Three requests with the Cardiac4 settings (`gpt-6.2-sol`, high effort, prompt
v1; `scripts/run_reader_jobs.py`), $1.48 metered, all complete; one reply hit
the 32,000-token cap and was recovered at 96,000 by the runner. Jobs, replies
and ledger are in `results/supplement_block_restore_20261220/reread/`. The
replay substitutes the three new readings for the old
(`REPLAY_REREAD_JOBS`, `REPLAY_REREAD_RUN_DIR` in `replay_projection.py`);
output is the `with_three_rereads` arm.

| Paper | Variants read | Reference rows matched | Emitted with no reference row | Affected assigned |
| --- | --- | --- | --- | --- |
| SCN5A 27566755 | 5 to 51 | 5 to 51 of 51 | 0 to 0 | none |
| SCN5A 25904541 | 52 to 439 | 32 to 43 of 43 | 20 to 395 | none |
| RYR2 28404607 | 7 to 266 | 4 to 236 of 244 | 2 to 30 | none |

Identity matches rise by 289 (5,626 to 5,915) and unmatched emissions by 403
(1,938 to 2,341). No affected count changes, and each of the three is withheld
by a rule that was already in place:

- **SCN5A 27566755.** The reader's carrier count equals the reference on all 51
  rows (406 in total). The reader describes the cohort as a registry of LQT3
  probands and family members, and both the registry and the family-member
  refusals hold: with the registry refusal lifted, the family-member refusal
  still withholds all 51 rows. The reference counts every one of the 406 as
  affected.
- **RYR2 28404607.** Supplemental Table 1 lists the variants found in a clinical
  exome referral cohort, one row per variant with zygosity and no count of
  people. The exome refusal holds. The reference records one affected carrier
  for each.
- **SCN5A 25904541.** Table S1 gives, per variant, counts in 2,111 Brugada
  cases, 2,888 long-QT cases and 8,975 controls. The restored text is
  space-aligned, not a table the classifier can parse, so no row reaches the
  projection. The reference holds 43 of these variants, 28 of them with zero
  carriers; the paper calls its Brugada cases "previously genotyped", and 2,111
  is the size of the compendium already counted under SCN5A 20129283. The 375
  further unmatched emissions are variants the supplement lists and the
  reference does not carry under this paper.

## Limits

- The reference counts the same registry subjects in more than one paper
  (KCNQ1 V254M: 70, 59 and 62 affected in 14678125, 17470695 and 19490272, and
  1 of 118 in 23153844). Agreement with the reference on those papers is
  agreement with that convention.
- Choosing which cohorts to project by their agreement with the reference would
  fit the rule to these four genes. The arms above change rules stated in terms
  of what the paper prints; none selects papers.
- The penetrance intervals resample variants. The gain comes from a handful of
  publications (KCNQ1 and SCN5A 19716085, SCN5A 20129283, 17697823 and
  22840528), so those intervals say how well the difference is measured on
  these four genes, not how large it will be on other papers. The earlier
  estimate that projection would bring the error to about 4 points and the
  large errors to about 45 assumed every abstained carrier count could be read
  as affected.
- Figures, decks or text that quote the 2026-12-20 penetrance numbers (9.92
  points, 314 variants, 2,019 variants) now differ from the published folders.
  The earlier outputs are kept as described above. `compare_penetrance.py`
  takes the published table as an argument; give it the kept copy.
- In the two `gvf-run` stages one variant of 2,017 still differs in gnomAD
  count from the reference (SCN5A V1763L, 1 carrier): the density step pairs
  the reference row with the `gvf-run` row V1762L because both map to the same
  structure position.
- Headline wording in the published decks (figure and panel titles) was left as
  the session that made them wrote it.
- The density script still matches a reference variant to a reader row by cDNA
  string when the labels differ at the same residue (KCNH2 A797T to the
  reader's R797T, RYR2 F4174I to the reader's F4174L). Those are the same
  allele under a mistyped label and are left matched.
- Folding two labels of one allele is done in the variant tables the density
  and Bayesian steps read. The per-stage SQLite copies in the handoff
  (`bpe_sqlite/`) still hold one row per label.
- A tandem residue in SCN5A (S1102 and S1103) is read on the numbering with
  more gnomAD carriers. A paper that means the rarer reading is folded into the
  common one.
- The registered phenotype-count figure was not regenerated; this is a replay
  of one saved run, not a `run_eval.py` arm.
