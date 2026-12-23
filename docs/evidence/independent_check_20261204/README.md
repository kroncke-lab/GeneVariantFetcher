# Independent check of the December 4 cardiac full-text changes

**Result, December 4, 2026.** The code changes in
[cardiac_fulltext_improvements_20261204](../cardiac_fulltext_improvements_20261204/README.md)
work as described and every number in that report reproduces. Three of its
headline claims are narrower than they read: the new count rules changed two
papers, both in the development panel; on papers never used before, the only
measured gain came from the new prompt, on four papers; and Gate 4 does not
clear its threshold on a fresh sample. One new screen sent a paper with 51
curated rows to acquisition by mistake and is repaired here. Brett then ruled
on the rows that decided Gate 4
([below](#the-ruling-on-patients-and-cell-only-rows)), and a prompt version
carrying that ruling was checked on 40 papers. This check spent $10.40 on two
new runs ($2.20 and $8.20; one stopped request may add up to $0.38);
everything else replays saved responses.

## What reproduces

| Claim | Check | Outcome |
|---|---|---|
| 4,533 unit tests pass | `pytest tests/unit` on the tree as left | 4,533 passed; 4,538 with the five tests added here |
| Offline replay, four suites | reran `offline_replay.py` | every "after" value identical (Gate 2 trusted 1,181 matched, 150 unmatched, 88 missed; carrier error 0.378; Gate 3 97/27/15; December 3 panel 29 of 41 people) |
| Paid scoring | reran `score_paid_verification.py` | `paid_verification.json` and `oos40_by_paper.csv` identical |
| Spend | read each `ledger.json` | $0.64, $5.50 and $4.89, all served by `gpt-6.2-sol`; one truncation retry in the `v1` arm |
| Frozen prompts unchanged | rendered `v1` for every saved request | hash matches on 150 of 150 panel papers, 100 of 100 Gate 3 jobs and the Gate 5 list |
| SCN5A family regression | `verify_family.py` | 46 of 46 |
| 14 single-guard breakages each fail a test | [`mutation_checks.py`](mutation_checks.py) | 13 of 14 as left; the caption refusal of the one-carrier rule had no test. Test added, now [14 of 14](mutation_checks.txt) |

No top-level name in the changed modules is unreferenced, and each helper module
under `benchmarks/codex_paper_eval/` is used by a test or by frozen evidence,
so no code was removed.

## Where the report claims more than was measured

**The new count rules changed two papers.** The rules that fill a count from a
table row fired on 2 of the 290 papers replayed: RYR2 28404607 (261 carrier
counts) and KCNQ1 19841300 (21 carriers, 42 affected, 21 unaffected). Both are
in the 150-paper panel the rules were written on. They fired on none of the
100 Gate 3 papers and none of the 40 unused papers. The 45% fall in carrier
error on the panel is those two papers. Rows where a rule could have applied
(matched row, reader gave no carrier count, reference says one): 256 on the
panel, 12 on Gate 3 full text, 1 on the 40.

**On the 40 unused papers the adapter changes did nothing.** The scoring script
computes three arms; the report prints two. The frozen prompt scores the same
with the old and the new adapter:

| Arm, trusted export | Matched | Unmatched | Missed | Carriers exact | Affected exact | Unaffected exact |
|---|---:|---:|---:|---:|---:|---:|
| Frozen prompt, old adapter | 116 | 30 | 51 | 80 | 72 | 1 |
| Frozen prompt, new adapter | 116 | 30 | 51 | 80 | 72 | 1 |
| `v2_clinical` prompt, new adapter | 116 | 22 | 51 | 81 | 70 | 3 |

**The precision gain is the prompt, on four papers.** Unmatched rows fell from
30 to 22: KCNQ1 19041715 stopped returning six engineered L191 mutants, RYR2
30170228 returned three fewer, SCN5A 24117196 returned nothing (and lost the
one reference row, N406K, an engineered construct the reference records),
and SCN5A 21779290 returned two more. Recall did not move. Affected counts
got worse by two (KCNQ1 14756674, which the report notes).

**Low recall on the 40 is a source problem.** Of the 42 reference rows the raw
reading missed, 40 are not printed in the stored packet (SCN5A 22885917, 22
rows, Table 1 absent; RYR2 25713214, 8 rows, Tables 4 to 6 are captions
only). The reader names the missing table in `source_limitations` in each
case. Two missed rows are in the packet.

**The verified-cell counts in the report come from a different tally.** The
replay holds 233 verified cells: 215 exact in the raw reading, 217 supplied
and 212 exact in the trusted export.

## Gate 4 on papers the prompt was not written from

The report closes Gate 4 at 0.75 unsupported rows per 10 papers. That figure
divides 3 rows by 40 papers, of which 20 are different-gene papers and 7 are
animal papers that the filter removes before reading. The 13 papers actually
re-read are the ones the `v2_clinical` text was written from: it quotes their
failures (`F656A/Y652A`). The pass also needs two settings that are off by
default, `filter_non_clinical=True` and `prompt_version="v2_clinical"`, and
the gate's own criterion, a curator judging every returned row, has not
happened.

[`select_gate4_fresh.py`](select_gate4_fresh.py) drew 20 review and 20
cell-based papers with the first sample's title rules and a new seed, from
jobs the filter admits, excluding every paper already read and every paper
with a reference row ([jobs](gate4_fresh_jobs.jsonl),
[selection](gate4_fresh_selection.json)). Read with `v2_clinical`, then
through the adapter, database and trust gate
([`score_gate4_fresh.py`](score_gate4_fresh.py),
[result](gate4_fresh.json), [every returned row](gate4_fresh_rows.csv)):

| Kind | First sample, frozen prompt | First sample, `v2_clinical` | Fresh papers, `v2_clinical` |
|---|---:|---:|---:|
| Review papers | 7 rows in 6 papers | 0 in 6 | 0 in 19, plus one real case series |
| Cell-based studies | 6 rows in 7 papers | 3 in 7 | 13 in 20 |

The review fix carries over: 17 of 19 review papers returned nothing. One of
the other two, KCNQ1 40368814, is titled a review and reports five of its own
short QT patients (p.Val141Met, 5 carriers, 5 affected), a correct row. The
other, KCNQ1 23786590, is a type 2 diabetes case-control study; its four rsID
rows reach the database with counts and are absent from the trusted export.

Cell-based studies behave as on the first sample: 3 of 20 papers returned
rows (1 of 7 before), 13 rows in all, none with a count. All 13 are variants
found in patients and characterized in cells (KCNH2 30988392, eight PAS-domain
variants; KCNH2 24366185, four nonsense variants; KCNH2 34398210, p.Arg56Gln).
No engineered construct was returned, and the papers on drug binding and
alanine scans returned nothing. This is what the `v2_clinical` text asks for:
it keeps a naturally occurring variant from a functional study with counts
null.

Counted as the report counts them, the fresh sample gives 13 unsupported rows
in 39 papers, 3.3 per 10, against a threshold of 1.0. Counted as rows that
carry a count or name an engineered construct, it gives none. Brett's ruling
the same day settles which reading is the gate (next section).

One of the 40 requests (SCN5A 35595183, a meta-analysis of embryo transfer
media) was still open after 14 minutes and was stopped. The runner will not
resend a request whose outcome it does not know, so 39 papers were read. The
ledger shows $2.20; the stopped request may also have been billed, at most
about $0.38.

## The ruling on patients and cell-only rows

Asked whether a patient variant studied only in cells stays in the database
with no counts, Brett answered: "yes, keep all patients, should probably be at
least 1 carrier rather than 0 (unless it was a hypothetical description or
non-human/patient observation)". It is recorded in
[EXTRACTION_CONTRACT.md](../../EXTRACTION_CONTRACT.md#curation-rulings--december-4-2026)
and applied as two rules: a patient the paper itself reports is at least one
carrier, and a variant the paper only expresses in cells or animals, or only
describes as hypothetical or engineered, keeps its row with no count.

**The reference already works this way for cell-only rows.** On the cell-based
papers of the Gate 3 and unused-40 samples, all 42 reference rows hold zero
carriers. The one cell-based paper whose reference row holds a carrier is RYR2
23684427, where the cells came from a patient the paper describes
([`cell_study_reference_rows.py`](cell_study_reference_rows.py),
[result](cell_study_reference_rows.json)).

**Gate 4 under the ruling.** Rows that should not be there are now rows
credited to other studies and engineered constructs; a patient variant studied
in cells or mice is kept.

| Reading | Papers | Kept patient variants | Engineered constructs | Review rows | Rows with a count |
|---|---:|---:|---:|---:|---:|
| First sample, groups 1 and 2, frozen prompt, current adapter | 40 | 5 | 4 | 0 | 1 (audited, real) |
| First sample, 13 papers re-read with `v2_clinical` | 13 | 3 | 0 | 0 | 0 |
| Second sample, `v2_clinical` | 39 | 13 | 0 | 0 | 1 (real case series) |

Under the frozen prompt the four engineered rows (KCNH2 F656A, S631A and Y652A;
RYR2 S2808A) are 1.0 per 10 papers, at the threshold; review rows are removed
by the adapter in code. Under `v2_clinical` there are none in 52 papers. The
classes were assigned here from each row's quote; the rows are listed in
[the first sample](../reader_gate4_20261204/returned_rows.csv) and
[the second](gate4_fresh_rows.csv).

**Where patients come back with no count.** In the trusted export, matched
rows whose reference holds one or more carriers and whose reading holds none:
17 of 76 on the Gate 3 full-text papers and 3 of 99 on the unused 40. They
are patients named in a sentence with no number beside them
([`patients_without_carriers.py`](patients_without_carriers.py),
[rows](patients_without_carriers.json)).

**A rule in code was simulated and not adopted.** Giving one carrier to every
empty row of a paper the adapter calls clinical would make 16 rows exact on
the 150 papers and 7 on Gate 3. On the unused 40 under the frozen prompt it
adds a carrier to 7 rows the reference holds at zero and to 14 rows with no
reference match, and carrier error there rises from 0.994 to 1.024. Code
cannot tell a patient from a mention, so the rule went to the reader
([`simulate_code_rule.py`](simulate_code_rule.py),
[result](simulated_code_rule.json)).

**Prompt version `v2_clinical_patient`.** It is `v2_clinical` with two
sentences changed: a named patient with no printed number is one carrier,
recorded as a lower bound, and a cell-only variant carries no count unless the
paper itself reports the person. `v2_clinical` is unchanged (a test pins its
text). [`select_patient_carrier_check.py`](select_patient_carrier_check.py)
lists the 40 papers the rule can touch
([jobs](patient_carrier_jobs.jsonl)); all 40 were read for $8.20 and scored by
[`score_patient_carrier_check.py`](score_patient_carrier_check.py)
([result](patient_carrier_check.json),
[every changed row](patient_carrier_rows.csv)). The earlier reading is the
frozen prompt for the 150 and Gate 3 papers, so those rows also carry the
other `v2_clinical` changes; for the unused 40 and the cell studies it is
`v2_clinical`.

| Papers | Patient rows that had no count | Now exact | Now one, reference has more | Exact carrier counts, before to after | Carrier error per reference row |
|---|---:|---:|---:|---:|---:|
| 20 of the 150 (development) | 17 | 13 | 4 | 454 to 468 of 528 | 0.178 to 0.144 |
| 7 Gate 3 full text | 9 | 7 | 2 | 0 to 7 of 13 | 2.00 to 1.31 |
| 8 of the unused 40 | 2 | 1 | 1 | 15 to 16 of 50 | 1.38 to 1.48 |

All 28 patient rows that had no count now carry one, and 21 match the
reference. What it cost:

- **Six rows the reference holds at zero.** KCNH2 29752375 found eight variants
  in 9 of its 292 sudden infant death cases; the reading now gives each one
  carrier (two for R1005W) and the reference holds zero for six of them. This
  is the whole rise in error on the unused 40. The paper supports the reading,
  so under the ruling these reference rows are what changes.
- **Nine more rows with no reference match now carry a count** (2 to 3, 38 to
  43 and 5 to 8 in the three sets), among them the common variant KCNH2 K897T
  with one carrier.
- **A donor patient loses the count in the trust gate.** RYR2 23684427 studies
  cells from one patient; the reader returned one carrier, and the trust gate
  removed it because the paper is labelled cell-based (`study_type_mismatch`).
  Under the frozen prompt, which gives no label, the count is kept. The gate
  rule needs an exception before any labelled prompt is used.
- **Rows the `v2_clinical` text drops.** Six reference rows were not returned
  on the 150: three in RYR2 34546788, where the paper re-describes patients
  from earlier reports and the reference gives each one carrier, and three in
  SCN5A 24815523 that the reference holds at zero. Matched rows on the 20
  papers went from 484 to 479.
- **Cell-study rows are not stable.** Three of the four cell studies returned
  the same rows, none with a count; KCNH2 24366185 returned its four nonsense
  variants in one reading and none in the next.

Not decided here: whether a patient credited to an earlier report counts
again in the paper that cites them. The reference does both: zero on 42
cell-study rows, one each for the three re-described patients of RYR2
34546788. The contract's "this study only" rule says no, and KCNH2 R56Q, which
appears in three of the four cell studies above, shows why: one person would
be counted once per citing paper.

## Two screens that cost curated rows

**Publisher landing pages.** The new screen sends a landing page with no
article headings to acquisition. As written it moved 15 curated papers holding
123 reference rows, including RYR2 29925740, whose 51 reference rows sit in a
folded supplement table (49 are printed there), and KCNQ1 26118593. The
screen now reads a landing page when its folded supplement prints five or more
variant notations (`pipeline/whole_paper_jobs.py`, with a test). Reach of the
job list over the 6,971 curated rows:

| Job list | Jobs | Curated papers | Curated rows |
|---|---:|---:|---:|
| Before the landing-page screen | 4,609 | 1,139 | 6,031 (86.5%) |
| Screen as first written | 4,567 | 1,124 | 5,908 (84.8%) |
| Screen with the supplement exception (now) | 4,570 | 1,126 | 5,961 (85.5%) |
| Also with `filter_non_clinical=True` | 4,432 | 1,117 | 5,951 (85.4%) |

**The non-clinical filter.** It removes 9 curated papers holding 10 reference
rows: SCN5A 26187182 (2 rows), KCNH2 30844837, KCNQ1 11351021 and 20186784,
SCN5A 14716629, 17118339, 17157817, 17490620 and 17556201. It stays off by
default.

## Changed in this check

- `pipeline/whole_paper_jobs.py`: the supplement exception above;
  `tests/unit/test_whole_paper_jobs.py` covers both directions.
- `tests/unit/test_clinical_row_carrier.py`: five cases for the caption
  refusal that no test caught.
- `../cardiac_fulltext_improvements_20261204/offline_replay.py` read its Gate 3
  "before" from score files that the repairs had since regenerated, so a rerun
  reported no change. The baseline as first run is frozen in
  `gate3_as_run.json` beside it and the script reads that.
- 31 changed Python files were not formatted and would have been rewritten by
  the commit hook; `ruff format` applied. Evidence scripts from the earlier
  report are left as written.
- `benchmarks/codex_paper_eval/whole_paper.py`: prompt version
  `v2_clinical_patient`, registered for plain and typed output;
  `tests/unit/test_whole_paper_azure.py` pins the `v2_clinical` text and
  checks that the new version differs only in the two amended sentences.
- `docs/EXTRACTION_CONTRACT.md`: the fourth ruling, outside the prompt block,
  so no saved request changes.
- Removed: unreferenced scratch databases under `tmp/working/` and
  `__pycache__` folders under `docs/evidence/`. No evidence file, saved
  reading or corpus file was removed.

## For Brett to confirm

- `TASKS.md` records a sign-off on Gate 5 at 21 of 21 sent requests. The
  stated criterion was 22 of 22; KCNQ1 32893267 (801,329 tokens) was held
  before sending.
- `docs/EXTRACTION_CONTRACT.md` records three rulings as settled on December
  4 (one carrier per listed clinical row; drug-induced QT prolongation is not
  affected; referral series judged per cohort). They were given in another
  session and could not be checked here.
- Whether a patient credited to an earlier report counts again in the paper
  that cites them. Applied here as no: the row is kept without a count.
- Which prompt runs the corpus. The frozen prompt keeps every row and passes
  Gate 4 at the threshold; `v2_clinical_patient` gives named patients a
  carrier and drops review and engineered rows, and also drops the cited
  patients the reference counts. Either labelled prompt needs the trust-gate
  exception for a donor patient first.
- The reference holds zero carriers for six variants that KCNH2 29752375 found
  in its own cases. Under the ruling they would be one or more.

## Reproduce

```sh
.venv/bin/python docs/evidence/independent_check_20261204/select_gate4_fresh.py
.venv/bin/python docs/evidence/independent_check_20261204/score_gate4_fresh.py
.venv/bin/python docs/evidence/independent_check_20261204/mutation_checks.py
.venv/bin/python docs/evidence/independent_check_20261204/select_patient_carrier_check.py
.venv/bin/python docs/evidence/independent_check_20261204/score_patient_carrier_check.py
```

The two paid runs:

```sh
.venv/bin/python scripts/run_reader_jobs.py \
  docs/evidence/independent_check_20261204/gate4_fresh_jobs.jsonl \
  validation_runs/gate4_fresh_v2clinical_20261204 \
  --ceiling-usd 6 --workers 3 --prompt-version v2_clinical
```

```sh
.venv/bin/python scripts/run_reader_jobs.py \
  docs/evidence/independent_check_20261204/patient_carrier_jobs.jsonl \
  validation_runs/patient_carrier_check_20261204 \
  --ceiling-usd 12 --workers 4 --prompt-version v2_clinical_patient
```
