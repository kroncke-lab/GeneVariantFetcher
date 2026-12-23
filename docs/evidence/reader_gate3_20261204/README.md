# Gate 3: 100 unselected reference papers across source groups

**Result, December 4, 2026.** One hundred reference papers the whole-paper
reader had never been developed or evaluated on were run through
`scripts/run_reader_jobs.py` on `gpt-6.2-sol` at max reasoning effort and
scored through the adapter, SQLite loader and trust gate (`tg10`). All 100
jobs completed (`$8.88` metered against a `$40.00` ceiling; one transient
retry; zero incomplete). Both proposed Gate 3 criteria were met:

- **`structured_body` recall ≥ 85%:** raw response matched `64/70` (`91.4%`)
  reference rows; the database and trusted export matched `63/70` (`90.0%`).
- **`abstract_only` returns no count without a verbatim quote:** all `17/17`
  counts returned across the 15 abstract-only packets carry verbatim quotes
  present in the packet (`0` counts without a verbatim quote; `0` withheld by
  the quote check).

[Scores JSON](scores.json) · [Per-paper table](by_paper.csv) ·
[Sample manifest](selection.json)

**Note, December 4, 10:05.** `scores.json`, `by_paper.csv` and
`count_disagreements.csv` were regenerated after the adapter repairs that
followed this result, so their database and trusted arms no longer equal the
tables below: full text now reads 97 / 30 / 15 (database) and 97 / 27 / 15
(trusted), against 93 / 31 / 19 and 93 / 28 / 19 as run. The raw-response arm
is unchanged. The tables on this page are the result as run, before any repair
was made on these papers. The later figures are measured on papers the repairs
were developed on; both sets are kept in the
[offline replay](../cardiac_fulltext_improvements_20261204/offline_replay.json).

## Scores by source group

"Error, missing as zero" is MAE over every reference row in the subset, with a
withheld count or missed variant scored as zero. Maximum one-to-one matching
equaled first-fit matching in every subset.

| Group | Arm | Papers | Ref rows | Matched / unmatched / missed | Recall | Precision | Carriers supplied (exact) | Carrier MAE (missing=0) | Affected supplied (exact) | Affected MAE (missing=0) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `full_text` (headline) | Raw response | 70 | 112 | 95 / 35 / 17 | 84.8% | 73.1% | 61 (40) | 1.143 | 48 (30) | 0.920 |
| `full_text` (headline) | Database, all rows | 70 | 112 | 93 / 31 / 19 | 83.0% | 75.0% | 60 (39) | 1.188 | 47 (29) | 0.964 |
| `full_text` (headline) | Trusted export | 70 | 112 | 93 / 28 / 19 | 83.0% | 76.9% | 60 (39) | 1.188 | 47 (29) | 0.964 |
| `full_text` (not in earlier scored run) | Raw response | 20 | 32 | 27 / 6 / 5 | 84.4% | 81.8% | 23 (17) | 0.875 | 16 (10) | 1.031 |
| `full_text` (not in earlier scored run) | Trusted export | 20 | 32 | 26 / 5 / 6 | 81.2% | 83.9% | 22 (16) | 1.031 | 15 (9) | 1.188 |
| `structured_body` | Raw response | 40 | 70 | 64 / 21 / 6 | 91.4% | 75.3% | 38 (26) | 1.143 | 29 (18) | 0.971 |
| `structured_body` | Trusted export | 40 | 70 | 63 / 17 / 7 | 90.0% | 78.8% | 38 (26) | 1.143 | 29 (18) | 0.971 |
| `unstructured` | Raw response | 30 | 42 | 31 / 14 / 11 | 73.8% | 68.9% | 23 (14) | 1.143 | 19 (12) | 0.833 |
| `unstructured` | Trusted export | 30 | 42 | 30 / 11 / 12 | 71.4% | 73.2% | 22 (13) | 1.262 | 18 (11) | 0.952 |
| `access_or_short_page` | Raw response | 15 | 35 | 29 / 1 / 6 | 82.9% | 96.7% | 6 (2) | 6.057 | 4 (3) | 0.714 |
| `access_or_short_page` | Trusted export | 15 | 35 | 29 / 1 / 6 | 82.9% | 96.7% | 6 (2) | 6.057 | 4 (3) | 0.714 |
| `abstract_only` | Raw response | 15 | 27 | 14 / 0 / 13 | 51.9% | 100.0% | 8 (5) | 1.370 | 8 (3) | 1.000 |
| `abstract_only` | Trusted export | 15 | 27 | 14 / 0 / 13 | 51.9% | 100.0% | 8 (5) | 1.370 | 8 (3) | 1.000 |

### Full-text breakdown by gene (trusted export)

| Gene | Papers | Ref rows | Matched / unmatched / missed | Recall | Precision | Carriers supplied (exact) | Affected supplied (exact) |
|---|---:|---:|---:|---:|---:|---:|---:|
| KCNH2 | 6 | 12 | 12 / 0 / 0 | 100.0% | 100.0% | 5 (2) | 4 (2) |
| KCNQ1 | 10 | 11 | 11 / 0 / 0 | 100.0% | 100.0% | 7 (6) | 9 (4) |
| RYR2 | 10 | 14 | 8 / 1 / 6 | 57.1% | 88.9% | 8 (8) | 6 (6) |
| SCN5A | 44 | 75 | 62 / 27 / 13 | 82.7% | 69.7% | 40 (23) | 28 (17) |

## Database and trust-gate checks

- All four gene databases passed idempotency (`second_load_inserts_nothing: true`)
  and trust-rule attribution (`every_masked_count_names_its_rule: true`, no
  trust-gate count masks triggered on these 100 papers).
- From `database_all_rows` to `trusted_export`, zero matched reference rows
  were lost (`93 -> 93` in `full_text`, `29 -> 29` in `access_or_short_page`,
  `14 -> 14` in `abstract_only`), while unmatched emissions in `full_text` fell
  from 31 to 28 (precision `75.0% -> 76.9%`).
- Across `full_text`, `unaffected` counts supplied dropped from `16 (9 exact)`
  raw to `10 (3 exact)` in the database while `mae_missing_as_zero` stayed
  identical (`0.5804`). All six dropped values were `unaffected = 0` entries
  (five `unaffected_control` zeros in SCN5A 25757662 and one prose zero in
  SCN5A 18156160).

## Diagnostic breakdown of misses and adapter findings

### 1. Real adapter defect exposed on unseen papers: `ΔKPQ` dropped (`-2` matched rows)

The only two reference rows present in `raw_response` and lost before SQLite
(`structured_body` `64 -> 63`; `unstructured` `31 -> 30`) are both the classic
SCN5A LQT3 deletion `ΔKPQ` (`P.K1505_Q1507DEL`), in **SCN5A 8917568** and
**SCN5A 11333173**. The reader returned `ΔKPQ` (matching gold in raw scoring),
but `adapt_whole_paper_result` left `protein_notation`, `cdna_notation` and
`legacy_notation` all `None` (retaining only `source_notation`), so the SQLite
loader dropped the rows. Fixing position-free named deletions (`ΔKPQ`) in the
adapter/legacy-notation path is a `$0` follow-up before Gate 7.

### 2. All six raw misses in `structured_body` are reference or matcher artifacts, not reader omissions

- **RYR2 17556193 (2 missed):** the reference CSV contains duplicate rows for
  both variants (`R2267H`, `S4565R` listed twice each); the reader extracted both
  distinct variants (`p.Arg2267His`, `p.Ser4565Arg`).
- **RYR2 32884764 (1 missed):** the reference entry is the non-variant
  placeholder `VUS`; the reader returned `[]`.
- **RYR2 29668588 (1 missed):** the paper's own title states `c.7580T>G`, which
  the reader extracted; the reference CSV records `7580 T>C`.
- **RYR2 31786768 (1 missed):** the reader extracted the exon 3 deletion as
  HGVS `c.168-301_c.273+722del1128`, which the scorer did not pair with the
  prose reference label `EXON 3 DELETION`.
- **SCN5A 26467377 (1 missed):** the reader extracted
  `p.Gln1507-Lys1508-Pro1509del` (`c.4519_4528del CAGAAGCCC`) verbatim from the
  paper's table; the scorer did not pair the hyphen-listed 3-residue deletion
  with `P.Q1507_P1509DEL`.

### 3. Why `unstructured` scored lower (`31/42 = 73.8%` raw)

All 11 raw misses in `unstructured` come from six papers:

- **Three publisher stubs that passed `body_screen` as `unstructured` (3 rows):**
  `SCN5A 19075524` (`R179X`, landing page only, flagged in `source_limitations`),
  `RYR2 18554199` (`G3946A`, citation/figure stub only, flagged in
  `source_limitations`), and `SCN5A 23955615` (`c.5321_5324dupACTT`, landing
  page + abstract; reader extracted `F1775Lfs*15`, unpaired with the cDNA-only
  reference).
- **Two editorials/commentaries with no original patients (4 rows):**
  `SCN5A 20129285` (`D356N; E1784K; G1408R`) and `SCN5A 16453014` (`S1103Y`,
  JCI commentary discussing Bowers et al.); the reader returned `[]`.
- **One mutagenesis study on the 1-residue shifted SCN5A isoform (4 rows):**
  `SCN5A 17363383` (`F1760K/R/E/D` in gold); the reader extracted
  `p.Phe1759Lys/Arg/Glu/Asp` as written in the paper, which did not match the
  shifted reference numbering.

### 4. Non-body groups (`access_or_short_page` and `abstract_only`)

- **`abstract_only` (15 papers, 27 ref rows):** `14/27` (`51.9%`) recall,
  `100.0%` precision (`0` unmatched); `17` counts returned (`8` carriers, `8`
  affected, `1` unaffected), all `17/17` verbatim in the packet (`0` withheld).
- **`access_or_short_page` (15 papers, 35 ref rows):** `29/35` (`82.9%`)
  recall, `96.7%` precision (`1` unmatched); `10` counts returned, all verbatim
  in the packet (`0` withheld). Recall is high because several packets tagged
  `access_page` or `abstract_or_short` by raw `body_screen` still hold
  substantial text or abstracts (for example `SCN5A 17205354`, 41 KB, 12/12
  matched; `KCNQ1 19880070`, 35 KB, rescued by `is_non_article_packet`). The
  large carrier MAE (`6.057`) comes almost entirely from `KCNQ1 19880070`,
  where the paper quotes `166 were mutation carriers (MCs) (currently 184)`
  against a reference row of `0/0/0`.

## Reproduce

Sample verification and scoring make no model call:

```sh
.venv/bin/python docs/evidence/reader_gate3_20261204/select.py
.venv/bin/python docs/evidence/reader_gate3_20261204/score.py
```

The live run used:

```sh
.venv/bin/python scripts/run_reader_jobs.py \
  docs/evidence/reader_gate3_20261204/jobs.jsonl \
  validation_runs/reader_gate3_20261204 \
  --ceiling-usd 40 --workers 3
```
