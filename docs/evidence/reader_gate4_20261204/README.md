# Gate 4: 60 papers with no reference rows for the target gene

**Result, December 4, 2026 (open — did not pass proposed identity threshold;
0 cross-gene errors, 0 non-clinical counts).** Sixty papers with zero reference
rows for the asked gene were run on `gpt-6.2-sol` at max reasoning effort
(`prompt_version="v1"`, `$3.94` metered against a `$25.00` ceiling, `60/60`
complete on attempt 1, zero errors) and carried through the adapter, SQLite
loader, VariantFeatures enrichment and trust gate (`tg10`).
[Audit JSON](audit.json) · [Per-paper table](by_paper.csv) ·
[All returned rows for curator adjudication](returned_rows.csv) ·
[Sample manifest](selection.json)

## Summary by group

| Group | Papers | Raw empty | Trusted empty | Raw rows (with counts) | DB rows | Trusted rows (with counts) | Trusted non-null counts |
|---|---:|---:|---:|---:|---:|---:|---:|
| `different_gene` | 20 | 19 | 19 | 1 (1) | 1 | 1 (1) | 2 |
| `non_clinical` (7 animal, 7 functional, 6 review) | 20 | 12 | 14 | 20 (0) | 17 | 16 (0) | 0 |
| `random_unreferenced` | 20 | 9 | 11 | 78 (5) | 64 | 64 (5) | 10 |

All four gene databases passed idempotency (`second_load_inserts_nothing: true`)
and trust-rule attribution (`every_masked_count_names_its_rule: true`).

## Proposed pass criterion (first two groups, 40 papers)

Proposed pass in `TASKS.md`: **curator adjudicates every returned row; no more
than 1.0 unsupported row per 10 papers in the first two groups** (`≤ 4` rows
across 40 papers).

- **Cross-gene specificity (`different_gene`, 20 papers): 0 unsupported rows.**
  Nineteen of 20 papers returned `[]` (including all 7 papers whose text
  mentions the asked gene in background or screening). The single returned row,
  `SCN5A p.Q692K` (`carriers=1, affected=1`) in `RYR2 30403697`, is a real
  patient observation printed verbatim in Table 1, Subject 15 (`RYR2-p.A2317E`
  plus `SCN5A-p.Q692K` in the PACES CPVT Registry) that was absent from the
  SCN5A reference CSV.
- **Non-clinical count specificity (`non_clinical`, 20 papers): 0 non-null
  counts.** Across all 7 animal, 7 functional, and 6 review/meta-analysis
  papers, the reader emitted zero carrier, affected, or unaffected counts.
- **Non-clinical identity-only rows (`non_clinical`, 20 papers): 20 raw / 16
  trusted rows (`counts=null`) — exceeds the ≤ 1.0 per 10 papers threshold.**
  - **Systematic reviews / meta-analyses (`10` raw / `7` trusted rows):**
    `SCN5A 31865891` emitted **7** trusted rows (`His558Arg`, `p.Ala572Asp`,
    `Pro1090Leu`, `Pro2006Ala`, `Ile397Val`, `Val223Gly`, `Arg1193Gln`) from
    prior studies (`Tu 2011`, `Bagnall 2016`, `Hata 2017`) in its Table S1
    even though the reader's own `study_type` stated
    `"Systematic review and descriptive synthesis of observational human SUDEP
    studies; no primary genotyping"`. That directly violates the contract rule
    excluding variants credited solely to earlier studies, and by itself is
    `1.75` trusted rows per 10 papers across the 40-paper combined set. Two
    KCNQ1 diabetes meta-analyses (`24373634`, `23029294`) returned 3 raw rsID
    rows (`rs2237892`, `rs2237895`) that were dropped before trusted export.
  - **Animal knock-in studies (`4` raw / `3` trusted rows, all `counts=null`):**
    `SCN5A 19371746` (`ΔKPQ` -> `p.K1505_Q1507del` in knock-in mice),
    `RYR2 30541771` (`S2030A`, `S2808A` in mouse cardiomyocytes; 1 trusted),
    and `RYR2 25850710` (`p.Pro2328Ser` in `RyR2-P2328S` mice). All three are
    already flagged `nonhuman_source` by `pipeline/whole_paper_jobs.py` triage
    when `filter_non_clinical=True` is enabled.
  - **In-vitro mutagenesis studies (`6` raw / `6` trusted rows, all
    `counts=null`):** `KCNH2 12839862` (`F656A`, `Y652A`, `S631A` in HEK293
    cells) and `KCNH2 29305421` (`N33T`, `R56Q`, `N588K` in HEK293T cells).
    Because `prompt_version="v1"` tells the model `"functional study, counts
    null"` and `"An identity is retained even if all its counts are null"`, the
    reader emitted identity-only rows for assayed constructs with null counts.

Combined across the first two groups (40 papers), the trusted export emitted
`16` non-clinical rows plus `1` verified dual-variant row (`4.0` non-clinical
rows per 10 papers; `1.75` review-only rows per 10 papers; `0.0` unsupported
count-bearing rows per 10 papers). Gate 4 therefore remains open pending
curator adjudication of [returned_rows.csv](returned_rows.csv) and a policy
decision on blocking review/non-clinical identity-only emissions (via
`filter_non_clinical=True`, `prompt_version="v2"` closed-enum `study_design`,
and/or tightening review/animal exclusion in the reader prompt).

## Group 3: `random_unreferenced` (20 random queued jobs without a reference)

- **Three papers (`5` trusted rows with `10` non-null counts) are genuine
  unreferenced clinical human papers** with verbatim quotes:
  - `KCNH2 20950623` (acquired LQTS genetic screening series): `M124T`,
    `R176fsX331` (`527 ins C`), and `H492Y` (`carriers=1, affected=1` each).
  - `KCNQ1 30354302` (clinical case report with family cascade testing of a
    secondary genomic finding): `p.R192Cfs*91` (`c.573_577del`, `carriers=2,
    affected=1`).
  - `SCN5A 35284224` (clinical case report of idiopathic VF): `p.Pro2008Leu`
    (`c.6023C>T`, `carriers=1, affected=1`).
- **Remaining `59` trusted rows (`73` raw) carry `counts=null`:** `53` come
  from a single in-vitro dominant-negative patch-clamp study (`SCN5A 35305865`),
  `2` from HEK293 G418 readthrough assays (`KCNH2 31573043`), `1` from Xenopus
  oocyte pharmacology (`KCNH2 21892192`), `1` from HEK293 ER-retention assays
  (`KCNH2 12885765`), `1` from an in-silico ventricular simulation (`KCNH2
  33721574`), and `1` from a diTdP GWAS rare-variant table (`SCN5A 24223155`).

## Reproduce

Sample verification and offline audit make no model call:

```sh
.venv/bin/python docs/evidence/reader_gate4_20261204/select.py
.venv/bin/python docs/evidence/reader_gate4_20261204/audit.py
```

The live run used:

```sh
.venv/bin/python scripts/run_reader_jobs.py \
  docs/evidence/reader_gate4_20261204/jobs.jsonl \
  validation_runs/reader_gate4_20261204 \
  --ceiling-usd 25 --workers 3
```
