# Person and group-count repair, replayed on the December 3 panel

**Result, December 4, 2026.** The saved responses of the
[December 3 blinded panel](../blinded_cardiac_v3_20261203/README.md) were sent
again through the repaired adapter, with no model call. The V3 trusted export
now keeps 32 of the 41 reference person–allele observations, 20 of them in the
right class, where it kept none. Exact affected counts return to 9 of 10 and
both unaffected counts are exact. The frozen December 3 files are unchanged.
[Scores](scores.json) · [Person ledger](people.csv) · [Count ledger](cells.csv)

This is a repair measured on the papers it was developed on. It is not a
blinded result. The retest on a fresh, curator-reviewed set is still required
before the production pilot.

## Before and after, V3 trusted export

| Target group | Exact allele counts, December 3 → now | People correctly linked and classified, December 3 → now | Counts supplied where the reference could not judge, December 3 → now |
|---|---:|---:|---:|
| Affected | 8/10 → 9/10 | 0/24 → 12/24 | 1 → 1 |
| Unaffected | 0/2 → 2/2 | none to score | 0 → 0 |
| Other, related phenotype | 0/1 → 0/1 | 0/3 → 0/3 | 0 → 9 |
| Unknown, unresolved status | 0/5 → 3/5 | 0/14 → 8/14 | 0 → 7 |

The frozen V2 arm scores the same as on December 3 (9/10 affected, 1/2
unaffected, no person records), so the replay did not change the comparator.

## What was repaired

On December 3 the adapter rejected 35 of the reader's 38 proposed people and
withheld both exact unaffected counts. The reader's raw output had been right
on 35 of 41 person–allele classifications. The adapter now accepts a person
when the paper's own text ties that person to the allele:

- a table row with an identifier column, read cell by cell for that person;
- family prose when the paper reports one allele, or a sentence that names
  both the person and the allele when it reports more than one;
- a relative said to carry "the same mutation", when one allele is reported
  and the sentence is about this gene.

It still refuses a person the paper calls a non-carrier, a person listed under
two labels, and a relative whose findings are only given for the proband. A
group count is released when the source states that count for that group, and
an explicit zero is refused when the paper describes a negative carrier.
Tests: [`test_whole_paper_person_linkage.py`](../../../tests/unit/test_whole_paper_person_linkage.py).

## What is still lost

- Twelve affected people are linked but not classified affected: eight are
  exported with unknown status, two as other, and two are not linked.
- Six people with unresolved status and one with a related phenotype are not
  linked. Two with a related phenotype are exported as unknown.
- The export now supplies 9 other and 7 unknown totals on alleles where the
  reference could not judge the count. They are not scored as errors, and they
  are not verified either.
- Three KCNQ1 tissue donors are recorded under an rsID alone, which the
  trusted export does not carry.
- KCNH2 p.Arg356Cys in PMID 41816791 is drug-induced QT prolongation. Whether
  that counts as affected for inherited long QT syndrome is a curation ruling.

## Reproduce

```sh
.venv/bin/python docs/evidence/phenotype_repair_20261204/replay.py
```

The command reads the frozen responses, receipts, manifest and locked
reference of the December 3 run and writes this folder and
`validation_runs/phenotype_repair_20261204`. It ends by confirming that the
frozen December 3 files are unchanged.
