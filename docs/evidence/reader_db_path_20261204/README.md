# Reader database path: repairs and the Gate 2 result

**Result, December 4, 2026.** The 150 saved Sol max responses pass Gate 2 with
no model call. No paper matches fewer reference rows from the database than
from the raw response, except one row rejected by the quote check. Every masked
count names its rule, a second load inserts nothing, and a row whose quote is
absent from the packet is rejected. The trust gate no longer masks a founder
or hotspot count that the paper prints in the variant's own table row.
[Full report](gate2_150_report.json)

## Scores on the 150 papers

"Error with missing as zero" is the mean absolute error over every reference
row that records the count; a count that is withheld or belongs to a missed
variant scores as zero.

| Stage | Matched / unmatched / missed | Recall | Precision | Carrier counts supplied (exact) | Carrier error, missing as zero | Affected counts supplied (exact) | Affected error, missing as zero |
|---|---:|---:|---:|---:|---:|---:|---:|
| Raw reader response | 1,182 / 199 / 87 | 93.1% | 85.6% | 906 (865) | 0.636 | 687 (624) | 1.256 |
| Database, all rows | 1,188 / 152 / 81 | 93.6% | 88.7% | 910 (867) | 0.633 | 656 (594) | 1.329 |
| Trusted export, December 3 code | 1,178 / 148 / 91 | 92.8% | 88.8% | 895 (853) | 0.920 | 653 (591) | 1.333 |
| Trusted export, now | 1,179 / 149 / 90 | 92.9% | 88.8% | 901 (858) | 0.689 | 655 (593) | 1.330 |

The December 3 row is the saved report at
`tmp/working/gate2_eval_150/gate2_150_report.json`. Unaffected counts did not
change: 59 supplied, 36 exact, in both trusted rows.

## Trust gate

The outlier rule masks a carrier count above ten times the paper's median and
above 50. On these papers it masked eight counts. Five were real: two KCNH2
founder variants in PMID 29622001 and three SCN5A hotspot variants in PMID
27566755. Masking them accounted for most of the gap between the raw and the
trusted carrier error (0.636 against 0.920).

The gate now reads the source file itself
([`pipeline/source_row_count.py`](../../../pipeline/source_row_count.py)). A
high count keeps its place when all of the following hold:

- the quoted line is a table row in the paper's source file, and it names
  this variant and no other;
- exactly one cell of that row holds the count;
- the header above that cell counts people, and no header or section label of
  the table marks a control or population table;
- at least three other counts of the same paper, none of them an outlier, sit
  in the same column of the same table.

The reader's own statement of which column it read is not used. The three
counts that stay masked are polymorphism totals in SCN5A PMID 25051102 (209,
237 and 325) that the reader summed across case and control columns; no row
prints them. A sixth count was released by a separate fix: the label "An RFLP
assay" had been read as the allele-number abbreviation AN. Rule generation is
now `tg10`. [Every count that was or is masked](trust_changes.csv)

## Identity

The gate asked for "the same 1,182 matched identities before trust". The
database scored 1,184. Part of that difference came from the scorer: it pairs
rows first-fit, so the total depends on row order and labels. The evaluation
now also compares by a maximum one-to-one matching, which does not.

By maximum matching the database matches 1,189 reference rows and the raw
response 1,182. [Per-paper differences](identity_changes.csv)

- Gains: notation clean-up in the adapter pairs six rows the raw labels missed.
- Repaired: the loader dropped any protein-level label with no HGVS form, such
  as `593stop` or `1795insD`, for every gene outside BRCA1 and BRCA2, and with
  it the variant and its counts. Four rows return, and three of them pair
  with a reference row (KCNH2 11854117, KCNQ1 19841300, SCN5A 20541041).
- Repaired: the exporter fused two different nucleotide changes that produce
  one protein change (KCNQ1 32893267, p.Leu342Phe). They are two alleles and
  now stay two rows. On two stored legacy runs (12 databases, 231 papers,
  2,038 rows) the rule changes two rows.
- Left as is: KCNQ1 32329955 p.V205M. The reader's quote joins lines from two
  PDF columns and is not in the packet, so the quote check rejects the row.
  The cause is the source conversion.

The trusted export keeps 1,179 of the 1,188. It holds identities that the
reference-sequence check cannot clear, which includes the returned labels: a
label with no reference residue cannot be checked against the protein.

## Finding for a ruling: patient counts in referral series

The adapter refuses to read a patient-count column as "affected" when the
table gives no disease context for the people it counts. On these papers that
rule touched 184 rows, 174 of them matched to the reference, and in all 174
the reader's affected count equals the reference. The adapter withheld 31 of
those and kept 143, and which rows it withheld depended on the wording of the
reader's note, not on the table. Both papers are consecutive series of patients
referred for long QT genetic testing (KCNH2 15840476, KCNQ1 19841300).
[Counts by paper and reason](referral_table_counts.csv)

Whether a patient in a referral series counts as affected is a curation
ruling. Either answer should apply to the whole table. Keeping all of them
would add 31 exact affected counts on this panel.

## Checks that the tests can fail

Sixteen deliberate breakages of the trust-gate change and ten of the job
runner were each run against the unit suite, one per process. Every one failed
at least one test. Two further breakages of the loader fix failed as well.
The offline unit suite passes in full (4,502 tests).

## Reproduce

```sh
.venv/bin/python scripts/evaluate_whole_paper_gate2.py --check-corpus \
  --work-dir tmp/working/gate2_eval_150_20261204
```

The command reads the saved responses in
`validation_runs/fulltext_effort150/sol150/max` and makes no model call. It
takes about 25 minutes with the corpus admission scan.

## Limits

- The 150 papers were used to develop the adapter and these repairs. The
  result shows the database path no longer loses what the reader returned on
  them. It is not an estimate for unseen papers.
- The row check accepts Markdown pipe tables and whitespace-aligned tables.
  A count in prose, in a figure or in a table the converter flattened keeps
  the old rule.
- The reader path leaves the study design empty, so the population-design
  rules of the trust gate do not fire there.
