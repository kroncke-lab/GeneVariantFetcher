# Prospective paired four-gene phenotype test

Frozen December 3, 2026, before reading either arm's responses. The unit of
sampling and pairing is a publication. Use 16 distinct fresh PMIDs, four per
gene. The selector records the sampling frame, title strata, exclusions,
packet digests and both rendered prompt digests. Clinical and family reports
in this sample test the endpoint policy. A corpus-random estimate requires the
project's separate source-stratified and negative controls.

## Readers and blinding

Run the complete, identical packet once per arm in independent requests.
Use the December 2 V2 comparator, with its original input format, and V3 with
the named target disease. The endpoints are long QT syndrome for KCNH2 and
KCNQ1, catecholaminergic polymorphic ventricular tachycardia for RYR2, and
Brugada syndrome for SCN5A. Both use Azure Sol at maximum effort with an
initial 32,000 output tokens. Retain failures and their receipts. A bounded
retry for a technical failure must be reported separately. Keep each selected
paper in all applicable denominators. No prompt, adapter, or trust tuning on
this panel. Replay both arms through their versioned adapters and the same
SQLite, VariantFeatures and trust checks; score the trusted JSON.

Source reviewers see the locked packet, target endpoint and rubric. They
cannot consult historical count keys or either arm's output. Lock the
referenced identities, individuals, classes, counts, source quotes and
locators before opening predictions for scoring. These are model-assisted
source annotations. Independent human adjudication is a separate readiness
gate. Record exposure exclusions and any departures from this protocol.

## Reference units

In packet order review the first three distinct target alleles observed in
current-study human carriers; use fewer if fewer qualify. Review the first
eight identifiable carriers per selected allele, linking repeated mentions
to one person. Variant-level counts refer to the paper's supported total for
that allele and endpoint even when the illustrative patient list is shorter.
Case reports can identify a carrier by a distinctive relationship or clinical
description. Omit unresolved genotypes and prior-study-only observations.
Keep a source with no eligible variant or no allocatable people on the roster.

Classify each eligible carrier once. Affected requires the target disease or
an explicitly accepted diagnostic criterion. Unaffected requires an assessed
negative and no documented adjacent positive finding that excludes the person
from the primary group. A related phenotype in the absence of a supported
target diagnosis goes in other. Unknown denotes an identifiable carrier with
unresolved clinical status. Symptoms alone, a normal single measurement, an
unlinked relative, and the absence of a count each require source-specific
review. Preserve the paper's actual phenotype and testing conditions.

## Scoring and decision

- Variant identity is matched one-to-one using the project's variant matcher
  plus source-locked aliases. Missed or failed jobs contribute no recovered
  cells or people. A paper or prediction outside the reviewed units is not a
  false positive merely because it was unscored.
- For affected and unaffected, report exact primary integer counts over *all*
  source-evaluable allele cells, including explicit zeros. Also report supplied
  counts, wrong supplied values and abstentions. Review emitted counts on
  source-indeterminate cells separately. None of these are published-ECG
  partition scores. Display the V2 and V3 results on the same reference units.
- For all four groups, report explicitly linked, correctly classified people
  over reference people in that class. Person matching requires the same
  allele plus a matching individual ID or distinguishing, person-specific
  source evidence. A class prediction alone cannot establish identity.
  Validate ties manually against the reference evidence. Keep confusion and
  abstention distinct. V2 has no person-level phenotype export or other/unknown
  counters. Report its structural coverage explicitly. Do not infer unknown
  from a missing value or other from a numerical remainder.
- Where exact other/unknown counts are reference-evaluable, distinguish
  a supported count on an exhaustive, person-linked roster from recovery of a
  few named carriers. Derive an exact exported count for these fields only if
  unique, explicit person records account for every exported carrier. Otherwise
  the named people give at most partial coverage for the allele.
- Report gene and paper denominators, valid requests, costs, and any wrong
  person/variant assignments or unsupported zeros. Compare raw and trusted
  results diagnostically when a substantial loss occurs in the database path.
- For this pilot, propose proceeding to the production-path pilot only if all
  pairs complete, V3 loses no exact affected or unaffected cells in aggregate
  versus V2, and at least 80% of reference people in each class are recovered
  correctly with no wrong-person or unsupported primary classifications.
  Require evidence from at least five carriers and two papers per class to
  call a class evaluated for promotion. These prospective criteria are local
  to this test. Full-corpus readiness also requires the gates in `TASKS.md`.
