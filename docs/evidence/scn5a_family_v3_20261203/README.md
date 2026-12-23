# SCN5A p.Arg376His family through trusted export

On December 3, 2026, the version 3 whole-paper reader read the complete
57,555-byte packet for PMID 29709101 in one Azure Sol max request. The request
specified Brugada syndrome. Table 2 supplied the variant-level count, and
section 3.5 and Figure 3 supplied the individual histories and test results.
The reader returned 12 variant rows. The end-to-end check used the saved
provider response, a fresh SQLite database, VariantFeatures identity checking,
the somatic check, the trust gate, and the normal trusted prediction export.
All 46 family and database checks passed. The export preserved all nine
observations in the reader's first-brother record and all eleven in the index
brother's record, including their exact wording, qualifiers, timing and source
locators. Each brother's negative ventricular stimulation test is marked as
negated. Loading the same extraction a second time added zero rows.

| Source | What the trusted export preserves |
| --- | --- |
| Table 2, p.Arg376His | 12 carriers, 6 Brugada-positive and 6 Brugada-negative. The primary affected count is 6. The primary unaffected count for the adjacent-phenotype policy is unknown. |
| Section 3.5, first brother | Brugada-negative. Presyncopal atrial fibrillation at 16, first-degree AV block and a type 2 Brugada pattern at rest, provoked atrial flutter, borderline AH/HV intervals, and sudden death during exercise at 21. The negative flecainide challenge and ventricular stimulation result retain their original wording. |
| Section 3.5 and Figure 3a–b, index brother | Brugada-negative. Atrial flutter at 22, first-degree AV block, alternating intraventricular and right bundle branch block, conduction disease on electrophysiologic study, PR and QRS lengthening with procainamide, and two ICD shocks for sustained monomorphic ventricular tachycardia over 11 years. Resting and provoked Brugada assessments remain linked to this brother. |

Both brothers are in the primary analysis group `other`. The source supports
individual observations for two of the six Brugada-negative carriers. It gives
insufficient information to count those eligible for the primary unaffected
group. The people keep separate records with their own observations, times,
quotes and source locations.

## Reproduce the check

The [manifest](manifest.json) locks the article and rendered prompt. With the
project's research volume mounted, this command replays the original receipt
through a fresh database and writes the complete trusted export and verification
JSON to the specified output directory. The replay uses local files.

```sh
.venv/bin/python docs/evidence/scn5a_family_v3_20261203/verify_family.py \
  validation_runs/scn5a_family_v3_20261203/reader \
  validation_runs/scn5a_family_v3_20261203/export
```

The [verifier](verify_family.py) checks the source and prompt hashes and
validates the result against the original provider receipt. Its family checks
compare the exported observations with the published case histories, verify
patient ownership, test-result polarity and timing, and compare each exported
finding with the reader's original words, quote and locator. The database
check reloads the extraction and verifies that row counts stay stable.

The live reader command used the [manifest](manifest.json),
`--model gpt-6.2-sol --effort max --workers 1 --max-output-tokens 32000
--prompt-version v3 --target-disease "Brugada syndrome"` with
`benchmarks.codex_paper_eval.whole_paper_azure`. The response recorded 19,916
input and 25,041 output tokens. This paper serves as a regression case.
Fresh papers are needed to measure four-gene performance.
