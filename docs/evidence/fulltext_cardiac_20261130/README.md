# Full-text extraction on human-annotated cardiac and BRCA2 papers

## Results on the 50 cardiac papers

The revised GVF reader recovered 262 of 295 historical variant–paper rows,
one more than baseline. Unmatched identities fell from 148 to 93. On the
same 39 carrier counts supplied by both versions, mean absolute error (MAE)
fell from 3.231 to 0.051 people. Both standalone Astra readers recovered
278 of 295 historical rows and supplied all 47 verified carrier counts.

| Method | Recall | Precision against historical reference | Verified carrier counts supplied | Exact carrier counts | Carrier MAE |
| --- | ---: | ---: | ---: | ---: | ---: |
| GVF baseline | 88.47% | 63.81% | 39/47 | 36 | 3.231 |
| GVF with initial table fixes | 88.47% | 70.16% | 38/47 | 36 | 0.053 |
| GVF with all revisions | 88.81% | 73.80% | 39/47 | 37 | 0.051 |
| Codex GPT‑6.2 Astra ultra | 94.24% | 90.85% | 47/47 | 44 | 0.085 |
| Azure GPT‑6.2 Astra max | 94.24% | 90.85% | 47/47 | 44 | 0.085 |

All four primary methods recovered all 50 individually verified variants.
The three revised or standalone readers had identical absolute carrier errors
on the 39 fields they all supplied. On affected counts, revised GVF supplied
10 of 11 with 9 exact (MAE 0.200). Each Astra reader supplied 11 with 10 exact
(MAE 0.182). GVF recovered the one symptom-defined asymptomatic count, and
both Astra readers left it blank. A single verified asymptomatic value gives
little evidence about performance on that endpoint. Extra clinical variants
can be absent from the historical reference, so precision here measures
agreement with that reference. [All metrics](metrics.csv) · [Same-cell comparisons](paired_counts.csv) · [Counts by missingness reason](verified_missingness.csv)

The initial table fixes removed 37 unmatched identities. They also withheld
a carrier count for KCNQ1 PMID 33141630. The final reader verifies the
study's explicit 124-carrier numerator, removes 18 more database-only
identities and recovers a reported SCN5A deletion using its documented
isoform. Those later changes were developed after inspecting errors on this
panel. On the same 50 papers, the paired 95% bootstrap intervals for
the final-versus-baseline change were 0 to +30.52 percentage points for
reference precision, 0 to +0.90 for recall and −9.538 to 0 people for
carrier MAE. [Paired identity estimates](paired_identity.csv) · [Run sequence and attribution](../fulltext_gvf_20261130/README.md)

On the broader, overlapping 50-paper regression panel, baseline GVF matched
264 of 425 historical rows with 89 unmatched predictions. Revised GVF
matched 266 with 34 unmatched. Each Astra reader matched 287 with 32
unmatched. Codex and Azure agreed on the headline metrics but differed on
some full-paper counts. Their carrier MAEs on the 295-row historical reference
were 0.364 and 0.375, respectively, each with 272 supplied.
[Per-paper results](paper_metrics.csv) · [Verified score receipts](audit.json) · [Figure](figures/strict_summary.png)

## What changed in the repository

The table readers now distinguish counts of people from population allele
denominators, bind LQT subtype and gene columns to the row being read, and
use participant evidence when interpreting control status. The source
converters retain Word tables in reading order, JATS tables placed after the
article body, table footnotes and two-level HTML column labels. The publisher
reader recognizes a subscription preview even when it contains a long
bibliography and downloadable supplements. [Development examples](../fulltext_gvf_20261130/README.md)

## The 50-paper cardiac test

Each of the 50 papers has a complete article body, a prior lab annotation and a locator for a target-gene variant with a concordant person count. The panel covers 13 KCNH2, 15 KCNQ1, 10 RYR2 and 12 SCN5A papers. All 63 distinct packets used across the two overlapping panels were read through the checkout's local `corpus/` link. Their bytes match the files on both the active SanDisk Research mirror and the original Ezekers drive. The cardiac gold came from the local normalized reference CSVs. [Local source verification](local_sources.json) · [Paper manifest](manifest.strict.json) · [Human annotation provenance](annotation_provenance.csv) · [Verified counts and source locations](count_evaluable.tsv)

Each extractor reads the whole packet without the answer key. The whole-paper comparison uses the lab's historical reference rows for the selected papers. A second endpoint asks whether the extractor recovers the 50 individually verified variants and their 59 verified count fields. These include 47 carrier counts, 11 affected counts and one symptom-defined asymptomatic count. Additional real variants can fall outside the lab's reference. The paper-level reference agreement and the positive-only recovery endpoint therefore answer different questions. [Scoring definitions](SCORING.md)

The broader regression panel includes papers with at least one located clinical observation even when part of the historic gold is inaccessible in the supplied text. It shares 38 cardiac PMIDs with the count benchmark. Both use a single file digest per paper. Extraction inputs preserve available text tables and folded supplements; a separately stored figure's pixels are outside the Markdown packet. A correction with the wrong underlying article and a subsequently refuted sequencing observation were removed during source verification. [Source audit](source_audit.csv) · [Broader panel](manifest.v3.json)

## Model settings

An Astra subagent ran isolated, source-only Codex sessions at GPT‑6.2 Astra ultra, one article per session. A fresh in-app subagent independently read two articles selected by source hash. Both implementations recovered both verified identities and all four carrier and affected fields on that pair. The Azure Responses deployment uses GPT‑6.2 Astra, version 2026‑11‑17. Its live probe rejected `ultra` and accepted `max`. The standalone readers share a common prompt and full input text for each primary extraction. GVF uses the repository's configured extraction, database migration, count repair and trust projection. The fixed-source experiment supplies each Markdown packet directly. Some production jobs also have a PubMed title sidecar, which can affect title-based count rules. [Azure probe](azure_deployment.json) · [Reviewer findings](model_review.md) · [GVF reader and development checks](../fulltext_gvf_20261130/README.md)

## Local BRCA2 adjudications and paper material

The repository's collaborator-reviewed BRCA2 roster identifies exactly two
publications. The benchmark uses the lead-approved VariantBrowser records
for those PMIDs. The source check distinguishes the complete paper from the
standalone publisher table. [Two-paper roster](../../../benchmarks/codex_paper_eval/brca2_2_collaborator_reviewed_20260811.tsv) · [Adjudicated rows and source roles](brca2_reference.csv)

PMID 26848529 is a published review. Its local full text and tables match on both drives. The primary extraction instructions call for observations made by the study authors. Both Astra readers abstained under that instruction. When asked for study results transcribed in the review, both recovered all three approved variant identities and all three exact carrier counts from Table 3. The raw GVF reader recovered the three counts, and its clinical trust gate withheld them on the review. These reviewed positives establish recovery of the specified rows. [BRCA2 results](brca2_secondary.csv)

For PMID 26833046, the repository and drive archives held a subscription preview and two supplements. Two previously saved copies of publisher Table 2, dated November 28 and 29, reproduce the complete 4,330-byte table input exactly. Across its four BRCA2 alleles, both Astra readers recovered the eight printed carrier and table-defined unaffected values. The raw GVF reader also recovered eight, and its trust gate released four. The table's population definition applies. This paper contributes no full-body result. [Local table provenance](danish_local_table_provenance.json) · [Results](brca2_secondary.csv)

## Separate acquisition experiment

An earlier exploration downloaded the published 13-table Word supplement for SCN5A PMID 26746457 and added 71,303 characters to the source packet. Codex and Azure each went from 2 of 32 historical identities to 32 of 32. Trusted GVF also recovered all 32 on the expanded packet. Both Astra readers reported 52 further identities, and GVF reported 54. The supplement contains a larger catalog than the lab reference. The local-source benchmarks above use the original packet. Reads initiated for two papers identified in a separate spreadsheet were excluded because their annotations lacked the requested VariantBrowser adjudication. [Supplement exploration](supplement.csv)

## Azure attempt accounting

The prompt audit verified the exact same source and user-prompt bytes across
all 63 Codex and Azure readings. Azure returned 64 completed responses and
five incomplete responses from 69 recorded submissions. Four reached the
output cap and one returned a content-filter stop. The retry for PMID
34597909 used a larger cap after the first response had been described as
cap-limited. Its original provider receipt records a content-filter stop.
Three requests overlapped during a worker handoff. The scorer selected the
earliest-started valid response per paper, using a rule fixed before reading
the overlapping predictions. The unused completed duplicate consumed 62,448
tokens. All 69 attempts used 2,666,553 tokens in total, including reasoning.
[Attempt and token audit](prompt_parity/summary.json) · [Per-paper receipts](prompt_parity/papers.csv)
