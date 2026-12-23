# Finding variants and counting carriers in cardiac genetics papers

**GeneVariantFetcher · First draft for Brett’s review on Monday, December 21, 2026**

Internal working document. Prepared December 18 from the frozen December 17–18 Cardiac4 benchmark. For discussion only. No external distribution.

## The finding in brief

In earlier reviews of four cardiac genes, researchers recorded 6,833 links between genetic variants and the papers reporting them. GeneVariantFetcher matched **5,183 of those links (75.9%)** through its paper-reading steps. Including links from two external databases raised the total to **5,332 (78.0%)**, still **818 links short of the 90% target**. Both database recovery steps failed for two of the four genes.

The harder question was how many people carrying each variant had the condition under study. On **263 of 6,658 records (4.0%)** with numbers in both the affected and unaffected fields, the tool supplied both numbers and matched both historical entries exactly.

These results support testing the tool as a way to help researchers locate evidence for review. A researcher still needs to check the underlying papers before using the counts to study disease risk. The benchmark did not measure time saved, effects on clinical decisions or outcomes for patients.

## What problem does the tool address?

Evidence about a single DNA change, or variant, can be scattered across paragraphs, tables, supplementary files and family trees. Researchers need to know which paper reports the change, how many people carried it and what the study actually measured in those people. GeneVariantFetcher combines pattern searches, language models and image reading to organize that evidence by gene, variant and publication. It records where a finding came from and can withhold individual counts that fail quality checks.

Consider a hypothetical paper describing eight people who carry the variant. Five have the condition, two were assessed and found unaffected, and one person’s status is unknown. Subtracting five from eight would incorrectly classify that last person as unaffected. Finding the variant, getting the total right and establishing both clinical counts are three separate tasks. [Method and definitions](EVIDENCE.md#design)

## How we tested it

We compared the standard GeneVariantFetcher workflow against earlier human curation for **RYR2, KCNH2, KCNQ1 and SCN5A**. One reference row means one variant in one publication for one gene. The same variant reported in two papers counts twice. Large catalogs therefore have more influence than single-case reports.

We submitted 1,267 publications, some covering multiple genes, for a total of 1,378 gene–paper pairs. During extraction the workflow could not consult the reference answers or lists of alternate variant names derived from them. Scoring began after all four extraction jobs ended. The scorer standardized variant names and allowed close matches within the same gene and paper. The team has used this historical material in development. This test leaves open how well the tool would discover relevant papers or perform on new material. [Study design and matching](EVIDENCE.md#design)

## How much of the reference did it find?

Recall is the share of reference rows the tool matched. The first line below is the primary result. The other lines describe narrower groups of papers from the same run.

| Reference group | Paper-derived matches | With external links |
|---|---:|---:|
| **Full reference** | **5,183 / 6,833 (75.9%)** | **5,332 / 6,833 (78.0%)** |
| Papers submitted for extraction | 5,183 / 6,522 (79.5%) | 5,332 / 6,522 (81.8%) |
| Sources the audit marked available | 4,899 / 5,846 (83.8%) | 5,028 / 5,846 (86.0%) |

The source audit checked the material used for extraction and flagged likely missing tables or supplements. Even a source that passed could lack the particular evidence needed. **The 86.0% result applies only to the 5,846 rows whose sources passed the audit.** The full benchmark also includes 676 rows on submitted papers outside that group and 311 rows outside the submitted lists. [Source accounting](EVIDENCE.md#coverage)

The paper-derived column counts links recorded as originating in text, tables or figures. Including ClinVar and PubTator links from the same run added **149 reference matches** and **2,240 unmatched rows** across the full reference. A database link can point a reviewer to an article without establishing how many people it describes. The effect of fully functioning linkage remains unknown. [Evidence by gene](EVIDENCE.md#linkage)

**How often are the tool’s findings correct?** The historical reference cannot settle that question. On the reference papers, 5,332 of 10,815 returned rows matched (49.3%). The other 5,483 could include real findings omitted by curators as well as errors. Estimating the share of returned findings that are correct, known as precision, requires independent review against the original sources. [Agreement measures](EVIDENCE.md#agreement)

## How often did the numbers agree with the reference?

The clinical features of a person who carries a variant are called their *phenotype*. The historical records can group people without symptoms under “unaffected.” A study may report no symptoms without ever assessing the person for the condition of interest. Agreement with the historical counts alone cannot resolve that distinction.

The table uses the combined results after quality checks. A row is eligible when the reference gives a number for that field. An explicit zero counts as a number. A blank answer receives no credit for an exact match.

| Count requested | Tool supplied a number | Exact among those supplied | Exact across all eligible rows |
|---|---:|---:|---:|
| All carriers | 3,241 / 6,833 (47.4%) | 2,769 / 3,241 (85.4%) | 2,769 / 6,833 (40.5%) |
| Affected carriers | 1,950 / 6,659 (29.3%) | 1,453 / 1,950 (74.5%) | 1,453 / 6,659 (21.8%) |
| Unaffected carriers | 580 / 6,658 (8.7%) | 413 / 580 (71.2%) | 413 / 6,658 (6.2%) |

![Of 6,658 rows with both reference counts, 4,845 had a matched variant but an incomplete answer, 1,340 missed the variant, 210 supplied a pair with a discrepancy and 263 matched both numbers exactly.](count-pairs.svg)

The tool supplied both counts on **473 of 6,658 rows (7.1%)**. Both matched on **263 of those 473 (55.6%)**. The largest gap came after finding the variant, when at least one count remained missing. We cannot tell from the score alone whether the paper lacked sufficient detail, a quality check withheld the count or the reader missed it.

Matched variants accounted for 3,566 of the 3,978 unaffected carriers counted in the reference (89.6%). That measure gives credit for locating a variant even when the tool supplies no number. For the 850 rows where the reference recorded at least one unaffected carrier, the tool supplied 314 counts and matched 247 exactly (29.1% of 850). [Count calculations and missing values](EVIDENCE.md#counts)

## What limited this run?

The scoring software processed all four databases. All six software tests passed, but none established the accuracy of the extracted evidence. **Both external recovery steps failed for RYR2 and KCNQ1.** Five submitted gene–paper pairs produced no completed extraction. Eight of 2,121 attempted image reads failed or returned unusable responses. The number of additional matches a repair would yield is unknown.

A single RYR2 paper with a possible missing supplement accounted for 240 of the 1,501 missed rows. One SCN5A paper classified as available accounted for another 168. Both deserve inspection before attributing misses to source access or to the reader. [Failure review](EVIDENCE.md#failures)

## What we propose to learn next

1. **Where is evidence being lost?** Inspect the two papers with the most misses alongside a sample of typical misses. Check for unavailable material, unread tables, mismatched names and unsupported counts. In a separate development environment, test the suspected database fault and ensure failed or truncated image reads are visible. Keep this benchmark unchanged.
2. **Which findings can reviewers trust?** Have independent curators list variants and counts in a sample of new papers before seeing the tool’s output. That would reveal omissions as well as errors in the returned findings. For counts, check who was assessed, which condition was measured and whether a person appears more than once.
3. **Would the tool improve the work of curation?** In a separately approved evaluation on new papers, compare review with and without the tool. Measure time per verified finding, error rates, missing counts and exact count pairs. Report paper-derived and externally linked results separately, retaining the full reference as the primary denominator.

---

**For Brett to decide before external use**

Should the explanation focus on finding evidence for curators or on the longer-term goal of reliable carrier counts? Which clinical assessments should qualify as affected or unaffected across studies? What level of count coverage and independently verified accuracy would justify a pilot? This draft proposes no budget or start date.

[Internal evidence, sources and calculation notes](EVIDENCE.md) · [Frozen aggregate data](frozen_metrics.json)
