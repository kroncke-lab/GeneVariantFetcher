# GVF table attribution and phenotype counts

December 1, 2026

## The multigene referral study

The November 30 trusted reader recovered 26 of 89 KCNH2 reference identities in PMID 15840476 and returned 26 unmatched identities. The table router's saved column mappings correctly identified the protein, nucleotide and patient-count columns in three tables. The parser overlooked the captions because this publisher omitted punctuation after the table number. Without the gene from the caption, the fallback treated protein locations such as “N-terminus” as possible gene labels, skipped target rows and included rows from the adjacent KCNQ1 table. The raw result included 44 rows from Table 2 and 27 from Table 3. [Previous diagnosis and raw table counts](../fulltext_cardiac_replication_20261130/gvf_catalogue_audit.json)

The parser now recognizes a numbered “Table N Summary of …” caption immediately above the table. The existing gene guard uses that caption to distinguish KCNH2 from KCNQ1 and SCN5A. The parser also accepts the low asterisk ⁎ as a footnote when the remaining string is valid allele notation. Regression tests check that intervening prose cannot reassign a table and that removing a footnote preserves a genuine stop codon. In this article, Table 3 now yields 69 KCNH2 rows. Source line 196 reports A78P in one patient. E160K at line 107 belongs to KCNQ1 Table 2. Across the 89 printed rows, 19 use legacy frameshift notation such as R73fs/31 and one uses the protein entry 671-675del. Those 20 rows still lack an extraction. The old reference and modern source notation also differ for some emitted rows. [Table parser](../../../pipeline/table_router.py) · [Regression fixtures](../../../tests/unit/test_table_router.py) · [Original publication](https://pubmed.ncbi.nlm.nih.gov/15840476/)

The corrected reader preserves the genotype-specific patient counts and withholds blanket phenotype assignments. The Table 3 caption calls these *LQT2-associated variants*. The study's methods document suspected LQTS at referral, and its count column is “No. of patients.” For example, A614V has two carriers on line 231. The source gives no diagnosis for those two people in that row. A router-only candidate copied all 69 genotype counts into the affected field. The corrected phenotype classifier removes the phrase assigning disease association to the variant before looking for an independently identified case or control population. Explicitly diagnosed cohorts still qualify. The source association, abstention reason and count label remain available in extraction provenance. [Phenotype classifier](../../../pipeline/table_cohort_phenotype.py) · [Case and control tests](../../../tests/unit/test_table_cohort_phenotype.py)

## Paired replay on the previous 50 papers

All three arms used the same 50 source hashes, 120 archived responses, native trusted-row projection, warehouse identity lookup and frozen matcher. The replay refused outbound connections and uncached provider requests. The table repair and phenotype rule were developed using this previously evaluated panel. These measurements describe a repair on development data. [Panel and scoring protocol](../fulltext_cardiac_replication_20261130/README.md)

| Version | TP / FP / FN | Precision | Recall | PMID 15840476 TP / FP / FN |
|---|---:|---:|---:|---:|
| Prior sealed reader | 237 / 66 / 83 | 78.22% | 74.06% | 26 / 26 / 63 |
| Caption and footnote recognition | 276 / 44 / 44 | 86.25% | 86.25% | 65 / 4 / 24 |
| With independent phenotype ascertainment | 276 / 44 / 44 | 86.25% | 86.25% | 65 / 4 / 24 |

| Version | Carriers exact / supplied, MAE | Affected exact / supplied, MAE | Unaffected exact / supplied, MAE |
|---|---:|---:|---:|
| Prior sealed reader | 195 / 199, .0402 | 127 / 135, .0667 | 76 / 79, .0886 |
| Caption and footnote recognition | 234 / 238, .0336 | 192 / 200, .0450 | 76 / 79, .0886 |
| With independent phenotype ascertainment | 234 / 238, .0336 | 127 / 135, .0667 | 76 / 79, .0886 |

The native guarded replay is archived in `validation_runs/fulltext_effort150/gvf_previous50_guarded` with its score under the sibling `scores` directory. There are 320 historical reference cells for each count field. MAE uses supplied, identity-matched counts. The apparent 65 exact affected-count gains in the middle arm depended on assigning a diagnosis that the paper did not document. Across the other 49 papers the final repair recovered the same 211/231 reference identities. Two protein labels switched between three-letter and one-letter spellings with unchanged identities and counts. Among the separate manually witnessed targets, all arms matched 46/50 identities and provided 34/46 eligible carriers, 18/32 affected and 5/9 unaffected. All supplied witnessed counts were exact.

I also checked the preceding 63-paper source union. None of its source tables triggered either new caption or footnote rule. None of its four archived classifier table decisions, including the one with an applied phenotype derivation, triggered the new association rule. This is a source and decision audit rather than another full-pipeline replay.

## Deterministic pipe-table extraction

We ran the existing `whole_paper_gvf --component` path once on each of the 150 frozen source packets. It calls `ExpertExtractor._parse_markdown_table_variants` on normalized full text, projects observed carrier/affected/unaffected integers, and merges equivalent notations for the target gene. Its inputs include the available supplement text in each packet. It uses no provider responses, general prose reader, model-mapped table columns, fixed-width parser, VariantFeatures lookup, trust gate or cross-source reconciliation. Its provider ledger is empty. The two production fixes above belong to the trusted workflow and were not injected into the standalone parser. [Component entry point](../../../benchmarks/codex_paper_eval/whole_paper_gvf.py) · [Deterministic parser](../../../pipeline/extraction.py)

| Packets | TP / FP / FN | Precision | Recall | Carriers supplied / eligible | Exact carriers / supplied | Carrier MAE |
|---|---:|---:|---:|---:|---:|---:|
| All 150 | 435 / 274 / 834 | 61.35% | 34.28% | 390 / 1,269 | 373 / 390 | .0590 |
| 62 with recognizable pipe tables | 435 / 274 / 367 | 61.35% | 54.24% | 390 / 802 | 373 / 390 | .0590 |
| Chronological third 50 | 270 / 192 / 384 | 58.44% | 41.28% | 259 / 654 | 248 / 259 | .0618 |

The 62-paper subset was defined by a positive `packet_pipe_table_blocks` value in the independent source inventory. All 435 matched and 274 unmatched component predictions came from these 62 packets. On the one-per-paper manually witnessed subset of all 150 papers, the parser matched 15 identities and supplied 11/139 eligible carrier counts, seven exact, MAE .545. In the chronological third 50 it matched six witnessed identities and supplied 4/46 eligible carrier counts, one exact, MAE 1.25. Historical count accuracy on the fraction supplied is dominated by large tables. [Source inventory](source_panels.csv) · [Scoring command](score_gvf_tables.py)

In the 148 papers with a valid Azure Astra medium result, the two methods matched 188 of the same human reference rows. The table parser added six distinct matches, and the whole-packet reader added 511. Among the 61 paired pipe-table packets, the counts were 188 shared, six table-only and 330 Astra-only. The other two papers, PMIDs 28404607 and 32893267, are large reference catalogues whose medium responses failed schema validation and are final ([terminal failures](terminal_failures.json)). These overlap totals exclude both papers and must not be treated as a complete 150-paper comparison.

The native component run is archived at `validation_runs/fulltext_effort150/tables150`. Its scored outputs are under `validation_runs/fulltext_effort150/scores/tables150/{all150,pipe62,third50}`. The scorer recomputes each selected source digest and checks the native predictions against the sealed run lock before grading.

## Prospective third-panel trusted reader

The table-routing change was frozen before any third-panel extraction. The separate phenotype correction was frozen on the previous panel while the initial third-panel reader was running, before inspecting third-panel predictions or labels. That initial run completed with the original phenotype classifier. A second complete run replayed the corrected production code with all 147 exact captured model requests and outbound networking disabled. All 50 per-paper native prediction records, including nulls, counts and evidence strings, were identical between these two runs. The third panel contained no saved table decision triggering the new phenotype rule.

| Native trusted output on 50 papers | Result |
|---|---:|
| Matched, unmatched, missed | 581, 244, 73 |
| Precision, recall | 70.42%, 88.84% |
| Carriers | 548/654 supplied, 530 exact, MAE .0438 |
| Affected | 203/654 supplied, 187 exact, MAE .1281 |
| Unaffected | 19/654 supplied, 14 exact, MAE .4737 |
| Manually witnessed identities | 49/50 |
| Witnessed carriers | 37/46 supplied, 36 exact, MAE .0541 |
| Witnessed affected | 25/37 supplied, all exact, MAE 0 |
| Witnessed unaffected | 4/4 supplied, all exact, MAE 0 |

The complete trusted reader and table-only parser both recovered 261 reference rows on the third panel. Another 320 were unique to the complete reader and nine were unique to the standalone parser. All nine table-only gains were in PMID 32893267. PMID 25041964 accounts for 159 of 244 unmatched trusted predictions. All 159 trace to Table 2, which explicitly catalogs nonsynonymous changes observed in the external Exome Variant Server. The reader included these database observations as paper-derived identities even though the study separately reports its own affected cohort. This is a concrete source-attribution defect that reaches the trusted output. The six human reference identities are the scoring denominator for this paper. Across the panel, reported precision measures agreement with the historical reference. Historical coverage is concentrated in two compendia, PMIDs 28404607 and 32893267, which account for 467 of the 581 trusted matches.

### Model usage

| Served model | Successful IDs | Input tokens | Output tokens, including reasoning | Price at archived rates |
|---|---:|---:|---:|---:|
| Grok 4.3 | 47 | 572,809 | 224,356 | $1.109241 |
| Kimi K2.6 | 16 | 18,447 | 56,987 | $0.243248 |
| GPT-5.6 Sol, 2026-07-09 | 84 | 231,530 | 44,344 | $1.538775 |
| **Total** | **147** | **822,786** | **325,687** | **$2.891264** |

The 822,786 input tokens comprised 429,016 priced as standard input, 272,384 cache reads and 121,386 cache writes. Twelve Kimi receipts omitted the cache partition. Their inputs were priced at the standard rate. All 147 unique HTTP 200 response IDs matched the 147 successful trace envelopes by gene and PMID. The provider returned 16 HTTP 429s and one connection timeout without usage. No response supplied a monetary charge. The table gives a retail-equivalent model cost of $0.05783 per requested paper. Account invoice amounts and any charge on the unmetered timeout are unknown. The corrected replay added zero physical requests. [Archived Azure rate card and usage convention](../fulltext_cardiac_replication_20261130/cost_rates.json)

The 8,381,006-byte PMID 32893267 packet took GVF’s deterministic Markdown-table fast path and generated no provider requests. Of 50 primary extraction outputs, 37 used Grok plus GPT claim verification, ten used Grok without verification, two used the deterministic Markdown parser and one used the deterministic fixed-width reader. These routes explain why GVF’s per-paper cost cannot be interpreted as the price of sending every token to one model. Both complete native runs remain under `validation_runs/fulltext_effort150/{gvf_third,gvf_third_guarded}`. Per-attempt wire receipts are in `gvf_third/provider_usage.jsonl`. The priced per-paper and per-request audit is in `scores/gvf_physical_meter.json` under the same benchmark root. Compute, storage and acquisition are outside the model-usage total.

## Post hoc exclusion of external database observations

After scoring the third panel, we traced all 159 unmatched identities from PMID 25041964 to the supplementary table captioned “Nonsynonymous changes observed in EVS one to five times.” The Exome Variant Server supplies those genotypes. This paper’s own study participants are listed in its separate arrhythmia table and described in Results. This finding prompted a new change after the exposure and scored comparison above.

The production candidate filter now treats an identity explicitly observed, found, reported or listed in a named external database as secondary table evidence. It recognizes a named Exome Variant Server and the uppercase EVS abbreviation, in addition to the existing named repositories. An external frequency annotation, absence statement, local registry or independently observed study cohort still passes the existing row-level rules. With a mixed table, a bound current-study count of zero excludes that external-only row and an affirmative current-study count keeps it. On the large-table fast path, source attribution occurs before identity deduplication so an earlier database row cannot displace a later current-study observation of the same variant. [Candidate filter and large-table route](../../../pipeline/extraction.py) · [Positive and adversarial regression fixtures](../../../tests/unit/test_extraction_table_parser.py)

A source-level comparison across all three panels checked 2,439 freshly parsed pipe-table rows and 1,722 archived raw extraction rows, including every preceding paper. Exactly 161 candidates changed attribution, all from the EVS table in the diagnosed paper. The prior reader emitted two patient-table observations and 161 EVS observations. Of the EVS observations, 159 were unmatched against the human reference and two matched identities independently mentioned in the paper, G2367R and V3219M. The new filter excluded all 161 external observations and kept the two first-party observations with the exact same counts. The article independently discusses G2367R and V3219M in Results. A new primary extraction is required to recover those identities from those clinical passages. [Original publication](https://pubmed.ncbi.nlm.nih.gov/25041964/)

The paper originally took the free large-table short circuit. Removing the external table left two qualifying rows, below the production threshold for a stand-alone table extraction. The maintained reader then requested a new table-router call for which there was no matching archived response. The offline harness blocked it before transmission. The first, offline source-bound diagnostic applies the new predicate to the 163 captured rows from that paper and runs the normal SQLite migration, VariantFeatures, count and trust projections on the two survivors. Its results measure the effect of removing the external sightings. It is separate from the subsequent live test.


The authorized fresh production extraction called Kimi once, Grok once and GPT-5.6 Sol six times. All eight successful response IDs matched their trace envelopes. The paper cost **$0.142541** at the archived rates. That pass recovered all six study variants, but its loose regex scanner added the 159 unmatched EVS identities back into the trusted result. The Word-derived packet split the caption and header over physical lines, so these loosely scanned candidates had block-and-row locators without the caption. Their role was unresolved at the first filter.

The additive merge now assigns the structured parser’s external-table caption to an unlabelled regex candidate only when its literal target-row quotation matches the structured row. If the same quoted row also appears under a primary or unclassified table, it keeps the original evidence. This second source gate runs after the model reads the paper, when a loose candidate would otherwise become a published observation. The parser can still surface broad variant hints to the prose reader. The normal merge rejected 320 duplicate regex candidates drawn from the same external table. It retained the six clinical identities the model extracted from the paper. A separate source scan across all 150 packets found ten with language identifying a table’s external origin. Only PMID 25041964 changed any loose regex candidates.

**Final native result on PMID 25041964: six matches, no unmatched predictions, and no misses.** The final production merge replayed all eight exact fresh responses, with zero additional provider calls. The six retained first-party proteins and carrier counts were A2213S (2), G2367R (1), L4670V (3), P1583S (3), V3219M (1) and Y2932H (3). All six carrier counts exactly match the historical reference. Five of six supplied affected counts match (MAE .167). The reader gives two affected P1583S carriers and the historical reference gives three. The supplemental table labels one P1583S relative borderline. All three supplied unaffected counts agree with the reference, but the paper calls the L4670V mother asymptomatic in prose and borderline in its clinical table. Reference agreement alone does not resolve that clinical distinction. The archived original fresh predictions, final validated replay and per-attempt cost receipts are in `validation_runs/fulltext_effort150/gvf_evs_fresh`, `gvf_evs_final_replay` and `scores/gvf_evs_fresh_meter.json`, respectively.

All 296 focused parser, routing and phenotype tests passed. The full-suite command was `LITELLM_LOCAL_MODEL_COST_MAP=True .venv/bin/pytest -q tests/unit`, and the specific check was `tests/unit/test_repository_freshness.py::test_local_markdown_links_resolve_without_editor_line_suffixes`. Against the current user index, the full unit suite reported 4,264 passes and one failure in the tracked-Markdown-link inventory, which also counted unstaged public evidence files. A temporary prospective release index identified four December mounted-file links and a pre-existing November mounted-file link. Those five citations now show the local paths as text. All seven documentation hygiene tests pass in the temporary release index, which includes both public evidence directories and the source reader they cite. The final full suite passed all **4,265 tests** against the prospective release index. The documentation check ran first so the test saw its synchronized release inventory. The user’s Git index had identical SHA-256 before and after. Ruff and the code diff whitespace check passed.

The clinical model calls for this paper added $0.142541 to the prospective panel’s $2.891264, giving **$3.033805** in observed model usage for the corrected 50-paper workflow, or $0.06068 per paper. The other 49 source hashes and all their model requests are reused. This is a post hoc measurement. The original prospective result remains the graded baseline.

| Third-panel arm | TP / FP / FN | Precision | Recall | On the RYR2 paper |
|---|---:|---:|---:|---|
| Prospective trusted reader | 581 / 244 / 73 | 70.42% | 88.84% | 4 TP, 159 FP, 2 FN |
| Post hoc removal from original captured rows | 579 / 85 / 75 | 87.20% | 88.53% | 2 TP, 0 FP, 4 FN |
| Fresh model fallback before loose-regex merge repair | 583 / 244 / 71 | 70.50% | 89.14% | 6 TP, 159 FP, 0 FN |
| **Final native reader with both source checks** | **583 / 85 / 71** | **87.28%** | **89.14%** | **6 TP, 0 FP, 0 FN** |

On the final 50 papers, the reader supplied 552/654 carrier counts, 536 exact, MAE .0362. It supplied 208/654 affected counts, 192 exact, MAE .1202, and 22/654 unaffected counts, 17 exact, MAE .4091. Among independently witnessed clinical targets, it matched 49/50 and exactly recovered every count it supplied (37/46 eligible carrier counts, 26/37 affected, and 4/4 unaffected). All 49 other native prediction records were identical to the prospective reader with all 147 archived responses replayed. All 50 previous-panel outputs were also identical under the new source checks, with 120 exact responses reused. The frozen final grade is `validation_runs/fulltext_effort150/scores/gvf_third_source_final/score.json`. [Run locks, model receipts and metrics](gvf_table_results.json)
