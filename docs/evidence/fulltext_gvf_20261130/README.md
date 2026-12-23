# GVF full-text extraction on the cardiac and BRCA2 paper panels

The repository arm passes one SHA-256-verified Markdown packet per gene and PMID to the production paper extraction step. Its input includes the article and any supplemental text folded into that packet. Native figures and unfetched supplements can limit recovery. Each paper uses the deployed model cascade, router and verifier configured for this checkout. The November 30 run used Azure Grok 4.3 for extraction, Kimi K2.6 for routing and GPT-5.6 Sol for claim verification where those stages ran. Large tables can finish through deterministic extraction. Match the original packet digest before using a historical result.

The trusted paper projection migrates the extraction JSONs into new gene-scoped SQLite databases, applies deterministic count repair, VariantFeatures enrichment and quarantine, observation-level somatic analysis, and field-level trust masks. Paper-derived rows pass through the existing identity merger. Discovery, new acquisition and external linkage are outside this fixed-input comparison. Failed papers stay visible in the completion ledger.

## Reproduce on the November 30 checkout

`pipeline/table_router.py` and `pipeline/extraction.py` changed again on 2026-12-01 ([table attribution changes](../fulltext_cardiac_effort_20261201/GVF_TABLES.md)). The hashes in `locked_methods.json` describe the November 30 files, so the commands below reproduce these results only from those revisions.

Run from the repository root with configured provider credentials and the readable VariantFeatures warehouse. Choose a fresh output directory. Source paths must resolve to the frozen packet bytes. The benchmark does not rewrite the corpus or the VariantFeatures warehouse.

```bash
.venv/bin/python -m benchmarks.codex_paper_eval.whole_paper_gvf \
  --manifest docs/evidence/fulltext_cardiac_20261130/manifest.strict.json \
  --run-dir validation_runs/cardiac_strict_gvf --workers 2
```

For the wider paper set including the BRCA2 review, use the adjacent `manifest.v3.json`. To inspect the deterministic Markdown component alone, add `--component` and use another output directory. For a new protocol iteration, pass `--replay-from validation_runs/cardiac_strict_gvf` with a fresh output directory. The runner verifies the prior predictions and trace manifest, binds the source by PMID, gene and SHA-256, then compares the complete credential-redacted provider payload. An exact match replays the saved response. Other requests use the configured deployment. The `request_reuse.jsonl` ledger distinguishes live and replayed calls when interpreting cost. `predictions.json`, `lock.json` and the trace manifest preserve the projection and its inputs.

To recreate the pre-change reader, use a disposable copy of the evaluated checkout. Verify the final implementation SHA-256 values in `locked_methods.json`, run the following commands in that copy and verify the resulting hashes against the pre-change entries. The restoration patch restores the reader, trust and identity projection versions evaluated in the pre-change arm. It preserves pre-existing work in the table router. Run the same manifest through this version first, then use the restored candidate checkout with `--replay-from` pointing to the new baseline result. The shared corpus or equivalent digest-matched packets must be available to both copies.

```bash
git apply --check docs/evidence/fulltext_gvf_20261130/restore_baseline.patch
git apply docs/evidence/fulltext_gvf_20261130/restore_baseline.patch
```

The pre-change and directly paired table-guard outputs each cover all 63 distinct union inputs. The table-guard run replayed 222 identical successful provider responses. Four calls used three new request payloads on KCNQ1 PMID 33141630. Across all 63 papers only that publication changed at the graded identity or count level. The table-guard reader removed 56 identities and added 19. All shared identities retained the same counts. Before the population-table guard, the router considered that paper's population-reference tables sufficient to end extraction early. After the change, the reader examined its full text. A separate first-candidate run used independently sampled provider responses on the initial panel, with exact response reuse for the 13 later strict-panel additions. `locked_methods.json` records the method and prediction digests.

## Source-verified numerators and identity checks

On the Amish KCNQ1 paper, the table guard led the raw reader to the Results sentence identifying p.T224M and reporting 124 carriers among 5,521 people. The structural trust gate still withheld its count because the study recruited from the population. The follow-up gate reads the recorded original full-text file, checks an explicit numerator and a larger human denominator in the same Results clause, and requires the variant scan to complete with a single compatible allele. The stored quote must match that source. A population-reference label, allele-scale count, cohort total, family count, competing variant, prior report, subgroup or genotype-only phenotype receives no exemption. A successful check releases only the carrier total. The evidence merger keeps its primary-source notation and quote, and the downstream paper-check composer preserves the field-specific trust decision.

On identical raw extractions and the same VariantFeatures state across all 63 papers, one count changed. The 50 count-audited cardiac papers went from 39/47 reported carrier totals with 36 exact and MAE 3.231 before the changes to 39/47 with 37 exact and MAE 0.051 after checking the source numerator. The intermediate table guard alone had 38/47 and MAE 0.053. The primary study's p.T224M / c.671C>T now carries 124, with affected and unaffected missing. The Danish publisher table retained its prior projection. A second run that rebuilt every SQLite database from raw JSON and a direct re-gate of copies of the previous databases agreed on all 503 paper-variant outputs. [Amish study](https://pubmed.ncbi.nlm.nih.gov/33141630/)

A separate VariantFeatures ablation tested the SCN5A single-amino-acid deletion against the frozen pre-change count gate. The verified Q1077del isoform coordinates recovered two broad-panel identities with zero additional unmatched predictions. Combining the numerator and identity changes yielded 266 matched variants, 52 unmatched predictions and 159 missed annotated variants on the broader cardiac panel, compared with 264, 89 and 161 before the changes. These are exploratory, source-inspected protocol revisions. The published prediction and evidence digests retain the intermediate comparisons.

## Public-catalog source attribution

The workbook in the Amish study labels Supplemental Table 9 “Variants within KCNQ1 exon 4 from ClinVar”. Its first spreadsheet header holds the caption, and subsequent header cells are `Unnamed`. The extractor now reads that form of caption and excludes explicitly external catalog identities from primary observations. A separate annotation, a clinical cohort column, or the paper’s own observed row is treated according to its source role. In a mixed table the reader checks an explicitly named study column against the target row, including zero versus a positive observation.

Across the union, one paper supplied this database-only table. The prior raw result contained 38 regex rows from it. The numerator-checked projection still displayed 18 count-free rows from the catalog. Re-running the full reader removed all 18 without losing the primary clinical variant or a trusted count. This comparison reused 223 provider responses, with two calls on the changed KCNQ1 paper. The original gate, numerator-only, isoform-only, combined, and catalog follow-up predictions have separate locks. The mixed-study-column control was re-run on all 63 papers with 225 exact response replays and zero live calls. It produced identical raw and trusted paper records, including the evidence quotes and locations. With all three additions the broader cardiac panel had 266 matches, 34 unmatched predictions, and 159 misses. On the 50 count-audited papers it had 262 matches, 93 unmatched predictions, and 33 misses under the full variant-list evaluation. The count-audited subset uses the 47 trustworthy carrier labels described above.

## Development replay

The six gene–PMID reads below were named in the existing development checklist or exercised its documented failure classes. They are outside the first frozen 51-paper roster. The comparison measures the deterministic Markdown reader on cached full texts. It records observed changes to source rows and count fields. It supplies no cohort-wide precision estimate. The input hashes, row counts and count-field changes are available in [development.json](development.json).

| Gene | PMID | Baseline rows | Final rows | Source reading |
| --- | --- | ---: | ---: | --- |
| KCNQ1 | 18452873 | 9 | 6 | Three rows named other genotypes in the table. |
| SCN5A | 18452873 | 9 | 4 | Five rows named other genotypes in the same table. |
| SCN5A | 16712702 | 9 | 9 | Two rows with the label “Polymorphism” now leave both phenotype counts missing. |
| BRCA2 | 24372583 | 20 | 20 | Two mutation-type cells had supplied an unaffected status. Both fields now remain missing. |
| SCN5A | 20129283 | 361 | 361 | The explicitly identified control table retains its prior rows and counts. |
| RYR2 | 26114861 | 0 | 0 | The Markdown component emitted zero rows in both versions. |

The table-only projection can still collapse distinct patient rows for the same identity. For RYR2 PMID 22677073, the full clinical reader retained two case identifiers each for p.Arg420Trp and p.Ser2246Leu. The table-only result counted one per identity.

The first candidate corrected caption and gene-column handling, bound a written genetic subtype to its own row, removed the fallback that read any trailing integer as a person count, and narrowed control-status reading. Inspection of the frozen cohort's extracted table rows subsequently exposed ancestry-stratified allele numbers and genotype counts being summed as carriers. The follow-up added a source-role guard to both deterministic table readers. The penultimate and final protocols have separate output records. The final shared phenotype reader also treats the standalone variant classifier “Polymorphism” as uninformative for affection status.

## Danish BRCA2 publisher table

PMID 26833046 was available as a separate publisher table. This diagnostic therefore contributes no full-paper score. The publisher grouped four columns under each gene with two header levels. The HTML converter now maps every cDNA label to the correct gene and column while retaining row labels. The deterministic table reader still produced zero variants because the alleles run across columns. The model-backed reader recovered the following values from the aligned Markdown. [Publisher Table 2](https://link.springer.com/article/10.1007/s10689-016-9875-7/tables/2)

| BRCA2 variant | Reported mutation carriers and raw reader | Reported unaffected and raw reader | Trusted carriers | Trusted unaffected |
| --- | ---: | ---: | ---: | ---: |
| c.6373delA | 94 | 55 | missing | missing |
| c.7008−1G>A | 20 | 9 | 20 | 9 |
| c.7617+1G>A | 127 | 80 | missing | missing |
| c.8474delC | 17 | 9 | 17 | 9 |

“Unaffected” refers to the table’s own ascertainment category. The reader left affected people missing on every row. The publisher tabulates cancer events separately. The standard trust gate classified the two larger founder cohorts as `population_count` and withheld their counts. The input HTML fragment has SHA-256 `769e79ad2a65288b5013ba605ee8dd8b9c55ba4c078b6ade38572f0438b57000`. Before the converter change the Markdown digest was `6ccc9c44aca2c679bba67708e86991836394242880f7b02a0f6174bc90c652d7`. After alignment it was `117d4cd398eb218881f6c5588b7e639a3d4f67cb4e84995d07001f7f155fba5a`.
