# GeneVariantFetcher — Technical Architecture

A deep dive into GVF's pipeline architecture, module responsibilities, and extension points.

## Evaluation boundaries

The [cardiac holdout](../benchmarks/carrier_holdout/README.md) separates evaluation
by publication across genes. `utils/carrier_holdout.py` checks membership using
a pinned manifest without loading outcome labels. Development jobs and recall
reports omit reserved articles. Production discovery and curation remain independent.

## Pipeline Overview

GVF is a multi-stage pipeline that transforms a gene symbol into a structured database of variants and patient data extracted from the biomedical literature.

The turnkey orchestrator in `cli/gvf_run.py` allocates one exact run directory
before invoking the automated workflow. An explicit resume directory takes
precedence over the environment, and a same-second new run gets a unique
suffix. The workflow receives that path directly; orchestration never infers
the new run from sibling directory modification times. Workflow exceptions or
an explicit failure result record a failed `RUN_STATUS.json` with exit 3 in
that directory; a missing database records exit 4. Failures before directory
allocation cannot produce a run-local status. The lower-level `gvf extract`
and `python -m cli.automated_workflow` also exit nonzero for failure results.

Extraction summary totals count actual variant-object rows. Model-authored
`extraction_metadata.total_variants_found` remains an advisory source field,
so malformed or inflated metadata cannot crash this summary or inflate its
row count. This does not change variant identities, count fields or scoring.

```
┌─────────────────────────────────────────────────────────────────────────────────┐
│                         GeneVariantFetcher Pipeline                              │
└─────────────────────────────────────────────────────────────────────────────────┘

INPUT: Gene Symbol (e.g., "KCNH2")
  │
  ├──────────────────────────────────────────────────────────────────────────────┐
  │ STEP 0: Synonym Discovery (optional)                                         │
  │   • NCBI Gene Database → gene aliases                                         │
  │   • Example: KCNH2 → ["HERG", "LQT2", "Kv11.1"]                               │
  └──────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 1: PMID Discovery                                                           │
│   • PubMind search → {gene}_pmids_pubmind.txt                                    │
│   • PubMed E-Utilities → {gene}_pmids_pubmed.txt                                 │
│   OUTPUT: {gene}_pmids.txt (merged, deduplicated)                                │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 1.5: Fetch Abstracts                                                        │
│   • PubMed E-Utilities (efetch)                                                  │
│   OUTPUT: abstract_json/{PMID}.json                                              │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 1.6: Filter Papers (Two-Tier)                                               │
│   Scope gate: deterministic non-human target-ortholog rejection (always on)      │
│   Tier 1: KeywordFilter (regex, fast) — ~50 clinical/variant keywords            │
│   Tier 2: InternFilter (LLM, provider-aware model) — relevance classification     │
│   OUTPUT: pmid_status/filtered_out.csv                                           │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 2: Download Full-Text (PMCHarvester)                                        │
│   Sources (priority order):                                                      │
│     1. PMC OA (Open Access) → JATS XML                                           │
│     2. Publisher APIs (Elsevier, Springer, Wiley) → XML/PDF                      │
│     3. Browser HTML fallback (when enabled)                                     │
│     4. Indexed copies (Unpaywall / OpenAlex / HAL) → verified article PDF        │
│   OUTPUT: pmc_fulltext/{PMID}_FULL_CONTEXT.md                                    │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 2.5: Data Scout (optional)                                                  │
│   • Identifies high-value data zones (tables, methods sections)                  │
│   • Creates condensed context for LLM extraction                                 │
│   • Wall-clock budget (SCOUT_SCAN_BUDGET_SECONDS, default 300): an exhausted     │
│     scan writes NO DATA_ZONES so extraction falls back to the full source        │
│   OUTPUT: scout_output/{PMID}_DATA_ZONES.md (a review aid: Step 3 does not       │
│     read that folder, only DATA_ZONES files beside the harvested source)         │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 3: Variant Extraction (ExpertExtractor; Azure staging route shown)           │
│   • Input: DATA_ZONES.md > CLEANED.md > FULL_CONTEXT.md > abstract               │
│   • Cheap paper census estimates variant/count ranges for escalation only         │
│   • Kimi routes candidate tables; deterministic parser extracts table rows         │
│     - Split parent count headers preserve phenotype children and sum the total      │
│   • Grok 4.3 runs primary full-text extraction when table parsing is insufficient  │
│   • GPT-5.4 / DeepSeek / Kimi verify compact claim cards for high-risk outputs    │
│   • Pre-scan: Regex scanner on FULL_CONTEXT.md (not condensed text)              │
│     - Detects concatenated gene+variant (HERGG604S, KCNH2A561V)                  │
│     - Unicode arrow normalization (→, ➔, ⟶)                                      │
│   OUTPUT: extractions/{gene}_PMID_{pmid}.json                                    │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 4: Aggregation                                                              │
│   • HGVS variant name normalization                                              │
│   • Variant deduplication on the normalized key                                  │
│   • Cross-paper evidence aggregation; never derives penetrance from counts       │
│   OUTPUT: {gene}_penetrance_summary.json                                         │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
┌──────────────────────────────────────────────────────────────────────────────────┐
│ STEP 5: SQLite Migration                                                         │
│   • Normalized relational schema                                                 │
│   • Exact structural cDNA breakpoints remain distinct behind broad exon aliases  │
│   • Indexed for efficient querying                                               │
│   OUTPUT: {gene}.db                                                              │
└──────────────────────────────────────────────────────────────────────────────────┘
  │
  ▼
FINAL OUTPUTS:
  • {gene}.db                       (SQLite database)
  • {gene}_workflow_summary.json    (run statistics)
  • {gene}_penetrance_summary.json  (aggregated data)
  • run_manifest.json               (execution metadata)
```

`gvf-run` is the current turnkey orchestrator. After migration it runs source
QC and source recovery (on by default), the additive recovery layers (inside
source recovery when that refreshes the DB, otherwise right after it), Step
3.45 figure-count adoption, VariantFeatures enrichment and false-positive
quarantine, the somatic-versus-germline check (Step 3.65), the default-on
per-fact trust gate and corpus sync, then reporting and optional review
publication. With `--no-source-recovery` the recovery
layers follow migration directly and source QC runs after the trust gate.
VariantFeatures remains warning-only for ordinary exploratory runs; collaborator
runs can make it mandatory with `--require-vf-enrich`, and publication always
requires both enrichment and quarantine. Publication also requires the exact
pinned PMID manifest and is refused after any failed stage. The older
`python -m cli.automated_workflow` entry point remains a lower-level
compatibility path; it is not registered as a `gvf` subcommand.

The final source audit issues a volunteer workbook for missing article bodies. `gvf manual-downloads` reconciles the run’s source files and saved workbooks, imports named returns into its harvest directory, and records converted sources for `refresh_run_db.py`. [Manual paper downloads](NEW_GENE_RUNBOOK.md#manual-paper-downloads).

Trusted evaluation projection includes a source-grounded structural description
when a structural class has no protein/cDNA display notation. Structural rows
must still have a canonical structural identity; this prevents generic prose
from entering the trusted surface while ensuring exact deletions and exon-level
events are not silently dropped at export.

Explicit PMID manifests bypass recall-oriented Tier 1/Tier 2 filtering, but not
the deterministic paper-scope gate. A title that explicitly names a non-human
ortholog of the target gene is rejected before harvest/model calls. If full text
reveals the same condition later, extraction writes
`paper_scope_exclusion_reason=nonhuman_target_gene_ortholog`; SQLite migration
persists it, source replay refuses it even when forced, and ClinVar, PubTator,
and figure recovery exclude the PMID and purge legacy evidence links while
retaining the paper/extraction metadata as an audit record.

Penetrance and phenotype partitions are source claims, not arithmetic outputs.
Extraction retains a penetrance percentage only when a verbatim source quote
contains that exact percentage and names the variant. Aggregation never computes
`affected / carriers`, and claim verification never completes an
affected/unaffected partition from diagnosis, enrollment, or subtraction.

One narrow deterministic exception derives phenotype counts from a complete,
variant-scoped patient table (`pipeline/patient_row_phenotype.py`). It requires
an unambiguous table-to-variant binding, an independently stated table population
and carrier total, unique contiguous patient IDs in either order, and explicit
symptom plus objective target-disease columns. Single-variant papers may bind a
generic spreadsheet caption such as `Sheet: Data` through the paper title;
multi-variant papers require the table caption itself to name the variant. A row
is affected when any selected cell is positive,
unaffected only when every selected cell is explicitly negative, and uncertain
when a selected cell is missing or unmapped without another positive. Exact
genotyped fatal cases reported outside an enumerated table may be added as
affected; other exact carriers outside the table remain uncertain. Every
extraction records a `patient_row_phenotype_v2` attempt outcome, including a
reason when the gate abstains. The emitted `phenotype_derivation` audit must close
the full partition; otherwise the exception abstains and the ordinary
no-inference contract applies.

A second code-owned exception runs immediately after it at the same success
boundary: the table-cohort projection (`pipeline/table_cohort_phenotype.py`).
For a code-parsed table row that holds one per-variant people count and no
phenotype value, it classifies the row's source table from the printed caption
(resolved from the source text when the parser kept only `Table N`, including
inline and wrapped caption lines and router table ids) and the count-column header. A
disease case-series count column becomes `affected` (`count_type = case`,
`unaffected` left null); a control cohort counted in people becomes
`unaffected` with a closed `affected = 0`; allele-unit control tables and every
family, carrier, phenotype-split, population, allele, functional, autopsy,
literature, case-versus-control, clinical-column, model-authored and per-person
row refuse. Control classification passes these same exclusions and requires
a people-count column; merely finding "control" does not certify a count.
The selected count header also passes clinical, negation, timepoint, population
and assay exclusions. Patient/proband headers require disease context in the
caption or column; an explicit case-count label retains its existing meaning.
Contradictory captions sharing an anchor refuse; duplicate identical captions
and empty anchors do not introduce ambiguity. Caption lookup is cached per
label for each extraction. Deterministic/router successes additionally record
`table_phenotype_coverage`: source hash, pre-guard supplied rows by field, and a
bounded list of labelled clinical-table candidates with source lines. This is
an incomplete heading/header heuristic, not a count mapper, trust decision or
model trigger. Replay it with `scripts/audit_table_phenotype_coverage.py`.
Values carry the `table_cohort_phenotype_v1` stamp, a
`phenotype_derivation` audit and `fact_provenance` rows; the always-on guard,
the trust gate and `refresh_run_db.py` treat the stamp as sourced, and model
output is scrubbed of it. `GVF_TABLE_COHORT_PHENOTYPE` (default on) switches the
lane; `GVF_TABLE_COHORT_PAPER_ASCERTAINMENT` (default off) enables the
sentence-level paper tier that reviewers judged to be the manufactured
partition the contract forbids; `GVF_TABLE_COHORT_TITLE_ASCERTAINMENT` (default
on since 2026-09-08) enables the title tier. When the paper's own title binds a
people noun to a disease ("Probands With Brugada Syndrome", "patients referred
for long QT syndrome"), a count table whose caption names no other cohort, or a
one-mutation-per-proband catalogue (the parser's implicit one carrier per row,
a mutation/variant noun in the caption, no roster wording, no clinical column,
exactly one carrier on the row) is projected onto `affected`; a caption that
itself names the disease case series certifies such a catalogue without the
title. Continuation headings ("Table 2. Continued") resolve to the table's
first printed caption and never compete with it. The fixed-width clinical
mutation parser labels an implicit one-proband row as such; archived rows that
carry the older "Coding Effect" label are read the same way. Every extraction records a
`table_cohort_phenotype_derivation` block with per-table role, tier, evidence
quote and per-row outcome. Each stamped row also records the phenotype counts
the ordinary guard would retain without this projection. Strip-mode replay
restores these audited prior values, preserving pre-existing control counts;
legacy stamps without this audit refuse reconstruction.

The deterministic Markdown parser separates variant annotations from patient
observations before inferring a one-person row. Population/prediction annotations
or clinical-classification metadata without a subject header cannot establish
that row grain; an unlabelled trailing numeric annotation cannot become a carrier
count. Explicit carrier/phenotype count columns remain eligible, and patient rows
can retain their carrier total alongside annotations. A per-variant column named
for one phenotype ("Unaffected", "Not affected", "Non-affected", "Healthy
carriers", "Phenotype-negative", "G+/P-", "Affected carriers") fills that field.
Any count column named for one phenotype ("Affected patients", "Unaffected
carriers") leaves the carrier total whenever the table prints a plain count of
the study's own carriers; counts of earlier reports (other cohorts, literature,
database, BIC/HGMD/LOVD entries) are never this study's carriers, in either
parser, so a people count such as "Affected families/patients (number)" stays
the carrier total beside them. A count cell that prints several numbers
("23/75", "1/2/12") gives no carrier count: the row abstains instead of taking
one carrier.

Row-level phenotype cells are read by one gold-free module,
`pipeline/phenotype_cells.py`, which both this parser and the table router
(`parse_routed_table`) call: `row_phenotype_columns` chooses the columns from
the headers alone, and `row_phenotype_status` reads all of those cells together,
so one row gets one status in both parsers. The explicit-unaffected header
vocabulary is shared the same way with the phenotype count guard. A column
counts only when it names this carrier's own phenotype, diagnosis, symptoms,
presentation, clinical features or own clinical/personal/cancer history, and
the parser has not mapped it to the variant, the gene or a count. Not read: a
bare "clinical"; course, outcome, notes, evaluation and test-finding columns
("ECG findings"); a "Medical history" of other conditions; what other reports
describe ("Other reported phenotypes"); the method of diagnosis; clinical significance or variant-classification columns (BIC,
ClinVar, ACMG, designation); testing criteria; genetic, molecular or prenatal
tests; columns about relatives, the kindred, a spouse or screening; and columns
wholly about age or sex. An explicit negative statement ("not affected",
"phenotype-negative", "asymptomatic") makes the carrier unaffected, and so does
a bare "no"/"none"/"neg"/"negative"/"absent" or "normal" under a header that
names the phenotype, the diagnosis or the affection status; under "Symptoms" or
"Clinical features" a bare negative is null, because a symptom-free patient can
still carry the diagnosis. Null as well: a negated, hedged or unexamined
negative ("not phenotype-negative", "presumed unaffected", "unaffected (not
examined)"); a negative beside a named condition or a measurement in any chosen
cell ("LQTS (asymptomatic)", "QTc 520 ms, asymptomatic"); classifications,
genotype, role and vital-status labels ("VUS", "obligate carrier",
"presymptomatic", "deceased"); missing-data placeholders (`nan`, "n.d.");
denied single findings ("no syncope"); course notes; the sex; and a Y/N answer
under a negatively worded header ("Asymptomatic (Y/N)"). A named condition
stays affected. A column dating this carrier's diagnosis or onset of a named
disease ("Age at diagnosis of LQTS", "Age of onset of breast cancer") counts as
affected only when the cell holds an age; a header that adds a censoring age
("or last contact"), a relative, a treatment or a life event is not such a
column, and blank, NA or anything else in the cell is no information.
Recognized classification columns preserve their source value (including conflicting
classifications); missing or misaligned classification cells remain uncertain.
This guard changes future regex extraction only; archived observations require
separate source-reviewed refresh and are not silently rewritten.

The vertical PDF-table parser applies the routed-table parser's cDNA
plausibility check (`table_router._implausible_cdna_reason`): a `c.` label past
the gene's coding sequence (the longest CDS over all of the gene's transcripts),
or a bare position the parser prefixed itself whose codon disagrees with its
protein change, is dropped and the row keeps its protein. Both parsers pair a
row's coding-DNA and protein changes once: by position when the cells list
equally many, otherwise by codon, so a lone cDNA joins only the protein at its
codon, the other alleles are emitted without it, and a bare number at no listed
codon is refused. One variant written in both notations in one cell is one
allele, and several names of one change in a cell (HGVS beside legacy BIC
numbering, the same change written twice, equivalent spellings) are one record,
so a row never yields more records than it has alleles.

Variant-paper provenance separates origin from corroboration:
`variant_papers.source_layer` is one primary enum, while
`observed_source_layers` is the ordered, de-duplicated set of every lane that
observed the link. Consumers use the primary for diagnostic stratification and
the observed set for membership questions such as figure-count adoption.
Legacy comma-joined rows are read origin-first and normalized on replay.

Run-manifest provenance uses a versioned combined extractor digest. Its code
component hashes executable Python tokens (comments and cosmetic whitespace do
not churn it); its configuration component hashes the allowlisted resolved
model/routing/scientific knobs. The manifest records both components, the
algorithm and Python minor, plus the pre-v2 raw-byte digest for historical
auditability. Runtime alias and reference assets are loaded from the owned
`gvf_data` package through `importlib.resources`.

## Module Responsibilities

### Core Pipeline Modules

| Module | Location | Responsibility |
|--------|----------|----------------|
| **CLI Entry** | `cli/__init__.py` | Typer app, command registration |
| **Turnkey Orchestrator** | `cli/gvf_run.py` | Current end-to-end orchestration, recovery, trust, corpus sync, and reporting |
| **Legacy Workflow** | `cli/automated_workflow.py` | Lower-level compatibility orchestration |
| **Pipeline Steps** | `pipeline/steps.py` | Individual step implementations |

### Discovery & Filtering

| Module | Location | Responsibility |
|--------|----------|----------------|
| **Discovery** | `gene_literature/discovery.py` | PMID collection from multiple sources |
| **PubMind Fetcher** | `gene_literature/pubmind_fetcher.py` | PubMind gene search (parses the HTML results page) |
| **PubMed Client** | `gene_literature/pubmed_client.py` | NCBI ESearch client: reads every hit (`retstart` paging; splits into PMID ranges past 9,999). Each read is held to the count measured before it, and the whole query to its first reply's count within 10. At most 1,000 HTTP attempts per query, retries included. A short read fails the query (`failed_queries`) instead of returning part of it. |
| **Synonym Finder** | `gene_literature/synonym_finder.py` | NCBI Gene synonym lookup |
| **Filters** | `pipeline/filters.py` | Keyword + LLM paper filtering |

### Harvesting (Full-Text Acquisition)

| Module | Location | Responsibility |
|--------|----------|----------------|
| **Orchestrator** | `harvesting/orchestrator.py` | Multi-source download coordination |
| **PMC API** | `harvesting/pmc_api.py` | PMID→PMCID conversion, PMC full-text XML, DOI and free-text status lookups |
| **Elsevier API** | `harvesting/elsevier_api.py` | ScienceDirect downloads |
| **Springer API** | `harvesting/springer_api.py` | SpringerLink + Nature downloads |
| **Wiley API** | `harvesting/wiley_api.py` | Wiley Online Library access |
| **Format Converters** | `harvesting/format_converters.py` | XML/PDF/DOCX → Markdown; dense PDF pages use a bounded PyMuPDF fast path before pdfminer layout sorting |
| **Table grid** | `harvesting/table_grid.py` | Shared by the PMC, publisher and browser converters: merged cells keep later columns in place, and separate numbers in one cell stay separate |
| **Table repair** | `harvesting/table_repair.py` | Finds a paper whose main tables have no rows and adds them from PMC, after download and before extraction; adds only. A dead end is noted in the paper. `INDEX` field `main_tables` holds the state (`present`, `missing`, `image_only`, `not_released`, `not_in_article`, `nothing_to_add`; blank for rows not synced since 2026-12-23) |

### Extraction & Analysis

| Module | Location | Responsibility |
|--------|----------|----------------|
| **Extraction** | `pipeline/extraction.py` | LLM-based variant extraction |
| **Prompts** | `pipeline/prompts.py` | LLM prompt templates |
| **Data Scout** | `pipeline/data_scout.py` | High-value zone identification |
| **Aggregation** | `pipeline/aggregation.py` | Cross-paper data combination |

### Utilities

| Module | Location | Responsibility |
|--------|----------|----------------|
| **Variant Normalizer** | `utils/variant_normalizer.py` | HGVS standardization |
| **Variant Scanner** | `utils/variant_scanner.py` | Regex pre-scan of full text, limited by `SCANNER_MAX_CHARS` (2,000,000 raw characters) and `SCANNER_BUDGET_SECONDS` (30 seconds in a killable worker). Oversized/timed-out/failed scans supply no hints; status and limits persist in extraction metadata, decision traces, and immediate `pmc_fulltext/variant_scan_audit/*.json` skip records. |
| **LLM Utils** | `utils/llm_utils.py` | OpenAI/LiteLLM interface |
| **SQLite Migration** | `harvesting/migrate_to_sqlite.py` | JSON → SQLite conversion |

## Data Flow Detail

### Stage 1: PMID → Text

```
Gene Symbol
    │
    ├─→ PubMind search ───────→ PMIDs (gene-variant focused)
    │
    ├─→ PubMed E-Utils ───────→ PMIDs (broader search)
    │
    └─→ Merge & Deduplicate ──→ {gene}_pmids.txt
                                    │
                                    ▼
                            Abstract Fetch (E-Utils)
                                    │
                                    ▼
                            abstract_json/{PMID}.json
                                    │
                                    ▼
                            Relevance Filtering
                            (Keyword + LLM tiers)
                                    │
                                    ▼
                            Filtered PMID list
```

### Stage 2: PMID → Full Text

```
Filtered PMIDs
    │
    ├─→ PMC OA Check ─────────→ JATS XML (if available)
    │
    ├─→ DOI Resolution ───────→ Publisher identification
    │       │
    │       ├─→ Elsevier API ─→ ScienceDirect XML
    │       ├─→ Springer API ─→ SpringerLink HTML/PDF
    │       └─→ Wiley API ────→ Wiley XML/PDF
    │
    └─→ Repository fallback ─→ Unpaywall / OpenAlex locations → HAL DOI search
            │
            ▼
    Format Conversion (XML/PDF/HTML → Markdown)
            │
            ▼
    Supplement Processing (Excel, Word, PDFs)
            │
            ▼
    {PMID}_FULL_CONTEXT.md (unified document)
```

`harvesting/repository_pdf_fallback.py` runs after failed publisher retrieval
and any enabled browser fallback, even if PubMed marked the article free, and
also covers unavailable/invalid PMC
bodies. `scripts/fetch_paywalled.py` uses the same fallback before Scholar.
Exact DOI metadata binds candidate URLs to the paper; the attached article's
title must match independently, excluding repository citation covers. It tries
alternate PDFs and repository landing links, retains PDF hashes and page text,
and writes ordinary FULL_CONTEXT/CLEANED/artifact inputs for corpus sync.
Recovered bodies explicitly carry incomplete supplement status; they are usable
for extraction but remain eligible for acquisition retries. This path makes no
model calls. Live source-only validation and limits:
`docs/evidence/repository_fallback_20260905/README.md`.

For a bounded publisher-only pass, `scripts/fetch_paywalled.py --api-only`
accepts a preverified PMID–DOI map. Use `--dry-run` to check routing.
Uncertain responses are held for inspection. The standard browser path
is unchanged. `scripts/fetch_pmc_oa_supplement.py` checks a named, locally
advertised file against PMC open-access version metadata before staging it.
The normal download asks the same public NCBI bucket first for every PMC paper
(`harvesting/pmc_oa_bucket.py`), then the APIs and publisher pages. A host that
answers 403 is not asked again for that paper. Papers left with missing files
carry `supplement_availability` in their artifacts record.
The corpus selector prefers a smaller table-bearing article only when it
preserves distinct prose and meets the same usability requirements.

`scripts/reader_source_screen.py` screens existing packets offline.
`scripts/partition_reader_release.py` keeps all genes for a flagged PMID
out of the new queue. `scripts/audit_reader_inventory.py` verifies historical
request and response bindings. `scripts/score_reader_jobs.py` scores one
completed frozen run. `scripts/score_reader_inventory.py` scores historical
v1 groups in separate gene databases and combines the exported rows.
The latter withholds projected control outcomes by default. These scoring
commands do not change the production adapter.

### Stage 3: Text → Variants

Extraction and SQLite migration share the protein-notation validator. It also
preserves explicit adjacent-position insertion shorthand such as
`p.1570-Phe1571insIle` as `p.1570_F1571insI`, keeping the verbatim source label.
The missing left reference residue remains unspecified; no cDNA allele or
count is inferred. Existing gene ownership, position, provenance and count
guards still apply. The same-response replay and fresh calibration are in
`docs/evidence/recall_campaign_20260905/README.md`.

Production-evaluation setup snapshots selected source text, metadata and local
figure/supplement/PDF assets in each run. `GVF_FROZEN_SOURCE_MANIFEST` is allowed
only with gold-free execution; staging verifies every listed asset hash and
fails on missing or altered inputs. It skips initial harvesting and prior-run
source substitution. PubMed metadata and downstream preprocessing remain
ordinary pipeline steps, so `rebind_production_sources.py` still records the
actual extraction rendering before locking. Ordinary production cache and
incomplete-supplement retry policy are unchanged.

```
{PMID}_FULL_CONTEXT.md
    │
    ├─→ Variant Scanner ──────→ Pre-detected variant patterns
    │   (runs on FULL text)      - Concatenated: HERGG604S, KCNH2A561V
    │                            - Unicode arrows normalized (→, ➔, ⟶)
    │
    ├─→ Data Scout (optional)─→ scout_output/{PMID}_DATA_ZONES.md
    │                           (condensed sections for review; not read by extraction)
    │
    └─→ ExpertExtractor ──────→ LLM extraction
            │                   (provider-aware model cascade)
            │
            ▼
    Structured JSON extraction
    {
      "paper_metadata": {...},
      "variants": [
        {
          "protein_notation": "p.Gly628Ser",
          "cdna_notation": "c.1883G>A",
          "clinical_significance": "pathogenic",
          "penetrance_data": {...},
          "functional_data": {...}
        }
      ],
      "extraction_metadata": {...}
    }
```

### Stage 4: Variants → Database

```
extractions/{gene}_PMID_*.json
    │
    ├─→ Variant Normalization ─→ Standardized names
    │   (frameshift, nonsense, protein notation)
    │
    ├─→ Normalized key ────────→ Variant deduplication
    │   (create_variant_key; no fuzzy matching)
    │
    └─→ Aggregation ───────────→ {gene}_penetrance_summary.json
            │
            ▼
    SQLite Migration
            │
            ▼
    {gene}.db (normalized relational schema)
```

## External API Integration

### API Rate Limits & Authentication

| API | Auth Required | Rate Limit | Notes |
|-----|---------------|------------|-------|
| **PubMed E-Utils** | Email (key optional) | 3/sec (10/sec with key) | NCBI_EMAIL required |
| **PubMind** | None | Courteous use | Variant-focused search |
| **PMC OA** | None | 3/sec | Free full-text |
| **Elsevier** | API key | 5/sec | Requires registration |
| **Springer** | API key | Variable | Free for researchers |
| **Wiley** | API key | Variable | TDM agreement needed |
| **Unpaywall** | Email | 100k/day | OA link resolution |
| **LLM provider** | API key | Per plan | One provider required for extraction — Azure AI, Anthropic, or OpenAI |

### Configuration Surface

GVF has two authoritative configuration surfaces:

- `config/settings.py` contains typed, validated fields and provider/model
  resolution.
- `.env.example` documents direct environment reads in runtime modules and
  operator scripts, including defaults and behavioral consequences.

`tests/unit/test_env_documentation.py` scans shipped Python with the AST and
fails when a direct environment read appears in neither surface. This prevents
an undocumented stale shell value from silently changing paper selection,
source policy, recovery, or scoring acceptance.

### Model Provider And Reasoning Effort

`config/settings.py` resolves the effective model for each stage. The selected
provider (`Settings.select_model_provider`) is an explicit `MODEL_PROVIDER` as
given; otherwise the provider whose credentials are the only complete set
configured (Azure needs its key and its endpoint; documented example values
count as unset); otherwise Anthropic. For each stage (`Settings._stage_default`)
the stage's own model variable wins; otherwise the stage keeps its long-standing
default while that default's provider has credentials; otherwise the selected
provider's default applies. A configuration with several keys therefore
resolves as it always has, and a single key, explicit or not, serves every
stage: OpenAI defaults are `gpt-4o-mini` for Tier 2 and the table router and
`gpt-4o` for adjudication, vision and count recovery, and with Azure alone the
full-coverage walk and figure vision use the GPT-5.4 deployment
(`AZURE_DEPLOYMENT_GPT54`) as Tier 2 does. `get_settings()` initializes the
runtime first, so the repo `.env` and `GVF_EXTRA_ENV_FILE` select the same
provider in every process. Set `MODEL_PROVIDER=azure` to use the measured Azure
staging route below. The `gvf-run` doctor (Step 1) logs the provider, the
reason it was selected and every stage's model, judges the stages this
invocation actually runs (`--skip` tokens, `--pmid-file`, source recovery,
`--full-coverage`, LLM or hybrid extraction triage), and stops the run when a
stage that will run has no credentials for its model's provider; it records a
run warning for a running stage whose default Azure deployment no
`AZURE_DEPLOYMENT_*` variable names, and the parked per-paper final check,
which skips itself when unreachable, is recorded as not run instead. The
lower-level `gvf extract` checks the model of each stage it runs the same way;
`--model-provider` chooses explicitly.
A separate final per-paper sniff test with GPT-5.6 Sol at `xhigh` (Step 3.8) is
retained but parked/default-off. When enabled, it records exact fact/field findings and does not
replace routine Tier 2 or mutate extracted counts. Step 3.9 deterministically
composes source-verified, objective contradictions into a field-level trusted
projection. Weak unsupported-count findings remain advisory. Sonnet/Opus are
reserved for optional exception-adjudication and
hard-case escalation over compact claim cards.

Measured Azure staging routing:

| Stage | Model |
|-------|-------|
| Tier 2 triage | `azure_ai/gpt-5.4` (`azure_ai/gpt-5.4-nano` only if deployed on the same endpoint) |
| Cheap paper census | deterministic regex/table/count pass; stored as `extraction_metadata.paper_census` |
| Table routing | `azure_ai/Kimi-K2.6-1`; falls back on empty/bad routes |
| Tier 3 extraction | `azure_ai/grok-4.3` |
| Internal claim QA/debate | `azure_ai/gpt-5.4`, `azure_ai/DeepSeek-V4-Pro`, `azure_ai/Kimi-K2.6-1` |
| Final per-paper sniff test (Step 3.8) | `azure_ai/gpt-5.6-sol` at `xhigh`; **PARKED — default off since 2026-07-26** (cost/latency not justified by measured effect). Code and tests retained; revive with `PAPER_FINAL_CHECK_ENABLED=1` *and* `PAPER_FINAL_CHECK_GATE_ENABLED=1` |
| Final-check trust composer (Step 3.9) | Deterministic; **PARKED with Step 3.8** (alone it can only refuse stale findings and fail acceptance). When enabled: source-verified objective count/phenotype contradictions only; weak unsupported-count findings stay advisory and raw counts stay unchanged |
| Optional exception-adjudication queue | `FINAL_ADJUDICATOR_MODELS` (`anthropic/claude-sonnet-5` by default) |
| Optional hard-case escalation | `FINAL_ARBITER_MODEL` (`anthropic/claude-opus-4-8` by default) |

The paper census is deliberately approximate. It produces ranges for variant
rows, unique variants, carriers, affected, and unaffected counts plus risk flags
such as denominator-like columns or missing table bodies. These values are never
used as extracted facts. They only raise review priority, trigger targeted
fallback, and help the adjudication dashboard explain why a paper or claim was
escalated.

OpenAI-style reasoning models expose a reasoning-effort knob. GVF can set it per
pipeline stage through environment variables. Routine-stage efforts default to
unset; the canonical Step 3.8 per-paper check defaults to `xhigh`:

| Variable | Stage |
|----------|-------|
| `TIER2_REASONING_EFFORT` | Tier 2 relevance filtering in `pipeline/filters.py` |
| `TIER3_REASONING_EFFORT` | Tier 3 extraction and compact claim adjudication in `pipeline/extraction.py` |
| `TABLE_ROUTER_REASONING_EFFORT` | Clinical table classification in `pipeline/table_router.py` |
| `VISION_REASONING_EFFORT` | Figure and pedigree extraction in `harvesting/figure_text_extractor.py`, `harvesting/figure_variant_reader.py`, and `pipeline/pedigree_extractor.py` |
| `PAPER_FINAL_CHECK_REASONING_EFFORT` | Parked final per-paper sniff test in `pipeline/paper_final_check.py` (`xhigh` when enabled) |
| `PAPER_FINAL_CHECK_GATE_ENABLED` | Enable exact, source-quoted final-check fact/field trust composition (default `false` — parked with `PAPER_FINAL_CHECK_ENABLED`); weak/unsupported-only reasons remain advisory |
| `PAPER_FINAL_CHECK_GATE_MIN_SEVERITY` | Minimum applied severity (`high` by default) |
| `PAPER_FINAL_CHECK_GATE_REQUIRE_SOURCE_GROUNDED` | Keep DB-only flags advisory (default `true`) |
| `FINAL_ADJUDICATOR_REASONING_EFFORT` | Optional exception-adjudication queue when overridden to an OpenAI-style model |
| `FINAL_ARBITER_REASONING_EFFORT` | Optional hard-case queue when overridden to an OpenAI-style model |

Valid values are `none`, `minimal`, `low`, `medium`, `high`, and `xhigh`; `max`
is accepted by GVF as an alias for `xhigh`. This compatibility mapping mattered
in the Luna shadow: the tested Azure deployment rejected literal `max` and
reported `xhigh` as its maximum accepted value. Validation lives in
`config/settings.py`.
Chat-completions calls use
`utils/llm_utils.build_reasoning_effort_kwargs`; Responses API calls use
`utils/llm_utils.build_responses_reasoning_param`. Both helpers no-op for models
without an OpenAI-style effort knob.

`gpt-6-astra` and `grok-4.6` are explicit effort-capable deployments. Both map
`none`/`minimal` to `low`; the existing `max` alias still means `xhigh`, not a
literal provider `max`. Both translate `max_tokens` to the documented
reasoning-inclusive `max_completion_tokens`. Astra chat requests also omit
sampling/log-probability parameters. Its local
output ceiling is 64,000 tokens, including reasoning. Grok 4.6 has a separate
32,000 local output ceiling; older Grok models retain 15,000. These are GVF
request policies, not provider limits. Since 2026-10-17 `grok-4.7` (32,000;
accepts `minimal`) and `gpt-6.1-sol` (64,000; `none`/`minimal` map to `low`)
are routed the same way so an arm can request them; neither has a scored GVF
arm, and the token-limit and allow-list rows are the only change. The SDK allow-list explicitly preserves
`reasoning_effort` for the new names: LiteLLM otherwise silently drops it under
`drop_params=True`. Transport tests inspect the actual SDK HTTP request, beyond
the pre-SDK trace. Astra figure/pedigree calls use the Responses API path;
that routing has offline coverage, not a new-model vision accuracy result.

Optional process-environment `AZURE_AI_MODEL_ROUTES` maps deployment names to
their own HTTPS `/openai/v1` endpoint and key-variable name. Unlisted stages
stay on the original Azure resource. See [API keys](API_KEYS.md) for setup.
The opened calibration in `docs/evidence/model_routing_20260906/` tests these
model configurations; support alone does not promote either to a default.
The subsequent [bounded-reader test](evidence/model_followup_20260906/README.md)
verifies a live Grok SDK request and paired Astra low/medium source packets.
Grok's intermittent earlier timeouts are not explained solely by cap spelling.
Research-only strict-schema roster probes preserve source identifiers; derived
packet counts still require whole-paper cohort/endpoint reconciliation before
production integration.

The subsequent [Astra value diagnostic](evidence/astra_value_20260906/README.md)
does not justify adding Astra to the regular protocol. Its apparent unique
answers against timed-out Grok 4.6 requests are already in the retained Grok 4.3
baseline or use a different cohort/endpoint. Availability and numeric agreement
remain separate from incremental accepted counts. The existing count-recovery
transport normally allows 1,200 seconds and an 8,192 completion-token cap; the
diagnostic's initial 180-second/4,096-token strict-schema package is not that
production configuration. Keep automatic routing and the literal validator
unchanged until the derived-count acceptance gate passes.

Treat reasoning effort as a secondary lever. Source acquisition, supplement
folding, extraction logic, and matcher behavior usually move recall more than a
non-default effort value. Change one stage at a time and re-score before keeping
the setting.

Before a long run, verify that the active Azure endpoint serves the Azure
deployments the stage models resolve to, the vision model included:

```bash
.venv/bin/python scripts/smoke_azure_models.py --include-final
```

### LLM execution and decision traces

`gvf-run` configures `utils/llm_trace.py` for the **whole run lifetime** — not
just extraction — so post-extraction stages (count recovery, per-paper final
check, claim verification) are traced on every path, including `--skip extract`.
The recorder preserves exact textual requests, secret-safe parameters, provider
response envelopes, timing/usage, errors, and provider-exposed reasoning
*content* (token counts are reported separately and never imply exposed
reasoning). Scope is thread-local, which is what keeps the ~20 concurrent Tier-2
filter workers that share one filter instance from cross-attributing one paper's
evidence to another. Decision events carry `accepted_response_trace_id`,
`discarded_trace_ids` and `attempt_trace_links`, so retries, JSON repairs, parse
failures and fallbacks are distinguishable from the accepted response.

Run isolation matters because a `--skip extract` run reuses an older run's
directory: it writes to `llm_traces_<gvf run id>/` and its own report file, and a
manifest rebuild refuses to relabel another run's records. Integrity is reported
at one of three honest levels (`generated_now` / `write_time_verified` /
`locked`) by cross-checking each record against the write-time digest in
`trace_index.jsonl`.

The extraction-blinded paper evaluation applies a stronger integrity contract:
route, route-decision, extraction, and final-decision traces are required for
every paper, hashed into `llm_traces/trace_manifest.json`, and locked (together
with `trace_index.jsonl`) before gold scoring. `utils/llm_trace_html.py` renders
those same records into the self-contained `llm_trace_report.html` per-paper
browser timeline — with a route-coverage panel, bounded embedded bodies, and an
explicit omissions list; `scripts/build_llm_trace_html.py` is a thin CLI over it.
The benchmark hashes and locks that report before gold scoring as well. See
`docs/LLM_TRACING.md`.

### Compact count-claim verification

`pipeline/claim_verifier.py` verifies one count-bearing variant against a small
source evidence card and fails closed field by field. GPT-5.6 at `xhigh` gets a
64k output allowance because hidden reasoning consumes that budget before the
small JSON response; ordinary efforts/models retain the 2.5k budget. Evidence
routing expands one-letter/three-letter protein aliases and centers excerpts on
the variant mention when a converted paper collapses a long paragraph onto one
line. Generic `total - affected = unaffected` completion is disabled for
card-aware verification because nested cohorts can have genotyped people who
never entered phenotype follow-up.

The verifier currently runs inside `ExpertExtractor`, before downstream figure
and recovery layers settle. The next production change is to apply the same
compact, risk-ranked check after all layers merge; until that is measured, Luna
use here remains a shadow/evaluation route.

Adjudicated count gold is resolved centrally by `utils/gold_standard.py`.
`gold_v2_status` is an exact closed vocabulary: any unknown value raises rather
than silently dropping a row. A populated status makes all three `gold_v2_*`
fields authoritative, including explicit nulls, and exclusion states remove the
row consistently from the paper evaluator, general comparison scorer, and
claim-verification pilot.

### Evaluation identity provenance lanes

Registry-created production evaluations lock three disjoint identity views
before opening gold. The primary `papers[].variants` view admits only stable
paper origins (`llm_text`, `llm_table`, `regex_text`, `regex_table`, `figure`).
ClinVar/PubTator citation-linked identities remain locked separately as
`external_linkage_variants`; only the secondary `linkage_assisted` diagnostic
unions them with paper identities. Ambiguous `mixed`, `manual_or_legacy`, and
unknown origins are retained as `unattributed_variants` but contribute to
neither score. A database citation therefore cannot count as finding an
identity in a paper, and origin-quality debt stays visible rather than silently
lowering or raising recall.

The mixed-gold regression registry covers every named-variant gold attempt in
an explicit inventory and assigns each source-available attempt once across
deterministic, article-atomic tranches. The original 29-tranche `mixed_gold/`
suite was superseded after its tranche 02 by the 11-tranche
`mixed_gold_continuation_120/` registry, which owns the current counts.
Protocol comparisons are
paired on the same PMID clusters; gold provenance is reported separately, and a
tranche becomes calibration as soon as its score informs a change. The registry
preregisters candidate-minus-baseline recall and precision thresholds plus a
deterministic, one-sided PMID-cluster bootstrap; `run_eval.py compare` applies
that rule. Score refuses any answer-key path or digest other than the one pinned
in setup, and the lock binds each production run's observed gold-free status.

### Figure counts and the pedigree lane (Step 3 figures, Step 3.45)

The figure recovery layer (`scripts/extract_figure_variants.py`, launched by
`scripts/recall_recovery/run_all_layers.py`) reads figure images for variant
identities and packs any counts it sees into `variant_papers.additional_notes`.
A harvest with no figure images is a successful pass that reads nothing. With
`EXTRACT_PEDIGREES` on, an image whose caption names a pedigree, kindred, family
tree or segregation goes to `pipeline/pedigree_extractor.py` instead of the
variant reader. The model transcribes each person (symbol, printed genotype
evidence) and the figure's own legend; code decides what counts. Only a person
whose own genotype evidence shows the variant is a carrier: non-carriers,
untested relatives and obligate, inferred or presumed carriers count for
nothing, whether a printed label or the legend says so. A carrier is affected or
unaffected only where the legend (a key drawn in the image, or text found
verbatim in the caption) gives that status to that person's own symbol; a symbol
the legend does not describe, one it defines two ways, or one carrying a question
mark stays uncertain, and a status count of zero is kept only when no carrier's
status is uncertain. A family's counts attach, under the `pedigree` key of
`additional_notes`, only to a variant that the caption or pedigree names with no
other variant beside it and that the paper's text or tables already carry; a
pedigree never creates a variant, and an image or family read twice counts once.
Each stored roster carries `PEDIGREE_ROSTER_VERSION`: Step 3.45 adopts none
counted under another version, and the figure pass re-reads a cached report
whose rosters carry one. A cached per-PMID report is otherwise reused across an
`EXTRACT_PEDIGREES` change when the lane routes none of the paper's images, and
re-read in full when it routes any.

Step 3.45 (`pipeline/count_repair.py`) adopts figure counts into NULL fields
only. A pedigree roster is recounted from its people and adopted only when every
count the row already holds agrees with it, and only when the figure reader's
own counts for the row do too. Each adopted field then gets a code-owned
corroboration audit against the paper's non-figure text (body, tables,
captions; never the vision-derived `## FIGURE IMAGE TEXT` section):
`same_count_in_text` when the count-recovery literal validator finds the same
integer in the same role for the same variant, or, for a pedigree's affected or
unaffected count, `pedigree_partition_text_carriers` when the roster's carriers
split exactly under a legend that defines both statuses and the text states the
roster's carrier total. A carrier total alone corroborates carriers only; two
model reads that agree corroborate nothing. A statement binds to the variant
only when its variant scan completed and every variant it names is this one: an
unmatched notation of the kind the variant itself carries, such as another
change at the same residue, rejects it, and a notation of the other kind (a `c.`
change beside a variant stored only as protein, or the reverse) names the
variant only when its change gives the variant's amino-acid change at that
codon, written directly beside the variant's own notation when that depends on a
base neither states. A scan that timed out or failed binds
nothing, and each record counts its statements' scan statuses in
`variant_scans`. The audit runs on every fill and its
record (rule, quote and locator, or the reason it failed) is always stored in
`count_provenance` as `{field}_corroboration`. Promotion is opt-in:
`FIGURE_COUNT_PROMOTION_ENABLED` (default off). Only when it is on is a
corroborated field stamped `figure_count_corroborated`, and the trust gate
(Step 3.7) reads the setting again: it lets a stamped field into the trusted
projection only while promotion is on for that gate run and the field's audit
record is of the current audit version (`figure-corroboration-v3`), so a
database stamped by an earlier run is masked again when re-gated with promotion
off. Otherwise every figure fill stays masked, as before the audit existed.
`trust_rule_version` records the audit version, the somatic-label rule version
and whether promotion was on. Step 3.45
logs whether promotion was on and how many fills it audited, corroborated and
promoted.

Measuring promotion costs nothing once run databases are available; no single
script does it. For each opened lock, work on two dereferenced copies of the run
directory (`cp -RL <lock> <copy>`; `production_runs` is a symlink), `off` and
`on`, never on the lock itself:

1. In each gene's active DB, undo Step 3.45 from its own log, one statement per
   field: `UPDATE penetrance_data SET total_carriers_observed = (SELECT
   l.previous_value FROM count_repair_log l WHERE l.penetrance_id =
   penetrance_data.penetrance_id AND l.field = 'carriers') WHERE penetrance_id
   IN (SELECT penetrance_id FROM count_repair_log WHERE field = 'carriers');`,
   repeated for `affected`/`affected_count` and `unaffected`/`unaffected_count`,
   then `DELETE FROM count_repair_log;`.
2. Replay Steps 3.45 and 3.7 against the copy's own frozen text (its sibling
   `pmc_fulltext/`, never the shared corpus): `.venv/bin/python -c "import sys;
   from pathlib import Path; from pipeline.count_recovery import
   make_source_resolver; from pipeline.count_repair import apply_count_repair;
   from pipeline.trust_gate import apply_trust_gate; db = Path(sys.argv[1]);
   print(apply_count_repair(db, promote_corroborated=sys.argv[3] == 'on',
   source_for_pmid=make_source_resolver(sys.argv[2], [db.parent /
   'pmc_fulltext']))); apply_trust_gate(db, figure_promotion=sys.argv[3] ==
   'on')" <GENE>.db <GENE> on|off`. Fills
   whose `variant_scans` holds a status other than `complete` were not fully
   audited: check `figure_fields_scan_incomplete` in the printed summary and
   rerun those copies before comparing.
3. Project each copy with `benchmarks/codex_paper_eval/db_to_predictions.py
   --run-dir <copy> --production-root <copy>/production_runs --trust-mode trusted
   --identity-mode trusted --paper-primary --out <copy>/predictions.json`, score
   it with `scripts/phenotype_value_precision.py --run-dir <copy>`, and compare
   trusted affected and unaffected exact/supplied between `on` and `off`.

### Additive count recovery (Step 3.55, default OFF)

Most other count stages are *subtractive*: `carrier_guard` NULLs implausible
counts, `count_outlier_guard` clears statistical outliers, `count_classifier`
refuses counts whose provenance is not per-variant. Step 3.45
(`pipeline/count_repair.py`) does fill NULL fields, but only with counts a
figure lane had already read (above). `pipeline/count_recovery.py`
is the only stage that **fills** a count no reader ever emitted — measured
on the locked 48-paper set, production left `total_carriers_observed` NULL on
58.4% of the gold variants it had correctly identified.

Contract:

- **Fill only.** It asks only about variants already stored for the paper, and
  writes only into NULL columns. An existing count is never overwritten.
- **Reasoning-safe budget.** GPT-5.6 `xhigh` calls receive a 64k output allowance;
  other efforts retain the 8192 recovery budget. A 2-paper Luna probe showed
  broad gap filling was low-yield on the fixed set (0/162 completed gaps), so
  this stage remains default OFF.
- **Paper-derived only.** ClinVar/PubTator linkage-only variants are excluded by
  default (`--include-linkage-rows` is an inspection mode), because asking for a
  count the paper never states is meaningless.
- **Quote-grounded, role-proven.** Every accepted value needs a verbatim quote
  from the source text the model actually saw, which locally binds the number to
  the requested variant *and* proves a per-variant role. Denominator grammars
  (`X of Y`, `X/Y`, `among Y`, `N cases of <phenotype>`), allele counts,
  population frequencies, family counts and measurements are rejected in both
  the prose and table branches; prose with two or more candidate integers fails
  closed unless the requested one carries an explicit carrier label locally. The
  model also declares a structured `count_role`, and a non-per-variant
  declaration is a veto.
- **Role into the trust path.** Accepted values write `count_role` +
  `evidence_locator` into `variant_papers.count_provenance` (merged, so a stale
  `cohort_total` cannot spuriously fire `count_is_total`) and land as
  `trust_tier='quarantine'`; trust-gate rule `recovered_count_unverified` (tg4)
  keeps any recovery-sourced count without a proven role quarantined. Step 3.55
  **refuses** to run when `--skip trust-gate` is in effect.
- **Durable and reversible.** The DB is copied to `*.before_count_recovery.db`,
  each paper commits under its own `SAVEPOINT`, and every write is logged to
  `count_recovery_log` with quote, role, locator, model and effort.
- **Auditable.** Each batch runs in a `count_recovery` trace scope and emits a
  `count_recovery_decision` event.

`COUNT_RECOVERY_ENABLED` stays **off** until a clean v2 measurement from
untouched baseline DB copies shows it improves count recall without an
unacceptable MAE or attribution regression (see `TASKS.md`).

### Gold-free trust gate (Step 3.7) and traceability

Before the LLM final check, a deterministic **gold-free** gate
(`pipeline/trust_gate.py`, rule generation **tg10**) soft-quarantines
structurally-implausible counts into a two-tier (`trusted` / `quarantine`)
projection. It **never** deletes a row or NULLs a raw value — quarantined fields
are only masked from the trusted projection the scorer/report read by default,
and can be re-tiered after a rule change. Rules are gene-class-agnostic so they
transfer from cardiac missense to BRCA case-control:

| Reason | Fires when |
|--------|-----------|
| `arith_inconsistent` | affected+unaffected+uncertain exceed the total, a fully-specified partition ≠ total, or any count is negative |
| `negative_count` | any carrier/affected/unaffected/uncertain < 0 |
| `count_is_total` | the "carrier" count is really a cohort denominator / screened-N |
| `family_count_not_carrier` | the carrier count's declared type is `family_count` (families, not individuals) — masks **only** `total_carriers` |
| `population_count` | population allele magnitude (gnomAD/MAF label, or above the population ceiling) |
| `population_phenotype_unverified` | The study's Results verify how many participants carried this allele out of a stated population. The source check admits that carrier numerator. The gate continues to mask phenotype counts under this population rule. |
| `paper_outlier` | carrier count is a wild within-paper outlier (median × k, >50 absolute), unless the exact fact is an explicitly labelled per-variant cell from the code-owned deterministic table parser, or the gate itself finds the count in the paper's source file as one cell of the variant's own table row, under a people-count header, with at least three non-outlier counts of the paper in the same column (`pipeline/source_row_count.py`); prose-derived and unlabelled counts, and a column the model merely declares, remain eligible for quarantine |
| `study_type_mismatch` | clinical carrier counts from a review/functional/GWAS paper |
| `implied_unaffected_zero` | a *derived* unaffected=0 (affected=total, zero not sourced) in an affirmatively cohort/biobank/case-control/family-cascade study — masks **only** the unaffected field; dormant on proband/unknown-design papers |
| `recovered_count_unverified` | a count written by Step 3.55 whose provenance does not name the per-variant role for the field it filled — recovery lands rows as `quarantine` on purpose, so this gate is what *promotes* them |
| `figure_count_unverified:<field>` | Step 3.45 filled that field from a figure reading (the figure reader or a pedigree roster) and did not promote it: promotion is off (the default) or the corroboration audit found no non-figure text supporting it (`{field}_source = figure_count_repair`) — masks **only** the named field |
| `somatic_observation` | Step 3.65 labelled the observation tumour-only: its own evidence explicitly says the variant was somatic, or found in tumour material and not in the same patient's normal sample, and carries no germline, familial, blood/saliva or segregation signal — masks every count field |

Each reason maps to the count fields it masks (`REASON_FIELDS`); most mask the
whole fact, `implied_unaffected_zero` masks only `unaffected`,
`family_count_not_carrier` only `total_carriers`, and
`figure_count_unverified:<field>` only the field it names. The scorer reads
`penetrance_data.field_trust` per field (`cli/compare_variants.py`), falling back
to the row-level `trust_tier` when field masks are absent.

**Somatic versus germline (Step 3.65).** `pipeline/somatic_germline_qc.py`
labels every `penetrance_data` row `somatic`, `ambiguous`, `germline` or
`unknown` and stores the label and matched phrases in `origin_label` /
`origin_evidence`. It runs for every gene and reads only that observation's own
evidence. A count fact belongs to the extracted record that wrote it, and that
record's quote, location and table caption are read for a row only when the
record belongs to that row alone: a value shared with another observation of
the same variant in the same paper never carries a record to it, and a record
consistent with several observations is read for none of them. The
variant-paper key quotes, the per-cell facts and the individual records are
read only when the row is the variant's sole count observation in the paper.
`somatic` requires a sentence that states the variant is somatic ("somatic
mutation", "was somatic", "tumour-specific variant"), or that it was found in
tumour material and not in the same patient's matched normal or germline
sample. A negation, hedge or question withholds the statement when it sits in
the same statement, or in another statement of the sentence that concerns the
origin or refers back ("but no matched normal was available"); a doubt about
something else ("; no additional variants were identified") does not, and a
stated aim withholds only what follows it ("To confirm the somatic origin,
..."). The evidence must also carry no germline, constitutional, familial,
blood/saliva or segregation signal. Detection in tumour material or ctDNA alone, tumour-only
testing, absence from population controls ("absent from normal controls"),
database or literature reports (COSMIC), a statement about another gene's
variant, "endomyocardial biopsy", a cell line, "tumor necrosis factor" and loss
of heterozygosity never make an observation somatic. Only `somatic` is masked;
`ambiguous` (somatic and germline evidence together) and `unknown` keep their
counts. A failure clears earlier labels first, so the gate masks nothing for
it, and is recorded as a stage failure; a trust-gate failure after the check
labelled any observation `somatic` is also a stage failure, because the gate is
what masks those counts (any other trust-gate failure is a warning). `--skip
somatic-check` leaves earlier labels in place. The run summary reports how many
observations were masked and how many flagged ambiguous. The term-presence
classifier behind `scripts/apply_somatic_germline_qc.py` remains a screening
estimate and is not used by the pipeline.

**Traceability.** `variant_papers.source_notation` stores the verbatim variant
string as written in each paper (before normalization), captured from the LLM
schema and the deterministic regex-table parser, so a curator can trace a
normalized ID back to the source and catch normalization errors. Migration also
copies canonical table `source_ref`, `row_label`, and `column_ref` locators into
`fact_provenance`; Step 3.7 binds the exact carrier fact by variant, PMID, and
value before applying the table-cell exception. Older databases retain the
conservative `variant_papers` source-layer/location fallback.

**Design-aware discovery.** PubMed discovery includes a dedicated
penetrance/segregation/cascade/unaffected-carrier query lane
(`gene_literature/discovery.py`), and extraction priority scores that signal
(`pipeline/extraction_priority.py`), so carrier-first penetrance cohorts are not
out-prioritized by high-volume patient-first case series.

### Retry & Circuit Breaker

GVF retries with tenacity decorators defined in `utils/retry_utils.py`:

```python
# API calls: 3 attempts, exponential backoff between 1 s and 10 s
api_retry = get_standard_retry_decorator(max_attempts=3, ...)

# LLM calls: 8 attempts (LLM_RETRY_ATTEMPTS), jittered exponential backoff
llm_retry = retry(
    stop=stop_after_attempt(8),
    wait=wait_exponential_jitter(initial=4.0, max=60.0, exp_base=2.0, jitter=10.0),
    ...
)
```

Circuit breakers prevent cascading failures:
- Skip extractions on files < 500 chars
- Skip files with < 30% alphanumeric content
- Timeout extraction after 1200 seconds

## Checkpoint/Resume System

The automated workflow records its progress in a checkpoint file. Nothing reads
it back: resuming a run reuses on-disk outputs through `--resume-dir` /
`GVF_RESUME_DIR`. The recorded steps:

```python
# Pipeline steps (in order)
class PipelineStep(str, Enum):
    PENDING = "pending"
    DISCOVERING_SYNONYMS = "discovering_synonyms"
    FETCHING_PMIDS = "fetching_pmids"
    FETCHING_ABSTRACTS = "fetching_abstracts"
    FILTERING_PAPERS = "filtering_papers"
    DOWNLOADING_FULLTEXT = "downloading_fulltext"
    EXTRACTING_VARIANTS = "extracting_variants"
    AGGREGATING_DATA = "aggregating_data"
    MIGRATING_DATABASE = "migrating_database"
    COMPLETED = "completed"
    FAILED = "failed"
```

Checkpoints are stored in the repository's `.gvf_jobs/{job_id}/checkpoint.json` with atomic writes and file locking, and are deleted when the workflow succeeds.

## Extension Points

### Adding a New Publisher API

1. Create `harvesting/{publisher}_api.py`. There is no shared base class; follow
   the surface the existing clients expose (`ElsevierAPIClient`,
   `WileyAPIClient`, `SpringerAPIClient`):
   ```python
   class YourNewPublisherClient:
       def is_available(self) -> bool:
           """Return True when the client has the credentials it needs."""

       @staticmethod
       def is_yourpublisher_doi(doi: str) -> bool:
           """Return True if this publisher owns the DOI."""

       def get_fulltext_by_doi(self, doi: str) -> Tuple[Optional[str], Optional[str]]:
           """Return (content, error_message)."""

       def fetch_fulltext(self, doi: str) -> Tuple[Optional[str], Optional[str]]:
           """Return (markdown, error_message). Springer's equivalent is
           `fetch_article`, which also returns metadata."""
   ```

2. Register in `harvesting/orchestrator.py`. Publisher clients are named
   attributes constructed in `__init__`, not a list:
   ```python
   self.elsevier_api = ElsevierAPIClient(...)
   self.wiley_api = WileyAPIClient(...)
   self.springer_api = SpringerAPIClient(...)
   self.your_new_api = YourNewPublisherClient(...)  # add here, then call it
   ```                                              # from the download path
   Authenticated browser strategies are a separate, dynamically discovered
   plugin system under `harvesting/browser_html/strategies/`.

### Adding a New Gene

There is no central gene-config file or `GENE_CONFIGS` dict — per-gene wiring is
intentionally minimal:

- Add the canonical protein length to `PROTEIN_LENGTHS` in
  `utils/variant_normalizer.py`.
- Add runtime aliases/query aliases to `BUILTIN_GENE_METADATA` in
  `utils/gene_metadata.py`, and optionally add a variant alias map at
  `gvf_data/{gene_lower}_variant_aliases.json`. The cardiac-synonyms JSON is a
  historical cold-start benchmark input, not the runtime registry.
  `{gene_lower}_variant_aliases.json`, by contrast, **is** runtime: `_lookup_alias`
  reads it inside `normalize_variant` for every gene. Never build one from a gold
  standard or evaluation fixture. The existing `kcnh2_variant_aliases.json`
  violates this — it declares `"source": "Gold standard Excel + generated forms"`
  and is scheduled for rebuild; see `gvf_data/README.md` and
  `docs/evidence/generalization_consult_20260825.md` §1.

See `docs/NEW_GENE_RUNBOOK.md` for the full add-a-gene flow.

### Customizing Extraction Prompts

Edit [`EXTRACTION_CONTRACT.md`](EXTRACTION_CONTRACT.md) first, then mirror the
change in `pipeline/prompts.py`. The live names are `EXTRACTION_SYSTEM_PROMPT`
and `EXTRACTION_USER_PROMPT` (each with a compact twin) — there is no single
`EXTRACTION_PROMPT`:
```python
EXTRACTION_SYSTEM_PROMPT = (...)   # role, refusals, output contract
EXTRACTION_USER_PROMPT = """TARGET GENE: {gene_symbol} ..."""
```

### Adding New Output Formats

Extend `harvesting/migrate_to_sqlite.py` or create a new exporter:
```python
def export_to_csv(db_path: Path, output_dir: Path):
    """Export SQLite database to CSV files."""
    pass
```

## Performance Considerations

### Typical Resource Usage

| Gene Size | Papers | RAM | Disk | Time |
|-----------|--------|-----|------|------|
| Small (rare) | 10-50 | 2 GB | 500 MB | 10-20 min |
| Medium | 50-200 | 4 GB | 2 GB | 30-60 min |
| Large (BRCA1) | 200-500 | 8 GB | 5 GB | 1-3 hours |

### Optimization Tips

1. **Parallelism**: the orchestrator downloads one paper at a time with a 2 s delay; extraction runs in parallel with a provider-aware worker default (`MAX_WORKERS` overrides)
2. **SSD storage**: Significantly improves SQLite migration speed
3. **API keys**: Publisher keys unlock 2-3x more papers
4. **Data Scout**: `--scout-first` writes review-only zone files; extraction does not read them and token use is unchanged

## Known Limitations

1. **Gene-specific tuning**: Best performance on cardiac genes (KCNH2, SCN5A, etc.)
2. **Variant aliases**: Only KCNH2 has a comprehensive alias dictionary
3. **PDF extraction**: Tables in scanned PDFs may not extract cleanly
4. **LLM hallucination**: Occasional false positives in extraction (validate critical findings)

## Source-table and study-design repair tools

Excel source conversion uses `utils/spreadsheet_tables.py`: reconstruct merged
header hierarchies, preserve all physical data rows and literal missing-value
labels, and attach workbook SHA256/sheet/row locators. The table router accepts
supplementary captions, transcript-prefixed identities and paired cDNA/protein
cells. It rejects normalization measurements as clinical count columns.
Source-bound structured candidates are merged in bounded chunks without the
old total-row ceiling; weaker regex hints retain their safety budget. Alternative
count views remain explicitly nonadditive in their provenance.

`scripts/replay_structured_tables.py` creates a source-hashed recovery artifact
for each selected table view; it does not modify a run database or certify
clinical eligibility. `scripts/audit_extraction_table_loss.py` inventories
recorded omissions from explicitly supplied extraction roots across genes.

The optional research path uses `scripts/build_source_adjudication.py` for
anchored source decisions and `scripts/repair_brca2_model.py` for source-bound,
per-study association analysis. `utils/study_design_model.py` implements an
exact conditional case/control likelihood and refuses unverified pooling or
absolute-risk calibration. The `modeling` extra supplies SciPy. gnomAD remains
presumed unaffected and the historical descriptive estimator retains S=10.
See the [repair evidence](evidence/brca2_repairs_20260927/README.md) for scientific
limits, recovered sources, validation and pending adjudications.

## Full-paper reader benchmarks

The whole-paper reader sends one complete packet per gene and paper to a single
model call. It is the candidate replacement for the model stages of Step 3 and
is not wired into `gvf-run`. Results are in
[`RECALL_STATUS.md`](RECALL_STATUS.md); what remains before a corpus run is in
[`../TASKS.md`](../TASKS.md) and the
[readiness checks](evidence/fulltext_cardiac_effort_20261201/SCALE_READINESS.md).

`benchmarks/codex_paper_eval/whole_paper_gvf.py` accepts a manifest of hashed
paper packets and uses the extraction, SQLite migration, count-repair and trust
steps on those inputs. The Codex and Azure readers in the same directory use
`whole_paper.py` to render each complete packet and parse evidence-bearing
variant rows. Each whole-paper reader records the input hash and model
configuration per paper. The Azure Responses reader also saves incomplete
attempts and checks the served reasoning effort.

For a reproducible reader experiment, `scripts/freeze_reader_jobs.py` renders
each prompt locally and creates a new adjacent `.freeze.json` file. The sidecar
records the packet, prompt, job list, token count, model, effort, rates, input
limit, reader code, scorer and export code. Supply a dependency list to pin
the particular benchmark inputs. `scripts/run_reader_jobs.py --require-freeze`
checks the manifest before client creation. A present sidecar is always checked,
including during a dry run. Rebuild in a new location when inputs change.

Two optional cardiac research prompts, `v2_scoped` and `v2_evidence`, share
the patient-carrier rule, endpoint definitions and V2 output schema. The latter
requests explicit linkage from the allele and examined subgroup to the count
and diagnostic criteria. Both require assessment of the target condition before
a negative outcome is assigned. Neither prompt has a measured clinical score.
Use the stored responses and the trusted export as separate evaluation stages.

Source screening separates database navigation, login pages and abstract
shells from folded supplements with substantive evidence. A readable supplement
can survive a poor article body. Keep those cases distinct in coverage reports.
The table reader checks continuation text for mixed cohorts before propagating
case status. A shared gene token or a conflicting allele cannot establish an
identity match. A trusted extraction still requires endpoint, ascertainment and
overlap review before use in a penetrance analysis.

For endpoint-specific extraction, select whole-paper prompt `v3` with
`--target-disease` or the manifest's per-paper `target_disease`. Each
variant can carry the published disease partition and individual source-linked
assessments. A person's original target status, exact clinical findings,
timing, and evidence travel together. The adapter assigns a primary analysis
group after grounding the evidence. SQLite stores the context on the
variant–publication pair, and the trusted whole-paper JSON export reads it
through the identity and count gates. The
[SCN5A family check](evidence/scn5a_family_v3_20261203/README.md) exercises this path.

During source preparation, the Word fallback retains tables in document order.
The JATS reader follows table groups, article-level floats and table footnotes.
The HTML converter aligns row-spanning and column-spanning headers with their
data cells. During VariantFeatures enrichment, the SCN5A Q1077 mapping can
verify a single-residue deletion against a unique MANE deletion. The row keeps
its reported protein notation and requires independent evidence for its cDNA.
The browser acquisition gate recognizes publisher access pages padded with
references and preserves separately recovered supplements. The curated panel
scorer verifies source identities and computes count coverage with each MAE.
[Full-paper benchmark commands](../benchmarks/codex_paper_eval/README.md)

## Further Reading

- [OUTPUT_FORMAT.md](OUTPUT_FORMAT.md) — Database schema and file formats
- [RECALL_STATUS.md](RECALL_STATUS.md) — Current recall baseline and blockers
- [API_KEYS.md](API_KEYS.md) — Obtaining API credentials
