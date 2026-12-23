# GeneVariantFetcher — Output Format Reference

Operational overview of the files and formats GVF produces. SQL excerpts below
are intentionally abridged for readability; `create_database_schema()` in
`harvesting/migrate_to_sqlite.py` is the executable authority for current
columns, indexes, and migrations. Post-extraction `gvf-run` steps add the
origin columns and the count log tables described below.

## Directory Structure

After running GVF, your output directory contains:

```
{OUTPUT_DIR}/{GENE}/{TIMESTAMP}/
│
├── {GENE}.db                           # SQLite database (primary output)
├── {GENE}_pmids.txt                    # Discovered PMIDs (plain text)
├── {GENE}_pmids_pubmind.txt            # PMIDs from PubMind
├── {GENE}_pmids_pubmed.txt             # PMIDs from PubMed
├── {GENE}_workflow_summary.json        # Run statistics
├── {GENE}_penetrance_summary.json      # Aggregated penetrance data
├── {GENE}_workflow.log                 # Execution log
├── run_manifest.json                   # Execution metadata
├── RUN_STATUS.json                     # gvf-run outcome, exit code, failures
├── RUN_REPORT.md                       # gvf-run human-readable summary (written last)
│
├── abstract_json/                      # Per-paper metadata & abstracts
│   └── {PMID}.json
│
├── pmid_status/                        # Filter decisions
│   ├── filtered_out.csv                # Papers excluded by filters
│   └── extraction_failures.csv         # Failed extractions
│
├── pmc_fulltext/                       # Downloaded papers
│   ├── {PMID}_FULL_CONTEXT.md          # Unified paper content
│   ├── {PMID}_DATA_ZONES.md            # High-value sections (if scouted)
│   ├── {PMID}_supplements/             # Supplemental files
│   │   ├── Table_S1.xlsx
│   │   └── Figure_S2.pdf
│   ├── successful_downloads.csv        # Download success tracking
│   └── paywalled_missing.csv           # Papers we couldn't access
│
├── source_qc/                          # gvf-run source QC outputs
│   ├── not_acquired.csv                # Papers whose final context was an abstract-only stub
│   ├── manual_downloads.csv            # Current manual article queue and import status
│   ├── manual_downloads/batch_001.xlsx # First volunteer batch (up to seven papers)
│   └── manual_source_override.csv      # Converted manual sources for staged refresh
│
└── extractions/                        # Per-paper extraction JSONs
    └── {GENE}_PMID_{PMID}.json
```

---

`gvf-run` records the outcome in the exact directory it allocated or explicitly
resumed. An extraction exception or returned failure records `failed` / exit 3;
no produced database records `failed` / exit 4. Failures before allocation have
no run-local status. Do not select a successful older sibling by modification
time to represent a failed attempt. Lower-level workflow commands return a
nonzero exit on explicit failure but do not own this turnkey status file.

`RUN_STATUS.json` carries `gene`, `status`, `severity`, `exit_code`,
`active_db` (relative to the run directory when the database is inside it),
`duration_seconds`, `stage_failures`, `stage_warnings` and `gold_access`, plus
`source_integrity`, `count_recovery`, `llm_trace` and `summary` when the run
produced them. `RUN_REPORT.md` is the human-readable summary of the same run.
`source_qc/not_acquired.csv` records papers that ended abstract-only. The
manual handoff also includes logged article failures for which no fallback
file was created.

Workflow extraction totals count actual variant-object rows, before any
cross-paper aggregation. The model's `total_variants_found` metadata is
advisory and may disagree; it is preserved rather than used for arithmetic.

## SQLite Database Schema

The `{GENE}.db` database is the primary queryable output. It uses a normalized relational schema.

### Entity Relationship Diagram

```
papers (pmid PK)
  │
  ├──→ variant_papers (variant_id, pmid) ←── variants (variant_id PK)
  │                                              │
  │                                              ├──→ penetrance_data
  │                                              │      └──→ age_dependent_penetrance
  │                                              ├──→ individual_records
  │                                              ├──→ fact_provenance
  │                                              ├──→ functional_data
  │                                              ├──→ phenotypes
  │                                              └──→ variant_metadata
  │
  ├──→ extraction_metadata
  └──→ tables_processed

count_repair_log, count_recovery_log   (append-only count logs; no foreign keys)
```

### Core Tables

#### `papers`
Paper metadata.

```sql
CREATE TABLE papers (
    pmid TEXT PRIMARY KEY,
    title TEXT,
    journal TEXT,
    doi TEXT,
    pmc_id TEXT,
    gene_symbol TEXT,
    extraction_timestamp TEXT
);
```

#### `variants`
Unique variants with HGVS notations.

```sql
CREATE TABLE variants (
    variant_id INTEGER PRIMARY KEY,
    gene_symbol TEXT,
    cdna_notation TEXT,
    protein_notation TEXT,
    genomic_position TEXT,
    clinical_significance TEXT,
    UNIQUE(gene_symbol, cdna_notation, protein_notation, genomic_position)
);
```

#### `variant_papers`
Links variants to their source papers (many-to-many).

```sql
CREATE TABLE variant_papers (
    variant_id INTEGER,
    pmid TEXT,
    source_location TEXT,
    key_quotes TEXT,  -- JSON array
    source_layer TEXT,  -- one primary/origin enum
    observed_source_layers TEXT,  -- ordered comma-separated witness set
    PRIMARY KEY (variant_id, pmid),
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    FOREIGN KEY (pmid) REFERENCES papers(pmid)
);
```

### Data Tables

#### `penetrance_data`
Cohort-level penetrance statistics. Each row carries a **trust tier** set by the
per-fact trust gate (`pipeline/trust_gate.py`, default-on); consumers that want
only high-confidence counts filter `trust_tier = 'trusted'` (see
`scripts/trust_report.py`).

```sql
CREATE TABLE penetrance_data (
    penetrance_id INTEGER PRIMARY KEY,
    variant_id INTEGER,
    pmid TEXT,
    total_carriers_observed INTEGER,
    affected_count INTEGER,
    unaffected_count INTEGER,
    uncertain_count INTEGER,
    penetrance_percentage REAL,
    trust_tier TEXT DEFAULT 'trusted',  -- 'trusted' | 'quarantine' (trust gate)
    trust_reasons TEXT,                 -- JSON list of gold-free reason codes
    trust_rule_version TEXT,            -- rule-set version that tiered this row
    field_trust TEXT,                   -- JSON: tier per count field (total_carriers, affected, unaffected, uncertain)
    trust_sources TEXT,                 -- JSON list: structural, paper_final_check, legacy
    origin_label TEXT,                  -- 'germline' | 'somatic' | 'ambiguous' | 'unknown' (Step 3.65)
    origin_evidence TEXT,               -- JSON: rule version, matched phrases, shared records left unread
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    FOREIGN KEY (pmid) REFERENCES papers(pmid)
);
```

`field_trust` is the per-field projection: a quarantined field is masked from
the trusted view while its raw count column stays unchanged. `origin_label` and
`origin_evidence` are not part of `create_database_schema()`; the
somatic-versus-germline check (`pipeline/somatic_germline_qc.py`, `gvf-run`
Step 3.65) adds them, so a database that never ran that step has neither
column. Only `somatic` changes anything downstream: the trust gate masks that
row's counts.

#### `age_dependent_penetrance`
Age-stratified penetrance data.

```sql
CREATE TABLE age_dependent_penetrance (
    age_penetrance_id INTEGER PRIMARY KEY,
    penetrance_id INTEGER,
    age_range TEXT,           -- e.g., "0-20", "20-40"
    penetrance_percentage REAL,
    carriers_in_range INTEGER,
    FOREIGN KEY (penetrance_id) REFERENCES penetrance_data(penetrance_id)
);
```

#### `individual_records`
Individual patient/carrier records.

```sql
CREATE TABLE individual_records (
    record_id INTEGER PRIMARY KEY,
    variant_id INTEGER,
    pmid TEXT,
    individual_id TEXT,
    age_at_onset INTEGER,
    sex TEXT,
    affected_status TEXT,     -- 'affected', 'unaffected', 'uncertain'
    phenotype_details TEXT,
    evidence_sentence TEXT,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    FOREIGN KEY (pmid) REFERENCES papers(pmid)
);
```

#### `fact_provenance`
Fact-level evidence pointers for variants, cohort counts, and person statuses.

```sql
CREATE TABLE fact_provenance (
    provenance_id INTEGER PRIMARY KEY,
    fact_hash TEXT UNIQUE,
    variant_id INTEGER,
    pmid TEXT,
    fact_type TEXT,           -- variant_identity, total_carriers_observed, affected_count, etc.
    fact_value TEXT,
    individual_id TEXT,
    source_location TEXT,
    source_table TEXT,
    source_row TEXT,
    source_column TEXT,
    source_section TEXT,
    source_paragraph TEXT,
    evidence_quote TEXT,
    count_type TEXT,
    source_layer TEXT,
    provenance_kind TEXT,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    FOREIGN KEY (pmid) REFERENCES papers(pmid)
);
```

For deterministic table extractions, migration maps the canonical JSON
locators `source_ref`, `row_label`, and `column_ref` to `source_table`,
`source_row`, and `source_column`. This keeps the exact count cell auditable and
lets the trust gate distinguish a labelled per-variant table fact from an
unlabelled or prose-derived count.

#### `functional_data`
Functional study results.

```sql
CREATE TABLE functional_data (
    functional_id INTEGER PRIMARY KEY,
    variant_id INTEGER,
    pmid TEXT,
    summary TEXT,
    assays TEXT,              -- JSON array
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    FOREIGN KEY (pmid) REFERENCES papers(pmid)
);
```

#### `phenotypes`
Patient phenotype descriptions.

```sql
CREATE TABLE phenotypes (
    phenotype_id INTEGER PRIMARY KEY,
    variant_id INTEGER,
    pmid TEXT,
    patient_count INTEGER,
    phenotype_description TEXT,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    FOREIGN KEY (pmid) REFERENCES papers(pmid)
);
```

### Count Log Tables

Two append-only tables record counts written into `penetrance_data` after
extraction. Neither is part of `create_database_schema()`: each is created by
the step that writes it, so a database that never ran the step has no such
table.

#### `count_repair_log`
One row per count field filled by `pipeline/count_repair.py` (`gvf-run`
Step 3.45), which adopts counts the figure and pedigree readers already read.

```sql
CREATE TABLE count_repair_log (
    penetrance_id INTEGER,
    variant_id INTEGER,
    pmid TEXT,
    field TEXT,               -- count field that was filled, e.g. carriers
    previous_value INTEGER,   -- value before the fill
    new_value INTEGER,
    rule TEXT,                -- repair rule, e.g. adopt_figure_counts
    repaired_at TEXT          -- UTC ISO-8601 timestamp
);
```

#### `count_recovery_log`
One row per count written by `pipeline/count_recovery.py` (`gvf-run`
Step 3.55, off unless `COUNT_RECOVERY_ENABLED` is set).

```sql
CREATE TABLE count_recovery_log (
    variant_id INTEGER,
    pmid TEXT,
    field TEXT,               -- recovered count field
    column_name TEXT,         -- penetrance_data column written
    value INTEGER,
    quote TEXT,               -- source quote supporting the value
    model TEXT,
    reasoning_effort TEXT,
    version TEXT,             -- count-recovery protocol version
    recovered_at TEXT,
    count_role TEXT,          -- role the code derived from the evidence
    evidence_locator TEXT,    -- JSON locator of the supporting evidence
    model_declared_role TEXT  -- role the model declared, kept for audit
);
CREATE INDEX idx_count_recovery_log_pmid ON count_recovery_log(pmid, variant_id);
```

### Example Queries

```sql
-- Count variants by clinical significance
SELECT clinical_significance, COUNT(*) as count
FROM variants
GROUP BY clinical_significance;

-- Get all pathogenic variants with penetrance data
SELECT v.protein_notation, v.cdna_notation,
       p.total_carriers_observed, p.affected_count, p.penetrance_percentage
FROM variants v
JOIN penetrance_data p ON v.variant_id = p.variant_id
WHERE v.clinical_significance = 'pathogenic'
ORDER BY p.total_carriers_observed DESC;

-- Find papers with most variant reports
SELECT papers.pmid, papers.title, COUNT(DISTINCT vp.variant_id) as variant_count
FROM papers
JOIN variant_papers vp ON papers.pmid = vp.pmid
GROUP BY papers.pmid
ORDER BY variant_count DESC
LIMIT 10;

-- Age-dependent penetrance for a specific variant
SELECT v.protein_notation, adp.age_range, adp.penetrance_percentage, adp.carriers_in_range
FROM variants v
JOIN penetrance_data pd ON v.variant_id = pd.variant_id
JOIN age_dependent_penetrance adp ON pd.penetrance_id = adp.penetrance_id
WHERE v.protein_notation = 'p.Gly628Ser';
```

---

## JSON Extraction Format

Individual extraction files in `extractions/{GENE}_PMID_{PMID}.json`:

```json
{
  "paper_metadata": {
    "pmid": "12345678",
    "title": "Paper Title",
    "extraction_summary": "Brief summary of what was extracted"
  },
  "variants": [
    {
      "gene_symbol": "KCNH2",
      "cdna_notation": "c.1883G>A",
      "protein_notation": "p.Gly628Ser",
      "genomic_position": null,
      "clinical_significance": "pathogenic",
      "patients": {
        "count": 5,
        "demographics": "3 male, 2 female",
        "phenotype": "long QT syndrome"
      },
      "penetrance_data": {
        "total_carriers_observed": 12,
        "affected_count": 8,
        "unaffected_count": 4,
        "uncertain_count": 0,
        "penetrance_percentage": 66.7,
        "age_dependent_penetrance": [
          {
            "age_range": "0-20",
            "penetrance_percentage": 45.0,
            "carriers_in_range": 4
          },
          {
            "age_range": "20-40",
            "penetrance_percentage": 80.0,
            "carriers_in_range": 8
          }
        ]
      },
      "individual_records": [
        {
          "age_at_onset": 15,
          "sex": "M",
          "affected_status": "affected",
          "phenotype_details": "syncope, QTc 520ms"
        }
      ],
      "functional_data": {
        "summary": "Patch-clamp studies showed 60% reduction in IKr current",
        "assays": ["patch-clamp", "Western blot"]
      },
      "segregation_data": "Segregates with disease in 3 families",
      "population_frequency": "0.0001 (gnomAD)",
      "evidence_level": "strong",
      "source_location": "Results, Table 2",
      "additional_notes": "Founder mutation in Finnish population",
      "key_quotes": [
        "G628S was identified in 12 family members across 3 generations"
      ]
    }
  ],
  "tables_processed": [
    {
      "table_name": "Table 1",
      "table_caption": "Patient characteristics",
      "variants_extracted": 1
    }
  ],
  "extraction_metadata": {
    "total_variants_found": 1,
    "extraction_confidence": "high",
    "study_type": "cohort",
    "challenges": [],
    "notes": "Clear phenotype-genotype data presented"
  }
}
```

### Field Definitions

| Field | Type | Description |
|-------|------|-------------|
| `cdna_notation` | string | cDNA-level HGVS notation (e.g., c.1883G>A) |
| `protein_notation` | string | Protein-level HGVS notation (e.g., p.Gly628Ser) |
| `clinical_significance` | string | pathogenic, likely_pathogenic, VUS, benign, etc. |
| `penetrance_data` | object | Carrier counts and penetrance statistics |
| `individual_records` | array | Per-patient data when available |
| `functional_data` | object | In vitro/functional study results |
| `evidence_level` | string | strong, moderate, weak, supporting |
| `key_quotes` | array | Verbatim quotes supporting the extraction |

---

## FULL_CONTEXT.md Format

Papers are converted to Markdown for consistent LLM input:

```markdown
# Title of the Paper

## Abstract

The abstract text goes here...

## Introduction

Introduction text...

## Methods

### Study Population

Details about the cohort...

### Genetic Analysis

Sequencing methodology...

## Results

### Table 1: Patient Characteristics

| Patient ID | Age | Sex | Variant | Phenotype |
|------------|-----|-----|---------|-----------|
| P001 | 25 | M | G628S | LQTS |
| P002 | 32 | F | G628S | Asymptomatic |

### Variant Findings

Text describing variants...

## Discussion

Discussion text...

## References

1. First reference...
2. Second reference...

---

## Supplementary Materials

### Supplementary Table S1

[Content from Excel file converted to Markdown table]

### Supplementary Figure S1

[Description or placeholder for figures]
```

---

## Workflow Summary Format

`{GENE}_workflow_summary.json`:

```json
{
  "gene_symbol": "KCNH2",
  "workflow_timestamp": "2026-02-10T14:30:00",
  "statistics": {
    "pmids_discovered": 245,
    "pmids_filtered_out": 89,
    "pmids_passed_filters": 156,
    "papers_downloaded": 78,
    "papers_download_failed": 78,
    "papers_extracted": 72,
    "papers_from_fulltext": 60,
    "papers_from_abstract_only": 12,
    "papers_extraction_failed": 6,
    "total_variants_found": 234,
    "variants_with_penetrance_data": 156,
    "total_carriers_observed": 1245,
    "total_affected_carriers": 678,
    "unique_pmids_with_variants": 65,
    "variant_paper_links": 310,
    "success_rate": "29.4%"
  },
  "output_locations": {
    "pmid_list": "/path/to/results/KCNH2/20260210_143000/KCNH2_pmids.txt",
    "pmid_status": "/path/to/results/KCNH2/20260210_143000/pmid_status",
    "full_text_papers": "/path/to/results/KCNH2/20260210_143000/pmc_fulltext",
    "extractions": "/path/to/results/KCNH2/20260210_143000/extractions",
    "penetrance_summary": "/path/to/results/KCNH2/20260210_143000/KCNH2_penetrance_summary.json",
    "sqlite_database": "/path/to/results/KCNH2/20260210_143000/KCNH2.db",
    "workflow_log": "/path/to/results/KCNH2/20260210_143000/KCNH2_workflow.log",
    "llm_traces": "/path/to/results/KCNH2/20260210_143000/llm_traces"
  },
  "database_migration": {
    "successful": 72,
    "failed": 0,
    "total_files": 72
  },
  "penetrance_validation": {
    "errors": 0,
    "warnings": 3
  }
}
```

---

## Penetrance Summary Format

`{GENE}_penetrance_summary.json`:

```json
{
  "gene_symbol": "KCNH2",
  "aggregation_timestamp": "2026-02-10T14:45:00",
  "total_variants": 234,
  "variants": [
    {
      "variant_key": "...",
      "gene_symbol": "KCNH2",
      "cdna_notation": "c.1883G>A",
      "protein_notation": "p.Gly628Ser",
      "legacy_notation": null,
      "genomic_position": null,
      "clinical_significance": "pathogenic",
      "aggregated_penetrance": {
        "total_carriers": 45,
        "affected": 32,
        "unaffected": 13,
        "uncertain": 0,
        "penetrance_percentage": null,
        "age_dependent_penetrance": [],
        "individual_records_count": 5,
        "cohort_studies_count": 8,
        "sources": ["12345678", "23456789", "..."]
      },
      "source_pmids": ["12345678", "23456789", "..."],
      "number_of_papers": 8
    }
  ],
  "validation": {
    "errors": [],
    "warnings": [],
    "error_count": 0,
    "warning_count": 0
  }
}
```

---

## Run Manifest Format

`run_manifest.json`:

```json
{
  "run_id": "a1b2c3d4-e5f6-7890-abcd-ef1234567890",
  "gene_symbol": "KCNH2",
  "start_timestamp": "2026-02-10T14:00:00",
  "end_timestamp": "2026-02-10T14:40:00",
  "duration_seconds": 2400,
  "status": "completed",
  "config": {
    "max_pmids": null,
    "max_papers_to_download": null,
    "tier_threshold": 1,
    "auto_synonyms": true,
    "scout_first": false
  },
  "statistics": {
    "pmids_discovered": 245,
    "pmids_filtered_out": 89,
    "papers_downloaded": 78,
    "papers_extracted": 72,
    "total_variants_found": 234
  },
  "output_locations": {
    "sqlite_database": "/path/to/KCNH2.db",
    "penetrance_summary": "/path/to/KCNH2_penetrance_summary.json",
    "workflow_summary": "/path/to/KCNH2_workflow_summary.json"
  },
  "errors": [],
  "warnings": [
    "6 papers failed extraction due to timeout"
  ]
}
```

---

## CSV Tracking Files

### successful_downloads.csv

```csv
PMID,PMCID,Supplements_Downloaded
12345678,PMC1234567,2
23456789,PMC2345678,0
```

### paywalled_missing.csv

The last eight columns are written empty by the harvester.

```csv
PMID,Reason,URL,Classification,Abstract_Carriers,Affected_Count,Unaffected_Count,Variants_Mentioned,Extraction_Confidence,More_In_Fulltext_Probability,Priority_Score,Notes
34567890,Supplemental file download failed: mmc1.xlsx,https://example.org/mmc1.xlsx,SUPPLEMENT_ONLY,,,,,,,,
```

### not_acquired.csv

Written by `gvf-run` under `source_qc/` when at least one paper ended
abstract-only. A rerun that clears the last stub refreshes the file to a header
only. `reason` is the last one the harvester logged for the PMID
(`full text not retrieved` when it logged none); `institutional_access` is the
run's institutional-access mode (`open_access`, `institutional`, `degraded`,
`unverified` or `not_checked`).

```csv
pmid,reason,institutional_access
34567890,full text not retrieved,open_access
```

### Manual download queue and workbooks

`source_qc/manual_downloads.csv` lists main articles that bulk retrieval failed
to supply. It checks the harvest and recovery logs, the final fetch summary and
the saved article bodies. An unattempted item enters the handoff only if an
independent download record or an unusable saved article documents a failure.

The queue places observed browser verification checks and request denials
first, followed by possible library access gaps, then other missing articles.
HTTP 403 alone indicates a refusal with an unspecified cause. Within each group
the queue retains the run’s source-QC order where available. Papers without a
QC rank use the harvest priority score when recorded.

Columns include `PMID`, `Title`, `DOI`, `URL`, `PubMed_URL`, and `Save_As`.
`Access_Route`, `Reason`, and `Next_Step` describe the recorded problem and
which access route to try. Public DOI, PMC, and PubMed links work outside the
original operator’s session. Raw error details stay in the acquisition logs.
Regeneration preserves the collector’s `Status` and operator-added columns for
rows still in the queue.

`source_qc/manual_downloads/batch_001.xlsx` and later numbered workbooks each
contain up to seven articles by default. The paper column includes the reason
for assignment and access instructions. The DOI is also available as copyable
text for library searches. The volunteer saves the full PDF as
`<PMID>.pdf` and optional supplements as `<PMID>_S1.pdf`, `<PMID>_S2.xlsx`, etc.
The editable Outcome column accepts Untried, Downloaded, or Blocked. Keep the
returned workbook at its issued path to retain its notes and assignments.
The next handoff reuses a workbook with untried papers still in the queue.
A Downloaded outcome records the volunteer's report. Once GVF imports and
converts the PDF, `source_qc/manual_source_override.csv` records the PMID and
source path for staged refresh.

### filtered_out.csv

```csv
PMID,Reason
11111111,Missing abstract JSON
22222222,Low confidence (0.35): review article without primary data
```

---

## Best Practices for Using Output

### Querying the Database

```python
import sqlite3
import pandas as pd

# Connect to database
conn = sqlite3.connect('KCNH2.db')

# Load all variants with pandas
df = pd.read_sql_query("""
    SELECT v.protein_notation, v.clinical_significance,
           p.total_carriers_observed, p.affected_count
    FROM variants v
    LEFT JOIN penetrance_data p ON v.variant_id = p.variant_id
""", conn)

# Export to CSV
df.to_csv('kcnh2_variants.csv', index=False)

conn.close()
```

### Validating Extractions

Always spot-check critical variants:

1. Find the source PMID in `variant_papers`
2. Review `key_quotes` for the extraction
3. Open `pmc_fulltext/{PMID}_FULL_CONTEXT.md` to verify

### Combining Multiple Runs

If you run GVF multiple times for the same gene:

```bash
# Each run creates a timestamped directory
results/KCNH2/20260210_143000/
results/KCNH2/20260215_091500/

# Use the most recent, or merge databases manually
```

---

## Next Steps

- [RECALL_STATUS.md](RECALL_STATUS.md) — Current recall metrics and blockers
- [ARCHITECTURE.md](ARCHITECTURE.md) — Technical deep-dive
- [QUICKSTART.md](QUICKSTART.md) — Get running
