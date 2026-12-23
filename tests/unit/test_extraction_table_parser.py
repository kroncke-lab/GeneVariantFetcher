"""Regression tests for deterministic extraction table parsing."""

from types import SimpleNamespace

import pytest

from pipeline.extraction import ExpertExtractor, _deterministic_study_summary
from utils.models import ExtractionResult, Paper


def test_deterministic_parser_rejects_gwas_allele_table():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
#### Sheet: GWAS

| Locus | SNV | CHR | BP | EA | AA | EAF | beta | SE | p | n |
|-------|-----|-----|----|----|----|-----|------|----|---|---|
| KCNH2 | rs113843864 | 7 | 150618509 | G | A | 0.752 | 0.059 | 0.006 | 4.10E-23 | 29762 |
| KCNJ2 | rs4399570 | 17 | 68179345 | G | A | 0.699 | 0.142 | 0.006 | 5.30E-143 | 29508 |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNH2")

    assert variants == []


def test_deterministic_study_summary_is_concise_and_paper_specific():
    summary = _deterministic_study_summary(
        title="  Finnish founder   cohort ",
        gene_symbol="KCNH2",
        variants=[
            {
                "protein_notation": "p.Leu552Ser",
                "penetrance_data": {"total_carriers_observed": 40},
            },
            {
                "protein_notation": "p.Arg176Trp",
                "penetrance_data": {},
            },
        ],
    )

    assert summary.startswith('"Finnish founder cohort" yielded 2 KCNH2')
    assert "1 record includes at least one carrier or phenotype count" in summary
    assert "confirm the table headers and source locations" in summary
    assert len(summary.split(".")) <= 3


def test_deterministic_parser_keeps_clinical_variant_table():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. KCNH2 variant carriers

| protein | no. of patients | affected |
|---------|-----------------|----------|
| p.Lys897Thr | 7 | 3 |
| A561V | 2 | 2 |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNH2")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"p.Lys897Thr", "A561V"}
    assert by_protein["p.Lys897Thr"]["penetrance_data"]["total_carriers_observed"] == 7


def test_deterministic_parser_uses_plain_table_titles_to_filter_gene():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. Summary of putative LQT1-associated mutations in KCNQ1
| Region | Nucleotide | Variant | Mutation Type | Location | No. of patients |
|---|---|---|---|---|---|
| Exon 1 | 5 C>T | A2V | Missense | N-Terminal | 1 |

Table 2. Summary of putative LQT2-associated mutations in KCNH2
| Region | Nucleotide | Variant | Mutation Type | Location | No. of patients |
|---|---|---|---|---|---|
| Exon 1 | 47 A>C | D16A* | Missense | N-Terminal | 1 |

Table 3. Summary of putative LQT3-associated mutations in SCN5A
| Region | Nucleotide | Variant | Mutation Type | Location | No. of patients |
|---|---|---|---|---|---|
| Exon 2 | 155 C>A | P52H | Missense | N-Terminal | 1 |
"""

    variants = extractor._parse_markdown_table_variants(text, "SCN5A")

    assert [v["protein_notation"] for v in variants] == ["P52H"]
    assert variants[0]["source_location"].startswith("Table 3.")
    assert variants[0]["penetrance_data"]["total_carriers_observed"] == 1


def test_markdown_parser_joins_wrapped_header_and_data_cells():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. Summary of putative LQT1-associated mutations in KCNQ1

| Region | Nucleotide | Variant | Mutation
        Type | Location | No. of patients |
|---|---|---|---|---|---|
| Exon 1 | 5 C>T | A2V* | Missense | N-Terminal | 1 |
| Exon 1 | 242_264delCGCGGCCGCCGGTGAGCCTA
        GACinsGCGCCCGCGG | G80fs+151X* | Frame shift | N-Terminal | 1 |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNQ1")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"A2V", "G80fsX"}
    assert by_protein["A2V"]["cdna_notation"] == "c.5C>T"
    assert (
        by_protein["G80fsX"]["cdna_notation"]
        == "c.242_264delCGCGGCCGCCGGTGAGCCTAGACinsGCGCCCGCGG"
    )
    assert by_protein["G80fsX"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": None,
        "unaffected_count": None,
    }


def test_table_regex_skips_off_target_gene_column_rows():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| Gene | Protein | cDNA |
|---|---|---|
| KCNH2 | p.(Gly1036Asp) | c.3107G>A |
| SCN5A | p.(Arg18Gln) | c.53G>A |
| SCN5A | p.(Gln1507_Pro1509del) | c.4519_4527delCAGAAGCCC |
"""

    variants = extractor._extract_variants_from_tables(text, "SCN5A")

    proteins = {v.get("protein_notation") for v in variants}
    cdnas = {v.get("cdna_notation") for v in variants}
    assert "R18Q" in proteins
    # The fall-through normalization strips the presentation-only p. prefix so
    # the range-del stays comparable to matcher forms.
    assert "Q1507_P1509del" in proteins
    assert "c.53G>A" in cdnas
    assert "c.4519_4527delCAGAAGCCC" in cdnas
    assert "G1036D" not in proteins
    assert "c.3107G>A" not in cdnas


def test_table_regex_gene_column_is_open_vocabulary():
    """Unknown panel genes must not be relabeled as the requested gene."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| Patient | Gene | Protein | cDNA |
|---|---|---|---|
| PAH 2 | BMPR2 | p.(Val231Serfs*25) | c.690dup |
| PAH 16 | EIF2AK4 | p.(Leu409Pro) | c.1226T>C |
| PAH 2 | SOX17 | p.(Phe117Ser) | c.350T>C |
| PAH 19 | TBX4 | p.(Pro48Argfs*40) | c.143del |
| PAH 10 | ATP13A3 | p.(Glu92Val) | c.275A>T |
"""

    variants = extractor._extract_variants_from_tables(text, "BMPR2")

    assert {
        variant.get("cdna_notation")
        for variant in variants
        if variant.get("cdna_notation")
    } == {"c.690dup"}
    assert {
        variant.get("protein_notation")
        for variant in variants
        if variant.get("protein_notation")
    } == {"V231fsX"}
    assert all(variant["gene_symbol"] == "BMPR2" for variant in variants)


def test_table_regex_protein_alias_does_not_duplicate_existing_cdna_row():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| Patient | Gene | Protein | cDNA |
|---|---|---|---|
| PAH 2 | BMPR2 | p.(Val231Serfs*25) (V231S) | c.690dup |
"""
    candidates = extractor._extract_variants_from_tables(text, "BMPR2")
    extracted = {
        "variants": [
            {
                "gene_symbol": "BMPR2",
                "cdna_notation": "c.690dup",
                "protein_notation": "p.Val231Serfs*25",
                "patients": {"count": 1},
            }
        ],
        "extraction_metadata": {},
    }

    merged = extractor._merge_table_variants(extracted, candidates)

    assert len(merged["variants"]) == 1
    assert merged["variants"][0]["cdna_notation"] == "c.690dup"


def test_table_merge_folds_short_protein_alias_into_llm_frameshift():
    extractor = ExpertExtractor(models=["gpt-4"])
    extracted = {
        "variants": [
            {
                "gene_symbol": "BRCA1",
                "cdna_notation": "c.1016dupA",
                "protein_notation": "p.Val340Glyfs*6",
                "patients": {},
                "penetrance_data": {},
            }
        ],
        "extraction_metadata": {},
    }
    table_rows = [
        {
            "gene_symbol": "BRCA1",
            "cdna_notation": "c.1016dupA",
            "protein_notation": "V340G",
            "patients": {"count": 3},
            "penetrance_data": {"total_carriers_observed": 3},
        }
    ]

    merged = extractor._merge_table_variants(extracted, table_rows)

    assert len(merged["variants"]) == 1
    assert merged["variants"][0]["protein_notation"] == "p.Val340Glyfs*6"
    assert merged["variants"][0]["patients"]["count"] == 3


def test_table_merge_promotes_llm_short_alias_to_explicit_table_frameshift():
    extractor = ExpertExtractor(models=["gpt-4"])
    extracted = {
        "variants": [
            {
                "gene_symbol": "BRCA1",
                "cdna_notation": "c.1016dupA",
                "protein_notation": "V340G",
                "patients": {},
                "penetrance_data": {},
            }
        ],
        "extraction_metadata": {},
    }
    table_rows = [
        {
            "gene_symbol": "BRCA1",
            "cdna_notation": "c.1016dupA",
            "protein_notation": "p.Val340Glyfs*6",
        }
    ]

    merged = extractor._merge_table_variants(extracted, table_rows)

    assert len(merged["variants"]) == 1
    assert merged["variants"][0]["protein_notation"] == "p.Val340Glyfs*6"


def test_table_regex_source_notation_repairs_llm_short_frameshift_alias():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| Gene | Protein | cDNA |
|---|---|---|
| BRCA1 | p.(Val340Glyfs*6) (V340G) | c.1016dupA |
"""
    table_rows = extractor._extract_variants_from_tables(text, "BRCA1")
    extracted = {
        "variants": [
            {
                "gene_symbol": "BRCA1",
                "cdna_notation": "c.1016dupA",
                "protein_notation": "V340G",
                "patients": {},
                "penetrance_data": {},
            }
        ],
        "extraction_metadata": {},
    }

    merged = extractor._merge_table_variants(extracted, table_rows)

    assert len(merged["variants"]) == 1
    assert merged["variants"][0]["protein_notation"] == "p.Val340Glyfs*6"


def test_table_regex_keeps_same_codon_short_protein_when_alt_does_not_match():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| Gene | Protein | cDNA |
|---|---|---|
| BRCA1 | p.(Val340Glyfs*6) (V340A) | c.1016dupA |
"""

    variants = extractor._extract_variants_from_tables(text, "BRCA1")

    assert {
        v.get("protein_notation") for v in variants if v.get("protein_notation")
    } == {
        "V340fsX",
        "V340A",
    }


def test_table_merge_uses_cdna_when_two_variants_share_protein():
    extractor = ExpertExtractor(models=["gpt-4"])
    extracted = {
        "variants": [
            {
                "gene_symbol": "BRCA1",
                "cdna_notation": "c.100A>G",
                "protein_notation": "p.Arg34Trp",
                "patients": {},
                "penetrance_data": {},
            },
            {
                "gene_symbol": "BRCA1",
                "cdna_notation": "c.101G>A",
                "protein_notation": "p.Arg34Trp",
                "patients": {},
                "penetrance_data": {},
            },
        ],
        "extraction_metadata": {},
    }
    table_rows = [
        {
            "gene_symbol": "BRCA1",
            "cdna_notation": "c.101G>A",
            "protein_notation": "p.Arg34Trp",
            "patients": {"count": 4},
            "penetrance_data": {"total_carriers_observed": 4},
            "count_provenance": {
                "carriers_column_label": "Families",
                "carriers_count_type": "family_count",
            },
        }
    ]

    merged = extractor._merge_table_variants(extracted, table_rows)

    assert merged["variants"][0]["patients"] == {}
    assert merged["variants"][1]["patients"]["count"] == 4


def test_table_merge_does_not_transplant_protein_only_count_when_ambiguous():
    extractor = ExpertExtractor(models=["gpt-4"])
    extracted = {
        "variants": [
            {
                "gene_symbol": "BRCA1",
                "cdna_notation": "c.100A>G",
                "protein_notation": "p.Arg34Trp",
                "patients": {},
                "penetrance_data": {},
            },
            {
                "gene_symbol": "BRCA1",
                "cdna_notation": "c.101G>A",
                "protein_notation": "p.Arg34Trp",
                "patients": {},
                "penetrance_data": {},
            },
        ],
        "extraction_metadata": {},
    }
    table_rows = [
        {
            "gene_symbol": "BRCA1",
            "protein_notation": "p.Arg34Trp",
            "patients": {"count": 4},
            "penetrance_data": {"total_carriers_observed": 4},
            "count_provenance": {
                "carriers_column_label": "Families",
                "carriers_count_type": "family_count",
            },
        }
    ]

    merged = extractor._merge_table_variants(extracted, table_rows)

    assert len(merged["variants"]) == 3
    assert merged["variants"][0]["patients"] == {}
    assert merged["variants"][1]["patients"] == {}
    assert merged["variants"][2]["patients"]["count"] == 4


def test_table_regex_binds_grouped_gene_headers_to_variant_columns():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2

Genetic variants identified

| BRCA1 |  |  | BRCA2 |  |  |
|---|---|---|---|---|---|
| Exon | Nucleotide change | Number of families | Exon | Nucleotide change | Number of families |
| 11 | c.2193_2197del5 | 5 | 11 | c.5213_5216del4 | 1 |
| 2 | c.68_69delAG | 2 | 3 | c.115delG | 1 |
| 24 | c.5503C>T | 1 | 23 | c.9117G>A | 2 |
|  |  |  | 15 | c.7436_7437-2delAGAT | 1 |
|  |  |  | 16 | c.7734_7740del6ins9 | 2 |
|  |  |  | 19 | c.8374_8384del11ins3 | 1 |
"""

    variants = extractor._extract_variants_from_tables(text, "BRCA2")

    assert {variant.get("cdna_notation") for variant in variants} == {
        "c.5213_5216del4",
        "c.115delG",
        "c.9117G>A",
        "c.7436_7437-2delAGAT",
        "c.7734_7740del6ins9",
        "c.8374_8384del11ins3",
    }
    assert all(variant["gene_symbol"] == "BRCA2" for variant in variants)


def test_markdown_parser_binds_grouped_gene_headers_and_counts():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2

Genetic variants identified

| BRCA1 |  |  | BRCA2 |  |  |
|---|---|---|---|---|---|
| Exon | Nucleotide change | Number of families | Exon | Nucleotide change | Number of families |
| 11 | c.2193_2197del5 | 5 | 11 | c.5213_5216del4 | 1 |
| 2 | c.68_69delAG | 2 | 3 | c.115delG | 1 |
| 24 | c.5503C>T | 1 | 23 | c.9117G>A | 2 |
|  |  |  | 15 | c.7436_7437-2delAGAT | 1 |
"""

    variants = extractor._parse_markdown_table_variants(text, "BRCA2")
    by_identity = {
        variant.get("cdna_notation") or variant.get("legacy_notation"): variant
        for variant in variants
    }

    assert set(by_identity) == {
        "5213_5216del4",
        "c.115delG",
        "c.9117G>A",
        "c.7436_7437-2delAGAT",
    }
    assert (
        by_identity["5213_5216del4"]["penetrance_data"]["total_carriers_observed"] == 1
    )
    assert by_identity["c.9117G>A"]["penetrance_data"]["total_carriers_observed"] == 2


def test_grouped_gene_columns_do_not_confuse_suffix_colliding_notations():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2

| BRCA1 |  | BRCA2 |  |
|---|---|---|---|
| Exon | Nucleotide change | Exon | Nucleotide change |
| 11 | c.2115delG | 3 | c.115delG |
"""

    brca1 = extractor._extract_variants_from_tables(text, "BRCA1")
    brca2 = extractor._extract_variants_from_tables(text, "BRCA2")

    assert {row.get("cdna_notation") for row in brca1} == {"c.2115delG"}
    assert {row.get("cdna_notation") for row in brca2} == {"c.115delG"}


def test_source_attribution_filters_grouped_header_sibling_gene_columns():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2

Genetic variants identified

| BRCA1 |  |  | BRCA2 |  |  |
|---|---|---|---|---|---|
| Exon | Nucleotide change | Number of families | Exon | Nucleotide change | Number of families |
| 2 | c.68_69delAG | 2 | 3 | c.115delG | 1 |
| 11 | c.2193_2197del5 | 5 | 11 | c.5213_5216del4 | 1 |
"""
    extracted = {
        "variants": [
            {
                "gene_symbol": "BRCA2",
                "cdna_notation": "c.68_69delAG",
                "source_table": "Table 2",
            },
            {
                "gene_symbol": "BRCA2",
                "cdna_notation": "c.115delG",
                "source_table": "Table 2",
            },
            {
                "gene_symbol": "BRCA2",
                "cdna_notation": "c.2193_2197del",
                "source_table": "Table 2",
            },
            {
                "gene_symbol": "BRCA2",
                "cdna_notation": "c.5213_5216del",
                "source_table": "Table 2",
            },
        ]
    }

    filtered = extractor._filter_by_gene(extracted, "BRCA2", text)

    assert [variant["cdna_notation"] for variant in filtered["variants"]] == [
        "c.115delG",
        "c.5213_5216del",
    ]


def test_table_regex_candidates_exclude_secondary_study_summary_before_merge():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 1

BRCA1 variants observed in the present cohort

| Gene | cDNA | Protein | Reference |
|---|---|---|---|
| BRCA1 | c.181T>G | p.Cys61Gly | ClinVar |

### Table 4

Summary of Brazilian BRCA1 and/or BRCA2 studies

| Sample size | Genetic test performed | Authors, year |
|---|---|---|
| 137 | BRCA1 c.68_69delAG and BRCA2 c.5946delT | Ewald, 2011 |
| 616 | BRCA1 c.4034delA and BRCA2 c.8537_8538delAG | Schayek, 2015 |
"""

    candidates = extractor._extract_variants_from_tables(text, "BRCA1")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="BRCA1",
        document_text=text,
    )

    eligible_names = {
        variant.get("cdna_notation") or variant.get("protein_notation")
        for variant in eligible
    }
    assert eligible_names == {"c.181T>G"}
    assert {
        v.get("protein_notation") for v in eligible if v.get("protein_notation")
    } == {"C61G"}
    assert {item["reason"] for item in skipped} == {"secondary_study_table"}
    assert {item["variant"] for item in skipped} == {
        "c.68_69delAG",
        "c.5946delT",
        "c.4034delA",
        "c.8537_8538delAG",
    }
    primary = next(v for v in eligible if v.get("cdna_notation") == "c.181T>G")
    assert primary["source_table_caption"].startswith("### Table 1")
    assert primary["source_table_headers"] == [
        "Gene",
        "cDNA",
        "Protein",
        "Reference",
    ]


def test_linked_supplement_description_rejects_external_database_compilation():
    extractor = ExpertExtractor(models=["test-model"])
    document = """
**Table S4 BRCA1 variants identified in the current enrolled cohort**
_link_: cohort_variants.xlsx

**Table S6 Total BRCA1 variants in public variant databases and registries**
This workbook contains the database export used for comparison.
_link_: database_catalog.xlsx

**Table S7 Chinese BRCA1 variants shared with worldwide populations**
_link_: population_comparison.xlsx
"""
    candidates = [
        {
            "gene_symbol": "BRCA1",
            "cdna_notation": "c.123A>G",
            "source_table": "Nested file: cohort_variants.xlsx",
            "evidence_quote": "Target row: | BRCA1 | c.123A>G |",
        },
        {
            "gene_symbol": "BRCA1",
            "cdna_notation": "c.456C>T",
            "source_table": "Nested file: database_catalog.xlsx",
            "evidence_quote": "Target row: | BRCA1 | c.456C>T |",
        },
        {
            "gene_symbol": "BRCA1",
            "cdna_notation": "c.789G>A",
            "source_table": "Nested file: population_comparison.xlsx",
            "evidence_quote": "Target row: | BRCA1 | c.789G>A | - |",
        },
        {
            "gene_symbol": "BRCA1",
            "cdna_notation": "c.999A>G",
            "source_table": "Nested file: prefix_database_catalog.xlsx",
            "evidence_quote": "Target row: | BRCA1 | c.999A>G |",
        },
    ]

    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="BRCA1",
        document_text=document,
    )

    assert [row["cdna_notation"] for row in eligible] == ["c.123A>G", "c.999A>G"]
    assert [(row["variant"], row["reason"]) for row in skipped] == [
        ("c.456C>T", "secondary_study_table"),
        ("c.789G>A", "secondary_study_table"),
    ]


def test_supplement_description_join_normalizes_encoded_query_and_path_names():
    extractor = ExpertExtractor(models=["test-model"])
    document = """
**Table S2 Total BRCA2 variants compiled from public databases**
_link_: https://publisher.example/files/Table%20S2.xlsx?download=1
"""
    candidate = {
        "gene_symbol": "BRCA2",
        "cdna_notation": "c.9117G>A",
        "source_file": "recovered/cohort/Table S2.xlsx",
        "evidence_quote": "Target row: | BRCA2 | c.9117G>A |",
    }

    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        [candidate], target_gene="BRCA2", document_text=document
    )

    assert eligible == []
    assert [(item["variant"], item["reason"]) for item in skipped] == [
        ("c.9117G>A", "secondary_study_table")
    ]


def test_supplement_basename_collision_combines_descriptions_fail_closed():
    extractor = ExpertExtractor(models=["test-model"])
    document = """
**Table S1 Total variants compiled from public databases**
_link_: comparison/variants.xlsx

**Table S2 Variants identified in our enrolled cohort**
_link_: cohort/variants.xlsx
"""
    descriptions = extractor._linked_supplement_descriptions(document)
    assert descriptions["variants.xlsx"] == {
        "Table S1 Total variants compiled from public databases",
        "Table S2 Variants identified in our enrolled cohort",
    }
    candidate = {
        "gene_symbol": "BRCA2",
        "cdna_notation": "c.5946delT",
        "source_file": "cohort/variants.xlsx",
        "evidence_quote": "Target row: | BRCA2 | c.5946delT |",
    }

    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        [candidate], target_gene="BRCA2", document_text=document
    )

    assert eligible == []
    assert skipped[0]["reason"] == "secondary_study_table"


def test_supplement_description_join_stops_at_new_bold_description():
    extractor = ExpertExtractor(models=["test-model"])
    document = """
**Table S1 Total variants compiled from public databases**
The S1 link was unavailable in this legacy conversion.

**Table S2 Variants identified in our enrolled cohort**
_link_: cohort variants.xlsx
"""

    descriptions = extractor._linked_supplement_descriptions(document)

    assert descriptions == {
        "cohort variants.xlsx": {"Table S2 Variants identified in our enrolled cohort"}
    }


def test_folded_table_parser_carries_nested_filename_into_supplement_filter():
    extractor = ExpertExtractor(models=["test-model"])
    document = """
**Table S4 BRCA1 variants identified in the current enrolled cohort**
_link_: cohort_variants.xlsx

**Table S6 Total BRCA1 variants in public variant databases and registries**
_link_: database_catalog.xlsx

##### Nested file: cohort_variants.xlsx
| Gene | cDNA |
|---|---|
| BRCA1 | c.123A>G |

##### Nested file: database_catalog.xlsx
| Gene | cDNA |
|---|---|
| BRCA1 | c.456C>T |
"""

    candidates = extractor._extract_variants_from_tables(document, "BRCA1")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="BRCA1",
        document_text=document,
    )

    assert [(row["cdna_notation"], row["source_file"]) for row in eligible] == [
        ("c.123A>G", "cohort_variants.xlsx")
    ]
    assert [(row["variant"], row["reason"]) for row in skipped] == [
        ("c.456C>T", "secondary_study_table")
    ]


def test_folded_table_parser_preserves_spaced_nested_filename():
    extractor = ExpertExtractor(models=["test-model"])
    document = """
**Table S6 Total BRCA1 variants compiled from public databases**
_link_: database%20catalog.xlsx?download=1

##### Nested file: recovered/database catalog.xlsx | Sheet 1
| Gene | cDNA |
|---|---|
| BRCA1 | c.456C>T |
"""

    candidates = extractor._extract_variants_from_tables(document, "BRCA1")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="BRCA1",
        document_text=document,
    )

    assert eligible == []
    assert {candidate["source_file"] for candidate in candidates} == {
        "database catalog.xlsx"
    }
    assert [(row["variant"], row["reason"]) for row in skipped] == [
        ("c.456C>T", "secondary_study_table")
    ]


def test_table_merge_records_secondary_study_abstentions():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 1
BRCA1 variants observed in the present cohort
| Gene | cDNA | Protein |
|---|---|---|
| BRCA1 | c.181T>G | p.Cys61Gly |

### Table 4
Summary of prior BRCA1 studies
| Genetic test performed | Authors, year |
|---|---|
| BRCA1 c.4034delA | Schayek, 2015 |
"""
    candidates = extractor._extract_variants_from_tables(text, "BRCA1")
    merged = extractor._merge_table_variants_with_overflow_qc(
        {"variants": [], "extraction_metadata": {}},
        candidates,
        "27741520",
        target_gene="BRCA1",
        document_text=text,
    )

    assert len(merged["variants"]) == 1
    assert merged["variants"][0]["cdna_notation"] == "c.181T>G"
    assert merged["variants"][0]["protein_notation"] == "C61G"
    metadata = merged["extraction_metadata"]
    assert metadata["table_merge_candidate_count"] == 3
    assert metadata["table_merge_eligible_count"] == 2
    assert metadata["table_merge_skipped"] == [
        {
            "variant": "c.4034delA",
            "reason": "secondary_study_table",
            "source_table": "Table 4",
            "quote": "| BRCA1 c.4034delA | Schayek, 2015 |",
        }
    ]


def test_table_merge_enriches_missing_count_without_overwriting_llm_count():
    extractor = ExpertExtractor(models=["gpt-4"])
    extracted = {
        "variants": [
            {
                "gene_symbol": "BRCA2",
                "cdna_notation": "c.5645C>G",
                "patients": {},
                "penetrance_data": {},
            },
            {
                "gene_symbol": "BRCA2",
                "cdna_notation": "c.469_470delAA",
                "patients": {"count": 2},
                "penetrance_data": {"total_carriers_observed": 2},
            },
        ],
        "extraction_metadata": {},
    }
    table_rows = [
        {
            "gene_symbol": "BRCA2",
            "cdna_notation": "c.5645C>G",
            "patients": {"count": 1},
            "penetrance_data": {"total_carriers_observed": 1},
            "count_provenance": {"carriers_count_type": "family_count"},
            "source_table": "Table 2",
        },
        {
            "gene_symbol": "BRCA2",
            "cdna_notation": "c.469_470delAA",
            "patients": {"count": 99},
            "penetrance_data": {"total_carriers_observed": 99},
        },
    ]

    merged = extractor._merge_table_variants(extracted, table_rows)

    first, second = merged["variants"]
    assert first["patients"]["count"] == 1
    assert first["penetrance_data"]["total_carriers_observed"] == 1
    assert first["count_provenance"]["carriers_count_type"] == "family_count"
    assert first["source_table"] == "Table 2"
    assert second["patients"]["count"] == 2
    assert second["penetrance_data"]["total_carriers_observed"] == 2
    assert merged["extraction_metadata"]["table_merge_enriched"] == 1


def test_table_merge_abstains_when_one_cell_mix_cannot_bind_variant_to_gene():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2
BRCA1 and BRCA2 variants observed in hereditary cancer probands
| Findings |
|---|
| BRCA1 c.181T>G and BRCA2 c.5946delT |
"""
    candidates = extractor._extract_variants_from_tables(text, "BRCA1")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="BRCA1",
        document_text=text,
    )

    assert eligible == []
    assert {item["reason"] for item in skipped} == {"gene_ambiguous"}
    assert {item["variant"] for item in skipped} == {
        "c.181T>G",
        "c.5946delT",
    }


def test_table_candidate_filter_ignores_neighboring_row_genes():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2
Current-study variants in unrelated probands
| Patient | Gene | Nucleotide change | Phenotype |
|---|---|---|---|
| 1 | KCNE2 | 161 T>C | affected |
| 2 | RYR2 | 649 A>G | affected |
| 3 | KCNQ1 | 905 C>T | affected |
"""
    candidates = extractor._parse_markdown_table_variants(text, "RYR2")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="RYR2",
        document_text=text,
    )

    assert [variant["cdna_notation"] for variant in eligible] == ["c.649A>G"]
    assert skipped == []
    quote = eligible[0]["evidence_quote"]
    assert "Previous row: | 1 | KCNE2" in quote
    assert "Target row: | 2 | RYR2" in quote
    assert "Next row: | 3 | KCNQ1" in quote
    assert eligible[0]["key_quotes"] == [quote]


def test_table_candidate_filter_binds_unprefixed_cdna_beside_modifier_gene():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2
Current-study variants in unrelated probands
| Patient | Gene | Nucleotide change | Modifier polymorphisms | Phenotype |
|---|---|---|---|---|
| 1 | RYR2 | 7175 A>G | R1047L-KCNH2 | affected |
"""
    candidates = [
        *extractor._parse_markdown_table_variants(text, "RYR2"),
        *extractor._extract_variants_from_tables(text, "RYR2"),
    ]
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="RYR2",
        document_text=text,
    )

    assert {variant.get("cdna_notation") for variant in eligible} == {"c.7175A>G"}
    assert [(item["variant"], item["reason"]) for item in skipped] == [
        ("R1047L", "wrong_gene")
    ]


def test_table_candidate_filter_forward_fills_blank_gene_cells():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 3
Current-study RYR2 and KCNQ1 variants
| Gene | Nucleotide change | Phenotype |
|---|---|---|
| RYR2 | 1258 C>T | affected |
|  | 14864 G>A | affected |
| KCNQ1 | 940 G>A | affected |
"""
    candidates = extractor._parse_markdown_table_variants(text, "RYR2")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="RYR2",
        document_text=text,
    )

    assert [variant["cdna_notation"] for variant in eligible] == [
        "c.1258C>T",
        "c.14864G>A",
    ]
    assert skipped == []
    attribution = extractor._source_gene_attribution(text)
    assert attribution[("table 3", "14864G>A")] == {"RYR2"}
    assert attribution[("table 3", "940G>A")] == {"KCNQ1"}


def test_table_candidate_filter_retains_gene_bearing_header_as_fail_closed_signal():
    extractor = ExpertExtractor(models=["gpt-4"])
    candidate = {
        "cdna_notation": "c.181T>G",
        "source_table": "Table 1",
        "evidence_quote": (
            "Header: | RYR2 variant | KCNQ1 variant |\n"
            "Target row: | c.181T>G | c.940G>A |"
        ),
    }

    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        [candidate], target_gene="RYR2"
    )

    assert eligible == []
    assert [(item["variant"], item["reason"]) for item in skipped] == [
        ("c.181T>G", "gene_ambiguous")
    ]


def test_present_study_neighbor_does_not_legalize_historical_row():
    extractor = ExpertExtractor(models=["gpt-4"])
    candidate = {
        "cdna_notation": "c.4034delA",
        "source_table": "Table 4",
        "source_table_caption": "Summary of prior BRCA1 studies",
        "evidence_quote": (
            "Header: | Study | Variant |\n"
            "Previous row: | Present study | c.181T>G |\n"
            "Target row: | Ewald et al., 2011 | c.4034delA |"
        ),
    }

    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        [candidate], target_gene="BRCA1"
    )

    assert eligible == []
    assert [(item["variant"], item["reason"]) for item in skipped] == [
        ("c.4034delA", "secondary_study_table")
    ]


def test_present_study_target_row_survives_secondary_table_caption():
    extractor = ExpertExtractor(models=["gpt-4"])
    candidate = {
        "cdna_notation": "c.181T>G",
        "source_table": "Table 4",
        "source_table_caption": "Summary of prior BRCA1 studies",
        "evidence_quote": (
            "Header: | Study | Variant |\n"
            "Previous row: | Ewald et al., 2011 | c.4034delA |\n"
            "Target row: | Present study | c.181T>G |"
        ),
    }

    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        [candidate], target_gene="BRCA1"
    )

    assert eligible == [candidate]
    assert skipped == []


def test_table_candidate_filter_binds_multi_gene_row_per_cell():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 1
Compound variants observed in probands
| Variant 1 | Variant 2 |
|---|---|
| RYR2- p.Ala2317Glu | SCN5A- p.Gln692Lys |
"""
    candidates = extractor._extract_variants_from_tables(text, "RYR2")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        candidates,
        target_gene="RYR2",
        document_text=text,
    )

    assert [variant["protein_notation"] for variant in eligible] == ["A2317E"]
    assert [(item["variant"], item["reason"]) for item in skipped] == [
        ("Q692K", "wrong_gene")
    ]


def test_deterministic_parser_filters_generic_noncardiac_table_titles():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. BRCA1 variants observed in hereditary cancer probands
| Nucleotide | Variant | No. of patients |
|---|---|---|
| 181 T>G | C61G | 3 |

Table 2. TP53 variants observed in hereditary cancer probands
| Nucleotide | Variant | No. of patients |
|---|---|---|
| 743 G>A | R248Q | 5 |
"""

    variants = extractor._parse_markdown_table_variants(text, "TP53")

    assert [v["protein_notation"] for v in variants] == ["R248Q"]
    assert variants[0]["cdna_notation"] == "c.743G>A"
    assert variants[0]["source_location"].startswith("Table 2.")


def test_deterministic_parser_marks_controls_unaffected_and_continues_to_later_table():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2

Control variants found in reference alleles

| Exon | Nucleotide change | Variant | Mutation type | Number | Status |
|---|---|---|---|---|---|
| 2 | 52 C>T | R18W | Missense | 1 | Rare control |
| 2 | 100 C>T | R34C | Missense | 44 | Polymorphism |

### Table 4

Compendium of Brugada syndrome-associated SCN5A mutations

| Exon | Nucleotide change | Coding effect | Mutation type | Number | Center |
|---|---|---|---|---|---|
| Exon 28 | 5350 G>A | E1784K* | Missense | 14 | 1, 2, 5, 6, 7 |
| Exon 12 | 2582_2583delTT | F861WfsX90* | Frame shift | 11 | 3, 7 |
"""

    variants = extractor._parse_markdown_table_variants(text, "SCN5A")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"R18W", "R34C", "E1784K", "F861WfsX90"}
    assert by_protein["R18W"]["clinical_significance"] == "benign"
    assert by_protein["R18W"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": 0,
        "unaffected_count": 1,
    }
    assert by_protein["R34C"]["penetrance_data"] == {
        "total_carriers_observed": 44,
        "affected_count": 0,
        "unaffected_count": 44,
    }
    assert by_protein["E1784K"]["cdna_notation"] == "c.5350G>A"
    assert by_protein["E1784K"]["penetrance_data"]["total_carriers_observed"] == 14
    assert by_protein["F861WfsX90"]["source_location"] == "Table 4"


def test_deterministic_parser_preserves_affected_unaffected_counts():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. KCNH2 affected and unaffected carriers

| protein | affected | unaffected |
|---------|----------|------------|
| p.Lys897Thr | 3 | 4 |
| p.Arg1047Leu | 4 | 10 |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNH2")

    by_protein = {v["protein_notation"]: v for v in variants}
    pen = by_protein["p.Lys897Thr"]["penetrance_data"]
    assert pen["total_carriers_observed"] == 7
    assert pen["affected_count"] == 3
    assert pen["unaffected_count"] == 4

    pen = by_protein["p.Arg1047Leu"]["penetrance_data"]
    assert pen["total_carriers_observed"] == 14
    assert pen["affected_count"] == 4
    assert pen["unaffected_count"] == 10


def test_deterministic_parser_recovers_grouped_phenotype_subheaders():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 2. SCN5A mutations in this cohort

| Exon | DNA change | Protein change | Number of patients | Novel | Comment |
| --- | --- | --- | --- | --- | --- |
| BrS+ | BrS− |  |  |  |  |
| 9 | c.1127G>A | p.(Arg376His) | 6 | 6 a | primary | Yes |
| 15 | c.2268_2271del | p.(Phe756Leufs*8) | 1 | 3 b | primary | Yes |
"""

    variants = extractor._parse_markdown_table_variants(text, "SCN5A")
    by_cdna = {variant["cdna_notation"]: variant for variant in variants}

    assert by_cdna["c.1127G>A"]["penetrance_data"] == {
        "total_carriers_observed": 12,
        "affected_count": 6,
        "unaffected_count": 6,
    }
    assert by_cdna["c.2268_2271del"]["penetrance_data"] == {
        "total_carriers_observed": 4,
        "affected_count": 1,
        "unaffected_count": 3,
    }
    repaired = by_cdna["c.1127G>A"]
    assert repaired["locator_extra"]["grouped_count_subheaders"] is True
    assert repaired["count_provenance"]["affected_column_label"].endswith("BrS+")
    assert repaired["count_provenance"]["unaffected_column_label"].endswith("BrS−")

    # A source-structural grouped row overrides a model/verifier's flattened
    # first-column interpretation when the deterministic row is merged again.
    existing = {
        "variants": [
            {
                "gene_symbol": "SCN5A",
                "cdna_notation": "c.1127G>A",
                "protein_notation": "p.Arg376His",
                "patients": {"count": 6},
                "penetrance_data": {
                    "total_carriers_observed": 6,
                    "affected_count": None,
                    "unaffected_count": None,
                },
                "claim_verification": {"verdict": "directly_supported"},
            }
        ],
        "extraction_metadata": {},
    }
    original_verification = existing["variants"][0]["claim_verification"]
    merged = extractor._merge_table_variants(
        existing,
        [by_cdna["c.1127G>A"]],
        allow_new_variants=False,
        repair_grouped_counts=True,
    )
    row = merged["variants"][0]
    assert row["penetrance_data"] == {
        "total_carriers_observed": 12,
        "affected_count": 6,
        "unaffected_count": 6,
    }
    assert row["claim_verification"] is original_verification
    assert row["deterministic_count_repair"]["source"] == (
        "deterministic_grouped_header"
    )

    # Post-filter repair is existing-only: a deterministic row cannot re-add a
    # variant removed by gene/artifact/adjudication gates.
    absent = extractor._merge_table_variants(
        {"variants": [], "extraction_metadata": {}},
        [by_cdna["c.2268_2271del"]],
        allow_new_variants=False,
        repair_grouped_counts=True,
    )
    assert absent["variants"] == []


def test_grouped_count_repair_requires_complete_consistent_source_partitions():
    extractor = ExpertExtractor(models=["gpt-4"])
    existing = {
        "variants": [
            {
                "gene_symbol": "SCN5A",
                "cdna_notation": "c.1127G>A",
                "patients": {"count": 6},
                "penetrance_data": {
                    "total_carriers_observed": 6,
                    "affected_count": None,
                    "unaffected_count": None,
                },
                "claim_verification": {"verdict": "directly_supported"},
            }
        ],
        "extraction_metadata": {},
    }
    inconsistent = {
        "gene_symbol": "SCN5A",
        "cdna_notation": "c.1127G>A",
        "patients": {"count": 12},
        "penetrance_data": {
            "total_carriers_observed": 12,
            "affected_count": 6,
            "unaffected_count": 5,
        },
        "locator_extra": {"grouped_count_subheaders": True},
        "count_provenance": {
            "affected_column_label": "Number of patients / BrS+",
            "unaffected_column_label": "Number of patients / BrS-",
        },
    }

    repaired = extractor._merge_table_variants(
        existing,
        [inconsistent],
        allow_new_variants=False,
        repair_grouped_counts=True,
    )

    assert repaired["variants"][0]["penetrance_data"] == {
        "total_carriers_observed": 6,
        "affected_count": None,
        "unaffected_count": None,
    }
    assert "deterministic_count_repair" not in repaired["variants"][0]


def test_markdown_parser_does_not_accept_letter_suffix_outside_grouped_header():
    extractor = ExpertExtractor(models=["gpt-4"])
    variants = extractor._parse_markdown_table_variants(
        """
Table 1. KCNH2 observations

| protein | carriers |
| --- | --- |
| p.Lys897Thr | 12q |
""",
        "KCNH2",
    )

    assert variants[0]["penetrance_data"]["total_carriers_observed"] is None


def test_markdown_parser_does_not_treat_variant_cell_as_grouped_subheader():
    extractor = ExpertExtractor(models=["gpt-4"])
    variants = extractor._parse_markdown_table_variants(
        """
Table 1. SCN5A observations

| DNA change | Number of patients | Comment |
| --- | --- | --- |
| BrS+ | p.Arg376His | BrS- |
| c.1127G>A | 6 | primary |
""",
        "SCN5A",
    )

    assert not any(
        (variant.get("locator_extra") or {}).get("grouped_count_subheaders")
        for variant in variants
    )


def test_deterministic_parser_preserves_zero_in_a_later_mapped_column():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. KCNH2 phenotype observations

| protein | affected | affected |
|---------|----------|----------|
| p.Lys897Thr | | 0 |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNH2")

    penetrance = variants[0]["penetrance_data"]
    assert penetrance["affected_count"] == 0
    assert penetrance["total_carriers_observed"] is None
    assert penetrance["unaffected_count"] is None


def test_markdown_caption_row_scopes_gene_without_gene_column():
    """A caption emitted as a table row (no per-row Gene column) must scope the
    table to the gene it names. Regression for PMID 26669661, where a KCNQ1
    supplemental table leaked all rows into an SCN5A run (1 -> 161 variants)."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| **Supplemental Table 1. *KCNQ1* variants by location and type** | | | | |
| --- | --- | --- | --- | --- |
| **Amino acid change** | **Nucleotide change** | **Location** | **Total families** | **Total carriers** |
| p.(Tyr111Cys) | c.332A>G | N-terminus | 3 | 9 |
| p.(Pro117Leu) | c.350C>T | N-terminus | 1 | 3 |
"""

    # The caption names KCNQ1, so an SCN5A run must claim nothing.
    assert extractor._parse_markdown_table_variants(text, "SCN5A") == []

    # The same table is kept for the gene it actually describes.
    kcnq1 = extractor._parse_markdown_table_variants(text, "KCNQ1")
    assert {v["cdna_notation"] for v in kcnq1} == {"c.332A>G", "c.350C>T"}


def test_markdown_no_caption_no_gene_column_is_not_oversuppressed():
    """A gene-column-less table with no gene named anywhere stays claimable by
    the target gene (single-gene papers must not regress)."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| **Amino acid change** | **Nucleotide change** | **Location** | **Total carriers** |
| --- | --- | --- | --- |
| p.(Tyr111Cys) | c.332A>G | N-terminus | 9 |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNQ1")
    assert [v["cdna_notation"] for v in variants] == ["c.332A>G"]


def test_markdown_gene_column_filters_rows_in_multigene_table():
    """A Gene column filters off-target rows without a built-in gene registry."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| **Gene** | **Amino acid change** | **Nucleotide change** | **Total carriers** |
| --- | --- | --- | --- |
| SCN5A | p.(Arg18Gln) | c.53G>A | 4 |
| PALB2 | p.(Gly1038Asp) | c.3113G>A | 4 |
| ATM | p.(Val2424Gly) | c.7271T>G | 3 |
| KCNH2 | p.(Pro1093Leu) | c.3278C>T | 2 |
| KCNQ1 | p.(Tyr111Cys) | c.332A>G | 9 |
"""

    variants = extractor._parse_markdown_table_variants(text, "SCN5A")
    assert [v["cdna_notation"] for v in variants] == ["c.53G>A"]


def test_markdown_parser_infers_open_vocabulary_unnamed_gene_groups():
    """Rowspan structure, not a built-in gene list, scopes unnamed groups."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
|  | Nucleotide change | Amino acid change | No. of patients |
|---|---|---|---|
| PALB2 | c.3113G>A | p.(Gly1038Asp) | 4 |
|  | c.2257C>T | p.(Arg753Ter) | 2 |
| ATM | c.7271T>G | p.(Val2424Gly) | 3 |
|  | c.8147T>C | p.(Val2716Ala) | 5 |
"""

    variants = extractor._parse_markdown_table_variants(text, "PALB2")
    assert [variant["cdna_notation"] for variant in variants] == [
        "c.3113G>A",
        "c.2257C>T",
    ]


def test_markdown_parser_accepts_header_without_outer_pipe_borders():
    """A borderless header must use the same position-preserving split as rows."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Gene | Amino acid change | Nucleotide change | Total carriers
| --- | --- | --- | --- |
| BRCA2 | p.(Ser1982Argfs) | c.5946delT | 2 |
| PALB2 | p.(Gly1038Asp) | c.3113G>A | 4 |
"""

    assert extractor._is_variant_table_header(
        "Gene | Amino acid change | Nucleotide change | Total carriers"
    )
    variants = extractor._parse_markdown_table_variants(text, "BRCA2")
    assert [variant["cdna_notation"] for variant in variants] == ["c.5946delT"]


def test_markdown_parser_preserves_blank_gene_column_and_rejects_family_history_counts():
    """Column position and semantic roles must survive blank group headers.

    The first row of each gene group fills an otherwise unnamed gene column;
    continuation rows leave it blank.  ``No. of cases <= 50`` is family-history
    context in this clinical-characteristics table, not genotyped carriers. The
    source paper is only a regression fixture; no source identity reaches the
    parser.
    """
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 1

| Ethnicity | Women analysed |
|---|---|
| Malay | 91 |

### Table 5

Family characteristics and pathological characteristics of breast cancers of individuals with deleterious BRCA1 and BRCA2 mutations

|  | Nucleotide change | AA change | Age of diagnosis of breast cancer | No. of breast/ovarian cancers in family | Mean age diagnosis (Breast cancer) | No. of cases (Breast cancer <= 50) | ER |
|---|---|---|---|---|---|---|---|
| BRCA1 | 180 delA | STOP 22 | 55 | 2 | 43 | 1 | - |
|  | 185 delAG | STOP 39 | 33 | 1 | 33 | 1 | - |
| BRCA2 | 490 delCT | STOP 99 | 39 | 2 | 56 | 1 | - |
|  | 1184 insA | STOP 326 | 34 | 1 | 34 | 1 | + |
"""

    variants = extractor._parse_markdown_table_variants(text, "BRCA2")

    assert [v["cdna_notation"] for v in variants] == [None, None]
    assert [v["legacy_notation"] for v in variants] == [
        "490delCT",
        "1184insA",
    ]
    assert [v["source_notation"] for v in variants] == ["490 delCT", "1184 insA"]
    assert all(v["patients"]["count"] == 1 for v in variants)
    # "Age of diagnosis of breast cancer" dates each listed individual's own
    # diagnosis, so the row is affected; the family-history columns add nothing.
    assert all(v["penetrance_data"].get("affected_count") == 1 for v in variants)
    assert all(v["penetrance_data"].get("unaffected_count") is None for v in variants)
    assert all(v["source_ref"] == "Table 5" for v in variants)
    first = variants[0]
    assert first["column_ref"] == "implicit one carrier per clinical row"
    assert first["count_provenance"]["affected_column_label"] is None
    assert first["count_provenance"]["affected_count_type"] is None
    assert "Header:" in first["evidence_quote"]
    assert "Target row: | BRCA2 | 490 delCT" in first["evidence_quote"]
    assert "Next row: |  | 1184 insA" in first["evidence_quote"]
    assert first["key_quotes"] == [first["evidence_quote"]]


def test_large_table_dedupe_prefers_authoritative_mutation_list_over_restatement():
    """A clinical restatement must not be added to the mutation-list count."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
### Table 2

| No. |  | Exon | Nucleotide change | AA change | Family (No.) |
|---|---|---|---|---|---|
| 1 | BRCA1 | 2 | 180 delA | STOP 22 | 1 |
| 1 | BRCA2 | 3 | 490 delCT | STOP 99 | 2 |

### Table 5

Family characteristics of individuals with deleterious BRCA mutations

|  | Nucleotide change | AA change | Age of diagnosis | No. of cancers in family | Mean age diagnosis | No. of cases (Breast cancer <= 50) |
|---|---|---|---|---|---|---|
| BRCA1 | 180 delA | STOP 22 | 55 | 2 | 43 | 1 |
| BRCA2 | 490 delCT | STOP 99 | 39 | 2 | 56 | 1 |
|  | 490 delCT | STOP 99 | 51 | 4 | 45 | 3 |
"""

    parsed = extractor._parse_markdown_table_variants(text, "BRCA2")
    deduped = extractor._dedupe_table_variants(parsed)

    assert [v["cdna_notation"] for v in deduped] == [None]
    assert [v["legacy_notation"] for v in deduped] == ["490delCT"]
    variant = deduped[0]
    assert variant["patients"]["count"] == 2
    assert variant["penetrance_data"]["affected_count"] is None
    assert variant["source_ref"] == "Table 2"
    assert variant["count_provenance"]["carriers_count_type"] == "family_count"


def test_bare_family_identifier_remains_one_row_not_a_numeric_carrier_count():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| Family | Mutation | Phenotype |
|---|---|---|
| 101 | p.Arg176Trp | affected |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNH2")

    assert len(variants) == 1
    assert variants[0]["patients"]["count"] == 1
    assert (
        variants[0]["count_provenance"]["carriers_column_label"]
        == "implicit one carrier per clinical row"
    )


def test_fixed_width_parser_reads_pdftotext_layout_rows():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 5: SCN5A mutations (442 patients, 445 mutations, 185 unique mutations)

SCN5A mutation (c.)            exon              Mutant (p.)    Functional effect   n
Truncation mutations [n=81 mutations, 44 distinct mutations]
c127C>T                       2         pArg43*                Loss of function     1
c393-1C>T                     4                                Loss of function     1
c5350G>A                      28        pGlu1784Lys            Gain of function     69
c4519-4527del                 26        pGln1507_Pro1509del                        9
"""

    variants = extractor._parse_fixed_width_table_variants(text, "SCN5A")

    by_variant = {v["protein_notation"] or v["cdna_notation"]: v for v in variants}
    assert set(by_variant) == {
        "p.Arg43*",
        "c.393-1C>T",
        "p.Glu1784Lys",
        "p.Gln1507_Pro1509del",
    }
    assert by_variant["p.Glu1784Lys"]["cdna_notation"] == "c.5350G>A"
    assert (
        by_variant["p.Glu1784Lys"]["penetrance_data"]["total_carriers_observed"] == 69
    )
    assert by_variant["c.393-1C>T"]["penetrance_data"].get("affected_count") is None


def test_fixed_width_parser_reads_wes_gene_column_rows():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplemental Table 1: Compendium of variants identified by WES testing

Position          Desig   Gene    Location   Nucleotide         Amino Acid       Zygosity
Chr1: 116311152   VUS     CASQ2   Exon 1     c.11C>T            p.T4I            Het
Chr1: 237433824   VUS     RYR2    Exon 2     c.76G>A            p.A26T           Het
Chr1: 237608827   VUS     RYR2    IVS        c.1292+5T>C        N/A              Het
"""

    variants = extractor._parse_fixed_width_table_variants(text, "RYR2")

    by_variant = {v["protein_notation"] or v["cdna_notation"]: v for v in variants}
    assert set(by_variant) == {"p.A26T", "c.1292+5T>C"}
    assert by_variant["p.A26T"]["cdna_notation"] == "c.76G>A"
    assert by_variant["p.A26T"]["source_location"] == "Supplemental Table 1"
    assert by_variant["c.1292+5T>C"]["penetrance_data"].get("affected_count") is None


def test_fixed_width_parser_reads_patient_mutation_rows_under_gene_table_title():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplementary Table 2. RyR2 mutations in CPVT patients.

  # Patient   RyR2 Mutation   Blood glucose (mg/dl) 2h
        #1       P2404T                 187
        #2       K4392R                 147
        #3       L2534V                 192
"""

    variants = extractor._parse_fixed_width_table_variants(text, "RYR2")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"P2404T", "K4392R", "L2534V"}
    assert by_protein["P2404T"]["source_location"].startswith("Supplementary Table 2.")
    assert by_protein["P2404T"]["penetrance_data"]["total_carriers_observed"] == 1


def test_fixed_width_lqt_etable_rows_are_gene_scoped_and_keep_protein_counts():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
eTable 1. LQT1 Mutations or Rare Variants
                          Mutation    site     Site             N   Female    Proband       Mean QTc     Syncope    CA/VF
              c.153C>A      p.Y51X    N        N/C-term         1        0              1         443          1            0
         c.1022C>T p.A341V        MS   S5-pore-S6   35      20        11        500        23         7
          c.1032 G>A p.A344A splicing       MS   S5-pore-S6   47      26        24        494        23         4
                 * p.A178-G189del     C-loop   non-pore MS      1        1              1         471          0            0
    ****** p.Q361_K362 ins RQ     C    N/C-term      1       1         1        470         1         0

eTable 2. LQT2 Mutations or Rare Variants
                         c.1003C>T     p.Q335X     N    N/C-term      3      2         1        481        2        0

eTable 3. LQT3 Mutations or Rare Variants
            c.5350G>A      p.E1784K C                    50         23       26         481         5         0 BrS(7)
"""

    variants = extractor._parse_fixed_width_table_variants(text, "KCNQ1")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {
        "p.Y51X",
        "p.A341V",
        "p.A344A",
        "p.A178-G189del",
        "p.Q361_K362insRQ",
    }
    assert by_protein["p.Y51X"]["cdna_notation"] == "c.153C>A"
    assert by_protein["p.A341V"]["penetrance_data"] == {
        "total_carriers_observed": 35,
        "affected_count": 23,
    }
    assert by_protein["p.A344A"]["cdna_notation"] == "c.1032G>A"
    assert all(v["source_location"].startswith("eTable 1.") for v in variants)


def test_pdf_linearized_lqt_etable_reconstructs_rows_for_markdown_parser():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
eTable 1. LQT1 Mutations or Rare Variants
Mutation
site
Site
N
Female
(n)
Proband
(n)
Mean QTc
(proband)
Syncope
(n)
CA/VF
(n)
c.521G>A  p.R147H
MS
non-pore MS
2
1
1
444
1
0
c.1111G>T  p.D317Y  MS
S5-pore-S6
2
1
1
495
2
0
c.1683G>T  p.R561S
C
N/C-term
3
2
0
1
0
c.3093insG  p.G1031fsX
1118
C
N/C-term
2
2
1
525
1
0
N: N-terminus, C: C-terminus, MS: membrane spanning, CA/VF: cardiac arrest
"""

    blocks = extractor._reconstruct_pdf_linearized_tables(text)

    assert len(blocks) == 1
    block = blocks[0]
    assert (
        "| cDNA | Protein | site | Site | No. of patients | Female (n) | "
        "Proband (n) | Mean QTc (proband) | affected | CA/VF (n) |"
    ) in block
    assert (
        "| c.521G>A | p.R147H | MS | non-pore MS | 2 | 1 | 1 | 444 | 1 | 0 |"
    ) in block
    assert (
        "| c.1111G>T | p.D317Y | MS | S5-pore-S6 | 2 | 1 | 1 | 495 | 2 | 0 |"
    ) in block
    assert "| c.1683G>T | p.R561S | C | N/C-term | 3 | 2 | 0 | - | 1 | 0 |" in block
    assert (
        "| c.3093insG | p.G1031fsX1118 | C | N/C-term | 2 | 2 | 1 | 525 | 1 | 0 |"
    ) in block

    variants = extractor._parse_markdown_table_variants(
        extractor._augment_pdf_linearized_tables(text), "KCNQ1"
    )

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {
        "p.R147H",
        "p.D317Y",
        "p.R561S",
        "p.G1031fsX1118",
    }
    assert by_protein["p.R147H"]["cdna_notation"] == "c.521G>A"
    assert by_protein["p.R147H"]["penetrance_data"] == {
        "total_carriers_observed": 2,
        "affected_count": 1,
        "unaffected_count": None,
    }
    assert by_protein["p.D317Y"]["penetrance_data"] == {
        "total_carriers_observed": 2,
        "affected_count": 2,
        "unaffected_count": None,
    }
    assert by_protein["p.R561S"]["penetrance_data"] == {
        "total_carriers_observed": 3,
        "affected_count": 1,
        "unaffected_count": None,
    }
    assert by_protein["p.G1031fsX1118"]["penetrance_data"] == {
        "total_carriers_observed": 2,
        "affected_count": 1,
        "unaffected_count": None,
    }


def test_deterministic_short_circuit_refuses_when_census_saw_counts_but_rows_have_none():
    extractor = ExpertExtractor(models=["gpt-4"])
    identities = [
        {"protein_notation": f"A{idx}V", "penetrance_data": {}} for idx in range(60)
    ]
    counted = [
        {
            "protein_notation": "A561V",
            "penetrance_data": {"total_carriers_observed": 2},
        }
    ]
    census_with_counts = {
        "basis": ["count_columns", "variant_tokens"],
        "risk_flags": [],
    }
    census_without_counts = {
        "basis": ["variant_tokens", "row_count_proxy"],
        "risk_flags": ["no_explicit_carrier_count_columns"],
    }

    assert extractor._allow_deterministic_table_short_circuit(
        counted, census_with_counts, min_variants=1
    )
    assert extractor._allow_deterministic_table_short_circuit(
        identities, census_without_counts, min_variants=1
    )
    assert not extractor._allow_deterministic_table_short_circuit(
        identities, census_with_counts, min_variants=1
    )
    assert not extractor._allow_deterministic_table_short_circuit(
        identities[:1], census_without_counts, min_variants=50
    )


def test_common_success_boundary_audits_nonhuman_abstention():
    extractor = ExpertExtractor(models=["test-model"])
    text = "Canine RYR2 ortholog variants in dogs."

    result = extractor._attempt_extraction(
        Paper(
            pmid="30835254",
            title="Canine RYR2 study",
            gene_symbol="RYR2",
            full_text=text,
        ),
        "test-model",
        text,
        estimated_variants=0,
    )

    assert result.success
    assert result.extracted_data["variants"] == []
    audit = result.extracted_data["extraction_metadata"][
        "patient_row_phenotype_derivation"
    ]
    assert audit == {
        "protocol_version": "patient_row_phenotype_v2",
        "attempted": True,
        "applied": False,
        "paper_variant_count": 0,
        "parsed_patient_table_count": 0,
        "applied_variant_count": 0,
        "newly_applied_variant_count": 0,
        "outcomes": [],
    }


def test_pdf_linearized_table_updates_stale_estimate_for_deterministic_short_circuit():
    extractor = ExpertExtractor(models=["test-model"], tier_threshold=0)
    row_blocks = []
    for idx in range(110):
        pos = 100 + idx
        row_blocks.extend(
            [
                f"c.{pos}G>A  p.R{pos}H",
                "MS",
                "non-pore MS",
                "2",
                "1",
                "1",
                "444",
                "1",
                "0",
            ]
        )
    text = (
        """
eTable 1. LQT1 Mutations or Rare Variants
Mutation
site
Site
N
Female
(n)
Proband
(n)
Mean QTc
(proband)
Syncope
(n)
CA/VF
(n)
"""
        + "\n".join(row_blocks)
        + "\nN: N-terminus, C: C-terminus, MS: membrane spanning\n"
        + ("Long QT cohort methods and results. " * 80)
    )

    result = extractor._attempt_extraction(
        Paper(
            pmid="30758498",
            title="LQT1 supplement",
            gene_symbol="KCNQ1",
            full_text=text,
        ),
        "test-model",
        text,
        estimated_variants=0,
    )

    assert result.success
    assert result.model_used == "deterministic-table-parser"
    assert len(result.extracted_data["variants"]) == 110
    assert (
        result.extracted_data["extraction_metadata"][
            "patient_row_phenotype_derivation"
        ]["protocol_version"]
        == "patient_row_phenotype_v2"
    )
    summary = result.extracted_data["extraction_metadata"]["study_summary"]
    assert summary.startswith('"LQT1 supplement" yielded 110 KCNQ1')
    assert "carrier or phenotype count" in summary


def test_fixed_width_parser_reads_lqts_compendium_summary_rows():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 2. Compendium Summary of All Mutations
Gene  Exon      Nucleotide Change   Mutation        Mutation Type Location         Number Ethnicity   Status
KCNQ1         1 153 C>G             Y51X            Nonsense          N-Terminal        1W            Case
KCNQ1         1 Dup 160-168         IAP 54-56 dup   Inframe insertion N-Terminal        5 B>H         Polymorphism
KCNQ1         1 Del 211-219         71-73 del AAP   Inframe deletion N-Terminal         1W            Case
KCNQ1 intron 2 477+5G>C             M159sp          Splice site       S2 Domain         2W            Case
KCNQ1         6 Del 826-828         276 del S       Inframe deletion S5 domain          1W            Case
KCNQ1         9 Ins 1177-1179 TGG   392 ins W       Inframe insertion C-Terminal        1W            Case
KCNQ1         16 Del 1842-1844      614 del H       Inframe deletion C-terminus (SAD)   1W            Case
KCNH2         1 77-78 GC>TT         S26I            Missense          N-Terminal        1W            Case
"""

    variants = extractor._parse_fixed_width_table_variants(text, "KCNQ1")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {
        "Y51X",
        "I54ins",
        "P73del",
        "M159X",
        "S276del",
        "W392ins",
        "H614del",
    }
    assert by_protein["Y51X"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": 1,
        "unaffected_count": 0,
    }
    assert by_protein["I54ins"]["clinical_significance"] == "benign"
    assert by_protein["I54ins"]["penetrance_data"] == {
        "total_carriers_observed": 5,
        "affected_count": 0,
        "unaffected_count": 5,
    }
    assert all(v["source_location"].startswith("Table 2.") for v in variants)


def test_fixed_width_parser_reads_markitdown_lqts_compendium_rows():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 2. Compendium Summary of All Mutations
Gene Exon Nucleotide Change Mutation Mutation Type Location Number Ethnicity Status
| KCNQ1 | 1153 C>G | Y51X | Nonsense | N-Terminal | 1W | Case |
| ----- | -------- | ---- | -------- | ---------- | -- | ---- |
| KCNQ1 | 6817 C>T | L273F | Missense | S5 domain | 3W>Un | Case |
| KCNQ1 | 6898 G>A | A300T | Missense | Pore | 1A | Rare control |
| KCNH2 | 177-78 GC>TT | S26I | Missense | N-Terminal | 1W | Case |
"""

    variants = extractor._parse_fixed_width_table_variants(text, "KCNQ1")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"Y51X", "L273F", "A300T"}
    assert by_protein["L273F"]["penetrance_data"] == {
        "total_carriers_observed": 3,
        "affected_count": 3,
        "unaffected_count": 0,
    }
    assert by_protein["A300T"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": 0,
        "unaffected_count": 1,
    }


def test_fixed_width_parser_reads_vertical_lqts_compendium_rows():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 2. Compendium Summary of All Mutations
Gene
Exon
Nucleotide Change
Mutation
Mutation Type
Location
Number Ethnicity
Status
KCNQ1
1 153 C>G
Y51X
Nonsense
N-Terminal
1 W
Case
KCNQ1
1 Dup 160-168
IAP 54-56 dup
Inframe insertion N-Terminal
5 B>H
Polymorphism
KCNQ1 intron 2
477+5G>C
M159sp
Splice site
S2 Domain
2 W
Case
KCNQ1
6 Del 826-828
276 del S
Inframe deletion S5 domain
1 W
Case
KCNH2
1 77-78 GC>TT
S26I
Missense
N-Terminal
1 W
Case
"""

    variants = extractor._parse_fixed_width_table_variants(text, "KCNQ1")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"Y51X", "I54ins", "M159X", "S276del"}
    assert by_protein["I54ins"]["penetrance_data"] == {
        "total_carriers_observed": 5,
        "affected_count": 0,
        "unaffected_count": 5,
    }
    assert by_protein["M159X"]["penetrance_data"]["affected_count"] == 2


def test_lqts_compendium_short_circuit_does_not_duplicate_vertical_parse():
    extractor = ExpertExtractor(models=["test-model"], tier_threshold=0)
    text = """
Table 2. Compendium Summary of All Mutations
Gene
Exon
Nucleotide Change
Mutation
Mutation Type
Location
Number Ethnicity
Status
KCNQ1
1 153 C>G
Y51X
Nonsense
N-Terminal
1 W
Case
KCNQ1
1 Dup 160-168
IAP 54-56 dup
Inframe insertion N-Terminal
5 B>H
Polymorphism
""" + ("This paragraph provides full article context. " * 20)

    result = extractor._attempt_extraction(
        Paper(pmid="19841300", title="LQTS EPV", gene_symbol="KCNQ1", full_text=text),
        "test-model",
        text,
        estimated_variants=2,
    )

    assert result.success
    assert result.model_used == "deterministic-fixed-width-table-parser"
    assert [v["protein_notation"] for v in result.extracted_data["variants"]] == [
        "Y51X",
        "I54ins",
    ]
    assert (
        result.extracted_data["extraction_metadata"]["deterministic_parser_counts"][
            "vertical"
        ]
        == 0
    )


def test_fixed_width_parser_reads_coding_effect_count_table():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table S1: List of Mutations by Coding Effect, Location, and Frequency in 406
LQT3 Patients.

                      Coding Effect    Location        COUNT
                      V125L            N-term              1
                      K1505_Q1507del   DIII/DIV            9
                      Q1507_P1509del   DIII/DIV           55
                      F1617del         DIV-S3/S4           5
TOTAL                       406
"""

    variants = extractor._parse_fixed_width_table_variants(text, "SCN5A")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {
        "V125L",
        "K1505_Q1507del",
        "Q1507_P1509del",
        "F1617del",
    }
    assert by_protein["Q1507_P1509del"]["penetrance_data"] == {
        "total_carriers_observed": 55,
    }


def test_fixed_width_parser_reads_scn5a_nssnv_case_control_table():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplemental Table 1: Properties of SCN5A nsSNVs
                Nucleotid                         BrS      LQT     Control
     Status      e Change    Variant    Region   (2111)   (2888)   (8975)
case nsSNV      2249 A>G   Q750R   DII-S2     0   1   0   Benign
control nsSNV   553 G>A    A185T   DI-S2/3    0   0   1   Benign
Polymorphism    2074 C>A   Q692K   DI/DII     0   0   5   Benign
"""

    variants = extractor._parse_fixed_width_table_variants(text, "SCN5A")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"Q750R", "A185T", "Q692K"}
    assert by_protein["Q750R"]["cdna_notation"] == "c.2249A>G"
    assert by_protein["Q750R"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": 1,
        "unaffected_count": 0,
    }
    assert by_protein["A185T"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": 0,
        "unaffected_count": 1,
    }
    assert (
        by_protein["A185T"]["count_provenance"]["unaffected_column_label"] == "Control"
    )
    assert (
        by_protein["A185T"]["count_provenance"]["unaffected_count_type"]
        == "unaffected_control"
    )
    assert by_protein["Q750R"]["count_provenance"]["affected_count_type"] == "case"
    assert by_protein["Q750R"]["patients"]["column_ref"] == "BrS + LQT + Control"
    assert (
        by_protein["Q750R"]["patients"]["locator_extra"]["parser"]
        == "fixed_width_nssnv"
    )
    assert by_protein["Q692K"]["penetrance_data"]["unaffected_count"] == 5


def test_fixed_width_parser_reads_scn5a_functional_table_missing_from_case_table():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplemental Table 1: Properties of SCN5A nsSNVs
                Nucleotid                         BrS      LQT     Control
     Status      e Change    Variant    Region   (2111)   (2888)   (8975)
case nsSNV      2249 A>G   Q750R   DII-S2     0   1   0   Benign

Supplemental Table 4: Functionally Characterized SCN5A nsSNVs
              Control
Mutation   Frequency (%)    EP Status                              Electrophysiology Reference
Q750R    0.00%   Abnormal      This study
R800L    0.00%   Abnormal      This study
M1320V   0.00%    Wildtype     This study
A1330T   0.00%   Abnormal      PMID: 16039271
"""

    variants = extractor._parse_fixed_width_table_variants(text, "SCN5A")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"Q750R", "R800L", "M1320V", "A1330T"}
    assert by_protein["Q750R"]["cdna_notation"] == "c.2249A>G"
    assert by_protein["R800L"]["clinical_significance"] == "pathogenic"
    assert by_protein["M1320V"]["clinical_significance"] == "benign"
    assert by_protein["A1330T"]["source_location"].startswith("Supplemental Table 4")


def test_fixed_width_parser_reads_clinical_mutation_table_with_coding_effect():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 2. Included SCN5A Mutations and Variants
Nucleotide Change              Coding Effect            Region
163C>T                         Q55X                     N-terminal
407T>C                         L136P (2)                DI-S1
1537delC                       R513VfsTer8              NA
4140_4142 delCAA               del1380N                 NA
"""

    variants = extractor._parse_fixed_width_table_variants(text, "SCN5A")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"Q55X", "L136P", "R513VfsTer8", "N1380del"}
    assert by_protein["Q55X"]["cdna_notation"] == "c.163C>T"
    assert by_protein["L136P"]["penetrance_data"] == {
        "total_carriers_observed": 2,
    }
    # A row with no printed count is one proband: the provenance must say so
    # rather than naming the "Coding Effect" text column as a count header.
    assert by_protein["Q55X"]["penetrance_data"] == {"total_carriers_observed": 1}
    assert (
        by_protein["Q55X"]["count_provenance"]["carriers_column_label"]
        == "implicit one carrier per clinical row"
    )
    assert by_protein["L136P"]["count_provenance"] == {
        "carriers_column_label": "Coding Effect count",
        "carriers_count_type": "per_variant_carrier",
        "affected_column_label": None,
        "affected_count_type": None,
        "unaffected_column_label": None,
        "unaffected_count_type": None,
    }
    assert by_protein["N1380del"]["cdna_notation"] == "c.4140_4142delCAA"


def test_fixed_width_clinical_table_short_circuits_without_gold_standard():
    extractor = ExpertExtractor(models=["test-model"], tier_threshold=1)
    rows = "\n".join(
        f"{100 + idx}A>G                         A{idx + 1}G                    Region"
        for idx in range(20)
    )
    text = f"""
Table 2. Included KCNH2 Mutations and Variants
Nucleotide Change              Coding Effect            Region
{rows}
"""

    result = extractor._attempt_extraction(
        Paper(pmid="123", title="KCNH2 table", gene_symbol="KCNH2", full_text=text),
        "test-model",
        text,
        estimated_variants=20,
    )

    assert result.success
    assert result.model_used == "deterministic-fixed-width-table-parser"
    assert len(result.extracted_data["variants"]) == 20


def test_secondary_study_fixed_width_table_cannot_short_circuit(monkeypatch):
    extractor = ExpertExtractor(models=["test-model"], tier_threshold=1)
    extractor.enable_ensemble_qa = False  # parser-only test; never call an adjudicator
    rows = "\n".join(
        f"{100 + idx}A>G                         A{idx + 1}G                    Author {idx}, 2000"
        for idx in range(20)
    )
    text = f"""
Table 4. Summary of prior KCNH2 studies and reported variants
Nucleotide Change              Coding Effect            Authors, year
{rows}
"""

    class EmptyScanner:
        def to_metadata(self):
            return {"status": "complete"}

        variants = []

        def get_hints_for_prompt(self, max_hints):
            return ""

    monkeypatch.setattr(
        "pipeline.extraction.scan_document_for_variants",
        lambda *_, **__: EmptyScanner(),
    )
    monkeypatch.setattr(
        extractor,
        "call_llm_json_with_status",
        lambda _prompt, **_kw: (
            {"variants": [], "extraction_metadata": {"total_variants_found": 0}},
            False,
            "{}",
        ),
    )

    result = extractor._attempt_extraction(
        Paper(pmid="123", title="KCNH2 review", gene_symbol="KCNH2", full_text=text),
        "test-model",
        text,
        estimated_variants=20,
    )

    assert result.success
    assert result.model_used == "test-model"
    assert result.extracted_data["variants"] == []
    filtered = result.extracted_data["extraction_metadata"]["table_candidate_filter"]
    assert filtered["eligible_count"] == 0
    assert {item["reason"] for item in filtered["skipped"]} == {"secondary_study_table"}


def test_fixed_width_caption_scopes_arbitrary_noncardiac_gene():
    """A fixed-width caption naming an arbitrary (non-cardiac) gene must scope the
    table to that gene, mirroring the markdown parser's open-vocab gene scope.
    Regression for multi-gene leakage: a BRCA1 supplement must claim nothing in
    an MYH7 run even though BRCA1 is outside the hard-coded cardiac gene set."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplemental Table 1. BRCA1 mutations in cancer patients

Nucleotide Change              Coding Effect            Region
163C>T                         Q55X                     N-terminal
407T>C                         L136P                    DI-S1
"""

    # Pre-fix behavior: the BRCA1 caption is outside TABLE_LABEL_EXPLICIT_GENES,
    # so the off-target guard never tripped and these two rows leaked into MYH7
    # (yielded 2 variants). After the fix the caption scopes to BRCA1 only.
    assert extractor._parse_fixed_width_table_variants(text, "MYH7") == []

    # The same table is still claimable for the gene it actually describes.
    brca1 = extractor._parse_fixed_width_table_variants(text, "BRCA1")
    by_protein = {v["protein_notation"]: v for v in brca1}
    assert set(by_protein) == {"Q55X", "L136P"}


def test_fixed_width_caption_scopes_contextual_all_alpha_gene():
    """All-letter genes need contextual scoping for novel-gene turnkey runs."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplemental Table 1. LMNA mutations in cardiomyopathy probands

Nucleotide Change              Coding Effect            Region
163C>T                         Q55X                     N-terminal
407T>C                         L136P                    DI-S1
"""

    assert extractor._parse_fixed_width_table_variants(text, "MYH7") == []

    lmna = extractor._parse_fixed_width_table_variants(text, "LMNA")
    by_protein = {v["protein_notation"]: v for v in lmna}
    assert set(by_protein) == {"Q55X", "L136P"}


def test_fixed_width_no_gene_caption_is_not_oversuppressed():
    """A fixed-width caption that names NO gene must stay claimable by the target
    gene. The noisy open-vocab tokens in a prose caption (COMPENDIUM/TESTING/...)
    must not be mistaken for genes and over-suppress a valid single-gene table."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplemental Table 1: Compendium of variants identified by WES testing

Position          Desig   Gene    Location   Nucleotide         Amino Acid       Zygosity
Chr1: 116311152   VUS     CASQ2   Exon 1     c.11C>T            p.T4I            Het
Chr1: 237433824   VUS     RYR2    Exon 2     c.76G>A            p.A26T           Het
"""

    variants = extractor._parse_fixed_width_table_variants(text, "RYR2")
    by_variant = {v["protein_notation"] or v["cdna_notation"]: v for v in variants}
    assert "p.A26T" in by_variant
    assert by_variant["p.A26T"]["cdna_notation"] == "c.76G>A"


def test_fixed_width_parser_reads_target_gene_functional_table_without_scn5a_name():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplemental Table 2: Functionally Characterized KCNH2 Variants
Mutation   Frequency (%)    EP Status                              Electrophysiology Reference
R56Q    0.00%   Abnormal      This study
K897T   0.10%   Wildtype      PMID: 12345678
"""

    variants = extractor._parse_fixed_width_table_variants(text, "KCNH2")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"R56Q", "K897T"}
    assert by_protein["R56Q"]["clinical_significance"] == "pathogenic"
    assert by_protein["K897T"]["clinical_significance"] == "benign"
    assert "KCNH2" in by_protein["R56Q"]["source_location"]


def test_deterministic_parser_skips_caption_unnamed_header_and_sums_case_columns():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
#### Sheet: S3

| Gene | CDS | Protein | Vartype | Cases-Europe | Cases-Japan |
|---|---|---|---|---|---|
| SCN5A | c.3G>A | p.Met1? | start_lost | 99 | 99 |

#### Sheet: S4

| Table S4: List of rare protein altering variants in KCNQ1 cases | Unnamed: 1 | Unnamed: 2 | Unnamed: 3 | Unnamed: 4 | Unnamed: 5 |
|---|---|---|---|---|---|
| nan | nan | nan | nan | nan | nan |
| Gene | CDS | Protein | Vartype | Cases-Europe | Cases-Japan |
| KCNQ1 | c.2T>C | p.Met1? | start_lost | 1 | 2 |
| KCNQ1 | c.502G>A | p.Gly168Arg | missense | 9 | 1 |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNQ1")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"p.Met1?", "p.Gly168Arg"}
    pen = by_protein["p.Met1?"]["penetrance_data"]
    assert pen["total_carriers_observed"] == 3
    assert pen["affected_count"] == 3
    assert pen["unaffected_count"] is None
    pen = by_protein["p.Gly168Arg"]["penetrance_data"]
    assert pen["total_carriers_observed"] == 10
    assert pen["affected_count"] == 10
    assert pen["unaffected_count"] is None


def test_deterministic_parser_infers_one_carrier_per_patient_row_without_count():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. KCNH2 mutation-positive patients

| Patient | Mutation | QTc | Phenotype |
|---------|----------|-----|-----------|
| P1 | p.Arg176Trp | 510 | syncope |
| P2 | p.Asn629Ser | 430 | unaffected |
"""

    variants = extractor._parse_markdown_table_variants(text, "KCNH2")

    by_protein = {v["protein_notation"]: v for v in variants}
    assert set(by_protein) == {"p.Arg176Trp", "p.Asn629Ser"}
    assert by_protein["p.Arg176Trp"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": 1,
        "unaffected_count": None,
    }
    assert by_protein["p.Asn629Ser"]["penetrance_data"] == {
        "total_carriers_observed": 1,
        "affected_count": 0,
        "unaffected_count": 1,
    }


def test_suppresses_repeated_study_wide_counts_from_llm_variants():
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "variants": [
            {
                "protein_notation": f"p.Arg{i}Trp",
                "patients": {"count": 43},
                "penetrance_data": {
                    "total_carriers_observed": 43,
                    "affected_count": 28,
                    "unaffected_count": 15,
                },
                "additional_notes": "LLM extraction from cohort summary",
            }
            for i in range(1, 5)
        ],
        "extraction_metadata": {},
    }

    cleaned = extractor._suppress_repeated_study_wide_counts(data)

    assert cleaned["extraction_metadata"]["study_wide_count_suppressed"] == 4
    for variant in cleaned["variants"]:
        assert variant["patients"]["count"] is None
        assert variant["penetrance_data"]["total_carriers_observed"] is None
        assert variant["penetrance_data"]["affected_count"] is None
        assert variant["penetrance_data"]["unaffected_count"] is None
        assert "Cleared repeated cohort-wide count tuple" in variant["additional_notes"]


def test_does_not_suppress_deterministic_table_counts():
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "variants": [
            {
                "protein_notation": f"p.Arg{i}Trp",
                "patients": {"count": 43},
                "penetrance_data": {
                    "total_carriers_observed": 43,
                    "affected_count": 43,
                    "unaffected_count": 0,
                },
                "additional_notes": "Parsed via deterministic fixed-width table parser",
            }
            for i in range(1, 5)
        ],
        "extraction_metadata": {},
    }

    cleaned = extractor._suppress_repeated_study_wide_counts(data)

    assert "study_wide_count_suppressed" not in cleaned["extraction_metadata"]
    assert all(v["patients"]["count"] == 43 for v in cleaned["variants"])


def test_suppresses_repeated_study_wide_context_fields_from_llm_variants():
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "variants": [
            {
                "protein_notation": f"p.Arg{i}Trp",
                "patients": {
                    "phenotype": (
                        "Arrhythmia/ECG phenotypes in 35% of designated "
                        "variant carriers overall"
                    ),
                    "demographics": "median age 61 years",
                },
                "penetrance_data": {},
                "additional_notes": "LLM extraction from cohort summary",
            }
            for i in range(1, 7)
        ],
        "extraction_metadata": {},
    }

    cleaned = extractor._suppress_repeated_study_wide_context_fields(data)

    assert cleaned["extraction_metadata"]["study_wide_context_suppressed"] == 12
    for variant in cleaned["variants"]:
        assert variant["patients"]["phenotype"] is None
        assert variant["patients"]["demographics"] is None
        assert "Cleared repeated cohort-wide phenotype" in variant["additional_notes"]
        assert (
            "Cleared repeated cohort-wide demographics" in variant["additional_notes"]
        )


def test_does_not_suppress_repeated_plain_disease_phenotype():
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "variants": [
            {
                "protein_notation": f"p.Arg{i}Trp",
                "patients": {"phenotype": "Long QT syndrome"},
                "penetrance_data": {},
            }
            for i in range(1, 7)
        ],
        "extraction_metadata": {},
    }

    cleaned = extractor._suppress_repeated_study_wide_context_fields(data)

    assert "study_wide_context_suppressed" not in cleaned["extraction_metadata"]
    assert all(
        v["patients"]["phenotype"] == "Long QT syndrome" for v in cleaned["variants"]
    )


def test_artifact_filter_removes_malformed_protein_notations():
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "extraction_metadata": {},
        "variants": [
            {"gene_symbol": "KCNH2", "protein_notation": "A"},
            {"gene_symbol": "KCNH2", "protein_notation": "0.734027"},
            {"gene_symbol": "KCNH2", "protein_notation": "378"},
            {"gene_symbol": "SCN5A", "protein_notation": "SCN5A"},
            {"gene_symbol": "KCNH2", "protein_notation": "p.Lys897Thr"},
            {"gene_symbol": "KCNH2", "cdna_notation": "c.2398+1G>A"},
            {
                "gene_symbol": "SCN5A",
                "protein_notation": "p.Lys1505_Gln1507del",
                "cdna_notation": "c.4513_4521del",
            },
        ],
    }

    filtered = extractor._filter_extraction_artifacts(data, "SCN5A")

    remaining = {
        v.get("protein_notation") or v.get("cdna_notation")
        for v in filtered["variants"]
    }
    assert remaining == {"p.Lys897Thr", "c.2398+1G>A", "p.Lys1505_Gln1507del"}
    assert filtered["extraction_metadata"]["malformed_filtered"] == 4


def test_artifact_filter_keeps_delins_notations():
    """delins rows the table parser emits must not be dropped as malformed."""
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "extraction_metadata": {},
        "variants": [
            {
                "gene_symbol": "SCN5A",
                "cdna_notation": "c.4513_4521delAAGCAGinsT",
                "protein_notation": "p.Lys1505_Gln1507delinsTrp",
            },
            {
                "gene_symbol": "KCNH2",
                "cdna_notation": "c.123delAinsT",
            },
            {
                "gene_symbol": "KCNH2",
                "protein_notation": "p.Arg176delinsLys",
            },
            # Still drop true garbage
            {"gene_symbol": "KCNH2", "protein_notation": "0.99"},
        ],
    }

    filtered = extractor._filter_extraction_artifacts(data, "SCN5A")
    remaining_cdna = {
        v.get("cdna_notation") for v in filtered["variants"] if v.get("cdna_notation")
    }
    remaining_protein = {
        v.get("protein_notation")
        for v in filtered["variants"]
        if v.get("protein_notation")
    }
    assert "c.4513_4521delAAGCAGinsT" in remaining_cdna
    assert "c.123delAinsT" in remaining_cdna
    assert "p.Lys1505_Gln1507delinsTrp" in remaining_protein
    assert "p.Arg176delinsLys" in remaining_protein
    assert filtered["extraction_metadata"]["malformed_filtered"] == 1


def test_artifact_filter_keeps_ivs_splice_notations():
    """Scanner stores IVS into cdna_notation; filter must treat it as valid splice."""
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "extraction_metadata": {},
        "variants": [
            {
                "gene_symbol": "KCNH2",
                "cdna_notation": "IVS9+1G>A",
                "evidence_level": "scanner",
            },
            {
                "gene_symbol": "KCNH2",
                "cdna_notation": "IVS5-2A>G",
            },
            {
                "gene_symbol": "KCNH2",
                "cdna_notation": "IVS10+1del",
            },
            # malformed non-IVS still dropped
            {"gene_symbol": "KCNH2", "cdna_notation": "not-a-variant"},
        ],
    }

    filtered = extractor._filter_extraction_artifacts(data, "KCNH2")
    remaining_cdna = {v.get("cdna_notation") for v in filtered["variants"]}
    assert "IVS9+1G>A" in remaining_cdna
    assert "IVS5-2A>G" in remaining_cdna
    assert "IVS10+1del" in remaining_cdna
    assert "not-a-variant" not in remaining_cdna
    assert filtered["extraction_metadata"]["malformed_filtered"] == 1


def test_artifact_filter_keeps_structural_row_despite_malformed_protein():
    """A structural-keep must not be re-dropped by the position check reading the
    stale (malformed) protein_notation it just cleared. Regression: '99999del'
    fails PROTEIN_NOTATION_RE, the structural branch clears it, but the position
    check used to run on the stale string (extract_position -> 99999 > gene len)
    and false-drop the event."""
    extractor = ExpertExtractor(models=["gpt-4"])
    data = {
        "extraction_metadata": {},
        "variants": [
            {
                "gene_symbol": "KCNH2",
                "protein_notation": "99999del",  # malformed; 99999 > KCNH2 length
                "variant_class": "exon_deletion",
                "structural_description": "deletion of exons 3-5",
            }
        ],
    }

    filtered = extractor._filter_extraction_artifacts(data, "KCNH2")

    assert len(filtered["variants"]) == 1, "structural event must survive"
    kept = filtered["variants"][0]
    assert kept["variant_class"] == "exon_deletion"
    assert kept.get("protein_notation") is None  # malformed point-form was cleared
    assert filtered["extraction_metadata"].get("position_invalid_filtered", 0) == 0


def test_low_yield_router_result_does_not_short_circuit_full_text(monkeypatch):
    extractor = ExpertExtractor(models=["test-model"], tier_threshold=1)
    extractor.enable_ensemble_qa = False  # parser-only test; never call an adjudicator
    paper = Paper(
        pmid="23098067",
        title="Large cohort",
        gene_symbol="KCNH2",
        full_text="KCNH2 mutation variant carrier table. " * 40,
    )

    router_variant = {
        "gene_symbol": "KCNH2",
        "protein_notation": "p.His240His",
        "penetrance_data": {"total_carriers_observed": 1},
        "source_location": "Router table",
    }

    def fake_router(_paper, _text):
        return ExtractionResult(
            pmid=_paper.pmid,
            success=True,
            extracted_data={
                "variants": [router_variant],
                "extraction_metadata": {"total_variants_found": 1},
            },
            model_used="router+stub",
        )

    class EmptyScanner:
        def to_metadata(self):
            return {"status": "complete"}

        variants = []

        def get_hints_for_prompt(self, max_hints):
            return ""

    monkeypatch.setattr(extractor, "_try_table_router", fake_router)
    monkeypatch.setattr(extractor, "_extract_variants_from_tables", lambda *_: [])
    monkeypatch.setattr(
        "pipeline.extraction.scan_document_for_variants",
        lambda *_, **__: EmptyScanner(),
    )
    monkeypatch.setattr(
        extractor,
        "call_llm_json_with_status",
        lambda _prompt, **_kw: (
            {
                "variants": [
                    {
                        "gene_symbol": "KCNH2",
                        "protein_notation": "p.Arg176Trp",
                    },
                    {
                        "gene_symbol": "KCNH2",
                        "protein_notation": "p.Leu552Ser",
                    },
                ],
                "extraction_metadata": {"total_variants_found": 2},
            },
            False,
            "{}",
        ),
    )

    result = extractor.extract(paper)

    assert result.success
    assert result.model_used == "test-model"
    proteins = {v.get("protein_notation") for v in result.extracted_data["variants"]}
    assert {"p.Arg176Trp", "p.Leu552Ser", "p.His240His"} <= proteins


def test_large_scanner_result_keeps_bounded_hints_but_skips_merge(monkeypatch):
    import pipeline.extraction as extraction

    extractor = ExpertExtractor(models=["test-model"], tier_threshold=1)
    extractor.enable_ensemble_qa = False  # parser-only test; never call an adjudicator
    paper = Paper(
        pmid="26669661",
        title="Multi-gene supplemental table",
        gene_symbol="SCN5A",
        full_text="SCN5A variant supplemental table discussion. " * 120,
    )

    table_variant = {
        "gene_symbol": "SCN5A",
        "protein_notation": "p.Arg18Gln",
        "source_location": "Supplemental Table 2",
    }

    class LargeScanner:
        def to_metadata(self):
            return {"status": "complete"}

        def __init__(self):
            self.variants = [
                SimpleNamespace(
                    normalized=f"p.Ala{idx}Val",
                    notation_type="protein",
                    confidence=0.95,
                    raw_text=f"A{idx}V",
                    source="PMID_26669661",
                )
                for idx in range(extraction.SCANNER_REGEX_MERGE_MAX_VARIANTS + 1)
            ]

        def get_hints_for_prompt(self, max_hints):
            assert max_hints == extraction.SCANNER_MAX_HINTS
            return "\nBOUNDED_SCANNER_HINTS\n"

    def fail_scanner_merge(*args, **kwargs):
        raise AssertionError("oversized scanner result should not be merged")

    monkeypatch.setattr(extractor, "_try_table_router", lambda *_: None)
    monkeypatch.setattr(
        extractor, "_extract_variants_from_tables", lambda *_: [table_variant]
    )
    monkeypatch.setattr(
        extraction, "scan_document_for_variants", lambda *_, **__: LargeScanner()
    )
    monkeypatch.setattr(extraction, "merge_scanner_results", fail_scanner_merge)
    monkeypatch.setattr(
        extractor,
        "call_llm_json_with_status",
        lambda _prompt, **_kw: (
            {
                "variants": [
                    {
                        "gene_symbol": "SCN5A",
                        "protein_notation": "p.Glu1784Lys",
                    }
                ],
                "extraction_metadata": {"total_variants_found": 1},
            },
            False,
            "{}",
        ),
    )

    result = extractor.extract(paper)

    assert result.success
    proteins = {v.get("protein_notation") for v in result.extracted_data["variants"]}
    assert proteins == {"p.Glu1784Lys", "p.Arg18Gln"}
    assert result.extracted_data["extraction_metadata"]["scanner_merge_skipped"] == {
        "candidate_count": extraction.SCANNER_REGEX_MERGE_MAX_VARIANTS + 1,
        "safety_cap": extraction.SCANNER_REGEX_MERGE_MAX_VARIANTS,
        "reason": "candidate_count_exceeds_safety_cap",
    }


def test_pairs_from_reconstructed_blocks_maps_both_directions():
    # The reconstructed table carries an explicit cDNA+protein pairing per row;
    # the map lets a cDNA-only (or protein-only) extracted row recover its partner.
    extractor = ExpertExtractor(models=["gpt-4"])
    block = "\n".join(
        [
            "eTable 1. Mutations",
            "| cDNA | Protein | No. of patients |",
            "| --- | --- | --- |",
            "| c.153C>A | p.Y51X | 1 |",
            "| c.521G>A | p.R147H | 2 |",
        ]
    )
    pairs = extractor._pairs_from_reconstructed_blocks([block])
    assert pairs["c.153c>a"] == "p.Y51X"
    assert pairs["c.521g>a"] == "p.R147H"
    assert pairs["p.y51x"] == "c.153C>A"  # reverse direction


def test_backfill_fills_missing_side_without_overwriting():
    extractor = ExpertExtractor(models=["gpt-4"])
    extractor._linearized_variant_pairs = {
        "c.153c>a": "p.Y51X",
        "p.y51x": "c.153C>A",
    }
    data = {
        "variants": [
            {"cdna_notation": "c.153C>A", "protein_notation": None},  # fill protein
            {"cdna_notation": "", "protein_notation": "p.Y51X"},  # fill cDNA
            {"cdna_notation": "c.999Z>Q", "protein_notation": None},  # absent: stays
            {"cdna_notation": "c.153C>A", "protein_notation": "p.KEEP"},  # keep
        ]
    }
    extractor._backfill_variant_notation_pairs(data)
    variants = data["variants"]
    assert variants[0]["protein_notation"] == "p.Y51X"
    assert variants[1]["cdna_notation"] == "c.153C>A"
    assert variants[2]["protein_notation"] is None
    assert variants[3]["protein_notation"] == "p.KEEP"


def test_backfill_is_noop_when_no_table_reconstructed():
    extractor = ExpertExtractor(models=["gpt-4"])
    extractor._linearized_variant_pairs = {}
    data = {"variants": [{"cdna_notation": "c.1A>T", "protein_notation": None}]}
    extractor._backfill_variant_notation_pairs(data)
    assert data["variants"][0]["protein_notation"] is None


def test_pdf_linearized_reconstruction_generalizes_to_noncardiac_table():
    # Generalization guard against overfitting: the reconstruction must fire on a
    # generic supplement table with NO cardiac-specific columns (no Syncope, QTc,
    # or CA/VF) — only generic Mutation/Region/N/Cases/Affected — so it works on
    # genes we have not manually curated. The detector keys off generic
    # variant + count column names, not the LQTS eTable it was first built on.
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Supplementary Table 1. BRCA1 pathogenic variants
Mutation
Region
N
Cases
(n)
Affected
(n)
c.68A>G  p.Glu23Gly
RING
3
2
2
c.181T>G  p.Cys61Gly
BRCT
4
3
3
c.5123C>A  p.Ala1708Glu
BRCT
6
5
5
"""
    blocks = extractor._reconstruct_pdf_linearized_tables(text)
    assert len(blocks) == 1
    block = blocks[0]
    # cDNA and Protein columns were reconstructed for the generic variants.
    assert "| c.68A>G | p.Glu23Gly |" in block
    assert "| c.181T>G | p.Cys61Gly |" in block
    assert "| c.5123C>A | p.Ala1708Glu |" in block
    # And the pairing map (used for the post-extraction backfill) carries them.
    extractor._augment_pdf_linearized_tables(text)
    pairs = extractor._linearized_variant_pairs
    assert pairs.get("c.68a>g") == "p.Glu23Gly"
    assert pairs.get("c.5123c>a") == "p.Ala1708Glu"


def test_table_regex_threads_within_paper_locator():
    """Regex table hits carry a within-paper locator, not the old constant.

    Gap A: source_table (from the caption), source_row (the row's lead cell),
    row_ordinal, source_column (the matched cell's header), and the verbatim row
    as evidence_quote — all under source_layer=regex_table so guardrails still fire.
    """
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 2. KCNH2 variants identified in probands

| Variant | Patients | Affected status |
|---|---|---|
| p.Ala561Val | 3 | affected |
| c.1841G>A | 2 | affected |
"""

    variants = extractor._extract_variants_from_tables(text, "KCNH2")
    by_note = {
        (v.get("protein_notation") or v.get("cdna_notation")): v for v in variants
    }
    assert set(by_note) == {"A561V", "c.1841G>A"}

    a561v = by_note["A561V"]
    assert a561v["source_layer"] == "regex_table"
    assert a561v["source_table"] == "Table 2"
    assert a561v["source_row"] == "p.Ala561Val"
    assert a561v["row_ordinal"] == 1
    assert a561v["source_column"] == "Variant"
    assert a561v["evidence_quote"] == "| p.Ala561Val | 3 | affected |"
    # No longer the uninformative legacy constant.
    assert a561v["source_location"] == "Table 2 (regex extraction)"
    assert "Table (regex extraction)" != a561v["source_location"]


def test_table_regex_without_caption_still_locates_row_and_column():
    """A table with no 'Table N' caption still yields row/column/quote (block-scoped)."""
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
| Gene | Mutation | N |
|---|---|---|
| KCNH2 | p.Gly628Ser | 5 |
"""

    variants = extractor._extract_variants_from_tables(text, "KCNH2")
    assert len(variants) == 1
    v = variants[0]
    assert v["source_layer"] == "regex_table"
    assert v.get("source_table") is None  # no caption to name it
    assert v["source_column"] == "Mutation"
    assert v["evidence_quote"] == "| KCNH2 | p.Gly628Ser | 5 |"
    assert "block 1" in v["source_location"]


def test_secondary_study_gate_keeps_primary_registry_and_cohort_tables():
    """Registries and databases are not by themselves secondary-study signals.

    Disease cohorts in this literature are routinely *named* registries, and
    primary variant tables commonly carry an external-frequency annotation
    column. Rejecting on a bare "registry"/"database" token deleted whole
    primary cohorts — worst for BMPR2/PAH, where the registry naming is the
    norm. Both directions are pinned here: a gate tested only on its reject
    direction silently over-rejects.
    """

    extractor = ExpertExtractor(models=["gpt-4"])

    def reason(caption):
        return extractor._secondary_study_table_reason(
            {"source_table_caption": caption, "evidence_quote": "| c.123A>G | 4 |"}
        )

    primary = [
        "Table S2: All BMPR2 variants identified in the French PAH registry",
        "Table 1: All variants detected in our patient registry",
        "Table 2: All variants identified in the national registry of LQTS patients",
        "Table 6: Total number of BRCA2 variants detected in our patient database",
        "Table 7: Catalogue of mutations found in the present study and their "
        "frequencies in public databases",
        "Table 8: Variants identified in probands and matched to gnomAD populations",
        "Table 9: Mutations identified in this study and previously reported",
        "Table S3: All variants observed in our center 1998-2020",
    ]
    for caption in primary:
        assert reason(caption) is None, caption

    secondary = [
        "Table 3: Variants reported in previous studies",
        "Table 4: Summary of variants from published literature reports",
        "Table 10: All variants compiled from public databases",
        "Table 11: Catalogue of all mutations listed in ClinVar and HGMD",
        "Table 12: Variants shared with gnomAD populations",
        "Table 14: Overview of BRCA2 mutations described in the literature",
    ]
    for caption in secondary:
        assert reason(caption) == "secondary_study_table", caption


def test_table_cdna_identity_strips_trailing_footnote_markers():
    """A footnote marker rode into cDNA identity and rejected the whole cell.

    No valid cDNA ends in a footnote glyph, so strip it before validation the
    way `_valid_table_protein` already does.
    """
    extractor = ExpertExtractor(models=["gpt-4"])

    for marker in ("*", "†", "‡", "§", "¶"):
        assert extractor._valid_table_cdna_identity(
            f"c.1032_1117dup{marker}", "KCNQ1"
        ) == ("c.1032_1117dup", None, None)

    assert extractor._valid_table_cdna_identity("c.526C>T†", "KCNQ1") == (
        "c.526C>T",
        None,
        None,
    )


def test_table_cdna_identity_keeps_trailing_digits_as_coordinate():
    """Digits are coordinate, never footnote markers, in a cDNA cell."""
    extractor = ExpertExtractor(models=["gpt-4"])

    assert extractor._valid_table_cdna_identity("c.1032_1117del", "KCNQ1") == (
        "c.1032_1117del",
        None,
        None,
    )


def test_subtype_in_genotype_column_scopes_one_allele_to_its_gene():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. Sequence variants in the probands
| Genotype | Protein change | Number of carriers |
|---|---|---|
| LQT1 | R101W | 2 |
| LQT2 | G202A | 3 |
| Heterozygous | V303A | 1 |
"""
    for gene, own, other in [("KCNQ1", "R101W", "G202A"), ("KCNH2", "G202A", "R101W")]:
        variants = extractor._parse_markdown_table_variants(text, gene)
        assert {row["protein_notation"] for row in variants} == {own, "V303A"}
        assert extractor._source_gene_attribution(text)[own] == {gene}
        assert gene not in extractor._source_gene_attribution(text)[other]


def test_genetic_variant_header_is_not_a_gene_filter():
    extractor = ExpertExtractor(models=["gpt-4"])
    text = """
Table 1. KCNH2 variant carriers
| Generation | Genetic variant | Number of carriers |
|---|---|---|
| II | R101W | 3 |
| III | V303A | 2 |
"""
    rows = extractor._parse_markdown_table_variants(text, "KCNH2")
    assert [(v["protein_notation"], v["patients"]["count"]) for v in rows] == [
        ("R101W", 3),
        ("V303A", 2),
    ]


def test_polymorphism_in_variant_class_does_not_make_the_carrier_unaffected():
    extractor = ExpertExtractor(models=["gpt-4"])
    for heading in ("Classification", "Notes", "Status"):
        text = f"""
Table 1. Sequence variants in affected families
| Protein | Patients | Affected | {heading} |
|---|---|---|---|
| R101W | 3 | 2 | Polymorphism |
"""
        row = extractor._parse_markdown_table_variants(text, "KCNH2")[0]
        assert row["penetrance_data"] == {
            "total_carriers_observed": 3,
            "affected_count": 2,
            "unaffected_count": None,
        }
        assert row["patients"]["phenotype"] != "unaffected control"


def test_last_numeric_column_is_not_a_carrier_count():
    extractor = ExpertExtractor(models=["gpt-4"])
    for heading in ("Mean QTc (ms)", "Exon", "Year"):
        text = f"""
Table 1. KCNH2 variants
| Nucleotide change | Protein | {heading} |
|---|---|---|
| c.301A>T | R101W | 510 |
"""
        row = extractor._parse_markdown_table_variants(text, "KCNH2")[0]
        assert row["patients"]["count"] != 510
        assert row["penetrance_data"]["total_carriers_observed"] != 510


def test_embedded_spreadsheet_catalog_caption_excludes_external_identity_rows():
    extractor = ExpertExtractor(models=["gpt-4"])
    row = {
        "source_location": "Supplemental Table S4",
        "source_table_headers": [
            "Supplemental Table S4. Variants within GENE1 exon 3 from ClinVar",
            "Unnamed: 1",
            "",
        ],
        "evidence_quote": "| c.107G>A | p.Gly36Asp |",
    }
    assert extractor._secondary_study_table_reason(row) == "secondary_study_table"
    # Direct headings and workbook banner cells have the same meaning.
    row["source_table_caption"] = "Variants from HGMD and LOVD"
    row["source_table_headers"] = ["Gene", "Variant", "ClinVar accession"]
    assert extractor._secondary_study_table_reason(row) == "secondary_study_table"


@pytest.mark.parametrize(
    "caption,headers",
    [
        (
            "Variants in the cohort with allele frequencies from gnomAD",
            ["Gene", "Variant", "MAF"],
        ),
        ("Variants with additional annotations from ClinVar", ["Gene", "Variant"]),
        ("Variants from ClinVar investigated in our cohort", ["Gene", "Variant"]),
        ("Variants from ClinVar", ["Gene", "Variant", "Study participants (n)"]),
        ("Variants from ClinVar", ["Gene", "Variant", "Carriers (n)"]),
        (
            "Variants from the national familial arrhythmia registry",
            ["Gene", "Variant"],
        ),
        ("Study variants", ["Variant", "Source", "ClinVar accession"]),
    ],
)
def test_named_catalog_attribution_keeps_primary_and_mixed_tables(caption, headers):
    extractor = ExpertExtractor(models=["gpt-4"])
    assert (
        extractor._secondary_study_table_reason(
            {
                "source_table_caption": caption,
                "source_table_headers": headers,
                "evidence_quote": "| c.107G>A | p.Gly36Asp |",
            }
        )
        is None
    )


def test_public_catalog_with_a_primary_cohort_column_checks_its_own_row():
    extractor = ExpertExtractor(models=["gpt-4"])
    v = {
        "source_table_caption": "All variants from ClinVar",
        "source_table_headers": ["Variant", "Our cohort (n)"],
        "evidence_quote": "Target row: | c.107G>A | 2 |\nNext row: | c.210G>T | 0 |",
    }
    assert extractor._secondary_study_table_reason(v) is None
    v["evidence_quote"] = "Previous row: | c.107G>A | 2 |\nTarget row: | c.210G>T | 0 |"
    assert extractor._secondary_study_table_reason(v) == "secondary_study_table"


@pytest.mark.parametrize(
    "caption",
    [
        "Nonsynonymous changes observed in EVS one to five times",
        "Sequence changes found in the Exome Variant Server",
        "Mutations catalogued by ClinVar",
        "Rare missense variants listed in gnomAD",
    ],
)
def test_caption_attributes_table_identities_to_named_external_resource(caption):
    extractor = ExpertExtractor(models=["test-model"])
    row = {
        "source_table_caption": caption,
        "source_table_headers": ["Genotype", "cDNA", "Protein", "PolyPhen"],
        "evidence_quote": "Target row: | AG=1 | c.49G>A | p.D17N | probable |",
    }
    assert extractor._secondary_study_table_reason(row) == "secondary_study_table"


@pytest.mark.parametrize(
    "caption",
    [
        "Variants not observed in EVS",
        "All variants not observed in EVS",
        "All variants not observed in gnomAD",
        "All variants with allele frequencies reported in EVS",
        "Rare variants absent from the Exome Variant Server",
        "Mutations identified in our cohort and observed in gnomAD",
        "Variants with allele frequencies reported in the Exome Variant Server",
        "Sequence changes observed in EVs",  # extracellular vesicles
        "Nonsynonymous changes observed in the department's screening registry",
    ],
)
def test_external_frequency_absence_annotation_or_local_registry_preserves_rows(
    caption,
):
    extractor = ExpertExtractor(models=["test-model"])
    assert (
        extractor._secondary_study_table_reason({"source_table_caption": caption})
        is None
    )


def test_mixed_external_observation_table_retains_only_evidenced_study_row():
    extractor = ExpertExtractor(models=["test-model"])
    rows = [
        {
            "gene_symbol": "RYR2",
            "protein_notation": label,
            "source_table_caption": "Nonsynonymous changes observed in EVS",
            "source_table_headers": ["Protein", "Our cohort (n)", "EVS frequency"],
            "evidence_quote": quote,
        }
        for label, quote in [
            (
                "D17N",
                "Target row: | D17N | 2 | 0.001 |\nNext row: | K18R | 0 | 0.002 |",
            ),
            (
                "K18R",
                "Previous row: | D17N | 2 | 0.001 |\nTarget row: | K18R | 0 | 0.002 |",
            ),
        ]
    ]
    eligible, skipped = extractor._filter_table_candidates_for_current_study(rows)
    assert [r["protein_notation"] for r in eligible] == ["D17N"]
    assert [(r["variant"], r["reason"]) for r in skipped] == [
        ("K18R", "secondary_study_table")
    ]


def test_named_resource_table_does_not_displace_current_cohort_observation():
    extractor = ExpertExtractor(models=["test-model"], tier_threshold=0)
    text = """
Table 1. Sequence changes identified in the Exome Variant Server
| Genotype | cDNA change | Protein change | PolyPhen |
|---|---|---|---|
| AG=1 | c.49G>A | p.D17N | possible |
| AG=2 | c.53A>G | p.K18R | possible |

Table 2. RYR2 mutations found in our patients
| cDNA change | Protein change | Patients |
|---|---|---|
| c.49G>A | p.D17N | 2 |
"""
    parsed = extractor._parse_markdown_table_variants(text, "RYR2")
    eligible, skipped = extractor._filter_table_candidates_for_current_study(
        parsed, target_gene="RYR2", document_text=text
    )
    assert len(parsed) == 3
    assert [v["protein_notation"] for v in eligible] == ["p.D17N"]
    assert eligible[0]["penetrance_data"]["total_carriers_observed"] == 2
    assert [v["reason"] for v in skipped] == ["secondary_study_table"] * 2
    full_text = text + (
        "\nParticipants were screened for RYR2 variants in this study. " * 25
    )
    result = extractor._attempt_extraction(
        Paper(
            pmid="1",
            title="Clinical RYR2 screening",
            gene_symbol="RYR2",
            full_text=full_text,
        ),
        "test-model",
        full_text,
        estimated_variants=200,
    )
    assert result.model_used == "deterministic-table-parser"
    assert len(result.extracted_data["variants"]) == 1
    retained = result.extracted_data["variants"][0]
    assert retained["protein_notation"] == "p.D17N"
    assert retained["penetrance_data"]["total_carriers_observed"] == 2


def test_additive_regex_rows_bind_split_word_database_caption_before_emission():
    extractor = ExpertExtractor(models=["test-model"])
    body = """
Table 1. Mutations found in our RYR2 patients

| Genotype | cDNA change | Protein change | Prediction |
|---|---|---|---|
| AG=1 | c.49G>A | p.(D17N) | possible |

Table
2: Nonsynonymous changes observed in EVS

| Genotype | cDNA
 change | Protein
 change | Prediction |
|---|---|---|---|
| AG=1 | c.49G>A | p.(D17N) | possible |
| AG=2 | c.53A>G | p.(K18R) | possible |
"""
    loose = extractor._extract_variants_from_tables(body, "RYR2")
    assert any(
        "Table (regex extraction), block " in r["source_location"] for r in loose
    )
    merged = extractor._merge_table_variants_with_overflow_qc(
        {"variants": [], "extraction_metadata": {}},
        loose,
        "1",
        target_gene="RYR2",
        document_text=body,
    )
    assert merged["variants"]
    assert {v.get("cdna_notation") for v in merged["variants"]} == {"c.49G>A"}
    skipped = merged["extraction_metadata"]["table_merge_skipped"]
    assert {v["reason"] for v in skipped} == {"secondary_study_table"}
    assert all("c.53A>G" in v["quote"] for v in skipped)
