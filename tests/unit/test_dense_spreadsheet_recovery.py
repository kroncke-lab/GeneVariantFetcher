"""Source-shaped regressions without paper/gene-specific production rules."""

from pathlib import Path

from openpyxl import Workbook

from harvesting.format_converters import FormatConverter
from pipeline import extraction as extraction_module
from pipeline.extraction import ExpertExtractor
from pipeline.table_router import (
    _infer_column_mapping_from_headers,
    enumerate_markdown_tables,
    parse_routed_table,
)


def _write(path: Path, rows: list[list[object]]) -> None:
    book = Workbook()
    sheet = book.active
    sheet.title = "Variant counts"
    for row in rows:
        sheet.append(row)
    book.save(path)


def test_preamble_and_blank_rows_preserve_real_labels_cells_and_literal_na(tmp_path):
    path = tmp_path / "counts.xlsx"
    _write(
        path,
        [
            ["Table S4. Variant counts in KCNH2"],
            ["Reference annotations and the study's exact NA values follow."],
            [],
            [
                "Variant",
                "HGVSp",
                "Training_cases",
                "Training_controls",
                "Final_cases",
                "Final_controls",
            ],
            ["NM_000238.3:c.526C>T", "NP_000229.1:p.Arg176Trp", 3, 1, "NA", "NA"],
        ],
    )
    markdown = FormatConverter().excel_to_markdown(path)
    table = enumerate_markdown_tables(markdown)[0]
    mapping = _infer_column_mapping_from_headers(table, target_gene="KCNH2")
    rows = parse_routed_table(table, mapping, "KCNH2")
    assert len(rows) == 1
    row = rows[0]
    assert row["cdna_notation"] == "c.526C>T"
    assert row["protein_notation"] == "p.Arg176Trp"
    assert row["clinical_significance"] is None
    assert row["penetrance_data"]["affected_count"] == 3
    assert row["penetrance_data"]["unaffected_count"] == 1
    assert table.header_cells[4:] == ["Final_cases", "Final_controls"]
    assert "| NA | NA |" in markdown
    assert row["row_ordinal"] == 5
    facts = [r for r in row["fact_provenance"] if r["fact_type"] == "affected_count"]
    assert facts[0]["source_row"] == "5"
    assert facts[0]["source_column_index"] == 3
    assert facts[0]["source_sheet"] == "Variant counts"
    assert len(facts[0]["source_sha256"]) == 64
    view = row["count_view_audit"]
    assert view["policy"] == "alternative_source_columns_not_added"
    assert len(view["columns"]) == 4
    assert [c["source_cell"] for c in view["columns"] if not c["selected"]] == [
        "NA",
        "NA",
    ]


def test_more_than_ten_thousand_worksheet_rows_are_preserved(tmp_path):
    path = tmp_path / "large.xlsx"
    _write(
        path, [["Variant", "Carriers"]] + [[f"c.{i}A>G", i] for i in range(1, 10003)]
    )
    markdown = FormatConverter().excel_to_markdown(path)
    table = enumerate_markdown_tables(markdown)[0]
    assert len(table.data_lines) == 10002
    assert "c.10002A>G" in table.data_lines[-1]
    assert "Showing first" not in markdown


def test_merged_group_headers_keep_parent_and_child_without_data_fill(tmp_path):
    path = tmp_path / "groups.xlsx"
    book = Workbook()
    sheet = book.active
    sheet.append(["Gene", "Variant", "Cases", None, "Controls", None])
    sheet.append([None, None, "Female", "Male", "Female", "Male"])
    sheet.append(["KCNH2", "p.Arg176Trp", 1, 2, 3, None])
    sheet.merge_cells("A1:A2")
    sheet.merge_cells("B1:B2")
    sheet.merge_cells("C1:D1")
    sheet.merge_cells("E1:F1")
    book.save(path)
    table = enumerate_markdown_tables(FormatConverter().excel_to_markdown(path))[0]
    assert table.header_cells == [
        "Gene",
        "Variant",
        "Cases / Female",
        "Cases / Male",
        "Controls / Female",
        "Controls / Male",
    ]
    assert len(table.data_lines) == 1
    assert table.spreadsheet_source["data_start_row"] == 3
    assert table.data_lines[0].endswith("| 3 |  |")


def test_three_level_header_hierarchy_is_preserved(tmp_path):
    path = tmp_path / "nested.xlsx"
    book = Workbook()
    sheet = book.active
    sheet.append(["Gene", "Variant", "Cases", None, None, None])
    sheet.append([None, None, "Training", None, "Validation", None])
    sheet.append([None, None, "Female", "Male", "Female", "Male"])
    sheet.append(["GCK", "p.Arg34Gly", 1, 2, 3, 4])
    for region in ("A1:A3", "B1:B3", "C1:F1", "C2:D2", "E2:F2"):
        sheet.merge_cells(region)
    book.save(path)
    table = enumerate_markdown_tables(FormatConverter().excel_to_markdown(path))[0]
    assert table.header_cells[2:] == [
        "Cases / Training / Female",
        "Cases / Training / Male",
        "Cases / Validation / Female",
        "Cases / Validation / Male",
    ]
    assert table.spreadsheet_source["header_rows"] == [1, 2, 3]
    assert len(table.data_lines) == 1


def test_paired_notation_and_bold_supplement_caption_parse_other_gene():
    markdown = """**Table S7:** Missense variants in KCNH2 and KCNQ1.

| Gene | Variant | N cases | N controls |
| --- | --- | --- | --- |
| KCNH2 | c.526C>T (p.Arg176Trp) | 10 | 0 |
| KCNQ1 | c.100A>G (p.Arg34Gly) | 20 | 1 |
"""
    table = enumerate_markdown_tables(markdown)[0]
    mapping = _infer_column_mapping_from_headers(table, target_gene="KCNH2")
    rows = parse_routed_table(table, mapping, "KCNH2")
    assert len(rows) == 1
    assert rows[0]["cdna_notation"] == "c.526C>T"
    assert rows[0]["protein_notation"] == "p.Arg176Trp"
    assert rows[0]["penetrance_data"]["affected_count"] == 10
    assert table.caption.startswith("**Table S7:")


def test_source_bound_rows_above_cap_survive_but_regex_budget_remains(monkeypatch):
    monkeypatch.setattr(extraction_module, "TABLE_REGEX_MERGE_MAX_VARIANTS", 2)
    monkeypatch.setattr(extraction_module, "TABLE_REGEX_OVERFLOW_MERGE_MAX_VARIANTS", 3)
    monkeypatch.setattr(extraction_module, "TABLE_REGEX_OVERFLOW_CHUNK_SIZE", 2)
    extractor = ExpertExtractor(models=["noop"], tier_threshold=0)
    structured = [
        {
            "gene_symbol": "GCK",
            "cdna_notation": f"c.{i}A>G",
            "source_location": "router+deterministic",
            "patients": {"count": i},
        }
        for i in range(1, 9)
    ]
    selected, audit = extractor._select_table_variants_for_merge(
        structured
        + [
            {
                "gene_symbol": "GCK",
                "cdna_notation": "c.10A>G",
                "source_location": "table regex scan",
            }
        ]
    )
    assert len(selected) == 8
    assert audit["structured_omitted"] == 0
    assert audit["omitted_after_dedupe"] == 1
    merged = extractor._merge_table_variants_with_overflow_qc(
        {"variants": []}, structured, "unscored"
    )
    assert len(merged["variants"]) == 8
    assert (
        merged["extraction_metadata"]["table_merge_overflow"]["omitted_after_dedupe"]
        == 0
    )


def test_duplicate_cohort_views_do_not_add_counts():
    extractor = ExpertExtractor(models=["noop"], tier_threshold=0)
    rows = []
    for count, label in [(10, "all samples"), (7, "population samples")]:
        rows.append(
            {
                "gene_symbol": "GCK",
                "cdna_notation": "c.100A>G",
                "protein_notation": "p.Arg34Gly",
                "source_location": f"{label} router+deterministic",
                "patients": {"count": count},
                "penetrance_data": {
                    "affected_count": count,
                    "unaffected_count": 0,
                    "total_carriers_observed": count,
                },
            }
        )
    merged = extractor._merge_table_variants_with_overflow_qc(
        {"variants": []}, rows, "unscored"
    )
    assert len(merged["variants"]) == 1
    assert merged["variants"][0]["penetrance_data"]["affected_count"] == 10


def test_historical_pandas_blank_title_preamble_is_promoted():
    markdown = """| Table S8: carrier counts in LDLR | Unnamed: 1 | Unnamed: 2 | Unnamed: 3 |
| --- | --- | --- | --- |
| nan | nan | nan | nan |
| Gene | Variant | Cases | Controls |
| LDLR | p.Arg34Gly | 2 | 1 |
"""
    table = enumerate_markdown_tables(markdown)[0]
    assert table.header_cells == ["Gene", "Variant", "Cases", "Controls"]
    rows = parse_routed_table(
        table, _infer_column_mapping_from_headers(table, target_gene="LDLR"), "LDLR"
    )
    assert rows[0]["penetrance_data"]["affected_count"] == 2


def test_dense_single_column_assay_export_is_not_a_clinical_table():
    # Historically this retried and joined every suffix as a giant header.
    markdown = "| MAVE scores |\n| --- |\n" + "\n".join(
        f"| p.Arg{i}Gly,0.01 |" for i in range(1, 10001)
    )
    assert enumerate_markdown_tables(markdown) == []


def test_assay_normalization_is_not_a_normal_unaffected_count():
    markdown = """| Variant | normalization_factor | normalised_intensity | normalized_intensity |
| --- | --- | --- | --- |
| p.Arg34Gly | 0.34 | 0.5 | 0.5 |
| p.Arg35Trp | 1.6 | 1.0 | 1.0 |
"""
    table = enumerate_markdown_tables(markdown)[0]
    assert _infer_column_mapping_from_headers(table, target_gene="GCK") is None
    # Even a model-supplied mapping cannot turn normalization into patients.
    assert parse_routed_table(table, {"protein": 0, "unaffected": 1}, "GCK") == []
