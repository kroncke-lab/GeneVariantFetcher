#!/usr/bin/env python3
"""Replay source tables without an LLM, preserving nonadditive source views.

This is a source-recovery audit, not a trusted database refresh or a recall
score. A column override selects an explicitly named view for inspection; it
does not declare different columns/tables/studies to be independent cohorts.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from harvesting.format_converters import FormatConverter
from pipeline.extraction import ExpertExtractor
from pipeline.table_router import (
    _infer_column_mapping_from_headers,
    enumerate_markdown_tables,
    parse_routed_table,
)


def replay(
    source: Path, gene: str, table_regex: str = "", columns: dict | None = None
) -> dict:
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    converter = FormatConverter()
    if source.suffix.lower() in {".xlsx", ".xls"}:
        text = converter.excel_to_markdown(source)
    elif source.suffix.lower() == ".docx":
        text = converter.docx_to_markdown(source)
    else:
        text = source.read_text()
    tables = []
    all_variants = []
    for table in enumerate_markdown_tables(text):
        label = " ".join(
            [
                table.caption or "",
                table.sheet_title or "",
                str((table.spreadsheet_source or {}).get("sheet", "")),
            ]
        )
        if table_regex and not re.search(table_regex, label, re.I):
            continue
        mapping = _infer_column_mapping_from_headers(table, target_gene=gene)
        if mapping and columns:
            for field, header in columns.items():
                indices = [
                    i for i, value in enumerate(table.header_cells) if value == header
                ]
                if len(indices) != 1:
                    raise ValueError(
                        f"Expected one {header!r} column in {table.table_id}, got {indices}"
                    )
                mapping[field] = indices[0]
        variants = parse_routed_table(table, mapping, gene) if mapping else []
        for variant in variants:
            variant["source_file"] = str(source.resolve())
            variant["source_sha256"] = digest
            variant["source_table_id"] = table.table_id
            variant["source_count_view"] = columns or {
                k: table.header_cells[v]
                for k, v in (mapping or {}).items()
                if k in {"patient_count", "affected", "unaffected"} and v >= 0
            }
            variant["cohort_overlap_status"] = "unresolved_do_not_sum_views"
            for fact in variant.get("fact_provenance", []):
                fact.setdefault("source_file", str(source.resolve()))
                fact.setdefault("source_sha256", digest)
        counts = {}
        for field in ("affected_count", "unaffected_count", "total_carriers_observed"):
            values = [v["penetrance_data"].get(field) for v in variants]
            counts[field] = {
                "rows_with_value": sum(v is not None for v in values),
                "sum_within_table_view": sum(v or 0 for v in values),
            }
        tables.append(
            {
                "table_id": table.table_id,
                "caption": table.caption,
                "sheet_title": table.sheet_title,
                "spreadsheet_source": table.spreadsheet_source,
                "headers": table.header_cells,
                "mapping": mapping,
                "data_rows": len(table.data_lines),
                "variant_rows": len(variants),
                "counts": counts,
                "variants": variants,
            }
        )
        all_variants.extend(variants)
    # Exercise the production candidate selection, while leaving source views
    # intact in the artifact. This reports whether the cap would omit a row.
    extractor = ExpertExtractor(models=["noop"], tier_threshold=0)
    selected, overflow = extractor._select_table_variants_for_merge(all_variants)
    return {
        "schema": "structured_table_replay_v1",
        "source_file": str(source.resolve()),
        "source_sha256": digest,
        "converted_sha256": hashlib.sha256(text.encode()).hexdigest(),
        "gene": gene,
        "table_filter": table_regex,
        "column_overrides": columns or {},
        "scope": "Source-recovery candidates; counts require study, endpoint, sex and overlap adjudication before use.",
        "aggregation_policy": "Alternative views are retained separately and never added across tables or count columns.",
        "tables": tables,
        "variant_rows_across_views": len(all_variants),
        "unique_identity_tuples": len(
            {
                (
                    v.get("cdna_notation"),
                    v.get("protein_notation"),
                    v.get("legacy_notation"),
                )
                for v in all_variants
            }
        ),
        "production_merge_selected": len(selected),
        "production_merge_overflow": overflow,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--table-regex", default="")
    parser.add_argument(
        "--column",
        action="append",
        default=[],
        help="Exact field=header override for an explicitly chosen source view",
    )
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    columns = dict(value.split("=", 1) for value in args.column)
    if set(columns) - {"patient_count", "affected", "unaffected", "uncertain"}:
        parser.error("Column overrides must select count fields")
    result = replay(args.source, args.gene, args.table_regex, columns)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(
        json.dumps(
            {
                "output": str(args.output),
                "tables": len(result["tables"]),
                "variant_rows_across_views": result["variant_rows_across_views"],
                "unique_identity_tuples": result["unique_identity_tuples"],
                "production_merge_selected": result["production_merge_selected"],
            }
        )
    )


if __name__ == "__main__":
    main()
