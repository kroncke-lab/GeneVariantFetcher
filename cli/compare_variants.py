#!/usr/bin/env python3
"""
Variant Comparison Tool for GeneVariantFetcher

Compares a manually curated Excel sheet of variant carriers against
an automated literature-curation SQLite database produced by GeneVariantFetcher.

Usage:
    python -m cli.compare_variants --excel curated.xlsx --sqlite KCNH2.db

For fuzzy variant matching:
    python -m cli.compare_variants --excel curated.xlsx --sqlite KCNH2.db \
        --variant_match_mode fuzzy --fuzzy_threshold 0.85

Author: GeneVariantFetcher Team
"""

import argparse
import csv
import json
import logging
import math
import re
import sqlite3
import unicodedata
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional, Set, Tuple

import pandas as pd
from utils.gold_standard import gold_row_excluded, gold_v2_status
from utils.source_layers import (
    count_reasons,
    junk_notation_reason,
    normalize_source_layer,
    source_layer_sql_case,
)

# Try to import rapidfuzz for better fuzzy matching; fallback to difflib
try:
    from rapidfuzz import fuzz as rapidfuzz_fuzz

    RAPIDFUZZ_AVAILABLE = True
except ImportError:
    RAPIDFUZZ_AVAILABLE = False
    import difflib

# Optional YAML support for mapping files
try:
    import yaml

    YAML_AVAILABLE = True
except ImportError:
    YAML_AVAILABLE = False

# Configure logging
logger = logging.getLogger(__name__)


# =============================================================================
# COLUMN SYNONYM DETECTION
# =============================================================================

COLUMN_SYNONYMS: Dict[str, List[str]] = {
    "pmid": [
        "pmid",
        "pubmed_id",
        "pubmed",
        "pm_id",
        "pub_id",
        "pubmedid",
        "pmid_id",
        "paper_id",
        "article_id",
        "reference_id",
    ],
    "variant": [
        "hgvs",
        "hgvs_p",
        "hgvs_c",
        "protein_change",
        "cdna_change",
        "variant",
        "aa_change",
        "mutation",
        "amino_acid",
        "protein_variant",
        "cdna_variant",
        "nucleotide_change",
        "dna_change",
        "protein_mutation",
        "variant_name",
        "variant_id",
        "hgvs_protein",
        "hgvs_cdna",
        "p_notation",
        "c_notation",
        "protein_notation",
        "cdna_notation",
    ],
    "rsid": ["rsid", "rs_id", "dbsnp", "rs", "rs_number", "dbsnp_id", "snp_id"],
    "carriers_total": [
        "carriers",
        "n_carriers",
        "carrier_count",
        "total_carriers",
        "n_total",
        "subjects",
        "probands",
        "individuals",
        "n_individuals",
        "total",
        "n",
        "count",
        "sample_size",
        "n_subjects",
        "carrier_n",
        "total_n",
        "num_carriers",
        "number_carriers",
        "car",  # LQTS-specific: carrier count
    ],
    "affected_count": [
        "affected",
        "cases",
        "n_affected",
        "symptomatic",
        "patients",
        "n_cases",
        "case_count",
        "affected_count",
        "n_symptomatic",
        "diseased",
        "n_diseased",
        "num_affected",
        "number_affected",
        "lqt",  # LQTS-specific: Long QT syndrome affected
    ],
    "unaffected_count": [
        "unaffected",
        "controls",
        "n_unaffected",
        "asymptomatic",
        "n_controls",
        "control_count",
        "unaffected_count",
        "n_asymptomatic",
        "healthy",
        "n_healthy",
        "num_unaffected",
        "number_unaffected",
        "amb+una",
        "ambuna",  # LQTS-specific: ambiguous + unaffected combined
    ],
    "phenotype": [
        "phenotype",
        "condition",
        "disease",
        "diagnosis",
        "clinical",
        "clinical_phenotype",
        "phenotype_details",
        "disorder",
        "syndrome",
    ],
    "notes": [
        "notes",
        "comments",
        "remarks",
        "additional_info",
        "description",
        "free_text",
        "annotation",
        "additional_notes",
    ],
}

# LQTS-specific affected phenotype columns to sum for total affected count
AFFECTED_PHENOTYPE_COLUMNS: List[str] = [
    "lqt",
    "hom",
    "smpt",
    "asd",
    "scd",
    "drg",
    "stqs",
]


def normalize_column_name(col: Any) -> str:
    """Normalize column name for matching (lowercase, strip, remove underscores/spaces)."""
    if col is None:
        return ""
    col_str = str(col)
    return re.sub(r"[\s_\-]+", "", col_str.lower().strip())


def normalize_pmid(pmid: Any) -> str:
    """
    Normalize a PMID value to a consistent string format.

    Handles:
    - Float values like 16470702.0 -> "16470702"
    - Integer values -> "16470702"
    - String values -> strip and convert
    - NaN/None -> ""
    """
    if pmid is None or (isinstance(pmid, float) and pd.isna(pmid)):
        return ""

    # Try to convert to int first (handles floats like 16470702.0)
    try:
        pmid_int = int(float(pmid))
        return str(pmid_int)
    except (ValueError, TypeError):
        # Fall back to string conversion
        return str(pmid).strip()


def detect_columns(
    df: pd.DataFrame, mapping: Optional[Dict[str, str]] = None
) -> Dict[str, Any]:
    """
    Detect column mappings from DataFrame using synonym matching.

    Args:
        df: Input DataFrame
        mapping: Optional explicit column mapping from user

    Returns:
        Dict mapping semantic field names to actual column names.
        Special key 'affected_phenotype_columns' contains list of detected
        phenotype-specific affected columns to sum.
    """
    detected: Dict[str, Any] = {field: None for field in COLUMN_SYNONYMS.keys()}
    detected["affected_phenotype_columns"] = []  # List of columns to sum for affected

    # If explicit mapping provided, use it first
    if mapping:
        for field, col_name in mapping.items():
            if col_name in df.columns:
                detected[field] = col_name
                logger.info(f"Using explicit mapping: {field} -> {col_name}")
            else:
                logger.warning(f"Explicit mapping column not found: {col_name}")

    # Auto-detect remaining fields
    normalized_cols = {normalize_column_name(c): c for c in df.columns}

    for field, synonyms in COLUMN_SYNONYMS.items():
        if detected[field] is not None:
            continue  # Already mapped

        for synonym in synonyms:
            norm_syn = normalize_column_name(synonym)
            if norm_syn in normalized_cols:
                detected[field] = normalized_cols[norm_syn]
                logger.info(f"Auto-detected column: {field} -> {detected[field]}")
                break

        # Also try partial matching for compound names
        if detected[field] is None:
            for norm_col, orig_col in normalized_cols.items():
                for synonym in synonyms:
                    norm_syn = normalize_column_name(synonym)
                    # Only allow the synonym to be contained in a longer
                    # column name. The reverse direction mis-maps affected as
                    # unaffected, and short synonyms like "rs" match carriers.
                    if len(norm_syn) >= 4 and norm_syn in norm_col:
                        detected[field] = orig_col
                        logger.info(f"Partial match column: {field} -> {orig_col}")
                        break
                if detected[field] is not None:
                    break

    # Detect LQTS-specific affected phenotype columns to sum
    for pheno_col in AFFECTED_PHENOTYPE_COLUMNS:
        norm_pheno = normalize_column_name(pheno_col)
        if norm_pheno in normalized_cols:
            actual_col = normalized_cols[norm_pheno]
            detected["affected_phenotype_columns"].append(actual_col)
            logger.info(f"Detected affected phenotype column: {actual_col}")

    if detected["affected_phenotype_columns"]:
        logger.info(
            f"Will sum {len(detected['affected_phenotype_columns'])} affected phenotype columns: {detected['affected_phenotype_columns']}"
        )

    return detected


# =============================================================================
# SQLITE INTROSPECTION
# =============================================================================


@dataclass
class TableInfo:
    """Information about a database table."""

    name: str
    columns: List[str]
    has_pmid: bool = False
    has_variant: bool = False
    has_counts: bool = False
    pmid_column: Optional[str] = None
    variant_columns: List[str] = field(default_factory=list)
    count_columns: Dict[str, str] = field(default_factory=dict)


def introspect_sqlite(conn: sqlite3.Connection) -> Dict[str, TableInfo]:
    """
    Introspect SQLite database to discover schema.

    Args:
        conn: SQLite connection

    Returns:
        Dict of table name -> TableInfo
    """
    cursor = conn.cursor()

    # Get all tables
    cursor.execute("SELECT name FROM sqlite_master WHERE type='table'")
    tables = [row[0] for row in cursor.fetchall()]

    logger.info(f"Discovered tables: {tables}")

    pmid_patterns = ["pmid", "pubmed", "paper_id", "article_id"]
    variant_patterns = [
        "protein_notation",
        "cdna_notation",
        "hgvs",
        "variant",
        "mutation",
        "genomic_position",
        "protein_change",
    ]
    count_patterns = {
        "carriers_total": [
            "total_carriers",
            "carriers",
            "total_carriers_observed",
            "n_total",
        ],
        "affected_count": ["affected_count", "affected", "n_affected", "cases"],
        "unaffected_count": [
            "unaffected_count",
            "unaffected",
            "n_unaffected",
            "controls",
        ],
        "uncertain_count": ["uncertain_count", "uncertain", "n_uncertain"],
    }

    table_info = {}

    for table in tables:
        cursor.execute(f"PRAGMA table_info({table})")
        columns = [row[1] for row in cursor.fetchall()]

        info = TableInfo(name=table, columns=columns)

        # Check for PMID column
        for col in columns:
            col_lower = col.lower()
            for pattern in pmid_patterns:
                if pattern in col_lower:
                    info.has_pmid = True
                    info.pmid_column = col
                    break

        # Check for variant columns
        for col in columns:
            col_lower = col.lower()
            for pattern in variant_patterns:
                if pattern in col_lower:
                    info.has_variant = True
                    info.variant_columns.append(col)
                    break

        # Check for count columns
        for col in columns:
            col_lower = col.lower()
            for count_type, patterns in count_patterns.items():
                for pattern in patterns:
                    if pattern in col_lower:
                        info.has_counts = True
                        info.count_columns[count_type] = col
                        break

        table_info[table] = info
        logger.debug(
            f"Table {table}: pmid={info.has_pmid}, variant={info.has_variant}, counts={info.has_counts}"
        )

    return table_info


def find_best_data_source(table_info: Dict[str, TableInfo]) -> Tuple[str, TableInfo]:
    """
    Find the best table for extracting variant-paper-count data.

    Priority:
    1. union_all — UNION of variant_papers + penetrance_data + individual_records
       joined to variants. Preserves every (pmid, variant) link from any source
       (variant_papers alone covers ~397 PMIDs / 2.9k links that penetrance_data
       misses). Counts come from penetrance_data when present, else from
       aggregated individual_records, else NULL.
    2. penetrance_data (legacy single-table)
    3. Combined pmid+variant+counts table
    4. individual_records aggregation
    5. variant_papers + variants join

    Args:
        table_info: Dict of TableInfo from introspection

    Returns:
        Tuple of (strategy_name, primary_table_info)
    """
    # Preferred: UNION across all three sources when variants table exists
    if "variants" in table_info and (
        "variant_papers" in table_info
        or "penetrance_data" in table_info
        or "individual_records" in table_info
    ):
        logger.info(
            "Using union_all strategy: variant_papers + penetrance_data + individual_records"
        )
        # Use whichever of the three exists as the "primary" reference
        for candidate in ("variant_papers", "penetrance_data", "individual_records"):
            if candidate in table_info:
                return ("union_all", table_info[candidate])

    # Legacy fallbacks (kept for non-GVF databases)
    if "penetrance_data" in table_info:
        info = table_info["penetrance_data"]
        if info.has_pmid and info.has_counts:
            logger.info("Using penetrance_data table as primary source")
            return ("penetrance_data", info)

    for name, info in table_info.items():
        if info.has_pmid and info.has_variant and info.has_counts:
            logger.info(f"Using table {name} with pmid+variant+counts")
            return ("combined", info)

    if "individual_records" in table_info:
        info = table_info["individual_records"]
        if info.has_pmid:
            logger.info("Using individual_records table (will aggregate counts)")
            return ("individual_records", info)

    if "variant_papers" in table_info and "variants" in table_info:
        logger.info("Using variant_papers + variants join strategy")
        return ("variant_papers_join", table_info["variant_papers"])

    raise ValueError(
        "Cannot find suitable tables for comparison.\n"
        f"Available tables: {list(table_info.keys())}\n"
        "Expected: penetrance_data, individual_records, or variant_papers with variants\n"
        "Consider using --mapping to specify column mappings."
    )


def extract_sqlite_data(
    conn: sqlite3.Connection,
    table_info: Dict[str, TableInfo],
    *,
    trust_mode: str = "trusted",
) -> pd.DataFrame:
    """
    Extract variant data from SQLite database.

    Args:
        conn: SQLite connection
        table_info: Schema information from introspection
        trust_mode: ``trusted`` projects quarantined count fields to NULL while
            preserving the variant-paper identity row; ``all`` reads raw counts.

    Returns:
        DataFrame with columns: pmid, variant, carriers_total, affected_count, unaffected_count
    """
    trust_mode = str(trust_mode or "trusted").strip().lower()
    if trust_mode not in {"trusted", "all"}:
        raise ValueError("trust_mode must be 'trusted' or 'all'")

    strategy, primary_table = find_best_data_source(table_info)

    # Structural events (exon/CNV/whole-gene) live only in structural_description
    # with the point-form columns NULL, so fold it into the variant key when the
    # column exists (older DBs predate it). It is the last COALESCE arg and NULL
    # for non-structural rows, so it never changes an existing point-form key.
    _variants_cols = (
        table_info["variants"].columns if "variants" in table_info else set()
    )
    variant_key = "COALESCE(v.protein_notation, v.cdna_notation"
    if "legacy_notation" in _variants_cols:
        variant_key += ", v.legacy_notation"
    variant_key += ", v.genomic_position"
    if "structural_description" in _variants_cols:
        variant_key += ", v.structural_description"
    variant_key += ")"

    struct_select_sql = (
        "v.structural_description"
        if "structural_description" in _variants_cols
        else "NULL AS structural_description"
    )
    legacy_select_sql = (
        "v.legacy_notation"
        if "legacy_notation" in _variants_cols
        else "NULL AS legacy_notation"
    )
    genomic_select_sql = (
        "v.genomic_position"
        if "genomic_position" in _variants_cols
        else "NULL AS genomic_position"
    )
    has_vfe = "vf_enrichment" in table_info
    vfe_cols = table_info["vf_enrichment"].columns if has_vfe else set()
    vfe_join_sql = (
        "LEFT JOIN vf_enrichment vfe ON vfe.variant_id = v.variant_id AND vfe.matched = 1"
        if (has_vfe and "matched" in vfe_cols)
        else ""
    )
    vfe_select_sql = (
        "vfe.canonical_hgvs_p AS vf_canonical_hgvs_p, vfe.canonical_hgvs_c AS vf_canonical_hgvs_c"
        if (
            vfe_join_sql
            and "canonical_hgvs_p" in vfe_cols
            and "canonical_hgvs_c" in vfe_cols
        )
        else "NULL AS vf_canonical_hgvs_p, NULL AS vf_canonical_hgvs_c"
    )

    pd_columns = (
        table_info["penetrance_data"].columns
        if "penetrance_data" in table_info
        else set()
    )
    has_pd_trust = "trust_tier" in pd_columns
    has_field_trust = "field_trust" in pd_columns
    has_field_trust_json = has_field_trust
    if has_field_trust:
        try:
            conn.execute(
                "SELECT json_valid('{}'), json_extract('{}', '$.x')"
            ).fetchone()
        except sqlite3.DatabaseError:
            has_field_trust_json = False
            logger.warning(
                "SQLite JSON functions unavailable; trusted projection is "
                "falling back to conservative row-level trust_tier masks"
            )

    def pd_count_expr(column: str, field: str) -> str:
        """Trusted count projection without deleting the identity row.

        New DBs carry a field mask, so an unsupported affected count does not
        hide an independently supported carrier count. Legacy quarantined rows
        have no mask and therefore conservatively project all count fields NULL.
        """
        raw = f"pd.{column}"
        if trust_mode == "all" or not has_pd_trust:
            return raw
        if has_field_trust_json:
            return (
                "CASE "
                "WHEN pd.field_trust IS NOT NULL AND pd.field_trust <> '' "
                "AND json_valid(pd.field_trust) "
                f"THEN CASE WHEN json_extract(pd.field_trust, '$.{field}') = "
                f"'quarantine' THEN NULL ELSE {raw} END "
                f"WHEN pd.trust_tier = 'quarantine' THEN NULL ELSE {raw} END"
            )
        return f"CASE WHEN pd.trust_tier = 'quarantine' THEN NULL ELSE {raw} END"

    def pd_field_quarantined_expr(field: str) -> str:
        """SQL boolean for whether a specific PD count field is quarantined."""
        if trust_mode == "all" or not has_pd_trust:
            return "0"
        if has_field_trust_json:
            return (
                "CASE WHEN pd.field_trust IS NOT NULL AND pd.field_trust <> '' "
                "AND json_valid(pd.field_trust) "
                f"THEN COALESCE(json_extract(pd.field_trust, '$.{field}') = "
                "'quarantine', 0) "
                "ELSE COALESCE(pd.trust_tier = 'quarantine', 0) END"
            )
        return "COALESCE(pd.trust_tier = 'quarantine', 0)"

    if strategy == "union_all":
        # Union every (pmid, variant_id) link from variant_papers, penetrance_data,
        # and individual_records. Counts: prefer penetrance_data > aggregated
        # individual_records > NULL. This recovers links that exist in
        # variant_papers but never made it into a penetrance_data row.
        union_parts = []
        if "variant_papers" in table_info:
            union_parts.append("SELECT pmid, variant_id FROM variant_papers")
        if "penetrance_data" in table_info:
            union_parts.append("SELECT pmid, variant_id FROM penetrance_data")
        if "individual_records" in table_info:
            union_parts.append("SELECT pmid, variant_id FROM individual_records")
        union_sql = "\n  UNION\n  ".join(union_parts)

        has_pd = "penetrance_data" in table_info
        has_ir = "individual_records" in table_info
        has_vp = "variant_papers" in table_info
        has_vp_layer = has_vp and "source_layer" in table_info["variant_papers"].columns
        has_vp_source_location = (
            has_vp and "source_location" in table_info["variant_papers"].columns
        )
        has_vp_additional_notes = (
            has_vp and "additional_notes" in table_info["variant_papers"].columns
        )
        has_vp_source_notation = (
            has_vp and "source_notation" in table_info["variant_papers"].columns
        )

        pd_join = (
            "LEFT JOIN penetrance_data pd "
            "ON pd.pmid = al.pmid AND pd.variant_id = al.variant_id"
            if has_pd
            else ""
        )
        ir_join = (
            "LEFT JOIN ir_agg ir ON ir.pmid = al.pmid AND ir.variant_id = al.variant_id"
            if has_ir
            else ""
        )
        ir_cte = (
            """,
        ir_agg AS (
            SELECT
                pmid,
                variant_id,
                COUNT(*) AS carriers_total,
                SUM(CASE WHEN affected_status='affected' THEN 1 END) AS affected_count,
                SUM(CASE WHEN affected_status='unaffected' THEN 1 END) AS unaffected_count,
                SUM(CASE WHEN affected_status='uncertain' THEN 1 END) AS uncertain_count
            FROM individual_records
            GROUP BY pmid, variant_id
        )"""
            if has_ir
            else ""
        )
        vp_layer_expr = source_layer_sql_case(
            "source_location" if has_vp_source_location else "NULL",
            "source_layer" if has_vp_layer else None,
            additional_notes_expr=(
                "additional_notes" if has_vp_additional_notes else None
            ),
        )
        vp_src_col = (
            "GROUP_CONCAT(DISTINCT source_notation) AS source_notation"
            if has_vp_source_notation
            else "NULL AS source_notation"
        )
        vp_layer_cte = (
            f""",
        vp_layer AS (
            SELECT
                pmid,
                variant_id,
                GROUP_CONCAT(DISTINCT {vp_layer_expr}) AS source_layer,
                {vp_src_col}
            FROM variant_papers
            GROUP BY pmid, variant_id
        )"""
            if has_vp
            else ""
        )
        vp_join = (
            "LEFT JOIN vp_layer vp ON vp.pmid = al.pmid AND vp.variant_id = al.variant_id"
            if has_vp
            else ""
        )
        layer_select_expr = (
            "COALESCE(vp.source_layer, 'llm_text')" if has_vp else "'llm_text'"
        )
        vp_source_select_expr = (
            "vp.source_notation" if has_vp else "NULL AS source_notation"
        )

        def combined_count_expr(pd_column: str, field: str, ir_column: str) -> str:
            if has_pd and has_ir:
                raw_fallback = f"COALESCE(pd.{pd_column}, ir.{ir_column})"
                if trust_mode == "trusted" and has_pd_trust:
                    return (
                        "CASE WHEN pd.variant_id IS NOT NULL AND "
                        f"({pd_field_quarantined_expr(field)}) THEN NULL "
                        f"ELSE {raw_fallback} END"
                    )
                return raw_fallback
            if has_pd:
                return pd_count_expr(pd_column, field)
            if has_ir:
                return f"ir.{ir_column}"
            return "NULL"

        query = f"""
        WITH all_links AS (
            {union_sql}
        ){ir_cte}{vp_layer_cte}
        SELECT
            al.pmid,
            {variant_key} AS variant,
            v.gene_symbol,
            v.protein_notation,
            v.cdna_notation,
            {legacy_select_sql},
            {genomic_select_sql},
            {struct_select_sql},
            {vp_source_select_expr},
            {vfe_select_sql},
            {layer_select_expr} AS source_layer,
            {combined_count_expr("total_carriers_observed", "total_carriers", "carriers_total")} AS carriers_total,
            {combined_count_expr("affected_count", "affected", "affected_count")} AS affected_count,
            {combined_count_expr("unaffected_count", "unaffected", "unaffected_count")} AS unaffected_count,
            {combined_count_expr("uncertain_count", "uncertain", "uncertain_count")} AS uncertain_count
        FROM all_links al
        JOIN variants v ON al.variant_id = v.variant_id
        {vfe_join_sql}
        {pd_join}
        {ir_join}
        {vp_join}
        """
        logger.info(
            "Executing union_all query across variant_papers + penetrance_data + individual_records"
        )
        df = pd.read_sql_query(query, conn)
        logger.info(
            f"union_all: {len(df)} rows from "
            f"{df['pmid'].nunique()} PMIDs, "
            f"{df['variant'].nunique()} variants"
        )

    elif strategy == "penetrance_data":
        # Join penetrance_data with variants to get variant notation
        query = f"""
            SELECT
                pd.pmid,
                {variant_key} as variant,
                v.gene_symbol,
                v.protein_notation,
                v.cdna_notation,
                {legacy_select_sql},
                {genomic_select_sql},
                {struct_select_sql},
                NULL as source_notation,
                {vfe_select_sql},
                'llm_text' as source_layer,
                {pd_count_expr("total_carriers_observed", "total_carriers")} as carriers_total,
                {pd_count_expr("affected_count", "affected")} as affected_count,
                {pd_count_expr("unaffected_count", "unaffected")} as unaffected_count,
                {pd_count_expr("uncertain_count", "uncertain")} as uncertain_count
            FROM penetrance_data pd
            JOIN variants v ON pd.variant_id = v.variant_id
            {vfe_join_sql}
        """
        logger.info("Executing penetrance_data query")
        df = pd.read_sql_query(query, conn)

    elif strategy == "individual_records":
        # Aggregate individual records by variant+pmid
        query = f"""
            SELECT
                ir.pmid,
                {variant_key} as variant,
                v.gene_symbol,
                v.protein_notation,
                v.cdna_notation,
                {legacy_select_sql},
                {genomic_select_sql},
                {struct_select_sql},
                NULL as source_notation,
                {vfe_select_sql},
                'llm_text' as source_layer,
                COUNT(*) as carriers_total,
                SUM(CASE WHEN ir.affected_status = 'affected' THEN 1 END) as affected_count,
                SUM(CASE WHEN ir.affected_status = 'unaffected' THEN 1 END) as unaffected_count,
                SUM(CASE WHEN ir.affected_status = 'uncertain' THEN 1 END) as uncertain_count
            FROM individual_records ir
            JOIN variants v ON ir.variant_id = v.variant_id
            {vfe_join_sql}
            GROUP BY ir.pmid, v.variant_id
        """
        logger.info("Executing individual_records aggregation query")
        df = pd.read_sql_query(query, conn)

    elif strategy == "variant_papers_join":
        # Just get variant-paper associations (no counts available)
        has_vp_layer = "source_layer" in table_info["variant_papers"].columns
        has_vp_source_location = (
            "source_location" in table_info["variant_papers"].columns
        )
        has_vp_additional_notes = (
            "additional_notes" in table_info["variant_papers"].columns
        )
        has_vp_source_notation = (
            "source_notation" in table_info["variant_papers"].columns
        )
        vp_src_expr = (
            "vp.source_notation"
            if has_vp_source_notation
            else "NULL AS source_notation"
        )
        layer_expr = source_layer_sql_case(
            "vp.source_location" if has_vp_source_location else "NULL",
            "vp.source_layer" if has_vp_layer else None,
            additional_notes_expr=(
                "vp.additional_notes" if has_vp_additional_notes else None
            ),
        )
        query = f"""
            SELECT
                vp.pmid,
                {variant_key} as variant,
                v.gene_symbol,
                v.protein_notation,
                v.cdna_notation,
                {legacy_select_sql},
                {genomic_select_sql},
                {struct_select_sql},
                {vp_src_expr},
                {vfe_select_sql},
                {layer_expr} as source_layer,
                NULL as carriers_total,
                NULL as affected_count,
                NULL as unaffected_count,
                NULL as uncertain_count
            FROM variant_papers vp
            JOIN variants v ON vp.variant_id = v.variant_id
            {vfe_join_sql}
        """
        logger.info("Executing variant_papers query (no counts available)")
        df = pd.read_sql_query(query, conn)
        logger.warning("No count data available in SQLite - using variant_papers only")

    else:
        # Fallback: try to query the combined table directly
        cols = primary_table.columns
        pmid_col = primary_table.pmid_column
        variant_cols = primary_table.variant_columns
        count_cols = primary_table.count_columns

        variant_select = (
            f"COALESCE({', '.join(variant_cols)})" if variant_cols else "NULL"
        )

        query = f"""
            SELECT
                {pmid_col} as pmid,
                {variant_select} as variant,
                NULL as gene_symbol,
                'llm_text' as source_layer,
                {count_cols.get("carriers_total", "NULL")} as carriers_total,
                {count_cols.get("affected_count", "NULL")} as affected_count,
                {count_cols.get("unaffected_count", "NULL")} as unaffected_count,
                {count_cols.get("uncertain_count", "NULL")} as uncertain_count
            FROM {primary_table.name}
        """
        logger.info(f"Executing custom query on {primary_table.name}")
        df = pd.read_sql_query(query, conn)

    # Normalize PMIDs (handles float conversion like 16470702.0 -> "16470702")
    df["pmid"] = df["pmid"].apply(normalize_pmid)
    df = filter_junk_sqlite_rows(df)

    logger.info(f"Extracted {len(df)} records from SQLite")
    return df


def filter_junk_sqlite_rows(df: pd.DataFrame) -> pd.DataFrame:
    """Drop known-invalid figure/regex-table notation artifacts before scoring."""

    if df.empty:
        return df

    reasons: list[str | None] = []
    for _, row in df.iterrows():
        reasons.append(
            junk_notation_reason(
                source_layer=row.get("source_layer"),
                protein_notation=row.get("protein_notation"),
                cdna_notation=row.get("cdna_notation"),
                variant=row.get("variant"),
                gene_symbol=row.get("gene_symbol"),
            )
        )
    mask = pd.Series([reason is not None for reason in reasons], index=df.index)
    if not mask.any():
        return df

    counts = count_reasons(reason for reason in reasons if reason)
    breakdown = ", ".join(
        f"{reason}={count}" for reason, count in sorted(counts.items())
    )
    logger.info(
        "Dropped %d junk figure/regex_table SQLite rows before scoring (%s)",
        int(mask.sum()),
        breakdown,
    )
    return df.loc[~mask].copy()


# =============================================================================
# VARIANT NORMALIZATION
# =============================================================================

# Amino acid 3-letter to 1-letter mapping
AA_3_TO_1 = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Ter": "*",
    "X": "*",
}

AA_1_TO_3 = {v: k for k, v in AA_3_TO_1.items() if k != "X"}
AA_1_TO_3["*"] = "Ter"


def normalize_unicode(s: str) -> str:
    """Normalize unicode characters (dashes, quotes, etc.)."""
    if not s:
        return s
    # Normalize to NFKC form
    s = unicodedata.normalize("NFKC", s)
    # Replace various dash characters with standard hyphen
    s = re.sub(r"[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]", "-", s)
    # Replace fancy quotes
    s = re.sub(r"[\u2018\u2019]", "'", s)
    s = re.sub(r"[\u201c\u201d]", '"', s)
    return s


def normalize_variant(variant: str) -> str:
    """
    Normalize a variant string for comparison.

    NOTE: This is a simplified local normalizer for comparison purposes.
    For full variant normalization with gene-specific validation, use:
        from utils.variant_normalizer import normalize_variant as normalize_variant_full

    - Strips whitespace
    - Normalizes unicode
    - Collapses multiple spaces
    - Standardizes case for common prefixes
    - Normalizes termination symbols (X -> *)
    """
    if not variant or pd.isna(variant):
        return ""

    variant = str(variant).strip()
    variant = normalize_unicode(variant)
    variant = re.sub(r"\s+", " ", variant)

    # Standardize common prefixes
    variant = re.sub(r"^p\.\s*", "p.", variant, flags=re.IGNORECASE)
    variant = re.sub(r"^c\.\s*", "c.", variant, flags=re.IGNORECASE)

    # Normalize termination symbols: X, Ter -> *
    # Handle fsX, fsX123, X at end of variant
    variant = re.sub(r"fsX(\d*)$", r"fs*\1", variant, flags=re.IGNORECASE)
    variant = re.sub(r"Ter(\d*)$", r"*\1", variant)
    # Handle X alone at end (but not in middle of word)
    variant = re.sub(r"(\d)X$", r"\1*", variant)

    # cDNA del/dup suffix normalization. The deleted/duplicated bases (or a
    # redundant base-count) are optional in HGVS whenever the position/range
    # already fixes the variant, so BIC-style and HGVS-style cDNA rows must
    # collapse to one comparison key:
    #   c.462_463del2 == c.462_463delAA == c.462_463del
    #   c.6638delC    == c.6638del
    # Only strip when the extent is unambiguous (an explicit range, a single
    # deleted base, or a bare base-count). Insertions are NEVER stripped — the
    # inserted sequence IS the variant's content. Notation-only, gene-agnostic.
    # Normalize cDNA tokens (intronic indels, coding hyphen ranges, arrows, spaces).
    if variant.lower().startswith("c."):
        collapsed = re.sub(r"\s+", "", variant)
        collapsed = collapsed.replace("->", ">").replace("→", ">")
        collapsed = re.sub(r"_c\.", "_", collapsed, flags=re.IGNORECASE)
        collapsed = collapsed.rstrip(";")
        # Repair unambiguous multi-base coding hyphen ranges (c.3005-3012delCCAGCTGG)
        m_hr = re.match(
            r"^(c\.)(\d+)-(\d+)(del|dup|ins)([ACGT]+)$",
            collapsed,
            re.IGNORECASE,
        )
        if m_hr:
            s_i, e_i = int(m_hr.group(2)), int(m_hr.group(3))
            op_l, bases = m_hr.group(4).lower(), m_hr.group(5)
            if e_i == s_i + 1 or (
                e_i > s_i and op_l in {"del", "dup"} and (e_i - s_i + 1) == len(bases)
            ):
                collapsed = f"{m_hr.group(1)}{s_i}_{e_i}{op_l}{bases}"
        # Normalize base letters on SNVs to uppercase
        m_snv = re.match(
            r"^(c\.[\*-]?\d+(?:[+-]\d+)?)([ACGT])>([ACGT])$",
            collapsed,
            re.IGNORECASE,
        )
        if m_snv:
            return f"{m_snv.group(1)}{m_snv.group(2).upper()}>{m_snv.group(3).upper()}"
        m = re.match(
            r"^(c\.[\*-]?\d+(?:[+-]\d+)?(?:_[\*-]?\d+(?:[+-]\d+)?)?)(del|dup)([0-9]+|[ACGTacgt]+)$",
            collapsed,
            re.IGNORECASE,
        )
        if m:
            suffix = m.group(3)
            unambiguous = (
                "_" in m.group(1)  # explicit range fixes the extent
                or suffix.isdigit()  # bare base-count, redundant
                or (suffix.isalpha() and len(suffix) == 1)  # single deleted base
            )
            if unambiguous:
                variant = f"{m.group(1)}{m.group(2).lower()}"
            else:
                variant = f"{m.group(1)}{m.group(2).lower()}{suffix.upper()}"
        else:
            variant = collapsed

    return variant


def to_canonical_form(variant: str) -> Optional[str]:
    """
    Reduce a variant to a single canonical form for matching.

    The canonical form uses:
    - Single-letter amino acid codes
    - No p. prefix
    - 'X' for stop codons
    - 'fsX' for frameshifts (no terminal position)
    - 'Del' for deletions
    - 'Ins' for insertions

    This matches the gold-standard heterozygote database format.

    Examples:
        p.Ala561Val     -> A561V
        p.A561V         -> A561V
        Ala561Val       -> A561V
        A561V           -> A561V
        p.Ala121Leufs*12 -> A121fsX
        p.H302fsX339    -> H302fsX
        A282fs          -> A282fsX
        p.Glu807*       -> E807X
        p.C39*          -> C39X
        p.Cys108Tyr*    -> C108Y  (trailing * on missense is artifact)
        p.Gly628del     -> G628Del
        Y475del         -> Y475Del
    """
    if not variant or pd.isna(variant):
        return None

    v = str(variant).strip()
    v = normalize_unicode(v).rstrip(";").strip()
    # Strip bracketed cDNA/annotation suffixes on curated protein labels, e.g.
    # "Y171X[513 C>G]", "DELF340[DELCTT1017-1019]", "P400FS/62[INSC1201-1202]"
    # without touching HGVS repeat notation ("c.1910AGA[1]") or "c.[...]".
    if not v.lower().startswith("c."):
        v = re.sub(r"\[[^\]]+\]\s*$", "", v).strip()
    # Unwrap HGVS predicted-consequence parentheses: p.(Asn57_Gly91del) -> p.Asn57_Gly91del
    m_pred = re.fullmatch(r"p\.\((.+)\)", v, re.IGNORECASE)
    if m_pred:
        v = f"p.{m_pred.group(1)}"

    # Strip p. prefix
    if v.lower().startswith("p."):
        v = v[2:].strip()

    # --- Start-loss: Met1? / M1? -> M1? ---
    if re.fullmatch(r"(?:Met|M)1\?", v, re.IGNORECASE):
        return "M1?"

    # --- Stop-loss extension: *500Argext*12, Ter1160Lysext*? -> *500Rext*12 ---
    m = re.fullmatch(
        r"(?:\*|Ter|Stop)(\d+)([A-Z][a-z]{2}|[A-Za-z])?ext(?:\*|Ter|Stop)?(\d+|\?)",
        v,
        re.IGNORECASE,
    )
    if m:
        alt_raw = m.group(2) or ""
        alt = ""
        if alt_raw:
            alt = (
                alt_raw.upper()
                if len(alt_raw) == 1
                else (AA_3_TO_1.get(alt_raw.title()) or "")
            )
        return f"*{m.group(1)}{alt}ext*{m.group(3)}"

    # --- Synonymous '=': Gly189= / G189= -> G189G ---
    m = re.fullmatch(r"([A-Z][a-z]{2}|[A-Za-z])(\d+)=", v)
    if m:
        r_raw = m.group(1)
        ref = r_raw.upper() if len(r_raw) == 1 else AA_3_TO_1.get(r_raw.title())
        if ref and ref != "*":
            return f"{ref}{m.group(2)}{ref}"

    # --- Prefix-del / prefix-delta single residue: DEL F4853, DELF340, ΔE1784, delPhe1617 ---
    m = re.fullmatch(
        r"(?:del|Δ|∆|delta)\s*-?\s*([A-Z][a-z]{2}|[A-Za-z])(\d+)",
        v,
        re.IGNORECASE,
    )
    if m:
        r_raw = m.group(1)
        ref = r_raw.upper() if len(r_raw) == 1 else AA_3_TO_1.get(r_raw.title())
        if ref and ref != "*":
            return f"{ref}{m.group(2)}Del"

    # --- Numeric in-frame deletion with deleted residues: 73-73 DEL AAP -> P73Del, 340delF -> F340Del ---
    m = re.match(
        r"^(\d+)(?:[-_](\d+))?\s*del\s*([A-Z]+)$",
        v,
        re.IGNORECASE,
    )
    if m:
        position = m.group(2) or m.group(1)
        deleted = m.group(3).upper()
        # Exclude bare cDNA deletions (e.g. 1382delA / 453delC / 643delG) where
        # the residue is a single nucleotide base and no p. prefix was present.
        if (
            str(variant).strip().lower().startswith("p.")
            or len(deleted) > 1
            or deleted not in {"A", "C", "G", "T"}
        ):
            return f"{deleted[-1]}{position}Del"

    # --- Reversed-order insertion: INS EY 4657-4658 -> 4657_4658InsEY ---
    m = re.fullmatch(
        r"ins\s+([A-Z]+)\s+(\d+)\s*[-_]\s*(\d+)",
        v,
        re.IGNORECASE,
    )
    if m:
        return f"{m.group(2)}_{m.group(3)}Ins{m.group(1).upper()}"

    # --- Numeric in-frame insertion with inserted residues: 392INSW -> W392Ins, 1795insD -> D1795Ins ---
    m = re.match(r"^(\d+)\s*ins\s*([A-Z]+)$", v, re.IGNORECASE)
    if m:
        inserted = m.group(2).upper()
        if (
            str(variant).strip().lower().startswith("p.")
            or len(inserted) > 1
            or inserted not in {"A", "C", "G", "T"}
        ):
            return f"{inserted[0]}{m.group(1)}Ins"

    # --- Numeric in-frame duplication with residues: 391DUPS -> S391dup ---
    # Mirrors the position-first del/ins lanes above; some curators write the
    # position before the operation. Notation-only, gene-agnostic.
    m = re.match(r"^(\d+)(?:[-_]\d+)?\s*dup\s*([A-Z]+)$", v, re.IGNORECASE)
    if m:
        duplicated = m.group(2).upper()
        return f"{duplicated[0]}{m.group(1)}dup"

    # --- Delins (HGVS & slash legacy): Met801_Asn803delinsSer, 801_803DELMSN/INSS -> 801_803delinsS ---
    m = re.fullmatch(
        r"(?:([A-Z][a-z]{2}|[A-Za-z]))?(\d+)(?:[_-](?:([A-Z][a-z]{2}|[A-Za-z]))?(\d+))?"
        r"del(?:[A-Za-z]+)?/?ins([A-Za-z*]+)",
        v,
        re.IGNORECASE,
    )
    if m:
        p1, p2, ins_raw = m.group(2), m.group(4), m.group(5)
        ins_1 = ""
        if ins_raw in {"*", "X", "x"}:
            ins_1 = "X"
        elif re.fullmatch(r"(?:[A-Z][a-z]{2})+", ins_raw):
            parts = [
                AA_3_TO_1.get(t.title()) for t in re.findall(r"[A-Z][a-z]{2}", ins_raw)
            ]
            if all(parts):
                ins_1 = "".join("X" if p == "*" else p for p in parts)  # type: ignore[misc]
        else:
            ins_1 = ins_raw.upper()
        if ins_1:
            span = f"{p1}_{p2}" if p2 else p1
            return f"{span}delins{ins_1}"

    # --- Three-letter range duplication: Ile54_Pro56dup -> I54_P56dup ---
    m = re.match(
        r"^([A-Z][a-z]{2})(\d+)[_-]([A-Z][a-z]{2})(\d+)-?dup([A-Z]*)\d*$",
        v,
        re.IGNORECASE,
    )
    if m:
        ref1 = AA_3_TO_1.get(m.group(1).title())
        ref2 = AA_3_TO_1.get(m.group(3).title())
        if ref1 and ref2:
            return f"{ref1}{m.group(2)}_{ref2}{m.group(4)}dup"

    # --- Single-letter range duplication: I54_P56DUP -> I54_P56dup ---
    m = re.match(
        r"^([A-Z])(\d+)[_-]([A-Z])(\d+)-?dup([A-Z]*)\d*$",
        v,
        re.IGNORECASE,
    )
    if m:
        return f"{m.group(1).upper()}{m.group(2)}_{m.group(3).upper()}{m.group(4)}dup"

    # --- Three-letter range deletion: Gln1507_Pro1509del -> Q1507_P1509Del ---
    m = re.match(
        r"^([A-Z][a-z]{2})(\d+)[_-]([A-Z][a-z]{2})(\d+)-?del([A-Z]*)\d*$",
        v,
        re.IGNORECASE,
    )
    if m:
        ref1 = AA_3_TO_1.get(m.group(1).title())
        ref2 = AA_3_TO_1.get(m.group(3).title())
        if ref1 and ref2:
            return f"{ref1}{m.group(2)}_{ref2}{m.group(4)}Del{m.group(5).upper()}"

    # --- Single-letter range deletion: K1505_Q1507DEL, N57_G91DEL35 -> K1505_Q1507Del ---
    m = re.match(
        r"^([A-Z])(\d+)[_-]([A-Z])(\d+)-?del([A-Z]*)\d*$",
        v,
        re.IGNORECASE,
    )
    if m:
        return (
            f"{m.group(1).upper()}{m.group(2)}_"
            f"{m.group(3).upper()}{m.group(4)}Del{m.group(5).upper()}"
        )

    # --- Numeric protein insertion: 4944_4945INSH, 4657-4658 INS EY -> 4944_4945InsH ---
    m = re.match(r"^(\d+)[_-](\d+)\s*ins\s*([A-Z][A-Za-z]*)$", v, re.IGNORECASE)
    if m:
        inserted = m.group(3)
        if len(inserted) == 3 and inserted.title() in AA_3_TO_1:
            inserted = AA_3_TO_1[inserted.title()]
        else:
            inserted = inserted.upper()
        return f"{m.group(1)}_{m.group(2)}Ins{inserted}"

    # --- Partial numeric-residue range insertion: 1570_F1571insI -> 1570_1571InsI ---
    m = re.fullmatch(r"(\d+)[_-]([A-Za-z]{1,3})(\d+)ins([A-Za-z]+)", v, re.IGNORECASE)
    if m:
        ins_raw = m.group(4)
        ins_1 = (
            AA_3_TO_1[ins_raw.title()]
            if len(ins_raw) == 3 and ins_raw.title() in AA_3_TO_1
            else ins_raw.upper()
        )
        return f"{m.group(1)}_{m.group(3)}Ins{ins_1}"

    # --- Residue-anchored range insertion: Y1795_E1796insD,
    #     Tyr1795_Glu1796insAsp -> Y1795_E1796InsD. HGVS writes the flanking
    #     residues; single- and three-letter forms must canonicalize alike so a
    #     cDNA/BIC gold row and a protein extraction match. Notation-only.
    m = re.match(
        r"^([A-Za-z]{1,3})(\d+)[_-]([A-Za-z]{1,3})(\d+)ins([A-Za-z]+)$",
        v,
        re.IGNORECASE,
    )
    if m:

        def _residue_to_single(tok: str) -> Optional[str]:
            tok = tok.strip()
            if len(tok) == 1:
                return tok.upper()
            if len(tok) == 3 and tok.title() in AA_3_TO_1:
                return AA_3_TO_1[tok.title()]
            if len(tok) % 3 == 0:
                out = ""
                for i in range(0, len(tok), 3):
                    part = tok[i : i + 3].title()
                    if part not in AA_3_TO_1:
                        return None
                    out += AA_3_TO_1[part]
                return out
            return None

        ref1 = _residue_to_single(m.group(1))
        ref2 = _residue_to_single(m.group(3))
        inserted = _residue_to_single(m.group(5))
        if ref1 and ref2 and inserted:
            return f"{ref1}{m.group(2)}_{ref2}{m.group(4)}Ins{inserted}"

    # --- Three-letter stop MUST run before 3-letter missense (AA_3_TO_1['Ter']=='*') ---
    m = re.match(r"^([A-Z][a-z]{2})(\d+)(?:Ter|\*|Stop)$", v, re.IGNORECASE)
    if m:
        ref = AA_3_TO_1.get(m.group(1).title())
        if ref and ref != "*":
            return f"{ref}{m.group(2)}X"

    # --- Three-letter missense with trailing *: Ala429Pro* -> A429P ---
    m = re.match(r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\*$", v)
    if m:
        ref = AA_3_TO_1.get(m.group(1))
        alt = AA_3_TO_1.get(m.group(3))
        if ref and alt:
            return f"{ref}{m.group(2)}{'X' if alt == '*' else alt}"

    # --- Three-letter missense: Ala561Val -> A561V ---
    m = re.match(r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$", v)
    if m:
        ref = AA_3_TO_1.get(m.group(1))
        alt = AA_3_TO_1.get(m.group(3))
        if ref and alt:
            return f"{ref}{m.group(2)}{'X' if alt == '*' else alt}"

    # --- Three-letter frameshift: Ala121Leufs*12, Pro926AlafsTer14 -> A121fsX ---
    m = re.match(
        r"^([A-Z][a-z]{2})(\d+)(?:[A-Z][a-z]{2})?\s*"
        r"fs(?:Ter\d*|Stop\d*|[/+][\*X]?\d+[X\*]?|[\*X]?\d*[X\*]?)$",
        v,
        re.IGNORECASE,
    )
    if m:
        ref = AA_3_TO_1.get(m.group(1).title())
        if ref and ref != "*":
            return f"{ref}{m.group(2)}fsX"

    # --- Single-letter frameshift: A282fs, V131fs/185, P400FS/62X, L163FS/X236, S333CFS/129X ---
    m = re.match(
        r"^([A-Z])(\d+)[A-Z]?\s*fs(?:Ter\d*|Stop\d*|[/+][\*X]?\d+[X\*]?|[\*X]?\d*[X\*]?)?$",
        v,
        re.IGNORECASE,
    )
    if m:
        return f"{m.group(1).upper()}{m.group(2)}fsX"

    # --- Malformed frameshift: Pro926AlaX14 -> P926fsX ---
    m = re.match(r"^([A-Z][a-z]{2})(\d+)[A-Z][a-z]{2}X\d+$", v)
    if m:
        ref = AA_3_TO_1.get(m.group(1))
        if ref:
            return f"{ref}{m.group(2)}fsX"

    # --- Single-letter stop: E807*, C39*, R864Stop -> E807X ---
    m = re.match(r"^([A-Z])(\d+)(?:\*|Stop|Ter)$", v, re.IGNORECASE)
    if m:
        return f"{m.group(1).upper()}{m.group(2)}X"

    # --- Three-letter del (tolerating space): Gly628del -> G628Del ---
    m = re.match(r"^([A-Z][a-z]{2})(\d+)\s*(del)$", v, re.IGNORECASE)
    if m:
        ref = AA_3_TO_1.get(m.group(1).title())
        if ref:
            return f"{ref}{m.group(2)}Del"

    # --- Single-letter del (tolerating space: N4736 DEL): A671del -> A671Del ---
    m = re.match(r"^([A-Z])(\d+)\s*(del)$", v, re.IGNORECASE)
    if m:
        return f"{m.group(1).upper()}{m.group(2)}Del"

    # --- Three-letter dup: Ile82dup -> I82dup ---
    m = re.match(r"^([A-Z][a-z]{2})(\d+)\s*(dup)$", v, re.IGNORECASE)
    if m:
        ref = AA_3_TO_1.get(m.group(1).title())
        if ref:
            return f"{ref}{m.group(2)}dup"

    # --- Single-letter dup: I82dup -> I82dup ---
    m = re.match(r"^([A-Z])(\d+)\s*(dup)$", v, re.IGNORECASE)
    if m:
        return f"{m.group(1).upper()}{m.group(2)}dup"

    # --- Three-letter ins: Gly189ins -> G189Ins ---
    m = re.match(r"^([A-Z][a-z]{2})(\d+)\s*(ins)$", v, re.IGNORECASE)
    if m:
        ref = AA_3_TO_1.get(m.group(1).title())
        if ref:
            return f"{ref}{m.group(2)}Ins"

    # --- Single-letter ins: G189ins -> G189Ins ---
    m = re.match(r"^([A-Z])(\d+)\s*(ins)$", v, re.IGNORECASE)
    if m:
        return f"{m.group(1).upper()}{m.group(2)}Ins"

    # --- Single-letter stop with X (already canonical) ---
    m = re.match(r"^([A-Z])(\d+)X$", v)
    if m:
        return v

    # --- Single-letter missense: A561V (already canonical) ---
    m = re.match(r"^[A-Z]\d+[A-Z]$", v)
    if m:
        return v

    # --- Splice protein labels: A715sp, L799splice, Q530SPL, A344/SP, SP/A344A, A344A/SPLICE ---
    m = re.fullmatch(
        r"(?:(?:sp|spl|splice)/([A-Z])(\d+)\1?|([A-Z])(\d+)\3?/?(?:splice|spl|sp))",
        v,
        re.IGNORECASE,
    )
    if m:
        ref = (m.group(1) or m.group(3) or "").upper()
        pos = m.group(2) or m.group(4)
        return f"{ref}{pos}sp"

    # --- Three-letter splice: Ala715sp, Gln530splice -> A715sp ---
    m = re.fullmatch(r"([A-Z][a-z]{2})(\d+)(?:splice|spl|sp)", v, re.IGNORECASE)
    if m:
        ref = AA_3_TO_1.get(m.group(1).title())
        if ref:
            return f"{ref}{m.group(2)}sp"

    # --- IVS notation: pass through normalized (gene-agnostic IVS<->IVS matching) ---
    if re.match(r"^IVS\s*\d+", v, re.IGNORECASE):
        compact_ivs = re.sub(r"\s+", "", v)
        compact_ivs = compact_ivs.replace("->", ">").replace("→", ">")
        m = re.match(
            r"^IVS(\d+)(as|ds)?([+\-])?(\d+)([ACGT])(?:>|/)([ACGT])$",
            compact_ivs,
            re.IGNORECASE,
        )
        if m:
            n, site, sign, off, r_b, a_b = m.groups()
            sign = sign or ("-" if (site or "").lower() == "as" else "+")
            return f"IVS{n}{sign}{off}{r_b.upper()}>{a_b.upper()}"
        m = re.match(
            r"^IVS(\d+)(as|ds)?([+\-])?(\d+)(del|dup|ins)([ACGT0-9]*)$",
            compact_ivs,
            re.IGNORECASE,
        )
        if m:
            n, site, sign, off, op, seq = m.groups()
            sign = sign or ("-" if (site or "").lower() == "as" else "+")
            return f"IVS{n}{sign}{off}{op.lower()}{seq.upper()}"
        return compact_ivs.upper()

    # --- Base-first intronic splice SNV: T1945+6C -> c.1945+6T>C ---
    m = re.fullmatch(r"([ACGT])(\d+[+-]\d+)([ACGT])", v, re.IGNORECASE)
    if m:
        return f"c.{m.group(2)}{m.group(1).upper()}>{m.group(3).upper()}"

    # --- Bare spaced intronic SNV: 14298+2 T>C -> c.14298+2T>C ---
    m = re.fullmatch(
        r"(\d+[+-]\d+)\s*([ACGT])\s*(?:>|->|→)\s*([ACGT])", v, re.IGNORECASE
    )
    if m:
        return f"c.{m.group(1)}{m.group(2).upper()}>{m.group(3).upper()}"

    # --- Bare numeric dup: 14361DUP -> c.14361dup ---
    m = re.fullmatch(r"(\d{3,6})\s*dup([ACGT]*)", v, re.IGNORECASE)
    if m:
        return f"c.{m.group(1)}dup"

    # --- cDNA delins: c.123_456delAGinsT -> c.123_456delinsT (collapse deleted bases) ---
    m = re.match(
        r"^c\.(\d+(?:[+-]\d+)?)(?:_(?:c\.)?(\d+(?:[+-]\d+)?))?del(?:[ACGT]*|\d+)ins([ACGT]+)$",
        re.sub(r"\s+", "", v),
        re.IGNORECASE,
    )
    if m:
        pos = m.group(1) if not m.group(2) else f"{m.group(1)}_{m.group(2)}"
        return f"c.{pos}delins{m.group(3).upper()}"

    # --- Structural keys: del:exon3-5, dup:exon2, EXON 3 DELETION, EX6-14DEL, whole-gene ---
    from utils.structural_alleles import parse_exon_event, parse_whole_gene_event

    exon_ev = parse_exon_event(v)
    if exon_ev:
        op, first, last = exon_ev
        return f"{op}:exon{first}-{last}" if first != last else f"{op}:exon{first}"
    wg_ev = parse_whole_gene_event(v)
    if wg_ev:
        return wg_ev

    # Could not canonicalize
    return None


def convert_aa_3_to_1(variant: str) -> Optional[str]:
    """
    Convert 3-letter amino acid codes to 1-letter in a variant string.

    e.g., p.Arg123His -> p.R123H
    Also handles: p.Arg123del, p.Arg123fs, p.Arg123*, p.Arg123_Lys130del
    """
    if not variant or not variant.lower().startswith("p."):
        return None

    result = variant[:2]  # Keep "p."
    remaining = variant[2:]

    # Pattern 1: Handle range deletions like p.Arg123_Lys130del before the
    # generic single-position pattern can consume only p.Arg123.
    range_pattern = r"([A-Z][a-z]{2})(\d+)_([A-Z][a-z]{2})(\d+)(.*)"
    range_match = re.match(range_pattern, remaining)
    if range_match:
        aa1, pos1, aa2, pos2, rest = range_match.groups()
        aa1_short = AA_3_TO_1.get(aa1, aa1)
        aa2_short = AA_3_TO_1.get(aa2, aa2)
        return f"p.{aa1_short}{pos1}_{aa2_short}{pos2}{rest}"

    # Pattern 2: 3-letter AA, position, 3-letter AA (with optional fs, del, etc.)
    pattern = r"([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})?(.*)$"
    match = re.match(pattern, remaining)

    if match:
        aa1, pos, aa2, rest = match.groups()
        aa1_short = AA_3_TO_1.get(aa1, aa1)
        aa2_short = AA_3_TO_1.get(aa2, aa2) if aa2 else ""
        result = f"p.{aa1_short}{pos}{aa2_short}{rest or ''}"
        return result

    return None


def convert_aa_1_to_3(variant: str) -> Optional[str]:
    """
    Convert 1-letter amino acid codes to 3-letter in a variant string.

    e.g., p.R123H -> p.Arg123His
    Also handles: R123H (without p. prefix), R123del, R123fs, R123*
    """
    # Handle variants without p. prefix
    if (
        variant
        and not variant.lower().startswith("p.")
        and not variant.lower().startswith("c.")
    ):
        # Check if it looks like a protein variant (letter + number + letter/suffix)
        if re.match(r"^[A-Z]\d+[A-Z*]", variant, re.IGNORECASE):
            variant = f"p.{variant}"

    if not variant or not variant.lower().startswith("p."):
        return None

    # Pattern 1: Handle range deletions like p.R123_K130del before the generic
    # single-position pattern can consume only p.R123.
    range_pattern = r"^p\.([A-Z\*])(\d+)_([A-Z\*])(\d+)(.*)$"
    range_match = re.match(range_pattern, variant)
    if range_match:
        aa1, pos1, aa2, pos2, rest = range_match.groups()
        aa1_long = AA_1_TO_3.get(aa1, aa1)
        aa2_long = AA_1_TO_3.get(aa2, aa2)
        return f"p.{aa1_long}{pos1}_{aa2_long}{pos2}{rest}"

    # Pattern 2: single letter AA, position, single letter AA (with optional suffix)
    pattern = r"^p\.([A-Z\*])(\d+)([A-Z\*])?(.*)$"
    match = re.match(pattern, variant)

    if match:
        aa1, pos, aa2, rest = match.groups()
        aa1_long = AA_1_TO_3.get(aa1, aa1)
        aa2_long = AA_1_TO_3.get(aa2, aa2) if aa2 else ""
        result = f"p.{aa1_long}{pos}{aa2_long}{rest or ''}"
        return result

    return None


def add_p_prefix(variant: str) -> Optional[str]:
    """
    Add p. prefix to a variant that looks like a protein change but lacks the prefix.

    e.g., A123V -> p.A123V, Ala123Val -> p.Ala123Val
    """
    if not variant:
        return None
    if variant.lower().startswith("p.") or variant.lower().startswith("c."):
        return None  # Already has prefix

    # Check if it looks like a protein variant:
    # - Single letter + number + single letter (A123V)
    # - Three letter + number + three letter (Ala123Val)
    # - Single/three letter + number + fs* (A123fs*)
    # - Single/three letter + number + * (A123*)
    aa = r"(?:[A-Z][a-z]{2}|[A-Z])"
    protein_pattern = (
        rf"^(?:{aa}\d+(?:_{aa}\d+)?"
        rf"(?:{aa}|fs\*?\d*|\*\d*|del\d*|dup|ins{aa}*)"
        rf"|\d+_\d+ins{aa}+)$"
    )
    if re.match(protein_pattern, variant, re.IGNORECASE):
        return f"p.{variant}"

    return None


def remove_p_prefix(variant: str) -> Optional[str]:
    """
    Remove p. prefix from a protein variant.

    e.g., p.A123V -> A123V
    """
    if variant and variant.lower().startswith("p."):
        return variant[2:]
    return None


def get_variant_forms(variant: str, gene: Optional[str] = None) -> Set[str]:
    """
    Get all equivalent forms of a variant for matching.

    Returns set of normalized variant strings including:
    - Original normalized
    - Canonical form (single-letter, no prefix, gold-standard format)
    - 3-letter to 1-letter conversion
    - 1-letter to 3-letter conversion
    - With and without p. prefix
    - Structural aliases from the gene's exon map / reference protein
    """
    forms = set()

    normalized = normalize_variant(variant)
    if normalized:
        forms.add(normalized)

    if gene:
        from utils.structural_alleles import expand_structural_keys

        for s_key in expand_structural_keys(str(variant), gene):
            forms.add(s_key)
            s_canon = to_canonical_form(s_key)
            if s_canon:
                forms.add(s_canon)
            s_norm = normalize_variant(s_key)
            if s_norm:
                forms.add(s_norm)

    # Add canonical form (the most important for matching)
    canonical = to_canonical_form(variant)
    if canonical:
        forms.add(canonical)
        # Also add p.-prefixed canonical
        forms.add(f"p.{canonical}")
        if gene:
            from utils.structural_alleles import expand_structural_keys

            for s_key in expand_structural_keys(canonical, gene):
                forms.add(s_key)
                s_c = to_canonical_form(s_key)
                if s_c:
                    forms.add(s_c)

    # Shared position+residue key for protein insertions so 1795insD, P.1795INSD,
    # 1795_1796insD, and p.Tyr1795_Glu1796insAsp (or 1570insI and P.1570_F1571INSI)
    # converge cleanly without colliding across positions or inserted residues.
    for probe in (canonical or "", str(variant or "")):
        if not probe:
            continue
        m_ins_r = re.fullmatch(
            r"(?:p\.)?[A-Z]?(\d+)(?:_[A-Z]?(\d+))?Ins([A-Z]+)",
            probe.strip(),
            re.IGNORECASE,
        )
        if m_ins_r:
            forms.add(f"ins:{m_ins_r.group(1)}:{m_ins_r.group(3).upper()}")
        m_ins_s = re.fullmatch(
            r"([A-Z])(\d+)Ins",
            probe.strip(),
            re.IGNORECASE,
        )
        if m_ins_s:
            # e.g. D1795Ins (from 1795insD) -> ins:1795:D
            forms.add(f"ins:{m_ins_s.group(2)}:{m_ins_s.group(1).upper()}")
        # Single-position cDNA insertion equivalence: c.1570insG <-> c.1570_1571insG
        m_cins = re.fullmatch(
            r"c\.(\d+)(?:_(\d+))?ins([ACGT]+)",
            re.sub(r"\s+", "", probe),
            re.IGNORECASE,
        )
        if m_cins:
            pos1 = int(m_cins.group(1))
            pos2 = int(m_cins.group(2)) if m_cins.group(2) else None
            seq = m_cins.group(3).upper()
            if pos2 is None:
                forms.add(f"c.{pos1}_{pos1 + 1}ins{seq}")
            elif pos2 == pos1 + 1:
                forms.add(f"c.{pos1}ins{seq}")
        # Codon-only stops (593stop, 951X) resolved against target RefSeq protein
        if gene:
            m_cstop = re.fullmatch(
                r"(?:p\.)?(\d+)(?:stop|\*|X)", probe.strip(), re.IGNORECASE
            )
            if m_cstop:
                from pipeline.reference_validation import load_reference_protein

                seq = load_reference_protein(gene)
                pos_i = int(m_cstop.group(1))
                if seq and 1 <= pos_i <= len(seq):
                    forms.add(f"{seq[pos_i - 1]}{pos_i}X")
            # SCN5A Q1077 splice-isoform bridge (-1 aa for pos > 1077; -3 nt for cDNA > 3231)
            if gene.upper() == "SCN5A":
                m_q1077 = re.fullmatch(
                    r"([A-Z])(\d+)(X|fsX|Del|dup|[A-Z])", probe.strip()
                )
                if m_q1077:
                    pos_i = int(m_q1077.group(2))
                    if 1078 <= pos_i <= 2016:
                        forms.add(
                            f"q1077:{m_q1077.group(1)}{pos_i - 1}{m_q1077.group(3)}"
                        )
                    if 1077 <= pos_i <= 2015:
                        forms.add(f"q1077:{m_q1077.group(1)}{pos_i}{m_q1077.group(3)}")

    # Try amino acid conversions on normalized form
    converted_1 = convert_aa_3_to_1(normalized)
    if converted_1:
        forms.add(normalize_variant(converted_1))

    converted_3 = convert_aa_1_to_3(normalized)
    if converted_3:
        forms.add(normalize_variant(converted_3))

    # Try adding p. prefix if missing
    with_prefix = add_p_prefix(normalized)
    if with_prefix:
        forms.add(normalize_variant(with_prefix))
        # Also convert this form
        converted_1_p = convert_aa_3_to_1(with_prefix)
        if converted_1_p:
            forms.add(normalize_variant(converted_1_p))
        converted_3_p = convert_aa_1_to_3(with_prefix)
        if converted_3_p:
            forms.add(normalize_variant(converted_3_p))

    # Try removing p. prefix
    without_prefix = remove_p_prefix(normalized)
    if without_prefix:
        forms.add(normalize_variant(without_prefix))
        # Also convert this form
        converted_1_np = convert_aa_3_to_1(f"p.{without_prefix}")
        if converted_1_np:
            # Add both with and without prefix
            forms.add(normalize_variant(converted_1_np))
            forms.add(
                normalize_variant(converted_1_np[2:])
                if converted_1_np.startswith("p.")
                else converted_1_np
            )
        converted_3_np = convert_aa_1_to_3(f"p.{without_prefix}")
        if converted_3_np:
            forms.add(normalize_variant(converted_3_np))
            forms.add(
                normalize_variant(converted_3_np[2:])
                if converted_3_np.startswith("p.")
                else converted_3_np
            )

    return forms


# =============================================================================
# FUZZY MATCHING
# =============================================================================


def compute_similarity(s1: str, s2: str) -> float:
    """
    Compute similarity ratio between two strings.

    Uses rapidfuzz if available, otherwise difflib.
    Returns value between 0 and 1.
    """
    if not s1 or not s2:
        return 0.0

    if RAPIDFUZZ_AVAILABLE:
        return rapidfuzz_fuzz.ratio(s1, s2) / 100.0
    else:
        return difflib.SequenceMatcher(None, s1, s2).ratio()


def _positional_digits(variant: str) -> Tuple[int, ...]:
    """
    Extract every run of digits from a variant string, as a tuple of ints.

    Two variants whose digit tuples differ refer to different positions
    (G572S = (572,) vs G628S = (628,)) and must never be fuzzy-matched.
    Returns an empty tuple for variants with no extractable digits.
    """
    return tuple(int(d) for d in re.findall(r"\d+", str(variant or "")))


def _positions_compatible(a: str, b: str) -> bool:
    """
    True if the position-digit tuples of ``a`` and ``b`` overlap as subsets.

    Used as a guard on fuzzy matches:

    - Same-position variants: G572S = (572,), G572R = (572,) → compatible.
    - Different-position variants: G572S = (572,), G628S = (628,) →
      incompatible. (Levenshtein happily calls these 81.8% similar
      because position digits carry no semantic weight to the distance
      metric.)
    - Frameshift with offset: p.Pro926AlafsTer14 = (926, 14) vs P926fsX
      = (926,). The smaller set is a subset of the larger, so the guard
      allows the match. This is the cross-notation case the bridge needs.
    - Either side with no digits (IVS splice notation): return True and
      defer to similarity scoring.
    """
    da, db = _positional_digits(a), _positional_digits(b)
    if not da or not db:
        return True
    # cDNA coordinates carry intronic offsets and ranges where subset matching
    # is unsafe: c.1890+5G>A and c.1890G>A share 1890 but are different
    # variants. Cross-notation indel recovery is handled by the explicit
    # cDNA/protein bridge instead of fuzzy matching.
    a_is_cdna = str(a or "").strip().lower().startswith("c.")
    b_is_cdna = str(b or "").strip().lower().startswith("c.")
    if a_is_cdna or b_is_cdna:
        return da == db
    sa, sb = set(da), set(db)
    if len(sa) <= len(sb):
        return sa.issubset(sb)
    return sb.issubset(sa)


_CDNA_DELETION_RE = re.compile(r"^C?\.?(\d+)(?:_(\d+))?DEL([ACGT]{2,})$")


def _cdna_deletion_span(value: str) -> Optional[Tuple[int, Optional[int], str]]:
    """Parse a multi-base cDNA deletion into ``(start, end, sequence)``.

    ``c.692_693delCA`` -> ``(692, 693, "CA")``; the legacy single-coordinate
    spelling ``c.693delCA`` -> ``(693, None, "CA")``. Single-base deletions are
    excluded because ``c.123delA`` is already unambiguous.
    """
    compact = re.sub(r"\s+", "", str(value or "").upper())
    match = _CDNA_DELETION_RE.fullmatch(compact)
    if not match:
        return None
    start, end, sequence = match.groups()
    return int(start), int(end) if end else None, sequence


def _deletion_endpoint_match(left: str, right: str) -> bool:
    """True when a one-coordinate deletion names an endpoint of the same span.

    Papers write the same two-base event as ``c.693delCA`` or
    ``c.692_693delCA``; curated gold only ever uses the span form. Requiring
    identical deleted bases and the lone coordinate to *be* one of the span
    endpoints avoids inventing a position -- it never bridges two open
    spellings and never guesses which end was written. Span width is not
    required to equal the sequence length because gold itself carries
    ``c.4066_4068delTT`` and ``c.5355_5354delCT``.
    """
    first, second = _cdna_deletion_span(left), _cdna_deletion_span(right)
    if not first or not second:
        return False
    left_start, left_end, left_seq = first
    right_start, right_end, right_seq = second
    if left_seq != right_seq:
        return False
    if (left_end is None) == (right_end is None):
        return False
    if left_end is None:
        return left_start in (right_start, right_end)
    return right_start in (left_start, left_end)


def find_best_match(
    query_variant: str,
    candidates: List[str],
    threshold: float = 0.85,
    consumed: Optional[Set[str]] = None,
    gene: Optional[str] = None,
) -> Tuple[Optional[str], float, str]:
    """
    Find the best matching variant from candidates.

    Args:
        query_variant: Variant to match.
        candidates: List of candidate variants (raw strings).
        threshold: Minimum similarity threshold for fuzzy matches.
        consumed: Optional set of candidate raw strings already claimed by
            an earlier query in this PMID — those are skipped to enforce
            1-to-1 assignment (prevents one sqlite variant matching
            multiple gold rows).

    Returns:
        Tuple of (best_match, score, match_type).
    """
    consumed = consumed or set()
    query_forms = get_variant_forms(query_variant, gene)

    # First try exact match on any form.
    for candidate in candidates:
        if candidate in consumed:
            continue
        candidate_forms = get_variant_forms(candidate, gene)
        if query_forms & candidate_forms:
            return (candidate, 1.0, "exact")

    # Deletion-span bridge: one spelling names a single coordinate, the other
    # the full span (c.693delCA vs c.692_693delCA). Refuse when more than one
    # unconsumed candidate qualifies -- an ambiguous endpoint must not be
    # bound arbitrarily.
    span_hits = [
        candidate
        for candidate in candidates
        if candidate not in consumed
        and _deletion_endpoint_match(query_variant, candidate)
    ]
    if len(span_hits) == 1:
        return (span_hits[0], 1.0, "deletion_span")

    # Fuzzy matching with a positional-digit guard. Only consider candidates
    # whose position digits overlap with the query — this prevents
    # Levenshtein from declaring G572S ≈ G628S as 81.8% similar.
    best_match = None
    best_score = 0.0

    for candidate in candidates:
        if candidate in consumed:
            continue
        if not _positions_compatible(query_variant, candidate):
            continue

        cand_forms = get_variant_forms(candidate, gene)
        for q_form in query_forms:
            for c_form in cand_forms:
                if not _positions_compatible(q_form, c_form):
                    continue
                score = compute_similarity(q_form, c_form)
                if score > best_score:
                    best_score = score
                    best_match = candidate

    if best_score >= threshold:
        return (best_match, best_score, "fuzzy")

    return (None, best_score, "none")


def _cdna_indel_protein_positions(cdna: str) -> Optional[Tuple[int, int]]:
    """
    From a cDNA indel notation, compute the (start, end) protein-aa positions
    in 1-based amino-acid coordinates via standard codon math (aa = (nt-1)//3 + 1).

    Examples:
        c.842dupG          → (281, 281)
        c.1631_1632delAG   → (544, 544)
        c.221_242del       → (74, 81)
        c.547_553delGGCGG  → (183, 185)

    Returns None for non-indel cDNA notations (e.g. ``c.1558-1G>C`` splice
    sites) where there's no clean protein-position equivalent, and for indels
    whose coordinates carry an intronic offset (e.g. ``c.5256_5278-2757del``, a
    multi-kb structural deletion into an intron): the ``±N`` offset makes the
    naive codon math meaningless and would otherwise fabricate a narrow protein
    range that false-bridges to an unrelated coding variant at that codon.
    """
    if not cdna or not isinstance(cdna, str):
        return None
    m = re.match(
        r"^c\.(\d+)([+\-]\d+)?(?:_(\d+)([+\-]\d+)?)?\s*(del|dup|ins)",
        cdna.strip(),
        re.IGNORECASE,
    )
    if not m:
        return None
    # Intronic-offset coordinates (start or end) => intron-spanning / structural
    # event; codon math is invalid, so do not offer a protein-position bridge.
    if m.group(2) or m.group(4):
        return None
    start = int(m.group(1))
    end = int(m.group(3)) if m.group(3) else start
    aa_start = (start - 1) // 3 + 1
    aa_end = (end - 1) // 3 + 1
    return (aa_start, aa_end)


def _protein_indel_position(variant: str) -> Optional[Tuple[str, int, str]]:
    """
    From a protein-level indel/frameshift/stop canonical form, return
    ``(ref_aa, position, op)`` where ``op`` is one of: ``"fs"``, ``"del"``,
    ``"ins"``, ``"X"``.

    Examples:
        R281fsX  → ('R', 281, 'fs')
        T74fsX   → ('T', 74, 'fs')
        V215X    → ('V', 215, 'X')
        G628Del  → ('G', 628, 'del')

    Returns None when the variant isn't a recognisable protein-level
    indel/stop form.
    """
    if not variant:
        return None
    m = re.match(
        r"^([A-Z])(\d+)(?:_[A-Z]\d+)?(fsX\d*|fs|Del|Ins|X)$",
        str(variant).strip(),
    )
    if not m:
        return None
    aa, pos, op_raw = m.group(1), int(m.group(2)), m.group(3)
    op = op_raw.lower()
    if op.startswith("fs"):
        op = "fs"
    elif op == "del":
        op = "del"
    elif op == "ins":
        op = "ins"
    elif op == "x":
        op = "X"
    return (aa, pos, op)


# =============================================================================
# COMPARISON LOGIC
# =============================================================================


@dataclass
class ComparisonRow:
    """Single row of comparison results."""

    pmid: str
    excel_variant_raw: str
    excel_variant_norm: str
    sqlite_variant_raw: Optional[str]
    sqlite_variant_norm: Optional[str]
    match_type: str  # 'exact', 'fuzzy', 'none'
    match_score: Optional[float]

    excel_carriers_total: Optional[int]
    sqlite_carriers_total: Optional[int]
    carriers_diff: Optional[int]

    excel_affected: Optional[int]
    sqlite_affected: Optional[int]
    affected_diff: Optional[int]

    excel_unaffected: Optional[int]
    sqlite_unaffected: Optional[int]
    unaffected_diff: Optional[int]

    phenotype: str = "ALL"

    missing_in_sqlite: bool = False
    missing_in_excel: bool = False
    count_mismatch: bool = False
    sqlite_source_layer: Optional[str] = None


def safe_int(value: Any) -> Optional[int]:
    """Safely convert a value to int, returning None for invalid values."""
    if value is None or pd.isna(value):
        return None
    try:
        return int(float(value))
    except (ValueError, TypeError):
        return None


def compute_diff(a: Optional[int], b: Optional[int]) -> Optional[int]:
    """Compute difference between two optional integers."""
    if a is None or b is None:
        return None
    return a - b


def load_excel_data(
    excel_path: Path,
    sheet_name: Optional[str],
    column_mapping: Optional[Dict[str, str]],
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """
    Load and parse curated gold-standard data.

    Returns:
        Tuple of (DataFrame, detected_columns)
    """
    logger.info(f"Loading gold-standard file: {excel_path}")

    suffix = excel_path.suffix.lower()

    try:
        if suffix == ".csv":
            df = pd.read_csv(excel_path)
        else:
            # Select engine based on file suffix so legacy .xls files are supported
            engine = "xlrd" if suffix == ".xls" else "openpyxl"
            # If sheet_name is None, default to first sheet (index 0)
            read_sheet = sheet_name if sheet_name is not None else 0
            df = pd.read_excel(excel_path, sheet_name=read_sheet, engine=engine)
            # Handle case where read_excel returns a dict (when sheet_name is a list or None with multiple sheets)
            if isinstance(df, dict):
                # Get the first sheet
                first_sheet = list(df.keys())[0]
                logger.info(f"Multiple sheets found, using first sheet: {first_sheet}")
                df = df[first_sheet]
    except ImportError as exc:
        if suffix == ".xls":
            raise ImportError(
                "Reading .xls files requires the optional dependency xlrd. "
                "Install it (e.g., `pip install xlrd`) or convert the file to "
                ".xlsx/.csv before retrying."
            ) from exc
        raise
    logger.info(f"Loaded {len(df)} rows from gold-standard file")
    logger.info(f"Columns: {list(df.columns)}")

    detected = detect_columns(df, column_mapping)

    # Validate required columns
    if detected["pmid"] is None:
        raise ValueError(
            f"Cannot find PMID column. Available columns: {list(df.columns)}\n"
            "Use --mapping to specify column mappings."
        )

    if detected["variant"] is None:
        raise ValueError(
            f"Cannot find variant column. Available columns: {list(df.columns)}\n"
            "Use --mapping to specify column mappings."
        )

    return df, detected


def aggregate_excel_data(
    df: pd.DataFrame, detected: Dict[str, Any]
) -> Dict[Tuple[str, str], Dict[str, Any]]:
    """
    Aggregate Excel data by (pmid, variant) key.

    Returns:
        Dict mapping (pmid, variant_norm) -> aggregated data
    """
    pmid_col = detected["pmid"]
    variant_col = detected["variant"]
    carriers_col = detected.get("carriers_total")
    affected_col = detected.get("affected_count")
    unaffected_col = detected.get("unaffected_count")
    phenotype_col = detected.get("phenotype")
    affected_phenotype_cols = detected.get("affected_phenotype_columns", [])

    aggregated = {}

    for _, row in df.iterrows():
        if gold_row_excluded(row):
            continue
        adjudication_status = gold_v2_status(row)

        pmid = normalize_pmid(row[pmid_col])
        variant_raw = str(row[variant_col]) if pd.notna(row[variant_col]) else ""
        variant_norm = normalize_variant(variant_raw)
        # Use canonical form as primary key for better cross-notation matching
        # e.g., "p.Ala561Val" and "A561V" both canonicalize to "A561V"
        canonical = to_canonical_form(variant_raw)
        variant_key = canonical if canonical else variant_norm

        if not pmid or not variant_key:
            continue

        key = (pmid, variant_key)

        if key not in aggregated:
            aggregated[key] = {
                "pmid": pmid,
                "variant_raw": variant_raw,
                "variant_norm": variant_key,
                "carriers_total": 0,
                "affected_count": 0,
                "unaffected_count": 0,
                "carriers_total_present": False,
                "affected_count_present": False,
                "unaffected_count_present": False,
                "phenotypes": set(),
            }

        # A populated v2 status makes all three v2 count fields authoritative.
        # Blank v2 cells are explicit nulls and must not fall back to legacy
        # values. Rows without a status retain the legacy loading behavior.
        if adjudication_status:
            for target, source in (
                ("carriers_total", "gold_v2_carriers"),
                ("affected_count", "gold_v2_affected"),
                ("unaffected_count", "gold_v2_unaffected"),
            ):
                if pd.notna(row.get(source)):
                    value = safe_int(row[source])
                    if value is not None:
                        aggregated[key][target] += value
                        aggregated[key][f"{target}_present"] = True
        else:
            # Aggregate counts
            if carriers_col and pd.notna(row.get(carriers_col)):
                value = safe_int(row[carriers_col])
                if value is not None:
                    aggregated[key]["carriers_total"] += value
                    aggregated[key]["carriers_total_present"] = True

            # Sum affected from multiple phenotype columns if available
            if affected_phenotype_cols:
                row_affected = 0
                for pheno_col in affected_phenotype_cols:
                    if pd.notna(row.get(pheno_col)):
                        value = safe_int(row[pheno_col])
                        if value is not None:
                            row_affected += value
                            aggregated[key]["affected_count_present"] = True
                aggregated[key]["affected_count"] += row_affected
            elif affected_col and pd.notna(row.get(affected_col)):
                # Fallback to single affected column
                value = safe_int(row[affected_col])
                if value is not None:
                    aggregated[key]["affected_count"] += value
                    aggregated[key]["affected_count_present"] = True

            if unaffected_col and pd.notna(row.get(unaffected_col)):
                value = safe_int(row[unaffected_col])
                if value is not None:
                    aggregated[key]["unaffected_count"] += value
                    aggregated[key]["unaffected_count_present"] = True

        if phenotype_col and pd.notna(row.get(phenotype_col)):
            aggregated[key]["phenotypes"].add(str(row[phenotype_col]))

    logger.info(
        f"Aggregated Excel data into {len(aggregated)} unique (pmid, variant) pairs"
    )
    return aggregated


def aggregate_sqlite_data(df: pd.DataFrame) -> Dict[Tuple[str, str], Dict[str, Any]]:
    """
    Aggregate SQLite data by (pmid, variant) key.

    Returns:
        Dict mapping (pmid, variant_norm) -> aggregated data
    """
    aggregated = {}

    for _, row in df.iterrows():
        pmid = normalize_pmid(row["pmid"])
        variant_raw = str(row["variant"]) if pd.notna(row["variant"]) else ""
        variant_norm = normalize_variant(variant_raw)
        # Use canonical form as primary key (matches Excel aggregation)
        canonical = to_canonical_form(variant_raw)
        variant_key = canonical if canonical else variant_norm

        if not pmid or not variant_key:
            continue

        key = (pmid, variant_key)

        source_layer = normalize_source_layer(row.get("source_layer")) or "llm_text"

        if key not in aggregated:
            aggregated[key] = {
                "pmid": pmid,
                "variant_raw": variant_raw,
                "variant_norm": variant_key,
                "gene_symbol": row.get("gene_symbol"),
                "carriers_total": 0,
                "affected_count": 0,
                "unaffected_count": 0,
                "carriers_total_present": False,
                "affected_count_present": False,
                "unaffected_count_present": False,
                "protein_notation": row.get("protein_notation"),
                "cdna_notation": row.get("cdna_notation"),
                "legacy_notation": row.get("legacy_notation"),
                "genomic_position": row.get("genomic_position"),
                "structural_description": row.get("structural_description"),
                "source_notation": row.get("source_notation"),
                "vf_canonical_hgvs_p": row.get("vf_canonical_hgvs_p"),
                "vf_canonical_hgvs_c": row.get("vf_canonical_hgvs_c"),
                "source_layer": source_layer,
            }
        else:
            if source_layer != aggregated[key].get("source_layer"):
                aggregated[key]["source_layer"] = "mixed"
            for aux_field in (
                "gene_symbol",
                "protein_notation",
                "cdna_notation",
                "legacy_notation",
                "genomic_position",
                "structural_description",
                "source_notation",
                "vf_canonical_hgvs_p",
                "vf_canonical_hgvs_c",
            ):
                cur_val = aggregated[key].get(aux_field)
                new_val = row.get(aux_field)
                if (
                    cur_val is None or pd.isna(cur_val) or not str(cur_val).strip()
                ) and (
                    new_val is not None
                    and not pd.isna(new_val)
                    and str(new_val).strip()
                ):
                    aggregated[key][aux_field] = new_val

        # Aggregate counts (handle None values)
        for target in ("carriers_total", "affected_count", "unaffected_count"):
            value = safe_int(row.get(target))
            if value is None:
                continue
            aggregated[key][target] += value
            aggregated[key][f"{target}_present"] = True

    logger.info(
        f"Aggregated SQLite data into {len(aggregated)} unique (pmid, variant) pairs"
    )
    return aggregated


_INDEL_CANONICAL_RE = re.compile(
    r"^(?:[A-Z]\d+(?:_[A-Z]\d+)?(?:fsX|Del|Ins|dup)|\d+(?:_\d+)?(?:Ins|Del|dup)[A-Z]*|\d+(?:_\d+)?delins[A-Z*]+)$",
    re.IGNORECASE,
)
# Match indel tokens in cDNA notation. "dup", "del", "ins", and "fs" may be
# followed immediately by a base letter (e.g. c.842dupG, c.362delA), so word
# boundaries on the right side are wrong here — keep only the left boundary.
_CDNA_INDEL_TOKEN_RE = re.compile(r"(?<![A-Za-z])(?:dup|del|ins|fs)", re.IGNORECASE)


def _is_indel_canonical(canonical: Optional[str]) -> bool:
    """Return True if a canonical form represents a protein indel/frameshift."""
    if not canonical:
        return False
    return bool(_INDEL_CANONICAL_RE.match(canonical))


def _cdna_implied_codon(cdna: Optional[str]) -> Optional[int]:
    """
    Map a cDNA position to its implied protein codon (1-indexed, ceil division).

    Returns the codon of the first cDNA position cited. Returns None if the
    string has no parseable cDNA position or is not an indel-type cDNA.
    """
    if not cdna:
        return None
    if not _CDNA_INDEL_TOKEN_RE.search(cdna):
        return None
    m = re.search(r"c\.?\s*(\d+)", cdna)
    if not m:
        m = re.search(r"(\d+)", cdna)
    if not m:
        return None
    try:
        cdna_pos = int(m.group(1))
    except ValueError:
        return None
    if cdna_pos <= 0:
        return None
    return (cdna_pos + 2) // 3


def _protein_codon_from_canonical(canonical: Optional[str]) -> Optional[int]:
    """Extract the protein codon position from a canonical form like R281fsX or 4944_4945InsH."""
    if not canonical:
        return None
    m = re.match(r"^(?:[A-Z])?(\d+)", canonical)
    if not m:
        return None
    try:
        return int(m.group(1))
    except ValueError:
        return None


# Coding-region cDNA substitution (requires literal c. prefix + base>base, so
# intronic forms like c.703+1G>A are not mistaken for a coding position).
_CDNA_SUBSTITUTION_RE = re.compile(r"c\.\s*(\d+)\s*[ACGTacgt]\s*>\s*[ACGTacgt]")
# Intronic splice cDNA substitution: c.2592+3G>A -> exon boundary position 2592
_CDNA_INTRONIC_SPLICE_RE = re.compile(
    r"c\.\s*(\d+)\s*[+-]\s*\d+\s*(?:[ACGTacgt]\s*>\s*[ACGTacgt]|(?:del|dup|ins))",
    re.IGNORECASE,
)
# Canonical protein substitution / nonsense like Y51X, Y111C, P117L (single
# residue, not an indel/frameshift, which are handled by the indel bridge).
_PROTEIN_SUBSTITUTION_CANON_RE = re.compile(r"^[A-Z](\d+)[A-Z*X]$")
_PROTEIN_SPLICE_CANON_RE = re.compile(r"^([A-Z])(\d+)sp$", re.IGNORECASE)


def _cdna_substitution_codon(cdna: Optional[str]) -> Optional[int]:
    """Implied protein codon for a coding cDNA substitution (c.153C>A -> 51)."""
    if not cdna:
        return None
    m = _CDNA_SUBSTITUTION_RE.search(cdna)
    if not m:
        return None
    try:
        pos = int(m.group(1))
    except ValueError:
        return None
    return (pos + 2) // 3 if pos > 0 else None


def _cdna_splice_flanking_codon(cdna: Optional[str]) -> Optional[int]:
    """Flanking codon of an intronic splice cDNA (c.2592+3G>A -> 864) or coding SNV."""
    if not cdna:
        return None
    m = _CDNA_INTRONIC_SPLICE_RE.search(cdna)
    if m:
        pos = int(m.group(1))
        return (pos + 2) // 3 if pos > 0 else None
    return _cdna_substitution_codon(cdna)


def _protein_substitution_codon(canonical: Optional[str]) -> Optional[int]:
    """Codon of a protein substitution/nonsense canonical form (Y51X -> 51).

    Returns None for indel/frameshift forms (handled by the indel bridge).
    """
    if not canonical or _is_indel_canonical(canonical):
        return None
    m = _PROTEIN_SUBSTITUTION_CANON_RE.match(canonical)
    if not m:
        return None
    try:
        return int(m.group(1))
    except ValueError:
        return None


def _find_cdna_protein_bridge(
    excel_entry: Dict[str, Any],
    available: List[Tuple[Tuple[str, str], Dict[str, Any]]],
    gene: Optional[str] = None,
) -> Optional[Tuple[Tuple[str, str], Dict[str, Any]]]:
    """
    Find a SQLite candidate whose cDNA notation implies the same protein codon
    as the gold protein event (or vice versa), covering indels, frameshifts,
    nonsense-from-frameshift, substitutions, and splice-site protein labels.
    """
    excel_raw = str(excel_entry.get("variant_raw", "") or "")
    excel_canonical = to_canonical_form(excel_raw)

    # 1. Protein indel/frameshift gold -> cDNA indel SQLite bridge (exact codon first, then unique ±1).
    target_codon = None
    if _is_indel_canonical(excel_canonical) or re.match(
        r"^(?:p\.)?\d+(?:_\d+)?(?:del|dup|ins)[A-Z]+$", excel_raw.strip(), re.I
    ):
        target_codon = _protein_codon_from_canonical(excel_canonical) or (
            int(re.search(r"\d+", excel_raw).group(0))
            if re.search(r"\d+", excel_raw)
            else None
        )
        if target_codon is not None:
            near_hits: List[Tuple[Tuple[str, str], Dict[str, Any]]] = []
            for sqlite_key, entry in available:
                cdna = entry.get("cdna_notation")
                if not cdna or not isinstance(cdna, str):
                    continue
                protein_range = _cdna_indel_protein_positions(cdna)
                if protein_range:
                    start, end = protein_range
                    if start <= target_codon <= end:
                        return (sqlite_key, entry)
                    if start - 1 <= target_codon <= end + 1:
                        near_hits.append((sqlite_key, entry))
                        continue
                implied = _cdna_implied_codon(cdna)
                if implied is None:
                    continue
                if implied == target_codon:
                    return (sqlite_key, entry)
                if abs(implied - target_codon) <= 1:
                    near_hits.append((sqlite_key, entry))
            if len(near_hits) == 1:
                return near_hits[0]

    # 2. Protein-splice gold (D864SP, L799SP, Q530SPL, A344/SP) -> intronic/synonymous cDNA DB.
    m_pspl = _PROTEIN_SPLICE_CANON_RE.match(excel_canonical or "")
    if m_pspl:
        spl_codon = int(m_pspl.group(2))
        spl_cands = []
        for sqlite_key, entry in available:
            cdna = entry.get("cdna_notation")
            if not isinstance(cdna, str) or not cdna.strip():
                continue
            c_cod = _cdna_splice_flanking_codon(cdna)
            if c_cod is not None and abs(c_cod - spl_codon) <= 1:
                spl_cands.append((sqlite_key, entry))
        if len(spl_cands) == 1:
            return spl_cands[0]

    # 3. Protein-substitution / nonsense gold -> cDNA SQLite bridge.
    if target_codon is None:
        sub_codon = _protein_substitution_codon(excel_canonical)
        if sub_codon is not None:
            sub_cands = [
                (sqlite_key, entry)
                for sqlite_key, entry in available
                if isinstance(entry.get("cdna_notation"), str)
                and _cdna_substitution_codon(entry.get("cdna_notation")) == sub_codon
            ]
            if len(sub_cands) == 1:
                return sub_cands[0]
            # Nonsense gold (e.g. V215X) from a frameshift cDNA deletion/insertion
            # creating an immediate stop at the exact same codon (c.643delG -> 215).
            if excel_canonical and excel_canonical.endswith("X"):
                fs_stop_cands = [
                    (sqlite_key, entry)
                    for sqlite_key, entry in available
                    if isinstance(entry.get("cdna_notation"), str)
                    and _cdna_implied_codon(entry.get("cdna_notation")) == sub_codon
                ]
                if len(fs_stop_cands) == 1:
                    return fs_stop_cands[0]

    # 4. cDNA gold -> protein SQLite bridge (reverse direction).
    excel_range = _cdna_indel_protein_positions(str(excel_raw))
    if excel_range:
        start, end = excel_range
        for sqlite_key, entry in available:
            for protein in (entry.get("protein_notation"), entry.get("variant_raw")):
                protein_canonical = to_canonical_form(str(protein or ""))
                protein_info = _protein_indel_position(protein_canonical or "")
                if protein_info:
                    _, protein_pos, _ = protein_info
                    if start - 1 <= protein_pos <= end + 1:
                        return (sqlite_key, entry)
                # Frameshift cDNA gold (c.2602delC -> codon 868) vs immediate-stop protein (L868X).
                if (
                    protein_canonical
                    and protein_canonical.endswith("X")
                    and not protein_canonical.endswith("fsX")
                ):
                    p_cod = _protein_substitution_codon(protein_canonical)
                    if p_cod is not None and start <= p_cod <= end:
                        return (sqlite_key, entry)

    # 5. Range-indel shorthand bridge: gold names only start residue of a multi-residue
    # in-frame del/dup (e.g. I642del vs p.Ile642_Val644del, I54ins vs p.Ile54_Pro56dup).
    # Require exact start residue + exact start position + unique candidate on PMID.
    if excel_canonical:
        m_short = re.fullmatch(r"([A-Z])(\d+)(Del|Ins|dup)", excel_canonical)
        if m_short:
            s_aa, s_pos, s_op = (
                m_short.group(1),
                m_short.group(2),
                m_short.group(3).lower(),
            )
            op_group = {"del": {"del"}, "ins": {"ins", "dup"}, "dup": {"dup", "ins"}}[
                s_op
            ]
            range_hits = []
            for sqlite_key, entry in available:
                for p_field in (
                    entry.get("protein_notation"),
                    entry.get("variant_raw"),
                ):
                    pc = to_canonical_form(str(p_field or ""))
                    if not pc:
                        continue
                    m_rng = re.fullmatch(
                        r"([A-Z])(\d+)_[A-Z]\d+(Del|Ins|dup)[A-Z]*", pc, re.I
                    )
                    if (
                        m_rng
                        and m_rng.group(1) == s_aa
                        and m_rng.group(2) == s_pos
                        and m_rng.group(3).lower() in op_group
                    ):
                        range_hits.append((sqlite_key, entry))
                        break
            if len(range_hits) == 1:
                return range_hits[0]

    return None


_COREP_NOTE_RE = re.compile(
    r"\([^)]*\b(?:co-?reported|along\s+with|compound\s+het|in\s+(?:cis|trans)\s+with)\b[^)]*\)",
    re.IGNORECASE,
)


def _entry_variant_forms(entry: Dict[str, Any], gene: Optional[str] = None) -> Set[str]:
    """Return every comparable variant form stored on a SQLite aggregate row."""

    forms: Set[str] = set()
    row_gene = gene or (str(entry["gene_symbol"]) if entry.get("gene_symbol") else None)
    has_protein = bool(
        entry.get("protein_notation")
        and not pd.isna(entry.get("protein_notation"))
        and str(entry.get("protein_notation")).strip()
    )
    fields: List[str] = [
        "variant_raw",
        "protein_notation",
        "cdna_notation",
        "structural_description",
        "legacy_notation",
        "genomic_position",
        "source_notation",
    ]
    if not has_protein:
        fields.append("vf_canonical_hgvs_p")
    fields.append("vf_canonical_hgvs_c")
    for variant_field in fields:
        value = entry.get(variant_field)
        if value is None or pd.isna(value):
            continue
        text = str(value).strip()
        if not text:
            continue
        if variant_field == "source_notation":
            text = _COREP_NOTE_RE.sub("", text).strip()
            if not text:
                continue
        if variant_field in ("vf_canonical_hgvs_p", "vf_canonical_hgvs_c"):
            text = re.sub(r"^(?:ENSP|ENST|NP_|NM_)[0-9A-Za-z.]+:", "", text).strip()
            if not text or text in {"p.?", "p.(?)", "p.=", "p.(=)"}:
                continue
        forms.update(get_variant_forms(text, row_gene))
    return forms


def _infer_comparison_gene(
    excel_data: Dict[Tuple[str, str], Dict[str, Any]],
    sqlite_data: Dict[Tuple[str, str], Dict[str, Any]],
) -> Optional[str]:
    counts: Dict[str, int] = {}
    for entry in list(sqlite_data.values()) + list(excel_data.values()):
        symbol = entry.get("gene_symbol")
        if not symbol or pd.isna(symbol):
            continue
        key = str(symbol).strip().upper()
        if key:
            counts[key] = counts.get(key, 0) + 1
    if not counts:
        return None
    return max(counts, key=counts.get)


def compare_data(
    excel_data: Dict[Tuple[str, str], Dict[str, Any]],
    sqlite_data: Dict[Tuple[str, str], Dict[str, Any]],
    match_mode: str,
    fuzzy_threshold: float,
    gene: Optional[str] = None,
) -> List[ComparisonRow]:
    """
    Compare Excel and SQLite data with greedy 1-to-1 assignment.

    Two-pass matching ensures each SQLite variant is claimed by at most one
    Excel row: pass 1 takes direct canonical-key matches (highest confidence);
    pass 2 handles form-intersection, fuzzy, and cDNA->protein bridge matches
    against the *remaining* SQLite candidates.

    Args:
        excel_data: Aggregated Excel data, keyed by (pmid, canonical_variant)
        sqlite_data: Aggregated SQLite data, keyed by (pmid, canonical_variant)
        match_mode: 'exact' or 'fuzzy'
        fuzzy_threshold: Threshold for fuzzy matching
        gene: Optional gene symbol for exon-map / reference-protein expansion

    Returns:
        List of ComparisonRow objects
    """
    gene = (
        gene or _infer_comparison_gene(excel_data, sqlite_data) or ""
    ).upper() or None
    results: List[ComparisonRow] = []
    consumed_sqlite_keys: Set[Tuple[str, str]] = set()
    matched_excel_keys: Set[Tuple[str, str]] = set()

    # Index SQLite entries by PMID for per-PMID candidate lookup
    sqlite_by_pmid: Dict[str, List[Tuple[Tuple[str, str], Dict[str, Any]]]] = {}
    for sqlite_key, entry in sqlite_data.items():
        sqlite_by_pmid.setdefault(sqlite_key[0], []).append((sqlite_key, entry))

    def _available_for(pmid: str) -> List[Tuple[Tuple[str, str], Dict[str, Any]]]:
        return [
            (sqlite_key, entry)
            for (sqlite_key, entry) in sqlite_by_pmid.get(pmid, [])
            if sqlite_key not in consumed_sqlite_keys
        ]

    # Pass 1: direct canonical-key exact matches.
    # Both sides aggregate by canonical form (see aggregate_*_data), so an
    # identical key on both sides is the strongest possible match.
    for excel_key, excel_entry in excel_data.items():
        if excel_key in sqlite_data and excel_key not in consumed_sqlite_keys:
            sqlite_entry = sqlite_data[excel_key]
            consumed_sqlite_keys.add(excel_key)
            matched_excel_keys.add(excel_key)
            results.append(
                create_comparison_row(excel_entry, sqlite_entry, "exact", 1.0)
            )

    # Pass 2: remaining excel items — form-intersection, fuzzy, or cDNA bridge
    for excel_key, excel_entry in excel_data.items():
        if excel_key in matched_excel_keys:
            continue
        excel_pmid, _ = excel_key
        available = _available_for(excel_pmid)

        row: Optional[ComparisonRow] = None
        excel_forms = get_variant_forms(excel_entry["variant_raw"], gene)

        # Exact form-intersection against all notations carried by the SQLite
        # row. The aggregate display key prefers protein_notation, but a row can
        # also carry an exact cDNA match that would otherwise be hidden.
        for sqlite_key, entry in available:
            if excel_forms & _entry_variant_forms(entry, gene):
                consumed_sqlite_keys.add(sqlite_key)
                matched_excel_keys.add(excel_key)
                row = create_comparison_row(excel_entry, entry, "exact", 1.0)
                break

        if row is None:
            bridge = _find_cdna_protein_bridge(excel_entry, available, gene=gene)
            if bridge:
                sqlite_key, entry = bridge
                consumed_sqlite_keys.add(sqlite_key)
                matched_excel_keys.add(excel_key)
                row = create_comparison_row(
                    excel_entry,
                    entry,
                    (
                        "fuzzy_cdna_bridge"
                        if match_mode == "fuzzy"
                        else "exact_cdna_bridge"
                    ),
                    1.0,
                )

        if row is None and match_mode == "fuzzy":
            # Fuzzy mode: compare every form stored on each available SQLite
            # row, not just the preferred display variant. This preserves the
            # positional guard while allowing cDNA/protein alternate notations
            # from the same row to participate in matching.
            best_key: Optional[Tuple[str, str]] = None
            best_entry: Optional[Dict[str, Any]] = None
            best_score = 0.0
            for sqlite_key, entry in available:
                for q_form in excel_forms:
                    for c_form in _entry_variant_forms(entry, gene):
                        if not _positions_compatible(q_form, c_form):
                            continue
                        score = compute_similarity(q_form, c_form)
                        if score > best_score:
                            best_score = score
                            best_key = sqlite_key
                            best_entry = entry
            if (
                best_entry is not None
                and best_key is not None
                and best_score >= fuzzy_threshold
            ):
                consumed_sqlite_keys.add(best_key)
                matched_excel_keys.add(excel_key)
                row = create_comparison_row(
                    excel_entry, best_entry, "fuzzy", best_score
                )

            # Retain the legacy raw-string matcher as a fallback in case a
            # caller relies on its exact return semantics for unusual inputs.
            if row is None:
                candidate_raws = [entry["variant_raw"] for (_, entry) in available]
                best_match, score, match_type = find_best_match(
                    excel_entry["variant_raw"],
                    candidate_raws,
                    fuzzy_threshold,
                    gene=gene,
                )
                if best_match:
                    for sqlite_key, entry in available:
                        if entry["variant_raw"] == best_match:
                            consumed_sqlite_keys.add(sqlite_key)
                            matched_excel_keys.add(excel_key)
                            row = create_comparison_row(
                                excel_entry, entry, match_type, score
                            )
                            break

        if row is None and match_mode == "exact":
            # No further exact-only work needed; form and cDNA bridge attempts
            # already ran above.
            pass
        elif row is None and match_mode != "fuzzy":
            # Preserve future non-fuzzy modes by falling back to the legacy
            # exact raw-string helper.
            candidate_raws = [entry["variant_raw"] for (_, entry) in available]
            best_match, score, match_type = find_best_match(
                excel_entry["variant_raw"],
                candidate_raws,
                fuzzy_threshold,
                gene=gene,
            )
            if best_match:
                for sqlite_key, entry in available:
                    if entry["variant_raw"] == best_match:
                        consumed_sqlite_keys.add(sqlite_key)
                        matched_excel_keys.add(excel_key)
                        row = create_comparison_row(
                            excel_entry, entry, match_type, score
                        )
                        break

        if row is None:
            row = create_comparison_row(excel_entry, None, "none", None)
            row.missing_in_sqlite = True

        results.append(row)

    # Add SQLite entries not consumed by any Excel row
    for key, sqlite_entry in sqlite_data.items():
        if key in consumed_sqlite_keys:
            continue
        results.append(
            ComparisonRow(
                pmid=sqlite_entry["pmid"],
                excel_variant_raw="",
                excel_variant_norm="",
                sqlite_variant_raw=sqlite_entry["variant_raw"],
                sqlite_variant_norm=sqlite_entry["variant_norm"],
                match_type="none",
                match_score=None,
                excel_carriers_total=None,
                sqlite_carriers_total=_aggregated_count(sqlite_entry, "carriers_total"),
                carriers_diff=None,
                excel_affected=None,
                sqlite_affected=_aggregated_count(sqlite_entry, "affected_count"),
                affected_diff=None,
                excel_unaffected=None,
                sqlite_unaffected=_aggregated_count(sqlite_entry, "unaffected_count"),
                unaffected_diff=None,
                missing_in_excel=True,
                sqlite_source_layer=sqlite_entry.get("source_layer"),
            )
        )

    logger.info(f"Comparison complete: {len(results)} total rows")
    return results


def _aggregated_count(entry: Dict[str, Any], field: str) -> Optional[int]:
    """Return an aggregated count without conflating explicit zero with null."""
    present_key = f"{field}_present"
    if present_key in entry and not entry[present_key]:
        return None
    return safe_int(entry.get(field))


def create_comparison_row(
    excel_entry: Dict[str, Any],
    sqlite_entry: Optional[Dict[str, Any]],
    match_type: str,
    match_score: Optional[float],
) -> ComparisonRow:
    """Create a ComparisonRow from Excel and SQLite entries."""

    excel_carriers = _aggregated_count(excel_entry, "carriers_total")
    excel_affected = _aggregated_count(excel_entry, "affected_count")
    excel_unaffected = _aggregated_count(excel_entry, "unaffected_count")

    if sqlite_entry:
        sqlite_carriers = _aggregated_count(sqlite_entry, "carriers_total")
        sqlite_affected = _aggregated_count(sqlite_entry, "affected_count")
        sqlite_unaffected = _aggregated_count(sqlite_entry, "unaffected_count")

        carriers_diff = compute_diff(excel_carriers, sqlite_carriers)
        affected_diff = compute_diff(excel_affected, sqlite_affected)
        unaffected_diff = compute_diff(excel_unaffected, sqlite_unaffected)

        # Determine if there's a count mismatch
        count_mismatch = any(
            [
                carriers_diff is not None and carriers_diff != 0,
                affected_diff is not None and affected_diff != 0,
                unaffected_diff is not None and unaffected_diff != 0,
            ]
        )
    else:
        sqlite_carriers = None
        sqlite_affected = None
        sqlite_unaffected = None
        carriers_diff = None
        affected_diff = None
        unaffected_diff = None
        count_mismatch = False

    phenotypes = excel_entry.get("phenotypes", set())
    phenotype = ", ".join(sorted(phenotypes)) if phenotypes else "ALL"

    return ComparisonRow(
        pmid=excel_entry["pmid"],
        excel_variant_raw=excel_entry["variant_raw"],
        excel_variant_norm=excel_entry["variant_norm"],
        sqlite_variant_raw=sqlite_entry["variant_raw"] if sqlite_entry else None,
        sqlite_variant_norm=sqlite_entry["variant_norm"] if sqlite_entry else None,
        match_type=match_type,
        match_score=match_score,
        excel_carriers_total=excel_carriers,
        sqlite_carriers_total=sqlite_carriers,
        carriers_diff=carriers_diff,
        excel_affected=excel_affected,
        sqlite_affected=sqlite_affected,
        affected_diff=affected_diff,
        excel_unaffected=excel_unaffected,
        sqlite_unaffected=sqlite_unaffected,
        unaffected_diff=unaffected_diff,
        phenotype=phenotype,
        count_mismatch=count_mismatch,
        sqlite_source_layer=sqlite_entry.get("source_layer") if sqlite_entry else None,
    )


def _adjudication_variant_key(notation: str) -> str:
    """Canonical key for matching an overlay row to a ComparisonRow.

    Delegates to the shared overlay contract so the scorer and
    ``scripts/ingest_review_adjudications`` canonicalize a notation through one
    implementation of the ``to_canonical_form(...) or normalize_variant(...)``
    keying -- a copy here could silently drift from the producer. Imported from
    the PACKAGED module: the previous ``from scripts.ingest_review_adjudications
    import _variant_key`` was an unguarded hard crash in an installed wheel,
    which killed the whole adjudication-overlay scoring path.
    """
    from pipeline.adjudication_contract import variant_key

    return variant_key(notation)


def load_adjudication_overlay(path: Path) -> Dict[Tuple[str, str], Dict[str, str]]:
    """Load a ``<GENE>_review_adjudications.csv`` overlay into a lookup map.

    Returns ``{(pmid, variant_key): overlay_row}``. Missing/empty file yields an
    empty map (a no-op overlay). Keyed on ``source_notation`` (the DB variant
    notation the adjudicator reviewed).
    """
    overlay: Dict[Tuple[str, str], Dict[str, str]] = {}
    if path is None or not path.exists():
        return overlay
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            pmid = normalize_pmid(row.get("pmid") or "")
            notation = (row.get("source_notation") or "").strip()
            if not pmid or not notation:
                continue
            overlay[(pmid, _adjudication_variant_key(notation))] = row
    return overlay


def load_adjudication_overlay_db(
    path: Path,
    gene: str,
    tier: str = "cardiac",
) -> Dict[Tuple[str, str], Dict[str, Any]]:
    """Load one tier's active overlay from the versioned live-gold database."""
    from pipeline.adjudication_contract import (
        GoldSyncError,
        gold_tier_includes_gene,
    )
    from pipeline.adjudication_contract import variant_key as _variant_key

    overlay: Dict[Tuple[str, str], Dict[str, Any]] = {}
    if path is None or not path.exists():
        return overlay
    try:
        if not gold_tier_includes_gene(path, tier, gene):
            return overlay
    except (GoldSyncError, sqlite3.Error, json.JSONDecodeError):
        return overlay
    try:
        conn = sqlite3.connect(f"{path.resolve().as_uri()}?mode=ro", uri=True)
    except sqlite3.Error:
        return overlay
    try:
        rows = conn.execute(
            """
            SELECT payload_json
            FROM review_gold_overlays
            WHERE gene = ?
            ORDER BY pmid, source_notation, record_key
            """,
            (gene.strip().upper(),),
        ).fetchall()
        try:
            excluded = {
                row[0]
                for row in conn.execute(
                    "SELECT record_key FROM review_gold_exclusions WHERE active = 1"
                )
            }
        except sqlite3.Error:
            # Version-1 caches and narrow unit fixtures predate exclusions.
            excluded = set()
    except sqlite3.Error:
        return overlay
    finally:
        conn.close()
    for (payload_json,) in rows:
        try:
            row = json.loads(payload_json)
        except (TypeError, json.JSONDecodeError):
            continue
        if str(row.get("record_key") or "").strip() in excluded:
            continue
        pmid = normalize_pmid(row.get("pmid") or "")
        notation = str(row.get("source_notation") or "").strip()
        if pmid and notation:
            overlay[(pmid, _variant_key(notation))] = row
    return overlay


def _int_or_none(value: Any) -> Optional[int]:
    if value in (None, ""):
        return None
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def _apply_count_override(row: ComparisonRow, adj: Dict[str, str]) -> None:
    """Replace a matched row's extracted counts with adjudicated corrections."""
    corrected_affected = _int_or_none(adj.get("corrected_affected"))
    corrected_unaffected = _int_or_none(adj.get("corrected_unaffected"))
    corrected_total = _int_or_none(adj.get("corrected_total"))
    if corrected_affected is not None:
        row.sqlite_affected = corrected_affected
    if corrected_unaffected is not None:
        row.sqlite_unaffected = corrected_unaffected
    if corrected_total is not None:
        row.sqlite_carriers_total = corrected_total
    row.carriers_diff = compute_diff(
        row.excel_carriers_total, row.sqlite_carriers_total
    )
    row.affected_diff = compute_diff(row.excel_affected, row.sqlite_affected)
    row.unaffected_diff = compute_diff(row.excel_unaffected, row.sqlite_unaffected)
    row.count_mismatch = any(
        [
            row.carriers_diff is not None and row.carriers_diff != 0,
            row.affected_diff is not None and row.affected_diff != 0,
            row.unaffected_diff is not None and row.unaffected_diff != 0,
        ]
    )


def _overlay_action(adj: Dict[str, str]) -> str:
    """Resolve an overlay row to its canonical action.

    Prefers the explicit ``action`` column; when it is blank, translates the
    ``verdict`` through the SAME ``VERDICT_TO_ACTION`` table the ingest script
    writes (imported from the shared packaged contract, not re-encoded here), so
    a verdict newly added to ingest resolves identically for the scorer instead
    of being silently ignored.
    """
    action = (adj.get("action") or "").strip().lower()
    if action:
        return action
    from pipeline.adjudication_contract import VERDICT_TO_ACTION

    verdict = (adj.get("verdict") or "").strip().lower()
    return VERDICT_TO_ACTION.get(verdict, "")


def apply_adjudication_overlay(
    results: List[ComparisonRow],
    overlay: Dict[Tuple[str, str], Dict[str, str]],
) -> List[ComparisonRow]:
    """Fold exception-path human adjudication verdicts into comparison rows before scoring.

    Converts the precision proxy's false-positive UPPER BOUND toward truth and
    the raw extracted counts toward adjudicated truth. Verdict/action effects:

    - ``correct_counts`` / ``count_override``: overwrite the row's extracted
      counts with the adjudicated ``corrected_*`` values (feeds MAE + the
      end-to-end count error).
    - ``wrong_paper`` / ``excluded``: drop EVERY row for that PMID -- the paper
      is out of scope for both recall and precision. Dropping only the single
      keyed row would leave the paper's missed-gold variants in the recall
      denominator: those rows have no DB ``source_notation``, so they carry no
      overlay key and never match on their own, and the paper's recall would sag
      instead of cleanly excluding.
    - ``confirm`` / ``gold_confirmed`` on a DB-only extra: drop it from the
      extra set — a real variant the curator omitted is not a false positive.
    - ``wrong_variant`` / ``false_positive``: keep the extra so precision counts
      it as a confirmed false positive.

    Rows with no overlay entry pass through unchanged. Returns a new list; the
    default scoring path (no overlay) is untouched because callers only invoke
    this when an overlay is explicitly supplied.
    """
    if not overlay:
        return results
    # A wrong_paper/excluded verdict excludes the WHOLE paper. Collect those
    # PMIDs up front so every row for them is dropped below, including
    # missed-gold rows that carry no overlay key of their own.
    excluded_pmids = {
        pmid
        for (pmid, _vkey), adj in overlay.items()
        if _overlay_action(adj) == "excluded"
    }
    out: List[ComparisonRow] = []
    applied = {
        "count_override": 0,
        "excluded": 0,
        "confirmed_tp_dropped": 0,
        "false_positive_kept": 0,
    }
    for row in results:
        if row.pmid in excluded_pmids:
            applied["excluded"] += 1
            continue  # whole paper is out of scope for recall and precision
        key = None
        for norm in (row.sqlite_variant_norm, row.excel_variant_norm):
            if norm and (row.pmid, norm) in overlay:
                key = (row.pmid, norm)
                break
        if key is None:
            out.append(row)
            continue
        adj = overlay[key]
        action = _overlay_action(adj)
        if action == "count_override":
            _apply_count_override(row, adj)
            applied["count_override"] += 1
            out.append(row)
        elif action == "gold_confirmed" and row.missing_in_excel:
            applied["confirmed_tp_dropped"] += 1
            # dropped from the false-positive set
        elif action == "false_positive":
            applied["false_positive_kept"] += 1
            out.append(row)
        else:
            out.append(row)
    logger.info("adjudication overlay applied: %s", applied)
    return out


def _ratio(numerator: int, denominator: int) -> Optional[float]:
    if denominator == 0:
        return None
    return numerator / denominator


def _counted_value(*values: Optional[int]) -> int:
    return sum(v for v in values if v is not None)


def _row_carrier_count(row: ComparisonRow) -> Optional[int]:
    if row.excel_carriers_total is not None:
        return row.excel_carriers_total
    if row.excel_affected is not None or row.excel_unaffected is not None:
        return _counted_value(row.excel_affected, row.excel_unaffected)
    return None


def compute_recall_summary(results: List[ComparisonRow]) -> Dict[str, Any]:
    """Compute gold-side recall metrics from comparison rows.

    The denominator is the curated/Excel side. Extra SQLite-only rows are
    precision findings and do not contribute to recall denominators.
    """
    gold_rows = [r for r in results if not r.missing_in_excel]
    matched_rows = [
        r for r in gold_rows if not r.missing_in_sqlite and r.match_type != "none"
    ]

    gold_pmids = {r.pmid for r in gold_rows if r.pmid}
    matched_pmids = {r.pmid for r in matched_rows if r.pmid}

    gold_variants = {r.excel_variant_norm for r in gold_rows if r.excel_variant_norm}
    matched_variants = {
        r.excel_variant_norm for r in matched_rows if r.excel_variant_norm
    }

    gold_carriers = _counted_value(*(_row_carrier_count(r) for r in gold_rows))
    matched_carriers = _counted_value(*(_row_carrier_count(r) for r in matched_rows))

    gold_affected = _counted_value(*(r.excel_affected for r in gold_rows))
    matched_affected = _counted_value(*(r.excel_affected for r in matched_rows))

    gold_unaffected = _counted_value(*(r.excel_unaffected for r in gold_rows))
    matched_unaffected = _counted_value(*(r.excel_unaffected for r in matched_rows))

    return {
        "pmids": {
            "matched": len(matched_pmids),
            "gold": len(gold_pmids),
            "recall": _ratio(len(matched_pmids), len(gold_pmids)),
        },
        "variant_rows": {
            "matched": len(matched_rows),
            "gold": len(gold_rows),
            "recall": _ratio(len(matched_rows), len(gold_rows)),
        },
        "unique_variants": {
            "matched": len(matched_variants),
            "gold": len(gold_variants),
            "recall": _ratio(len(matched_variants), len(gold_variants)),
        },
        "patients": {
            "matched": matched_carriers,
            "gold": gold_carriers,
            "recall": _ratio(matched_carriers, gold_carriers),
        },
        "affected": {
            "matched": matched_affected,
            "gold": gold_affected,
            "recall": _ratio(matched_affected, gold_affected),
        },
        "unaffected": {
            "matched": matched_unaffected,
            "gold": gold_unaffected,
            "recall": _ratio(matched_unaffected, gold_unaffected),
        },
    }


def compute_rows_mae(results: List[ComparisonRow]) -> Dict[str, Any]:
    """Compute matched-row MAE and RMSE for count fields.

    Only matched (PMID x variant) rows with both gold and extracted counts
    present contribute. Lower is better; target is `MAE -> 0`. Returned
    aggregate is gold-dependent and complements the recall metrics.

    RMSE is the root-mean-square error (also called RMSD in some reports) and
    weights large count misses more heavily than MAE.
    """
    matched_rows = [
        r
        for r in results
        if not r.missing_in_excel and not r.missing_in_sqlite and r.match_type != "none"
    ]
    field_pairs = [
        ("carriers", "excel_carriers_total", "sqlite_carriers_total"),
        ("affected", "excel_affected", "sqlite_affected"),
        ("unaffected", "excel_unaffected", "sqlite_unaffected"),
    ]
    out: Dict[str, Any] = {}
    for label, gold_attr, ext_attr in field_pairs:
        total_abs = 0
        total_squared = 0
        n = 0
        for r in matched_rows:
            gv = getattr(r, gold_attr, None)
            sv = getattr(r, ext_attr, None)
            if gv is None or sv is None:
                continue
            try:
                error = int(gv) - int(sv)
                total_abs += abs(error)
                total_squared += error * error
                n += 1
            except (TypeError, ValueError):
                continue
        out[label] = {
            "sum_abs_error": total_abs,
            "sum_squared_error": total_squared,
            "n_matched": n,
            "mae": (total_abs / n) if n else None,
            "rmse": math.sqrt(total_squared / n) if n else None,
        }
    return out


def _percentile(values: List[int], q: float) -> Optional[float]:
    """Linear-interpolated q-th percentile (0-100) of ``values``; None if empty."""
    if not values:
        return None
    s = sorted(values)
    if len(s) == 1:
        return float(s[0])
    idx = (len(s) - 1) * (q / 100.0)
    lo = int(idx)
    frac = idx - lo
    if lo + 1 < len(s):
        return float(s[lo] + (s[lo + 1] - s[lo]) * frac)
    return float(s[lo])


def compute_end_to_end_count_error(results: List[ComparisonRow]) -> Dict[str, Any]:
    """End-to-end count error over every gold row, missed variants counted as 0.

    Unlike ``compute_rows_mae`` (which scores only matched rows where BOTH sides
    carry a count), this walks every gold-side row and treats an absent extracted
    count -- whether the variant was missed entirely (``missing_in_sqlite``) or
    matched but never assigned a count -- as an extracted value of 0. That makes
    the error term end-to-end: a missed variant contributes its full gold count
    to the error, so this metric cannot be flattered by simply not extracting the
    hard cases.

    Reports mean absolute error, root-mean-square error (RMSE/RMSD), median,
    p95, and max per count field, plus
    how many of the contributing rows were misses -- so a low mean that hides a
    long tail (e.g. one variant off by 200) is visible. Denominated on gold, so
    DB-only extra rows (a precision concern) are excluded.

    Per-field output includes ``n``, ``n_missed``, ``sum_abs_error``,
    ``sum_squared_error``, ``mae``, ``rmse``, ``median``, ``p95``, and ``max``.
    """
    gold_rows = [r for r in results if not r.missing_in_excel]
    field_pairs = [
        ("carriers", "excel_carriers_total", "sqlite_carriers_total"),
        ("affected", "excel_affected", "sqlite_affected"),
        ("unaffected", "excel_unaffected", "sqlite_unaffected"),
    ]
    out: Dict[str, Any] = {}
    for label, gold_attr, ext_attr in field_pairs:
        errors: List[int] = []
        n_missed = 0
        for r in gold_rows:
            gv = getattr(r, gold_attr, None)
            if gv is None:
                # No gold count to recover for this field on this row.
                continue
            try:
                gold_val = int(gv)
            except (TypeError, ValueError):
                continue
            sv = getattr(r, ext_attr, None)
            extracted_missing = sv is None
            try:
                ext_val = 0 if extracted_missing else int(sv)
            except (TypeError, ValueError):
                ext_val = 0
                extracted_missing = True
            errors.append(abs(gold_val - ext_val))
            if extracted_missing:
                n_missed += 1
        n = len(errors)
        sum_abs_error = sum(errors)
        sum_squared_error = sum(error * error for error in errors)
        out[label] = {
            "n": n,
            "n_missed": n_missed,
            "sum_abs_error": sum_abs_error,
            "sum_squared_error": sum_squared_error,
            "mae": (sum_abs_error / n) if n else None,
            "rmse": math.sqrt(sum_squared_error / n) if n else None,
            "median": _percentile(errors, 50),
            "p95": _percentile(errors, 95),
            "max": max(errors) if errors else None,
        }
    return out


def compute_precision_summary(
    results: List[ComparisonRow],
    *,
    curated_pmids: Optional[set[str]] = None,
    paper_exhaustive: bool = False,
) -> Dict[str, Any]:
    """Compute precision within an explicit or inferred curated-paper scope.

    When ``paper_exhaustive`` is false, this is NOT clean precision: the gold
    standard is a curator-selected subset, so an unmatched DB row might be a
    true variant the curator omitted. When ``paper_exhaustive`` is true, the
    caller asserts that every in-scope variant on every explicit
    ``curated_pmids`` paper was adjudicated, including papers with no variants;
    the raw rate is then paper-exhaustive precision.

    In both modes, unmatched rows outside the curated PMID scope are excluded
    because the gold cannot adjudicate them. The same restriction is applied
    in ``scripts/recall_audit/paper_disagreement_report.py``.

    Computation:
        matched_db          = gold rows that matched a DB row
                              (not missing_in_sqlite, match_type != "none")
        extra_on_gold_pmids = missing_in_excel (DB-only) rows whose PMID is in
                              the gold PMID set
        counted_extra_on_gold_pmids = extra rows on gold PMIDs carrying at least
                                      one extracted count field
        precision_vs_gold_pmids = matched_db / (matched_db + extra_on_gold_pmids)
                                  (None when the denominator is 0)
        precision_vs_counted_gold_pmids = matched_db /
                                          (matched_db + counted_extra_on_gold_pmids)
    """
    gold_rows = [r for r in results if not r.missing_in_excel]
    matched_rows = [
        r for r in gold_rows if not r.missing_in_sqlite and r.match_type != "none"
    ]
    row_gold_pmids = {r.pmid for r in gold_rows if r.pmid}
    if curated_pmids is None:
        gold_pmids = row_gold_pmids
    else:
        gold_pmids = {str(pmid).strip() for pmid in curated_pmids if str(pmid).strip()}
        missing_scope = row_gold_pmids - gold_pmids
        if missing_scope:
            raise ValueError(
                "curated PMID scope omits gold-row PMIDs: "
                + ", ".join(sorted(missing_scope))
            )

    matched_db = len(matched_rows)
    extras_on_gold = [r for r in results if r.missing_in_excel and r.pmid in gold_pmids]
    # Extra DB-only rows count only on PMIDs gold curated; rows on non-gold
    # PMIDs are not judgeable by the gold standard and are excluded.
    extra_on_gold_pmids = len(extras_on_gold)
    counted_extra_on_gold_pmids = sum(
        1
        for r in extras_on_gold
        if any(
            value is not None
            for value in (
                r.sqlite_carriers_total,
                r.sqlite_affected,
                r.sqlite_unaffected,
            )
        )
    )
    by_layer: Dict[str, Dict[str, Any]] = {}
    layers = {
        (normalize_source_layer(r.sqlite_source_layer) or "llm_text")
        for r in [*matched_rows, *extras_on_gold]
    }
    for layer in sorted(layers):
        layer_matched = sum(
            1
            for r in matched_rows
            if (normalize_source_layer(r.sqlite_source_layer) or "llm_text") == layer
        )
        layer_extras = [
            r
            for r in extras_on_gold
            if (normalize_source_layer(r.sqlite_source_layer) or "llm_text") == layer
        ]
        layer_counted = sum(
            1
            for r in layer_extras
            if any(
                value is not None
                for value in (
                    r.sqlite_carriers_total,
                    r.sqlite_affected,
                    r.sqlite_unaffected,
                )
            )
        )
        by_layer[layer] = {
            "matched_db": layer_matched,
            "extra_on_gold_pmids": len(layer_extras),
            "counted_extra_on_gold_pmids": layer_counted,
            "precision_vs_gold_pmids": _ratio(
                layer_matched, layer_matched + len(layer_extras)
            ),
            "precision_vs_counted_gold_pmids": _ratio(
                layer_matched, layer_matched + layer_counted
            ),
        }

    return {
        "curated_pmids": len(gold_pmids),
        "paper_exhaustive": bool(paper_exhaustive),
        "matched_db": matched_db,
        "extra_on_gold_pmids": extra_on_gold_pmids,
        "counted_extra_on_gold_pmids": counted_extra_on_gold_pmids,
        "precision_vs_gold_pmids": _ratio(matched_db, matched_db + extra_on_gold_pmids),
        "precision_vs_counted_gold_pmids": _ratio(
            matched_db, matched_db + counted_extra_on_gold_pmids
        ),
        "by_source_layer": by_layer,
        "note": (
            (
                "Paper-exhaustive precision restricted to the explicit curated "
                "PMID set. Every unmatched DB row on those papers is an extra, "
                "including rows on papers curated as NONE. "
            )
            if paper_exhaustive
            else (
                "Upper bound on false-positive rate, restricted to gold-curated "
                "PMIDs. Gold is a curator-selected subset, not paper-exhaustive, "
                "so 'extra' DB rows on gold PMIDs may still be true positives the "
                "curator omitted. "
            )
        )
        + (
            "counted_extra_on_gold_pmids restricts the denominator to extra rows "
            "carrying extracted counts."
            if paper_exhaustive
            else (
                "counted_extra_on_gold_pmids restricts that denominator to extra "
                "rows carrying extracted counts. These are extra-rows-relative-to-"
                "gold rates, NOT clean precision."
            )
        ),
    }


# =============================================================================
# OUTPUT GENERATION
# =============================================================================


def generate_outputs(
    results: List[ComparisonRow],
    outdir: Path,
    excel_path: Path,
    sqlite_path: Path,
    *,
    curated_pmids: Optional[set[str]] = None,
    paper_exhaustive: bool = False,
) -> Dict[str, Any]:
    """
    Generate all output files.

    Args:
        results: List of ComparisonRow objects
        outdir: Output directory
        excel_path: Path to input Excel file
        sqlite_path: Path to input SQLite file

    Returns:
        Summary statistics
    """
    outdir.mkdir(parents=True, exist_ok=True)

    # Convert results to DataFrame
    df = pd.DataFrame([asdict(r) for r in results])

    # Calculate summary statistics
    summary = {
        "input_files": {"excel": str(excel_path), "sqlite": str(sqlite_path)},
        "total_rows": len(results),
        "matched_exact": sum(1 for r in results if r.match_type == "exact"),
        "matched_fuzzy": sum(1 for r in results if r.match_type == "fuzzy"),
        "matched_cdna_bridge": sum(
            1 for r in results if r.match_type.endswith("_cdna_bridge")
        ),
        "unmatched": sum(1 for r in results if r.match_type == "none"),
        "missing_in_sqlite": sum(1 for r in results if r.missing_in_sqlite),
        "missing_in_excel": sum(1 for r in results if r.missing_in_excel),
        "count_mismatches": sum(1 for r in results if r.count_mismatch),
        "unique_pmids": len(set(r.pmid for r in results)),
        "recall": compute_recall_summary(results),
        "mae": compute_rows_mae(results),
        "count_error_end_to_end": compute_end_to_end_count_error(results),
        "precision": compute_precision_summary(
            results,
            curated_pmids=curated_pmids,
            paper_exhaustive=paper_exhaustive,
        ),
        "top_mismatches": [],
    }

    # Get top mismatches (by absolute diff)
    mismatched = [r for r in results if r.count_mismatch]
    mismatched.sort(
        key=lambda r: abs(r.carriers_diff or 0) + abs(r.affected_diff or 0),
        reverse=True,
    )
    summary["top_mismatches"] = [asdict(r) for r in mismatched[:20]]

    # Write full comparison CSV
    df.to_csv(outdir / "discrepancies.csv", index=False)
    logger.info(f"Wrote {outdir / 'discrepancies.csv'}")

    # Write missing_in_sqlite.csv
    missing_sqlite = df[df["missing_in_sqlite"]]
    if len(missing_sqlite) > 0:
        missing_sqlite.to_csv(outdir / "missing_in_sqlite.csv", index=False)
        logger.info(
            f"Wrote {outdir / 'missing_in_sqlite.csv'} ({len(missing_sqlite)} rows)"
        )

    # Write missing_in_excel.csv
    missing_excel = df[df["missing_in_excel"]]
    if len(missing_excel) > 0:
        missing_excel.to_csv(outdir / "missing_in_excel.csv", index=False)
        logger.info(
            f"Wrote {outdir / 'missing_in_excel.csv'} ({len(missing_excel)} rows)"
        )

        # Write the gold-PMID-restricted subset of unmatched DB rows for
        # manual adjudication. These are the rows that feed the
        # precision_vs_gold_pmids denominator (extra rows on gold PMIDs).
        gold_pmids = (
            {str(pmid).strip() for pmid in curated_pmids if str(pmid).strip()}
            if curated_pmids is not None
            else {r.pmid for r in results if not r.missing_in_excel and r.pmid}
        )
        extra_on_gold = missing_excel[missing_excel["pmid"].isin(gold_pmids)]
        if len(extra_on_gold) > 0:
            extra_on_gold.to_csv(
                outdir / "unmatched_db_rows_on_gold_pmids.csv", index=False
            )
            logger.info(
                f"Wrote {outdir / 'unmatched_db_rows_on_gold_pmids.csv'} "
                f"({len(extra_on_gold)} rows)"
            )

    # Write summary.json
    with open(outdir / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    logger.info(f"Wrote {outdir / 'summary.json'}")

    # Write markdown report
    write_markdown_report(results, summary, outdir / "report.md")
    logger.info(f"Wrote {outdir / 'report.md'}")

    return summary


def write_markdown_report(
    results: List[ComparisonRow], summary: Dict[str, Any], output_path: Path
) -> None:
    """Write a human-readable markdown report."""

    def fmt_recall(metric: Dict[str, Any]) -> str:
        recall = metric.get("recall")
        recall_text = "n/a" if recall is None else f"{recall:.1%}"
        return f"{metric.get('matched', 0)}/{metric.get('gold', 0)} ({recall_text})"

    lines = [
        "# Variant Comparison Report",
        "",
        "## Overview",
        "",
        f"- **Excel file**: `{summary['input_files']['excel']}`",
        f"- **SQLite file**: `{summary['input_files']['sqlite']}`",
        f"- **Total comparisons**: {summary['total_rows']}",
        f"- **Unique PMIDs**: {summary['unique_pmids']}",
        "",
        "## Match Summary",
        "",
        "| Metric | Count |",
        "|--------|-------|",
        f"| Exact matches | {summary['matched_exact']} |",
        f"| Fuzzy matches | {summary['matched_fuzzy']} |",
        f"| cDNA/protein bridge matches | {summary.get('matched_cdna_bridge', 0)} |",
        f"| Unmatched | {summary['unmatched']} |",
        f"| Missing in SQLite | {summary['missing_in_sqlite']} |",
        f"| Missing in Excel | {summary['missing_in_excel']} |",
        f"| Count mismatches | {summary['count_mismatches']} |",
        "",
    ]

    recall = summary.get("recall", {})
    if recall:
        lines.extend(
            [
                "## Recall",
                "",
                "| Dimension | Matched / Gold |",
                "|-----------|----------------|",
                f"| PMIDs | {fmt_recall(recall.get('pmids', {}))} |",
                f"| Variant rows | {fmt_recall(recall.get('variant_rows', {}))} |",
                f"| Unique variants | {fmt_recall(recall.get('unique_variants', {}))} |",
                f"| Patients/carriers | {fmt_recall(recall.get('patients', {}))} |",
                f"| Affected | {fmt_recall(recall.get('affected', {}))} |",
                f"| Unaffected | {fmt_recall(recall.get('unaffected', {}))} |",
                "",
            ]
        )

    matched_error = summary.get("mae", {})
    end_to_end_error = summary.get("count_error_end_to_end", {})
    if matched_error or end_to_end_error:

        def fmt_error(value: Any) -> str:
            return "n/a" if value is None else f"{value:.2f}"

        lines.extend(
            [
                "## Count Error (MAE / RMSE)",
                "",
                "End-to-end error treats missed or uncounted gold variants as "
                "an extracted count of zero. RMSE (sometimes called RMSD) "
                "weights large errors more heavily.",
                "",
                "| Dimension | Matched MAE | Matched RMSE | End-to-end MAE | End-to-end RMSE |",
                "|-----------|-------------|--------------|----------------|-----------------|",
            ]
        )
        for dimension in ("carriers", "affected", "unaffected"):
            matched = matched_error.get(dimension, {})
            end_to_end = end_to_end_error.get(dimension, {})
            lines.append(
                f"| {dimension.title()} | {fmt_error(matched.get('mae'))} | "
                f"{fmt_error(matched.get('rmse'))} | "
                f"{fmt_error(end_to_end.get('mae'))} | "
                f"{fmt_error(end_to_end.get('rmse'))} |"
            )
        lines.append("")

    precision = summary.get("precision", {})
    if precision:
        pvg = precision.get("precision_vs_gold_pmids")
        pvg_text = "n/a" if pvg is None else f"{pvg:.1%}"
        pcg = precision.get("precision_vs_counted_gold_pmids")
        pcg_text = "n/a" if pcg is None else f"{pcg:.1%}"
        lines.extend(
            [
                (
                    "## Paper-Exhaustive Precision"
                    if precision.get("paper_exhaustive")
                    else "## Precision (counted extras vs gold PMIDs)"
                ),
                "",
                (
                    "The raw gold-PMID rate is paper-exhaustive precision; explicit "
                    "NONE papers remain in its denominator. Counted-extra precision "
                    "is retained as a secondary count-bearing view."
                    if precision.get("paper_exhaustive")
                    else (
                        "Headline precision uses only count-bearing extra rows on "
                        "gold-curated PMIDs. The raw gold-PMID rate is a loose "
                        "false-positive upper bound dominated by zero-count variant "
                        "mentions."
                    )
                ),
                "",
                f"- Matched DB rows: {precision.get('matched_db', 0)}",
                f"- Counted extra DB rows on gold PMIDs: "
                f"{precision.get('counted_extra_on_gold_pmids', 0)}",
                f"- precision_vs_counted_gold_pmids: {pcg_text}",
                f"- {'Extra' if precision.get('paper_exhaustive') else 'Loose extra'} "
                f"DB rows on gold PMIDs: "
                f"{precision.get('extra_on_gold_pmids', 0)}",
                f"- {'paper-exhaustive' if precision.get('paper_exhaustive') else 'loose'} "
                f"precision_vs_gold_pmids: {pvg_text}",
                "",
            ]
        )
        by_layer = precision.get("by_source_layer") or {}
        if by_layer:
            lines.extend(
                [
                    "| Source layer | Matched DB rows | Extra rows | Counted extra rows | precision_vs_gold_pmids | precision_vs_counted_gold_pmids |",
                    "|--------------|-----------------|------------|--------------------|-------------------------|--------------------------------|",
                ]
            )
            for layer, block in sorted(by_layer.items()):
                layer_p = block.get("precision_vs_gold_pmids")
                layer_pc = block.get("precision_vs_counted_gold_pmids")
                lines.append(
                    f"| {layer} | {block.get('matched_db', 0)} | "
                    f"{block.get('extra_on_gold_pmids', 0)} | "
                    f"{block.get('counted_extra_on_gold_pmids', 0)} | "
                    f"{'n/a' if layer_p is None else f'{layer_p:.1%}'} | "
                    f"{'n/a' if layer_pc is None else f'{layer_pc:.1%}'} |"
                )
            lines.append("")

    # Top mismatches table
    if summary["count_mismatches"] > 0:
        lines.extend(
            [
                "## Top Count Mismatches",
                "",
                "| PMID | Excel Variant | SQLite Variant | Carriers (E/S/Δ) | Affected (E/S/Δ) |",
                "|------|---------------|----------------|------------------|------------------|",
            ]
        )

        mismatched = [r for r in results if r.count_mismatch]
        mismatched.sort(
            key=lambda r: abs(r.carriers_diff or 0) + abs(r.affected_diff or 0),
            reverse=True,
        )

        for r in mismatched[:50]:
            carriers = f"{r.excel_carriers_total or '-'}/{r.sqlite_carriers_total or '-'}/{r.carriers_diff or '-'}"
            affected = f"{r.excel_affected or '-'}/{r.sqlite_affected or '-'}/{r.affected_diff or '-'}"
            lines.append(
                f"| {r.pmid} | {r.excel_variant_raw[:30]} | {r.sqlite_variant_raw or '-'} | {carriers} | {affected} |"
            )

        lines.append("")

    # Missing in SQLite
    missing_sqlite = [r for r in results if r.missing_in_sqlite]
    if missing_sqlite:
        lines.extend(
            [
                "## Variants Missing in SQLite (Top 50)",
                "",
                "| PMID | Excel Variant |",
                "|------|---------------|",
            ]
        )
        for r in missing_sqlite[:50]:
            lines.append(f"| {r.pmid} | {r.excel_variant_raw} |")
        lines.append("")

    # Missing in Excel
    missing_excel = [r for r in results if r.missing_in_excel]
    if missing_excel:
        lines.extend(
            [
                "## Variants Missing in Excel (Top 50)",
                "",
                "| PMID | SQLite Variant |",
                "|------|----------------|",
            ]
        )
        for r in missing_excel[:50]:
            lines.append(f"| {r.pmid} | {r.sqlite_variant_raw} |")
        lines.append("")

    with open(output_path, "w") as f:
        f.write("\n".join(lines))


# =============================================================================
# CLI ENTRYPOINT
# =============================================================================


def load_mapping_file(mapping_path: Path) -> Dict[str, str]:
    """Load column mapping from JSON or YAML file."""
    with open(mapping_path, "r") as f:
        content = f.read()

    # Try JSON first
    try:
        return json.loads(content)
    except json.JSONDecodeError:
        pass

    # Try YAML
    if YAML_AVAILABLE:
        try:
            return yaml.safe_load(content)
        except yaml.YAMLError:
            pass

    raise ValueError(f"Cannot parse mapping file: {mapping_path}")


def main():
    """Main CLI entrypoint."""
    parser = argparse.ArgumentParser(
        description="Compare curated gold-standard variants against a GVF SQLite database",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic comparison
  python -m cli.compare_variants --excel curated.xlsx --sqlite KCNH2.db

  # Normalized recall CSVs are also supported
  python -m cli.compare_variants --excel gene_variant_fetcher_gold_standard/normalized/KCNQ1_recall_input.csv \\
      --sqlite KCNQ1.db

  # Fuzzy matching with lower threshold
  python -m cli.compare_variants --excel curated.xlsx --sqlite KCNH2.db \\
      --variant_match_mode fuzzy --fuzzy_threshold 0.80

  # Specify sheet and output directory
  python -m cli.compare_variants --excel curated.xlsx --sqlite KCNH2.db \\
      --sheet "Variants" --outdir ./results

  # Use explicit column mapping
  python -m cli.compare_variants --excel curated.xlsx --sqlite KCNH2.db \\
      --mapping column_map.yaml
""",
    )

    parser.add_argument(
        "--excel",
        "-e",
        type=Path,
        required=True,
        help="Path to Excel/CSV file with curated variant data",
    )

    parser.add_argument(
        "--sqlite",
        "-s",
        type=Path,
        required=True,
        help="Path to SQLite database (e.g., KCNH2.db)",
    )

    parser.add_argument(
        "--sheet",
        type=str,
        default=None,
        help="Excel sheet name (default: first sheet)",
    )

    parser.add_argument(
        "--outdir",
        "-o",
        type=Path,
        default=Path("./compare_out"),
        help="Output directory (default: ./compare_out)",
    )

    parser.add_argument(
        "--mapping",
        "-m",
        type=Path,
        default=None,
        help="JSON or YAML file with explicit column mappings",
    )

    parser.add_argument(
        "--variant_match_mode",
        choices=["exact", "fuzzy"],
        default="fuzzy",
        help="Variant matching mode (default: fuzzy for better cross-notation matching)",
    )

    parser.add_argument(
        "--fuzzy_threshold",
        type=float,
        default=0.80,
        help="Minimum similarity for fuzzy matching (default: 0.80 for better cross-notation matching)",
    )

    parser.add_argument(
        "--adjudication-overlay",
        type=Path,
        default=None,
        help=(
            "Optional path to a <GENE>_review_adjudications.csv overlay. When "
            "given, human adjudication verdicts (count corrections, "
            "false-positive/true-positive resolutions, exclusions) are folded "
            "into scoring. Omitted by default so scoring is unchanged."
        ),
    )

    parser.add_argument(
        "--trust-tier",
        choices=["trusted", "all"],
        default="trusted",
        help=(
            "Count projection to score: trusted (default) masks quarantined "
            "count fields but preserves variant identity; all reads raw counts."
        ),
    )

    parser.add_argument(
        "--log_level",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        default="INFO",
        help="Logging level (default: INFO)",
    )

    args = parser.parse_args()

    # Configure logging
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
    )

    # Validate inputs
    if not args.excel.exists():
        logger.error(f"Excel file not found: {args.excel}")
        return 1

    if not args.sqlite.exists():
        logger.error(f"SQLite file not found: {args.sqlite}")
        return 1

    # Load optional mapping
    column_mapping = None
    if args.mapping:
        if not args.mapping.exists():
            logger.error(f"Mapping file not found: {args.mapping}")
            return 1
        column_mapping = load_mapping_file(args.mapping)
        logger.info(f"Loaded column mapping: {column_mapping}")

    logger.info("=" * 80)
    logger.info("VARIANT COMPARISON TOOL")
    logger.info("=" * 80)
    logger.info(f"Excel: {args.excel}")
    logger.info(f"SQLite: {args.sqlite}")
    logger.info(f"Match mode: {args.variant_match_mode}")
    logger.info(f"Count trust projection: {args.trust_tier}")
    if args.variant_match_mode == "fuzzy":
        logger.info(f"Fuzzy threshold: {args.fuzzy_threshold}")
    logger.info("=" * 80)

    try:
        # Load Excel data
        excel_df, detected_columns = load_excel_data(
            args.excel, args.sheet, column_mapping
        )

        # Connect to SQLite
        conn = sqlite3.connect(f"file:{args.sqlite}?mode=ro", uri=True)
        logger.info(f"Connected to SQLite database: {args.sqlite}")

        # Introspect SQLite schema
        table_info = introspect_sqlite(conn)

        # Extract SQLite data
        sqlite_df = extract_sqlite_data(conn, table_info, trust_mode=args.trust_tier)
        conn.close()

        # Aggregate data
        excel_aggregated = aggregate_excel_data(excel_df, detected_columns)
        sqlite_aggregated = aggregate_sqlite_data(sqlite_df)

        # Compare
        results = compare_data(
            excel_aggregated,
            sqlite_aggregated,
            args.variant_match_mode,
            args.fuzzy_threshold,
        )

        # Fold in human adjudications when an overlay is explicitly provided.
        if args.adjudication_overlay:
            overlay = load_adjudication_overlay(args.adjudication_overlay)
            logger.info(
                "Applying adjudication overlay %s (%d entries)",
                args.adjudication_overlay,
                len(overlay),
            )
            results = apply_adjudication_overlay(results, overlay)

        # Generate outputs
        summary = generate_outputs(results, args.outdir, args.excel, args.sqlite)

        # Print summary
        logger.info("=" * 80)
        logger.info("COMPARISON COMPLETE")
        logger.info("=" * 80)
        logger.info(f"Total rows: {summary['total_rows']}")
        logger.info(f"Exact matches: {summary['matched_exact']}")
        logger.info(f"Fuzzy matches: {summary['matched_fuzzy']}")
        logger.info(f"Missing in SQLite: {summary['missing_in_sqlite']}")
        logger.info(f"Missing in Excel: {summary['missing_in_excel']}")
        logger.info(f"Count mismatches: {summary['count_mismatches']}")
        logger.info(f"Output directory: {args.outdir}")
        logger.info("=" * 80)

        return 0

    except Exception as e:
        logger.error(f"Comparison failed: {e}")
        import traceback

        traceback.print_exc()
        return 1


if __name__ == "__main__":
    import sys

    sys.exit(main())
