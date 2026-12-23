"""Source-only Hybrid Router uniting $0 mega-table parsing with whole-paper reading.

Both lanes emit GVF's canonical extraction schema and converge into the exact
same downstream SQLite + VariantFeatures + somatic + trust-gate pipeline:

* **Lane 3A (``deterministic_table``, $0)**: triggered strictly on gold-free,
  source-only properties when a packet is a large/long-context compendium
  (``source_bytes >= large_packet_bytes`` or
  ``estimated_tokens >= long_context_token_threshold``) AND GVF's deterministic
  Markdown-table parser (with external-database exclusion) yields at least
  ``min_table_variants`` target-gene variants with explicit per-variant carrier
  counts on at least ``min_explicit_carrier_share`` of rows.  Runs GVF's
  code-owned ``derive_table_cohort_phenotype_counts`` plus the standard
  specificity/nonhuman/phenotype guards.
* **Lane 3B (``whole_paper_reader``)**: all other admitted packets (normal
  clinical papers, prose/case series, referral catalogues with complex legacy
  notations, implicit-count compendia without explicit carrier columns, and
  tables rejected by the external-DB filter) flow through the whole-paper
  reader and Gate 2 adapter (``pipeline.whole_paper_adapter``).
"""

from __future__ import annotations

import copy
import hashlib
import re
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

from pipeline.steps import (
    _apply_nonhuman_clinical_count_guard,
    _apply_phenotype_count_guard,
)
from pipeline.table_cohort_phenotype import derive_table_cohort_phenotype_counts
from pipeline.target_gene_specificity import apply_target_gene_specificity
from pipeline.whole_paper_adapter import (
    _extract_title_from_packet,
    adapt_whole_paper_result,
)
from utils.source_text import normalize_source_text

LANE_DETERMINISTIC_TABLE = "deterministic_table"
LANE_WHOLE_PAPER_READER = "whole_paper_reader"

_EXPLICIT_CASE_HEADER_RE = re.compile(
    r"\b(?:cases?|affected|symptomatic)\b", re.IGNORECASE
)
_EXCLUDED_CASE_HEADER_RE = re.compile(
    r"\b(?:controls?|unaffected|healthy|asymptomatic|alleles?|frequency|"
    r"maf|gnomad|exac|evs|patients?|probands?|carriers?|individuals?|subjects?)\b",
    re.IGNORECASE,
)


def _column_explicitly_counts_cases(label: str) -> bool:
    """True when every sub-column in a parser-bound header explicitly names cases/affected."""
    parts = [p.strip() for p in re.split(r"[;,]+", label or "") if p.strip()]
    if not parts:
        return False
    return all(
        bool(_EXPLICIT_CASE_HEADER_RE.search(part))
        and not bool(_EXCLUDED_CASE_HEADER_RE.search(part))
        for part in parts
    )


@dataclass(frozen=True)
class HybridRouterConfig:
    """Strictly source-only thresholds for the Lane 3A deterministic fast path."""

    large_packet_bytes: int = 1_000_000
    long_context_token_threshold: int = 200_000
    min_table_variants: int = 30
    min_explicit_carrier_share: float = 0.50
    enable_deterministic_fast_path: bool = True


@dataclass(frozen=True)
class LaneDecision:
    """Auditable routing decision for one (gene, pmid) source packet."""

    lane: str
    reason: str
    source_bytes: int
    estimated_tokens: int
    parsed_table_variants: int
    explicit_carrier_variants: int
    explicit_carrier_share: float

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


def _has_explicit_carrier_count(variant: Mapping[str, Any]) -> bool:
    """True when the deterministic parser extracted a non-negative integer carrier count."""
    pdata = variant.get("penetrance_data")
    if isinstance(pdata, Mapping):
        val = pdata.get("total_carriers_observed")
        if isinstance(val, int) and not isinstance(val, bool) and val >= 0:
            return True
    patients = variant.get("patients")
    if isinstance(patients, Mapping):
        val = patients.get("count")
        if isinstance(val, int) and not isinstance(val, bool) and val >= 0:
            return True
    return False


def _variant_dedup_key(variant: Mapping[str, Any]) -> tuple[str, str, str]:
    return (
        str(variant.get("protein_notation") or "").strip().lower(),
        str(variant.get("cdna_notation") or "").strip().lower(),
        str(variant.get("source_notation") or variant.get("variant") or "")
        .strip()
        .lower(),
    )


def _unique_carrier_coverage(
    variants: Sequence[Mapping[str, Any]],
) -> tuple[int, int, float]:
    """Count unique parsed variants and how many have at least one explicit carrier row."""
    has_carrier_by_key: dict[tuple[str, str, str], bool] = {}
    for v in variants:
        key = _variant_dedup_key(v)
        if not any(key):
            continue
        has_carrier_by_key[key] = has_carrier_by_key.get(
            key, False
        ) or _has_explicit_carrier_count(v)
    n_unique = len(has_carrier_by_key)
    n_with_carriers = sum(has_carrier_by_key.values())
    share = (n_with_carriers / n_unique) if n_unique else 0.0
    return n_unique, n_with_carriers, share


def _parse_markdown_tables(source_text: str, gene: str) -> list[dict[str, Any]]:
    from pipeline.extraction import ExpertExtractor

    extractor = ExpertExtractor()
    normalized = normalize_source_text(source_text)
    raw_variants = list(extractor._parse_markdown_table_variants(normalized, gene))
    return [v for v in raw_variants if not extractor._secondary_study_table_reason(v)]


def select_extraction_lane(
    gene: str,
    source_text: str,
    *,
    source_bytes: Optional[int] = None,
    estimated_tokens: Optional[int] = None,
    config: HybridRouterConfig = HybridRouterConfig(),
    parsed_variants: Optional[Sequence[Mapping[str, Any]]] = None,
) -> tuple[LaneDecision, list[dict[str, Any]]]:
    """Choose Lane 3A ($0 deterministic mega-table) or Lane 3B (whole-paper reader)."""
    size_bytes = (
        source_bytes
        if source_bytes is not None
        else len(source_text.encode("utf-8", errors="replace"))
    )
    est_tokens = estimated_tokens if estimated_tokens is not None else (size_bytes // 4)

    if not config.enable_deterministic_fast_path:
        return (
            LaneDecision(
                lane=LANE_WHOLE_PAPER_READER,
                reason="deterministic_fast_path_disabled",
                source_bytes=size_bytes,
                estimated_tokens=est_tokens,
                parsed_table_variants=0,
                explicit_carrier_variants=0,
                explicit_carrier_share=0.0,
            ),
            [],
        )

    is_large = (
        size_bytes >= config.large_packet_bytes
        or est_tokens >= config.long_context_token_threshold
    )
    if not is_large:
        return (
            LaneDecision(
                lane=LANE_WHOLE_PAPER_READER,
                reason="packet_within_standard_context",
                source_bytes=size_bytes,
                estimated_tokens=est_tokens,
                parsed_table_variants=0,
                explicit_carrier_variants=0,
                explicit_carrier_share=0.0,
            ),
            [],
        )

    variants = (
        [dict(v) for v in parsed_variants]
        if parsed_variants is not None
        else _parse_markdown_tables(source_text, gene)
    )
    n_unique, n_carriers, share = _unique_carrier_coverage(variants)

    if n_unique < config.min_table_variants:
        return (
            LaneDecision(
                lane=LANE_WHOLE_PAPER_READER,
                reason="large_packet_insufficient_table_variants",
                source_bytes=size_bytes,
                estimated_tokens=est_tokens,
                parsed_table_variants=n_unique,
                explicit_carrier_variants=n_carriers,
                explicit_carrier_share=round(share, 4),
            ),
            variants,
        )

    if share < config.min_explicit_carrier_share:
        return (
            LaneDecision(
                lane=LANE_WHOLE_PAPER_READER,
                reason="large_packet_missing_explicit_carrier_counts",
                source_bytes=size_bytes,
                estimated_tokens=est_tokens,
                parsed_table_variants=n_unique,
                explicit_carrier_variants=n_carriers,
                explicit_carrier_share=round(share, 4),
            ),
            variants,
        )

    return (
        LaneDecision(
            lane=LANE_DETERMINISTIC_TABLE,
            reason="large_packet_clean_count_table",
            source_bytes=size_bytes,
            estimated_tokens=est_tokens,
            parsed_table_variants=n_unique,
            explicit_carrier_variants=n_carriers,
            explicit_carrier_share=round(share, 4),
        ),
        variants,
    )


def build_deterministic_table_extraction(
    gene: str,
    pmid: str,
    variants: Sequence[Mapping[str, Any]],
    *,
    source_path: Path,
    source_text: str,
    source_sha256: str,
    title: Optional[str] = None,
    disease: Optional[str] = None,
    run_guards: bool = True,
) -> dict[str, Any]:
    """Package deterministic Markdown-table variants into GVF's canonical schema."""
    gene = gene.upper()
    paper_title = title or _extract_title_from_packet(source_text) or f"Paper {pmid}"
    prepared: list[dict[str, Any]] = []
    for raw in variants:
        item = copy.deepcopy(dict(raw))
        item["gene_symbol"] = gene
        item.setdefault("source_layer", "regex_table")
        if not item.get("key_quotes") and item.get("evidence_quote"):
            item["key_quotes"] = [item["evidence_quote"]]
        prepared.append(item)

    extracted: dict[str, Any] = {
        "paper_metadata": {
            "pmid": str(pmid),
            "title": paper_title,
            "gene_symbol": gene,
        },
        "variants": prepared,
        "extraction_metadata": {
            "total_variants_found": len(prepared),
            "source_type": "fulltext",
            "abstract_only": False,
            "source_file": str(source_path),
            "source_sha256": source_sha256,
            "model_used": "deterministic_markdown_table",
            "hybrid_lane": LANE_DETERMINISTIC_TABLE,
        },
    }

    extracted = derive_table_cohort_phenotype_counts(
        extracted,
        source_text,
        gene_symbol=gene,
        disease=disease,
        title=paper_title,
        enabled=True,
        allow_paper_tier=False,
        allow_title_tier=True,
    )
    # Preserve explicit parser-bound ``Cases`` / ``Affected`` columns even when
    # the table caption mentions a comparative frequency database (e.g. gnomAD
    # controls) that causes caption-level cohort projection to abstain.
    for variant in extracted.get("variants") or []:
        pdata = variant.get("penetrance_data") or {}
        prov = variant.get("count_provenance")
        if not isinstance(prov, dict):
            continue
        carriers = pdata.get("total_carriers_observed")
        affected = pdata.get("affected_count")
        unaffected = pdata.get("unaffected_count")
        aff_col = str(prov.get("affected_column_label") or "").strip()
        if (
            isinstance(carriers, int)
            and carriers > 0
            and affected == carriers
            and unaffected is None
            and prov.get("affected_count_type") in {None, "", "per_variant_carrier"}
            and _column_explicitly_counts_cases(aff_col)
        ):
            prov["affected_count_type"] = "case"
    if run_guards and extracted.get("variants"):
        apply_target_gene_specificity(
            extracted, gene_symbol=gene, source_text=source_text
        )
        _apply_nonhuman_clinical_count_guard(extracted, source_text=source_text)
        guard_source = source_text if len(source_text) <= 500_000 else ""
        _apply_phenotype_count_guard(
            extracted, source_text=guard_source, disease=disease
        )
    return extracted


def route_and_prepare_paper(
    gene: str,
    pmid: str,
    source_path: Path,
    *,
    reader_result: Optional[Mapping[str, Any]] = None,
    source_bytes: Optional[bytes] = None,
    title: Optional[str] = None,
    disease: Optional[str] = None,
    estimated_tokens: Optional[int] = None,
    config: HybridRouterConfig = HybridRouterConfig(),
    parsed_variants: Optional[Sequence[Mapping[str, Any]]] = None,
    **adapter_kwargs: Any,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Route one packet to Lane 3A ($0 table) or Lane 3B (whole-paper reader -> Gate 2)."""
    raw_bytes = source_bytes if source_bytes is not None else source_path.read_bytes()
    source_sha = hashlib.sha256(raw_bytes).hexdigest()
    source_text = raw_bytes.decode("utf-8-sig", errors="replace")

    decision, table_variants = select_extraction_lane(
        gene,
        source_text,
        source_bytes=len(raw_bytes),
        estimated_tokens=estimated_tokens,
        config=config,
        parsed_variants=parsed_variants,
    )

    if decision.lane == LANE_DETERMINISTIC_TABLE:
        doc = build_deterministic_table_extraction(
            gene,
            pmid,
            table_variants,
            source_path=source_path,
            source_text=source_text,
            source_sha256=source_sha,
            title=title,
            disease=disease,
            run_guards=adapter_kwargs.get("run_guards", True),
        )
        audit = {
            "gene": gene.upper(),
            "pmid": str(pmid),
            "routing": decision.as_dict(),
            "llm_call_avoided": True,
            "adapted_rows": len(doc.get("variants") or []),
            "table_cohort_derivation": (
                doc.get("extraction_metadata", {}).get(
                    "table_cohort_phenotype_derivation", {}
                )
            ),
        }
        return doc, audit

    if reader_result is None:
        raise ValueError(
            f"PMID {pmid} routed to {LANE_WHOLE_PAPER_READER} ({decision.reason}) "
            "but no whole-paper reader_result was supplied"
        )
    doc, adapter_audit = adapt_whole_paper_result(
        reader_result,
        source_path=source_path,
        source_bytes=raw_bytes,
        title=title,
        disease=disease,
        **adapter_kwargs,
    )
    doc.setdefault("extraction_metadata", {})["hybrid_lane"] = LANE_WHOLE_PAPER_READER
    audit = {
        **adapter_audit,
        "routing": decision.as_dict(),
        "llm_call_avoided": False,
    }
    return doc, audit
