"""Unit tests for the source-only Hybrid Router (Lane 3A + Lane 3B)."""

from __future__ import annotations

import hashlib
from pathlib import Path

from pipeline.whole_paper_hybrid import (
    LANE_DETERMINISTIC_TABLE,
    LANE_WHOLE_PAPER_READER,
    HybridRouterConfig,
    route_and_prepare_paper,
    select_extraction_lane,
)


def _make_markdown_catalog(n_rows: int, *, include_counts: bool = True) -> str:
    header = (
        "# Large Compendium of Confirmed LQT1 Cases\n\n"
        "Table 1. KCNQ1 variants in confirmed LQT1 cases.\n"
        "| Protein | cDNA | Cases |\n|---|---|---|\n"
        if include_counts
        else "# Large Compendium of KCNQ1 Variants\n\n"
        "Table 1. KCNQ1 variants observed.\n"
        "| Protein | cDNA |\n|---|---|\n"
    )
    rows = []
    for i in range(1, n_rows + 1):
        pos = 100 + i
        if include_counts:
            rows.append(f"| p.Ala{pos}Val | c.{pos * 3}C>T | {(i % 4) + 1} |")
        else:
            rows.append(f"| p.Ala{pos}Val | c.{pos * 3}C>T |")
    return header + "\n".join(rows) + "\n"


def test_standard_size_packet_routes_to_whole_paper_reader() -> None:
    text = _make_markdown_catalog(40, include_counts=True)
    decision, parsed = select_extraction_lane(
        "KCNQ1",
        text,
        source_bytes=len(text.encode()),
        config=HybridRouterConfig(large_packet_bytes=1_000_000),
    )
    assert decision.lane == LANE_WHOLE_PAPER_READER
    assert decision.reason == "packet_within_standard_context"
    assert parsed == []


def test_large_packet_with_explicit_count_table_takes_deterministic_fast_path(
    tmp_path: Path,
) -> None:
    text = _make_markdown_catalog(35, include_counts=True)
    # Pad packet over large_packet_bytes threshold with neutral supplement prose.
    padded = text + "\n## Appendix\n" + ("Additional methods notes. " * 2000)
    src = tmp_path / "32893267_FULL_CONTEXT.md"
    src.write_text(padded, encoding="utf-8")

    cfg = HybridRouterConfig(
        large_packet_bytes=20_000,
        min_table_variants=30,
        min_explicit_carrier_share=0.75,
    )
    doc, audit = route_and_prepare_paper(
        "KCNQ1",
        "32893267",
        src,
        reader_result=None,  # Must succeed with $0 / no LLM reader!
        config=cfg,
    )
    assert audit["routing"]["lane"] == LANE_DETERMINISTIC_TABLE
    assert audit["llm_call_avoided"] is True
    assert len(doc["variants"]) >= 30
    assert doc["extraction_metadata"]["model_used"] == "deterministic_markdown_table"
    # Table-cohort phenotype derivation should populate affected for confirmed LQT1 cases.
    first = doc["variants"][0]
    assert first["penetrance_data"]["total_carriers_observed"] >= 1
    assert (
        first["penetrance_data"]["affected_count"]
        == (first["penetrance_data"]["total_carriers_observed"])
    )


def test_large_packet_without_explicit_carrier_counts_falls_back_to_reader(
    tmp_path: Path,
) -> None:
    text = _make_markdown_catalog(35, include_counts=False)
    padded = text + "\n## Appendix\n" + ("Additional methods notes. " * 2000)
    src = tmp_path / "28404607_FULL_CONTEXT.md"
    raw = padded.encode("utf-8")
    src.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()

    cfg = HybridRouterConfig(
        large_packet_bytes=20_000,
        min_table_variants=30,
        min_explicit_carrier_share=0.75,
    )
    reader_result = {
        "gene": "KCNQ1",
        "pmid": "28404607",
        "request_binding": {"source_sha256": sha, "requested_model": "gpt-6.2-sol"},
        "variants": [
            {
                "variant": "p.Ala101Val",
                "protein_notation": "p.Ala101Val",
                "cdna_notation": "c.303C>T",
                "carriers": None,
                "affected": None,
                "unaffected": None,
                "evidence_quote": "| p.Ala101Val | c.303C>T |",
                "source_location": "Table 1, row 1",
                "count_evidence": {},
            }
        ],
    }
    doc, audit = route_and_prepare_paper(
        "KCNQ1",
        "28404607",
        src,
        reader_result=reader_result,
        config=cfg,
    )
    assert audit["routing"]["lane"] == LANE_WHOLE_PAPER_READER
    assert audit["routing"]["reason"] == "large_packet_missing_explicit_carrier_counts"
    assert audit["llm_call_avoided"] is False
    assert len(doc["variants"]) == 1


def test_large_packet_with_only_evs_table_does_not_short_circuit() -> None:
    header = (
        "# Arrhythmia Study\n\n"
        "Table 2. Nonsynonymous changes observed in EVS one to five times.\n"
        "| Protein | cDNA | EVS count |\n|---|---|---|\n"
    )
    rows = [f"| p.Ala{200 + i}Val | c.{(200 + i) * 3}C>T | 2 |" for i in range(40)]
    text = header + "\n".join(rows) + "\n" + ("Padding text. " * 2000)

    decision, _ = select_extraction_lane(
        "RYR2",
        text,
        source_bytes=len(text.encode()),
        config=HybridRouterConfig(large_packet_bytes=10_000, min_table_variants=30),
    )
    assert decision.lane == LANE_WHOLE_PAPER_READER
    assert decision.parsed_table_variants == 0
    assert decision.reason == "large_packet_insufficient_table_variants"


def test_deterministic_fast_path_preserves_explicit_cases_columns_beside_gnomad_caption(
    tmp_path: Path,
) -> None:
    header = (
        "# Large Compendium of KCNQ1 Variants Compared with gnomAD Controls\n\n"
        "Table 1. KCNQ1 variants in LQT1 cases compared with gnomAD controls.\n"
        "| Protein | cDNA | Cases-Europe | Cases-Japan | gnomAD_FAF |\n"
        "|---|---|---|---|---|\n"
    )
    rows = [
        f"| p.Ala{100 + i}Val | c.{(100 + i) * 3}C>T | 2 | 1 | 0.00001 |"
        for i in range(1, 36)
    ]
    padded = header + "\n".join(rows) + "\n" + ("Additional text. " * 2000)
    src = tmp_path / "32893267_FULL_CONTEXT.md"
    src.write_text(padded, encoding="utf-8")

    cfg = HybridRouterConfig(large_packet_bytes=20_000, min_table_variants=30)
    doc, audit = route_and_prepare_paper(
        "KCNQ1", "32893267", src, reader_result=None, config=cfg
    )
    assert audit["routing"]["lane"] == LANE_DETERMINISTIC_TABLE
    assert audit["llm_call_avoided"] is True
    first = doc["variants"][0]
    assert first["penetrance_data"]["total_carriers_observed"] == 3
    assert first["penetrance_data"]["affected_count"] == 3
    assert first["count_provenance"]["affected_count_type"] == "case"
