"""Unit tests for P0/P1 fixes:
1. Markdown backslash escape unescaping in whole_paper_adapter quote grounding
2. Arithmetic closure guard in count_repair.adopt_figure_counts (with uncertain_count)
3. gnomAD global/popmax AF population into vf_enrichment
4. Gene-agnostic MAF & control-arm polymorphism trust-gate policies (tg11)
5. Lossless Markdown big-table & Excel-banner compaction
"""

from __future__ import annotations

import json
import sqlite3
import subprocess
import sys
from pathlib import Path

from pipeline.count_repair import adopt_figure_counts, apply_count_repair
from pipeline.packet_compaction import compact_markdown_tables
from pipeline.trust_gate import (
    _fields_masked_by,
    apply_trust_gate,
    evaluate_fact,
    rule_version,
)
from pipeline.whole_paper_adapter import normalize_for_quote_match, quoted_in_packet

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_quote_grounding_unescapes_markdown_backslashes():
    source_md = (
        "| c127C>T | 2 | pArg43\\* | Loss of function | 1 |\n"
        "| c268del | 2 | pGln90Trpfs\\*14 | Loss of function | 1 |\n"
        "| c3207\\_3211dup | 17 | pGlu1071Glyfs\\*76 | Loss of function | 1 |\n"
    )
    norm_packet = normalize_for_quote_match(source_md)
    assert quoted_in_packet(
        "| c127C>T | 2 | pArg43* | Loss of function | 1 |", norm_packet
    )
    assert quoted_in_packet(
        "| c268del | 2 | pGln90Trpfs*14 | Loss of function | 1 |", norm_packet
    )
    assert quoted_in_packet(
        "| c3207_3211dup | 17 | pGlu1071Glyfs*76 | Loss of function | 1 |", norm_packet
    )
    assert not quoted_in_packet(
        "| c9999G>A | 99 | pFake999* | Loss of function | 1 |", norm_packet
    )


def test_adopt_figure_counts_refuses_closure_breaking_fills():
    notes = json.dumps({"context": "pedigree patients", "affected": 1, "unaffected": 3})
    # Existing carriers=1 would become 1+3=4 > 1 -> refuse to adopt!
    assert (
        adopt_figure_counts(
            {"carriers": 1, "affected": None, "unaffected": None, "uncertain": None},
            notes,
            "llm_text+figure",
        )
        == {}
    )
    # Existing carriers=4, affected=1, uncertain=3 + figure unaffected=3 -> 1+3+3=7 > 4 -> refuse!
    assert (
        adopt_figure_counts(
            {"carriers": 4, "affected": 1, "unaffected": None, "uncertain": 3},
            notes,
            "llm_text+figure",
        )
        == {}
    )
    # Consistent fill (carriers=4, affected=1, uncertain=0 + figure unaffected=3 -> 1+3=4 <= 4) -> adopt!
    assert adopt_figure_counts(
        {"carriers": 4, "affected": 1, "unaffected": None, "uncertain": 0},
        notes,
        "llm_text,figure",
    ) == {"unaffected": 3}
    # All-null row adopts normally
    assert adopt_figure_counts(
        {"carriers": None, "affected": None, "unaffected": None, "uncertain": None},
        notes,
        "figure",
    ) == {"affected": 1, "unaffected": 3}


def test_trust_gate_asymmetric_gnomad_and_control_arm_policies():
    # 1. BA1 (>=5% popmax) in case-control/population table masks all 4 fields
    reasons_cc = evaluate_fact(
        {"carriers": 172, "affected": 21, "unaffected": 102, "uncertain": 49},
        {"unaffected_count_type": "unaffected_control"},
        gnomad_af_popmax=0.339,
        maf_policy="asymmetric_gnomad",
    )
    assert "common_polymorphism_ba1" in reasons_cc
    assert "control_arm_polymorphism" in reasons_cc
    assert set(_fields_masked_by("common_polymorphism_ba1")) == {
        "total_carriers",
        "affected",
        "unaffected",
        "uncertain",
    }

    # 2. BA1 (>=5% popmax) on a direct clinical case-only row preserves affected!
    reasons_case = evaluate_fact(
        {"carriers": 5, "affected": 5, "unaffected": None, "uncertain": None},
        {"affected_count_type": "case"},
        gnomad_af_popmax=0.0826,
        maf_policy="asymmetric_gnomad",
    )
    assert "common_polymorphism_ba1_unaffected" in reasons_case
    assert "common_polymorphism_ba1" not in reasons_case
    masked = set(_fields_masked_by("common_polymorphism_ba1_unaffected"))
    assert "affected" not in masked
    assert {"total_carriers", "unaffected", "uncertain"} == masked

    # 3. BS1 (1%-5% popmax) with large unaffected (>=10) masks ONLY unaffected, keeps affected & carriers
    reasons_bs1 = evaluate_fact(
        {"carriers": 45, "affected": 3, "unaffected": 42, "uncertain": None},
        {"affected_count_type": "case"},
        gnomad_af_popmax=0.0485,
        maf_policy="asymmetric_gnomad",
    )
    assert "common_polymorphism_bs1_unaffected" in reasons_bs1
    assert _fields_masked_by("common_polymorphism_bs1_unaffected") == ("unaffected",)

    # 4. Unindexed control-arm SNP (gnomad_af_popmax=None, unaffected_control=80) caught!
    reasons_unidx = evaluate_fact(
        {"carriers": 159, "affected": 29, "unaffected": 80, "uncertain": 50},
        {"unaffected_count_type": "unaffected_control"},
        gnomad_af_popmax=None,
        maf_policy="asymmetric_gnomad",
    )
    assert "control_arm_polymorphism" in reasons_unidx
    # No gnomAD frequency means no population denominator either, so the case
    # count cannot stay trusted while the control count is masked.
    assert set(_fields_masked_by("control_arm_polymorphism")) == {
        "total_carriers",
        "affected",
        "unaffected",
        "uncertain",
    }

    # 5. Rare variant (<1% popmax) stays completely clean
    reasons_rare = evaluate_fact(
        {"carriers": 12, "affected": 8, "unaffected": 4, "uncertain": 0},
        {"carriers_count_type": "per_variant_carrier"},
        gnomad_af_popmax=0.0005,
        maf_policy="asymmetric_gnomad",
    )
    assert reasons_rare == []

    # 6. Policy 'off' disables all MAF & control-arm rules
    assert (
        evaluate_fact(
            {"carriers": 159, "affected": 29, "unaffected": 80, "uncertain": 50},
            {"unaffected_count_type": "unaffected_control"},
            gnomad_af_popmax=0.339,
            maf_policy="off",
        )
        == []
    )

    # 7. rule_version changes deterministically with policy
    v_asym = rule_version(maf_policy="asymmetric_gnomad")
    v_strict = rule_version(maf_policy="ba1_strict")
    v_off = rule_version(maf_policy="off")
    assert v_asym.startswith("tg11-")
    assert len({v_asym, v_strict, v_off}) == 3


def test_vf_enrichment_and_trust_gate_end_to_end_popmax_af(tmp_path):
    # Create minimal mock variantFeatures DB with annotations_population
    vf_db = tmp_path / "vf.db"
    vcon = sqlite3.connect(str(vf_db))
    vcon.executescript(
        """
        CREATE TABLE variant_consequences(
            variant_id INTEGER, transcript_id TEXT, gene_symbol TEXT,
            hgvs_c TEXT, hgvs_p TEXT, aa_pos INTEGER, aa_ref TEXT, aa_alt TEXT,
            consequence TEXT, is_canonical INTEGER, is_mane_select INTEGER
        );
        CREATE TABLE annotations_pathogenicity(variant_id INTEGER, predictor TEXT, score REAL);
        CREATE TABLE annotations_population(
            variant_id INTEGER, dataset TEXT, pop TEXT, af REAL, ac INTEGER, an INTEGER
        );
        INSERT INTO variant_consequences VALUES
            (101, 'NM_001', 'SCN5A', 'c.3308C>A', 'p.Ser1103Tyr', 1103, 'S', 'Y', 'missense_variant', 1, 1),
            (102, 'NM_001', 'SCN5A', 'c.100G>A', 'p.Arg34His', 34, 'R', 'H', 'missense_variant', 1, 1);
        INSERT INTO annotations_population VALUES
            (101, 'gnomad_exomes_v4', 'all', 0.0226, 1000, 44000),
            (101, 'gnomad_exomes_v4', 'afr', 0.0826, 800, 9600),
            (101, 'gnomad_exomes_v4', 'tiny', 0.5000, 1, 2),
            (102, 'gnomad_exomes_v4', 'all', 0.0001, 5, 50000);
        """
    )
    vcon.commit()
    vcon.close()

    # Create minimal GVF run DB
    run_db = tmp_path / "SCN5A.db"
    rcon = sqlite3.connect(str(run_db))
    rcon.executescript(
        """
        CREATE TABLE variants(variant_id INTEGER PRIMARY KEY, gene_symbol TEXT, protein_notation TEXT, cdna_notation TEXT);
        CREATE TABLE variant_papers(variant_id INTEGER, pmid TEXT, source_layer TEXT, source_location TEXT, count_provenance TEXT);
        CREATE TABLE extraction_metadata(extraction_id INTEGER PRIMARY KEY, pmid TEXT, study_design TEXT, ascertainment TEXT, study_type TEXT, cohort_source TEXT, population TEXT, source_file TEXT);
        CREATE TABLE penetrance_data(
            penetrance_id INTEGER PRIMARY KEY, variant_id INTEGER, pmid TEXT,
            total_carriers_observed INTEGER, affected_count INTEGER, unaffected_count INTEGER, uncertain_count INTEGER,
            carriers_role TEXT, affected_role TEXT, unaffected_role TEXT
        );
        INSERT INTO variants VALUES (1, 'SCN5A', 'S1103Y', NULL), (2, 'SCN5A', 'R34H', NULL);
        INSERT INTO variant_papers VALUES (1, '24332150', 'llm_text', 'Results', '{}'), (2, '24332150', 'llm_text', 'Results', '{}');
        INSERT INTO extraction_metadata VALUES (1, '24332150', NULL, NULL, NULL, NULL, NULL, NULL);
        INSERT INTO penetrance_data VALUES
            (1, 1, '24332150', 690, NULL, NULL, NULL, 'per_variant_carrier', NULL, NULL),
            (2, 2, '24332150', 4, 3, 1, 0, 'per_variant_carrier', 'case', 'per_variant_carrier');
        """
    )
    rcon.commit()
    rcon.close()

    proc = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "enrich_from_variantfeatures.py"),
            "--gene",
            "SCN5A",
            "--db",
            str(run_db),
            "--vf",
            str(vf_db),
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr

    rcon = sqlite3.connect(str(run_db))
    af_row = rcon.execute(
        "SELECT gnomad_af_global, gnomad_af_popmax, gnomad_popmax_pop FROM vf_enrichment WHERE variant_id=1"
    ).fetchone()
    rcon.close()
    assert abs(af_row[0] - 0.0226) < 1e-6
    assert abs(af_row[1] - 0.0826) < 1e-6  # AN=2 tiny pop (0.50) ignored!
    assert af_row[2] == "afr"

    stats = apply_trust_gate(run_db, maf_policy="asymmetric_gnomad")
    assert stats["quarantine"] == 1
    assert stats["trusted"] == 1
    assert stats["by_reason"].get("common_polymorphism_ba1") == 1


def test_compact_markdown_tables_lossless_on_banners_and_padding():
    banner = "| Title |" + "   |" * 500 + "\n"
    header = "| Variant        | Carriers       | Affected       |\n"
    sep = "|----------------|----------------|----------------|\n"
    row = "| p.Arg1622Gln   | 12             | 8              |\n"
    prose = "Ordinary prose line untouched.\n"
    raw = banner + header + sep + row + prose
    compacted, stats = compact_markdown_tables(raw)
    assert stats["compacted_bytes"] < stats["original_bytes"] * 0.2
    assert "| Title |" in compacted
    assert "| p.Arg1622Gln | 12 | 8 |" in compacted
    assert prose in compacted
