"""Unit tests for the Gate 2 whole-paper adapter and SQLite/trust-gate load."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from benchmarks.codex_paper_eval import db_to_predictions
from pipeline.whole_paper_adapter import (
    DORMANT_V1_TRUST_RULES,
    adapt_whole_paper_result,
    find_cross_gene_quote_collisions,
    load_and_gate_gene,
    map_variant_notations,
    quoted_in_packet,
)


def _write_source(tmp_path: Path, name: str, text: str) -> tuple[Path, str]:
    path = tmp_path / name
    raw = text.encode("utf-8")
    path.write_bytes(raw)
    return path, hashlib.sha256(raw).hexdigest()


class TestQuoteGroundingAndExternalDb:
    def test_rejects_ungrounded_identity_and_nulls_ungrounded_count(
        self, tmp_path: Path
    ) -> None:
        packet = (
            "# Clinical Study of KCNH2 Variants\n\n"
            "## Results\n"
            "We identified p.Arg582Cys (c.1744C>T) in 3 patients; 2 had LQTS and 1 was unaffected.\n"
        )
        src, sha = _write_source(tmp_path, "1001_FULL_CONTEXT.md", packet)
        raw_result = {
            "gene": "KCNH2",
            "pmid": "1001",
            "study_type": "Clinical cohort",
            "request_binding": {"source_sha256": sha, "requested_model": "gpt-6.2-sol"},
            "variants": [
                {
                    "variant": "p.Arg582Cys",
                    "protein_notation": "p.Arg582Cys",
                    "cdna_notation": "c.1744C>T",
                    "carriers": 3,
                    "affected": 2,
                    "unaffected": 1,
                    "uncertain": 0,
                    "evidence_quote": "We identified p.Arg582Cys (c.1744C>T) in 3 patients",
                    "source_location": "Results",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "patients",
                            "count_type": "per_variant_carrier",
                        },
                        "affected": {
                            "quote": "2 had LQTS",
                            "locator": "Results",
                            "column": "LQTS",
                            "count_type": "case",
                        },
                        "unaffected": {
                            "quote": "hallucinated unaffected quote absent from paper",
                            "locator": "Results",
                            "column": "unaffected",
                            "count_type": "unaffected_control",
                        },
                    },
                },
                {
                    "variant": "p.Gly628Ser",
                    "protein_notation": "p.Gly628Ser",
                    "cdna_notation": None,
                    "carriers": 1,
                    "affected": 1,
                    "unaffected": None,
                    "evidence_quote": "Completely fabricated sentence not in packet",
                    "source_location": "Results",
                    "count_evidence": {},
                },
            ],
        }

        doc, audit = adapt_whole_paper_result(raw_result, source_path=src)
        assert len(doc["variants"]) == 1
        assert len(audit["rejected_ungrounded_rows"]) == 1
        assert (
            audit["rejected_ungrounded_rows"][0]["rule"] == "ungrounded_identity_quote"
        )
        row = doc["variants"][0]
        assert row["penetrance_data"]["total_carriers_observed"] == 3
        assert row["penetrance_data"]["affected_count"] == 2
        # Ungrounded unaffected quote nulled while grounded counts remain.
        assert row["penetrance_data"]["unaffected_count"] is None
        assert any(
            c["rule"] == "ungrounded_count_quote" for c in audit["nulled_counts"]
        )

    def test_rejects_external_database_table_but_keeps_present_study_table(
        self, tmp_path: Path
    ) -> None:
        packet = (
            "# Arrhythmia Genetics Cohort\n\n"
            "Table 1. Variants identified in patients of the present study and their frequency in gnomAD.\n"
            "| Variant | Patients |\n|---|---|\n| p.Ala2213Ser | 2 |\n\n"
            "Table 2. Nonsynonymous changes observed in EVS one to five times.\n"
            "| Variant | EVS count |\n|---|---|\n| p.Arg999Gln | 3 |\n"
        )
        src, sha = _write_source(tmp_path, "2001_FULL_CONTEXT.md", packet)
        raw_result = {
            "gene": "RYR2",
            "pmid": "2001",
            "request_binding": {"source_sha256": sha},
            "variants": [
                {
                    "variant": "p.Ala2213Ser",
                    "protein_notation": "p.Ala2213Ser",
                    "carriers": 2,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "| p.Ala2213Ser | 2 |",
                    "source_location": "Table 1, row 1",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Patients",
                            "count_type": "per_variant_carrier",
                        }
                    },
                },
                {
                    "variant": "p.Arg999Gln",
                    "protein_notation": "p.Arg999Gln",
                    "carriers": 3,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "| p.Arg999Gln | 3 |",
                    "source_location": "Table 2, row 1",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "EVS count",
                            "count_type": "per_variant_carrier",
                        }
                    },
                },
            ],
        }
        doc, audit = adapt_whole_paper_result(raw_result, source_path=src)
        assert [v["protein_notation"] for v in doc["variants"]] == ["p.Ala2213Ser"]
        assert len(audit["rejected_external_db_rows"]) == 1
        assert (
            audit["rejected_external_db_rows"][0]["rule"] == "external_database_origin"
        )

    def test_source_sha_mismatch_raises(self, tmp_path: Path) -> None:
        src, _ = _write_source(
            tmp_path, "3001_FULL_CONTEXT.md", "# Paper\n\nBody text."
        )
        with pytest.raises(ValueError, match="digest mismatch"):
            adapt_whole_paper_result(
                {
                    "gene": "KCNQ1",
                    "pmid": "3001",
                    "request_binding": {"source_sha256": "0" * 64},
                    "variants": [],
                },
                source_path=src,
            )


class TestTableCohortAndNotationMapping:
    def test_refuses_unverified_referral_table_case_bypass_but_keeps_case_column(
        self, tmp_path: Path
    ) -> None:
        packet = (
            "# Genetic Testing in Referred Suspected LQTS\n\n"
            "Table 3. Summary of KCNH2 LQT2-associated variants.\n"
            "| Variant | No. of patients |\n|---|---|\n| A614V | 2 |\n\n"
            "Table 4. Confirmed LQT2 cases in European cohort.\n"
            "| Variant | Cases-Europe |\n|---|---|\n| p.Arg582Cys | 5 |\n"
        )
        src, sha = _write_source(tmp_path, "15840476_FULL_CONTEXT.md", packet)
        raw_result = {
            "gene": "KCNH2",
            "pmid": "15840476",
            "request_binding": {"source_sha256": sha},
            "variants": [
                {
                    "variant": "A614V",
                    "protein_notation": "p.Ala614Val",
                    "carriers": 2,
                    "affected": 2,
                    "unaffected": None,
                    "evidence_quote": "| A614V | 2 |",
                    "source_location": "Table 3, row 1",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "No. of patients",
                            "count_type": "per_variant_carrier",
                        },
                        "affected": {
                            "quote": "=",
                            "locator": "=",
                            "column": "No. of patients",
                            "count_type": "case",
                            "audit": "Deterministic table-cohort projection from Table 3",
                        },
                    },
                },
                {
                    "variant": "p.Arg582Cys",
                    "protein_notation": "p.Arg582Cys",
                    "carriers": 5,
                    "affected": 5,
                    "unaffected": None,
                    "evidence_quote": "| p.Arg582Cys | 5 |",
                    "source_location": "Table 4, row 1",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Cases-Europe",
                            "count_type": "per_variant_carrier",
                        },
                        "affected": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Cases-Europe",
                            "count_type": "case",
                        },
                    },
                },
            ],
        }
        doc, audit = adapt_whole_paper_result(raw_result, source_path=src)
        by_prot = {v["protein_notation"]: v for v in doc["variants"]}
        # Referral-table copied affected is refused; carriers preserved.
        assert by_prot["p.Ala614Val"]["penetrance_data"]["total_carriers_observed"] == 2
        assert by_prot["p.Ala614Val"]["penetrance_data"]["affected_count"] is None
        assert len(audit["demoted_unverified_case_rows"]) == 1
        assert (
            "variant_association_without_case_ascertainment"
            in (audit["demoted_unverified_case_rows"][0]["rule"])
        )
        # Explicit Cases-Europe column preserved.
        assert by_prot["p.Arg582Cys"]["penetrance_data"]["total_carriers_observed"] == 5
        assert by_prot["p.Arg582Cys"]["penetrance_data"]["affected_count"] == 5

    def test_maps_notations_including_slash_frameshift_and_structural(self) -> None:
        fs = map_variant_notations(
            {"variant": "R73fs/31", "protein_notation": "R73fs/31"}, "KCNH2"
        )
        assert fs["protein_notation"] == "p.R73fs*31"
        assert fs["source_notation"] == "R73fs/31"

        exon_del = map_variant_notations(
            {"variant": "Exon 3 deletion", "source_notation": "Exon 3 deletion"},
            "RYR2",
        )
        assert exon_del["variant_class"] == "exon_deletion"
        assert exon_del["structural_description"] == "deletion of exon 3"
        assert exon_del["source_notation"] == "Exon 3 deletion"

        tx = map_variant_notations(
            {
                "variant": "p.(Glu1784Lys)",
                "cdna_notation": "NM_198056.2:c.5350G>A",
            },
            "SCN5A",
        )
        assert tx["protein_notation"] == "p.Glu1784Lys"
        assert tx["cdna_notation"] == "c.5350G>A"

        prefix_fs = map_variant_notations(
            {"variant": "fsA83/37aa", "protein_notation": "fsA83/37aa"}, "KCNH2"
        )
        assert prefix_fs["protein_notation"] == "p.A83fs*37"

        num_x_fs = map_variant_notations(
            {"variant": "p.R192Cfs91X", "protein_notation": "p.R192Cfs91X"}, "KCNQ1"
        )
        assert num_x_fs["protein_notation"] == "p.R192Cfs*91"

        long_exon = map_variant_notations(
            {"variant": "large in-frame RYR2 exon 3 deletion"}, "RYR2"
        )
        assert long_exon["variant_class"] == "exon_deletion"
        assert long_exon["structural_description"] == "deletion of exon 3"

    def test_a_stop_named_by_codon_alone_stays_exportable(self) -> None:
        # KCNH2 11854117 prints "593stop": no reference residue, so no HGVS
        # protein notation can be written without adding one.
        stop = map_variant_notations(
            {"variant": "593stop", "protein_notation": "593stop"}, "KCNH2"
        )
        assert stop["legacy_notation"] == "593stop"
        assert stop["protein_notation"] is None and stop["genomic_position"] is None
        assert stop["source_notation"] == "593stop"
        assert db_to_predictions.notation(None, None, legacy="593stop") == "593stop"

        # A stop with its residue is ordinary protein notation, and an
        # unparsed label that is not a stop keeps its old slot.
        named = map_variant_notations({"variant": "S428stop"}, "KCNH2")
        assert named["protein_notation"] and named["legacy_notation"] is None
        other = map_variant_notations({"variant": "593unknown"}, "KCNH2")
        assert other["legacy_notation"] is None
        assert other["genomic_position"] == "593unknown"

    def test_a_stop_named_by_codon_alone_reaches_the_export(
        self, tmp_path: Path
    ) -> None:
        # The loader used to clear the label for every gene outside BRCA1 and
        # BRCA2 and then drop the variant as nameless, counts included.
        packet = (
            "# HERG mutations in long QT syndrome\n\n"
            "| Mutation | Probands |\n|---|---|\n| 593stop | 1 |\n"
        )
        src, sha = _write_source(tmp_path, "6001_FULL_CONTEXT.md", packet)
        raw_result = {
            "gene": "KCNH2",
            "pmid": "6001",
            "study_type": "Case series",
            "request_binding": {"source_sha256": sha},
            "variants": [
                {
                    "variant": "593stop",
                    "protein_notation": "593stop",
                    "carriers": 1,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "| 593stop | 1 |",
                    "source_location": "Table 1",
                }
            ],
        }
        doc, _ = adapt_whole_paper_result(raw_result, source_path=src)
        assert doc["variants"][0]["legacy_notation"] == "593stop"

        gated = load_and_gate_gene("KCNH2", [doc], tmp_path / "db_stop")
        assert [row["variant"] for row in gated["pre_trust_rows"]["6001"]] == [
            "593stop"
        ]
        assert [row["variant"] for row in gated["post_trust_rows"]["6001"]] == [
            "593stop"
        ]

    def test_unique_delta_peptide_deletion_resolves_and_fails_closed_when_ambiguous(
        self, tmp_path: Path
    ) -> None:
        # Gate 3 exposed SCN5A 8917568 and 11333173: ΔKPQ / SCN5A:ΔKPQ lost all
        # identity slots and dropped before SQLite.
        for spelling in (
            "ΔKPQ",
            "SCN5A:ΔKPQ",
            "delta-KPQ",
            "delKPQ",
            "ΔLysProGln",
            "ΔKPQ-SCN5A",
        ):
            mapped = map_variant_notations(
                {
                    "variant": spelling,
                    "protein_notation": spelling,
                    "source_notation": spelling,
                },
                "SCN5A",
            )
            assert mapped["protein_notation"] == "p.K1505_Q1507del", spelling
            assert mapped["source_notation"] == spelling

        # Must fail closed on wrong gene prefix, non-unique peptides, short
        # peptides, lowercase prose, or unknown genes.
        for gene, rejected in (
            ("KCNH2", "SCN5A:ΔKPQ"),
            ("KCNH2", "ΔKPQ"),
            ("SCN5A", "ΔAAA"),
            ("SCN5A", "ΔKP"),
            ("SCN5A", "deleted"),
            ("SCN5A", "delphi"),
            ("UNKNOWNGENE", "ΔKPQ"),
        ):
            mapped = map_variant_notations({"variant": rejected}, gene)
            assert mapped["protein_notation"] is None, (gene, rejected)

        # End-to-end SQLite load preserves ΔKPQ and its counts.
        packet = (
            "# LQT3 SCN5A Study\n\n"
            "Five male patients age 2-64 years having the SCN5A:ΔKPQ mutation.\n"
        )
        src, sha = _write_source(tmp_path, "11333173_FULL_CONTEXT.md", packet)
        raw_result = {
            "gene": "SCN5A",
            "pmid": "11333173",
            "study_type": "Case series",
            "request_binding": {"source_sha256": sha},
            "variants": [
                {
                    "variant": "ΔKPQ",
                    "protein_notation": "ΔKPQ",
                    "source_notation": "SCN5A:ΔKPQ",
                    "carriers": 5,
                    "affected": 5,
                    "unaffected": None,
                    "evidence_quote": "Five male patients age 2-64 years having the SCN5A:ΔKPQ mutation.",
                    "source_location": "Results",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "prose",
                            "count_type": "per_variant_carrier",
                        },
                        "affected": {
                            "quote": "=",
                            "locator": "=",
                            "column": "prose",
                            "count_type": "case",
                        },
                    },
                }
            ],
        }
        doc, _ = adapt_whole_paper_result(raw_result, source_path=src)
        assert doc["variants"][0]["protein_notation"] == "p.K1505_Q1507del"
        assert doc["variants"][0]["source_notation"] == "SCN5A:ΔKPQ"

        gated = load_and_gate_gene("SCN5A", [doc], tmp_path / "db_kpq")
        assert [row["variant"] for row in gated["post_trust_rows"]["11333173"]] == [
            "p.K1505_Q1507del"
        ]
        assert gated["post_trust_rows"]["11333173"][0]["carriers"] == 5


class TestSqliteLoadTrustGateAndIdempotency:
    def test_v1_reports_dormant_rules_and_idempotent_reload_inserts_zero_rows(
        self, tmp_path: Path
    ) -> None:
        packet = (
            "# Clinical and Functional Study of SCN5A\n\n"
            "Table 1. Families carrying SCN5A variants.\n"
            "| Variant | Families | Affected | Unaffected |\n"
            "|---|---|---|---|\n"
            "| p.Glu1784Lys | 4 | 3 | 1 |\n"
        )
        src, sha = _write_source(tmp_path, "4001_FULL_CONTEXT.md", packet)
        raw_result = {
            "gene": "SCN5A",
            "pmid": "4001",
            "study_type": "Clinical cohort with in vitro functional characterization",
            "request_binding": {"source_sha256": sha, "requested_model": "gpt-6.2-sol"},
            "variants": [
                {
                    "variant": "p.Glu1784Lys",
                    "protein_notation": "p.Glu1784Lys",
                    "carriers": 4,
                    "affected": 3,
                    "unaffected": 1,
                    "evidence_quote": "| p.Glu1784Lys | 4 | 3 | 1 |",
                    "source_location": "Table 1, row 1",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Families",
                            "count_type": "family_count",
                        },
                        "affected": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Affected",
                            "count_type": "case",
                        },
                        "unaffected": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Unaffected",
                            "count_type": "unaffected_control",
                        },
                    },
                }
            ],
        }
        doc, audit = adapt_whole_paper_result(raw_result, source_path=src)
        assert audit["study_design"] is None
        assert tuple(audit["dormant_trust_rules"]) == DORMANT_V1_TRUST_RULES

        gated = load_and_gate_gene("SCN5A", [doc], tmp_path / "db_work")
        assert gated["idempotency"]["idempotent"] is True
        assert all(v == 0 for v in gated["idempotency"]["deltas"].values())
        # Trust gate must soft-quarantine total_carriers for family_count and name the rule!
        assert gated["trust_audit"]["all_masked_have_rules"] is True
        assert "family_count_not_carrier" in gated["trust_audit"]["reason_counts"]
        pre = gated["pre_trust_rows"]["4001"][0]
        post = gated["post_trust_rows"]["4001"][0]
        assert pre["carriers"] == 4
        assert post["carriers"] is None
        assert post["affected"] == 3
        assert post["unaffected"] == 1

    def test_v2_closed_enum_activates_study_type_mismatch_rule(
        self, tmp_path: Path
    ) -> None:
        packet = (
            "# Patch-Clamp Characterization of KCNQ1 Mutants\n\n"
            "HEK293 cells expressing p.Arg591His were assayed (n = 6 cells).\n"
        )
        src, sha = _write_source(tmp_path, "5001_FULL_CONTEXT.md", packet)
        raw_result = {
            "gene": "KCNQ1",
            "pmid": "5001",
            "study_type": "Functional assay",
            "study_design": "functional_invitro",
            "ascertainment": "unknown",
            "request_binding": {"source_sha256": sha},
            "variants": [
                {
                    "variant": "p.Arg591His",
                    "protein_notation": "p.Arg591His",
                    "carriers": 6,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "HEK293 cells expressing p.Arg591His were assayed (n = 6 cells).",
                    "source_location": "Results",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "n",
                            "count_type": "per_variant_carrier",
                        }
                    },
                }
            ],
        }
        doc, audit = adapt_whole_paper_result(raw_result, source_path=src)
        assert audit["study_design"] == "functional_invitro"
        assert audit["dormant_trust_rules"] == []

        gated = load_and_gate_gene("KCNQ1", [doc], tmp_path / "db_v2")
        assert gated["trust_audit"]["all_masked_have_rules"] is True
        assert "study_type_mismatch" in gated["trust_audit"]["reason_counts"]
        assert gated["post_trust_rows"]["5001"][0]["carriers"] is None

    def test_detects_cross_gene_quote_collisions(self) -> None:
        shared = "Table 1 | p.Ala100Val | 3 patients with LQTS"
        docs = [
            {
                "paper_metadata": {"pmid": "9001"},
                "variants": [
                    {
                        "gene_symbol": "KCNH2",
                        "protein_notation": "p.Ala100Val",
                        "evidence_quote": shared,
                    }
                ],
            },
            {
                "paper_metadata": {"pmid": "9001"},
                "variants": [
                    {
                        "gene_symbol": "KCNQ1",
                        "protein_notation": "p.Ala100Val",
                        "evidence_quote": shared,
                    }
                ],
            },
        ]
        collisions = find_cross_gene_quote_collisions(docs)
        assert len(collisions) == 1
        assert collisions[0]["genes"] == ["KCNH2", "KCNQ1"]

    def test_quoted_in_packet_supports_ellipsis_segments(self) -> None:
        norm = (
            "table 1 variant p.arg582cys observed in 3 affected carriers from family a"
        )
        assert quoted_in_packet("p.Arg582Cys ... 3 affected carriers", norm) is True
        assert quoted_in_packet("p.Arg582Cys ... 99 affected carriers", norm) is False

    def test_normalizes_consecutive_hyphenated_multiresidue_deletion_and_refuses_nonconsecutive(
        self,
    ) -> None:
        mapped = map_variant_notations(
            {
                "variant": "p.Gln1507-Lys1508-Pro1509del",
                "protein_notation": "p.Gln1507-Lys1508-Pro1509del",
                "cdna_notation": "c.4519_4528delCAGAAGCCC",
                "aliases": [],
            },
            "SCN5A",
        )
        assert mapped["protein_notation"] == "p.Gln1507_Pro1509del"
        assert mapped["cdna_notation"] == "c.4519_4528delCAGAAGCCC"

        nonconsec = map_variant_notations(
            {
                "variant": "p.Ala10-Gly50-Cys90del",
                "protein_notation": "p.Ala10-Gly50-Cys90del",
                "aliases": [],
            },
            "SCN5A",
        )
        assert nonconsec["protein_notation"] is None

    def test_exon_deletion_shorthand_alias_not_misparsed_as_missense(self) -> None:
        mapped = map_variant_notations(
            {
                "variant": "c.168-301_c.273+722del1128",
                "protein_notation": None,
                "cdna_notation": "c.168-301_c.273+722del1128",
                "aliases": ["E3D", "exon 3 deletion"],
            },
            "RYR2",
        )
        assert mapped["protein_notation"] is None
        assert mapped["variant_class"] == "exon_deletion"
        assert mapped["structural_description"] == "deletion of exon 3"

        # A real missense E3D without an exon_deletion structural event is unaffected.
        missense = map_variant_notations(
            {"variant": "E3D", "protein_notation": "E3D", "aliases": []},
            "RYR2",
        )
        assert missense["protein_notation"] == "E3D"

    def test_adapter_resolves_implicit_carrier_and_case_control_strata(
        self, tmp_path: Path
    ) -> None:
        # 1. Implicit 1 carrier from uncounted clinical WES table
        wes_packet = (
            "# Clinical WES Referrals\n\n"
            "Supplemental Table 1: Compendium of variants identified by WES testing\n\n"
            "Position          Desig   Gene    Location   Nucleotide         Amino Acid       Zygosity\n"
            "Chr1: 237205857   VUS     RYR2    Exon 1     c.36G>C            p.Q12H           Het\n"
        )
        src1, sha1 = _write_source(tmp_path, "7001_FULL_CONTEXT.md", wes_packet)
        wes_raw = {
            "gene": "RYR2",
            "pmid": "7001",
            "study_type": "Retrospective observational clinical whole-exome sequencing referral cohort",
            "request_binding": {"source_sha256": sha1},
            "variants": [
                {
                    "variant": "p.Q12H",
                    "protein_notation": "p.Q12H",
                    "cdna_notation": "c.36G>C",
                    "carriers": None,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "Chr1: 237205857   VUS     RYR2    Exon 1     c.36G>C            p.Q12H           Het",
                    "source_location": "S1/1",
                    "count_evidence": {},
                }
            ],
        }
        doc1, aud1 = adapt_whole_paper_result(wes_raw, source_path=src1)
        assert len(aud1["inferred_clinical_row_counts"]) == 1
        assert doc1["variants"][0]["penetrance_data"]["total_carriers_observed"] == 1
        assert doc1["variants"][0]["penetrance_data"]["affected_count"] is None

        # Must refuse implicit 1 carrier on a functional_invitro study.
        wes_raw_fn = dict(wes_raw, study_design="functional_invitro")
        doc1_fn, aud1_fn = adapt_whole_paper_result(wes_raw_fn, source_path=src1)
        assert len(aud1_fn["inferred_clinical_row_counts"]) == 0
        assert (
            doc1_fn["variants"][0]["penetrance_data"]["total_carriers_observed"] is None
        )

        # 2. Case-control Status table: certifies Case (N>=2) and extracts Rare control (affected=0, unaffected=N)
        cc_packet = (
            "# Genetic Testing for Long QT Syndrome\n\n"
            "Variants seen in controls more than once were considered polymorphisms.\n\n"
            "Table 2. Compendium Summary\n"
            "| Gene | Variant | Number | Status |\n"
            "| --- | --- | --- | --- |\n"
            "| KCNQ1 | p.Tyr51Ter | 4 | Case |\n"
            "| KCNQ1 | p.Val110Ile | 2 | Rare control |\n"
            "| KCNQ1 | p.Pro448Arg | 29 | Polymorphism |\n"
        )
        src2, sha2 = _write_source(tmp_path, "7002_FULL_CONTEXT.md", cc_packet)
        cc_raw = {
            "gene": "KCNQ1",
            "pmid": "7002",
            "study_type": "Multicenter observational case-control genetic sequencing study",
            "request_binding": {"source_sha256": sha2},
            "variants": [
                {
                    "variant": "p.Tyr51Ter",
                    "protein_notation": "p.Tyr51Ter",
                    "carriers": 4,
                    "affected": 4,
                    "unaffected": None,
                    "evidence_quote": "| KCNQ1 | p.Tyr51Ter | 4 | Case |",
                    "source_location": "Table 2, row 1",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Number",
                            "count_type": "per_variant_carrier",
                        },
                        "affected": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Number",
                            "count_type": "case",
                        },
                    },
                },
                {
                    "variant": "p.Val110Ile",
                    "protein_notation": "p.Val110Ile",
                    "carriers": None,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "| KCNQ1 | p.Val110Ile | 2 | Rare control |",
                    "source_location": "Table 2, row 2",
                    "count_evidence": {},
                },
                {
                    "variant": "p.Pro448Arg",
                    "protein_notation": "p.Pro448Arg",
                    "carriers": None,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "| KCNQ1 | p.Pro448Arg | 29 | Polymorphism |",
                    "source_location": "Table 2, row 3",
                    "count_evidence": {},
                },
            ],
        }
        doc2, aud2 = adapt_whole_paper_result(cc_raw, source_path=src2)
        assert aud2["verified_case_stratum_rows"] == 1
        assert len(aud2["demoted_unverified_case_rows"]) == 0
        assert len(aud2["inferred_clinical_row_counts"]) == 2
        by_p = {v["protein_notation"]: v["penetrance_data"] for v in doc2["variants"]}
        assert by_p["p.Tyr51Ter"]["affected_count"] == 4
        assert by_p["p.Val110Ile"]["total_carriers_observed"] == 2
        assert by_p["p.Val110Ile"]["affected_count"] == 0
        assert by_p["p.Val110Ile"]["unaffected_count"] == 2
        assert by_p["p.Pro448Arg"]["total_carriers_observed"] == 29
        assert by_p["p.Pro448Arg"]["affected_count"] == 0
        assert by_p["p.Pro448Arg"]["unaffected_count"] == 29

    def test_adapter_excludes_pure_systematic_review_rows(self, tmp_path: Path) -> None:
        rev_packet = (
            "# Systematic Review of SUDEP Variants\n\n"
            "Table S1: Previously published studies reported SCN5A p.His558Arg.\n"
        )
        src, sha = _write_source(tmp_path, "7003_FULL_CONTEXT.md", rev_packet)
        rev_raw = {
            "gene": "SCN5A",
            "pmid": "7003",
            "study_type": "Systematic review and descriptive synthesis; no primary genotyping",
            "request_binding": {"source_sha256": sha},
            "variants": [
                {
                    "variant": "p.His558Arg",
                    "protein_notation": "p.His558Arg",
                    "carriers": None,
                    "affected": None,
                    "unaffected": None,
                    "evidence_quote": "Previously published studies reported SCN5A p.His558Arg.",
                    "source_location": "Table S1",
                    "count_evidence": {},
                }
            ],
        }
        doc, aud = adapt_whole_paper_result(rev_raw, source_path=src)
        assert doc["variants"] == []
        assert len(aud["rejected_review_meta_rows"]) == 1
        assert (
            aud["rejected_review_meta_rows"][0]["rule"]
            == "review_meta_no_primary_patients"
        )

    def test_quoted_in_packet_accepts_multiple_verbatim_pipe_rows(self) -> None:
        from pipeline.whole_paper_adapter import normalize_for_quote_match

        packet = (
            "| 2 | E9 | 1106 T>A | M369K | DI-S5/S6 | Missense |\n"
            "| 1 | E10 | 1200 G>A | A400T | DI-S6 | Missense |\n"
            "| 1 | E9 ; E17 | 1106 T>A ; 3068 G>A | M369K ; R1023H | DI-S5/S6 | Missense |\n"
        )
        norm = normalize_for_quote_match(packet)
        multi = (
            "| 2 | E9 | 1106 T>A | M369K | DI-S5/S6 | Missense |\n"
            "| 1 | E9 ; E17 | 1106 T>A ; 3068 G>A | M369K ; R1023H | DI-S5/S6 | Missense |"
        )
        assert quoted_in_packet(multi, norm) is True
        forged = (
            "| 2 | E9 | 1106 T>A | M369K | DI-S5/S6 | Missense |\n"
            "| 99 | E9 ; E17 | 1106 T>A ; 3068 G>A | M369K ; R1023H | DI-S5/S6 | Missense |"
        )
        assert quoted_in_packet(forged, norm) is False

    def test_maps_abbreviated_exon_deletion_and_duplication_shorthand(self) -> None:
        m_del = map_variant_notations(
            {"variant": "ex6-14del", "aliases": ["KCNH2 ex6-14del"]}, "KCNH2"
        )
        assert m_del["variant_class"] == "exon_deletion"
        assert m_del["structural_description"] == "deletion of exons 6-14"

        m_dup = map_variant_notations({"variant": "EX9-14DUP", "aliases": []}, "KCNH2")
        assert m_dup["variant_class"] == "exon_duplication"
        assert m_dup["structural_description"] == "duplication of exons 9-14"

    def test_bare_genotype_column_on_patient_roster_preserves_singleton_affected(
        self, tmp_path: Path
    ) -> None:
        packet = (
            "# Neonatal LQTS Case Series\n\n"
            "Table 1 Clinical Characteristics of Neonates\n"
            "| Patient | ECG QTc | Genotype |\n"
            "| --- | --- | --- |\n"
            "| 7 / M | 560 | HERG G604S |\n"
        )
        src, sha = _write_source(tmp_path, "7004_FULL_CONTEXT.md", packet)
        raw = {
            "gene": "KCNH2",
            "pmid": "7004",
            "study_type": "Case series",
            "study_design": "case_series",
            "ascertainment": "proband_referral",
            "request_binding": {"source_sha256": sha},
            "variants": [
                {
                    "variant": "p.Gly604Ser",
                    "protein_notation": "p.Gly604Ser",
                    "carriers": 1,
                    "affected": 1,
                    "unaffected": None,
                    "evidence_quote": "| 7 / M | 560 | HERG G604S |",
                    "source_location": "Table 1, patient 7",
                    "count_evidence": {
                        "carriers": {
                            "quote": "=",
                            "locator": "=",
                            "column": "Genotype",
                            "count_type": "per_variant_carrier",
                        },
                        "affected": {
                            "quote": "=",
                            "locator": "Table 1, patient 7",
                            "column": "Genotype",
                            "count_type": "case",
                        },
                    },
                }
            ],
        }
        doc, _ = adapt_whole_paper_result(raw, source_path=src)
        assert doc["variants"][0]["penetrance_data"]["affected_count"] == 1
        # Population genotype frequency column must still clear affected immediately.
        import copy

        raw_freq = copy.deepcopy(raw)
        raw_freq["variants"][0]["count_evidence"]["carriers"]["column"] = (
            "Genotype frequency"
        )
        raw_freq["variants"][0]["count_evidence"]["affected"]["column"] = (
            "Genotype frequency"
        )
        doc_freq, _ = adapt_whole_paper_result(raw_freq, source_path=src)
        assert doc_freq["variants"][0]["penetrance_data"]["affected_count"] is None
