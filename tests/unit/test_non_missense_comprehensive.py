"""Comprehensive unit tests covering all non-missense variant classes end-to-end.

Covers nonsense/stop, frameshift, in-frame indel/delins, canonical & deep
intronic splice (c.N+/-M & IVS), exon-level & whole-gene deletions/duplications
& cytogenetic CNVs, synonymous, start-loss, stop-loss, UTR/promoter, PDF
multi-column / column-major identity grounding, VariantFeatures non-missense
enrichment & quarantine safety, variant_scanner del regression, and
v2_clinical_comprehensive prompt/schema support.
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path

import pytest

from benchmarks.codex_paper_eval import db_to_predictions
from benchmarks.codex_paper_eval import run_eval as ev
from benchmarks.codex_paper_eval import structured_azure
from benchmarks.codex_paper_eval.whole_paper import (
    GUIDANCE_V2_CLINICAL_COMPREHENSIVE,
    PROMPT_GUIDANCE,
)
from cli import compare_variants as cv
from harvesting.migrate_to_sqlite import CDNA_NOTATION_RE, VARIANT_CLASS_VALUES
from pipeline.extraction import ExpertExtractor
from pipeline.prompts import (
    COMPACT_EXTRACTION_SYSTEM_PROMPT,
    EXTRACTION_SYSTEM_PROMPT,
)
from pipeline.reference_validation import validate_protein_variant
from pipeline.table_router import _normalize_cdna, _normalize_protein
from pipeline.whole_paper_adapter import (
    adapt_whole_paper_result,
    identity_quoted_in_packet,
    map_variant_notations,
    normalize_for_quote_match,
    quoted_in_packet,
)
from scripts import enrich_from_variantfeatures as vfe
from utils.protein_notation import is_supported_protein_notation
from utils.structural_alleles import (
    cdna_to_ivs,
    expand_3prime_shifted_protein_keys,
    expand_ivs_cdna_keys,
    expand_structural_keys,
    ivs_to_cdna,
    parse_cdna_exon_span,
    parse_cytogenetic_event,
    parse_exon_event,
    parse_whole_gene_event,
    structural_keys_match,
)
from utils.variant_normalizer import (
    VariantNormalizer,
    normalize_variant,
    structural_variant_identity,
)
from utils.variant_scanner import VariantScanner


def _write_source(tmp_path: Path, name: str, text: str) -> tuple[Path, str]:
    path = tmp_path / name
    raw = text.encode("utf-8")
    path.write_bytes(raw)
    return path, hashlib.sha256(raw).hexdigest()


class TestNonsenseAndFrameshift:
    def test_nonsense_canonical_ter_ordering_and_stop_aliases(self):
        # Regression: AA_3_TO_1['Ter'] == '*' previously fired before stop rule.
        assert cv.to_canonical_form("p.Arg43Ter") == "R43X"
        assert cv.to_canonical_form("p.Arg43*") == "R43X"
        assert cv.to_canonical_form("Arg43Stop") == "R43X"
        assert cv.to_canonical_form("R43X") == "R43X"
        assert cv.to_canonical_form("R43*") == "R43X"
        assert normalize_variant("p.Arg43Stop", "SCN5A") == "R43X"
        assert ev.matches("p.Arg43Ter", "Arg43Stop", "SCN5A")
        # Codon-only stop resolved against target RefSeq protein (KCNH2 593 = Ile)
        assert "I593X" in cv.get_variant_forms("593stop", "KCNH2")
        assert "D951X" in cv.get_variant_forms("951X", "SCN5A")

    def test_frameshift_missing_dot_slash_plus_and_cdna_hyphen_range(self):
        # SCN5A 30059973: missing dot after 'p' before 3-letter amino acid
        mapped = map_variant_notations(
            {"variant": "pGly1031fs*27", "protein_notation": "pGly1031fs*27"},
            "SCN5A",
        )
        assert mapped["protein_notation"] == "p.Gly1031fs*27"

        # Slash and plus frameshift forms
        assert cv.to_canonical_form("P400FS/62X") == "P400fsX"
        assert cv.to_canonical_form("S333CFS/129X") == "S333fsX"
        assert cv.to_canonical_form("L163FS/X236") == "L163fsX"
        assert cv.to_canonical_form("p.Thr1083fs+170X") == "T1083fsX"
        assert (
            map_variant_notations({"variant": "P400 fs/62X"}, "KCNQ1")[
                "protein_notation"
            ]
            == "p.P400fs*62"
        )
        assert (
            map_variant_notations({"variant": "L163FS/X236"}, "KCNQ1")[
                "protein_notation"
            ]
            == "p.L163fs*236"
        )

        # Multi-base coding hyphen range where len(bases) == end - start + 1
        assert (
            VariantNormalizer("SCN5A").normalize_cdna("c.3005-3012delCCAGCTGG")
            == "c.3005_3012delCCAGCTGG"
        )
        assert cv.normalize_variant("c.3005-3012delCCAGCTGG") == cv.normalize_variant(
            "c.3005_3012del"
        )
        assert cv.normalize_variant("c.1570insG") in cv.get_variant_forms(
            "c.1570_1571insG", "SCN5A"
        )

    def test_extraction_stop_codon_normalizer_does_not_corrupt_fs_plus(self):
        ext = ExpertExtractor.__new__(ExpertExtractor)
        data = {
            "variants": [
                {"protein_notation": "p.Gly24fs+34X"},
                {"protein_notation": "p.Thr1083fs+170Ter"},
                {"protein_notation": "p.P400fs/62X"},
            ]
        }
        out = ext._normalize_stop_codon_notation(data)
        assert [v["protein_notation"] for v in out["variants"]] == [
            "p.Gly24fs*34",
            "p.Thr1083fs*170",
            "p.P400fs*62",
        ]


class TestInframeIndelsDelinsAnd3PrimeShift:
    def test_inframe_indels_delins_and_prefix_forms(self):
        assert cv.to_canonical_form("DEL F4853") == "F4853Del"
        assert cv.to_canonical_form("DELF340") == "F340Del"
        assert cv.to_canonical_form("N4736 DEL") == "N4736Del"
        assert cv.to_canonical_form("ΔE1784") == "E1784Del"
        assert cv.to_canonical_form("p.delPhe1617") == "F1617Del"
        assert cv.to_canonical_form("P.801_803DELMSN/INSS") == "801_803delinsS"
        assert cv.to_canonical_form("p.Met801_Asn803delinsSer") == "801_803delinsS"

        # Protein insertions across legacy and HGVS spellings share ins:pos:aa key
        f_hgvs = cv.get_variant_forms("p.Tyr1795_Glu1796insAsp", "SCN5A")
        f_leg = cv.get_variant_forms("1795insD", "SCN5A")
        f_pnum = cv.get_variant_forms("P.1795INSD", "SCN5A")
        assert f_hgvs & f_leg & f_pnum
        assert cv.get_variant_forms("1570insI", "SCN5A") & cv.get_variant_forms(
            "P.1570_F1571INSI", "SCN5A"
        )
        assert cv.to_canonical_form("INS EY 4657-4658") == cv.to_canonical_form(
            "4657-4658 INS EY"
        )

        # cDNA delins with vs without deleted bases must not conflict in run_eval
        assert not ev._concrete_cdna_conflict(
            "c.646_647delAGinsCA", "c.646_647delinsCA"
        )
        assert ev.matches("c.646_647delAGinsCA", "c.646_647delinsCA", "KCNQ1")
        assert ev.matches("p.Arg176delinsLysGly", "R176delinsKG", "KCNQ1")
        assert ev.matches("p.Glu1784del", "ΔE1784", "SCN5A")

    def test_hgvs_3prime_shift_equivalence_on_refseq(self):
        # KCNQ1 FF repeat at 339-340
        assert "F340del" in expand_3prime_shifted_protein_keys("F339del", "KCNQ1")
        assert "F339del" in expand_3prime_shifted_protein_keys("p.Phe340del", "KCNQ1")
        assert structural_keys_match("DELF339", "p.Phe340del", "KCNQ1") is False or (
            cv.get_variant_forms("DELF339", "KCNQ1")
            & cv.get_variant_forms("p.Phe340del", "KCNQ1")
        )
        # SCN5A KPQKP tandem repeat at 1505-1509
        assert "Q1507_P1509del" in expand_3prime_shifted_protein_keys(
            "p.K1505_Q1507del", "SCN5A"
        )
        assert cv.get_variant_forms("P.Q1507_P1509DEL", "SCN5A") & cv.get_variant_forms(
            "p.K1505_Q1507del", "SCN5A"
        )

    def test_pdf_symbol_font_ocr_delta_peptide_and_fail_closed(self):
        for spelling in ("DKPQ", "AKPQ", "SCN5A:AKPQ deletion", "AK1505P1506Q1507"):
            m = map_variant_notations({"variant": spelling}, "SCN5A")
            assert m["protein_notation"] == "p.K1505_Q1507del", spelling
        # Wrong gene or ambiguous peptide fails closed
        assert (
            map_variant_notations({"variant": "DKPQ"}, "KCNH2")["protein_notation"]
            is None
        )
        assert (
            map_variant_notations({"variant": "DAAA"}, "SCN5A")["protein_notation"]
            is None
        )


class TestSpliceIvsAndProteinSplice:
    def test_exon_map_driven_ivs_to_cdna_all_genes(self):
        assert ivs_to_cdna("IVS9-28A>G", "KCNH2") == "c.2399-28A>G"
        assert ivs_to_cdna("IVS9+1G>A", "KCNH2") == "c.2398+1G>A"
        assert ivs_to_cdna("IVS2as-24C>T", "SCN5A") == "c.274-24C>T"
        assert ivs_to_cdna("IVS24ds28C>T", "SCN5A") == "c.4299+28C>T"
        assert ivs_to_cdna("IVS16-6C>T", "SCN5A") == "c.2788-6C>T"
        assert ivs_to_cdna("IVS18-1G>A", "SCN5A") == "c.3391-1G>A"
        assert ivs_to_cdna("IVS21+1G>A", "SCN5A") == "c.3840+1G>A"
        assert ivs_to_cdna("IVS22+2T>C", "SCN5A") == "c.3963+2T>C"
        assert ivs_to_cdna("IVS23+1G>A", "SCN5A") == "c.4245+1G>A"
        assert ivs_to_cdna("IVS24+1delG", "SCN5A") == "c.4299+1delG"
        assert ivs_to_cdna("IVS5+1G>A", "SCN5A") == "c.611+1G>A"
        assert ivs_to_cdna("IVS7-2A>G", "KCNQ1") == "c.1033-2A>G"
        assert cdna_to_ivs("c.2399-28A>G", "KCNH2") == "IVS9-28A>G"
        assert cdna_to_ivs("c.3840+1G>A", "SCN5A") == "IVS21+1G>A"
        assert "c.274-24C>T" in expand_ivs_cdna_keys("IVS2as-24C>T", "SCN5A")
        assert normalize_variant("IVS21+1G>A", "SCN5A") == "c.3840+1G>A"

    def test_protein_splice_labels_and_base_first_splice(self):
        assert cv.to_canonical_form("L799splice") == "L799sp"
        assert cv.to_canonical_form("Q530SPL") == "Q530sp"
        assert cv.to_canonical_form("A344/SP") == "A344sp"
        assert cv.to_canonical_form("SP/A344A") == "A344sp"
        assert cv.to_canonical_form("A344A/SPLICE") == "A344sp"
        assert cv.to_canonical_form("T1945+6C") == "c.1945+6T>C"
        assert cv.to_canonical_form("14298+2 T>C") == "c.14298+2T>C"
        assert (
            map_variant_notations({"variant": "T1945+6C"}, "KCNH2")["cdna_notation"]
            == "c.1945+6T>C"
        )
        assert (
            map_variant_notations({"variant": "IVS2as-24C>T"}, "SCN5A")["cdna_notation"]
            == "IVS2-24C>T"
        )
        assert ev.matches("c.1032G>A", "A344/SP", "KCNQ1")


class TestStructuralExonAndWholeGeneCNVs:
    def test_exon_tail_head_underscore_paren_and_cdna_breakpoint_bridging(self):
        for s, exp in [
            ("EXON 3 DELETION", ("del", 3, 3)),
            ("EX6-14DEL", ("del", 6, 14)),
            ("EXON2DUP", ("dup", 2, 2)),
            ("EXON15_28DUP", ("dup", 15, 28)),
            ("EXON23_DELETION", ("del", 23, 23)),
            ("del ex3", ("del", 3, 3)),
            ("EX3_DEL", ("del", 3, 3)),
            ("del(exon 3)", ("del", 3, 3)),
            ("complete deletion of RYR2 exon 3", ("del", 3, 3)),
            ("3.6 kb genomic deletion involving exon 3", ("del", 3, 3)),
            ("EXON5,6,7XDUP", ("dup", 5, 7)),
        ]:
            assert parse_exon_event(s) == exp, s

        # Intronic/uncertain breakpoints mapped via exon_maps.json
        assert parse_cdna_exon_span("c.169-198_273+823del", "RYR2") == ("del", 3, 3)
        assert parse_cdna_exon_span("c.169-?_273+?del", "RYR2") == ("del", 3, 3)
        assert parse_cdna_exon_span("c.168-301_c.273+722del1128", "RYR2") == (
            "del",
            3,
            3,
        )
        assert parse_cdna_exon_span("c.1827+140_1961+426del", "RYR2") == ("del", 19, 19)
        assert parse_cdna_exon_span("c.922-?_c.1393+?del", "KCNQ1") == ("del", 7, 10)
        assert structural_keys_match("c.169-?_273+?del", "EXON 3 DELETION", "RYR2")
        assert structural_keys_match(
            "c.1827+140_1961+426del", "EXON 19 DELETION", "RYR2"
        )

        # Whole-gene & cytogenetic CNVs
        assert parse_whole_gene_event("RYR2 gene deletion", "RYR2") == "del:wholegene"
        assert (
            parse_whole_gene_event(
                "3p22.2 eight-gene deletion including complete deletion of SCN5A and SCN10A",
                "SCN5A",
            )
            == "del:wholegene"
        )
        assert structural_keys_match("SCN5A_DEL", "complete deletion of SCN5A", "SCN5A")
        assert structural_variant_identity("whole-gene duplication") == "dup:wholegene"
        assert parse_cytogenetic_event(
            "interstitial deletion 7q34q36.2"
        ) & parse_cytogenetic_event("7Q34Q36.2DEL")
        assert parse_cytogenetic_event(
            "46,XX,del(7)(q36.1-q36.2)"
        ) & parse_cytogenetic_event("7Q36.1Q36.2DEL")
        assert CDNA_NOTATION_RE.fullmatch("c.169-?_273+?del")
        assert CDNA_NOTATION_RE.fullmatch("c.169-22924_c.273+14653del37682insCAT")

        # Negative guard: Exon9 IVS del is NOT a whole-exon deletion of exon 9
        assert parse_exon_event("Exon9 IVS del (-12>-2)") is None

    def test_compare_variants_sqlite_preserves_gene_and_structural_fields(
        self, tmp_path: Path
    ):
        db = tmp_path / "RYR2.db"
        con = sqlite3.connect(db)
        con.executescript(
            """
            CREATE TABLE variants (
                variant_id INTEGER PRIMARY KEY, gene_symbol TEXT,
                protein_notation TEXT, cdna_notation TEXT,
                legacy_notation TEXT, genomic_position TEXT,
                variant_class TEXT, structural_description TEXT
            );
            CREATE TABLE variant_papers (
                variant_id INTEGER, pmid TEXT, source_layer TEXT,
                source_location TEXT, source_notation TEXT
            );
            CREATE TABLE penetrance_data (
                variant_id INTEGER, pmid TEXT,
                total_carriers_observed INTEGER, affected_count INTEGER,
                unaffected_count INTEGER, uncertain_count INTEGER,
                trust_tier TEXT, field_trust TEXT
            );
            INSERT INTO variants VALUES
                (1, 'RYR2', NULL, 'c.168-301_c.273+722del1128', NULL, NULL, 'exon_deletion', 'deletion of exon 3'),
                (2, 'RYR2', 'p.Asn57_Gly91del', NULL, NULL, NULL, NULL, NULL);
            INSERT INTO variant_papers VALUES
                (1, '19216760', 'llm_text', 'Results', 'c.168-301_c.273+722del1128'),
                (2, '17875969', 'llm_text', 'Results', 'p.Asn57_Gly91del');
            INSERT INTO penetrance_data VALUES
                (1, '19216760', 4, 4, 0, 0, 'trusted', '{}'),
                (2, '17875969', 2, 2, 0, 0, 'trusted', '{}');
            """
        )
        con.commit()
        table_info = cv.introspect_sqlite(con)
        df = cv.extract_sqlite_data(con, table_info, trust_mode="trusted")
        agg = cv.aggregate_sqlite_data(df)
        con.close()

        assert cv._infer_comparison_gene({}, agg) == "RYR2"
        excel = {
            ("19216760", "del:exon3"): {
                "pmid": "19216760",
                "variant_raw": "EXON 3 DELETION",
                "variant_norm": "del:exon3",
                "carriers_total": 4,
                "affected_count": 4,
                "unaffected_count": 0,
            },
            ("17875969", "del:exon3"): {
                "pmid": "17875969",
                "variant_raw": "EXON 3 DELETION",
                "variant_norm": "del:exon3",
                "carriers_total": 2,
                "affected_count": 2,
                "unaffected_count": 0,
            },
        }
        rows = cv.compare_data(excel, agg, match_mode="fuzzy", fuzzy_threshold=0.85)
        matched = [
            r for r in rows if not r.missing_in_sqlite and not r.missing_in_excel
        ]
        assert len(matched) == 2


class TestSynonymousStartStopLossAndUTR:
    def test_synonymous_start_loss_stop_loss_and_utr_across_modules(self):
        # Synonymous
        assert is_supported_protein_notation("p.Gly189=")
        assert _normalize_protein("p.Gly189=") == "p.Gly189="
        assert normalize_variant("p.Gly189=", "KCNQ1") == "G189G"
        assert cv.to_canonical_form("p.Gly189=") == "G189G"
        assert ev.matches("p.Gly189=", "c.567C>T", "KCNQ1")

        # Start-loss
        assert is_supported_protein_notation("p.Met1?")
        assert _normalize_protein("p.Met1?") == "p.Met1?"
        assert normalize_variant("p.Met1?", "KCNH2") == "M1?"
        assert cv.to_canonical_form("p.Met1?") == "M1?"
        assert ev.matches("p.Met1?", "M1?", "KCNH2")

        # Stop-loss at protein_length + 1 (KCNH2 length = 1159, stop codon = 1160)
        assert is_supported_protein_notation("p.*1160Argext*12")
        assert is_supported_protein_notation("p.Ter1160Lysext*?")
        assert _normalize_protein("p.*1160Argext*12") == "p.*1160Argext*12"
        assert normalize_variant("p.*1160Argext*12", "KCNH2") == "*1160Rext*12"
        assert not VariantNormalizer("KCNH2").is_non_target_variant("p.*1160Argext*12")[
            0
        ]
        assert validate_protein_variant("KCNH2", "p.*1160Argext*12").status == "ok"
        assert (
            vfe.classify_unmatched(
                "p.*1160Argext*12", "", max_pos=1159, residues={1: {"M"}}
            )
            == "novel_in_range"
        )

        # UTR / promoter
        assert CDNA_NOTATION_RE.fullmatch("c.-25G>A")
        assert CDNA_NOTATION_RE.fullmatch("c.*12C>T")
        assert _normalize_cdna("c.-25G>A") == "c.-25G>A"
        assert _normalize_cdna("c.*12C>T") == "c.*12C>T"
        assert _normalize_cdna("IVS9+1G>A") == "IVS9+1G>A"
        assert VariantNormalizer("KCNQ1").normalize_cdna("c.-25G>A") == "c.-25G>A"
        assert {
            "synonymous",
            "start_loss",
            "stop_loss",
            "utr_regulatory",
        } <= VARIANT_CLASS_VALUES


class TestPDFGroundingVFQuarantineAndScannerRegression:
    def test_pdf_two_column_and_column_major_identity_grounding_disciplined(
        self, tmp_path: Path
    ):
        # Two-column interleaved PDF prose with line-break hyphenation
        two_col = (
            "s within et al.8 This analysis showed a heterozygous mu-\n"
            "normallimitsanddidnotshowlungedema.Struc- tation at position 5,040 in the last coding exon\n"
            "tural heart disease was excluded by echocardio- 28 with a deletion three bases TTA and inser-\n"
            "graphy. On subsequent Holter-ECG, frequent pe- tion of a C. Such a mutation would cause a\n"
        )
        norm_two_col = normalize_for_quote_match(two_col)
        q_two_col = (
            "This analysis showed a heterozygous mutation at position 5,040 in the last "
            "coding exon 28 with a deletion three bases TTA and insertion of a C."
        )
        assert identity_quoted_in_packet(
            q_two_col, norm_two_col, {"variant": "c.5040_5042delinsC"}
        )
        # Fabricated sentence still rejected even when mentioning a real number
        assert not identity_quoted_in_packet(
            "We fabricated a completely different syndrome at position 5,040 in another organ.",
            norm_two_col,
            {"variant": "c.5040_5042delinsC"},
        )

        # Column-major PDF table serialization
        col_major = "C39X\nR273X\n1382delA\n\n1\n1\n1\n\n3\n1\n1\n\nPresent study\nPresent study\nPresent study\n"
        norm_cm = normalize_for_quote_match(col_major)
        assert identity_quoted_in_packet(
            "C39X | 1 | 3 | Present study", norm_cm, {"variant": "p.Cys39Ter"}
        )
        assert not identity_quoted_in_packet(
            "FAKE999X | 1 | 3 | Present study", norm_cm, {"variant": "FAKE999X"}
        )
        # Count grounding stays strictly verbatim via quoted_in_packet!
        assert not quoted_in_packet("C39X | 1 | 3 | Present study", norm_cm)

        # Co-reported parenthetical partner variant must not be stolen
        co_rep = map_variant_notations(
            {"variant": "intronic (family b, co-reported with p.D1690N)"}, "SCN5A"
        )
        assert co_rep["protein_notation"] is None

    def test_vf_quarantine_safety_protects_valid_cdna_and_ivs(self):
        # KCNH2 22727609: author typo p.P640del paired with valid in-range c.1919_1921delTCT
        cls = vfe.classify_unmatched(
            "p.P640del",
            "c.1919_1921delTCT",
            max_pos=1159,
            residues={640: {"F"}},
            other_gene_residues={"SCN5A": {640: {"P"}}},
        )
        assert cls != "wrong_gene_residue_mismatch"
        assert cls == "residue_offset_suspect"
        assert vfe.classify_unmatched("", "IVS9+1G>A", max_pos=1159) == "ivs_splice"
        assert (
            vfe.classify_unmatched(
                "",
                "",
                max_pos=4967,
                structural_description="deletion of exon 3",
                variant_class="exon_deletion",
            )
            == "structural_cnv"
        )
        assert vfe.parse_protein_key("p.Gln90Trpfs*14") == "Q90Wfs*14"
        assert vfe.parse_protein_key("p.Glu1784del") == "E1784del"
        assert vfe.parse_protein_key("p.Gly189=") == "G189="
        assert vfe.parse_protein_key("p.Met1?") == "M1?"
        assert vfe.parse_protein_key("p.*1160Argext*12") == "*1160Rext*12"
        assert "ivs_splice" in db_to_predictions.TRUSTED_UNMATCHED_VF_CLASSES
        assert "structural_cnv" in db_to_predictions.TRUSTED_STRUCTURAL_VF_CLASSES

    def test_variant_scanner_no_fabricated_missense_on_del_and_scans_non_missense(self):
        scanner = VariantScanner("KCNH2")
        text = (
            "Patients carried p.Glu552del, p.Gly189=, p.Met1?, p.*1160Argext*12, "
            "p.Leu552dup, c.-25G>A, and c.169-?_273+?del in KCNH2."
        )
        res = scanner.scan(text)
        norms = set(res.unique_normalized)
        assert "E552del" in norms
        assert "G552D" not in norms
        assert "E552D" not in norms
        assert "G189G" in norms
        assert "M1?" in norms
        assert "*1160Rext*12" in norms
        assert "L552dup" in norms
        assert "c.-25G>A" in norms
        assert "c.169-?_273+?del" in norms


class TestPromptsAndWireSchemaComprehensiveness:
    def test_prompts_and_v2_clinical_comprehensive_cover_all_non_missense_classes(self):
        assert "v2_clinical_comprehensive" in PROMPT_GUIDANCE
        for kw in (
            "Nonsense",
            "Frameshifts",
            "In-frame indels",
            "deep intronic",
            "Exon-level",
            "Synonymous",
            "Start-loss",
            "stop-loss",
            "UTR",
        ):
            assert kw.lower() in GUIDANCE_V2_CLINICAL_COMPREHENSIVE.lower(), kw

        for prompt in (EXTRACTION_SYSTEM_PROMPT, COMPACT_EXTRACTION_SYSTEM_PROMPT):
            for kw in (
                "synonymous",
                "start_loss",
                "stop_loss",
                "utr_regulatory",
                "exon_deletion",
                "deep_intronic",
            ):
                assert kw in prompt, kw

        payload = {
            "gene": "RYR2",
            "pmid": "19216760",
            "study_type": "Case series",
            "study_design": "case_series",
            "ascertainment": "proband_referral",
            "coverage_notes": "complete",
            "source_limitations": [],
            "rows": [
                {
                    "v": "EXON 3 DELETION",
                    "a": ["c.168-301_c.273+722del1128"],
                    "c": "c.168-301_c.273+722del1128",
                    "p": None,
                    "s": "exon 3 deletion",
                    "vc": "exon_deletion",
                    "sd": "deletion of exon 3",
                    "g": None,
                    "q": "exon 3 deletion was found in 4 carriers",
                    "l": "Results",
                    "n": 4,
                    "f": None,
                    "u": None,
                    "t": None,
                    "e": [
                        {
                            "k": ["n"],
                            "q": "=",
                            "l": "=",
                            "h": "prose",
                            "type": "per_variant_carrier",
                            "audit": None,
                        }
                    ],
                }
            ],
        }
        decoded = structured_azure.decode(
            json.dumps(payload),
            "RYR2",
            "19216760",
            prompt_version="v2_clinical_comprehensive",
        )
        v0 = decoded["variants"][0]
        assert v0["source_notation"] == "exon 3 deletion"
        assert v0["variant_class"] == "exon_deletion"
        assert v0["structural_description"] == "deletion of exon 3"
