"""A variant the reader named must still be named after the database step.

On the 100-paper curated pilot (2026-12-14) 58 reference variants matched from
the reader's own answer and no longer matched once the answer had been adapted,
loaded and exported.  Each test below pins one cause.  The last group covers
table captions whose spaces a PDF conversion dropped, which the cohort rule
could not read.
"""

from __future__ import annotations

import pytest

from benchmarks.codex_paper_eval import run_eval as ev
from benchmarks.codex_paper_eval.db_to_predictions import (
    notation,
    source_protein_label,
)
from pipeline.table_cohort_phenotype import (
    _resolve_caption,
    classify_table_cohort,
    respace_collapsed_text,
)
from pipeline.whole_paper_adapter import map_variant_notations
from utils.legacy_notation import protein_legacy_label


# --- the adapter keeps the paper's name -------------------------------------


def test_plus_form_frameshift_is_a_protein_name():
    mapped = map_variant_notations(
        {
            "variant": "F36fs+247X",
            "protein_notation": "F36fs+247X",
            "cdna_notation": "108insT",
            "source_notation": "F36fs+247X*",
        },
        "KCNQ1",
    )
    assert mapped["protein_notation"] == "p.F36fs*247"
    # The bare nucleotide indel is kept for the loader, not dropped.
    assert mapped["legacy_notation"] == "108insT"
    assert mapped["cdna_notation"] is None
    assert ev.matches(notation("p.F36fs*247", "c.108insT"), "F36fsX", "KCNQ1")


def test_stop_spelled_as_a_word_becomes_ter():
    mapped = map_variant_notations(
        {"variant": "p.Glu346Ter", "protein_notation": "p.Glu346stop"}, "SCN5A"
    )
    assert mapped["protein_notation"] == "p.Glu346Ter"


def test_residue_range_label_is_kept_when_it_is_the_only_name():
    mapped = map_variant_notations(
        {
            "variant": "64_70delPASPAAP",
            "protein_notation": "64_70delPASPAAP",
            "cdna_notation": "190_210delCCTGCGTCCCCGGCCGCGCCC",
            "source_notation": "64_70delPASPAAP*",
        },
        "KCNQ1",
    )
    assert mapped["legacy_notation"] == "64_70delPASPAAP"
    assert mapped["genomic_position"] is None


@pytest.mark.parametrize(
    "label, kept",
    [
        ("340delF", "340delF"),
        ("391dupS", "391dupS"),
        ("64_70delPASPAAP", "64_70delPASPAAP"),
        ("1795_1796insD", "1795_1796insD"),
        ("p.360_361dupKQ", "360_361dupKQ"),
        # Nucleotide payloads stay with the cDNA rules.
        ("1017_1019delCTT", None),
        ("393dupA", None),
        ("1795insA", None),
    ],
)
def test_protein_label_grammar_covers_ranges_and_duplications(label, kept):
    assert protein_legacy_label(label) == kept


# --- the exporter adds the paper's own protein-level label -------------------


@pytest.mark.parametrize(
    "protein, cdna, source, gold, gene",
    [
        (None, "c.1017_1019delCTT", "340delF", "340DELF", "KCNQ1"),
        (None, "c.1171_1173dupCTT", "391dupS*", "391DUPS", "KCNQ1"),
        (None, "c.5387_5388insTGA", "1795_1796insD", "P.Y1795_E1796INSD", "SCN5A"),
        (None, "c.1071_1076dupGAAGCA", "p.360_361dupKQ*", "360_361DUPKQ", "KCNQ1"),
        (
            "p.Ala586_Leu587del",
            "c.1756_1761del",
            "586_587delAL*",
            "P.586_587DELAL",
            "SCN5A",
        ),
    ],
)
def test_export_carries_the_source_protein_label(protein, cdna, source, gold, gene):
    without = notation(protein, cdna)
    exported = notation(protein, cdna, source=source)
    assert not ev.matches(without, gold, gene)
    assert ev.matches(exported, gold, gene)


def test_source_label_is_narrow_and_not_repeated():
    assert source_protein_label("c.521G>A  p.R147H") is None
    assert source_protein_label("F36fs+247X*") is None
    assert source_protein_label(None) is None
    assert notation(None, None, legacy="1795insD", source="1795insD") == "1795insD"
    assert notation("p.Arg147His", "c.440G>A", source="R147H") == "p.Arg147His c.440G>A"


# --- the matcher reads an exported label ------------------------------------


@pytest.mark.parametrize(
    "exported, gold, gene",
    [
        ("D651AfsX25 c.1950_1953del", "c.1950_1953delAGAT", "SCN5A"),
        ("R1860KfsX13 c.5577_5578dup", "c.5577_5578dupAA", "SCN5A"),
        ("F2004dup c.6010_6012dup", "P.F2004DUP", "SCN5A"),
        ("I137_C139dup c.410_418dup", "P.I137_C139DUP", "SCN5A"),
        ("p.G219fsX236 c.657delG", "G219fsX", "KCNQ1"),
    ],
)
def test_exported_label_matches_what_its_parts_match(exported, gold, gene):
    assert ev.matches(exported, gold, gene)


def test_omitted_bases_pair_only_on_the_same_coordinates():
    same = ev.cdna_range_indel_omitted_bases_match
    assert same("c.1950_1953del", "c.1950_1953delAGAT")
    assert same("c.5577_5578dupAA", "c.5577_5578dup")
    assert not same("c.1950_1953del", "c.1950_1954delAGATT")
    assert not same("c.1950_1953delAGAT", "c.1950_1953delTTTT")
    assert not same("c.1950_1953del", "c.1950_1953dupAGAT")
    assert not same("c.1950_1953del", "c.1950_1953del")


def test_position_bridges_stay_closed_between_different_cdna_alleles():
    # Tranche 01: a stop at codon 1136 must not pair with a deletion there.
    assert not ev.matches("p.Tyr1136* c.3408C>A", "c.3407_3409delACT", "SCN5A")
    # One base apart is still a different printed allele.
    assert not ev.matches("A1223PfsX7 c.3666del", "c.3667delG", "SCN5A")
    # A coordinate split from its operation is not a name.
    assert "c.657" not in ev.variant_candidates("c.657 delG", "KCNQ1")


# --- captions whose spaces were dropped --------------------------------------

_PACKET = """Atrial fibrillation in Brugada syndrome

Brugada syndrome was diagnosed in patients with a type 1 pattern. Mutations
were found in the reference alleles of healthy controls and in patients
referred without structural heart disease. Table 1 provides a list of the
mutations found in this cohort.

| Table1 Mutationsfoundin78patientswithBrugadasyndrome |     |     |
| ---------------------------------------------------- | --- | --- |
| Nucleotide change                                    | Amino acid | Number |
| c.2582_2583delTT                                     | F861WfsX90 | 7 |

Table2 showsthevariantsfoundinhealthycontrols and nothing else.

| Table3 Variantsfoundin100healthycontrols |     |
| ---------------------------------------- | --- |
| c.1673A>G | 12 |
"""


def test_collapsed_caption_is_read_with_the_papers_own_words():
    assert (
        respace_collapsed_text("Mutationsfoundin78patientswithBrugadasyndrome", _PACKET)
        == "Mutations found in 78 patients with Brugada syndrome"
    )
    caption, status = _resolve_caption("Table 1", _PACKET)
    assert status == "resolved"
    assert caption == "Table 1 Mutations found in 78 patients with Brugada syndrome"
    decision = classify_table_cohort(caption, "Number", headers=())
    assert decision.role == "case"


def test_ordinary_text_and_notation_are_left_alone():
    for text in (
        "Table 2. Control variants found in 2,600 reference alleles",
        "c.2582_2583delTT",
        "electrocardiographic",
        "p.Phe861TrpfsTer90",
    ):
        assert respace_collapsed_text(text, _PACKET) == text


def test_a_body_sentence_is_not_taken_for_a_caption():
    caption, status = _resolve_caption("Table 2", _PACKET)
    assert status == "unresolved"
    assert caption == "Table 2"


def test_collapsed_control_caption_is_not_read_as_a_case_table():
    caption, _ = _resolve_caption("Table 3", _PACKET)
    assert classify_table_cohort(caption, "Number", headers=()).role != "case"
