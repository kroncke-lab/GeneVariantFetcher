"""Negative controls for matching, exporting and loading literature labels."""

import pytest

from benchmarks.codex_paper_eval import run_eval as ev
from benchmarks.codex_paper_eval.db_to_predictions import (
    grounded_in_source,
    merge_same_variant,
    notation,
    source_protein_label,
)
from harvesting.migrate_to_sqlite import sanitize_variant_notation
from pipeline.whole_paper_adapter import map_variant_notations
from utils.legacy_notation import protein_legacy_label


@pytest.mark.parametrize(
    "gene,left,right",
    [
        ("SCN5A", "SCN5A c.368G>A", "SCN5A c.5350G>A"),
        ("KCNQ1", "KCNQ1 p.R190Q", "KCNQ1 p.G314S"),
        ("KCNH2", "KCNH2 c.100G>A", "KCNH2 c.200C>T"),
        ("RYR2", "del exon10", "dup exon10"),
        ("SCN5A", "c.100G>A IVS12", "c.200C>T IVS12"),
        ("SCN5A", "NM_198056 c.100G>A", "NM_198056 c.200C>T"),
        ("KCNH2", "c.Exon9 IVS Del", "c.Exon9 IVS Dup"),
        ("RYR2", "N4736 DEL", "N4736 DUP"),
        ("RYR2", "DEL F4853", "DUP F4853"),
        ("SCN5A", "p.F2004dup c.6010_6012dup", "p.F2004dup c.6011_6013dup"),
        ("KCNQ1", "p.G219fsX236 c.657delG", "p.G219fsX236 c.658delA"),
        ("KCNH2", "593stop c.1777C>T", "593stop c.1779G>A"),
        ("KCNQ1", "p.Leu342Phe c.1023_1024delGCinsTT", "p.Leu342Phe c.1024C>T"),
        ("KCNH2", "340delF", "340delE"),
        ("KCNH2", "360_361dupKQ", "360_361dupNQ"),
        ("KCNQ1", "c.108del2", "c.108del3"),
        ("KCNQ1", "108-110delAGT", "c.108-110delAGT"),
        ("KCNQ1", "108-110delAGT", "110delAGT"),
        ("KCNQ1", "c.108-110delAGT", "110delAGT"),
    ],
)
def test_a_shared_fragment_is_not_evidence_of_the_same_allele(gene, left, right):
    for compare in (ev.matches, ev.twin_identical):
        assert not compare(left, right, gene)
        assert not compare(right, left, gene)


@pytest.mark.parametrize(
    "left,right",
    [
        ("c.1950_1953del", "c.1950_1953delA"),
        ("c.1950_1953del", "c.1950_1953delAGATAGAT"),
        ("c.1953_1950del", "c.1953_1950delAGAT"),
        ("c.5577_5578dup", "c.5577_5578dupA"),
    ],
)
def test_omitted_bases_require_a_consistent_span(left, right):
    for a, b in ((left, right), (right, left)):
        assert not ev.cdna_range_indel_omitted_bases_match(a, b)
        assert not ev.matches(a, b, "KCNH2")
        assert not ev.twin_identical(a, b, "KCNH2")


@pytest.mark.parametrize(
    "gene,left,right",
    [
        ("SCN5A", "F2004dup c.6010_6012dup", "P.F2004DUP"),
        ("KCNQ1", "p.G219fsX236 c.657delG", "G219fsX"),
        ("KCNH2", "D651AfsX25 c.1950_1953del", "c.1950_1953delAGAT"),
    ],
)
def test_complete_embedded_aliases_still_match(gene, left, right):
    assert ev.matches(left, right, gene)
    assert ev.matches(right, left, gene)


def test_gene_name_alone_cannot_ground_an_external_link():
    assert not grounded_in_source("KCNQ1 p.R190Q", "KCNQ1", "KCNQ1 P.G314S")
    assert grounded_in_source("KCNQ1 p.R190Q", "KCNQ1", "KCNQ1 P.R190Q")


def test_source_labels_distinguish_stops_from_footnotes():
    assert source_protein_label("593*") == "593*"
    assert source_protein_label("391dupS*") == "391dupS"
    for label in ("1950_1953DELINST", "100delBP", "108insU"):
        assert protein_legacy_label(label) is None


def test_do_not_add_an_unrelated_source_label_to_a_record():
    assert notation(None, "c.100G>A", source="340delF") == "c.100G>A"
    assert notation(None, "c.1171_1173dupCTT", source="340delF") == "c.1171_1173dupCTT"
    assert notation("p.Phe340del", None, source="340delE") == "p.Phe340del"
    assert notation("p.Phe340del", None, source="340delF") == "p.Phe340del 340delF"


@pytest.mark.parametrize("carriers", [0, 2])
def test_conflicting_counted_alleles_are_distinct_across_layers(carriers):
    rows = [
        dict(
            variant="p.F29L c.87C>A", source_layer="llm_text", carriers=33, affected=33
        ),
        dict(
            variant="F29L c.87C>G",
            source_layer="regex_table",
            carriers=carriers,
            affected=carriers,
        ),
    ]
    assert {row["carriers"] for row in merge_same_variant(rows, "KCNH2")} == {
        33,
        carriers,
    }


@pytest.mark.parametrize("label", ["108del2", "108-110delAGT", "108insT"])
def test_only_unambiguous_bare_dna_labels_are_promoted_during_loading(label):
    row = map_variant_notations(
        {
            "variant": "F36fs+247X",
            "protein_notation": "F36fs+247X",
            "cdna_notation": label,
            "source_notation": "F36fs+247X*",
        },
        "KCNQ1",
    )
    row["gene_symbol"] = "KCNQ1"
    assert sanitize_variant_notation(row)
    if label == "108insT":
        assert row["cdna_notation"] == "c.108insT"
    else:
        assert row["cdna_notation"] is None
        assert row["legacy_notation"] == label
