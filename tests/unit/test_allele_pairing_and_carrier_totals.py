"""Allele pairing in the vertical gene-table parser and Markdown carrier totals.

The vertical parser pairs a record's coding-DNA changes with its protein
changes the way the routed-table parser does: each change once, a coding change
only beside the protein at its codon. The Markdown parser's carrier total
leaves out count columns named for one phenotype when the table prints a plain
count of the study's carriers, and never adds counts of earlier reports. All
offline and gold-free.
"""

from __future__ import annotations

import pytest

from pipeline.extraction import ExpertExtractor


@pytest.fixture
def extractor() -> ExpertExtractor:
    # Function scope: the extractor reads Settings, which the autouse
    # ``isolated_settings`` fixture provides per test.
    return ExpertExtractor(models=["gpt-4"])


def _vertical_alleles(extractor: ExpertExtractor, gene: str, *cells: str) -> list:
    """Parse one vertical record: the gene marker followed by ``cells``."""
    text = (
        f"Table 4. {gene} variants in the probands\n"
        f"Gene\nNucleotide\nAmino acid\n{gene}\n" + "\n".join(cells) + "\n"
    )
    return [
        (v["cdna_notation"], v.get("legacy_notation"), v["protein_notation"])
        for v in extractor._parse_vertical_gene_table_variants(text, gene)
    ]


def test_vertical_lone_cdna_joins_only_the_protein_at_its_codon(extractor):
    assert _vertical_alleles(extractor, "KCNQ1", "1588C>T", "R190W, Q530X") == [
        ("c.1588C>T", None, "Q530X"),
        (None, None, "R190W"),
    ]


def test_vertical_alleles_listed_in_another_order_pair_by_codon(extractor):
    assert _vertical_alleles(extractor, "KCNQ1", "1588C>T, 569G>A", "R190Q, Q530X") == [
        ("c.1588C>T", None, "Q530X"),
        ("c.569G>A", None, "R190Q"),
    ]


def test_vertical_placeholder_keeps_its_place_in_a_parallel_cell(extractor):
    assert _vertical_alleles(extractor, "KCNQ1", "-, 1588C>T", "R190W, Q530X") == [
        (None, None, "R190W"),
        ("c.1588C>T", None, "Q530X"),
    ]
    assert _vertical_alleles(extractor, "KCNQ1", "569G>A, 1588C>T", "R190Q, -") == [
        ("c.569G>A", None, "R190Q"),
        ("c.1588C>T", None, None),
    ]


def test_vertical_cell_holding_both_notations_is_one_allele(extractor):
    """BRCA1 BIC ``300T>G`` beside ``Cys61Gly`` in one cell would be codon 100."""
    assert _vertical_alleles(extractor, "BRCA1", "300T>G, Cys61Gly") == [
        (None, None, "Cys61Gly")
    ]
    assert _vertical_alleles(extractor, "KCNQ1", "c.569G>A, p.R190Q") == [
        ("c.569G>A", None, "p.R190Q")
    ]
    # The same label in separate cells was already refused.
    assert _vertical_alleles(extractor, "BRCA1", "300T>G", "Cys61Gly") == [
        (None, None, "Cys61Gly")
    ]


def test_vertical_bare_number_at_no_listed_codon_is_not_kept_as_cdna(extractor):
    assert _vertical_alleles(extractor, "BRCA1", "300T>G", "Cys61Gly, Glu1250Ter") == [
        (None, None, "Cys61Gly"),
        (None, None, "Glu1250Ter"),
    ]


def _markdown_counts(
    extractor: ExpertExtractor, gene: str, headers: list, *rows: list
) -> list:
    text = (
        f"Table 2. {gene} variants and carrier counts\n\n"
        + "| "
        + " | ".join(headers)
        + " |\n|"
        + "---|" * len(headers)
        + "\n"
        + "".join("| " + " | ".join(row) + " |\n" for row in rows)
    )
    return [
        (
            v["penetrance_data"].get("total_carriers_observed"),
            v["penetrance_data"].get("affected_count"),
            v["penetrance_data"].get("unaffected_count"),
        )
        for v in extractor._parse_markdown_table_variants(text, gene)
    ]


def test_phenotype_named_people_counts_leave_the_carrier_total(extractor):
    assert _markdown_counts(
        extractor,
        "KCNH2",
        ["Variant", "No. of patients", "Affected patients", "Unaffected patients"],
        ["p.Ala561Val", "5", "3", "2"],
        ["p.Gly628Ser", "3", "0", "3"],
    ) == [(5, 3, 2), (3, 0, 3)]
    assert _markdown_counts(
        extractor,
        "KCNH2",
        ["Variant", "Individuals (n)", "Affected individuals"],
        ["p.Ala561Val", "5", "3"],
    ) == [(5, 3, None)]


def test_phenotype_named_people_counts_are_the_total_without_a_plain_count(
    extractor,
):
    assert _markdown_counts(
        extractor,
        "KCNH2",
        ["Variant", "Affected patients", "Unaffected patients"],
        ["p.Ala561Val", "5", "3"],
    ) == [(8, 5, 3)]


def test_counts_of_earlier_reports_stay_out_of_the_carrier_total(extractor):
    """BRCA1 PMID 16455195, Table 1, with plain integers in the count cells.

    The affected-families column is the table's people count; the counts of
    other Korean reports and of BIC entries are not this study's carriers.
    """
    table = """
Table 1. BRCA1 germline mutations

| Exon/Intron | Sequence variant | BIC traditional nomenclature | Effect on amino acids | Affected families/patients (number) | Other reports in Korean patients (number) | BIC entries |
| --- | --- | --- | --- | --- | --- | --- |
| BRCA1 |  |  |  |  |  |  |
| 11 | c.1961delA | 2080delA | p.K654SfsX47 | 2 | 3 | 25 |
| 11 | c.2048delA | 2167delA | p.K683SfsX7 | 4 | 1 | 10 |
"""
    variants = extractor._parse_markdown_table_variants(table, "BRCA1")

    assert {
        v["protein_notation"]: v["penetrance_data"]["total_carriers_observed"]
        for v in variants
    } == {"p.K654SfsX47": 2, "p.K683SfsX7": 4}
    assert _markdown_counts(
        extractor,
        "KCNH2",
        ["Variant", "No. of carriers", "Carriers in literature"],
        ["p.Ala561Val", "4", "12"],
    ) == [(4, None, None)]


def test_vertical_cell_with_other_words_gives_only_its_first_change(extractor):
    """RYR2 PMID 15544015: an italic gene name left alone on a line of prose.

    The sentence after it is not a cell listing one carrier's alleles, so the
    record stays the single change it was and the rest of the sentence is left
    to the text extractors.
    """
    text = (
        "Six distinct\nRyR2\nmissense mutations were discovered in 7 cases. "
        "The mutations, R420W, S2246L, N4097S, E4146K, T4158P, and R4497C, "
        "involved nonconservative substitutions.\n"
    )
    variants = extractor._parse_vertical_gene_table_variants(text, "RYR2")

    assert [v["protein_notation"] for v in variants] == ["R420W"]
    # A note after a change is not a second allele: the pair is still compared.
    assert _vertical_alleles(extractor, "BRCA1", "300T>G", "Cys61Gly, founder") == [
        (None, None, "Cys61Gly")
    ]


def test_vertical_equivalent_spellings_are_one_record(extractor):
    """KCNQ1 PMID 34531279 writes each change twice in one cell."""
    assert _vertical_alleles(extractor, "KCNQ1", "p.Arg366Trp , R366W") == [
        (None, None, "p.Arg366Trp")
    ]
    assert _vertical_alleles(extractor, "KCNH2", "p.Ser428fs, S428fs") == [
        (None, None, "p.Ser428fs")
    ]


def test_vertical_legacy_label_is_not_also_read_as_a_protein(extractor):
    """BRCA1 PMID 12677558 lists three founder mutations in one cell.

    ``4158delA`` is a nucleotide deletion: it is neither the protein deletion
    ``A4158del`` nor the nucleotide change of the cell's first entry.
    """
    assert _vertical_alleles(extractor, "BRCA1", "T300G, 4158delA, 5382insC") == [
        (None, "4158delA", None),
        (None, "5382insC", None),
        (None, None, "T300G"),
    ]
    # After the record's coding change, the same shape is its protein change.
    assert _vertical_alleles(extractor, "BRCA1", "c.981_982del", "C328DEL") == [
        ("c.981_982del", None, "C328DEL")
    ]


def test_numeric_tail_is_not_read_from_an_excluded_count_column(extractor):
    assert _markdown_counts(
        extractor,
        "KCNH2",
        ["Variant", "Carriers in literature"],
        ["p.Ala561Val", "25"],
    ) == [(None, None, None)]


def test_case_columns_beside_family_cohorts_stay_in_the_carrier_total(extractor):
    """BRCA1 PMID 23372765: one column per cohort, families and cases alike."""
    assert _markdown_counts(
        extractor,
        "BRCA1",
        [
            "Nucleotide change",
            "Protein change",
            "BC families (n = 741)",
            "OC families (n = 16)",
            "Unselected ovarian cases (n = 245)",
            "Controls (n = 466)",
        ],
        ["c.556C>T", "p.(Arg186*)", "-", "-", "1", "-"],
        ["c.47T>C", "p.(Met16Thr)", "1", "-", "-", "-"],
    ) == [(1, 1, None), (1, None, None)]


def test_count_cell_of_several_numbers_is_not_one_carrier(extractor):
    """BRCA2 PMID 19476645: "1/2/12" is cases / all found / tested."""
    assert _markdown_counts(
        extractor,
        "BRCA2",
        [
            "Exon/Intron",
            "Nucleotide change",
            "Amino Acid change",
            "# found in prostate cases/total found/# with valid results",
            "Pedigree segregation",
            "Literature observing same variant in other prostate cancer cases",
        ],
        ["10", "1093A>C", "N289H", "2/3/123", "9434307", "11,19,21,22"],
        ["10", "1342A>C", "N372H", "5/6/123", "9990205", "11,19,21,22"],
    ) == [(None, None, None), (None, None, None)]
