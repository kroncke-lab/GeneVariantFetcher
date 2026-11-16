"""Both table parsers read the same phenotype columns, and read them one way.

``row_phenotype_columns`` chooses, from a table's headers, the columns that
describe the carrier's own phenotype; the routed-table parser and the Markdown
parser pass every one of those cells, and only those, to
``row_phenotype_status``. These tests pin the column choice, the parity of the
two parsers on one row, and the cell readings that must stay null: negated,
hedged or unexamined negatives, a measurement beside a negative, genotype or
role labels, Y/N answers under a negatively worded header, and dated headers
that do not date this carrier's own diagnosis. All offline and gold-free.
"""

from __future__ import annotations

import pytest

from pipeline.extraction import ExpertExtractor
from pipeline.phenotype_cells import (
    is_diagnosis_age_header,
    is_non_phenotype_subject_header,
    is_phenotype_header,
    names_genotype_positive_phenotype_negative,
    row_phenotype_columns,
    row_phenotype_status,
)
from pipeline.phenotype_count_guard import apply_phenotype_count_guard
from pipeline.table_router import (
    _infer_column_mapping_from_headers,
    enumerate_markdown_tables,
    parse_routed_table,
)


@pytest.fixture
def extractor() -> ExpertExtractor:
    return ExpertExtractor(models=["gpt-4"])


def _counts(variant: dict) -> tuple:
    pdata = variant["penetrance_data"]
    return (
        pdata.get("total_carriers_observed"),
        pdata.get("affected_count"),
        pdata.get("unaffected_count"),
    )


def _one_row_table(headers: list[str], cells: list[str]) -> str:
    header = "| Patient | Gene | cDNA | " + " | ".join(headers) + " |"
    rule = "|" + "---|" * (3 + len(headers))
    row = "| P1 | KCNH2 | c.1682C>T | " + " | ".join(cells) + " |"
    return (
        f"Table 1. Clinical findings of the KCNH2 patients\n\n{header}\n{rule}\n{row}\n"
    )


def _both_parsers(extractor, text: str, gene: str = "KCNH2") -> tuple[list, list]:
    (table,) = enumerate_markdown_tables(text)
    mapping = _infer_column_mapping_from_headers(table, target_gene=gene)
    assert mapping is not None
    routed = [_counts(v) for v in parse_routed_table(table, mapping, gene)]
    markdown = [
        _counts(v) for v in extractor._parse_markdown_table_variants(text, gene)
    ]
    return routed, markdown


# --- Column choice ---------------------------------------------------------------


def test_columns_are_chosen_from_the_headers_alone():
    headers = [
        "Patient",
        "Clinical significance",  # the variant's classification
        "Clinical course",  # the course, not the status
        "Clinical data available",
        "Clinical evaluation",
        "Family history",
        "Treatment history",
        "Notes",
        "ECG findings",  # an assessed test's findings
        "Age at diagnosis (years)",  # a bare age
        "Phenotype of the proband",  # someone else, in a relatives table
        "eTable 3. Carrier rates in participants with a diagnosis of diabetes",
        "Phenotype",
        "Symptoms",
        "Clinical features",
        "Clinical presentation",
        "Affection status",
        "Clinical history",  # the carrier's own diagnoses
        "Clinical events",
        "Age at diagnosis of LQTS",
    ]
    chosen = [headers[idx] for idx in row_phenotype_columns(headers)]

    assert chosen == [
        "Phenotype",
        "Symptoms",
        "Clinical features",
        "Clinical presentation",
        "Affection status",
        "Clinical history",
        "Clinical events",
        "Age at diagnosis of LQTS",
    ]


@pytest.mark.parametrize(
    ("header", "other_subject"),
    [
        ("Phenotype in kindred", True),
        ("Spouse phenotype", True),
        ("Phenotype of index case", True),
        ("Phenotype of the proband", True),
        ("Phenotype (sister)", True),
        ("Predicted phenotype", True),
        ("Clinical course", True),
        ("Clinical outcome", True),
        ("Symptoms during treatment", True),
        ("Phenotype data available", True),
        # The proband's own column in a table of probands stays readable, and
        # when the carrier was assessed does not change the subject.
        ("Proband phenotype", False),
        ("Phenotype at last follow-up", False),
        ("Symptoms at presentation", False),
    ],
)
def test_columns_about_other_people_or_other_aspects(header, other_subject):
    assert is_non_phenotype_subject_header(header) is other_subject
    assert is_phenotype_header(header) is not other_subject


@pytest.mark.parametrize(
    ("header", "named"),
    [
        ("Clinical Historyc", True),
        ("Clinical featuresa", True),
        ("Clinical eventsb", True),
        ("Personal history of cancerd", True),
        ("Clinical coursec", False),
        ("Clinical significancea", False),
        ("Family historyc", False),
        ("Clinical signal", False),
    ],
)
def test_a_glued_footnote_letter_does_not_hide_the_phenotype_name(header, named):
    assert is_phenotype_header(header) is named


def test_routed_parser_reads_a_column_whose_header_carries_a_footnote_letter():
    # BRCA1 PMID 26681312, Table 4: the converter glued each superscript
    # footnote letter onto its header.
    text = """Table 4. BRCA1 variants identified in the tested patients

| Gene | Coding DNAa | Protein | Classification | Molecular Effectb | Clinical Historyc |
|---|---|---|---|---|---|
| BRCA1 | c.1116G>A | p.Trp372Ter | Pathogenic | Nonsense | Melanoma |
| BRCA1 | c.1360_1361delAG | p.Ser454Ter | Pathogenic | Frameshift | Ovarian |
"""
    (table,) = enumerate_markdown_tables(text)
    mapping = _infer_column_mapping_from_headers(table, target_gene="BRCA1")
    routed = parse_routed_table(table, mapping, "BRCA1")

    assert [_counts(v) for v in routed] == [(1, 1, None), (1, 1, None)]
    assert [v["patients"]["phenotype"] for v in routed] == ["Melanoma", "Ovarian"]


def test_a_bare_clinical_header_reads_nothing():
    for header, cell in [
        ("Clinical course", "Stable"),
        ("Clinical course", "Uneventful"),
        ("Clinical outcome", "Alive"),
        ("Clinical evaluation", "Yes"),
        ("Clinical data available", "Yes"),
        ("Clinical follow-up", "Lost to follow-up"),
        ("ECG findings", "Normal"),
    ]:
        assert row_phenotype_status([(header, cell)]) is None, (header, cell)


# --- One row, both parsers --------------------------------------------------------


@pytest.mark.parametrize(
    ("headers", "cells", "expected"),
    [
        # A dated diagnosis beside a symptom-free note contradicts it.
        (
            ["Age at diagnosis of breast cancer", "Symptoms"],
            ["47", "Asymptomatic"],
            (1, None, None),
        ),
        # A dated diagnosis stands beside a bare "No" under a feature column.
        (
            ["Age at diagnosis of breast cancer", "Clinical features"],
            ["47", "No"],
            (1, 1, None),
        ),
        # A course note is not read; the phenotype column decides.
        (["Clinical course", "Phenotype"], ["Stable", "Unaffected"], (1, 0, 1)),
        (["Clinical course"], ["Stable"], (1, None, None)),
        (
            ["Age at Diagnosis/Sex", "Clinical course", "Notes"],
            ["35/M", "Stable", "VT/TdP, AVB"],
            (1, None, None),
        ),
        # A classification column and a normal ECG do not outvote the symptoms.
        (
            ["Clinical significance", "ECG findings", "Symptoms"],
            ["Pathogenic", "Normal", "Syncope"],
            (1, 1, None),
        ),
        # Two phenotype columns that contradict each other abstain.
        (["Phenotype", "Symptoms"], ["LQTS", "Asymptomatic"], (1, None, None)),
        # "Yes" under a negatively worded header is never affected.
        (["Symptom-free (Y/N)"], ["Yes"], (1, None, None)),
    ],
)
def test_both_parsers_read_one_row_the_same_way(extractor, headers, cells, expected):
    routed, markdown = _both_parsers(extractor, _one_row_table(headers, cells))

    assert routed == markdown == [expected]


def test_routed_parser_stores_every_phenotype_cell_it_read():
    text = _one_row_table(
        ["Clinical course", "Phenotype", "Symptoms"], ["Stable", "LQTS", "Syncope"]
    )
    (table,) = enumerate_markdown_tables(text)
    mapping = _infer_column_mapping_from_headers(table, target_gene="KCNH2")
    (variant,) = parse_routed_table(table, mapping, "KCNH2")

    assert _counts(variant) == (1, 1, None)
    assert variant["patients"]["phenotype"] == "LQTS; Syncope"


def test_a_censoring_age_column_counts_nobody_affected_in_either_parser(extractor):
    text = """Table 5. Characteristics of BRCA2 mutation carriers

| Individual | Nucleotide change | AA change | Age at diagnosis of breast cancer or last contact |
|---|---|---|---|
| III:1 | 6943 G>T | E2239X | 47 |
| III:2 | 9097 C>T | Q2957X | 62 |
"""
    (table,) = enumerate_markdown_tables(text)
    mapping = _infer_column_mapping_from_headers(table, target_gene="BRCA2")
    routed = parse_routed_table(table, mapping, "BRCA2")
    text_md = text.replace("| 6943 G>T | E2239X |", "| 6943 G>T | p.Glu2239Ter |")
    text_md = text_md.replace("| 9097 C>T | Q2957X |", "| 9097 C>T | p.Gln2957Ter |")
    markdown = extractor._parse_markdown_table_variants(text_md, "BRCA2")

    assert [_counts(v) for v in routed] == [(1, None, None), (1, None, None)]
    assert [_counts(v) for v in markdown] == [(1, None, None), (1, None, None)]


# --- Cell readings that stay null --------------------------------------------------


@pytest.mark.parametrize(
    "cell",
    [
        "Not phenotype-negative",
        "Not asymptomatic",
        "possibly non-penetrant",
        "Unaffected?",
        "Probably unaffected",
        "Presumed unaffected",
        "Apparently unaffected",
        "Unaffected (not examined)",
        "Unaffected (by history)",
        "Unaffected (unknown)",
        "Asymptomatic (status uncertain)",
    ],
)
def test_a_negated_hedged_or_unexamined_negative_is_null(cell):
    assert row_phenotype_status([("Phenotype", cell)]) is None


def test_a_hedged_negative_is_null_under_a_dated_header_too():
    header = "Age at diagnosis of breast cancer"
    assert row_phenotype_status([(header, "Unaffected")]) == "unaffected"
    assert row_phenotype_status([(header, "Unaffected?")]) is None
    assert row_phenotype_status([(header, "Not unaffected")]) is None


@pytest.mark.parametrize(
    ("header", "cell"),
    [
        ("Clinical features", "QTc 520 ms, no symptoms"),
        ("Phenotype", "QTc 520 ms, asymptomatic"),
        ("Phenotype", "Asymptomatic (QTc 520 ms)"),
        ("Phenotype", "LVEF 25%, asymptomatic"),
    ],
)
def test_a_measurement_beside_a_negative_is_a_contradiction(header, cell):
    assert row_phenotype_status([(header, cell)]) is None


def test_a_measurement_in_another_column_contradicts_a_negative():
    cells = [("Phenotype", "Unaffected"), ("Clinical findings", "QTc 520 ms")]
    assert row_phenotype_status(cells) is None
    assert row_phenotype_status([("Clinical findings", "QTc 520 ms")]) == "affected"


@pytest.mark.parametrize(
    "cell",
    [
        "Heterozygous carrier",
        "Obligate carrier",
        "Genotype positive",
        "Mutation positive",
        "Carrier only",
        "Screened relative",
        "Family member",
        "Proband's mother",
    ],
)
def test_genotype_role_and_relationship_labels_name_no_phenotype(cell):
    assert row_phenotype_status([("Phenotype", cell)]) is None


def test_a_bare_positive_answer_still_names_the_phenotype():
    assert row_phenotype_status([("Phenotype", "Positive")]) == "affected"
    assert row_phenotype_status([("Symptoms (Y/N)", "Y")]) == "affected"


@pytest.mark.parametrize(
    "header",
    [
        "Asymptomatic",
        "Asymptomatic (Y/N)",
        "Symptom-free",
        "Phenotype-negative",
        "Phenotype negative (yes/no)",
    ],
)
@pytest.mark.parametrize("answer", ["Yes", "Y", "No", "N", "Positive", "Negative"])
def test_a_bare_answer_under_a_negatively_worded_header_is_never_read(header, answer):
    assert row_phenotype_status([(header, answer)]) is None


def test_a_negatively_worded_header_still_reads_status_words():
    header = "Symptomatic/asymptomatic"
    assert row_phenotype_status([(header, "Asymptomatic")]) == "unaffected"
    assert row_phenotype_status([(header, "Symptomatic")]) == "affected"


@pytest.mark.parametrize(
    ("header", "status"),
    [
        ("Phenotype", "unaffected"),
        ("Clinical status", "unaffected"),
        ("Clinical features", None),
        ("Symptoms", None),
        ("ECG findings", None),
    ],
)
def test_a_bare_normal_is_a_status_only_under_a_status_header(header, status):
    assert row_phenotype_status([(header, "Normal")]) == status


# --- Dated diagnosis headers ---------------------------------------------------------


@pytest.mark.parametrize(
    "header",
    [
        # Someone else.
        "Age at diagnosis of breast cancer (sister)",
        "Age at diagnosis of breast cancer (husband)",
        "Age at onset of LQTS in spouse",
        # An alternative age: a contact, current, interview, visit, examination
        # or evaluation age may be an unaffected carrier's.
        "Age at diagnosis of LQTS or last examination",
        "Age at diagnosis of breast cancer or last contact",
        "Age at diagnosis of breast cancer/current age",
        "Age at onset of cancer (or current age)",
        "Age at diagnosis of breast cancer or age at interview",
        "Age at diagnosis of LQTS or at last visit",
        "Age at onset of HCM or at last evaluation",
        "Age at diagnosis of cancer (age at last contact if unaffected)",
        "Age at diagnosis of breast cancer at enrolment",
        # Not a condition: the timing of a treatment.
        "Age at onset with treatment",
        "Age at diagnosis with chemotherapy",
        "Age at diagnosis of LQTS treatment",
        # An alternative that names no disease.
        "Age at diagnosis of breast or ovarian cancer",
    ],
)
def test_dated_headers_that_do_not_date_this_carriers_own_diagnosis(header):
    assert not is_diagnosis_age_header(header)
    assert row_phenotype_status([(header, "62")]) is None


@pytest.mark.parametrize(
    "header",
    [
        "Age at diagnosis of LQTS (years)",
        "Age at onset of atrial fibrillation (AF)",
        "Age at diagnosis of breast cancer, years",
        "Age at diagnosis of breast cancer (mean ± SD)",
        "Age at initial diagnosis of HCM",
        "Age at diagnosis of ovarian cancer or primary peritoneal cancer (years)",
    ],
)
def test_dated_headers_with_only_a_unit_or_abbreviation_after_the_condition(header):
    assert is_diagnosis_age_header(header)
    assert row_phenotype_status([(header, "62")]) == "affected"


# --- The signed unaffected header ------------------------------------------------------


@pytest.mark.parametrize(
    ("header", "signed"),
    [
        ("G+/P-", True),
        ("G+P-", True),
        ("G+ / P−", True),
        ("Carriers (G+/P-)", True),
        ("G+/P+", False),
        ("GP", False),
        ("Ring position", False),
    ],
)
def test_the_signed_genotype_positive_phenotype_negative_header(header, signed):
    assert names_genotype_positive_phenotype_negative(header) is signed


def _signed_count_table(
    unaffected_header: str, affected_header: str = "Affected"
) -> str:
    return f"""Table 2. KCNH2 variants identified in the study families

| Variant | Carriers | {affected_header} | {unaffected_header} |
|---|---|---|---|
| p.Ala561Val | 5 | 3 | 2 |
| p.Arg176Trp | 4 | 4 | 0 |
"""


def _routed_counts_after_the_guard(text: str) -> tuple[dict, list]:
    (table,) = enumerate_markdown_tables(text)
    mapping = _infer_column_mapping_from_headers(table, target_gene="KCNH2")
    variants = parse_routed_table(table, mapping, "KCNH2")
    apply_phenotype_count_guard(variants)
    return mapping, [_counts(v) for v in variants]


@pytest.mark.parametrize("header", ["G+/P-", "G+P-", "G+ / P-", "G+/P- carriers"])
def test_both_parsers_read_the_signed_unaffected_count_column(extractor, header):
    # The printed zero is a counted zero: it survives the phenotype guard.
    text = _signed_count_table(header)
    mapping, routed = _routed_counts_after_the_guard(text)
    markdown = extractor._parse_markdown_table_variants(text, "KCNH2")
    apply_phenotype_count_guard(markdown)

    assert mapping["unaffected"] == 3
    assert routed == [_counts(v) for v in markdown] == [(5, 3, 2), (4, 4, 0)]


def test_both_parsers_read_the_typeset_signed_header_and_keep_its_zero(extractor):
    text = _signed_count_table("G+/P−")
    mapping, routed = _routed_counts_after_the_guard(text)
    markdown = extractor._parse_markdown_table_variants(text, "KCNH2")
    apply_phenotype_count_guard(markdown)

    assert mapping["unaffected"] == 3
    assert routed == [_counts(v) for v in markdown] == [(5, 3, 2), (4, 4, 0)]


@pytest.mark.parametrize("header", ["G+/P+", "GP", "G-/P-"])
def test_other_signed_headers_are_not_unaffected_counts(extractor, header):
    text = _signed_count_table(header)
    mapping, routed = _routed_counts_after_the_guard(text)
    markdown = extractor._parse_markdown_table_variants(text, "KCNH2")

    assert "unaffected" not in mapping
    assert routed == [_counts(v) for v in markdown] == [(5, 3, None), (4, 4, None)]


# --- Readings that would otherwise state the opposite, or a life event ---------------


@pytest.mark.parametrize(
    "header",
    [
        "Age at onset of menopause",
        "Age at onset of smoking",
        "Age at diagnosis of pregnancy",
        "Age at diagnosis of cancer or cancer-free age",
        "Age at diagnosis of breast cancer / age without cancer",
        "Age at onset of disease or age at disease-free status",
    ],
)
def test_dated_headers_for_a_life_event_or_a_disease_free_age(header):
    assert not is_diagnosis_age_header(header)
    assert row_phenotype_status([(header, "62")]) is None


@pytest.mark.parametrize(
    ("cell", "status"),
    [
        ("Presymptomatic", None),
        ("Pre-symptomatic carrier", None),
        ("Deceased", None),
        ("Cancer-free", None),
        ("Disease-free, 62", None),
        ("Non-symptomatic", "unaffected"),
        ("Not non-symptomatic", None),
        ("Sudden death", "affected"),
    ],
)
def test_cells_that_name_no_condition_of_their_own(cell, status):
    assert row_phenotype_status([("Phenotype", cell)]) == status


def test_a_prenatal_diagnosis_column_is_a_test_not_the_phenotype():
    assert row_phenotype_status([("Prenatal diagnosis", "Yes")]) is None
    assert not is_phenotype_header("Preimplantation genetic diagnosis")
    assert is_phenotype_header("Prenatal presentation")
