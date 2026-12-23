"""Explicitly unaffected carriers survive the deterministic table path.

A row-level clinical table reads one carrier's status from its phenotype cell,
the same way in the Markdown parser and the routed-table parser; a printed
per-variant Unaffected column is copied, not folded into the carrier total or
the affected count, and its zero survives the phenotype guard; the SQLite
status normaliser keeps unambiguous negative labels; and the vertical PDF-table
parser refuses cDNA labels the row cannot support. All offline and gold-free.
"""

from __future__ import annotations

import sqlite3

import pytest

from harvesting.migrate_to_sqlite import (
    create_database_schema,
    insert_variant_data,
    normalize_affected_status,
)
from pipeline.extraction import ExpertExtractor
from pipeline.phenotype_cells import (
    is_diagnosis_age_header,
    is_non_phenotype_subject_header,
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
    # Function scope: the extractor reads Settings, which the autouse
    # ``isolated_settings`` fixture provides per test.
    return ExpertExtractor(models=["gpt-4"])


def _counts(variant: dict) -> tuple:
    pdata = variant["penetrance_data"]
    return (
        pdata.get("total_carriers_observed"),
        pdata.get("affected_count"),
        pdata.get("unaffected_count"),
    )


# --- Row-level clinical tables: one carrier per row ---------------------------

ROSTER = """
Table 1. Clinical findings in KCNH2 mutation carriers

| Proband | Mutation | Phenotype |
|---|---|---|
| 1 | p.Ala561Val | Negative |
| 2 | p.Gly628Ser | not affected |
| 3 | p.Arg176Trp | phenotype-negative |
| 4 | p.Asn588Lys | none |
| 5 | p.Thr613Met | Syncope |
| 6 | p.Leu552Ser | VUS |
| 7 | p.Ala614Val | NA |
| 8 | p.Gly601Ser | n.d. |
| 9 | p.Arg534Cys | - |
| 10 | p.Lys897Thr | unknown |
| 11 | p.Arg1047Leu | ? |
"""


def test_explicit_negative_phenotype_cells_count_the_carrier_as_unaffected(
    extractor,
):
    rows = {
        v["protein_notation"]: _counts(v)
        for v in extractor._parse_markdown_table_variants(ROSTER, "KCNH2")
    }

    # An explicit negative statement about the phenotype: unaffected.
    for protein in ("p.Ala561Val", "p.Gly628Ser", "p.Arg176Trp", "p.Asn588Lys"):
        assert rows[protein] == (1, 0, 1), protein
    # A disease description stays affected, exactly as before.
    assert rows["p.Thr613Met"] == (1, 1, None)
    # Classifications and missing-data placeholders phenotype nobody; the row
    # still counts its one carrier.
    for protein in (
        "p.Leu552Ser",
        "p.Ala614Val",
        "p.Gly601Ser",
        "p.Arg534Cys",
        "p.Lys897Thr",
        "p.Arg1047Leu",
    ):
        assert rows[protein] == (1, None, None), protein


def test_negative_words_are_bound_to_a_phenotype_column(extractor):
    text = """
Table 2. KCNH2 carriers and family screening

| Proband | Mutation | Molecular diagnosis | Family screening supportive of diagnosis | Phenotype |
|---|---|---|---|---|
| 1 | p.Ala561Val | Negative | No | Syncope |
| 2 | p.Gly628Ser | Negative | No | None |
| 3 | p.Arg176Trp | Positive | Yes | - |
"""
    rows = {
        v["protein_notation"]: _counts(v)
        for v in extractor._parse_markdown_table_variants(text, "KCNH2")
    }

    # "Negative" under a genetic-test column and "No" or "Yes" under a
    # family-screening column say nothing about this carrier's phenotype.
    assert rows["p.Ala561Val"] == (1, 1, None)
    assert rows["p.Gly628Ser"] == (1, 0, 1)
    assert rows["p.Arg176Trp"] == (1, None, None)


def test_a_bare_no_under_a_symptoms_column_does_not_settle_the_phenotype(extractor):
    text = """
Table 3. KCNH2 genotype-positive patients

| Proband | Mutation | Symptoms | Clinical features |
|---|---|---|---|
| 1 | p.Ala561Val | No | Neg |
| 2 | p.Gly628Ser | Syncope | Syncope |
| 3 | p.Arg176Trp | Asymptomatic | - |
"""
    rows = {
        v["protein_notation"]: _counts(v)
        for v in extractor._parse_markdown_table_variants(text, "KCNH2")
    }

    # A symptom-free patient may still carry the diagnosis (a prolonged QTc), so
    # a bare negative there is neither affected nor unaffected.
    assert rows["p.Ala561Val"] == (1, None, None)
    assert rows["p.Gly628Ser"] == (1, 1, None)
    # The explicit status word keeps the reading both parsers have always given.
    assert rows["p.Arg176Trp"] == (1, 0, 1)


def test_a_relatives_phenotype_column_does_not_phenotype_the_proband(extractor):
    text = """
Table 1. RYR2 probands and the phenotype of their parents

| Proband | Mutation | Clinical phenotype of parents | Symptoms |
|---|---|---|---|
| 1 | p.Arg420Trp | none | Syncope |
| 2 | p.Arg2474Ser | affected | - |
"""
    rows = {
        v["protein_notation"]: _counts(v)
        for v in extractor._parse_markdown_table_variants(text, "RYR2")
    }

    assert rows["p.Arg420Trp"] == (1, 1, None)
    assert rows["p.Arg2474Ser"] == (1, None, None)


@pytest.mark.parametrize(
    ("header", "cell", "status"),
    [
        # A bare answer under a header naming the phenotype or the diagnosis.
        ("Phenotype", "Negative", "unaffected"),
        ("Phenotype b", "none", "unaffected"),
        ("Clinical diagnosis", "None", "unaffected"),
        ("Clinical status according to the 2010 TFDC", "Negative", "unaffected"),
        # A bare answer under a symptom, feature or presentation header says
        # only that the carrier had no symptoms; under anything else, nothing.
        ("Symptoms", "No", None),
        ("Clinical features", "None", None),
        ("Clinical features", "Neg", None),
        ("Clinical presentation", "Negative", None),
        ("Clinical evaluation", "No", None),
        ("Symptoms", "Asymptomatic", "unaffected"),
        ("Phenotype", "asymptomatic LQT2 carrier", "unaffected"),
        ("Phenotype", "Clinically unaffected", "unaffected"),
        ("Phenotype", "G+/P-", "unaffected"),
        ("Diagnosis", "Living control", "unaffected"),
        ("Clinical phenotype", "Control (rare)", "unaffected"),
        # An assessed normal finding is not a status term.
        ("Phenotype", "Normal QTc", None),
        ("Phenotype", "QTc 480 ms", "affected"),
        ("Phenotype", "No syncope", None),
        ("Phenotype", "nan", None),
        ("Phenotype", "carrier", None),
        # A denied finding keeps the cell from naming the carrier affected.
        ("Phenotype", "Syncope, no SCD", None),
        # A diagnosis beside a symptom-free note, and relatives described in
        # one cell, contradict each other: abstain.
        ("Phenotype", "LQTS, asymptomatic", None),
        ("Phenotype", "Breast/ovary or healthy", None),
        (
            "Clinical characteristics",
            "I:2, sudden death. II:1, proband, QTc 680 ms; no symptom",
            None,
        ),
        # A dated diagnosis of a named condition; a blank or NA there is no
        # information either way.
        ("Phenotype", "Polymorphism", None),
        ("Phenotype", "common polymorphism", None),
        ("Age at diagnosis of LQTS (years)", "1 day", "affected"),
        ("Age at diagnosis of LQTS (years)", "13", "affected"),
        ("Age of diagnosis of breast cancer", "39", "affected"),
        ("Age at diagnosis of LQTS (years)", "NA", None),
        ("Age at diagnosis of LQTS (years)", "-", None),
        ("Age at diagnosis (years)", "36", None),
        ("Age at genetic diagnosis", "12", None),
    ],
)
def test_row_phenotype_status(header, cell, status):
    assert row_phenotype_status([(header, cell)]) == status


def test_dated_diagnosis_and_a_symptom_free_note_contradict():
    cells = [("Age at diagnosis of LQTS", "12"), ("Symptoms", "Asymptomatic")]
    assert row_phenotype_status(cells) is None
    # An unknown in another column does not undo a dated diagnosis.
    cells = [("Age at diagnosis of LQTS", "12"), ("Phenotype", "unknown")]
    assert row_phenotype_status(cells) == "affected"


@pytest.mark.parametrize(
    ("header", "cell", "status"),
    [
        # "No disease", "no symptoms", "no clinical phenotype" state a status only
        # as the whole clause; with a following word they describe a course or
        # an outcome, which a treated patient has too.
        ("Clinical course", "No disease progression", None),
        ("Clinical course", "No disease recurrence after mastectomy", None),
        ("Clinical course", "No disease relapse", None),
        ("Clinical course", "No disease-related events", None),
        ("Phenotype", "No disease", "unaffected"),
        ("Phenotype", "No clinical phenotype", "unaffected"),
        # A measurement beside a symptom-free note contradicts it, as a named
        # condition does: the reader cannot tell a normal QTc from a long one.
        ("Clinical features", "QTc 450 ms, no symptoms", None),
        # A parenthetical negative beside a named condition contradicts it; a
        # parenthetical never adds a condition of its own.
        ("Phenotype", "LQTS (asymptomatic)", None),
        ("Phenotype", "LQTS (mother unaffected)", None),
        ("Phenotype", "Carrier (asymptomatic)", "unaffected"),
        ("Phenotype", "Asymptomatic (QTc 440 ms)", None),
        # A relative's negative aside says nothing about this carrier.
        ("Phenotype", "- (mother unaffected)", None),
        # A Y/N answer reads like the word it abbreviates.
        ("Symptoms (Y/N)", "N", None),
        ("Symptoms (Y/N)", "Y", "affected"),
        ("Affection status", "N", "unaffected"),
        # A sex or an age inside a combined column is not a phenotype finding.
        (
            "Gender, tumor type and age at diagnosis",
            "Female; OvCa (47); TN BrCa (50)",
            "affected",
        ),
        ("Gender, tumor type and age at diagnosis", "F, 52 years", None),
        ("Phenotype", "Age 35", None),
        ("Phenotype", "5 years 3 months", None),
        # A variant classification is not the carrier's phenotype, whatever the
        # caller passes.
        ("Clinical classification", "Class 5", None),
        ("Clinical classification", "Deleterious", None),
        ("Clinically relevant (BIC database)", "Yes", None),
    ],
)
def test_course_aside_answer_and_classification_cells(header, cell, status):
    assert row_phenotype_status([(header, cell)]) == status


@pytest.mark.parametrize("cell", ["QTc 460 ms (normal)", "Syncope (healthy since)"])
def test_a_normal_or_healthy_aside_is_not_a_negative_statement(cell):
    assert row_phenotype_status([("Phenotype", cell)]) != "unaffected"


@pytest.mark.parametrize(
    ("cell", "status"),
    [
        # Only an age dates the diagnosis: a number with an optional unit,
        # comparator or range, a list of such ages, or a neonatal word.
        ("41, 52", "affected"),
        ("45-50", "affected"),
        ("<1", "affected"),
        ("3 months", "affected"),
        ("5 years 3 months", "affected"),
        ("birth", "affected"),
        ("47 (years)", "affected"),
        # Any other text beside the age is no information, a negative included.
        ("No cancer, age 70", None),
        ("Not diagnosed at 45", None),
        ("cancer-free at 55", None),
        ("Censored at 55", None),
        ("Alive, 62", None),
        ("Healthy, 62", None),
        ("60 (healthy)", None),
        ("NA, 62", None),
        ("Not applicable, 40", None),
        ("45 ± 3", None),
        ("0", None),
        # An explicit negative standing alone denies this carrier's diagnosis.
        ("Unaffected", "unaffected"),
        ("Not affected", "unaffected"),
    ],
)
def test_only_an_age_under_a_dated_header_dates_the_diagnosis(cell, status):
    assert row_phenotype_status([("Age at diagnosis of breast cancer", cell)]) == (
        status
    )


@pytest.mark.parametrize(
    "header",
    [
        # Qualifiers, not conditions.
        "Age at first diagnosis",
        "Age at 1st diagnosis",
        "Age at initial diagnosis",
        "Age at clinical diagnosis",
        "Age at the onset",
        "Age at the onset (Mean, SD)",
        # A genetic, predictive or presymptomatic diagnosis, or a device.
        "Age at predictive diagnosis",
        "Age at presymptomatic diagnosis",
        "Age at pre-symptomatic diagnosis",
        "Age at cascade diagnosis",
        "Age at DNA diagnosis",
        "Age at diagnosis of carrier status",
        "Age at ICD onset",
        # Someone else, or an age that is not a diagnosis at all.
        "Age of onset of FM with cancer(s), years",
        "Age at diagnosis of proband",
        "Age at diagnosis of index case",
        "Age at onset of disease in kindred",
        "Age at diagnosis of breast cancer (mother)",
        "Age at diagnosis of LQTS or at last follow-up",
        "Age at onset of symptoms or last follow-up",
    ],
)
def test_headers_that_do_not_date_this_carriers_named_diagnosis(header):
    assert not is_diagnosis_age_header(header)
    assert row_phenotype_status([(header, "25")]) is None


@pytest.mark.parametrize(
    "header",
    [
        "Age at diagnosis of LQTS (years)",
        "Age of diagnosis of breast cancer",
        "Age at onset of AF (years)",
        "Age at onset of diabetes",
        "Age at first diagnosis of breast cancer",
        "Age at the Onset of Epileptic Seizures",
        "Age at diagnosis of ovarian cancer or primary peritoneal cancer (years)",
        "Age at symptom onset",
        "Age at breast cancer diagnosis",
    ],
)
def test_headers_that_date_this_carriers_named_diagnosis(header):
    assert is_diagnosis_age_header(header)
    assert row_phenotype_status([(header, "25")]) == "affected"


@pytest.mark.parametrize(
    ("header", "other_subject"),
    [
        # Variant classifications, wherever the source annotation is written.
        ("Clinically relevant (BIC database)", True),
        ("Clinical class (ACMG)", True),
        ("Clinical classification", True),
        ("Current Clinical Designation", True),
        ("Clinical classification according to family history", True),
        # Testing criteria are not the carrier's phenotype; how the carrier's
        # own status was judged does not change the subject.
        ("Clinical criteria", True),
        ("Diagnosis according to the 2010 Task Force criteria", False),
        # A header whose whole subject is an age, a date or the sex.
        ("Age at diagnosis (years)", True),
        ("Age/sex", True),
        ("Sex", True),
        ("Age, years", True),
        ("Year of birth", True),
        # An age or sex beside the phenotype keeps the column.
        ("Gender, tumor type and age at diagnosis", False),
        ("Age/Sex/Phenotype", False),
        ("Clinical phenotype", False),
        ("Age at diagnosis of LQTS (years)", False),
    ],
)
def test_non_phenotype_subject_headers(header, other_subject):
    assert is_non_phenotype_subject_header(header) is other_subject


# --- Routed tables: the same reading in parse_routed_table ---------------------


def _routed(text: str, gene: str) -> tuple[dict, dict]:
    """Route one table with the deterministic header mapping and parse it."""
    (table,) = enumerate_markdown_tables(text)
    mapping = _infer_column_mapping_from_headers(table, target_gene=gene)
    assert mapping is not None
    variants = parse_routed_table(table, mapping, gene)
    return mapping, {v["protein_notation"] or v["cdna_notation"]: v for v in variants}


def test_routed_parents_column_does_not_phenotype_the_proband():
    # RYR2 PMID 33606749, Table 1: the converter kept the group row as the
    # header, so "Phenotype of Parents" (the father's cell) is the only column
    # the header mapping can name as the phenotype.
    text = """Table 1. Clinical and genetic summaries of RYR2 probands.

|  |  | Age |  |  | RYR2 mutation |  |  |  |  | Phenotype of Parents |  |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Patient Number | Sex | Genetic Analysis | Onset | Most severe symptom | Nucleotide | Amino Acids | Location | Genotyped Family Members | Inheritance | Father | Mother |
| 3 | F | 9 | 9 | Syncope | 506g>t | R169L | NT | Trio | de novo | none | none |
| 12 | F | 11 | 9 | Syncope | 5170g>a | E1724K | NT | P-M | Maternal | none | syncope |
"""
    mapping, rows = _routed(text, "RYR2")

    assert mapping["phenotype"] == 10
    for protein in ("R169L", "E1724K"):
        assert _counts(rows[protein]) == (1, None, None), protein
        assert rows[protein]["patients"]["phenotype"] is None


@pytest.mark.parametrize(
    ("header", "negative_cell", "positive_cell"),
    [
        # KCNH2 PMID 28438721: an LQTS proband with "Neg" clinical features and
        # a QTc of 480 ms, which that paper defines as prolonged.
        ("Clinical features", "Neg", "Syncope"),
        # KCNH2 PMID 34860437: a cohort of diagnosed LQTS patients graded by
        # their most severe event, "No" meaning none.
        ("Symptoms", "No", "LQTSr"),
    ],
)
def test_routed_bare_negative_under_a_symptom_column_is_neither_status(
    header, negative_cell, positive_cell
):
    text = f"""Table 1. Clinical and genetic findings of the LQTS patients

| Patient | Age | {header} | QTc (ms) | Gene | cDNA |
|---|---|---|---|---|---|
| P5 | 35 y | {negative_cell} | 480 | KCNH2 | c.1778T>G |
| P4 | 19 y | {positive_cell} | 513 | KCNH2 | c.1933A>G |
"""
    mapping, rows = _routed(text, "KCNH2")

    assert mapping["phenotype"] == 2
    assert _counts(rows["c.1778T>G"]) == (1, None, None)
    assert _counts(rows["c.1933A>G"]) == (1, 1, None)


@pytest.mark.parametrize(
    ("header", "cells"),
    [
        # RYR2 PMID 38551768: a pandas NaN written into the phenotype column.
        ("Phenotype", ("nan", "nan")),
        # BRCA2 PMIDs 22655046 and 22682623: the variant's classification.
        ("Clinical significance", ("Deleterious", "VUS")),
        # KCNH2 PMID 29672598: the family's screening, not this carrier.
        ("Family screening supportive of diagnosis", ("Yes", "No")),
    ],
)
def test_routed_non_phenotype_cells_leave_the_carrier_unphenotyped(header, cells):
    text = f"""Table 1. Variants in the probands

| Patient | Gene | cDNA | {header} |
|---|---|---|---|
| P1 | KCNH2 | c.1682C>T | {cells[0]} |
| P2 | KCNH2 | c.2903C>T | {cells[1]} |
"""
    mapping, rows = _routed(text, "KCNH2")

    assert mapping["phenotype"] == 3
    for cdna in ("c.1682C>T", "c.2903C>T"):
        assert _counts(rows[cdna]) == (1, None, None), cdna
    # A classification or a screening result is not stored as the phenotype.
    if header != "Phenotype":
        assert all(v["patients"]["phenotype"] is None for v in rows.values())


def test_routed_table_reads_the_phenotype_column_behind_a_bare_age_column():
    # The header mapping names the first column carrying a phenotype keyword,
    # here an age; the carrier's phenotype is read from the "Phenotype" column.
    text = """Table 2. KCNH2 mutation carriers

| Patient | Gene | cDNA | Age at diagnosis (years) | Phenotype |
|---|---|---|---|---|
| P1 | KCNH2 | c.1682C>T | 12 | Syncope |
| P2 | KCNH2 | c.2903C>T | NA | Unaffected |
"""
    mapping, rows = _routed(text, "KCNH2")

    assert mapping["phenotype"] == 3
    assert _counts(rows["c.1682C>T"]) == (1, 1, None)
    assert _counts(rows["c.2903C>T"]) == (1, 0, 1)
    assert rows["c.1682C>T"]["patients"]["phenotype"] == "Syncope"


def test_routed_dated_diagnosis_column_counts_the_carrier_as_affected():
    # BRCA2 PMID 18627636, Table 5: each row is a breast cancer patient and the
    # column dates her own diagnosis. NA there is no information either way.
    text = """Table 5. Family characteristics and pathological characteristics of breast cancers of individuals with deleterious BRCA1 and BRCA2 mutations

|  | Nucleotide change | AA change | Age of diagnosis of breast cancer | No. of breast/ovarian cancers in family | ER |
|---|---|---|---|---|---|
| BRCA2 | 6943 G>T | E2239X | 47 | 2 | NA |
|  | 9097 C>T | Q2957X | NA | 7 | NA |
"""
    mapping, rows = _routed(text, "BRCA2")

    assert mapping["phenotype"] == 3
    assert _counts(rows["E2239X"]) == (1, 1, None)
    assert _counts(rows["Q2957X"]) == (1, None, None)


def test_routed_dated_column_reads_an_age_and_nothing_else():
    text = """Table 5. Characteristics of BRCA2 mutation carriers

| Individual | Nucleotide change | AA change | Age at diagnosis of breast cancer |
|---|---|---|---|
| III:1 | 6943 G>T | E2239X | 47 |
| III:2 | 9097 C>T | Q2957X | Alive, 62 |
| III:3 | 5946 delT | S1982fs | No cancer, age 70 |
"""
    _, rows = _routed(text, "BRCA2")

    assert _counts(rows["E2239X"]) == (1, 1, None)
    assert _counts(rows["Q2957X"]) == (1, None, None)
    assert _counts(rows["S1982fs"]) == (1, None, None)


@pytest.mark.parametrize(
    "header", ["Age at predictive diagnosis", "Age at cascade diagnosis"]
)
def test_routed_predictive_diagnosis_age_does_not_phenotype_the_carrier(header):
    text = f"""Table 2. KCNH2 mutation carriers identified by cascade screening

| Patient | Gene | cDNA | {header} |
|---|---|---|---|
| II:3 | KCNH2 | c.1682C>T | 25 |
| II:4 | KCNH2 | c.2903C>T | 31 |
"""
    _, rows = _routed(text, "KCNH2")

    for cdna in ("c.1682C>T", "c.2903C>T"):
        assert _counts(rows[cdna]) == (1, None, None), cdna


def test_routed_classification_column_is_never_the_fallback_phenotype():
    # BRCA1 PMID 24884479, Supplementary Table S1: the mapped "Age of diagnosis"
    # names no condition, and the BIC "Yes" is the variant's classification.
    text = """Supplementary Table S1. Complete molecular information of 120 patients

| ID | Tumor type | Age of diagnosis | Syndrome | Inclusion criteria | Source | Gene | Alteration (BIC database) | Consequence | Exon | Clinically relevant (BIC database) | Clinically relevant (LOVD-IARC) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SM-01 | Breast cancer | 39 | HBOC | 2 | Germline | BRCA1 | c.5203delTT | p.Phe1695Cysfs*3 | 18 | Yes | - |
"""
    mapping, rows = _routed(text, "BRCA1")

    assert mapping["phenotype"] == 2
    (variant,) = rows.values()
    assert _counts(variant) == (1, None, None)
    assert variant["patients"]["phenotype"] is None


def test_routed_fallback_needs_a_header_naming_the_phenotype():
    # A skipped age column falls back to a column naming the presentation
    # (KCNH2 PMID 19996378), never to one that only says "clinical".
    text = """Table 1. Clinical findings of the KCNH2 patients

| Patient | Age at Diagnosis/Sex | Clinical course | Clinical Presentation | Gene | cDNA |
|---|---|---|---|---|---|
| P1 | 35/M | Stable | VT/TdP, AVB | KCNH2 | c.1682C>T |
"""
    mapping, rows = _routed(text, "KCNH2")

    assert mapping["phenotype"] == 1
    assert _counts(rows["c.1682C>T"]) == (1, 1, None)
    assert rows["c.1682C>T"]["patients"]["phenotype"] == "VT/TdP, AVB"

    without_presentation = text.replace(" Clinical Presentation |", " Notes |")
    _, rows = _routed(without_presentation, "KCNH2")
    assert _counts(rows["c.1682C>T"]) == (1, None, None)
    assert rows["c.1682C>T"]["patients"]["phenotype"] is None


def test_routed_course_and_aside_cells_leave_the_carrier_unphenotyped():
    text = """Table 2. Clinical course of BRCA2 mutation carriers

| Patient | Nucleotide change | AA change | Clinical course |
|---|---|---|---|
| P1 | 6943 G>T | E2239X | Breast cancer (asymptomatic) |
| P2 | 9097 C>T | Q2957X | No disease progression |
| P3 | 5946 delT | S1982fs | No disease recurrence after mastectomy |
"""
    _, rows = _routed(text, "BRCA2")

    for protein in ("E2239X", "Q2957X", "S1982fs"):
        assert _counts(rows[protein]) == (1, None, None), protein


def test_routed_combined_sex_tumour_and_age_column_phenotypes_the_carrier():
    # BRCA1 PMID 27425403, Table 2: the column lists the carrier's own cancers.
    text = """Table 2. BRCA1 mutations identified in Brazilian patients

| Gene | Mutation (BIC) | Mutation (HGVS) | Gender, tumor type and age at diagnosis | Family history |
| --- | --- | --- | --- | --- |
| BRCA1 | 3450del4 | c.3331_3334delCAAG (p.Gln1111Asnfs) | Female; OvCa (47); TN BrCa (50) | Maternal: BrCa (53) |
| BRCA1 | 5382insC | c.5266dupC (p.Gln1756Profs) | Male; BrCa (64) | BrCa 34 |
"""
    _, rows = _routed(text, "BRCA1")

    assert [_counts(v) for v in rows.values()] == [(1, 1, None), (1, 1, None)]


def test_routed_yes_no_symptom_column():
    text = """Table 1. Clinical findings in KCNH2 carriers

| Patient | Gene | cDNA | Symptoms (Y/N) |
|---|---|---|---|
| P1 | KCNH2 | c.1682C>T | N |
| P2 | KCNH2 | c.2903C>T | Y |
"""
    _, rows = _routed(text, "KCNH2")

    assert _counts(rows["c.1682C>T"]) == (1, None, None)
    assert _counts(rows["c.2903C>T"]) == (1, 1, None)


def test_markdown_dated_course_aside_and_answer_cells(extractor):
    text = """
Table 3. KCNH2 carriers

| Proband | Mutation | Age at first diagnosis | Age at predictive diagnosis | Phenotype | Symptoms (Y/N) |
|---|---|---|---|---|---|
| 1 | p.Ala561Val | 12 | - | - | - |
| 2 | p.Gly628Ser | - | 25 | - | - |
| 3 | p.Arg176Trp | - | - | LQTS (mother unaffected) | - |
| 4 | p.Asn588Lys | - | - | No disease progression | - |
| 5 | p.Thr613Met | - | - | - | N |
| 6 | p.Leu552Ser | - | - | - | Y |
"""
    rows = {
        v["protein_notation"]: _counts(v)
        for v in extractor._parse_markdown_table_variants(text, "KCNH2")
    }

    for protein in ("p.Ala561Val", "p.Gly628Ser", "p.Arg176Trp", "p.Asn588Lys"):
        assert rows[protein] == (1, None, None), protein
    assert rows["p.Thr613Met"] == (1, None, None)
    assert rows["p.Leu552Ser"] == (1, 1, None)


def test_markdown_dated_column_reads_an_age_and_nothing_else(extractor):
    text = """
Table 5. Characteristics of BRCA2 mutation carriers

| Individual | Mutation | Age at diagnosis of breast cancer |
|---|---|---|
| III:1 | p.Glu2239Ter | 47 |
| III:2 | p.Gln2957Ter | No cancer, age 70 |
| III:3 | p.Ser1982fs | NA, 62 |
"""
    rows = {
        v["protein_notation"]: _counts(v)
        for v in extractor._parse_markdown_table_variants(text, "BRCA2")
    }

    assert rows["p.Glu2239Ter"] == (1, 1, None)
    assert rows["p.Gln2957Ter"] == (1, None, None)
    assert rows["p.Ser1982fs"] == (1, None, None)


# --- Printed per-variant Unaffected columns ------------------------------------


def _unaffected_table(unaffected_header: str, affected_header: str = "Affected"):
    return f"""
Table 2. KCNH2 variants identified in the study families

| Variant | Carriers | {affected_header} | {unaffected_header} |
|---|---|---|---|
| p.Ala561Val | 5 | 3 | 2 |
| p.Arg176Trp | 3 | 0 | 3 |
"""


@pytest.mark.parametrize(
    "unaffected_header",
    [
        "Unaffected",
        "Unaffected carriers",
        "Not affected",
        "Non-affected",
        "Healthy carriers",
        "Phenotype-negative",
        "G+/P-",
    ],
)
def test_printed_unaffected_column_is_copied_into_unaffected_count(
    extractor, unaffected_header
):
    variants = extractor._parse_markdown_table_variants(
        _unaffected_table(unaffected_header), "KCNH2"
    )

    by_protein = {v["protein_notation"]: v for v in variants}
    assert _counts(by_protein["p.Ala561Val"]) == (5, 3, 2)
    assert _counts(by_protein["p.Arg176Trp"]) == (3, 0, 3)
    provenance = by_protein["p.Ala561Val"]["count_provenance"]
    assert provenance["carriers_column_label"] == "Carriers"
    assert provenance["affected_column_label"] == "Affected"
    assert provenance["unaffected_column_label"] == unaffected_header
    assert provenance["unaffected_count_type"] == "per_variant_carrier"


@pytest.mark.parametrize(
    "unaffected_header",
    [
        "Not affected",
        "Non-affected",
        "Non affected",
        "Phenotype-negative",
        "Non-penetrant",
    ],
)
def test_printed_unaffected_zero_survives_the_phenotype_guard(
    extractor, unaffected_header
):
    # A printed 0 under an explicit unaffected header is a counted zero, not a
    # carrier total copied onto affected; both table parsers keep it.
    text = _unaffected_table(unaffected_header).replace(
        "| p.Arg176Trp | 3 | 0 | 3 |", "| p.Arg176Trp | 4 | 4 | 0 |"
    )
    (table,) = enumerate_markdown_tables(text)
    mapping = _infer_column_mapping_from_headers(table, target_gene="KCNH2")
    routed = parse_routed_table(table, mapping, "KCNH2")
    markdown = extractor._parse_markdown_table_variants(text, "KCNH2")

    for variants in (routed, markdown):
        apply_phenotype_count_guard(variants)
        by_protein = {v["protein_notation"]: v for v in variants}
        assert _counts(by_protein["p.Ala561Val"]) == (5, 3, 2)
        assert _counts(by_protein["p.Arg176Trp"]) == (4, 4, 0)


def test_affected_carriers_column_is_not_added_to_the_carrier_total(extractor):
    variants = extractor._parse_markdown_table_variants(
        _unaffected_table("Unaffected carriers", "Affected carriers"), "KCNH2"
    )

    assert [_counts(v) for v in variants] == [(5, 3, 2), (3, 0, 3)]


def test_a_people_count_named_for_affected_families_stays_the_carrier_count(
    extractor,
):
    # BRCA1 16455195 Table 1: the affected-families column is the table's people
    # count; the other count columns are a blank one and the BIC entry count.
    table = """
Table 1. BRCA1 germline mutations

| Exon/Intron | Sequence variant | BIC traditional nomenclature | Effect on amino acids | Affected families/patients (number) | Other reports in Korean patients (number) | BIC entries |
| --- | --- | --- | --- | --- | --- | --- |
| BRCA1 |  |  |  |  |  |  |
| 11 | c.1961delA | 2080delA | p.K654SfsX47 | E (1) |  | 25 |
| 11 | c.2048delA | 2167delA | p.K683SfsX7 | F 4 (1) |  | 10 |
"""
    variants = extractor._parse_markdown_table_variants(table, "BRCA1")

    carriers = {v["protein_notation"]: _counts(v)[0] for v in variants}
    assert carriers == {"p.K654SfsX47": 1, "p.K683SfsX7": 1}


def test_copied_unaffected_count_reaches_sqlite_with_quote_and_locator(
    extractor, tmp_path
):
    (variant, _) = extractor._parse_markdown_table_variants(
        _unaffected_table("Not affected"), "KCNH2"
    )
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        cursor = conn.cursor()
        cursor.execute("INSERT INTO papers (pmid) VALUES ('1')")
        insert_variant_data(cursor, "1", variant)
        conn.commit()
        row = conn.execute(
            "SELECT pd.total_carriers_observed, pd.affected_count, "
            "pd.unaffected_count, fp.source_column, fp.count_type, "
            "fp.source_table, fp.evidence_quote "
            "FROM penetrance_data pd JOIN fact_provenance fp "
            "ON fp.variant_id = pd.variant_id AND fp.pmid = pd.pmid "
            "AND fp.fact_type = 'unaffected_count'"
        ).fetchone()
    finally:
        conn.close()

    carriers, affected, unaffected, column, role, table, quote = row
    assert (carriers, affected, unaffected) == (5, 3, 2)
    assert (column, role) == ("Not affected", "per_variant_carrier")
    assert table.startswith("Table 2.")
    assert "Not affected" in quote and "| p.Ala561Val | 5 | 3 | 2 |" in quote


# --- SQLite status normalisation -----------------------------------------------


@pytest.mark.parametrize(
    "label",
    [
        "not affected",
        "Non-affected",
        "phenotype-negative",
        "Clinically unaffected",
        "unaffected carrier",
        "healthy carrier",
        "no phenotype",
        "Not_affected.",
    ],
)
def test_unambiguous_negative_status_labels_are_unaffected(label):
    assert normalize_affected_status(label) == "unaffected"


def test_status_mapping_does_not_widen_ambiguous_labels():
    # The pre-existing closed lists are unchanged.
    assert normalize_affected_status("patient") == "affected"
    assert normalize_affected_status("control") == "unaffected"
    assert normalize_affected_status("asymptomatic") == "unaffected"
    # Anything not on a list, however close, stays uncertain.
    for label in ("carrier", "asymptomatic carrier", "negative", "no", "mild"):
        assert normalize_affected_status(label) == "uncertain", label
    assert normalize_affected_status("  ") is None


# --- Vertical PDF tables: implausible cDNA labels ------------------------------

# KCNQ1 PMID 19841300, Supplemental Table 2, as the PDF converter stacked it:
# the Exon cell is fused onto each nucleotide change ("1 153 C>G" is exon 1,
# c.153C>G), so a parsed c.1153C>G sits beside Y51X at codon 51.
FUSED_EXON_VERTICAL = """SUPPLEMENTAL MATERIAL
Table 2. Compendium Summary of All Mutations
Gene
Exon
Nucleotide Change
Mutation
Mutation Type
Location
Number Ethnicity
Status
KCNQ1
1 153 C>G
Y51X
Nonsense
N-Terminal
1 W
Case
KCNQ1
1 328 G>A
V110I
Missense
N-Terminal
1 W
Rare control
KCNQ1
7 1003 T>C
F335L
Missense
S6
1 B
Rare control
"""


def test_vertical_parser_refuses_exon_fused_cdna_and_keeps_the_protein(extractor):
    variants = extractor._parse_vertical_gene_table_variants(
        FUSED_EXON_VERTICAL, "KCNQ1"
    )

    assert [(v["cdna_notation"], v["protein_notation"]) for v in variants] == [
        (None, "Y51X"),
        (None, "V110I"),
        (None, "F335L"),
    ]
    assert all(v["source_notation"] is None for v in variants)


def test_vertical_parser_keeps_plausible_coding_changes(extractor):
    text = """Table 3. KCNQ1 mutations identified in patients
Gene
Nucleotide
Amino acid
KCNQ1
569G>A
R190Q
KCNQ1
c.1032G>A
-
"""
    variants = extractor._parse_vertical_gene_table_variants(text, "KCNQ1")

    assert [(v["cdna_notation"], v["protein_notation"]) for v in variants] == [
        ("c.569G>A", "R190Q"),
        ("c.1032G>A", None),
    ]


def test_vertical_parser_keeps_cdna_when_a_cell_lists_several_alleles(extractor):
    """c.1588C>T is the second protein allele's change (Q530X), not R190W's.

    The nucleotide change survives beside the protein at its codon, and the
    other protein allele is listed without a coding change.
    """
    text = """Table 4. KCNQ1 variants in the probands
Gene
Nucleotide
Amino acid
KCNQ1
1588C>T
R190W, Q530X
KCNQ1
1588C>T
G314S
"""
    variants = extractor._parse_vertical_gene_table_variants(text, "KCNQ1")

    assert [(v["cdna_notation"], v["protein_notation"]) for v in variants] == [
        ("c.1588C>T", "Q530X"),
        (None, "R190W"),
        # A lone coding change at another codon than its lone protein is
        # still refused.
        (None, "G314S"),
    ]
