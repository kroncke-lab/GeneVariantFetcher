"""Regression fixtures for source-bound counts, not numeric identifiers."""

import pytest

from pipeline.table_router import (
    MarkdownTable,
    _infer_column_mapping_from_headers,
    parse_routed_table,
)


def table(headers, rows):
    return MarkdownTable(
        table_id="T1",
        caption="Table 1. KCNH2 variants",
        header_cells=headers,
        header_line="| " + " | ".join(headers) + " |",
        data_lines=["| " + " | ".join(r) + " |" for r in rows],
        char_start=0,
        char_end=100,
    )


def test_identifiers_are_not_people_or_affected_counts():
    for label, role in [("Family", "patient_count"), ("Case", "affected")]:
        t = table([label, "Protein"], [[str(n), "p.Arg176Trp"] for n in range(1, 5)])
        for mapping in ({"protein": 1, role: 0}, _infer_column_mapping_from_headers(t)):
            assert mapping is not None
            rows = parse_routed_table(t, mapping, "KCNH2")
            assert len(rows) == 1
            pen = rows[0]["penetrance_data"]
            assert pen["total_carriers_observed"] is None
            assert pen["affected_count"] is None


@pytest.mark.parametrize(
    "label",
    [
        "Family ID",
        "Case number",
        "Sample count",
        "Allele count",
        "Cohort size",
        "Number screened",
        "Number of samples",
    ],
)
def test_bad_count_does_not_replace_neighbor_value(label):
    t = table(
        [label, "Protein", "Carriers"],
        [["10", "p.Arg176Trp", "0"], ["20", "p.Ala561Val", "3"]],
    )
    rows = parse_routed_table(
        t, {"protein": 1, "affected": 0, "patient_count": 2}, "KCNH2"
    )
    assert [r["penetrance_data"]["total_carriers_observed"] for r in rows] == [0, 3]
    assert all(r["penetrance_data"]["affected_count"] is None for r in rows)
    fact = next(
        f for f in rows[0]["fact_provenance"] if f["fact_type"] == "patient_count"
    )
    assert (fact["source_column"], fact["source_column_index"], fact["source_row"]) == (
        "Carriers",
        3,
        "1",
    )


def test_valid_counts_win_even_when_ids_are_first():
    t = table(["Family", "Protein", "Number of carriers"], [["1", "p.Arg176Trp", "10"]])
    m = _infer_column_mapping_from_headers(t)
    assert m["patient_count"] == 2
    assert parse_routed_table(t, m, "KCNH2")[0]["patients"]["count"] == 10


@pytest.mark.parametrize(
    "quantities, expected",
    [
        ([("Children", "3"), ("All", "10"), ("Adults", "7")], 10),
        ([("All", "10"), ("Adults", "7")], 10),
        ([("Adults", "7"), ("Older adults", "3")], None),
        ([("All", "8"), ("Total", "10")], None),
    ],
)
def test_explicit_subgroups_are_not_added_to_overlapping_or_total_rows(
    quantities, expected
):
    t = table(
        ["Group", "Protein", "Carriers"], [[g, "p.Arg176Trp", n] for g, n in quantities]
    )
    rows = parse_routed_table(t, {"protein": 1, "patient_count": 2}, "KCNH2")
    assert len(rows) == 1
    assert rows[0]["patients"]["count"] == expected
    assert rows[0]["penetrance_data"]["total_carriers_observed"] == expected
    facts = [f for f in rows[0]["fact_provenance"] if f["fact_type"] == "patient_count"]
    assert [(f["source_group"], f["fact_value"]) for f in facts] == [
        (g, int(n)) for g, n in quantities
    ]


def test_rejecting_case_id_must_not_move_affected_to_disease_named_age():
    t = table(
        ["Case", "Age at CPVT diagnosis (years)", "Protein"],
        [["1", "17", "p.Arg176Trp"], ["2", "8", "p.Ala561Val"]],
    )
    for m in (_infer_column_mapping_from_headers(t), {"protein": 2, "affected": 1}):
        rows = parse_routed_table(t, m, "KCNH2")
        assert len(rows) == 2
        assert all(r["penetrance_data"]["affected_count"] is None for r in rows)


def test_case_count_names_people_and_keeps_zero_distinct_from_missing():
    t = table(
        ["Case", "Protein", "Case count"],
        [["1", "p.Arg176Trp", "0"], ["2", "p.Ala561Val", "—"]],
    )
    rows = parse_routed_table(t, _infer_column_mapping_from_headers(t), "KCNH2")
    assert [r["penetrance_data"]["affected_count"] for r in rows] == [0, None]
    fact = next(
        f for f in rows[0]["fact_provenance"] if f["fact_type"] == "affected_count"
    )
    assert (fact["source_column"], fact["source_cell"], fact["source_row"]) == (
        "Case count",
        "0",
        "1",
    )


def test_numbered_case_and_unrelated_manifestation_are_not_target_phenotype_claims():
    t = table(
        ["Case", "Protein", "Neuropsychiatric manifestation", "Age"],
        [
            ["1", "p.Arg176Trp", "Intellectual disability", "17"],
            ["2", "p.Ala561Val", "Seizures", "8"],
        ],
    )
    rows = parse_routed_table(t, _infer_column_mapping_from_headers(t), "KCNH2")
    assert len(rows) == 2
    assert all(r["penetrance_data"]["affected_count"] is None for r in rows)
    assert all(r["patients"]["count"] is None for r in rows)
