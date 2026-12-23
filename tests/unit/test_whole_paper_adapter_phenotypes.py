"""Regression cases for V3's source-bound, endpoint-specific primary groups."""

from __future__ import annotations

from copy import deepcopy

import pytest

from pipeline.whole_paper_adapter import adapt_whole_paper_result


TABLE_ROW = "| p.Arg376His | 6 | 6 |"
FIRST = "The first patient carried p.Arg376His. The first patient was BrS-negative. He had conduction disease at age 20."
SECOND = "The second patient, brother of the first patient, carried the same mutation. He was BrS-negative. Atrial flutter was provoked at age 22."
THIRD = (
    "Patient C carried p.His886Gln. Patient C was BrS-positive. He had a heart block."
)
PACKET = (
    "# Brugada syndrome study\n\n"
    "| Variant | BrS+ | BrS− |\n| --- | --- | --- |\n"
    + TABLE_ROW
    + "\n\n"
    + FIRST
    + "\n\n"
    + SECOND
    + "\n\n"
    + THIRD
)


def finding(phenotype, quote, *, timing=None, role="adjacent"):
    return dict(
        phenotype=phenotype, quote=quote, locator="Results", timing=timing, role=role
    )


def person(label, link, status, evidence, findings):
    return dict(
        person_label=label,
        linkage_quote=link,
        target_status=status,
        status_quote=evidence,
        locator="Results",
        findings=findings,
    )


def context():
    return dict(
        target_disease="Brugada syndrome",
        reported_partition=dict(
            positive=6, negative=6, quote=TABLE_ROW, locator="Table 2"
        ),
        people=[
            person(
                "first patient",
                "The first patient carried p.Arg376His.",
                "negative",
                "The first patient was BrS-negative.",
                [
                    finding(
                        "conduction disease",
                        "He had conduction disease at age 20.",
                        timing="at age 20",
                    )
                ],
            ),
            person(
                "second patient",
                "The second patient, brother of the first patient, carried the same mutation.",
                "negative",
                "He was BrS-negative.",
                [
                    finding(
                        "Atrial flutter",
                        "Atrial flutter was provoked at age 22.",
                        timing="at age 22",
                    )
                ],
            ),
        ],
    )


def adapt(
    tmp_path,
    ctx,
    *,
    count=6,
    affected=6,
    packet=PACKET,
    version="v3",
    target="Brugada syndrome",
):
    source = tmp_path / "paper.md"
    source.write_text(packet)
    row = {
        "variant": "p.Arg376His",
        "evidence_quote": TABLE_ROW,
        "source_location": "Table 2",
        "carriers": 12,
        "affected": affected,
        "unaffected": count,
        "uncertain": None,
        "count_evidence": {
            field: {
                "quote": "=",
                "locator": "=",
                "column": column,
                "count_type": "closed_variant_partition",
            }
            for field, column in (
                ("carriers", "Carriers"),
                ("affected", "BrS+"),
                ("unaffected", "BrS−"),
            )
        },
        "phenotype_context": ctx,
    }
    doc, audit = adapt_whole_paper_result(
        dict(
            gene="SCN5A",
            pmid="100",
            request_binding={"prompt_version": version, "target_disease": target},
            variants=[row],
        ),
        source_path=source,
    )
    return doc["variants"][0], audit


def test_reported_group_survives_partially_described_negative_carriers(tmp_path):
    row, audit = adapt(tmp_path, context(), count=4)
    context_out = row["phenotype_context"]
    assert context_out["reported_partition"]["negative"] == 6
    assert [
        (p["target_status"], p["primary_group"]) for p in context_out["people"]
    ] == [("negative", "other"), ("negative", "other")]
    assert (
        context_out["people"][1]["findings"][0]["quote"]
        == "Atrial flutter was provoked at age 22."
    )
    assert row["penetrance_data"]["unaffected_count"] is None
    assert row["unverified_primary_unaffected"] is True
    assert audit["nulled_counts"][-1]["rule"] == "unverified_primary_unaffected"


def test_adjacent_unknown_incidental_negative_and_positive_precedence(tmp_path):
    block = "Patient D carried p.Arg376His and was BrS-positive. Dizziness occurred."
    ctx = context()
    ctx["people"][0].update(target_status="unknown", status_quote="")
    ctx["people"][1]["findings"][0]["role"] = "other"
    ctx["people"].append(
        person(
            "Patient D",
            "Patient D carried p.Arg376His",
            "positive",
            "Patient D carried p.Arg376His and was BrS-positive.",
            [finding("Dizziness", "Dizziness occurred.")],
        )
    )
    row, _ = adapt(tmp_path, ctx, packet=PACKET + "\n\n" + block)
    assert [p["primary_group"] for p in row["phenotype_context"]["people"]] == [
        "other",
        "unaffected",
        "affected",
    ]


def test_rejects_swapped_brothers_findings_foreign_person_and_invented_timing(tmp_path):
    ctx = context()
    ctx["people"][0]["findings"].extend(deepcopy(ctx["people"][1]["findings"]))
    ctx["people"][1]["findings"][0]["timing"] = "at age 99"
    ctx["people"].append(
        person(
            "Patient C",
            "Patient C carried p.His886Gln.",
            "positive",
            "Patient C was BrS-positive.",
            [],
        )
    )
    row, audit = adapt(tmp_path, ctx)
    people = row["phenotype_context"]["people"]
    assert [p["person_label"] for p in people] == ["first patient", "second patient"]
    assert [f["phenotype"] for f in people[0]["findings"]] == ["conduction disease"]
    assert people[1]["findings"][0]["timing"] is None
    rules = audit["phenotype_context_reductions"][0]["rules"]
    assert "unverified_finding" in rules and "unverified_or_duplicate_person" in rules


def test_negated_phenotype_and_genotyped_relative_are_not_positive_findings(tmp_path):
    ctx = context()
    ctx["people"][0]["findings"] = [
        finding("conduction disease", "conduction disease"),
        finding("syncope", "His mother had syncope."),
    ]
    packet = PACKET.replace(
        "He had conduction disease at age 20.",
        "He had no conduction disease. His mother had syncope.",
    )
    row, _ = adapt(tmp_path, ctx, packet=packet)
    assert row["phenotype_context"]["people"][0]["findings"] == []
    assert row["phenotype_context"]["people"][0]["primary_group"] == "unknown"
    assert row["penetrance_data"]["unaffected_count"] is None


def test_unambiguous_partition_and_zero_have_signed_value_and_variant_binding(tmp_path):
    ctx = context()
    ctx["people"] = []
    table = PACKET.split("\n\n" + FIRST)[0]
    row, _ = adapt(tmp_path, ctx, packet=table)
    assert row["phenotype_context"]["reported_partition"]["negative"] == 6
    assert row["penetrance_data"]["unaffected_count"] == 6
    ctx["reported_partition"]["negative"] = 0
    row, _ = adapt(tmp_path, ctx, count=0)
    assert row["phenotype_context"]["reported_partition"] is None
    assert row["penetrance_data"]["unaffected_count"] is None


def test_partition_is_not_evidence_for_a_conflicting_affected_total(tmp_path):
    row, _ = adapt(tmp_path, context(), count=None, affected=8)
    assert row["phenotype_context"]["reported_partition"]["positive"] == 6
    assert row["penetrance_data"]["affected_count"] is None
    assert row["unverified_primary_affected"] is True


def test_duplicate_person_label_in_other_cohort_does_not_lend_evidence(tmp_path):
    ctx = context()
    ctx["people"][0]["findings"].append(
        finding("heart block", "The first patient had heart block.")
    )
    unrelated = (
        "The first patient carried p.Thr12Ala. The first patient had heart block."
    )
    row, _ = adapt(
        tmp_path, ctx, packet=PACKET + "\n\n### Other cohort\n\n" + unrelated
    )
    assert [
        f["phenotype"] for f in row["phenotype_context"]["people"][0]["findings"]
    ] == ["conduction disease"]


def test_exact_negation_and_uncertainty_are_kept_without_becoming_adjacent_cases(
    tmp_path,
):
    ctx = context()
    ctx["people"][0]["findings"] = [
        finding("no conduction disease", "He had no conduction disease."),
        finding("a borderline interval", "He had a borderline interval."),
    ]
    packet = PACKET.replace(
        "He had conduction disease at age 20.",
        "He had no conduction disease. He had a borderline interval.",
    )
    row, _ = adapt(tmp_path, ctx, packet=packet)
    first = row["phenotype_context"]["people"][0]
    assert first["primary_group"] == "unaffected"
    assert [f["assertion"] for f in first["findings"]] == ["negated", "uncertain"]


def test_typed_panels_do_not_cross_people_and_disease_status_does_not_cross_tests(
    tmp_path,
):
    ctx = context()
    ctx["people"][0]["target_status"] = "negative"
    ctx["people"][0]["status_quote"] = (
        "Metabolic testing was negative; Brugada syndrome was under investigation."
    )
    ctx["people"][0]["findings"] = [
        finding(
            "severe conduction disease", "Panel (b) shows severe conduction disease."
        )
    ]
    packet = PACKET.replace(
        "He had conduction disease at age 20.",
        "ECG (Figure 4, panel a) was obtained. Metabolic testing was negative; Brugada syndrome was under investigation.",
    )
    packet += "\n\n*Figure: ECG. Panel (a) shows a normal tracing. Panel (b) shows severe conduction disease.*"
    row, _ = adapt(tmp_path, ctx, packet=packet)
    first = row["phenotype_context"]["people"][0]
    assert first["target_status"] == "unknown"
    assert not first["findings"]


@pytest.mark.parametrize(
    "context_change", ["null", "wrong_target", "lost_linkage", "no_evidence"]
)
def test_unverified_context_cannot_release_primary_count(tmp_path, context_change):
    ctx = context()
    if context_change == "null":
        ctx = None
    elif context_change == "wrong_target":
        ctx["target_disease"] = "LQTS"
    elif context_change == "lost_linkage":
        ctx["people"][0]["linkage_quote"] = "Patient C carried p.His886Gln."
    else:
        ctx["reported_partition"]["quote"] = "This quote is absent"
    row, _ = adapt(tmp_path, ctx, count=4)
    assert row["penetrance_data"]["unaffected_count"] is None
    assert row["unverified_primary_unaffected"]


def test_v2_cannot_supply_v3_context(tmp_path):
    row, _ = adapt(tmp_path, context(), version="v2")
    assert "phenotype_context" not in row
    assert row["penetrance_data"]["unaffected_count"] == 6


@pytest.mark.parametrize("wrong_subtype", ["LQT2", "LQT11"])
def test_target_subtype_is_bound_in_both_request_and_source_headers(
    tmp_path, wrong_subtype
):
    ctx = context()
    ctx["people"] = []
    ctx["target_disease"] = wrong_subtype
    row, audit = adapt(tmp_path, ctx, target="LQT1")
    assert row["phenotype_context"] is None
    assert row["penetrance_data"]["affected_count"] is None
    assert audit["phenotype_context_reductions"][0]["rules"] == [
        "target_disease_mismatch"
    ]

    ctx["target_disease"] = "long QT syndrome type 1"
    table = PACKET.split("\n\n" + FIRST)[0].replace("BrS", wrong_subtype)
    row, audit = adapt(tmp_path, ctx, target="LQT1", packet=table)
    assert row["phenotype_context"]["reported_partition"] is None
    assert (
        "unverified_reported_partition"
        in audit["phenotype_context_reductions"][0]["rules"]
    )
    assert row["penetrance_data"]["unaffected_count"] is None
    row, _ = adapt(
        tmp_path, ctx, target="LQT1", packet=table.replace(wrong_subtype, "LQT1")
    )
    assert row["phenotype_context"]["reported_partition"]["positive"] == 6


@pytest.mark.parametrize("version", ["v2", "v3"])
def test_model_patient_row_stamp_cannot_ride_on_a_v3_table_cohort_stamp(
    tmp_path, version
):
    source = tmp_path / "paper.md"
    quote = "| p.Arg376His | 2 |"
    source.write_text(
        "# Brugada syndrome study\n\n"
        "Table 1. SCN5A mutations identified in Brugada syndrome patients.\n"
        "| Variant | Number of patients |\n| --- | --- |\n" + quote
    )
    proof = {"quote": "=", "locator": "=", "column": "Number of patients"}
    row = {
        "variant": "p.Arg376His",
        "evidence_quote": quote,
        "source_location": "Table 1, row 1",
        "carriers": 2,
        "affected": 2,
        "unaffected": 0,
        "uncertain": 0,
        "phenotype_context": None,
        "phenotype_derivation": {"protocol_version": "patient_row_phenotype_v2"},
        "count_evidence": {
            "carriers": dict(proof, count_type="per_variant_carrier"),
            "affected": dict(
                proof, count_type="case", audit="Deterministic table-cohort projection"
            ),
            "unaffected": dict(proof, count_type="derived_from_patient_rows"),
        },
    }
    doc, audit = adapt_whole_paper_result(
        {
            "gene": "SCN5A",
            "pmid": "101",
            "request_binding": {"prompt_version": version},
            "variants": [row],
        },
        source_path=source,
    )
    provenance = doc["variants"][0]["count_provenance"]
    assert audit["verified_table_cohort_rows"] == 1
    assert provenance["affected_source"] == "table_cohort_phenotype_v1"
    if version == "v3":
        assert "unaffected_source" not in provenance
        assert doc["variants"][0]["penetrance_data"]["unaffected_count"] is None
    else:
        assert provenance["unaffected_source"] == "patient_row_phenotype_v2"
