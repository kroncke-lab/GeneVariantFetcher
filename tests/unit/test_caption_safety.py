"""Safety checks for PDF captions and cohort projections, using fictional tables."""

import hashlib

import pytest

from pipeline.table_cohort_phenotype import (
    IMPLICIT_ROW_CARRIER_LABEL,
    PaperContext,
    _resolve_caption,
    classify_table_cohort,
    derive_table_cohort_phenotype_counts,
)
from pipeline.whole_paper_adapter import adapt_whole_paper_result


TITLE = "Mutations in patients with Brugada syndrome"
CASE = "Table1 Mutationsfoundin78patientswithBrugadasyndrome"
BODY = "| Variant | Number |\n| --- | --- |\n| A614V | 2 |"


@pytest.mark.parametrize(
    "lines",
    [
        CASE + "\nand 100 healthy controls.",
        "| Table 1. Mutations in Brugada syndrome patients | | |\n"
        "| and their unaffected family members | | |",
        "Table 1\n\nMutations in Brugada syndrome patients\n"
        "from our hospital\nand 100 healthy controls.",
        "Table 1. Mutations in Brugada syndrome patients\nAND 100 CONTROLS",
        "Table 1. Mutations in Brugada syndrome patients\n| and 100 controls | |",
    ],
)
def test_wrapped_qualifier_stays_with_its_caption(lines):
    caption, status = _resolve_caption("Table 1", f"{TITLE}\n\n{lines}\n{BODY}")
    assert status == "resolved"
    assert "controls" in caption.lower() or "unaffected" in caption.lower()
    assert classify_table_cohort(caption, "Number").role is None


@pytest.mark.parametrize(
    "continuation",
    [
        "and100controls",
        "and100unaffected",
        "in our region\nin our study\nwith variants\nand 100 controls",
    ],
)
def test_unreadable_or_truncated_qualifier_blocks_title_fallback(continuation):
    packet = f"{TITLE}\n\n{CASE}\n{continuation}\n{BODY}"
    caption, status = _resolve_caption("Table 1", packet)
    assert status == "unsafe"
    decision = classify_table_cohort(
        caption,
        "Number",
        caption_status=status,
        paper=PaperContext(quote=TITLE, from_title=True),
        allow_title_tier=True,
    )
    assert decision.role is None


@pytest.mark.parametrize(
    "title",
    [
        "MutationsfoundinscreenedpatientswithBrugadasyndrome",
        "Brugada-associatedmutationsfoundinsuspectedpatientswithBrugadasyndrome",
        "MutationsfoundinreferredpatientswithBrugadasyndrome",
        "MutationsfoundintestedpatientswithBrugadasyndrome",
        "MutationsfoundinpossibleBrugadasyndromepatients",
        "Mutations in patients with suspected Brugada syndrome",
        "Brugada syndrome patients were not included in this analysis.",
    ],
)
@pytest.mark.parametrize("column", ["Number", IMPLICIT_ROW_CARRIER_LABEL])
def test_uncertain_or_negated_caption_cannot_certify_cases(title, column):
    source = f"{TITLE}\n\n| Table1 {title} | | |\n{BODY}"
    caption, _ = _resolve_caption("Table 1", source)
    assert classify_table_cohort(caption, column).role is None


def test_uncertain_column_refuses_even_with_a_disease_caption():
    assert classify_table_cohort(TITLE, "Number of suspected cases").role is None
    assert classify_table_cohort(TITLE, "Number of confirmed cases").role == "case"


def test_uncertain_caption_overrides_fallback_to_disease_title():
    context = PaperContext(quote=TITLE, from_title=True)
    decision = classify_table_cohort(
        "Table 2. Mutations in patients referred for Brugada syndrome testing",
        "Number of patients",
        paper=context,
        allow_title_tier=True,
    )
    assert decision.role is None


def test_resolved_case_only_caption_retains_the_printed_cohort():
    caption, status = _resolve_caption("Table 1", f"{TITLE}\n\n{CASE}\n{BODY}")
    assert status == "resolved"
    assert caption == "Table 1 Mutations found in 78 patients with Brugada syndrome"
    assert classify_table_cohort(caption, "Number").role == "case"


@pytest.mark.parametrize("second", ["100 healthy controls", "healthy controls"])
def test_competing_control_title_and_real_cases_are_ambiguous(second):
    source = f"{TITLE}\n\n{CASE}\n{BODY}\n\nTable1 {second}\n{BODY}"
    assert _resolve_caption("Table 1", source) == ("Table 1", "ambiguous")
    row = {
        "protein_notation": "p.Ala614Val",
        "source_table": "Table 1",
        "source_layer": "regex_table",
        "count_provenance": {"carriers_column_label": "Number"},
        "penetrance_data": {"total_carriers_observed": 2},
    }
    doc = derive_table_cohort_phenotype_counts(
        {"variants": [row]}, source, title=TITLE, enabled=True, allow_title_tier=True
    )
    assert "phenotype_derivation" not in doc["variants"][0]
    assert doc["variants"][0]["penetrance_data"] == {"total_carriers_observed": 2}


def test_adapter_does_not_fall_back_to_paper_title_after_ambiguous_resolution(tmp_path):
    source = f"{CASE}\n{BODY}\n\nTable1 100 healthy controls\n{BODY}"
    path = tmp_path / "12345_FULL_CONTEXT.md"
    path.write_text(source)
    carrier = dict(
        quote="=", locator="=", column="Number", count_type="per_variant_carrier"
    )
    row = {
        "variant": "A614V",
        "protein_notation": "p.Ala614Val",
        "carriers": 2,
        "affected": 2,
        "evidence_quote": "| A614V | 2 |",
        "source_location": "Table 1, row 1",
        "count_evidence": {
            "carriers": carrier,
            "affected": dict(carrier, count_type="case"),
        },
    }
    raw = {
        "gene": "KCNH2",
        "pmid": "12345",
        "request_binding": {
            "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest()
        },
        "variants": [row],
    }
    doc, audit = adapt_whole_paper_result(raw, source_path=path, title=TITLE)
    counts = doc["variants"][0]["penetrance_data"]
    assert counts["total_carriers_observed"] == 2
    assert counts["affected_count"] is None
    assert audit["verified_table_cohort_rows"] == 0
    assert "ambiguous" in audit["demoted_unverified_case_rows"][0]["rule"]
