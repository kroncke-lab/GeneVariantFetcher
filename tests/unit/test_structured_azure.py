import json

import pytest

from benchmarks.codex_paper_eval.structured_azure import FORMAT_V2, FORMAT_V3, decode


def wire():
    return {
        "gene": "KCNQ1",
        "pmid": "123",
        "rows": [
            {
                "v": "p.Example",
                "a": [],
                "c": None,
                "p": "p.Example",
                "q": "observed row",
                "l": "Table 1 row 2",
                "n": 1,
                "f": 0,
                "u": None,
                "t": None,
                "e": [
                    {
                        "k": ["n", "f"],
                        "q": "= entered",
                        "l": "=",
                        "h": "tested people",
                        "type": "person",
                        "audit": None,
                    }
                ],
            }
        ],
    }


def test_decodes_supported_zero_and_keeps_unknown():
    row = decode(json.dumps(wire()), "KCNQ1", "123")["variants"][0]
    assert (row["carriers"], row["affected"], row["unaffected"]) == (1, 0, None)
    assert set(row["count_evidence"]) == {"carriers", "affected"}
    assert row["count_evidence"]["affected"]["locator"] == "="


def test_no_cross_paper_or_unsupported_numeric_fields():
    item = wire()
    with pytest.raises(ValueError, match="identity"):
        decode(json.dumps(item), "KCNH2", "123")
    item["rows"][0]["e"][0]["k"] = ["n"]
    with pytest.raises(ValueError, match="reconcile"):
        decode(json.dumps(item), "KCNQ1", "123")


def test_v2_structured_schema_and_decode_enforce_closed_enums():
    props = FORMAT_V2["schema"]["properties"]
    assert "study_design" in props
    assert "ascertainment" in props
    item = wire()
    item["study_type"] = "Case series"
    item["study_design"] = "case_series"
    item["ascertainment"] = "proband_referral"
    item["rows"][0]["e"][0]["type"] = "per_variant_carrier"
    decoded = decode(json.dumps(item), "KCNQ1", "123", prompt_version="v2")
    assert decoded["study_design"] == "case_series"
    assert decoded["ascertainment"] == "proband_referral"

    item["rows"][0]["e"][0]["type"] = "invalid_type"
    with pytest.raises(ValueError, match="count_type"):
        decode(json.dumps(item), "KCNQ1", "123", prompt_version="v2")


def test_v3_preserves_source_partition_and_person_linkage():
    from jsonschema import validate

    item = wire()
    item.update(
        study_type="case series",
        study_design="case_series",
        ascertainment="proband_referral",
        coverage_notes="",
        source_limitations=[],
    )
    item["rows"][0]["e"][0]["type"] = "per_variant_carrier"
    finding = {
        "phenotype": "conduction delay",
        "quote": "conduction delay at age 40",
        "locator": "Case 2",
        "timing": "at age 40",
        "role": "adjacent",
    }
    person = {
        "person_label": "II.2",
        "linkage_quote": "II.2 carried the variant",
        "target_status": "negative",
        "status_quote": "II.2 tested negative for D",
        "locator": "Case 2",
        "findings": [finding],
    }
    context = {
        "target_disease": "D",
        "people": [person],
        "reported_partition": {
            "positive": 0,
            "negative": 1,
            "quote": "variant 0 1",
            "locator": "Table 1",
        },
    }
    row = item["rows"][0]
    row["phenotype_context"] = context
    validate(item, FORMAT_V3["schema"])

    def parse():
        return decode(
            json.dumps(item), "KCNQ1", "123", prompt_version="v3", target_disease="D"
        )

    decoded = parse()["variants"][0]
    assert decoded["phenotype_context"] == context
    assert decoded["unaffected"] is None
    with pytest.raises(ValueError, match="target_disease"):
        decode(
            json.dumps(item), "KCNQ1", "123", prompt_version="v3", target_disease="X"
        )
    context["people"].append(person)
    with pytest.raises(ValueError, match="single entry"):
        parse()
    context["people"].pop()
    person["status_quote"] = ""
    with pytest.raises(ValueError, match="status needs a source quote"):
        parse()
    row["phenotype_context"] = None
    assert parse()["variants"][0]["phenotype_context"] is None
    del row["phenotype_context"]
    with pytest.raises(ValueError, match="requires phenotype_context"):
        parse()
