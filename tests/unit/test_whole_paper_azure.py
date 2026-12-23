import hashlib
import json
import sys
from types import SimpleNamespace

import pytest

from benchmarks.codex_paper_eval.whole_paper import (
    parse_response,
    render_prompt,
    strip_code_owned_contract_sections,
)
from benchmarks.codex_paper_eval.whole_paper_azure import extract, validate_response


def response(**changes):
    fields = dict(
        status="completed",
        model="gpt-6.2-astra",
        reasoning=SimpleNamespace(effort="max"),
        id="response-1",
        output_text=json.dumps({"gene": "GENE", "pmid": "12", "variants": []}),
        usage=None,
        model_dump=lambda **_: {
            "id": "response-1",
            "status": "completed",
            "model": "gpt-6.2-astra",
            "reasoning": {"effort": "max"},
            "output": [
                {
                    "type": "message",
                    "content": [
                        {
                            "type": "output_text",
                            "text": json.dumps(
                                {"gene": "GENE", "pmid": "12", "variants": []}
                            ),
                        }
                    ],
                }
            ],
        },
    )
    return SimpleNamespace(**(fields | changes))


@pytest.mark.parametrize(
    "changes",
    [
        {"status": "incomplete"},
        {"model": "gpt-6-astra"},
        {"reasoning": SimpleNamespace(effort="high")},
        {"output_text": "{}"},
    ],
)
def test_incomplete_or_mismatched_azure_response_cannot_count_as_a_read(changes):
    with pytest.raises(ValueError):
        validate_response(response(**changes), "GENE", "12", "gpt-6.2-astra", "max")


def test_azure_reader_sends_complete_packet_and_resumes_only_identical_requests(
    tmp_path,
):
    source = tmp_path / "paper.md"
    raw = ("Article body " * 15000 + "last printed count").encode()
    source.write_bytes(raw)
    p = {
        "gene": "GENE",
        "pmid": "12",
        "source": str(source),
        "source_sha256": hashlib.sha256(raw).hexdigest(),
    }
    args = SimpleNamespace(
        run_dir=tmp_path,
        guidance="Test",
        contract=None,
        model="gpt-6.2-astra",
        deployment=None,
        effort="max",
        max_output_tokens=32000,
    )
    calls = []

    def create(**body):
        calls.append(body)
        return response()

    client = SimpleNamespace(responses=SimpleNamespace(create=create))
    extract(client, p, args)
    assert raw.decode() in calls[0]["input"]
    assert calls[0]["reasoning"] == {"effort": "max"}
    assert calls[0]["store"] is False
    assert extract(client, p, args) == "resumed"
    args.effort = "high"
    with pytest.raises(ValueError, match="different request"):
        extract(client, p, args)
    args.effort = "max"
    receipt = next((tmp_path / "receipts" / "12").glob("attempt-*/response.json"))
    raw_response = json.loads(receipt.read_text())
    receipt.write_text(json.dumps(raw_response | {"reasoning": {"effort": "low"}}))
    with pytest.raises(ValueError, match="different reasoning effort"):
        extract(client, p, args)
    receipt.write_text(json.dumps(raw_response))
    output = tmp_path / "12.json"
    edited = json.loads(output.read_text())
    edited["variants"] = [{"variant": "incorrect"}]
    output.write_text(json.dumps(edited))
    with pytest.raises(ValueError, match="differs from its completed response"):
        extract(client, p, args)
    assert len(calls) == 1


def test_v2_prompt_strips_code_owned_table_cohort_section_and_preserves_v1(tmp_path):
    source = tmp_path / "123_FULL_CONTEXT.md"
    raw = b"# Paper\n\nBody text.\n"
    source.write_bytes(raw)

    p_v1 = render_prompt("KCNH2", "123", source, raw)
    p_v2 = render_prompt("KCNH2", "123", source, raw, prompt_version="v2")

    assert "### Deterministic table-cohort projection" in p_v1
    assert "### Deterministic table-cohort projection" not in p_v2
    assert "BEFORE READING ANY TABLE" in p_v2
    assert "This exception never permits" in p_v2
    assert "study_design" in p_v2
    assert "ascertainment" in p_v2
    assert (
        "### Deterministic table-cohort projection"
        not in strip_code_owned_contract_sections(
            "### Deterministic table-cohort projection\nrule\n\nThis exception never permits copying."
        )
    )


def test_v2_parse_response_enforces_enums_count_evidence_and_arithmetic():
    valid_v2 = {
        "gene": "KCNH2",
        "pmid": "123",
        "study_type": "Clinical referral cohort",
        "study_design": "case_series",
        "ascertainment": "proband_referral",
        "variants": [
            {
                "variant": "p.Arg582Cys",
                "carriers": 3,
                "affected": 2,
                "unaffected": 1,
                "uncertain": 0,
                "evidence_quote": "p.Arg582Cys in 3 carriers (2 affected, 1 unaffected)",
                "source_location": "Results",
                "count_evidence": {
                    "carriers": {
                        "quote": "=",
                        "locator": "=",
                        "column": "carriers",
                        "count_type": "per_variant_carrier",
                    },
                    "affected": {
                        "quote": "=",
                        "locator": "=",
                        "column": "affected",
                        "count_type": "case",
                    },
                    "unaffected": {
                        "quote": "=",
                        "locator": "=",
                        "column": "unaffected",
                        "count_type": "unaffected_control",
                    },
                    "uncertain": {
                        "quote": "=",
                        "locator": "=",
                        "column": "uncertain",
                        "count_type": "unknown",
                    },
                },
            }
        ],
    }
    parsed = parse_response(json.dumps(valid_v2), "KCNH2", "123", prompt_version="v2")
    assert parsed["study_design"] == "case_series"

    bad_design = {**valid_v2, "study_design": "Clinical cohort with patch clamp"}
    with pytest.raises(ValueError, match="study_design"):
        parse_response(json.dumps(bad_design), "KCNH2", "123", prompt_version="v2")

    bad_arith = json.loads(json.dumps(valid_v2))
    bad_arith["variants"][0]["affected"] = 4
    with pytest.raises(ValueError, match="arithmetic"):
        parse_response(json.dumps(bad_arith), "KCNH2", "123", prompt_version="v2")

    bad_ctype = json.loads(json.dumps(valid_v2))
    bad_ctype["variants"][0]["count_evidence"]["carriers"]["count_type"] = "free_text"
    with pytest.raises(ValueError, match="count_type"):
        parse_response(json.dumps(bad_ctype), "KCNH2", "123", prompt_version="v2")


@pytest.mark.parametrize("structured", [False, True])
def test_v3_azure_resume_binds_target_disease_and_format(tmp_path, structured):
    from benchmarks.codex_paper_eval.structured_azure import FORMAT_V3

    source = tmp_path / "123.md"
    source.write_text("Observations")
    paper = {
        "pmid": "123",
        "gene": "SCN5A",
        "source": str(source),
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "target_disease": "Brugada syndrome",
    }
    args = SimpleNamespace(
        run_dir=tmp_path,
        guidance=None,
        contract=None,
        model="gpt-6.2-astra",
        deployment=None,
        effort="max",
        max_output_tokens=32000,
        prompt_version="v3",
        target_disease=None,
        structured_output=structured,
    )
    result = {
        "gene": "SCN5A",
        "pmid": "123",
        "study_design": "case_series",
        "ascertainment": "proband_referral",
        "rows" if structured else "variants": [],
    }
    data = response().model_dump()
    data["output"][0]["content"][0]["text"] = json.dumps(result)
    calls = []

    def create(**body):
        calls.append(body)
        return response(output_text=json.dumps(result), model_dump=lambda **_: data)

    client = SimpleNamespace(responses=SimpleNamespace(create=create))
    extract(client, paper, args)
    assert "Target disease: Brugada syndrome" in calls[0]["input"]
    assert "phenotype_context" in calls[0]["input"]
    if structured:
        assert calls[0]["text"]["format"] == FORMAT_V3
    assert extract(client, paper, args) == "resumed"
    paper["target_disease"] = "Conduction disease"
    with pytest.raises(ValueError, match="different request"):
        extract(client, paper, args)
    assert len(calls) == 1


def test_v3_manifest_validates_every_endpoint_before_starting_azure(
    tmp_path, monkeypatch, capsys
):
    from benchmarks.codex_paper_eval import whole_paper_azure

    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "papers": [
                    {"pmid": "1", "target_disease": "endpoint A"},
                    {"pmid": "2", "target_disease": "endpoint B"},
                ]
            }
        )
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "reader",
            str(manifest),
            str(tmp_path / "out"),
            "--prompt-version",
            "v3",
            "--target-disease",
            "endpoint A",
        ],
    )
    monkeypatch.setattr(
        whole_paper_azure, "OpenAI", lambda **kw: pytest.fail("started client")
    )
    with pytest.raises(SystemExit) as error:
        whole_paper_azure.main()
    assert error.value.code == 2
    assert "Conflicting target disease for PMID 2" in capsys.readouterr().err


def test_frozen_request_and_receipt_only_paths_never_redispatch(tmp_path):
    source = tmp_path / "1.md"
    source.write_text("A paper.")
    paper = {
        "gene": "GENE",
        "pmid": "1",
        "source": str(source),
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
    }
    args = SimpleNamespace(
        run_dir=tmp_path,
        guidance=None,
        contract=None,
        model="gpt-6.2-sol",
        effort="max",
        deployment=None,
        max_output_tokens=32000,
        prompt_version="v2",
        expected_prompt_sha256="stale",
    )
    with pytest.raises(ValueError, match="frozen request"):
        extract(None, paper, args)
    args.expected_prompt_sha256 = None
    args.receipt_only = True
    with pytest.raises(ValueError, match="no valid completed response"):
        extract(None, paper, args)
    assert not list((tmp_path / "receipts" / "1").glob("attempt-*"))


def test_v2_clinical_prompt_renders_enforces_enums_and_preserves_v1_v2(tmp_path):
    source = tmp_path / "99_FULL_CONTEXT.md"
    raw = b"# Clinical LQTS Cohort\n\nTable 1 lists KCNH2 p.Arg582Cys in 1 patient.\n"
    source.write_bytes(raw)
    p_v1 = render_prompt("KCNH2", "99", source, raw, prompt_version="v1")
    p_v2 = render_prompt("KCNH2", "99", source, raw, prompt_version="v2")
    p_vc = render_prompt("KCNH2", "99", source, raw, prompt_version="v2_clinical")
    assert p_vc != p_v1 and p_vc != p_v2
    assert "diLQTS" in p_vc
    assert "unaffected_control" in p_vc
    assert "Deterministic table-cohort projection" not in p_vc

    valid = {
        "gene": "KCNH2",
        "pmid": "99",
        "study_type": "Case series",
        "study_design": "case_series",
        "ascertainment": "proband_referral",
        "coverage_notes": "",
        "source_limitations": [],
        "variants": [
            {
                "variant": "p.Arg582Cys",
                "source_notation": "p.Arg582Cys",
                "protein_notation": "p.Arg582Cys",
                "cdna_notation": None,
                "aliases": [],
                "carriers": 1,
                "affected": 1,
                "unaffected": None,
                "uncertain": None,
                "evidence_quote": "Table 1 lists KCNH2 p.Arg582Cys in 1 patient.",
                "source_location": "Table 1, row 1",
                "count_evidence": {
                    "carriers": {
                        "quote": "=",
                        "locator": "=",
                        "column": "n",
                        "count_type": "per_variant_carrier",
                    },
                    "affected": {
                        "quote": "=",
                        "locator": "=",
                        "column": "n",
                        "count_type": "case",
                    },
                },
            }
        ],
    }
    parsed = parse_response(
        json.dumps(valid), "KCNH2", "99", prompt_version="v2_clinical"
    )
    assert parsed["study_design"] == "case_series"
    bad = dict(valid, study_design="invalid_design")
    with pytest.raises(ValueError, match="study_design"):
        parse_response(json.dumps(bad), "KCNH2", "99", prompt_version="v2_clinical")


def test_patient_carrier_version_amends_v2_clinical_without_changing_it(tmp_path):
    from benchmarks.codex_paper_eval import whole_paper as wp
    from benchmarks.codex_paper_eval.whole_paper_azure import render_reader_prompt

    # Paid readings are bound to this text; a new rule takes a new version name.
    assert (
        hashlib.sha256(wp.GUIDANCE_V2_CLINICAL.encode()).hexdigest()
        == "b70e9aae7ac11304ef52c81ba80301e497adef09f37dcbda4ee8a8bcaf9057e3"
    )
    old, new = wp.GUIDANCE_V2_CLINICAL, wp.PROMPT_GUIDANCE["v2_clinical_patient"]
    assert "always with `carriers: null" in old
    assert "always with `carriers: null" not in new
    assert "when the paper itself reports the person who carries it" in new
    assert "Patient variant named without a count" in new
    assert "Patient variant named without a count" not in old
    # Nothing else moved: removing the two amendments gives the old text back.
    assert (
        new.replace(wp._PATIENT_CARRIER_RULE, "").replace(
            wp._CELL_ONLY_COUNTS_UNLESS_PATIENT, wp._CELL_ONLY_COUNTS
        )
        == old
    )
    with pytest.raises(ValueError, match="no longer holds"):
        wp._with_patient_carrier_rule(old.replace("diLQTS", "x"))

    source = tmp_path / "99_FULL_CONTEXT.md"
    raw = b"# Case series\n\nThe proband carried KCNH2 p.Arg582Cys.\n"
    source.write_bytes(raw)
    for structured in (False, True):
        prompt = render_reader_prompt(
            "KCNH2",
            "99",
            source,
            raw,
            prompt_version="v2_clinical_patient",
            structured_output=structured,
        )
        assert "Patient variant named without a count" in prompt
        assert "credited to an earlier report" in prompt
