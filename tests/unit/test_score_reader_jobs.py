"""Synthetic checks for offline whole-paper scoring, including receipt integrity."""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from pipeline import whole_paper_runner as runner
from pipeline.reader_release import digest, release_path, release_record
from scripts import score_reader_jobs as score


def variant(label, carriers, affected, unaffected):
    return dict(
        variant=label, carriers=carriers, affected=affected, unaffected=unaffected
    )


def test_counts_include_missed_and_unanswered_rows_keep_asserted_zero():
    gold = [
        variant("A100V", 4, 4, 0),
        variant("A200V", 2, 2, 0),
        variant("A300V", 4, 1, 3),
        variant("A400V", 2, None, None),
        variant("A500V", 2, 0, 0),
    ]
    predicted = [
        variant("p.Ala100Val", 4, 4, 0),
        variant("A200V", 2, 2, None),
        variant("A400V", 2, 1, 1),
        variant("A500V", 2, 1, 1),
        variant("A600V", 3, 3, 0),
    ]
    totals, refs, extra = score.score_paper("KCNQ1", "10", predicted, gold)
    assert (totals["matched"], totals["missed"], totals["unmatched"]) == (4, 1, 1)
    assert totals["carriers_positive"] == 5
    assert totals["carriers_exact"] == 4
    assert totals["unaffected_positive"] == 1
    assert totals["unaffected_supplied"] == 0
    assert totals["unaffected_higher_at_zero"] == 1
    assert totals["pair_eligible"] == 3
    assert totals["pair_exact"] == totals["pair_supplied"] == 1
    assert refs[0]["exact"] and refs[0]["pred_unaffected"] == 0
    assert refs[1]["matched"] and refs[1]["pred_unaffected"] is None
    assert not refs[2]["matched"]
    assert not refs[3]["eligible"] and not refs[4]["eligible"]
    assert extra[0]["pred_variant"] == "A600V"


def test_duplicate_reference_rows_keep_distinct_indices():
    rows = [variant("A100V", 1, 1, 0), variant("A100V", 3, 2, 1)]
    totals, refs, _ = score.score_paper("KCNQ1", "10", [rows[0]], rows)
    assert [r["ref_index"] for r in refs] == [0, 1]
    assert totals["pair_eligible"] == 2
    assert totals["pair_exact"] == 1
    assert totals["matched"] == totals["missed"] == 1


@pytest.mark.parametrize("rule", sorted(score.CONTROL_RULES))
def test_projection_policy_preserves_control_totals_and_independent_outcomes(rule):
    observed = {"penetrance_data": {"affected_count": 0, "unaffected_count": 4}}
    control = {
        "whole_paper_adapter_flags": {
            f: {"rule": rule, "raw": None}
            for f in ("carriers", "affected", "unaffected")
        },
        "penetrance_data": {
            "total_carriers_observed": 4,
            "affected_count": 0,
            "unaffected_count": 4,
        },
        "count_provenance": {
            "affected_source": "table",
            "unaffected_column_label": "control",
            "carriers_count_type": "unaffected_control",
        },
        "fact_provenance": [
            {"fact_type": f}
            for f in ("total_carriers_observed", "affected_count", "unaffected_count")
        ],
    }
    doc = {"variants": [observed, control]}
    withheld = score.hold_control_outcomes(doc)
    assert len(withheld) == 1 and withheld[0]["unaffected_count"] == 4
    assert observed["penetrance_data"] == {"affected_count": 0, "unaffected_count": 4}
    assert control["penetrance_data"] == {
        "total_carriers_observed": 4,
        "affected_count": None,
        "unaffected_count": None,
    }
    assert control["count_provenance"] == {"carriers_count_type": "per_variant_carrier"}
    assert control["fact_provenance"] == [
        {"fact_type": "total_carriers_observed", "count_type": "per_variant_carrier"}
    ]


def _write(path, obj):
    path.write_text(json.dumps(obj))


@pytest.fixture
def frozen(tmp_path, monkeypatch):
    """Use the real ledger writer, an in-memory tokenizer and a local fake response."""
    monkeypatch.setattr(
        runner, "o200k_encoding", lambda: SimpleNamespace(encode_ordinary=lambda _: [1])
    )
    packet = tmp_path / "1_FULL_CONTEXT.md"
    packet.write_text("No variants reported")
    manifest = tmp_path / "jobs.jsonl"
    job = dict(gene="KCNQ1", pmid="1", source=str(packet), source_sha256=digest(packet))
    _write(manifest, job)
    rates = score.read(score.DEFAULT_RATES)
    plan = runner.prepare_jobs([job])
    settings = dict(
        model="gpt-6.2-sol",
        effort="max",
        prompt_version="v1",
        max_input_tokens=350000,
        rates_sha256=digest(score.DEFAULT_RATES),
    )
    dependency = "pipeline/reader_release.py"
    _write(
        release_path(manifest),
        release_record(
            manifest, plan, settings, {dependency: digest(runner.REPO / dependency)}
        ),
    )

    def fake_reader(_client, j, params):
        if params.receipt_only:
            return
        attempt = params.run_dir / "receipts" / j["pmid"] / "attempt-1"
        attempt.mkdir(parents=True)
        binding = dict(
            source_sha256=j["source_sha256"],
            prompt_sha256=j["prompt_sha256"],
            requested_model=params.model,
            deployment=params.model,
            reasoning_effort=params.effort,
            max_output_tokens=params.max_output_tokens,
        )
        _write(attempt / "request.json", binding)
        answer = dict(gene=j["gene"], pmid=j["pmid"], variants=[])
        usage = dict(input_tokens=j["input_tokens"], output_tokens=180)
        message = dict(
            type="message", content=[dict(type="output_text", text=json.dumps(answer))]
        )
        _write(
            attempt / "response.json",
            dict(
                id="reply-1",
                status="completed",
                model=params.model,
                reasoning={"effort": params.effort},
                usage=usage,
                output=[message],
            ),
        )
        _write(
            params.run_dir / "1.json",
            dict(
                **answer,
                model=params.model,
                usage=usage,
                response_id="reply-1",
                request_binding=binding,
            ),
        )

    run = tmp_path / "run"
    runner.run_jobs(
        plan,
        run,
        ceiling_usd=5,
        rates=rates,
        extract=fake_reader,
        workers=1,
        log=lambda _: None,
    )
    return manifest, run


def test_completed_synthetic_receipts_and_ledger_agree(frozen):
    manifest, run = frozen
    plan, params, rates, status, entries, files = score.audit_plan(
        manifest, run, score.DEFAULT_RATES
    )
    raw, _, attempts, cost = score.audit_job(
        run, plan[0], params, rates, entries["KCNQ1", "1"], files
    )
    assert raw["variants"] == []
    assert len(attempts) == 1
    assert round(cost, 6) == status["metered_usd"] > 0


def test_rejects_changed_packet_before_scoring(frozen):
    manifest, run = frozen
    (manifest.parent / "1_FULL_CONTEXT.md").write_text("Different packet")
    with pytest.raises(ValueError, match="packet differs"):
        score.audit_plan(manifest, run, score.DEFAULT_RATES)


def test_refuses_nonfinal_run(frozen):
    manifest, run = frozen
    _write(
        run / "RUN_STATUS.json",
        dict(score.read(run / "RUN_STATUS.json"), state="incomplete"),
    )
    with pytest.raises(ValueError, match="complete run"):
        score.audit_plan(manifest, run, score.DEFAULT_RATES)


@pytest.mark.parametrize(
    "change,match",
    [
        ("binding", "unexpected request"),
        ("answer", "saved result differs"),
        ("usage", "usage mismatch"),
        ("price", "metered cost mismatch"),
    ],
)
def test_rejects_changed_request_response_or_usage(frozen, change, match):
    manifest, run = frozen
    plan, params, rates, _, entries, files = score.audit_plan(
        manifest, run, score.DEFAULT_RATES
    )
    record = entries["KCNQ1", "1"]
    result = run / "KCNQ1/1.json"
    request = run / "KCNQ1/receipts/1/attempt-1/request.json"
    if change == "binding":
        _write(request, dict(score.read(request), reasoning_effort="low"))
    elif change == "answer":
        _write(result, dict(score.read(result), variants=[variant("A100V", 1, 1, 0)]))
    elif change == "usage":
        _write(
            result,
            dict(score.read(result), usage={"input_tokens": 0, "output_tokens": 0}),
        )
    else:
        record["metered_usd"] = 0
    with pytest.raises(ValueError, match=match):
        score.audit_job(run, plan[0], params, rates, record, files)


def test_no_writes_into_existing_output(tmp_path):
    with pytest.raises(ValueError, match="new output"):
        score.score_run(SimpleNamespace(output=tmp_path))
