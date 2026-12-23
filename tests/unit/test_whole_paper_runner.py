"""The reader job runner: spend ceiling, stop rules, attempts and resume."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from pipeline import whole_paper_runner as runner

RATES = {
    "long_context_min_input_tokens": 272_001,
    "meters": {
        "input": {"usd_per_million": 2},
        "cache_read": {"usd_per_million": 0.1},
        "cache_write": {"usd_per_million": 2.5},
        "output": {"usd_per_million": 10},
    },
    "long_meters": {
        "input": {"usd_per_million": 4},
        "cache_read": {"usd_per_million": 0.2},
        "cache_write": {"usd_per_million": 5},
        "output": {"usd_per_million": 15},
    },
}
SERVED = "gpt-6.2-sol-2026-11-17"


def _job(pmid: str, gene: str = "KCNH2", tokens: int = 100_000) -> dict:
    return {
        "gene": gene,
        "pmid": pmid,
        "source_sha256": "s" + pmid,
        "prompt_sha256": "p" + pmid,
        "input_tokens": tokens,
    }


class FakeReader:
    """Stands in for ``whole_paper_azure.extract`` and keeps its receipt layout."""

    def __init__(self, script: dict | None = None, served: str = SERVED):
        self.script = {k: list(v) for k, v in (script or {}).items()}
        self.served = served
        self.sent: list[tuple[str, str, int]] = []

    def __call__(self, client, job, params):
        pmid = job["pmid"]
        saved = params.run_dir / f"{pmid}.json"
        receipts = params.run_dir / "receipts" / pmid
        receipts.mkdir(parents=True, exist_ok=True)
        binding = {"max_output_tokens": params.max_output_tokens}
        if saved.is_file():
            if json.loads(saved.read_text())["request_binding"] != binding:
                raise ValueError("existing result used a different request")
            return "resumed"
        if params.receipt_only:
            for response in receipts.glob("attempt-*/response.json"):
                raw = json.loads(response.read_text())
                if (
                    raw["status"] == "completed"
                    and not (response.parent / "error.json").exists()
                ):
                    saved.write_text(json.dumps({"request_binding": binding}))
                    return "rebuilt"
            raise ValueError("no valid completed response in existing attempts")
        self.sent.append((job["gene"], pmid, params.max_output_tokens))
        outcome = (self.script.get((job["gene"], pmid)) or ["ok"]).pop(0)
        attempt = receipts / f"attempt-{len(self.sent):04d}"
        attempt.mkdir()
        (attempt / "request.json").write_text(json.dumps(binding))
        usage = {"input_tokens": job["input_tokens"], "output_tokens": 10_000}
        if outcome == "rate_limited":
            (attempt / "error.json").write_text(
                json.dumps({"error_type": "RateLimitError", "status_code": 429})
            )
            raise RuntimeError("rate limited")
        if outcome == "truncated":
            usage["output_tokens"] = params.max_output_tokens
            (attempt / "response.json").write_text(
                json.dumps(
                    {
                        "status": "incomplete",
                        "incomplete_details": {"reason": "max_output_tokens"},
                        "model": self.served,
                        "usage": usage,
                    }
                )
            )
            raise ValueError("incomplete response")
        (attempt / "response.json").write_text(
            json.dumps({"status": "completed", "model": self.served, "usage": usage})
        )
        if outcome == "invalid":
            (attempt / "error.json").write_text(json.dumps({"validation": "bad"}))
            raise ValueError("response failed validation")
        if outcome == "crash_before_save":
            raise KeyboardInterrupt
        saved.write_text(json.dumps({"request_binding": binding}))
        return "0 variants"


def _run(jobs, run_dir, reader, **options):
    options.setdefault("ceiling_usd", 100.0)
    options.setdefault("workers", 1)
    # Pacing is tested on its own; here it would wait on the real clock.
    options.setdefault("tokens_per_minute", 10**12)
    return runner.run_jobs(
        jobs,
        run_dir,
        rates=RATES,
        extract=reader,
        sleep=lambda seconds: None,
        log=lambda line: None,
        **options,
    )


def test_list_price_and_worst_case_use_the_tier_of_the_input():
    usage = {
        "input_tokens": 100_000,
        "output_tokens": 10_000,
        "input_tokens_details": {"cached_tokens": 40_000},
    }
    # 60,000 fresh at $2, 40,000 cached at $0.10, 10,000 out at $10.
    assert runner.list_price(usage, RATES) == pytest.approx(0.12 + 0.004 + 0.10)
    long = {"input_tokens": 300_000, "output_tokens": 10_000}
    assert runner.list_price(long, RATES) == pytest.approx(1.2 + 0.15)
    assert runner.list_price(None, RATES) is None
    # The bound prices every input token as a cache write and the full cap.
    assert runner.worst_case(100_000, 32_000, RATES) == pytest.approx(0.25 + 0.32)
    assert runner.worst_case(300_000, 96_000, RATES) == pytest.approx(1.5 + 1.44)
    assert runner.worst_case(100_000, 32_000, RATES) >= runner.list_price(usage, RATES)


def _attempt(kind, cap=runner.FIRST_CAP, usage=None):
    return runner.Attempt("a", cap, kind, usage)


@pytest.mark.parametrize(
    "kinds, saved, action, cap, status",
    [
        ([], False, "send", runner.FIRST_CAP, ""),
        ([], True, "stop", runner.FIRST_CAP, "complete"),
        (["truncated"], False, "send", runner.RETRY_CAP, ""),
        (["invalid"], False, "stop", runner.FIRST_CAP, "invalid_response"),
        (["incomplete"], False, "stop", runner.FIRST_CAP, "incomplete"),
        (["completed"], False, "rebuild", runner.FIRST_CAP, ""),
        (["rate_limited"], False, "send", runner.FIRST_CAP, ""),
        (["rate_limited", "transient"], False, "send", runner.FIRST_CAP, ""),
        (["rate_limited"] * 3, False, "stop", runner.FIRST_CAP, "transient_exhausted"),
        (["provider_error"], False, "stop", runner.FIRST_CAP, "provider_error"),
        (["open"], False, "stop", runner.FIRST_CAP, "unresolved_attempt"),
    ],
)
def test_next_step_follows_the_attempts(kinds, saved, action, cap, status):
    step = runner.next_step([_attempt(kind) for kind in kinds], saved)
    assert (step.action, step.cap, step.status) == (action, cap, status)


def test_a_response_cut_short_at_the_larger_cap_is_not_asked_again():
    attempts = [_attempt("truncated"), _attempt("truncated", runner.RETRY_CAP)]
    assert runner.next_step(attempts, False).status == "truncated"
    # A refused request before the retry does not use up the retry.
    mixed = [_attempt("rate_limited"), _attempt("truncated")]
    assert runner.next_step(mixed, False) == runner.Step("send", runner.RETRY_CAP)
    assert runner.next_step([_attempt("rate_limited")], False).wait > 0


def test_budget_refuses_a_request_that_could_cross_the_ceiling():
    budget = runner.Budget(1.0, spent=0.2)
    assert budget.reserve(0.5) is True
    assert budget.reserve(0.4) is False  # 0.2 spent + 0.5 in flight + 0.4
    budget.settle(0.5, 0.1)
    assert budget.spent == pytest.approx(0.3)
    assert budget.reserve(0.7) is True
    assert budget.reserve(0.01) is False


def test_stop_rules_name_the_reason():
    rules = runner.StopRules(min_jobs=4, min_attempts=4)
    for status in ("complete", "complete", "complete", "held_ceiling"):
        rules.record_job(status)
    rules.record_job("invalid_response")
    assert "no usable response" in rules.reason()  # 1 of 4 finished, held not counted

    limited = runner.StopRules(min_jobs=4, min_attempts=4)
    for kind in ("completed", "completed", "rate_limited", "rate_limited"):
        limited.record_attempt(runner.Attempt("a", 1, kind))
    assert "rate limited" in limited.reason()

    served = runner.StopRules()
    served.record_attempt(runner.Attempt("a", 1, "completed", {}, "model-a"))
    assert served.reason() is None
    served.record_attempt(runner.Attempt("b", 1, "completed", {}, "model-b"))
    assert "served model changed" in served.reason()


def test_pacer_holds_a_request_until_the_minute_has_room():
    now = [0.0]
    waits = []

    def sleep(seconds):
        waits.append(seconds)
        now[0] += seconds

    pacer = runner.Pacer(100, clock=lambda: now[0], sleep=sleep)
    pacer.wait_for(80)
    assert waits == []
    pacer.wait_for(30)  # 110 in one minute: waits for the first to age out
    assert sum(waits) == pytest.approx(60)
    alone = runner.Pacer(100, clock=lambda: 0.0, sleep=sleep)
    alone.wait_for(500)  # larger than the limit: goes alone, does not hang


def test_prepare_jobs_checks_packets_and_refuses_repeats(tmp_path: Path):
    packet = tmp_path / "corpus/KCNH2/1/1_FULL_CONTEXT.md"
    packet.parent.mkdir(parents=True)
    packet.write_bytes(b"# Paper\n")
    job = {
        "gene": "KCNH2",
        "pmid": "1",
        "source": "corpus/KCNH2/1/1_FULL_CONTEXT.md",
        "source_sha256": hashlib.sha256(b"# Paper\n").hexdigest(),
    }
    options = dict(
        render=lambda job, source, raw: "PROMPT " + raw.decode(),
        count_tokens=lambda text: len(text),
        root=tmp_path,
    )
    (planned,) = runner.prepare_jobs([job], **options)
    assert planned["input_tokens"] == len("PROMPT # Paper\n")
    assert planned["prompt_sha256"] == hashlib.sha256(b"PROMPT # Paper\n").hexdigest()

    with pytest.raises(ValueError, match="listed twice"):
        runner.prepare_jobs([job, dict(job)], **options)
    with pytest.raises(ValueError, match="differs from the job list"):
        runner.prepare_jobs([{**job, "source_sha256": "0" * 64}], **options)
    with pytest.raises(ValueError, match="packet missing"):
        runner.prepare_jobs([{**job, "source": "corpus/KCNH2/2/x.md"}], **options)


def test_run_completes_jobs_and_keeps_one_result_per_gene_and_pmid(tmp_path: Path):
    reader = FakeReader()
    jobs = [_job("11", "KCNH2"), _job("11", "KCNQ1"), _job("12", "KCNH2")]
    status = _run(jobs, tmp_path / "run", reader)

    assert status["state"] == "complete" and status["complete"] == 3
    assert (tmp_path / "run/KCNH2/11.json").is_file()
    assert (tmp_path / "run/KCNQ1/11.json").is_file()
    each = runner.list_price({"input_tokens": 100_000, "output_tokens": 10_000}, RATES)
    assert status["metered_usd"] == pytest.approx(3 * each)
    assert status["served_models"] == [SERVED]
    ledger = json.loads((tmp_path / "run/ledger.json").read_text())
    assert [j["status"] for j in ledger["jobs"]] == ["complete"] * 3
    assert json.loads((tmp_path / "run/RUN_STATUS.json").read_text()) == status


def test_ceiling_holds_the_rest_and_a_rerun_pays_only_for_what_is_left(tmp_path: Path):
    reader = FakeReader()
    jobs = [_job(str(n)) for n in range(1, 6)]
    bound = runner.worst_case(100_000, runner.FIRST_CAP, RATES)
    each = runner.list_price({"input_tokens": 100_000, "output_tokens": 10_000}, RATES)

    # Room for two requests' actual price plus one worst case, not three.
    first = _run(jobs, tmp_path / "run", reader, ceiling_usd=2 * each + bound - 0.01)
    assert first["state"] == "ceiling_reached"
    assert first["status_counts"] == {"complete": 2, "held_ceiling": 3}
    assert first["metered_usd"] <= first["ceiling_usd"]
    assert len(first["not_complete"]) == 3 and len(reader.sent) == 2

    second = _run(jobs, tmp_path / "run", reader, ceiling_usd=100.0)
    assert second["state"] == "complete"
    assert len(reader.sent) == 5  # the two finished jobs were not sent again
    assert second["metered_usd"] == pytest.approx(5 * each)


def test_a_cut_off_response_is_retried_once_at_the_larger_cap(tmp_path: Path):
    reader = FakeReader({("KCNH2", "1"): ["truncated", "ok"]})
    status = _run([_job("1")], tmp_path / "run", reader)
    assert status["state"] == "complete"
    assert [cap for _, _, cap in reader.sent] == [runner.FIRST_CAP, runner.RETRY_CAP]
    # Both responses are billed.
    cut = {"input_tokens": 100_000, "output_tokens": runner.FIRST_CAP}
    done = {"input_tokens": 100_000, "output_tokens": 10_000}
    assert status["metered_usd"] == pytest.approx(
        runner.list_price(cut, RATES) + runner.list_price(done, RATES)
    )

    again = FakeReader({("KCNH2", "2"): ["truncated", "truncated", "ok"]})
    lost = _run([_job("2")], tmp_path / "run2", again)
    assert lost["not_complete"] == [
        {"gene": "KCNH2", "pmid": "2", "status": "truncated"}
    ]
    assert len(again.sent) == 2


def test_refused_requests_are_retried_and_then_given_up(tmp_path: Path):
    reader = FakeReader({("KCNH2", "1"): ["rate_limited", "ok"]})
    assert _run([_job("1")], tmp_path / "a", reader)["state"] == "complete"
    assert len(reader.sent) == 2

    never = FakeReader({("KCNH2", "1"): ["rate_limited"] * 5})
    status = _run([_job("1")], tmp_path / "b", never)
    assert status["status_counts"] == {"transient_exhausted": 1}
    assert len(never.sent) == runner.MAX_UNANSWERED_ATTEMPTS
    assert status["metered_usd"] == 0


def test_unusable_responses_stop_the_run_and_every_failure_is_named(tmp_path: Path):
    script = {("KCNH2", str(n)): ["invalid"] for n in (2, 4)}
    reader = FakeReader(script)
    jobs = [_job(str(n)) for n in range(1, 9)]
    status = _run(
        jobs,
        tmp_path / "run",
        reader,
        rules=runner.StopRules(min_jobs=4, max_unusable_share=0.25),
    )
    assert status["state"] == "stopped"
    assert "no usable response" in status["stop_reason"]
    assert status["status_counts"]["invalid_response"] == 2
    assert status["status_counts"]["held_stop"] >= 1
    named = {(j["pmid"], j["status"]) for j in status["not_complete"]}
    assert {("2", "invalid_response"), ("4", "invalid_response")} <= named
    assert len(reader.sent) < len(jobs)


def test_a_changed_served_model_stops_the_run(tmp_path: Path):
    reader = FakeReader()
    _run([_job("1")], tmp_path / "run", reader)
    reader.served = "gpt-6.2-sol-2026-12-01"
    jobs = [_job(str(n)) for n in range(1, 5)]
    # The plan grew, so this is a new folder that shares nothing: use one run.
    status = _run(jobs, tmp_path / "run2", reader)
    assert status["state"] == "complete"  # one model throughout

    mixed = FakeReader()
    run_dir = tmp_path / "run3"
    _run(jobs, run_dir, mixed, ceiling_usd=0.6)  # one job, the rest held
    mixed.served = "gpt-6.2-sol-2026-12-01"
    status = _run(jobs, run_dir, mixed)
    assert status["state"] == "stopped"
    assert "served model changed" in status["stop_reason"]
    assert status["status_counts"]["held_stop"] == 2


def test_a_job_over_the_input_limit_is_held_without_a_request(tmp_path: Path):
    reader = FakeReader()
    status = _run(
        [_job("1", tokens=400_000), _job("2")],
        tmp_path / "run",
        reader,
        max_input_tokens=350_000,
    )
    assert status["status_counts"] == {"complete": 1, "held_input_limit": 1}
    assert [pmid for _, pmid, _ in reader.sent] == ["2"]


def test_a_response_saved_before_a_crash_is_rebuilt_without_a_second_request(
    tmp_path: Path,
):
    reader = FakeReader({("KCNH2", "1"): ["crash_before_save"]})
    with pytest.raises(KeyboardInterrupt):
        _run([_job("1")], tmp_path / "run", reader)
    status = _run([_job("1")], tmp_path / "run", reader)
    assert status["state"] == "complete"
    assert len(reader.sent) == 1


def test_a_run_folder_refuses_a_different_plan(tmp_path: Path):
    reader = FakeReader()
    _run([_job("1")], tmp_path / "run", reader)
    with pytest.raises(ValueError, match="different plan"):
        _run([_job("1"), _job("2")], tmp_path / "run", reader)
    changed = {**_job("1"), "prompt_sha256": "other"}
    with pytest.raises(ValueError, match="different plan"):
        _run([changed], tmp_path / "run", reader)
