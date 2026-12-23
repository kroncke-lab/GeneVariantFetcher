import json

import httpx
import pytest

from benchmarks.codex_paper_eval.gvf_provider_usage import (
    record_provider_usage,
    usage_record,
)
from utils.llm_trace import llm_trace_scope


def test_wire_retry_and_cache_usage_excludes_article_and_credentials(tmp_path):
    statuses = iter([429, 200])

    def respond(request):
        status = next(statuses)
        return httpx.Response(
            status,
            json={}
            if status == 429
            else {
                "id": "r2",
                "model": "served",
                "choices": [{"message": "private paper"}],
                "usage": {
                    "prompt_tokens": 31,
                    "completion_tokens": 3,
                    "prompt_tokens_details": {"cached_tokens": 12},
                    "cost_in_usd_ticks": 125,
                },
            },
            headers={"x-request-id": "irrelevant-id"},
        )

    path = tmp_path / "ledger.jsonl"
    with (
        record_provider_usage(path),
        llm_trace_scope(gene="KCNH2", pmid="42"),
        httpx.Client(transport=httpx.MockTransport(respond)) as client,
    ):
        for _ in range(2):
            response = client.post(
                "https://example.test/v1/chat/completions",
                json={"model": "requested", "messages": ["private paper"]},
                headers={"Authorization": "private secret"},
            )
    assert response.json()["choices"][0]["message"] == "private paper"
    rows = list(map(json.loads, path.read_text().splitlines()))
    assert [r["event"] for r in rows] == ["sent", "response", "sent", "response"]
    assert len({r["physical_request_id"] for r in rows}) == 2
    assert (rows[1]["status"], rows[1]["input_tokens"]) == (429, None)
    assert (
        rows[3]["input_tokens"],
        rows[3]["cached_input_tokens"],
        rows[3]["uncached_input_tokens"],
        rows[3]["output_tokens"],
    ) == (31, 12, 19, 3)
    assert (
        rows[3]["gene"],
        rows[3]["pmid"],
        rows[3]["served_model"],
        rows[3]["response_id"],
    ) == ("KCNH2", "42", "served", "r2")
    assert rows[3]["provider_reported_cost"] == {"cost_in_usd_ticks": 125}
    assert "private" not in path.read_text()


def test_transport_failure_keeps_unmetered_attempt(tmp_path):
    def fail(request):
        raise httpx.ReadTimeout("timed out")

    ledger = tmp_path / "usage.jsonl"
    with (
        record_provider_usage(ledger),
        httpx.Client(transport=httpx.MockTransport(fail)) as client,
    ):
        with pytest.raises(httpx.ReadTimeout):
            client.post("https://example.test/v1/responses", json={"model": "test"})
    assert [json.loads(line)["event"] for line in ledger.read_text().splitlines()] == [
        "sent",
        "transport_error",
    ]


def test_missing_cache_is_unknown_and_anthropic_cache_is_additive():
    assert (
        usage_record({"usage": {"prompt_tokens": 23}})["uncached_input_tokens"] is None
    )
    usage = usage_record(
        {
            "usage": {
                "input_tokens": 3,
                "cache_read_input_tokens": 6,
                "cache_creation_input_tokens": 2,
                "output_tokens": 7,
            }
        }
    )
    assert (
        usage["input_tokens"],
        usage["uncached_input_tokens"],
        usage["cached_input_tokens"],
    ) == (11, 3, 6)
