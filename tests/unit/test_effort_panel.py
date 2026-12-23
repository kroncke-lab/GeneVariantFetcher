import json
from pathlib import Path
from unittest.mock import Mock

import pytest

from benchmarks.codex_paper_eval import effort_panel


def receipt(root, i, error, response=None):
    d = root / "low" / "receipts" / "123" / f"attempt-{i}"
    d.mkdir(parents=True)
    (d / "request.json").write_text(json.dumps({"max_output_tokens": 32000}))
    (d / "error.json").write_text(json.dumps(error))
    if response:
        (d / "response.json").write_text(json.dumps(response))


def run(root, allowance=0):
    return effort_panel.worker(None, root, {"pmid": "123"}, "low", "", "", allowance)


def test_only_transient_failures_can_resume(tmp_path, monkeypatch):
    send = Mock()
    monkeypatch.setattr(effort_panel.azure, "extract", send)
    monkeypatch.setattr(effort_panel.time, "sleep", lambda _: None)
    for i in range(4):
        receipt(tmp_path, i, {"error_type": "RateLimitError", "status_code": 429})
    assert run(tmp_path) == "transient retries exhausted"
    send.assert_not_called()
    assert run(tmp_path, 1) == "completed"
    send.assert_called_once()


@pytest.mark.parametrize(
    "payload,expected,cap",
    [
        (
            {
                "status": "incomplete",
                "incomplete_details": {"reason": "max_output_tokens"},
            },
            "completed",
            96000,
        ),
        (
            {
                "status": "incomplete",
                "incomplete_details": {"reason": "content_filter"},
            },
            "incomplete: content_filter",
            None,
        ),
        (
            {"status": "completed"},
            "validation failure (provider response retained)",
            None,
        ),
    ],
)
def test_resumes_preserve_unusable_provider_output(
    tmp_path, monkeypatch, payload, expected, cap
):
    receipt(tmp_path, 1, {"error_type": "ValueError"}, payload)
    send = Mock()
    monkeypatch.setattr(effort_panel.azure, "extract", send)
    assert run(tmp_path, 3) == expected
    if cap:
        assert send.call_args.args[-1].max_output_tokens == cap
    else:
        send.assert_not_called()
