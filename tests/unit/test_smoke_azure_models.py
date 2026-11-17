"""The Azure smoke script probes the vision model the way the figure reader calls it."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

import scripts.smoke_azure_models as smoke

REPLY = '{"ok": true, "answer": 7}'


@pytest.mark.parametrize(
    "configured, probed",
    [
        ("azure_ai/gpt-5.3-codex-1", "azure_ai/gpt-5.3-codex-1"),
        ("anthropic/claude-sonnet-4-6", None),
        ("gpt-4o", None),
    ],
)
def test_the_vision_model_is_probed_when_it_is_an_azure_deployment(
    monkeypatch, configured, probed
):
    monkeypatch.setattr(
        smoke,
        "get_settings",
        lambda: SimpleNamespace(get_vision_model=lambda: configured),
    )

    assert smoke._configured_vision_model() == probed


def test_the_vision_probe_sends_an_image_over_the_figure_readers_route(monkeypatch):
    calls: list[tuple[str, str, str]] = []

    def responses(data_url, model, prompt):
        calls.append(("responses_api", model, data_url[:22]))
        return REPLY

    def chat(data_url, model, prompt):
        calls.append(("chat_completions", model, data_url[:22]))
        return f"```json\n{REPLY}\n```"

    monkeypatch.setattr(smoke, "_call_responses_api", responses)
    monkeypatch.setattr(smoke, "_call_chat_completions", chat)

    ok, detail = smoke._smoke_vision("azure_ai/gpt-5.3-codex-1", attempts=1)
    assert ok and "route=responses_api" in detail
    ok, detail = smoke._smoke_vision("azure_ai/Kimi-K2.6-1", attempts=1)
    assert ok and "route=chat_completions" in detail
    assert calls == [
        ("responses_api", "azure_ai/gpt-5.3-codex-1", "data:image/png;base64,"),
        ("chat_completions", "azure_ai/Kimi-K2.6-1", "data:image/png;base64,"),
    ]


def test_a_vision_deployment_that_does_not_answer_fails_the_probe(monkeypatch):
    def missing(data_url, model, prompt):
        raise RuntimeError("Responses API returned 404: DeploymentNotFound")

    monkeypatch.setattr(smoke, "_call_responses_api", missing)

    ok, detail = smoke._smoke_vision("azure_ai/gpt-5.3-codex-1", attempts=2)

    assert not ok
    assert "DeploymentNotFound" in detail


def test_a_missing_vision_deployment_fails_the_run(monkeypatch, capsys):
    monkeypatch.setattr(
        smoke, "_configured_models", lambda include_final: ["azure_ai/gpt-5.4"]
    )
    monkeypatch.setattr(
        smoke, "_configured_vision_model", lambda: "azure_ai/gpt-5.3-codex-1"
    )
    monkeypatch.setattr(smoke, "_smoke_one", lambda model, **kwargs: (True, "fine"))
    monkeypatch.setattr(
        smoke, "_smoke_vision", lambda model, attempts: (False, "DeploymentNotFound")
    )

    assert smoke.main([]) == 1
    out = capsys.readouterr().out
    assert "OK azure_ai/gpt-5.4: fine" in out
    assert "FAIL azure_ai/gpt-5.3-codex-1 (vision): DeploymentNotFound" in out
    # Explicit models are probed as given, with no vision call.
    assert smoke.main(["azure_ai/gpt-5.4"]) == 0
    assert "(vision)" not in capsys.readouterr().out
