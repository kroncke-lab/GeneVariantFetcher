"""The per-paper final check runs only when its model's provider has usable
credentials: set, and not an example value copied from the documentation."""

from __future__ import annotations

import pytest

import cli.gvf_run as gvf_run
from config.settings import reset_settings_cache

PROVIDER_ENV = (
    "ANTHROPIC_API_KEY",
    "OPENAI_API_KEY",
    "AZURE_AI_API_KEY",
    "AZURE_AI_API_BASE",
)
AZURE = {
    "AZURE_AI_API_KEY": "z-key",
    "AZURE_AI_API_BASE": "https://res.services.ai.azure.com/openai/v1",
}
EXAMPLE_BASE = "https://your-resource.services.ai.azure.com/openai/v1"


@pytest.mark.parametrize(
    ("model", "env", "reachable"),
    [
        ("azure_ai/gpt-5.6-sol", AZURE, True),
        ("azure/gpt-5.6-sol", AZURE, True),
        ("azure_ai/gpt-5.6-sol", {"AZURE_AI_API_KEY": "z-key"}, False),
        ("azure_ai/gpt-5.6-sol", {**AZURE, "AZURE_AI_API_BASE": EXAMPLE_BASE}, False),
        ("azure_ai/gpt-5.6-sol", {**AZURE, "AZURE_AI_API_BASE": "  "}, False),
        ("azure_ai/gpt-5.6-sol", {"ANTHROPIC_API_KEY": "a-key"}, False),
        # A bare deployment name is an Azure deployment, whatever its spelling.
        ("gpt-5.6-sol", AZURE, True),
        ("gpt-5.6-sol", {"OPENAI_API_KEY": "o-key"}, False),
        ("gpt-5.6-sol", {**AZURE, "AZURE_AI_API_BASE": EXAMPLE_BASE}, False),
        ("grok-4", {"ANTHROPIC_API_KEY": "a-key"}, False),
        ("anthropic/claude-sonnet-4-5", {"ANTHROPIC_API_KEY": "a-key"}, True),
        ("anthropic/claude-sonnet-4-5", {"OPENAI_API_KEY": "o-key"}, False),
        ("openai/gpt-4o", {"OPENAI_API_KEY": "o-key"}, True),
        ("openai/gpt-4o", {"AZURE_AI_API_KEY": "z-key"}, True),
        ("openai/gpt-4o", {"ANTHROPIC_API_KEY": "a-key"}, False),
        # No known provider: the check is attempted.
        ("some-vendor/model-x", {"ANTHROPIC_API_KEY": "a-key"}, True),
        # No provider key at all: nothing is reachable.
        ("azure_ai/gpt-5.6-sol", {}, False),
    ],
)
def test_final_check_reachability_follows_usable_credentials(
    monkeypatch, model, env, reachable
):
    for name in PROVIDER_ENV:
        monkeypatch.delenv(name, raising=False)
    for name, value in env.items():
        monkeypatch.setenv(name, value)
    reset_settings_cache()

    assert gvf_run._paper_check_reachable(model) is reachable
