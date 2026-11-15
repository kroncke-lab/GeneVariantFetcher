"""``gvf extract`` checks the provider the way the gvf-run doctor resolves it.

The provider is MODEL_PROVIDER (or ``--model-provider``), else the provider of
the only configured API key, else Anthropic, and its credentials must be set
before the workflow starts. ``--email`` is the run's NCBI_EMAIL, so a ``.env``
without one still validates.
"""

from __future__ import annotations

import pytest
from typer.testing import CliRunner

import cli

PROVIDER_ENV = (
    "ANTHROPIC_API_KEY",
    "OPENAI_API_KEY",
    "AZURE_AI_API_KEY",
    "AZURE_AI_API_BASE",
    "MODEL_PROVIDER",
)
AZURE_BASE = "https://res.services.ai.azure.com/openai/v1"


@pytest.fixture
def workflow_calls(monkeypatch) -> list[dict]:
    calls: list[dict] = []
    monkeypatch.setattr(cli, "initialize_runtime", lambda: None)
    monkeypatch.setattr(
        cli,
        "automated_variant_extraction_workflow",
        lambda **kwargs: calls.append(kwargs) or {"success": True},
    )
    # The command writes --email into NCBI_EMAIL; monkeypatch restores it.
    monkeypatch.setenv("NCBI_EMAIL", "placeholder-restored@lab.test")
    # The command writes --model-provider into MODEL_PROVIDER as well. Setting
    # each variable before deleting it makes monkeypatch restore its original
    # state (absent or set) whatever the command leaves behind.
    for name in PROVIDER_ENV:
        monkeypatch.setenv(name, "")
        monkeypatch.delenv(name)
    return calls


def _extract(tmp_path, *extra: str):
    return CliRunner().invoke(
        cli.app,
        ["extract", "KCNH2", "--email", "me@lab.test", "--output", str(tmp_path)]
        + list(extra),
    )


def test_a_sole_openai_key_runs_without_choosing_a_provider(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")

    outcome = _extract(tmp_path)

    assert outcome.exit_code == 0, outcome.output
    assert len(workflow_calls) == 1


def test_an_explicit_provider_without_its_key_stops_naming_the_variable(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("MODEL_PROVIDER", "openai")
    monkeypatch.setenv("ANTHROPIC_API_KEY", "a-key")

    outcome = _extract(tmp_path)

    assert outcome.exit_code == 1
    assert "model provider openai needs OPENAI_API_KEY" in outcome.output
    assert "--model-provider" not in outcome.output  # an explicit choice stands
    assert workflow_calls == []


def test_several_non_default_keys_are_told_how_to_choose(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")
    monkeypatch.setenv("AZURE_AI_API_KEY", "z-key")
    monkeypatch.setenv("AZURE_AI_API_BASE", AZURE_BASE)

    outcome = _extract(tmp_path)

    assert outcome.exit_code == 1
    assert "needs ANTHROPIC_API_KEY" in outcome.output
    assert "--model-provider openai or azure" in outcome.output
    assert _extract(tmp_path, "--model-provider", "azure").exit_code == 0


def test_azure_needs_its_endpoint_as_well_as_its_key(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("AZURE_AI_API_KEY", "z-key")

    outcome = _extract(tmp_path, "--model-provider", "azure")

    assert outcome.exit_code == 1
    assert "AZURE_AI_API_BASE" in outcome.output
    assert workflow_calls == []


def test_an_unknown_provider_lists_the_accepted_names(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("MODEL_PROVIDER", "gemini")
    monkeypatch.setenv("ANTHROPIC_API_KEY", "a-key")

    outcome = _extract(tmp_path)

    assert outcome.exit_code == 1
    assert "MODEL_PROVIDER='gemini'" in outcome.output
    assert "anthropic, azure, azure_ai, openai" in outcome.output


def test_the_email_flag_stands_in_for_a_missing_ncbi_email(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.delenv("NCBI_EMAIL")
    monkeypatch.setenv("ANTHROPIC_API_KEY", "a-key")

    outcome = _extract(tmp_path)

    assert outcome.exit_code == 0, outcome.output
    assert workflow_calls[0]["email"] == "me@lab.test"
