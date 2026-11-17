"""``gvf extract`` checks the provider the way the gvf-run doctor resolves it.

The provider is MODEL_PROVIDER (or ``--model-provider``), else the provider of
the only configured API key, else Anthropic, and its credentials must be set
before the workflow starts. ``--email`` is the run's NCBI_EMAIL, so a ``.env``
without one still validates.

``gvf discover`` and ``python -m cli.automated_workflow`` run the same check
for the stages they run.
"""

from __future__ import annotations

import sys

import pytest
from typer.testing import CliRunner

import cli
import cli.automated_workflow as workflow
import cli.discover as discover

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
    assert (
        "model provider openai (set by MODEL_PROVIDER) needs OPENAI_API_KEY"
        in outcome.output
    )
    assert "--model-provider" not in outcome.output  # an explicit choice stands
    assert workflow_calls == []


def test_a_stage_pointed_at_an_unconfigured_provider_stops_before_the_workflow(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")
    monkeypatch.setenv("TABLE_ROUTER_MODEL", "azure_ai/Kimi-K2.6-1")

    outcome = _extract(tmp_path)

    assert outcome.exit_code == 1
    assert "Table router would fail at its first call" in outcome.output
    assert "TABLE_ROUTER_MODEL" in outcome.output
    assert workflow_calls == []


def test_only_the_stages_gvf_extract_runs_are_checked(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")
    # The figure reader and count recovery belong to gvf-run, and explicit
    # PMIDs skip Tier 2 filtering.
    monkeypatch.setenv("VISION_MODEL", "azure_ai/gpt-5.4")
    monkeypatch.setenv("COUNT_RECOVERY_ENABLED", "true")
    monkeypatch.setenv("COUNT_RECOVERY_MODEL", "azure_ai/gpt-5.6-sol")
    monkeypatch.setenv("TIER2_MODEL", "azure_ai/gpt-5.4")

    outcome = _extract(tmp_path, "--pmids", "12345")

    assert outcome.exit_code == 0, outcome.output
    assert len(workflow_calls) == 1
    refused = _extract(tmp_path)
    assert refused.exit_code == 1
    assert "Tier 2 relevance filter would fail" in refused.output


def test_llm_triage_on_an_unconfigured_provider_stops_gvf_extract(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")
    triage = ["--extraction-top-n", "10", "--extraction-triage-mode", "llm"]

    outcome = _extract(
        tmp_path, *triage, "--extraction-triage-model", "azure_ai/gpt-5.4"
    )

    assert outcome.exit_code == 1
    assert "Extraction triage (priority pass) would fail" in outcome.output
    assert _extract(tmp_path, *triage).exit_code == 0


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


# ---------------------------------------------------------------------------
# gvf discover: only the Tier 2 relevance filter calls a model
# ---------------------------------------------------------------------------


@pytest.fixture
def discover_calls(tmp_path, monkeypatch, workflow_calls) -> list[dict]:
    calls: list[dict] = []
    monkeypatch.setattr(discover, "initialize_runtime", lambda: None)
    monkeypatch.setattr(discover, "setup_logging", lambda **kwargs: None)
    monkeypatch.setattr(
        discover,
        "run_discover",
        lambda **kwargs: calls.append(kwargs) or tmp_path / "KCNH2_discover.csv",
    )
    return calls


def _discover(tmp_path):
    return CliRunner().invoke(
        cli.app,
        ["discover", "KCNH2", "--email", "me@lab.test", "--output", str(tmp_path)],
    )


def test_discover_runs_on_a_sole_configured_provider(
    tmp_path, monkeypatch, discover_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")

    outcome = _discover(tmp_path)

    assert outcome.exit_code == 0, outcome.output
    assert len(discover_calls) == 1


def test_discover_refuses_an_azure_key_without_its_endpoint(
    tmp_path, monkeypatch, discover_calls
):
    monkeypatch.setenv("AZURE_AI_API_KEY", "z-key")

    outcome = _discover(tmp_path)

    assert outcome.exit_code == 1
    assert "AZURE_AI_API_BASE" in outcome.output
    assert discover_calls == []


def test_discover_refuses_a_placeholder_key(tmp_path, monkeypatch, discover_calls):
    monkeypatch.setenv("ANTHROPIC_API_KEY", "your-anthropic-api-key")

    outcome = _discover(tmp_path)

    assert outcome.exit_code == 1
    assert "ANTHROPIC_API_KEY" in outcome.output
    assert discover_calls == []


def test_discover_checks_the_filter_stage_and_no_extraction_stage(
    tmp_path, monkeypatch, discover_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")
    # Extraction and the table router never run in discovery.
    monkeypatch.setenv("TIER3_MODELS", "azure_ai/gpt-5.6-sol")
    monkeypatch.setenv("TABLE_ROUTER_MODEL", "azure_ai/Kimi-K2.6-1")

    outcome = _discover(tmp_path)

    assert outcome.exit_code == 0, outcome.output
    assert len(discover_calls) == 1
    monkeypatch.setenv("TIER2_MODEL", "azure_ai/gpt-5.4")
    refused = _discover(tmp_path)
    assert refused.exit_code == 1
    assert "Tier 2 relevance filter would fail" in refused.output
    assert len(discover_calls) == 1


# ---------------------------------------------------------------------------
# python -m cli.automated_workflow: the stages gvf extract runs
# ---------------------------------------------------------------------------


def _module_entry_point(tmp_path, monkeypatch, workflow_calls) -> int:
    monkeypatch.setattr(workflow, "initialize_runtime", lambda: None)
    monkeypatch.setattr(workflow, "setup_logging", lambda **kwargs: None)
    monkeypatch.setattr(
        workflow,
        "automated_variant_extraction_workflow",
        lambda **kwargs: workflow_calls.append(kwargs) or {"success": True},
    )
    monkeypatch.setattr(
        sys,
        "argv",
        ["automated_workflow", "KCNH2", "--email", "me@lab.test"]
        + ["--output", str(tmp_path), "--tier-threshold", "1"],
    )
    with pytest.raises(SystemExit) as exc:
        workflow.main()
    return exc.value.code


def test_the_module_entry_point_runs_on_a_sole_configured_provider(
    tmp_path, monkeypatch, workflow_calls
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")

    assert _module_entry_point(tmp_path, monkeypatch, workflow_calls) == 0
    assert len(workflow_calls) == 1


def test_the_module_entry_point_refuses_an_azure_key_without_its_endpoint(
    tmp_path, monkeypatch, workflow_calls, caplog
):
    monkeypatch.setenv("AZURE_AI_API_KEY", "z-key")

    with caplog.at_level("ERROR"):
        code = _module_entry_point(tmp_path, monkeypatch, workflow_calls)

    assert code == 1
    assert "AZURE_AI_API_BASE" in caplog.text
    assert workflow_calls == []


def test_the_module_entry_point_checks_the_extraction_stages(
    tmp_path, monkeypatch, workflow_calls, caplog
):
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")
    monkeypatch.setenv("AZURE_AI_API_KEY", "z-key")
    monkeypatch.setenv("AZURE_AI_API_BASE", AZURE_BASE)

    with caplog.at_level("ERROR"):
        code = _module_entry_point(tmp_path, monkeypatch, workflow_calls)

    # It has no --model-provider flag, so the hint names the variable.
    assert code == 1
    assert "needs ANTHROPIC_API_KEY" in caplog.text
    assert "set MODEL_PROVIDER to openai or azure" in caplog.text
    assert workflow_calls == []
