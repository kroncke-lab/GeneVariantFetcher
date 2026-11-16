"""Provider selection and per-stage default models in ``config.settings``.

A collaborator with one provider key and no ``MODEL_PROVIDER`` must get that
provider for every stage; an explicit ``MODEL_PROVIDER`` is never switched; and
an owner-style configuration that names its stage models resolves exactly as it
did before provider selection existed (the expected values below are what the
previous resolver returned for the same configuration).
"""

from __future__ import annotations

import logging
import os
import re
from pathlib import Path

import pytest

from config.settings import Settings, get_settings, model_provider_for
from utils import bootstrap

REPO = Path(__file__).resolve().parents[2]
PROVIDER_ENV = (
    "ANTHROPIC_API_KEY",
    "OPENAI_API_KEY",
    "AZURE_AI_API_KEY",
    "AZURE_AI_API_BASE",
    "MODEL_PROVIDER",
)
AZURE_BASE = "https://res.services.ai.azure.com/openai/v1"


def _settings(monkeypatch, **env: str) -> Settings:
    for name in PROVIDER_ENV:
        monkeypatch.delenv(name, raising=False)
    for name, value in env.items():
        monkeypatch.setenv(name, value)
    return Settings(_env_file=None)


def _stage_models(settings: Settings) -> list[str]:
    return [
        settings.get_tier2_model(),
        *settings.get_tier3_models(),
        *settings.get_tier3_adjudicator_models(),
        settings.get_table_router_model(),
        settings.get_vision_model(),
        settings.get_count_recovery_model(),
        settings.get_full_coverage_model(),
    ]


@pytest.mark.parametrize(
    "env, provider",
    [
        ({"ANTHROPIC_API_KEY": "a-key"}, "anthropic"),
        ({"OPENAI_API_KEY": "o-key"}, "openai"),
        ({"AZURE_AI_API_KEY": "z-key", "AZURE_AI_API_BASE": AZURE_BASE}, "azure"),
    ],
)
def test_a_sole_key_selects_its_provider_for_every_stage(monkeypatch, env, provider):
    settings = _settings(monkeypatch, **env)

    assert settings.model_provider == provider
    assert settings.model_provider_reason == "sole_credential"
    assert settings.missing_provider_credentials(provider) == []
    for model in _stage_models(settings):
        assert model_provider_for(model) == provider, model


SINGLE_KEY = {
    "anthropic": {"ANTHROPIC_API_KEY": "a-key"},
    "openai": {"OPENAI_API_KEY": "o-key"},
    "azure": {"AZURE_AI_API_KEY": "z-key", "AZURE_AI_API_BASE": AZURE_BASE},
}


@pytest.mark.parametrize("provider", sorted(SINGLE_KEY))
def test_a_single_key_named_by_model_provider_serves_every_stage(monkeypatch, provider):
    settings = _settings(monkeypatch, MODEL_PROVIDER=provider, **SINGLE_KEY[provider])

    assert settings.model_provider_reason == "explicit"
    for model in _stage_models(settings):
        assert model_provider_for(model) == provider, model


def test_openai_stage_defaults_use_the_shipped_openai_models(monkeypatch):
    settings = _settings(monkeypatch, OPENAI_API_KEY="o-key")

    assert settings.get_tier2_model() == "gpt-4o-mini"
    assert settings.get_tier3_models() == ["gpt-4o-mini", "gpt-4o"]
    assert settings.get_tier3_adjudicator_models() == ["gpt-4o"]
    assert settings.get_table_router_model() == "gpt-4o-mini"
    assert settings.get_vision_model() == "gpt-4o"
    assert settings.get_count_recovery_model() == "gpt-4o"
    assert settings.get_full_coverage_model() == "gpt-4o-mini"


def test_an_explicit_provider_is_kept_even_without_its_key(monkeypatch):
    settings = _settings(monkeypatch, MODEL_PROVIDER="openai", ANTHROPIC_API_KEY="a")

    assert settings.model_provider == "openai"
    assert settings.model_provider_reason == "explicit"
    assert settings.missing_provider_credentials("openai") == ["OPENAI_API_KEY"]
    # Nothing falls back to the provider whose key happens to be configured.
    assert settings.get_tier3_models() == ["gpt-4o-mini", "gpt-4o"]
    assert settings.get_table_router_model() == "gpt-4o-mini"


def test_azure_needs_its_endpoint_as_well_as_its_key(monkeypatch):
    settings = _settings(monkeypatch, AZURE_AI_API_KEY="z-key")

    assert settings.model_provider == "azure"
    assert settings.missing_provider_credentials("azure") == ["AZURE_AI_API_BASE"]


def test_several_keys_without_a_provider_keep_the_anthropic_default(monkeypatch):
    settings = _settings(monkeypatch, ANTHROPIC_API_KEY="a", OPENAI_API_KEY="o")

    assert settings.model_provider == "anthropic"
    assert settings.model_provider_reason == "default"


def test_several_non_anthropic_keys_leave_the_default_without_its_key(monkeypatch):
    settings = _settings(
        monkeypatch,
        OPENAI_API_KEY="o",
        AZURE_AI_API_KEY="z",
        AZURE_AI_API_BASE=AZURE_BASE,
    )

    assert settings.model_provider == "anthropic"
    assert settings.model_provider_reason == "default"
    assert settings.configured_model_providers() == ["openai", "azure"]
    assert settings.missing_provider_credentials("anthropic") == ["ANTHROPIC_API_KEY"]


def test_an_empty_model_provider_counts_as_unset(monkeypatch):
    settings = _settings(monkeypatch, MODEL_PROVIDER="", OPENAI_API_KEY="o-key")

    assert settings.model_provider == "openai"
    assert settings.model_provider_reason == "sole_credential"


def test_a_placeholder_key_does_not_count_as_configured(monkeypatch):
    settings = _settings(
        monkeypatch, OPENAI_API_KEY="your_api_key", ANTHROPIC_API_KEY="a-key"
    )

    assert settings.configured_model_providers() == ["anthropic"]
    assert settings.model_provider == "anthropic"
    assert settings.model_provider_reason == "sole_credential"


def test_the_documented_example_values_are_placeholders(monkeypatch):
    monkeypatch.setenv("NCBI_EMAIL", "you@example.org")

    with pytest.raises(ValueError, match="placeholder values") as excinfo:
        _settings(monkeypatch, ANTHROPIC_API_KEY="your-anthropic-key")

    assert "NCBI_EMAIL" in str(excinfo.value)
    assert "ANTHROPIC_API_KEY" in str(excinfo.value)


def test_the_azure_ai_spelling_selects_azure_and_is_kept(monkeypatch):
    settings = _settings(
        monkeypatch,
        MODEL_PROVIDER="azure_ai",
        AZURE_AI_API_KEY="z",
        AZURE_AI_API_BASE=AZURE_BASE,
    )

    assert settings.model_provider == "azure_ai"
    assert settings.selected_model_provider() == "azure"
    assert settings.get_tier3_models() == ["azure_ai/grok-4.3"]


def test_explicit_stage_models_still_win_over_the_selected_provider(monkeypatch):
    settings = _settings(
        monkeypatch,
        OPENAI_API_KEY="o-key",
        TABLE_ROUTER_MODEL="azure_ai/Kimi-K2.6-1",
        TIER3_ADJUDICATOR_MODELS="anthropic/claude-sonnet-4-6",
        VISION_MODEL="azure_ai/gpt-5.6-sol",
        COUNT_RECOVERY_MODEL="azure_ai/gpt-5.6-luna",
    )

    assert settings.get_table_router_model() == "azure_ai/Kimi-K2.6-1"
    assert settings.get_tier3_adjudicator_models() == ["anthropic/claude-sonnet-4-6"]
    assert settings.get_vision_model() == "azure_ai/gpt-5.6-sol"
    assert settings.get_count_recovery_model() == "azure_ai/gpt-5.6-luna"


def test_the_full_coverage_walk_keeps_its_azure_deployment(monkeypatch):
    settings = _settings(
        monkeypatch,
        MODEL_PROVIDER="azure",
        AZURE_AI_API_KEY="z",
        AZURE_AI_API_BASE=AZURE_BASE,
    )
    assert settings.get_full_coverage_model() == "azure_ai/gpt-5.4"

    anthropic = _settings(monkeypatch, ANTHROPIC_API_KEY="a-key")
    assert anthropic.get_full_coverage_model() == "anthropic/claude-sonnet-4-6"


@pytest.mark.parametrize("provider", ["azure", ""])
def test_the_walk_and_vision_use_the_gpt54_deployment_tier2_names(
    monkeypatch, provider
):
    settings = _settings(
        monkeypatch,
        MODEL_PROVIDER=provider,
        AZURE_AI_API_KEY="z",
        AZURE_AI_API_BASE=AZURE_BASE,
        AZURE_DEPLOYMENT_GPT54="my-gpt54",
    )

    assert settings.get_tier2_model() == "azure_ai/my-gpt54"
    assert settings.get_full_coverage_model() == settings.get_tier2_model()
    if not provider:  # a sole Azure key: no earlier vision default to keep
        assert settings.get_vision_model() == "azure_ai/my-gpt54"


def test_an_azure_key_without_its_endpoint_is_not_a_configured_provider(
    monkeypatch,
):
    both = _settings(monkeypatch, OPENAI_API_KEY="o-key", AZURE_AI_API_KEY="z-key")
    assert both.configured_model_providers() == ["openai"]
    assert (both.model_provider, both.model_provider_reason) == (
        "openai",
        "sole_credential",
    )

    # Alone, the key still selects Azure, so the doctor names the endpoint.
    alone = _settings(monkeypatch, AZURE_AI_API_KEY="z-key")
    assert alone.configured_model_providers() == []
    assert alone.model_provider == "azure"
    assert alone.missing_provider_credentials("azure") == ["AZURE_AI_API_BASE"]


def test_the_documented_azure_endpoint_example_is_a_placeholder(monkeypatch):
    for base in (
        "https://your-resource.services.ai.azure.com",
        "https://your-resource.services.ai.azure.com/openai/v1",
    ):
        settings = _settings(monkeypatch, AZURE_AI_API_KEY="z", AZURE_AI_API_BASE=base)
        assert settings.missing_provider_credentials("azure") == ["AZURE_AI_API_BASE"]
        assert settings.configured_model_providers() == []


# Example values the setup docs show for these variables, wherever they appear.
DOCUMENTED_EXAMPLES = (".env.example", "docs/QUICKSTART.md", "docs/API_KEYS.md")
EXAMPLE_ASSIGNMENT = re.compile(
    r"\b(NCBI_EMAIL|ANTHROPIC_API_KEY|OPENAI_API_KEY|AZURE_AI_API_KEY"
    r"|AZURE_AI_API_BASE)=([^\s`'\"]+)"
)


@pytest.mark.parametrize("relative", DOCUMENTED_EXAMPLES)
def test_every_documented_credential_example_counts_as_unset(relative):
    text = (REPO / relative).read_text(encoding="utf-8")
    examples = EXAMPLE_ASSIGNMENT.findall(text)

    assert examples, relative
    for name, value in examples:
        assert Settings._is_placeholder(value), (relative, name, value)


def test_every_documented_email_flag_example_counts_as_unset():
    for relative in ("README.md", "docs/QUICKSTART.md", "docs/API_KEYS.md"):
        text = (REPO / relative).read_text(encoding="utf-8")
        for value in re.findall(r"--email ([^\s`'\"]+@[^\s`'\"]+)", text):
            assert Settings._is_placeholder(value), (relative, value)


def test_get_settings_sees_the_extra_env_file_like_every_entry_point(
    monkeypatch, tmp_path
):
    """A standalone script and gvf-run select the same provider."""
    extra = tmp_path / "extra.env"
    extra.write_text("ANTHROPIC_API_KEY=extra-file-key\n", encoding="utf-8")
    for name in PROVIDER_ENV:
        monkeypatch.setenv(name, "")  # restored at teardown, whatever is loaded
        monkeypatch.delenv(name)
    monkeypatch.setenv("OPENAI_API_KEY", "o-key")
    monkeypatch.setenv("GVF_EXTRA_ENV_FILE", str(extra))
    monkeypatch.setattr(bootstrap, "_BOOTSTRAPPED", False)
    get_settings.cache_clear()

    settings = get_settings()

    assert (settings.model_provider, settings.model_provider_reason) == (
        "anthropic",
        "default",
    )
    assert os.environ["ANTHROPIC_API_KEY"] == "extra-file-key"  # LiteLLM sees it


def test_the_retired_azure_api_version_setting_is_reported(monkeypatch, caplog):
    monkeypatch.setenv("AZURE_AI_API_VERSION", "2024-08-01-preview")

    with caplog.at_level(logging.WARNING, logger="config.settings"):
        _settings(monkeypatch, ANTHROPIC_API_KEY="a-key")

    assert "AZURE_AI_API_VERSION is deprecated" in caplog.text


# ---------------------------------------------------------------------------
# Owner-style explicit configuration: identical before and after.
# ---------------------------------------------------------------------------

_KEYS = {
    "ANTHROPIC_API_KEY": "a-key",
    "AZURE_AI_API_KEY": "z-key",
    "AZURE_AI_API_BASE": AZURE_BASE,
}
_OWNER_ROUTING = {
    "MODEL_PROVIDER": "azure",
    "AZURE_DEPLOYMENT_GPT54": "gpt-5.4",
    "AZURE_DEPLOYMENT_KIMI": "Kimi-K2.6-1",
    "AZURE_DEPLOYMENT_GROK": "grok-4.3",
    "AZURE_DEPLOYMENT_DEEPSEEK": "DeepSeek-V4-Pro",
    "AZURE_DEPLOYMENT_GPT56_SOL": "gpt-5.6-sol",
    "TIER2_MODEL": "azure_ai/gpt-5.6-luna",
    "TABLE_ROUTER_MODEL": "azure_ai/Kimi-K2.6-1",
    "TIER3_MODELS": "azure_ai/grok-4.3",
    "TIER3_ADJUDICATOR_MODELS": "azure_ai/gpt-5.6-sol",
    "VISION_MODEL": "azure_ai/gpt-5.6-sol",
    "COUNT_RECOVERY_MODEL": "azure_ai/gpt-5.6-luna",
    "PAPER_FINAL_CHECK_MODEL": "azure_ai/gpt-5.6-sol",
    "EARLY_DEBATE_MODELS": (
        "azure_ai/gpt-5.4,azure_ai/DeepSeek-V4-Pro,azure_ai/Kimi-K2.6-1"
    ),
    "FINAL_ADJUDICATOR_MODELS": "anthropic/claude-sonnet-5",
    "FINAL_ARBITER_MODEL": "anthropic/claude-opus-4-8",
}
_DEBATE = ["azure_ai/gpt-5.4", "azure_ai/DeepSeek-V4-Pro", "azure_ai/Kimi-K2.6-1"]
# The full-coverage walk's default was azure_ai/gpt-5.4 for every provider.
_WALK = {"get_full_coverage_model": "azure_ai/gpt-5.4"}
_ANTHROPIC_DEFAULTS = {
    "get_tier2_model": "anthropic/claude-haiku-4-5-20251001",
    "get_tier3_models": ["anthropic/claude-sonnet-4-6", "anthropic/claude-opus-4-7"],
    "get_tier3_adjudicator_models": ["anthropic/claude-sonnet-4-6"],
    "get_table_router_model": "anthropic/claude-haiku-4-5-20251001",
    "get_vision_model": "anthropic/claude-sonnet-4-6",
    "get_count_recovery_model": "anthropic/claude-opus-4-8",
    "get_paper_final_check_model": "azure_ai/gpt-5.6-sol",
    "get_final_adjudicator_models": ["anthropic/claude-sonnet-5"],
    "get_final_arbiter_model": "anthropic/claude-opus-4-8",
    "get_early_debate_models": _DEBATE,
    "get_requests_per_minute": 1000,
    "get_max_workers": 20,
    **_WALK,
}
_OPENAI_WITH_EVERY_KEY = {
    "get_tier2_model": "gpt-4o-mini",
    "get_tier3_models": ["gpt-4o-mini", "gpt-4o"],
    "get_tier3_adjudicator_models": ["anthropic/claude-sonnet-4-6"],
    "get_table_router_model": "azure_ai/Kimi-K2.6-1",
    "get_vision_model": "azure_ai/gpt-5.3-codex-1",
    "get_count_recovery_model": "azure_ai/gpt-5.6-sol",
    "get_paper_final_check_model": "azure_ai/gpt-5.6-sol",
    "get_final_adjudicator_models": ["anthropic/claude-sonnet-5"],
    "get_final_arbiter_model": "anthropic/claude-opus-4-8",
    "get_early_debate_models": _DEBATE,
    "get_requests_per_minute": 50,
    "get_max_workers": 3,
    **_WALK,
}
OWNER_STYLE_CONFIGS = {
    "azure_with_every_stage_named": (
        {**_KEYS, **_OWNER_ROUTING},
        {
            "get_tier2_model": "azure_ai/gpt-5.6-luna",
            "get_tier3_models": ["azure_ai/grok-4.3"],
            "get_tier3_adjudicator_models": ["azure_ai/gpt-5.6-sol"],
            "get_table_router_model": "azure_ai/Kimi-K2.6-1",
            "get_vision_model": "azure_ai/gpt-5.6-sol",
            "get_count_recovery_model": "azure_ai/gpt-5.6-luna",
            "get_paper_final_check_model": "azure_ai/gpt-5.6-sol",
            "get_final_adjudicator_models": ["anthropic/claude-sonnet-5"],
            "get_final_arbiter_model": "anthropic/claude-opus-4-8",
            "get_early_debate_models": _DEBATE,
            "get_requests_per_minute": 50,
            "get_max_workers": 3,
            **_WALK,
        },
    ),
    "azure_with_deployments_only": (
        {
            **_KEYS,
            "MODEL_PROVIDER": "azure",
            "AZURE_DEPLOYMENT_GPT54": "gpt-5.4",
            "AZURE_DEPLOYMENT_KIMI": "Kimi-K2.6-1",
            "AZURE_DEPLOYMENT_GROK": "grok-4.3",
            "AZURE_DEPLOYMENT_GPT56_SOL": "gpt-5.6-sol",
        },
        {
            "get_tier2_model": "azure_ai/gpt-5.4",
            "get_tier3_models": ["azure_ai/grok-4.3"],
            "get_tier3_adjudicator_models": ["azure_ai/gpt-5.4"],
            "get_table_router_model": "azure_ai/Kimi-K2.6-1",
            "get_vision_model": "azure_ai/gpt-5.3-codex-1",
            "get_count_recovery_model": "azure_ai/gpt-5.6-sol",
            "get_paper_final_check_model": "azure_ai/gpt-5.6-sol",
            "get_final_adjudicator_models": ["anthropic/claude-sonnet-5"],
            "get_final_arbiter_model": "anthropic/claude-opus-4-8",
            "get_early_debate_models": _DEBATE,
            "get_requests_per_minute": 50,
            "get_max_workers": 3,
            **_WALK,
        },
    ),
    "explicit_anthropic": (
        {**_KEYS, "MODEL_PROVIDER": "anthropic"},
        _ANTHROPIC_DEFAULTS,
    ),
    "provider_unset_with_two_keys": (dict(_KEYS), _ANTHROPIC_DEFAULTS),
    "explicit_openai_with_every_key": (
        {**_KEYS, "OPENAI_API_KEY": "o-key", "MODEL_PROVIDER": "openai"},
        _OPENAI_WITH_EVERY_KEY,
    ),
}


@pytest.mark.parametrize("name", sorted(OWNER_STYLE_CONFIGS))
def test_owner_style_configuration_resolves_as_before(monkeypatch, name):
    env, expected = OWNER_STYLE_CONFIGS[name]
    settings = _settings(monkeypatch, **env)

    resolved = {resolver: getattr(settings, resolver)() for resolver in expected}

    assert resolved == expected
