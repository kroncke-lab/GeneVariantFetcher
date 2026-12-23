from utils.llm_utils import (
    build_reasoning_effort_kwargs,
    build_responses_reasoning_param,
    clamp_max_tokens,
)
import pytest


@pytest.mark.parametrize("model", ["azure_ai/gpt-6-astra", "azure_ai/grok-4.6"])
def test_new_reader_effort_is_sent_in_both_api_shapes(model):
    assert build_reasoning_effort_kwargs(model, "high") == {"reasoning_effort": "high"}
    assert build_responses_reasoning_param(model, "high") == {
        "reasoning": {"effort": "high"}
    }
    for unsupported in ("none", "minimal"):
        assert build_reasoning_effort_kwargs(model, unsupported) == {
            "reasoning_effort": "low"
        }
        assert build_responses_reasoning_param(model, unsupported) == {
            "reasoning": {"effort": "low"}
        }


def test_october_2026_deployments_are_routed_with_explicit_caps():
    # Without their own rows grok-4.7 matched the generic 15k "grok-4" cap and
    # gpt-6.1-sol fell to the 4000-token unknown-model default.
    assert clamp_max_tokens("azure_ai/grok-4.7", 60000, warn=False) == 32000
    assert clamp_max_tokens("azure_ai/grok-4.7", 20000, warn=False) == 20000
    assert clamp_max_tokens("azure_ai/gpt-6.1-sol", 128000, warn=False) == 64000
    assert clamp_max_tokens("azure_ai/gpt-6.1-sol", 32000, warn=False) == 32000
    # Effort reaches both API shapes.
    for model in ("azure_ai/grok-4.7", "azure_ai/gpt-6.1-sol"):
        assert build_reasoning_effort_kwargs(model, "medium") == {
            "reasoning_effort": "medium"
        }
        assert build_responses_reasoning_param(model, "medium") == {
            "reasoning": {"effort": "medium"}
        }
    # Grok 4.7 accepts minimal; Sol 6.1 starts at low like Astra.
    assert build_reasoning_effort_kwargs("azure_ai/grok-4.7", "minimal") == {
        "reasoning_effort": "minimal"
    }
    assert build_reasoning_effort_kwargs("azure_ai/gpt-6.1-sol", "minimal") == {
        "reasoning_effort": "low"
    }


def test_astra_does_not_fall_back_to_unknown_model_output_limit():
    assert clamp_max_tokens("azure_ai/gpt-6-astra", 32000, warn=False) == 32000
    assert clamp_max_tokens("azure_ai/gpt-6-astra", 128000, warn=False) == 64000


def test_grok46_output_policy_is_separate_from_older_grok():
    assert clamp_max_tokens("azure_ai/grok-4.6", 32000, warn=False) == 32000
    assert clamp_max_tokens("azure_ai/grok-4.6", 60000, warn=False) == 32000
    assert clamp_max_tokens("azure_ai/grok-4.3", 32000, warn=False) == 15000


def test_new_azure_deployments_have_large_output_budget():
    assert clamp_max_tokens("azure_ai/gpt-5.4", 60000, warn=False) == 15000
    assert clamp_max_tokens("azure_ai/DeepSeek-V4-Pro", 60000, warn=False) == 15000


def test_gpt5_and_grok43_families_have_large_output_budget():
    # gpt-5.5 was previously unrecognized and fell to the 4000 default.
    assert clamp_max_tokens("azure_ai/gpt-5.5", 60000, warn=False) == 15000
    # Generic gpt-5 fallback catches future gpt-5.x ids we have not enumerated.
    assert clamp_max_tokens("gpt-5.9", 60000, warn=False) == 15000
    # grok-4.3 is covered by both the explicit entry and the grok-4 substring.
    assert clamp_max_tokens("azure_ai/grok-4.3", 60000, warn=False) == 15000


def test_reasoning_effort_kwargs_gate():
    # OpenAI-style reasoning models get the param passed through.
    assert build_reasoning_effort_kwargs("azure_ai/gpt-5.5", "high") == {
        "reasoning_effort": "high"
    }
    assert build_reasoning_effort_kwargs("o3-mini", "low") == {
        "reasoning_effort": "low"
    }
    # Anthropic and older Grok retain their existing no-op effort behavior.
    assert build_reasoning_effort_kwargs("anthropic/claude-sonnet-4-6", "high") == {}
    assert build_reasoning_effort_kwargs("azure_ai/grok-4.3", "high") == {}
    # Falsy effort -> provider default (empty kwargs).
    assert build_reasoning_effort_kwargs("gpt-5.5", None) == {}


def test_responses_reasoning_param_gate():
    # Responses-API vision models (gpt-5 family) get a nested reasoning fragment.
    assert build_responses_reasoning_param("azure_ai/gpt-5.3-codex-1", "high") == {
        "reasoning": {"effort": "high"}
    }
    assert build_responses_reasoning_param("gpt-5.3-codex-1", "minimal") == {
        "reasoning": {"effort": "minimal"}
    }
    # Non-OpenAI model or no effort -> no fragment (body unchanged).
    assert build_responses_reasoning_param("azure_ai/grok-4.3", "high") == {}
    assert build_responses_reasoning_param("gpt-5.5", None) == {}


def test_azure_astra_62_responses_preserves_provider_max():
    assert build_responses_reasoning_param("azure_ai/gpt-6.2-astra", "max") == {
        "reasoning": {"effort": "max"}
    }
    with pytest.raises(ValueError, match="Unsupported Azure Astra"):
        build_responses_reasoning_param("gpt-6.2-astra", "ultra")
