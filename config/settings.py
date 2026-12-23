"""Validated configuration for the Gene Variant Fetcher pipeline."""

import logging
import os
from functools import lru_cache
from pathlib import Path
from typing import ClassVar, List, Optional, Union

from pydantic import AliasChoices, Field, PrivateAttr, field_validator, model_validator
from pydantic_settings import BaseSettings, SettingsConfigDict

from config.constants import (
    SCANNER_MAX_HINTS,
    SCANNER_MERGE_MIN_CONFIDENCE,
    TEXT_TRUNCATION_MAX_CHARS,
)

_ENV_PATH = Path(__file__).resolve().parent.parent / ".env"
logger = logging.getLogger(__name__)


# Default Anthropic model strings. Used by the get_*_model() helpers when
# MODEL_PROVIDER=anthropic and the user has not set the per-tier env var.
# All routed through LiteLLM, which understands the "anthropic/" prefix.
ANTHROPIC_HAIKU_MODEL_ID = "claude-haiku-4-5-20251001"
ANTHROPIC_TIER2_DEFAULT = f"anthropic/{ANTHROPIC_HAIKU_MODEL_ID}"
ANTHROPIC_TIER3_DEFAULT = "anthropic/claude-sonnet-4-6,anthropic/claude-opus-4-7"
ANTHROPIC_TABLE_ROUTER_DEFAULT = f"anthropic/{ANTHROPIC_HAIKU_MODEL_ID}"
ANTHROPIC_VISION_DEFAULT = "anthropic/claude-sonnet-4-6"
FINAL_ADJUDICATOR_DEFAULT = "anthropic/claude-sonnet-5"
FINAL_ARBITER_DEFAULT = "anthropic/claude-opus-4-8"

# Azure-first staging defaults. These are deployment names on the active Azure
# AI Foundry endpoint, not base model names. Per-tier env vars still win.
AZURE_TIER2_DEFAULT = "gpt-5.4"
AZURE_TABLE_ROUTER_DEFAULT = "Kimi-K2.6-1"
AZURE_TIER3_DEFAULT = "grok-4.3"
AZURE_PAPER_FINAL_CHECK_DEFAULT = "gpt-5.6-sol"
AZURE_DEEPSEEK_DEFAULT = "DeepSeek-V4-Pro"

# OpenAI defaults for the stages whose generic field default names another
# provider. They reuse the OpenAI models the Tier 2/Tier 3 fields already ship
# (gpt-4o-mini, gpt-4o): the cheap model classifies tables, the stronger one
# adjudicates, reads figures and recovers counts. Per-stage env vars still win.
OPENAI_TABLE_ROUTER_DEFAULT = "gpt-4o-mini"
OPENAI_ADJUDICATOR_DEFAULT = "gpt-4o"
OPENAI_VISION_DEFAULT = "gpt-4o"
OPENAI_COUNT_RECOVERY_DEFAULT = "gpt-4o"

# Model providers and the variables that must be set to call each one. Azure
# AI Foundry also needs its endpoint.
PROVIDER_CREDENTIAL_ENV: dict[str, tuple[str, ...]] = {
    "anthropic": ("ANTHROPIC_API_KEY",),
    "openai": ("OPENAI_API_KEY",),
    "azure": ("AZURE_AI_API_KEY", "AZURE_AI_API_BASE"),
}
DEFAULT_MODEL_PROVIDER = "anthropic"
# Accepted MODEL_PROVIDER spellings and the provider each one selects.
MODEL_PROVIDER_ALIASES = {
    "anthropic": "anthropic",
    "openai": "openai",
    "azure": "azure",
    "azure_ai": "azure",
}

# Tier-model env var names. Used to decide whether the user explicitly set
# a tier model (in which case --model-provider does not override it) vs.
# left it at the field default.
_TIER_ENV_VARS = {
    "tier2_model": "TIER2_MODEL",
    "tier3_models": "TIER3_MODELS",
    "tier3_adjudicator_models": "TIER3_ADJUDICATOR_MODELS",
    "table_router_model": "TABLE_ROUTER_MODEL",
    "vision_model": "VISION_MODEL",
    "paper_final_check_model": "PAPER_FINAL_CHECK_MODEL",
    "count_recovery_model": "COUNT_RECOVERY_MODEL",
}


def model_provider_for(model: str) -> Optional[str]:
    """The provider whose credentials a LiteLLM model string needs, if known."""
    name = (model or "").strip().lower()
    if name.startswith(("azure_ai/", "azure/")):
        return "azure"
    if name.startswith("anthropic/") or "claude" in name:
        return "anthropic"
    if name.startswith(("openai/", "gpt-")):
        return "openai"
    return None


class Settings(BaseSettings):
    """Centralized application settings loaded from environment variables."""

    _DEPRECATED_NOOP_SETTINGS: ClassVar[dict[str, tuple[str, str]]] = {
        "gemini_api_key": (
            "GEMINI_API_KEY",
            "GVF model routing does not read this Settings field; provider libraries may still read the environment variable directly",
        ),
        "azure_deployment_gpt5_codex": (
            "AZURE_DEPLOYMENT_GPT5_CODEX",
            "use the stage-specific model/deployment variables documented in .env.example",
        ),
        "azure_ai_api_version": (
            "AZURE_AI_API_VERSION",
            "remove it from .env",
        ),
        "tier1_model": (
            "TIER1_MODEL",
            "Tier 1 is heuristic; configure TIER2_MODEL for LLM classification",
        ),
        "enable_tier3": (
            "ENABLE_TIER3",
            "this flag does not gate extraction; select the intended extraction command/stages instead",
        ),
        "tier1_use_llm": (
            "TIER1_USE_LLM",
            "Tier 1 is heuristic; configure Tier 2 for LLM classification",
        ),
    }
    _DEPRECATED_EXTRACTION_SETTINGS: ClassVar[dict[str, tuple[str, object, str]]] = {
        "extraction_max_chars": (
            "EXTRACTION_MAX_CHARS",
            TEXT_TRUNCATION_MAX_CHARS,
            "config.constants.TEXT_TRUNCATION_MAX_CHARS",
        ),
        "scanner_merge_confidence": (
            "SCANNER_MERGE_CONFIDENCE",
            SCANNER_MERGE_MIN_CONFIDENCE,
            "config.constants.SCANNER_MERGE_MIN_CONFIDENCE",
        ),
        "scanner_max_hints": (
            "SCANNER_MAX_HINTS",
            SCANNER_MAX_HINTS,
            "config.constants.SCANNER_MAX_HINTS",
        ),
    }

    # API Keys - all loaded from .env file
    openai_api_key: Optional[str] = Field(
        default=None, validation_alias="OPENAI_API_KEY"
    )
    anthropic_api_key: Optional[str] = Field(
        default=None, validation_alias="ANTHROPIC_API_KEY"
    )
    gemini_api_key: Optional[str] = Field(
        default=None,
        validation_alias="GEMINI_API_KEY",
        description=(
            "Deprecated no-op: GVF model routing does not read this field; "
            "setting it only logs a warning"
        ),
    )
    ncbi_email: Optional[str] = Field(default=None, validation_alias="NCBI_EMAIL")
    ncbi_api_key: Optional[str] = Field(default=None, validation_alias="NCBI_API_KEY")
    elsevier_api_key: Optional[str] = Field(
        default=None, validation_alias="ELSEVIER_API_KEY"
    )
    elsevier_insttoken: Optional[str] = Field(
        default=None,
        validation_alias="ELSEVIER_INSTTOKEN",
        description="Elsevier institution token for subscription access",
    )
    wiley_api_key: Optional[str] = Field(default=None, validation_alias="WILEY_API_KEY")
    springer_api_key: Optional[str] = Field(
        default=None, validation_alias="SPRINGER_API_KEY"
    )

    # Azure AI Foundry integration. A single resource can host multiple
    # deployments accessed via LiteLLM model strings like "azure_ai/<deployment>".
    # LiteLLM reads AZURE_AI_API_KEY / AZURE_AI_API_BASE from the process
    # environment automatically; we expose them here so other modules can read
    # them via Settings and so missing-key validation can include them.
    azure_ai_api_key: Optional[str] = Field(
        default=None, validation_alias="AZURE_AI_API_KEY"
    )
    azure_ai_api_base: Optional[str] = Field(
        default=None,
        validation_alias="AZURE_AI_API_BASE",
        description=(
            "Azure AI Foundry inference endpoint, e.g. "
            "https://<resource>.services.ai.azure.com (resource root). "
            "Portal project URLs (.../api/projects/<project>) are for the "
            "SDK; strip that path for LiteLLM azure_ai/* calls. OpenAI v1 "
            "bases ending in /openai/v1 are also supported."
        ),
    )
    azure_ai_api_version: Optional[str] = Field(
        default="2024-08-01-preview",
        validation_alias="AZURE_AI_API_VERSION",
        description="Deprecated no-op: nothing in GVF reads it.",
    )
    azure_deployment_gpt5_codex: Optional[str] = Field(
        default=None,
        validation_alias="AZURE_DEPLOYMENT_GPT5_CODEX",
        description=(
            "Deprecated no-op: no stage resolves its model from it; setting it "
            "only logs a warning"
        ),
    )
    azure_deployment_kimi: Optional[str] = Field(
        default=None, validation_alias="AZURE_DEPLOYMENT_KIMI"
    )
    azure_deployment_grok: Optional[str] = Field(
        default=None, validation_alias="AZURE_DEPLOYMENT_GROK"
    )
    azure_deployment_gpt54: Optional[str] = Field(
        default=None,
        validation_alias=AliasChoices("GPT54_DEPLOYMENT", "AZURE_DEPLOYMENT_GPT54"),
        description="Azure AI Foundry GPT-5.4 deployment name",
    )
    azure_deployment_gpt56_sol: Optional[str] = Field(
        default=None,
        validation_alias="AZURE_DEPLOYMENT_GPT56_SOL",
        description=(
            "Optional Azure AI Foundry GPT-5.6 Sol deployment used by the "
            "separate per-paper final check, not routine extraction or the "
            "optional Anthropic exception-adjudication queue."
        ),
    )
    azure_deployment_deepseek: Optional[str] = Field(
        default=None,
        validation_alias=AliasChoices(
            "DEEPSEEK_DEPLOYMENT", "AZURE_DEPLOYMENT_DEEPSEEK"
        ),
        description="Azure AI Foundry DeepSeek deployment name",
    )

    # Model provider selector. Every stage's default model follows the
    # selected provider; an explicit per-stage env var always wins, so each
    # stage remains independently configurable. An explicit MODEL_PROVIDER is
    # used as given. Left unset, the provider whose API key is the only one
    # configured is selected; with none or several, Anthropic is
    # (select_model_provider). `gvf extract` also exposes a lower-level
    # --model-provider override.
    model_provider: str = Field(
        default=DEFAULT_MODEL_PROVIDER,
        validation_alias="MODEL_PROVIDER",
        description=(
            "LLM provider selector: 'anthropic', 'azure', or 'openai'. Unset,"
            " the provider of the only configured API key is selected, else"
            " 'anthropic'. Stage defaults follow it unless the stage's own"
            " model env var is set."
        ),
    )
    _model_provider_reason: str = PrivateAttr(default="default")

    # Model Configuration
    tier1_model: Optional[str] = Field(
        default=None,
        validation_alias="TIER1_MODEL",
        description=(
            "Deprecated no-op: Tier 1 is a keyword heuristic and calls no "
            "model; setting it only logs a warning"
        ),
    )
    tier2_model: str = Field(
        default="gpt-4o-mini",
        validation_alias="TIER2_MODEL",
        description="Model for Tier 2 classification (cheap)",
    )
    tier3_models: Union[str, List[str]] = Field(
        default="gpt-4o-mini,gpt-4o",
        validation_alias="TIER3_MODELS",
        description="Comma-separated list of models for Tier 3 extraction (e.g., 'gpt-4o-mini,gpt-4o')",
    )

    # Anthropic per-tier overrides. These take effect when MODEL_PROVIDER=anthropic
    # AND the matching TIER*_MODEL env var is unset. Configurable independently
    # via env so users can mix-and-match (e.g. Anthropic for Tier 3 only).
    anthropic_tier2_model: str = Field(
        default=ANTHROPIC_TIER2_DEFAULT,
        validation_alias="ANTHROPIC_TIER2_MODEL",
        description="Anthropic Tier 2 classifier model (used when MODEL_PROVIDER=anthropic)",
    )
    anthropic_tier3_models: str = Field(
        default=ANTHROPIC_TIER3_DEFAULT,
        validation_alias="ANTHROPIC_TIER3_MODELS",
        description="Anthropic Tier 3 extraction cascade (used when MODEL_PROVIDER=anthropic)",
    )
    anthropic_table_router_model: str = Field(
        default=ANTHROPIC_TABLE_ROUTER_DEFAULT,
        validation_alias="ANTHROPIC_TABLE_ROUTER_MODEL",
        description="Anthropic table-router model (used when MODEL_PROVIDER=anthropic)",
    )
    anthropic_vision_model: str = Field(
        default=ANTHROPIC_VISION_DEFAULT,
        validation_alias="ANTHROPIC_VISION_MODEL",
        description="Anthropic vision model for figure/pedigree analysis (used when MODEL_PROVIDER=anthropic)",
    )

    # Legacy alias for backward compatibility
    intern_model: str = Field(default="gpt-4o-mini", validation_alias="INTERN_MODEL")

    # Tiered Classification Configuration
    enable_tier1: bool = Field(
        default=True,
        validation_alias="ENABLE_TIER1",
        description="Enable Tier 1 keyword/heuristic filtering",
    )
    enable_tier2: bool = Field(
        default=True,
        validation_alias="ENABLE_TIER2",
        description="Enable Tier 2 LLM classification",
    )
    enable_tier3: bool = Field(
        default=True,
        validation_alias="ENABLE_TIER3",
        description=(
            "Deprecated no-op: does not gate Tier 3 extraction; setting it "
            "only logs a warning"
        ),
    )

    # Tier 1 Configuration
    tier1_min_keywords: int = Field(
        default=1,
        validation_alias="TIER1_MIN_KEYWORDS",
        description="Minimum keyword matches for Tier 1 to pass (lowered from 2 to 1 for fail-open recall)",
    )
    tier1_use_llm: bool = Field(
        default=False,
        validation_alias="TIER1_USE_LLM",
        description=(
            "Deprecated no-op: Tier 1 is always the keyword heuristic; setting "
            "it only logs a warning"
        ),
    )

    # Tier 2 Configuration
    tier2_temperature: float = Field(
        default=0.1,
        validation_alias="TIER2_TEMPERATURE",
        description="Temperature for Tier 2 LLM",
    )
    tier2_max_tokens: int = Field(
        default=300,
        validation_alias="TIER2_MAX_TOKENS",
        description="Max tokens for Tier 2 LLM response (raised from 150 to 300 for the variant-aware prompt, which produces longer reasons that were getting truncated)",
    )
    tier2_confidence_threshold: float = Field(
        default=0.3,
        validation_alias="TIER2_CONFIDENCE_THRESHOLD",
        description="Minimum confidence to pass Tier 2",
    )
    tier2_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="TIER2_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for Tier 2 relevance models "
            "(minimal|low|medium|high). None = provider default. Tier 2 is a "
            "high-volume yes/no classifier, so 'minimal' is the cost/latency "
            "saver for gpt-5-family models rather than a quality lever. Ignored "
            "by models without an effort knob."
        ),
    )

    # Tier 3 Configuration
    tier3_temperature: float = Field(
        default=0.0,
        validation_alias="TIER3_TEMPERATURE",
        description="Temperature for Tier 3 LLM",
    )
    tier3_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="TIER3_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for Tier 3 extraction models "
            "(minimal|low|medium|high). None = provider default. This is the "
            "stage where unique-variant recall and carrier-count accuracy are "
            "decided, so it is the prime candidate for 'medium'/'high' — measure "
            "with scripts/run_recall_suite.py before keeping it on. Ignored by "
            "models without an effort knob."
        ),
    )
    tier3_max_tokens: int = Field(
        default=16000,
        validation_alias="TIER3_MAX_TOKENS",
        description="Max tokens for Tier 3 LLM response (increased for large variant tables)",
    )
    tier3_threshold: int = Field(
        default=1,
        validation_alias="TIER3_THRESHOLD",
        description=(
            "Try next model if first finds fewer variants than this (at 0 the "
            "next model is still tried when the first call fails or a large "
            "table raises the bar via ADAPTIVE_TABLE_THRESHOLD)"
        ),
    )
    enable_tier3_ensemble_qa: bool = Field(
        default=True,
        validation_alias="ENABLE_TIER3_ENSEMBLE_QA",
        description=(
            "Run a compact second-model adjudication pass for high-risk "
            "extractions instead of sending every full paper to every model."
        ),
    )
    tier3_adjudicator_models: Union[str, List[str]] = Field(
        default="anthropic/claude-sonnet-4-6",
        validation_alias="TIER3_ADJUDICATOR_MODELS",
        description=(
            "Comma-separated adjudicator models used for high-risk Tier 3 "
            "outputs. These models see compact evidence packets, not full papers."
        ),
    )
    tier3_adjudicator_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="TIER3_ADJUDICATOR_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for Tier 3 adjudicator calls "
            "(none|minimal|low|medium|high|xhigh; 'max' aliases to xhigh). None "
            "inherits TIER3_REASONING_EFFORT — the adjudicator swaps model, "
            "token budget and temperature, so without this knob it silently ran "
            "at the primary extractor's effort on a different model."
        ),
    )
    tier3_adjudication_risk_threshold: int = Field(
        default=2,
        validation_alias="TIER3_ADJUDICATION_RISK_THRESHOLD",
        description="Minimum extraction risk score required to trigger adjudication.",
    )
    tier3_evidence_packet_max_chars: int = Field(
        default=24000,
        validation_alias="TIER3_EVIDENCE_PACKET_MAX_CHARS",
        description="Maximum characters sent to adjudicator evidence packets.",
    )
    tier3_adjudication_max_tokens: int = Field(
        default=12000,
        validation_alias="TIER3_ADJUDICATION_MAX_TOKENS",
        description="Maximum output tokens for Tier 3 adjudicator responses.",
    )
    tier3_max_verifier_cards: int = Field(
        default=20,
        validation_alias="TIER3_MAX_VERIFIER_CARDS",
        description="Maximum per-variant evidence cards to verify in one extraction.",
    )
    tier3_verifier_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="TIER3_VERIFIER_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for claim-verification calls "
            "(none|minimal|low|medium|high|xhigh; 'max' aliases to xhigh). None "
            "inherits TIER3_ADJUDICATOR_REASONING_EFFORT, since the verifier "
            "runs the adjudicator's model. This knob exists because claim "
            "verification is per-card and high volume while adjudication is "
            "per-paper: at xhigh the verifier also takes a much larger output "
            "budget (hidden reasoning precedes its small JSON verdict), so "
            "raising adjudicator effort would otherwise multiply verification "
            "cost as a side effect."
        ),
    )
    count_guard_policy: str = Field(
        default="off",
        validation_alias="COUNT_GUARD_POLICY",
        description=(
            "Policy for the per-PMID count-outlier guard "
            "(pipeline/count_outlier_guard.py) applied to freshly extracted "
            "variants before they are saved (off|flag|clear). 'off' (default) is "
            "a strict no-op. 'flag' only annotates suspected study-wide-N reuse "
            "with count_outlier_flags metadata and leaves raw counts intact. "
            "'clear' also zeros the flagged counts (the raw value is preserved "
            "under the flag). Gold-free; works on new gene-diseases."
        ),
    )
    count_classifier_policy: str = Field(
        default="off",
        validation_alias="COUNT_CLASSIFIER_POLICY",
        description=(
            "Policy for the per-variant count classifier "
            "(pipeline/count_classifier.py) applied to freshly extracted "
            "variants before they are saved (off|flag|clear). 'off' (default) is "
            "a strict no-op. 'flag' only annotates counts whose LLM-declared "
            "count_provenance is not per_variant_carrier with "
            "count_classifier_flags metadata and leaves raw counts intact. "
            "'clear' also zeros those counts (raw preserved under the flag). "
            "Gold-free; silently skips variants without count_provenance."
        ),
    )
    count_classifier_fields: str = Field(
        default="all",
        validation_alias="COUNT_CLASSIFIER_FIELDS",
        description=(
            "Comma-separated logical count fields the count classifier may "
            "flag/clear (all|carriers,affected,unaffected). Use "
            "'affected,unaffected' to preserve carrier counts while refusing "
            "ambiguous affected-status splits."
        ),
    )
    # Count RECOVERY is the additive counterpart to the three guards above:
    # they remove counts that should not be there, this one fills counts the
    # extractor never emitted. See pipeline/count_recovery.py.
    count_recovery_enabled: bool = Field(
        default=False,
        validation_alias="COUNT_RECOVERY_ENABLED",
        description=(
            "Run the targeted carrier-count recovery pass (gvf-run Step 3.55). "
            "Default off pending a clean measurement of the hardened v2 pass. "
            "For variants already stored for a paper whose count columns are "
            "NULL, a reasoning model is asked for only those counts and must "
            "locally bind each value to its variant in a verbatim quote; "
            "existing counts are never overwritten. Gold-free."
        ),
    )
    count_recovery_model: str = Field(
        default="azure_ai/gpt-5.6-sol",
        validation_alias="COUNT_RECOVERY_MODEL",
        description=(
            "Model for the count-recovery pass. Left unset, "
            "get_count_recovery_model() resolves it for the selected provider: "
            "this Sol deployment on Azure, the final arbiter on Anthropic, "
            "gpt-4o on an OpenAI-only configuration. Newer deployments require "
            "a separate cost/quality evaluation. The prompt is a variant list "
            "plus source, not a full re-extraction."
        ),
    )
    count_recovery_reasoning_effort: Optional[str] = Field(
        default="high",
        validation_alias="COUNT_RECOVERY_REASONING_EFFORT",
        description=(
            "Reasoning effort for the count-recovery pass "
            "(none|minimal|low|medium|high|xhigh). Ignored by models without an "
            "OpenAI-style effort knob."
        ),
    )
    count_recovery_fields: str = Field(
        default="carriers",
        validation_alias="COUNT_RECOVERY_FIELDS",
        description=(
            "Comma-separated count fields the recovery pass may fill "
            "(carriers|affected|unaffected). Defaults to carriers only: that is "
            "where the observed omission gap is largest and where a strong "
            "reader most clearly beats the pipeline. Widen only after measuring."
        ),
    )
    count_recovery_max_variants_per_call: int = Field(
        default=40,
        validation_alias="COUNT_RECOVERY_MAX_VARIANTS_PER_CALL",
        description="Variants per recovery call; larger papers are batched.",
    )
    count_recovery_max_source_chars: int = Field(
        default=120_000,
        validation_alias="COUNT_RECOVERY_MAX_SOURCE_CHARS",
        description=(
            "Source characters sent per recovery call. Deliberately larger than "
            "TEXT_TRUNCATION_MAX_CHARS (60k) because counts often sit in "
            "supplementary tables at the end of a folded source."
        ),
    )
    table_cohort_phenotype_enabled: bool = Field(
        default=True,
        validation_alias="GVF_TABLE_COHORT_PHENOTYPE",
        description=(
            "When True, pipeline/table_cohort_phenotype.py projects a "
            "deterministic table row's per-variant people count onto "
            "affected (disease case-series table) or unaffected (control "
            "table) from the table's own caption and count-column header. "
            "Derived values carry count_type case/control/unaffected_control "
            "and the code-owned source stamp table_cohort_phenotype_v1."
        ),
    )
    table_cohort_paper_ascertainment_enabled: bool = Field(
        default=False,
        validation_alias="GVF_TABLE_COHORT_PAPER_ASCERTAINMENT",
        description=(
            "Second tier of the table-cohort projection: when the caption "
            "names no cohort, use a title/abstract sentence that ascertains a "
            "disease case cohort. Off by default because it reads outside the "
            "table; measured separately before any promotion."
        ),
    )
    table_cohort_title_ascertainment_enabled: bool = Field(
        default=True,
        validation_alias="GVF_TABLE_COHORT_TITLE_ASCERTAINMENT",
        description=(
            "Title tier of the table-cohort projection: when the paper's own "
            "title defines a disease proband/patient cohort ('Probands With "
            "Brugada Syndrome'), a count table whose caption names no other "
            "cohort, or a one-mutation-per-proband catalogue with no clinical "
            "columns, is projected onto affected. Clinical rosters, relatives, "
            "carriers, exome/population/autopsy designs refuse. On by default "
            "since 2026-09-08: on the two opened cont120 locks it added 48 exact "
            "and 0 wrong affected values, and on 497 archived cardiac papers it "
            "stamps exactly one table (docs/evidence/phenotype_supply_20260908/)."
        ),
    )
    strict_cohort_labels: bool = Field(
        default=False,
        validation_alias="GVF_STRICT_COHORT_LABELS",
        description=(
            "When True, the deterministic table column mapper "
            "(pipeline/table_router.py) refuses to map an ambiguous case/control "
            "cohort column (header matching only case/disease or "
            "control/healthy/normal) to affected/unaffected on case-control or "
            "assay-style tables, where such columns are cohort totals rather than "
            "per-variant counts. Default False preserves current behavior; this is "
            "a count-accuracy (MAE) lever that should be measured by re-extraction "
            "before being enabled by default. Gold-free."
        ),
    )
    reference_validation_policy: str = Field(
        default="off",
        validation_alias="REFERENCE_VALIDATION_POLICY",
        description=(
            "Policy for the reference-transcript validation gate (B1, "
            "pipeline/reference_validation.py) applied at DB migration "
            "(harvesting/migrate_to_sqlite.py) to each variant's protein notation "
            "(off|flag|drop). 'off' (default) is a strict no-op. 'flag' annotates "
            "variants whose cited reference residue does not match the gene's "
            "reference protein at that position (or is out of range) with "
            "reference_validation metadata, keeping the row. 'drop' additionally "
            "removes those mismatched rows. A variant is only ever rejected when a "
            "cached reference sequence exists AND the notation names a concrete "
            "reference residue+position; cDNA-only notations and uncached genes "
            "always pass ('unknown'). Gold-free; turnkey-safe on new gene-diseases. "
            "Keep at off/flag until a drop-mode DB rescore confirms it does not "
            "cost real-variant recall."
        ),
    )
    early_debate_models: Union[str, List[str]] = Field(
        default="",
        validation_alias="EARLY_DEBATE_MODELS",
        description=(
            "Comma-separated early debate critic models. If unset, defaults to "
            "the GPT54_DEPLOYMENT, DEEPSEEK_DEPLOYMENT and AZURE_DEPLOYMENT_KIMI "
            "deployments via Azure."
        ),
    )
    final_adjudicator_models: Union[str, List[str]] = Field(
        default=FINAL_ADJUDICATOR_DEFAULT,
        validation_alias="FINAL_ADJUDICATOR_MODELS",
        description=(
            "Comma-separated final adjudication models reserved for explicit "
            "post-debate escalation queues. Defaults to Anthropic Sonnet 5."
        ),
    )
    final_adjudicator_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="FINAL_ADJUDICATOR_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for final adjudicator models "
            "(none|minimal|low|medium|high|xhigh; 'max' aliases to xhigh)."
        ),
    )
    final_arbiter_model: str = Field(
        default=FINAL_ARBITER_DEFAULT,
        validation_alias="FINAL_ARBITER_MODEL",
        description=(
            "Most expensive final arbiter for hard residual cases after the "
            "final adjudicator screen. Defaults to Anthropic Opus 4.8."
        ),
    )
    final_arbiter_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="FINAL_ARBITER_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for the final arbiter model "
            "(none|minimal|low|medium|high|xhigh; 'max' aliases to xhigh)."
        ),
    )

    # Per-paper "final check" (sniff test). A strong reasoning model reviews
    # each paper's extracted counts against source/provenance and records exact
    # fact/field findings. The companion gate composes grounded findings into
    # trust without mutating raw counts. PARKED/default-off since 2026-07-26;
    # see pipeline/paper_final_check.py.
    paper_final_check_enabled: bool = Field(
        default=False,
        validation_alias="PAPER_FINAL_CHECK_ENABLED",
        description=(
            "Run the per-paper gpt-5.6-sol sniff test (Step 3.8). PARKED: "
            "default off since 2026-07-26 -- an @xhigh call per paper cost more "
            "time and money than its measured effect justified, and the step "
            "only RECORDS findings. Code and tests are retained; re-enable "
            "TOGETHER with PAPER_FINAL_CHECK_GATE_ENABLED (the composer refuses "
            "stale findings and fails run acceptance without a live reviewer)."
        ),
    )
    paper_final_check_model: str = Field(
        default=f"azure_ai/{AZURE_PAPER_FINAL_CHECK_DEFAULT}",
        validation_alias="PAPER_FINAL_CHECK_MODEL",
        description=(
            "Model for the per-paper final check. Defaults to the deepest "
            "reasoning model; the step skips gracefully when it is unreachable "
            "(e.g. no Azure credentials)."
        ),
    )
    paper_final_check_reasoning_effort: Optional[str] = Field(
        default="xhigh",
        validation_alias="PAPER_FINAL_CHECK_REASONING_EFFORT",
        description=(
            "Reasoning effort for the per-paper final check "
            "(none|minimal|low|medium|high|xhigh; 'max' aliases to xhigh). "
            "xhigh = max thinking on gpt-5.6-sol."
        ),
    )
    paper_summary_source_grounded: bool = Field(
        default=True,
        validation_alias="PAPER_SUMMARY_SOURCE_GROUNDED",
        description=(
            "When true (default), the per-paper final check reads the paper's "
            "ABSTRACT + Data-Scout data zones (NOT the full text) and produces a "
            "carrier/phenotype summary plus a missed-carrier completeness signal "
            "(paper_carrier_groups). Set false for the cheaper DB-only sniff test "
            "(no source read)."
        ),
    )
    paper_summary_max_source_chars: int = Field(
        default=60000,
        validation_alias="PAPER_SUMMARY_MAX_SOURCE_CHARS",
        description=(
            "Char budget for the abstract + Data-Scout data zones fed to the "
            "summary prompt (~15K input tokens at 60000). The scouted zones are "
            "already narrowed to the carrier-bearing regions; source_truncated is "
            "recorded on the rare overflow so gaps are re-runnable."
        ),
    )
    paper_final_check_gate_enabled: bool = Field(
        default=False,
        validation_alias="PAPER_FINAL_CHECK_GATE_ENABLED",
        description=(
            "Compose exact source-grounded final-check fact/field flags into "
            "the trusted count projection without changing raw extracted counts. "
            "PARKED with Step 3.8 (see PAPER_FINAL_CHECK_ENABLED): with no live "
            "reviewer this composer can only refuse stale stored findings, which "
            "fails run acceptance with an unsatisfiable 'reviewer replay "
            "required'. Already-composed field trust in existing DBs is "
            "preserved by Step 3.7 either way."
        ),
    )
    paper_final_check_gate_min_severity: str = Field(
        default="high",
        validation_alias="PAPER_FINAL_CHECK_GATE_MIN_SEVERITY",
        description=(
            "Minimum source-grounded final-check flag severity that quarantines "
            "the named count fields (low|medium|high)."
        ),
    )
    paper_final_check_gate_require_source_grounded: bool = Field(
        default=True,
        validation_alias="PAPER_FINAL_CHECK_GATE_REQUIRE_SOURCE_GROUNDED",
        description=(
            "Require real source context before a model flag can quarantine a "
            "count field. DB-only flags remain advisory by default."
        ),
    )

    # Table-router (router-first extraction): the LLM classifies which tables
    # contain variant data; a deterministic parser then reads the cells. Falls
    # back to the full-text Tier-3 path when no usable tables are detected.
    enable_table_router: bool = Field(
        default=True,
        validation_alias="ENABLE_TABLE_ROUTER",
        description="Try router-first table extraction before sending full text to Tier 3",
    )
    table_router_model: str = Field(
        default="azure_ai/Kimi-K2.6-1",
        validation_alias="TABLE_ROUTER_MODEL",
        description="LLM used to classify tables and emit column mappings",
    )
    table_router_max_tokens: int = Field(
        default=8192,
        validation_alias="TABLE_ROUTER_MAX_TOKENS",
        description=(
            "Max tokens for the table-router response. Kimi-K2.6 is a reasoning"
            " model that consumes the budget on hidden reasoning tokens before"
            " emitting visible content; 1-2k is too small for any non-trivial"
            " multi-table prompt and produces empty content with"
            " finish_reason='length'. 8k gives reliable JSON output."
        ),
    )
    table_router_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="TABLE_ROUTER_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for the table-router model "
            "(minimal|low|medium|high). None = provider default. Table "
            "classification is a moderate disambiguation task; 'low'/'medium' is "
            "the sensible range to trial. Ignored by models without an effort knob."
        ),
    )

    # Paper Sourcing Configuration
    use_pubmind: bool = Field(
        default=True,
        validation_alias="USE_PUBMIND",
        description="Use PubMind as primary literature source",
    )
    use_pubmed: bool = Field(
        default=True,
        validation_alias="USE_PUBMED",
        description="Use PubMed API as additional source",
    )
    use_europepmc: bool = Field(
        default=False,
        validation_alias="USE_EUROPEPMC",
        description="Use EuropePMC as additional source",
    )
    pubmind_only: bool = Field(
        default=False,
        validation_alias="PUBMIND_ONLY",
        description="Use ONLY PubMind (ignore PubMed/EuropePMC)",
    )
    max_papers_per_source: int = Field(
        default=10_000,
        validation_alias="MAX_PAPERS_PER_SOURCE",
        description=(
            "Ceiling on unique PMIDs kept after merging discovery sources. Every "
            "query is read in full; above the ceiling the PMIDs returned by the "
            "most queries are kept, oldest first, and the rest are listed in "
            "<gene>_pmids_over_cap.txt"
        ),
    )
    discovery_disease_scope: str = Field(
        default="union",
        validation_alias="DISCOVERY_DISEASE_SCOPE",
        description=(
            "How PubMed discovery uses the run's disease terms (union|restrict). "
            "'restrict': every query names every synonym and carries the disease "
            "clause when there are disease terms, the discovery before 'union'. "
            "'union' (default): restrict's queries, plus second-tier queries "
            "whose PMIDs rank after every other PMID under MAX_PAPERS_PER_SOURCE, "
            "so the cap keeps every PMID restrict keeps. A synonym is named with "
            "the symbol without the disease clause only when at least 1% of its "
            "PubMed records also name the symbol (two counts per synonym, listed "
            "in <gene>_pmids_alias_checks.json; synonyms given with --synonym are "
            "not checked). With disease terms, the second tier is the four "
            "keyword queries without the clause, naming the symbol and the kept "
            "synonyms. Without them, the first tier names the kept synonyms and "
            "the second tier the dropped ones."
        ),
    )

    # Genetic Data Scout Configuration
    scout_enabled: bool = Field(
        default=True,
        validation_alias="SCOUT_ENABLED",
        description="Enable Genetic Data Scout to create condensed DATA_ZONES.md files",
    )
    scout_min_relevance: float = Field(
        default=0.3,
        validation_alias="SCOUT_MIN_RELEVANCE",
        description="Minimum relevance score (0.0-1.0) for zones to be included",
    )
    scout_max_zones: int = Field(
        default=30,
        validation_alias="SCOUT_MAX_ZONES",
        description="Maximum number of data zones to identify per paper",
    )
    scout_use_condensed: bool = Field(
        default=True,
        validation_alias="SCOUT_USE_CONDENSED",
        description="Prefer DATA_ZONES.md over FULL_CONTEXT.md for extraction",
    )
    scout_scan_budget_seconds: float = Field(
        default=300.0,
        validation_alias="SCOUT_SCAN_BUDGET_SECONDS",
        description=(
            "Wall-clock budget for a single Data Scout scan; 0 disables. On "
            "exhaustion the scan returns no zones (scan_truncated=True) and "
            "no DATA_ZONES file is written, so extraction falls back to the "
            "un-condensed source instead of one pathological file wedging "
            "the run (RYR2 PMID 32508047 sat 2h45m+ in the pre-budget scan)"
        ),
    )

    # Scanner limits cannot be disabled: a small adversarial token can stall
    # re regardless of the document size. Both are recorded in scan artifacts.
    scanner_max_chars: int = Field(
        default=2_000_000,
        gt=0,
        validation_alias="SCANNER_MAX_CHARS",
        description="Maximum raw characters accepted by the variant pre-scan; larger documents are explicitly skipped",
    )
    scanner_budget_seconds: float = Field(
        default=30.0,
        gt=0,
        allow_inf_nan=False,
        validation_alias="SCANNER_BUDGET_SECONDS",
        description="Wall-clock budget for the isolated variant scanner worker, including normalization and attribution",
    )

    # Extraction Tuning
    extraction_max_chars: int = Field(
        default=60_000,
        validation_alias="EXTRACTION_MAX_CHARS",
        description=(
            "Deprecated no-op: extraction truncates at "
            "config.constants.TEXT_TRUNCATION_MAX_CHARS; a different value "
            "here only logs a warning"
        ),
    )
    scanner_merge_confidence: float = Field(
        default=0.6,
        validation_alias="SCANNER_MERGE_CONFIDENCE",
        description=(
            "Deprecated no-op: the scanner merge uses "
            "config.constants.SCANNER_MERGE_MIN_CONFIDENCE; a different value "
            "here only logs a warning"
        ),
    )
    scanner_max_hints: int = Field(
        default=50,
        validation_alias="SCANNER_MAX_HINTS",
        description=(
            "Deprecated no-op: the prompt takes "
            "config.constants.SCANNER_MAX_HINTS hints; a different value here "
            "only logs a warning"
        ),
    )
    max_workers: int = Field(
        default=8,
        validation_alias="MAX_WORKERS",
        description=(
            "Explicit global override for parallel workers. When set via the"
            " MAX_WORKERS env var it wins over the provider-aware defaults"
            " (anthropic_max_workers / azure_max_workers); otherwise the"
            " get_max_workers() helper picks by MODEL_PROVIDER."
        ),
    )

    # Provider-aware rate limit & concurrency. Anthropic's tier-4 RPM headroom
    # lets us push the pipeline harder than Azure's tighter per-deployment
    # quota. Set via env (ANTHROPIC_RPM / AZURE_RPM / ANTHROPIC_MAX_WORKERS /
    # AZURE_MAX_WORKERS) for runtime tuning. Explicit LLM_REQUESTS_PER_MINUTE
    # / MAX_WORKERS / FILTER_MAX_WORKERS env vars still take precedence at the
    # call sites that read them.
    anthropic_rpm: int = Field(
        default=1000,
        validation_alias="ANTHROPIC_RPM",
        description="Default LLM requests-per-minute when MODEL_PROVIDER=anthropic",
    )
    azure_rpm: int = Field(
        default=50,
        validation_alias="AZURE_RPM",
        description="Default LLM requests-per-minute when MODEL_PROVIDER=azure",
    )
    deepseek_rpm: int = Field(
        default=4,
        validation_alias="DEEPSEEK_RPM",
        description=(
            "DeepSeek deployment RPM cap. DeepSeek-V4-Pro is constrained by a "
            "20k tokens/minute quota, so this stays below the 20 requests/minute "
            "request cap for evidence-card prompts."
        ),
    )
    anthropic_max_workers: int = Field(
        default=20,
        validation_alias="ANTHROPIC_MAX_WORKERS",
        description="Default parallel workers (extraction) for Anthropic",
    )
    azure_max_workers: int = Field(
        default=3,
        validation_alias="AZURE_MAX_WORKERS",
        description="Default parallel workers (extraction) for Azure",
    )
    # Filter-stage workers default higher than extraction. Tier-2 LLM filter
    # calls are small (single abstract + 200-token JSON response) so Anthropic
    # comfortably handles 20+ concurrent. Extraction calls are 10–100× larger
    # and benefit from MAX_WORKERS=1–4. Keeping filter concurrency independent
    # means the filter stage hits ~200+ RPM even when the user sets
    # MAX_WORKERS=1 for extraction reasons.
    filter_max_workers: int = Field(
        default=20,
        validation_alias="FILTER_MAX_WORKERS",
        description=(
            "Default parallel workers for the Tier-2 LLM filter (cli/discover, "
            "filter step of extract). Independent of MAX_WORKERS used for "
            "extraction. Anthropic recommended: 20+."
        ),
    )

    # Figure/Image Extraction Configuration
    extract_figures: bool = Field(
        default=True,
        validation_alias="EXTRACT_FIGURES",
        description="Extract images from PDFs during harvesting",
    )
    extract_pedigrees: bool = Field(
        default=False,
        validation_alias="EXTRACT_PEDIGREES",
        description=(
            "Read figures whose caption names a pedigree, kindred, family tree or"
            " segregation with the pedigree roster reader instead of the variant"
            " reader (figure recovery layer; one vision call per such image). Off"
            " until a scored run supports it."
        ),
    )
    figure_count_promotion_enabled: bool = Field(
        default=False,
        validation_alias="FIGURE_COUNT_PROMOTION_ENABLED",
        description=(
            "Let figure-derived counts that the Step 3.45 corroboration audit"
            " matched to non-figure text enter the trusted projection. Off until"
            " a replay on opened locks measures the corroborated fills."
        ),
    )
    vision_model: str = Field(
        default="azure_ai/gpt-5.3-codex-1",
        validation_alias="VISION_MODEL",
        description=(
            "Vision-capable model for pedigree analysis. Azure gpt-5 family"
            " deployments (e.g. gpt-5.3-codex-1) are routed through the"
            " Responses API automatically; other models go through the"
            " standard chat-completions path."
        ),
    )
    vision_reasoning_effort: Optional[str] = Field(
        default=None,
        validation_alias="VISION_REASONING_EFFORT",
        description=(
            "OpenAI-style reasoning effort for figure/pedigree vision models "
            "(minimal|low|medium|high). None = provider default. Wired at all "
            "four vision call sites: figure_text_extractor (chat + Responses) "
            "and figure_variant_reader / pedigree_extractor. Ignored by models "
            "without an OpenAI-style effort knob."
        ),
    )

    @field_validator(
        "tier2_reasoning_effort",
        "tier3_reasoning_effort",
        "tier3_adjudicator_reasoning_effort",
        "tier3_verifier_reasoning_effort",
        "table_router_reasoning_effort",
        "vision_reasoning_effort",
        "final_adjudicator_reasoning_effort",
        "final_arbiter_reasoning_effort",
        "paper_final_check_reasoning_effort",
        "count_recovery_reasoning_effort",
    )
    @classmethod
    def _validate_reasoning_effort(cls, v: Optional[str]) -> Optional[str]:
        """Normalize reasoning-effort settings; reject unknown levels early."""
        if v is None:
            return None
        v_norm = str(v).strip().lower()
        if v_norm == "":
            return None
        # max → xhigh: deepest single-agent thinking on GPT-5.6 (Azure rejects
        # the literal "max" value; xhigh is the supported maximum).
        if v_norm == "max":
            v_norm = "xhigh"
        allowed = {"none", "minimal", "low", "medium", "high", "xhigh"}
        if v_norm not in allowed:
            raise ValueError(
                f"reasoning_effort must be one of {sorted(allowed)} "
                f"(or 'max' alias for xhigh) or unset; got {v!r}"
            )
        return v_norm

    @field_validator("count_guard_policy", "count_classifier_policy")
    @classmethod
    def _validate_count_policy(cls, v: str) -> str:
        """Normalize count-hygiene policy settings; reject unknown modes early."""
        v_norm = str(v).strip().lower()
        if v_norm == "":
            return "off"
        allowed = {"off", "flag", "clear"}
        if v_norm not in allowed:
            raise ValueError(
                f"count policy must be one of {sorted(allowed)}; got {v!r}"
            )
        return v_norm

    @field_validator("paper_final_check_gate_min_severity")
    @classmethod
    def _validate_paper_final_check_gate_min_severity(cls, v: str) -> str:
        v_norm = str(v or "").strip().lower()
        if v_norm not in {"low", "medium", "high"}:
            raise ValueError(
                "paper_final_check_gate_min_severity must be low, medium, or high"
            )
        return v_norm

    @field_validator("count_classifier_fields")
    @classmethod
    def _validate_count_classifier_fields(cls, v: str) -> str:
        """Normalize COUNT_CLASSIFIER_FIELDS; reject unknown field names early."""
        v_norm = str(v or "").strip().lower()
        if v_norm in {"", "all", "*"}:
            return "all"
        allowed = {"carriers", "affected", "unaffected"}
        fields: list[str] = []
        for item in v_norm.split(","):
            field = item.strip().lower()
            if not field:
                continue
            if field not in allowed:
                raise ValueError(
                    f"count classifier fields must be one or more of "
                    f"{sorted(allowed)} or 'all'; got {field!r}"
                )
            if field not in fields:
                fields.append(field)
        return ",".join(fields) if fields else "all"

    @field_validator("count_recovery_fields")
    @classmethod
    def _validate_count_recovery_fields(cls, v: str) -> str:
        """Normalize COUNT_RECOVERY_FIELDS; keep the measured scope explicit."""
        v_norm = str(v or "").strip().lower()
        if not v_norm:
            return "carriers"
        allowed = {"carriers", "affected", "unaffected"}
        fields: list[str] = []
        for item in v_norm.split(","):
            field = item.strip()
            if not field:
                continue
            if field not in allowed:
                raise ValueError(
                    f"count recovery fields must be one or more of "
                    f"{sorted(allowed)}; got {field!r}"
                )
            if field not in fields:
                fields.append(field)
        return ",".join(fields) if fields else "carriers"

    @field_validator(
        "count_recovery_max_variants_per_call",
        "count_recovery_max_source_chars",
    )
    @classmethod
    def _validate_positive_count_recovery_limit(cls, v: int) -> int:
        if v <= 0:
            raise ValueError("count recovery limits must be positive")
        return v

    @field_validator("discovery_disease_scope")
    @classmethod
    def _validate_discovery_disease_scope(cls, v: str) -> str:
        """Normalize the discovery disease scope; reject unknown scopes early."""
        v_norm = str(v or "").strip().lower()
        if v_norm == "":
            return "union"
        allowed = {"union", "restrict"}
        if v_norm not in allowed:
            raise ValueError(
                f"discovery_disease_scope must be one of {sorted(allowed)}; got {v!r}"
            )
        return v_norm

    @field_validator("reference_validation_policy")
    @classmethod
    def _validate_reference_validation_policy(cls, v: str) -> str:
        """Normalize the reference-validation policy; reject unknown modes early."""
        v_norm = str(v).strip().lower()
        if v_norm == "":
            return "off"
        allowed = {"off", "flag", "drop"}
        if v_norm not in allowed:
            raise ValueError(
                f"reference_validation_policy must be one of {sorted(allowed)}; "
                f"got {v!r}"
            )
        return v_norm

    # Tier 3.5: Browser-based HTML fallback for free-after-embargo papers.
    # Drives Playwright to fetch fully-rendered HTML from publishers that block
    # requests-based access; reuses the existing SupplementScraper to parse the
    # resulting DOM. ON by default — every extraction run automatically attempts
    # browser scraping for paywalled papers. Disable with
    # --no-browser-html-fallback or ENABLE_BROWSER_HTML_FALLBACK=false.
    enable_browser_html_fallback: bool = Field(
        default=True,
        validation_alias="ENABLE_BROWSER_HTML_FALLBACK",
        description="Enable Tier 3.5 browser-based HTML harvesting (Playwright)",
    )
    browser_html_publisher_allowlist: Union[str, List[str]] = Field(
        default="aha,oxford,wiley,elsevier_open,generic",
        validation_alias="BROWSER_HTML_PUBLISHER_ALLOWLIST",
        description="Comma-separated strategy NAMEs to enable for Tier 3.5",
    )
    browser_html_min_embargo_months: Optional[int] = Field(
        default=None,
        validation_alias="BROWSER_HTML_MIN_EMBARGO_MONTHS",
        description=(
            "Optional global override for minimum embargo months. If unset"
            " (default), each strategy uses its own EMBARGO_MONTHS. If set,"
            " takes max(strategy_embargo, this value)."
        ),
    )
    browser_html_headless: bool = Field(
        default=True,
        validation_alias="BROWSER_HTML_HEADLESS",
        description="Run Tier 3.5 browser headless",
    )
    browser_html_use_profile: bool = Field(
        default=False,
        validation_alias="BROWSER_HTML_USE_PROFILE",
        description=(
            "Run Tier 3.5 in a persistent Chrome profile so institutional "
            "SSO/OpenAthens cookies can be reused for paywalled publisher pages."
        ),
    )
    browser_html_profile_path: Optional[str] = Field(
        default=None,
        validation_alias="BROWSER_HTML_PROFILE_PATH",
        description=(
            "Persistent Chrome user-data directory for Tier 3.5. Use a dedicated "
            "GVF profile, not the daily Chrome profile that may be locked. Unset: "
            "the repo's ignored .gvf/browser_profile."
        ),
    )
    browser_html_channel: str = Field(
        default="chrome",
        validation_alias="BROWSER_HTML_CHANNEL",
        description=(
            "Browser channel for persistent profile mode. 'chrome' uses the "
            "installed Chrome with normal profile/cookie behavior."
        ),
    )
    browser_html_slow_mo_ms: int = Field(
        default=0,
        validation_alias="BROWSER_HTML_SLOW_MO_MS",
        description="Optional Playwright slow_mo delay for Tier 3.5 browser actions.",
    )
    browser_html_max_per_run: int = Field(
        default=0,
        validation_alias="BROWSER_HTML_MAX_PER_RUN",
        description=(
            "Hard cap on Tier 3.5 attempts per harvest run. 0 means unlimited; "
            "set a positive value for smoke tests or quota-limited runs."
        ),
    )
    browser_html_per_paper_timeout_s: int = Field(
        default=90,
        validation_alias="BROWSER_HTML_PER_PAPER_TIMEOUT_S",
        description="Per-paper timeout for Tier 3.5 attempts (seconds)",
    )

    model_config = SettingsConfigDict(
        env_file=_ENV_PATH,
        env_file_encoding="utf-8",
        extra="ignore",
        populate_by_name=True,
        # The input a model validator sees is the whole environment mapping,
        # API keys included; a configuration error must never echo it.
        hide_input_in_errors=True,
    )

    @field_validator("tier3_models", mode="after")
    @classmethod
    def split_str(cls, v):
        if isinstance(v, str):
            # Handle empty string by returning default
            if not v.strip():
                return ["gpt-4o-mini", "gpt-4o"]
            return [item.strip() for item in v.split(",") if item.strip()]
        return v

    @field_validator("tier3_adjudicator_models", mode="after")
    @classmethod
    def split_adjudicator_models(cls, v):
        if isinstance(v, str):
            return [item.strip() for item in v.split(",") if item.strip()]
        return v

    @field_validator("early_debate_models", mode="after")
    @classmethod
    def split_early_debate_models(cls, v):
        if isinstance(v, str):
            return [item.strip() for item in v.split(",") if item.strip()]
        return v

    @field_validator("final_adjudicator_models", mode="after")
    @classmethod
    def split_final_adjudicator_models(cls, v):
        if isinstance(v, str):
            return [item.strip() for item in v.split(",") if item.strip()]
        return v

    @field_validator("browser_html_publisher_allowlist", mode="after")
    @classmethod
    def split_browser_html_allowlist(cls, v):
        if isinstance(v, str):
            if not v.strip():
                return ["aha", "oxford", "wiley", "elsevier_open", "generic"]
            return [item.strip().lower() for item in v.split(",") if item.strip()]
        if isinstance(v, list):
            return [str(item).strip().lower() for item in v if str(item).strip()]
        return v

    # Includes the example values .env.example, QUICKSTART.md and API_KEYS.md
    # show, so a copied example is reported instead of sent to NCBI or a model.
    _PLACEHOLDER_VALUES: ClassVar[set] = {
        "your_api_key",
        "your_email@example.com",
        "you@example.org",
        "your-email@example.org",
        "changeme",
        "change_me",
        "your-openai-api-key",
        "your-anthropic-api-key",
        "your-anthropic-key",
        "your-azure-ai-key",
        "sk-your-openai-key",
        "sk-your-key-here",
    }
    # Fragments only an example value contains: the documented Azure endpoint
    # is https://your-resource.services.ai.azure.com[/openai/v1].
    _PLACEHOLDER_FRAGMENTS: ClassVar[tuple[str, ...]] = ("example.com", "your-resource")

    @staticmethod
    def _is_placeholder(value: str) -> bool:
        normalized = value.strip().lower()
        return normalized in Settings._PLACEHOLDER_VALUES or any(
            fragment in normalized for fragment in Settings._PLACEHOLDER_FRAGMENTS
        )

    @model_validator(mode="after")
    def validate_required_settings(self):
        # NCBI email is always required (PubMed compliance).
        # At least one provider API key (OPENAI_API_KEY, AZURE_AI_API_KEY or
        # ANTHROPIC_API_KEY) must hold a real value for the configuration to
        # load. That is not enough to run: select_model_provider picks the
        # provider, and missing_provider_credentials decides per stage whether
        # its model can be called (Azure also needs AZURE_AI_API_BASE).
        always_required = {"ncbi_email": "NCBI_EMAIL"}
        llm_provider_required = {
            "openai_api_key": "OPENAI_API_KEY",
            "azure_ai_api_key": "AZURE_AI_API_KEY",
            "anthropic_api_key": "ANTHROPIC_API_KEY",
        }

        missing = []
        placeholders = []

        for field_name, env_var in always_required.items():
            value = getattr(self, field_name)
            if value is None or not str(value).strip():
                missing.append(env_var)
                continue
            if self._is_placeholder(str(value)):
                placeholders.append(env_var)

        # At least one LLM provider key must be set.
        llm_provider_present = False
        llm_placeholders = []
        for field_name, env_var in llm_provider_required.items():
            value = getattr(self, field_name)
            if value is None or not str(value).strip():
                continue
            if self._is_placeholder(str(value)):
                llm_placeholders.append(env_var)
                continue
            llm_provider_present = True
        if not llm_provider_present:
            if llm_placeholders:
                placeholders.extend(llm_placeholders)
            else:
                missing.append(" or ".join(llm_provider_required.values()))

        error_parts = []
        if missing:
            error_parts.append(
                "Missing required settings: "
                + ", ".join(missing)
                + ". Set these environment variables or update your .env file."
            )
        if placeholders:
            error_parts.append(
                "The following settings still use placeholder values and must be updated: "
                + ", ".join(placeholders)
                + "."
            )

        if error_parts:
            raise ValueError(" ".join(error_parts))

        return self

    @model_validator(mode="after")
    def select_model_provider(self):
        """Fill an unset MODEL_PROVIDER from the configured credentials.

        An explicit, non-empty MODEL_PROVIDER is kept exactly as given, even
        when its credential is missing: nothing is switched behind the user's
        back, and the gvf-run doctor names the variable to set instead. Unset,
        the only provider whose credentials are all set is selected; with none
        or several, the default (Anthropic) applies. When no provider is
        complete but one has its API key (an Azure key without its endpoint),
        that provider is selected, so the doctor names the missing variable
        rather than an unrelated key. ``model_provider_reason`` records which
        rule decided.
        """
        explicit = (self.model_provider or "").strip()
        if "model_provider" in self.model_fields_set and explicit:
            self._model_provider_reason = "explicit"
            return self
        configured = self.configured_model_providers() or self._providers_with_a_key()
        if len(configured) == 1:
            self.model_provider = configured[0]
            self._model_provider_reason = "sole_credential"
        else:
            self.model_provider = DEFAULT_MODEL_PROVIDER
            self._model_provider_reason = "default"
        return self

    @model_validator(mode="after")
    def validate_source_configuration(self):
        effective_pubmed = self.use_pubmed
        effective_europepmc = self.use_europepmc

        if self.pubmind_only:
            effective_pubmed = False
            effective_europepmc = False

        sources_enabled = [
            ("PubMind", self.use_pubmind),
            ("PubMed", effective_pubmed),
            ("EuropePMC", effective_europepmc),
        ]
        active_sources = [name for name, enabled in sources_enabled if enabled]

        if not active_sources:
            raise ValueError(
                "No literature sources are enabled. By default PubMind and PubMed are enabled; EuropePMC is opt-in via USE_EUROPEPMC=true. "
                "Set PUBMIND_ONLY=true to restrict to PubMind only or toggle USE_PUBMED/USE_EUROPEPMC to disable specific sources."
            )

        logger.info(
            "Literature sourcing enabled for %s. Set PUBMIND_ONLY=true or disable USE_PUBMED/USE_EUROPEPMC to limit discovery.",
            ", ".join(active_sources),
        )

        return self

    @model_validator(mode="after")
    def warn_about_deprecated_noop_settings(self):
        """Make explicitly configured false knobs visible without changing science."""

        supplied_fields = self.model_fields_set
        for field_name, (
            env_var,
            replacement,
        ) in self._DEPRECATED_NOOP_SETTINGS.items():
            if field_name in supplied_fields:
                logger.warning(
                    "%s is deprecated because GVF does not use it as a runtime knob; %s.",
                    env_var,
                    replacement,
                )

        for field_name, (
            env_var,
            runtime_value,
            authority,
        ) in self._DEPRECATED_EXTRACTION_SETTINGS.items():
            if field_name not in supplied_fields:
                continue
            if getattr(self, field_name) == runtime_value:
                continue
            logger.warning(
                "%s=%r is deprecated and ignored; extraction uses %s=%r.",
                env_var,
                getattr(self, field_name),
                authority,
                runtime_value,
            )

        return self

    # ------------------------------------------------------------------
    # Provider-aware model resolution
    # ------------------------------------------------------------------
    # The pipeline asks "which model should this tier use?" via these
    # helpers. Explicit stage-model overrides win, followed by provider-specific
    # defaults: Anthropic, Azure deployments with azure_ai/ routing, or OpenAI.
    # The provider is MODEL_PROVIDER, or with it unset the only configured
    # provider (select_model_provider). Each stage remains independently
    # configurable while the provider switches the defaults. A stage left at
    # its default keeps the model earlier releases used while that model's
    # provider has credentials (_stage_default), so a configuration that
    # already ran resolves as before.

    def configured_model_providers(self) -> List[str]:
        """Providers whose credentials are all set to real values, in a fixed order.

        Azure counts only with its endpoint as well as its key.
        """
        return [
            provider
            for provider in PROVIDER_CREDENTIAL_ENV
            if not self.missing_provider_credentials(provider)
        ]

    def _providers_with_a_key(self) -> List[str]:
        """Providers whose API key is set to a real value, complete or not."""
        return [
            provider
            for provider, env_vars in PROVIDER_CREDENTIAL_ENV.items()
            if env_vars[0] not in self.missing_provider_credentials(provider)
        ]

    @property
    def model_provider_reason(self) -> str:
        """Why ``model_provider`` holds its value.

        ``explicit`` (MODEL_PROVIDER was set), ``sole_credential`` (the only
        configured provider, or the only API key, chose it) or ``default``
        (none or several providers).
        """
        return self._model_provider_reason

    def selected_model_provider(self) -> str:
        """The provider stage defaults follow, with aliases folded (azure_ai)."""
        value = (self.model_provider or "").strip().lower()
        return MODEL_PROVIDER_ALIASES.get(value, value)

    def missing_provider_credentials(self, provider: str) -> List[str]:
        """Variables ``provider`` needs that are unset or still placeholders."""
        values = {
            "ANTHROPIC_API_KEY": self.anthropic_api_key,
            "OPENAI_API_KEY": self.openai_api_key,
            "AZURE_AI_API_KEY": self.azure_ai_api_key,
            "AZURE_AI_API_BASE": self.azure_ai_api_base,
        }
        missing = []
        for env_var in PROVIDER_CREDENTIAL_ENV.get(provider, ()):
            value = values.get(env_var)
            if not value or not str(value).strip() or self._is_placeholder(str(value)):
                missing.append(env_var)
        return missing

    def _is_anthropic(self) -> bool:
        return self.selected_model_provider() == "anthropic"

    def _tier_env_set(self, field_name: str) -> bool:
        env_var = _TIER_ENV_VARS.get(field_name)
        if not env_var:
            return False
        value = os.getenv(env_var)
        if value is not None:
            return value.strip() != ""
        if field_name in self.model_fields_set:
            configured = getattr(self, field_name, None)
            if isinstance(configured, str):
                return configured.strip() != ""
            if isinstance(configured, list):
                return bool(configured)
            return configured is not None
        return False

    def stage_model_set(self, field_name: str) -> bool:
        """True when the stage's own model variable (TIER2_MODEL, ...) is set."""
        return self._tier_env_set(field_name)

    def documented_azure_models(self) -> set[str]:
        """``azure_ai/`` models of the deployments .env.example asks for.

        Each ``AZURE_DEPLOYMENT_*`` variable's value, or the deployment name
        .env.example gives for it when unset.
        """
        names = (
            self.azure_deployment_gpt54 or AZURE_TIER2_DEFAULT,
            self.azure_deployment_kimi or AZURE_TABLE_ROUTER_DEFAULT,
            self.azure_deployment_grok or AZURE_TIER3_DEFAULT,
            self.azure_deployment_deepseek or AZURE_DEEPSEEK_DEFAULT,
            self.azure_deployment_gpt56_sol or AZURE_PAPER_FINAL_CHECK_DEFAULT,
        )
        return {model for name in names if (model := self._azure_model_string(name))}

    def _shipped_provider(self) -> str:
        """The provider earlier releases resolved stage defaults for.

        MODEL_PROVIDER when set, else Anthropic: an unset MODEL_PROVIDER meant
        Anthropic before a sole provider could select itself.
        """
        if self._model_provider_reason == "sole_credential":
            return DEFAULT_MODEL_PROVIDER
        return self.selected_model_provider()

    def _servable(self, models: List[str]) -> bool:
        """True when every model's provider has its credentials.

        A model whose provider cannot be told from its name passes.
        """
        for model in models:
            provider = model_provider_for(model)
            if provider and self.missing_provider_credentials(provider):
                return False
        return True

    def _stage_default(self, default):
        """A stage's model(s) when the stage's own variable is unset.

        ``default(provider, shipped)`` gives the stage's default for a
        provider; ``shipped=True`` asks for the model earlier releases used.
        That model is kept while its provider has credentials, so an explicit
        or several-key configuration resolves as it did. Otherwise the selected
        provider's own default applies, which is what lets a single key run
        every stage.
        """
        shipped = default(self._shipped_provider(), True)
        if self._servable(shipped if isinstance(shipped, list) else [shipped]):
            return shipped
        return default(self.selected_model_provider(), False)

    @staticmethod
    def _model_list(models: Union[str, List[str]]) -> List[str]:
        if isinstance(models, str):
            return [m.strip() for m in models.split(",") if m.strip()]
        return list(models)

    def _azure_gpt54_model(self) -> str:
        """The GPT-5.4 deployment: AZURE_DEPLOYMENT_GPT54, else gpt-5.4."""
        return (
            self._azure_model_string(self.azure_deployment_gpt54 or AZURE_TIER2_DEFAULT)
            or f"azure_ai/{AZURE_TIER2_DEFAULT}"
        )

    def get_tier2_model(self) -> str:
        if self._tier_env_set("tier2_model"):
            return self.tier2_model
        return self._stage_default(self._tier2_default)

    def _tier2_default(self, provider: str, shipped: bool) -> str:
        if provider == "anthropic":
            return self.anthropic_tier2_model
        if provider == "azure":
            return self._azure_gpt54_model()
        return self.tier2_model

    def get_tier3_models(self) -> List[str]:
        if self._tier_env_set("tier3_models"):
            return self._model_list(self.tier3_models)
        return self._stage_default(self._tier3_default)

    def _tier3_default(self, provider: str, shipped: bool) -> List[str]:
        if provider == "anthropic":
            return self._model_list(self.anthropic_tier3_models)
        if provider == "azure":
            model = self._azure_model_string(
                self.azure_deployment_grok or AZURE_TIER3_DEFAULT
            )
            return [model] if model else []
        return self._model_list(self.tier3_models)

    def get_tier3_adjudicator_models(self) -> List[str]:
        if self._tier_env_set("tier3_adjudicator_models"):
            return self._model_list(self.tier3_adjudicator_models)
        return self._stage_default(self._adjudicator_default)

    def _adjudicator_default(self, provider: str, shipped: bool) -> List[str]:
        if provider == "azure":
            model = self._azure_model_string(self.azure_deployment_gpt54 or "gpt-5.4")
            return [model] if model else []
        if provider == "openai" and not shipped:
            return [OPENAI_ADJUDICATOR_DEFAULT]
        return self._model_list(self.tier3_adjudicator_models)

    def get_table_router_model(self) -> str:
        if self._tier_env_set("table_router_model"):
            return self.table_router_model
        return self._stage_default(self._table_router_default)

    def _table_router_default(self, provider: str, shipped: bool) -> str:
        if provider == "anthropic":
            return self.anthropic_table_router_model
        if provider == "azure":
            return (
                self._azure_model_string(
                    self.azure_deployment_kimi or AZURE_TABLE_ROUTER_DEFAULT
                )
                or f"azure_ai/{AZURE_TABLE_ROUTER_DEFAULT}"
            )
        if provider == "openai" and not shipped:
            return OPENAI_TABLE_ROUTER_DEFAULT
        return self.table_router_model

    def get_vision_model(self) -> str:
        if self._tier_env_set("vision_model"):
            return self.vision_model
        return self._stage_default(self._vision_default)

    def _vision_default(self, provider: str, shipped: bool) -> str:
        if provider == "anthropic":
            return self.anthropic_vision_model
        if not shipped and provider == "openai":
            return OPENAI_VISION_DEFAULT
        if not shipped and provider == "azure":
            # Figures are read with the GPT-5.4 deployment, which .env.example
            # asks Azure users to create; the shipped VISION_MODEL default
            # names a deployment on the project's own resource.
            return self._azure_gpt54_model()
        return self.vision_model

    def get_full_coverage_model(self) -> str:
        """Extraction model for the opt-in full-coverage walk (--full-coverage).

        ``--extraction-model`` overrides it. The walk runs on the Azure GPT-5.4
        deployment (``AZURE_DEPLOYMENT_GPT54``, as Tier 2 resolves it) whenever
        Azure is configured; without Azure credentials it runs on the selected
        provider's primary Tier 3 extraction model.
        """
        return self._stage_default(self._full_coverage_default)

    def _full_coverage_default(self, provider: str, shipped: bool) -> str:
        if shipped or provider == "azure":
            return self._azure_gpt54_model()
        models = self.get_tier3_models()
        return models[0] if models else ""

    @staticmethod
    def _azure_model_string(deployment: str | None) -> str | None:
        if deployment is None:
            return None
        value = deployment.strip()
        if not value:
            return None
        if value.startswith("azure_ai/"):
            return value
        return f"azure_ai/{value}"

    def get_experimental_azure_models(self) -> List[str]:
        """Return opt-in Azure deployments for side-by-side model probes."""
        models = [
            self._azure_model_string(self.azure_deployment_gpt54),
            self._azure_model_string(self.azure_deployment_deepseek),
        ]
        return [model for model in models if model]

    def get_early_debate_models(self) -> List[str]:
        """Return models used for the cheap reciprocal debate tier."""
        if isinstance(self.early_debate_models, str):
            configured = [
                item.strip()
                for item in self.early_debate_models.split(",")
                if item.strip()
            ]
        else:
            configured = list(self.early_debate_models)
        if configured:
            return configured
        defaults = [
            self._azure_model_string(self.azure_deployment_gpt54 or "gpt-5.4"),
            self._azure_model_string(
                self.azure_deployment_deepseek or "DeepSeek-V4-Pro"
            ),
            self._azure_model_string(
                self.azure_deployment_kimi or AZURE_TABLE_ROUTER_DEFAULT
            ),
        ]
        return [model for model in defaults if model]

    def get_final_adjudicator_models(self) -> List[str]:
        """Return models for optional exception-adjudication queues."""
        models = self.final_adjudicator_models
        if isinstance(models, str):
            return [m.strip() for m in models.split(",") if m.strip()]
        return list(models)

    def get_final_arbiter_model(self) -> str:
        """Return the optional hard-case escalation model."""
        return str(self.final_arbiter_model or FINAL_ARBITER_DEFAULT).strip()

    def get_count_recovery_model(self) -> str:
        """Return the count-recovery model, honouring ``model_provider``.

        ``COUNT_RECOVERY_MODEL`` remains the strongest override. Without one, an
        Anthropic or OpenAI deployment gets its own provider's strongest model
        instead of silently routing Step 3.55 to a hardcoded
        ``azure_ai/gpt-5.6-sol`` that would fail every call.
        """
        if self._tier_env_set("count_recovery_model"):
            return str(self.count_recovery_model).strip()
        return self._stage_default(self._count_recovery_default)

    def _count_recovery_default(self, provider: str, shipped: bool) -> str:
        if provider == "anthropic":
            return str(self.final_arbiter_model or FINAL_ARBITER_DEFAULT).strip()
        if provider == "openai" and not shipped:
            return OPENAI_COUNT_RECOVERY_DEFAULT
        return str(self.count_recovery_model or "").strip() or (
            f"azure_ai/{AZURE_PAPER_FINAL_CHECK_DEFAULT}"
        )

    def provider_credential_for_model(self, model: str) -> tuple[str, Optional[str]]:
        """Return ``(env var name, value)`` for the credential a model needs."""
        provider = model_provider_for(model)
        if provider == "azure":
            return "AZURE_AI_API_KEY", self.azure_ai_api_key
        if provider == "anthropic":
            return "ANTHROPIC_API_KEY", self.anthropic_api_key
        if provider == "openai":
            return "OPENAI_API_KEY", self.openai_api_key
        return "", "present"

    def require_provider_credentials_for_model(
        self, model: str, *, label: str = "stage"
    ) -> None:
        """Fail fast when a stage's model has no credential configured.

        Cheaper and clearer than discovering it one provider error per paper.
        """
        env_var, value = self.provider_credential_for_model(model)
        if not env_var:
            return
        if value is None or not str(value).strip() or self._is_placeholder(str(value)):
            raise ValueError(
                f"{label} is configured to use {model!r}, which needs {env_var}; "
                f"it is unset or a placeholder. Set it, or point the stage at a "
                f"model whose provider is configured."
            )

    def get_paper_final_check_model(self) -> str:
        """Return the independent soft per-paper review model.

        ``PAPER_FINAL_CHECK_MODEL`` remains the strongest override. Otherwise
        ``AZURE_DEPLOYMENT_GPT56_SOL`` supplies the deployment alias without
        changing routine Tier 2/Tier 3 routing or the optional Anthropic
        exception-adjudicator and hard-case arbiter defaults.
        """
        if self._tier_env_set("paper_final_check_model"):
            return str(self.paper_final_check_model).strip()
        return (
            self._azure_model_string(
                self.azure_deployment_gpt56_sol or AZURE_PAPER_FINAL_CHECK_DEFAULT
            )
            or f"azure_ai/{AZURE_PAPER_FINAL_CHECK_DEFAULT}"
        )

    # ------------------------------------------------------------------
    # Provider-aware rate-limit / concurrency
    # ------------------------------------------------------------------
    # Anthropic's tier-4 RPM budget (200+ for Sonnet/Haiku) is wide enough
    # that the previous global default of 50 RPM bottlenecked the pipeline.
    # Azure deployments share a much tighter quota and need to stay at 3
    # workers / 50 RPM to avoid 429 storms during filter sweeps. Callers
    # should prefer these helpers over reading max_workers directly.

    def get_requests_per_minute(self) -> int:
        """Resolve the active LLM RPM cap.

        Honors LLM_REQUESTS_PER_MINUTE as an explicit override (set in the
        process env, not pydantic — we read it directly so test monkeypatches
        and one-shot CLI invocations work without rebuilding Settings). When
        unset, picks anthropic_rpm vs azure_rpm based on MODEL_PROVIDER.
        """
        raw = os.getenv("LLM_REQUESTS_PER_MINUTE", "").strip()
        if raw:
            try:
                value = int(raw)
                if value > 0:
                    return value
            except ValueError:
                pass  # fall through to provider default
        return self.anthropic_rpm if self._is_anthropic() else self.azure_rpm

    def get_max_workers(self) -> int:
        """Resolve the active parallel-worker cap.

        MAX_WORKERS env var wins (explicit user override). Otherwise picks
        anthropic_max_workers vs azure_max_workers based on MODEL_PROVIDER.
        """
        if os.getenv("MAX_WORKERS", "").strip():
            return self.max_workers
        return (
            self.anthropic_max_workers
            if self._is_anthropic()
            else self.azure_max_workers
        )


@lru_cache(maxsize=1)
def get_settings() -> Settings:
    """Return a cached Settings instance so configuration is loaded once.

    The process runtime is initialized first, so the repo ``.env`` and the
    optional ``GVF_EXTRA_ENV_FILE`` reach the environment before any stage
    reads it: the provider a sole API key selects is then the same in every
    process (gvf-run, its children and a standalone script), and LiteLLM sees
    the keys Settings counted.
    """
    from utils.bootstrap import initialize_runtime

    initialize_runtime()
    return Settings()


def reset_settings_cache() -> None:
    """Clear the cached Settings so the next get_settings() re-reads env vars.

    Used by the CLI when --model-provider is supplied: the flag mutates
    MODEL_PROVIDER in the process env and we need the next settings load to
    pick that up rather than returning a stale cached instance.
    """
    get_settings.cache_clear()
