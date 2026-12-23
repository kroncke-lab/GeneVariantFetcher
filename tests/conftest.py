"""Shared pytest fixtures and configuration for GeneVariantFetcher tests.

This module provides:
- Path constants for test fixtures
- Common fixtures used across unit and integration tests
- Test configuration helpers

Offline tests never read a developer's ``.env``. LiteLLM's import-time
``.env`` load is switched off, ``Settings`` ignores the repo-root env file,
``initialize_runtime()`` loads no project ``.env`` and no inherited
``GVF_EXTRA_ENV_FILE``, and the typed settings surface plus the provider-routing
and runtime variables a shell may export are cleared, leaving one placeholder
Anthropic key so ``Settings`` validates. An exported ``NCBI_EMAIL`` that
``Settings`` would reject as an example value is replaced with a test address.
A test that needs a value sets it itself. Tests marked ``requires_network`` or
``requires_api`` (the opt-in live suites) instead read this checkout's own
``.env``, without overriding values already exported.
"""

import os
from functools import lru_cache
from pathlib import Path

import pytest
from dotenv import dotenv_values

# Imported in its default DEV mode, LiteLLM loads the first .env found walking
# up from its install directory (or from the working directory); with the
# virtualenv inside a checkout that is the developer's real .env. PRODUCTION
# mode skips that load and changes nothing else. Set before anything imports
# LiteLLM.
os.environ["LITELLM_MODE"] = "PRODUCTION"

REPO_ROOT = Path(__file__).resolve().parents[1]
LIVE_TEST_MARKERS = ("requires_network", "requires_api")

# Direct environment reads that choose a model, a provider endpoint or a rate
# limit without going through a typed Settings field.
MODEL_ROUTING_ENV_VARS = (
    "AZURE_AI_MODEL_ROUTES",
    "LLM_REQUESTS_PER_MINUTE",
    "GVF_QA_MODEL",
    "GVF_EXTRACTION_TRIAGE_MODEL",
    "GVF_EXTRACTION_TRIAGE_MODE",
)

# Direct environment reads that initialize_runtime() acts on: a second env file
# to load into the process, and process-wide network settings.
RUNTIME_ENV_VARS = ("GVF_EXTRA_ENV_FILE", "GVF_FORCE_IPV4", "GVF_SOCKET_TIMEOUT")

# Credential the offline suite runs under: it makes Settings valid and selects
# the shipped default provider, the same resolution a developer's own key set
# used to give these tests.
OFFLINE_PROVIDER_KEY = ("ANTHROPIC_API_KEY", "offline-test-anthropic-key")


@lru_cache(maxsize=1)
def _settings_env_names() -> frozenset[str]:
    """Every environment variable a typed ``Settings`` field reads."""
    from pydantic import AliasChoices

    from config.settings import Settings

    names: set[str] = set()
    for field_name, field in Settings.model_fields.items():
        alias = field.validation_alias
        if isinstance(alias, str):
            names.add(alias)
        elif isinstance(alias, AliasChoices):
            names.update(choice for choice in alias.choices if isinstance(choice, str))
        else:
            names.add(field_name.upper())
    return frozenset(names)


def _is_live_test(request) -> bool:
    return any(request.node.get_closest_marker(name) for name in LIVE_TEST_MARKERS)


def _has_placeholder_ncbi_email() -> bool:
    """True when NCBI_EMAIL is unset or a value Settings rejects as an example."""
    from config.settings import Settings

    value = os.getenv("NCBI_EMAIL", "").strip()
    return not value or Settings._is_placeholder(value)


# =============================================================================
# PATH CONSTANTS
# =============================================================================

# Base paths
TESTS_DIR = Path(__file__).parent
FIXTURES_DIR = TESTS_DIR / "fixtures"

# Fixture subdirectories
PMIDS_DIR = FIXTURES_DIR / "pmids"
HARVEST_DATA_DIR = FIXTURES_DIR / "harvest_data"

# Specific test data directories (paths only — tests skip themselves
# at runtime when these directories aren't present locally)
KCNH2_19716085_DIR = HARVEST_DATA_DIR / "test_kcnh2_19716085"
TEST_HARVEST_DIR = HARVEST_DATA_DIR / "test_harvest"
TEST_PMC_HARVEST_DIR = HARVEST_DATA_DIR / "test_pmc_harvest"

# Test output directory (created during test runs)
TEST_RUN_OUTPUT_DIR = FIXTURES_DIR / "test_run_output"


# =============================================================================
# PYTEST CONFIGURATION
# =============================================================================


def pytest_configure(config):
    """Register custom markers."""
    config.addinivalue_line(
        "markers", "slow: marks tests as slow (deselect with '-m \"not slow\"')"
    )
    config.addinivalue_line(
        "markers", "requires_api: marks tests that require API keys"
    )
    config.addinivalue_line(
        "markers", "requires_network: marks tests that require network access"
    )


def pytest_collection_modifyitems(config, items):
    """Auto-skip tests that require network access unless explicitly selected."""
    if config.getoption("-m", default=None) and "requires_network" in config.getoption(
        "-m"
    ):
        return  # User explicitly selected network tests
    skip_network = pytest.mark.skip(
        reason="requires network access (run with -m 'requires_network')"
    )
    for item in items:
        if "requires_network" in item.keywords:
            item.add_marker(skip_network)


# =============================================================================
# SHARED FIXTURES
# =============================================================================


@pytest.fixture
def fixtures_dir():
    """Return the path to the fixtures directory."""
    return FIXTURES_DIR


@pytest.fixture
def pmids_dir():
    """Return the path to the pmids fixtures directory."""
    return PMIDS_DIR


@pytest.fixture
def test_pmids_file():
    """Return the path to the test PMIDs file."""
    return PMIDS_DIR / "test_pmids.txt"


@pytest.fixture
def temp_output_dir(tmp_path):
    """Provide a temporary output directory for tests."""
    output_dir = tmp_path / "test_output"
    output_dir.mkdir(parents=True, exist_ok=True)
    return output_dir


# =============================================================================
# SETTINGS FIXTURES
# =============================================================================


@pytest.fixture
def clear_settings_cache():
    """Clear the settings cache before and after a test.

    Use this fixture when testing configuration to ensure
    environment changes take effect.
    """
    from config.settings import get_settings

    get_settings.cache_clear()
    yield
    get_settings.cache_clear()


@pytest.fixture(autouse=True)
def isolated_settings(request, monkeypatch):
    """Keep offline tests independent of a developer's ``.env`` and shell."""
    from config.settings import Settings, get_settings
    from utils import bootstrap

    if _is_live_test(request):
        monkeypatch.delenv("GVF_SKIP_DOTENV", raising=False)
        for name, value in dotenv_values(REPO_ROOT / ".env").items():
            if value is not None and name not in os.environ:
                monkeypatch.setenv(name, value)
    else:
        monkeypatch.setitem(Settings.model_config, "env_file", None)
        monkeypatch.setattr(bootstrap, "PROJECT_ENV_FILE", None)
        monkeypatch.setenv("GVF_SKIP_DOTENV", "1")
        for name in _settings_env_names().union(
            MODEL_ROUTING_ENV_VARS, RUNTIME_ENV_VARS
        ):
            if name != "NCBI_EMAIL":
                monkeypatch.delenv(name, raising=False)
        monkeypatch.setenv(*OFFLINE_PROVIDER_KEY)

    if _has_placeholder_ncbi_email():
        monkeypatch.setenv("NCBI_EMAIL", "test@example.org")
    # GVF_COOKIE_FILE routes every load_chrome_cookies() call through the file
    # path and would break tests exercising the Chrome cookie path. Tests that
    # want the file path set it explicitly (see test_cookie_file_loader.py).
    monkeypatch.delenv("GVF_COOKIE_FILE", raising=False)
    get_settings.cache_clear()
    yield
    get_settings.cache_clear()


# =============================================================================
# SKIP CONDITIONS
# =============================================================================


def has_llm_provider_key():
    """Check if at least one supported LLM provider key is available."""
    return any(
        bool(os.getenv(env_var))
        for env_var in ("ANTHROPIC_API_KEY", "OPENAI_API_KEY", "AZURE_AI_API_KEY")
    )


def has_openai_key():
    """Backward-compatible alias for older tests."""
    return has_llm_provider_key()


def has_ncbi_email():
    """Check if NCBI email is configured."""
    return bool(os.getenv("NCBI_EMAIL"))


requires_llm = pytest.mark.skipif(
    not has_llm_provider_key(),
    reason="no LLM provider key set (ANTHROPIC_API_KEY, OPENAI_API_KEY, or AZURE_AI_API_KEY)",
)
requires_openai = requires_llm

requires_ncbi = pytest.mark.skipif(not has_ncbi_email(), reason="NCBI_EMAIL not set")
