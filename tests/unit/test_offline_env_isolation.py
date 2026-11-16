"""The offline suite reads no ``.env``: not the repo's, not a parent directory's.

``tests/conftest.py`` switches off every path by which a developer's ``.env``
used to reach a unit test: its own ``load_dotenv()``, ``Settings``' env file,
``initialize_runtime()``'s project ``.env`` and inherited
``GVF_EXTRA_ENV_FILE``, and LiteLLM's import-time load. An exported example
``NCBI_EMAIL`` is replaced, so it cannot fail every test that builds Settings.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from config.settings import Settings, get_settings
from utils import bootstrap

REPO = Path(__file__).resolve().parents[2]


def test_settings_and_bootstrap_read_no_project_env_file():
    assert Settings.model_config.get("env_file") is None
    assert bootstrap.PROJECT_ENV_FILE is None


def test_initialize_runtime_loads_no_project_env(monkeypatch, tmp_path):
    loaded = []
    monkeypatch.setattr(bootstrap, "_BOOTSTRAPPED", False)
    monkeypatch.setattr(bootstrap, "load_dotenv", lambda path, **_: loaded.append(path))

    bootstrap.initialize_runtime()

    assert loaded == []


def test_inherited_runtime_configuration_is_cleared(monkeypatch):
    """Holds in any shell; the next test runs it with that configuration exported."""
    assert "GVF_EXTRA_ENV_FILE" not in os.environ
    monkeypatch.setattr(bootstrap, "_BOOTSTRAPPED", False)

    bootstrap.initialize_runtime()

    assert "GVF_DOTENV_SENTINEL" not in os.environ
    settings = get_settings()  # an example NCBI_EMAIL would fail validation
    assert settings.model_provider_reason == "sole_credential"


def test_an_exported_extra_env_file_and_example_email_stay_out(tmp_path):
    extra = tmp_path / "extra.env"
    extra.write_text(
        "GVF_DOTENV_SENTINEL=leaked\nOPENAI_API_KEY=extra-file-key\n",
        encoding="utf-8",
    )
    env = {k: v for k, v in os.environ.items() if k != "GVF_DOTENV_SENTINEL"}
    env.update(GVF_EXTRA_ENV_FILE=str(extra), NCBI_EMAIL="you@example.org")
    node = (
        f"{Path(__file__).relative_to(REPO)}"
        "::test_inherited_runtime_configuration_is_cleared"
    )

    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", node],
        cwd=REPO,
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )

    assert result.returncode == 0, result.stdout[-3000:]
    assert "1 passed" in result.stdout


def test_offline_tests_see_only_the_placeholder_provider_key():
    for name in (
        "OPENAI_API_KEY",
        "AZURE_AI_API_KEY",
        "MODEL_PROVIDER",
        "TIER3_MODELS",
    ):
        assert name not in os.environ, name
    settings = get_settings()
    assert settings.model_provider == "anthropic"
    assert settings.model_provider_reason == "sole_credential"


def test_litellm_import_loads_no_dotenv_under_the_suite(tmp_path):
    """LiteLLM's DEV-mode import loads the nearest .env; the suite disables it."""
    (tmp_path / ".env").write_text("GVF_DOTENV_SENTINEL=leaked\n", encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if k != "GVF_DOTENV_SENTINEL"}
    env["LITELLM_LOCAL_MODEL_COST_MAP"] = "True"
    probe = "import os, litellm; print(os.environ.get('GVF_DOTENV_SENTINEL', 'absent'))"

    result = subprocess.run(
        [sys.executable, "-c", probe],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )

    assert result.returncode == 0, result.stderr[-500:]
    assert result.stdout.strip().splitlines()[-1] == "absent"
