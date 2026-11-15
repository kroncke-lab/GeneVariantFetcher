"""A fresh clone on any operating system needs no workstation-specific path.

Covers the persistent browser profile location, the variantFeatures database the
enrichment step reads, the order of the corpus refusal message, and the
example email address collaborator-facing files show.
"""

from __future__ import annotations

import re
import sqlite3
import stat
import sys
import types
from pathlib import Path

import pytest

import cli.gvf_run as gvf_run
import harvesting.browser_html.browser_pool as browser_pool
import scripts.enrich_from_variantfeatures as enrich
import utils.local_storage as local_storage

REPO = Path(__file__).resolve().parents[2]


# ---------------------------------------------------------------------------
# Persistent browser profile
# ---------------------------------------------------------------------------


def test_default_browser_profile_lives_in_the_repo_state_directory():
    assert browser_pool.DEFAULT_PROFILE_DIR == REPO / ".gvf" / "browser_profile"
    assert "Library" not in browser_pool.DEFAULT_PROFILE_DIR.parts


def _fake_playwright(monkeypatch, launched: list):
    class Context:
        def add_init_script(self, script):
            pass

    class Chromium:
        def launch_persistent_context(self, user_data_dir, **kwargs):
            launched.append(user_data_dir)
            return Context()

    class Runtime:
        chromium = Chromium()

    class Starter:
        def start(self):
            return Runtime()

    sync_api = types.ModuleType("playwright.sync_api")
    sync_api.sync_playwright = Starter
    monkeypatch.setitem(sys.modules, "playwright", types.ModuleType("playwright"))
    monkeypatch.setitem(sys.modules, "playwright.sync_api", sync_api)


def test_profile_mode_without_a_path_uses_the_private_default(monkeypatch, tmp_path):
    launched: list = []
    _fake_playwright(monkeypatch, launched)
    profile = tmp_path / ".gvf" / "browser_profile"
    monkeypatch.setattr(browser_pool, "DEFAULT_PROFILE_DIR", profile)

    browser_pool.BrowserPool(use_profile=True).start()

    assert launched == [str(profile)]
    assert stat.S_IMODE(profile.stat().st_mode) == 0o700


def test_an_explicit_profile_path_still_wins(monkeypatch, tmp_path):
    launched: list = []
    _fake_playwright(monkeypatch, launched)
    monkeypatch.setattr(browser_pool, "DEFAULT_PROFILE_DIR", tmp_path / "unused")

    browser_pool.BrowserPool(use_profile=True, profile_path=str(tmp_path / "p")).start()

    assert launched == [str(tmp_path / "p")]
    assert not (tmp_path / "unused").exists()


# ---------------------------------------------------------------------------
# variantFeatures database: one setting for the run and the enrichment script
# ---------------------------------------------------------------------------


def test_enrichment_defaults_to_the_resolved_variantfeatures_db(monkeypatch, tmp_path):
    seen = []
    configured = tmp_path / "variants.db"
    monkeypatch.setattr(enrich, "default_variantfeatures_db_path", lambda: configured)

    def stop_at_load(vf, gene):
        seen.append(vf)
        raise SystemExit(7)

    monkeypatch.setattr(enrich, "load_vf", stop_at_load)
    monkeypatch.setattr(
        sys,
        "argv",
        ["enrich_from_variantfeatures.py", "--gene", "KCNH2", "--db", "run.db"],
    )

    with pytest.raises(SystemExit):
        enrich.main()

    assert seen == [configured]


def test_enrichment_without_a_database_stops_with_the_setting_to_use(
    monkeypatch, capsys
):
    monkeypatch.setattr(enrich, "default_variantfeatures_db_path", lambda: None)
    monkeypatch.setattr(
        sys,
        "argv",
        ["enrich_from_variantfeatures.py", "--gene", "KCNH2", "--db", "run.db"],
    )

    assert enrich.main() == 2
    assert "VARIANTFEATURES_DB" in capsys.readouterr().err


@pytest.mark.parametrize("discovery", ["allowed", "disabled"])
def test_vf_enrich_step_passes_the_run_resolved_database(
    monkeypatch, tmp_path, discovery
):
    # An explicit VARIANTFEATURES_DB is configuration, not a guess, so it is
    # used whether or not local-data discovery is switched off.
    monkeypatch.setenv(
        "GVF_DISABLE_LOCAL_DATA", "1" if discovery == "disabled" else "0"
    )
    vf_db = tmp_path / "variants.db"
    vf_db.write_bytes(b"SQLite format 3\x00")
    monkeypatch.setenv("VARIANTFEATURES_DB", str(vf_db))
    captured: dict = {}

    def fake_enrich(gene, db, **kwargs):
        captured.update(kwargs)
        return {"enriched": True, "quarantined": True}

    import pipeline.vf_enrichment as vf_enrichment

    monkeypatch.setattr(vf_enrichment, "enrich_and_quarantine", fake_enrich)
    monkeypatch.setenv("GVF_PREFLIGHT_SKIP", "1")
    monkeypatch.setattr(
        gvf_run,
        "doctor",
        lambda: {"ok": True, "required": {}, "llm_providers": {}, "unlocks": {}},
    )
    monkeypatch.setattr(gvf_run, "step_trust_gate", lambda db: {})
    monkeypatch.setattr(gvf_run, "step_count_repair", lambda db, rules=None: {})
    monkeypatch.setattr(
        gvf_run, "step_paper_final_check_gate", lambda db: {"skipped": "fixture"}
    )

    def fake_extract(*, gene, output_dir, **_kwargs):
        run_dir = Path(output_dir) / gene / "run1"
        run_dir.mkdir(parents=True)
        sqlite3.connect(run_dir / f"{gene}.db").close()
        return run_dir

    monkeypatch.setattr(gvf_run, "step_extract", fake_extract)
    quiet = ["layers", "source-qc", "paper-final-check", "metadata-backfill"]
    quiet += [t for t in ("somatic-check",) if t in gvf_run.SKIP_TOKENS]

    gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
        skip=quiet,
    )

    assert captured.get("vf_db") == vf_db
    assert gvf_run._variantfeatures_status() == {
        "available": True,
        "path": str(vf_db),
    }


# ---------------------------------------------------------------------------
# Corpus refusal message
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("state", ["absent", "local"])
def test_corpus_refusal_names_the_local_opt_in_first(monkeypatch, tmp_path, state):
    monkeypatch.setattr(local_storage, "_ANCHORS", (tmp_path,))
    monkeypatch.delenv(local_storage.ALLOW_LOCAL_ENV, raising=False)
    if state == "local":
        (tmp_path / "corpus").mkdir()

    with pytest.raises(local_storage.LocalStorageError) as excinfo:
        local_storage.require_external_storage(tmp_path / "corpus")

    message = str(excinfo.value)
    opt_in = message.index(f"{local_storage.ALLOW_LOCAL_ENV}=1")
    assert opt_in < message.index("GVF_CORPUS_DIR")
    assert opt_in < message.index("ln -s")
    assert "mount" not in message.lower()
    # gvf-run's corpus sync logs only the last 300 characters of the error.
    assert local_storage.ALLOW_LOCAL_ENV in ("ERROR: " + message)[-300:]


def test_a_detached_drive_is_still_told_to_mount_it(monkeypatch, tmp_path):
    monkeypatch.setattr(local_storage, "_ANCHORS", (tmp_path,))
    monkeypatch.setenv(local_storage.ALLOW_LOCAL_ENV, "0")
    (tmp_path / "corpus").symlink_to("/Volumes/SomeOtherDisk/research/corpus")

    with pytest.raises(local_storage.LocalStorageError) as excinfo:
        local_storage.require_external_storage(tmp_path / "corpus")

    assert "mount it at /Volumes/SomeOtherDisk" in str(excinfo.value)


# ---------------------------------------------------------------------------
# Collaborator-facing examples
# ---------------------------------------------------------------------------

COLLABORATOR_FACING = (
    "README.md",
    "docs/QUICKSTART.md",
    "docs/NEW_GENE_RUNBOOK.md",
    "Makefile",
    ".env.example",
)


@pytest.mark.parametrize("relative", COLLABORATOR_FACING)
def test_collaborator_facing_examples_use_a_placeholder_email(relative):
    text = (REPO / relative).read_text(encoding="utf-8")

    assert "brett.kroncke@" not in text


def test_env_example_ships_the_local_cache_opt_in():
    text = (REPO / ".env.example").read_text(encoding="utf-8")

    assert re.search(r"^GVF_ALLOW_LOCAL_CORPUS=1$", text, re.MULTILINE)
