"""The gvf-run doctor resolves the provider and every stage's model up front.

A run must not pass Step 1 and then fail at its first model call because a key
for some *other* provider was configured, and a stage that cannot run must be
named before any work starts (or recorded as not run when it skips itself).
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import pytest

import cli.gvf_run as gvf_run

PROVIDER_ENV = (
    "ANTHROPIC_API_KEY",
    "OPENAI_API_KEY",
    "AZURE_AI_API_KEY",
    "AZURE_AI_API_BASE",
    "MODEL_PROVIDER",
)
AZURE_BASE = "https://res.services.ai.azure.com/openai/v1"


def _env(monkeypatch, **env: str) -> None:
    for name in PROVIDER_ENV:
        monkeypatch.delenv(name, raising=False)
    for name, value in env.items():
        monkeypatch.setenv(name, value)


def _stage(plan: dict, prefix: str) -> dict:
    return next(row for row in plan["stages"] if row["stage"].startswith(prefix))


# ---------------------------------------------------------------------------
# model_plan
# ---------------------------------------------------------------------------


def test_an_openai_only_user_gets_an_openai_plan_and_is_told_why(monkeypatch):
    _env(monkeypatch, OPENAI_API_KEY="o-key")

    plan = gvf_run.model_plan()

    assert plan["problems"] == []
    assert plan["provider"] == "openai"
    assert "OPENAI_API_KEY is the only provider API key" in plan["summary"]
    for prefix in (
        "Tier 2",
        "Tier 3 extraction",
        "Tier 3 adjudication",
        "Table",
        "Figure and pedigree vision",
    ):
        row = _stage(plan, prefix)
        assert row["state"] == "runs", row
        assert all(
            not model.startswith(("anthropic/", "azure_ai/")) for model in row["models"]
        )
    assert _stage(plan, "Count recovery")["state"] == "off"
    assert _stage(plan, "Full-coverage walk")["state"] == "opt-in"


def test_an_explicit_provider_without_its_key_fails_naming_the_variable(monkeypatch):
    _env(monkeypatch, MODEL_PROVIDER="openai", ANTHROPIC_API_KEY="a-key")

    plan = gvf_run.model_plan()

    assert plan["provider"] == "openai"
    assert len(plan["problems"]) == 1
    assert "set by MODEL_PROVIDER" in plan["problems"][0]
    assert "needs OPENAI_API_KEY" in plan["problems"][0]


def test_several_non_default_keys_ask_for_a_provider(monkeypatch):
    _env(
        monkeypatch,
        OPENAI_API_KEY="o",
        AZURE_AI_API_KEY="z",
        AZURE_AI_API_BASE=AZURE_BASE,
    )

    plan = gvf_run.model_plan()

    assert plan["provider"] == "anthropic"
    [problem] = plan["problems"]
    assert "needs ANTHROPIC_API_KEY" in problem
    assert "MODEL_PROVIDER to openai or azure" in problem


def test_a_stage_pointed_at_another_provider_fails_before_work(monkeypatch):
    _env(
        monkeypatch,
        OPENAI_API_KEY="o-key",
        TABLE_ROUTER_MODEL="azure_ai/Kimi-K2.6-1",
    )

    plan = gvf_run.model_plan()

    assert _stage(plan, "Table router")["state"] == "blocked"
    [problem] = plan["problems"]
    assert problem.startswith("Table router would fail at its first call")
    assert "AZURE_AI_API_KEY and AZURE_AI_API_BASE" in problem
    assert "TABLE_ROUTER_MODEL" in problem
    assert "ENABLE_TABLE_ROUTER" in problem


def test_the_default_on_figure_reader_checks_its_vision_model(monkeypatch):
    _env(monkeypatch, OPENAI_API_KEY="o-key", VISION_MODEL="azure_ai/gpt-5.3-codex-1")

    plan = gvf_run.model_plan()

    [problem] = plan["problems"]
    assert problem.startswith("Figure and pedigree vision would fail")
    assert "VISION_MODEL" in problem


def test_a_disabled_stage_is_not_checked(monkeypatch):
    _env(
        monkeypatch,
        OPENAI_API_KEY="o-key",
        TABLE_ROUTER_MODEL="azure_ai/Kimi-K2.6-1",
        ENABLE_TABLE_ROUTER="false",
    )

    plan = gvf_run.model_plan()

    assert plan["problems"] == []
    assert _stage(plan, "Table router")["state"] == "off"


def test_enabled_count_recovery_on_an_unconfigured_provider_fails(monkeypatch):
    _env(
        monkeypatch,
        ANTHROPIC_API_KEY="a-key",
        COUNT_RECOVERY_ENABLED="true",
        COUNT_RECOVERY_MODEL="azure_ai/gpt-5.6-sol",
    )

    plan = gvf_run.model_plan()

    [problem] = plan["problems"]
    assert problem.startswith("Count recovery (Step 3.55) would fail")
    assert "COUNT_RECOVERY_ENABLED" in problem


def test_enabled_count_recovery_follows_the_provider(monkeypatch):
    _env(monkeypatch, OPENAI_API_KEY="o-key", COUNT_RECOVERY_ENABLED="true")

    plan = gvf_run.model_plan()

    assert plan["problems"] == []
    row = _stage(plan, "Count recovery")
    assert row["state"] == "runs"
    assert row["models"] == ["gpt-4o"]


def test_an_unreachable_final_check_is_recorded_as_not_run(monkeypatch):
    _env(monkeypatch, ANTHROPIC_API_KEY="a-key", PAPER_FINAL_CHECK_ENABLED="true")

    plan = gvf_run.model_plan()

    assert plan["problems"] == []
    assert _stage(plan, "Per-paper final check")["state"] == "skipped"
    [not_run] = plan["not_run"]
    assert not_run.startswith("Per-paper final check (Step 3.8) did not run")
    assert "AZURE_AI_API_KEY" in not_run


def test_no_key_at_all_is_a_problem_without_leaking_other_credentials(monkeypatch):
    _env(monkeypatch)
    monkeypatch.setenv("ELSEVIER_API_KEY", "elsevier-secret-value")

    plan = gvf_run.model_plan()

    assert plan["stages"] == []
    [problem] = plan["problems"]
    assert "ANTHROPIC_API_KEY" in problem
    assert "elsevier-secret-value" not in json.dumps(plan)


# ---------------------------------------------------------------------------
# doctor + _doctor_findings
# ---------------------------------------------------------------------------


@pytest.fixture
def offline_doctor(monkeypatch):
    """Run the real doctor without its browser, cookie and NCBI probes."""
    import requests

    class _Reply:
        status_code = 200

    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: _Reply())
    monkeypatch.setattr(gvf_run, "browser_recovery_status", lambda: {"available": True})
    monkeypatch.setattr(gvf_run, "institutional_auth_status", lambda: {"ready": True})
    monkeypatch.setenv("NCBI_EMAIL", "doctor@lab.test")


def _findings(status: dict, **invocation):
    invocation.setdefault("full_coverage", False)
    invocation.setdefault("extraction_model", None)
    invocation.setdefault("vf_enrich", False)
    return gvf_run._doctor_findings(status, **invocation)


def _shown(status: dict, prefix: str) -> dict:
    """A stage row as the last _doctor_findings call judged and logged it."""
    rows = status["model_plan"]["shown"]
    return next(row for row in rows if row["stage"].startswith(prefix))


def test_doctor_fails_an_openai_key_under_an_explicit_anthropic_provider(
    monkeypatch, offline_doctor
):
    _env(monkeypatch, MODEL_PROVIDER="anthropic", OPENAI_API_KEY="o-key")

    status = gvf_run.doctor()
    problems, _ = _findings(status)

    assert status["required"]["LLM provider credentials (anthropic)"] is False
    assert any("needs ANTHROPIC_API_KEY" in p for p in problems)


def test_doctor_passes_a_sole_openai_key(monkeypatch, offline_doctor):
    _env(monkeypatch, OPENAI_API_KEY="o-key")

    status = gvf_run.doctor()
    problems, _ = _findings(status)

    assert status["ok"] is True
    assert problems == []
    assert status["required"]["LLM provider credentials (openai)"] is True
    assert status["required"]["NCBI_EMAIL"] is True


def test_the_provider_key_display_does_not_count_a_placeholder(
    monkeypatch, offline_doctor
):
    _env(
        monkeypatch,
        MODEL_PROVIDER="anthropic",
        ANTHROPIC_API_KEY="a-key",
        OPENAI_API_KEY="sk-your-openai-key",
        AZURE_AI_API_KEY="z-key",
    )

    status = gvf_run.doctor()

    # Azure's key is shown as set without its endpoint; the stages judge that.
    assert status["llm_providers"] == {
        "ANTHROPIC_API_KEY": True,
        "OPENAI_API_KEY": False,
        "AZURE_AI_API_KEY": True,
    }


def test_the_provider_key_display_survives_a_configuration_that_does_not_load(
    monkeypatch, offline_doctor
):
    _env(monkeypatch, ANTHROPIC_API_KEY="a-key", OPENAI_API_KEY="changeme")
    monkeypatch.setenv("NCBI_EMAIL", "your_email@example.com")

    status = gvf_run.doctor()

    assert status["ok"] is False
    assert status["model_plan"]["error"]
    assert status["llm_providers"] == {
        "ANTHROPIC_API_KEY": True,
        "OPENAI_API_KEY": False,
        "AZURE_AI_API_KEY": False,
    }


# ---------------------------------------------------------------------------
# Stages judged for the invocation, not the settings alone
# ---------------------------------------------------------------------------


def test_a_skipped_count_recovery_needs_no_credentials(monkeypatch):
    _env(
        monkeypatch,
        OPENAI_API_KEY="o-key",
        COUNT_RECOVERY_ENABLED="true",
        COUNT_RECOVERY_MODEL="azure_ai/gpt-5.6-sol",
    )
    status = {"model_plan": gvf_run.model_plan()}

    assert _findings(status)[0]  # a plain run would call it
    for token in ("count-recovery", "trust-gate"):
        problems, _ = _findings(status, skip=frozenset({token}))
        assert problems == [], token
        row = _shown(status, "Count recovery")
        assert (row["state"], row["switch"]) == ("off", f"--skip {token}")


def test_a_rerun_that_calls_no_model_needs_no_provider_key(monkeypatch):
    _env(monkeypatch, MODEL_PROVIDER="anthropic", OPENAI_API_KEY="o-key")
    status = {"required": {}, "model_plan": gvf_run.model_plan()}

    problems, _ = _findings(
        status, skip=frozenset({"extract", "layers", "source-qc", "source-recovery"})
    )

    assert problems == []
    assert "LLM provider credentials (anthropic)" not in status["required"]
    assert {row["state"] for row in status["model_plan"]["shown"]} <= {"off", "opt-in"}


def test_explicit_pmids_skip_the_tier2_model(monkeypatch):
    _env(monkeypatch, OPENAI_API_KEY="o-key", TIER2_MODEL="azure_ai/gpt-5.4")
    status = {"model_plan": gvf_run.model_plan()}

    [problem] = _findings(status)[0]
    assert problem.startswith("Tier 2 relevance filter would fail")
    assert _findings(status, pmid_file=True)[0] == []


def test_skipped_layers_skip_the_vision_model_unless_figure_ocr_runs(monkeypatch):
    _env(monkeypatch, OPENAI_API_KEY="o-key", VISION_MODEL="azure_ai/gpt-5.4")
    status = {"model_plan": gvf_run.model_plan()}

    assert _findings(status, skip=frozenset({"layers"}))[0] == []
    monkeypatch.setenv("GVF_EXTRACT_FIGURE_TEXT", "1")
    [problem] = _findings(status, skip=frozenset({"layers"}))[0]
    assert problem.startswith("Figure and pedigree vision would fail")
    assert _findings(status, skip=frozenset({"layers"}), source_recovery=False)[0] == []


def test_source_recovery_re_extracts_even_when_extraction_is_skipped(monkeypatch):
    _env(monkeypatch, OPENAI_API_KEY="o-key", TIER3_MODELS="azure_ai/grok-4.3")
    status = {"model_plan": gvf_run.model_plan()}

    [problem] = _findings(status, skip=frozenset({"extract"}))[0]
    assert problem.startswith("Tier 3 extraction would fail")
    assert (
        _findings(status, skip=frozenset({"extract"}), source_recovery=False)[0] == []
    )


def test_a_skipped_stage_is_not_reported_as_not_run(monkeypatch):
    _env(monkeypatch, ANTHROPIC_API_KEY="a-key", PAPER_FINAL_CHECK_ENABLED="true")
    status = {"model_plan": gvf_run.model_plan()}

    assert len(_findings(status)[1]) == 1
    assert _findings(status, skip=frozenset({"paper-final-check"})) == ([], [])


# ---------------------------------------------------------------------------
# Extraction triage
# ---------------------------------------------------------------------------


def test_llm_triage_checks_its_model(monkeypatch):
    _env(monkeypatch, OPENAI_API_KEY="o-key")
    status = {"model_plan": gvf_run.model_plan()}
    triage = {
        "extraction_top_n": 10,
        "extraction_triage_mode": "llm",
        "extraction_triage_model": "azure_ai/gpt-5.4",
    }

    [problem] = _findings(status, **triage)[0]
    assert problem.startswith("Extraction triage (priority pass) would fail")
    assert "--extraction-triage-model" in problem
    assert "AZURE_AI_API_KEY" in problem
    # No priority pass, deterministic triage, no LLM calls allowed, or the
    # extraction skipped: no triage call is made.
    for change in (
        {"extraction_top_n": None},
        {"extraction_triage_mode": "deterministic"},
        {"extraction_triage_max_llm": 0},
        {"skip": frozenset({"extract"})},
    ):
        assert _findings(status, **(triage | change))[0] == [], change
    # A full-coverage run seeds the priority pass without --extraction-top-n.
    seeded = triage | {"extraction_top_n": None, "full_coverage": True}
    assert len(_findings(status, **seeded)[0]) == 1


def test_llm_triage_reads_the_workflow_variables(monkeypatch):
    _env(
        monkeypatch,
        OPENAI_API_KEY="o-key",
        GVF_EXTRACTION_TOP_N="10",
        GVF_EXTRACTION_TRIAGE_MODE="hybrid",
        GVF_EXTRACTION_TRIAGE_MODEL="azure_ai/gpt-5.4",
    )
    status = {"model_plan": gvf_run.model_plan()}

    [problem] = _findings(status)[0]
    assert problem.startswith("Extraction triage")
    # The CLI value wins over the variable, as in the workflow.
    assert _findings(status, extraction_triage_model="gpt-4o-mini")[0] == []


def test_llm_triage_defaults_to_the_tier2_model(monkeypatch, caplog):
    _env(monkeypatch, OPENAI_API_KEY="o-key")
    status = {"model_plan": gvf_run.model_plan()}

    with caplog.at_level("INFO", logger=gvf_run.logger.name):
        problems, _ = _findings(
            status, extraction_top_n=5, extraction_triage_mode="hybrid"
        )

    assert problems == []
    row = _shown(status, "Extraction triage")
    assert (row["state"], row["models"]) == ("runs", ["gpt-4o-mini"])
    assert "Extraction triage (priority pass)" in caplog.text


# ---------------------------------------------------------------------------
# Azure deployment names
# ---------------------------------------------------------------------------


def test_a_default_azure_deployment_the_docs_never_ask_for_is_flagged(monkeypatch):
    _env(
        monkeypatch,
        MODEL_PROVIDER="azure",
        AZURE_AI_API_KEY="z-key",
        AZURE_AI_API_BASE=AZURE_BASE,
    )
    status = {"model_plan": gvf_run.model_plan()}

    problems, warnings = _findings(status)

    assert problems == []
    [warning] = warnings
    assert warning.startswith("Figure and pedigree vision calls the Azure deployment")
    assert "gpt-5.3-codex-1" in warning and "VISION_MODEL" in warning
    # Named explicitly, or skipped, it is not flagged.
    assert _findings(status, skip=frozenset({"layers"}))[1] == []
    monkeypatch.setenv("VISION_MODEL", "azure_ai/gpt-5.3-codex-1")
    assert _findings({"model_plan": gvf_run.model_plan()})[1] == []


def test_a_renamed_deployment_flags_the_stage_still_on_the_old_name(monkeypatch):
    _env(
        monkeypatch,
        MODEL_PROVIDER="azure",
        AZURE_AI_API_KEY="z-key",
        AZURE_AI_API_BASE=AZURE_BASE,
        VISION_MODEL="azure_ai/my-vision",
        AZURE_DEPLOYMENT_GPT56_SOL="my-sol",
        COUNT_RECOVERY_ENABLED="true",
    )
    status = {"model_plan": gvf_run.model_plan()}

    [warning] = _findings(status)[1]
    assert warning.startswith("Count recovery (Step 3.55) calls the Azure deployment")
    assert "gpt-5.6-sol" in warning and "COUNT_RECOVERY_MODEL" in warning


def test_a_sole_azure_key_runs_every_default_stage_on_documented_deployments(
    monkeypatch,
):
    _env(monkeypatch, AZURE_AI_API_KEY="z-key", AZURE_AI_API_BASE=AZURE_BASE)
    status = {"model_plan": gvf_run.model_plan()}

    assert _findings(status, full_coverage=True) == ([], [])
    vision = _stage(status["model_plan"], "Figure and pedigree vision")
    assert vision["models"] == ["azure_ai/gpt-5.4"]


def test_findings_log_the_provider_and_the_stage_table(monkeypatch, caplog):
    _env(monkeypatch, OPENAI_API_KEY="o-key")
    status = {"model_plan": gvf_run.model_plan()}

    with caplog.at_level("INFO", logger=gvf_run.logger.name):
        problems, not_run = gvf_run._doctor_findings(
            status, full_coverage=False, extraction_model=None, vf_enrich=False
        )

    assert (problems, not_run) == ([], [])
    text = caplog.text
    assert "model provider: openai" in text
    assert "Table router" in text and "gpt-4o-mini" in text
    assert "[off: runs only with --full-coverage]" in text


def test_a_requested_full_coverage_walk_must_be_servable(monkeypatch):
    _env(monkeypatch, ANTHROPIC_API_KEY="a-key")
    status = {"model_plan": gvf_run.model_plan()}

    problems, _ = gvf_run._doctor_findings(
        status,
        full_coverage=True,
        extraction_model="azure_ai/gpt-5.4",
        vf_enrich=False,
    )
    assert len(problems) == 1
    assert "--extraction-model" in problems[0]
    assert "AZURE_AI_API_KEY" in problems[0]

    problems, _ = gvf_run._doctor_findings(
        status, full_coverage=True, extraction_model=None, vf_enrich=False
    )
    assert problems == []


def test_findings_name_missing_variantfeatures_and_corpus_cache(caplog):
    status = {
        "variantfeatures": {"available": False, "path": None},
        "local_storage_notes": ["corpus/ does not exist and ..."],
    }

    with caplog.at_level("WARNING", logger=gvf_run.logger.name):
        assert gvf_run._doctor_findings(
            status, full_coverage=False, extraction_model=None, vf_enrich=True
        ) == ([], [])

    assert "VARIANTFEATURES_DB" in caplog.text
    assert "wrong-gene" in caplog.text
    assert "corpus/ does not exist" in caplog.text


def test_a_stub_doctor_without_a_plan_adds_nothing():
    assert gvf_run._doctor_findings(
        {"ok": True, "required": {}},
        full_coverage=True,
        extraction_model="azure_ai/gpt-5.4",
        vf_enrich=True,
    ) == ([], [])


def test_doctor_notes_an_absent_corpus_without_the_local_opt_in(monkeypatch, tmp_path):
    import utils.local_storage as local_storage

    monkeypatch.setattr(local_storage, "_ANCHORS", (tmp_path,))
    monkeypatch.delenv("GVF_ALLOW_LOCAL_CORPUS", raising=False)
    status = {"required": {}, "ok": True}

    gvf_run._apply_local_storage_checks(status)

    assert status["ok"] is True
    [note] = status["local_storage_notes"]
    assert "GVF_ALLOW_LOCAL_CORPUS=1" in note

    monkeypatch.setenv("GVF_ALLOW_LOCAL_CORPUS", "1")
    status = {"required": {}, "ok": True}
    gvf_run._apply_local_storage_checks(status)
    assert status["local_storage_notes"] == []


# ---------------------------------------------------------------------------
# Step 1 wiring inside run_gvf_pipeline
# ---------------------------------------------------------------------------

QUIET = (
    "layers",
    "source-qc",
    "paper-final-check",
    "metadata-backfill",
    "vf-enrich",
    "somatic-check",
)


def _make_db(path: Path) -> None:
    connection = sqlite3.connect(path)
    connection.execute("CREATE TABLE papers (pmid TEXT PRIMARY KEY)")
    connection.commit()
    connection.close()


@pytest.fixture
def quiet_pipeline(monkeypatch):
    monkeypatch.setenv("GVF_PREFLIGHT_SKIP", "1")
    monkeypatch.setattr(
        gvf_run, "step_paper_final_check_gate", lambda db: {"skipped": "fixture"}
    )
    monkeypatch.setattr(gvf_run, "step_trust_gate", lambda db: {"trusted": 0})
    monkeypatch.setattr(gvf_run, "step_count_repair", lambda db, rules=None: {})

    def fake_extract(*, gene, output_dir, **_kwargs):
        run_dir = Path(output_dir) / gene / "run1"
        run_dir.mkdir(parents=True, exist_ok=True)
        _make_db(run_dir / f"{gene}.db")
        return run_dir

    monkeypatch.setattr(gvf_run, "step_extract", fake_extract)
    return [token for token in QUIET if token in gvf_run.SKIP_TOKENS]


def _plan_doctor():
    """The real model plan without the doctor's network and browser probes."""

    def doctor() -> dict:
        return {
            "ok": True,
            "required": {"NCBI_EMAIL": True},
            "recommended": {},
            "llm_providers": {},
            "unlocks": {},
            "ncbi_reachable": True,
            "model_plan": gvf_run.model_plan(),
        }

    return doctor


def test_a_stage_the_doctor_found_unrunnable_is_in_the_run_summary(
    tmp_path, monkeypatch, quiet_pipeline
):
    _env(monkeypatch, ANTHROPIC_API_KEY="a-key", PAPER_FINAL_CHECK_ENABLED="true")
    monkeypatch.setattr(gvf_run, "doctor", _plan_doctor())

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
        skip=[token for token in quiet_pipeline if token != "paper-final-check"],
    )

    status = json.loads(
        (tmp_path / "out" / "TESTGENE" / "run1" / "RUN_STATUS.json").read_text()
    )
    assert rc == 0
    [note] = [w for w in status["stage_warnings"] if "Per-paper final check" in w]
    assert note.startswith("Per-paper final check (Step 3.8) did not run")
    assert "AZURE_AI_API_KEY" in note


ROUTER_ON_AZURE = {"OPENAI_API_KEY": "o-key", "TABLE_ROUTER_MODEL": "azure_ai/Kimi"}


def test_a_doctor_problem_stops_the_run_before_extraction(
    tmp_path, monkeypatch, quiet_pipeline, caplog
):
    _env(monkeypatch, **ROUTER_ON_AZURE)
    monkeypatch.setattr(gvf_run, "doctor", _plan_doctor())
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        lambda **_kwargs: pytest.fail("extraction ran despite a doctor problem"),
    )

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
        skip=quiet_pipeline,
    )

    assert rc == 2
    assert "Table router would fail at its first call" in caplog.text


def test_a_doctor_check_overridden_by_skip_doctor_stays_in_the_status(
    tmp_path, monkeypatch, quiet_pipeline
):
    _env(monkeypatch, **ROUTER_ON_AZURE)
    monkeypatch.setattr(gvf_run, "doctor", _plan_doctor())

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
        skip=[*quiet_pipeline, "doctor"],
    )

    status = json.loads(
        (tmp_path / "out" / "TESTGENE" / "run1" / "RUN_STATUS.json").read_text()
    )
    assert rc == 0
    assert any(
        warning.startswith("doctor check overridden by --skip doctor: Table router")
        for warning in status["stage_warnings"]
    )


def test_the_run_passes_the_doctor_when_its_skips_drop_the_unservable_stages(
    tmp_path, monkeypatch, quiet_pipeline
):
    _env(
        monkeypatch,
        OPENAI_API_KEY="o-key",
        COUNT_RECOVERY_ENABLED="true",
        COUNT_RECOVERY_MODEL="azure_ai/gpt-5.6-sol",
        TIER2_MODEL="azure_ai/gpt-5.4",
    )
    monkeypatch.setattr(gvf_run, "doctor", _plan_doctor())
    pmid_file = tmp_path / "pmids.txt"
    pmid_file.write_text("12345\n", encoding="utf-8")

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        pmid_file=pmid_file,
        source_recovery=False,
        corpus_sync=False,
        skip=[*quiet_pipeline, "count-recovery"],
    )

    assert rc == 0


def test_a_post_extraction_rerun_runs_without_the_providers_key(
    tmp_path, monkeypatch, quiet_pipeline
):
    _env(monkeypatch, MODEL_PROVIDER="anthropic", OPENAI_API_KEY="o-key")
    monkeypatch.setattr(gvf_run, "doctor", _plan_doctor())
    run_dir = tmp_path / "out" / "TESTGENE" / "run1"
    run_dir.mkdir(parents=True)
    _make_db(run_dir / "TESTGENE.db")

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        corpus_sync=False,
        skip=[*quiet_pipeline, "extract", "source-recovery"],
    )

    assert rc == 0


@pytest.mark.parametrize(
    "env, walk_model",
    [
        ({"OPENAI_API_KEY": "o-key"}, "gpt-4o-mini"),
        ({"AZURE_AI_API_KEY": "z-key", "AZURE_AI_API_BASE": AZURE_BASE}, None),
    ],
)
def test_the_walk_defaults_to_the_model_the_doctor_showed(
    tmp_path, monkeypatch, quiet_pipeline, env, walk_model
):
    _env(monkeypatch, **env)
    plan = gvf_run.model_plan()
    shown = _stage(plan, "Full-coverage walk")["models"]
    assert shown == [walk_model or "azure_ai/gpt-5.4"]
    walked: list[str] = []
    monkeypatch.setattr(gvf_run, "doctor", lambda: {"ok": True, "required": {}})
    monkeypatch.setattr(
        gvf_run,
        "step_full_coverage_walk",
        lambda **kwargs: walked.append(kwargs["model"]) or {"walked": True},
    )
    monkeypatch.setattr(gvf_run, "step_carrier_guard", lambda db: {})

    gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
        skip=quiet_pipeline,
        full_coverage=True,
    )

    assert walked == shown


def test_run_report_lists_the_provider_and_each_stage_model(
    tmp_path, monkeypatch, quiet_pipeline
):
    _env(monkeypatch, OPENAI_API_KEY="o-key")
    monkeypatch.setenv("GVF_ALLOW_LOCAL_CORPUS", "1")
    status = {
        "ok": True,
        "required": {"NCBI_EMAIL": True},
        "model_plan": gvf_run.model_plan(),
        "local_storage": {"corpus": "local"},
    }
    monkeypatch.setattr(gvf_run, "doctor", lambda: status)
    monkeypatch.setattr(
        gvf_run, "step_full_coverage_walk", lambda **kwargs: {"walked": True}
    )
    monkeypatch.setattr(gvf_run, "step_carrier_guard", lambda db: {})

    gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
        skip=quiet_pipeline,
        full_coverage=True,
        extraction_model="gpt-4o",
    )

    report = (tmp_path / "out" / "TESTGENE" / "run1" / "RUN_REPORT.md").read_text()
    off = "  - Count recovery (Step 3.55): `gpt-4o`  [off: COUNT_RECOVERY_ENABLED]"
    assert "Model provider: openai (selected because OPENAI_API_KEY" in report
    assert "  - Table router: `gpt-4o-mini`" in report
    assert off in report
    # The walk this run asked for, with its model, not the plan's opt-in default.
    assert "  - Full-coverage walk (Step 2.5): `gpt-4o`\n" in report
    assert "  - corpus/: ✓ (local)" in report
