"""A configuration error never carries a credential into output.

A Settings model validator's input is the whole environment mapping, API keys
included, and pydantic's default error text echoes that input. ``Settings``
therefore hides its input in errors (``hide_input_in_errors``). The helpers in
``cli/gvf_run.py`` are a second layer for any other pydantic text: they keep
only validation messages and hide ``input_value=`` segments, including half a
segment left by a cut stderr tail. The tests check that a sentinel credential
reaches none of the doctor's status or log lines, RUN_STATUS.json,
RUN_REPORT.md, the run log, or the ``gvf extract`` console output.
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import pytest
from pydantic import BaseModel, ValidationError, model_validator
from typer.testing import CliRunner

import cli
import cli.automated_workflow as workflow
import cli.gvf_run as gvf_run
from config.settings import Settings

SENTINEL = "S3NT1NEL-K3Y"


def _failing_settings_error(monkeypatch, *, email: str | None = None) -> Exception:
    """A real Settings validation error raised while SENTINEL is a credential.

    ``WILEY_API_KEY`` is read after ``NCBI_EMAIL``, so pydantic's default text
    would end its (middle-truncated) rendering of the input mapping with it.
    """
    if email is None:
        monkeypatch.delenv("NCBI_EMAIL", raising=False)
    else:
        monkeypatch.setenv("NCBI_EMAIL", email)
    monkeypatch.setenv("WILEY_API_KEY", SENTINEL)
    with pytest.raises(ValidationError) as excinfo:
        Settings()
    return excinfo.value


class _EchoingModel(BaseModel):
    """A model with pydantic's default error text, which echoes its input."""

    NCBI_EMAIL: str

    @model_validator(mode="before")
    @classmethod
    def _needs_email(cls, data):
        raise ValueError("NCBI_EMAIL is required")


def _echoing_error_text() -> str:
    """pydantic error text whose input mapping carries SENTINEL."""
    with pytest.raises(ValidationError) as excinfo:
        _EchoingModel.model_validate({"NCBI_EMAIL": "", "WILEY_API_KEY": SENTINEL})
    text = str(excinfo.value)
    assert SENTINEL in text  # pydantic's default text leaks it
    return text


def test_settings_errors_never_echo_their_input(monkeypatch):
    exc = _failing_settings_error(monkeypatch)

    assert SENTINEL not in str(exc)
    assert SENTINEL not in repr(exc)
    assert "input_value" not in str(exc)


@pytest.fixture
def offline_probes(monkeypatch):
    """The real doctor without its NCBI, browser and cookie probes."""
    import requests

    class _Reply:
        status_code = 200

    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: _Reply())
    monkeypatch.setattr(gvf_run, "browser_recovery_status", lambda: {"available": True})
    monkeypatch.setattr(gvf_run, "institutional_auth_status", lambda: {"ready": True})


def test_error_text_keeps_only_the_validation_messages(monkeypatch):
    exc = _failing_settings_error(monkeypatch)

    text = gvf_run.error_text(exc)

    assert SENTINEL not in text
    assert "NCBI_EMAIL" in text
    wrapped = RuntimeError(f"settings failed: {_echoing_error_text()}")
    assert SENTINEL not in gvf_run.error_text(wrapped)
    assert "settings failed" in gvf_run.error_text(wrapped)


def test_a_field_error_names_the_setting_but_not_its_value():
    class _Strict(BaseModel):
        retries: int

    with pytest.raises(ValidationError) as excinfo:
        _Strict.model_validate({"retries": SENTINEL})

    text = gvf_run.error_text(excinfo.value)

    assert text.startswith("retries: ")
    assert SENTINEL not in text


def test_doctor_status_and_log_carry_no_credential(monkeypatch, offline_probes, caplog):
    _failing_settings_error(monkeypatch)

    status = gvf_run.doctor()
    with caplog.at_level("INFO", logger=gvf_run.logger.name):
        problems, _ = gvf_run._doctor_findings(
            status, full_coverage=False, extraction_model=None, vf_enrich=True
        )

    assert status["ok"] is False
    assert any("configuration does not load" in p for p in problems)
    assert any("NCBI_EMAIL" in p for p in problems)
    assert SENTINEL not in json.dumps(status, default=str)
    assert SENTINEL not in caplog.text


def test_a_run_the_doctor_stops_logs_no_credential(
    tmp_path, monkeypatch, offline_probes, caplog
):
    _failing_settings_error(monkeypatch)
    monkeypatch.setenv("GVF_PREFLIGHT_SKIP", "1")

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE", email="", output=tmp_path / "out", corpus_sync=False
    )

    assert rc == 2
    assert "configuration does not load" in caplog.text
    assert SENTINEL not in caplog.text


def _quiet_pipeline(monkeypatch) -> None:
    monkeypatch.setenv("GVF_PREFLIGHT_SKIP", "1")
    monkeypatch.setattr(
        gvf_run,
        "doctor",
        lambda: {"ok": True, "required": {}, "llm_providers": {}, "unlocks": {}},
    )
    monkeypatch.setattr(gvf_run, "step_count_repair", lambda db, rules=None: {})
    monkeypatch.setattr(
        gvf_run, "step_paper_final_check_gate", lambda db: {"skipped": "fixture"}
    )


def _extract_with_db(*, gene, output_dir, **_kwargs) -> Path:
    run_dir = Path(output_dir) / gene / "run1"
    run_dir.mkdir(parents=True)
    connection = sqlite3.connect(run_dir / f"{gene}.db")
    connection.execute("CREATE TABLE papers (pmid TEXT PRIMARY KEY)")
    connection.commit()
    connection.close()
    return run_dir


def test_stage_errors_reach_status_report_and_log_without_the_credential(
    tmp_path, monkeypatch, caplog
):
    exc = _failing_settings_error(monkeypatch)
    _quiet_pipeline(monkeypatch)
    monkeypatch.setattr(gvf_run, "step_extract", _extract_with_db)

    def raise_settings_error(db):
        raise exc

    monkeypatch.setattr(gvf_run, "step_somatic_check", raise_settings_error)
    monkeypatch.setattr(gvf_run, "step_trust_gate", raise_settings_error)

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
        skip=["layers", "source-qc", "paper-final-check", "metadata-backfill"],
    )

    run_dir = tmp_path / "out" / "TESTGENE" / "run1"
    status_text = (run_dir / "RUN_STATUS.json").read_text(encoding="utf-8")
    report_text = (run_dir / "RUN_REPORT.md").read_text(encoding="utf-8")
    assert rc == gvf_run.EXIT_STAGE_WARNINGS  # the somatic check failed
    status = json.loads(status_text)
    assert any("trust gate failed: Value error" in w for w in status["stage_warnings"])
    assert any("somatic check failed" in f for f in status["stage_failures"])
    for text in (status_text, report_text, caplog.text):
        assert SENTINEL not in text


def test_an_extraction_error_is_persisted_without_the_credential(
    tmp_path, monkeypatch, caplog
):
    exc = _failing_settings_error(monkeypatch)
    _quiet_pipeline(monkeypatch)

    def failing_workflow(**_kwargs):
        raise exc

    monkeypatch.setattr(
        workflow, "automated_variant_extraction_workflow", failing_workflow
    )

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@lab.test",
        output=tmp_path / "out",
        source_recovery=False,
        corpus_sync=False,
    )

    [status_path] = (tmp_path / "out" / "TESTGENE").glob("*/RUN_STATUS.json")
    status = json.loads(status_path.read_text(encoding="utf-8"))
    assert rc == 3
    assert status["status"] == "failed"
    assert any(f.startswith("extract: Value error") for f in status["stage_failures"])
    assert SENTINEL not in status_path.read_text(encoding="utf-8")
    assert SENTINEL not in caplog.text


def test_a_child_stderr_tail_has_its_validation_input_hidden(caplog):
    stderr_tail = _echoing_error_text()

    with caplog.at_level("ERROR", logger=gvf_run.logger.name):
        gvf_run.logger.error("source-recovery refresh failed: %s", stderr_tail)

    assert SENTINEL not in caplog.text
    assert "input_value=<hidden>" in caplog.text


def test_a_tail_cut_inside_the_input_still_hides_it(caplog):
    text = _echoing_error_text()
    at = text.index(SENTINEL)
    # A tail that starts inside the input mapping, and a head that stops there.
    pieces = (text[at - 3 :], text[: at + len(SENTINEL)])

    for piece in pieces:
        assert SENTINEL in piece
        assert SENTINEL not in gvf_run.hide_validation_input(piece)
    with caplog.at_level("ERROR", logger=gvf_run.logger.name):
        gvf_run.logger.error("refresh failed: %s", pieces[0])
    assert SENTINEL not in caplog.text


def test_gvf_extract_prints_no_credential(monkeypatch, tmp_path):
    exc = _failing_settings_error(monkeypatch, email="you@example.org")
    monkeypatch.setattr(cli, "initialize_runtime", lambda: None)
    monkeypatch.setattr(
        cli,
        "automated_variant_extraction_workflow",
        lambda **_kw: pytest.fail("extraction ran on an invalid configuration"),
    )
    args = ["extract", "SCN5A", "--output", str(tmp_path), "--email"]

    refused = CliRunner().invoke(cli.app, [*args, "you@example.org"])

    assert refused.exit_code == 1
    assert "configuration does not load" in refused.output
    assert SENTINEL not in refused.output

    def failing_workflow(**_kwargs):
        raise exc

    monkeypatch.setattr(cli, "automated_variant_extraction_workflow", failing_workflow)

    failed = CliRunner().invoke(cli.app, [*args, "x@lab.test"])

    assert failed.exit_code == 1
    assert "Workflow failed with error" in failed.output
    assert SENTINEL not in failed.output
