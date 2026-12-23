"""Offline synthetic regression tests for the recovery-layer transaction bug
and child-error surfacing across paper_scope, ingest_clinvar, ingest_pubtator,
run_all_layers, gvf_run.step_layers, and refresh_run_db.
"""

from __future__ import annotations

import io
import json
import logging
import sqlite3
import sys
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from types import SimpleNamespace

import pytest
import requests
from urllib3.exceptions import MaxRetryError, NewConnectionError

import cli.gvf_run as gvf_run
import harvesting.figure_variant_reader as fvr
import pipeline.pedigree_extractor as pe
import scripts.extract_figure_variants as efv
from harvesting.migrate_to_sqlite import create_database_schema
from scripts import refresh_run_db
from scripts.recall_recovery import ingest_clinvar, ingest_pubtator, run_all_layers
from utils.paper_scope import (
    NONHUMAN_ORTHOLOG_REASON,
    db_paper_scope_exclusions,
    purge_excluded_paper_evidence,
)
from utils.redact import redact_sensitive_text


def _make_synthetic_db(
    path: Path,
    *,
    with_exclusion: bool,
    stale_evidence: bool = False,
) -> None:
    con = create_database_schema(str(path))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000001', 'SYNTH1')")
    if with_exclusion:
        con.execute(
            "INSERT INTO papers (pmid, gene_symbol) VALUES ('90000002', 'SYNTH1')"
        )
        con.execute(
            """INSERT INTO extraction_metadata
               (pmid, model_used, paper_scope_exclusion_reason)
               VALUES ('90000002', 'synthetic-model', ?)""",
            (NONHUMAN_ORTHOLOG_REASON,),
        )
        if stale_evidence:
            con.execute(
                """INSERT INTO variants (variant_id, gene_symbol, protein_notation)
                   VALUES (1, 'SYNTH1', 'p.Gly50Val')"""
            )
            con.execute(
                """INSERT INTO variant_papers (variant_id, pmid, source_location)
                   VALUES (1, '90000002', 'Table 1')"""
            )
            con.execute(
                """INSERT INTO penetrance_data (variant_id, pmid, total_carriers_observed)
                   VALUES (1, '90000002', 3)"""
            )
    con.commit()
    con.close()


class _FakeResponse:
    def __init__(self, status_code: int = 200, payload: dict | None = None):
        self.status_code = status_code
        self._payload = payload or {}
        self.text = json.dumps(self._payload)

    def json(self) -> dict:
        return self._payload


def _clinvar_responder(queried_pmids: list[str]):
    def fake_get(url, params=None, timeout=None):
        params = params or {}
        if params.get("db") == "gene":
            return _FakeResponse(200, {"esearchresult": {"idlist": ["999999"]}})
        if params.get("db") == "pubmed":
            return _FakeResponse(
                200,
                {
                    "result": {
                        "90000001": {"title": "Human SYNTH1 clinical cohort"},
                    }
                },
            )
        if params.get("db") == "clinvar" and "term" in params:
            pmid = params["term"].split("[PMID]", 1)[0]
            queried_pmids.append(pmid)
            if pmid == "90000001":
                return _FakeResponse(200, {"esearchresult": {"idlist": ["7001"]}})
            return _FakeResponse(200, {"esearchresult": {"idlist": []}})
        if params.get("db") == "clinvar" and "id" in params:
            return _FakeResponse(
                200,
                {
                    "result": {
                        "7001": {
                            "title": "NM_000001.1(SYNTH1):c.100G>A (p.Arg34His)",
                            "variation_set": [],
                        }
                    }
                },
            )
        raise AssertionError(f"Unexpected ClinVar request: {url} {params}")

    return fake_get


def _pubtator_responder(queried_urls: list[str]):
    def fake_get(url, params=None, timeout=None):
        queried_urls.append(url)
        if "esearch.fcgi" in url:
            return _FakeResponse(200, {"esearchresult": {"idlist": ["999999"]}})
        return _FakeResponse(
            200,
            {
                "PubTator3": [
                    {
                        "id": "90000001",
                        "passages": [
                            {
                                "text": "Human SYNTH1 clinical cohort",
                                "annotations": [
                                    {
                                        "text": "p.Arg34His",
                                        "infons": {
                                            "type": "ProteinMutation",
                                            "identifier": (
                                                "CorrespondingGene:999999;"
                                                "HGVS:p.Arg34His"
                                            ),
                                        },
                                    }
                                ],
                            }
                        ],
                    }
                ]
            },
        )

    return fake_get


# --- 1. paper_scope transaction behavior -------------------------------------


def test_purge_excluded_paper_evidence_zero_rows_does_not_open_transaction(
    tmp_path: Path,
):
    db = tmp_path / "zero_purge.db"
    _make_synthetic_db(db, with_exclusion=True, stale_evidence=False)

    con = sqlite3.connect(str(db))
    try:
        assert db_paper_scope_exclusions(con) == {"90000002": NONHUMAN_ORTHOLOG_REASON}
        assert con.in_transaction is False

        assert purge_excluded_paper_evidence(con) == 0
        assert con.in_transaction is False

        # Subsequent explicit transaction start must not raise OperationalError.
        con.execute("BEGIN")
        con.commit()
    finally:
        con.close()


def test_purge_excluded_paper_evidence_nonzero_rows_preserves_caller_tx_control(
    tmp_path: Path,
):
    db = tmp_path / "nonzero_purge.db"
    _make_synthetic_db(db, with_exclusion=True, stale_evidence=True)
    con = sqlite3.connect(str(db))
    try:
        con.execute(
            """INSERT INTO variants (variant_id, gene_symbol, protein_notation)
               VALUES (2, 'SYNTH1', 'p.Arg34His')"""
        )
        con.execute(
            """INSERT INTO variant_papers (variant_id, pmid, source_location)
               VALUES (2, '90000001', 'Table 1')"""
        )
        con.commit()

        assert purge_excluded_paper_evidence(con) == 2
        assert con.in_transaction is True
        assert (
            con.execute(
                "SELECT COUNT(*) FROM variant_papers WHERE pmid='90000002'"
            ).fetchone()[0]
            == 0
        )
        assert (
            con.execute(
                "SELECT COUNT(*) FROM variant_papers WHERE pmid='90000001'"
            ).fetchone()[0]
            == 1
        )
        # Helper did not commit behind the caller's back.
        con.rollback()
        assert (
            con.execute(
                "SELECT COUNT(*) FROM variant_papers WHERE pmid='90000002'"
            ).fetchone()[0]
            == 1
        )
    finally:
        con.close()


# --- 2. ingest_clinvar & ingest_pubtator regressions -------------------------


@pytest.mark.parametrize("stale_evidence", [False, True])
def test_ingest_clinvar_succeeds_with_paper_scope_exclusion(
    tmp_path: Path, monkeypatch, capsys, stale_evidence: bool
):
    db = tmp_path / "clinvar.db"
    _make_synthetic_db(db, with_exclusion=True, stale_evidence=stale_evidence)
    queried: list[str] = []

    monkeypatch.setattr(ingest_clinvar, "load_dotenv", lambda: None)
    monkeypatch.setattr(ingest_clinvar.requests, "get", _clinvar_responder(queried))
    monkeypatch.setattr(ingest_clinvar, "_throttle", lambda *_: None)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "ingest_clinvar.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db),
            "--email",
            "synth@example.invalid",
        ],
    )

    rc = ingest_clinvar.main()
    assert rc == 0
    payload = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert payload["added"] == 1
    assert payload["pmids"] == 1
    assert payload["paper_scope_excluded_pmids"] == 1
    assert payload["paper_scope_links_purged"] == (2 if stale_evidence else 0)
    assert queried == ["90000001"]

    con = sqlite3.connect(str(db))
    try:
        rows = con.execute(
            "SELECT pmid, source_layer FROM variant_papers ORDER BY pmid"
        ).fetchall()
        assert rows == [("90000001", "clinvar")]
    finally:
        con.close()


@pytest.mark.parametrize("stale_evidence", [False, True])
def test_ingest_pubtator_succeeds_with_paper_scope_exclusion(
    tmp_path: Path, monkeypatch, capsys, stale_evidence: bool
):
    db = tmp_path / "pubtator.db"
    _make_synthetic_db(db, with_exclusion=True, stale_evidence=stale_evidence)
    queried_urls: list[str] = []

    monkeypatch.setattr(ingest_pubtator, "load_dotenv", lambda: None)
    monkeypatch.setattr(
        ingest_pubtator.requests, "get", _pubtator_responder(queried_urls)
    )
    monkeypatch.setattr(ingest_pubtator.time, "sleep", lambda *_: None)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "ingest_pubtator.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db),
            "--email",
            "synth@example.invalid",
        ],
    )

    rc = ingest_pubtator.main()
    assert rc == 0
    payload = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert payload["added"] == 1
    assert payload["pmids"] == 1
    assert payload["paper_scope_excluded_pmids"] == 1
    assert payload["paper_scope_links_purged"] == (2 if stale_evidence else 0)
    assert any("pmids=90000001" in u for u in queried_urls)
    assert not any("90000002" in u for u in queried_urls)

    con = sqlite3.connect(str(db))
    try:
        rows = con.execute(
            "SELECT pmid, source_layer FROM variant_papers ORDER BY pmid"
        ).fetchall()
        assert rows == [("90000001", "pubtator")]
    finally:
        con.close()


def test_ingest_scripts_commit_open_zero_row_transaction_defense_in_depth(
    tmp_path: Path, monkeypatch, capsys
):
    """Even if a helper leaves con.in_transaction=True while returning 0,
    both ingest scripts must commit cleanly before issuing BEGIN."""

    def dirty_zero_purge(con: sqlite3.Connection) -> int:
        con.execute("DELETE FROM variant_papers WHERE pmid = '99999999'")
        assert con.in_transaction is True
        return 0

    db_cv = tmp_path / "cv_defense.db"
    _make_synthetic_db(db_cv, with_exclusion=True, stale_evidence=False)
    monkeypatch.setattr(ingest_clinvar, "load_dotenv", lambda: None)
    monkeypatch.setattr(
        ingest_clinvar, "purge_excluded_paper_evidence", dirty_zero_purge
    )
    monkeypatch.setattr(ingest_clinvar.requests, "get", _clinvar_responder([]))
    monkeypatch.setattr(ingest_clinvar, "_throttle", lambda *_: None)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "ingest_clinvar.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db_cv),
            "--email",
            "synth@example.invalid",
        ],
    )
    assert ingest_clinvar.main() == 0
    assert json.loads(capsys.readouterr().out.strip().splitlines()[-1])["added"] == 1

    db_pt = tmp_path / "pt_defense.db"
    _make_synthetic_db(db_pt, with_exclusion=True, stale_evidence=False)
    monkeypatch.setattr(ingest_pubtator, "load_dotenv", lambda: None)
    monkeypatch.setattr(
        ingest_pubtator, "purge_excluded_paper_evidence", dirty_zero_purge
    )
    monkeypatch.setattr(ingest_pubtator.requests, "get", _pubtator_responder([]))
    monkeypatch.setattr(ingest_pubtator.time, "sleep", lambda *_: None)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "ingest_pubtator.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db_pt),
            "--email",
            "synth@example.invalid",
        ],
    )
    assert ingest_pubtator.main() == 0
    assert json.loads(capsys.readouterr().out.strip().splitlines()[-1])["added"] == 1


# --- 3. Child error surfacing across run_all_layers -> gvf_run / refresh -----


def test_run_all_layers_persists_structured_failure_details_and_error_logs(
    tmp_path: Path, monkeypatch
):
    db = tmp_path / "SYNTH1.db"
    db.write_bytes(b"")
    outdir = tmp_path / "layers"

    clinvar_tb = (
        "Traceback (most recent call last):\n"
        '  File "ingest_clinvar.py", line 382, in main\n'
        '    con.execute("BEGIN")\n'
        "sqlite3.OperationalError: cannot start a transaction within a transaction\n"
    )

    def fake_run(cmd, capture_output, text):
        script = cmd[1].rsplit("/", 1)[-1]
        if script == "ingest_clinvar.py":
            return SimpleNamespace(returncode=1, stdout="", stderr=clinvar_tb)
        if script == "ingest_pubtator.py":
            return SimpleNamespace(
                returncode=1, stdout="pubtator stdout-only failure\n", stderr=""
            )
        return SimpleNamespace(returncode=0, stdout='{"added": 0}', stderr="")

    monkeypatch.setattr(run_all_layers.subprocess, "run", fake_run)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_all_layers.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db),
            "--outdir",
            str(outdir),
            "--skip",
            "figures",
        ],
    )

    rc = run_all_layers.main()
    assert rc == run_all_layers.EXIT_LAYER_FAILURES

    summary = json.loads((outdir / "progression.json").read_text(encoding="utf-8"))
    assert summary["failures"] == [
        "clinvar layer: ingest_clinvar.py exited 1",
        "pubtator layer: ingest_pubtator.py exited 1",
    ]
    details = summary["failure_details"]
    assert len(details) == 2

    cv = details[0]
    assert cv["layer"] == "clinvar"
    assert cv["script"] == "ingest_clinvar.py"
    assert cv["returncode"] == 1
    assert (
        cv["summary"]
        == "sqlite3.OperationalError: cannot start a transaction within a transaction"
    )
    assert "Traceback (most recent call last):" in cv["stderr_tail"]
    cv_log = Path(cv["log"])
    assert cv_log.is_file()
    assert "cannot start a transaction within a transaction" in cv_log.read_text(
        encoding="utf-8"
    )

    pt = details[1]
    assert pt["layer"] == "pubtator"
    assert pt["summary"] == "pubtator stdout-only failure"
    assert "pubtator stdout-only failure" in pt["stdout_tail"]
    assert Path(pt["log"]).is_file()


def test_step_layers_surfaces_child_errors_end_to_end_via_real_driver(
    tmp_path: Path, monkeypatch, caplog
):
    db = tmp_path / "SYNTH1.db"
    _make_synthetic_db(db, with_exclusion=False)
    outdir = tmp_path / "layers"

    # Place a synthetic .env in cwd to prove GVF_SKIP_DOTENV keeps child
    # scripts hermetic even when a .env with credentials exists on disk.
    synth_dotenv_email = "synth.dotenv@example.invalid"
    synth_dotenv_key = "SYNTHDOTENVKEY0123456789"
    (tmp_path / ".env").write_text(
        f"NCBI_EMAIL={synth_dotenv_email}\nNCBI_API_KEY={synth_dotenv_key}\n",
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("GVF_SKIP_DOTENV", "1")
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.delenv("NCBI_API_KEY", raising=False)
    stage_failures: list[str] = []

    with caplog.at_level(logging.ERROR, logger="gvf_run"):
        result_path = gvf_run.step_layers(
            gene="SYNTH1",
            db=db,
            run_dir=tmp_path,
            gold=None,
            outdir=outdir,
            with_v12=None,
            stage_failures=stage_failures,
        )

    assert result_path == outdir / "progression.csv"
    assert len(stage_failures) == 2
    assert all("NCBI_EMAIL not set" in f for f in stage_failures)

    # Durable error logs and structured progression.json details must exist.
    stderr_log_text = (outdir / "run_all_layers.stderr.log").read_text(encoding="utf-8")
    prog_text = (outdir / "progression.json").read_text(encoding="utf-8")
    prog = json.loads(prog_text)
    assert len(prog["failure_details"]) == 2
    for detail in prog["failure_details"]:
        assert "NCBI_EMAIL not set" in detail["summary"]
        log_file = Path(detail["log"])
        assert log_file.is_file()
        log_text = log_file.read_text(encoding="utf-8")
        assert synth_dotenv_email not in log_text
        assert synth_dotenv_key not in log_text

    # gvf_run logger must surface the child error messages, not just "exited 1".
    logged = "\n".join(rec.getMessage() for rec in caplog.records)
    assert "NCBI_EMAIL not set" in logged
    assert "run_all_layers.stderr.log" in logged
    for blob in (stderr_log_text, prog_text, logged, "\n".join(stage_failures)):
        assert synth_dotenv_email not in blob
        assert synth_dotenv_key not in blob


def test_step_layers_pre_network_missing_gold_failure_is_hermetic(
    tmp_path: Path, monkeypatch, caplog
):
    """Real run_all_layers driver fails offline before any child or network call."""
    db = tmp_path / "SYNTH1.db"
    _make_synthetic_db(db, with_exclusion=False)
    missing_gold = tmp_path / "nonexistent_gold.csv"
    outdir = tmp_path / "layers_missing_gold"
    failures: list[str] = []

    with caplog.at_level(logging.ERROR, logger="gvf_run"):
        out = gvf_run.step_layers(
            gene="SYNTH1",
            db=db,
            run_dir=tmp_path,
            gold=missing_gold,
            outdir=outdir,
            with_v12=None,
            stage_failures=failures,
        )

    assert out is None
    assert len(failures) == 1
    assert "Gold CSV not found" in failures[0]
    assert (outdir / "run_all_layers.stderr.log").is_file()
    assert "Gold CSV not found" in (outdir / "run_all_layers.stderr.log").read_text(
        encoding="utf-8"
    )


def test_step_layers_surfaces_stderr_even_without_failure_details(
    tmp_path: Path, monkeypatch, caplog
):
    outdir = tmp_path / "layers"

    def fake_run(cmd, capture_output, text):
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "progression.json").write_text(
            json.dumps(
                {
                    "progression": [{"layer": "0_baseline"}],
                    "failures": ["clinvar layer: ingest_clinvar.py exited 1"],
                }
            ),
            encoding="utf-8",
        )
        return SimpleNamespace(
            returncode=gvf_run.EXIT_CHILD_INCOMPLETE,
            stdout="",
            stderr="legacy child traceback: OperationalError boom\n",
        )

    monkeypatch.setattr(gvf_run.subprocess, "run", fake_run)
    failures: list[str] = []
    with caplog.at_level(logging.ERROR, logger="gvf_run"):
        out = gvf_run.step_layers(
            gene="SYNTH1",
            db=tmp_path / "SYNTH1.db",
            run_dir=tmp_path,
            gold=None,
            outdir=outdir,
            with_v12=None,
            stage_failures=failures,
        )

    assert out == outdir / "progression.csv"
    assert failures == ["recovery layers: clinvar layer: ingest_clinvar.py exited 1"]
    logged = "\n".join(rec.getMessage() for rec in caplog.records)
    assert "OperationalError boom" in logged
    assert "OperationalError boom" in (outdir / "run_all_layers.stderr.log").read_text(
        encoding="utf-8"
    )


def test_refresh_run_db_surfaces_layer_stderr_and_detail_summary(
    tmp_path: Path, monkeypatch, caplog
):
    outdir = tmp_path / "layers"

    def fake_run(cmd, capture_output, text):
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "progression.json").write_text(
            json.dumps(
                {
                    "failures": ["clinvar layer: ingest_clinvar.py exited 1"],
                    "failure_details": [
                        {
                            "layer": "clinvar",
                            "script": "ingest_clinvar.py",
                            "returncode": 1,
                            "error": "ingest_clinvar.py exited 1",
                            "summary": "OperationalError: nested transaction",
                        }
                    ],
                }
            ),
            encoding="utf-8",
        )
        return SimpleNamespace(
            returncode=run_all_layers.EXIT_LAYER_FAILURES,
            stdout="",
            stderr="Traceback...\nOperationalError: nested transaction\n",
        )

    monkeypatch.setattr(refresh_run_db.subprocess, "run", fake_run)
    with caplog.at_level(logging.ERROR):
        summary = refresh_run_db.run_recovery_layers(
            gene="SYNTH1",
            db=tmp_path / "SYNTH1.db",
            run_dir=tmp_path,
            gold=None,
            outdir=outdir,
            skip_layers=[],
            dry_run=False,
        )

    assert (outdir / "run_all_layers.stderr.log").is_file()
    assert "OperationalError: nested transaction" in "\n".join(
        rec.getMessage() for rec in caplog.records
    )
    reasons = refresh_run_db.refresh_incomplete_reasons({"failed": 0}, summary)
    assert reasons == [
        "recovery layers: clinvar layer: ingest_clinvar.py exited 1 "
        "— OperationalError: nested transaction"
    ]


# ---------------------------------------------------------------------------
# Audit pre-merge regressions: redaction, ClinVar dead-network, excluded-paper
# end-to-end driver, smaller error-handling fixes, lock propagation, and
# figure-read-visibility runtime reconciliation.
# ---------------------------------------------------------------------------

_SYNTH_KEY = "SYNTHKEY0123456789abcdef"
_SYNTH_EMAIL = "synth.person@example.invalid"
_SYNTH_EMAIL_ENC = "synth.person%40example.invalid"
_TINY_PNG = (
    b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01"
    b"\x08\x02\x00\x00\x00\x90wS\xde\x00\x00\x00\x0cIDATx\x9cc\xf8\xcf\xc0"
    b"\x00\x00\x03\x01\x01\x00\x18\xdd\x8d\xb0\x00\x00\x00\x00IEND\xaeB`\x82"
)


def _realistic_conn_error(url_path: str) -> requests.exceptions.ConnectionError:
    reason = NewConnectionError(None, "Failed to establish a new connection")
    return requests.exceptions.ConnectionError(MaxRetryError(None, url_path, reason))


def _assert_no_secrets(*blobs: str) -> None:
    for blob in blobs:
        assert _SYNTH_KEY not in blob
        assert _SYNTH_EMAIL not in blob
        assert _SYNTH_EMAIL_ENC not in blob


def test_redact_sensitive_text_strips_query_headers_emails_and_env(monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", _SYNTH_KEY)
    monkeypatch.setenv("NCBI_EMAIL", _SYNTH_EMAIL)
    raw = (
        f"GET /entrez/eutils/esummary.fcgi?db=clinvar&id=7001"
        f"&email={_SYNTH_EMAIL_ENC}&api_key={_SYNTH_KEY}\n"
        f"Authorization: Bearer SYNTHBEARERTOKEN999999\n"
        f"Contact {_SYNTH_EMAIL} with sk-proj-SYNTHSECRETKEY1234567890\n"
        f"Variant p.Arg34His c.100G>A OperationalError: nested transaction"
    )
    redacted = redact_sensitive_text(raw)
    _assert_no_secrets(redacted)
    assert "SYNTHBEARERTOKEN999999" not in redacted
    assert "sk-proj-SYNTHSECRETKEY1234567890" not in redacted
    assert "p.Arg34His" in redacted
    assert "c.100G>A" in redacted
    assert "OperationalError: nested transaction" in redacted


def test_clinvar_esummary_connection_error_is_caught_and_never_logs_credentials(
    monkeypatch, caplog
):
    """Audit Finding #1: second requests.get in variants_for_pmid must catch errors without leaking URLs."""
    call_count = {"n": 0}

    def fake_get(url, params=None, timeout=30):
        call_count["n"] += 1
        if "esearch.fcgi" in url:
            return _FakeResponse(payload={"esearchresult": {"idlist": ["7001"]}})
        raise _realistic_conn_error(
            f"/entrez/eutils/esummary.fcgi?db=clinvar&id=7001"
            f"&email={_SYNTH_EMAIL_ENC}&api_key={_SYNTH_KEY}"
        )

    monkeypatch.setattr(ingest_clinvar.requests, "get", fake_get)
    monkeypatch.setattr(ingest_clinvar, "_throttle", lambda _k: None)
    monkeypatch.setattr(ingest_clinvar.time, "sleep", lambda _s: None)

    with caplog.at_level(logging.WARNING, logger="ingest_clinvar"):
        result = ingest_clinvar.variants_for_pmid(
            "90000001", "SYNTH1", _SYNTH_EMAIL, _SYNTH_KEY, max_retries=2
        )

    assert result is None
    assert call_count["n"] == 4  # 2 attempts * (esearch + esummary)
    logged = "\n".join(rec.getMessage() for rec in caplog.records)
    assert "ConnectionError" in logged
    _assert_no_secrets(logged)


def test_credentials_are_redacted_across_all_recovery_artifacts_and_callers(
    tmp_path: Path, monkeypatch, caplog
):
    """Audit Blocker #1: fake key/email must NEVER appear in progression.json, layer_errors, stderr log, logs, or stage_failures."""
    db = tmp_path / "SYNTH1.db"
    db.write_bytes(b"")
    outdir = tmp_path / "layers"
    exc = _realistic_conn_error(
        f"/entrez/eutils/esummary.fcgi?db=clinvar&id=7001"
        f"&email={_SYNTH_EMAIL}&api_key={_SYNTH_KEY}"
    )
    tb = (
        "Traceback (most recent call last):\n"
        '  File "ingest_clinvar.py", line 146, in variants_for_pmid\n'
        f"extra email={_SYNTH_EMAIL_ENC}&api_key={_SYNTH_KEY}\n"
        f"requests.exceptions.ConnectionError: {exc}\n"
    )

    def fake_run_child(cmd, capture_output, text):
        script = Path(cmd[1]).name
        if script == "ingest_clinvar.py":
            return SimpleNamespace(returncode=1, stdout="", stderr=tb)
        return SimpleNamespace(returncode=0, stdout='{"added": 0}', stderr="")

    monkeypatch.setattr(run_all_layers.subprocess, "run", fake_run_child)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_all_layers.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db),
            "--outdir",
            str(outdir),
            "--skip",
            "figures",
            "--skip",
            "pubtator",
        ],
    )
    with caplog.at_level(logging.ERROR):
        assert run_all_layers.main() == run_all_layers.EXIT_LAYER_FAILURES

    prog_text = (outdir / "progression.json").read_text(encoding="utf-8")
    layer_err_log = next((outdir / "layer_errors").glob("*.log")).read_text(
        encoding="utf-8"
    )
    _assert_no_secrets(prog_text, layer_err_log)
    assert "<redacted>" in prog_text

    # Feed progression.json and raw credential-bearing stderr to gvf_run.step_layers.
    def fake_driver(cmd, capture_output, text):
        return SimpleNamespace(
            returncode=gvf_run.EXIT_CHILD_INCOMPLETE, stdout="", stderr=tb
        )

    monkeypatch.setattr(gvf_run.subprocess, "run", fake_driver)
    failures: list[str] = []
    with caplog.at_level(logging.ERROR, logger="gvf_run"):
        gvf_run.step_layers(
            gene="SYNTH1",
            db=db,
            run_dir=tmp_path,
            gold=None,
            outdir=outdir,
            with_v12=None,
            stage_failures=failures,
        )

    stderr_log_text = (outdir / "run_all_layers.stderr.log").read_text(encoding="utf-8")
    logged = "\n".join(rec.getMessage() for rec in caplog.records)
    _assert_no_secrets(stderr_log_text, logged, "\n".join(failures))
    assert failures and "ConnectionError" in failures[0]

    # Also verify refresh_run_db redacts both partial-failure and generic crash paths.
    monkeypatch.setattr(
        refresh_run_db.subprocess,
        "run",
        lambda cmd, capture_output, text: SimpleNamespace(
            returncode=1, stdout="", stderr=tb
        ),
    )
    crash_outdir = tmp_path / "refresh_crash_layers"
    with pytest.raises(RuntimeError) as excinfo:
        refresh_run_db.run_recovery_layers(
            gene="SYNTH1",
            db=db,
            run_dir=tmp_path,
            gold=None,
            outdir=crash_outdir,
            skip_layers=[],
            dry_run=False,
        )
    crash_log_text = (crash_outdir / "run_all_layers.stderr.log").read_text(
        encoding="utf-8"
    )
    _assert_no_secrets(str(excinfo.value), crash_log_text)
    assert "<redacted>" in crash_log_text


def test_clinvar_dead_network_exits_nonzero_while_clean_zero_hits_exits_zero(
    tmp_path: Path, monkeypatch, capsys
):
    """Audit Finding #3: all-PMID lookup failures must exit 1 rather than silently reporting added=0."""
    db = tmp_path / "SYNTH1.db"
    _make_synthetic_db(db, with_exclusion=True, stale_evidence=False)

    monkeypatch.setattr(ingest_clinvar, "resolve_gene_id", lambda *a: None)
    monkeypatch.setattr(ingest_clinvar, "find_nonhuman_pubmed_pmids", lambda *a: set())
    monkeypatch.setattr(ingest_clinvar, "variants_for_pmid", lambda *a, **kw: None)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "ingest_clinvar.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db),
            "--email",
            _SYNTH_EMAIL,
        ],
    )
    assert ingest_clinvar.main() == 1

    # Clean empty ClinVar response ([], not None) must still exit 0 cleanly.
    monkeypatch.setattr(ingest_clinvar, "variants_for_pmid", lambda *a, **kw: [])
    assert ingest_clinvar.main() == 0
    payload = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert payload["added"] == 0
    assert payload["failed_pmids"] == 0


def test_zero_row_purge_needs_no_write_lock_while_nonzero_purge_raises_lock_error(
    tmp_path: Path,
):
    """Audit Note #8 / Probe P1 & P1b: zero-row purge skips lock; nonzero purge propagates lock error."""
    db_clean = tmp_path / "lock_zero.db"
    _make_synthetic_db(db_clean, with_exclusion=True, stale_evidence=False)
    holder = sqlite3.connect(str(db_clean), isolation_level=None)
    holder.execute("BEGIN IMMEDIATE")
    try:
        con = sqlite3.connect(str(db_clean), timeout=0.1)
        try:
            assert purge_excluded_paper_evidence(con) == 0
            assert con.in_transaction is False
        finally:
            con.close()
    finally:
        holder.execute("ROLLBACK")
        holder.close()

    db_stale = tmp_path / "lock_stale.db"
    _make_synthetic_db(db_stale, with_exclusion=True, stale_evidence=True)
    holder2 = sqlite3.connect(str(db_stale), isolation_level=None)
    holder2.execute("BEGIN IMMEDIATE")
    try:
        con2 = sqlite3.connect(str(db_stale), timeout=0.1)
        try:
            with pytest.raises(sqlite3.OperationalError, match="locked"):
                purge_excluded_paper_evidence(con2)
        finally:
            con2.close()
    finally:
        holder2.execute("ROLLBACK")
        holder2.close()


def test_score_layer_omits_stdout_from_failure_artifacts(tmp_path: Path, monkeypatch):
    """Audit Finding #7: failing scorer stdout (recall output) must not be saved to failure artifacts."""
    db = tmp_path / "SYNTH1.db"
    db.write_bytes(b"")
    gold = tmp_path / "SYNTH1_gold.csv"
    gold.write_text("pmid,variant\n", encoding="utf-8")
    outdir = tmp_path / "score_fail"

    monkeypatch.setattr(
        run_all_layers.subprocess,
        "run",
        lambda cmd, capture_output, text: SimpleNamespace(
            returncode=1,
            stdout="SENSITIVE_GOLD_RECALL_ROW p.Gly10Ala recall=42.0%\n",
            stderr=f"scorer crash email={_SYNTH_EMAIL}&api_key={_SYNTH_KEY}\n",
        ),
    )
    details: list[dict] = []
    recall, err = run_all_layers.score_layer(
        "SYNTH1", db, gold, outdir, label="1_clinvar", failure_details=details
    )
    assert recall == {}
    assert err == "run_recall_suite.py exited 1"
    assert len(details) == 1
    persisted = run_all_layers._persist_failure_detail(outdir, details[0])
    assert persisted["stdout_tail"] == ""
    assert "SENSITIVE_GOLD_RECALL_ROW" not in json.dumps(persisted)
    log_text = Path(persisted["log"]).read_text(encoding="utf-8")
    assert "SENSITIVE_GOLD_RECALL_ROW" not in log_text
    _assert_no_secrets(log_text, json.dumps(persisted))


def test_detail_index_has_no_colliding_bare_error_key():
    """Audit Finding #6: _index_layer_failure_details only registers scoped layer/scoring keys."""
    idx = gvf_run._index_layer_failure_details(
        [
            {"layer": "a", "error": "x exited 1", "summary": "first"},
            {"layer": "b", "error": "x exited 1", "summary": "second"},
        ]
    )
    assert "x exited 1" not in idx
    assert idx["a layer: x exited 1"]["summary"] == "first"
    assert idx["b layer: x exited 1"]["summary"] == "second"


def test_step_source_recovery_surfaces_redacted_failure_details(
    tmp_path: Path, monkeypatch, caplog
):
    """Audit Finding #4: step_source_recovery matches failure_details like step_layers and redacts secrets."""
    run_dir = tmp_path / "run"
    source_qc = run_dir / "source_qc"
    source_qc.mkdir(parents=True)
    (source_qc / "source_acquisition_worklist.csv").write_text(
        "gene,pmid,action,route\n", encoding="utf-8"
    )
    (source_qc / "source_override.csv").write_text(
        "gene,pmid,action,route,available_context_path\n"
        f"SYNTH1,90000001,refresh_replay,existing,{run_dir / '90000001_FULL_CONTEXT.md'}\n",
        encoding="utf-8",
    )
    refreshed = run_dir / "SYNTH1.refresh_x.db"

    def fake_run(cmd, capture_output, text):
        rendered = " ".join(str(part) for part in cmd)
        if "summarize_acquisition_outcome.py" in rendered:
            Path(cmd[cmd.index("--out") + 1]).write_text("{}", encoding="utf-8")
            Path(cmd[cmd.index("--source-override-out") + 1]).write_text(
                "gene,pmid,action,route,available_context_path\n", encoding="utf-8"
            )
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if "refresh_run_db.py" in rendered:
            refresh_dir = run_dir / "refresh_x"
            refresh_dir.mkdir()
            (refresh_dir / "refresh_summary.json").write_text(
                json.dumps(
                    {
                        "active_db": str(refreshed),
                        "recovery": {
                            "failures": ["clinvar layer: ingest_clinvar.py exited 1"],
                            "failure_details": [
                                {
                                    "layer": "clinvar",
                                    "script": "ingest_clinvar.py",
                                    "error": "ingest_clinvar.py exited 1",
                                    "summary": f"ConnectionError api_key={_SYNTH_KEY} email={_SYNTH_EMAIL}",
                                    "stderr_tail": f"url?api_key={_SYNTH_KEY}",
                                }
                            ],
                        },
                        "incomplete": [
                            "recovery layers: clinvar layer: ingest_clinvar.py exited 1"
                        ],
                    }
                ),
                encoding="utf-8",
            )
            return SimpleNamespace(returncode=3, stdout="", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(gvf_run.subprocess, "run", fake_run)
    failures: list[str] = []
    with caplog.at_level(logging.ERROR, logger="gvf_run"):
        gvf_run.step_source_recovery(
            gene="SYNTH1",
            run_dir=run_dir,
            source_qc_dir=source_qc,
            gold=None,
            run_recovery_layers=True,
            timeout_s=1,
            stage_failures=failures,
        )

    assert len(failures) == 1
    assert "clinvar layer: ingest_clinvar.py exited 1 — ConnectionError" in failures[0]
    logged = "\n".join(rec.getMessage() for rec in caplog.records)
    _assert_no_secrets(failures[0], logged)


def test_refresh_run_db_handles_oserror_when_writing_stderr_log(
    tmp_path: Path, monkeypatch, caplog
):
    """Audit Finding #5: OSError saving run_all_layers.stderr.log must not crash refresh_run_db."""
    outdir = tmp_path / "layers"
    outdir.mkdir()
    (outdir / "progression.json").write_text(
        json.dumps({"failures": ["clinvar layer: ingest_clinvar.py exited 1"]}),
        encoding="utf-8",
    )
    # Create a directory at the target file path to trigger OSError cleanly.
    (outdir / "run_all_layers.stderr.log").mkdir()

    monkeypatch.setattr(
        refresh_run_db.subprocess,
        "run",
        lambda cmd, capture_output, text: SimpleNamespace(
            returncode=run_all_layers.EXIT_LAYER_FAILURES,
            stdout="",
            stderr=f"child crash email={_SYNTH_EMAIL}&api_key={_SYNTH_KEY}\n",
        ),
    )
    with caplog.at_level(logging.WARNING):
        summary = refresh_run_db.run_recovery_layers(
            gene="SYNTH1",
            db=tmp_path / "SYNTH1.db",
            run_dir=tmp_path,
            gold=None,
            outdir=outdir,
            skip_layers=[],
            dry_run=False,
        )

    assert summary["failures"] == ["clinvar layer: ingest_clinvar.py exited 1"]
    logged = "\n".join(rec.getMessage() for rec in caplog.records)
    assert "Could not write" in logged
    _assert_no_secrets(logged)


@pytest.mark.parametrize(
    "excluded_count", [1, 2], ids=["ryr2_1_excluded", "kcnq1_2_excluded"]
)
def test_excluded_zero_row_papers_succeed_end_to_end_through_real_driver(
    tmp_path: Path, monkeypatch, excluded_count: int
):
    """Audit Fix #4: synthetic RYR2 (1 excluded, 0 rows) and KCNQ1 (2 excluded, 0 rows)
    patterns pass cleanly through run_all_layers -> ingest_clinvar + ingest_pubtator + extract_figure_variants."""
    db = tmp_path / "SYNTH1.db"
    con = create_database_schema(str(db))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000001', 'SYNTH1')")
    for idx in range(excluded_count):
        ex_pmid = f"9000001{idx}"
        con.execute(
            "INSERT INTO papers (pmid, gene_symbol) VALUES (?, 'SYNTH1')", (ex_pmid,)
        )
        con.execute(
            """INSERT INTO extraction_metadata
               (pmid, model_used, paper_scope_exclusion_reason)
               VALUES (?, 'synthetic-model', ?)""",
            (ex_pmid, NONHUMAN_ORTHOLOG_REASON),
        )
    con.commit()
    con.close()

    pmc_dir = tmp_path / "pmc_fulltext"
    pmc_dir.mkdir()
    outdir = tmp_path / "layers"

    def fake_requests_get(url, params=None, timeout=30):
        params = params or {}
        if "esearch.fcgi" in url and params.get("db") == "gene":
            return _FakeResponse(payload={"esearchresult": {"idlist": ["999999"]}})
        if "esearch.fcgi" in url and params.get("db") == "clinvar":
            return _FakeResponse(payload={"esearchresult": {"idlist": ["7001"]}})
        if "esummary.fcgi" in url and params.get("db") == "pubmed":
            return _FakeResponse(
                payload={"result": {"90000001": {"title": "Human SYNTH1 patients"}}}
            )
        if "esummary.fcgi" in url and params.get("db") == "clinvar":
            return _FakeResponse(
                payload={
                    "result": {
                        "7001": {
                            "title": "NM_000001.1(SYNTH1):c.100G>A (p.Arg34His)",
                            "variation_set": [],
                        }
                    }
                }
            )
        if "pubtator-api" in url:
            return _FakeResponse(
                payload={
                    "PubTator3": [
                        {
                            "id": "90000001",
                            "passages": [
                                {
                                    "text": "Human SYNTH1 cohort",
                                    "annotations": [
                                        {
                                            "text": "p.Gly40Ser",
                                            "infons": {
                                                "type": "ProteinMutation",
                                                "identifier": "CorrespondingGene:999999;HGVS:p.Gly40Ser",
                                            },
                                        }
                                    ],
                                }
                            ],
                        }
                    ]
                }
            )
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setenv("NCBI_EMAIL", _SYNTH_EMAIL)
    monkeypatch.setattr(ingest_clinvar.requests, "get", fake_requests_get)
    monkeypatch.setattr(ingest_clinvar, "_throttle", lambda _k: None)
    monkeypatch.setattr(ingest_pubtator.requests, "get", fake_requests_get)
    monkeypatch.setattr(ingest_pubtator.time, "sleep", lambda _s: None)

    def inprocess_driver_dispatch(cmd, capture_output, text):
        script = Path(cmd[1]).name
        out_buf, err_buf = io.StringIO(), io.StringIO()
        handler = logging.StreamHandler(err_buf)
        root_logger = logging.getLogger()
        root_logger.addHandler(handler)
        old_argv = sys.argv
        rc = 0
        try:
            sys.argv = [script, *cmd[2:]]
            with redirect_stdout(out_buf), redirect_stderr(err_buf):
                if script == "ingest_clinvar.py":
                    rc = ingest_clinvar.main()
                elif script == "ingest_pubtator.py":
                    rc = ingest_pubtator.main()
                elif script == "extract_figure_variants.py":
                    rc = efv.main()
                else:
                    raise AssertionError(f"Unexpected script {script}")
        except SystemExit as exc:
            rc = exc.code if isinstance(exc.code, int) else 1
            if isinstance(exc.code, str):
                err_buf.write(exc.code + "\n")
        finally:
            sys.argv = old_argv
            root_logger.removeHandler(handler)
        return SimpleNamespace(
            returncode=rc, stdout=out_buf.getvalue(), stderr=err_buf.getvalue()
        )

    monkeypatch.setattr(run_all_layers.subprocess, "run", inprocess_driver_dispatch)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_all_layers.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db),
            "--pmc-dir",
            str(pmc_dir),
            "--outdir",
            str(outdir),
        ],
    )
    assert run_all_layers.main() == 0

    prog = json.loads((outdir / "progression.json").read_text(encoding="utf-8"))
    assert prog["failures"] == []
    assert prog["failure_details"] == []
    layers_by_name = {row["layer"]: row for row in prog["progression"]}
    assert layers_by_name["1_clinvar"]["clinvar_added"] == 1
    assert layers_by_name["2_pubtator"]["pubtator_added"] == 1
    assert layers_by_name["3_figures"]["figures_added"] == 0

    chk = sqlite3.connect(str(db))
    try:
        rows = chk.execute(
            "SELECT pmid, source_layer FROM variant_papers ORDER BY source_layer"
        ).fetchall()
        assert rows == [("90000001", "clinvar"), ("90000001", "pubtator")]
    finally:
        chk.close()


def test_reconciled_figure_read_failure_exit_3_flows_through_run_all_layers_and_gvf_run_redacted(
    tmp_path: Path, monkeypatch, caplog
):
    """End-to-end reconciliation: extract_figure_variants exit 3 + credential redaction
    flows through run_all_layers.py (keeping figures_added=1) into gvf_run.step_layers."""
    db = tmp_path / "SYNTH1.db"
    _make_synthetic_db(db, with_exclusion=True, stale_evidence=False)

    pmc_dir = tmp_path / "pmc_fulltext"
    fig_dir = pmc_dir / "90000001_figures"
    fig_dir.mkdir(parents=True)
    (fig_dir / "fig1_ok.png").write_bytes(_TINY_PNG)
    (fig_dir / "fig2_fail.png").write_bytes(_TINY_PNG + b"DIFF")
    outdir = tmp_path / "layers"

    # Exercise real extract_figure_variants -> read_figures_for_pmid -> _read_one
    # with only the vision transport call mocked (1 good read, 1 credential-bearing crash).
    call_idx = {"n": 0}

    def fake_chat_vision(data_url, model, prompt):
        call_idx["n"] += 1
        if call_idx["n"] == 1:
            return (
                json.dumps(
                    {
                        "variants": [
                            {
                                "protein": "p.Arg55Trp",
                                "evidence": "pedigree panel",
                            }
                        ]
                    }
                ),
                None,
            )
        raise RuntimeError(
            f"ConnectionError https://api.example.invalid/v1?api_key={_SYNTH_KEY}&email={_SYNTH_EMAIL}"
        )

    monkeypatch.setattr(fvr, "_uses_responses_api", lambda _m: False)
    monkeypatch.setattr(fvr, "_call_chat_completions_with_status", fake_chat_vision)
    monkeypatch.setattr(fvr, "_default_vision_model", lambda: "gpt-4o-synth")
    monkeypatch.setattr(fvr, "_figure_triage_enabled", lambda: False)

    def run_figures_inprocess(cmd, capture_output, text):
        script = Path(cmd[1]).name
        assert script == "extract_figure_variants.py"
        out_buf, err_buf = io.StringIO(), io.StringIO()
        handler = logging.StreamHandler(err_buf)
        root_logger = logging.getLogger()
        root_logger.addHandler(handler)
        old_argv = sys.argv
        try:
            sys.argv = [script, *cmd[2:]]
            with redirect_stdout(out_buf), redirect_stderr(err_buf):
                rc = efv.main()
        finally:
            sys.argv = old_argv
            root_logger.removeHandler(handler)
        return SimpleNamespace(
            returncode=rc, stdout=out_buf.getvalue(), stderr=err_buf.getvalue()
        )

    monkeypatch.setattr(run_all_layers.subprocess, "run", run_figures_inprocess)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_all_layers.py",
            "--gene",
            "SYNTH1",
            "--db",
            str(db),
            "--pmc-dir",
            str(pmc_dir),
            "--outdir",
            str(outdir),
            "--skip",
            "clinvar",
            "--skip",
            "pubtator",
        ],
    )
    driver_err_buf = io.StringIO()
    driver_handler = logging.StreamHandler(driver_err_buf)
    logging.getLogger().addHandler(driver_handler)
    try:
        rc = run_all_layers.main()
    finally:
        logging.getLogger().removeHandler(driver_handler)

    assert rc == run_all_layers.EXIT_LAYER_FAILURES
    prog_text = (outdir / "progression.json").read_text(encoding="utf-8")
    prog = json.loads(prog_text)
    assert prog["failures"] == ["figures layer: extract_figure_variants.py exited 3"]
    layers_by_name = {row["layer"]: row for row in prog["progression"]}
    assert layers_by_name["3_figures"]["figures_added"] == 1
    assert len(prog["failure_details"]) == 1
    fig_summary_text = (outdir / "figure_reads" / "summary.json").read_text(
        encoding="utf-8"
    )
    fig_summary = json.loads(fig_summary_text)
    assert fig_summary["total_db_added"] == 1
    assert fig_summary["total_failed_reads"] == 1

    # Now feed progression.json through gvf_run.step_layers and verify surfacing + redaction.
    monkeypatch.setattr(
        gvf_run.subprocess,
        "run",
        lambda cmd, capture_output, text: SimpleNamespace(
            returncode=gvf_run.EXIT_CHILD_INCOMPLETE,
            stdout="",
            stderr=driver_err_buf.getvalue(),
        ),
    )
    stage_failures: list[str] = []
    with caplog.at_level(logging.ERROR, logger="gvf_run"):
        gvf_run.step_layers(
            gene="SYNTH1",
            db=db,
            run_dir=tmp_path,
            gold=None,
            outdir=outdir,
            with_v12=None,
            stage_failures=stage_failures,
        )

    assert len(stage_failures) == 1
    assert "figures layer: extract_figure_variants.py exited 3" in stage_failures[0]
    assert "fig2_fail.png" in stage_failures[0]
    fig_err_log = Path(prog["failure_details"][0]["log"]).read_text(encoding="utf-8")
    _assert_no_secrets(prog_text, fig_summary_text, fig_err_log, stage_failures[0])


def test_figure_and_pedigree_vision_errors_redact_credentials(
    tmp_path: Path, monkeypatch
):
    """Defense-in-depth: vision API exceptions carrying keys/emails are redacted in both readers."""
    img = tmp_path / "fig_secret.png"
    img.write_bytes(_TINY_PNG)
    secret_exc = RuntimeError(
        f"POST https://endpoint.invalid/responses?api_key={_SYNTH_KEY}&email={_SYNTH_EMAIL} "
        f"Authorization: Bearer SYNTHVISIONTOKEN9999"
    )

    monkeypatch.setattr(
        fvr,
        "_call_chat_completions_with_status",
        lambda *a, **kw: (_ for _ in ()).throw(secret_exc),
    )
    monkeypatch.setattr(fvr, "_uses_responses_api", lambda _m: False)
    res = fvr._read_one(img, "SYNTH1", model="gpt-4o-synth")
    assert res.error is not None
    _assert_no_secrets(res.error)
    assert "SYNTHVISIONTOKEN9999" not in res.error

    # Pedigree Responses API error redaction
    monkeypatch.setattr(
        pe,
        "azure_connection_for_model",
        lambda _m: ("https://endpoint.invalid", _SYNTH_KEY),
    )
    monkeypatch.setattr(
        pe, "azure_responses_api_url", lambda _b: "https://endpoint.invalid/responses"
    )
    monkeypatch.setattr(
        pe,
        "capture_llm_call",
        lambda **kw: (_ for _ in ()).throw(
            requests.exceptions.ReadTimeout(
                f"timeout url?api_key={_SYNTH_KEY}&email={_SYNTH_EMAIL}"
            )
        ),
    )
    status_out: dict[str, str | None] = {}
    parsed = pe._call_azure_responses_api_vision(
        deployment="gpt-5-synth",
        prompt="read",
        image_data_url="data:image/png;base64,AAAA",
        max_output_tokens=1024,
        status_out=status_out,
    )
    assert parsed is None
    assert status_out["status"] == "call_failed"
    assert status_out["error"] is not None
    _assert_no_secrets(status_out["error"])
    assert "<redacted>" in status_out["error"]
