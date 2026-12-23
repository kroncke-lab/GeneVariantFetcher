"""Hermetic socket-blocked driver regressions for the four Codex review findings:

  1. Mocked PubTator 503 (all-batch & partial-batch) and partial ClinVar 503
     exit nonzero and surface failures through run_all_layers -> gvf_run.step_layers.
  2. Denied SQLite DELETE (BEFORE DELETE trigger, SQLITE_DENY authorizer,
     read-only DB) raises out of purge_excluded_paper_evidence so child scripts
     never exit 0 while leaving excluded evidence behind.
  3. Message-less timeouts (TimeoutError() / ReadTimeout()) and empty-string
     error fields are never cached as successful figure reads and exit 3.
  4. Invented credentials (API keys, emails, Bearer tokens, SAS sigs) never
     survive in figure or pedigree LLM trace JSONs, trace_index.jsonl,
     trace_manifest.json, per-PMID JSONs, summary.json, or recovery failure logs.

All identifiers, genes, PMIDs, credentials, images, and responses are invented.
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
from unittest.mock import patch

import pytest
import requests

import cli.gvf_run as gvf_run
import harvesting.figure_text_extractor as fte
import harvesting.figure_variant_reader as fvr
import pipeline.pedigree_extractor as pe
import scripts.extract_figure_variants as efv
import utils.vision_image as vi
from harvesting.migrate_to_sqlite import create_database_schema
from scripts.recall_recovery import ingest_clinvar, ingest_pubtator, run_all_layers
from utils.llm_trace import (
    build_trace_manifest,
    configure_llm_tracing,
    reset_llm_tracing,
)
from utils.paper_scope import NONHUMAN_ORTHOLOG_REASON, purge_excluded_paper_evidence

_FAKE_KEY = "SYNTHCODEXKEY0123456789"
_FAKE_EMAIL = "synth.codex@example.invalid"
_FAKE_EMAIL_ENC = "synth.codex%40example.invalid"
_FAKE_BEARER = "SYNTHCODEXBEARERTOKEN99"
_FAKE_SIG = "SYNTHCODEXSASSIG888888"
_TINY_PNG = (
    b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01"
    b"\x08\x02\x00\x00\x00\x90wS\xde\x00\x00\x00\x0cIDATx\x9cc\xf8\xcf\xc0"
    b"\x00\x00\x03\x01\x01\x00\x18\xdd\x8d\xb0\x00\x00\x00\x00IEND\xaeB`\x82"
)


@pytest.fixture(autouse=True)
def _reset_traces():
    reset_llm_tracing()
    yield
    reset_llm_tracing()


def _inprocess_dispatch(cmd, capture_output, text):
    """Run real child script main() in-process so socket-blocked mocks apply cleanly."""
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
    except Exception as exc:
        rc = 1
        err_buf.write(f"{type(exc).__name__}: {exc}\n")
    finally:
        sys.argv = old_argv
        root_logger.removeHandler(handler)
    return SimpleNamespace(
        returncode=rc, stdout=out_buf.getvalue(), stderr=err_buf.getvalue()
    )


def _run_driver_through_step_layers(
    *,
    monkeypatch,
    tmp_path: Path,
    db: Path,
    outdir: Path,
    pmc_dir: Path | None = None,
    skip: list[str] | None = None,
) -> tuple[int, list[str], dict]:
    """Run real run_all_layers.main() and feed its artifacts into gvf_run.step_layers."""
    argv = [
        "run_all_layers.py",
        "--gene",
        "SYNTH1",
        "--db",
        str(db),
        "--outdir",
        str(outdir),
    ]
    if pmc_dir is not None:
        argv.extend(["--pmc-dir", str(pmc_dir)])
    for layer in skip or []:
        argv.extend(["--skip", layer])

    monkeypatch.setattr(run_all_layers.subprocess, "run", _inprocess_dispatch)
    monkeypatch.setattr(sys, "argv", argv)

    driver_err = io.StringIO()
    driver_handler = logging.StreamHandler(driver_err)
    logging.getLogger().addHandler(driver_handler)
    try:
        rc = run_all_layers.main()
    finally:
        logging.getLogger().removeHandler(driver_handler)

    prog = json.loads((outdir / "progression.json").read_text(encoding="utf-8"))

    monkeypatch.setattr(
        gvf_run.subprocess,
        "run",
        lambda cmd, capture_output, text: SimpleNamespace(
            returncode=rc, stdout="", stderr=driver_err.getvalue()
        ),
    )
    stage_failures: list[str] = []
    gvf_run.step_layers(
        gene="SYNTH1",
        db=db,
        run_dir=tmp_path,
        gold=None,
        outdir=outdir,
        with_v12=None,
        stage_failures=stage_failures,
    )
    return rc, stage_failures, prog


# ---------------------------------------------------------------------------
# Finding 1: Mocked PubTator 503 (all-batch & partial-batch) and ClinVar 503
# ---------------------------------------------------------------------------


def test_pubtator_503_fails_and_surfaces_through_run_all_layers_and_step_layers(
    tmp_path: Path, monkeypatch
):
    db = tmp_path / "SYNTH1.db"
    con = create_database_schema(str(db))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000001', 'SYNTH1')")
    con.commit()
    con.close()

    def fake_get(url, params=None, timeout=30):
        if "esearch.fcgi" in url:
            return SimpleNamespace(
                status_code=200,
                json=lambda: {"esearchresult": {"idlist": ["999999"]}},
                text="{}",
            )
        return SimpleNamespace(status_code=503, text="Service Unavailable")

    monkeypatch.setenv("NCBI_EMAIL", _FAKE_EMAIL)
    monkeypatch.setattr(ingest_pubtator.requests, "get", fake_get)
    monkeypatch.setattr(ingest_pubtator.time, "sleep", lambda _s: None)

    outdir = tmp_path / "layers_pt503"
    rc, stage_failures, prog = _run_driver_through_step_layers(
        monkeypatch=monkeypatch,
        tmp_path=tmp_path,
        db=db,
        outdir=outdir,
        skip=["clinvar", "figures"],
    )

    assert rc == run_all_layers.EXIT_LAYER_FAILURES
    assert prog["failures"] == ["pubtator layer: ingest_pubtator.py exited 1"]
    assert len(prog["failure_details"]) == 1
    assert "PubTator3 lookup failed" in prog["failure_details"][0]["summary"]
    assert len(stage_failures) == 1
    assert "pubtator layer: ingest_pubtator.py exited 1" in stage_failures[0]
    assert "PubTator3 lookup failed" in stage_failures[0]


def test_pubtator_partial_batch_503_commits_surviving_batch_and_exits_nonzero(
    tmp_path: Path, monkeypatch, capsys
):
    db = tmp_path / "SYNTH1.db"
    con = create_database_schema(str(db))
    # 51 PMIDs -> 2 batches (50 + 1)
    for i in range(51):
        con.execute(
            "INSERT INTO papers (pmid, gene_symbol) VALUES (?, 'SYNTH1')",
            (str(90000100 + i),),
        )
    con.commit()
    con.close()

    batch_calls = {"n": 0}

    def fake_get(url, params=None, timeout=30):
        if "esearch.fcgi" in url:
            return SimpleNamespace(
                status_code=200,
                json=lambda: {"esearchresult": {"idlist": ["999999"]}},
                text="{}",
            )
        batch_calls["n"] += 1
        if batch_calls["n"] == 1:
            body = json.dumps(
                {
                    "PubTator3": [
                        {
                            "id": "90000100",
                            "passages": [
                                {
                                    "text": "Human SYNTH1 patients",
                                    "annotations": [
                                        {
                                            "text": "p.Arg34His",
                                            "infons": {
                                                "type": "ProteinMutation",
                                                "identifier": "CorrespondingGene:999999;HGVS:p.Arg34His",
                                            },
                                        }
                                    ],
                                }
                            ],
                        }
                    ]
                }
            )
            return SimpleNamespace(status_code=200, text=body)
        return SimpleNamespace(status_code=503, text="Upstream 503")

    monkeypatch.setattr(ingest_pubtator.requests, "get", fake_get)
    monkeypatch.setattr(ingest_pubtator.time, "sleep", lambda _s: None)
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
            _FAKE_EMAIL,
        ],
    )

    rc = ingest_pubtator.main()
    assert rc == 1
    payload = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert payload["added"] == 1
    assert payload["failed_batches"] == 1
    chk = sqlite3.connect(str(db))
    try:
        assert chk.execute("SELECT COUNT(*) FROM variant_papers").fetchone()[0] == 1
    finally:
        chk.close()


def test_clinvar_partial_failure_commits_surviving_pmid_and_exits_nonzero(
    tmp_path: Path, monkeypatch, capsys
):
    db = tmp_path / "SYNTH1.db"
    con = create_database_schema(str(db))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000001', 'SYNTH1')")
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000002', 'SYNTH1')")
    con.commit()
    con.close()

    monkeypatch.setattr(ingest_clinvar, "resolve_gene_id", lambda *a: "999999")
    monkeypatch.setattr(ingest_clinvar, "find_nonhuman_pubmed_pmids", lambda *a: set())
    monkeypatch.setattr(
        ingest_clinvar,
        "variants_for_pmid",
        lambda pmid, *a, **kw: (
            [("c.100G>A", "p.Arg34His", "synth")] if pmid == "90000001" else None
        ),
    )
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
            _FAKE_EMAIL,
        ],
    )
    assert ingest_clinvar.main() == 1
    payload = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert payload["added"] == 1
    assert payload["failed_pmids"] == 1


# ---------------------------------------------------------------------------
# Finding 2: Denied SQLite DELETE never silently exits 0 leaving excluded rows
# ---------------------------------------------------------------------------


def _make_excluded_stale_db(path: Path) -> None:
    con = create_database_schema(str(path))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000001', 'SYNTH1')")
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000002', 'SYNTH1')")
    con.execute(
        """INSERT INTO extraction_metadata (pmid, model_used, paper_scope_exclusion_reason)
           VALUES ('90000002', 'synthetic-model', ?)""",
        (NONHUMAN_ORTHOLOG_REASON,),
    )
    con.execute(
        """INSERT INTO variants (variant_id, gene_symbol, protein_notation)
           VALUES (1, 'SYNTH1', 'p.Gly50Val')"""
    )
    con.execute(
        """INSERT INTO variant_papers (variant_id, pmid, source_location)
           VALUES (1, '90000002', 'Table 1')"""
    )
    con.commit()
    con.close()


def test_denied_delete_via_authorizer_and_readonly_db_raises_in_paper_scope(
    tmp_path: Path,
):
    db = tmp_path / "auth_deny.db"
    _make_excluded_stale_db(db)

    # 1) SQLite authorizer denying DELETE
    con = sqlite3.connect(str(db))
    try:
        con.set_authorizer(
            lambda action, *args: (
                sqlite3.SQLITE_DENY
                if action == sqlite3.SQLITE_DELETE
                else sqlite3.SQLITE_OK
            )
        )
        with pytest.raises(sqlite3.DatabaseError, match="not authorized"):
            purge_excluded_paper_evidence(con)
    finally:
        con.close()

    # 2) Read-only DB connection
    ro_con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        with pytest.raises(sqlite3.OperationalError, match="readonly"):
            purge_excluded_paper_evidence(ro_con)
    finally:
        ro_con.close()


def test_denied_delete_trigger_fails_all_recovery_children_through_real_driver(
    tmp_path: Path, monkeypatch
):
    db = tmp_path / "trigger_deny.db"
    _make_excluded_stale_db(db)
    con = sqlite3.connect(str(db))
    con.execute(
        """CREATE TRIGGER deny_excluded_delete
           BEFORE DELETE ON variant_papers
           BEGIN SELECT RAISE(ABORT, 'delete denied by policy'); END"""
    )
    con.commit()
    con.close()

    pmc_dir = tmp_path / "pmc_fulltext"
    pmc_dir.mkdir()
    outdir = tmp_path / "layers_deny"

    monkeypatch.setenv("NCBI_EMAIL", _FAKE_EMAIL)
    monkeypatch.setattr(ingest_clinvar, "resolve_gene_id", lambda *a: "999999")
    monkeypatch.setattr(ingest_pubtator, "resolve_gene_id", lambda *a: "999999")

    rc, stage_failures, prog = _run_driver_through_step_layers(
        monkeypatch=monkeypatch,
        tmp_path=tmp_path,
        db=db,
        outdir=outdir,
        pmc_dir=pmc_dir,
    )

    assert rc == run_all_layers.EXIT_LAYER_FAILURES
    assert len(prog["failures"]) == 3  # clinvar, pubtator, figures all failed loudly!
    assert any("clinvar layer:" in f for f in prog["failures"])
    assert any("pubtator layer:" in f for f in prog["failures"])
    assert any("figures layer:" in f for f in prog["failures"])
    assert len(stage_failures) == 3
    assert all("delete denied by policy" in f for f in stage_failures)


# ---------------------------------------------------------------------------
# Finding 3: Message-less timeout never cached as successful figure read
# ---------------------------------------------------------------------------


def test_messageless_timeout_not_cached_and_surfaces_through_driver_paths(
    tmp_path: Path, monkeypatch
):
    db = tmp_path / "SYNTH1.db"
    con = create_database_schema(str(db))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000001', 'SYNTH1')")
    con.commit()
    con.close()

    pmc_dir = tmp_path / "pmc_fulltext"
    fig_dir = pmc_dir / "90000001_figures"
    fig_dir.mkdir(parents=True)
    # Two byte-identical copies: message-less TimeoutError on copy 1 must NOT claim digest!
    (fig_dir / "fig1.png").write_bytes(_TINY_PNG)
    (fig_dir / "fig1_copy.png").write_bytes(_TINY_PNG)
    outdir = tmp_path / "layers_timeout"

    calls = {"n": 0}

    def flaky_chat(data_url, model, prompt):
        calls["n"] += 1
        if calls["n"] == 1:
            raise TimeoutError()  # empty str(exc) == ""
        return (
            json.dumps({"variants": [{"protein": "p.Arg55Trp", "evidence": "fig"}]}),
            None,
        )

    monkeypatch.setattr(fvr, "_uses_responses_api", lambda _m: False)
    monkeypatch.setattr(fvr, "_call_chat_completions_with_status", flaky_chat)
    monkeypatch.setattr(fvr, "_default_vision_model", lambda: "gpt-4o-synth")
    monkeypatch.setattr(fvr, "_figure_triage_enabled", lambda: False)

    rc, stage_failures, prog = _run_driver_through_step_layers(
        monkeypatch=monkeypatch,
        tmp_path=tmp_path,
        db=db,
        outdir=outdir,
        pmc_dir=pmc_dir,
        skip=["clinvar", "pubtator"],
    )

    assert calls["n"] == 2  # fig1_copy was NOT skipped as duplicate after fig1 failed!
    assert rc == run_all_layers.EXIT_LAYER_FAILURES
    assert prog["failures"] == ["figures layer: extract_figure_variants.py exited 3"]
    assert len(stage_failures) == 1
    assert "TimeoutError" in stage_failures[0]

    pmid_report = json.loads(
        (outdir / "figure_reads" / "90000001.json").read_text(encoding="utf-8")
    )
    assert pmid_report["per_figure"][0]["error"] == "TimeoutError"
    fig_summary = json.loads(
        (outdir / "figure_reads" / "summary.json").read_text(encoding="utf-8")
    )
    assert fig_summary["total_failed_reads"] == 1
    assert fig_summary["total_db_added"] == 1

    # Re-running extract_figure_variants WITHOUT --force must NOT reuse failed cache.
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "extract_figure_variants.py",
            "--gene",
            "SYNTH1",
            "--pmc-dir",
            str(pmc_dir),
            "--auto-pmids",
            "--out",
            str(outdir / "figure_reads"),
            "--db",
            str(db),
        ],
    )
    assert efv.main() == 0
    assert (
        calls["n"] == 3
    )  # re-read fig1 (succeeded, then claimed digest for fig1_copy)

    # Also verify legacy cached {"error": ""} invalidates cache & fails cleanly.
    legacy_path = outdir / "figure_reads" / "90000001.json"
    legacy = json.loads(legacy_path.read_text(encoding="utf-8"))
    legacy["per_figure"][0]["error"] = ""
    legacy_path.write_text(json.dumps(legacy), encoding="utf-8")
    assert efv._report_read_failures(legacy, include_pedigrees=False) == [
        {"image": "fig1.png", "lane": "figure", "error": "unknown_error"}
    ]

    # And verify Responses API exhausting retries on message-less ReadTimeout() sets error="ReadTimeout".
    monkeypatch.setenv("AZURE_AI_API_BASE", "https://synth.example.invalid")
    monkeypatch.setenv("AZURE_AI_API_KEY", _FAKE_KEY)
    monkeypatch.setenv("GVF_VISION_MAX_ATTEMPTS", "2")
    monkeypatch.setattr(vi.time, "sleep", lambda _s: None)
    monkeypatch.setattr(
        fte, "get_settings", lambda: SimpleNamespace(vision_reasoning_effort="low")
    )
    monkeypatch.setattr(fvr, "_uses_responses_api", lambda _m: True)
    with patch.object(
        fte.requests, "post", side_effect=requests.exceptions.ReadTimeout()
    ):
        res = fvr._read_one(fig_dir / "fig1.png", "SYNTH1", "azure_ai/gpt-5.6-sol")
    assert res.ok is False
    assert res.error == "ReadTimeout"


# ---------------------------------------------------------------------------
# Finding 4: Invented credentials never survive in figure & pedigree LLM traces
# ---------------------------------------------------------------------------


def test_invented_credentials_never_survive_in_figure_or_pedigree_traces_and_artifacts(
    tmp_path: Path, monkeypatch
):
    trace_root = configure_llm_tracing(tmp_path / "llm_traces", run_id="codex-redact")
    monkeypatch.setenv(
        "AZURE_AI_API_BASE",
        f"https://synth.example.invalid/openai/v1?api_key={_FAKE_KEY}&email={_FAKE_EMAIL}&sig={_FAKE_SIG}",
    )
    monkeypatch.setenv("AZURE_AI_API_KEY", _FAKE_KEY)
    monkeypatch.setenv("NCBI_EMAIL", _FAKE_EMAIL)
    monkeypatch.setenv("GVF_VISION_MAX_ATTEMPTS", "2")
    monkeypatch.setattr(vi.time, "sleep", lambda _s: None)
    monkeypatch.setattr(
        fte, "get_settings", lambda: SimpleNamespace(vision_reasoning_effort="low")
    )

    pmc_dir = tmp_path / "pmc_fulltext"
    fig_dir = pmc_dir / "90000001_figures"
    fig_dir.mkdir(parents=True)
    img_fig = fig_dir / "fig1.png"
    img_fig.write_bytes(_TINY_PNG)
    img_ped = fig_dir / "ped1.png"
    img_ped.write_bytes(_TINY_PNG + b"PED")

    secret_msg = (
        f"boom url?api_key={_FAKE_KEY}&email={_FAKE_EMAIL_ENC}&sig={_FAKE_SIG} "
        f"Authorization: Bearer {_FAKE_BEARER} contact {_FAKE_EMAIL}"
    )

    # 1) Figure variant reader (Responses API ConnectionError) through extract_figure_variants -> run_all_layers -> step_layers
    db = tmp_path / "SYNTH1.db"
    con = create_database_schema(str(db))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000001', 'SYNTH1')")
    con.commit()
    con.close()
    outdir = tmp_path / "layers_trace_redact"

    monkeypatch.setattr(fvr, "_default_vision_model", lambda: "azure_ai/gpt-5.6-sol")
    monkeypatch.setattr(fvr, "_figure_triage_enabled", lambda: False)
    with patch.object(
        fte.requests,
        "post",
        side_effect=requests.exceptions.ConnectionError(secret_msg),
    ):
        rc, stage_failures, _prog = _run_driver_through_step_layers(
            monkeypatch=monkeypatch,
            tmp_path=tmp_path,
            db=db,
            outdir=outdir,
            pmc_dir=pmc_dir,
            skip=["clinvar", "pubtator"],
        )
    assert rc == run_all_layers.EXIT_LAYER_FAILURES
    assert stage_failures

    # 2) Pedigree extractor (Responses API HTTP 400 echoing credentials + ConnectionError)
    ext = pe.PedigreeExtractor.__new__(pe.PedigreeExtractor)
    ext.model = "azure_ai/gpt-5.6-sol"
    ext.gene = "SYNTH1"
    ext.pmid = "90000001"
    ext._last_vision_status = None
    ext._last_vision_error = None
    ext.last_failure = None
    ext.last_failure_detail = None

    with patch.object(
        pe.requests,
        "post",
        return_value=SimpleNamespace(status_code=400, text=secret_msg, headers={}),
    ):
        assert ext.extract_pedigree(img_ped, caption="Pedigree") is None
    with patch.object(
        pe.requests,
        "post",
        side_effect=requests.exceptions.ConnectionError(secret_msg),
    ):
        assert ext.extract_pedigree(img_ped, caption="Pedigree") is None

    # 3) Figure OCR text extractor (Responses API failure)
    with patch.object(
        fte.requests,
        "post",
        return_value=SimpleNamespace(status_code=400, text=secret_msg, headers={}),
    ):
        assert (
            fte.extract_images_to_markdown(
                [img_fig], model="azure_ai/gpt-5.6-sol", gene="SYNTH1", pmid="90000001"
            )
            == ""
        )

    # Finalize trace manifest so every trace artifact is verified too.
    manifest = build_trace_manifest(
        trace_root,
        output_path=trace_root / "trace_manifest.json",
        run_id="codex-redact",
    )
    assert manifest["llm_call_count"] >= 6
    assert manifest["decision_event_count"] >= 3

    # Assert ZERO invented credentials survived in ANY trace file or run artifact!
    secrets = (_FAKE_KEY, _FAKE_EMAIL, _FAKE_EMAIL_ENC, _FAKE_BEARER, _FAKE_SIG)
    inspected_files = [
        p
        for base in (trace_root, outdir)
        for p in sorted(base.rglob("*"))
        if p.is_file()
    ]
    assert len(inspected_files) >= 10
    for path in inspected_files:
        text = path.read_text(encoding="utf-8", errors="replace")
        for secret in secrets:
            assert secret not in text, f"Secret {secret!r} leaked in {path}"
    for failure in stage_failures:
        for secret in secrets:
            assert secret not in failure, f"Secret {secret!r} leaked in stage_failures"
