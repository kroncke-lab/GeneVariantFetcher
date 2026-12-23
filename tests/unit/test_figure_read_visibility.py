"""Offline synthetic regression tests for figure & pedigree read failure/truncation
visibility, cache safety, and nonzero partial-failure exit semantics.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest
import requests

import harvesting.figure_text_extractor as fte
import harvesting.figure_variant_reader as fvr
import pipeline.pedigree_extractor as pe
import scripts.extract_figure_variants as efv
from harvesting.migrate_to_sqlite import create_database_schema
from scripts.recall_recovery import run_all_layers
from utils.llm_trace import (
    TRACE_MANIFEST_NAME,
    configure_llm_tracing,
    reset_llm_tracing,
)


@pytest.fixture(autouse=True)
def _reset_traces():
    reset_llm_tracing()
    yield
    reset_llm_tracing()


@pytest.fixture()
def _azure_env(monkeypatch):
    monkeypatch.setenv("AZURE_AI_API_BASE", "https://synth.example.invalid")
    monkeypatch.setenv("AZURE_AI_API_KEY", "synth-key")


def _png(path: Path, payload: bytes = b"synth-img") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"\x89PNG\r\n\x1a\n" + payload)
    return path


def _http_resp(status_code: int, payload: dict | str):
    class _R:
        def __init__(self):
            self.status_code = status_code
            self._payload = payload
            self.text = (
                json.dumps(payload) if isinstance(payload, dict) else str(payload)
            )

        def json(self):
            if isinstance(self._payload, dict):
                return self._payload
            raise json.JSONDecodeError("bad", self.text, 0)

    return _R()


def _responses_envelope(
    text: str | None, *, status: str = "completed", reason: str | None = None
) -> dict:
    body: dict = {"id": "resp_synth", "status": status, "output": []}
    if text is not None:
        body["output"].append(
            {
                "type": "message",
                "content": [{"type": "output_text", "text": text}],
            }
        )
    if reason is not None:
        body["incomplete_details"] = {"reason": reason}
    return body


def _chat_response(text: str, *, finish_reason: str = "stop"):
    return SimpleNamespace(
        choices=[
            SimpleNamespace(
                message=SimpleNamespace(content=text),
                finish_reason=finish_reason,
            )
        ]
    )


def _decisions(trace_root: Path, event_type: str) -> list[dict]:
    out = []
    for path in sorted(trace_root.rglob("*.json")):
        if path.name == TRACE_MANIFEST_NAME:
            continue
        rec = json.loads(path.read_text(encoding="utf-8"))
        ev = rec.get("event") or {}
        if ev.get("type") == event_type:
            out.append(ev["data"])
    return out


def _make_synth_db(path: Path) -> None:
    con = create_database_schema(str(path))
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('90000101', 'SYNTH1')")
    con.execute(
        """INSERT INTO variants (variant_id, gene_symbol, protein_notation)
           VALUES (1, 'SYNTH1', 'p.Arg34His')"""
    )
    con.execute(
        """INSERT INTO variant_papers (variant_id, pmid, source_location, source_layer)
           VALUES (1, '90000101', 'Table 1', 'llm_table')"""
    )
    con.commit()
    con.close()


# --- 1. Figure variant reader: truncation / unparseable / empty visibility ---


def test_responses_api_truncated_partial_json_sets_error_and_leaves_digest_unclaimed(
    tmp_path: Path, monkeypatch, _azure_env
):
    trace_root = configure_llm_tracing(tmp_path / "traces", run_id="trunc-partial")
    monkeypatch.setattr(
        fte, "get_settings", lambda: SimpleNamespace(vision_reasoning_effort="low")
    )
    img1 = _png(tmp_path / "fig1.png", b"identical-bytes")
    img2 = _png(tmp_path / "fig1_copy.png", b"identical-bytes")

    replies = iter(
        [
            _http_resp(
                200,
                _responses_envelope(
                    '{"variants": [{"protein": "p.Arg34',
                    status="incomplete",
                    reason="max_output_tokens",
                ),
            ),
            _http_resp(
                200,
                _responses_envelope('{"variants": [{"protein": "p.Arg34His"}]}'),
            ),
        ]
    )
    with patch.object(fte.requests, "post", lambda *a, **k: next(replies)):
        report = fvr.read_images(
            [img1, img2], "SYNTH1", pmid="90000101", model="azure_ai/gpt-5.6-sol"
        )

    assert report.per_figure[0].error == "truncated:max_output_tokens"
    assert report.per_figure[0].ok is False
    assert report.per_figure[0].variants == []
    # Failed/truncated read must NOT claim the digest and suppress the copy.
    assert report.per_figure[1].skipped is None
    assert report.per_figure[1].error is None
    assert report.per_figure[1].ok is True
    assert [v["protein"] for v in report.distinct_variants] == ["p.Arg34His"]

    decs = _decisions(trace_root, "figure_variant_read_decision")
    assert decs[0]["decision_source"] == "truncated_response"
    assert decs[0]["error"] == "truncated:max_output_tokens"
    assert decs[1]["decision_source"] == "variants_read"


def test_responses_api_exhausted_empty_after_low_effort_retry_sets_truncated_error(
    tmp_path: Path, monkeypatch, _azure_env
):
    trace_root = configure_llm_tracing(tmp_path / "traces", run_id="trunc-empty")
    monkeypatch.setattr(
        fte, "get_settings", lambda: SimpleNamespace(vision_reasoning_effort="medium")
    )
    burned = _http_resp(
        200, _responses_envelope(None, status="incomplete", reason="max_output_tokens")
    )
    calls = []

    def fake_post(*a, **k):
        calls.append(1)
        return burned

    img = _png(tmp_path / "fig1.png")
    with patch.object(fte.requests, "post", fake_post):
        report = fvr.read_images(
            [img], "SYNTH1", pmid="90000101", model="azure_ai/gpt-5.6-sol"
        )

    assert len(calls) == 2  # initial medium + low-effort retry
    assert report.per_figure[0].error == "truncated:max_output_tokens"
    assert report.per_figure[0].ok is False
    (dec,) = _decisions(trace_root, "figure_variant_read_decision")
    assert dec["decision_source"] == "truncated_response"
    assert dec["error"] == "truncated:max_output_tokens"


def test_chat_completions_finish_reason_length_marks_truncated(
    tmp_path: Path, monkeypatch
):
    img = _png(tmp_path / "fig1.png")
    monkeypatch.setattr(
        fvr,
        "litellm_completion",
        lambda *a, **k: _chat_response(
            '{"variants": [{"protein": "p.Arg34His"}]}', finish_reason="length"
        ),
    )

    report = fvr.read_images(
        [img], "SYNTH1", pmid="90000101", model="anthropic/claude-fixture"
    )

    assert report.per_figure[0].error == "truncated:length"
    assert report.per_figure[0].ok is False
    assert report.per_figure[0].variants == []


def test_unparseable_and_empty_chat_responses_set_errors_while_clean_empty_is_ok(
    tmp_path: Path, monkeypatch
):
    img_ok = _png(tmp_path / "ok.png", b"same-ok")
    img_ok_dup = _png(tmp_path / "ok_dup.png", b"same-ok")
    img_bad = _png(tmp_path / "bad.png", b"bad-bytes")
    img_empty = _png(tmp_path / "empty.png", b"empty-bytes")

    replies = iter(
        [
            _chat_response('{"variants": []}'),
            _chat_response("this is not json"),
            _chat_response("   "),
        ]
    )
    monkeypatch.setattr(fvr, "litellm_completion", lambda *a, **k: next(replies))

    report = fvr.read_images(
        [img_ok, img_ok_dup, img_bad, img_empty],
        "SYNTH1",
        pmid="90000101",
        model="anthropic/claude-fixture",
    )

    assert report.per_figure[0].error is None and report.per_figure[0].ok is True
    assert report.per_figure[1].skipped == "duplicate_image:ok.png"
    assert report.per_figure[2].error == "unparseable_response"
    assert report.per_figure[2].ok is False
    assert report.per_figure[3].error == "empty_output"
    assert report.per_figure[3].ok is False


# --- 2. Pedigree extractor: distinguish timeout / 400 / truncation / parse ---


def _new_pedigree_extractor(model: str) -> pe.PedigreeExtractor:
    ext = pe.PedigreeExtractor.__new__(pe.PedigreeExtractor)
    ext.model = model
    ext.gene = "SYNTH1"
    ext.pmid = "90000101"
    ext._last_vision_status = None
    ext._last_vision_error = None
    ext.last_failure = None
    ext.last_failure_detail = None
    return ext


def test_pedigree_responses_api_timeout_is_call_failed_not_unparseable(
    tmp_path: Path, monkeypatch, _azure_env
):
    trace_root = configure_llm_tracing(tmp_path / "traces", run_id="ped-timeout")
    ext = _new_pedigree_extractor("azure_ai/gpt-5.6-sol")
    img = _png(tmp_path / "ped1.png")

    with patch.object(
        pe.requests,
        "post",
        side_effect=requests.exceptions.ReadTimeout("timed out after 120s"),
    ):
        result = ext.extract_pedigree(img, caption="Pedigree of Family 1")

    assert result is None
    assert ext.last_failure == "call_failed"
    assert ext.last_failure_detail and "ReadTimeout" in ext.last_failure_detail
    (dec,) = _decisions(trace_root, "pedigree_extraction_decision")
    assert dec["decision_source"] == "call_failed"
    assert dec["error"] and "ReadTimeout" in dec["error"]
    assert dec["failed_trace_ids"]


def test_pedigree_responses_api_oversized_400_and_incomplete_truncation(
    tmp_path: Path, monkeypatch, _azure_env
):
    img = _png(tmp_path / "ped1.png")

    ext_400 = _new_pedigree_extractor("azure_ai/gpt-5.6-sol")
    with patch.object(
        pe.requests,
        "post",
        return_value=_http_resp(
            400, "image requires 50224 patches, exceeding limit of 30000"
        ),
    ):
        assert ext_400.extract_pedigree(img, caption="Pedigree") is None
    assert ext_400.last_failure == "call_failed"
    assert (
        ext_400.last_failure_detail and "50224 patches" in ext_400.last_failure_detail
    )

    ext_trunc = _new_pedigree_extractor("azure_ai/gpt-5.6-sol")
    with patch.object(
        pe.requests,
        "post",
        return_value=_http_resp(
            200,
            _responses_envelope(
                '{"legend": {"source": "image"',
                status="incomplete",
                reason="max_output_tokens",
            ),
        ),
    ):
        assert ext_trunc.extract_pedigree(img, caption="Pedigree") is None
    assert ext_trunc.last_failure == "truncated_response"
    assert ext_trunc.last_failure_detail == "truncated:max_output_tokens"

    ext_chat = _new_pedigree_extractor("anthropic/claude-fixture")
    monkeypatch.setattr(
        pe,
        "litellm_completion",
        lambda *a, **k: _chat_response(
            '{"legend": {"source": "none", "text": "", "entries": []}, "pedigrees": []}',
            finish_reason="length",
        ),
    )
    assert ext_chat.extract_pedigree(img, caption="Pedigree") is None
    assert ext_chat.last_failure == "truncated_response"
    assert ext_chat.last_failure_detail == "truncated:length"


# --- 3. extract_figure_variants: cache safety, summary surfacing & exit 3 ----


def test_failed_figure_read_exits_3_surfaces_in_summary_and_invalidates_cache(
    tmp_path: Path, monkeypatch, caplog
):
    pmc = tmp_path / "pmc"
    _png(pmc / "90000101_figures" / "fig1.png", b"img-a")
    _png(pmc / "90000101_figures" / "fig2.png", b"img-b")
    db = tmp_path / "SYNTH1.db"
    _make_synth_db(db)
    out = tmp_path / "out"

    fail_fig2 = True
    calls: list[str] = []

    def fake_read_one(img: Path, gene: str, model: str, *, pmid: str = ""):
        calls.append(img.name)
        if img.name == "fig1.png":
            return fvr.FigureReadResult(
                image_path=str(img), variants=[{"protein": "p.Arg34His"}]
            )
        if fail_fig2:
            return fvr.FigureReadResult(
                image_path=str(img), error="truncated:max_output_tokens"
            )
        return fvr.FigureReadResult(
            image_path=str(img), variants=[{"protein": "p.Gly50Val"}]
        )

    monkeypatch.setattr(fvr, "_read_one", fake_read_one)
    args = SimpleNamespace(
        gene="SYNTH1",
        pmc_dir=str(pmc),
        out=str(out),
        pmid=None,
        pmid_file=None,
        missing_csv=None,
        auto_pmids=True,
        force=False,
        db=str(db),
        model="fixture/vision",
        max_images=None,
        pedigrees=False,
    )

    # Run 1: partial failure -> exits 3, surfaces in summary.json & logs, keeps fig1 ingest
    with caplog.at_level(logging.WARNING, logger="extract_figure_variants"):
        rc1 = efv.run(args)
    assert rc1 == efv.EXIT_IMAGE_READ_FAILURES
    summary1 = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary1["total_db_added"] == 1
    assert summary1["total_failed_reads"] == 1
    assert summary1["failed_pmids"] == ["90000101"]
    assert summary1["failed_reads"] == [
        {
            "pmid": "90000101",
            "image": "fig2.png",
            "lane": "figure",
            "error": "truncated:max_output_tokens",
        }
    ]
    assert summary1["pmids"][0]["failed_reads"] == 1
    logged = "\n".join(r.getMessage() for r in caplog.records)
    assert (
        "90000101" in logged
        and "fig2.png" in logged
        and "truncated:max_output_tokens" in logged
    )

    # Run 2 (without --force): must NOT reuse failed cache; recovers cleanly -> rc=0
    fail_fig2 = False
    calls.clear()
    rc2 = efv.run(args)
    assert rc2 == 0
    assert calls == ["fig1.png", "fig2.png"]
    summary2 = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary2["cached_pmids"] == 0
    assert "failed_reads" not in summary2
    assert "total_failed_reads" not in summary2
    assert summary2["total_variants"] == 2

    # Run 3 (without --force): now-clean report IS reused from cache
    calls.clear()
    rc3 = efv.run(args)
    assert rc3 == 0
    assert calls == []
    summary3 = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary3["cached_pmids"] == 1


def test_failed_pedigree_read_exits_3_surfaces_detail_and_invalidates_cache(
    tmp_path: Path, monkeypatch
):
    pmc = tmp_path / "pmc"
    figdir = pmc / "90000101_figures"
    _png(figdir / "ped1.png", b"ped-bytes")
    (figdir / "captions.json").write_text(
        json.dumps(
            [
                {
                    "filename": "ped1.png",
                    "binding": "url",
                    "title": "Figure 1",
                    "text": "Pedigree of Family 1 carrying SYNTH1 p.Arg34His.",
                }
            ]
        ),
        encoding="utf-8",
    )
    out = tmp_path / "out"

    fail_pedigree = True
    ped_calls: list[str] = []

    class _FakePedigreeExtractor:
        def __init__(self, model=None, *, gene=None, pmid=None):
            self.last_failure = None
            self.last_failure_detail = None

        def extract_pedigree(self, image_path: Path, caption=None):
            ped_calls.append(image_path.name)
            if fail_pedigree:
                self.last_failure = "call_failed"
                self.last_failure_detail = "ReadTimeout: timed out after 120s"
                return None
            return pe.normalize_pedigree_read(
                {
                    "legend": {"source": "none", "text": "", "entries": []},
                    "pedigrees": [],
                },
                caption,
            )

    monkeypatch.setattr(efv, "PedigreeExtractor", _FakePedigreeExtractor)
    args = SimpleNamespace(
        gene="SYNTH1",
        pmc_dir=str(pmc),
        out=str(out),
        pmid=None,
        pmid_file=None,
        missing_csv=None,
        auto_pmids=True,
        force=False,
        db=None,
        model="fixture/vision",
        max_images=None,
        pedigrees=True,
    )

    rc1 = efv.run(args)
    assert rc1 == efv.EXIT_IMAGE_READ_FAILURES
    summary1 = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary1["total_failed_reads"] == 1
    assert summary1["failed_reads"] == [
        {
            "pmid": "90000101",
            "image": "ped1.png",
            "lane": "pedigree",
            "error": "call_failed: ReadTimeout: timed out after 120s",
        }
    ]

    # Run 2 without --force retries the failed pedigree report instead of caching it
    fail_pedigree = False
    ped_calls.clear()
    rc2 = efv.run(args)
    assert rc2 == 0
    assert ped_calls == ["ped1.png"]
    summary2 = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary2["cached_pmids"] == 0
    assert "failed_reads" not in summary2


def test_run_all_layers_keeps_figures_added_and_records_error_on_exit_3(
    tmp_path: Path, monkeypatch
):
    pmc = tmp_path / "pmc"
    pmc.mkdir()
    out = tmp_path / "figure_reads"

    def fake_run(cmd, capture_output, text):
        out.mkdir(parents=True, exist_ok=True)
        (out / "summary.json").write_text(
            json.dumps(
                {
                    "total_db_added": 4,
                    "total_failed_reads": 1,
                    "failed_pmids": ["90000101"],
                }
            ),
            encoding="utf-8",
        )
        return SimpleNamespace(
            returncode=efv.EXIT_IMAGE_READ_FAILURES,
            stdout="",
            stderr="Figure extraction completed with 1 failed/unusable image read(s)\n",
        )

    monkeypatch.setattr(run_all_layers.subprocess, "run", fake_run)
    monkeypatch.setattr(run_all_layers, "_pedigree_lane_enabled", lambda: False)

    info = run_all_layers.run_figures("SYNTH1", tmp_path / "SYNTH1.db", pmc, out)
    assert info["total_db_added"] == 4
    assert info["total_failed_reads"] == 1
    assert info["error"] == "extract_figure_variants.py exited 3"
