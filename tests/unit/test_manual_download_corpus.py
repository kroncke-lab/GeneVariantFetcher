"""Operator queues reconcile historical failures against verified current holdings."""

import json

from cli.manual_downloads import _queue_rows
from pipeline import steps

ARTICLE = (
    "Methods\nResults\n"
    + "We measured outcomes and followed every patient in the cohort. " * 45
)


def _paper(corpus, gene, pmid, suffix="FULL_CONTEXT", body=ARTICLE):
    folder = corpus / gene / pmid
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{pmid}_{suffix}.md").write_text(body)


def test_corpus_uses_offline_guard_and_explicit_override(tmp_path, monkeypatch):
    run = tmp_path / "runs" / "KCNH2" / "timestamp"
    run.mkdir(parents=True)
    checkout = tmp_path / "checkout"
    corpus = checkout / "corpus"
    _paper(corpus, "KCNH2", "123")
    monkeypatch.setattr(steps, "__file__", str(checkout / "pipeline" / "steps.py"))
    monkeypatch.delenv("GVF_CORPUS_DIR", raising=False)

    def queued():
        return [r["PMID"] for r in _queue_rows(run, ["123", "124"])]

    monkeypatch.setenv("GVF_DISABLE_LOCAL_DATA", "1")
    assert queued() == ["123", "124"]
    monkeypatch.setenv("GVF_DISABLE_LOCAL_DATA", "0")
    assert queued() == ["124"]
    monkeypatch.setenv("GVF_DISABLE_LOCAL_DATA", "1")
    monkeypatch.setenv("GVF_CORPUS_DIR", str(corpus))
    assert queued() == ["124"]


def test_shared_holdings_require_article_bytes_and_match_pmid(tmp_path, monkeypatch):
    run = tmp_path / "historical" / "renamed-run"
    run.mkdir(parents=True)
    (run / "run_manifest.json").write_text(json.dumps({"gene_symbol": "KCNH2"}))
    corpus = tmp_path / "corpus"
    monkeypatch.setenv("GVF_CORPUS_DIR", str(corpus))
    _paper(corpus, "KCNH2", "11", suffix="CLEANED")
    _paper(corpus, "OTHER", "12")
    _paper(corpus, "KCNH2", "13", body="# ABSTRACT-ONLY FALLBACK")
    _paper(corpus, "OTHER", "13", suffix="CLEANED")
    shell = (
        "No usable article body recovered; supplement-only recovery.\n# SUPPLEMENTAL FILE 1: t.csv\n"
        + ARTICLE
    )
    _paper(corpus, "OTHER", "14", body=shell)
    (corpus / "INDEX.json").write_text(
        json.dumps(
            {
                "genes": {
                    "OTHER": {
                        "12": {"full_text_status": "stub"},
                        "13": {"full_text_status": "empty"},
                        "14": {"full_text_status": "ok"},
                        "15": {
                            "full_text_status": "ok",
                            "fulltext": str(corpus / "OTHER/12/12_FULL_CONTEXT.md"),
                        },
                    }
                }
            }
        )
    )
    assert [
        row["PMID"] for row in _queue_rows(run, ["11", "12", "13", "14", "15"])
    ] == ["14", "15"]


def test_csv_index_finds_shared_rendering_without_guessing_paths(tmp_path, monkeypatch):
    run = tmp_path / "KCNQ1" / "timestamp"
    run.mkdir(parents=True)
    corpus = tmp_path / "corpus"
    monkeypatch.setenv("GVF_CORPUS_DIR", str(corpus))
    _paper(corpus, "RYR2", "101", suffix="CLEANED")
    (corpus / "INDEX.csv").write_text(
        "gene,pmid,full_text_status\nRYR2,101,stub\nRYR2,102,ok\n"
    )
    assert [row["PMID"] for row in _queue_rows(run, ["101", "102"])] == ["102"]
