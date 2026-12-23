"""Offline synthetic regression tests for Europe PMC cursor paging, discovery
outage resilience, CLI --email -> NCBI_EMAIL propagation, recover_counts model
selection, and pre-extraction supplement-gap warnings.

All identifiers, genes, PMIDs, emails, and payloads are invented.
"""

from __future__ import annotations

import logging
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import requests
from typer.testing import CliRunner

import cli
import cli.automated_workflow as workflow
import cli.discover as discover_mod
import gene_literature.discovery as discovery
import scripts.recover_counts as recover_counts
from config.settings import Settings, get_settings, reset_settings_cache
from harvesting.supplement_reference_parser import check_supplement_gap
from utils import pubmed_utils


class _FakeHTTPResponse:
    def __init__(
        self, payload=None, *, status_code: int = 200, json_error: bool = False
    ):
        self._payload = payload
        self.status_code = status_code
        self._json_error = json_error

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            err = requests.exceptions.HTTPError(f"HTTP {self.status_code}")
            err.response = self
            raise err

    def json(self):
        if self._json_error:
            raise ValueError("Malformed JSON payload")
        return self._payload


@pytest.fixture
def no_epmc_retry_sleep(monkeypatch):
    """Disable tenacity retry backoff sleeps for fast deterministic tests."""
    retry_obj = getattr(pubmed_utils._fetch_europepmc_page, "retry", None)
    if retry_obj is not None:
        monkeypatch.setattr(retry_obj, "sleep", lambda _seconds: None)


# ---------------------------------------------------------------------------
# 1. Europe PMC cursor pagination & retry behavior
# ---------------------------------------------------------------------------


def test_query_europepmc_pages_past_1000_records_and_skips_missing_pmids(
    monkeypatch, caplog, no_epmc_retry_sleep
):
    """Cursor pagination reads all pages past Europe PMC's 1,000-record page cap."""
    pages = {
        "*": {
            "hitCount": 2350,
            "nextCursorMark": "CUR_2",
            "resultList": {
                "result": [{"pmid": str(90000000 + i)} for i in range(1000)]
            },
        },
        "CUR_2": {
            "hitCount": 2350,
            "nextCursorMark": "CUR_3",
            "resultList": {
                "result": (
                    [{"pmid": str(90001000 + i)} for i in range(950)]
                    + [{"pmcid": f"PMC99{i}"} for i in range(50)]  # no PMID
                )
            },
        },
        "CUR_3": {
            "hitCount": 2350,
            "nextCursorMark": "CUR_3",  # Europe PMC terminal cursor marker
            "resultList": {"result": [{"pmid": str(90002000 + i)} for i in range(350)]},
        },
    }
    seen_calls: list[dict] = []

    def fake_get(url, params=None, timeout=30):
        seen_calls.append(dict(params or {}))
        cursor = (params or {}).get("cursorMark")
        assert cursor in pages, f"Unexpected cursorMark: {cursor}"
        return _FakeHTTPResponse(pages[cursor])

    monkeypatch.setattr(pubmed_utils.requests, "get", fake_get)

    with caplog.at_level(logging.WARNING, logger="utils.pubmed_utils"):
        pmids = pubmed_utils.query_europepmc("SYNTH1", max_results=3000)

    assert len(pmids) == 1000 + 950 + 350
    assert "90000000" in pmids
    assert "90002349" in pmids
    assert [c["cursorMark"] for c in seen_calls] == ["*", "CUR_2", "CUR_3"]
    assert all(c["pageSize"] <= 1000 for c in seen_calls)
    # Full hit list exhausted -> no spurious truncation warning.
    assert not caplog.records


def test_query_europepmc_respects_max_results_and_warns_on_truncation(
    monkeypatch, caplog, no_epmc_retry_sleep
):
    pages = {
        "*": {
            "hitCount": 3000,
            "nextCursorMark": "CUR_2",
            "resultList": {
                "result": [{"pmid": str(91000000 + i)} for i in range(1000)]
            },
        },
        "CUR_2": {
            "hitCount": 3000,
            "nextCursorMark": "CUR_3",
            "resultList": {"result": [{"pmid": str(91001000 + i)} for i in range(500)]},
        },
    }
    seen_calls: list[dict] = []

    def fake_get(url, params=None, timeout=30):
        seen_calls.append(dict(params or {}))
        return _FakeHTTPResponse(pages[params["cursorMark"]])

    monkeypatch.setattr(pubmed_utils.requests, "get", fake_get)

    with caplog.at_level(logging.WARNING, logger="utils.pubmed_utils"):
        pmids = pubmed_utils.query_europepmc("SYNTH1", max_results=1200)

    assert len(pmids) == 1200
    assert len(seen_calls) == 2
    assert seen_calls[0]["pageSize"] == 1000
    assert seen_calls[1]["pageSize"] == 200
    assert any("reported hitCount=3000" in rec.getMessage() for rec in caplog.records)


def test_query_europepmc_retries_only_failed_page_and_raises_on_permanent_page_failure(
    monkeypatch, no_epmc_retry_sleep
):
    calls_by_cursor = {"*": 0, "CUR_2": 0}

    def fake_get_recover(url, params=None, timeout=30):
        cursor = params["cursorMark"]
        calls_by_cursor[cursor] += 1
        if cursor == "*":
            return _FakeHTTPResponse(
                {
                    "hitCount": 12,
                    "nextCursorMark": "CUR_2",
                    "resultList": {
                        "result": [{"pmid": str(92000000 + i)} for i in range(6)]
                    },
                }
            )
        if calls_by_cursor["CUR_2"] == 1:
            return _FakeHTTPResponse(status_code=503)
        return _FakeHTTPResponse(
            {
                "hitCount": 12,
                "nextCursorMark": "CUR_2",
                "resultList": {
                    "result": [{"pmid": str(92000010 + i)} for i in range(6)]
                },
            }
        )

    monkeypatch.setattr(pubmed_utils.requests, "get", fake_get_recover)
    pmids = pubmed_utils.query_europepmc("SYNTH1", max_results=50)
    assert len(pmids) == 12
    assert calls_by_cursor == {"*": 1, "CUR_2": 2}

    # Permanent failure on page 2 must raise instead of silently truncating at page 1.
    def fake_get_fail_page2(url, params=None, timeout=30):
        if params["cursorMark"] == "*":
            return _FakeHTTPResponse(
                {
                    "hitCount": 12,
                    "nextCursorMark": "CUR_2",
                    "resultList": {
                        "result": [{"pmid": str(92000000 + i)} for i in range(6)]
                    },
                }
            )
        return _FakeHTTPResponse(status_code=503)

    monkeypatch.setattr(pubmed_utils.requests, "get", fake_get_fail_page2)
    with pytest.raises(requests.exceptions.HTTPError):
        pubmed_utils.query_europepmc("SYNTH1", max_results=50)


def test_query_europepmc_raises_on_malformed_json_and_stops_on_cursor_cycle(
    monkeypatch, no_epmc_retry_sleep
):
    monkeypatch.setattr(
        pubmed_utils.requests,
        "get",
        lambda url, params=None, timeout=30: _FakeHTTPResponse(json_error=True),
    )
    with pytest.raises(ValueError, match="Malformed JSON"):
        pubmed_utils.query_europepmc("SYNTH1", max_results=10)

    # Cyclic cursor: * -> A -> * must terminate after 2 pages cleanly.
    seen: list[str] = []

    def fake_cycle(url, params=None, timeout=30):
        c = params["cursorMark"]
        seen.append(c)
        nxt = "CUR_A" if c == "*" else "*"
        return _FakeHTTPResponse(
            {
                "hitCount": 20,
                "nextCursorMark": nxt,
                "resultList": {"result": [{"pmid": "93000001"}]},
            }
        )

    monkeypatch.setattr(pubmed_utils.requests, "get", fake_cycle)
    assert pubmed_utils.query_europepmc("SYNTH1", max_results=50) == {"93000001"}
    assert seen == ["*", "CUR_A"]
    assert pubmed_utils.query_europepmc("SYNTH1", max_results=0) == set()


# ---------------------------------------------------------------------------
# 2. Discovery outage resilience when Europe PMC fails
# ---------------------------------------------------------------------------


def test_discovery_records_europepmc_outage_and_preserves_pubmed_results(monkeypatch):
    class _StubPubMedClient:
        def __init__(self, **kwargs):
            pass

        def search(self, query):
            return ["94000001", "94000002"]

    monkeypatch.setattr(discovery, "PubMedClient", _StubPubMedClient)
    monkeypatch.setattr(
        discovery,
        "query_europepmc",
        lambda gene, max_results=100: (_ for _ in ()).throw(
            requests.exceptions.ConnectionError("Europe PMC 503 outage")
        ),
    )
    settings = Settings(
        ncbi_email="synth@example.invalid",
        anthropic_api_key="offline-test-key",
        use_pubmind=False,
        use_pubmed=True,
        use_europepmc=True,
    )

    result = discovery.discover_pmids_for_gene(
        "SYNTH1", email="synth@example.invalid", settings=settings
    )

    assert result.pubmed_pmids == ["94000001", "94000002"]
    assert result.europepmc_pmids == []
    assert result.combined_pmids == ["94000001", "94000002"]
    assert any(
        fq["source"] == "EuropePMC" and "503 outage" in fq["error"]
        for fq in result.failed_queries
    )


def test_discovery_raises_when_europepmc_is_only_source_and_fails(monkeypatch):
    monkeypatch.setattr(
        discovery,
        "query_europepmc",
        lambda gene, max_results=100: (_ for _ in ()).throw(
            requests.exceptions.Timeout("Europe PMC timed out")
        ),
    )
    settings = Settings(
        ncbi_email="synth@example.invalid",
        anthropic_api_key="offline-test-key",
        use_pubmind=False,
        use_pubmed=False,
        use_europepmc=True,
    )

    with pytest.raises(discovery.DiscoveryError, match="Europe PMC timed out"):
        discovery.discover_pmids_for_gene(
            "SYNTH1", email="synth@example.invalid", settings=settings
        )


# ---------------------------------------------------------------------------
# 3. CLI --email -> NCBI_EMAIL propagation (gvf discover & automated_workflow)
# ---------------------------------------------------------------------------


def test_gvf_discover_exports_email_as_ncbi_email_before_settings_validation(
    tmp_path: Path, monkeypatch
):
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.setenv("MODEL_PROVIDER", "anthropic")
    monkeypatch.setenv("ANTHROPIC_API_KEY", "offline-test-key")
    reset_settings_cache()

    observed_emails: list[str | None] = []
    monkeypatch.setattr(discover_mod, "initialize_runtime", lambda: None)
    monkeypatch.setattr(discover_mod, "setup_logging", lambda **kw: None)

    def fake_run_discover(**kwargs):
        observed_emails.append(os.environ.get("NCBI_EMAIL"))
        observed_emails.append(get_settings().ncbi_email)
        out = tmp_path / "SYNTH1" / "SYNTH1_discover.csv"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("pmid\n", encoding="utf-8")
        return out

    monkeypatch.setattr(discover_mod, "run_discover", fake_run_discover)

    result = CliRunner().invoke(
        cli.app,
        [
            "discover",
            "SYNTH1",
            "--email",
            "synth.discover@example.invalid",
            "--output",
            str(tmp_path),
            "--no-auto-synonyms",
        ],
    )
    assert result.exit_code == 0, result.output
    assert observed_emails == [
        "synth.discover@example.invalid",
        "synth.discover@example.invalid",
    ]


def test_automated_workflow_main_exports_email_as_ncbi_email(
    tmp_path: Path, monkeypatch
):
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.setenv("MODEL_PROVIDER", "azure")
    monkeypatch.setenv("AZURE_AI_API_KEY", "offline-test-key")
    monkeypatch.setenv("AZURE_AI_API_BASE", "https://offline.invalid/openai/v1")
    reset_settings_cache()

    seen: dict[str, str | None] = {}

    def fake_workflow(**kwargs):
        seen["env"] = os.environ.get("NCBI_EMAIL")
        seen["settings"] = get_settings().ncbi_email
        return {"success": True}

    monkeypatch.setattr(
        workflow, "automated_variant_extraction_workflow", fake_workflow
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "automated_workflow",
            "SYNTH1",
            "--email",
            "synth.workflow@example.invalid",
            "--output",
            str(tmp_path),
        ],
    )

    with pytest.raises(SystemExit) as exc:
        workflow.main()

    assert exc.value.code == 0
    assert seen == {
        "env": "synth.workflow@example.invalid",
        "settings": "synth.workflow@example.invalid",
    }


# ---------------------------------------------------------------------------
# 4. scripts/recover_counts.py uses settings.get_count_recovery_model()
# ---------------------------------------------------------------------------


def test_recover_counts_cli_uses_provider_routed_model(tmp_path: Path, monkeypatch):
    db = tmp_path / "SYNTH1.db"
    db.write_bytes(b"")
    monkeypatch.setenv("MODEL_PROVIDER", "azure")
    monkeypatch.setenv("AZURE_AI_API_KEY", "offline-test-key")
    monkeypatch.setenv("AZURE_AI_API_BASE", "https://offline.invalid/openai/v1")
    monkeypatch.setenv("NCBI_EMAIL", "synth@example.invalid")
    reset_settings_cache()

    expected_model = get_settings().get_count_recovery_model()
    assert expected_model.startswith("azure_ai/")
    captured: dict[str, str] = {}

    def fake_run_count_recovery(*args, **kwargs):
        captured["model"] = kwargs["model"]
        return {
            "gaps_found": 0,
            "papers_with_gaps": 0,
            "counts_accepted": 0,
            "counts_written": 0,
            "counts_rejected": 0,
            "papers_without_source": 0,
            "papers_failed": 0,
            "results": [],
        }

    monkeypatch.setattr(recover_counts, "recover_counts", fake_run_count_recovery)
    monkeypatch.setattr(recover_counts, "default_source_roots", lambda _db: [])

    rc = recover_counts.main(
        ["--db", str(db), "--gene", "SYNTH1", "--dry-run", "--no-backup"]
    )
    assert rc == 0
    assert captured["model"] == expected_model


# ---------------------------------------------------------------------------
# 5. Pre-extraction supplement-gap check omits false "extraction found only 0"
# ---------------------------------------------------------------------------


def test_check_supplement_gap_pre_extraction_omits_false_zero_variant_warning():
    text = (
        "We identified 54 variants (Supplementary Table S1 and Table S2) in our cohort."
    )
    # Pre-extraction (extracted_variant_count=None), all referenced tables downloaded:
    gap_complete = check_supplement_gap(
        text=text, downloaded_count=2, extracted_variant_count=None
    )
    assert gap_complete["has_gap"] is False
    assert gap_complete["warnings"] == []
    assert gap_complete["extracted_variants"] is None

    # Pre-extraction, missing tables still flagged, without bogus "extraction found only 0":
    gap_missing_tables = check_supplement_gap(
        text=text, downloaded_count=0, extracted_variant_count=None
    )
    assert gap_missing_tables["has_gap"] is True
    assert any("supplementary table(s)" in w for w in gap_missing_tables["warnings"])
    assert not any("extraction found only" in w for w in gap_missing_tables["warnings"])

    # Post-extraction explicit 0 still warns:
    gap_post_extract = check_supplement_gap(
        text=text, downloaded_count=2, extracted_variant_count=0
    )
    assert gap_post_extract["has_gap"] is True
    assert any("extraction found only 0" in w for w in gap_post_extract["warnings"])
