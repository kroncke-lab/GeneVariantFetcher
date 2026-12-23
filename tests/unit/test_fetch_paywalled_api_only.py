"""Unattended publisher recovery with a fake transport and no browser."""

import hashlib
import json
import sys
from urllib.parse import urlsplit

import pytest
import requests

from scripts import fetch_paywalled as fp


def _forbidden(*args, **kwargs):
    pytest.fail("Unexpected browser, network, or fallback call")


@pytest.fixture(autouse=True)
def _no_external_calls(monkeypatch):
    for name in (
        "load_chrome_cookies",
        "AuthenticatedBrowserPool",
        "BrowserHTMLFetcher",
        "prime_authenticated_browser",
        "pubmed_resolve_doi_and_title",
        "make_session",
        "fetch_one",
        "try_pmc_fallback",
        "try_scholar_pdf_fallback",
        "try_repository_pdf_fallback",
    ):
        monkeypatch.setattr(fp, name, _forbidden)
    monkeypatch.setattr(requests.adapters.HTTPAdapter, "send", _forbidden)
    monkeypatch.setattr(fp.WileyAPIClient, "scrape_fulltext_from_web", _forbidden)
    for publisher in ("ELSEVIER", "SPRINGER", "WILEY"):
        monkeypatch.setenv(publisher + "_API_KEY", "dummy-token")
    monkeypatch.delenv("ELSEVIER_INSTTOKEN", raising=False)


def _run(monkeypatch, out, *args):
    monkeypatch.setattr(
        sys, "argv", ["fetch_paywalled", "--api-only", "--output", str(out), *args]
    )
    return fp.main()


def _rows(out):
    return json.loads((out / "summary.json").read_text())


def _article():
    return (
        "# MAIN TEXT\n\n## Methods\n\n"
        + "\n\n".join(
            f"Section {i} describes the study population, the enrollment criteria, "
            "variant testing methods and results for all participants in this report."
            for i in range(85)
        )
        + "\n\n## Discussion\n\nClinical observations."
    )


def test_dry_run_no_network_or_writes(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(fp, "_api_client", _forbidden)
    out = tmp_path / "not_created"
    assert _run(monkeypatch, out, "--dry-run", "--pmid-doi", "12=10.1111/abc") == 0
    assert not out.exists()
    assert "Planned 1/1" in capsys.readouterr().out


def test_three_apis_staged_once_per_pmid(tmp_path, monkeypatch):
    def wiley(self, *, doi, try_web_scraping):
        assert not try_web_scraping
        return _article(), None

    monkeypatch.setattr(fp.WileyAPIClient, "fetch_fulltext", wiley)
    monkeypatch.setattr(
        fp.ElsevierAPIClient, "fetch_fulltext", lambda self, doi: (_article(), None)
    )
    monkeypatch.setattr(
        fp.SpringerAPIClient, "get_fulltext_by_doi", lambda self, doi: ("xml", None)
    )
    monkeypatch.setattr(
        fp.SpringerAPIClient, "jats_to_markdown", lambda self, xml: _article()
    )
    monkeypatch.setattr(fp.SpringerAPIClient, "get_metadata_by_doi", _forbidden)
    csv = tmp_path / "papers.csv"
    csv.write_text(
        "PMID,DOI\n1,https://doi.org/10.1111/a\n1,10.1111/a\n2,10.1016/b\n3,10.1038/c\n"
    )
    out = tmp_path / "staging"
    assert _run(monkeypatch, out, "--input", str(csv)) == 0
    rows = _rows(out)
    assert [r["strategy"] for r in rows] == [
        "wiley_api",
        "elsevier_api",
        "springer_api",
    ]
    for row in rows:
        pmid = row["pmid"]
        assert row["screen_action"] == "pass"
        assert row["sha256"] == hashlib.sha256(_article().encode()).hexdigest()
        assert (out / pmid / "FULL_CONTEXT.md").read_text() == _article()
        assert (out / f"{pmid}_FULL_CONTEXT.md").read_text() == _article()
        assert row["outcome"] in fp.FETCH_SUCCESS_OUTCOMES
    assert not (out / "auth_status.json").exists()


def test_skip_non_candidates_and_wrong_publisher(tmp_path, monkeypatch):
    monkeypatch.delenv("WILEY_API_KEY")
    csv = tmp_path / "papers.csv"
    csv.write_text(
        "pmid,doi\n1,\n2,10.1111/x\n3,10.1016/y\n4,10.9999/z\n5,10.1111/../x\n"
    )
    out = tmp_path / "out"
    assert _run(monkeypatch, out, "--input", str(csv), "--allow", "wiley") == 1
    assert [r["reason"] for r in _rows(out)] == [
        "missing_doi",
        "missing_api_key",
        "publisher_not_selected",
        "unsupported_publisher",
        "invalid_doi",
    ]
    assert not list(out.glob("*FULL_CONTEXT.md"))


def test_rate_limited_publisher_is_paused(tmp_path, monkeypatch):
    calls = []

    def send(self, request, **kwargs):
        calls.append(urlsplit(request.url).hostname)
        response = requests.Response()
        response.url = request.url
        response.request = request
        response.status_code = 429
        response._content = b"try later"
        return response

    monkeypatch.setattr(requests.adapters.HTTPAdapter, "send", send)
    assert (
        _run(
            monkeypatch,
            tmp_path,
            "--pmid-doi",
            "1=10.1111/x",
            "--pmid-doi",
            "2=10.1111/y",
            "--pmid-doi",
            "3=10.1016/z",
        )
        == 1
    )
    assert calls == ["api.wiley.com", "api.elsevier.com"]
    assert _rows(tmp_path)[0]["api_status"] == 429
    assert _rows(tmp_path)[1]["reason"] == "publisher_paused"


def test_api_redirect_cannot_leak_credentials_or_start_scraping(tmp_path, monkeypatch):
    calls = []

    def send(self, request, **kwargs):
        calls.append(urlsplit(request.url).hostname)
        assert calls == ["api.wiley.com"]
        response = requests.Response()
        response.url = request.url
        response.request = request
        response.status_code = 302
        response.headers["Location"] = "https://other.example/article"
        response._content = b""
        return response

    monkeypatch.setattr(requests.adapters.HTTPAdapter, "send", send)
    assert _run(monkeypatch, tmp_path, "--pmid-doi", "1=10.1111/a") == 1
    assert calls == ["api.wiley.com"]
    assert _rows(tmp_path)[0]["api_status"] == "redirect_outside_api"
    assert "dummy-token" not in (tmp_path / "summary.json").read_text()


def test_bad_body_or_missing_tables_do_not_become_full_context(tmp_path, monkeypatch):
    def fetch(self, *, doi):
        if doi.endswith("/a"):
            return "Only the abstract.", None
        if doi.endswith("/b"):
            return _article() + "\n\nSee Table 3 for the full counts.", None
        raise ValueError("URL contains dummy-token")

    monkeypatch.setattr(fp.ElsevierAPIClient, "fetch_fulltext", fetch)
    assert (
        _run(
            monkeypatch,
            tmp_path,
            "--pmid-doi",
            "1=10.1016/a",
            "--pmid-doi",
            "2=10.1016/b",
            "--pmid-doi",
            "3=10.1016/c",
        )
        == 1
    )
    rows = _rows(tmp_path)
    assert [r["outcome"] for r in rows] == ["api_rejected", "api_review", "api_failed"]
    assert rows[2]["reason"] == "ValueError"
    assert "dummy-token" not in (tmp_path / "summary.json").read_text()
    assert not list(tmp_path.glob("*FULL_CONTEXT.md"))
    assert (tmp_path / "review/2.md").is_file()


def test_input_conflicts_and_previous_outputs_are_preserved(tmp_path, monkeypatch):
    data = tmp_path / "papers.csv"
    data.write_text("pmid,doi\n1,10.1016/x\n1,10.1111/y\n")
    with pytest.raises(SystemExit):
        _run(monkeypatch, tmp_path / "new", "--input", str(data))
    with pytest.raises(SystemExit):
        _run(monkeypatch, tmp_path / "new", "--pmid-doi", "../1=10.1016/a")
    assert not (tmp_path / "new").exists()
    (tmp_path / "summary.json").write_text("preceding study")
    with pytest.raises(SystemExit):
        _run(monkeypatch, tmp_path, "--pmid-doi", "1=10.1016/a")
    assert (tmp_path / "summary.json").read_text() == "preceding study"


def test_elsevier_each_section_once_without_removing_equal_paragraphs_or_tables():
    xml = (
        "<article><body><section><para>" + "background " * 70 + "</para>"
        "<section><para>middle clause</para>"
        "<section><para>innermost clause</para></section></section>"
        "<section><para>middle clause</para></section></section></body>"
        "<table><row><entry>Variant</entry><entry>N</entry></row>"
        "<row><entry>p.Example</entry><entry>33</entry></row></table></article>"
    )
    client = fp._SinglePassElsevier()
    for _ in range(2):
        result = client.xml_to_markdown(xml)
        assert result.count("middle clause") == 2
        assert result.count("innermost clause") == 1
        assert result.count("| p.Example | 33 |") == 1
