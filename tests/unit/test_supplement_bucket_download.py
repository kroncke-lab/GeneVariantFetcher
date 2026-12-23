"""Supplements come from NCBI's public bucket; a 403 ends a host's turn.

Offline: the bucket and every website are fakes that record what was asked.
"""

import csv
import hashlib
import io
import json
from types import SimpleNamespace
from urllib.parse import urlparse

import pytest
import requests

from harvesting import orchestrator
from harvesting.orchestrator import PMCHarvester

ROOT = "https://pmc-oa-opendata.s3.amazonaws.com/"
PDF = b"%PDF-1.7\nTable S1\n%%EOF"
CSV = b"variant,carriers\np.R1H,3\n"
JATS = """<article xmlns:xlink="http://www.w3.org/1999/xlink"><body>
<sec><title>Introduction</title><p>{body}</p></sec>
<sec><title>Methods</title><p>{body}</p></sec>
<sec><title>Results</title><p>{body}</p></sec>
<sec><title>Discussion</title><p>{body}</p></sec>
<supplementary-material><label>Table S1</label><media xlink:href="{one}"/>
</supplementary-material>
<supplementary-material><media xlink:href="{two}"/></supplementary-material>
</body></article>"""


def _md5(data):
    return hashlib.md5(data, usedforsecurity=False).hexdigest()


class Web:
    """Answers like a requests session or the requests module."""

    def __init__(self):
        self.pages, self.asked, self.headers = {}, [], {}

    def get(self, url, **kwargs):
        self.asked.append(url)
        status, body = self.pages.get(url, (403, b"<html>403 Forbidden</html>"))
        response = requests.Response()
        response.status_code, response.url = status, url
        response.raw = io.BytesIO(body)
        response.headers["Content-Length"] = str(len(body))
        return response

    def hosts(self):
        return [urlparse(url).hostname for url in self.asked]


@pytest.fixture
def web(monkeypatch):
    """One fake internet: anything not published answers 403."""
    fake = Web()
    monkeypatch.setattr(requests, "get", fake.get)
    monkeypatch.setattr(
        requests.Session, "get", lambda self, url, **kwargs: fake.get(url, **kwargs)
    )
    monkeypatch.setattr("time.sleep", lambda seconds: None)
    return fake


@pytest.fixture
def harvester(tmp_path, web):
    made = PMCHarvester(output_dir=str(tmp_path / "out"), gene_symbol="GENE")
    made.pmc_api = SimpleNamespace(
        get_doi_from_pmid=lambda pmid: None,
        pmid_to_pmcid=lambda pmid: "PMC123",
        get_fulltext_xml=lambda pmcid: JATS.format(
            body="Patients carried the variant p.Arg1His (c.2G>A). " * 60,
            one="tableS1.pdf",
            two="counts.csv",
        ),
    )

    def no_fallback(pmid, reason):
        raise AssertionError(f"the test article was rejected: {reason}")

    made._build_abstract_only_fallback = no_fallback
    return made


def _publish(web, *, files, versions=(1,), **meta):
    """Put one article in the fake bucket."""
    prefixes = "".join(
        f"<CommonPrefixes><Prefix>PMC123.{v}/</Prefix></CommonPrefixes>"
        for v in versions
    )
    web.pages[ROOT + "?list-type=2&prefix=PMC123.&delimiter=%2F"] = (
        200,
        f'<R xmlns="http://s3.amazonaws.com/doc/2006-03-01/"><IsTruncated>false'
        f"</IsTruncated>{prefixes}</R>".encode(),
    )
    key = f"PMC123.{versions[-1]}"
    record = {
        "pmcid": "PMC123",
        "pmid": 99,
        "version": versions[-1],
        "is_pmc_openaccess": True,
        "is_manuscript": False,
        "is_retracted": False,
        "xml_url": f"s3://pmc-oa-opendata/{key}/{key}.xml?md5={'0' * 32}",
        "media_urls": [
            f"s3://pmc-oa-opendata/{key}/{name}?md5={_md5(data)}"
            for name, data in files.items()
        ],
        **meta,
    }
    web.pages[f"{ROOT}{key}/{key}.json"] = (200, json.dumps(record).encode())
    web.pages[f"{ROOT}{key}/{key}.xml"] = (
        200,
        JATS.format(body="x", one="tableS1.pdf", two="counts.csv").encode(),
    )
    for name, data in files.items():
        web.pages[f"{ROOT}{key}/{name}"] = (200, data)


def _names(files):
    return sorted(f["name"] for f in files)


def test_bucket_is_first_and_enough(web, harvester):
    _publish(web, files={"tableS1.pdf": PDF, "counts.csv": CSV}, versions=(1, 2))

    markdown, count, results = harvester._process_supplements("99", "PMC123", "")

    assert count == 2
    assert "p.R1H,3" in markdown
    folder = harvester.output_dir / "99_supplements"
    assert (folder / "tableS1.pdf").read_bytes() == PDF
    assert (folder / "counts.csv").read_bytes() == CSV
    assert set(web.hosts()) == {"pmc-oa-opendata.s3.amazonaws.com"}
    assert all("/PMC123.1/" not in url for url in web.asked)
    assert [r.description for r in results] == ["Table S1", ""]


def test_article_figures_and_videos_are_not_supplements(web, harvester):
    _publish(
        web,
        files={
            "tableS1.pdf": PDF,
            "fig1.jpg": b"figure",
            "clip.mp4": b"video",
            "extra.xlsx": b"PK",
            "PMC123.1.pdf": PDF,
        },
    )
    listed = harvester.get_supplemental_files("PMC123", "99", "")
    # extra.xlsx is not in the markup, but a document is never an article figure.
    assert _names(listed) == ["extra.xlsx", "tableS1.pdf"]


def test_author_manuscript_is_reported_not_retried(web, harvester):
    _publish(web, files={}, is_pmc_openaccess=False, is_manuscript=True)

    ok, path, _ = harvester.download_pmid("99")

    assert ok
    assert not any("/bin/" in url or "europepmc" in url for url in web.asked)
    record = json.loads((harvester.output_dir / "99_artifacts.json").read_text())
    gap = record["supplement_availability"]
    assert gap["status"] == "supplement not available automatically"
    assert gap["reason_code"] == "author_manuscript"
    assert gap["missing_files"] == ["tableS1.pdf", "counts.csv"]
    status = json.loads((harvester.output_dir / "pmid_status/99.json").read_text())
    assert status["status"] == "extracted"
    assert status["supplement_status"] == "supplement not available automatically"
    with open(harvester.paywalled_log, newline="") as handle:
        last = list(csv.DictReader(handle))[-1]
    assert last["Reason"].startswith("supplement not available automatically")
    assert "tableS1.pdf; counts.csv" in last["Reason"]
    assert last["Classification"] == "SUPPLEMENT_ONLY"


def test_complete_paper_has_no_gap_record(web, harvester):
    _publish(web, files={"tableS1.pdf": PDF, "counts.csv": CSV})
    assert harvester.download_pmid("99")[0]
    record = json.loads((harvester.output_dir / "99_artifacts.json").read_text())
    assert record["supplement_availability"] is None
    assert record["summary"]["supplement_links_unfetched"] == 0
    assert all(link["downloaded"] for link in record["supplement_links"])


def _pmc_download(harvester, name, pmid="99"):
    return harvester.download_supplement(
        f"https://www.ncbi.nlm.nih.gov/pmc/articles/PMC123/bin/{name}",
        harvester.output_dir / name,
        pmid,
        name,
        "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC123/",
        f"https://www.ncbi.nlm.nih.gov/pmc/articles/PMC123/bin/{name}",
    )


def test_first_403_ends_a_hosts_turn_for_the_paper(web, harvester):
    assert not _pmc_download(harvester, "a.pdf")
    # One request to PMC (its old address is the same host), one to Europe PMC.
    assert web.hosts() == ["www.ncbi.nlm.nih.gov", "europepmc.org"]
    assert not _pmc_download(harvester, "b.pdf")
    assert len(web.asked) == 2
    assert harvester.scrape_pmc_html_supplements("PMC123", "99") == []
    assert len(web.asked) == 2
    # The next paper asks again, so a lifted block is noticed.
    assert not _pmc_download(harvester, "c.pdf", pmid="100")
    assert len(web.asked) == 4


def test_other_errors_are_still_retried(web, harvester):
    url = "https://journal.example/s1.pdf"
    web.pages[url] = (503, b"busy")
    assert not harvester.download_supplement(
        url, harvester.output_dir / "s1.pdf", "99", "s1.pdf"
    )
    assert web.asked == [url] * orchestrator.SUPPLEMENT_DOWNLOAD_ATTEMPTS


def test_refused_files_are_recorded_as_missing(web, harvester):
    """No bucket copy, every website refuses: the gap must be visible."""
    web.pages[ROOT + "?list-type=2&prefix=PMC123.&delimiter=%2F"] = (
        200,
        b'<R xmlns="http://s3.amazonaws.com/doc/2006-03-01/">'
        b"<IsTruncated>false</IsTruncated></R>",
    )
    harvester.get_supplemental_files = lambda pmcid, pmid, doi: [
        {
            "url": f"https://pmc.ncbi.nlm.nih.gov/articles/PMC123/bin/{name}",
            "name": name,
            "base_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC123/",
        }
        for name in ("tableS1.pdf", "counts.csv")
    ]
    assert harvester.download_pmid("99")[0]
    record = json.loads((harvester.output_dir / "99_artifacts.json").read_text())
    # A failed attempt used to mark its own link as downloaded.
    assert not any(link["downloaded"] for link in record["supplement_links"])
    assert record["summary"]["supplement_links_unfetched"] == 2
    gap = record["supplement_availability"]
    assert gap["reason_code"] == "host_refused"
    assert "pmc.ncbi.nlm.nih.gov" in gap["reason"]
    assert gap["downloaded_files"] == 0


def test_refusal_that_hides_the_supplement_list_is_recorded(web, harvester):
    """An abstract-only PMC record cannot say whether supplements exist."""
    web.pages[ROOT + "?list-type=2&prefix=PMC123.&delimiter=%2F"] = (
        200,
        b'<R xmlns="http://s3.amazonaws.com/doc/2006-03-01/">'
        b"<IsTruncated>false</IsTruncated></R>",
    )
    harvester.pmc_api.get_fulltext_xml = lambda pmcid: "<article/>"
    harvester._download_repository_pmid = lambda *a, **k: (True, "x.md", "x")
    harvester.download_pmid("99")
    record = json.loads((harvester.output_dir / "99_artifacts.json").read_text())
    gap = record["supplement_availability"]
    assert gap["reason_code"] == "host_refused" and gap["missing_files"] == []
    assert "unknown" in gap["reason"]
    # Figure page, page-text fallback and supplement scrape share one refusal.
    assert web.hosts().count("pmc.ncbi.nlm.nih.gov") <= 1


def test_corrupt_bucket_copy_is_refused(web, harvester):
    _publish(web, files={"tableS1.pdf": PDF})
    web.pages[ROOT + "PMC123.1/tableS1.pdf"] = (200, b"%PDF-1.7 truncated")
    _, count, results = harvester._process_supplements("99", "PMC123", "")
    assert count == 0 and results[0].error == "download_failed"
    assert not (harvester.output_dir / "99_supplements/tableS1.pdf").exists()


@pytest.mark.parametrize("wrong", [{"pmid": 98}, {"pmcid": "PMC9"}, {"version": 7}])
def test_another_articles_record_is_not_used(web, harvester, wrong):
    _publish(web, files={"tableS1.pdf": PDF}, **wrong)
    assert harvester._lookup_pmc_bucket("PMC123", "99") is None


def test_europepmc_refusal_is_not_repeated(web):
    from gene_literature.supplements import PMCSupplementFetcher

    PMCSupplementFetcher().fetch("99", pmcid="PMC123")
    assert web.hosts().count("www.ebi.ac.uk") == 1


def test_linked_recovery_skips_recorded_author_manuscripts(tmp_path):
    from scripts import fetch_linked_supplements as linked

    paper = tmp_path / "GENE" / "99"
    paper.mkdir(parents=True)
    record = {
        "pmid": "99",
        "pmcid": "PMC123",
        "supplement_links": [{"href": "tableS1.pdf"}],
        "supplement_availability": {
            "status": "supplement not available automatically",
            "reason_code": "author_manuscript",
            "reason": "PMC does not release them",
        },
    }
    (paper / "99_artifacts.json").write_text(json.dumps(record))
    (target,) = linked.discover_targets(tmp_path)
    row = linked.fetch_paper(None, target, linked.plan(target))
    assert row["route"] == linked.NOT_AUTOMATIC_ROUTE
    assert "not available automatically" in row["error"]
    # A refusing host may open again, so those papers stay in the queue.
    record["supplement_availability"]["reason_code"] = "host_refused"
    (paper / "99_artifacts.json").write_text(json.dumps(record))
    (target,) = linked.discover_targets(tmp_path)
    assert target.not_automatic == ""


def test_a_publisher_refusing_one_file_is_still_asked_for_the_next(web, harvester):
    base = "https://journal.example/"
    web.pages[base + "s2.csv"] = (200, CSV)
    out = harvester.output_dir
    assert not harvester.download_supplement(
        base + "s1.pdf", out / "s1.pdf", "99", "s1.pdf"
    )
    assert harvester.download_supplement(
        base + "s2.csv", out / "s2.csv", "99", "s2.csv"
    )
    assert web.asked == [base + "s1.pdf", base + "s2.csv"]


def test_author_manuscript_files_on_the_publishers_site_are_still_tried(tmp_path):
    from scripts import fetch_linked_supplements as linked

    asked = []

    class Harvester:
        converter = None

        def download_supplement(self, url, *args):
            asked.append(url)
            return False

    target = linked.PaperTarget(
        gene="GENE",
        pmid="99",
        paper_dir=tmp_path,
        pmcid="PMC123",
        links=[
            linked.SupplementLink(href="tableS1.pdf"),
            linked.SupplementLink(href="https://journal.example/s2.pdf"),
        ],
        not_automatic="supplement not available automatically",
    )
    linked.fetch_paper(Harvester(), target, linked.plan(target))
    assert asked == ["https://journal.example/s2.pdf"]


STALLS = [
    requests.exceptions.ReadTimeout("no answer"),
    requests.exceptions.ConnectionError("HTTPSConnectionPool: Read timed out."),
]
ARCHIVE = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC123/supplementaryFiles"


def _failing(web, monkeypatch, error):
    def get(self, url, **kwargs):
        web.asked.append(url)
        raise error

    monkeypatch.setattr(requests.Session, "get", get)


@pytest.mark.parametrize("error", STALLS)
def test_europepmc_timeouts_are_tried_once(web, harvester, monkeypatch, error):
    from gene_literature.supplements import PMCSupplementFetcher

    _failing(web, monkeypatch, error)
    assert PMCSupplementFetcher()._fetch_europepmc_supplements("PMC123") == []
    assert web.asked == [ARCHIVE]
    web.asked.clear()
    out = harvester.output_dir / "a.zip"
    assert not harvester.download_supplement(ARCHIVE, out, "99", "a.zip")
    assert web.asked == [ARCHIVE]


def test_other_europepmc_errors_and_publisher_timeouts_are_retried(
    web, harvester, monkeypatch
):
    from gene_literature.supplements import PMCSupplementFetcher

    _failing(web, monkeypatch, requests.exceptions.ConnectionError("reset"))
    PMCSupplementFetcher()._fetch_europepmc_supplements("PMC123")
    assert web.asked == [ARCHIVE] * 3
    web.asked.clear()
    _failing(web, monkeypatch, STALLS[0])
    url = "https://journal.example/s1.pdf"
    harvester.download_supplement(url, harvester.output_dir / "s1.pdf", "99", "s1.pdf")
    assert web.asked == [url] * orchestrator.SUPPLEMENT_DOWNLOAD_ATTEMPTS
