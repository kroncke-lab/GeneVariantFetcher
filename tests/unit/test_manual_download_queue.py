import csv
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
from openpyxl import load_workbook

from cli.manual_downloads import _outcomes, prepare_manual_downloads, safe_article_url


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def test_handoff_uses_artifacts_rank_and_post_recovery_state(tmp_path):
    qc, harvest = tmp_path / "source_qc", tmp_path / "pmc_fulltext"
    write_csv(
        harvest / "paywalled_missing.csv",
        [
            {
                "PMID": "12",
                "Reason": "manual access",
                "URL": "N/A",
                "Classification": "PAYWALLED",
            },
            {
                "PMID": "12",
                "Reason": "current block",
                "URL": "N/A",
                "Classification": "PAYWALLED",
            },
            {
                "PMID": "13",
                "Reason": "missing supplement",
                "URL": "https://example.org/sup.csv",
                "Classification": "SUPPLEMENT_ONLY",
            },
            {"PMID": "14", "Reason": "once missing", "URL": "", "Classification": ""},
            {
                "PMID": "16",
                "Reason": "missing completely",
                "URL": "file:///s",
                "Classification": "",
            },
        ],
    )
    # 14's first attempt was blocked, but source recovery subsequently succeeded.
    recovered = qc / "fetch" / "14_FULL_CONTEXT.md"
    recovered.parent.mkdir(parents=True)
    recovered.write_text("# Methods\n" + " Article body with results." * 120)
    write_csv(
        qc / "fetched_source_override.csv",
        [
            {
                "pmid": "14",
                "fetch_outcome": "success",
                "available_context_path": str(recovered),
            }
        ],
    )
    write_csv(
        qc / "source_acquisition_worklist.csv",
        [
            {
                "pmid": "15",
                "source_status": "abstract_only",
                "route": "fetch",
                "doi": "10.1000/abc",
            },
            {
                "pmid": "17",
                "source_status": "abstract_only",
                "route": "paper_scope_excluded",
                "doi": "",
            },
            {
                "pmid": "13",
                "source_status": "recovered_pmc",
                "route": "inspect",
                "doi": "",
            },
        ],
    )
    (harvest / "12_artifacts.json").write_text(
        json.dumps({"pmcid": "PMC1234", "doi": "10.1234/a"})
    )
    abstracts = tmp_path / "abstract_json"
    abstracts.mkdir()
    (abstracts / "15.json").write_text(
        json.dumps({"metadata": {"title": "=Article Formula"}})
    )
    handoff = prepare_manual_downloads(tmp_path)
    rows = read_csv(handoff.queue_csv)
    assert [r["PMID"] for r in rows] == ["12", "15", "16"]
    assert rows[1]["URL"] == "https://doi.org/10.1000/abc"
    assert rows[0]["URL"] == "https://pmc.ncbi.nlm.nih.gov/articles/PMC1234/"
    assert rows[0]["Access_Route"] == "Library access"
    assert rows[2]["URL"] == "https://pubmed.ncbi.nlm.nih.gov/16/"
    book = load_workbook(handoff.workbook)
    try:
        sheet = book["Downloads"]
        assert (
            sheet["B7"].value.startswith("=Article Formula\n")
            and sheet["B7"].data_type == "s"
        )
        assert (
            rows[0]["Reason"] in sheet["B6"].value
            and rows[0]["Next_Step"] in sheet["B6"].value
        )
        assert sheet["I6"].value == rows[0]["DOI"]
        assert sheet["C6"].hyperlink.target == rows[0]["URL"]
        assert sheet["D6"].hyperlink.target == rows[0]["PubMed_URL"]
        assert sheet["E6"].value == rows[0]["Save_As"] == "12.pdf"
    finally:
        book.close()


def test_workbooks_resume_preserve_status_and_record_pending_files(tmp_path):
    pmids = [str(p) for p in range(101, 110)]
    first = prepare_manual_downloads(tmp_path, abstract_only_pmids=pmids)
    assert first.total == 9 and first.workbook.name == "batch_001.xlsx"
    assert list(_outcomes(first.workbook)) == pmids[:7]
    original = first.workbook.read_bytes()
    again = prepare_manual_downloads(tmp_path, abstract_only_pmids=pmids)
    assert again.workbook == first.workbook and again.workbook.read_bytes() == original
    book = load_workbook(first.workbook)
    for i in range(6, 13):
        book.active[f"F{i}"] = "Downloaded" if i == 6 else "Blocked"
    book.active["G7"] = "Library has no copy"
    book.save(first.workbook)
    book.close()
    records = read_csv(first.queue_csv)
    for row in records:
        row["Manual notes"] = "Coordinator's notes"
    records[-1]["Status"] = "skipped"
    write_csv(first.queue_csv, records)
    second = prepare_manual_downloads(tmp_path, abstract_only_pmids=pmids)
    assert second.workbook.name == "batch_002.xlsx" and list(
        _outcomes(second.workbook)
    ) == ["108"]
    assert (
        "Awaiting import of 101.pdf" in second.message
        and "6 marked Blocked" in second.message
    )
    assert read_csv(first.queue_csv)[-1]["Status"] == "skipped"
    assert read_csv(first.queue_csv)[0]["Manual notes"] == "Coordinator's notes"
    assert (
        read_csv(first.queue_csv)[0]["Status"] == ""
    )  # Reported Downloaded, not imported.
    returned = first.workbook.read_bytes()
    done = prepare_manual_downloads(tmp_path, abstract_only_pmids=[])
    assert read_csv(done.queue_csv) == [] and done.workbook is None
    assert first.workbook.read_bytes() == returned


def test_concurrent_batch_and_damaged_return_never_reassign(tmp_path):
    pmids = ["21", "22", "23"]

    def run(_):
        return prepare_manual_downloads(
            tmp_path, batch_size=1, abstract_only_pmids=pmids
        )

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(run, range(4)))
    paths = {r.workbook for r in results}
    assert len(paths) == 1
    path = paths.pop()
    assert list(_outcomes(path)) == ["21"]
    path.write_bytes(b"bad ZIP")
    with pytest.raises(ValueError, match="returned workbook"):
        run(None)
    assert len(list(path.parent.glob("batch_*.xlsx"))) == 1
    assert path.read_bytes() == b"bad ZIP"


@pytest.mark.parametrize(
    "url",
    [
        "javascript:void(0)",
        "N/A",
        "https://user:pass@example.com/x",
        "https://example.com/\nq",
        "https://[",
        "http://",
    ],
)
def test_saved_links_only_allow_web_article_urls(url):
    assert not safe_article_url(url)


def test_main_queue_retains_supplement_shell_and_accepts_article(tmp_path):
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    body = harvest / "132_FULL_CONTEXT.md"
    folded = (
        "\n<!-- GVF_FOLDED_SUPPLEMENTS_BEGIN -->\n# SUPPLEMENTAL FILE 1: data\n"
        + 70 * "| Results | Table | p.Arg12Gln |\n"
    )
    body.write_text(
        "# MAIN TEXT\n\n[No usable article body recovered; supplement-only recovery.]"
        + folded
    )
    result = prepare_manual_downloads(tmp_path)
    assert [r["PMID"] for r in read_csv(result.queue_csv)] == ["132"]
    body.write_text(
        "# Abstract\nSummary\n# References\n" + 170 * "Reference to article. " + folded
    )
    assert prepare_manual_downloads(tmp_path).workbook == result.workbook
    body.write_text(
        "# Methods\n" + 150 * "We report results for this cohort. " + folded
    )
    cleared = prepare_manual_downloads(tmp_path)
    assert not cleared.total and not cleared.workbook


def test_raw_file_checkpoint_survives_until_conversion_finishes(tmp_path):
    first = prepare_manual_downloads(tmp_path, abstract_only_pmids=["701"])
    rows = read_csv(first.queue_csv)
    rows[0]["Status"] = "downloaded"
    write_csv(first.queue_csv, rows)
    # The body may already exist when the collector is interrupted before recording its override.
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    (harvest / "701_FULL_CONTEXT.md").write_text(
        "# Methods\nResults.\n" + "Cohort results. " * 200
    )
    retry = prepare_manual_downloads(tmp_path)
    assert retry.total == 1 and retry.workbook is None
    assert "--process-only --convert" in retry.message
    assert read_csv(retry.queue_csv)[0]["Status"] == "downloaded"


def test_unreadable_changed_worksheet_is_actionable_and_kept(tmp_path):
    issued = prepare_manual_downloads(tmp_path, abstract_only_pmids=["21"])
    book = load_workbook(issued.workbook)
    book.active.title = "Other"
    book.save(issued.workbook)
    book.close()
    with pytest.raises(ValueError, match="Check the returned workbook"):
        prepare_manual_downloads(tmp_path, abstract_only_pmids=["21"])
    assert list(issued.workbook.parent.glob("*.xlsx")) == [issued.workbook]


def test_missing_article_doi_comes_from_saved_pubmed_citation(tmp_path):
    abstracts = tmp_path / "abstract_json"
    abstracts.mkdir()
    (abstracts / "23.json").write_text(
        json.dumps(
            {
                "abstract": "1. Test journal 2024. doi: 10.1234/cite.\n\nA cited paper has doi: 10.1111/ref."
            }
        )
    )
    (abstracts / "24.json").write_text(
        json.dumps(
            {"abstract": "1. Journal 1994.\n\nA cited paper has doi: 10.1111/ref."}
        )
    )
    queue = prepare_manual_downloads(
        tmp_path, abstract_only_pmids=["23", "24"]
    ).queue_csv
    assert [r["DOI"] for r in read_csv(queue)] == ["10.1234/cite", ""]


def test_recorded_recovery_does_not_requeue_or_hide_different_paper(tmp_path):
    extracted = tmp_path / "extractions"
    extracted.mkdir()
    recovered = tmp_path / "rerun" / "old_fetch" / "21" / "FULL_CONTEXT.md"
    recovered.parent.mkdir(parents=True)
    recovered.write_text(
        "# Methods\n# Results\n"
        + "This cohort was followed by an independent investigator. " * 60
    )
    for pmid in ("21", "22"):
        (extracted / f"GENE_PMID_{pmid}.json").write_text(
            json.dumps(
                {
                    "paper_metadata": {"pmid": pmid},
                    "extraction_metadata": {
                        "source_file": str(recovered.relative_to(tmp_path)),
                        "source_type": "fulltext",
                    },
                }
            )
        )
    # The same usable path is recorded for both PMIDs. Its directory binds it to 21.
    result = prepare_manual_downloads(tmp_path, abstract_only_pmids=["21", "22"])
    assert [r["PMID"] for r in read_csv(result.queue_csv)] == ["22"]


def test_legacy_sici_doi_and_artifacts_title(tmp_path):
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    (harvest / "22_artifacts.json").write_text(
        json.dumps({"title": "Recovered title", "doi": "10.1002/(SICI)100(1998)32"})
    )
    abstracts = tmp_path / "abstract_json"
    abstracts.mkdir()
    doi = "10.1002/(SICI)100(1998)32<22::AID-X>3.0.CO;2-A"
    (abstracts / "22.json").write_text(
        json.dumps({"abstract": f"1. Journal 1998. doi: {doi}.\n\nbody"})
    )
    row = read_csv(
        prepare_manual_downloads(tmp_path, abstract_only_pmids=["22"]).queue_csv
    )[0]
    assert (
        row["DOI"] == doi
        and "%3C" in row["URL"]
        and "%3E" in row["URL"]
        and row["Title"] == "Recovered title"
    )


def test_queue_prioritizes_observed_blocks_avoids_unattempted_and_session_links(
    tmp_path,
):
    qc, harvest = tmp_path / "source_qc", tmp_path / "pmc_fulltext"
    fetch = qc / "fetch"
    fetch.mkdir(parents=True)
    # Input order is the run's economic/clinical priority. Keep it within routes.
    ids = ["42", "44", "43", "46", "47", "49", "50", "51", "52", "53"]
    write_csv(
        qc / "source_acquisition_worklist.csv",
        [{"pmid": p, "action": "fetch", "source_status": "not_attempted"} for p in ids],
    )
    records = [
        {"pmid": "42", "outcome": "error", "reason": "get full access to this article"},
        {
            "pmid": "44",
            "outcome": "empty",
            "reason": "cloudflare challenge unresolved; https://campus.test/s?cookie=private",
            "final_url": "https://campus.test/s?private",
        },
        {
            "pmid": "43",
            "outcome": "error",
            "reason": "HTTP 403 https://campus.test/?session=private",
        },
        {"pmid": "46", "outcome": "skipped", "reason": "no matching strategy"},
        {"pmid": "47", "outcome": "empty", "reason": "0 characters; paywall=0"},
        {
            "pmid": "49",
            "outcome": "success_via_repository_body_only",
            "canonical_path": str(fetch / "49_FULL_CONTEXT.md"),
        },
    ]
    (fetch / "summary.json").write_text(json.dumps(records))
    write_csv(
        fetch / "browser_html_log.csv",
        [
            {"pmid": "49", "outcome": "failed", "reason": "captcha challenge"},
            {
                "pmid": "50",
                "outcome": "failed",
                "reason": "cloudflare challenge unresolved",
            },
            {"pmid": "51", "outcome": "skipped", "reason": "max_per_run cap reached"},
        ],
    )
    (fetch / "49_FULL_CONTEXT.md").write_text(
        "# Methods\n# Results\n"
        + 120 * "The study enrolled and followed participants. "
    )
    write_csv(
        harvest / "paywalled_missing.csv",
        [
            {
                "PMID": "52",
                "Reason": "https://library.test/a?secret=private",
                "URL": "https://doi.org/10.1000/example?session=private",
                "Classification": "INSTITUTIONAL_ACCESS",
            }
        ],
    )
    # Discovery / abstract selection alone must not cause a manual assignment.
    extracted = tmp_path / "extractions"
    extracted.mkdir()
    (extracted / "GENE_PMID_53.json").write_text(
        json.dumps(
            {
                "paper_metadata": {"pmid": "53"},
                "extraction_metadata": {"abstract_only": True},
            }
        )
    )
    result = prepare_manual_downloads(tmp_path)
    items = read_csv(result.queue_csv)
    assert [r["PMID"] for r in items] == ["44", "43", "50", "42", "52", "47"]
    assert [r["Access_Route"] for r in items] == [
        "Browser verification",
        "Request denied",
        "Browser verification",
        "Library access",
        "Library access",
        "Article lookup",
    ]
    assert (
        items[0]["Reason"].startswith("Source recovery")
        and "unspecified" in items[1]["Reason"]
    )
    assert items[4]["URL"] == "https://doi.org/10.1000/example"
    assert "private" not in result.queue_csv.read_text()
    book = load_workbook(result.workbook)
    try:
        sheet = book["Downloads"]
        for i, item in enumerate(items, 6):
            assert (
                item["Reason"] in sheet[f"B{i}"].value
                and item["Next_Step"] in sheet[f"B{i}"].value
            )
            assert sheet[f"C{i}"].hyperlink.target == item["URL"]
    finally:
        book.close()


def test_legacy_final_audit_with_lost_harvest_logs(tmp_path):
    write_csv(
        tmp_path / "source_qc" / "not_acquired.csv",
        [
            {"pmid": "201", "reason": "Log in, subscribe or purchase full access"},
            {"pmid": "202", "reason": "CAPTCHA verification"},
        ],
    )
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    (harvest / "202_FULL_CONTEXT.md").write_text(
        "# Methods\n# Results\n"
        + "The full article describes the enrolled cohort. " * 130
    )
    rows = read_csv(prepare_manual_downloads(tmp_path).queue_csv)
    assert [(r["PMID"], r["Access_Route"]) for r in rows] == [("201", "Library access")]
