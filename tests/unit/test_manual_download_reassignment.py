"""A coordinator can give blocked papers to a helper with different library access."""

from concurrent.futures import ThreadPoolExecutor

from openpyxl import load_workbook

from cli.manual_downloads import _outcomes, prepare_manual_downloads


def _return_workbook(path, statuses):
    book = load_workbook(path)
    sheet = book["Downloads"]
    for row in sheet.iter_rows(min_row=6):
        pmid = row[0].value
        if pmid in statuses:
            row[5].value = statuses[pmid]
            row[6].value = "Checked through my own library"
    book.save(path)
    book.close()


def test_alternate_helper_gets_only_blocked_papers_without_clobbering_first_batch(
    tmp_path,
):
    pmids = ["101", "102", "103", "104", "105"]

    def prepare(retry=False):
        return prepare_manual_downloads(
            tmp_path, abstract_only_pmids=pmids, batch_size=4, retry_blocked=retry
        )

    primary = prepare().workbook
    assert prepare(True).workbook is None
    _return_workbook(primary, {"101": "Blocked", "102": "Downloaded", "104": "Blocked"})
    original = primary.read_bytes()
    # An independently recovered paper must never be offered again.
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    (harvest / "104_FULL_CONTEXT.md").write_text(
        "Methods\nResults\n"
        + "The study followed the clinical cohort after diagnosis. " * 45
    )

    with ThreadPoolExecutor(max_workers=3) as pool:
        handoffs = list(pool.map(lambda _: prepare(True), range(3)))
    retry = handoffs[0].workbook
    assert {handoff.workbook for handoff in handoffs} == {retry}
    assert retry.name == "batch_002.xlsx" and _outcomes(retry) == {"101": "untried"}
    assert "Awaiting import of 102.pdf" in handoffs[0].message
    assert prepare().workbook == primary and prepare(True).workbook == retry
    assert primary.read_bytes() == original

    _return_workbook(retry, {"101": "Downloaded"})
    alternate_return = retry.read_bytes()
    second_pass = prepare(True)
    assert second_pass.workbook is None
    assert "101.pdf" in second_pass.message and "102.pdf" in second_pass.message
    assert primary.read_bytes() == original and retry.read_bytes() == alternate_return


def test_reassignment_prefers_papers_blocked_only_once(tmp_path):
    pmids = ["201", "202", "203"]
    original = prepare_manual_downloads(tmp_path, abstract_only_pmids=pmids).workbook
    _return_workbook(original, {p: "Blocked" for p in pmids})

    def retry_one():
        return prepare_manual_downloads(
            tmp_path, abstract_only_pmids=pmids, batch_size=1, retry_blocked=True
        ).workbook

    for pmid in pmids:
        alternate = retry_one()
        assert _outcomes(alternate) == {pmid: "untried"}
        _return_workbook(alternate, {pmid: "Blocked"})
    assert (
        prepare_manual_downloads(tmp_path, abstract_only_pmids=pmids).workbook is None
    )
    assert _outcomes(retry_one()) == {"201": "untried"}


def test_coordinator_cli_reissues_blocked_paper(tmp_path):
    from typer.testing import CliRunner
    from cli import app

    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    (harvest / "paywalled_missing.csv").write_text(
        "PMID,Reason,Classification\n301,Subscription required,INSTITUTIONAL_ACCESS\n"
    )
    args = ["manual-downloads", str(tmp_path)]
    runner = CliRunner()
    assert runner.invoke(app, args).exit_code == 0
    batches = tmp_path / "source_qc" / "manual_downloads"
    _return_workbook(batches / "batch_001.xlsx", {"301": "Blocked"})
    result = runner.invoke(app, [*args, "--retry-blocked", "--access", "library"])
    assert result.exit_code == 0 and "batch_002.xlsx" in result.output
    assert _outcomes(batches / "batch_002.xlsx") == {"301": "untried"}


def _failures(run, groups):
    import csv

    harvest = run / "pmc_fulltext"
    harvest.mkdir()
    with (harvest / "paywalled_missing.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("PMID", "Reason", "Classification"))
        for pmids, reason, category in groups:
            writer.writerows((p, reason, category) for p in pmids)


def test_library_batch_starts_before_any_browser_or_library_attempt(tmp_path):
    bots = [str(n) for n in range(400, 410)]
    library = ["450", "451"]
    _failures(
        tmp_path,
        [
            (bots, "CAPTCHA", "CAPTCHA_BLOCKED"),
            (["420"], "HTTP 403", ""),
            (library, "Subscriber sign-in required", "INSTITUTIONAL_ACCESS"),
            (["499"], "Couldn't find an article", ""),
        ],
    )
    mixed = prepare_manual_downloads(tmp_path, batch_size=4)
    assert list(_outcomes(mixed.workbook)) == bots[:4]
    original = mixed.workbook.read_bytes()

    dedicated = prepare_manual_downloads(tmp_path, access="library")
    assert list(_outcomes(dedicated.workbook)) == library
    assert (
        prepare_manual_downloads(tmp_path, access="library").workbook
        == dedicated.workbook
    )
    # Workflow defaults still resume the first helper's original batch.
    assert prepare_manual_downloads(tmp_path).workbook == mixed.workbook
    browser = prepare_manual_downloads(tmp_path, access="browser")
    assert set(_outcomes(browser.workbook)) == set(bots[4:] + ["420"])
    assert (
        all(p in browser.message for p in bots[:4])
        and mixed.workbook.name in browser.message
    )
    assert mixed.workbook.read_bytes() == original


def test_mixed_assignment_reported_while_library_returns_are_retried(tmp_path):
    _failures(
        tmp_path,
        [
            (["501"], "CAPTCHA", "CAPTCHA_BLOCKED"),
            (["510", "511"], "subscription required", ""),
        ],
    )
    mixed = prepare_manual_downloads(tmp_path, batch_size=2)
    assert set(_outcomes(mixed.workbook)) == {"501", "510"}
    specialist = prepare_manual_downloads(tmp_path, access="library")
    assert _outcomes(specialist.workbook) == {"511": "untried"}
    assert "510" in specialist.message and mixed.workbook.name in specialist.message
    _return_workbook(specialist.workbook, {"511": "Blocked"})

    # The remaining open library request is already part of another helper's workbook.
    remaining = prepare_manual_downloads(tmp_path, access="library")
    assert remaining.workbook is None
    assert "510" in remaining.message and mixed.workbook.name in remaining.message
    retry = prepare_manual_downloads(tmp_path, access="library", retry_blocked=True)
    assert _outcomes(retry.workbook) == {"511": "untried"}
    assert (
        prepare_manual_downloads(
            tmp_path, access="library", retry_blocked=True
        ).workbook
        == retry.workbook
    )
