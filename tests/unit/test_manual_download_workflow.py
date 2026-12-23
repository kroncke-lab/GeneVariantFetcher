"""Exercise the coordinator command and the existing interactive collector offline."""

import csv
import json
from pathlib import Path

import fitz
import pandas as pd
import pytest
from openpyxl import load_workbook
from typer.testing import CliRunner

from cli import app, fetch_manager
from scripts.refresh_run_db import load_source_override_csv


def _article(path: Path, title: str) -> None:
    with fitz.open() as pdf:
        for heading in (title, "Methods", "Results", "Discussion"):
            page = pdf.new_page()
            text = (
                "We measured observations at each visit and compared values over time. "
                "Independent readers reviewed the original records for each participant. "
            ) * 6
            assert (
                page.insert_textbox(fitz.Rect(40, 40, 550, 800), f"{heading}\n\n{text}")
                > 0
            )
        pdf.save(path)


def _coordinator(run, *flags):
    result = CliRunner().invoke(app, ["manual-downloads", str(run), *map(str, flags)])
    if result.exception and not isinstance(result.exception, SystemExit):
        raise result.exception
    return result


def test_coordinator_workbook_to_converted_source_and_refresh(tmp_path):
    run = tmp_path / "GENE" / "example_run"
    harvest = run / "pmc_fulltext"
    harvest.mkdir(parents=True)
    ids = ["12345670", "12345671"]
    title = "Longitudinal clinical outcomes in the study cohort"
    log = harvest / "paywalled_missing.csv"
    log.write_text(
        "PMID,Reason,URL,Classification\n"
        + "".join(f"{p},Paywall,,PAYWALLED\n" for p in ids)
    )
    abstracts = run / "abstract_json"
    abstracts.mkdir()
    (abstracts / f"{ids[0]}.json").write_text(
        json.dumps({"metadata": {"title": title}})
    )
    assert _coordinator(run, "--batch-size", 1).exit_code == 0
    qc = run / "source_qc"
    batch = qc / "manual_downloads/batch_001.xlsx"
    book = load_workbook(batch)
    sheet = book["Downloads"]
    assert sheet["E6"].value == f"{ids[0]}.pdf"
    sheet["F6"] = "Downloaded"
    sheet["G6"] = "Publisher PDF and table returned together"
    book.save(batch)
    book.close()
    original_workbook = batch.read_bytes()

    incoming = tmp_path / "returned"
    incoming.mkdir()
    pdf = incoming / f"{ids[0]}.pdf"
    pdf.write_bytes(b"<html>Sign in</html>")
    (incoming / f"{ids[0]}_S1.tsv").write_text("parameter\tvalue\nStudyMarker\t74\n")
    bad = _coordinator(run, "--incoming", incoming, "--batch-size", 1)
    assert bad.exit_code == 1, bad.output
    assert not (harvest / f"{ids[0]}_FULL_CONTEXT.md").exists()
    assert not (qc / "manual_source_override.csv").exists()
    assert pdf.is_file()
    pdf.unlink()
    _article(pdf, title)
    unrelated = incoming / "87654321.pdf"
    unrelated.write_bytes(b"unrelated")
    imported = _coordinator(run, "--incoming", incoming)
    assert imported.exit_code == 0, imported.output
    source = harvest / f"{ids[0]}_FULL_CONTEXT.md"
    assert "StudyMarker" in source.read_text()
    assert load_source_override_csv(qc / "manual_source_override.csv") == {
        ids[0]: source
    }
    assert pdf.is_file() and unrelated.read_bytes() == b"unrelated"
    assert not (harvest / "87654321_Main_Text.pdf").exists()
    assert batch.read_bytes() == original_workbook
    assert (batch.parent / "batch_002.xlsx").exists()
    with (qc / "manual_downloads.csv").open() as f:
        assert [r["PMID"] for r in csv.DictReader(f)] == ids[1:]
    timestamp = source.stat().st_mtime_ns
    assert _coordinator(run, "--incoming", incoming).exit_code == 0
    assert source.stat().st_mtime_ns == timestamp
    (incoming / f"{ids[0]}_S2.csv").write_text("parameter,value\nLaterMarker,17\n")
    assert _coordinator(run, "--incoming", incoming).exit_code == 0
    assert "LaterMarker" in source.read_text()
    assert load_source_override_csv(qc / "manual_source_override.csv") == {
        ids[0]: source
    }


def test_interactive_retry_and_association_preserve_unrelated_files(
    tmp_path, monkeypatch
):
    queue = tmp_path / "queue.csv"
    queue.write_text(
        "pmid,reason,notes\n12345670,missing,NA\n12345671,missing,second\n"
    )
    downloads = tmp_path / "Downloads"
    downloads.mkdir()
    target = tmp_path / "harvest"
    opened = []
    monkeypatch.setattr(
        fetch_manager.webbrowser, "open", lambda url: opened.append(url) or True
    )
    answers = iter(["", "", "2", "1", "q"])

    def answer(_):
        reply = next(answers)
        if reply == "" and opened and not list(downloads.iterdir()):
            # First Enter while the browser is still downloading.
            (downloads / "working.crdownload").touch()
        elif reply == "" and (downloads / "working.crdownload").exists():
            (downloads / "unrelated.csv").write_text("private file")
            _article(downloads / "paper.pdf", "Follow-up of the study participants")
        return reply

    monkeypatch.setattr("builtins.input", answer)
    assert (
        fetch_manager.run_fetch_manager(
            queue, downloads_dir=downloads, target_dir=target
        )
        == 0
    )
    assert opened == [
        f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" for pmid in ("12345670", "12345671")
    ]
    assert (downloads / "unrelated.csv").read_text() == "private file"
    assert (target / "12345670_Main_Text.pdf").is_file()
    rows = list(csv.DictReader(queue.read_text().splitlines()))
    assert [r["Status"] for r in rows] == ["done", ""]
    assert rows[0]["notes"] == "NA"


def test_collector_rejects_changed_queue_without_overwriting_edit(tmp_path):
    path = tmp_path / "queue.csv"
    path.write_text("PMID,Status\n12345,\n")
    a = fetch_manager._Queue(path, "pmid", "status")
    b = fetch_manager._Queue(path, "pmid", "status")
    a.checkpoint(0, "skipped")
    with pytest.raises(ValueError, match="changed during collection"):
        b.checkpoint(0, "done")
    assert "12345,skipped" in path.read_text()


def test_unsafe_urls_and_doi_prefix_use_valid_browser_destination():
    row = pd.Series(
        {"PMID": "12345", "doi": "DOI: 10.1234/article", "URL": "file:///local"}
    )
    assert fetch_manager.construct_url(row) == "https://doi.org/10.1234/article"
    row["doi"] = ""
    assert fetch_manager.construct_url(row) == "https://pubmed.ncbi.nlm.nih.gov/12345/"


def test_unconvertible_return_is_retryable_with_readable_attachment(tmp_path):
    harvest = tmp_path / "run" / "pmc_fulltext"
    harvest.mkdir(parents=True)
    (harvest / "paywalled_missing.csv").write_text("PMID,Reason\n12345678,missing\n")
    incoming = tmp_path / "returned"
    incoming.mkdir()
    _article(incoming / "12345678.pdf", "Study outcomes")
    archive = incoming / "12345678_S1.rar"
    archive.write_bytes(b"Rar!\x1a\x07")
    first = _coordinator(harvest.parent, "--incoming", incoming)
    assert first.exit_code == 1
    assert archive.exists() and not (harvest / "12345678_Main_Text.pdf").exists()
    archive.rename(tmp_path / archive.name)
    (incoming / "12345678_S1.csv").write_text("StudyMarker,Value\nA,3\n")
    assert _coordinator(harvest.parent, "--incoming", incoming).exit_code == 0
    assert "StudyMarker" in (harvest / "12345678_FULL_CONTEXT.md").read_text()


def test_process_only_does_not_require_browser_or_downloads_directory(
    tmp_path, monkeypatch
):
    queue = tmp_path / "papers.csv"
    queue.write_text("paper,status\n12345670, Downloaded \n")
    _article(tmp_path / "12345670_Main_Text.pdf", "Outcomes in participants")
    monkeypatch.setattr(
        fetch_manager.webbrowser,
        "open",
        lambda *args: pytest.fail("browser opened during offline processing"),
    )
    assert (
        fetch_manager.run_fetch_manager(
            queue,
            downloads_dir=tmp_path / "absent",
            target_dir=tmp_path,
            process_only=True,
            convert=True,
            pmid_column="paper",
        )
        == 0
    )
    assert (tmp_path / "12345670_FULL_CONTEXT.md").is_file()
    assert list(csv.DictReader(queue.read_text().splitlines()))[0]["status"] == "done"


def test_second_library_can_return_a_blocked_paper_while_first_helper_is_working(
    tmp_path,
):
    run = tmp_path / "run"
    harvest = run / "pmc_fulltext"
    harvest.mkdir(parents=True)
    (harvest / "paywalled_missing.csv").write_text(
        "PMID,Reason,Classification\n"
        "12345670,subscription required,INSTITUTIONAL_ACCESS\n"
        "12345671,subscription required,INSTITUTIONAL_ACCESS\n"
    )
    assert _coordinator(run).exit_code == 0
    directory = run / "source_qc/manual_downloads"
    first = directory / "batch_001.xlsx"
    book = load_workbook(first)
    sheet = book["Downloads"]
    sheet["F6"] = "Blocked"
    sheet["G6"] = "Journal outside our subscription"
    book.save(first)
    book.close()
    saved = first.read_bytes()
    second = directory / "batch_002.xlsx"
    assert _coordinator(run, "--retry-blocked").exit_code == 0
    retry = load_workbook(second, read_only=True)
    assert retry["Downloads"]["E6"].value == "12345670.pdf"
    assert retry["Downloads"].max_row == 6
    retry.close()
    incoming = tmp_path / "second_library"
    incoming.mkdir()
    _article(incoming / "12345670.pdf", "Study outcomes")
    assert _coordinator(run, "--incoming", incoming).exit_code == 0
    assert first.read_bytes() == saved
    assert "No" in _coordinator(run, "--retry-blocked").output
    assert load_source_override_csv(run / "source_qc/manual_source_override.csv") == {
        "12345670": harvest / "12345670_FULL_CONTEXT.md",
    }
