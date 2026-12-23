"""Regression checks for packet eligibility at acquisition, reuse and job admission."""

import zipfile

import pytest

from harvesting.orchestrator import full_context_needs_retry
from harvesting.wiley_api import WileyAPIClient
from pipeline.source_quality import is_usable_fulltext_source
from pipeline.whole_paper_jobs import body_screen, is_non_article_packet
from scripts.fetch_linked_supplements import _files_on_disk


@pytest.mark.parametrize(
    "text,reason",
    [
        (
            "# MAIN TEXT\n## Target\nGtoPdb is requesting financial support\n"
            + "GtoImmuPdb View OFF\n"
            + "KCNQ1 A341V\n" * 1200,
            "database_navigation",
        ),
        (
            "# MAIN TEXT\n## References\nMouse Location\nGenes & Markers Query\n"
            + "JBrowse Genome Browser\n"
            + "Genes and gene home pages\n" * 500,
            "database_navigation",
        ),
        (
            "# MAIN TEXT\n## Abstract\n"
            + ("clinical study " * 1400)
            + "\n## References\ncitation\n",
            "abstract_reference_shell",
        ),
        (
            "# MAIN TEXT\nSkip to Main Content\nLogin to your account\n"
            + "Journal menu\n" * 1200,
            "publisher_login",
        ),
    ],
)
def test_quality_gates_agree_and_preserve_folded_evidence(tmp_path, text, reason):
    path = tmp_path / "123_FULL_CONTEXT.md"
    path.write_text(text)
    assert body_screen(text) == reason
    assert is_non_article_packet(reason, text, len(text))
    assert full_context_needs_retry(path, tmp_path)
    assert not is_usable_fulltext_source(path)
    rich = (
        text
        + "\n# SUPPLEMENTAL FILE 1: Table 1\n"
        + ("| KCNQ1 | R123W | case | 1 |\n" * 60)
    )
    path.write_text(rich)
    assert not is_non_article_packet(body_screen(rich), rich, len(rich))
    assert is_usable_fulltext_source(path)
    assert not full_context_needs_retry(path, tmp_path)


def test_login_widget_on_real_article():
    text = (
        "Skip to Main Content\nLogin to your account\n## Methods\n"
        + "Patients studied. " * 220
        + "\n## Results\n"
        + "Evidence. " * 200
    )
    assert body_screen(text) == "structured_body"


def test_old_error_zip_does_not_hide_missing_supplement(tmp_path):
    folder = tmp_path / "123_supplements"
    folder.mkdir()
    bad = folder / "PMC123_supplements.zip"
    bad.write_bytes(b"<?xml version='1.0'?><errorBean/>")
    (folder / "empty.xls").touch()
    with zipfile.ZipFile(folder / "empty.zip", "w"):
        pass
    with zipfile.ZipFile(folder / "real.zip", "w") as archive:
        archive.writestr("cases.tsv", "KCNQ1\t2\n")
    assert _files_on_disk(tmp_path, "123") == {"real.zip"}
    assert bad.read_bytes().endswith(b"<errorBean/>")


def test_blackwell_prefix():
    assert WileyAPIClient.is_wiley_doi("10.1046/j.123.456")
    assert not WileyAPIClient.is_wiley_doi("10.10461/ab")
