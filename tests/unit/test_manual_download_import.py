import os

import fitz
import pytest

from harvesting.manual_downloads import (
    _check_main_identity,
    get_downloads_snapshot,
    identify_new_files,
    move_and_rename_files,
    validate_manual_article_text,
    validated_manual_doi,
)


def article(path, text="Human-readable text for this article", *, full_body=True):
    with fitz.open() as pdf:
        page = pdf.new_page()
        page.insert_text((40, 40), text)
        if full_body:
            page.insert_text(
                (40, 220),
                "Methods\nResults\n"
                + ("A cohort of participants completed the study as described.\n" * 35),
                fontsize=9,
            )
        pdf.save(path)
    return path


def test_snapshot_detects_completed_overwrite_and_excludes_unrelated_files(tmp_path):
    file = tmp_path / "publisher.pdf"
    file.write_bytes(b"old")
    before = get_downloads_snapshot(tmp_path)
    file.write_bytes(b"finished replacement")
    (tmp_path / ".hidden.pdf").touch()
    (tmp_path / "extra.pdf.crdownload").touch()
    (tmp_path / "shortcut.pdf").symlink_to(file)
    (tmp_path / "folder.pdf").mkdir()
    (tmp_path / "notes.html").touch()
    assert identify_new_files(before, get_downloads_snapshot(tmp_path)) == [file]


def test_explicit_role_orders_pdfs_and_keeps_supplement_only_runs_separate(tmp_path):
    incoming = tmp_path / "downloads"
    incoming.mkdir()
    target = tmp_path / "harvest"
    body = article(incoming / "publisher.pdf", "The Research Group's published article")
    supplement = article(incoming / "appendix.pdf", "Appendix")
    inputs = [supplement, body]
    imported = move_and_rename_files(
        inputs,
        "12345",
        target,
        main_pdf=body,
        expected_title="The Research Group’s Published Article",
    )
    assert [dest.name for _, dest in imported] == [
        "12345_Supplement_1.pdf",
        "12345_Main_Text.pdf",
    ]
    assert not any(path.exists() for path in inputs)
    second = article(incoming / "later.pdf", "More figures")
    result = move_and_rename_files([second], "12345", target, main_pdf=None)
    assert result[0][1].name == "12345_Supplement_2.pdf"


def test_bad_inputs_stay_put_and_fail_independently(tmp_path):
    target = tmp_path / "harvest"
    body = tmp_path / "paper.pdf"
    body.write_text("<html>sign in</html>")
    sheet = tmp_path / "spreadsheet.xlsx"
    sheet.write_bytes(b"PK fake")
    valid = tmp_path / "supplement.tsv"
    valid.write_text("item\tcount\nA\t4")
    assert (
        move_and_rename_files([valid, sheet, body], "12", target, main_pdf=body) == []
    )
    assert valid.exists() and not list(target.iterdir())
    assert move_and_rename_files([sheet, valid], "12", target, main_pdf=None) == [
        (valid, target / "12_Supp_Data.tsv")
    ]
    assert body.exists() and sheet.exists()
    assert sorted(p.name for p in target.iterdir()) == ["12_Supp_Data.tsv"]


def test_retry_reuses_raw_and_organized_sources_and_preserves_conflicting_body(
    tmp_path,
):
    target = tmp_path / "harvest"
    body = article(tmp_path / "source.pdf", "doi: 10.1234/case.501\nStudy")
    sheet = tmp_path / "table.csv"
    sheet.write_text("patient,group\n2,A\n")
    options = dict(
        main_pdf=body, expected_doi="https://doi.org/10.1234/Case.501", keep_source=True
    )
    imported = move_and_rename_files([body, sheet], "12", target, **options)
    stored_body, stored_sheet = [dest for _, dest in imported]
    original_body = stored_body.read_bytes()
    nested = target / "12_supplements"
    nested.mkdir()
    stored_sheet = stored_sheet.rename(nested / stored_sheet.name)
    assert move_and_rename_files([body, sheet], "12", target, **options) == [
        (body, stored_body),
        (sheet, stored_sheet),
    ]
    assert (
        body.exists() and sheet.exists() and not (target / stored_sheet.name).exists()
    )
    replacement = article(tmp_path / "other.pdf")
    assert move_and_rename_files([replacement], "12", target) == []
    assert replacement.exists() and stored_body.read_bytes() == original_body
    assert move_and_rename_files([body], "13", target) == []
    assert body.exists() and not (target / "13_Main_Text.pdf").exists()


def test_author_repository_cover_cannot_attest_to_the_attached_pdf():
    title = "SCN5A mutations and the role of genetic background"
    doi = "10.1161/circgenetics.109.853374"
    cover = f"HAL Id: hal-local\nTo cite this version:\n{title} ⟨{doi}⟩."
    article = f"{title}\nDOI: ⟨{doi}⟩.\nAbstract\nMethods and results."
    _check_main_identity([cover, article], title, doi)
    for other in (
        [],
        [f"References\n{title} {doi}"],
        ["A different article\n10.1001/different"],
    ):
        with pytest.raises(ValueError):
            _check_main_identity([cover, *other], title, doi)
    _check_main_identity(
        [
            "Document version\nLink to publication\n" + title,
            "Disclaimer/Complaints regulations\nDownload date: 2020",
            title
            + "\nSee editorial, DOI 10.1093/example2\nAbstract\nBody text\nDOI: "
            + doi,
        ],
        title,
        doi,
    )
    with pytest.raises(ValueError, match="differs"):
        _check_main_identity([title + "\nDOI: 10.1093/a-conflicting-id"], title, doi)


@pytest.mark.parametrize(
    "prefix", ["10.1002/1098-1004(200006)15:6", "10.1002/(SICI)100(1998)32"]
)
def test_wiley_article_identifier_must_match_past_issue_prefix(prefix):
    from urllib.parse import quote

    import pandas as pd
    from cli.fetch_manager import _article_doi

    wanted = prefix + "<582::AID-HUMU18>3.0.CO;2-P"
    other = prefix + "<583::AID-HUMU19>3.0.CO;2-Q"
    encoded = "https://doi.org/" + quote(wanted, safe="/")
    title = "An investigation of inherited cardiac conditions"
    assert _article_doi(pd.Series({"DOI": encoded}), None) == wanted
    assert validated_manual_doi(prefix) == ""
    _check_main_identity([f"Article\nDOI: ⟨{wanted}⟩."], "", encoded)
    for printed in (other, prefix, quote(other, safe="/")):
        with pytest.raises(ValueError):
            _check_main_identity([f"Different study\nDOI: {printed}"], title, wanted)
    # The title can identify a copy whose text layer clipped the DOI, but an
    # explicitly different complete identifier still signals a conflicting file.
    _check_main_identity([f"{title}\nDOI: {prefix}"], title, wanted)
    with pytest.raises(ValueError, match="differs"):
        _check_main_identity([f"{title}\nDOI: {other}"], title, wanted)


def test_pdf_layout_control_marks_the_end_of_a_printed_doi():
    title = "Assessment and validation of a phenotype-enhanced framework"
    doi = "10.1161/CIRCGEN.119.002510"
    cover = f"Document version\nLink to publication\n{title}\n{doi}"
    page = f"Circ Genom Precis Med. DOI: {doi}\x08\n2019\nBACKGROUND: Findings\n{title}"
    _check_main_identity([cover, page], title, doi)
    assert validated_manual_doi(doi + "\x08") == ""
    with pytest.raises(ValueError, match="differs"):
        _check_main_identity([cover, page.replace(doi, doi + "1")], title, doi)


def test_metadata_must_identify_article_prefix_not_reference_or_partial_doi(tmp_path):
    target = tmp_path / "harvest"
    path = article(
        tmp_path / "body.pdf",
        "Other title\nDOI: 10.1234/abc.1000\nReferences\nThe requested title",
    )
    assert not move_and_rename_files(
        [path],
        "12345",
        target,
        expected_title="The requested title",
        expected_doi="10.1234/abc.100",
    )
    assert path.is_file() and not list(target.iterdir())


@pytest.mark.parametrize("text", ["", "Please sign in to access this article."])
def test_unusable_pdf_never_occupies_main_slot_and_genuine_retry_works(tmp_path, text):
    target = tmp_path / "harvest"
    bad = article(tmp_path / "incomplete.pdf", text, full_body=False)
    valid = article(tmp_path / "delivered.pdf")
    assert not move_and_rename_files([bad], "12345", target)
    assert bad.is_file() and not list(target.iterdir())
    assert move_and_rename_files([valid], "12345", target) == [
        (valid, target / "12345_Main_Text.pdf")
    ]


def test_long_publisher_abstract_alone_is_not_a_manual_article():
    abstract = "# MAIN TEXT\n\n## Study title\n\n### Abstract\n\n" + (
        "MethodsEight patients were screened. ResultsCarriers were reassessed. " * 32
    )
    with pytest.raises(ValueError, match="only an Abstract section"):
        validate_manual_article_text(abstract)
    validate_manual_article_text(
        abstract + "\n\n### Case report\n\n" + "Patient evaluation. " * 120
    )


def test_legacy_supplement_number_gap_is_deduplicated(tmp_path):
    target = tmp_path / "harvest"
    nested = target / "345_supplements"
    nested.mkdir(parents=True)
    older = nested / "345_Supp_Data_3.csv"
    older.write_text("table,row")
    incoming = tmp_path / "re-delivered.csv"
    incoming.write_bytes(older.read_bytes())
    assert move_and_rename_files([incoming], "345", target, keep_source=True) == [
        (incoming, older)
    ]
    assert not (target / "345_Supp_Data.csv").exists()


def test_publication_failure_preserves_source_and_leaves_no_partial_files(
    tmp_path, monkeypatch
):
    target = tmp_path / "harvest"
    path = article(tmp_path / "body.pdf")

    def fail(*args):
        raise OSError("disk full")

    monkeypatch.setattr(os, "link", fail)
    assert move_and_rename_files([path], "12", target) == []
    assert path.exists() and not list(target.iterdir())


def test_invalid_pmid_or_role_never_mutates_target(tmp_path):
    source = article(tmp_path / "original.pdf")
    target = tmp_path / "harvest"
    with pytest.raises(ValueError, match="invalid PMID"):
        move_and_rename_files([source], "../bad", target)
    with pytest.raises(ValueError, match="selected PDF"):
        move_and_rename_files([source], "12", target, main_pdf=tmp_path / "absent.pdf")
    assert source.is_file() and not target.exists()
