"""A download stub in a supplement folder is not a supplement.

KCNQ1 17470695 and SCN5A 27566755 each hold one file in their supplement
folder: ``<PMCID>_supplements.zip``, 164 bytes, which is Europe PMC's XML
``errorBean`` ("Article with id ... is not open access one") saved under the
archive's name. The corpus index counted it, so the reader job list recorded
``n_supplement_files: 1`` for two papers with no supplement at all. Across the
four cardiac genes 200 such files sat in 177 papers on 2026-12-20: 121 service
errors and 79 proxy login pages saved as ``.pdf``, ``.docx`` and the like.

No corpus, network or model dependencies.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

from harvesting.supplement_integrity import (
    CORRUPT_ARCHIVE,
    EMPTY_ARCHIVE,
    MARKUP_NOT_DOCUMENT,
    NOT_AN_ARCHIVE,
    SERVICE_ERROR_RESPONSE,
    ZERO_BYTES,
    audit_supplement_dir,
    classify_supplement_file,
    count_usable_supplements,
)
from pipeline.whole_paper_jobs import PACKET_SUFFIX, build_jobs
from scripts.build_source_corpus import candidate
from scripts.fetch_linked_supplements import _files_on_disk

REPO = Path(__file__).resolve().parents[2]
BUILDER = REPO / "scripts" / "build_source_corpus.py"

ERROR_BEAN = (
    b'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><errorBean>'
    b"<errCode>0</errCode><errMsg>Article with id PMC3332528 is not open "
    b"access one</errMsg></errorBean>"
)
LOGIN_PAGE = (
    b"<!DOCTYPE html> <html lang='en'> <head><title>Shibboleth Authentication "
    b"Request</title></head><body onload='EZproxyCheckBack()'></body></html>"
)
ARTICLE = (
    "# Cardiac genetics study\n\n## Methods\n"
    + "Genomic sequencing was performed in index patients. " * 80
    + "\n\n## Results\n"
    + "We identified the KCNH2 p.Arg582Cys variant in three affected carriers. " * 80
    + "\n\n## Discussion\n"
    + "These clinical findings expand the penetrance spectrum of KCNH2. " * 40
    + "\n"
)


def _real_zip(path: Path) -> Path:
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("cases.tsv", "KCNQ1\t2\n")
    return path


def test_error_bean_is_164_bytes_like_the_corpus_stubs():
    assert len(ERROR_BEAN) == 164


@pytest.mark.parametrize(
    ("name", "content", "reason"),
    [
        ("PMC3332528_supplements.zip", ERROR_BEAN, SERVICE_ERROR_RESPONSE),
        ("NIHMS1-supplement.pdf", ERROR_BEAN, SERVICE_ERROR_RESPONSE),
        ("325.pdf", LOGIN_PAGE, MARKUP_NOT_DOCUMENT),
        ("mmc2.docx", LOGIN_PAGE, MARKUP_NOT_DOCUMENT),
        ("data.tar.gz", LOGIN_PAGE, MARKUP_NOT_DOCUMENT),
        ("tables.zip", b"this is not an archive at all", NOT_AN_ARCHIVE),
        ("tables.xlsx", b"plain text saved as a workbook", NOT_AN_ARCHIVE),
        ("bundle.tgz", b"plain text saved as a tarball", NOT_AN_ARCHIVE),
        ("truncated.zip", b"PK\x03\x04" + b"\0" * 40, CORRUPT_ARCHIVE),
        ("empty.xls", b"", ZERO_BYTES),
    ],
)
def test_stub_is_named_for_what_its_bytes_say(tmp_path, name, content, reason):
    path = tmp_path / name
    path.write_bytes(content)
    assert classify_supplement_file(path)[0] == reason


def test_error_message_travels_with_the_reason(tmp_path):
    path = tmp_path / "PMC3332528_supplements.zip"
    path.write_bytes(ERROR_BEAN)
    assert classify_supplement_file(path) == (
        SERVICE_ERROR_RESPONSE,
        "Article with id PMC3332528 is not open access one",
    )


def test_archive_with_no_content_is_empty(tmp_path):
    path = tmp_path / "empty.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("folder/", "")
    assert classify_supplement_file(path)[0] == EMPTY_ARCHIVE


@pytest.mark.parametrize(
    ("name", "content"),
    [
        ("table.xls", b"<html><table><tr><td>A341V</td></tr></table></html>"),
        ("table.doc", b"<html><body>Supplementary Table 1</body></html>"),
        ("supplement", b"<!DOCTYPE html><html><body>index</body></html>"),
        ("methods.html", b"<!DOCTYPE html><html><body>methods</body></html>"),
        ("variants.xml", b'<?xml version="1.0"?><variants><v>A341V</v></variants>'),
        ("scan.pdf", b"%PDF-1.4 text layer"),
        ("legacy.doc", b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1 word"),
        ("notes.txt", b"p.Arg582Cys in 3 carriers"),
        ("odd.pdf", b"not a pdf header but not markup either"),
    ],
)
def test_narrow_checks_leave_ambiguous_files_alone(tmp_path, name, content):
    """An HTML table under ``.xls`` and an extensionless page are shipped on purpose."""
    path = tmp_path / name
    path.write_bytes(content)
    assert classify_supplement_file(path) == ("", "")


def test_real_archive_and_office_file_are_usable(tmp_path):
    assert classify_supplement_file(_real_zip(tmp_path / "real.zip")) == ("", "")
    assert classify_supplement_file(_real_zip(tmp_path / "mmc1.docx")) == ("", "")


def test_audit_classifies_without_touching_the_stub(tmp_path):
    folder = tmp_path / "17470695_supplements"
    (folder / "PMC3332528_supplements").mkdir(parents=True)
    stub = folder / "PMC3332528_supplements.zip"
    stub.write_bytes(ERROR_BEAN)
    (folder / ".DS_Store").write_bytes(b"x")
    before = (stub.stat().st_mtime_ns, hashlib.sha256(stub.read_bytes()).hexdigest())

    usable, stubs = audit_supplement_dir(folder)

    assert usable == []
    assert stubs == [
        {
            "file": "PMC3332528_supplements.zip",
            "bytes": 164,
            "reason": SERVICE_ERROR_RESPONSE,
            "detail": "Article with id PMC3332528 is not open access one",
        }
    ]
    assert count_usable_supplements(folder) == 0
    assert stub.is_file()
    assert before == (
        stub.stat().st_mtime_ns,
        hashlib.sha256(stub.read_bytes()).hexdigest(),
    )
    assert audit_supplement_dir(tmp_path / "absent") == ([], [])
    assert audit_supplement_dir(None) == ([], [])


def test_login_page_saved_as_pdf_does_not_hide_the_missing_file(tmp_path):
    """The fetcher retried a stub ``.zip`` already; a stub ``.pdf`` blocked the retry."""
    folder = tmp_path / "123_supplements"
    folder.mkdir()
    (folder / "mmc1.pdf").write_bytes(LOGIN_PAGE)
    (folder / "NIHMS1-supplement.doc").write_bytes(ERROR_BEAN)
    (folder / "real.pdf").write_bytes(b"%PDF-1.7 supplement")
    assert _files_on_disk(tmp_path, "123") == {"real.pdf"}
    assert (folder / "mmc1.pdf").read_bytes() == LOGIN_PAGE


def test_corpus_builder_counts_supplements_not_files(tmp_path):
    packet = tmp_path / "27566755_FULL_CONTEXT.md"
    packet.write_text(ARTICLE, encoding="utf-8")
    folder = tmp_path / "27566755_supplements"
    (folder / "PMC5030177_supplements").mkdir(parents=True)
    (folder / "PMC5030177_supplements.zip").write_bytes(ERROR_BEAN)
    assert candidate(packet)["nsuppl"] == 0
    (folder / "Supplemental_Material.pdf").write_bytes(b"%PDF-1.5 table S1")
    assert candidate(packet)["nsuppl"] == 1


def _run_builder(*argv: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(BUILDER), *argv],
        capture_output=True,
        text=True,
        timeout=120,
    )


def test_folder_of_stubs_cannot_displace_a_real_supplement(tmp_path):
    """Three stubs outnumber one real file; counting files replaced the real one."""
    out = tmp_path / "external_corpus"
    kept = out / "KCNQ1" / "17470695"
    (kept / "17470695_supplements").mkdir(parents=True)
    (kept / "17470695_FULL_CONTEXT.md").write_text(ARTICLE, encoding="utf-8")
    real = kept / "17470695_supplements" / "Sup_data.pdf"
    real.write_bytes(b"%PDF-1.4 the supplement")

    run = tmp_path / "runs" / "KCNQ1" / "pmc_fulltext"
    (run / "17470695_supplements").mkdir(parents=True)
    (run / "17470695_FULL_CONTEXT.md").write_text(ARTICLE, encoding="utf-8")
    for name in ("PMC3332528_supplements.zip", "a.pdf", "b.docx"):
        (run / "17470695_supplements" / name).write_bytes(
            ERROR_BEAN if name.endswith(".zip") else LOGIN_PAGE
        )

    result = _run_builder(
        "--apply", "--roots", str(tmp_path / "runs"), "--out", str(out),
        "--assume-gene", "KCNQ1",
    )  # fmt: skip

    assert result.returncode == 0, result.stderr
    assert real.read_bytes() == b"%PDF-1.4 the supplement"
    assert sorted(p.name for p in real.parent.iterdir()) == ["Sup_data.pdf"]
    index = json.loads((out / "INDEX.json").read_text())["genes"]["KCNQ1"]
    assert index["17470695"]["n_supplement_files"] == 1


def test_stub_only_folder_is_indexed_as_no_supplement(tmp_path):
    run = tmp_path / "runs" / "SCN5A" / "pmc_fulltext"
    (run / "27566755_supplements").mkdir(parents=True)
    (run / "27566755_FULL_CONTEXT.md").write_text(ARTICLE, encoding="utf-8")
    stub = run / "27566755_supplements" / "PMC5030177_supplements.zip"
    stub.write_bytes(ERROR_BEAN)
    out = tmp_path / "external_corpus"

    result = _run_builder(
        "--apply", "--roots", str(tmp_path / "runs"), "--out", str(out),
        "--assume-gene", "SCN5A",
    )  # fmt: skip

    assert result.returncode == 0, result.stderr
    index = json.loads((out / "INDEX.json").read_text())["genes"]["SCN5A"]
    assert index["27566755"]["n_supplement_files"] == 0
    assert "with supplements: 0" in result.stdout
    # The stub is still the record of the failed attempt; nothing removed it.
    assert stub.read_bytes() == ERROR_BEAN


def _corpus_paper(corpus: Path, gene: str, pmid: str) -> tuple[Path, str]:
    folder = corpus / gene / pmid
    folder.mkdir(parents=True)
    raw = ARTICLE.encode("utf-8")
    (folder / f"{pmid}{PACKET_SUFFIX}").write_bytes(raw)
    return folder, hashlib.sha256(raw).hexdigest()


def test_reader_job_does_not_claim_a_supplement_the_stub_stands_in_for(tmp_path):
    stubbed, sha_a = _corpus_paper(tmp_path, "KCNQ1", "17470695")
    (stubbed / "17470695_supplements").mkdir()
    (stubbed / "17470695_supplements" / "PMC3332528_supplements.zip").write_bytes(
        ERROR_BEAN
    )
    mixed, sha_b = _corpus_paper(tmp_path, "KCNQ1", "29197658")
    (mixed / "29197658_supplements").mkdir()
    _real_zip(mixed / "29197658_supplements" / "mmc1.docx")
    (mixed / "29197658_supplements" / "mmc2.pdf").write_bytes(LOGIN_PAGE)
    clean, sha_c = _corpus_paper(tmp_path, "KCNQ1", "33686871")
    (clean / "33686871_supplements").mkdir()
    (clean / "33686871_supplements" / "JAH3.pdf").write_bytes(b"%PDF-1.6 article")
    plain, sha_d = _corpus_paper(tmp_path, "KCNQ1", "10627139")
    record = {"full_text_status": "ok", "n_figures": 0}
    (tmp_path / "INDEX.json").write_text(
        json.dumps(
            {
                "genes": {
                    "KCNQ1": {
                        "17470695": {
                            **record, "source_sha256": sha_a, "n_supplement_files": 1,
                        },
                        "29197658": {
                            **record, "source_sha256": sha_b, "n_supplement_files": 2,
                        },
                        "33686871": {
                            **record, "source_sha256": sha_c, "n_supplement_files": 1,
                        },
                        "10627139": {
                            **record, "source_sha256": sha_d, "n_supplement_files": 0,
                        },
                    }
                }
            }
        ),
        encoding="utf-8",
    )  # fmt: skip

    result = build_jobs(tmp_path, ["KCNQ1"])
    jobs = {job["pmid"]: job for job in result.jobs}

    assert jobs["17470695"]["n_supplement_files"] == 0
    assert jobs["17470695"]["supplement_stubs"] == [
        {"file": "PMC3332528_supplements.zip", "reason": SERVICE_ERROR_RESPONSE}
    ]
    assert jobs["29197658"]["n_supplement_files"] == 1
    assert jobs["29197658"]["supplement_stubs"] == [
        {"file": "mmc2.pdf", "reason": MARKUP_NOT_DOCUMENT}
    ]
    # A paper with no stub keeps exactly the row it had before.
    assert jobs["33686871"]["n_supplement_files"] == 1
    assert "supplement_stubs" not in jobs["33686871"]
    assert jobs["10627139"]["n_supplement_files"] == 0
    assert "supplement_stubs" not in jobs["10627139"]
    assert result.summary["papers_with_supplement_stubs"] == 2
