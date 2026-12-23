"""Synthetic offline tests. No network or real files from the article corpus."""

import hashlib
import io
import json
import zipfile
from pathlib import Path

import pytest

from harvesting import pmc_oa_bucket as bucket
from scripts import fetch_pmc_oa_supplement as pmc

MEDIA = b"%PDF-1.7\nFixture\n%%EOF"
MD5 = hashlib.md5(MEDIA, usedforsecurity=False).hexdigest()
URL = f"s3://{bucket.BUCKET}/PMC123.2/data.pdf?md5={MD5}"
PREFIX = bucket.ROOT + "PMC123.2/"


@pytest.fixture
def sample(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    paper = Path("corpus/GENE/99")
    paper.mkdir(parents=True)
    local = dict(gene_symbol="GENE", pmid="99", pmcid="PMC123")
    (paper / "99_artifacts.json").write_text(json.dumps(local))
    (paper / "99_FULL_CONTEXT.md").write_text("### Supplement\n_link_: data.pdf\n")
    Path("tmp/working").mkdir(parents=True)
    out = Path("tmp/working/recovered")
    calls = []
    meta = dict(
        pmid=99,
        pmcid="PMC123",
        version=2,
        is_pmc_openaccess=True,
        is_retracted=False,
        media_urls=[URL],
    )

    def fake(url, limit):
        calls.append(url)
        if url == bucket.ROOT + "?list-type=2&prefix=PMC123.&delimiter=%2F":
            return b"""<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/">
            <IsTruncated>false</IsTruncated>
            <CommonPrefixes><Prefix>PMC123.1/</Prefix></CommonPrefixes>
            <CommonPrefixes><Prefix>PMC123.2/</Prefix></CommonPrefixes>
            </ListBucketResult>"""
        if url == PREFIX + "PMC123.2.json":
            return json.dumps(meta).encode()
        assert url == PREFIX + "data.pdf"
        return MEDIA

    monkeypatch.setattr(bucket, "read", fake)
    return out, meta, calls


def test_offline_default_and_explicit_version(sample):
    out, _, calls = sample
    args = ("GENE", "99", "data.pdf", out)
    assert pmc.stage(*args)["status"] == "offline_only"
    assert not calls and not out.exists()
    with pytest.raises(ValueError, match="ambiguous version"):
        pmc.stage(*args, fetch=True)
    assert len(calls) == 1 and not out.exists()
    rec = pmc.stage(*args, version=2, fetch=True)
    assert calls[-2:] == [PREFIX + "PMC123.2.json", PREFIX + "data.pdf"]
    assert rec["sha256"] == hashlib.sha256(MEDIA).hexdigest()
    assert rec["version"] == 2 and rec["pmcid"] == "PMC123"
    assert (out / "data.pdf").read_bytes() == MEDIA
    assert json.loads((out / "receipt.json").read_text()) == rec
    assert out.stat().st_mode & 0o777 == 0o700
    with pytest.raises(ValueError, match="new directory"):
        pmc.stage(*args, version=2, fetch=True)


@pytest.mark.parametrize(
    "changes",
    [
        {"pmid": 98},
        {"pmcid": "PMC1234"},
        {"version": 3},
        {"is_pmc_openaccess": False},
        {"is_retracted": True},
        {"is_retracted": None},
        {"is_pmc_openaccess": "yes"},
        {"media_urls": []},
        {"media_urls": [URL, URL]},
        {"media_urls": [URL.replace(".2/", ".20/")]},
        {"media_urls": [URL.replace("s3://pmc-oa-opendata", "https://other.example")]},
        {"media_urls": [URL.split("?")[0]]},
        {"pdf_url": URL},
        {"media_urls": [URL.replace(MD5, "0" * 32)]},
    ],
)
def test_reject_wrong_article_or_ambiguous_media(sample, changes):
    out, meta, _ = sample
    meta.update(changes)
    with pytest.raises(ValueError):
        pmc.stage("GENE", "99", "data.pdf", out, version=2, fetch=True)
    assert not out.exists()


@pytest.mark.parametrize(
    "name",
    [
        "../data.pdf",
        "other.pdf",
        "PMC123.2.pdf",
        "/data.pdf",
        "data.html",
        "data%2F.pdf",
    ],
)
def test_reject_unadvertised_or_unsafe_local_names(sample, name):
    out, _, calls = sample
    with pytest.raises(ValueError):
        pmc.stage("GENE", "99", name, out, fetch=True)
    assert not calls


def test_reject_public_output_and_symlink_escape(sample):
    out, _, calls = sample
    alias = out.parent / "alias"
    alias.symlink_to(Path("corpus").resolve(), target_is_directory=True)
    for target in [alias / "new", Path("corpus/new")]:
        with pytest.raises(ValueError, match="new directory"):
            pmc.stage("GENE", "99", "data.pdf", target, version=2, fetch=True)
    assert not calls


def test_document_validation():
    assert not pmc._valid_type("data.pdf", b"<html>login</html>")
    assert not pmc._valid_type("data.csv", b"<html>login, page\n1,2")
    assert pmc._valid_type("data.tsv", b"gene\tname\nGENE\tsample")
    f = io.BytesIO()
    with zipfile.ZipFile(f, "w") as z:
        z.writestr("[Content_Types].xml", "<Types/>")
        z.writestr("xl/workbook.xml", "<Workbook/>")
    assert pmc._valid_type("data.xlsx", f.getvalue())
    assert not pmc._valid_type("data.docx", f.getvalue())


@pytest.mark.parametrize(
    "status, headers", [(302, {}), (200, {"Content-Length": "1000"}), (200, {})]
)
def test_oversize_or_redirect(monkeypatch, status, headers):
    class Fake:
        def __enter__(self):
            self.status_code, self.headers = status, headers
            return self

        def __exit__(self, *args):
            pass

        def iter_content(self, size):
            yield b"abc"
            yield b"abc"

    def mocked_get(url, **kwargs):
        assert kwargs["allow_redirects"] is False and kwargs["stream"]
        return Fake()

    monkeypatch.setattr(bucket.requests, "get", mocked_get)
    with pytest.raises(ValueError):
        bucket.read(PREFIX + "data.pdf", 5)
