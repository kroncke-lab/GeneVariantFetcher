"""Local examples for the additional release screen. No real papers required."""

import csv
import hashlib
import json
from pathlib import Path

import pytest

from scripts.reader_source_screen import audit, screen_packet

PROSE = "Patients were enrolled independently. " * 120
ABSTRACT = (
    "Abstract\nBackground\n"
    + "Clinical review. " * 45
    + "\nMethods\nAn interview.\nResults\nTwo cases.\n"
)
LOGIN = (
    ABSTRACT
    + "\nGet full text access\nLog in, subscribe or purchase for full access.\nReferences\n"
    + PROSE
)
CONSENT = (
    "Use precise geolocation data. Actively scan device characteristics for identification.\nList of Partners (vendors)\n"
    + "Advertising and cookies. " * 300
)
EXPORT = "(compatible with EndNote, Reference Manager, ProCite, RefWorks)\nBackground: Test\nMethods\u2004and\u2004Results: test\nConclusions: test"
ROWS = "| patient | variant |\n| --- | --- |\n| 1 | A120V |\n"


@pytest.mark.parametrize(
    "text, reason",
    [
        (LOGIN, "login_abstract"),
        ("A short introduction.\n" + CONSENT, "consent_dominated"),
        (EXPORT, "export_abstract"),
        ("%PDF-1.3\n" + PROSE, "binary_or_corrupt"),
        ("A\0" + PROSE, "binary_or_corrupt"),
        ("", "empty"),
    ],
)
def test_stubs(text, reason):
    result = screen_packet(text)
    assert result["action"] == "hold"
    assert result["reason"] == reason


@pytest.mark.parametrize(
    "text",
    [
        "薬物誘発性 QT 延長症候群 遺伝的素因を含めた患者背景。 " * 120,
        PROSE + CONSENT,
        "Login to your account\n" + PROSE,
        EXPORT + "\n### Discussion\n" + PROSE,
        "Table S1 and Supplementary Table 2. Online Table 1." + PROSE,
        "Table 2 in the Supplement." + PROSE,
        PROSE + "\n## References\nMedical Tables 1. 2003;100.",
    ],
)
def test_no_false_hold_on_text(text):
    assert screen_packet(text)["action"] == "pass"


@pytest.mark.parametrize(
    "rows",
    [ROWS, "number\tname\n1\ttest\n", "<tr><th>name</th></tr><tr><td>test</td></tr>"],
)
def test_table_presence(rows):
    result = screen_packet(PROSE + "Table 1.\n## TABLES\n" + rows)
    assert result["main_table_rows"] == 2
    assert result["action"] == "pass"


def test_fold_and_body_are_independent():
    result = screen_packet(
        PROSE
        + "We cite Table\xa01 and Table S2.\n# SUPPLEMENTAL FILE 1: dataset\n"
        + ROWS
    )
    assert result["main_table_refs"] == result["supplement_table_refs"] == 1
    assert result["folded_table_rows"] == 2 and result["main_table_rows"] == 0
    assert result["reason"] == "table_reference_without_rows"
    kept = screen_packet(LOGIN + "\n# SUPPLEMENTAL FILE 1: dataset\n" + ROWS)
    assert kept["action"] == "review" and "folded_evidence" in kept["reason"]


def test_caption_is_ambiguous_and_a_prose_sentence_is_not_a_caption():
    assert (
        screen_packet(PROSE + "\nTable 1. Clinical groups")["reason"]
        == "table_heading_without_rows"
    )
    assert (
        screen_packet(PROSE + "\nTable 1 shows a result.")["reason"]
        == "table_reference_without_rows"
    )
    assert screen_packet(PROSE + "\0test")["reason"] == "embedded_null"


def test_manifest_binding_and_nonoverwrite(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("corpus").mkdir()
    Path("corpus/INDEX.json").write_text('{"genes":{}}')
    source = Path("article.md")
    source.write_text(PROSE)
    job = dict(
        gene="GENE",
        pmid="1",
        source=str(source),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
    )
    manifest, pending, out = map(Path, ("dispositions.csv", "pending.jsonl", "out"))
    row = dict(job, disposition="unread", reference_rows=1, old_or_current_flags="")
    with manifest.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    pending.write_text(json.dumps(job))
    report = audit(manifest, pending, out)
    assert report["remaining410"]["by_action"]["pass"]["jobs"] == 1
    with pytest.raises(FileExistsError):
        audit(manifest, pending, out)
    source.write_text("changed")
    with pytest.raises(ValueError, match="digest changed"):
        audit(manifest, pending, Path("new"))
    assert not Path("new").exists()
