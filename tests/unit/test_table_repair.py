"""Papers whose tables are missing are found, repaired once, and never shortened."""

import pytest

import pipeline.steps as steps
from harvesting.format_converters import FormatConverter
from harvesting.table_repair import (
    IMAGE_ONLY,
    MISSING,
    NOT_IN_ARTICLE,
    NOT_RELEASED,
    PRESENT,
    missing_tables,
    repair_missing_tables,
    table_state,
)

BODY = "The carriers are listed in Table 1. " * 30
PACKET = f"""# MAIN TEXT

## Carriers of KCNH2 variants

### Results

{BODY}

## FIGURE CAPTIONS

### Figure 1

**A pedigree.**

## TABLE CAPTIONS

### Table 1

**Carriers.**

# SUPPLEMENTAL FILE 1: s1.xlsx

| Variant | n |
|---|---|
| p.Ala9Val | 3 |
"""
ROWS = "<table><tr><th>Variant</th><th>n</th></tr><tr><td>p.Ala1Val</td><td>4</td></tr></table>"


def article(table: str, *, pmid: str = "123", note: str = "") -> str:
    return f"""<pmc-articleset><article>{note}<front><article-meta>
      <article-id pub-id-type="pmid">{pmid}</article-id></article-meta></front>
      <body><sec><title>Results</title><p>{BODY}</p>{table}</sec></body></article></pmc-articleset>"""


def wrap(inside: str) -> str:
    return f"<table-wrap><label>Table 1</label>{inside}</table-wrap>"


class Api:
    def __init__(self, xml, pmcid="PMC1"):
        self.xml, self.pmcid, self.calls = xml, pmcid, 0

    def pmid_to_pmcid(self, pmid):
        self.calls += 1
        return self.pmcid

    def get_fulltext_xml(self, pmcid):
        return self.xml


def repair(tmp_path, xml, text=PACKET, pmcid="PMC1"):
    path = tmp_path / "123_FULL_CONTEXT.md"
    path.write_bytes(text.encode())
    api = Api(xml, pmcid)
    state = repair_missing_tables(path, "123", api, FormatConverter())
    return state, path, api


def test_missing_rows_are_added_and_nothing_is_lost(tmp_path):
    state, path, _ = repair(tmp_path, article(wrap(ROWS)))
    new = path.read_text()
    assert state == "restored"
    assert "| p.Ala1Val | 4 |" in new
    assert table_state(new) == PRESENT
    cut = PACKET.index("## FIGURE CAPTIONS")
    assert new.startswith(PACKET[:cut]) and new.endswith(PACKET[cut:])


@pytest.mark.parametrize(
    ("xml", "state"),
    [
        (article(wrap('<graphic href="t1.jpg"/>')), IMAGE_ONLY),
        (article(""), NOT_IN_ARTICLE),
        (
            article(
                "",
                note="<!--The publisher of this article does not allow downloading "
                "of the full text in XML form.-->",
            ),
            NOT_RELEASED,
        ),
    ],
)
def test_dead_ends_are_written_down_and_not_asked_again(tmp_path, xml, state):
    found, path, api = repair(tmp_path, xml)
    assert found == state == table_state(path.read_text())
    assert path.read_text().endswith(PACKET)
    again = repair_missing_tables(path, "123", api, FormatConverter())
    assert (again, api.calls) == (state, 1)


@pytest.mark.parametrize(
    ("xml", "pmcid"),
    [
        (None, "PMC1"),
        (None, None),
        (article(wrap(ROWS), pmid="999"), "PMC1"),
        ("<a", "PMC1"),
    ],
)
def test_failed_lookup_or_wrong_paper_changes_nothing(tmp_path, xml, pmcid):
    state, path, _ = repair(tmp_path, xml, pmcid=pmcid)
    assert state == MISSING
    assert path.read_text() == PACKET


def test_only_the_absent_table_is_added(tmp_path):
    text = PACKET.replace(
        "## FIGURE CAPTIONS",
        "### Table 2\n\n| Gene | Families |\n|---|---|\n| KCNH2 | 12 |\n\n## FIGURE CAPTIONS",
    )
    second = """<table-wrap><label>Table 2</label><table><tr><th>Gene</th><th>Families</th></tr>
      <tr><td>KCNH2</td><td>12</td></tr></table></table-wrap>"""
    state, path, _ = repair(tmp_path, article(wrap(ROWS) + second), text)
    new = path.read_text()
    assert state == "restored"
    assert new.count("p.Ala1Val") == 1
    assert new.count("| KCNH2 | 12 |") == 1


@pytest.mark.parametrize(
    ("main", "missing"),
    [
        ("### Table 1\n\nCarriers\n", True),
        ("**Table 1.** Carriers\n\nText.\n", True),
        ("Carriers are in Table 1.\n", True),
        ("### Table 1\n\n| a | b |\n|---|---|\n| 1 | 2 |\n", False),
        (
            "Carriers\n\n| a | b |\n|---|---|\n| 1 | 2 |\n\n### Table 1\n\nCarriers\n",
            False,
        ),
        ("### Table S1\n\nPrimers\n", False),
        ("Primers are in Supplementary Table 1.\n", False),
        ("Primers are in Table 1 of the supplement.\n", False),
        ("Primers are in SI Table 1.\n", False),
        ("### Table 1\n\nP(y|x) = 1\nL(w|x) = 2\n", True),
        ("No tables here.\n", False),
        ("# SUPPLEMENTAL FILE 1: s.docx\n\nTable 1\n", False),
    ],
)
def test_missing_table_rule(main, missing):
    assert missing_tables("# MAIN TEXT\n\n" + main) is missing


def test_download_step_repairs_a_reused_library_copy(tmp_path, monkeypatch):
    """The copy that caused this: reused from the library because it reads as ok."""
    corpus = tmp_path / "corpus"
    saved = corpus / "KCNH2" / "123" / "123_FULL_CONTEXT.md"
    saved.parent.mkdir(parents=True)
    saved.write_text(PACKET)

    class Harvester:
        def __init__(self, output_dir, gene_symbol):
            from pathlib import Path

            Path(output_dir).mkdir(parents=True, exist_ok=True)
            self.pmc_api, self.converter = Api(article(wrap(ROWS))), FormatConverter()

        def harvest(self, *args, **kwargs):
            raise AssertionError("the saved copy should have been reused")

    monkeypatch.delenv("GVF_FROZEN_SOURCE_MANIFEST", raising=False)
    monkeypatch.setattr("harvesting.PMCHarvester", Harvester)
    monkeypatch.setattr(steps, "_resolve_corpus_dir", lambda: corpus)
    result = steps.download_fulltext(
        ["123"], tmp_path / "out" / "KCNH2" / "run", "KCNH2"
    )
    staged = result.data["harvest_dir"] / "123_FULL_CONTEXT.md"
    assert "| p.Ala1Val | 4 |" in staged.read_text()
    assert result.stats["tables_restored"] == 1
    assert saved.read_text() == PACKET
