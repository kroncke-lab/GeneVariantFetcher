"""The reader's ``source_limitations`` become an acquisition work list.

The sentences and packet shapes below are the ones in the 2026-12-18 Cardiac4
reader results: KCNQ1 17470695 (tables rendered as captions, one stub archive,
one failed author-manuscript download) and SCN5A 27566755 (main tables present,
Supplementary Table S1 cited and absent, one stub archive).

No corpus, network or model dependencies.
"""

from __future__ import annotations

import csv
import json
import sqlite3
from pathlib import Path

import pytest

from scripts.reader_limitation_worklist import (
    build_worklist,
    caption_only_tables,
    emit_inputs,
    limitation_kinds,
    main,
    packet_limitations,
    read_reader_run,
    read_run_db,
)

ERROR_BEAN = (
    b'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><errorBean>'
    b"<errCode>0</errCode><errMsg>Article with id PMC3332528 is not open "
    b"access one</errMsg></errorBean>"
)
PROSE = (
    "## Methods\n"
    + "Genomic sequencing was performed in index patients and relatives. " * 60
    + "\n\n## Results\n"
    + "We identified KCNQ1 variants in affected carriers of the registry. " * 60
    + "\n\n## Discussion\n"
    + "These clinical findings expand the penetrance spectrum of LQT1. " * 40
    + "\n"
)
CAPTION_ONLY = (
    "# MAIN TEXT\n\n## Clinical Aspects of Type-1 Long-QT Syndrome\n\n"
    + PROSE
    + "\nThe spectrum of KCNQ1 mutations is presented in Table 1.\n\n"
    "*Figure: TABLE 1. KCNQ1 Mutations by Location and Coding*\n\n"
    "*Figure: TABLE 1. Continued*\n\n"
    "The phenotypic characteristics are presented in Table 2. "
    + "Clinical characteristics were similar among the three registries. " * 12
    + "\n\n*Figure: TABLE 2. Phenotypic Characteristics by Source of Subjects*\n\n"
    + "Risk factors were associated with first cardiac events in the cohort. " * 12
    + "\n\n## FIGURE CAPTIONS\n\n### Figure 1\n\n"
    "**TABLE 1. KCNQ1 Mutations by Location and Coding**\n\n### Figure 4\n\n"
    "**TABLE 2. Phenotypic Characteristics by Source of Subjects**\n"
)
TABLES_PRESENT = (
    "# MAIN TEXT\n\n## Clinical Aspects of Type 3 Long QT Syndrome\n\n"
    + PROSE
    + "\nThe mutations are listed in Supplementary Table S1 . "
    "Characteristics of the 391 subjects are summarized in Table 1 .\n\n"
    "### Table 1\n\nClinical characteristics of 391 LQT3 patients.\n\n"
    "Characteristic\tUnited States\tEurope\tJapan\n"
    "Patients\t203\t118\t70\n"
    "Female\t101\t61\t40\n"
    "E1784K\t30\t12\t27\n"
)

# Reader sentences, verbatim from the saved results.
S_TABLE = "Table 1 and its continuation are supplied as captions only."
S_SUPP_DATA = (
    "The online-only Data Supplement cited for the references associated with "
    "Table 1 is not supplied."
)
S_FIGURE = (
    "The Figure 1 mutation-location and frequency graphic is absent; only its "
    "caption and image path are supplied."
)
S_SUPP_TABLE = (
    "Supplementary Table S1 is referenced but not supplied. It contains the "
    "mutation catalogue by coding effect, location, and frequency."
)
S_ARCHIVE = (
    "Supplemental File 1 (PMC4594541_supplements.zip) is listed, but its "
    "contents are not supplied."
)
S_FULL_TEXT = (
    "The full Methods and Results are not supplied, so variant identities "
    "cannot be assessed."
)


@pytest.mark.parametrize(
    ("statement", "kinds"),
    [
        (S_TABLE, ["table"]),
        (S_SUPP_TABLE, ["supplement"]),
        (S_ARCHIVE, ["supplement"]),
        (S_FIGURE, ["figure"]),
        (S_FULL_TEXT, ["full_text"]),
        (
            "Table 2 is referenced but not supplied; the summary could not be checked.",
            ["table"],
        ),
        (
            "The main Table 1 and Table 2 bodies and the Fig. 1 graphic are not "
            "supplied; their captions are available.",
            ["table", "figure"],
        ),
        # A table named as the evidence that is present is not a table gap.
        (
            "Figure 3 ECG panels are not supplied; case evidence is available "
            "in the Results prose and Table 2.",
            ["figure"],
        ),
        # A missing footnote is not a missing body.
        ("Table 2 footnote and marker definitions are missing.", []),
        # "supplied" is not "supp."
        ("The supplied Table 2 does not define the asterisks it prints.", []),
        # A placeholder inside a supplement that was supplied is a graphic.
        (
            "Supplemental Figure 1 is represented by an image placeholder in "
            "both supplied copies of euv380supp.docx.",
            ["figure"],
        ),
        (
            "Table 1 prints 3996G>A whereas the Abstract prints c.3996C>T.",
            [],
        ),
    ],
)
def test_reader_sentence_names_the_missing_piece(statement, kinds):
    assert limitation_kinds(statement) == kinds


def test_caption_without_rows_is_caption_only():
    assert caption_only_tables(CAPTION_ONLY) == ["Table 1", "Table 2"]
    report = packet_limitations(CAPTION_ONLY, "KCNQ1")
    assert report["table_rows_absent"] is True
    assert report["flags"] == [
        "table_cited_no_rows_in_packet",
        "table_caption_only:Table 1;Table 2",
    ]


def test_table_with_rows_is_not_caption_only():
    assert caption_only_tables(TABLES_PRESENT) == []
    report = packet_limitations(TABLES_PRESENT, "SCN5A")
    assert report["table_rows_absent"] is False
    assert report["caption_only_tables"] == []
    # The supplementary table is cited and nothing is folded in.
    assert report["supplement_cited_none_folded"] is True
    assert "supplement_cited_none_folded" in report["flags"]


def test_one_caption_with_a_body_clears_the_label():
    """Captions listed in one section, bodies in another: not a gap."""
    text = (
        PROSE + "\n## TABLE CAPTIONS\n\n### Table 1\n\nMutations found.\n\n"
        "### Table 2\n\nClinical features.\n\n## TABLES\n\n### Table 1\n\n"
        "| Variant | Carriers |\n| --- | --- |\n| A341V | 12 |\n| G314S | 4 |\n"
    )
    assert caption_only_tables(text) == ["Table 2"]


def test_space_aligned_and_cell_per_line_bodies_count_as_bodies():
    aligned = (
        PROSE + "\nTable 1. Mutations\n\n"
        "   V125L      N-term       1\n   Q245K      DI-S4/S5     3\n"
        "   R340W      DI-S4/S5     7\n"
    )
    cells = (
        PROSE
        + "\nTable 1. Mutations\nVariant\nCarriers\nV125L\n1\nQ245K\n3\nR340W\n7\n"
    )
    assert caption_only_tables(aligned) == []
    assert caption_only_tables(cells) == []


def test_folded_supplement_clears_the_supplement_flag():
    text = TABLES_PRESENT + (
        "\n# SUPPLEMENTAL FILE 1: Supplemental_Material.pdf\n\n"
        "| Coding Effect | Location | COUNT |\n| --- | --- | --- |\n"
        "| V125L | N-term | 1 |\n| Q245K | DI-S4/S5 | 3 |\n"
    )
    assert packet_limitations(text, "SCN5A")["supplement_cited_none_folded"] is False


def _paper(corpus: Path, gene: str, pmid: str, text: str, artifacts=None) -> Path:
    folder = corpus / gene / pmid
    folder.mkdir(parents=True)
    (folder / f"{pmid}_FULL_CONTEXT.md").write_text(text, encoding="utf-8")
    if artifacts is not None:
        (folder / f"{pmid}_artifacts.json").write_text(json.dumps(artifacts))
    return folder


@pytest.fixture
def corpus(tmp_path: Path) -> Path:
    root = tmp_path / "corpus"
    kcnq1 = _paper(
        root,
        "KCNQ1",
        "17470695",
        CAPTION_ONLY + "\n## SUPPLEMENT DESCRIPTIONS\n\n### Supplementary Material\n\n"
        "_link_: https://pmc.ncbi.nlm.nih.gov/articles/instance/3332528/bin/"
        "NIHMS358136-supplement-Sup_data.doc\n",
        {
            "pmcid": "PMC3332528",
            "doi": "10.1161/CIRCULATIONAHA.106.665406",
            "main_text": {"source": "pmc_html"},
            "supplements": [
                {
                    "filename": "NIHMS358136-supplement-Sup_data.doc",
                    "url": "https://pmc.ncbi.nlm.nih.gov/articles/instance/"
                    "3332528/bin/NIHMS358136-supplement-Sup_data.doc",
                    "size_bytes": 0,
                    "error": "download_failed",
                }
            ],
        },
    )
    (kcnq1 / "17470695_supplements").mkdir()
    (kcnq1 / "17470695_supplements" / "PMC3332528_supplements.zip").write_bytes(
        ERROR_BEAN
    )
    (kcnq1 / "17470695_figures").mkdir()
    (kcnq1 / "17470695_figures" / "fig_pmc_1.jpg").write_bytes(b"\xff\xd8\xff")
    _paper(
        root,
        "SCN5A",
        "27566755",
        TABLES_PRESENT,
        {"pmcid": "PMC5030177", "doi": "10.1161/X", "supplements": []},
    )
    _paper(
        root,
        "SCN5A",
        "22818067",
        TABLES_PRESENT.replace("Supplementary Table S1", "the Results"),
    )
    _paper(root, "SCN5A", "22717692", "# Abstract\n\nFive families were studied.\n")
    _paper(
        root,
        "RYR2",
        "25483584",
        TABLES_PRESENT.replace("Supplementary Table S1", "the Results"),
        {"doi": "10.4161/19336950.2014.958922"},
    )
    images = root / "RYR2" / "25483584" / "25483584_supplements"
    images.mkdir()
    (images / "g001.jpg").write_bytes(b"\xff\xd8\xff image")
    return root


PAPERS = [
    ("KCNQ1", "17470695", [S_TABLE, S_SUPP_DATA, S_FIGURE]),
    ("SCN5A", "27566755", [S_SUPP_TABLE]),
    ("SCN5A", "22818067", ["Figure 1 and its caption are not supplied."]),
    ("SCN5A", "22717692", [S_FULL_TEXT]),
    ("RYR2", "25483584", [S_ARCHIVE]),
    ("RYR2", "30000000", []),
]


def test_worklist_lists_supplement_table_and_article_gaps(corpus):
    rows, summary = build_worklist(PAPERS, corpus)
    by_pmid = {row["pmid"]: row for row in rows}

    # Graphics-only and unflagged papers are counted, not listed.
    assert set(by_pmid) == {"17470695", "27566755", "22717692", "25483584"}
    assert summary["papers"] == 6
    assert summary["reader_flagged"] == 5
    assert summary["reader_named_supplement_table_or_article"] == 4
    assert summary["reader_named_graphics_or_other_only"] == 1
    assert summary["reader_named_and_stub_confirmed"] == 1
    assert summary["reader_named_and_caption_only_confirmed"] == 1
    assert summary["reader_named_and_stub_or_caption_only_confirmed"] == 1

    kcnq1 = by_pmid["17470695"]
    assert kcnq1["needs"] == "supplement|table"
    assert kcnq1["confirmed_stub"] and kcnq1["confirmed_caption_only"]
    assert kcnq1["supplement_usable"] == 0
    assert kcnq1["supplement_stubs"] == (
        "PMC3332528_supplements.zip (service_error_response)"
    )
    assert kcnq1["failed_downloads"] == (
        "NIHMS358136-supplement-Sup_data.doc (download_failed)"
    )
    assert kcnq1["advertised_links_missing"] == 1
    assert kcnq1["n_figures_on_disk"] == 1
    # An author-manuscript file: the fetcher can take it, a person must sign in.
    assert (kcnq1["route"], kcnq1["automation"]) == (
        "fetch_linked_supplements",
        "semi-automated",
    )
    assert "Table 1, Table 2: caption present" in kcnq1["deterministic_statements"]

    scn5a = by_pmid["27566755"]
    assert scn5a["needs"] == "supplement"
    assert scn5a["confirmed_supplement_absent"] and not scn5a["confirmed_caption_only"]
    # The recall audit's check fires too: the sentence points at S1 for mutations.
    assert scn5a["packet_flags"] == (
        "supplement_cited_none_folded|variant_supplement_unresolved:S1"
    )
    assert (scn5a["route"], scn5a["automation"]) == (
        "fetch_paywalled",
        "semi-automated",
    )

    article = by_pmid["22717692"]
    assert article["needs"].startswith("full_text")
    assert article["body_screen"] != "structured_body"
    # No DOI on record is not "manual": the fetcher looks it up from the PMID.
    assert (article["route"], article["automation"]) == (
        "fetch_paywalled",
        "semi-automated",
    )
    assert "looks it up from the PMID" in article["route_reason"]

    # The archive is on disk and holds only images: nothing to fetch.
    archive = by_pmid["25483584"]
    assert not archive["confirmed"]
    assert (archive["route"], archive["automation"]) == ("no_fetch_images_only", "")


def test_web_page_saved_in_place_of_a_supplement_is_refetched(corpus):
    """16 corpus papers hold ``publishing-supplementary-material``: a help page."""
    folder = corpus / "RYR2" / "25483584" / "25483584_supplements"
    (folder / "publishing-supplementary-material").write_bytes(
        b"<!DOCTYPE html><html><title>Authors publishing supplementary material"
        b"</title></html>"
    )
    rows, _ = build_worklist([("RYR2", "25483584", [S_ARCHIVE])], corpus)
    assert (rows[0]["route"], rows[0]["automation"]) == (
        "fetch_paywalled",
        "semi-automated",
    )
    assert "saved web pages" in rows[0]["route_reason"]


def test_documents_on_disk_route_to_the_fold_not_to_a_fetch(corpus):
    folder = corpus / "RYR2" / "25483584" / "25483584_supplements"
    (folder / "mmc1.pdf").write_bytes(b"%PDF-1.5 supplementary tables")
    rows, _ = build_worklist([("RYR2", "25483584", [S_ARCHIVE])], corpus)
    assert (rows[0]["route"], rows[0]["automation"]) == (
        "fold_supplements",
        "automated",
    )

    packet = corpus / "RYR2" / "25483584" / "25483584_FULL_CONTEXT.md"
    packet.write_text(
        packet.read_text()
        + "\n# SUPPLEMENTAL FILE 1: mmc1.pdf\n\n| Variant | n |\n| --- | --- |\n"
        "| R420W | 3 |\n| G3946S | 2 |\n"
    )
    rows, _ = build_worklist([("RYR2", "25483584", [S_ARCHIVE])], corpus)
    assert (rows[0]["route"], rows[0]["automation"]) == (
        "review_on_disk",
        "semi-automated",
    )


def test_deterministic_checks_list_a_paper_the_reader_did_not_flag(corpus):
    silent = [("KCNQ1", "17470695", []), ("RYR2", "25483584", [])]
    assert build_worklist(silent, corpus)[0] == []
    rows, summary = build_worklist(silent, corpus, include_unflagged=True)
    assert [row["pmid"] for row in rows] == ["17470695"]
    assert rows[0]["reader_kinds"] == ""
    assert summary["listed_on_deterministic_check_alone"] == 1


def test_figure_only_papers_are_opt_in(corpus):
    rows, _ = build_worklist(PAPERS, corpus, include_figures=True)
    figure = next(row for row in rows if row["pmid"] == "22818067")
    assert figure["needs"] == "figure"
    assert figure["route"] == "figure_read"


def test_inputs_match_what_each_fetcher_takes(corpus, tmp_path):
    rows, _ = build_worklist(PAPERS, corpus)
    written = emit_inputs(rows, tmp_path / "inputs")
    names = sorted(path.name for path in written)
    assert names == [
        "fetch_linked_supplements.KCNQ1.pmids.txt",
        "fetch_paywalled.input.csv",
    ]
    linked = tmp_path / "inputs" / "fetch_linked_supplements.KCNQ1.pmids.txt"
    assert linked.read_text() == "17470695\n"
    with (tmp_path / "inputs" / "fetch_paywalled.input.csv").open() as handle:
        paywalled = list(csv.DictReader(handle))
    assert [(row["PMID"], row["DOI"]) for row in paywalled] == [
        ("27566755", "10.1161/X"),
        ("22717692", ""),
    ]


def test_reads_reader_results_and_run_db(tmp_path):
    run = tmp_path / "run"
    (run / "KCNQ1").mkdir(parents=True)
    (run / "KCNQ1" / "17470695.json").write_text(
        json.dumps(
            {"gene": "KCNQ1", "pmid": "17470695", "source_limitations": [S_TABLE, " "]}
        )
    )
    (run / "KCNQ1" / "notes.json").write_text(json.dumps({"unrelated": True}))
    (run / "ledger.json").write_text("{}")
    assert list(read_reader_run(run)) == [("KCNQ1", "17470695", [S_TABLE])]

    db = tmp_path / "SCN5A.db"
    connection = sqlite3.connect(db)
    connection.execute("CREATE TABLE extraction_metadata (pmid TEXT, challenges TEXT)")
    connection.executemany(
        "INSERT INTO extraction_metadata VALUES (?, ?)",
        [
            ("27566755", json.dumps([S_SUPP_TABLE])),
            ("27566755", json.dumps([S_SUPP_TABLE, S_ARCHIVE])),
            ("22818067", "[]"),
        ],
    )
    connection.commit()
    connection.close()
    assert list(read_run_db(db, "scn5a")) == [
        ("SCN5A", "27566755", [S_SUPP_TABLE, S_ARCHIVE])
    ]


def test_cli_is_a_dry_run_until_told_where_to_write(corpus, tmp_path, capsys):
    run = tmp_path / "run"
    (run / "SCN5A").mkdir(parents=True)
    (run / "SCN5A" / "27566755.json").write_text(
        json.dumps(
            {"gene": "SCN5A", "pmid": "27566755", "source_limitations": [S_SUPP_TABLE]}
        )
    )
    before = sorted(p for p in tmp_path.rglob("*"))
    assert main(["--reader-run", str(run), "--corpus", str(corpus)]) == 0
    assert "DRY-RUN: nothing written" in capsys.readouterr().out
    assert sorted(p for p in tmp_path.rglob("*")) == before

    out = tmp_path / "out" / "worklist.csv"
    assert (
        main(["--reader-run", str(run), "--corpus", str(corpus), "--out", str(out)])
        == 0
    )
    with out.open() as handle:
        (row,) = list(csv.DictReader(handle))
    assert (row["gene"], row["pmid"], row["needs"]) == (
        "SCN5A",
        "27566755",
        "supplement",
    )
    assert main(["--reader-run", str(run), "--corpus", str(tmp_path / "absent")]) == 2
