"""Offline tests for the pedigree lane: roster rules, figure-pass wiring, and
the corroboration audit that decides whether a figure count may be trusted.

No vision or LLM call is made: the pedigree reader and the figure variant
reader are replaced by fakes that return canned transcriptions.
"""

from __future__ import annotations

import json
import logging
import sqlite3
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

import harvesting.figure_variant_reader as figure_reader  # noqa: E402
from harvesting.migrate_to_sqlite import create_database_schema  # noqa: E402
from pipeline.count_repair import (  # noqa: E402
    FIGURE_CORROBORATED_SOURCE,
    PEDIGREE_NOTE_KEY,
    RULE_PEDIGREE_PARTITION,
    RULE_SAME_COUNT_IN_TEXT,
    apply_count_repair,
)
from pipeline.pedigree_extractor import normalize_pedigree_read  # noqa: E402
from pipeline.trust_gate import FIGURE_REPAIR_SOURCE, apply_trust_gate  # noqa: E402
from scripts import extract_figure_variants as figure_pass  # noqa: E402
from scripts.recall_recovery import run_all_layers  # noqa: E402

GENE = "KCNH2"
PMID = "11111111"
CAPTION = "Figure 1. Pedigree of family 1 carrying KCNH2 p.G604S."
LEGEND = {
    "source": "image",
    "text": "filled, affected; open, unaffected; +, carrier; -, non-carrier",
    "entries": [
        {"symbol": "filled", "meaning": "affected", "category": "affected"},
        {"symbol": "open", "meaning": "unaffected", "category": "unaffected"},
        {"symbol": "+", "meaning": "carrier", "category": "carrier"},
        {"symbol": "-", "meaning": "non-carrier", "category": "non_carrier"},
    ],
}


@pytest.fixture(autouse=True)
def in_process_variant_scanner(monkeypatch):
    """Run the real variant scanner inside the test process.

    The matches are the scanner's own; only its worker process is skipped, so a
    slow interpreter start cannot turn a scan into a timeout mid-test. Tests
    that need a scan to time out replace it again.
    """
    from utils import variant_scanner

    def scan(text, gene, source, budget_seconds):
        return variant_scanner.VariantScanner(gene)._scan_unbounded(text, source)

    monkeypatch.setattr(variant_scanner, "_scan_in_subprocess", scan)
    return scan


#: The symbol drawn for each reported status under ``LEGEND``; "grey" is a
#: fill the legend does not define.
SYMBOL_FOR_STATUS = {"affected": "filled square", "unaffected": "open square"}


def _person(person_id, status, genotype, evidence, source="printed_label", symbol=None):
    return {
        "id": person_id,
        "symbol": symbol or SYMBOL_FOR_STATUS.get(status, "grey square"),
        "status": status,
        "genotype": genotype,
        "genotype_evidence": evidence,
        "genotype_source": source if evidence else None,
        "is_proband": False,
        "is_deceased": False,
    }


#: Four genotype-positive people (2 affected, 1 unaffected, 1 with a symbol the
#: legend leaves undefined) and three relatives who must count for nothing.
FAMILY_PEOPLE = [
    _person("I-1", "affected", "carrier", "+"),
    _person("II-1", "affected", "carrier", "+/\u2212"),
    _person("II-2", "unaffected", "carrier", "+"),
    _person("II-3", "unknown", "carrier", "+"),
    _person("I-2", "affected", "non_carrier", "\u2212"),
    _person("II-4", "unaffected", "untested_or_unknown", None),
    _person("III-1", "unaffected", "carrier", "WT"),
]


def _raw_read(
    legend=LEGEND, people=FAMILY_PEOPLE, labels=("G604S",), family="Family 1"
):
    return {
        "legend": legend,
        "pedigrees": [
            {
                "family_label": family,
                "panel": "A",
                "variant_labels": list(labels),
                "individuals": people,
            }
        ],
    }


# ------------------------------------------------------------- roster rules


def test_only_genotype_positive_people_are_counted():
    read = normalize_pedigree_read(_raw_read(), CAPTION)
    family = read["families"][0]

    assert family["counts"] == {
        "carriers": 4,
        "affected": 2,
        "unaffected": 1,
        "uncertain": 1,
        "not_counted": 3,
    }
    by_id = {p["id"]: p for p in family["individuals"]}
    # An affected non-carrier, an untested relative and a "WT" label the model
    # mislabelled as carrier contribute to no count.
    assert not by_id["I-2"]["carrier"]
    assert not by_id["II-4"]["carrier"]
    assert not by_id["III-1"]["carrier"]
    assert by_id["II-3"]["status"] == "uncertain"


def test_a_zero_status_count_needs_every_carrier_status_known():
    """A counted zero claims no carrier had the status (the de novo case)."""
    open_status = [
        _person("II-2", "unknown", "carrier", "+"),
        _person("I-1", "unaffected", "non_carrier", "-"),
    ]
    closed = [
        _person("II-1", "affected", "carrier", "+"),
        _person("II-2", "affected", "carrier", "+"),
    ]

    open_counts = normalize_pedigree_read(_raw_read(people=open_status), CAPTION)[
        "families"
    ][0]["counts"]
    closed_counts = normalize_pedigree_read(_raw_read(people=closed), CAPTION)[
        "families"
    ][0]["counts"]

    assert (open_counts["affected"], open_counts["unaffected"]) == (None, None)
    assert open_counts["uncertain"] == 1
    assert (closed_counts["affected"], closed_counts["unaffected"]) == (2, 0)


def test_missing_legend_leaves_every_status_uncertain():
    read = normalize_pedigree_read(
        _raw_read(legend={"source": "none", "text": "", "entries": []}), CAPTION
    )
    family = read["families"][0]

    assert read["legend"]["captured"] is False
    assert family["counts"]["carriers"] == 4
    assert family["counts"]["affected"] is None
    assert family["counts"]["unaffected"] is None
    assert family["counts"]["uncertain"] == 4
    assert {p["status"] for p in family["individuals"]} == {"uncertain"}


def test_a_caption_legend_must_be_printed_in_the_caption():
    caption_legend = {
        **LEGEND,
        "source": "caption",
        "text": "Filled symbols indicate affected individuals",
    }
    invented = normalize_pedigree_read(_raw_read(legend=caption_legend), CAPTION)
    assert invented["legend"]["uncaptured_reason"] == "legend_not_found_in_caption"
    assert invented["families"][0]["counts"]["affected"] is None

    printed = normalize_pedigree_read(
        _raw_read(legend=caption_legend),
        CAPTION + " FILLED symbols  indicate affected individuals.",
    )
    assert printed["legend"]["captured"] is True
    assert printed["families"][0]["counts"]["affected"] == 2


def test_a_drawn_genotype_marker_needs_a_legend_definition():
    people = [_person("II-1", "affected", "carrier", "dot in symbol", "symbol_marker")]
    no_key = {
        **LEGEND,
        "entries": [e for e in LEGEND["entries"] if e["category"] != "carrier"],
    }

    assert (
        normalize_pedigree_read(_raw_read(legend=no_key, people=people), CAPTION)[
            "families"
        ][0]["counts"]["carriers"]
        == 0
    )
    assert (
        normalize_pedigree_read(_raw_read(people=people), CAPTION)["families"][0][
            "counts"
        ]["carriers"]
        == 1
    )


def test_a_marker_shared_with_obligate_carriers_defines_no_carrier():
    """A "genotyped or obligate carrier" key cannot separate tested relatives."""
    people = [
        _person("III-2", "affected", "carrier", "black quadrant", "symbol_marker")
    ]
    shared = {
        **LEGEND,
        "entries": [
            *(e for e in LEGEND["entries"] if e["category"] != "carrier"),
            {
                "symbol": "black upper-right quadrant",
                "meaning": "Heterozygous carrier (genotyped or obligate carrier)",
                "category": "carrier",
            },
        ],
    }

    read = normalize_pedigree_read(_raw_read(legend=shared, people=people), CAPTION)
    assert read["legend"]["carrier_marker_defined"] is False
    assert read["families"][0]["counts"]["carriers"] == 0


def test_obligate_carriers_and_repeated_ids_count_once_or_not_at_all():
    people = [
        _person("II-1", "affected", "carrier", "+"),
        _person("II-1", "affected", "carrier", "+"),
        _person("I-1", "unaffected", "carrier", "obligate carrier"),
    ]
    counts = normalize_pedigree_read(_raw_read(people=people), CAPTION)["families"][0][
        "counts"
    ]
    assert counts["carriers"] == 1


@pytest.mark.parametrize(
    "evidence",
    [
        "inferred carrier",
        "presumed carrier",
        "Assumed carrier",
        "not genotyped",
        "Not-tested",
        "untested",
        "obligate carrier",
    ],
)
def test_a_printed_label_for_an_untested_carrier_is_not_genotype_evidence(evidence):
    """The label itself says nobody tested this person, whatever the model's call."""
    people = [
        _person("II-1", "affected", "carrier", "+"),
        _person("II-2", "affected", "carrier", evidence),
    ]
    family = normalize_pedigree_read(_raw_read(people=people), CAPTION)["families"][0]

    by_id = {p["id"]: p for p in family["individuals"]}
    assert by_id["II-1"]["carrier"] is True
    assert by_id["II-2"]["carrier"] is False
    assert by_id["II-2"]["carrier_basis"] == (
        "genotype evidence is negative, untested or inferred"
    )
    assert family["counts"]["carriers"] == 1


def test_a_printed_label_the_legend_defines_as_inferred_counts_for_nothing():
    """This legend marks "+" for an obligate carrier, not for a test result."""
    legend = {
        **LEGEND,
        "entries": [
            *(e for e in LEGEND["entries"] if e["symbol"] != "+"),
            {"symbol": "+", "meaning": "obligate carrier", "category": "carrier"},
            {"symbol": "M", "meaning": "untested", "category": "not_tested"},
        ],
    }
    people = [
        _person("II-1", "affected", "carrier", "+"),
        _person("II-2", "affected", "carrier", "M"),
        _person("II-3", "affected", "carrier", "G604S/N"),
    ]

    family = normalize_pedigree_read(_raw_read(legend=legend, people=people), CAPTION)[
        "families"
    ][0]

    assert [p["carrier"] for p in family["individuals"]] == [False, False, True]
    assert family["counts"]["carriers"] == 1


@pytest.mark.parametrize(
    "symbol,reported,expected",
    [
        ("filled square", "affected", "affected"),
        ("open circle with central dot", "unaffected", "unaffected"),
        ("filled square with diagonal line", "affected", "affected"),
        # The model's status disagrees with the legend's for the drawn symbol.
        ("open circle", "affected", "uncertain"),
        ("filled square", "unaffected", "uncertain"),
        # A symbol the legend does not describe.
        ("square with question mark", "unaffected", "uncertain"),
        ("open square with question mark", "unaffected", "uncertain"),
        ("half-filled circle", "affected", "uncertain"),
        ("half filled circle", "affected", "uncertain"),
        ("grey square", "affected", "uncertain"),
        ("square", "affected", "uncertain"),
        (None, "affected", "uncertain"),
    ],
)
def test_a_status_comes_from_the_legend_entry_for_the_persons_own_symbol(
    symbol, reported, expected
):
    people = [{**_person("II-1", reported, "carrier", "+"), "symbol": symbol}]

    family = normalize_pedigree_read(_raw_read(people=people), CAPTION)["families"][0]

    assert family["individuals"][0]["status"] == expected
    assert family["individuals"][0]["reported_status"] == reported


def test_a_symbol_the_legend_defines_two_ways_stays_uncertain():
    legend = {
        **LEGEND,
        "entries": [
            *LEGEND["entries"],
            {
                "symbol": "Filled symbols",
                "meaning": "phenotype not assessed",
                "category": "phenotype_unknown",
            },
        ],
    }
    people = [
        _person("II-1", "affected", "carrier", "+"),
        _person("II-2", "unaffected", "carrier", "+"),
    ]

    family = normalize_pedigree_read(_raw_read(legend=legend, people=people), CAPTION)[
        "families"
    ][0]

    assert [p["status"] for p in family["individuals"]] == ["uncertain", "unaffected"]
    assert family["counts"]["affected"] is None


def test_a_caption_legend_in_words_and_a_glyph_key_describe_the_same_fill():
    caption_legend = {
        "source": "caption",
        "text": "Filled squares and circles indicate affected individuals",
        "entries": [
            {
                "symbol": "Filled squares and circles",
                "meaning": "affected individuals",
                "category": "affected",
            },
            {"symbol": "□", "meaning": "unaffected", "category": "unaffected"},
        ],
    }
    people = [
        _person("II-1", "affected", "carrier", "+", symbol="filled circle"),
        _person("II-2", "unaffected", "carrier", "+", symbol="open square"),
    ]

    read = normalize_pedigree_read(
        _raw_read(legend=caption_legend, people=people),
        CAPTION + " Filled squares and circles indicate affected individuals.",
    )

    assert [p["status"] for p in read["families"][0]["individuals"]] == [
        "affected",
        "unaffected",
    ]


def test_words_for_the_same_fill_match_but_shades_do_not():
    legend = {
        **LEGEND,
        "entries": [
            {"symbol": "Solid symbols", "meaning": "LQTS", "category": "affected"},
            {"symbol": "White symbols", "meaning": "healthy", "category": "unaffected"},
            {"symbol": "Shaded symbols", "meaning": "borderline", "category": "other"},
        ],
    }
    people = [
        _person("II-1", "affected", "carrier", "+", symbol="filled square"),
        _person("II-2", "unaffected", "carrier", "+", symbol="open circle"),
        _person("II-3", "affected", "carrier", "+", symbol="shaded square"),
        _person("II-4", "unaffected", "carrier", "+", symbol="open square, black dot"),
    ]

    family = normalize_pedigree_read(_raw_read(legend=legend, people=people), CAPTION)[
        "families"
    ][0]

    assert [p["status"] for p in family["individuals"]] == [
        "affected",
        "unaffected",
        "uncertain",
        "unaffected",
    ]


def test_the_scout_chain_no_longer_runs_pedigrees():
    """Exactly one way the lane runs: the figure recovery layer."""
    from harvesting.orchestrator import PMCHarvester
    from pipeline import pedigree_extractor

    for name in (
        "_run_pedigree_extraction",
        "run_post_processing",
        "batch_pedigree_extraction",
        "_has_pedigree_indicators",
    ):
        assert not hasattr(PMCHarvester, name), name
    assert not hasattr(pedigree_extractor.PedigreeExtractor, "summarize_for_extraction")
    assert not hasattr(
        pedigree_extractor.PedigreeExtractor, "process_figures_directory"
    )


def test_extract_pedigrees_is_off_by_default(monkeypatch):
    """A default-on paid vision lane needs a scored run first."""
    from config.settings import Settings

    monkeypatch.delenv("EXTRACT_PEDIGREES", raising=False)
    monkeypatch.setenv("NCBI_EMAIL", "test@example.org")
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key")

    assert Settings(_env_file=None).extract_pedigrees is False


# ------------------------------------------------------------- figure pass


def _make_db(path: Path, layer: str = "llm_text") -> Path:
    create_database_schema(path)
    con = sqlite3.connect(path)
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES (?, ?)", (PMID, GENE))
    con.execute(
        "INSERT INTO variants (variant_id, gene_symbol, cdna_notation, protein_notation) "
        "VALUES (1, ?, 'c.1810G>A', 'p.G604S')",
        (GENE,),
    )
    con.execute(
        "INSERT INTO variant_papers (variant_id, pmid, source_location, "
        "additional_notes, key_quotes, source_layer, observed_source_layers) "
        "VALUES (1, ?, 'Results', 'Parsed via deterministic table parser', '[]', ?, ?)",
        (PMID, layer, layer),
    )
    con.commit()
    con.close()
    return path


def _make_harvest(root: Path, images: dict[str, tuple[bytes, str]]) -> Path:
    """``images``: filename -> (bytes, caption); captions bound by URL."""
    fig_dir = root / f"{PMID}_figures"
    fig_dir.mkdir(parents=True)
    sidecar = []
    for name, (payload, caption) in images.items():
        (fig_dir / name).write_bytes(payload)
        sidecar.append(
            {"filename": name, "binding": "url", "title": "", "text": caption}
        )
    (fig_dir / "captions.json").write_text(json.dumps(sidecar))
    return root


class _FakeReader:
    """Stands in for the variant reader's per-image vision call."""

    def __init__(self):
        self.read = []

    def __call__(self, image_path, gene, model, *, pmid=""):
        self.read.append(Path(image_path).name)
        return figure_reader.FigureReadResult(
            image_path=str(image_path),
            variants=[{"protein": "p.G604S", "context": "topology diagram"}],
        )


def _fake_pedigree_extractor(monkeypatch, reads):
    """Install a pedigree reader that returns ``reads[image name]`` as raw JSON."""
    calls = []

    class FakePedigreeExtractor:
        def __init__(self, model=None, *, gene=None, pmid=None):
            calls.append(("init", gene, pmid))
            self.last_failure = None

        def extract_pedigree(self, image_path, caption=None):
            calls.append(("read", Path(image_path).name))
            return normalize_pedigree_read(reads[Path(image_path).name], caption)

    monkeypatch.setattr(figure_pass, "PedigreeExtractor", FakePedigreeExtractor)
    return calls


def _args(pmc_dir: Path, out: Path, db: Path | None, *, pedigrees: bool):
    return SimpleNamespace(
        gene=GENE,
        pmc_dir=str(pmc_dir),
        out=str(out),
        pmid=None,
        pmid_file=None,
        missing_csv=None,
        auto_pmids=True,
        force=False,
        db=str(db) if db else None,
        model="fixture/vision",
        max_images=None,
        pedigrees=pedigrees,
    )


TOPOLOGY = "Figure 2. Channel topology showing the location of the mutation."


def test_setting_off_leaves_the_figure_pass_unchanged(tmp_path, monkeypatch):
    harvest = _make_harvest(
        tmp_path / "pmc",
        {"fig1.png": (b"ped", CAPTION), "fig2.png": (b"topo", TOPOLOGY)},
    )
    reader = _FakeReader()
    monkeypatch.setattr(figure_reader, "_read_one", reader)
    calls = _fake_pedigree_extractor(monkeypatch, {})

    assert figure_pass.run(_args(harvest, tmp_path / "out", None, pedigrees=False)) == 0

    # The pedigree-captioned image still goes to the variant reader; the
    # pedigree reader is never constructed.
    assert reader.read == ["fig1.png", "fig2.png"]
    assert calls == []
    expected = figure_reader.read_figures_for_pmid(
        PMID, GENE, harvest, model="fixture/vision"
    )
    assert (tmp_path / "out" / f"{PMID}.json").read_text() == json.dumps(
        expected.to_dict(), indent=2
    )
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert list(summary) == [
        "gene",
        "pmc_dir",
        "model",
        "pmids",
        "cached_pmids",
        "total_variants",
        "total_db_added",
    ]
    assert list(summary["pmids"][0]) == [
        "pmid",
        "figures",
        "variants",
        "db_added",
        "cached",
    ]


def test_run_figures_passes_the_lane_flag_only_when_enabled(tmp_path, monkeypatch):
    seen = []

    def fake_run(cmd, capture_output, text):
        seen.append(cmd)
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(run_all_layers.subprocess, "run", fake_run)
    harvest = tmp_path / "pmc"
    harvest.mkdir()
    for enabled in (False, True):
        monkeypatch.setattr(
            run_all_layers, "_pedigree_lane_enabled", lambda e=enabled: e
        )
        run_all_layers.run_figures(GENE, tmp_path / "g.db", harvest, tmp_path / "out")

    off, on = seen
    assert off == [
        sys.executable,
        str(REPO_ROOT / "scripts" / "extract_figure_variants.py"),
        "--gene",
        GENE,
        "--pmc-dir",
        str(harvest),
        "--auto-pmids",
        "--out",
        str(tmp_path / "out"),
        "--db",
        str(tmp_path / "g.db"),
    ]
    assert on == off + ["--pedigrees"]


def test_pedigree_captioned_images_go_to_the_roster_reader(tmp_path, monkeypatch):
    db = _make_db(tmp_path / "run.db")
    harvest = _make_harvest(
        tmp_path / "pmc",
        {"fig1.png": (b"ped", CAPTION), "fig2.png": (b"topo", TOPOLOGY)},
    )
    reader = _FakeReader()
    monkeypatch.setattr(figure_reader, "_read_one", reader)
    calls = _fake_pedigree_extractor(monkeypatch, {"fig1.png": _raw_read()})

    assert figure_pass.run(_args(harvest, tmp_path / "out", db, pedigrees=True)) == 0

    assert reader.read == ["fig2.png"]
    assert ("read", "fig1.png") in calls
    report = json.loads((tmp_path / "out" / f"{PMID}.json").read_text())
    assert report["per_figure"][0]["skipped"] == "pedigree_lane:pedigree"
    roster_image = report["pedigree_lane"]["images"][0]
    assert roster_image["legend"]["captured"] is True
    assert roster_image["families"][0]["counts"]["carriers"] == 4

    con = sqlite3.connect(db)
    notes = json.loads(
        con.execute(
            "SELECT additional_notes FROM variant_papers WHERE variant_id=1"
        ).fetchone()[0]
    )
    variants = con.execute("SELECT COUNT(*) FROM variants").fetchone()[0]
    con.close()
    roster = notes[PEDIGREE_NOTE_KEY]
    assert roster["counts"] == {
        "carriers": 4,
        "affected": 2,
        "unaffected": 1,
        "uncertain": 1,
    }
    family = roster["families"][0]
    assert family["image"] == "fig1.png" and family["panel"] == "A"
    assert family["legend"]["text"] == LEGEND["text"]
    assert notes["prior_notes"] == "Parsed via deterministic table parser"
    assert variants == 1
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["total_pedigree_variants_written"] == 1


@pytest.mark.parametrize(
    "labels,layer,outcome",
    [
        (("A614V",), "llm_text", "variant_not_in_text_or_tables"),
        (("G604S",), "clinvar", "variant_not_in_text_or_tables"),
        (("G604S",), "figure", "variant_not_in_text_or_tables"),
    ],
)
def test_a_figure_never_supplies_or_creates_a_variant(
    tmp_path, monkeypatch, labels, layer, outcome
):
    db = _make_db(tmp_path / "run.db", layer=layer)
    harvest = _make_harvest(tmp_path / "pmc", {"fig1.png": (b"ped", "Pedigree.")})
    monkeypatch.setattr(figure_reader, "_read_one", _FakeReader())
    _fake_pedigree_extractor(monkeypatch, {"fig1.png": _raw_read(labels=labels)})

    figure_pass.run(_args(harvest, tmp_path / "out", db, pedigrees=True))

    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert [f["outcome"] for f in summary["pmids"][0]["pedigree_families"]] == [outcome]
    con = sqlite3.connect(db)
    notes = con.execute("SELECT additional_notes FROM variant_papers").fetchone()[0]
    count = con.execute("SELECT COUNT(*) FROM variants").fetchone()[0]
    con.close()
    assert PEDIGREE_NOTE_KEY not in notes and count == 1
    assert apply_count_repair(db, source_for_pmid=lambda _: "")["rows_changed"] == 0


def test_repeated_image_and_family_are_counted_once(tmp_path, monkeypatch):
    db = _make_db(tmp_path / "run.db")
    harvest = _make_harvest(
        tmp_path / "pmc",
        {
            "fig1.png": (b"same-bytes", CAPTION),
            "fig1_large.png": (b"same-bytes", CAPTION),
            "fig3.png": (b"other-render", "Figure 3. Pedigree of family 1 again."),
        },
    )
    monkeypatch.setattr(figure_reader, "_read_one", _FakeReader())
    calls = _fake_pedigree_extractor(
        monkeypatch,
        {"fig1.png": _raw_read(), "fig3.png": _raw_read(family="Fam. 1")},
    )

    figure_pass.run(_args(harvest, tmp_path / "out", db, pedigrees=True))

    assert [c for c in calls if c[0] == "read"] == [
        ("read", "fig1.png"),
        ("read", "fig3.png"),
    ]
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    outcomes = [f["outcome"] for f in summary["pmids"][0]["pedigree_families"]]
    assert outcomes == ["bound", "duplicate_family"]
    con = sqlite3.connect(db)
    notes = json.loads(
        con.execute("SELECT additional_notes FROM variant_papers").fetchone()[0]
    )
    con.close()
    assert notes[PEDIGREE_NOTE_KEY]["counts"]["carriers"] == 4


def test_an_unreadable_copy_does_not_hide_a_readable_one(tmp_path, monkeypatch):
    """A read with no genotype-positive person must not claim the family."""
    db = _make_db(tmp_path / "run.db")
    harvest = _make_harvest(
        tmp_path / "pmc",
        {
            "fig1_thumb.png": (b"thumb", CAPTION),
            "fig1_full.png": (b"full", CAPTION),
        },
    )
    monkeypatch.setattr(figure_reader, "_read_one", _FakeReader())
    untyped = [{**p, "genotype": "untested_or_unknown"} for p in FAMILY_PEOPLE]
    _fake_pedigree_extractor(
        monkeypatch,
        {
            "fig1_thumb.png": _raw_read(people=untyped, labels=("KCNH2 G604S",)),
            "fig1_full.png": _raw_read(labels=("KCNH2 G604S",)),
        },
    )

    figure_pass.run(_args(harvest, tmp_path / "out", db, pedigrees=True))

    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    outcomes = {
        f["image"]: f["outcome"] for f in summary["pmids"][0]["pedigree_families"]
    }
    assert outcomes == {
        "fig1_thumb.png": "no_genotyped_carrier",
        "fig1_full.png": "bound",
    }
    con = sqlite3.connect(db)
    notes = json.loads(
        con.execute("SELECT additional_notes FROM variant_papers").fetchone()[0]
    )
    con.close()
    assert notes[PEDIGREE_NOTE_KEY]["counts"]["carriers"] == 4


def test_no_pedigree_captioned_figure_is_zero_work(tmp_path, monkeypatch):
    db = _make_db(tmp_path / "run.db")
    harvest = _make_harvest(tmp_path / "pmc", {"fig2.png": (b"topo", TOPOLOGY)})
    monkeypatch.setattr(figure_reader, "_read_one", _FakeReader())
    calls = _fake_pedigree_extractor(monkeypatch, {})

    assert figure_pass.run(_args(harvest, tmp_path / "out", db, pedigrees=True)) == 0
    assert calls == []


def _pedigree_record(caption, labels=()):
    """One read pedigree image whose single family prints ``labels``."""
    return {
        "image": "fig1.png",
        "caption": caption,
        "sha256": "x",
        "error": None,
        "duplicate_of": None,
        **normalize_pedigree_read(_raw_read(labels=labels), caption),
    }


#: The paper's text or tables carry only p.G604S, with or without its cDNA.
PROTEIN_ONLY = [{"variant_id": 1, "notations": ["p.G604S"]}]
BOTH_NOTATIONS = [{"variant_id": 1, "notations": ["p.G604S", "c.1810G>A"]}]


@pytest.mark.parametrize(
    "caption,labels,candidates,outcome",
    [
        # Another variant named beside p.G604S, absent from the text and tables.
        ("Figure 1. Pedigrees carrying G604S and A614V.", (), PROTEIN_ONLY, "another"),
        ("Figure 1. Pedigree.", ("G604S", "A614V"), PROTEIN_ONLY, "another"),
        # Another allele at the same codon.
        ("Figure 1. Pedigree: p.G604S and c.1810G>T.", (), PROTEIN_ONLY, "another"),
        # A printed label that names nothing readable.
        ("Figure 1. Pedigree.", ("G604S", "mutation 2"), PROTEIN_ONLY, "another"),
        # A cDNA the stored variant lacks binds only when written as its alias.
        ("Figure 1. Pedigree.", ("G604S", "c.1810G>A"), PROTEIN_ONLY, "another"),
        ("Figure 1. Family 1, c.1810G>A (p.G604S).", (), PROTEIN_ONLY, "bound"),
        ("Figure 1. Pedigree.", ("G604S", "c.1810G>A"), BOTH_NOTATIONS, "bound"),
        (
            "Figure 1. Pedigree of family 1 carrying KCNH2 p.G604S.",
            (),
            PROTEIN_ONLY,
            "bound",
        ),
        ("Figure 1. Pedigree.", ("G604S/+",), PROTEIN_ONLY, "bound"),
    ],
)
def test_a_family_binds_only_when_every_variant_named_is_that_variant(
    caption, labels, candidates, outcome
):
    bindings, rosters = figure_pass.bind_pedigree_families(
        [_pedigree_record(caption, labels)], candidates, GENE
    )

    expected = "bound" if outcome == "bound" else "another_variant_named"
    assert [binding["outcome"] for binding in bindings] == [expected]
    assert bool(rosters) is (outcome == "bound")


def test_a_caption_scan_that_does_not_complete_binds_nothing(monkeypatch):
    from utils import variant_scanner

    monkeypatch.setattr(variant_scanner, "_scan_in_subprocess", _scan_times_out)

    bindings, rosters = figure_pass.bind_pedigree_families(
        [_pedigree_record(CAPTION)], PROTEIN_ONLY, GENE
    )

    assert [binding["outcome"] for binding in bindings] == ["no_variant_named"]
    assert rosters == {}


@pytest.mark.parametrize("first,second", [(True, False), (False, True)])
def test_a_cached_report_is_reused_when_the_lane_routes_no_image(
    tmp_path, monkeypatch, first, second
):
    """Flipping the lane re-reads nothing for a paper with no pedigree figure."""
    harvest = _make_harvest(tmp_path / "pmc", {"fig2.png": (b"topo", TOPOLOGY)})
    reader = _FakeReader()
    monkeypatch.setattr(figure_reader, "_read_one", reader)
    calls = _fake_pedigree_extractor(monkeypatch, {})
    out = tmp_path / "out"

    figure_pass.run(_args(harvest, out, None, pedigrees=first))
    figure_pass.run(_args(harvest, out, None, pedigrees=second))

    assert reader.read == ["fig2.png"]
    assert calls == []
    summary = json.loads((out / "summary.json").read_text())
    assert summary["cached_pmids"] == 1
    assert summary["pmids"][0]["cached"] is True


@pytest.mark.parametrize("first,second", [(True, False), (False, True)])
def test_a_cached_report_is_re_read_when_the_lane_routes_an_image(
    tmp_path, monkeypatch, first, second
):
    harvest = _make_harvest(
        tmp_path / "pmc",
        {"fig1.png": (b"ped", CAPTION), "fig2.png": (b"topo", TOPOLOGY)},
    )
    reader = _FakeReader()
    monkeypatch.setattr(figure_reader, "_read_one", reader)
    _fake_pedigree_extractor(monkeypatch, {"fig1.png": _raw_read()})
    out = tmp_path / "out"

    figure_pass.run(_args(harvest, out, None, pedigrees=first))
    reads_before = len(reader.read)
    figure_pass.run(_args(harvest, out, None, pedigrees=second))

    assert len(reader.read) > reads_before
    summary = json.loads((out / "summary.json").read_text())
    assert summary["cached_pmids"] == 0


def test_rosters_cached_under_older_roster_rules_are_read_again(tmp_path, monkeypatch):
    """Cached people carry the old carrier and status calls and cannot be recounted."""
    db = _make_db(tmp_path / "run.db")
    harvest = _make_harvest(tmp_path / "pmc", {"fig1.png": (b"ped", CAPTION)})
    monkeypatch.setattr(figure_reader, "_read_one", _FakeReader())
    calls = _fake_pedigree_extractor(monkeypatch, {"fig1.png": _raw_read()})
    out = tmp_path / "out"

    figure_pass.run(_args(harvest, out, db, pedigrees=True))
    report_file = out / f"{PMID}.json"
    report = json.loads(report_file.read_text())
    assert report["pedigree_lane"]["roster_version"] == (
        figure_pass.PEDIGREE_ROSTER_VERSION
    )
    figure_pass.run(_args(harvest, out, db, pedigrees=True))
    reads = [call for call in calls if call[0] == "read"]
    assert len(reads) == 1

    del report["pedigree_lane"]["roster_version"]
    report_file.write_text(json.dumps(report))
    figure_pass.run(_args(harvest, out, db, pedigrees=True))

    assert len([call for call in calls if call[0] == "read"]) == 2
    summary = json.loads((out / "summary.json").read_text())
    assert summary["cached_pmids"] == 0
    assert summary["total_pedigree_variants_written"] == 1


# ------------------------------------------------------- empty figure workload


def _child(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "extract_figure_variants.py"),
            *args,
        ],
        capture_output=True,
        text=True,
        cwd=str(REPO_ROOT),
    )


@pytest.mark.parametrize("lane", [[], ["--pedigrees"]])
def test_child_exits_zero_on_a_harvest_with_no_figure_images(tmp_path, lane):
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    (harvest / f"{PMID}_FULL_CONTEXT.md").write_text("# Text only\n")

    result = _child(
        "--gene",
        GENE,
        "--pmc-dir",
        str(harvest),
        "--auto-pmids",
        "--out",
        str(tmp_path / "out"),
        *lane,
    )

    assert result.returncode == 0, result.stderr
    assert "No eligible figure images" in result.stderr
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["pmids"] == [] and summary["total_db_added"] == 0


def test_child_still_fails_on_bad_arguments(tmp_path):
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    no_source = _child(
        "--gene", GENE, "--pmc-dir", str(harvest), "--out", str(tmp_path)
    )
    unreadable = _child(
        "--gene",
        GENE,
        "--pmc-dir",
        str(harvest),
        "--out",
        str(tmp_path),
        "--pmid-file",
        str(tmp_path / "missing.txt"),
    )
    assert no_source.returncode != 0
    assert unreadable.returncode != 0


def test_driver_records_no_failure_for_an_empty_figure_workload(tmp_path, monkeypatch):
    db = tmp_path / "GENE.db"
    db.write_bytes(b"")
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    real_run = subprocess.run

    def run_children(cmd, capture_output, text):
        assert cmd[1].endswith("extract_figure_variants.py")
        return real_run(
            cmd, capture_output=capture_output, text=text, cwd=str(REPO_ROOT)
        )

    monkeypatch.setattr(run_all_layers.subprocess, "run", run_children)
    monkeypatch.setattr(run_all_layers, "_pedigree_lane_enabled", lambda: False)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_all_layers.py",
            "--gene",
            GENE,
            "--db",
            str(db),
            "--pmc-dir",
            str(harvest),
            "--outdir",
            str(tmp_path / "layers"),
            "--skip",
            "clinvar",
            "--skip",
            "pubtator",
        ],
    )

    assert run_all_layers.main() == 0
    summary = json.loads((tmp_path / "layers" / "progression.json").read_text())
    assert summary["failures"] == []
    assert summary["progression"][-1] == {"layer": "3_figures", "figures_added": 0}


# ------------------------------------------------------ corroboration audit


def _roster_db(tmp_path, *, raw=None, stored=None, reader_notes=None, layer="llm_text"):
    """A run DB whose variant carries a pedigree roster written by the figure pass."""
    db = _make_db(tmp_path / "run.db", layer=layer)
    records = [
        {
            "image": "fig1.png",
            "caption": CAPTION,
            "sha256": "x",
            "error": None,
            "duplicate_of": None,
            **normalize_pedigree_read(raw or _raw_read(), CAPTION),
        }
    ]
    _, written = figure_pass.ingest_pedigree_reads(PMID, GENE, records, db)
    assert written == 1
    con = sqlite3.connect(db)
    if reader_notes is not None:
        notes = json.loads(
            con.execute("SELECT additional_notes FROM variant_papers").fetchone()[0]
        )
        notes.update(reader_notes)
        con.execute(
            "UPDATE variant_papers SET additional_notes=?, observed_source_layers=?",
            (json.dumps(notes), f"{layer},figure"),
        )
    if stored:
        con.execute(
            "INSERT INTO penetrance_data (variant_id, pmid, total_carriers_observed, "
            "affected_count, unaffected_count) VALUES (1, ?, ?, ?, ?)",
            (
                PMID,
                stored.get("carriers"),
                stored.get("affected"),
                stored.get("unaffected"),
            ),
        )
    con.commit()
    con.close()
    return db


def _reader_db(tmp_path):
    """A run DB whose variant carries only the figure reader's own split.

    This is the figure fill a default run makes: the pedigree lane is off, so
    no roster exists.
    """
    db = _make_db(tmp_path / "run.db", layer="figure")
    con = sqlite3.connect(db)
    con.execute(
        "UPDATE variant_papers SET additional_notes=?",
        (
            json.dumps(
                {"carriers": 4, "affected": 2, "unaffected": 1, "context": "pedigree"}
            ),
        ),
    )
    con.commit()
    con.close()
    return db


def _state(db):
    con = sqlite3.connect(db)
    counts = con.execute(
        "SELECT total_carriers_observed, affected_count, unaffected_count, "
        "field_trust, trust_reasons FROM penetrance_data"
    ).fetchone()
    provenance = json.loads(
        con.execute("SELECT count_provenance FROM variant_papers").fetchone()[0] or "{}"
    )
    con.close()
    return counts, provenance


def _trust_without_audit_records(db):
    """Re-run the trust gate after deleting every ``*_corroboration`` record."""
    con = sqlite3.connect(db)
    provenance = json.loads(
        con.execute("SELECT count_provenance FROM variant_papers").fetchone()[0]
    )
    con.execute(
        "UPDATE variant_papers SET count_provenance=?",
        (
            json.dumps(
                {
                    key: value
                    for key, value in provenance.items()
                    if not key.endswith("_corroboration")
                }
            ),
        ),
    )
    con.commit()
    con.close()
    apply_trust_gate(db)
    (_, _, _, field_trust, reasons), _ = _state(db)
    return json.loads(field_trust), json.loads(reasons)


TABLE_TEXT = (
    "# Results\n\n"
    "| Variant | Carriers | Affected | Unaffected |\n"
    "|---|---|---|---|\n"
    "| p.G604S | 4 | 2 | 1 |\n"
)
CARRIER_SENTENCE = "# Results\n\nWe identified four carriers of p.G604S.\n"


def test_rule_a_a_table_cell_corroborates_each_field(tmp_path):
    db = _roster_db(tmp_path)

    summary = apply_count_repair(
        db, source_for_pmid=lambda pmid: TABLE_TEXT, promote_corroborated=True
    )
    apply_trust_gate(db, figure_promotion=True)

    (carriers, affected, unaffected, field_trust, _), provenance = _state(db)
    assert (carriers, affected, unaffected) == (4, 2, 1)
    assert summary["pedigree_fields_adopted"] == 3
    assert summary["figure_count_promotion"] is True
    assert summary["figure_fields_audited"] == 3
    assert summary["figure_fields_corroborated"] == 3
    assert summary["figure_fields_promoted"] == 3
    for field in ("carriers", "affected", "unaffected"):
        record = provenance[f"{field}_corroboration"]
        assert provenance[f"{field}_source"] == FIGURE_CORROBORATED_SOURCE
        assert record["rule"] == RULE_SAME_COUNT_IN_TEXT
        assert record["source_kind"] == "table_row"
        assert "p.G604S | 4 | 2 | 1" in record["quote"]
    assert set(json.loads(field_trust).values()) == {"trusted"}


def test_rule_b_a_closed_partition_rests_on_the_text_carrier_total(tmp_path):
    db = _roster_db(tmp_path)

    apply_count_repair(
        db, source_for_pmid=lambda pmid: CARRIER_SENTENCE, promote_corroborated=True
    )

    _, provenance = _state(db)
    assert provenance["carriers_corroboration"]["rule"] == RULE_SAME_COUNT_IN_TEXT
    for field in ("affected", "unaffected"):
        record = provenance[f"{field}_corroboration"]
        assert provenance[f"{field}_source"] == FIGURE_CORROBORATED_SOURCE
        assert record["rule"] == RULE_PEDIGREE_PARTITION
        assert record["partition"] == {
            "carriers": 4,
            "affected": 2,
            "unaffected": 1,
            "uncertain": 1,
        }
        assert "four carriers of p.G604S" in record["quote"]


def test_a_matching_carrier_total_alone_corroborates_carriers_only(tmp_path):
    """The figure reader's split has no roster, so rule (b) cannot apply."""
    db = _reader_db(tmp_path)

    apply_count_repair(
        db, source_for_pmid=lambda pmid: CARRIER_SENTENCE, promote_corroborated=True
    )
    apply_trust_gate(db, figure_promotion=True)

    (_, _, _, field_trust, reasons), provenance = _state(db)
    assert provenance["carriers_source"] == FIGURE_CORROBORATED_SOURCE
    assert provenance["affected_source"] == FIGURE_REPAIR_SOURCE
    assert provenance["unaffected_source"] == FIGURE_REPAIR_SOURCE
    assert json.loads(field_trust) == {
        "total_carriers": "trusted",
        "affected": "quarantine",
        "unaffected": "quarantine",
        "uncertain": "trusted",
    }
    assert "figure_count_unverified:affected" in json.loads(reasons)


@pytest.mark.parametrize(
    "make_db", [_reader_db, _roster_db], ids=["figure_reader", "pedigree_roster"]
)
def test_promotion_is_opt_in_and_the_audit_is_always_recorded(tmp_path, make_db):
    """Same inputs: off keeps today's labels and masks; on relabels and promotes."""
    states = {}
    for promote in (None, False, True):
        root = tmp_path / str(promote)
        root.mkdir()
        db = make_db(root)
        summary = apply_count_repair(
            db, source_for_pmid=lambda pmid: TABLE_TEXT, promote_corroborated=promote
        )
        apply_trust_gate(db, figure_promotion=promote)
        (_, _, _, field_trust, reasons), provenance = _state(db)
        states[promote] = (
            summary,
            json.loads(field_trust),
            json.loads(reasons),
            provenance,
            db,
        )

    for promote in (None, False):
        summary, field_trust, reasons, provenance, db = states[promote]
        assert summary["figure_count_promotion"] is False
        assert summary["figure_fields_audited"] == 3
        assert summary["figure_fields_corroborated"] == 3
        assert summary["figure_fields_promoted"] == 0
        for field in ("carriers", "affected", "unaffected"):
            assert provenance[f"{field}_source"] == FIGURE_REPAIR_SOURCE
            assert provenance[f"{field}_corroboration"]["status"] == "corroborated"
        # The trusted projection is what it was before the audit existed.
        assert field_trust == {
            "total_carriers": "quarantine",
            "affected": "quarantine",
            "unaffected": "quarantine",
            "uncertain": "trusted",
        }
        assert reasons == [
            "figure_count_unverified:affected",
            "figure_count_unverified:total_carriers",
            "figure_count_unverified:unaffected",
        ]
        # The stored records change nothing while every label is the old one.
        assert _trust_without_audit_records(db) == (field_trust, reasons)

    summary, field_trust, reasons, provenance, _ = states[True]
    assert summary["figure_fields_promoted"] == 3
    assert {
        provenance[f"{f}_source"] for f in ("carriers", "affected", "unaffected")
    } == {FIGURE_CORROBORATED_SOURCE}
    assert set(field_trust.values()) == {"trusted"} and reasons == []
    assert {
        f: provenance[f"{f}_corroboration"]
        for f in ("carriers", "affected", "unaffected")
    } == {
        f: states[False][3][f"{f}_corroboration"]
        for f in ("carriers", "affected", "unaffected")
    }


@pytest.mark.parametrize("promote", [False, True])
def test_an_audit_failure_never_blocks_the_fill(tmp_path, promote):
    """The audit only picks a label: if it fails, the fill still lands, masked."""
    db = _reader_db(tmp_path)

    def unreadable(pmid):
        raise RuntimeError("source store unavailable")

    summary = apply_count_repair(
        db, source_for_pmid=unreadable, promote_corroborated=promote
    )
    apply_trust_gate(db)

    (carriers, affected, unaffected, field_trust, _), provenance = _state(db)
    assert (carriers, affected, unaffected) == (4, 2, 1)
    assert summary["figure_fields_audited"] == 3
    assert summary["figure_fields_corroborated"] == 0
    assert summary["figure_fields_promoted"] == 0
    for field in ("carriers", "affected", "unaffected"):
        assert provenance[f"{field}_source"] == FIGURE_REPAIR_SOURCE
        record = provenance[f"{field}_corroboration"]
        assert record["status"] == "uncorroborated"
        assert "RuntimeError: source store unavailable" in record["reason"]
    assert json.loads(field_trust)["affected"] == "quarantine"


def test_the_promotion_setting_defaults_off_and_its_variable_turns_it_on(
    tmp_path, monkeypatch
):
    """``FIGURE_COUNT_PROMOTION_ENABLED`` reaches Step 3.45 through Settings."""
    from config.settings import Settings, get_settings

    monkeypatch.delenv("FIGURE_COUNT_PROMOTION_ENABLED", raising=False)
    assert Settings(_env_file=None).figure_count_promotion_enabled is False
    for value in ("", "true"):
        if value:
            monkeypatch.setenv("FIGURE_COUNT_PROMOTION_ENABLED", value)
        get_settings.cache_clear()
        root = tmp_path / (value or "unset")
        root.mkdir()
        db = _reader_db(root)

        summary = apply_count_repair(db, source_for_pmid=lambda pmid: TABLE_TEXT)

        assert summary["figure_count_promotion"] is bool(value)
        assert summary["figure_fields_promoted"] == (3 if value else 0)
        assert _state(db)[1]["carriers_source"] == (
            FIGURE_CORROBORATED_SOURCE if value else FIGURE_REPAIR_SOURCE
        )
    get_settings.cache_clear()


def test_step_3_45_logs_the_promotion_flag_and_audit_counts(tmp_path, caplog):
    import cli.gvf_run as gvf_run

    db = _reader_db(tmp_path)
    (tmp_path / "pmc_fulltext").mkdir()
    (tmp_path / "pmc_fulltext" / f"{PMID}_FULL_CONTEXT.md").write_text(TABLE_TEXT)

    with caplog.at_level(logging.INFO, logger="gvf_run"):
        summary = gvf_run.step_count_repair(db=db, rules={"adopt_figure_counts"})

    assert summary["figure_count_promotion"] is False
    messages = [r.getMessage() for r in caplog.records if r.name == "gvf_run"]
    assert any(
        "corroboration audit: 3 audited, 3 corroborated, 0 promoted "
        "(promotion off)" in message
        for message in messages
    ), messages


def test_promotion_follows_the_setting_and_is_off_without_it(monkeypatch):
    import config.settings as settings_module
    from pipeline import count_repair

    monkeypatch.setattr(settings_module, "get_settings", lambda: SimpleNamespace())
    assert count_repair.figure_count_promotion_enabled() is False
    monkeypatch.setattr(
        settings_module,
        "get_settings",
        lambda: SimpleNamespace(figure_count_promotion_enabled=True),
    )
    assert count_repair.figure_count_promotion_enabled() is True

    def unreadable():
        raise ValueError("settings cannot be built")

    monkeypatch.setattr(settings_module, "get_settings", unreadable)
    monkeypatch.delenv("FIGURE_COUNT_PROMOTION_ENABLED", raising=False)
    assert count_repair.figure_count_promotion_enabled() is False
    monkeypatch.setenv("FIGURE_COUNT_PROMOTION_ENABLED", "true")
    assert count_repair.figure_count_promotion_enabled() is True


def test_a_vision_read_of_the_figure_is_not_corroboration(tmp_path):
    """OCR'd figure text counts for nothing, even past a heading of its own."""
    db = _roster_db(tmp_path)
    ocr_only = (
        "# Results\n\nThe variant segregated with disease.\n\n"
        "## FIGURE IMAGE TEXT\n\n### Figure Image 1: fig1.png\n\n" + TABLE_TEXT
    )

    summary = apply_count_repair(db, source_for_pmid=lambda pmid: ocr_only)
    apply_trust_gate(db)

    (_, _, _, field_trust, _), provenance = _state(db)
    assert summary["figure_fields_corroborated"] == 0
    assert {
        provenance[f"{f}_source"] for f in ("carriers", "affected", "unaffected")
    } == {FIGURE_REPAIR_SOURCE}
    assert provenance["affected_corroboration"]["status"] == "uncorroborated"
    assert set(json.loads(field_trust).values()) == {"quarantine", "trusted"}
    assert json.loads(field_trust)["affected"] == "quarantine"


def test_no_source_text_leaves_the_fill_masked(tmp_path):
    db = _roster_db(tmp_path)

    apply_count_repair(db, source_for_pmid=lambda pmid: None)

    # The pedigree's own caption is still read, and states no count.
    _, provenance = _state(db)
    assert provenance["carriers_source"] == FIGURE_REPAIR_SOURCE
    assert provenance["carriers_corroboration"]["status"] == "uncorroborated"

    reader_db = _make_db(tmp_path / "reader.db", layer="figure")
    con = sqlite3.connect(reader_db)
    con.execute(
        "UPDATE variant_papers SET additional_notes=?",
        (json.dumps({"carriers": 4, "context": "pedigree"}),),
    )
    con.commit()
    con.close()
    apply_count_repair(reader_db, source_for_pmid=lambda pmid: None)
    assert (
        _state(reader_db)[1]["carriers_corroboration"]["reason"]
        == "no non-figure source text available"
    )


def test_default_source_is_the_run_directory_text(tmp_path):
    db = _roster_db(tmp_path)
    (tmp_path / "pmc_fulltext").mkdir()
    (tmp_path / "pmc_fulltext" / f"{PMID}_FULL_CONTEXT.md").write_text(TABLE_TEXT)

    assert apply_count_repair(db)["figure_fields_corroborated"] == 3


def test_a_roster_for_another_cohort_is_not_adopted(tmp_path):
    db = _roster_db(tmp_path, stored={"carriers": 6})

    summary = apply_count_repair(db, source_for_pmid=lambda pmid: TABLE_TEXT)

    assert summary["rows_changed"] == 0
    assert summary["figure_lane_conflicts"] == 1
    assert _state(db)[0][:3] == (6, None, None)


def test_reader_counts_that_disagree_with_the_roster_adopt_neither(tmp_path):
    db = _roster_db(
        tmp_path, reader_notes={"carriers": 13, "affected": 5, "context": "pedigree"}
    )

    summary = apply_count_repair(db, source_for_pmid=lambda pmid: TABLE_TEXT)

    assert summary["rows_changed"] == 0
    assert summary["figure_lane_conflicts"] == 1


def test_a_roster_that_no_longer_adds_up_is_ignored(tmp_path):
    db = _roster_db(tmp_path)
    con = sqlite3.connect(db)
    notes = json.loads(
        con.execute("SELECT additional_notes FROM variant_papers").fetchone()[0]
    )
    notes[PEDIGREE_NOTE_KEY]["counts"]["affected"] = 3
    con.execute("UPDATE variant_papers SET additional_notes=?", (json.dumps(notes),))
    con.commit()
    con.close()

    assert (
        apply_count_repair(db, source_for_pmid=lambda pmid: TABLE_TEXT)["rows_changed"]
        == 0
    )


def test_a_roster_counted_under_older_roster_rules_is_not_adopted(tmp_path):
    """Its people's carrier and status calls predate the current rules."""
    db = _roster_db(tmp_path)
    con = sqlite3.connect(db)
    notes = json.loads(
        con.execute("SELECT additional_notes FROM variant_papers").fetchone()[0]
    )
    assert notes[PEDIGREE_NOTE_KEY]["version"] == figure_pass.PEDIGREE_ROSTER_VERSION
    notes[PEDIGREE_NOTE_KEY]["version"] = "pedigree-roster-v1"
    con.execute("UPDATE variant_papers SET additional_notes=?", (json.dumps(notes),))
    con.commit()
    con.close()

    summary = apply_count_repair(db, source_for_pmid=lambda pmid: TABLE_TEXT)

    assert summary["rows_changed"] == 0
    assert summary["pedigree_fields_adopted"] == 0


def test_a_malformed_roster_costs_only_its_own_row(tmp_path):
    """One unreadable roster never stops Step 3.45 adopting the other rows."""
    db = _roster_db(tmp_path)
    con = sqlite3.connect(db)
    notes = json.loads(
        con.execute("SELECT additional_notes FROM variant_papers").fetchone()[0]
    )
    notes[PEDIGREE_NOTE_KEY]["families"][0]["status_categories"] = 3
    con.execute("UPDATE variant_papers SET additional_notes=?", (json.dumps(notes),))
    con.execute(
        "INSERT INTO variants (variant_id, gene_symbol, protein_notation) "
        "VALUES (2, ?, 'p.A614V')",
        (GENE,),
    )
    con.execute(
        "INSERT INTO variant_papers (variant_id, pmid, additional_notes, "
        "source_layer, observed_source_layers) VALUES (2, ?, ?, 'figure', 'figure')",
        (PMID, json.dumps({"carriers": 3, "context": "pedigree"})),
    )
    con.commit()
    con.close()

    summary = apply_count_repair(db, source_for_pmid=lambda pmid: None)

    con = sqlite3.connect(db)
    stored = dict(
        con.execute("SELECT variant_id, total_carriers_observed FROM penetrance_data")
    )
    con.close()
    assert summary["rows_changed"] == 1
    assert stored == {2: 3}


# --------------------------------------------- binding needs a complete scan

#: The statement gives p.G604S 2 carriers; its 4 belongs to p.A614V.
TWO_VARIANT_SENTENCE = (
    "# Results\n\nWe identified 4 carriers of p.A614V and 2 carriers of p.G604S.\n"
)
#: Variants as column headings with their counts in the row below: the 4 is
#: p.A614V's.
TRANSPOSED_TABLE = (
    "# Results\n\n| | p.A614V | p.G604S |\n|---|---|---|\n| Carriers | 4 | 2 |\n"
)
#: Another variant at the same residue: the 2 is p.G604D's.
SAME_RESIDUE_SENTENCE = (
    "# Results\n\nWe found 4 carriers of p.G604S and 2 carriers of p.G604D.\n"
)
#: Source label of the literal validator's own scan inside ``count_recovery``.
VALIDATOR_SCAN_SOURCE = "count_recovery_quote"


def _carrier_fill_db(tmp_path, carriers=4):
    """A run DB whose figure reader read ``carriers`` carriers of p.G604S."""
    db = _make_db(tmp_path / "run.db", layer="figure")
    con = sqlite3.connect(db)
    con.execute(
        "UPDATE variant_papers SET additional_notes=?",
        (json.dumps({"carriers": carriers, "context": "pedigree"}),),
    )
    con.commit()
    con.close()
    return db


def _scan_times_out(text, gene, source, budget_seconds):
    raise subprocess.TimeoutExpired(cmd="variant scan worker", timeout=budget_seconds)


@pytest.mark.parametrize(
    "text", [TWO_VARIANT_SENTENCE, TRANSPOSED_TABLE], ids=["sentence", "table"]
)
def test_an_incomplete_variant_scan_corroborates_nothing(tmp_path, monkeypatch, text):
    """A scan that timed out cannot show the statement names only this variant."""
    from utils import variant_scanner

    monkeypatch.setattr(variant_scanner, "_scan_in_subprocess", _scan_times_out)
    db = _carrier_fill_db(tmp_path)

    summary = apply_count_repair(
        db, source_for_pmid=lambda pmid: text, promote_corroborated=True
    )
    apply_trust_gate(db)

    (carriers, _, _, field_trust, _), provenance = _state(db)
    record = provenance["carriers_corroboration"]
    assert carriers == 4
    assert record["status"] == "uncorroborated"
    assert record["variant_scans"] == {"timed_out": 1}
    assert "incomplete variant scan" in record["reason"]
    assert provenance["carriers_source"] == FIGURE_REPAIR_SOURCE
    assert json.loads(field_trust)["total_carriers"] == "quarantine"
    assert summary["figure_fields_corroborated"] == 0
    assert summary["figure_fields_scan_incomplete"] == 1


@pytest.mark.parametrize("rescan", ["complete", "timed_out"])
@pytest.mark.parametrize(
    "text,carriers",
    [(TWO_VARIANT_SENTENCE, 4), (TRANSPOSED_TABLE, 4), (SAME_RESIDUE_SENTENCE, 2)],
    ids=["sentence", "table", "same_residue"],
)
def test_another_variants_count_is_not_corroboration(
    tmp_path, monkeypatch, in_process_variant_scanner, text, carriers, rescan
):
    """Rejected even when the literal validator's own re-scan times out."""
    from utils import variant_scanner

    def scan(unit, gene, source, budget_seconds):
        if rescan == "timed_out" and source == VALIDATOR_SCAN_SOURCE:
            return _scan_times_out(unit, gene, source, budget_seconds)
        return in_process_variant_scanner(unit, gene, source, budget_seconds)

    monkeypatch.setattr(variant_scanner, "_scan_in_subprocess", scan)
    db = _carrier_fill_db(tmp_path, carriers)

    summary = apply_count_repair(
        db, source_for_pmid=lambda pmid: text, promote_corroborated=True
    )
    apply_trust_gate(db)

    (_, _, _, field_trust, _), provenance = _state(db)
    record = provenance["carriers_corroboration"]
    assert record["status"] == "uncorroborated"
    assert record["variant_scans"] == {"complete": 1}
    assert provenance["carriers_source"] == FIGURE_REPAIR_SOURCE
    assert json.loads(field_trust)["total_carriers"] == "quarantine"
    assert summary["figure_fields_scan_incomplete"] == 0


@pytest.mark.parametrize("rescan", ["complete", "timed_out"])
def test_a_statement_naming_only_the_variant_corroborates_either_way(
    tmp_path, monkeypatch, in_process_variant_scanner, rescan
):
    """Once a complete scan shows only p.G604S, the re-scan cannot change the outcome."""
    from utils import variant_scanner

    sources = []

    def scan(unit, gene, source, budget_seconds):
        sources.append(source)
        if rescan == "timed_out" and source == VALIDATOR_SCAN_SOURCE:
            return _scan_times_out(unit, gene, source, budget_seconds)
        return in_process_variant_scanner(unit, gene, source, budget_seconds)

    monkeypatch.setattr(variant_scanner, "_scan_in_subprocess", scan)
    db = _carrier_fill_db(tmp_path)

    apply_count_repair(
        db, source_for_pmid=lambda pmid: CARRIER_SENTENCE, promote_corroborated=True
    )

    _, provenance = _state(db)
    record = provenance["carriers_corroboration"]
    assert VALIDATOR_SCAN_SOURCE in sources
    assert record["status"] == "corroborated"
    assert record["rule"] == RULE_SAME_COUNT_IN_TEXT
    assert record["quote"] == "We identified four carriers of p.G604S."
    assert record["variant_scans"] == {"complete": 1}
    assert provenance["carriers_source"] == FIGURE_CORROBORATED_SOURCE


def test_a_cdna_beside_a_protein_only_variant_still_corroborates(tmp_path):
    """The stored variant has no cDNA notation; the statement writes it as an alias."""
    db = _carrier_fill_db(tmp_path)
    con = sqlite3.connect(db)
    con.execute("UPDATE variants SET cdna_notation = NULL")
    con.commit()
    con.close()
    text = "# Results\n\nThe p.G604S (c.1810G>A) variant was found in 4 carriers.\n"

    apply_count_repair(db, source_for_pmid=lambda pmid: text)

    record = _state(db)[1]["carriers_corroboration"]
    assert record["status"] == "corroborated"
    assert record["variant_scans"] == {"complete": 1}


@pytest.mark.parametrize(
    "protein,cdna,sentence,status",
    [
        # c.1810G>T gives p.G604C: another allele at the same codon.
        ("p.G604S", None, "Unlike p.G604S, c.1810G>T was found in 4 carriers.", "un"),
        # An intronic change at the codon's edge is not the missense.
        ("p.G604S", None, "c.1810+1G>A was found in 4 carriers of p.G604S.", "un"),
        # c.1810G>A gives p.G604R or p.G604S, depending on the unstated third
        # base, and the statement does not write it as p.G604R's alias.
        ("p.G604R", None, "Unlike p.G604R, c.1810G>A was found in 4 carriers.", "un"),
        # c.1810G>A cannot give p.G604A.
        (None, "c.1810G>A", "c.1810G>A and p.G604A were found in 4 carriers.", "un"),
        (None, "c.1810G>A", "c.1810G>A (p.Gly604Ser) was found in 4 carriers.", "ok"),
        # c.1841C>T gives p.A614V from every alanine codon: no alias needed.
        ("p.A614V", None, "We found 4 carriers of p.A614V, c.1841C>T.", "ok"),
    ],
)
def test_another_notation_names_the_variant_only_when_its_change_gives_it(
    tmp_path, protein, cdna, sentence, status
):
    db = _carrier_fill_db(tmp_path)
    con = sqlite3.connect(db)
    con.execute(
        "UPDATE variants SET protein_notation = ?, cdna_notation = ?", (protein, cdna)
    )
    con.commit()
    con.close()

    summary = apply_count_repair(
        db,
        source_for_pmid=lambda pmid: f"# Results\n\n{sentence}\n",
        promote_corroborated=True,
    )
    apply_trust_gate(db, figure_promotion=True)

    (_, _, _, field_trust, _), provenance = _state(db)
    record = provenance["carriers_corroboration"]
    assert record["variant_scans"] == {"complete": 1}
    if status == "ok":
        assert record["status"] == "corroborated"
        assert json.loads(field_trust)["total_carriers"] == "trusted"
    else:
        assert record["status"] == "uncorroborated"
        assert provenance["carriers_source"] == FIGURE_REPAIR_SOURCE
        assert json.loads(field_trust)["total_carriers"] == "quarantine"
        assert summary["figure_fields_promoted"] == 0


def test_a_promoted_fill_is_masked_again_when_a_later_gate_runs_without_promotion(
    tmp_path, monkeypatch
):
    """The stamp outlives the run that wrote it; the gate applies the setting."""
    from config.settings import get_settings

    db = _carrier_fill_db(tmp_path)
    apply_count_repair(
        db, source_for_pmid=lambda pmid: CARRIER_SENTENCE, promote_corroborated=True
    )
    assert _state(db)[1]["carriers_source"] == FIGURE_CORROBORATED_SOURCE

    def gate(**kwargs):
        stats = apply_trust_gate(db, **kwargs)
        field_trust = json.loads(_state(db)[0][3])["total_carriers"]
        return stats["figure_count_promotion"], field_trust, stats["rule_version"]

    on = gate(figure_promotion=True)
    off = gate(figure_promotion=False)
    monkeypatch.delenv("FIGURE_COUNT_PROMOTION_ENABLED", raising=False)
    get_settings.cache_clear()
    default = gate()
    monkeypatch.setenv("FIGURE_COUNT_PROMOTION_ENABLED", "true")
    get_settings.cache_clear()
    from_setting = gate()
    get_settings.cache_clear()

    assert on[:2] == (True, "trusted")
    assert off[:2] == (False, "quarantine")
    assert default[:2] == (False, "quarantine")
    assert from_setting[:2] == (True, "trusted")
    # The stored rule version records which way promotion was set.
    assert on[2] == from_setting[2] != off[2] == default[2]


def test_a_record_from_an_older_audit_never_unmasks_a_fill(tmp_path):
    db = _carrier_fill_db(tmp_path)
    apply_count_repair(
        db, source_for_pmid=lambda pmid: CARRIER_SENTENCE, promote_corroborated=True
    )
    con = sqlite3.connect(db)
    provenance = json.loads(
        con.execute("SELECT count_provenance FROM variant_papers").fetchone()[0]
    )
    provenance["carriers_corroboration"]["version"] = "figure-corroboration-v2"
    con.execute(
        "UPDATE variant_papers SET count_provenance=?", (json.dumps(provenance),)
    )
    con.commit()
    con.close()

    apply_trust_gate(db, figure_promotion=True)

    (_, _, _, field_trust, reasons), _ = _state(db)
    assert json.loads(field_trust)["total_carriers"] == "quarantine"
    assert "figure_count_unverified:total_carriers" in json.loads(reasons)


def test_a_scanner_error_corroborates_nothing(tmp_path, monkeypatch):
    from utils import variant_scanner

    def broken(*args, **kwargs):
        raise RuntimeError("scanner unavailable")

    monkeypatch.setattr(variant_scanner, "scan_document_for_variants", broken)
    db = _carrier_fill_db(tmp_path)

    summary = apply_count_repair(
        db, source_for_pmid=lambda pmid: CARRIER_SENTENCE, promote_corroborated=True
    )

    record = _state(db)[1]["carriers_corroboration"]
    assert record["status"] == "uncorroborated"
    assert record["variant_scans"] == {"failed": 1}
    assert summary["figure_fields_scan_incomplete"] == 1
