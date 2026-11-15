"""Extraction receives each paper's PubMed title, never a stand-in.

``extract_variants`` reads the title from the run's ``abstract_json`` record
(written by ``fetch_abstracts`` before extraction), hands it to the extractor,
and saves it as the paper title. A paper without a title is extracted with
``title=None``; the title-ascertainment tier treats a ``"Paper <pmid>"``
stand-in exactly like no title. A reused extraction gets the title too, and one
made without it is reported for re-extraction. Offline: the extractor is
replaced by a fake.
"""

from __future__ import annotations

import copy
import json
import logging

from pipeline.extraction import ExpertExtractor
from pipeline.steps import abstract_record_title, extract_variants
from pipeline.table_cohort_phenotype import (
    IMPLICIT_ROW_CARRIER_LABEL,
    TIER_TITLE,
    derive_table_cohort_phenotype_counts,
)
from utils.models import ExtractionResult

PMID = "28341781"
TITLE = (
    "Genotype-Phenotype Correlation of SCN5A Mutation for the Clinical and "
    "Electrocardiographic Characteristics of Probands With Brugada Syndrome: "
    "A Japanese Multicenter Registry"
)
FULLTEXT = "# MAIN TEXT\n\n" + (
    "Table 2\nGene\nNucleotide\nAmino acids\nSCN5A\n163C>T\nQ55X\n" * 120
)


def _run_dirs(tmp_path):
    dirs = {name: tmp_path / name for name in ("pmc_fulltext", "abstract_json")}
    for path in dirs.values():
        path.mkdir()
    return dirs["pmc_fulltext"], tmp_path / "extractions", dirs["abstract_json"]


def _abstract_record(abstract_dir, pmid, metadata=None):
    payload = {"abstract": "SCN5A variants were found in Brugada syndrome probands."}
    if metadata is not None:
        payload["metadata"] = metadata
    path = abstract_dir / f"{pmid}.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    return str(path)


def _fake_extractor(monkeypatch, seen):
    """Record the Paper each extraction receives; echo a stand-in title back."""

    def fake_extract(self, paper):
        seen[paper.pmid] = paper
        return ExtractionResult(
            pmid=paper.pmid,
            success=True,
            model_used="fake-model",
            extracted_data={
                "paper_metadata": {"pmid": paper.pmid, "title": f"Paper {paper.pmid}"},
                "variants": [],
                "extraction_metadata": {},
            },
        )

    monkeypatch.setattr(ExpertExtractor, "extract", fake_extract)


def test_fulltext_extraction_gets_and_saves_the_pubmed_title(tmp_path, monkeypatch):
    harvest_dir, extraction_dir, abstract_dir = _run_dirs(tmp_path)
    (harvest_dir / f"{PMID}_FULL_CONTEXT.md").write_text(FULLTEXT, encoding="utf-8")
    record = _abstract_record(abstract_dir, PMID, {"pmid": PMID, "title": TITLE})
    seen = {}
    _fake_extractor(monkeypatch, seen)

    result = extract_variants(
        harvest_dir=harvest_dir,
        extraction_dir=extraction_dir,
        gene_symbol="SCN5A",
        disease="Brugada syndrome",
        abstract_records={PMID: record},
        max_workers=1,
    )

    assert result.success is True
    assert seen[PMID].full_text and seen[PMID].title == TITLE
    saved = json.loads(
        (extraction_dir / f"SCN5A_PMID_{PMID}.json").read_text(encoding="utf-8")
    )
    # The PubMed title replaces the model's echo in the saved paper metadata.
    assert saved["paper_metadata"]["title"] == TITLE
    assert saved["extraction_metadata"]["paper_title_supplied"] is True


def _must_not_extract(self, paper):
    raise AssertionError("an unchanged source must be reused, not re-extracted")


def _reuse_warnings(caplog):
    return [
        record.getMessage()
        for record in caplog.records
        if "reused extraction" in record.getMessage()
    ]


def test_reused_extraction_made_without_the_title_gets_it_and_a_warning(
    tmp_path, monkeypatch, caplog
):
    harvest_dir, extraction_dir, abstract_dir = _run_dirs(tmp_path)
    (harvest_dir / f"{PMID}_FULL_CONTEXT.md").write_text(FULLTEXT, encoding="utf-8")
    record = _abstract_record(abstract_dir, PMID, {"pmid": PMID, "title": TITLE})
    extraction_dir.mkdir()
    saved_file = extraction_dir / f"SCN5A_PMID_{PMID}.json"
    saved_file.write_text(
        json.dumps(
            {
                "paper_metadata": {"pmid": PMID, "title": f"Paper {PMID}"},
                "variants": [],
                "extraction_metadata": {"source_type": "fulltext"},
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.setattr(ExpertExtractor, "extract", _must_not_extract)
    caplog.set_level(logging.WARNING, logger="pipeline.steps")

    result = extract_variants(
        harvest_dir=harvest_dir,
        extraction_dir=extraction_dir,
        gene_symbol="SCN5A",
        abstract_records={PMID: record},
        max_workers=1,
    )

    assert result.stats["papers_extracted"] == 1
    saved = json.loads(saved_file.read_text(encoding="utf-8"))
    assert saved["paper_metadata"]["title"] == TITLE
    assert "paper_title_supplied" not in saved["extraction_metadata"]
    warnings = _reuse_warnings(caplog)
    assert len(warnings) == 1 and PMID in warnings[0]
    assert "re-extraction" in warnings[0]


def test_extraction_made_with_the_title_is_reused_without_a_warning(
    tmp_path, monkeypatch, caplog
):
    harvest_dir, extraction_dir, abstract_dir = _run_dirs(tmp_path)
    (harvest_dir / f"{PMID}_FULL_CONTEXT.md").write_text(FULLTEXT, encoding="utf-8")
    record = _abstract_record(abstract_dir, PMID, {"pmid": PMID, "title": TITLE})
    run = dict(
        harvest_dir=harvest_dir,
        extraction_dir=extraction_dir,
        gene_symbol="SCN5A",
        abstract_records={PMID: record},
        max_workers=1,
    )
    _fake_extractor(monkeypatch, {})
    extract_variants(**run)
    saved_file = extraction_dir / f"SCN5A_PMID_{PMID}.json"
    first = saved_file.read_text(encoding="utf-8")
    monkeypatch.setattr(ExpertExtractor, "extract", _must_not_extract)
    caplog.set_level(logging.WARNING, logger="pipeline.steps")

    result = extract_variants(**run)

    assert result.stats["papers_extracted"] == 1
    assert saved_file.read_text(encoding="utf-8") == first
    assert _reuse_warnings(caplog) == []


def test_untitled_papers_get_no_title_and_one_warning(tmp_path, monkeypatch, caplog):
    harvest_dir, extraction_dir, abstract_dir = _run_dirs(tmp_path)
    no_title, no_record = "11111111", "22222222"
    for pmid in (no_title, no_record):
        (harvest_dir / f"{pmid}_FULL_CONTEXT.md").write_text(FULLTEXT, encoding="utf-8")
    records = {
        no_title: _abstract_record(
            abstract_dir, no_title, {"pmid": no_title, "title": None}
        )
    }
    seen = {}
    _fake_extractor(monkeypatch, seen)
    caplog.set_level(logging.WARNING, logger="pipeline.steps")

    extract_variants(
        harvest_dir=harvest_dir,
        extraction_dir=extraction_dir,
        gene_symbol="SCN5A",
        abstract_records=records,
        max_workers=1,
    )

    assert seen[no_title].title is None
    assert seen[no_record].title is None
    warnings = [
        record.getMessage()
        for record in caplog.records
        if "without a PubMed title" in record.getMessage()
    ]
    assert len(warnings) == 1
    assert warnings[0].startswith("2 paper(s)")
    assert no_title in warnings[0] and no_record in warnings[0]


def test_abstract_only_extraction_uses_the_same_title_rule(tmp_path, monkeypatch):
    harvest_dir, extraction_dir, abstract_dir = _run_dirs(tmp_path)
    titled, untitled = "33333333", "44444444"
    records = {
        titled: _abstract_record(abstract_dir, titled, {"title": f"  {TITLE}  "}),
        untitled: _abstract_record(abstract_dir, untitled, {"title": "   "}),
    }
    seen = {}
    _fake_extractor(monkeypatch, seen)

    extract_variants(
        harvest_dir=harvest_dir,
        extraction_dir=extraction_dir,
        gene_symbol="SCN5A",
        abstract_records=records,
        abstract_only_pmids=[titled, untitled],
        max_workers=1,
    )

    assert seen[titled].abstract and seen[titled].title == TITLE
    assert seen[untitled].abstract and seen[untitled].title is None


def test_abstract_record_title_reads_only_a_real_title(tmp_path):
    good = _abstract_record(tmp_path, "1", {"title": TITLE})
    blank = _abstract_record(tmp_path, "2", {"title": ""})
    bare = _abstract_record(tmp_path, "3")
    broken = tmp_path / "4.json"
    broken.write_text("{not json", encoding="utf-8")

    assert abstract_record_title(good) == TITLE
    assert abstract_record_title(blank) is None
    assert abstract_record_title(bare) is None
    assert abstract_record_title(broken) is None
    assert abstract_record_title(tmp_path / "missing.json") is None
    assert abstract_record_title(None) is None


def _proband_catalogue_row():
    """One row of a one-mutation-per-proband catalogue (implicit 1 carrier)."""
    caption = "Table 2. Included SCN5A Mutations and Variants"
    locator = {"parser": "fixed_width_clinical_mutation"}
    return {
        "gene_symbol": "SCN5A",
        "protein_notation": "Q55X",
        "cdna_notation": None,
        "patients": {
            "count": 1,
            "phenotype": None,
            "source_ref": caption,
            "row_ordinal": 1,
            "column_ref": IMPLICIT_ROW_CARRIER_LABEL,
            "locator_extra": dict(locator),
        },
        "penetrance_data": {
            "total_carriers_observed": 1,
            "affected_count": None,
            "unaffected_count": None,
        },
        "source_location": caption,
        "source_table": caption,
        "source_table_caption": caption,
        "source_table_headers": ["Nucleotide Change", "Coding Effect", "Region"],
        "source_row": "1",
        "source_column": IMPLICIT_ROW_CARRIER_LABEL,
        "locator_extra": dict(locator),
        "additional_notes": "Parsed via deterministic table parser",
        "count_provenance": {
            "carriers_column_label": IMPLICIT_ROW_CARRIER_LABEL,
            "carriers_count_type": "per_variant_carrier",
            "affected_column_label": None,
            "affected_count_type": None,
            "unaffected_column_label": None,
            "unaffected_count_type": None,
        },
    }


def test_title_tier_treats_a_stand_in_title_as_no_title():
    def derive(title):
        return derive_table_cohort_phenotype_counts(
            {"variants": [_proband_catalogue_row()], "extraction_metadata": {}},
            "",
            gene_symbol="SCN5A",
            title=title,
            enabled=True,
            allow_paper_tier=False,
            allow_title_tier=True,
        )

    untitled = derive(None)
    stand_in = derive(f"Paper {PMID}")
    titled = derive(TITLE)

    assert untitled["variants"][0]["penetrance_data"]["affected_count"] is None
    assert stand_in["variants"] == untitled["variants"]
    untitled_meta = copy.deepcopy(untitled["extraction_metadata"])
    assert stand_in["extraction_metadata"] == untitled_meta
    assert (
        untitled_meta["table_cohort_phenotype_derivation"][
            "paper_ascertainment_from_title"
        ]
        is False
    )
    variant = titled["variants"][0]
    assert variant["penetrance_data"]["affected_count"] == 1
    assert variant["phenotype_derivation"]["tier"] == TIER_TITLE
