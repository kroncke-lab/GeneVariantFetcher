"""Tests for the gold-free somatic-vs-germline QC validator.

This guards cold-start CANCER-gene runs (BRCA2, etc.): somatic tumor variants
are not heritable carriers, so they must be flaggable before they pollute
carrier/penetrance counts. Flag-only by default; drop only the clearly-somatic.

The observation decision (gvf-run Step 3.65) is tested end to end: extraction
records are migrated, labelled, tiered by the trust gate and read back through
the scorer's trusted projection.
"""

import json
import sqlite3

import pytest

from cli.compare_variants import extract_sqlite_data, introspect_sqlite
from harvesting.migrate_to_sqlite import create_database_schema, insert_variant_data
from pipeline import somatic_germline_qc
from pipeline.somatic_germline_qc import (
    AMBIGUOUS,
    GERMLINE,
    SOMATIC,
    UNKNOWN,
    annotate_variants,
    apply_somatic_germline_check,
    classify_observation,
    classify_text,
    classify_variant,
)
from pipeline.trust_gate import apply_trust_gate
from scripts.apply_somatic_germline_qc import _paper_context, _pmid


# --- classify_text ----------------------------------------------------------


def test_classify_text_clear_somatic():
    hit = classify_text(
        "Somatic mutation identified in tumor tissue by ctDNA sequencing"
    )
    assert hit.label == SOMATIC
    assert "somatic" in hit.somatic_terms
    assert hit.germline_terms == []


def test_classify_text_clear_germline():
    hit = classify_text(
        "Germline carrier; proband from a familial pedigree, blood sample"
    )
    assert hit.label == GERMLINE
    assert "germline" in hit.germline_terms
    assert hit.somatic_terms == []


def test_classify_text_ambiguous_when_both_present():
    hit = classify_text(
        "Germline carriers were screened; tumor biopsies showed loss of heterozygosity"
    )
    assert hit.label == AMBIGUOUS
    assert hit.somatic_terms and hit.germline_terms


def test_classify_text_unknown_when_neither():
    hit = classify_text("The variant was observed in 12 individuals in Table 2")
    assert hit.label == UNKNOWN
    assert hit.somatic_terms == [] and hit.germline_terms == []


def test_classify_text_handles_none_and_empty():
    assert classify_text(None).label == UNKNOWN
    assert classify_text("").label == UNKNOWN


# --- classify_variant reads all the record's text fields --------------------


def test_classify_variant_reads_individual_record_evidence():
    variant = {
        "source_location": "Table 2",
        "key_quotes": [],
        "individual_records": [
            {"evidence_sentence": "Tumor specimen sequencing revealed the variant."}
        ],
    }
    assert classify_variant(variant).label == SOMATIC


def test_classify_variant_reads_key_quotes_and_paper_context():
    variant = {
        "source_location": "Table 1",
        "key_quotes": ["heterozygous carrier in the family"],
    }
    assert classify_variant(variant).label == GERMLINE
    # paper-level context alone is enough to flag somatic
    bare = {"source_location": "Table 1"}
    assert (
        classify_variant(bare, paper_context="A tumor-only NGS panel study").label
        == SOMATIC
    )


# --- annotate_variants: summary + policies ----------------------------------


def _corpus():
    return [
        {"source_location": "germline carrier proband", "key_quotes": []},
        {"source_location": "somatic tumor biopsy", "key_quotes": []},
        {
            "source_location": "germline pedigree; tumor ctDNA",
            "key_quotes": [],
        },  # ambiguous
        {"source_location": "Table 3, 4 individuals", "key_quotes": []},  # unknown
    ]


def test_annotate_flag_policy_annotates_without_dropping():
    variants = _corpus()
    summary = annotate_variants(variants, policy="flag")
    assert len(variants) == 4  # nothing dropped
    assert all("somatic_germline_flag" in v for v in variants)
    assert summary["counts"] == {GERMLINE: 1, SOMATIC: 1, AMBIGUOUS: 1, UNKNOWN: 1}
    # contamination = somatic + ambiguous = 2/4
    assert summary["somatic_fraction"] == 0.5
    assert summary["dropped_somatic"] == 0


def test_annotate_drop_somatic_removes_only_clear_somatic():
    variants = _corpus()
    summary = annotate_variants(variants, policy="drop_somatic")
    assert summary["dropped_somatic"] == 1
    assert len(variants) == 3  # somatic removed; ambiguous + unknown + germline kept
    labels = {v["somatic_germline_flag"]["label"] for v in variants}
    assert SOMATIC not in labels
    assert AMBIGUOUS in labels and UNKNOWN in labels and GERMLINE in labels


def test_annotate_empty_corpus_is_zero_fraction():
    summary = annotate_variants([], policy="flag")
    assert summary["total"] == 0
    assert summary["somatic_fraction"] == 0.0


def test_annotate_rejects_unknown_policy():
    with pytest.raises(ValueError):
        annotate_variants([], policy="nuke")


# --- apply-script paper-level context (the BRCA2 run carries the abstract
#     in abstract_json/, not in the extraction payload) ----------------------


def test_apply_pmid_reads_paper_metadata():
    assert _pmid({"paper_metadata": {"pmid": "123"}}) == "123"
    assert _pmid({"pmid": "456"}) == "456"
    assert _pmid({}) == ""


def test_apply_paper_context_pulls_abstract_from_source_dir(tmp_path):
    (tmp_path / "abstract_json").mkdir()
    (tmp_path / "abstract_json" / "999.json").write_text(
        json.dumps({"abstract": "Somatic BRCA2 mutations from tumor ctDNA sequencing"})
    )
    payload = {"paper_metadata": {"pmid": "999", "title": "Paper 999"}, "variants": []}
    # with the source dir, the abstract's somatic signal is visible
    assert "somatic" in _paper_context(payload, tmp_path, "999").lower()
    # without it, only the title is read -> no signal from the abstract
    assert "somatic" not in _paper_context(payload, None, "999").lower()


# --- classify_observation: strict, observation-scoped -----------------------


@pytest.mark.parametrize(
    "text",
    [
        "somatic mutation in the tumour specimen",
        "Tumor specimen sequencing revealed the variant.",
        "The variant was likely somatic.",
        "The variant was absent from matched normal blood DNA and present in "
        "the tumour.",
        "Germline testing was negative, but the tumour harboured the deletion.",
        "The c.5946delT variant was identified in ctDNA.",
    ],
)
def test_explicit_tumour_only_statement_is_somatic(text):
    assert classify_observation([text]).label == SOMATIC


@pytest.mark.parametrize(
    "text",
    [
        "Endomyocardial biopsy showed myocyte disarray.",
        "Currents were recorded from the variant expressed in the HEK293 cell line.",
        "Tumor necrosis factor levels were normal.",
        "The tumor was resected in 2001 and the patient recovered.",
        "No somatic mutation was detected in the tumour.",
        "The variant was not found in tumour tissue.",
        "Somatic mutations were not detected.",
        "Loss of heterozygosity was found in the tumour.",
        "Listed as a somatic variant in COSMIC.",
        "No mutation was found in tumor suppressor genes.",
    ],
)
def test_incidental_or_negated_tumour_wording_is_not_somatic(text):
    assert classify_observation([text]).label == UNKNOWN


@pytest.mark.parametrize(
    "texts",
    [
        ["somatic mutation in the tumour specimen", "confirmed in peripheral blood"],
        ["The variant was identified in the tumour; her mother also carried it."],
        ["Tumor specimen sequencing revealed the variant in the proband."],
    ],
)
def test_tumour_and_germline_signals_together_are_ambiguous(texts):
    assert classify_observation(texts).label == AMBIGUOUS


def test_constitutional_and_negated_signals():
    # A somatic mosaic parent carries the variant constitutionally.
    mosaic = classify_observation(["The father was a somatic mosaic for the variant."])
    assert mosaic.label == GERMLINE
    # A negated germline signal does not veto an explicit somatic statement.
    hit = classify_observation(
        ["No germline variant was found; the variant was somatic."]
    )
    assert hit.label == SOMATIC
    assert hit.germline_terms == []
    assert classify_observation(["germline rather than somatic"]).label == GERMLINE
    assert classify_observation([None, ""]).label == UNKNOWN


# --- apply_somatic_germline_check -> trust gate -> trusted projection --------

_ROLES = {
    "carriers_column_label": "Carriers",
    "carriers_count_type": "per_variant_carrier",
    "affected_column_label": "Affected",
    "affected_count_type": "per_variant_carrier",
    "unaffected_column_label": "Unaffected",
    "unaffected_count_type": "per_variant_carrier",
}


def _record(gene, protein, counts, quotes, *, records=(), location="Table 2"):
    carriers, affected, unaffected = counts
    return {
        "gene_symbol": gene,
        "protein_notation": protein,
        "source_location": location,
        "key_quotes": list(quotes),
        "individual_records": list(records),
        "penetrance_data": {
            "total_carriers_observed": carriers,
            "affected_count": affected,
            "unaffected_count": unaffected,
        },
        "count_provenance": dict(_ROLES),
    }


def _build(tmp_path, papers):
    """Migrate ``{pmid: [records]}`` into a fresh database and return its path."""
    db = str(tmp_path / "gvf.db")
    conn = create_database_schema(db)
    try:
        cursor = conn.cursor()
        for pmid, records in papers.items():
            cursor.execute("INSERT INTO papers (pmid) VALUES (?)", (pmid,))
            for record in records:
                insert_variant_data(cursor, pmid, record)
        conn.commit()
    finally:
        conn.close()
    return db


def _projection(db, mode="trusted"):
    conn = sqlite3.connect(db)
    try:
        frame = extract_sqlite_data(conn, introspect_sqlite(conn), trust_mode=mode)
    finally:
        conn.close()

    def value(item):
        return None if item is None or item != item else int(item)  # NaN -> None

    rows = [
        (
            str(row.pmid),
            row.variant,
            value(row.carriers_total),
            value(row.affected_count),
            value(row.unaffected_count),
        )
        for row in frame.itertuples()
    ]
    return sorted(rows, key=lambda row: [-1 if v is None else v for v in row])


def _labels(db):
    conn = sqlite3.connect(db)
    try:
        return [
            (str(pmid), carriers, label)
            for pmid, carriers, label in conn.execute(
                "SELECT pmid, total_carriers_observed, origin_label "
                "FROM penetrance_data ORDER BY penetrance_id"
            )
        ]
    finally:
        conn.close()


def test_cardiac_germline_carriers_keep_every_trusted_count(tmp_path):
    papers = {
        "1001": [
            _record(
                "KCNH2",
                "p.Ala561Val",
                (5, 3, 2),
                [
                    "Endomyocardial biopsy showed no inflammation in the proband.",
                    "Currents were recorded in the HEK293 cell line.",
                ],
            )
        ],
        "1002": [
            _record(
                "KCNQ1",
                "p.Arg190Trp",
                (3, 2, 1),
                ["The tumor was resected in 2001; the variant segregated with LQTS."],
            )
        ],
        "1003": [
            _record(
                "SCN5A",
                "p.Glu1784Lys",
                (4, 4, 0),
                ["No somatic mutation was detected; the variant was inherited."],
            )
        ],
        "1004": [
            _record(
                "RYR2",
                "p.Arg2474Ser",
                (2, 1, 1),
                ["Endomyocardial biopsy was performed in this patient."],
                records=[
                    {
                        "individual_id": "II-1",
                        "affected_status": "affected",
                        "evidence_sentence": "Tumor necrosis factor levels were "
                        "normal in II-1.",
                    }
                ],
            )
        ],
    }
    db = _build(tmp_path, papers)
    expected = [
        ("1001", "p.Ala561Val", 5, 3, 2),
        ("1002", "p.Arg190Trp", 3, 2, 1),
        ("1003", "p.Glu1784Lys", 4, 4, 0),
        ("1004", "p.Arg2474Ser", 2, 1, 1),
    ]
    assert _projection(db) == expected

    summary = apply_somatic_germline_check(db)
    stats = apply_trust_gate(db)

    assert summary["observations"] == 4
    assert summary[SOMATIC] == 0
    assert "somatic_observation" not in stats["by_reason"]
    assert _projection(db) == expected
    assert [label for _, _, label in _labels(db)] == [
        UNKNOWN,
        GERMLINE,
        GERMLINE,
        UNKNOWN,
    ]


def test_tumour_only_record_is_masked_with_raw_counts_retained(tmp_path):
    db = _build(
        tmp_path,
        {
            "2001": [
                _record(
                    "BRCA2",
                    "p.Lys3326Ter",
                    (4, 3, 1),
                    ["Somatic mutation in the tumour specimen."],
                )
            ]
        },
    )

    summary = apply_somatic_germline_check(db)
    stats = apply_trust_gate(db)

    assert summary[SOMATIC] == 1 and summary["somatic_pmids"] == ["2001"]
    assert stats["by_reason"] == {"somatic_observation": 1}
    # Trusted projection keeps the identity row and withholds every count.
    assert _projection(db) == [("2001", "p.Lys3326Ter", None, None, None)]
    # The raw integers are untouched.
    assert _projection(db, mode="all") == [("2001", "p.Lys3326Ter", 4, 3, 1)]
    conn = sqlite3.connect(db)
    try:
        field_trust, evidence = conn.execute(
            "SELECT field_trust, origin_evidence FROM penetrance_data"
        ).fetchone()
    finally:
        conn.close()
    assert set(json.loads(field_trust).values()) == {"quarantine"}
    assert "somatic mutation" in json.loads(evidence)["somatic"]


def test_mixed_records_mask_only_the_tumour_only_observation(tmp_path):
    db = _build(
        tmp_path,
        {
            # One variant, one paper, two observations: a tumour-only cohort
            # and blood-confirmed relatives. Each row is judged on its own facts.
            "3001": [
                _record(
                    "BRCA2",
                    "p.Arg2659Lys",
                    (2, 2, 0),
                    ["The variant was identified in the tumour specimen only."],
                ),
                _record(
                    "BRCA2",
                    "p.Arg2659Lys",
                    (3, 1, 2),
                    ["Germline testing of peripheral blood confirmed the variant."],
                ),
            ],
            # The same variant observed tumour-only in one paper and as a
            # blood-confirmed carrier in another.
            "3002": [
                _record(
                    "BRCA2",
                    "p.Asp2723His",
                    (1, 1, None),
                    ["The variant was detected in tumour DNA."],
                )
            ],
            "3003": [
                _record(
                    "BRCA2",
                    "p.Asp2723His",
                    (2, 1, 1),
                    ["Both carriers were confirmed in peripheral blood."],
                )
            ],
        },
    )

    apply_somatic_germline_check(db)
    apply_trust_gate(db)

    assert _labels(db) == [
        ("3001", 2, SOMATIC),
        ("3001", 3, GERMLINE),
        ("3002", 1, SOMATIC),
        ("3003", 2, GERMLINE),
    ]
    assert _projection(db) == [
        ("3001", "p.Arg2659Lys", None, None, None),
        ("3001", "p.Arg2659Lys", 3, 1, 2),
        ("3002", "p.Asp2723His", None, None, None),
        ("3003", "p.Asp2723His", 2, 1, 1),
    ]


def test_failed_check_leaves_no_label_for_the_gate(tmp_path, monkeypatch):
    db = _build(
        tmp_path,
        {
            "4001": [
                _record(
                    "BRCA2",
                    "p.Lys3326Ter",
                    (4, 3, 1),
                    ["Somatic mutation in the tumour specimen."],
                )
            ]
        },
    )
    apply_somatic_germline_check(db)

    def broken(_texts):
        raise RuntimeError("classifier exploded")

    monkeypatch.setattr(somatic_germline_qc, "classify_observation", broken)
    with pytest.raises(RuntimeError):
        apply_somatic_germline_check(db)
    apply_trust_gate(db)

    # The earlier label was cleared before the failure, so the counts stay
    # unmasked rather than masked by a label this run could not confirm.
    assert _labels(db) == [("4001", 4, None)]
    assert _projection(db) == [("4001", "p.Lys3326Ter", 4, 3, 1)]


def test_database_without_count_observations_is_not_an_error(tmp_path):
    db = str(tmp_path / "papers_only.db")
    conn = sqlite3.connect(db)
    conn.execute("CREATE TABLE papers (pmid TEXT PRIMARY KEY)")
    conn.close()

    summary = apply_somatic_germline_check(db)

    assert summary["observations"] == 0
    assert summary["note"] == "no penetrance_data table"
