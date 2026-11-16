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
        "Table 4. Somatic mutations identified in tumour samples",
        "The somatic BRCA2 mutation c.5946delT was found in the tumour.",
        # "detected" reports a finding; only "detection" names a method.
        "Somatic mutations detected in the tumour samples.",
        "A somatic mutation detected in two tumour samples was confirmed by "
        "sequencing.",
        # A doubt about something else, or an aim stated after the finding,
        # does not withhold it.
        "We detected a somatic mutation in the tumour; no additional variants "
        "were identified.",
        "The somatic mutation was detected in tumour tissue, with no evidence of "
        "metastasis.",
        "This somatic mutation was validated to confirm pathogenicity.",
        # A pathogenicity qualifier does not hedge the origin.
        "The tumour carried a potentially deleterious somatic variant of unknown "
        "significance.",
        "The variant was likely somatic.",
        "No germline variant was found; the variant was somatic.",
        "The variant was somatic rather than germline.",
        "Sequencing of tumour DNA revealed a tumour-specific mutation.",
        "The variant was detected only in the tumour.",
        # Found in tumour material and not in the same patient's normal sample.
        "Tumor specimen sequencing revealed the variant, which was absent from "
        "the matched normal sample.",
        "The variant was absent from matched normal blood DNA and present in "
        "the tumour.",
        "Germline testing was negative, but the tumour harboured the deletion.",
        "The c.5946delT variant was identified in ctDNA but not in matched "
        "germline DNA.",
        "The tumour harboured c.123A>G, which was not present in the patient's blood.",
        "Matched normal tissue showed only the wild-type sequence, whereas the "
        "tumour carried the deletion.",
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
    "text",
    [
        "The KCNH2 p.Ala561Val variant was absent from normal controls.",
        "The variant was not found in normal individuals.",
        "The mutation was not observed in normal subjects.",
        "It was absent in the normal population.",
        "The variant was not detected in blood donors.",
        "The variant was found in the tumour but not in normal control DNA.",
        "The mutation was found in the tumour and was absent from normal controls.",
        "The mutation was found in the tumour but not in the parents' blood.",
    ],
)
def test_absence_from_population_controls_or_relatives_is_not_somatic(text):
    assert classify_observation([text]).label == UNKNOWN


@pytest.mark.parametrize(
    "text",
    [
        "There was no evidence to suggest that the variant was somatic.",
        "The variant was not detected upon extensive sequencing of tumour tissue.",
        "We could not determine whether the variant was somatic.",
        "The variant was presumed somatic, but no matched normal was available.",
        "The variant may be somatic.",
        "The somatic mutation was undetectable in the tumour.",
        "Was the variant somatic?",
        # A stated aim is not a finding.
        "To confirm the somatic origin of the variant, tumour DNA was sequenced.",
        "We searched for somatic mutations in the p.K897T tumours.",
        "Sanger sequencing was used to confirm the somatic mutation.",
        # A doubt in another statement that refers back or concerns the origin.
        "The variant was somatic; however, this could not be confirmed.",
        "A somatic mutation was found in the tumour, although germline DNA was "
        "not tested.",
    ],
)
def test_a_doubt_or_aim_about_the_origin_withholds_somatic(text):
    assert classify_observation([text]).label == UNKNOWN


@pytest.mark.parametrize(
    "text",
    [
        # Tumour or ctDNA testing detects germline variants too.
        "Tumor specimen sequencing revealed the variant.",
        "The c.5946delT variant was identified in ctDNA.",
        "Tumour-only sequencing identified the c.5946delT variant.",
        # A report about other patients, not this observation.
        "This variant has previously been reported as a somatic mutation in "
        "colorectal cancer.",
        "| ASPSCR1 | Alveolar soft part sarcoma; Somatic mutation [MIM:606236] |",
        # "Somatic" that does not say this variant is somatic.
        "Fibroblasts are somatic cells.",
        "The c.123A>G change is a non-somatic mutation.",
        "Somatic mutation analysis was performed on tumour DNA.",
        "Somatic mutation detection was performed on tumour DNA.",
    ],
)
def test_tumour_detection_alone_or_external_report_is_not_somatic(text):
    assert classify_observation([text]).label == UNKNOWN


def test_somatic_named_as_one_of_two_categories_is_not_somatic():
    hit = classify_observation(["Germline and somatic BRCA2 variants"])
    assert hit.label == GERMLINE
    assert hit.somatic_terms == []


@pytest.mark.parametrize(
    "text",
    [
        "The AKT1 E17K somatic mutation was found in both tumours.",
        "BRCA1 c.68_69delAG and a somatic TP53 mutation were found in the tumour.",
        "A somatic mutation was found in TP53.",
        "Tumour DNA harboured TP53 c.524G>A, which was absent from matched normal DNA.",
    ],
)
def test_somatic_statement_about_another_gene_is_not_this_variants(text):
    assert classify_observation([text], gene="BRCA1").label == UNKNOWN
    # Without the observation's gene the statement is read as before.
    assert classify_observation([text]).label == SOMATIC


@pytest.mark.parametrize(
    "text",
    [
        "The somatic BRCA1 mutation c.68_69delAG was found in the tumour.",
        "A somatic BRCA1/2 mutation was found in the tumour.",
        "Somatic mutations are listed in Table S2.",
        "The somatic E23fs mutation was found in the tumour.",
    ],
)
def test_somatic_statement_naming_this_gene_or_no_gene_counts(text):
    assert classify_observation([text], gene="BRCA1").label == SOMATIC


@pytest.mark.parametrize(
    "texts",
    [
        ["somatic mutation in the tumour specimen", "confirmed in peripheral blood"],
        ["The somatic mutation was found in the tumour; her mother also carried it."],
        [
            "Tumor specimen sequencing revealed the variant in the proband; it "
            "was absent from the matched normal sample."
        ],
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
                    [
                        "The variant was identified in the tumour specimen and "
                        "was absent from matched normal tissue."
                    ],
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
                    [
                        "The variant was detected in tumour DNA but not in matched "
                        "normal DNA."
                    ],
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


_TUMOUR_QUOTE = "Somatic mutation in the tumour specimen."


def test_shared_count_value_does_not_carry_evidence_to_another_observation(
    tmp_path,
):
    # A tumour-only observation (2, 2, 0) and a clinical one (3, 3, 0) of the
    # same variant in one paper share unaffected = 0. The tumour record must
    # not label the clinical row.
    db = _build(
        tmp_path,
        {
            "5001": [
                _record(
                    "BRCA2",
                    "p.Arg2659Lys",
                    (2, 2, 0),
                    [_TUMOUR_QUOTE],
                    location="Table 4",
                ),
                _record(
                    "BRCA2",
                    "p.Arg2659Lys",
                    (3, 3, 0),
                    ["Clinical features of the index patients."],
                    location="Table 2",
                ),
            ]
        },
    )

    apply_somatic_germline_check(db)
    apply_trust_gate(db)

    assert _labels(db) == [("5001", 2, SOMATIC), ("5001", 3, UNKNOWN)]
    assert _projection(db) == [
        ("5001", "p.Arg2659Lys", None, None, None),
        ("5001", "p.Arg2659Lys", 3, 3, 0),
    ]


def test_tumour_record_is_not_copied_onto_a_row_with_the_same_carrier_count(
    tmp_path,
):
    db = _build(
        tmp_path,
        {
            "5002": [
                _record(
                    "BRCA2",
                    "p.Asp2723His",
                    (1, 1, None),
                    [_TUMOUR_QUOTE],
                    location="Table 4",
                ),
                _record(
                    "BRCA2",
                    "p.Asp2723His",
                    (1, 0, 1),
                    ["Clinical details are given in Table 2."],
                    location="Table 2",
                ),
            ]
        },
    )

    apply_somatic_germline_check(db)
    apply_trust_gate(db)

    assert _labels(db) == [("5002", 1, SOMATIC), ("5002", 1, UNKNOWN)]
    assert _projection(db) == [
        ("5002", "p.Asp2723His", None, None, None),
        ("5002", "p.Asp2723His", 1, 0, 1),
    ]


def test_record_belongs_to_the_row_holding_exactly_its_counts(tmp_path):
    # Three rows share carriers = 1. The somatic-table record (1, -, -) is
    # consistent with all three but holds exactly the counts of the row it
    # created, so it labels that row and no other.
    db = _build(
        tmp_path,
        {
            "5003": [
                _record(
                    "BRCA1",
                    "p.Glu23fs",
                    (1, 1, None),
                    ["Pathogenic BRCA1 variants in ovarian cancer patients."],
                    location="Table 2",
                ),
                _record(
                    "BRCA1",
                    "p.Glu23fs",
                    (1, 0, 1),
                    ["Clinical details are given in Table 3."],
                    location="Table 3",
                ),
                _record(
                    "BRCA1",
                    "p.Glu23fs",
                    (1, None, None),
                    ["Somatic mutations identified in tumour samples."],
                    location="Table 4",
                ),
            ]
        },
    )

    apply_somatic_germline_check(db)
    apply_trust_gate(db)

    assert _labels(db) == [
        ("5003", 1, UNKNOWN),
        ("5003", 1, UNKNOWN),
        ("5003", 1, SOMATIC),
    ]
    assert _projection(db) == [
        ("5003", "p.Glu23fs", None, None, None),
        ("5003", "p.Glu23fs", 1, 0, 1),
        ("5003", "p.Glu23fs", 1, 1, None),
    ]


def test_record_consistent_with_several_rows_labels_none_of_them(tmp_path):
    # The tumour record's carriers = 2 was merged into the first row, and the
    # second row also holds carriers = 2: nothing in the database says which
    # row the record belongs to, so it is read for neither.
    db = _build(
        tmp_path,
        {
            "5004": [
                _record(
                    "BRCA2",
                    "p.Lys3326Ter",
                    (2, None, None),
                    [_TUMOUR_QUOTE],
                    location="Table 4",
                ),
                _record(
                    "BRCA2",
                    "p.Lys3326Ter",
                    (2, 2, 0),
                    ["Clinical features of the index patients."],
                    location="Table 2",
                ),
                _record(
                    "BRCA2",
                    "p.Lys3326Ter",
                    (2, 1, 1),
                    ["Clinical details are given in Table 3."],
                    location="Table 3",
                ),
            ]
        },
    )

    apply_somatic_germline_check(db)
    apply_trust_gate(db)

    assert _labels(db) == [("5004", 2, UNKNOWN), ("5004", 2, UNKNOWN)]
    conn = sqlite3.connect(db)
    try:
        evidence = [
            json.loads(text)
            for (text,) in conn.execute(
                "SELECT origin_evidence FROM penetrance_data ORDER BY penetrance_id"
            )
        ]
    finally:
        conn.close()
    assert [item["shared_records_unread"] for item in evidence] == [1, 1]
    assert _projection(db) == [
        ("5004", "p.Lys3326Ter", 2, 1, 1),
        ("5004", "p.Lys3326Ter", 2, 2, 0),
    ]


def test_per_row_facts_of_a_summed_table_record_stay_with_that_record(tmp_path):
    # The table router sums a variant's two rows of the somatic table into one
    # record (2, 2) and keeps each row's facts with that row's count (1, 1).
    # Those per-row facts equal the clinical observation's counts exactly and
    # must not label it.
    caption = "Table 4. Somatic mutations identified in tumour samples"

    def cell(fact_type, row):
        return {
            "fact_type": fact_type,
            "fact_value": 1,
            "source_table": caption,
            "source_row": str(row),
            "evidence_quote": "| c.68_69delAG | 1 | 1 |",
            "source_location": f"{caption}, row {row} (router+deterministic)",
        }

    summed = _record(
        "BRCA1",
        "p.Glu23fs",
        (2, 2, None),
        [],
        location=f"{caption}, row 1 (router+deterministic)",
    )
    summed.update(
        source_kind="table",
        source_ref=caption,
        fact_provenance=[
            cell(fact_type, row)
            for row in (1, 2)
            for fact_type in ("total_carriers_observed", "affected_count")
        ],
    )
    clinical = _record(
        "BRCA1",
        "p.Glu23fs",
        (1, 1, None),
        ["Clinical features of the index patients."],
        location="Table 2, row 3",
    )
    db = _build(tmp_path, {"5005": [summed, clinical]})

    apply_somatic_germline_check(db)
    apply_trust_gate(db)

    assert _labels(db) == [("5005", 2, SOMATIC), ("5005", 1, UNKNOWN)]
    assert _projection(db) == [
        ("5005", "p.Glu23fs", None, None, None),
        ("5005", "p.Glu23fs", 1, 1, None),
    ]


def test_somatic_statement_about_another_gene_keeps_this_observations_counts(
    tmp_path,
):
    # A BRCA1 observation whose quote names a somatic AKT1 hotspot: the
    # statement is about another gene's variant, so the counts stay trusted.
    db = _build(
        tmp_path,
        {
            "5006": [
                _record(
                    "BRCA1",
                    "p.Glu23fs",
                    (2, 2, 0),
                    ["Both tumours had the AKT1 E17K somatic mutation."],
                )
            ]
        },
    )

    apply_somatic_germline_check(db)
    apply_trust_gate(db)

    assert _labels(db) == [("5006", 2, UNKNOWN)]
    assert _projection(db) == [("5006", "p.Glu23fs", 2, 2, 0)]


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

    def broken(_texts, **_kwargs):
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
