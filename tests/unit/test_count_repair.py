"""Coverage for the deterministic count-repair pass.

Each rule was adopted on measured evidence from the locked Tier-1 baseline, so
the tests pin the behaviour that evidence justifies — including the cases where
a rule must decline to act, which is what keeps it from manufacturing counts.
"""

from __future__ import annotations

import json
import sqlite3

import pytest

from harvesting.migrate_to_sqlite import create_database_schema
from pipeline.count_repair import (
    READER_LANE,
    adopt_figure_counts,
    apply_count_repair,
    figure_context_is_patient_level,
    figure_counts,
    figure_fills,
)
from pipeline.trust_gate import FIGURE_REPAIR_SOURCE, apply_trust_gate


# ----------------------------------------------------------- figure counts


def test_figure_counts_reads_the_serialized_blob():
    notes = json.dumps(
        {
            "carriers": 13,
            "affected": None,
            "unaffected": None,
            "context": "Table 2 carrier counts per variant",
        }
    )
    assert figure_counts(notes) == {"carriers": 13}


def test_a_survival_curve_is_not_a_patient_count():
    """KCNQ1 18713323: a Kaplan-Meier at-risk table yielded 13/8/25/19.

    Those are people remaining at a timepoint, not carriers of the variant.
    """
    notes = json.dumps(
        {"carriers": 13, "context": "Kaplan-Meier plot and patients-at-risk table"}
    )
    assert figure_counts(notes) == {}


@pytest.mark.parametrize(
    "context",
    [
        "Kaplan-Meier survival",
        "patients at risk",
        "cumulative event-free survival",
        "y-axis label",
        "hazard ratio plot",
    ],
)
def test_curve_contexts_are_rejected(context):
    assert not figure_context_is_patient_level(context)


def test_a_missing_context_fails_closed():
    """No description is not evidence of a patient count."""
    assert not figure_context_is_patient_level(None)
    assert not figure_context_is_patient_level("   ")
    assert figure_counts(json.dumps({"carriers": 13})) == {}


def test_figure_counts_tolerates_junk():
    for notes in (None, "", "not json", "[1,2]", json.dumps("scalar")):
        assert figure_counts(notes) == {}


@pytest.mark.parametrize("context", [5, True, ["pedigree"], {"kind": "pedigree"}])
def test_a_context_that_is_not_text_fails_closed(context):
    """A description the reader did not write as text yields nothing, no error."""
    assert not figure_context_is_patient_level(context)
    assert figure_counts(json.dumps({"carriers": 4, "context": context})) == {}


def test_figure_counts_rejects_non_integers():
    notes = json.dumps(
        {"carriers": "13", "affected": 2.5, "unaffected": True, "context": "pedigree"}
    )
    assert figure_counts(notes) == {}


def test_figure_counts_rejects_negatives():
    assert figure_counts(json.dumps({"carriers": -1, "context": "pedigree"})) == {}


def test_adopt_only_applies_to_figure_rows():
    notes = json.dumps({"carriers": 13, "context": "pedigree"})
    assert adopt_figure_counts({"carriers": None}, notes, "llm_text") == {}
    assert adopt_figure_counts({"carriers": None}, notes, "figure") == {"carriers": 13}


def test_adopt_never_overwrites_a_stored_count():
    notes = json.dumps({"carriers": 13, "context": "pedigree"})
    assert adopt_figure_counts({"carriers": 8}, notes, "figure") == {}


def test_adopt_fills_zero_which_is_a_real_count():
    notes = json.dumps({"carriers": 5, "affected": 0, "context": "pedigree"})
    got = adopt_figure_counts({"carriers": None, "affected": None}, notes, "figure")
    assert got == {"carriers": 5, "affected": 0}


# --------------------------------- the rule that was measured and REJECTED


def test_no_arithmetic_derivation_of_unaffected():
    """`unaffected = carriers - affected` must not exist.

    It scored 59/61 on cardiac gold, but every one of those 61 derivations wrote
    0 -- all were carriers == affected rows, 45 with a single carrier, none with
    a cohort of 10+. The arithmetic was never exercised; the rule was a "default
    unaffected to 0", which pipeline/prompts.py forbids verbatim. On a biobank
    cohort it would reclassify never-phenotyped people as confirmed unaffected,
    which pipeline/claim_verifier.py refuses by name.
    """
    import pipeline.count_repair as mod

    assert not hasattr(mod, "derive_unaffected")
    assert "derive_unaffected" not in mod.RULES
    fills = figure_fills(
        {"carriers": 10, "affected": 4, "unaffected": None}, None, "llm_table"
    )
    assert fills == ({}, None)


def test_figure_fills_name_the_lane_that_read_each_count():
    notes = json.dumps(
        {"carriers": 12, "affected": 0, "unaffected": 12, "context": "pedigree"}
    )
    counts = {"carriers": None, "affected": None, "unaffected": None}

    assert figure_fills(counts, notes, "figure") == (
        {
            "carriers": (12, READER_LANE),
            "affected": (0, READER_LANE),
            "unaffected": (12, READER_LANE),
        },
        None,
    )


def test_figure_fills_report_no_change_when_nothing_applies():
    assert figure_fills({"carriers": 5, "affected": 2, "unaffected": 3}, None, "x") == (
        {},
        None,
    )


# ------------------------------------------------------------ database


def _db(tmp_path, rows):
    path = tmp_path / "run.db"
    con = sqlite3.connect(path)
    con.executescript(
        """CREATE TABLE penetrance_data(
             penetrance_id INTEGER PRIMARY KEY, variant_id INTEGER, pmid TEXT,
             total_carriers_observed INTEGER, affected_count INTEGER,
             unaffected_count INTEGER, trust_tier TEXT, trust_reasons TEXT);
           CREATE TABLE variant_papers(
             variant_id INTEGER, pmid TEXT, additional_notes TEXT,
             source_layer TEXT, count_provenance TEXT);"""
    )
    for i, r in enumerate(rows, start=1):
        con.execute(
            "INSERT INTO penetrance_data VALUES(?,?,?,?,?,?,?,?)",
            (
                i,
                i,
                r.get("pmid", "1"),
                r.get("carriers"),
                r.get("affected"),
                r.get("unaffected"),
                r.get("tier"),
                r.get("reasons"),
            ),
        )
        con.execute(
            "INSERT INTO variant_papers(variant_id, pmid, additional_notes, "
            "source_layer, count_provenance) VALUES(?,?,?,?,?)",
            (
                i,
                r.get("pmid", "1"),
                r.get("notes"),
                r.get("layer"),
                r.get("provenance"),
            ),
        )
    con.commit()
    con.close()
    return path


def _counts(path):
    con = sqlite3.connect(path)
    out = list(
        con.execute(
            "SELECT total_carriers_observed, affected_count, unaffected_count "
            "FROM penetrance_data ORDER BY penetrance_id"
        )
    )
    con.close()
    return out


def test_apply_repairs_a_database(tmp_path):
    db = _db(
        tmp_path,
        [
            {
                "carriers": None,
                "layer": "figure",
                "notes": json.dumps(
                    {"carriers": 13, "affected": 5, "context": "pedigree"}
                ),
            },
            # Existing raw observations are never destructively cleared.
            {
                "carriers": 124,
                "affected": 0,
                "unaffected": 124,
                "layer": "llm_text",
                "tier": "quarantine",
                "reasons": '["population_count"]',
            },
            # A real control-cohort finding is likewise untouched.
            {
                "carriers": 1,
                "affected": 0,
                "unaffected": 1,
                "layer": "llm_text",
                "tier": "trusted",
                "reasons": "[]",
            },
        ],
    )
    summary = apply_count_repair(db)
    assert summary["rows_changed"] == 1
    assert summary["adopt_figure_counts"] == 2
    assert _counts(db) == [(13, 5, None), (124, 0, 124), (1, 0, 1)]


def test_apply_is_idempotent(tmp_path):
    db = _db(
        tmp_path,
        [
            {
                "carriers": 124,
                "affected": 0,
                "unaffected": 124,
                "layer": "llm_text",
                "tier": "quarantine",
            },
            {
                "carriers": None,
                "layer": "figure",
                "notes": json.dumps(
                    {"carriers": 4, "affected": 1, "context": "pedigree"}
                ),
            },
        ],
    )
    apply_count_repair(db)
    first = _counts(db)
    second_summary = apply_count_repair(db)
    assert second_summary["rows_changed"] == 0
    assert _counts(db) == first


def test_one_unreadable_figure_note_does_not_stop_the_pass(tmp_path):
    db = _db(
        tmp_path,
        [
            {"layer": "figure", "notes": json.dumps({"carriers": 4, "context": 5})},
            {
                "layer": "figure",
                "notes": json.dumps({"carriers": 7, "context": "pedigree"}),
            },
        ],
    )

    summary = apply_count_repair(db)

    assert summary["rows_changed"] == 1
    assert _counts(db) == [(None, None, None), (7, None, None)]


def test_dry_run_changes_nothing(tmp_path):
    db = _db(
        tmp_path,
        [
            {
                "layer": "figure",
                "notes": json.dumps(
                    {"carriers": 9, "affected": 0, "context": "pedigree"}
                ),
            }
        ],
    )
    before = _counts(db)
    summary = apply_count_repair(db, dry_run=True)
    assert summary["adopt_figure_counts"] == 2
    assert summary["dry_run"] is True
    assert _counts(db) == before
    con = sqlite3.connect(db)
    tables = {r[0] for r in con.execute("SELECT name FROM sqlite_master")}
    con.close()
    assert "count_repair_log" not in tables


def test_every_change_is_logged_reversibly(tmp_path):
    db = _db(
        tmp_path,
        [
            {
                "layer": "figure",
                "notes": json.dumps(
                    {"carriers": 13, "affected": 5, "context": "pedigree"}
                ),
            }
        ],
    )
    apply_count_repair(db)
    con = sqlite3.connect(db)
    log = list(
        con.execute(
            "SELECT field, previous_value, new_value, rule FROM count_repair_log "
            "ORDER BY field"
        )
    )
    con.close()
    assert log == [
        ("affected", None, 5, "adopt_figure_counts"),
        ("carriers", None, 13, "adopt_figure_counts"),
    ]


def test_rules_can_be_selected(tmp_path):
    db = _db(
        tmp_path,
        [
            {
                "carriers": 124,
                "affected": 0,
                "unaffected": 124,
                "layer": "llm_text",
                "tier": "quarantine",
            }
        ],
    )
    summary = apply_count_repair(db, rules={"adopt_figure_counts"})
    assert summary["rows_changed"] == 0
    assert _counts(db) == [(124, 0, 124)]


def test_an_empty_rule_selection_adopts_nothing(tmp_path):
    db = _db(
        tmp_path,
        [
            {
                "carriers": None,
                "layer": "figure",
                "notes": json.dumps(
                    {"carriers": 13, "affected": 5, "context": "pedigree"}
                ),
            }
        ],
    )
    summary = apply_count_repair(db, rules=set())
    assert summary["rows_examined"] == 0
    assert summary["rows_changed"] == 0
    assert _counts(db) == [(None, None, None)]


def test_missing_penetrance_table_is_not_fatal(tmp_path):
    path = tmp_path / "empty.db"
    sqlite3.connect(path).close()
    assert apply_count_repair(path)["rows_changed"] == 0


def test_a_paper_row_with_no_penetrance_row_gets_one_created(tmp_path):
    """The whole point of the figure rule: there is nothing to UPDATE.

    migrate_to_sqlite only writes a penetrance_data row once some count is
    non-null, so every figure row whose counts sit unread in additional_notes
    has no penetrance row at all. Driving from penetrance_data finds zero of
    them — on the four production databases that mistake made the rule a no-op.
    """
    path = tmp_path / "run.db"
    con = sqlite3.connect(path)
    con.executescript(
        """CREATE TABLE penetrance_data(
             penetrance_id INTEGER PRIMARY KEY, variant_id INTEGER, pmid TEXT,
             total_carriers_observed INTEGER, affected_count INTEGER,
             unaffected_count INTEGER, trust_tier TEXT, trust_reasons TEXT);
           CREATE TABLE variant_papers(
             variant_id INTEGER, pmid TEXT, additional_notes TEXT,
             source_layer TEXT);"""
    )
    con.execute(
        "INSERT INTO variant_papers VALUES(?,?,?,?)",
        (
            1,
            "1",
            json.dumps({"carriers": 13, "affected": 5, "context": "pedigree"}),
            "figure",
        ),
    )
    con.commit()
    con.close()

    summary = apply_count_repair(path)
    assert summary["adopt_figure_counts"] == 2
    assert summary["rows_created"] == 1
    # unaffected stays NULL: no lane asserted it, and nothing derives it.
    assert _counts(path) == [(13, 5, None)]


def test_dry_run_counts_the_rows_it_would_create(tmp_path):
    db = _db(
        tmp_path,
        [
            {
                "layer": "figure",
                "notes": json.dumps(
                    {"carriers": 4, "affected": 1, "context": "pedigree"}
                ),
            }
        ],
    )
    # _db always writes a penetrance row, so drop it to model the real shape.
    con = sqlite3.connect(db)
    con.execute("DELETE FROM penetrance_data")
    con.commit()
    con.close()

    summary = apply_count_repair(db, dry_run=True)
    assert summary["rows_created"] == 1
    assert _counts(db) == []


@pytest.mark.parametrize("layer", ["figure", "figure,llm_table", "mixed,figure"])
def test_composite_layer_strings_still_adopt(layer):
    notes = json.dumps({"carriers": 7, "context": "pedigree"})
    assert adopt_figure_counts({"carriers": None}, notes, layer) == {"carriers": 7}


def test_observed_figure_layer_drives_adoption_without_rewriting_primary(tmp_path):
    path = tmp_path / "observed_figure.db"
    con = sqlite3.connect(path)
    con.executescript(
        """CREATE TABLE penetrance_data(
             penetrance_id INTEGER PRIMARY KEY, variant_id INTEGER, pmid TEXT,
             total_carriers_observed INTEGER, affected_count INTEGER,
             unaffected_count INTEGER, trust_tier TEXT, trust_reasons TEXT);
           CREATE TABLE variant_papers(
             variant_id INTEGER, pmid TEXT, additional_notes TEXT,
             source_layer TEXT, observed_source_layers TEXT);
           INSERT INTO variant_papers VALUES(
             1, '1', '{"carriers": 7, "context": "pedigree"}',
             'llm_table', 'llm_table,figure'
           );"""
    )
    con.commit()
    con.close()

    summary = apply_count_repair(path)

    assert summary["adopt_figure_counts"] == 1
    assert _counts(path) == [(7, None, None)]
    con = sqlite3.connect(path)
    assert con.execute("SELECT source_layer FROM variant_papers").fetchone() == (
        "llm_table",
    )
    con.close()


def test_ambiguous_multi_cohort_parent_fails_closed(tmp_path):
    path = tmp_path / "ambiguous.db"
    con = sqlite3.connect(path)
    con.executescript(
        """CREATE TABLE penetrance_data(
             penetrance_id INTEGER PRIMARY KEY, variant_id INTEGER, pmid TEXT,
             total_carriers_observed INTEGER, affected_count INTEGER,
             unaffected_count INTEGER, trust_tier TEXT, trust_reasons TEXT);
           CREATE TABLE variant_papers(
             variant_id INTEGER, pmid TEXT, additional_notes TEXT,
             source_layer TEXT);
           INSERT INTO penetrance_data VALUES(1, 7, '111', NULL, NULL, NULL, 'trusted', '[]');
           INSERT INTO penetrance_data VALUES(2, 7, '111', NULL, NULL, NULL, 'trusted', '[]');
           INSERT INTO variant_papers VALUES(
             7, '111', '{"carriers": 13, "affected": 5, "context": "pedigree"}',
             'figure'
           );"""
    )
    con.commit()
    con.close()

    summary = apply_count_repair(path)

    assert summary["ambiguous_variant_papers"] == 1
    assert summary["rows_changed"] == 0
    assert _counts(path) == [(None, None, None), (None, None, None)]


def test_adopted_figure_fields_are_stamped_but_trust_is_left_to_the_gate(tmp_path):
    """This pass writes values and provenance; the trust columns are not its own.

    It used to set ``trust_tier``/``trust_reasons`` here, which the trust gate
    then rebuilt from scratch a few steps later — so the quarantine was erased
    inside the same run and the adopted counts landed trusted.
    """
    db = _db(
        tmp_path,
        [
            {
                "carriers": None,
                "layer": "figure",
                "notes": json.dumps(
                    {"carriers": 13, "affected": 5, "context": "pedigree"}
                ),
                "tier": "trusted",
                "reasons": "[]",
            }
        ],
    )
    con = sqlite3.connect(db)
    con.execute("DELETE FROM penetrance_data")
    con.commit()
    con.close()

    apply_count_repair(db)

    con = sqlite3.connect(db)
    tier, reasons = con.execute(
        "SELECT trust_tier, trust_reasons FROM penetrance_data"
    ).fetchone()
    provenance = json.loads(
        con.execute("SELECT count_provenance FROM variant_papers").fetchone()[0]
    )
    con.close()
    assert tier is None and reasons is None
    assert provenance["carriers_source"] == FIGURE_REPAIR_SOURCE
    assert provenance["affected_source"] == FIGURE_REPAIR_SOURCE
    assert provenance["carriers_count_type"] == "per_variant_carriers"


def test_trust_gate_quarantines_exactly_the_adopted_figure_fields(tmp_path):
    """The end-to-end contract: Step 3.45 adopts, Step 3.7 rules on what it adopted.

    Runs the real gate rather than asserting on count-repair's own writes,
    because the defect this pins was invisible to either step in isolation — each
    behaved correctly alone and the second silently undid the first.
    """
    db = tmp_path / "run.db"
    create_database_schema(db)
    con = sqlite3.connect(db)
    con.execute("INSERT INTO papers (pmid, gene_symbol) VALUES ('111','KCNH2')")
    con.execute(
        "INSERT INTO variants (variant_id, gene_symbol, protein_notation) "
        "VALUES (1,'KCNH2','p.A614V')"
    )
    # affected is already supplied by a text layer, so only carriers is adopted.
    con.execute(
        "INSERT INTO variant_papers (variant_id, pmid, additional_notes, source_layer) "
        "VALUES (?,?,?,?)",
        (1, "111", json.dumps({"carriers": 13, "context": "pedigree"}), "figure"),
    )
    con.execute(
        "INSERT INTO penetrance_data (variant_id, pmid, affected_count) VALUES (1,'111',5)"
    )
    con.commit()
    con.close()

    apply_count_repair(db)
    apply_trust_gate(db)

    con = sqlite3.connect(db)
    tier, reasons_raw, field_trust_raw, carriers, affected = con.execute(
        "SELECT trust_tier, trust_reasons, field_trust, total_carriers_observed, "
        "affected_count FROM penetrance_data"
    ).fetchone()
    con.close()

    field_trust = json.loads(field_trust_raw)
    assert tier == "quarantine"
    assert "figure_count_unverified:total_carriers" in json.loads(reasons_raw)
    # Field-scoped: the vision-read carrier total is masked, the text-sourced
    # affected count on the same row is not. And the projection field name is
    # `total_carriers`, not the provenance spelling `carriers`.
    assert field_trust["total_carriers"] == "quarantine"
    assert field_trust["affected"] == "trusted"
    assert "carriers" not in field_trust
    # The raw counts survive either way — quarantine masks, it does not delete.
    assert (carriers, affected) == (13, 5)


def test_unreadable_inputs_name_what_is_missing(tmp_path):
    """A missing *column* must not be reported as a missing table.

    The driving query sat under a bare `except sqlite3.OperationalError` that
    logged "no variant_papers table" for either cause, so a DB whose
    variant_papers predates the `source_layer` migration reported
    rows_examined=0 and the run looked like it had nothing to repair rather
    than like it could not look.
    """
    db = tmp_path / "legacy.db"
    con = sqlite3.connect(db)
    con.executescript(
        """CREATE TABLE penetrance_data(
             penetrance_id INTEGER PRIMARY KEY, variant_id INTEGER, pmid TEXT,
             total_carriers_observed INTEGER, affected_count INTEGER,
             unaffected_count INTEGER);
           CREATE TABLE variant_papers(
             variant_id INTEGER, pmid TEXT, additional_notes TEXT);"""
    )
    con.commit()
    con.close()

    summary = apply_count_repair(db)

    assert summary["rows_examined"] == 0
    assert "source_layer" in summary["skipped_reason"]
    assert "no variant_papers table" not in summary["skipped_reason"]


def test_missing_variant_papers_table_is_still_named_plainly(tmp_path):
    db = tmp_path / "empty.db"
    con = sqlite3.connect(db)
    con.executescript(
        """CREATE TABLE penetrance_data(
             penetrance_id INTEGER PRIMARY KEY, variant_id INTEGER, pmid TEXT,
             total_carriers_observed INTEGER, affected_count INTEGER,
             unaffected_count INTEGER);"""
    )
    con.commit()
    con.close()

    summary = apply_count_repair(db)

    assert summary["rows_examined"] == 0
    assert "no variant_papers table" in summary["skipped_reason"]


# ------------------------------------------------- cDNA/protein codon bridge


@pytest.mark.parametrize(
    "cdna,protein,relation",
    [
        # GCN -> GTN is valine from every alanine codon.
        ("c.1841C>T", "p.A614V", "encodes"),
        ("c.1841C>T", "p.Ala614Val", "encodes"),
        # GGN -> AGN is serine from GGT/GGC and arginine from GGA/GGG.
        ("c.1810G>A", "p.G604S", "may_encode"),
        ("c.1810G>A", "p.Gly604Arg", "may_encode"),
        ("c.2587C>T", "p.R863X", "may_encode"),
        ("c.2587C>T", "p.Arg863*", "may_encode"),
        # Another allele at the same codon.
        ("c.1810G>T", "p.G604S", None),
        ("c.1810G>A", "p.G604A", None),
        # A reference base no codon of the residue has there.
        ("c.1810C>T", "p.G604S", None),
        # Another codon, an intronic offset, or not a substitution.
        ("c.1813G>A", "p.G604S", None),
        ("c.1810+1G>A", "p.G604S", None),
        ("c.1810delG", "p.G604S", None),
        ("c.1810G>A", "p.G604fs", None),
    ],
)
def test_a_cdna_names_a_protein_change_only_when_its_codon_gives_it(
    cdna, protein, relation
):
    from pipeline.count_repair import _codon_relation

    assert _codon_relation(cdna, protein, "KCNH2") == relation
