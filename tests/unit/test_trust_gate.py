"""Gold-free per-fact trust gate: pure structural rules + DB soft-quarantine."""

import json
import sqlite3

import pytest

from harvesting.migrate_to_sqlite import create_database_schema
from pipeline import trust_gate
from pipeline.trust_gate import apply_trust_gate, decide_tier, evaluate_fact


def test_clean_fact_is_trusted():
    assert evaluate_fact({"carriers": 10, "affected": 6, "unaffected": 3}) == []
    assert decide_tier([]) == "trusted"


def test_arith_inconsistent_parts_exceed_whole():
    # 8 affected + 5 unaffected cannot come from 10 carriers.
    reasons = evaluate_fact({"carriers": 10, "affected": 8, "unaffected": 5})
    assert "arith_inconsistent" in reasons
    assert decide_tier(reasons) == "quarantine"


def test_arith_ok_when_parts_within_total():
    assert evaluate_fact({"carriers": 20, "affected": 8, "unaffected": 5}) == []


def test_count_is_total_role():
    reasons = evaluate_fact(
        {"carriers": 400}, provenance={"carriers_count_type": "cohort_total"}
    )
    assert reasons == ["count_is_total"]


def test_family_count_is_not_an_individual_carrier_count():
    reasons = evaluate_fact(
        {"carriers": 12}, provenance={"carriers_count_type": "family_count"}
    )
    assert reasons == ["family_count_not_carrier"]


def test_population_count_by_label_and_by_ceiling():
    by_label = evaluate_fact(
        {"carriers": 250}, provenance={"carriers_column_label": "gnomAD allele count"}
    )
    assert "population_count" in by_label
    by_ceiling = evaluate_fact({"carriers": 250_000})
    assert "population_count" in by_ceiling


@pytest.mark.parametrize(
    "label, masked",
    [
        ("AC", True),
        ("AN", True),
        ("gnomAD AC/AN", True),
        ("ac", True),
        (" an ", True),
        ("Het AC (ExAC)", True),
        # The article "an" is not the allele-number abbreviation.
        ("(B) An RFLP assay for KCNQ1 c793t.", False),
        ("Carriers in an extended pedigree", False),
        ("n (%)", False),
    ],
)
def test_population_label_reads_ac_and_an_as_abbreviations_only(label, masked):
    reasons = evaluate_fact(
        {"carriers": 4}, provenance={"carriers_column_label": label}
    )
    assert ("population_count" in reasons) is masked


def test_paper_outlier():
    stats = {"carriers_median": 4, "carriers_n": 5}
    assert "paper_outlier" in evaluate_fact({"carriers": 92}, paper_stats=stats)
    # near the median -> not an outlier
    assert evaluate_fact({"carriers": 6}, paper_stats=stats) == []


def test_row_bound_count_outranks_the_outlier_rule_and_nothing_else():
    stats = {"carriers_median": 4, "carriers_n": 5}
    assert (
        evaluate_fact({"carriers": 92}, paper_stats=stats, source_bound_row_count=True)
        == []
    )
    # The row check answers the magnitude heuristic only: a population label, a
    # denominator role and impossible arithmetic still mask the count.
    assert evaluate_fact(
        {"carriers": 92, "affected": 95},
        provenance={
            "carriers_column_label": "gnomAD allele count",
            "carriers_count_type": "cohort_total",
        },
        paper_stats=stats,
        source_bound_row_count=True,
    ) == ["arith_inconsistent", "count_is_total", "population_count"]


def test_paper_outlier_needs_enough_rows():
    # too few carrier rows in the paper -> median is unreliable, no outlier call
    stats = {"carriers_median": 4, "carriers_n": 2}
    assert evaluate_fact({"carriers": 92}, paper_stats=stats) == []


def test_labelled_deterministic_table_count_outranks_paper_median():
    stats = {"carriers_median": 2, "carriers_n": 185}
    provenance = {
        "carriers_column_label": "n",
        "carriers_count_type": "per_variant_carrier",
        "_carriers_fact_source_layer": "regex_table",
        "_carriers_fact_source_location": "Fixed-width table",
        "_carriers_fact_source_column": "n",
    }

    assert "paper_outlier" not in evaluate_fact(
        {"carriers": 69}, provenance=provenance, paper_stats=stats
    )

    # Current migrations persist the table header separately from the generic
    # location. The header need not contain the literal word "table".
    provenance["_carriers_fact_source_table"] = (
        "SCN5A mutations Exon Aminoacid changes Effect n"
    )
    assert "paper_outlier" not in evaluate_fact(
        {"carriers": 69}, provenance=provenance, paper_stats=stats
    )


def test_model_authored_or_unlabelled_outlier_still_quarantines():
    stats = {"carriers_median": 2, "carriers_n": 185}
    model_authored = {
        "carriers_column_label": "n",
        "carriers_count_type": "per_variant_carrier",
        "_carriers_fact_source_layer": "llm_table",
        "_carriers_fact_source_location": "Table 2",
        "_carriers_fact_source_column": "n",
    }
    unlabelled = {
        "carriers_column_label": None,
        "carriers_count_type": "per_variant_carrier",
        "_carriers_fact_source_layer": "regex_table",
        "_carriers_fact_source_location": "Fixed-width table",
    }

    assert "paper_outlier" in evaluate_fact(
        {"carriers": 69}, provenance=model_authored, paper_stats=stats
    )
    assert "paper_outlier" in evaluate_fact(
        {"carriers": 69}, provenance=unlabelled, paper_stats=stats
    )


def test_multiple_reasons_accumulate():
    reasons = evaluate_fact(
        {"carriers": 250_000, "affected": 300_000, "unaffected": 0},
        provenance={"carriers_count_type": "screened_n"},
    )
    assert set(reasons) >= {"arith_inconsistent", "count_is_total", "population_count"}


def test_rule_version_is_stable_and_tagged():
    # tg7 masks observations the somatic-versus-germline check labelled
    # tumour-only; tg8 trusts a corroborated figure fill only with a valid audit
    # record. tg9 can verify a carrier numerator in its original Results.
    # The prefix is bumped deliberately so stored facts pin those
    # decisions.
    version = trust_gate.rule_version()
    assert version.startswith("tg11-")
    assert version == trust_gate.rule_version()


def test_tumour_only_observation_masks_every_count_field():
    counts = {"carriers": 4, "affected": 3, "unaffected": 1}
    assert evaluate_fact(counts, origin_label="somatic") == ["somatic_observation"]
    assert trust_gate._fields_masked_by("somatic_observation") == (
        trust_gate.COUNT_TRUST_FIELDS
    )
    # Every other label is a flag only, and an absent label changes nothing.
    for label in ("ambiguous", "germline", "unknown", None):
        assert evaluate_fact(counts, origin_label=label) == []


def test_recovered_count_without_per_variant_role_is_quarantined():
    """A count written by recovery must prove a per-variant role to be trusted."""
    unproven = evaluate_fact(
        {"carriers": 12},
        provenance={"carriers_source": "count_recovery"},
    )
    assert "recovered_count_unverified" in unproven

    proven = evaluate_fact(
        {"carriers": 12},
        provenance={
            "carriers_source": "count_recovery",
            "carriers_count_type": "per_variant_carriers",
            "carriers_column_label": "Carriers",
        },
    )
    assert "recovered_count_unverified" not in proven

    mislabelled = evaluate_fact(
        {"carriers": 12},
        provenance={
            "carriers_source": "count_recovery",
            "carriers_count_type": "cohort_total",
        },
    )
    assert "recovered_count_unverified" in mislabelled
    assert "count_is_total" in mislabelled


def test_study_type_mismatch_quarantines_review_functional_gwas():
    reasons = evaluate_fact(
        {"carriers": 12, "affected": 8},
        study_context={"study_design": "review_meta"},
    )
    assert "study_type_mismatch" in reasons
    reasons_fn = evaluate_fact(
        {"carriers": 3},
        study_context={"study_design": "functional_invitro"},
    )
    assert "study_type_mismatch" in reasons_fn


def test_population_study_strengthens_population_count():
    reasons = evaluate_fact(
        {"carriers": 80},
        study_context={"study_design": "cohort_biobank"},
    )
    assert "population_count" in reasons
    # Small clinical counts on case series stay clean on this rule alone.
    assert (
        evaluate_fact(
            {"carriers": 5},
            study_context={"study_design": "case_series"},
        )
        == []
    )


def test_population_study_keeps_audited_closed_patient_row_partition():
    provenance = {
        "carriers_count_type": "per_variant_carrier",
        "affected_count_type": "derived_from_patient_rows",
        "unaffected_count_type": "derived_from_patient_rows",
        "affected_source": "patient_row_phenotype_v2",
        "unaffected_source": "patient_row_phenotype_v2",
        "affected_column_label": "CPVT syncope | ACA",
        "unaffected_column_label": "CPVT syncope | ACA",
    }
    counts = {"carriers": 62, "affected": 17, "unaffected": 42, "uncertain": 3}

    assert (
        evaluate_fact(
            counts,
            provenance=provenance,
            study_context={"study_design": "cohort_population"},
        )
        == []
    )

    # A model-declared role without the code-owned audit stamps does not get
    # the exemption.
    provenance.pop("affected_source")
    provenance.pop("unaffected_source")
    assert "population_count" in evaluate_fact(
        counts,
        provenance=provenance,
        study_context={"study_design": "cohort_population"},
    )

    # A one-sided stamp or an incomplete four-way partition also fails closed.
    provenance["affected_source"] = "patient_row_phenotype_v2"
    assert "population_count" in evaluate_fact(
        counts,
        provenance=provenance,
        study_context={"study_design": "cohort_population"},
    )
    provenance["unaffected_source"] = "patient_row_phenotype_v2"
    assert "population_count" in evaluate_fact(
        {**counts, "uncertain": None},
        provenance=provenance,
        study_context={"study_design": "cohort_population"},
    )


def _seed(conn, pid, pmid, counts, count_provenance=None):
    conn.execute("INSERT OR IGNORE INTO papers (pmid) VALUES (?)", (pmid,))
    conn.execute(
        "INSERT INTO variants (variant_id, gene_symbol, protein_notation) "
        "VALUES (?, 'KCNH2', ?)",
        (pid, f"p.V{pid}M"),
    )
    conn.execute(
        "INSERT INTO variant_papers (variant_id, pmid, count_provenance) "
        "VALUES (?, ?, ?)",
        (pid, pmid, json.dumps(count_provenance) if count_provenance else None),
    )
    conn.execute(
        "INSERT INTO penetrance_data (penetrance_id, variant_id, pmid, "
        "total_carriers_observed, affected_count, unaffected_count) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            pid,
            pid,
            pmid,
            counts.get("carriers"),
            counts.get("affected"),
            counts.get("unaffected"),
        ),
    )


def test_apply_trust_gate_soft_quarantines_and_preserves_counts(tmp_path):
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        _seed(conn, 1, "111", {"carriers": 10, "affected": 6, "unaffected": 3})
        _seed(conn, 2, "111", {"carriers": 200_000})  # population ceiling
        conn.commit()
    finally:
        conn.close()

    stats = apply_trust_gate(db)
    assert stats["trusted"] == 1
    assert stats["quarantine"] == 1
    assert stats["by_reason"].get("population_count") == 1
    assert stats["rule_version"].startswith("tg11-")

    conn = sqlite3.connect(db)
    try:
        rows = {
            r[0]: r
            for r in conn.execute(
                "SELECT penetrance_id, trust_tier, trust_reasons, "
                "total_carriers_observed FROM penetrance_data"
            )
        }
    finally:
        conn.close()

    assert rows[1][1] == "trusted"
    assert rows[2][1] == "quarantine"
    assert "population_count" in rows[2][2]
    # soft-quarantine: the raw count is preserved, never NULLed.
    assert rows[2][3] == 200_000


def test_apply_trust_gate_retains_only_source_supported_table_outlier(tmp_path):
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        for pid, carriers in enumerate((1, 1, 2, 3), start=1):
            _seed(conn, pid, "30059973", {"carriers": carriers})
        _seed(
            conn,
            69,
            "30059973",
            {"carriers": 69},
            count_provenance={
                "carriers_column_label": "n",
                "carriers_count_type": "per_variant_carrier",
            },
        )
        conn.execute(
            "UPDATE variant_papers SET source_layer='regex_table', "
            "source_location='Fixed-width table' WHERE variant_id=69"
        )

        for pid, carriers in enumerate((1, 1, 2, 3), start=101):
            _seed(conn, pid, "22338672", {"carriers": carriers})
        _seed(
            conn,
            156,
            "22338672",
            {"carriers": 56},
            count_provenance={"carriers_count_type": "per_variant_carrier"},
        )
        conn.execute(
            "UPDATE variant_papers SET source_layer='llm_text', "
            "source_location='Results' WHERE variant_id=156"
        )
        conn.commit()
    finally:
        conn.close()

    stats = apply_trust_gate(db)
    assert stats["paper_outlier_source_supported"] == 1
    assert stats["by_reason"] == {"paper_outlier": 1}

    conn = sqlite3.connect(db)
    try:
        retained = conn.execute(
            "SELECT trust_tier, trust_reasons FROM penetrance_data WHERE variant_id=69"
        ).fetchone()
        quarantined = conn.execute(
            "SELECT trust_tier, trust_reasons FROM penetrance_data WHERE variant_id=156"
        ).fetchone()
    finally:
        conn.close()

    assert retained == ("trusted", "[]")
    assert quarantined[0] == "quarantine"
    assert json.loads(quarantined[1]) == ["paper_outlier"]


def test_apply_trust_gate_masks_family_count_only_from_carrier_total(tmp_path):
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        _seed(
            conn,
            1,
            "111",
            {"carriers": 12, "affected": 7},
            count_provenance={"carriers_count_type": "family_count"},
        )
        conn.commit()
    finally:
        conn.close()

    stats = apply_trust_gate(db)
    assert stats["quarantine"] == 1
    assert stats["by_reason"] == {"family_count_not_carrier": 1}

    conn = sqlite3.connect(db)
    try:
        row = conn.execute(
            "SELECT total_carriers_observed, affected_count, trust_tier, "
            "trust_reasons, field_trust FROM penetrance_data"
        ).fetchone()
    finally:
        conn.close()

    assert row[:2] == (12, 7)  # raw evidence remains auditable
    assert row[2] == "quarantine"
    assert "family_count_not_carrier" in json.loads(row[3])
    assert json.loads(row[4]) == {
        "affected": "trusted",
        "total_carriers": "quarantine",
        "unaffected": "trusted",
        "uncertain": "trusted",
    }


def test_control_arm_polymorphism_withholds_the_whole_observation(tmp_path):
    """A quarantine removes an observation or leaves it whole.

    PMID 26401487 Table 10 gives SCN5A S1074R genotype counts for 46 probands,
    69 relatives and 150 controls: 29 case carriers, 80 control carriers. The
    variant is not in gnomAD, so the control-arm guard is the only rule that
    fires. Masking the 80 controls while trusting the 29 cases left a numerator
    with no denominator from the paper or from gnomAD.
    """
    counts = {"carriers": 159, "affected": 29, "unaffected": 80, "uncertain": 50}
    provenance = {
        "carriers_count_type": "per_variant_carrier",
        "affected_count_type": "case",
        "unaffected_count_type": "unaffected_control",
    }
    assert evaluate_fact(
        counts, provenance, gnomad_af_popmax=None, maf_policy="asymmetric_gnomad"
    ) == ["control_arm_polymorphism"]
    assert set(trust_gate._fields_masked_by("control_arm_polymorphism")) == set(
        trust_gate.COUNT_TRUST_FIELDS
    )

    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        _seed(conn, 1, "26401487", counts, provenance)
        # Same paper, a family-ascertained row with no control arm: untouched.
        _seed(conn, 2, "26401487", {"carriers": 5, "affected": 3, "unaffected": 2})
        conn.commit()
    finally:
        conn.close()

    stats = apply_trust_gate(db, maf_policy="asymmetric_gnomad")
    assert stats["by_reason"].get("control_arm_polymorphism") == 1

    conn = sqlite3.connect(db)
    try:
        rows = {
            r[0]: r[1:]
            for r in conn.execute(
                "SELECT penetrance_id, affected_count, unaffected_count, "
                "trust_tier, field_trust FROM penetrance_data"
            )
        }
    finally:
        conn.close()
    # Raw counts are never rewritten; only the trusted projection changes.
    assert rows[1][:2] == (29, 80)
    assert rows[1][2] == "quarantine"
    masked = json.loads(rows[1][3])
    assert {field for field, state in masked.items() if state != "trusted"} == set(
        trust_gate.COUNT_TRUST_FIELDS
    )
    assert rows[2][2] == "trusted"


def test_reasons_that_keep_affected_but_mask_unaffected_are_enumerated():
    """Keeping affected while masking unaffected needs a stated justification.

    Add a reason here only with the source of the denominator that replaces
    the masked count.
    """
    asymmetric = {
        reason
        for reason in set(trust_gate.RULE_IDS) | set(trust_gate.REASON_FIELDS)
        if "unaffected" in trust_gate._fields_masked_by(reason)
        and "affected" not in trust_gate._fields_masked_by(reason)
    }
    assert asymmetric == {
        # Masks a zero nobody reported; no observed carrier is dropped.
        "implied_unaffected_zero",
        # Both fire only at a gnomAD popmax frequency of 1% or more, so gnomAD
        # supplies the unaffected denominator.
        "common_polymorphism_ba1_unaffected",
        "common_polymorphism_bs1_unaffected",
    }


def test_apply_trust_gate_is_idempotent(tmp_path):
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        _seed(conn, 1, "111", {"carriers": 10, "affected": 6, "unaffected": 3})
        conn.commit()
    finally:
        conn.close()
    first = apply_trust_gate(db)
    second = apply_trust_gate(db)
    assert first["trusted"] == second["trusted"] == 1
    assert first["quarantine"] == second["quarantine"] == 0


def test_apply_trust_gate_preserves_composed_paper_field_mask(tmp_path):
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        _seed(conn, 1, "111", {"carriers": 10, "affected": 6, "unaffected": 3})
        conn.execute(
            "UPDATE penetrance_data SET trust_tier='quarantine', "
            "trust_reasons=?, trust_rule_version='tg2-old|pfcg1-seal', "
            "field_trust=?, trust_sources='[\"paper_final_check\"]' "
            "WHERE penetrance_id=1",
            (
                '["paper_final_check:column_role_mismatch:high:affected"]',
                '{"total_carriers":"trusted","affected":"quarantine",'
                '"unaffected":"trusted","uncertain":"trusted"}',
            ),
        )
        conn.commit()
    finally:
        conn.close()

    stats = apply_trust_gate(db)
    assert stats["quarantine"] == 1

    conn = sqlite3.connect(db)
    try:
        row = conn.execute(
            "SELECT affected_count, trust_reasons, trust_rule_version, "
            "field_trust, trust_sources FROM penetrance_data WHERE penetrance_id=1"
        ).fetchone()
    finally:
        conn.close()
    assert row[0] == 6
    assert "paper_final_check:column_role_mismatch:high:affected" in row[1]
    assert "pfcg1-seal" in row[2]
    assert json.loads(row[3])["affected"] == "quarantine"
    assert json.loads(row[3])["total_carriers"] == "trusted"
    assert json.loads(row[4]) == ["paper_final_check"]


def test_apply_trust_gate_dedupes_multiple_extraction_metadata_rows(tmp_path):
    """A pmid with >1 extraction_metadata row must not fan a fact out once per
    row (which double-counts stats and lets an arbitrary row win the tier). The
    latest metadata row (max extraction_id) decides the study context."""
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        _seed(conn, 1, "111", {"carriers": 10, "affected": 6, "unaffected": 3})
        # Two metadata rows for the same pmid. The OLDER (extraction_id=1) is a
        # review (study_type_mismatch -> quarantine); the NEWER (extraction_id=2)
        # is a case series (clean). The newer must win.
        conn.execute(
            "INSERT INTO extraction_metadata (extraction_id, pmid, study_design) "
            "VALUES (1, '111', 'review_meta')"
        )
        conn.execute(
            "INSERT INTO extraction_metadata (extraction_id, pmid, study_design) "
            "VALUES (2, '111', 'case_series')"
        )
        conn.commit()
    finally:
        conn.close()

    stats = apply_trust_gate(db)
    # Exactly one fact tiered — no fan-out (would be 2 before the fix).
    assert stats["trusted"] + stats["quarantine"] == 1
    # Latest metadata (case_series) wins -> trusted, not the older review_meta.
    assert stats["trusted"] == 1
    assert stats["quarantine"] == 0

    conn = sqlite3.connect(db)
    try:
        tier = conn.execute(
            "SELECT trust_tier FROM penetrance_data WHERE penetrance_id = 1"
        ).fetchone()[0]
    finally:
        conn.close()
    assert tier == "trusted"


def test_negative_count_is_quarantined():
    reasons = evaluate_fact({"carriers": 10, "affected": -1})
    assert "negative_count" in reasons
    assert "arith_inconsistent" in reasons
    assert decide_tier(reasons) == "quarantine"


def test_full_partition_must_equal_total():
    # affected + unaffected + uncertain all reported but sum != total.
    reasons = evaluate_fact(
        {"carriers": 10, "affected": 4, "unaffected": 3, "uncertain": 1}
    )
    assert "arith_inconsistent" in reasons


def test_full_partition_that_balances_is_clean():
    assert (
        evaluate_fact({"carriers": 10, "affected": 6, "unaffected": 3, "uncertain": 1})
        == []
    )


def test_partial_partition_under_total_is_left_alone():
    # uncertain is None -> not a full partition -> a residual of unphenotyped
    # carriers is fine, not an inconsistency.
    assert evaluate_fact({"carriers": 20, "affected": 8, "unaffected": 5}) == []


def _implied_zero_counts():
    return {"carriers": 12, "affected": 12, "unaffected": 0}


def test_implied_unaffected_zero_fires_for_cohort_design():
    reasons = evaluate_fact(
        _implied_zero_counts(),
        provenance={"unaffected_column_label": None, "unaffected_count_type": None},
        study_context={"study_design": "cohort_population"},
    )
    assert "implied_unaffected_zero" in reasons


def test_implied_unaffected_zero_fires_for_family_cascade_ascertainment():
    reasons = evaluate_fact(
        _implied_zero_counts(),
        study_context={"ascertainment": "family_cascade"},
    )
    assert "implied_unaffected_zero" in reasons


def test_implied_unaffected_zero_dormant_on_unknown_design():
    # Cardiac legacy default: no study_design -> the derived zero is trusted.
    assert "implied_unaffected_zero" not in evaluate_fact(
        _implied_zero_counts(), study_context={}
    )


def test_implied_unaffected_zero_dormant_for_case_report():
    assert "implied_unaffected_zero" not in evaluate_fact(
        _implied_zero_counts(), study_context={"study_design": "case_report"}
    )


def test_implied_unaffected_zero_dormant_when_unaffected_is_sourced():
    # A real unaffected column reporting 0 is trusted even in a cohort study.
    reasons = evaluate_fact(
        _implied_zero_counts(),
        provenance={
            "unaffected_column_label": "Unaffected carriers",
            "unaffected_count_type": "per_variant_carrier",
        },
        study_context={"study_design": "cohort_population"},
    )
    assert "implied_unaffected_zero" not in reasons


def test_implied_unaffected_zero_masks_only_unaffected_field(tmp_path):
    db = str(tmp_path / "t.db")
    create_database_schema(db)
    conn = sqlite3.connect(db)
    try:
        conn.execute(
            "INSERT INTO variants (variant_id, gene_symbol, protein_notation) "
            "VALUES (1, 'BRCA1', 'p.C61G')"
        )
        conn.execute("INSERT INTO papers (pmid, title) VALUES ('1', 't')")
        conn.execute(
            "INSERT INTO variant_papers (variant_id, pmid, count_provenance) "
            "VALUES (1, '1', ?)",
            (
                json.dumps(
                    {"unaffected_column_label": None, "unaffected_count_type": None}
                ),
            ),
        )
        conn.execute(
            "INSERT INTO penetrance_data (penetrance_id, variant_id, pmid, "
            "total_carriers_observed, affected_count, unaffected_count) "
            "VALUES (1, 1, '1', 12, 12, 0)"
        )
        conn.execute(
            "INSERT INTO extraction_metadata (pmid, study_design) VALUES ('1', 'cohort_population')"
        )
        conn.commit()
    finally:
        conn.close()

    apply_trust_gate(db)

    conn = sqlite3.connect(db)
    try:
        row = conn.execute(
            "SELECT trust_tier, field_trust, affected_count, unaffected_count "
            "FROM penetrance_data WHERE penetrance_id = 1"
        ).fetchone()
    finally:
        conn.close()
    tier, field_trust_raw, affected, unaffected = row
    field_trust = json.loads(field_trust_raw)
    assert tier == "quarantine"
    # Only the unaffected field is masked; affected/total stay trusted.
    assert field_trust["unaffected"] == "quarantine"
    assert field_trust["affected"] == "trusted"
    assert field_trust["total_carriers"] == "trusted"
    # Raw counts are never mutated.
    assert affected == 12 and unaffected == 0


def _figure_provenance(**corroboration):
    """Carriers, affected and unaffected all filled from a figure."""
    provenance = {
        "carriers_source": "figure_count_repair",
        "affected_source": "figure_count_repair",
        "unaffected_source": "figure_count_repair",
    }
    for field, record in corroboration.items():
        provenance[f"{field}_source"] = "figure_count_corroborated"
        provenance[f"{field}_corroboration"] = record
    return provenance


_FIGURE_COUNTS = {"carriers": 4, "affected": 2, "unaffected": 1}


def _audit(rule="same_count_in_text", quote="Four carriers of p.Arg835Gln.", **extra):
    """A corroborated audit record of the current audit version."""
    return {
        "status": "corroborated",
        "rule": rule,
        "quote": quote,
        "version": trust_gate.FIGURE_CORROBORATION_VERSION,
        **extra,
    }


def test_corroborated_figure_fill_is_trusted_field_by_field():
    provenance = _figure_provenance(
        carriers=_audit(),
        affected=_audit(rule="pedigree_partition_text_carriers"),
    )

    reasons = evaluate_fact(
        _FIGURE_COUNTS, provenance=provenance, figure_promotion=True
    )

    assert reasons == ["figure_count_unverified:unaffected"]


def test_a_corroborated_fill_is_masked_while_promotion_is_off():
    """The gate applies promotion itself; the stamp alone never unmasks."""
    provenance = _figure_provenance(
        carriers=_audit(),
        affected=_audit(rule="pedigree_partition_text_carriers"),
    )

    reasons = evaluate_fact(_FIGURE_COUNTS, provenance=provenance)

    assert reasons == [
        "figure_count_unverified:affected",
        "figure_count_unverified:total_carriers",
        "figure_count_unverified:unaffected",
    ]


@pytest.mark.parametrize(
    "record",
    [
        None,
        _audit(quote="  "),
        _audit(rule="pedigree_partition_text_carriers"),
        {**_audit(), "status": "uncorroborated"},
        _audit(rule="made_up"),
        {**_audit(), "version": "figure-corroboration-v2"},
        {key: value for key, value in _audit().items() if key != "version"},
    ],
    ids=[
        "no-record",
        "no-quote",
        "partition-rule-on-carriers",
        "uncorroborated",
        "unknown-rule",
        "older-audit-version",
        "no-audit-version",
    ],
)
def test_corroborated_label_without_a_valid_audit_stays_masked(record):
    provenance = _figure_provenance()
    provenance["carriers_source"] = "figure_count_corroborated"
    if record is not None:
        provenance["carriers_corroboration"] = record

    reasons = evaluate_fact(
        _FIGURE_COUNTS, provenance=provenance, figure_promotion=True
    )

    assert "figure_count_unverified:total_carriers" in reasons


def test_rule_version_pins_the_versions_of_the_code_it_reads(monkeypatch):
    """A new somatic rule, a new audit, or the promotion setting re-versions tg8."""
    base = trust_gate.rule_version()

    assert trust_gate.rule_version(figure_promotion=True) != base
    monkeypatch.setattr(trust_gate, "OBSERVATION_RULE_VERSION", "somatic_next")
    assert trust_gate.rule_version() != base
    monkeypatch.undo()
    monkeypatch.setattr(trust_gate, "FIGURE_CORROBORATION_VERSION", "audit-next")
    assert trust_gate.rule_version() != base
    monkeypatch.undo()
    assert trust_gate.rule_version() == base


def test_figure_corroboration_constants_match_count_repair():
    from pipeline import count_repair
    from pipeline import somatic_germline_qc

    assert (
        trust_gate.FIGURE_CORROBORATED_SOURCE == count_repair.FIGURE_CORROBORATED_SOURCE
    )
    assert set(trust_gate.FIGURE_CORROBORATION_RULES) == {
        count_repair.RULE_SAME_COUNT_IN_TEXT,
        count_repair.RULE_PEDIGREE_PARTITION,
    }
    assert trust_gate.FIGURE_CORROBORATION_VERSION == count_repair.CORROBORATION_VERSION
    assert (
        trust_gate.OBSERVATION_RULE_VERSION
        == somatic_germline_qc.OBSERVATION_RULE_VERSION
    )


def test_population_numerator_is_bound_to_a_primary_source_and_masks_phenotypes(
    tmp_path,
):
    from benchmarks.codex_paper_eval.db_to_predictions import rows_for_gene

    db = tmp_path / "cohort.db"
    source = tmp_path / "111_FULL_CONTEXT.md"
    quote = "73 carriers among 1,204 participants"
    source.write_text(
        f"### Results\nThe p.V1M variant was observed in our cohort ({quote})."
    )
    conn = create_database_schema(str(db))
    try:
        _seed(
            conn,
            1,
            "111",
            {"carriers": 73, "affected": 20, "unaffected": 0},
            {"carriers_count_type": "per_variant_carrier"},
        )
        conn.execute("UPDATE variant_papers SET source_layer='llm_text'")
        conn.execute(
            "INSERT INTO extraction_metadata (pmid, study_design, source_file) VALUES ('111','cohort_biobank',?)",
            (str(source),),
        )
        conn.execute(
            """
            INSERT INTO fact_provenance
            (fact_hash, variant_id, pmid, fact_type, fact_value, source_layer, provenance_kind, evidence_quote)
            VALUES ('test', 1, '111', 'total_carriers_observed', '73', 'llm_text', 'explicit', ?)
        """,
            (quote,),
        )
        conn.commit()
    finally:
        conn.close()
    first = apply_trust_gate(db)
    assert first["by_reason"]["population_phenotype_unverified"] == 1
    from pipeline.paper_final_check_gate import apply_paper_final_check_gate

    apply_paper_final_check_gate(db)
    rows, _ = rows_for_gene(db, {"111"}, set(), trust_mode="trusted")
    row = rows["111"][0]
    assert (row["carriers"], row["affected"], row["unaffected"]) == (73, None, None)
    assert row["source_verified_carrier_numerator"] is True
    # The archived quote is insufficient after the actual source changes.
    source.write_text("### Results\nAn unrelated allele was studied.")
    assert apply_trust_gate(db)["by_reason"]["population_count"] == 1


@pytest.mark.parametrize(
    "heading,statement,quote,value",
    [
        (
            "Discussion",
            "The p.V1M variant had 73 carriers among 1,204 people.",
            "73 carriers among 1,204 people",
            73,
        ),
        (
            "Results",
            "The p.V1M variant had 73 carriers among 1,204 people in gnomAD.",
            "73 carriers among 1,204 people",
            73,
        ),
        (
            "Results",
            "Previous studies of p.V1M found 73 carriers among 1,204 people.",
            "73 carriers among 1,204 people",
            73,
        ),
        (
            "Results",
            "We found p.V1M and p.T6I in 73 carriers among 1,204 people.",
            "73 carriers among 1,204 people",
            73,
        ),
        (
            "Results",
            "We found p.T6I in 73 carriers among 1,204 people.",
            "73 carriers among 1,204 people",
            73,
        ),
        (
            "Results",
            "We found p.V1M in 73 families among 1,204 people.",
            "73 families among 1,204 people",
            73,
        ),
        (
            "Results",
            "For p.V1M, 73 alleles among 1,204 chromosomes were observed.",
            "73 alleles among 1,204 chromosomes",
            73,
        ),
        (
            "Results",
            "We found p.V1M in 73 carriers among 1,204 people.",
            "73 carriers among 1,204 people",
            1204,
        ),
        (
            "Results",
            "We found p.V1M in 73 carriers among 1,204 people.",
            "74 carriers among 1,204 people",
            74,
        ),
        (
            "Results",
            "We found p.V1M in 73 carriers among 1,204 people.",
            "73 carriers among 1,204 people",
            173,
        ),
        (
            "Results",
            "We estimated 73 carriers among 1,204 people with p.V1M.",
            "73 carriers among 1,204 people",
            73,
        ),
    ],
)
def test_population_numerator_rejects_unbound_role_or_source(
    tmp_path, heading, statement, quote, value
):
    from pipeline.study_carrier_numerator import (
        results_clauses,
        verifies_carrier_numerator,
    )

    source = tmp_path / "112_FULL_CONTEXT.md"
    source.write_text(f"### {heading}\n{statement}")
    assert not verifies_carrier_numerator(
        results_clauses(str(source), "112"), quote, value, "KCNH2", "p.V1M", None
    )


@pytest.mark.parametrize(
    "statement",
    [
        "We did not find p.V1M in 73 carriers among 1,204 people.",
        "We could have found p.V1M in 73 carriers among 1,204 people.",
        "We detected p.V1M in 173 carriers among 1,204 people.",
        "#### Prior cohort\nThe p.V1M variant had 73 carriers among 1,204 people.",
        "An invited subgroup for p.V1M had 73 carriers among 1,204 people.",
    ],
)
def test_source_numerator_excludes_qualified_results_and_substring_counts(
    tmp_path, statement
):
    from pipeline.study_carrier_numerator import (
        results_clauses,
        verifies_carrier_numerator,
    )

    source = tmp_path / "113_FULL_CONTEXT.md"
    source.write_text("### Results\n" + statement)
    assert not verifies_carrier_numerator(
        results_clauses(str(source), "113"),
        "73 carriers among 1,204 people",
        73,
        "KCNH2",
        "p.V1M",
        None,
    )


def test_source_verified_numerator_keeps_its_own_allele_and_evidence_on_merge():
    from benchmarks.codex_paper_eval.db_to_predictions import merge_same_variant

    rows = [
        {
            "variant": "V6M c.5G>A",
            "carriers": None,
            "affected": None,
            "unaffected": None,
            "source_layer": "regex_table",
            "source_location": "Reference catalog",
        },
        {
            "variant": "p.V6M c.16G>A",
            "carriers": 73,
            "affected": None,
            "unaffected": None,
            "source_layer": "llm_text",
            "source_location": "Clinical cohort Results",
            "source_verified_carrier_numerator": True,
        },
    ]
    (row,) = merge_same_variant(rows, "KCNH2")
    assert (row["variant"], row["carriers"], row["source_location"]) == (
        "p.V6M c.16G>A",
        73,
        "Clinical cohort Results",
    )
