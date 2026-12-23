"""The whole-paper reader leaves ``affected`` null on case tables; code projects it.

The reader prompt reserves the case-table projection for code. These tests pin
the reader-lane half of that bargain in ``adapt_whole_paper_result``: a table
the classifier certifies as a disease case series receives ``affected =
carriers`` with a code-owned stamp and its tier, and every refusal that keeps a
carrier count from being read as a diagnosis.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any, Optional

import pytest

from pipeline.count_provenance import TABLE_COHORT_PHENOTYPE_SOURCE
from pipeline.table_cohort_phenotype import (
    TIER_TITLE,
    PaperContext,
    classify_table_cohort,
    paper_context,
)
from pipeline.whole_paper_adapter import (
    adapt_whole_paper_result,
    load_and_gate_gene,
    reader_projection_study_veto,
)

REFERRAL_TITLE = (
    "Spectrum and prevalence of mutations from 2,500 consecutive unrelated "
    "patients referred for long QT syndrome genetic testing"
)
CASE_CAPTION = "Table 2. KCNH2 mutations identified in patients with long QT syndrome."
BRS_REFERRAL_TITLE = (
    "An international compendium of mutations in the SCN5A-encoded cardiac "
    "sodium channel in patients referred for Brugada syndrome genetic testing"
)
BRS_COMPENDIUM_CAPTION = (
    "Table 4 Compendium of Brugada syndrome-associated SCN5A mutations"
)
ASSOCIATION_REFUSAL = "variant_association_without_case_ascertainment"


def _packet(
    title: str,
    caption: str,
    *,
    column: str = "No. of patients",
    rows: tuple[tuple[str, int], ...] = (("A614V", 4), ("R582C", 2)),
) -> str:
    body = "\n".join(f"| {name} | {count} |" for name, count in rows)
    return f"# {title}\n\n## Results\n\n{caption}\n| Mutation | {column} |\n|---|---|\n{body}\n"


def _row(
    name: str,
    protein: str,
    carriers: int,
    *,
    table: str = "Table 2",
    column: str = "No. of patients",
    affected: Optional[int] = None,
    unaffected: Optional[int] = None,
    count_type: str = "per_variant_carrier",
) -> dict[str, Any]:
    evidence: dict[str, Any] = {
        "carriers": {
            "quote": "=",
            "locator": "=",
            "column": column,
            "count_type": count_type,
        }
    }
    for field, value in (("affected", affected), ("unaffected", unaffected)):
        if value is not None:
            evidence[field] = {
                "quote": "=",
                "locator": "=",
                "column": field,
                "count_type": "unknown",
            }
    return {
        "variant": name,
        "protein_notation": protein,
        "carriers": carriers,
        "affected": affected,
        "unaffected": unaffected,
        "uncertain": None,
        "evidence_quote": f"| {name} | {carriers} |",
        "source_location": f"{table}, row {name}",
        "count_evidence": evidence,
    }


def _adapt(
    tmp_path: Path,
    packet: str,
    rows: list[dict[str, Any]],
    *,
    study_type: str = "Retrospective clinical case series of unrelated probands",
    **extra: Any,
) -> tuple[dict[str, Any], dict[str, Any]]:
    path = tmp_path / "900001_FULL_CONTEXT.md"
    raw = packet.encode("utf-8")
    path.write_bytes(raw)
    result = {
        "gene": "KCNH2",
        "pmid": "900001",
        "study_type": study_type,
        "request_binding": {"source_sha256": hashlib.sha256(raw).hexdigest()},
        "variants": rows,
        **{k: v for k, v in extra.items() if k in {"study_design", "ascertainment"}},
    }
    kwargs = {k: v for k, v in extra.items() if k == "project_table_cohort"}
    return adapt_whole_paper_result(result, source_path=path, **kwargs)


def _counts(doc: dict[str, Any]) -> dict[str, tuple[Any, Any, Any]]:
    return {
        v["protein_notation"]: (
            v["penetrance_data"]["total_carriers_observed"],
            v["penetrance_data"]["affected_count"],
            v["penetrance_data"]["unaffected_count"],
        )
        for v in doc["variants"]
    }


DEFAULT_ROWS = [
    _row("A614V", "p.Ala614Val", 4),
    _row("R582C", "p.Arg582Cys", 2),
]


def test_caption_named_case_series_projects_affected_and_stamps_it(tmp_path):
    doc, audit = _adapt(
        tmp_path, _packet("KCNH2 mutation screening", CASE_CAPTION), DEFAULT_ROWS
    )

    assert _counts(doc) == {"p.Ala614Val": (4, 4, None), "p.Arg582Cys": (2, 2, None)}
    for variant in doc["variants"]:
        provenance = variant["count_provenance"]
        assert provenance["affected_count_type"] == "case"
        assert provenance["affected_source"] == TABLE_COHORT_PHENOTYPE_SOURCE
        assert provenance["affected_cohort_tier"] == "count_column_names_cases"
        derivation = variant["phenotype_derivation"]
        assert derivation["protocol_version"] == TABLE_COHORT_PHENOTYPE_SOURCE
        assert derivation["lane"] == "whole_paper_reader"
        assert derivation["guarded_counts_without_projection"] == {
            "affected": None,
            "unaffected": None,
        }
        flag = variant["whole_paper_adapter_flags"]["affected"]
        assert flag["raw"] is None and flag["resolved"] is not None
        facts = {f["fact_type"]: f for f in variant["fact_provenance"]}
        assert facts["affected_count"]["count_type"] == "case"
    assert [r["tier"] for r in audit["projected_table_cohort_rows"]] == [
        "count_column_names_cases"
    ] * 2
    assert audit["refused_table_cohort_projections"] == {}


def test_title_ascertained_referral_series_is_projected_under_its_own_tier(tmp_path):
    packet = _packet(REFERRAL_TITLE, "Supplemental Table 1")
    rows = [
        _row("A614V", "p.Ala614Val", 4, table="Supplemental Table 1"),
        _row("R582C", "p.Arg582Cys", 2, table="Supplemental Table 1"),
    ]
    doc, audit = _adapt(
        tmp_path,
        packet,
        rows,
        study_type="Retrospective clinical genetic-testing referral cohort",
    )

    assert _counts(doc) == {"p.Ala614Val": (4, 4, None), "p.Arg582Cys": (2, 2, None)}
    tiers = {v["count_provenance"]["affected_cohort_tier"] for v in doc["variants"]}
    assert tiers == {"title_ascertainment"}


def test_switch_off_leaves_the_reader_abstention_untouched(tmp_path):
    doc, audit = _adapt(
        tmp_path,
        _packet("KCNH2 mutation screening", CASE_CAPTION),
        DEFAULT_ROWS,
        project_table_cohort=False,
    )

    assert _counts(doc) == {
        "p.Ala614Val": (4, None, None),
        "p.Arg582Cys": (2, None, None),
    }
    assert audit["table_cohort_projection"]["enabled"] is False
    assert all("phenotype_derivation" not in v for v in doc["variants"])


@pytest.mark.parametrize(
    "study_type, token",
    [
        (
            "Multinational, family-based observational LQT1 registry cohort",
            "family-based",
        ),
        ("Registry-based follow-up cohort of Finnish adults", "registry"),
        (
            "Observational cohort of genetically confirmed KCNQ1 carriers",
            "genetically confirmed",
        ),
        ("Retrospective postmortem genetic case series", "postmortem"),
        ("Molecular autopsy of sudden unexplained death in the young", "autopsy"),
        ("Antepartum intrauterine fetal death case series", "fetal death"),
        ("Clinical whole-exome sequencing referral laboratory cohort", "exome"),
        ("Genetic screening with family follow-up of probands", "family follow-up"),
    ],
)
def test_reader_described_noncase_cohorts_are_never_projected(
    tmp_path, study_type, token
):
    doc, audit = _adapt(
        tmp_path,
        _packet(REFERRAL_TITLE, CASE_CAPTION),
        DEFAULT_ROWS,
        study_type=study_type,
    )

    assert _counts(doc) == {
        "p.Ala614Val": (4, None, None),
        "p.Arg582Cys": (2, None, None),
    }
    assert audit["table_cohort_projection"]["study_veto"] == f"study_type:{token}"
    assert audit["refused_table_cohort_projections"] == {
        f"reader_study_type:{token}": {"rows": 2, "carriers": 6}
    }


def test_closed_enum_family_or_population_design_is_never_projected(tmp_path):
    packet = _packet(REFERRAL_TITLE, CASE_CAPTION)
    for extra, reason in (
        ({"study_design": "family_segregation"}, "study_design:family_segregation"),
        ({"ascertainment": "family_cascade"}, "ascertainment:family_cascade"),
        (
            {"ascertainment": "population_screening"},
            "ascertainment:population_screening",
        ),
    ):
        doc, audit = _adapt(tmp_path, packet, DEFAULT_ROWS, **extra)
        assert all(v[1] is None for v in _counts(doc).values()), extra
        assert audit["table_cohort_projection"]["study_veto"] == reason
    assert (
        reader_projection_study_veto(
            {"study_type": "Case series"}, "case_series", "proband_referral"
        )
        is None
    )


def test_a_table_with_any_phenotype_split_is_read_not_projected(tmp_path):
    packet = _packet(
        "KCNH2 mutation screening",
        CASE_CAPTION,
        rows=(("A614V", 4), ("R582C", 2), ("G628S", 9)),
    )
    rows = [
        _row("A614V", "p.Ala614Val", 4),
        _row("R582C", "p.Arg582Cys", 2),
        # One row where the reader found unaffected carriers in the same table.
        _row("G628S", "p.Gly628Ser", 9, affected=6, unaffected=3),
    ]
    doc, audit = _adapt(tmp_path, packet, rows)

    counts = _counts(doc)
    assert counts["p.Ala614Val"] == (4, None, None)
    assert counts["p.Arg582Cys"] == (2, None, None)
    assert audit["refused_table_cohort_projections"] == {
        "table_reports_phenotype_split": {"rows": 2, "carriers": 6}
    }


def test_identifier_columns_are_not_counts(tmp_path):
    packet = _packet(
        "KCNH2 mutations in patients with long QT syndrome",
        CASE_CAPTION,
        column="Case number",
    )
    rows = [
        _row("A614V", "p.Ala614Val", 4, column="Case number"),
        _row("R582C", "p.Arg582Cys", 2, column="Case number"),
    ]
    doc, audit = _adapt(tmp_path, packet, rows)

    assert all(v[1] is None for v in _counts(doc).values())
    assert audit["refused_table_cohort_projections"] == {
        "count_column_is_identifier": {"rows": 2, "carriers": 6}
    }


def test_classifier_refusals_stay_refusals(tmp_path):
    """An association caption, a carrier table and a bare table certify nothing."""
    for title, caption, reason in (
        (
            "KCNH2 mutation screening",
            "Table 2. Compendium of long QT syndrome-associated KCNH2 mutations",
            ASSOCIATION_REFUSAL,
        ),
        (
            "KCNH2 mutation screening",
            "Table 2. KCNH2 mutation carriers and their relatives",
            "caption_excluded:carriers",
        ),
        ("KCNH2 mutation screening", "Table 2. KCNH2 variants", "no_cohort_evidence"),
    ):
        column = "n" if reason == "no_cohort_evidence" else "No. of patients"
        rows = [
            _row("A614V", "p.Ala614Val", 4, column=column),
            _row("R582C", "p.Arg582Cys", 2, column=column),
        ]
        doc, audit = _adapt(tmp_path, _packet(title, caption, column=column), rows)
        assert all(v[1] is None for v in _counts(doc).values()), caption
        assert list(audit["refused_table_cohort_projections"]) == [reason], caption


def _classify(caption: str, column: str, title: str, **options: Any):
    options.setdefault("allow_title_tier", True)
    options.setdefault("title_outranks_variant_association", True)
    return classify_table_cohort(
        caption,
        column,
        paper=paper_context("", title=title, sentences=False),
        **options,
    )


def test_association_caption_defers_to_a_title_that_ascertains_the_same_disease():
    """SCN5A 20129283: the title says who was counted, the caption says what
    the variants are associated with."""
    for column in ("No. of unrelated individuals", "No. of unrelatedindividuals"):
        decision = _classify(BRS_COMPENDIUM_CAPTION, column, BRS_REFERRAL_TITLE)
        assert (decision.role, decision.tier) == ("case", TIER_TITLE), column
        assert decision.reason == "title_ascertainment"
        # The audit record keeps the caption as printed.
        assert decision.caption == BRS_COMPENDIUM_CAPTION
    # A subtype label belongs to the title's disease.
    assert (
        _classify(
            "Table 3 Summary of KCNH2 LQT2-associated variants",
            "No. of patients",
            REFERRAL_TITLE,
        ).tier
        == TIER_TITLE
    )


def test_association_caption_still_refuses_without_that_title_evidence():
    column = "No. of unrelated individuals"
    refusals = {
        "option off (deterministic lane)": _classify(
            BRS_COMPENDIUM_CAPTION,
            column,
            BRS_REFERRAL_TITLE,
            title_outranks_variant_association=False,
        ),
        "title tier off": _classify(
            BRS_COMPENDIUM_CAPTION, column, BRS_REFERRAL_TITLE, allow_title_tier=False
        ),
        "title names no cohort": _classify(
            BRS_COMPENDIUM_CAPTION, column, "SCN5A mutation screening"
        ),
        "title ascertains another disease": _classify(
            BRS_COMPENDIUM_CAPTION, column, REFERRAL_TITLE
        ),
        "second association names another disease": _classify(
            "Table 4 Brugada syndrome-associated and LQT3-associated SCN5A mutations",
            column,
            BRS_REFERRAL_TITLE,
        ),
        "caption cohort is only suspected": _classify(
            "LQT2-associated variants in patients referred for suspected LQTS",
            "No. of patients",
            REFERRAL_TITLE,
        ),
        "caption names its own cohort": _classify(
            "Brugada syndrome-related mutations in patients",
            "No. of patients",
            BRS_REFERRAL_TITLE,
        ),
        "sentence evidence is not a title": classify_table_cohort(
            BRS_COMPENDIUM_CAPTION,
            column,
            paper=PaperContext(
                quote="Patients with Brugada syndrome were studied.",
                disease_terms=["Brugada"],
            ),
            allow_paper_tier=True,
            allow_title_tier=True,
            title_outranks_variant_association=True,
        ),
        "generic disease word": _classify(
            "Table 2 Syndrome-associated mutations",
            column,
            "Mutations in patients with a syndrome",
        ),
    }
    for label, decision in refusals.items():
        assert decision.role is None, label
        assert decision.reason == ASSOCIATION_REFUSAL, label


def test_compendium_table_is_projected_when_the_title_ascertains_its_disease(
    tmp_path,
):
    caption = "Table 2. Compendium of long QT syndrome-associated KCNH2 mutations"
    doc, audit = _adapt(
        tmp_path,
        _packet(REFERRAL_TITLE, caption),
        DEFAULT_ROWS,
        study_type="Retrospective clinical genetic-testing referral cohort",
    )
    assert _counts(doc) == {"p.Ala614Val": (4, 4, None), "p.Arg582Cys": (2, 2, None)}
    assert {v["count_provenance"]["affected_cohort_tier"] for v in doc["variants"]} == {
        "title_ascertainment"
    }
    assert audit["refused_table_cohort_projections"] == {}

    # A count the reader itself read as affected is checked by the same rule.
    claimed = [
        _row("A614V", "p.Ala614Val", 4, affected=4),
        _row("R582C", "p.Arg582Cys", 2, affected=2),
    ]
    for row in claimed:
        row["count_evidence"]["affected"] = {
            "quote": "=",
            "locator": "=",
            "column": "No. of patients",
            "count_type": "case",
        }
    doc, audit = _adapt(tmp_path, _packet(REFERRAL_TITLE, caption), claimed)
    assert _counts(doc) == {"p.Ala614Val": (4, 4, None), "p.Arg582Cys": (2, 2, None)}
    assert audit["demoted_unverified_case_rows"] == []


def test_compendium_table_stays_refused_for_other_cohorts(tmp_path):
    lqts = "Table 2. Compendium of long QT syndrome-associated KCNH2 mutations"
    brs = "Table 2. Compendium of Brugada syndrome-associated KCNH2 mutations"
    for title, caption, study_type, reason in (
        (REFERRAL_TITLE, brs, "Retrospective referral cohort", ASSOCIATION_REFUSAL),
        (
            REFERRAL_TITLE,
            lqts,
            "International registry of genotyped families",
            "reader_study_type:registry",
        ),
    ):
        doc, audit = _adapt(
            tmp_path, _packet(title, caption), DEFAULT_ROWS, study_type=study_type
        )
        assert all(v[1] is None for v in _counts(doc).values()), (caption, reason)
        assert list(audit["refused_table_cohort_projections"]) == [reason]
    # With the switch off the reader's own claim on such a table is cleared,
    # exactly as before this exception existed.
    claimed = [_row("A614V", "p.Ala614Val", 4, affected=4)]
    claimed[0]["count_evidence"]["affected"] = {
        "quote": "=",
        "locator": "=",
        "column": "No. of patients",
        "count_type": "case",
    }
    doc, audit = _adapt(
        tmp_path, _packet(REFERRAL_TITLE, lqts), claimed, project_table_cohort=False
    )
    assert _counts(doc)["p.Ala614Val"] == (4, None, None)
    assert ASSOCIATION_REFUSAL in audit["demoted_unverified_case_rows"][0]["rule"]


def test_family_counts_and_prose_counts_are_not_projected(tmp_path):
    packet = _packet("KCNH2 mutation screening", CASE_CAPTION) + (
        "\nWe also identified T613M in 3 patients with long QT syndrome.\n"
    )
    rows = [
        _row("A614V", "p.Ala614Val", 4, count_type="family_count"),
        {
            "variant": "T613M",
            "protein_notation": "p.Thr613Met",
            "carriers": 3,
            "affected": None,
            "unaffected": None,
            "uncertain": None,
            "evidence_quote": "We also identified T613M in 3 patients with long QT syndrome.",
            "source_location": "Results",
            "count_evidence": {
                "carriers": {
                    "quote": "=",
                    "locator": "=",
                    "column": "patients",
                    "count_type": "per_variant_carrier",
                }
            },
        },
    ]
    doc, audit = _adapt(tmp_path, packet, rows)

    assert all(v[1] is None for v in _counts(doc).values())
    assert audit["refused_table_cohort_projections"] == {
        "not_a_table_row": {"rows": 1, "carriers": 3}
    }


def test_reader_supplied_phenotype_is_never_overwritten(tmp_path):
    packet = _packet("KCNH2 mutation screening", CASE_CAPTION)
    rows = [
        _row("A614V", "p.Ala614Val", 4, affected=3),
        _row("R582C", "p.Arg582Cys", 2),
    ]
    doc, audit = _adapt(tmp_path, packet, rows)

    counts = _counts(doc)
    # 3 of 4 affected is a split the reader read: its own row keeps it, and the
    # rest of the table is left unprojected.
    assert counts["p.Ala614Val"][1] == 3
    assert counts["p.Arg582Cys"][1] is None


def test_projected_count_survives_the_database_and_trust_gate(tmp_path):
    doc, _ = _adapt(
        tmp_path, _packet("KCNH2 mutation screening", CASE_CAPTION), DEFAULT_ROWS
    )
    out = tmp_path / "db"
    out.mkdir()
    result = load_and_gate_gene("KCNH2", [doc], out, vf_db=None)

    for stage in ("pre_trust_rows", "post_trust_rows"):
        rows = result[stage]["900001"]
        assert sorted(r["affected"] for r in rows) == [2, 4], stage
        assert sorted(r["carriers"] for r in rows) == [2, 4], stage
        assert all(r["unaffected"] is None for r in rows), stage
