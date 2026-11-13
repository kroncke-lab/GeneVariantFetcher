"""Safety properties for source adjudication, endpoint partition and pooling."""

import json

import pandas as pd
import pytest

from scripts.build_source_adjudication import adjudicate, sha256, verify_evidence


@pytest.fixture
def observed():
    return pd.DataFrame(
        [
            dict(
                source_row_id="original:1",
                key="N3124I",
                pmid="1",
                affected=7,
                unaffected=6,
                female_affected=0,
                female_unaffected=0,
                status="excluded",
                eligibility_reason="unresolved_source_sex_germline_or_breast_endpoint",
            ),
            dict(
                source_row_id="original:2",
                key="D2723H",
                pmid="2",
                affected=1,
                unaffected=0,
                female_affected=0,
                female_unaffected=0,
                status="excluded",
                eligibility_reason="unresolved_source_sex_germline_or_breast_endpoint",
            ),
        ]
    )


@pytest.fixture
def review(tmp_path):
    p = tmp_path / "source.md"
    p.write_text(
        "Women with breast cancer: seven cases. Six ovarian cancer cases. Blood DNA.\n"
    )
    return {
        "decisions": [
            {
                "review_id": "breast_partition",
                "selector": {"pmid": "1", "keys": ["N3124I"]},
                "state": "included",
                "reason": "ovarian cases do not establish breast negatives",
                "sex": "female",
                "endpoint": "breast_cancer",
                "germline_status": "germline",
                "study_design": "case_only",
                "counts": {"affected": 7, "unaffected": None},
                "evidence": [
                    {
                        "path": "source.md",
                        "sha256": sha256(p),
                        "anchors": ["Women with breast cancer", "Blood DNA."],
                    }
                ],
            }
        ]
    }


def test_missing_adjudication_is_unresolved_not_excluded(observed, tmp_path):
    out, _ = adjudicate(observed, {"decisions": []}, tmp_path)
    assert out.adjudication_state.eq("unresolved").all()
    assert out.female_breast_affected.isna().all()
    assert not out.pooling_allowed.any()
    assert out.raw_affected.tolist() == [7, 1]


def test_partition_does_not_impute_zero_unaffected(observed, review, tmp_path):
    out, receipts = adjudicate(observed, review, tmp_path)
    first = out.iloc[0]
    assert first.adjudication_state == "included"
    assert first.female_breast_affected == 7
    assert pd.isna(first.female_breast_unaffected)
    assert first.raw_unaffected == 6
    assert out.iloc[1].adjudication_state == "unresolved"
    assert not out.pooling_allowed.any()
    assert receipts[0]["anchor_lines"] == [1, 1]


def test_female_cannot_be_inferred_from_breast_endpoint(observed, review, tmp_path):
    review["decisions"][0]["sex"] = "unknown"
    with pytest.raises(ValueError, match="female breast germline"):
        adjudicate(observed, review, tmp_path)


def test_source_changes_and_missing_anchors_fail_closed(observed, review, tmp_path):
    (tmp_path / "source.md").write_text("Replaced source")
    with pytest.raises(ValueError, match="hash mismatch"):
        adjudicate(observed, review, tmp_path)
    evidence = review["decisions"][0]["evidence"]
    evidence[0]["sha256"] = sha256(tmp_path / "source.md")
    with pytest.raises(ValueError, match="anchor missing"):
        verify_evidence(evidence, tmp_path)


def test_conflicting_decisions_never_silently_override(observed, review, tmp_path):
    second = json.loads(json.dumps(review["decisions"][0]))
    second["review_id"] = "conflicting"
    review["decisions"].append(second)
    with pytest.raises(ValueError, match="Conflicting decisions"):
        adjudicate(observed, review, tmp_path)


def test_explicit_counts_cannot_broadcast_to_multiple_variants(
    observed, review, tmp_path
):
    observed.loc[1, "pmid"] = "1"
    review["decisions"][0]["selector"] = {"pmid": "1"}
    with pytest.raises(ValueError, match="exactly one observation"):
        adjudicate(observed, review, tmp_path)


def test_quarantine_cannot_leak_counts(observed, review, tmp_path):
    review["decisions"][0]["state"] = "quarantined"
    out, _ = adjudicate(observed, review, tmp_path)
    assert out.iloc[0].adjudication_state == "quarantined"
    assert pd.isna(out.iloc[0].female_breast_affected)
    assert pd.isna(out.iloc[0].female_breast_unaffected)
    assert out.iloc[0].raw_affected == 7


def test_family_partition_keeps_explicit_female_negatives(observed, review, tmp_path):
    decision = review["decisions"][0]
    decision["study_design"] = "family"
    decision["counts"] = {"affected": 2, "unaffected": 5}
    out, _ = adjudicate(observed, review, tmp_path)
    assert out.iloc[0].female_breast_unaffected == 5
    assert out.iloc[0].raw_unaffected == 6
    assert not out.iloc[0].pooling_allowed


def test_verified_phenotype_does_not_override_unresolved_germline(
    observed, review, tmp_path
):
    decision = review["decisions"][0]
    decision.update(
        state="unresolved",
        germline_status="unknown",
        source_partition={"affected": 0, "unaffected": 1},
    )
    out, _ = adjudicate(observed, review, tmp_path)
    assert out.iloc[0].source_partition_affected == 0
    assert out.iloc[0].source_partition_unaffected == 1
    assert pd.isna(out.iloc[0].female_breast_affected)
    assert pd.isna(out.iloc[0].female_breast_unaffected)


def test_control_only_partition_has_unknown_affected(observed, review, tmp_path):
    decision = review["decisions"][0]
    decision["study_design"] = "control_only"
    decision["counts"] = {"affected": 0, "unaffected": 5}
    out, _ = adjudicate(observed, review, tmp_path)
    assert pd.isna(out.iloc[0].female_breast_affected)
    assert out.iloc[0].female_breast_unaffected == 5


@pytest.mark.parametrize(
    "value", [True, False, -1, 1.5, float("nan"), float("inf"), "2"]
)
@pytest.mark.parametrize("field", ["counts", "source_partition"])
def test_invalid_explicit_counts_are_rejected(observed, review, tmp_path, value, field):
    review["decisions"][0][field] = {"affected": value, "unaffected": None}
    with pytest.raises(ValueError, match="finite nonnegative integers"):
        adjudicate(observed, review, tmp_path)


def test_workbook_evidence_is_cell_and_hash_verified(tmp_path):
    import openpyxl

    path = tmp_path / "supplement.xlsx"
    book = openpyxl.Workbook()
    book.active.title = "Cases"
    book.active["A1"] = "Sample ID"
    book.active["B2"] = "p.Ile2627Phe"
    book.save(path)
    book.close()
    evidence = [
        {
            "path": path.name,
            "sha256": sha256(path),
            "worksheet": "Cases",
            "cells": {"A1": "Sample ID", "B2": "p.Ile2627Phe"},
        }
    ]
    assert verify_evidence(evidence, tmp_path) == evidence
    evidence[0]["cells"]["B2"] = "other"
    with pytest.raises(ValueError, match="cell mismatch"):
        verify_evidence(evidence, tmp_path)
