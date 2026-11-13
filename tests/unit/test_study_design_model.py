"""Regressions for sampling design, unchanged population handling and leakage."""

import math
import hashlib
import json

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("scipy")
from scipy.stats import nchypergeom_fisher

from utils.study_design_model import (
    BaselineCalibration,
    CaseControlEvidence,
    CohortEvidence,
    association_map,
    calibrated_log_posterior,
    fit_feature_odds,
    evidence_against_noncarrier_reference,
    legacy_beta_mean,
    mechanism_route,
    validate_independent_pool,
)


def row(a=4, u=6, cases=200, controls=300, **kwargs):
    values = dict(
        study_id="S1",
        allele_id="c.1A>G",
        case_carriers=a,
        control_carriers=u,
        sampled_cases=cases,
        sampled_controls=controls,
        denominator_source="Table 1",
        endpoint="breast cancer",
        sex="female",
    )
    values.update(kwargs)
    return CaseControlEvidence(**values)


def baseline(**kwargs):
    values = dict(
        noncarrier_risk=0.1,
        endpoint="breast cancer",
        sex="female",
        horizon="age 80",
        population="test population",
        source="test only",
        compatibility_verified=True,
    )
    values.update(kwargs)
    return BaselineCalibration(**values)


@pytest.mark.parametrize(
    "a,u,cases,controls,odds",
    [(4, 6, 200, 300, 1), (10, 2, 100, 500, 8), (0, 5, 30, 50, 0.2)],
)
def test_exact_likelihood_matches_scipy(a, u, cases, controls, odds):
    evidence = row(a, u, cases, controls)
    got, score = evidence.conditional().evaluate(math.log(odds))
    dist = nchypergeom_fisher(cases + controls, cases, a + u, odds)
    assert got == pytest.approx(dist.logpmf(a), abs=1e-9)
    assert score == pytest.approx(a - dist.mean(), abs=1e-9)


def test_sampling_ratio_neutral_fraction_is_not_penetrance():
    evidence = row(20, 80, 2000, 8000)
    assert evidence.neutral_case_fraction == 0.2
    assert association_map([evidence])["odds_ratio_map"] == pytest.approx(1, abs=1e-5)
    assert association_map([row(20, 80, 5000, 5000)])["odds_ratio_map"] < 0.3


@pytest.mark.parametrize(
    "kwargs",
    [
        {"controls": 0, "u": 0},
        {"a": 201},
        {"a": -1},
        {"a": 1.5},
        {"a": True},
        {"a": np.bool_(True)},
        {"denominator_source": ""},
    ],
)
def test_unverified_or_impossible_sampling_is_rejected(kwargs):
    with pytest.raises(ValueError):
        row(**kwargs)


def test_overlap_unknown_and_duplicate_strata_refused():
    with pytest.raises(ValueError, match="independence"):
        validate_independent_pool([row(), row(study_id="S2")])
    with pytest.raises(ValueError, match="Overlapping"):
        validate_independent_pool(
            [
                row(cohort_ids=("BCAC",), independence_verified=True),
                row(study_id="S2", cohort_ids=("BCAC",), independence_verified=True),
            ]
        )
    with pytest.raises(ValueError, match="Duplicate"):
        validate_independent_pool([row(), row()])
    validate_independent_pool(
        [
            row(cohort_ids=("BBJ",), independence_verified=True),
            row(study_id="S2", cohort_ids=("independent",), independence_verified=True),
        ]
    )


def test_absolute_risk_requires_compatible_baseline():
    with pytest.raises(ValueError, match="unidentified"):
        calibrated_log_posterior(0.5, 0.1, [row()], baseline=None)
    with pytest.raises(ValueError, match="compatibility"):
        calibrated_log_posterior(
            0.5, 0.1, [row()], baseline=baseline(compatibility_verified=False)
        )
    with pytest.raises(ValueError, match="sex"):
        calibrated_log_posterior(0.5, 0.1, [row()], baseline=baseline(sex="male"))


def test_gnomad_term_and_s_are_unchanged():
    assert legacy_beta_mean(0.12, 9, 2, 7) == (10 * 0.12 + 9) / (10 + 9 + 2 + 7)
    without = calibrated_log_posterior(0.4, 0.12, [row()], baseline=baseline())
    with_g = calibrated_log_posterior(
        0.4, 0.12, [row()], baseline=baseline(), gnomad_unaffected=7
    )
    assert with_g - without == pytest.approx(7 * math.log(0.6))


@pytest.mark.parametrize(
    "protein,cdna,expected",
    [
        ("R2336H", "NM_000059.4:c.7007G>A", "splice"),
        ("I2675V", "c.8023A>G", "splice"),
        ("I2675V", None, "splice_identity_review"),
        ("G2508S", "c.7007G>A", "identity_review"),
        ("G2508S", "c.7522G>A", "protein_missense"),
        ("Q3026X", None, "truncating_control"),
    ],
)
def test_mechanism_is_allele_specific(protein, cdna, expected):
    assert mechanism_route("BRCA2", protein, cdna) == expected


def test_training_only_preprocessing_and_finite_missing_predictions():
    rows = [
        row(a=2, u=8, allele_id="a"),
        row(a=8, u=2, allele_id="b"),
        row(a=6, u=4, allele_id="c"),
    ]
    model = fit_feature_odds(
        rows, np.array([[0.0, np.nan], [1.0, np.nan], [0.5, np.nan]])
    )
    assert model.median.tolist() == [0.5, 0.0]
    assert model.center.tolist() == [0.5, 0.0]
    before = model.center.copy()
    assert np.isfinite(model.predict_log_odds(np.array([[10000.0, np.nan]]))).all()
    np.testing.assert_array_equal(model.center, before)
    assert (
        model.predict_log_odds(np.array([[1.0, 0.0]]))[0]
        > model.predict_log_odds(np.array([[0.0, 0.0]]))[0]
    )


def test_no_clinical_risk_from_empty_carrier_row():
    assert association_map([row(a=0, u=0)])["odds_ratio_map"] == pytest.approx(
        1, abs=1e-6
    )


def test_case_only_counts_cannot_enter_as_cohort():
    cohort = CohortEvidence(
        "C1", "c.1A>G", 10, 0, "breast cancer", "female", "age 80", "Table", ("C1",)
    )
    with pytest.raises(ValueError, match="ascertainment"):
        calibrated_log_posterior(0.4, 0.12, [], baseline=baseline(), cohorts=[cohort])


@pytest.mark.parametrize("flag", ["false", "true", 1, None, np.bool_(False)])
def test_verification_flags_require_actual_true_booleans(flag):
    with pytest.raises(ValueError, match="compatibility"):
        baseline(compatibility_verified=flag).validate([row()])
    with pytest.raises(ValueError, match="independence"):
        validate_independent_pool(
            [
                row(cohort_ids=("one",), independence_verified=flag),
                row(study_id="S2", cohort_ids=("two",), independence_verified=True),
            ]
        )
    cohort = CohortEvidence(
        "C1",
        "c.1A>G",
        1,
        9,
        "breast cancer",
        "female",
        "age 80",
        "Table",
        ("C1",),
        outcome_independent_ascertainment_verified=flag,
    )
    with pytest.raises(ValueError, match="ascertainment"):
        cohort.validate(baseline())
    cohort = CohortEvidence(
        "C1",
        "c.1A>G",
        1,
        9,
        "breast cancer",
        "female",
        "age 80",
        "Table",
        ("C1",),
        outcome_independent_ascertainment_verified=True,
        independence_verified=flag,
    )
    with pytest.raises(ValueError, match="independence"):
        calibrated_log_posterior(
            0.4,
            0.12,
            [row(cohort_ids=("S1",), independence_verified=True)],
            baseline=baseline(),
            cohorts=[cohort],
        )


def test_numpy_true_is_accepted_for_verification_not_for_counts():
    baseline(compatibility_verified=np.bool_(True)).validate([row()])
    validate_independent_pool(
        [
            row(cohort_ids=("one",), independence_verified=np.bool_(True)),
            row(
                study_id="S2", cohort_ids=("two",), independence_verified=np.bool_(True)
            ),
        ]
    )
    cohort = CohortEvidence(
        "C1",
        "c.1A>G",
        1,
        9,
        "breast cancer",
        "female",
        "age 80",
        "Table",
        ("C1",),
        outcome_independent_ascertainment_verified=np.bool_(True),
        independence_verified=np.bool_(True),
    )
    assert math.isfinite(
        calibrated_log_posterior(
            0.4,
            0.12,
            [row(cohort_ids=("S1",), independence_verified=np.bool_(True))],
            baseline=baseline(),
            cohorts=[cohort],
        )
    )


def routing_row(**kwargs):
    values = dict(
        source_row_id="test",
        key="Y42C",
        pmid=30287823,
        female_breast_affected=1.0,
        female_breast_unaffected=1.0,
        adjudication_state="included",
        study_design="case_control",
        count_status="previous_source_review_preserved",
        source_cdna="c.125A>G",
        sex="female",
        endpoint="breast_cancer",
        germline_status="germline",
    )
    values.update(kwargs)
    return values


def source_frame():
    return pd.DataFrame(
        [
            dict(
                cdna="c.125A>G",
                key="Y42C",
                source_case_frequency=0.00014,
                source_control_frequency=0.00009,
            )
        ]
    )


def test_adjudication_schema_is_consumed_and_source_rechecked():
    from scripts.repair_brca2_model import adjudicated_model_rows

    result = adjudicated_model_rows(
        pd.DataFrame([routing_row()]), source_frame(), 7051, 11241, "female SD1"
    )
    assert result.iloc[0].model_eligible
    assert result.iloc[0].cdna == "c.125A>G"
    assert result.iloc[0].sampled_cases == 7051
    assert not result.iloc[0].pooling_performed


@pytest.mark.parametrize(
    "changes,reason",
    [
        ({"count_status": "unverified"}, "carrier_counts_unverified"),
        ({"female_breast_affected": np.nan}, "carrier_partition_unassessed"),
        ({"female_breast_affected": 1.25}, "invalid_sampling_counts"),
        ({"female_breast_affected": True}, "invalid_sampling_counts"),
        ({"female_breast_affected": 2}, "source_count_discordance"),
        ({"sex": "male"}, "incompatible_sex_endpoint_or_germline_status"),
        (
            {"endpoint": "ovarian_cancer"},
            "incompatible_sex_endpoint_or_germline_status",
        ),
        (
            {"germline_status": "tumor_only_unconfirmed"},
            "incompatible_sex_endpoint_or_germline_status",
        ),
        ({"cdna": "c.1A>G"}, "source_cdna_discordance"),
        (
            {
                "pmid": 123,
                "count_status": "source_partition_verified",
                "sampled_cases": 100,
                "sampled_controls": 100,
                "denominator_source": "Table 1",
            },
            "sampling_denominator_verification_missing",
        ),
        (
            {
                "pmid": 123,
                "count_status": "source_partition_verified",
                "sampled_cases": 100.5,
                "sampled_controls": 100,
                "denominator_source": "Table 1",
                "sampling_denominators_verified": True,
            },
            "invalid_sampling_counts",
        ),
    ],
)
def test_adjudicated_model_rows_fail_closed(changes, reason):
    from scripts.repair_brca2_model import adjudicated_model_rows

    result = adjudicated_model_rows(
        pd.DataFrame([routing_row(**changes)]),
        source_frame(),
        7051,
        11241,
        "female SD1",
    )
    assert not result.iloc[0].model_eligible
    assert result.iloc[0].model_block_reason == reason


def test_frequency_bounds_do_not_turn_uncertain_ptv_counts_into_exact_counts():
    from scripts.repair_brca2_model import frequency_carrier_bounds

    assert frequency_carrier_bounds(0.00255, 7051) == (17, 18)
    assert frequency_carrier_bounds(0.00029, 7051) == (2, 2)


def test_noncarrier_reference_is_added_to_carrier_counts():
    evidence = evidence_against_noncarrier_reference(
        study_id="S1",
        allele_id="a",
        case_carriers=9,
        control_carriers=2,
        case_noncarriers=33006,
        control_noncarriers=36517,
        denominator_source="Table1",
        endpoint="breast_cancer",
        sex="female",
    )
    assert evidence.sampled_cases == 33015
    assert evidence.sampled_controls == 36519


def test_recovered_reference_analysis_anchors_source_hashes(tmp_path):
    from scripts.repair_brca2_model import analyze_recovered_dorling_training

    text = tmp_path / "source.md"
    text.write_text(
        "| BRCA2 | |\n| Non-carriers | – | 100 | 200 |\n"
        "| Variant with low Helix score | 1 | 2 | 1 |\n"
        "| Variant with high Helix score | 1 | 1 | 1 |\n| CHEK2 |\n"
    )
    workbook = tmp_path / "source.xlsx"
    workbook.write_bytes(b"source fixture content")
    document = {
        "column_overrides": {
            "affected": "Training_cases",
            "unaffected": "Training_controls",
        },
        "source_file": str(workbook),
        "source_sha256": hashlib.sha256(workbook.read_bytes()).hexdigest(),
        "tables": [
            {
                "variants": [
                    {
                        "protein_notation": "p.Tyr42Cys",
                        "cdna_notation": "c.125A>G",
                        "row_ordinal": 4,
                        "source_count_view": {
                            "affected": "Training_cases",
                            "unaffected": "Training_controls",
                        },
                        "penetrance_data": {"affected_count": 2, "unaffected_count": 1},
                    },
                    {
                        "protein_notation": "p.Leu61Pro",
                        "cdna_notation": "c.182T>C",
                        "row_ordinal": 5,
                        "source_count_view": {
                            "affected": "Training_cases",
                            "unaffected": "Training_controls",
                        },
                        "penetrance_data": {"affected_count": 1, "unaffected_count": 1},
                    },
                ]
            }
        ],
    }
    replay = tmp_path / "replay.json"
    replay.write_text(json.dumps(document))
    summary = analyze_recovered_dorling_training(replay, text, tmp_path)
    assert (
        summary["source_reference_sha256"]
        == hashlib.sha256(text.read_bytes()).hexdigest()
    )
    output = pd.read_csv(tmp_path / "recovered_dorling_s16_training_associations.csv")
    assert output.comparison_case_total.tolist() == [102, 101]
    assert output.comparison_control_total.tolist() == [201, 201]
    assert output.absolute_risk.isna().all()
    workbook.write_bytes(b"changed source")
    with pytest.raises(ValueError, match="hash differs"):
        analyze_recovered_dorling_training(replay, text, tmp_path)
