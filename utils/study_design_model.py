"""Study-design-aware association likelihoods for variant carrier evidence.

Case/control ascertainment identifies a disease odds ratio, not absolute or
lifetime risk.  The exact conditional 2x2 likelihood below conditions on both
sample sizes and the total number of carriers.  It does not reinterpret gnomAD
as a control cohort.  Absolute-risk likelihoods require an explicit, compatible
noncarrier baseline; the historical gnomAD-unaffected term remains unchanged.

This opt-in analysis module requires scipy.  It is not an extraction-time filter.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import re
from typing import Sequence

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import gammaln, logsumexp


PRIOR_STRENGTH = 10.0
BRCA2_DBD = (2481, 3186)  # Dorling 2022 supplementary domain definitions.
SGE_CATEGORIES = (
    "B strong",
    "B moderate",
    "B supporting",
    "VUS",
    "P supporting",
    "P moderate",
    "P strong",
)
# Allele-specific RNA evidence; a protein spelling alone is insufficient.
BRCA2_SPLICE_ALLELES = {
    "c.7007G>A": ("R2336H", "https://pmc.ncbi.nlm.nih.gov/articles/PMC2413254/"),
    "c.8023A>G": ("I2675V", "https://pubmed.ncbi.nlm.nih.gov/18424508/"),
}


def _count(value: int | float, name: str) -> int:
    if (
        isinstance(value, (bool, np.bool_))
        or not math.isfinite(value)
        or value < 0
        or int(value) != value
    ):
        raise ValueError(f"{name} must be a finite nonnegative integer")
    return int(value)


def _verified(value: object) -> bool:
    """Only an actual true boolean constitutes a positive verification."""
    return isinstance(value, (bool, np.bool_)) and bool(value)


@dataclass(frozen=True)
class CaseControlEvidence:
    """One variant in one verified, endpoint-specific sampling stratum."""

    study_id: str
    allele_id: str
    case_carriers: int
    control_carriers: int
    sampled_cases: int
    sampled_controls: int
    denominator_source: str
    endpoint: str
    sex: str
    cohort_ids: tuple[str, ...] = ()
    independence_verified: bool = False

    def __post_init__(self) -> None:
        for name in (
            "case_carriers",
            "control_carriers",
            "sampled_cases",
            "sampled_controls",
        ):
            _count(getattr(self, name), name)
        if self.sampled_cases == 0 or self.sampled_controls == 0:
            raise ValueError(
                "Case-control likelihood requires both sampling arms; case-only is ineligible"
            )
        if (
            self.case_carriers > self.sampled_cases
            or self.control_carriers > self.sampled_controls
        ):
            raise ValueError("Carrier count exceeds sampled denominator")
        if not all(
            (
                self.study_id,
                self.allele_id,
                self.denominator_source,
                self.endpoint,
                self.sex,
            )
        ):
            raise ValueError(
                "Verified denominator source, study, allele, endpoint and sex are required"
            )

    @property
    def neutral_case_fraction(self) -> float:
        return self.sampled_cases / (self.sampled_cases + self.sampled_controls)

    def conditional(self) -> ConditionalTable:
        return ConditionalTable(self)


class ConditionalTable:
    """Fisher's noncentral hypergeometric log probability and score."""

    def __init__(self, evidence: CaseControlEvidence):
        self.evidence = evidence
        n_case, n_control = evidence.sampled_cases, evidence.sampled_controls
        carriers = evidence.case_carriers + evidence.control_carriers
        self.support = np.arange(
            max(0, carriers - n_control), min(n_case, carriers) + 1, dtype=float
        )
        other = carriers - self.support
        self.log_weights = (
            gammaln(n_case + 1)
            - gammaln(self.support + 1)
            - gammaln(n_case - self.support + 1)
            + gammaln(n_control + 1)
            - gammaln(other + 1)
            - gammaln(n_control - other + 1)
        )
        self.observed_log_weight = self.log_weights[
            int(evidence.case_carriers - self.support[0])
        ]

    def evaluate(self, log_odds_ratio: float) -> tuple[float, float]:
        if not math.isfinite(log_odds_ratio):
            raise ValueError("Log odds ratio must be finite")
        tilted = self.log_weights + self.support * log_odds_ratio
        normalizer = logsumexp(tilted)
        expected = float(np.dot(np.exp(tilted - normalizer), self.support))
        log_probability = (
            self.observed_log_weight
            + self.evidence.case_carriers * log_odds_ratio
            - normalizer
        )
        return float(log_probability), self.evidence.case_carriers - expected


def evidence_against_noncarrier_reference(
    *,
    study_id: str,
    allele_id: str,
    case_carriers: int,
    control_carriers: int,
    case_noncarriers: int,
    control_noncarriers: int,
    denominator_source: str,
    endpoint: str,
    sex: str,
) -> CaseControlEvidence:
    """Construct a 2x2 using an explicitly published eligible noncarrier group.

    The row totals are carrier + noncarrier in each arm, not the total screened
    cohort size. This is an unadjusted carrier-versus-reference comparison and
    must not be described as the paper's country-adjusted association model.
    """
    a, u = (
        _count(case_carriers, "case_carriers"),
        _count(control_carriers, "control_carriers"),
    )
    nc, nu = (
        _count(case_noncarriers, "case_noncarriers"),
        _count(control_noncarriers, "control_noncarriers"),
    )
    if nc == 0 or nu == 0:
        raise ValueError("Noncarrier reference needs both sampling arms")
    return CaseControlEvidence(
        study_id, allele_id, a, u, nc + a, nu + u, denominator_source, endpoint, sex
    )


def validate_independent_pool(rows: Sequence[CaseControlEvidence]) -> None:
    """Refuse duplicate strata or unadjudicated cross-study pooling."""
    if not rows:
        return
    if len({r.allele_id for r in rows}) != 1:
        raise ValueError(
            "A pooled variant likelihood requires the same allele identity"
        )
    if len({(r.endpoint, r.sex) for r in rows}) != 1:
        raise ValueError("Cannot pool endpoints or sex strata")
    if len({r.study_id for r in rows}) != len(rows):
        raise ValueError("Duplicate study stratum for variant")
    if len(rows) > 1:
        seen: set[str] = set()
        for row in rows:
            if not _verified(row.independence_verified) or not row.cohort_ids:
                raise ValueError(
                    "Participant independence is unresolved; analyze studies separately"
                )
            if seen.intersection(row.cohort_ids):
                raise ValueError("Overlapping cohort membership cannot be pooled")
            seen.update(row.cohort_ids)


def association_map(
    rows: Sequence[CaseControlEvidence], prior_sd: float = 2.0
) -> dict[str, float]:
    """Regularized log-OR mode, with a neutral Normal(0, prior_sd) prior.

    This prior has log-odds units; it is not the historical beta prior strength S.
    No threshold is optimized to reproduce an expected pathogenic risk.
    """
    if not rows:
        raise ValueError("At least one verified case-control row is required")
    if not math.isfinite(prior_sd) or prior_sd <= 0:
        raise ValueError("prior_sd must be positive and finite")
    validate_independent_pool(rows)
    tables = [row.conditional() for row in rows]

    def objective(theta: float) -> float:
        return (
            -sum(t.evaluate(theta)[0] for t in tables) + 0.5 * (theta / prior_sd) ** 2
        )

    fit = minimize_scalar(
        objective, bounds=(-20, 20), method="bounded", options={"xatol": 1e-10}
    )
    if not fit.success or abs(fit.x) > 19.9:
        raise RuntimeError("Association fit failed or reached numerical boundary")
    return {"log_odds_ratio_map": float(fit.x), "odds_ratio_map": math.exp(fit.x)}


def legacy_beta_mean(
    mu: float, affected: int, literature_unaffected: int, gnomad_unaffected: int
) -> float:
    """Exactly the established S=10 descriptive formula, including gnomAD."""
    if not math.isfinite(mu) or not 0 <= mu <= 1:
        raise ValueError("Prior mean must be in [0, 1]")
    a = _count(affected, "affected")
    u = _count(literature_unaffected, "literature_unaffected")
    g = _count(gnomad_unaffected, "gnomad_unaffected")
    return (PRIOR_STRENGTH * mu + a) / (PRIOR_STRENGTH + a + u + g)


@dataclass(frozen=True)
class BaselineCalibration:
    """Explicit noncarrier risk at a defined endpoint/time horizon, not population prevalence."""

    noncarrier_risk: float
    endpoint: str
    sex: str
    horizon: str
    population: str
    source: str
    compatibility_verified: bool = False

    def validate(self, rows: Sequence[CaseControlEvidence]) -> None:
        if not math.isfinite(self.noncarrier_risk) or not 0 < self.noncarrier_risk < 1:
            raise ValueError("Noncarrier risk must be strictly between zero and one")
        if not all(
            (self.endpoint, self.sex, self.horizon, self.population, self.source)
        ):
            raise ValueError(
                "Baseline endpoint, sex, time horizon, population and source are required"
            )
        if not _verified(self.compatibility_verified):
            raise ValueError(
                "Baseline compatibility with age, ancestry and sampling must be verified"
            )
        if any((r.endpoint, r.sex) != (self.endpoint, self.sex) for r in rows):
            raise ValueError(
                "Baseline endpoint or sex differs from case-control evidence"
            )


@dataclass(frozen=True)
class CohortEvidence:
    """Outcome-independent, horizon-matched carrier cohort counts."""

    study_id: str
    allele_id: str
    affected: int
    unaffected: int
    endpoint: str
    sex: str
    horizon: str
    source: str
    cohort_ids: tuple[str, ...]
    outcome_independent_ascertainment_verified: bool = False
    independence_verified: bool = False

    def validate(self, baseline: BaselineCalibration) -> None:
        _count(self.affected, "cohort_affected")
        _count(self.unaffected, "cohort_unaffected")
        if not _verified(self.outcome_independent_ascertainment_verified):
            raise ValueError(
                "Cohort ascertainment must be verified independent of outcome"
            )
        if not all((self.study_id, self.allele_id, self.source, self.cohort_ids)):
            raise ValueError(
                "Cohort identity, source and participants must be specified"
            )
        if (self.endpoint, self.sex, self.horizon) != (
            baseline.endpoint,
            baseline.sex,
            baseline.horizon,
        ):
            raise ValueError("Cohort endpoint, sex or horizon differs from calibration")


def calibrated_log_posterior(
    risk: float,
    mu: float,
    rows: Sequence[CaseControlEvidence],
    *,
    baseline: BaselineCalibration | None,
    cohorts: Sequence[CohortEvidence] = (),
    gnomad_unaffected: int = 0,
) -> float:
    """Nonconjugate risk likelihood at an explicitly calibrated horizon.

    A case-only series must never be supplied as an outcome-ascertained cohort.
    Cohort counts require outcome-independent ascertainment and compatible
    follow-up. gnomAD contributes exactly G*log(1-risk), retaining the project's
    assumption. These heterogeneous observations alone do not establish lifetime
    calibration; this function deliberately provides no uncalibrated fallback.
    """
    if not (math.isfinite(risk) and math.isfinite(mu) and 0 < risk < 1 and 0 < mu < 1):
        raise ValueError(
            "Risk and beta prior mean must be strictly between zero and one"
        )
    g = _count(gnomad_unaffected, "gnomad_unaffected")
    if baseline is None:
        raise ValueError(
            "Absolute risk is unidentified: an endpoint-compatible baseline is required"
        )
    baseline.validate(rows)
    validate_independent_pool(rows)
    for cohort in cohorts:
        cohort.validate(baseline)
    combined = [*rows, *cohorts]
    if len({r.allele_id for r in combined}) > 1:
        raise ValueError("A risk likelihood requires the same allele identity")
    if len(combined) > 1 and cohorts:
        seen: set[str] = set()
        for evidence in combined:
            if not _verified(evidence.independence_verified) or not evidence.cohort_ids:
                raise ValueError("Participant independence is unresolved")
            if seen.intersection(evidence.cohort_ids):
                raise ValueError("Overlapping cohort membership cannot be pooled")
            seen.update(evidence.cohort_ids)
    a, u = sum(c.affected for c in cohorts), sum(c.unaffected for c in cohorts)
    theta = math.log(risk / (1 - risk)) - math.log(
        baseline.noncarrier_risk / (1 - baseline.noncarrier_risk)
    )
    return (
        (PRIOR_STRENGTH * mu - 1 + a) * math.log(risk)
        + (PRIOR_STRENGTH * (1 - mu) - 1 + u + g) * math.log1p(-risk)
        + sum(row.conditional().evaluate(theta)[0] for row in rows)
    )


def mechanism_route(
    gene: str, protein: str, cdna: str | None = None, effect: str = ""
) -> str:
    """Route RNA-active alleles before fitting a protein missense prior."""
    cdna_key = str(cdna or "").split(":")[-1].replace(" ", "")
    key = protein.removeprefix("p.").strip("()")
    if gene.upper() == "BRCA2":
        if cdna_key in BRCA2_SPLICE_ALLELES:
            expected, _ = BRCA2_SPLICE_ALLELES[cdna_key]
            return "splice" if key == expected else "identity_review"
        if key in {value[0] for value in BRCA2_SPLICE_ALLELES.values()}:
            return "splice_identity_review"
    if "splice_acceptor" in effect or "splice_donor" in effect:
        return "splice"
    if (
        "frameshift" in effect
        or "stop_gained" in effect
        or "fs" in key
        or re.search(r"(?:\*|X)$", key)
    ):
        return "truncating_control"
    return (
        "protein_missense"
        if re.fullmatch(r"[ARNDCQEGHILKMFPSTWYV]\d+[ARNDCQEGHILKMFPSTWYV]", key)
        else "other_consequence"
    )


@dataclass
class FeatureOddsModel:
    """Penalized association feature model with training-only preprocessing."""

    median: np.ndarray
    center: np.ndarray
    scale: np.ndarray
    coefficients: np.ndarray

    def predict_log_odds(self, features: np.ndarray) -> np.ndarray:
        x = np.asarray(features, dtype=float)
        x = np.where(np.isfinite(x), x, self.median)
        return (
            self.coefficients[0]
            + ((x - self.center) / self.scale) @ self.coefficients[1:]
        )


def fit_feature_odds(
    rows: Sequence[CaseControlEvidence],
    features: np.ndarray,
    *,
    coefficient_sd: float = 1.0,
) -> FeatureOddsModel:
    """Fit only on supplied training rows; no global centering or label features.

    Different alleles from a single cohort can be modeled jointly. Repeated
    allele evidence across cohorts still must pass participant-overlap checks.
    """
    x = np.asarray(features, dtype=float)
    if x.ndim != 2 or len(x) != len(rows) or len(rows) == 0:
        raise ValueError("Features must be a nonempty rows-by-features matrix")
    if coefficient_sd <= 0 or not math.isfinite(coefficient_sd):
        raise ValueError("coefficient_sd must be positive")
    if len({(r.endpoint, r.sex) for r in rows}) != 1:
        raise ValueError("Feature fitting requires a common endpoint and sex")
    for allele in {r.allele_id for r in rows}:
        validate_independent_pool([r for r in rows if r.allele_id == allele])
    median = np.array(
        [
            np.median(col[np.isfinite(col)]) if np.isfinite(col).any() else 0.0
            for col in x.T
        ]
    )
    x = np.where(np.isfinite(x), x, median)
    center, scale = x.mean(axis=0), x.std(axis=0)
    scale[scale < 1e-12] = 1.0
    z = np.column_stack([np.ones(len(x)), (x - center) / scale])
    tables = [row.conditional() for row in rows]
    precision = np.full(z.shape[1], 1 / coefficient_sd**2)
    precision[0] = (
        1 / 2.0**2
    )  # fixed weak neutral intercept prior, not fitted to held-out data

    def objective(beta: np.ndarray) -> tuple[float, np.ndarray]:
        evaluations = [
            table.evaluate(float(theta)) for table, theta in zip(tables, z @ beta)
        ]
        logp, score = np.asarray(evaluations).T
        return float(
            -logp.sum() + 0.5 * np.dot(precision, beta**2)
        ), -z.T @ score + precision * beta

    fit = minimize(
        objective,
        np.zeros(z.shape[1]),
        jac=True,
        method="BFGS",
        options={"gtol": 1e-7, "maxiter": 500},
    )
    if not np.isfinite(fit.fun) or np.max(np.abs(objective(fit.x)[1])) > 1e-5:
        raise RuntimeError(f"Association feature fit did not converge: {fit.message}")
    return FeatureOddsModel(median, center, scale, fit.x)
