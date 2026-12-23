"""Per-fact confidence/trust gate → two-tier (trusted / quarantine) evidence.

The autonomy target (see ``docs/AUTONOMY_ROADMAP.md``) is unattended operation
across many genes with automated quality gates as the primary control. This
module is the keystone: it decides, **per extracted count fact and without any
gold standard**, whether to trust it. Facts that fail a gold-free structural
check are **soft-quarantined** — ``trust_tier='quarantine'`` with a list of
reason codes — never deleted and never NULLed, so the evidence stays auditable
and can be re-tiered after a rule change.

The rules are deliberately **gene-class-agnostic** so they transfer from cardiac
missense to BRCA truncating/case-control without per-gene tuning:

- ``arith_inconsistent``  the phenotype breakdown is impossible: parts exceed
  the total, a fully-specified partition does not equal the total, or any count
  is negative.
- ``count_is_total``      the extracted "carrier" count is really a cohort
  denominator (count role is a total/screened-N), not per-variant carriers.
- ``family_count_not_carrier``  the source reports families carrying a variant,
  not individual carriers; only the total-carriers field is quarantined.
- ``population_count``     the count is a population allele magnitude (gnomAD /
  MAF / allele-frequency label, or a carrier count above a population ceiling).
- ``paper_outlier``       the carrier count is a wild outlier vs the other
  variants in the same paper (median x k). Not applied to a count a table
  parser read from a labelled column, nor to one the gate itself finds in a
  people-count column of the variant's own source row beside other counts of
  the paper (``pipeline.source_row_count``).
- ``study_type_mismatch``  a clinical carrier/affected/unaffected count from a
  review, pure functional or GWAS paper, where a per-variant count is not a
  carrier observation.
- ``negative_count``      any carrier/affected/unaffected/uncertain count is
  negative (never valid); folded into ``arith_inconsistent`` semantics but kept
  as a distinct reason for auditability.
- ``implied_unaffected_zero``  a *derived* ``unaffected == 0`` (affected equals
  the carrier total and no unaffected column/quote backs it) in a study whose
  design deliberately includes potentially-unaffected carriers (population /
  biobank screening, case-control, family cascade/segregation). This is an
  unsupported 100%-penetrance assertion, so **only the unaffected field** is
  soft-quarantined — affected/total stay trusted. Proband case reports/series
  and unknown-design papers never trip it (the cardiac default is preserved).
- ``recovered_count_unverified``  the additive count-recovery pass (gvf-run
  Step 3.55) wrote the value and its provenance does not name the per-variant
  role for the field it filled.
- ``figure_count_unverified``  count repair (gvf-run Step 3.45) filled the
  field from the figure reader's own reading. Only that field is masked, and
  it stays masked unless figure-count promotion is on and the fill carries a
  valid corroboration record from non-figure text.
- ``somatic_observation``  the somatic-versus-germline check (gvf-run Step
  3.65, ``pipeline.somatic_germline_qc``) labelled this observation somatic
  from its own evidence: a sentence stating that the variant is somatic, or
  that it was found in tumour material and not in the same patient's matched
  normal or germline sample, with no germline, constitutional, familial,
  blood/saliva or segregation signal. Detection in tumour material alone never
  qualifies. A tumour variant is not a heritable carrier, so every count field
  is masked; the raw integers and the variant identity stay. Ambiguous and
  unknown labels mask nothing.

The pure core (``evaluate_fact``) has no DB dependency and is unit-tested
directly; ``apply_trust_gate`` is the SQLite adapter and composes each row's
tier from its per-field masks (``decide_tier`` is no longer called by it and
survives only for its unit tests). The adapter preserves any
already-composed ``paper_final_check:`` field findings;
the paper gate still follows this step in ``gvf-run`` to validate freshness and
perform a full deterministic recomposition.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import sqlite3
import statistics
from functools import lru_cache
from pathlib import Path
from typing import Any, Optional

from pipeline.count_provenance import PATIENT_ROW_PHENOTYPE_SOURCE
from pipeline.source_row_count import (
    COUNT_CELL,
    NOT_CARRIER_HEADER,
    NOT_CARRIER_TABLE,
    PEOPLE_HEADER,
    ROW_BOUND_MIN_PEERS,
    RowCount,
    SourceRows,
    counts_people,
)
from pipeline.study_carrier_numerator import (
    CARRIER_FRACTION,
    OTHER_SOURCE,
    results_clauses,
    verifies_carrier_numerator,
)
from pipeline.somatic_germline_qc import (
    OBSERVATION_RULE_VERSION,
    ORIGIN_LABEL_COLUMN,
    SOMATIC,
)

logger = logging.getLogger(__name__)

# Count roles (from pipeline/prompts.py) that mean the number is a denominator /
# aggregate, not a per-variant carrier count.
DENOMINATOR_COUNT_TYPES = frozenset(
    {"cohort_total", "screened_n", "study_total", "total"}
)

# Column labels that signal a population allele count/frequency rather than a
# clinical carrier count (kept in sync in spirit with
# pipeline/count_classifier._SUSPICIOUS_LABEL_PATTERNS).
POPULATION_LABEL_RE = re.compile(
    r"gnomad|exac|topmed|1000\s*genomes|allele\s*freq|allele\s*count|"
    # AC / AN are written in capitals, or stand alone as the whole label.  Read
    # without regard to case, the pattern also matched the article in a label
    # such as "An RFLP assay for KCNQ1 c793t" and masked a four-carrier family
    # (KCNQ1 16542208) as a population count.
    r"\bmaf\b|(?-i:\bA[CN]\b)|^\s*a[cn]\s*$|minor\s*allele|"
    r"population\s*frequency|"
    # "Genotype frequency" / "genotype counts (het/hom)" columns tabulate a
    # population's genotypes (ESP/ExAC-style), not a clinical carrier series
    # (SCN5A 23414114 emitted 21 counted extras from one such table).
    r"genotype\s*(?:frequenc|count|distribution)|\bgenotypes\b",
    re.IGNORECASE,
)

# A per-variant clinical carrier count above this is almost certainly a
# population allele number (gnomAD AN-scale), not a cohort of carriers. Used as a
# REASON, not an in-place NULL (that is carrier_guard's legacy behavior).
POPULATION_CARRIER_CEILING = 100_000

# Within-paper outlier: a carrier count more than K x the paper's median and
# above an absolute floor (mirrors pipeline/count_outlier_guard defaults).
OUTLIER_K = 10
OUTLIER_ABS_FLOOR = 50

# A deterministic table parser reads one source row at a time and assigns the
# count column in code.  An explicit per-variant count from that lane is stronger
# evidence than the paper-level median heuristic: a real founder/hotspot variant
# can legitimately have tens of carriers while every other row is a singleton.
# Model-authored ``llm_table`` provenance is deliberately excluded because its
# role declaration is not independently structural.
SOURCE_SUPPORTED_TABLE_LAYERS = frozenset({"regex_table"})

# Study designs where a clinical per-variant carrier/penetrance count is a trap
# (review, pure functional, GWAS allele tables). Soft-quarantine via
# study_type_mismatch; never delete the row.
STUDY_TYPE_MISMATCH_DESIGNS = frozenset({"review_meta", "functional_invitro", "gwas"})
# Population/biobank designs: strengthen population_count for large carriers.
POPULATION_STUDY_DESIGNS = frozenset({"cohort_population", "cohort_biobank", "gwas"})
# Soft floor for study-context population_count (below the hard gnomAD ceiling).
POPULATION_STUDY_CARRIER_FLOOR = 50

# Designs / ascertainments that deliberately enroll carriers who may be
# UNAFFECTED (population/biobank screening, case-control, family cascade or
# segregation). In these, a *derived* unaffected=0 (all carriers labelled
# affected, no unaffected column/quote) is an unsupported 100%-penetrance claim.
# The set is deliberately AFFIRMATIVE: an unknown/null design (the cardiac legacy
# default) is NOT a member, so the rule stays dormant there and only bites the
# cohort/screening/cascade studies (common in BRCA) where it is actually wrong.
UNAFFECTED_EXPECTED_DESIGNS = frozenset(
    {"cohort_population", "cohort_biobank", "case_control", "family_segregation"}
)
UNAFFECTED_EXPECTED_ASCERTAINMENTS = frozenset(
    {"population_screening", "biobank", "family_cascade"}
)
# Count-provenance values that mean the unaffected number was NOT read from a
# real unaffected column (so a 0 there is inferred, not sourced).
_UNSOURCED_UNAFFECTED_TYPES = frozenset({"", "unknown"})

# Rule identifiers, ordered. The rule-set version below is derived from this so a
# stored fact records exactly which rule generation tiered it.
RULE_IDS = (
    "arith_inconsistent",
    "count_is_total",
    "family_count_not_carrier",
    "population_count",
    "population_phenotype_unverified",
    "paper_outlier",
    "study_type_mismatch",
    "negative_count",
    "implied_unaffected_zero",
    "recovered_count_unverified",
    "figure_count_unverified",
    "somatic_observation",
    "common_polymorphism_ba1",
    "common_polymorphism_ba1_unaffected",
    "common_polymorphism_bs1_unaffected",
    "common_polymorphism_rare",
    "control_arm_polymorphism",
)

#: Gene-agnostic population-AF & control-arm polymorphism trust policies.
#:   - ``asymmetric_gnomad`` (default): leverages gnomAD for unbiased unaffected
#:     denominators while preserving clinical affected case counts where
#:     supported; masks BA1 (>=5% popmax) unaffected/carriers (and all fields in
#:     case-control/population SNP association tables), masks BS1 (1-5% popmax)
#:     control/high-unaffected counts while preserving affected, and guards
#:     unindexed case-control SNP tables (``unaffected_control >= 10``) by
#:     withholding the whole observation. Affected is preserved on its own only
#:     under a rule that needs a gnomAD frequency to fire, because gnomAD then
#:     supplies the denominator; the control-arm guard fires without one.
#:   - ``ba1_strict``: masks all count fields at popmax AF >= BA1 (default 0.05)
#:     plus unindexed control-arm polymorphisms.
#:   - ``rare_strict_001``: masks all count fields at popmax AF >= BS1 (default 0.01)
#:     plus unindexed control-arm polymorphisms.
#:   - ``off``: disables MAF and control-arm polymorphism rules.
MAF_TRUST_POLICIES = frozenset(
    {"off", "asymmetric_gnomad", "ba1_strict", "rare_strict_001"}
)
MAF_TRUST_POLICY_ENV = "GVF_MAF_TRUST_POLICY"
MAF_BA1_THRESHOLD_ENV = "GVF_MAF_BA1_THRESHOLD"
MAF_BS1_THRESHOLD_ENV = "GVF_MAF_BS1_THRESHOLD"
DEFAULT_MAF_TRUST_POLICY = "asymmetric_gnomad"
DEFAULT_MAF_BA1_THRESHOLD = 0.05
DEFAULT_MAF_BS1_THRESHOLD = 0.01
CONTROL_ARM_UNAFFECTED_FLOOR = 10
_POPULATION_STUDY_TYPE_RE = re.compile(
    r"\b(?:population[- ]based|biobank|community[- ]based\s+cohort|"
    r"genome[- ]wide\s+association|gwas)\b",
    re.IGNORECASE,
)


def maf_trust_policy() -> str:
    raw = (
        str(os.environ.get(MAF_TRUST_POLICY_ENV) or DEFAULT_MAF_TRUST_POLICY)
        .strip()
        .lower()
    )
    return raw if raw in MAF_TRUST_POLICIES else DEFAULT_MAF_TRUST_POLICY


def maf_ba1_threshold() -> float:
    raw = os.environ.get(MAF_BA1_THRESHOLD_ENV)
    if raw is None or not str(raw).strip():
        return DEFAULT_MAF_BA1_THRESHOLD
    try:
        return max(0.0, min(1.0, float(raw)))
    except ValueError:
        return DEFAULT_MAF_BA1_THRESHOLD


def maf_bs1_threshold() -> float:
    raw = os.environ.get(MAF_BS1_THRESHOLD_ENV)
    if raw is None or not str(raw).strip():
        return DEFAULT_MAF_BS1_THRESHOLD
    try:
        return max(0.0, min(1.0, float(raw)))
    except ValueError:
        return DEFAULT_MAF_BS1_THRESHOLD


#: Roles ``pipeline.count_recovery`` may stamp on a recovered count. A value
#: written by recovery that does NOT carry one of these has no proven per-variant
#: role, so it must not be promoted out of quarantine.
RECOVERY_SOURCE = "count_recovery"
PER_VARIANT_RECOVERY_ROLES = frozenset(
    {"per_variant_carriers", "per_variant_affected", "per_variant_unaffected"}
)
#: The recovery role that legitimises each count field.
_RECOVERY_ROLE_BY_FIELD = {
    "carriers": "per_variant_carriers",
    "affected": "per_variant_affected",
    "unaffected": "per_variant_unaffected",
}

#: Provenance source stamped by ``pipeline.count_repair`` on a field it filled
#: from the figure reader's own serialized reading (gvf-run Step 3.45).
FIGURE_REPAIR_SOURCE = "figure_count_repair"
FIGURE_REASON_PREFIX = "figure_count_unverified"
#: Source ``pipeline.count_repair`` stamps instead when promotion is enabled and
#: its audit matched the figure fill to non-figure text. Kept equal to
#: ``count_repair.FIGURE_CORROBORATED_SOURCE``.
FIGURE_CORROBORATED_SOURCE = "figure_count_corroborated"
#: Audit rules that may corroborate each count field. A carrier total stated in
#: the text supports a pedigree's affected/unaffected split, never the reverse.
FIGURE_CORROBORATION_RULES = {
    "same_count_in_text": ("carriers", "affected", "unaffected"),
    "pedigree_partition_text_carriers": ("affected", "unaffected"),
}
#: Version of ``pipeline.count_repair``'s corroboration audit. A record written
#: by any other version never unmasks a field: its rules are not these.
FIGURE_CORROBORATION_VERSION = "figure-corroboration-v3"
#: Raw switch read when settings cannot be constructed; default off.
FIGURE_COUNT_PROMOTION_ENV = "FIGURE_COUNT_PROMOTION_ENABLED"


def figure_count_promotion_enabled() -> bool:
    """Whether corroborated figure fills may enter the trusted projection.

    Reads ``Settings.figure_count_promotion_enabled`` (off when the field is
    absent), falling back to the raw ``FIGURE_COUNT_PROMOTION_ENABLED``
    variable, default off, only when settings cannot be constructed.
    """
    try:
        from config.settings import get_settings

        return bool(getattr(get_settings(), "figure_count_promotion_enabled", False))
    except Exception:  # noqa: BLE001 - fall back to the raw flag
        from utils.env_utils import get_env_bool

        return get_env_bool(FIGURE_COUNT_PROMOTION_ENV, False)


COUNT_TRUST_FIELDS = ("total_carriers", "affected", "unaffected", "uncertain")

#: Trusted-projection field name for each count-provenance field name.
_TRUST_FIELD_BY_COUNT = {
    "carriers": "total_carriers",
    "affected": "affected",
    "unaffected": "unaffected",
}

# Which count fields a reason masks from the trusted projection. A reason not
# listed here masks the WHOLE fact (all count fields) — the historical
# all-or-nothing behavior. Field-specific reasons let us quarantine only the
# unsupported field (e.g. a bad derived unaffected) while keeping the
# well-supported affected/total counts trusted.
REASON_FIELDS: dict[str, tuple[str, ...]] = {
    "population_phenotype_unverified": ("affected", "unaffected", "uncertain"),
    "implied_unaffected_zero": ("unaffected",),
    "family_count_not_carrier": ("total_carriers",),
    "recovered_count_unverified": ("total_carriers", "affected", "unaffected"),
    "common_polymorphism_ba1_unaffected": ("total_carriers", "unaffected", "uncertain"),
    "common_polymorphism_bs1_unaffected": ("unaffected",),
    # ``control_arm_polymorphism`` is deliberately absent: it masks the whole
    # fact. It fires on the control-arm count alone, so it can fire on a variant
    # gnomAD does not hold. Keeping the case count while masking the controls
    # then leaves a numerator with no denominator from the paper or from gnomAD.
}


def _fields_masked_by(reason: str) -> tuple[str, ...]:
    """Count fields a single reason quarantines (defaults to the whole fact)."""
    if reason.startswith(f"{FIGURE_REASON_PREFIX}:"):
        # Figure adoption is per field: a vision-read affected count must not
        # drag a well-sourced carrier total on the same row out of the trusted
        # projection, so the reason carries the field it applies to.
        field = reason.rsplit(":", 1)[-1]
        return (field,) if field in COUNT_TRUST_FIELDS else COUNT_TRUST_FIELDS
    return REASON_FIELDS.get(reason, COUNT_TRUST_FIELDS)


def rule_version(
    *,
    figure_promotion: bool = False,
    maf_policy: Optional[str] = None,
    ba1_threshold: Optional[float] = None,
    bs1_threshold: Optional[float] = None,
) -> str:
    """Short content hash of the rule set + thresholds, so a stored fact's
    ``trust_rule_version`` pins the exact generation of rules that tiered it.

    It also pins the versions of the code whose output the rules read (the
    somatic-versus-germline label, the figure corroboration audit), whether
    corroborated figure fills were let into the trusted projection, and the
    active MAF/polymorphism trust policy."""
    eff_policy = maf_policy if maf_policy is not None else maf_trust_policy()
    eff_ba1 = ba1_threshold if ba1_threshold is not None else maf_ba1_threshold()
    eff_bs1 = bs1_threshold if bs1_threshold is not None else maf_bs1_threshold()
    payload = json.dumps(
        {
            "rules": RULE_IDS,
            "denominator_types": sorted(DENOMINATOR_COUNT_TYPES),
            "population_ceiling": POPULATION_CARRIER_CEILING,
            "outlier_k": OUTLIER_K,
            "outlier_floor": OUTLIER_ABS_FLOOR,
            "source_supported_table_layers": sorted(SOURCE_SUPPORTED_TABLE_LAYERS),
            "row_bound_min_peers": ROW_BOUND_MIN_PEERS,
            "row_bound_count_cell": COUNT_CELL.pattern,
            "row_bound_people_header": PEOPLE_HEADER.pattern,
            "row_bound_not_carrier_header": NOT_CARRIER_HEADER.pattern,
            "row_bound_not_carrier_table": NOT_CARRIER_TABLE.pattern,
            "population_label_re": POPULATION_LABEL_RE.pattern,
            "study_type_mismatch_designs": sorted(STUDY_TYPE_MISMATCH_DESIGNS),
            "population_study_designs": sorted(POPULATION_STUDY_DESIGNS),
            "population_study_carrier_floor": POPULATION_STUDY_CARRIER_FLOOR,
            "population_carrier_numerator": CARRIER_FRACTION.pattern,
            "population_carrier_excluded_context": OTHER_SOURCE.pattern,
            "patient_row_phenotype_source": PATIENT_ROW_PHENOTYPE_SOURCE,
            "unaffected_expected_designs": sorted(UNAFFECTED_EXPECTED_DESIGNS),
            "unaffected_expected_ascertainments": sorted(
                UNAFFECTED_EXPECTED_ASCERTAINMENTS
            ),
            "reason_fields": {k: sorted(v) for k, v in sorted(REASON_FIELDS.items())},
            "recovery_source": RECOVERY_SOURCE,
            "per_variant_recovery_roles": sorted(PER_VARIANT_RECOVERY_ROLES),
            "somatic_origin_label": SOMATIC,
            "somatic_observation_rule_version": OBSERVATION_RULE_VERSION,
            "figure_corroborated_source": FIGURE_CORROBORATED_SOURCE,
            "figure_corroboration_rules": {
                rule: list(fields)
                for rule, fields in sorted(FIGURE_CORROBORATION_RULES.items())
            },
            "figure_corroboration_version": FIGURE_CORROBORATION_VERSION,
            "figure_count_promotion": bool(figure_promotion),
            "maf_trust_policy": eff_policy,
            "maf_ba1_threshold": eff_ba1,
            "maf_bs1_threshold": eff_bs1,
            "control_arm_unaffected_floor": CONTROL_ARM_UNAFFECTED_FLOOR,
        },
        sort_keys=True,
    )
    # tg11: gene-agnostic gnomAD popmax MAF (ACMG BA1/BS1) & control-arm
    # polymorphism gating. Supports asymmetric gnomAD-aware masking (unaffected
    # and pooled carriers quarantined while clinical affected cases stay
    # auditable) alongside strict BA1 / rare-only policies.
    return "tg11-" + hashlib.sha256(payload.encode("utf-8")).hexdigest()[:12]


def _as_int(value: Any) -> Optional[int]:
    if value is None or value == "":
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _paper_outlier_triggered(
    counts: dict[str, Any], paper_stats: Optional[dict[str, Any]] = None
) -> bool:
    """Whether the magnitude-only within-paper outlier predicate fires."""
    paper_stats = paper_stats or {}
    carriers = _as_int(counts.get("carriers"))
    median = paper_stats.get("carriers_median")
    n = paper_stats.get("carriers_n") or 0
    return bool(
        carriers is not None
        and median is not None
        and n >= 3
        and median > 0
        and carriers > median * OUTLIER_K
        and carriers > OUTLIER_ABS_FLOOR
    )


def _source_supported_table_carrier(provenance: dict[str, Any]) -> bool:
    """Return True for a labelled per-variant count read by code from a table.

    ``variant_papers`` supplies the legacy source-layer/location fallback;
    ``fact_provenance`` supplies the exact count fact's locator on current DBs.
    The layer restriction is the non-forgeable boundary: an LLM may declare a
    role or label, but it cannot turn its row into ``regex_table``.
    """
    count_type = str(provenance.get("carriers_count_type") or "").strip().lower()
    label = str(provenance.get("carriers_column_label") or "").strip()
    fact_column = str(provenance.get("_carriers_fact_source_column") or "").strip()
    layer = (
        str(
            provenance.get("_carriers_fact_source_layer")
            or provenance.get("_variant_paper_source_layer")
            or ""
        )
        .strip()
        .lower()
    )
    source_table = str(provenance.get("_carriers_fact_source_table") or "").strip()
    source_location = str(
        provenance.get("_carriers_fact_source_location")
        or provenance.get("_variant_paper_source_location")
        or ""
    ).strip()
    has_table_locator = bool(source_table) or "table" in source_location.casefold()

    return bool(
        count_type == "per_variant_carrier"
        and label
        and (not fact_column or fact_column.casefold() == label.casefold())
        and layer in SOURCE_SUPPORTED_TABLE_LAYERS
        and has_table_locator
    )


def _figure_fill_corroborated(provenance: dict[str, Any], count_field: str) -> bool:
    """True when the stored audit record supports a corroborated figure fill.

    The record must come from the current audit version: one written under
    other identity or count rules is not evidence under these.
    """
    record = provenance.get(f"{count_field}_corroboration")
    if (
        not isinstance(record, dict)
        or record.get("status") != "corroborated"
        or record.get("version") != FIGURE_CORROBORATION_VERSION
    ):
        return False
    allowed = FIGURE_CORROBORATION_RULES.get(str(record.get("rule") or ""), ())
    return count_field in allowed and bool(str(record.get("quote") or "").strip())


def evaluate_fact(
    counts: dict[str, Any],
    provenance: Optional[dict[str, Any]] = None,
    paper_stats: Optional[dict[str, Any]] = None,
    study_context: Optional[dict[str, Any]] = None,
    *,
    origin_label: Optional[str] = None,
    figure_promotion: bool = False,
    source_bound_numerator: bool = False,
    source_bound_row_count: bool = False,
    gnomad_af_popmax: Optional[float] = None,
    maf_policy: Optional[str] = None,
    ba1_threshold: Optional[float] = None,
    bs1_threshold: Optional[float] = None,
) -> list[str]:
    """Return the sorted reason codes a single count fact trips (empty = clean).

    ``counts``: ``carriers`` / ``affected`` / ``unaffected`` / ``uncertain``
    (any may be None). ``provenance``: the fact's ``count_provenance`` dict
    (``carriers_count_type``, ``carriers_column_label``). ``paper_stats``:
    ``{"carriers_median": float, "carriers_n": int}`` for the fact's paper.
    ``study_context``: optional paper-level fields from extraction_metadata
    (``study_design``, ``ascertainment``, ``study_type``). ``origin_label``:
    the observation's somatic-versus-germline label, when the check ran.
    ``figure_promotion``: whether corroborated figure fills may be trusted in
    this evaluation (``FIGURE_COUNT_PROMOTION_ENABLED`` at gate time); off,
    every figure fill is masked whatever its stamp.
    ``source_bound_row_count``: the gate found this carrier count in a
    people-count column of the variant's own table row in the source file,
    with other counts of the paper in the same column (``_row_bound_outliers``).
    """
    provenance = provenance or {}
    paper_stats = paper_stats or {}
    study_context = study_context or {}
    reasons: set[str] = set()

    # somatic_observation: the observation's own evidence says the variant was
    # seen only in tumour material. Not a heritable carrier, so no count field
    # of this observation may stand as germline evidence.
    if str(origin_label or "").strip().lower() == SOMATIC:
        reasons.add("somatic_observation")

    carriers = _as_int(counts.get("carriers"))
    affected = _as_int(counts.get("affected"))
    unaffected = _as_int(counts.get("unaffected"))
    uncertain = _as_int(counts.get("uncertain"))

    # negative_count: a count can never be negative. Kept distinct for audit but
    # also implies arith_inconsistent.
    if any(
        v is not None and v < 0 for v in (carriers, affected, unaffected, uncertain)
    ):
        reasons.add("negative_count")
        reasons.add("arith_inconsistent")

    # arith_inconsistent: the phenotype breakdown cannot exceed the total, and a
    # fully-specified partition (affected + unaffected + uncertain all reported)
    # must equal the total. A partial partition summing to LESS than the total is
    # left alone (the residual is simply unphenotyped carriers).
    if carriers is not None and (affected is not None or unaffected is not None):
        parts = (affected or 0) + (unaffected or 0) + (uncertain or 0)
        full_partition = (
            affected is not None and unaffected is not None and uncertain is not None
        )
        if parts > carriers or (full_partition and parts != carriers):
            reasons.add("arith_inconsistent")

    # implied_unaffected_zero: a *derived* unaffected==0 (every carrier labelled
    # affected, nothing sourced the zero) in a study design that deliberately
    # enrolls potentially-unaffected carriers is an unsupported 100%-penetrance
    # claim. Masks only the unaffected field; affected/total stay trusted.
    design = str(study_context.get("study_design") or "").strip().lower()
    ascertainment = str(study_context.get("ascertainment") or "").strip().lower()
    if (
        unaffected == 0
        and carriers is not None
        and carriers > 0
        and affected is not None
        and affected == carriers
    ):
        unaff_label = str(provenance.get("unaffected_column_label") or "").strip()
        unaff_type = str(provenance.get("unaffected_count_type") or "").strip().lower()
        unaffected_sourced = bool(unaff_label) or (
            unaff_type not in _UNSOURCED_UNAFFECTED_TYPES
        )
        design_expects_unaffected = (
            design in UNAFFECTED_EXPECTED_DESIGNS
            or ascertainment in UNAFFECTED_EXPECTED_ASCERTAINMENTS
        )
        if not unaffected_sourced and design_expects_unaffected:
            reasons.add("implied_unaffected_zero")

    # count_is_total: the carrier number is really a cohort denominator.
    ctype = str(provenance.get("carriers_count_type") or "").strip().lower()
    if ctype in DENOMINATOR_COUNT_TYPES:
        reasons.add("count_is_total")
    if ctype == "family_count":
        reasons.add("family_count_not_carrier")

    # recovered_count_unverified: the additive count-recovery pass wrote this
    # value. It only leaves quarantine when its provenance names the per-variant
    # role for the field it filled — the pass lands rows as `quarantine` on
    # purpose so this gate is what promotes them, not what would have to demote.
    for field_name, expected_role in _RECOVERY_ROLE_BY_FIELD.items():
        source = str(provenance.get(f"{field_name}_source") or "").strip().lower()
        if source != RECOVERY_SOURCE:
            continue
        role = str(provenance.get(f"{field_name}_count_type") or "").strip().lower()
        if role != expected_role:
            reasons.add("recovered_count_unverified")

    # figure_count_unverified: gvf-run Step 3.45 filled this field from the
    # figure reader's own serialized reading. The number is real and auditable
    # — the raw column keeps it and count_repair_log records what it replaced —
    # but nothing in the paper's text or tables corroborates it, and this is the
    # layer with the weakest identity precision on gold PMIDs. It is masked from
    # the trusted projection until a non-figure source or a curator agrees: a
    # fill stamped corroborated passes only with a valid audit record, so the
    # label alone never unmasks a field. Promotion is checked here, at gate
    # time, not only when Step 3.45 stamped the fill: the stamp outlives the
    # run that wrote it (count repair never revisits a filled field), so a
    # database re-gated with promotion off must mask it again.
    #
    # Deliberately NOT routed through the recovery rule above: that rule only
    # fires when the stamped *role* is wrong, so a well-formed figure fill would
    # sail through it and land trusted — the very outcome this rule exists to
    # prevent. A structured recovery fill and a vision read are not the same
    # kind of claim and must not share a rule.
    for count_field, trust_field in _TRUST_FIELD_BY_COUNT.items():
        source = str(provenance.get(f"{count_field}_source") or "").strip().lower()
        if (
            figure_promotion
            and source == FIGURE_CORROBORATED_SOURCE
            and _figure_fill_corroborated(provenance, count_field)
        ):
            continue
        if source in (FIGURE_REPAIR_SOURCE, FIGURE_CORROBORATED_SOURCE):
            reasons.add(f"{FIGURE_REASON_PREFIX}:{trust_field}")

    # population_count: population allele magnitude, by label or by ceiling.
    label = str(provenance.get("carriers_column_label") or "")
    if label and POPULATION_LABEL_RE.search(label):
        reasons.add("population_count")
    if carriers is not None and carriers > POPULATION_CARRIER_CEILING:
        reasons.add("population_count")

    # Strengthen population_count when the paper is itself a
    # population/biobank/GWAS study. Do not mask a genotype-confirmed carrier
    # cohort after the deterministic patient-row lane has produced a complete,
    # arithmetically closed phenotype partition. The explicit source stamp is
    # essential: count_type alone can also be emitted by the model.
    audited_patient_row_partition = (
        carriers is not None
        and affected is not None
        and unaffected is not None
        and uncertain is not None
        and affected + unaffected + uncertain == carriers
        and ctype == "per_variant_carrier"
        and str(provenance.get("affected_count_type") or "").strip().lower()
        == "derived_from_patient_rows"
        and str(provenance.get("unaffected_count_type") or "").strip().lower()
        == "derived_from_patient_rows"
        and str(provenance.get("affected_source") or "").strip().lower()
        == PATIENT_ROW_PHENOTYPE_SOURCE
        and str(provenance.get("unaffected_source") or "").strip().lower()
        == PATIENT_ROW_PHENOTYPE_SOURCE
        and bool(str(provenance.get("affected_column_label") or "").strip())
        and bool(str(provenance.get("unaffected_column_label") or "").strip())
    )
    if (
        design in POPULATION_STUDY_DESIGNS
        and carriers is not None
        and carriers >= POPULATION_STUDY_CARRIER_FLOOR
        and not audited_patient_row_partition
    ):
        # A genotype-specific numerator in the original Results establishes
        # only carriers. The other fields keep their previous population mask.
        # A population label or an allele-scale magnitude above still masks all.
        reasons.add(
            "population_phenotype_unverified"
            if source_bound_numerator and ctype == "per_variant_carrier"
            else "population_count"
        )

    # study_type_mismatch: clinical carrier/penetrance counts from review /
    # functional / GWAS papers are soft-quarantined (still auditable).
    has_clinical_count = any(
        v is not None and v > 0 for v in (carriers, affected, unaffected)
    )
    if design in STUDY_TYPE_MISMATCH_DESIGNS and has_clinical_count:
        reasons.add("study_type_mismatch")

    # paper_outlier: carrier count is a wild outlier vs the paper's other rows.
    # A code-parsed, explicitly labelled per-variant table cell is primary
    # source evidence and outranks this distributional triage signal.  So does
    # a count the gate has placed in the same source column as the paper's
    # other counts: it is that column's tail, not a number of another kind.
    if _paper_outlier_triggered(counts, paper_stats) and not (
        _source_supported_table_carrier(provenance) or source_bound_row_count
    ):
        reasons.add("paper_outlier")

    # Gene-agnostic common-polymorphism (gnomAD popmax AF) and control-arm SNP
    # association gating. Preserves raw values in SQLite while keeping common
    # polymorphism / healthy-control association tables out of the rare-disease
    # trusted projection (especially unaffected & pooled carrier counts, since
    # gnomAD supplies unbiased unaffected counts for high-MAF alleles).
    eff_policy = maf_policy if maf_policy is not None else maf_trust_policy()
    if eff_policy != "off":
        eff_ba1 = ba1_threshold if ba1_threshold is not None else maf_ba1_threshold()
        eff_bs1 = bs1_threshold if bs1_threshold is not None else maf_bs1_threshold()
        unaff_role = str(provenance.get("unaffected_count_type") or "").strip().lower()
        is_control_arm = unaff_role == "unaffected_control"
        study_type_text = str(study_context.get("study_type") or "")
        is_pop_study_text = bool(
            not design
            and study_type_text
            and _POPULATION_STUDY_TYPE_RE.search(study_type_text)
        )
        if (
            is_pop_study_text
            and carriers is not None
            and carriers >= POPULATION_STUDY_CARRIER_FLOOR
            and not audited_patient_row_partition
        ):
            reasons.add("population_count")
        is_assoc_design = (
            design in (POPULATION_STUDY_DESIGNS | {"case_control"}) or is_pop_study_text
        )
        af_val: Optional[float] = None
        if gnomad_af_popmax is not None:
            try:
                af_val = float(gnomad_af_popmax)
            except (TypeError, ValueError):
                af_val = None

        # AF-independent control-arm polymorphism guard: catches unindexed
        # case-control SNP genotype tables (e.g., 53% of healthy controls) even
        # when the variant is absent from gnomAD. Masks every count field of the
        # row (see REASON_FIELDS): the case arm of a genotype table is not a
        # count to keep once its control arm is withheld.
        if (
            is_control_arm
            and unaffected is not None
            and unaffected >= CONTROL_ARM_UNAFFECTED_FLOOR
        ):
            reasons.add("control_arm_polymorphism")

        if af_val is not None:
            if eff_policy == "ba1_strict":
                if af_val >= eff_ba1:
                    reasons.add("common_polymorphism_ba1")
            elif eff_policy == "rare_strict_001":
                if af_val >= eff_bs1:
                    reasons.add("common_polymorphism_rare")
            elif eff_policy == "asymmetric_gnomad":
                if af_val >= eff_ba1:
                    # BA1 (>=5% popmax): unaffected & pooled carrier counts are
                    # redundant with gnomAD. Mask all fields when the row comes
                    # from a control-arm/case-control/population table or carries
                    # control/unaffected counts; preserve direct clinical case
                    # affected counts on case-only observations.
                    if (
                        is_control_arm
                        or is_assoc_design
                        or affected is None
                        or (unaffected is not None and unaffected > 0)
                    ):
                        reasons.add("common_polymorphism_ba1")
                    else:
                        reasons.add("common_polymorphism_ba1_unaffected")
                elif af_val >= eff_bs1:
                    # BS1 (1%-5% popmax): preserve clinical affected cases, but
                    # suppress redundant literature unaffected counts when they
                    # are control-arm or large (>=10 unaffected carriers).
                    if is_control_arm or (
                        unaffected is not None
                        and unaffected >= CONTROL_ARM_UNAFFECTED_FLOOR
                    ):
                        reasons.add("common_polymorphism_bs1_unaffected")

    return sorted(reasons)


def _row_bound_outliers(
    conn: sqlite3.Connection,
    rows: list[dict[str, Any]],
    facts: dict[tuple[int, str, int], dict[str, Any]],
    paper_stats: dict[str, dict[str, Any]],
) -> set[int]:
    """Outlier facts whose count the source file places in a carrier column.

    Returns the ``penetrance_id`` of each fact that trips the magnitude
    predicate and whose count is (1) exactly one cell of a table row naming
    only that variant, (2) under a header that counts people, in a table with
    no control or population marker, and (3) in the same column as at least
    ``ROW_BOUND_MIN_PEERS`` other counts of the paper, each placed the same
    way in its own variant's row and none of them an outlier.  Every step is
    read from the source file here.  The model's declared label and role are not consulted
    beyond the per-variant role it must also claim, and a paper whose source
    file is missing keeps the mask.
    """
    by_pmid: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        by_pmid.setdefault(str(r.get("pmid")), []).append(r)

    def binding(r: dict[str, Any], source: SourceRows) -> Optional[RowCount]:
        value = _as_int(r.get("carriers"))
        fact = facts.get((int(r["variant_id"]), str(r["pmid"]), value or 0))
        role = ""
        try:
            declared = json.loads(r.get("count_provenance") or "{}")
            if isinstance(declared, dict):
                role = str(declared.get("carriers_count_type") or "")
        except (TypeError, ValueError, json.JSONDecodeError):
            pass
        role = (role or str(r.get("carriers_role") or "")).strip().lower()
        if (
            value is None
            or role != "per_variant_carrier"
            or not fact
            or fact["fact_type"] != "total_carriers_observed"
            or fact["provenance_kind"] != "explicit"
            or not fact["evidence_quote"]
        ):
            return None
        var_cols = {row[1] for row in conn.execute("PRAGMA table_info(variants)")}
        struct_col = (
            "structural_description" if "structural_description" in var_cols else "NULL"
        )
        legacy_col = "legacy_notation" if "legacy_notation" in var_cols else "NULL"
        identity = conn.execute(
            f"SELECT gene_symbol, protein_notation, cdna_notation, {struct_col}, {legacy_col} "
            "FROM variants WHERE variant_id=?",
            (r["variant_id"],),
        ).fetchone()
        if not identity or not identity[0]:
            return None
        return source.bind(
            fact["evidence_quote"],
            value,
            identity[0],
            identity[1],
            identity[2],
            structural_description=identity[3],
            legacy_notation=identity[4],
        )

    kept: set[int] = set()
    for pmid, paper_rows in by_pmid.items():
        stats = paper_stats.get(pmid)
        outliers = [r for r in paper_rows if _paper_outlier_triggered(r, stats)]
        source_file = next(
            (r["source_file"] for r in paper_rows if r.get("source_file")), ""
        )
        if not outliers or not source_file:
            continue
        source = SourceRows.read(str(source_file), pmid)
        if not source.lines:
            continue
        outlier_ids = {r["penetrance_id"] for r in outliers}
        peers = [
            found
            for r in paper_rows
            if r["penetrance_id"] not in outlier_ids and (found := binding(r, source))
        ]
        for r in outliers:
            found = binding(r, source)
            if (
                found
                and counts_people(found)
                and sum(peer.same_column(found) for peer in peers)
                >= ROW_BOUND_MIN_PEERS
            ):
                kept.add(r["penetrance_id"])
    return kept


def decide_tier(reasons: list[str]) -> str:
    """Map reason codes to a tier. Soft: any reason quarantines (keeps the row);
    a clean fact stays trusted. (Severity weighting can come later.)"""
    return "quarantine" if reasons else "trusted"


def _paper_carrier_stats(
    rows: list[dict[str, Any]],
) -> dict[str, dict[str, Any]]:
    """Per-PMID median + count of non-null carrier values, for the outlier rule."""
    by_pmid: dict[str, list[int]] = {}
    for r in rows:
        c = _as_int(r.get("carriers"))
        if c is not None:
            by_pmid.setdefault(str(r.get("pmid")), []).append(c)
    stats: dict[str, dict[str, Any]] = {}
    for pmid, values in by_pmid.items():
        stats[pmid] = {
            "carriers_median": statistics.median(values) if values else None,
            "carriers_n": len(values),
        }
    return stats


def apply_trust_gate(
    db_path: str | Path,
    *,
    figure_promotion: Optional[bool] = None,
    maf_policy: Optional[str] = None,
    ba1_threshold: Optional[float] = None,
    bs1_threshold: Optional[float] = None,
) -> dict[str, Any]:
    """Tier every ``penetrance_data`` fact in the DB. Soft-quarantine only: sets
    ``trust_tier`` / ``trust_reasons`` / ``trust_rule_version``; never NULLs a
    count or deletes a row. Idempotent — re-running re-tiers against current
    structural rules while retaining already-composed paper-level field masks.
    The paper gate must still run afterward to validate their payload hash.
    ``figure_promotion`` (None = the ``FIGURE_COUNT_PROMOTION_ENABLED``
    setting, default off) decides whether corroborated figure fills may be
    trusted in this run. ``maf_policy`` (None = ``GVF_MAF_TRUST_POLICY``,
    default ``asymmetric_gnomad``) selects the gnomAD popmax AF & control-arm
    polymorphism strategy. Returns ``{trusted, quarantine, by_reason,
    rule_version, figure_count_promotion, maf_trust_policy}``.
    """
    db_path = str(db_path)
    promote = (
        figure_count_promotion_enabled()
        if figure_promotion is None
        else bool(figure_promotion)
    )
    eff_policy = maf_policy if maf_policy is not None else maf_trust_policy()
    eff_ba1 = ba1_threshold if ba1_threshold is not None else maf_ba1_threshold()
    eff_bs1 = bs1_threshold if bs1_threshold is not None else maf_bs1_threshold()
    version = rule_version(
        figure_promotion=promote,
        maf_policy=eff_policy,
        ba1_threshold=eff_ba1,
        bs1_threshold=eff_bs1,
    )
    conn = sqlite3.connect(db_path)
    try:
        conn.row_factory = sqlite3.Row
        tables = {
            r[0]
            for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")
        }
        pd_cols = {r[1] for r in conn.execute("PRAGMA table_info(penetrance_data)")}
        for name, declaration in (
            ("trust_tier", "TEXT DEFAULT 'trusted'"),
            ("trust_reasons", "TEXT"),
            ("trust_rule_version", "TEXT"),
            ("field_trust", "TEXT"),
            ("trust_sources", "TEXT"),
        ):
            if name not in pd_cols:
                conn.execute(
                    f"ALTER TABLE penetrance_data ADD COLUMN {name} {declaration}"
                )
        # Pull each count fact with its fact-level count provenance (variant ↔
        # paper carries the count_provenance JSON).
        # Optional study columns (PR-1 A2); tolerate pre-study-record DBs.
        em_cols = {r[1] for r in conn.execute("PRAGMA table_info(extraction_metadata)")}
        study_select = []
        for col in (
            "study_design",
            "ascertainment",
            "study_type",
            "cohort_source",
            "population",
            "source_file",
        ):
            if col in em_cols:
                study_select.append(f"em.{col} AS {col}")
            else:
                study_select.append(f"NULL AS {col}")
        study_sql = ",\n                       ".join(study_select)

        # Typed count roles now live on the fact row itself. They are derived
        # from the same declaration as the JSON below, so preferring them
        # changes no decision where that JSON is present and parseable -- but
        # the JSON hangs off a LEFT JOIN to variant_papers, so a missing or
        # malformed blob silently dropped the role and a family count read as
        # an individual count. Reading the persisted column recovers that.
        role_select = []
        for col in ("carriers_role", "affected_role", "unaffected_role"):
            role_select.append(
                f"pd.{col} AS {col}" if col in pd_cols else f"NULL AS {col}"
            )
        # The somatic-versus-germline check's label for this observation;
        # absent on databases the check has never run on.
        role_select.append(
            f"pd.{ORIGIN_LABEL_COLUMN} AS origin_label"
            if ORIGIN_LABEL_COLUMN in pd_cols
            else "NULL AS origin_label"
        )
        role_sql = ",\n                       ".join(role_select)

        # Optional gnomAD population AF columns from vf_enrichment (populated by
        # scripts/enrich_from_variantfeatures.py when VariantFeatures carries
        # annotations_population). Tolerate legacy DBs without vf_enrichment.
        vf_join = ""
        vf_select = "NULL AS gnomad_af_global, NULL AS gnomad_af_popmax"
        if "vf_enrichment" in tables:
            vf_cols = {r[1] for r in conn.execute("PRAGMA table_info(vf_enrichment)")}
            if {"gnomad_af_global", "gnomad_af_popmax"} <= vf_cols:
                vf_join = "LEFT JOIN vf_enrichment ve ON ve.variant_id = pd.variant_id"
                vf_select = (
                    "ve.gnomad_af_global AS gnomad_af_global, "
                    "ve.gnomad_af_popmax AS gnomad_af_popmax"
                )

        rows = [
            dict(r)
            for r in conn.execute(
                f"""
                SELECT pd.penetrance_id       AS penetrance_id,
                       pd.variant_id           AS variant_id,
                       pd.pmid                 AS pmid,
                       pd.total_carriers_observed AS carriers,
                       pd.affected_count       AS affected,
                       pd.unaffected_count     AS unaffected,
                       pd.uncertain_count      AS uncertain,
                       pd.trust_tier            AS existing_trust_tier,
                       pd.trust_reasons         AS existing_trust_reasons,
                       pd.trust_rule_version    AS existing_trust_rule_version,
                       pd.field_trust           AS existing_field_trust,
                       vp.count_provenance     AS count_provenance,
                       vp.source_layer         AS variant_paper_source_layer,
                       vp.source_location      AS variant_paper_source_location,
                       {role_sql},
                       {study_sql},
                       {vf_select}
                FROM penetrance_data pd
                LEFT JOIN variant_papers vp
                       ON vp.variant_id = pd.variant_id AND vp.pmid = pd.pmid
                LEFT JOIN extraction_metadata em
                       ON em.pmid = pd.pmid
                      AND em.extraction_id = (
                              SELECT MAX(em2.extraction_id)
                              FROM extraction_metadata em2
                              WHERE em2.pmid = pd.pmid
                          )
                {vf_join}
                """
            )
        ]

        # Bind the exact carrier fact's code-owned source and locator to the
        # trust decision.  Older DBs may not have fact_provenance; the persisted
        # variant_papers layer/location above remains the conservative fallback.
        carrier_fact_provenance: dict[tuple[int, str, int], dict[str, Any]] = {}
        if "fact_provenance" in tables:
            fact_cols = {
                r[1] for r in conn.execute("PRAGMA table_info(fact_provenance)")
            }
            required = {
                "provenance_id",
                "variant_id",
                "pmid",
                "fact_type",
                "fact_value",
                "source_location",
                "source_table",
                "source_row",
                "source_column",
                "source_layer",
                "provenance_kind",
            }
            if required <= fact_cols:
                quote_expr = (
                    "evidence_quote" if "evidence_quote" in fact_cols else "NULL"
                )
                for fact in conn.execute(
                    f"""
                    SELECT variant_id, pmid, fact_type, fact_value,
                           source_location, source_table, source_row,
                           source_column, source_layer, provenance_kind,
                           {quote_expr} AS evidence_quote
                    FROM fact_provenance
                    WHERE fact_type IN ('total_carriers_observed', 'patient_count')
                    ORDER BY variant_id, pmid,
                             CASE fact_type
                                 WHEN 'total_carriers_observed' THEN 0 ELSE 1 END,
                             CASE provenance_kind
                                 WHEN 'explicit' THEN 0 ELSE 1 END,
                             provenance_id
                    """
                ):
                    value = _as_int(fact["fact_value"])
                    if value is None:
                        continue
                    key = (int(fact["variant_id"]), str(fact["pmid"]), value)
                    carrier_fact_provenance.setdefault(key, dict(fact))

        paper_stats = _paper_carrier_stats(rows)
        source_clauses = lru_cache(maxsize=8)(results_clauses)
        row_bound = _row_bound_outliers(
            conn, rows, carrier_fact_provenance, paper_stats
        )
        stats: dict[str, Any] = {
            "trusted": 0,
            "quarantine": 0,
            "by_reason": {},
            "paper_outlier_source_supported": 0,
            "paper_outlier_row_bound": len(row_bound),
            "rule_version": version,
            "figure_count_promotion": promote,
            "maf_trust_policy": eff_policy,
        }
        updates: list[tuple[str, str, str, str, str, int]] = []
        for r in rows:
            provenance = {}
            raw = r.get("count_provenance")
            if raw:
                try:
                    provenance = json.loads(raw)
                except (TypeError, ValueError, json.JSONDecodeError):
                    provenance = {}
            if not isinstance(provenance, dict):
                provenance = {}
            provenance["_variant_paper_source_layer"] = r.get(
                "variant_paper_source_layer"
            )
            provenance["_variant_paper_source_location"] = r.get(
                "variant_paper_source_location"
            )
            carrier_value = _as_int(r.get("carriers"))
            fact = (
                carrier_fact_provenance.get(
                    (int(r["variant_id"]), str(r["pmid"]), carrier_value)
                )
                if carrier_value is not None
                else None
            )
            if fact:
                for source_key in (
                    "source_layer",
                    "source_location",
                    "source_table",
                    "source_row",
                    "source_column",
                ):
                    provenance[f"_carriers_fact_{source_key}"] = fact.get(source_key)
            # Fill only what the JSON did not supply, so the persisted column
            # is a recovery path rather than an override.
            for field in ("carriers", "affected", "unaffected"):
                key = f"{field}_count_type"
                persisted = str(r.get(f"{field}_role") or "").strip()
                if not str(provenance.get(key) or "").strip() and persisted:
                    provenance[key] = persisted
            study_context = {
                "study_design": r.get("study_design"),
                "ascertainment": r.get("ascertainment"),
                "study_type": r.get("study_type"),
            }
            pmid_stats = paper_stats.get(str(r.get("pmid")))
            source_bound_numerator = False
            if (
                carrier_value is not None
                and POPULATION_STUDY_CARRIER_FLOOR
                <= carrier_value
                <= POPULATION_CARRIER_CEILING
                and r.get("study_design") in {"cohort_population", "cohort_biobank"}
                and provenance.get("carriers_count_type") == "per_variant_carrier"
                and fact
                and fact["fact_type"] == "total_carriers_observed"
                and fact["provenance_kind"] == "explicit"
                and fact["source_layer"] == "llm_text"
                and fact["evidence_quote"]
                and r.get("source_file")
            ):
                var_cols_n = {
                    row[1] for row in conn.execute("PRAGMA table_info(variants)")
                }
                s_col_n = (
                    "structural_description"
                    if "structural_description" in var_cols_n
                    else "NULL"
                )
                l_col_n = (
                    "legacy_notation" if "legacy_notation" in var_cols_n else "NULL"
                )
                identity = conn.execute(
                    f"SELECT gene_symbol, protein_notation, cdna_notation, {s_col_n}, {l_col_n} "
                    "FROM variants WHERE variant_id=?",
                    (r["variant_id"],),
                ).fetchone()
                if identity:
                    source_bound_numerator = verifies_carrier_numerator(
                        source_clauses(r["source_file"], str(r["pmid"])),
                        fact["evidence_quote"],
                        carrier_value,
                        identity[0],
                        identity[1],
                        identity[2],
                        structural_description=identity[3],
                        legacy_notation=identity[4],
                    )
            if _paper_outlier_triggered(r, pmid_stats) and (
                _source_supported_table_carrier(provenance)
            ):
                stats["paper_outlier_source_supported"] += 1
            reasons = evaluate_fact(
                r,
                provenance,
                pmid_stats,
                study_context=study_context,
                origin_label=r.get("origin_label"),
                figure_promotion=promote,
                source_bound_numerator=source_bound_numerator,
                source_bound_row_count=r["penetrance_id"] in row_bound,
                gnomad_af_popmax=r.get("gnomad_af_popmax"),
                maf_policy=eff_policy,
                ba1_threshold=eff_ba1,
                bs1_threshold=eff_bs1,
            )
            existing_reasons: list[str] = []
            try:
                parsed_reasons = json.loads(r.get("existing_trust_reasons") or "[]")
                if isinstance(parsed_reasons, list):
                    existing_reasons = [str(value) for value in parsed_reasons]
            except (TypeError, ValueError, json.JSONDecodeError):
                pass
            paper_reasons = [
                reason
                for reason in existing_reasons
                if reason.startswith("paper_final_check:")
            ]
            combined_reasons = sorted(set(reasons) | set(paper_reasons))

            # Per-reason field masking: most reasons quarantine the whole fact
            # (all count fields); field-scoped reasons (e.g.
            # implied_unaffected_zero) quarantine only the unsupported field so a
            # well-sourced affected/total count on the same row stays trusted.
            field_trust = {field: "trusted" for field in COUNT_TRUST_FIELDS}
            for reason in reasons:
                for field in _fields_masked_by(reason):
                    field_trust[field] = "quarantine"
            if paper_reasons:
                try:
                    existing_fields = json.loads(r.get("existing_field_trust") or "{}")
                except (TypeError, ValueError, json.JSONDecodeError):
                    existing_fields = {}
                if isinstance(existing_fields, dict):
                    for field in COUNT_TRUST_FIELDS:
                        if existing_fields.get(field) == "quarantine":
                            field_trust[field] = "quarantine"
                # Recover the mask from reason metadata if a legacy row lacks a
                # valid field_trust object.
                for reason in paper_reasons:
                    field = reason.rsplit(":", 1)[-1]
                    if field in COUNT_TRUST_FIELDS:
                        field_trust[field] = "quarantine"

            tier = (
                "quarantine"
                if any(value == "quarantine" for value in field_trust.values())
                else "trusted"
            )
            stats[tier] += 1
            for reason in combined_reasons:
                stats["by_reason"][reason] = stats["by_reason"].get(reason, 0) + 1
            sources = []
            if reasons:
                sources.append("structural")
            if paper_reasons:
                sources.append("paper_final_check")
            prior_composer_versions = [
                part
                for part in str(r.get("existing_trust_rule_version") or "").split("|")
                if part.startswith("pfcg")
            ]
            composed_version = "|".join([version, *prior_composer_versions])
            updates.append(
                (
                    tier,
                    json.dumps(combined_reasons),
                    composed_version,
                    json.dumps(field_trust, sort_keys=True),
                    json.dumps(sources),
                    r["penetrance_id"],
                )
            )

        conn.executemany(
            "UPDATE penetrance_data SET trust_tier=?, trust_reasons=?, "
            "trust_rule_version=?, field_trust=?, trust_sources=? "
            "WHERE penetrance_id=?",
            updates,
        )
        conn.commit()
        logger.info(
            "trust gate: %d trusted, %d quarantined (%s), "
            "%d source-supported table outlier(s) and %d row-bound outlier(s) "
            "retained, figure count promotion %s [%s]",
            stats["trusted"],
            stats["quarantine"],
            stats["by_reason"],
            stats["paper_outlier_source_supported"],
            stats["paper_outlier_row_bound"],
            "on" if promote else "off",
            version,
        )
        return stats
    finally:
        conn.close()
