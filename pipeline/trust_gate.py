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
  variants in the same paper (median x k).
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
import re
import sqlite3
import statistics
from pathlib import Path
from typing import Any, Optional

from pipeline.count_provenance import PATIENT_ROW_PHENOTYPE_SOURCE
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
    r"\bmaf\b|\ba[cn]\b|minor\s*allele|population\s*frequency|"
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
    "paper_outlier",
    "study_type_mismatch",
    "negative_count",
    "implied_unaffected_zero",
    "recovered_count_unverified",
    "figure_count_unverified",
    "somatic_observation",
)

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
    "implied_unaffected_zero": ("unaffected",),
    "family_count_not_carrier": ("total_carriers",),
    "recovered_count_unverified": ("total_carriers", "affected", "unaffected"),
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


def rule_version(*, figure_promotion: bool = False) -> str:
    """Short content hash of the rule set + thresholds, so a stored fact's
    ``trust_rule_version`` pins the exact generation of rules that tiered it.

    It also pins the versions of the code whose output the rules read (the
    somatic-versus-germline label, the figure corroboration audit) and whether
    corroborated figure fills were let into the trusted projection."""
    payload = json.dumps(
        {
            "rules": RULE_IDS,
            "denominator_types": sorted(DENOMINATOR_COUNT_TYPES),
            "population_ceiling": POPULATION_CARRIER_CEILING,
            "outlier_k": OUTLIER_K,
            "outlier_floor": OUTLIER_ABS_FLOOR,
            "source_supported_table_layers": sorted(SOURCE_SUPPORTED_TABLE_LAYERS),
            "population_label_re": POPULATION_LABEL_RE.pattern,
            "study_type_mismatch_designs": sorted(STUDY_TYPE_MISMATCH_DESIGNS),
            "population_study_designs": sorted(POPULATION_STUDY_DESIGNS),
            "population_study_carrier_floor": POPULATION_STUDY_CARRIER_FLOOR,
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
        },
        sort_keys=True,
    )
    # tg6: an explicitly labelled, code-parsed per-variant table cell outranks
    # the within-paper median heuristic.  The outlier rule remains active for
    # prose, model-authored tables, and unlabelled/ambiguous count columns.
    # tg7: an observation the somatic-versus-germline check labelled
    # tumour-only has every count field masked.
    # tg8: a figure fill stamped corroborated is trusted only while promotion
    # is on for this gate run, and only with a valid audit record of the
    # current audit version (rule allowed for that field, supporting quote).
    return "tg8-" + hashlib.sha256(payload.encode("utf-8")).hexdigest()[:12]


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
        reasons.add("population_count")

    # study_type_mismatch: clinical carrier/penetrance counts from review /
    # functional / GWAS papers are soft-quarantined (still auditable).
    has_clinical_count = any(
        v is not None and v > 0 for v in (carriers, affected, unaffected)
    )
    if design in STUDY_TYPE_MISMATCH_DESIGNS and has_clinical_count:
        reasons.add("study_type_mismatch")

    # paper_outlier: carrier count is a wild outlier vs the paper's other rows.
    # A code-parsed, explicitly labelled per-variant table cell is primary
    # source evidence and outranks this distributional triage signal.
    if _paper_outlier_triggered(counts, paper_stats) and not (
        _source_supported_table_carrier(provenance)
    ):
        reasons.add("paper_outlier")

    return sorted(reasons)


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
    db_path: str | Path, *, figure_promotion: Optional[bool] = None
) -> dict[str, Any]:
    """Tier every ``penetrance_data`` fact in the DB. Soft-quarantine only: sets
    ``trust_tier`` / ``trust_reasons`` / ``trust_rule_version``; never NULLs a
    count or deletes a row. Idempotent — re-running re-tiers against current
    structural rules while retaining already-composed paper-level field masks.
    The paper gate must still run afterward to validate their payload hash.
    ``figure_promotion`` (None = the ``FIGURE_COUNT_PROMOTION_ENABLED``
    setting, default off) decides whether corroborated figure fills may be
    trusted in this run. Returns ``{trusted, quarantine, by_reason,
    rule_version, figure_count_promotion}``.
    """
    db_path = str(db_path)
    promote = (
        figure_count_promotion_enabled()
        if figure_promotion is None
        else bool(figure_promotion)
    )
    version = rule_version(figure_promotion=promote)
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
                       {study_sql}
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
                for fact in conn.execute(
                    """
                    SELECT variant_id, pmid, fact_type, fact_value,
                           source_location, source_table, source_row,
                           source_column, source_layer, provenance_kind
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
        stats: dict[str, Any] = {
            "trusted": 0,
            "quarantine": 0,
            "by_reason": {},
            "paper_outlier_source_supported": 0,
            "rule_version": version,
            "figure_count_promotion": promote,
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
            "%d source-supported table outlier(s) retained, figure count "
            "promotion %s [%s]",
            stats["trusted"],
            stats["quarantine"],
            stats["by_reason"],
            stats["paper_outlier_source_supported"],
            "on" if promote else "off",
            version,
        )
        return stats
    finally:
        conn.close()
