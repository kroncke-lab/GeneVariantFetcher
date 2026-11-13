#!/usr/bin/env python3
"""Build a new, adjudication-bound BRCA2 association analysis without editing freezes.

Run with explicit local source paths, e.g. see the generated README's command.
Requires the optional scipy package and the source-adjudication lane's CSV.
Every input is hashed. Recovered tables are routed to a model queue unless their
study denominators and participant independence have been explicitly verified.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

import numpy as np
import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")
sys.path.insert(0, str(ROOT))
from utils.study_design_model import (  # noqa: E402
    BRCA2_DBD,
    SGE_CATEGORIES,
    CaseControlEvidence,
    association_map,
    evidence_against_noncarrier_reference,
    fit_feature_odds,
    legacy_beta_mean,
    mechanism_route,
)

AA3 = dict(
    zip(
        "Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split(),
        "ARNDCQEGHILKMFPSTWYV",
    )
)
ENDPOINT = "breast_cancer"
BBJ_MAX_MISSING_CALLS = 620


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def protein_key(value: str) -> str:
    value = str(value).removeprefix("p.")
    return re.sub("|".join(AA3), lambda m: AA3[m[0]], value).replace("*", "X")


def cdna_key(value: object) -> str:
    return str(value).split(":")[-1].replace(" ", "") if pd.notna(value) else ""


def frequency_carrier_bounds(frequency: float, total: int) -> tuple[int, int]:
    """Conservative bounds from the existing female-source curation contract.

    SD1 specifies >=98% call rate but not per-variant tested denominators. The
    existing curator allows 620 missing calls in either arm, above 2% of all
    30,926 initially described samples, plus five-decimal frequency rounding.
    """
    low = max(0, frequency - 0.000005) * max(0, total - BBJ_MAX_MISSING_CALLS)
    high = min(1, frequency + 0.000005) * total
    return math.ceil(low - 1e-9), math.floor(high + 1e-9)


def read_verified_bbj(workbook: Path, text_path: Path) -> tuple[pd.DataFrame, int, int]:
    """Use the female SD1 headers, not pre-QC enrollment denominators in Table 1."""
    wb = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    ws = wb.worksheets[0]
    values = list(ws.values)
    if "women" not in str(values[0][0]).lower():
        raise ValueError("Expected the female Supplementary Data 1 workbook")
    header = values[1]
    cases = int(
        re.search(r"in ([\d,]+) cases", str(header[11])).group(1).replace(",", "")
    )
    controls = int(
        re.search(r"in ([\d,]+) controls", str(header[12])).group(1).replace(",", "")
    )
    text = text_path.read_text().replace(",", "")
    if not re.search(
        rf"{cases} (?:unselected )?(?:breast cancer )?(?:patients|cases)", text
    ):
        raise ValueError("Post-QC case denominator not corroborated by main text")
    if not re.search(rf"{controls} (?:female )?controls", text):
        raise ValueError("Post-QC control denominator not corroborated by main text")
    records = []
    for number, row in enumerate(values[2:], start=3):
        if len(row) < 17 or row[5] != "BRCA2":
            continue
        records.append(
            dict(
                source_excel_row=number,
                cdna=cdna_key(row[7]),
                key=protein_key(row[9]),
                effect=row[6],
                source_case_frequency=float(row[11]),
                source_control_frequency=float(row[12]),
                source_classification=row[16],
                sampled_cases=cases,
                sampled_controls=controls,
            )
        )
    wb.close()
    return pd.DataFrame(records), cases, controls


def build_features(
    units: pd.DataFrame, functional: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Use allele-level S3 assay features; never S8 integrated clinical classes."""
    sge = functional.copy()
    sge["cdna_key"] = sge["Coding sequence change (c.)"].map(cdna_key)
    sge = sge[sge.cdna_key != ""]
    if sge.cdna_key.duplicated().any():
        raise ValueError("SGE alleles must be unique before feature mapping")
    sge = sge.set_index("cdna_key")
    features = units.copy()
    features["dbd"] = features.aa_pos.between(*BRCA2_DBD).astype(int)
    return features, sge


def attach_assay(row: pd.Series, sge: pd.DataFrame) -> tuple[str, float]:
    cdna = cdna_key(row.get("cdna", ""))
    if cdna not in sge.index:
        return "missing", np.nan
    assay = sge.loc[cdna]
    if str(assay["Amino acid change (p.)"]) != row["key"]:
        return "identity_conflict", np.nan
    return str(assay["Functional category"]), float(
        assay["Model based functional score"]
    )


def make_evidence(row: pd.Series) -> CaseControlEvidence:
    def count(value: float) -> int:
        if (
            isinstance(value, (bool, np.bool_))
            or not np.isfinite(value)
            or value < 0
            or value != int(value)
        ):
            raise ValueError("Model counts must be finite nonnegative integers")
        return int(value)

    return CaseControlEvidence(
        study_id=str(int(row.pmid)),
        allele_id=cdna_key(row.cdna) or f"protein:{row.key}",
        case_carriers=count(row.female_breast_affected),
        control_carriers=count(row.female_breast_unaffected),
        sampled_cases=count(row.sampled_cases),
        sampled_controls=count(row.sampled_controls),
        denominator_source=str(row.denominator_source),
        endpoint=str(row.endpoint),
        sex=str(row.sex),
        cohort_ids=(str(row.get("cohort_id", "")),),
    )


def adjudicated_model_rows(
    adjudication: pd.DataFrame,
    bbj: pd.DataFrame,
    cases: int,
    controls: int,
    source: str,
) -> pd.DataFrame:
    needed = {
        "source_row_id",
        "key",
        "pmid",
        "female_breast_affected",
        "female_breast_unaffected",
        "adjudication_state",
        "study_design",
    }
    if not needed.issubset(adjudication.columns):
        raise ValueError(
            f"Missing adjudication columns: {sorted(needed - set(adjudication.columns))}"
        )
    rows = adjudication.copy()
    primary_cdna = rows.get("cdna", pd.Series("", index=rows.index)).map(cdna_key)
    source_cdna = rows.get("source_cdna", pd.Series("", index=rows.index)).map(cdna_key)
    rows["identity_discordance"] = (
        (primary_cdna != "") & (source_cdna != "") & (primary_cdna != source_cdna)
    )
    rows["cdna"] = primary_cdna.where(primary_cdna != "", source_cdna)
    bbj_lookup = bbj.set_index("cdna")
    if not bbj_lookup.index.is_unique:
        raise ValueError("Source BBJ alleles are duplicated")
    reasons, routes, denom_cases, denom_controls, denom_sources = [], [], [], [], []
    for _, row in rows.iterrows():
        a, u = row.female_breast_affected, row.female_breast_unaffected
        route = mechanism_route("BRCA2", str(row.key), row.cdna)
        nc = row.get("sampled_cases", np.nan)
        nu = row.get("sampled_controls", np.nan)
        src = row.get("denominator_source", "")
        reason = ""
        count_status = str(row.get("count_status", "unverified"))
        denominator_verified = row.get("sampling_denominators_verified", False)
        denominator_verified = (
            denominator_verified is True or str(denominator_verified).lower() == "true"
        )
        if row.adjudication_state != "included":
            reason = f"adjudication_{row.adjudication_state}"
        elif (
            row.get("sex") != "female"
            or row.get("endpoint") != "breast_cancer"
            or row.get("germline_status") != "germline"
        ):
            reason = "incompatible_sex_endpoint_or_germline_status"
        elif row.identity_discordance:
            reason = "source_cdna_discordance"
        elif route != "protein_missense":
            reason = route
        elif row.study_design != "case_control":
            reason = "design_not_case_control"
        elif pd.isna(a) or pd.isna(u):
            reason = "carrier_partition_unassessed"
        elif not (
            not isinstance(a, (bool, np.bool_))
            and not isinstance(u, (bool, np.bool_))
            and np.isfinite(a)
            and np.isfinite(u)
            and a >= 0
            and u >= 0
            and int(a) == a
            and int(u) == u
        ):
            reason = "invalid_sampling_counts"
        elif count_status not in {
            "source_partition_verified",
            "primary_workbook_distinct_samples_verified",
            "source_report_verified_not_independently_validated",
        }:
            if not (
                int(row.pmid) == 30287823
                and count_status == "previous_source_review_preserved"
            ):
                reason = "carrier_counts_unverified"
        if int(row.pmid) == 30287823:
            nc, nu, src = cases, controls, source
            denominator_verified = True
            if not reason:
                if row.cdna not in bbj_lookup.index:
                    reason = "allele_absent_from_female_source"
                else:
                    source_row = bbj_lookup.loc[row.cdna]
                    if source_row.key != row.key:
                        reason = "source_allele_protein_discordance"
                    else:
                        a_low, a_high = frequency_carrier_bounds(
                            source_row.source_case_frequency, cases
                        )
                        u_low, u_high = frequency_carrier_bounds(
                            source_row.source_control_frequency, controls
                        )
                        if a_low != a_high or u_low != u_high:
                            reason = "source_carrier_count_not_identified"
                        elif a != a_low or u != u_low:
                            reason = "source_count_discordance"
        if not reason and (
            pd.isna(nc) or pd.isna(nu) or not str(src).strip() or str(src) == "nan"
        ):
            reason = "sampling_denominators_unverified"
        if not reason and not denominator_verified:
            reason = "sampling_denominator_verification_missing"
        if not reason:
            try:
                check = row.copy()
                (
                    check["sampled_cases"],
                    check["sampled_controls"],
                    check["denominator_source"],
                ) = nc, nu, src
                make_evidence(check)
            except (ValueError, TypeError):
                reason = "invalid_sampling_counts"
        reasons.append(reason)
        routes.append(route)
        denom_cases.append(nc)
        denom_controls.append(nu)
        denom_sources.append(src)
    rows["mechanism_route"] = routes
    rows["model_block_reason"] = reasons
    rows["sampled_cases"], rows["sampled_controls"], rows["denominator_source"] = (
        denom_cases,
        denom_controls,
        denom_sources,
    )
    rows["model_identity"] = rows.cdna.where(
        rows.cdna != "", "protein:" + rows.key.astype(str)
    )
    duplicates = rows[rows.model_block_reason == ""].duplicated(
        ["pmid", "model_identity"], keep=False
    )
    rows.loc[duplicates[duplicates].index, "model_block_reason"] = (
        "duplicate_study_allele_requires_resolution"
    )
    rows["model_eligible"] = rows.model_block_reason == ""
    rows["absolute_risk_status"] = "unidentified_missing_compatible_baseline"
    rows["pooling_performed"] = False
    return rows


def cross_validate(frame: pd.DataFrame, output: Path) -> pd.DataFrame:
    """Hold out whole residues, refitting every scaler and coefficient each fold."""
    data = frame.reset_index(drop=True).copy()
    data["fold"] = data.aa_pos.astype(int).map(
        lambda n: int(hashlib.sha256(str(n).encode()).hexdigest()[:8], 16) % 5
    )
    base = np.column_stack([data.am.to_numpy(float), data.am.isna().to_numpy(float)])
    dbd = np.column_stack([base, data.dbd])
    classes = np.column_stack(
        [
            dbd,
            *[
                (data.sge_category == category).astype(float)
                for category in SGE_CATEGORIES
            ],
            (~data.sge_category.isin(SGE_CATEGORIES)).astype(float),
        ]
    )
    score = np.column_stack(
        [dbd, data.sge_score.to_numpy(float), data.sge_score.isna().astype(float)]
    )
    matrices = {
        "AM": base,
        "AM_DBD": dbd,
        "AM_DBD_SGE_classes": classes,
        "AM_DBD_SGE_score": score,
    }
    rows = [make_evidence(row) for _, row in data.iterrows()]
    output_rows, preprocess = [], []
    for arm, features in matrices.items():
        for fold in sorted(data.fold.unique()):
            train = np.flatnonzero(data.fold.to_numpy() != fold)
            test = np.flatnonzero(data.fold.to_numpy() == fold)
            if not len(train) or not len(test):
                raise ValueError("Not enough residue groups for held-out validation")
            assert not set(data.iloc[train].aa_pos) & set(data.iloc[test].aa_pos)
            model = fit_feature_odds([rows[i] for i in train], features[train])
            predictions = model.predict_log_odds(features[test])
            preprocess.append(
                dict(
                    arm=arm,
                    fold=int(fold),
                    training_rows=len(train),
                    test_rows=len(test),
                    median=model.median.tolist(),
                    center=model.center.tolist(),
                    scale=model.scale.tolist(),
                    coefficients=model.coefficients.tolist(),
                )
            )
            for index, theta in zip(test, predictions):
                evidence = rows[index]
                ll, _ = evidence.conditional().evaluate(float(theta))
                null_ll, _ = evidence.conditional().evaluate(0.0)
                output_rows.append(
                    dict(
                        source_row_id=data.iloc[index].source_row_id,
                        key=data.iloc[index].key,
                        cdna=data.iloc[index].cdna,
                        aa_pos=int(data.iloc[index].aa_pos),
                        arm=arm,
                        fold=int(fold),
                        heldout_log_odds_ratio=float(theta),
                        heldout_conditional_log_likelihood=ll,
                        null_log_likelihood=null_ll,
                        case_carriers=evidence.case_carriers,
                        control_carriers=evidence.control_carriers,
                    )
                )
    predictions = pd.DataFrame(output_rows)
    predictions.to_csv(output / "heldout_predictions.csv", index=False)
    (output / "fold_preprocessing.json").write_text(
        json.dumps(preprocess, indent=2) + "\n"
    )
    summary = (
        predictions.groupby("arm")
        .agg(
            rows=("key", "size"),
            conditional_log_likelihood=("heldout_conditional_log_likelihood", "sum"),
            null_log_likelihood=("null_log_likelihood", "sum"),
        )
        .reset_index()
    )
    summary["gain_vs_neutral"] = (
        summary.conditional_log_likelihood - summary.null_log_likelihood
    )
    summary.to_csv(output / "heldout_summary.csv", index=False)
    return summary


def analyze_recovered_dorling_training(
    replay: Path, source_text: Path, output: Path
) -> dict:
    """Consume recovered S16 counts using Table 1's exact noncarrier reference."""
    text = source_text.read_text()
    block = re.search(r"\| BRCA2 \|[^\n]*\n(.*?)\| CHEK2 \|", text, re.S)
    if block is None:
        raise ValueError("Dorling Table 1 BRCA2 reference block absent")
    match = re.search(
        r"\| Non-carriers \|[^|]*\|\s*([\d,]+)\s*\|\s*([\d,]+)\s*\|", block[1]
    )
    if match is None:
        raise ValueError("Dorling BRCA2 noncarrier reference counts absent")
    ref_cases, ref_controls = (int(v.replace(",", "")) for v in match.groups())
    reference_hash = sha(source_text)
    document = json.loads(replay.read_text())
    expected_view = {
        "affected": "Training_cases",
        "unaffected": "Training_controls",
    }
    if document.get("column_overrides") not in ({}, expected_view):
        raise ValueError(
            "Only the population-training S16 count view aligns with Table 1 reference"
        )
    if sha(Path(document["source_file"])) != document["source_sha256"]:
        raise ValueError(
            "Recovered S16 source workbook hash differs from replay receipt"
        )
    variants = [v for table in document["tables"] for v in table["variants"]]
    if any(v.get("source_count_view") != expected_view for v in variants):
        raise ValueError("Recovered source count view is not exclusively S16 training")
    # Confirm source view alignment to both low/high carrier classes in Table 1.
    carrier_classes = re.findall(
        r"\| Variant with (?:low|high) Helix score \|\s*(\d+)\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|",
        block[1],
    )
    if len(carrier_classes) != 2:
        raise ValueError("Dorling carrier reference-class counts missing")
    expected_variants, expected_a, expected_u = np.asarray(
        carrier_classes, dtype=int
    ).sum(axis=0)
    actual_a = sum(v["penetrance_data"]["affected_count"] for v in variants)
    actual_u = sum(v["penetrance_data"]["unaffected_count"] for v in variants)
    if (len(variants), actual_a, actual_u) != (
        expected_variants,
        expected_a,
        expected_u,
    ):
        raise ValueError(
            "Recovered training counts do not align with Table 1 carrier groups"
        )
    source = (
        f"{source_text.resolve()} Table 1 BRCA2 noncarriers; SHA256={reference_hash}"
    )
    records = []
    for variant in variants:
        counts = variant["penetrance_data"]
        protein = protein_key(variant["protein_notation"])
        cdna = cdna_key(variant["cdna_notation"])
        mechanism = mechanism_route("BRCA2", protein, cdna)
        evidence = evidence_against_noncarrier_reference(
            study_id="35585550_S16_population_training",
            allele_id=cdna,
            case_carriers=counts["affected_count"],
            control_carriers=counts["unaffected_count"],
            case_noncarriers=ref_cases,
            control_noncarriers=ref_controls,
            denominator_source=source,
            endpoint=ENDPOINT,
            sex="female",
        )
        result = association_map([evidence])
        records.append(
            dict(
                protein_change=protein,
                cdna=cdna,
                source_row_ordinal=variant["row_ordinal"],
                case_carriers=evidence.case_carriers,
                control_carriers=evidence.control_carriers,
                reference_case_noncarriers=ref_cases,
                reference_control_noncarriers=ref_controls,
                comparison_case_total=evidence.sampled_cases,
                comparison_control_total=evidence.sampled_controls,
                **result,
                mechanism_route=mechanism,
                prior_feature_eligible=mechanism == "protein_missense",
                model="unadjusted_variant_vs_published_noncarrier_reference",
                denominator_source=source,
                source_reference_sha256=reference_hash,
                source_workbook_sha256=document["source_sha256"],
                absolute_risk=np.nan,
                absolute_risk_status="unidentified_missing_compatible_baseline",
                pooling_performed=False,
            )
        )
    pd.DataFrame(records).to_csv(
        output / "recovered_dorling_s16_training_associations.csv", index=False
    )
    return dict(
        recovered_training_variant_rows=len(records),
        noncarrier_reference_case_count=ref_cases,
        noncarrier_reference_control_count=ref_controls,
        carrier_observations_case_sum=actual_a,
        carrier_observations_control_sum=actual_u,
        summed_carriers_are_not_assumed_unique_participants=True,
        analysis="unadjusted_variant_vs_published_noncarrier_reference",
        source_reference_sha256=reference_hash,
        source_workbook_sha256=document["source_sha256"],
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adjudication", type=Path, required=True)
    parser.add_argument("--source-workbook", type=Path, required=True)
    parser.add_argument("--source-text", type=Path, required=True)
    parser.add_argument("--recovered-tables", type=Path)
    parser.add_argument(
        "--dorling-source-text",
        type=Path,
        help="Verified primary text containing the S16 population-training noncarrier reference in Table 1",
    )
    parser.add_argument(
        "--output", type=Path, default=ROOT / "results/brca2_repairs_20260927/model"
    )
    args = parser.parse_args()
    output = args.output.resolve()
    if not output.is_relative_to(ROOT / "results"):
        raise ValueError(
            "Repair outputs must be under this checkout's results/ directory"
        )
    output.mkdir(parents=True, exist_ok=True)
    evidence_root = ROOT / "reports/brca2_penetrance_investigation_20260926"
    units_path = (
        ROOT / "reports/structure_density_eval_20260925/wp1_units/units_BRCA2.csv.gz"
    )
    assay_path = evidence_root / "literature/huang2025_tableS3_parsed.csv"
    legacy_path = evidence_root / "verify_1/all_units_site_A3_phat.csv.gz"
    nonsense_path = (
        ROOT
        / "docs/evidence/brca2_female_breast_20260914/analysis/BRCA2_female_breast/nonsense_posteriors.part001.csv.gz"
    )
    inputs = [
        args.adjudication,
        args.source_workbook,
        args.source_text,
        units_path,
        assay_path,
        legacy_path,
        nonsense_path,
    ]
    hashes = {str(p.resolve()): sha(p) for p in inputs}
    if args.dorling_source_text:
        hashes[str(args.dorling_source_text.resolve())] = sha(args.dorling_source_text)
    bbj, cases, controls = read_verified_bbj(args.source_workbook, args.source_text)
    bbj.to_csv(output / "verified_female_source.csv", index=False)
    units, sge = build_features(pd.read_csv(units_path), pd.read_csv(assay_path))
    source = f"{args.source_workbook.resolve()} sheet 1 row 2; corroborated by {args.source_text.resolve()} Results and Table 2"
    routed = adjudicated_model_rows(
        pd.read_csv(args.adjudication, low_memory=False), bbj, cases, controls, source
    )
    routed.to_csv(output / "observation_model_routing.csv.gz", index=False)
    eligible = routed[routed.model_eligible].copy()
    feature_columns = ["protein_change", "aa_pos", "am", "dbd", "G"]
    eligible = eligible.merge(
        units[feature_columns],
        left_on="key",
        right_on="protein_change",
        how="left",
        validate="many_to_one",
    )
    assay = [attach_assay(row, sge) for _, row in eligible.iterrows()]
    eligible["sge_category"] = [r[0] for r in assay]
    eligible["sge_score"] = [r[1] for r in assay]
    # New source variants need not appear in the frozen count/feature table.
    eligible["aa_pos"] = eligible.aa_pos.fillna(
        eligible.key.str.extract(r"(\d+)", expand=False).astype(float)
    )
    eligible["dbd"] = eligible.aa_pos.between(*BRCA2_DBD).astype(int)
    associations = []
    for _, row in eligible.iterrows():
        result = association_map([make_evidence(row)])
        if int(row.pmid) == 30287823:
            case_low = row.copy()
            case_low["sampled_cases"] -= BBJ_MAX_MISSING_CALLS
            control_low = row.copy()
            control_low["sampled_controls"] -= BBJ_MAX_MISSING_CALLS
            sensitivity = [
                association_map([make_evidence(r)])["odds_ratio_map"]
                for r in (case_low, control_low)
            ]
            result["odds_ratio_map_callrate_min"] = min(sensitivity)
            result["odds_ratio_map_callrate_max"] = max(sensitivity)
            result["denominator_status"] = (
                "nominal_cohort_sizes_with_620_missing_calls_per_arm_sensitivity"
            )
        associations.append(
            {
                **row.to_dict(),
                **result,
                "observed_case_fraction": row.female_breast_affected
                / (row.female_breast_affected + row.female_breast_unaffected)
                if row.female_breast_affected + row.female_breast_unaffected
                else np.nan,
                "neutral_case_fraction": row.sampled_cases
                / (row.sampled_cases + row.sampled_controls),
                "absolute_risk": np.nan,
            }
        )
    pd.DataFrame(associations).to_csv(
        output / "per_study_associations.csv", index=False
    )
    primary = eligible[eligible.pmid == 30287823].copy()
    if len(primary) < 10:
        raise ValueError(
            "Too few independently source-verified BBJ rows for comparison"
        )
    summary = cross_validate(primary, output)
    eligible.to_csv(output / "feature_ledger.csv", index=False)

    # A positive-control panel is recovered directly from the same female source;
    # distinct variants are never summed into unique participant counts.
    truncating = bbj[bbj.effect.str.contains("frameshift|stop_gained")].copy()
    truncating["A_min"], truncating["A_max"] = zip(
        *[
            frequency_carrier_bounds(freq, cases)
            for freq in truncating.source_case_frequency
        ]
    )
    truncating["U_min"], truncating["U_max"] = zip(
        *[
            frequency_carrier_bounds(freq, controls)
            for freq in truncating.source_control_frequency
        ]
    )
    identified = (truncating.A_min == truncating.A_max) & (
        truncating.U_min == truncating.U_max
    )
    truncating["A"] = truncating.A_min.where(identified)
    truncating["U"] = truncating.U_min.where(identified)
    truncating["rounding_note"] = (
        "620 missing calls in either arm plus five-decimal frequency rounding; retain only unique integer counts"
    )
    truncating["model_block_reason"] = ""
    truncating.loc[~identified, "model_block_reason"] = (
        "carrier_count_not_identified_with_missing_call_and_rounding_bounds"
    )
    truncating["odds_ratio_map"] = [
        association_map(
            [
                CaseControlEvidence(
                    "30287823",
                    row.cdna,
                    int(row.A),
                    int(row.U),
                    cases,
                    controls,
                    source,
                    ENDPOINT,
                    "female",
                )
            ]
        )["odds_ratio_map"]
        if not row.model_block_reason
        else np.nan
        for row in truncating.itertuples()
    ]
    truncating["absolute_risk_status"] = "unidentified_missing_compatible_baseline"
    truncating.to_csv(output / "source_truncating_positive_controls.csv", index=False)
    nonsense = pd.read_csv(nonsense_path)
    nonsense = nonsense[nonsense.n > 0].copy()
    nonsense["historical_status"] = "unchanged_descriptive_posterior_not_lifetime_risk"
    nonsense.to_csv(
        output / "historical_truncating_control_comparison.csv", index=False
    )

    # Preserve every historical population count and fitted mu exactly; this is
    # a labeled reference comparison, never silently relabeled calibrated risk.
    legacy = pd.read_csv(legacy_path)
    recomputed = [
        legacy_beta_mean(row.mu, row.A, row.U_lit, row.G) for row in legacy.itertuples()
    ]
    if not np.allclose(recomputed, legacy.p_hat, rtol=0, atol=1e-12):
        raise ValueError(
            "Historical reference no longer reproduces the fixed S=10/G-unaffected formula"
        )
    legacy.to_csv(output / "historical_missense_reference.csv.gz", index=False)
    preserved = dict(
        gnomad_policy="Every historical G stays unaffected; no gnomAD control arm",
        prior_strength=10,
        absolute_risk_exported=False,
        calibrated_model_status="blocked_missing_endpoint_age_population_compatible_noncarrier_baseline",
        pooling_performed=False,
        primary_study=30287823,
        sampled_cases=cases,
        sampled_controls=controls,
        model_eligible_rows=len(eligible),
        primary_rows=len(primary),
        routing_counts=routed.model_block_reason.replace("", "eligible")
        .value_counts()
        .to_dict(),
        primary_sge_covered=int(primary.sge_score.notna().sum()),
        truncating_source_rows=len(truncating),
        truncating_source_rows_blocked=int((truncating.model_block_reason != "").sum()),
        truncating_source_OR_map_gt_1=int((truncating.odds_ratio_map > 1).sum()),
        historical_truncating_rows=len(nonsense),
        feature_promotion="none_pending_external_validation",
        heldout_summary=summary.to_dict("records"),
    )
    if args.recovered_tables:
        replay_paths = (
            sorted(args.recovered_tables.glob("*.json"))
            if args.recovered_tables.is_dir()
            else [args.recovered_tables]
        )
        recovered_rows = []
        for path in replay_paths:
            hashes[str(path.resolve())] = sha(path)
            if path.suffix == ".json":
                document = json.loads(path.read_text())
                if (
                    not isinstance(document, dict)
                    or document.get("schema") != "structured_table_replay_v1"
                ):
                    continue
                for table in document["tables"]:
                    for variant in table.get("variants", []):
                        recovered_rows.append(
                            {
                                **variant,
                                "recovered_view": path.stem,
                                "table_id": table["table_id"],
                                "source_file": document["source_file"],
                                "source_sha256": document["source_sha256"],
                            }
                        )
            else:
                recovered_rows.extend(pd.read_csv(path).to_dict("records"))
        recovered = pd.DataFrame(recovered_rows)
        # Do not guess denominator alignment or independent recruitment from
        # names such as BRIDGES/BCAC: source rows remain explicit queue entries.
        recovered["model_inclusion"] = (
            "pending_verified_sampling_denominators_and_overlap_adjudication"
        )
        recovered["subset_warning"] = recovered.get(
            "recovered_view", pd.Series("", index=recovered.index)
        ).map(
            lambda view: (
                "S7 includes familial training cases; S16 training/final denominators differ; PTV exclusions require alignment"
                if "dorling" in str(view)
                else "Sex/endpoint and unique recruitment must be source-adjudicated before modeling"
            )
        )
        recovered["absolute_risk"] = np.nan
        if args.dorling_source_text:
            training_replay = next(
                (p for p in replay_paths if p.name == "dorling_s16_training.json"), None
            )
            if training_replay is None:
                raise ValueError(
                    "Dorling source supplied without the recovered S16 training view"
                )
            preserved["recovered_dorling_training"] = (
                analyze_recovered_dorling_training(
                    training_replay, args.dorling_source_text, output
                )
            )
            mask = recovered.recovered_view == "dorling_s16_training"
            recovered.loc[mask, "model_inclusion"] = (
                "separate_unadjusted_noncarrier_reference_association"
            )
        recovered.to_csv(output / "recovered_source_model_queue.csv", index=False)
        preserved["recovered_source_rows_total"] = len(recovered)
        preserved["recovered_source_rows_queued"] = int(
            (
                recovered.model_inclusion
                != "separate_unadjusted_noncarrier_reference_association"
            ).sum()
        )
    preserved["input_sha256"] = hashes
    (output / "summary.json").write_text(
        json.dumps(preserved, indent=2, allow_nan=False) + "\n"
    )
    for path, expected in hashes.items():
        if sha(Path(path)) != expected:
            raise RuntimeError(f"Input changed during analysis: {path}")
    command = " ".join(
        [
            ".venv/bin/python scripts/repair_brca2_model.py",
            *[
                f"{flag} {path}"
                for flag, path in [
                    ("--adjudication", args.adjudication),
                    ("--source-workbook", args.source_workbook),
                    ("--source-text", args.source_text),
                ]
            ],
            *(
                [f"--recovered-tables {args.recovered_tables}"]
                if args.recovered_tables
                else []
            ),
            *(
                [f"--dorling-source-text {args.dorling_source_text}"]
                if args.dorling_source_text
                else []
            ),
        ]
    )
    (output / "README.md").write_text(
        "# BRCA2 repaired model analysis\n\n"
        "The recommended entrypoint consumes the new adjudication ledger. It exports separate per-study association estimates, "
        "explicit exclusions, fold-held-out feature validation and source-derived truncating controls. Absolute risk remains "
        "unidentified without a compatible noncarrier baseline and age-specific calibration. No value here is a lifetime-risk estimate.\n\n"
        f"Reproduce from the repository root:\n```sh\n{command}\n```\n\n"
        "## Verified design and evidence routing\n\n"
        f"Momozawa female SD1 header and main-text Table 2 independently agree on {cases:,} analyzed cases and {controls:,} analyzed controls. "
        "The larger enrollment counts in Table 1 are not used. Each 2x2 carrier table uses the exact conditional noncentral "
        "hypergeometric likelihood with a Normal(0,2) log-OR prior. The raw fraction of carriers sampled as cases is not penetrance. "
        "Per-variant genotyped denominators are unavailable: BBJ estimates condition on nominal post-QC cohort sizes, with "
        "620-missing-call sensitivity in each arm. Both primary and positive-control carrier counts must be identifiable "
        "under those missing-call bounds plus five-decimal frequency rounding. Ambiguous PTV counts stay null with min/max bounds. "
        "Every other study is separate; missing denominators, case-only sampling, endpoint ambiguity, low-quality calls, "
        "duplicate strata and unresolved alleles remain blocked with their reasons. See observation_model_routing.csv.gz.\n\n"
        "## Features and validation\n\n"
        "The independent primary study is held out by whole amino-acid residue in five deterministic folds. "
        "Imputation, centering, scaling and coefficient fitting use training rows only. DBD is residues 2481–3186, "
        "from Dorling 2022 supplemental domain definitions (historical verify_5/docx_dump.txt:115). "
        "The seven SGE bins and native model-based functional score come from Huang 2025 Table S3, joined by cDNA allele with a "
        "protein identity check. Huang main text explains calibration to silent/nonsense variants; the S3 class prior0.2 "
        "uses AlphaMissense, so these categories are not independent of AlphaMissense. No S8 integrated clinical class or "
        "clinical association posterior is used. A raw-score arm checks reliance on category thresholds. Feature value is "
        "assessed by held-out conditional log likelihood, not by shifting known variants toward a target risk.\n\n"
        + summary.to_markdown(index=False)
        + "\n\n"
        "No feature expansion is promoted as a calibrated clinical prior from this exploratory validation. "
        "These are within-study exploratory comparisons, not external validation. Positive-control rows remain individual "
        "alleles; carrier counts across different variants are not assumed to be unique participants. Distal truncations "
        "and source VUS remain visible with source classifications. R2336H/c.7007G>A and I2675V/c.8023A>G route to RNA/splice "
        "evidence, with protein-only identities held for review; [RNA evidence](https://pubmed.ncbi.nlm.nih.gov/18424508/) "
        "and [R2336H evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC2413254/).\n\n"
        "## Unchanged population policy and remaining limits\n\n"
        "All historical G values remain unaffected and S remains 10. Historical reference files preserve their original fitted "
        "means and counts and are labeled descriptive, uncalibrated comparisons. The calibrated likelihood API retains exactly "
        "G*log(1-risk), but refuses absent or unverified baseline compatibility and unverified cohort ascertainment. "
        "No absolute-risk output is manufactured from an odds ratio. The recovered S16 training view has a separate "
        "unadjusted carrier-versus-noncarrier analysis when its primary source is supplied: each variant's 2x2 table uses "
        "its A/U carriers and the published Table 1 reference noncarriers (33,006 cases/36,517 controls). The comparison "
        "row totals are 33,006+A and 36,517+U; these are not whole screened-cohort totals. The eligible reference group is "
        "the paper's BRCA2 population-training noncarrier group after its exclusions, and this unadjusted calculation "
        "is distinct from the paper's country-adjusted model. Source workbook/text hashes and exact reconciliation of "
        "1,222 variants/2,176 case/2,417 control carrier observations to Table 1 are checked before use. "
        "S16 training is never added to S7, S16 final or any other study. Other recovered consortium records stay in the linked "
        "model queue until their specific sampling denominators, sex/endpoint and participant overlap are verified; no "
        "BCAC/BRIDGES/BBJ/MyBrCa overlap is assumed away. Cross-gene consumers need the same design gate before reporting risk. "
        "Frozen fits, clinical databases and historical figures are unchanged.\n"
    )
    print(
        json.dumps(
            {key: value for key, value in preserved.items() if key != "input_sha256"},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
