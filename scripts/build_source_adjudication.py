#!/usr/bin/env python3
"""Build an auditable clinical-source ledger without treating missing review as exclusion.

This is a read-only migration of a frozen observation ledger. Decisions are data,
not a PMID whitelist: every scoped decision requires anchored primary-source
evidence, and inclusion, count verification, design, and pooling are separate.
No population observations are read or changed and no pooled counts are emitted.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from numbers import Real
from pathlib import Path
from typing import Any

import pandas as pd


STATES = {"included", "excluded", "unresolved", "quarantined"}
OLD_UNRESOLVED = "unresolved_source_sex_germline_or_breast_endpoint"


def validate_count_override(value: Any) -> None:
    """Unknown is None; bool, fractional, negative and nonfinite counts fail."""
    if value is None:
        return
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not math.isfinite(value)
        or value < 0
        or int(value) != value
    ):
        raise ValueError("Count overrides must be null or finite nonnegative integers")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_evidence(evidence: list[dict[str, Any]], root: Path) -> list[dict[str, Any]]:
    """Fail closed if a reviewed source or its anchors have changed/disappeared."""
    if not evidence:
        raise ValueError("A decision needs primary-source evidence")
    receipts = []
    for item in evidence:
        path = root / item["path"]
        actual = sha256(path)
        if actual != item["sha256"]:
            raise ValueError(f"Source hash mismatch: {path}")
        if "worksheet" in item:
            import openpyxl

            book = openpyxl.load_workbook(path, read_only=True, data_only=True)
            try:
                sheet = book[item["worksheet"]]
                if not item.get("cells"):
                    raise ValueError(f"No source cells: {path}")
                for address, expected in item["cells"].items():
                    if sheet[address].value != expected:
                        raise ValueError(f"Source cell mismatch: {path} {address}")
            finally:
                book.close()
            receipts.append(item)
            continue
        text = path.read_text(encoding="utf-8")
        anchors = item.get("anchors", [])
        if not anchors:
            raise ValueError(f"No source anchors: {path}")
        for anchor in anchors:
            if not anchor or anchor not in text:
                raise ValueError(f"Source anchor missing: {path}: {anchor!r}")
        receipts.append(
            {
                **item,
                "anchor_lines": [
                    text[: text.index(a)].count("\n") + 1 for a in anchors
                ],
            }
        )
    return receipts


def decision_mask(frame: pd.DataFrame, decision: dict[str, Any]) -> pd.Series:
    selector = decision["selector"]
    if not selector or "pmid" not in selector:
        raise ValueError("Every decision must name a PMID scope")
    unknown = set(selector) - {
        "pmid",
        "keys",
        "source_row_ids",
        "legacy_reason",
        "legacy_retained",
    }
    if unknown:
        raise ValueError(f"Unknown selector fields: {unknown}")
    mask = frame.pmid.eq(str(selector["pmid"]))
    if "keys" in selector:
        mask &= frame.key.isin(selector["keys"])
    if "source_row_ids" in selector:
        mask &= frame.source_row_id.isin(selector["source_row_ids"])
    if "legacy_reason" in selector:
        mask &= frame.eligibility_reason.eq(selector["legacy_reason"])
    if "legacy_retained" in selector:
        retained = (frame.female_affected + frame.female_unaffected).gt(0)
        mask &= retained.eq(selector["legacy_retained"])
    return mask


def adjudicate(
    observations: pd.DataFrame, review: dict[str, Any], root: Path
) -> tuple[pd.DataFrame, list]:
    out = observations.copy()
    out["pmid"] = out.pmid.astype(str)
    if out.source_row_id.duplicated().any():
        raise ValueError("Observation source_row_id must be unique")
    out["raw_affected"] = out.affected
    out["raw_unaffected"] = out.unaffected
    for field, value in {
        "adjudication_state": "unresolved",
        "adjudication_reason": "not_yet_source_adjudicated",
        "review_id": "",
        "sex": "unknown",
        "endpoint": "unknown",
        "germline_status": "unknown",
        "study_design": "unknown",
        "ascertainment": "unknown",
        "count_status": "unverified",
        "cohort_id": "",
        "overlap_status": "not_reviewed",
        "pooling_allowed": False,
        "pooling_block_reason": "source_adjudication_required",
        "female_breast_affected": float("nan"),
        "female_breast_unaffected": float("nan"),
        "source_partition_affected": float("nan"),
        "source_partition_unaffected": float("nan"),
        "mechanism_hint": "unknown",
        "evidence_ids": "",
        "sampled_cases": float("nan"),
        "sampled_controls": float("nan"),
        "denominator_source": "",
        "sampling_denominators_verified": False,
    }.items():
        out[field] = value
    receipts = []
    known_reviews: set[str] = set()
    for decision in review["decisions"]:
        rid = decision["review_id"]
        if rid in known_reviews:
            raise ValueError(f"Duplicate review ID: {rid}")
        known_reviews.add(rid)
        state = decision["state"]
        if state not in STATES:
            raise ValueError(f"Unknown decision state: {state}")
        evidence = verify_evidence(decision["evidence"], root)
        mask = decision_mask(out, decision)
        if not mask.any():
            raise ValueError(f"Decision matches no observations: {rid}")
        if out.loc[mask, "review_id"].ne("").any():
            raise ValueError(f"Conflicting decisions for observations: {rid}")
        values = {
            "adjudication_state": state,
            "adjudication_reason": decision["reason"],
            "review_id": rid,
            "evidence_ids": ";".join(e["path"] for e in evidence),
        }
        for field in [
            "sex",
            "endpoint",
            "germline_status",
            "study_design",
            "ascertainment",
            "count_status",
            "cohort_id",
            "overlap_status",
            "pooling_block_reason",
            "sampled_cases",
            "sampled_controls",
            "denominator_source",
            "mechanism_hint",
            "sampling_denominators_verified",
        ]:
            if field in decision:
                values[field] = decision[field]
        for field, value in values.items():
            out.loc[mask, field] = value
        partition = decision.get("source_partition", {})
        if partition:
            if mask.sum() != 1:
                raise ValueError(
                    f"Source partition must select exactly one observation: {rid}"
                )
            for field in ["affected", "unaffected"]:
                validate_count_override(partition.get(field))
                if partition.get(field) is not None:
                    out.loc[mask, "source_partition_" + field] = partition[field]
        mode = decision.get("counts", "none")
        if state == "included":
            required = {
                "sex": "female",
                "endpoint": "breast_cancer",
                "germline_status": "germline",
            }
            if any(decision.get(k) != v for k, v in required.items()):
                raise ValueError(
                    f"Inclusion lacks female breast germline evidence: {rid}"
                )
            if mode == "legacy_partition":
                out.loc[mask, "female_breast_affected"] = out.loc[
                    mask, "female_affected"
                ]
                out.loc[mask, "female_breast_unaffected"] = out.loc[
                    mask, "female_unaffected"
                ]
            elif mode == "raw":
                out.loc[mask, "female_breast_affected"] = out.loc[mask, "affected"]
                out.loc[mask, "female_breast_unaffected"] = out.loc[mask, "unaffected"]
            elif isinstance(mode, dict):
                if mask.sum() != 1:
                    raise ValueError(
                        f"Explicit count override must select exactly one observation: {rid}"
                    )
                for source, target in [
                    ("affected", "female_breast_affected"),
                    ("unaffected", "female_breast_unaffected"),
                ]:
                    validate_count_override(mode.get(source))
                    if mode.get(source) is not None:
                        out.loc[mask, target] = mode[source]
            elif mode != "none":
                raise ValueError(f"Unknown count mode: {mode}")
            # No sampled control arm does not establish zero unaffected carriers.
            if decision.get("study_design") in {
                "case_only",
                "case_report",
                "functional_carrier",
            }:
                out.loc[mask, "female_breast_unaffected"] = float("nan")
            if decision.get("study_design") == "control_only":
                out.loc[mask, "female_breast_affected"] = float("nan")
        for item in evidence:
            receipts.append({"review_id": rid, **item})

    overlap_edges = review.get("overlap_edges", [])
    for edge in overlap_edges:
        evidence = verify_evidence(edge["evidence"], root)
        for item in evidence:
            receipts.append({"review_id": edge["edge_id"], **item})
        # Unresolved overlap is a hard barrier to pooling all affected studies,
        # not just the one variant that happened to appear in the old whitelist.
        mask = out.pmid.isin([str(p) for p in edge["pmids"]])
        out.loc[mask, "overlap_status"] = edge["status"]
        out.loc[mask, "pooling_block_reason"] = edge["reason"]
    # Inclusion is a statement of endpoint eligibility. This intake emits no
    # pooled model input until separate participant and design gates are passed.
    out["pooling_allowed"] = False
    return out, receipts


def source_inventory(
    frame: pd.DataFrame, index: dict[str, str], root: Path
) -> pd.DataFrame:
    rows = []
    for pmid, group in frame.groupby("pmid", sort=True):
        path = Path(index[pmid]) if pmid in index else None
        if path is not None and not path.is_absolute():
            path = root / path
        available = path is not None and path.is_file()
        # FULL_CONTEXT can concatenate unrelated supplements; this field is an
        # inventory only, never a source-based classification or count parser.
        title = ""
        if available:
            title = next(
                (
                    line[3:]
                    for line in path.read_text(errors="replace").splitlines()
                    if line.startswith("## ")
                ),
                "",
            )
        states = sorted(set(group.adjudication_state))
        rows.append(
            {
                "pmid": pmid,
                "title": title,
                "source_path": str(path) if path else "",
                "source_available": available,
                "source_sha256": sha256(path) if available else "",
                "observation_rows": len(group),
                "variants": group.key.nunique(),
                "legacy_default_unresolved_rows": int(
                    group.eligibility_reason.eq(OLD_UNRESOLVED).sum()
                ),
                "states": ";".join(states),
                "reviewed_rows": int(group.review_id.ne("").sum()),
                "unresolved_rows": int(group.adjudication_state.eq("unresolved").sum()),
                "designs": ";".join(sorted(set(group.study_design))),
                "raw_affected": group.raw_affected.sum(),
                "raw_unaffected": group.raw_unaffected.sum(),
                "review_ids": ";".join(sorted(set(group.review_id) - {""})),
            }
        )
    return pd.DataFrame(rows)


def build(args: argparse.Namespace) -> dict[str, Any]:
    root = args.repo.resolve()
    observations = pd.read_csv(args.observations, dtype={"pmid": str})
    review = json.loads(args.decisions.read_text())
    index = json.loads(args.source_index.read_text())
    adjudicated, receipts = adjudicate(observations, review, root)
    inventory = source_inventory(adjudicated, index, root)
    pairs = pd.read_csv(args.priority_pairs, dtype={"pmid": str})
    priority = pairs.loc[pairs.el_reason.eq(OLD_UNRESOLVED)].copy()
    priority = priority.rename(columns={"pc": "key"})
    # Keep one row per source observation rather than silently summing duplicate
    # DNA representations of one substitution or family records across reports.
    priority = priority.merge(
        adjudicated,
        on=["pmid", "key"],
        how="left",
        suffixes=("_funnel", ""),
        validate="one_to_many",
    )
    priorities = priority.groupby("pmid").agg(priority_variants=("key", "nunique"))
    inventory = inventory.join(priorities, on="pmid")
    inventory["priority_variants"] = inventory.priority_variants.fillna(0).astype(int)
    inventory = inventory.sort_values(
        ["priority_variants", "raw_affected", "pmid"], ascending=[False, False, True]
    )
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    adjudicated.to_csv(out / "observation_adjudication.csv.gz", index=False)
    inventory.to_csv(out / "source_inventory.csv", index=False)
    priority.to_csv(out / "priority_plp_observations.csv", index=False)
    adjudicated.loc[adjudicated.adjudication_state.eq("included")].to_csv(
        out / "included_observations_unpooled.csv", index=False
    )
    adjudicated.loc[adjudicated.adjudication_state.eq("quarantined")].to_csv(
        out / "quarantine.csv", index=False
    )
    (out / "evidence_receipts.json").write_text(json.dumps(receipts, indent=2) + "\n")
    (out / "overlap_ledger.json").write_text(
        json.dumps(review.get("overlap_edges", []), indent=2) + "\n"
    )
    summary = {
        "schema_version": 1,
        "gene": review["gene"],
        "endpoint": review["endpoint"],
        "input_observations": len(observations),
        "inventory_pmids": len(inventory),
        "legacy_default_excluded_pmids": observations.loc[
            observations.eligibility_reason.eq(OLD_UNRESOLVED), "pmid"
        ].nunique(),
        "priority_pmids": priority.pmid.nunique(),
        "priority_pairs": pairs.loc[pairs.el_reason.eq(OLD_UNRESOLVED), ["pmid", "pc"]]
        .drop_duplicates()
        .shape[0],
        "reviewed_pmids": adjudicated.loc[
            adjudicated.review_id.ne(""), "pmid"
        ].nunique(),
        "priority_reviewed_pmids": priority.loc[
            priority.review_id.fillna("").ne(""), "pmid"
        ].nunique(),
        "state_rows": adjudicated.adjudication_state.value_counts().to_dict(),
        "unresolved_pmids": adjudicated.loc[
            adjudicated.adjudication_state.eq("unresolved"), "pmid"
        ].nunique(),
        "pooling_allowed_rows": int(adjudicated.pooling_allowed.sum()),
        "population_handling": "unchanged; no population input read",
        "release_status": "blocked_pending_unresolved_source_count_design_and_participant_overlap_reviews",
        "input_sha256": {
            str(p): sha256(p)
            for p in [
                args.observations,
                args.decisions,
                args.source_index,
                args.priority_pairs,
            ]
        },
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out / "README.md").write_text(
        "# Source adjudication repair\n\n"
        f"Inventoried {len(inventory)} PMIDs, including {summary['legacy_default_excluded_pmids']} previously excluded by default. "
        f"The priority queue contains {summary['priority_pmids']} PMIDs. "
        f"Source decisions touch {summary['reviewed_pmids']} PMIDs ({summary['priority_reviewed_pmids']} priority PMIDs). "
        "Untouched sources remain explicitly unresolved; the inventory is not a claim that all papers were read.\n\n"
        "Included means female breast germline endpoint eligibility, not validated counts, independent participants or calibrated risk. "
        "Raw counts and old decisions remain traceable. Case-only unaffected counts are missing, not zero. "
        "No rows are approved for pooling. Read count_status, study_design, overlap_status and pooling_block_reason before use. "
        "The overlap ledger records established reuse separately from possible overlap. gnomAD is unchanged.\n"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo", type=Path, default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--observations", type=Path, required=True)
    parser.add_argument("--decisions", type=Path, required=True)
    parser.add_argument("--source-index", type=Path, required=True)
    parser.add_argument("--priority-pairs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(build(args), indent=2))


if __name__ == "__main__":
    main()
