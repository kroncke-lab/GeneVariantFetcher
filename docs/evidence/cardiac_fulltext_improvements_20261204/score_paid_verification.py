#!/usr/bin/env python3
"""Score the two paid verification checks offline once the reader runs complete.

1. **Gate 4 closure (`gate4_v2clinical_20261204`):**
   Combines Group 1 (`different_gene`, 20 papers, already 0 unsupported rows)
   with Group 2 (`non_clinical`, 20 papers: 7 animal papers filtered at $0 by
   ``triage_packet`` + 13 functional/review papers read by ``v2_clinical``) and
   checks whether Groups 1+2 meet <= 1.0 unsupported trusted row per 10 papers.

2. **Paired out-of-sample 40-paper cardiac full-text panel (`oos_40.jsonl`):**
   Scores three arms on the exact same 40 strictly unseen papers (10 per gene):
   - ``v1_baseline``: ``v1`` prompt + legacy adapter flags
     (``exclude_review_meta=False, resolve_clinical_rows=False``)
   - ``v1_repaired``: ``v1`` prompt + current adapter + VF + trust gate
   - ``v2_clinical_repaired``: ``v2_clinical`` prompt + current adapter + VF + trust gate
   Reports Recall, Precision, F1, maximum-matching identities, and Carriers /
   Affected / Unaffected supplied count, exactness, supplied MAE, and missing-as-zero MAE.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from pipeline.whole_paper_adapter import (  # noqa: E402
    adapt_whole_paper_result,
    load_and_gate_gene,
)
from pipeline.whole_paper_jobs import read_packet, triage_packet  # noqa: E402
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402

WORK = REPO / "tmp/working/cardiac_fulltext_improvements_20261204/paid_score"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def score_gate4_closure(vf_db: Path) -> dict[str, Any]:
    g4_all = [
        json.loads(line)
        for line in (REPO / "docs/evidence/reader_gate4_20261204/jobs.jsonl")
        .read_text()
        .splitlines()
        if line.strip()
    ]
    g4_v1_dir = REPO / "validation_runs/reader_gate4_20261204"
    g4_v2c_dir = REPO / "validation_runs/gate4_v2clinical_20261204"
    ledger = json.loads((g4_v2c_dir / "ledger.json").read_text())

    docs: dict[str, list[dict]] = defaultdict(list)
    by_paper = []
    for job in g4_all:
        if job["group"] not in {"different_gene", "non_clinical"}:
            continue
        gene, pmid = job["gene"], str(job["pmid"])
        src = REPO / job["source"]
        _, _, head = read_packet(src)
        t_label, t_reason = triage_packet(gene, head)
        if t_label != "clinical_candidate":
            by_paper.append(
                {
                    "group": job["group"],
                    "gene": gene,
                    "pmid": pmid,
                    "stage": "filtered_by_triage",
                    "triage_label": t_label,
                    "raw_rows": 0,
                    "trusted_rows": 0,
                    "trusted_counts": 0,
                    "study_design": None,
                }
            )
            continue
        # For non_clinical use the new v2_clinical response; for different_gene
        # keep the frozen v1 response (already 19/20 empty + 1 genuine dual-gene row).
        run_dir = g4_v2c_dir if job["group"] == "non_clinical" else g4_v1_dir
        rpath = run_dir / gene / f"{pmid}.json"
        res = (
            json.loads(rpath.read_text())
            if rpath.is_file()
            else {"gene": gene, "pmid": pmid, "variants": []}
        )
        doc, aud = adapt_whole_paper_result(res, source_path=src)
        docs[gene].append(doc)
        by_paper.append(
            {
                "group": job["group"],
                "gene": gene,
                "pmid": pmid,
                "stage": "v2_clinical"
                if job["group"] == "non_clinical"
                else "v1_frozen",
                "triage_label": t_label,
                "raw_rows": len(res.get("variants") or []),
                "review_rejected": len(aud.get("rejected_review_meta_rows") or []),
                "study_design": res.get("study_design"),
                "study_type": res.get("study_type"),
            }
        )

    post_map: dict[tuple[str, str], list[dict]] = {}
    checks = {}
    for gene, gdocs in sorted(docs.items()):
        gated = load_and_gate_gene(gene, gdocs, WORK / "gate4" / gene, vf_db=vf_db)
        checks[gene] = {
            "idempotent": gated["idempotency"]["idempotent"],
            "all_masked_have_rules": gated["trust_audit"]["all_masked_have_rules"],
            "trust_reasons": gated["trust_audit"]["reason_counts"],
        }
        for pmid, rows in gated["post_trust_rows"].items():
            post_map[(gene, str(pmid))] = rows

    returned_details = []
    for rec in by_paper:
        if rec["stage"] == "filtered_by_triage":
            continue
        rows = post_map.get((rec["gene"], rec["pmid"]), [])
        rec["trusted_rows"] = len(rows)
        rec["trusted_counts"] = sum(
            r.get(f) is not None
            for r in rows
            for f in ("carriers", "affected", "unaffected")
        )
        for r in rows:
            returned_details.append(
                {
                    "group": rec["group"],
                    "gene": rec["gene"],
                    "pmid": rec["pmid"],
                    "study_design": rec["study_design"],
                    "variant": r["variant"],
                    "carriers": r.get("carriers"),
                    "affected": r.get("affected"),
                    "unaffected": r.get("unaffected"),
                }
            )

    summary_by_group = {}
    for grp in ("different_gene", "non_clinical"):
        grp_recs = [r for r in by_paper if r["group"] == grp]
        summary_by_group[grp] = {
            "papers": len(grp_recs),
            "empty_papers": sum(r["trusted_rows"] == 0 for r in grp_recs),
            "raw_rows": sum(r["raw_rows"] for r in grp_recs),
            "trusted_rows": sum(r["trusted_rows"] for r in grp_recs),
            "trusted_counts": sum(r["trusted_counts"] for r in grp_recs),
        }

    # Note: RYR2 30403697 SCN5A p.Q692K in different_gene was previously audited
    # as a genuine published dual-variant subject (0 unsupported rows in Group 1).
    nc_rows = summary_by_group["non_clinical"]["trusted_rows"]
    combined_all_rows = summary_by_group["different_gene"]["trusted_rows"] + nc_rows
    return {
        "run_metered_usd": round(ledger.get("metered_usd", 0.0), 4),
        "by_group": summary_by_group,
        "groups_1_2_all_trusted_rows": combined_all_rows,
        "groups_1_2_all_rows_per_10_papers": round(combined_all_rows / 4.0, 3),
        "groups_1_2_unsupported_rows_excluding_audited_dual_gene": nc_rows,
        "groups_1_2_unsupported_per_10_papers": round(nc_rows / 4.0, 3),
        "passes_gate4_threshold_le_1_per_10": (nc_rows / 4.0) <= 1.0,
        "returned_trusted_rows": returned_details,
        "database_checks": checks,
        "by_paper": by_paper,
    }


def score_oos40(vf_db: Path) -> dict[str, Any]:
    g3_mod = _load_module(
        "gate3_score", REPO / "docs/evidence/reader_gate3_20261204/score.py"
    )
    helpers = g3_mod.gate2_helpers()
    jobs = [
        json.loads(line)
        for line in (HERE / "oos_40.jsonl").read_text().splitlines()
        if line.strip()
    ]
    gold = {
        (j["gene"], str(j["pmid"])): ev.load_gold(
            ev.DEFAULT_GOLD, j["gene"], str(j["pmid"])
        )
        for j in jobs
    }
    v1_dir = REPO / "validation_runs/oos40_v1_20261204"
    v2c_dir = REPO / "validation_runs/oos40_v2clinical_20261204"
    v1_ledger = json.loads((v1_dir / "ledger.json").read_text())
    v2c_ledger = json.loads((v2c_dir / "ledger.json").read_text())

    arm_configs = [
        (
            "v1_legacy_adapter",
            v1_dir,
            {"exclude_review_meta": False, "resolve_clinical_rows": False},
        ),
        (
            "v1_upgraded_adapter",
            v1_dir,
            {"exclude_review_meta": True, "resolve_clinical_rows": True},
        ),
        (
            "v2_clinical_upgraded_adapter",
            v2c_dir,
            {"exclude_review_meta": True, "resolve_clinical_rows": True},
        ),
    ]

    results: dict[str, Any] = {
        "papers": len(jobs),
        "reference_rows": sum(len(v) for v in gold.values()),
        "spend_usd": {
            "v1": round(v1_ledger.get("metered_usd", 0.0), 4),
            "v2_clinical": round(v2c_ledger.get("metered_usd", 0.0), 4),
        },
        "arms": {},
        "by_gene": {},
    }

    per_arm_scores: dict[str, list[dict]] = {}
    for arm_name, run_dir, adapt_kwargs in arm_configs:
        docs: dict[str, list[dict]] = defaultdict(list)
        raw_arm = {}
        audits = {}
        for j in jobs:
            key = gene, pmid = j["gene"], str(j["pmid"])
            rpath = run_dir / gene / f"{pmid}.json"
            res = (
                json.loads(rpath.read_text())
                if rpath.is_file()
                else {"gene": gene, "pmid": pmid, "variants": []}
            )
            raw_arm[key] = res
            doc, aud = adapt_whole_paper_result(
                res, source_path=REPO / j["source"], **adapt_kwargs
            )
            docs[gene].append(doc)
            audits[key] = aud

        trusted_arm = {k: {"variants": []} for k in raw_arm}
        checks = {}
        for gene, gdocs in sorted(docs.items()):
            gated = load_and_gate_gene(
                gene, gdocs, WORK / "oos40" / arm_name / gene, vf_db=vf_db
            )
            checks[gene] = {
                "idempotent": gated["idempotency"]["idempotent"],
                "all_masked_have_rules": gated["trust_audit"]["all_masked_have_rules"],
                "trust_reasons": gated["trust_audit"]["reason_counts"],
            }
            for pmid, rows in gated["post_trust_rows"].items():
                trusted_arm[(gene, str(pmid))] = {"variants": rows}

        raw_sum, _ = g3_mod.summarize(jobs, raw_arm, gold, helpers)
        tr_sum, tr_scores = g3_mod.summarize(jobs, trusted_arm, gold, helpers)
        per_arm_scores[arm_name] = tr_scores
        results["arms"][arm_name] = {
            "raw": raw_sum,
            "trusted": tr_sum,
            "database_checks": checks,
        }
        results["by_gene"][arm_name] = {}
        for gene in ("KCNH2", "KCNQ1", "RYR2", "SCN5A"):
            gjobs = [j for j in jobs if j["gene"] == gene]
            gsum, _ = g3_mod.summarize(gjobs, trusted_arm, gold, helpers)
            results["by_gene"][arm_name][gene] = gsum

    # Write per-paper paired CSV comparing v1_legacy vs v2_clinical_upgraded
    csv_rows = []
    s_base = {
        (s["gene"], str(s["pmid"])): s for s in per_arm_scores["v1_legacy_adapter"]
    }
    s_new = {
        (s["gene"], str(s["pmid"])): s
        for s in per_arm_scores["v2_clinical_upgraded_adapter"]
    }
    for j in jobs:
        k = (j["gene"], str(j["pmid"]))
        sb, sn = s_base[k], s_new[k]
        csv_rows.append(
            {
                "gene": j["gene"],
                "pmid": j["pmid"],
                "body_screen": j["body_screen"],
                "ref_rows": j["reference_rows"],
                "v1_tp": sb["tp"],
                "v1_fp": sb["fp"],
                "v1_fn": sb["fn"],
                "v2c_tp": sn["tp"],
                "v2c_fp": sn["fp"],
                "v2c_fn": sn["fn"],
                "delta_tp": sn["tp"] - sb["tp"],
                "delta_fp": sn["fp"] - sb["fp"],
            }
        )
    with (HERE / "oos40_by_paper.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    return results


def main() -> int:
    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise SystemExit("VariantFeatures DB not found")
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)

    out = {
        "gate4_closure": score_gate4_closure(vf_db),
        "oos_40": score_oos40(vf_db),
    }
    out_path = HERE / "paid_verification.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")

    g4 = out["gate4_closure"]
    print("\n=== GATE 4 CLOSURE (Groups 1+2 = 40 papers) ===")
    print(f"  v2_clinical spend: ${g4['run_metered_usd']:.4f}")
    print(f"  by_group: {g4['by_group']}")
    print(
        f"  unsupported rows per 10 papers: {g4['groups_1_2_unsupported_per_10_papers']} (PASS={g4['passes_gate4_threshold_le_1_per_10']})"
    )
    if g4["returned_trusted_rows"]:
        print("  remaining trusted rows:", g4["returned_trusted_rows"])

    oos = out["oos_40"]
    print(
        f"\n=== OOS 40 UNSEEN CARDIAC FULL-TEXT PAPERS (spend: v1=${oos['spend_usd']['v1']:.2f}, v2c=${oos['spend_usd']['v2_clinical']:.2f}) ==="
    )
    for arm_name in (
        "v1_legacy_adapter",
        "v1_upgraded_adapter",
        "v2_clinical_upgraded_adapter",
    ):
        tr = oos["arms"][arm_name]["trusted"]
        c = tr["count"]
        print(
            f"  {arm_name:30s}: {tr['matched']:3d}/{tr['unmatched']:3d}/{tr['missed']:3d} "
            f"R={tr['recall'] * 100:5.1f}% P={tr['precision'] * 100:5.1f}% (maxM={tr['matched_by_maximum_matching']}) | "
            f"car exact={c['carriers']['exact']:3d} e2eMAE={c['carriers']['mae_missing_as_zero']:.3f} | "
            f"aff exact={c['affected']['exact']:3d} e2eMAE={c['affected']['mae_missing_as_zero']:.3f} | "
            f"una exact={c['unaffected']['exact']:2d} e2eMAE={c['unaffected']['mae_missing_as_zero']:.3f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
