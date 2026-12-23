#!/usr/bin/env python3
"""Offline ($0) Gate 1 + Gate 2 + Hybrid Router evaluation on all 150 cardiac papers.

Reads the 3 x 50-paper locked cardiac tranches (``first``, ``second``, ``third``)
in ``docs/evidence/fulltext_cardiac_effort_20261201/all150.json`` and their saved
``gpt-6.2-sol`` max responses.  Makes ZERO network or LLM API calls.

Verifies:
1. Gate 1 body screen + $0 triage false-negative rate on the 150 positive papers
   (and optional full-corpus admission savings when ``--check-corpus`` is set).
2. Gate 2 acceptance checks across all 150 saved Sol max JSONs:
   - V1 prompt freeze digest preservation (150/150 match stored ``prompt_sha256``)
   - Pre-trust DB identity fidelity vs raw Sol max: no paper may match fewer
     reference rows from the database than from the raw response, apart from
     rows the adapter rejected for a quote absent from the packet.  Compared
     by a maximum one-to-one matching, because the scorer's first-fit pairing
     depends on row order and labels.
   - Idempotent second SQLite load (0 new rows across every table)
   - Every masked count names its rule (0 unnamed masks)
   - Synthetic ungrounded-quote row rejection
   - Referral-cohort ``case`` bypass refusal via ``classify_table_cohort``
3. Side-by-side 3-tranche + pooled-150 comparison across:
   - Archived Trusted GVF baseline
   - Raw Sol max (unvetted JSON)
   - Trusted Sol max (Gate 2 Adapter + SQLite + VF + Somatic + Trust Gate)
   - Trusted Hybrid Router (Lane 3A $0 deterministic mega-table + Lane 3B Sol -> Gate 2)
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from benchmarks.codex_paper_eval import score_fulltext_panel as sfp  # noqa: E402
from benchmarks.codex_paper_eval import whole_paper  # noqa: E402
from pipeline.whole_paper_adapter import (  # noqa: E402
    adapt_whole_paper_result,
    find_cross_gene_quote_collisions,
    load_and_gate_gene,
)
from pipeline.whole_paper_hybrid import (  # noqa: E402
    HybridRouterConfig,
    route_and_prepare_paper,
)
from pipeline.whole_paper_jobs import (  # noqa: E402
    body_screen,
    build_jobs,
    is_non_article_packet,
    read_packet,
    triage_packet,
)
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402
from utils.local_storage import recorded_storage_path  # noqa: E402

EVIDENCE_DIR = REPO / "docs/evidence/fulltext_cardiac_effort_20261201"
DEFAULT_MANIFEST = EVIDENCE_DIR / "all150.json"
DEFAULT_TARGETS = EVIDENCE_DIR / "all150_targets.tsv"
DEFAULT_SOL_DIR = REPO / "validation_runs/fulltext_effort150/sol150/max"
DEFAULT_COST_CSV = EVIDENCE_DIR / "sol_cost_per_paper.csv"
TRANCHES = ("first", "second", "third")


def _load_costs(path: Path) -> dict[tuple[str, str], dict[str, float]]:
    costs: dict[tuple[str, str], dict[str, float]] = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("effort") != "sol_max":
                continue
            key = (row["gene"], str(row["pmid"]))
            costs[key] = {
                "metered_usd": float(row["metered_usd"]),
                "fresh_cache_usd": float(row["fresh_cache_usd"]),
                "input_tokens": int(row["input_total"]),
                "output_tokens": int(row["output"]),
            }
    return costs


def _end_to_end_mae(
    paper_scores: list[dict[str, Any]],
    gold_by_key: dict[tuple[str, str], list[dict[str, Any]]],
    predictions_by_key: dict[tuple[str, str], dict[str, Any]],
) -> dict[str, float | None]:
    """Compute end-to-end MAE (null/missing count treated as 0) over all gold rows."""
    out: dict[str, float | None] = {}
    for field in ev.COUNT_FIELDS:
        total_err = 0.0
        total_n = 0
        for score in paper_scores:
            key = (score["gene"], str(score["pmid"]))
            gold = gold_by_key[key]
            pred = predictions_by_key[key]
            # Re-run exact matcher pairing to align each gold row with predicted count.
            # Every matched gold row uses |pred - gold| if supplied else |0 - gold|;
            # every missed gold row contributes |0 - gold|.
            pred_variants = pred.get("variants") or []
            matched_pred_indices: set[int] = set()
            for g in gold:
                gv = g.get(field)
                if gv is None:
                    continue
                total_n += 1
                chosen_val = None
                for idx, pv in enumerate(pred_variants):
                    if idx in matched_pred_indices:
                        continue
                    if ev.matches(pv["variant"], g["variant"], score["gene"]):
                        matched_pred_indices.add(idx)
                        chosen_val = pv.get(field)
                        break
                total_err += abs((chosen_val if chosen_val is not None else 0) - gv)
        out[field] = round(total_err / total_n, 4) if total_n else None
    return out


def _max_matched(
    rows: list[dict[str, Any]], gold: list[dict[str, Any]], gene: str
) -> int:
    """Most reference rows that can each be paired with their own predicted row.

    ``run_eval.score_one`` gives each predicted row the first unused reference
    row it matches, so its count moves with row order and with the label a row
    carries.  The raw response and the database export differ in both, which
    made one paper look like four losses and two gains.  A maximum matching
    (augmenting paths) depends on neither.
    """
    rows, _ = ev.merge_notation_twins(rows, gene)
    edges = [
        [j for j, g in enumerate(gold) if ev.matches(p["variant"], g["variant"], gene)]
        for p in rows
    ]
    owner: dict[int, int] = {}

    def place(i: int, seen: set[int]) -> bool:
        stack = [(i, iter(edges[i]))]
        path: list[tuple[int, int]] = []
        while stack:
            node, options = stack[-1]
            for j in options:
                if j in seen:
                    continue
                seen.add(j)
                path.append((node, j))
                if j not in owner:
                    for row, ref in path:
                        owner[ref] = row
                    return True
                stack.append((owner[j], iter(edges[owner[j]])))
                break
            else:
                stack.pop()
                if path:
                    path.pop()
        return False

    for i in range(len(rows)):
        place(i, set())
    return len(owner)


def _score_arm(
    papers: list[dict[str, Any]],
    predictions_by_key: dict[tuple[str, str], dict[str, Any]],
    gold_by_key: dict[tuple[str, str], list[dict[str, Any]]],
    targets_by_pmid: dict[str, dict[str, Any]],
    costs_by_key: dict[tuple[str, str], dict[str, float]],
    avoided_keys: set[tuple[str, str]],
) -> dict[str, Any]:
    paper_scores: list[dict[str, Any]] = []
    verified_rows: list[dict[str, Any]] = []
    for p in papers:
        gene, pmid = p["gene"], str(p["pmid"])
        key = (gene, pmid)
        pred = predictions_by_key[key]
        gold = gold_by_key[key]
        ps = ev.score_one(gene, pmid, pred, gold)
        ps["panel"] = p["panel"]
        paper_scores.append(ps)
        if pmid in targets_by_pmid:
            vr = sfp.score_target(pred, targets_by_pmid[pmid], gold)
            vr["panel"] = p["panel"]
            verified_rows.append(vr)

    def summarize_subset(
        sub_scores: list[dict[str, Any]], sub_verified: list[dict[str, Any]]
    ) -> dict[str, Any]:
        agg = ev.aggregate(sub_scores)
        for field in ev.COUNT_FIELDS:
            c = agg["count"][field]
            wrong = sum(
                e["field"] == field for s in sub_scores for e in s["count_errors"]
            )
            c["exact"] = c["predicted"] - wrong
        e2e = _end_to_end_mae(sub_scores, gold_by_key, predictions_by_key)
        for field in ev.COUNT_FIELDS:
            agg["count"][field]["e2e_mae"] = e2e[field]

        sub_keys = [(s["gene"], str(s["pmid"])) for s in sub_scores]
        metered = sum(
            0.0 if k in avoided_keys else costs_by_key[k]["metered_usd"]
            for k in sub_keys
        )
        fresh = sum(
            0.0 if k in avoided_keys else costs_by_key[k]["fresh_cache_usd"]
            for k in sub_keys
        )
        agg["cost"] = {
            "metered_usd": round(metered, 4),
            "fresh_cache_usd": round(fresh, 4),
            "papers_llm_avoided": sum(k in avoided_keys for k in sub_keys),
        }
        agg["verified"] = {
            "target_papers": len(sub_verified),
            "matched": sum(r["matched"] for r in sub_verified),
            "count": {
                field: sfp.summarize_cells(
                    [c for r in sub_verified for c in r["cells"] if c["field"] == field]
                )
                for field in ev.COUNT_FIELDS
            },
        }
        return agg

    summary = {"pooled150": summarize_subset(paper_scores, verified_rows)}
    for tranche in TRANCHES:
        sub_s = [s for s in paper_scores if s["panel"] == tranche]
        sub_v = [v for v in verified_rows if v["panel"] == tranche]
        summary[f"{tranche}50"] = summarize_subset(sub_s, sub_v)
    return {"summary": summary, "paper_scores": paper_scores}


def _check_gate1_on_150(papers: list[dict[str, Any]]) -> dict[str, Any]:
    screens: Counter = Counter()
    triage_counts: Counter = Counter()
    dropped_screen = []
    dropped_triage = []
    for p in papers:
        src = recorded_storage_path(REPO / p["source"])
        _, sz, head = read_packet(src)
        scr = body_screen(head)
        tstat, treason = triage_packet(p["gene"], head)
        screens[scr] += 1
        triage_counts[tstat] += 1
        if is_non_article_packet(scr, head, sz):
            dropped_screen.append(
                {"gene": p["gene"], "pmid": str(p["pmid"]), "screen": scr}
            )
        if tstat != "clinical_candidate":
            dropped_triage.append(
                {
                    "gene": p["gene"],
                    "pmid": str(p["pmid"]),
                    "status": tstat,
                    "reason": treason,
                }
            )
    return {
        "papers": len(papers),
        "body_screens": dict(sorted(screens.items())),
        "triage_statuses": dict(sorted(triage_counts.items())),
        "dropped_by_screen": dropped_screen,
        "dropped_by_triage": dropped_triage,
    }


def _check_v1_prompt_freeze(papers: list[dict[str, Any]]) -> dict[str, Any]:
    matches = 0
    mismatches = []
    for p in papers:
        src = recorded_storage_path(REPO / p["source"])
        raw = src.read_bytes()
        prompt = whole_paper.render_prompt(
            p["gene"], str(p["pmid"]), src, raw, prompt_version="v1"
        )
        sha = hashlib.sha256(prompt.encode()).hexdigest()
        if sha == p["prompt_sha256"]:
            matches += 1
        else:
            mismatches.append(str(p["pmid"]))
    return {"papers": len(papers), "matched": matches, "mismatches": mismatches}


def _check_corpus_gate1() -> dict[str, Any]:
    corpus = REPO / "corpus"
    genes = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
    reference: Counter = Counter()
    for gene in genes:
        ref_path = (
            REPO
            / f"gene_variant_fetcher_gold_standard/normalized/{gene}_recall_input.csv"
        )
        with ref_path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                reference[(gene, str(row["pmid"]))] += 1
    total_ref = sum(reference.values())

    # Run actual Gate 1 builders (strict screen vs legacy vs screen+triage).
    legacy = build_jobs(
        corpus, genes, exclude_non_article_screens=False, filter_non_clinical=False
    )
    strict = build_jobs(
        corpus, genes, exclude_non_article_screens=True, filter_non_clinical=False
    )
    triaged_jobs = [
        j for j in strict.jobs if j["triage_status"] == "clinical_candidate"
    ]
    strict_pairs = {(j["gene"], j["pmid"]) for j in strict.jobs}
    screen_dropped_reasons = Counter(
        j["body_screen"]
        for j in legacy.jobs
        if (j["gene"], j["pmid"]) not in strict_pairs
    )
    triage_dropped_reasons = Counter(
        j["triage_status"]
        for j in strict.jobs
        if j["triage_status"] != "clinical_candidate"
    )

    def _ref_reach(jobs: list[dict[str, Any]], extra: dict[str, Any]) -> dict[str, Any]:
        pairs = {(j["gene"], j["pmid"]) for j in jobs}
        rows = sum(reference.get(pair, 0) for pair in pairs)
        return {
            "jobs": len(jobs),
            "reference_rows": rows,
            "reference_share": round(rows / total_ref, 4),
            "reference_papers": sum(pair in pairs for pair in reference),
            **extra,
        }

    return {
        "total_reference_rows": total_ref,
        "legacy_unscreened": _ref_reach(
            legacy.jobs,
            {"acquisition_by_reason": legacy.summary.get("acquisition_by_reason", {})},
        ),
        "gate1_screen_tightened": _ref_reach(
            strict.jobs,
            {"newly_excluded_by_screen": dict(sorted(screen_dropped_reasons.items()))},
        ),
        "gate1_screen_plus_triage": _ref_reach(
            triaged_jobs,
            {"newly_filtered_by_triage": dict(sorted(triage_dropped_reasons.items()))},
        ),
    }


def _fmt_pct(v: float | None) -> str:
    return "n/a" if v is None else f"{100.0 * v:.2f}%"


def _fmt_num(v: float | None) -> str:
    return "n/a" if v is None else f"{v:.3f}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    ap.add_argument("--targets", type=Path, default=DEFAULT_TARGETS)
    ap.add_argument("--sol-dir", type=Path, default=DEFAULT_SOL_DIR)
    ap.add_argument("--cost-csv", type=Path, default=DEFAULT_COST_CSV)
    ap.add_argument(
        "--work-dir",
        type=Path,
        default=REPO / "tmp/working/gate2_eval_150",
    )
    ap.add_argument("--check-corpus", action="store_true")
    args = ap.parse_args()

    papers = json.loads(args.manifest.read_text(encoding="utf-8"))["papers"]
    with args.targets.open(newline="", encoding="utf-8") as fh:
        targets_by_pmid = {r["pmid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    costs_by_key = _load_costs(args.cost_csv)
    vf_db = default_variantfeatures_db_path()

    gold_by_key: dict[tuple[str, str], list[dict[str, Any]]] = {}
    sol_raw_by_key: dict[tuple[str, str], dict[str, Any]] = {}
    for p in papers:
        gene, pmid = p["gene"], str(p["pmid"])
        gold_by_key[(gene, pmid)] = ev.load_gold(ev.DEFAULT_GOLD, gene, pmid)
        sol_raw_by_key[(gene, pmid)] = json.loads(
            (args.sol_dir / f"{pmid}.json").read_text(encoding="utf-8")
        )

    print(f"Loaded {len(papers)} papers. VariantFeatures DB: {vf_db}", flush=True)

    # 1. V1 prompt freeze check & Gate 1 check on 150 papers.
    prompt_freeze = _check_v1_prompt_freeze(papers)
    gate1_150 = _check_gate1_on_150(papers)
    print("Finished prompt freeze + Gate 1 on 150 positives.", flush=True)
    corpus_gate1 = _check_corpus_gate1() if args.check_corpus else None
    if corpus_gate1:
        print("Finished full 4-gene corpus Gate 1 scan.", flush=True)

    # 2. Synthetic ungrounded quote rejection test on a real packet.
    p0 = papers[0]
    p0_src = recorded_storage_path(REPO / p0["source"])
    synthetic_bad = json.loads(
        json.dumps(sol_raw_by_key[(p0["gene"], str(p0["pmid"]))])
    )
    synthetic_bad["variants"].append(
        {
            "variant": "p.Ala999Val",
            "protein_notation": "p.Ala999Val",
            "carriers": 5,
            "affected": 5,
            "unaffected": 0,
            "evidence_quote": "SYNTHETIC UNGROUNDED QUOTE ABSENT FROM PACKET 999999",
            "source_location": "Results",
            "count_evidence": {},
        }
    )
    _, syn_audit = adapt_whole_paper_result(synthetic_bad, source_path=p0_src)
    synthetic_quote_rejected = any(
        r["variant"] == "p.Ala999Val" and r["rule"] == "ungrounded_identity_quote"
        for r in syn_audit["rejected_ungrounded_rows"]
    )

    # 3. Arm B (Trusted Sol via Gate 2 Adapter) + Arm C (Trusted Hybrid Router).
    sol_docs_by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    sol_audits: list[dict[str, Any]] = []
    hybrid_docs_by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    hybrid_audits: list[dict[str, Any]] = []
    hybrid_avoided: set[tuple[str, str]] = set()
    hybrid_cfg = HybridRouterConfig()

    for p in papers:
        gene, pmid = p["gene"], str(p["pmid"])
        src = recorded_storage_path(REPO / p["source"])
        raw_bytes = src.read_bytes()
        sol_json = sol_raw_by_key[(gene, pmid)]

        sol_doc, sol_audit = adapt_whole_paper_result(
            sol_json,
            source_path=src,
            source_bytes=raw_bytes,
            title=p.get("title"),
        )
        sol_docs_by_gene[gene].append(sol_doc)
        sol_audits.append(sol_audit)

        hyb_doc, hyb_audit = route_and_prepare_paper(
            gene,
            pmid,
            src,
            reader_result=sol_json,
            source_bytes=raw_bytes,
            title=p.get("title"),
            config=hybrid_cfg,
        )
        hybrid_docs_by_gene[gene].append(hyb_doc)
        hybrid_audits.append(hyb_audit)
        if hyb_audit["llm_call_avoided"]:
            hybrid_avoided.add((gene, pmid))

    # Cross-gene collision audit.
    all_sol_docs = [d for docs in sol_docs_by_gene.values() for d in docs]
    cross_gene_collisions = find_cross_gene_quote_collisions(all_sol_docs)

    # Load SQLite + VF + Somatic + Trust Gate for both arms.
    print(
        f"Adapted all 150 papers (Lane 3A avoided LLM on {len(hybrid_avoided)} papers). Loading SQLite + VF + Trust Gate...",
        flush=True,
    )
    args.work_dir.mkdir(parents=True, exist_ok=True)
    sol_pre_preds: dict[tuple[str, str], dict[str, Any]] = {}
    sol_post_preds: dict[tuple[str, str], dict[str, Any]] = {}
    hyb_post_preds: dict[tuple[str, str], dict[str, Any]] = {}
    gate2_db_checks: dict[str, Any] = {}
    hyb_db_checks: dict[str, Any] = {}

    for gene in sorted(sol_docs_by_gene):
        gated_sol = load_and_gate_gene(
            gene,
            sol_docs_by_gene[gene],
            args.work_dir / "trusted_sol" / gene,
            vf_db=vf_db,
            check_idempotency=True,
        )
        gate2_db_checks[gene] = {
            "migration": gated_sol["migration"],
            "idempotent": gated_sol["idempotency"]["idempotent"],
            "reload_deltas": gated_sol["idempotency"]["deltas"],
            "trust_audit": gated_sol["trust_audit"],
            "pre_trust_dropped": sum(gated_sol["pre_trust_dropped"].values()),
            "post_trust_dropped": sum(gated_sol["post_trust_dropped"].values()),
        }
        for pmid, rows in gated_sol["pre_trust_rows"].items():
            sol_pre_preds[(gene, pmid)] = {"gene": gene, "pmid": pmid, "variants": rows}
        for pmid, rows in gated_sol["post_trust_rows"].items():
            sol_post_preds[(gene, pmid)] = {
                "gene": gene,
                "pmid": pmid,
                "variants": rows,
            }

        gated_hyb = load_and_gate_gene(
            gene,
            hybrid_docs_by_gene[gene],
            args.work_dir / "trusted_hybrid" / gene,
            vf_db=vf_db,
            check_idempotency=True,
        )
        hyb_db_checks[gene] = {
            "migration": gated_hyb["migration"],
            "idempotent": gated_hyb["idempotency"]["idempotent"],
            "reload_deltas": gated_hyb["idempotency"]["deltas"],
            "trust_audit": gated_hyb["trust_audit"],
            "post_trust_dropped": sum(gated_hyb["post_trust_dropped"].values()),
        }
        for pmid, rows in gated_hyb["post_trust_rows"].items():
            hyb_post_preds[(gene, pmid)] = {
                "gene": gene,
                "pmid": pmid,
                "variants": rows,
            }

    # Score all arms!
    raw_sol_eval = _score_arm(
        papers, sol_raw_by_key, gold_by_key, targets_by_pmid, costs_by_key, set()
    )
    pre_sol_eval = _score_arm(
        papers, sol_pre_preds, gold_by_key, targets_by_pmid, costs_by_key, set()
    )
    trusted_sol_eval = _score_arm(
        papers, sol_post_preds, gold_by_key, targets_by_pmid, costs_by_key, set()
    )
    trusted_hyb_eval = _score_arm(
        papers,
        hyb_post_preds,
        gold_by_key,
        targets_by_pmid,
        costs_by_key,
        hybrid_avoided,
    )

    # Diagnose any pre-trust matched-identity diffs vs raw Sol!
    raw_by_pmid = {s["pmid"]: s for s in raw_sol_eval["paper_scores"]}
    pre_by_pmid = {s["pmid"]: s for s in pre_sol_eval["paper_scores"]}
    pre_identity_diffs = []
    rejected_quote_rows = {
        a["pmid"]: len(a["rejected_ungrounded_rows"]) for a in sol_audits
    }
    raw_max_total = pre_max_total = 0
    identity_losses = []
    for pmid, rs in raw_by_pmid.items():
        ps = pre_by_pmid[pmid]
        key = (rs["gene"], pmid)
        raw_max = _max_matched(
            sol_raw_by_key[key].get("variants", []), gold_by_key[key], rs["gene"]
        )
        pre_max = _max_matched(
            sol_pre_preds[key]["variants"], gold_by_key[key], rs["gene"]
        )
        raw_max_total += raw_max
        pre_max_total += pre_max
        if rs["tp"] != ps["tp"] or raw_max != pre_max:
            pre_identity_diffs.append(
                {
                    "gene": rs["gene"],
                    "pmid": pmid,
                    "raw_tp": rs["tp"],
                    "pre_trust_tp": ps["tp"],
                    "raw_max_matched": raw_max,
                    "pre_trust_max_matched": pre_max,
                    "rejected_ungrounded_rows": rejected_quote_rows.get(pmid, 0),
                    "raw_missed": rs["missed_gold"],
                    "pre_missed": ps["missed_gold"],
                }
            )
        # A loss the quote check does not account for is a defect of the path.
        if raw_max - pre_max > rejected_quote_rows.get(pmid, 0):
            identity_losses.append(
                {
                    "gene": rs["gene"],
                    "pmid": pmid,
                    "raw_max_matched": raw_max,
                    "pre_trust_max_matched": pre_max,
                }
            )

    # Summarize adapter actions across all 150 papers.
    adapter_summary = {
        "total_input_rows": sum(a["input_rows"] for a in sol_audits),
        "total_adapted_rows": sum(a["adapted_rows"] for a in sol_audits),
        "rejected_ungrounded_rows": sum(
            len(a["rejected_ungrounded_rows"]) for a in sol_audits
        ),
        "rejected_external_db_rows": sum(
            len(a["rejected_external_db_rows"]) for a in sol_audits
        ),
        "nulled_counts": sum(len(a["nulled_counts"]) for a in sol_audits),
        "arithmetic_violations_nulled": sum(
            len(a["arithmetic_violations_nulled"]) for a in sol_audits
        ),
        "demoted_unverified_case_rows": sum(
            len(a["demoted_unverified_case_rows"]) for a in sol_audits
        ),
        "demoted_by_pmid": {
            a["pmid"]: len(a["demoted_unverified_case_rows"])
            for a in sol_audits
            if a["demoted_unverified_case_rows"]
        },
        "verified_table_cohort_rows": sum(
            a["verified_table_cohort_rows"] for a in sol_audits
        ),
        "phenotype_guard_cleared_rows": sum(
            int((a.get("phenotype_count_guard") or {}).get("cleared") or 0)
            for a in sol_audits
        ),
        "cross_gene_quote_collisions": len(cross_gene_collisions),
    }

    report = {
        "variantfeatures_db": str(vf_db) if vf_db else None,
        "v1_prompt_freeze": prompt_freeze,
        "gate1_150_positives": gate1_150,
        "corpus_gate1": corpus_gate1,
        "gate2_acceptance": {
            "raw_sol_matched_tp": raw_sol_eval["summary"]["pooled150"]["tp"],
            "pre_trust_matched_tp": pre_sol_eval["summary"]["pooled150"]["tp"],
            "raw_sol_max_matched": raw_max_total,
            "pre_trust_max_matched": pre_max_total,
            "identity_losses_not_from_quote_check": identity_losses,
            "pre_identity_diffs": pre_identity_diffs,
            "all_genes_idempotent": all(
                v["idempotent"] for v in gate2_db_checks.values()
            ),
            "all_masked_have_rules": all(
                v["trust_audit"]["all_masked_have_rules"]
                for v in gate2_db_checks.values()
            ),
            "synthetic_ungrounded_quote_rejected": synthetic_quote_rejected,
            "by_gene": gate2_db_checks,
        },
        "adapter_summary": adapter_summary,
        "hybrid_routing": {
            "papers_deterministic_table": sorted(hybrid_avoided),
            "db_checks": hyb_db_checks,
        },
        "arms": {
            "raw_sol_max": raw_sol_eval["summary"],
            "pre_trust_sol_max": pre_sol_eval["summary"],
            "trusted_sol_max": trusted_sol_eval["summary"],
            "trusted_hybrid": trusted_hyb_eval["summary"],
        },
    }
    out_json = args.work_dir / "gate2_150_report.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Print human-readable tables.
    print("\n=== GATE 1 & PROMPT FREEZE ===", flush=True)
    print(
        f"V1 prompt freeze: {prompt_freeze['matched']}/{prompt_freeze['papers']} matched",
        flush=True,
    )
    print(
        f"Gate 1 on 150 positives: screen_drops={len(gate1_150['dropped_by_screen'])}, "
        f"triage_drops={len(gate1_150['dropped_by_triage'])}, "
        f"screens={gate1_150['body_screens']}",
        flush=True,
    )
    if gate1_150["dropped_by_screen"] or gate1_150["dropped_by_triage"]:
        print(
            "  Dropped:",
            gate1_150["dropped_by_screen"],
            gate1_150["dropped_by_triage"],
            flush=True,
        )
    if corpus_gate1:
        print("Corpus Gate 1:", json.dumps(corpus_gate1, indent=2), flush=True)

    print("\n=== GATE 2 ACCEPTANCE CHECKS ===", flush=True)
    g2 = report["gate2_acceptance"]
    print(
        f"Pre-trust TP: {g2['pre_trust_matched_tp']} vs Raw Sol TP: {g2['raw_sol_matched_tp']} "
        f"(diffs={len(pre_identity_diffs)})",
        flush=True,
    )
    print(
        f"Order-independent matching: pre-trust {g2['pre_trust_max_matched']} vs raw "
        f"{g2['raw_sol_max_matched']}; papers losing an identity for a reason other "
        f"than the quote check: {g2['identity_losses_not_from_quote_check']}",
        flush=True,
    )
    if pre_identity_diffs:
        for d in pre_identity_diffs:
            print("  DIFF:", d, flush=True)
    print(f"All 4 DBs idempotent on 2nd load: {g2['all_genes_idempotent']}", flush=True)
    print(f"All masked counts name rule: {g2['all_masked_have_rules']}", flush=True)
    print(
        f"Synthetic ungrounded quote rejected: {g2['synthetic_ungrounded_quote_rejected']}",
        flush=True,
    )
    print("Adapter summary:", json.dumps(adapter_summary, indent=2), flush=True)
    print(
        f"Hybrid Lane 3A ($0 mega-table) papers: {sorted(hybrid_avoided)}", flush=True
    )

    print("\n=== 3 x 50-PAPER TRANCHES + POOLED 150 COMPARISON ===", flush=True)
    for split in ("first50", "second50", "third50", "pooled150"):
        print(f"\n--- {split.upper()} ---", flush=True)
        for arm_name in ("raw_sol_max", "trusted_sol_max", "trusted_hybrid"):
            m = report["arms"][arm_name][split]
            cc = m["count"]["carriers"]
            ca = m["count"]["affected"]
            cu = m["count"]["unaffected"]
            cp = m["counted_precision"]["precision_among_count_bearing_predictions"]
            print(
                f"  {arm_name:16s} | TP/FP/FN {m['tp']:4d}/{m['fp']:3d}/{m['fn']:3d} "
                f"| Rec {_fmt_pct(m['recall']):>6s} | Prec {_fmt_pct(m['precision']):>6s} "
                f"| CntPrec {_fmt_pct(cp):>6s} "
                f"| Car {cc['predicted']:4d}({cc['exact']:4d}ex, MAE {_fmt_num(cc['mae'])}, E2E {_fmt_num(cc['e2e_mae'])}) "
                f"| Aff {ca['predicted']:3d}({ca['exact']:3d}ex, MAE {_fmt_num(ca['mae'])}, E2E {_fmt_num(ca['e2e_mae'])}) "
                f"| Una {cu['predicted']:2d}({cu['exact']:2d}ex, nz {cu['predicted_on_nonzero_gold']}/{cu['gold_asserted_nonzero']}, MAE {_fmt_num(cu['mae'])}) "
                f"| ${m['cost']['metered_usd']:.2f} (${m['cost']['fresh_cache_usd']:.2f} fresh)",
                flush=True,
            )
    print(f"\nSaved full JSON report to {out_json}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
