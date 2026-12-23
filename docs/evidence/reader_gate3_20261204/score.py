"""Score the Gate 3 run against the curated reference.  No model call.

    .venv/bin/python docs/evidence/reader_gate3_20261204/score.py

Reads the saved reader results in ``validation_runs/reader_gate3_20261204``,
carries them through the adapter, the SQLite load and the trust gate, and
scores the raw response and the trusted export of every paper.  Writes
``scores.json``, ``by_paper.csv`` and ``count_disagreements.csv`` here.

A paper with no saved result scores as an empty answer: every reference row is
missed.  Full-text papers (structured and unstructured packets) form the
headline; access pages and abstract-only records are reported apart.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from pipeline.whole_paper_adapter import (  # noqa: E402
    adapt_whole_paper_result,
    load_and_gate_gene,
)
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402

RUN = REPO / "validation_runs/reader_gate3_20261204"
WORK = REPO / "tmp/working/reader_gate3_20261204_score"
FULL_TEXT = ("structured_body", "unstructured")


def gate2_helpers():
    spec = importlib.util.spec_from_file_location(
        "gate2_eval", REPO / "scripts/evaluate_whole_paper_gate2.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def summarize(jobs, arm, gold, helpers):
    """Pooled identity and count scores of one arm over ``jobs``."""
    keys = [(j["gene"], j["pmid"]) for j in jobs]
    scores = [ev.score_one(g, p, arm[g, p], gold[g, p]) for g, p in keys]
    pooled = ev.aggregate(scores)
    missing_as_zero = helpers._end_to_end_mae(scores, gold, arm)
    counts = {}
    for name in ev.COUNT_FIELDS:
        cell = pooled["count"][name]
        wrong = sum(e["field"] == name for s in scores for e in s["count_errors"])
        counts[name] = {
            "reference_rows_with_count": cell["gold_asserted"],
            "supplied_on_matched_rows": cell["predicted"],
            "exact": cell["predicted"] - wrong,
            "mae_on_supplied": cell["mae"],
            "mae_missing_as_zero": missing_as_zero[name],
        }
    return {
        "papers": len(jobs),
        "reference_rows": sum(len(gold[k]) for k in keys),
        "matched": pooled["tp"],
        "unmatched": pooled["fp"],
        "missed": pooled["fn"],
        "recall": pooled["recall"],
        "precision": pooled["precision"],
        "matched_by_maximum_matching": sum(
            helpers._max_matched(arm[g, p].get("variants") or [], gold[g, p], g)
            for g, p in keys
        ),
        "papers_with_every_reference_row_matched": sum(s["fn"] == 0 for s in scores),
        "papers_with_no_reference_row_matched": sum(s["tp"] == 0 for s in scores),
        "count": counts,
    }, scores


def load_arms(jobs, saved_path, work, vf_db):
    """Reference rows and the three scored arms of every job.

    ``saved_path(job)`` is the reader result of a job, or a path that does not
    exist when the job has none.  Returns ``(gold, arms, audits, checks)``.
    """
    gold, raw, docs, audits = {}, {}, defaultdict(list), {}
    for job in jobs:
        key = gene, pmid = job["gene"], job["pmid"]
        gold[key] = ev.load_gold(ev.DEFAULT_GOLD, gene, pmid)
        saved = saved_path(job)
        if not saved.is_file():
            raw[key] = {"variants": []}
            continue
        result = json.loads(saved.read_text())
        raw[key] = result
        doc, audit = adapt_whole_paper_result(result, source_path=REPO / job["source"])
        docs[gene].append(doc)
        audits[key] = audit

    before_trust = {key: {"variants": []} for key in raw}
    trusted = {key: {"variants": []} for key in raw}
    checks = {}
    work.mkdir(parents=True, exist_ok=True)
    for gene, gene_docs in sorted(docs.items()):
        gated = load_and_gate_gene(gene, gene_docs, work / gene, vf_db=vf_db)
        checks[gene] = {
            "second_load_inserts_nothing": gated["idempotency"]["idempotent"],
            "every_masked_count_names_its_rule": gated["trust_audit"][
                "all_masked_have_rules"
            ],
            "trust_reasons": gated["trust_audit"]["reason_counts"],
        }
        for pmid, rows in gated["pre_trust_rows"].items():
            before_trust[gene, pmid] = {"variants": rows}
        for pmid, rows in gated["post_trust_rows"].items():
            trusted[gene, pmid] = {"variants": rows}
    arms = {
        "raw_response": raw,
        "database_all_rows": before_trust,
        "trusted_export": trusted,
    }
    return gold, arms, audits, checks


def main() -> int:
    helpers = gate2_helpers()
    jobs = [
        json.loads(line)
        for line in (HERE / "jobs.jsonl").read_text().splitlines()
        if line.strip()
    ]
    ledger = json.loads((RUN / "ledger.json").read_text())
    status = {(j["gene"], j["pmid"]): j for j in ledger["jobs"]}
    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise SystemExit("The trusted export needs the local VariantFeatures database")

    gold, arms, audits, checks = load_arms(
        jobs, lambda job: RUN / job["gene"] / f"{job['pmid']}.json", WORK, vf_db
    )
    raw = arms["raw_response"]

    subsets = {
        "full_text": [j for j in jobs if j["group"] in FULL_TEXT],
        "full_text_not_in_earlier_scored_run": [
            j
            for j in jobs
            if j["group"] in FULL_TEXT and not j["in_earlier_scored_run"]
        ],
        "structured_body": [j for j in jobs if j["group"] == "structured_body"],
        "unstructured": [j for j in jobs if j["group"] == "unstructured"],
        "access_or_short_page": [
            j for j in jobs if j["group"] == "access_or_short_page"
        ],
        "abstract_only": [j for j in jobs if j["group"] == "abstract_only"],
    }
    for gene in sorted({j["gene"] for j in jobs}):
        subsets[f"full_text_{gene}"] = [
            j for j in subsets["full_text"] if j["gene"] == gene
        ]

    report = {"subsets": {}, "database_checks": checks}
    per_paper = {}
    for name, subset in subsets.items():
        report["subsets"][name] = {}
        for arm_name, arm in arms.items():
            summary, scores = summarize(subset, arm, gold, helpers)
            report["subsets"][name][arm_name] = summary
            for score in scores:
                per_paper.setdefault((score["gene"], str(score["pmid"])), {})[
                    arm_name
                ] = score

    # What a packet without an article body returns, and what the adapter keeps.
    report["counts_from_packets_without_article_text"] = {}
    for group in ("abstract_only", "access_or_short_page"):
        supplied = withheld = rows = 0
        for job in subsets[group]:
            key = job["gene"], job["pmid"]
            rows += len(raw[key].get("variants") or [])
            supplied += sum(
                row.get(name) is not None
                for row in raw[key].get("variants") or []
                for name in ("carriers", "affected", "unaffected")
            )
            withheld += len((audits.get(key) or {}).get("nulled_counts") or [])
        report["counts_from_packets_without_article_text"][group] = {
            "rows_returned": rows,
            "counts_returned": supplied,
            "counts_withheld_by_the_quote_check": withheld,
        }

    report["run"] = {
        "jobs": len(jobs),
        "status_counts": dict(Counter(j["status"] for j in ledger["jobs"])),
        "metered_usd": ledger["metered_usd"],
        "ceiling_usd": ledger["ceiling_usd"],
        "not_complete": [
            {"gene": g, "pmid": p, "status": s["status"]}
            for (g, p), s in sorted(status.items())
            if s["status"] != "complete"
        ],
    }
    (HERE / "scores.json").write_text(json.dumps(report, indent=2) + "\n")

    with (HERE / "by_paper.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            [
                "gene",
                "pmid",
                "group",
                "in_earlier_scored_run",
                "run_status",
                "metered_usd",
                "reference_rows",
                "raw_matched",
                "raw_unmatched",
                "raw_missed",
                "trusted_matched",
                "trusted_unmatched",
                "trusted_missed",
                "trusted_missed_labels",
            ]
        )
        for job in jobs:
            key = job["gene"], job["pmid"]
            raw_score = per_paper[key]["raw_response"]
            trusted_score = per_paper[key]["trusted_export"]
            writer.writerow(
                [
                    *key,
                    job["group"],
                    job["in_earlier_scored_run"],
                    status.get(key, {}).get("status", "absent"),
                    status.get(key, {}).get("metered_usd"),
                    len(gold[key]),
                    raw_score["tp"],
                    raw_score["fp"],
                    raw_score["fn"],
                    trusted_score["tp"],
                    trusted_score["fp"],
                    trusted_score["fn"],
                    "; ".join(str(v) for v in trusted_score["missed_gold"]),
                ]
            )

    # Every count the raw response and the reference disagree on, with the
    # reader's own quote, for a curator to settle.
    with (HERE / "count_disagreements.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            [
                "gene",
                "pmid",
                "group",
                "variant",
                "field",
                "reader_value",
                "reference_value",
                "reader_quote",
                "reader_locator",
            ]
        )
        for job in jobs:
            key = job["gene"], job["pmid"]
            rows = {str(r.get("variant")): r for r in raw[key].get("variants") or []}
            for error in per_paper[key]["raw_response"]["count_errors"]:
                cited = (
                    (rows.get(str(error["variant"])) or {}).get("count_evidence") or {}
                ).get(error["field"]) or {}
                writer.writerow(
                    [
                        *key,
                        job["group"],
                        error["variant"],
                        error["field"],
                        error["predicted"],
                        error["gold"],
                        cited.get("quote"),
                        cited.get("locator"),
                    ]
                )

    for name in (
        "full_text",
        "structured_body",
        "unstructured",
        "access_or_short_page",
        "abstract_only",
    ):
        for arm_name in ("raw_response", "trusted_export"):
            s = report["subsets"][name][arm_name]
            c = s["count"]
            print(
                f"{name:22s} {arm_name:15s} papers {s['papers']:3d} rows {s['reference_rows']:3d} "
                f"matched/unmatched/missed {s['matched']}/{s['unmatched']}/{s['missed']} "
                f"recall {s['recall']:.3f} precision {s['precision']:.3f} | "
                f"carriers {c['carriers']['supplied_on_matched_rows']}({c['carriers']['exact']}) "
                f"{c['carriers']['mae_missing_as_zero']} | "
                f"affected {c['affected']['supplied_on_matched_rows']}({c['affected']['exact']}) "
                f"{c['affected']['mae_missing_as_zero']}"
            )
    print(
        json.dumps(report["run"]["status_counts"]), "USD", report["run"]["metered_usd"]
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
