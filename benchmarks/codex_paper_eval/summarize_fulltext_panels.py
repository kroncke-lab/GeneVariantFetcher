"""Export reproducible per-paper results and matched-count comparisons from scored full-text panels.

Run after score_fulltext_panel.py. Read each <scores>/<method>/<panel>/{lock,score}.json.
A baseline or candidate can run on multiple batches; score receipts bind each batch.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import statistics
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from benchmarks.codex_paper_eval.score_fulltext_panel import read_inputs  # noqa: E402

FIELDS = ev.COUNT_FIELDS


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cell_rows(score: dict, pred: dict) -> list[dict]:
    gene, pmid = score["gene"], score["pmid"]
    gold = ev.load_gold(ev.DEFAULT_GOLD, gene, pmid)
    merged, _ = ev.merge_notation_twins(pred["variants"], gene)
    # Use the scored identity assignments. Historical source rows can duplicate
    # an identity, so retain row ordinal in the shared comparison key.
    by_label = defaultdict(list)
    for v in merged:
        by_label[v["variant"]].append(v)
    assigned = {}
    for m in score["matched_variants"]:
        idx = next(
            i
            for i, r in enumerate(gold)
            if i not in assigned and r["variant"] == m["gold"]
        )
        assigned[idx] = by_label[m["predicted"]].pop(0)
    out = []
    for i, r in enumerate(gold):
        for field in FIELDS:
            if r[field] is None:
                continue
            out.append(
                {
                    "pmid": pmid,
                    "gene": gene,
                    "gold_row": i + 1,
                    "variant": r["variant"],
                    "field": field,
                    "gold": r[field],
                    "identity_matched": i in assigned,
                    "value": assigned.get(i, {}).get(field),
                }
            )
    for field in FIELDS:
        observed = [c for c in out if c["field"] == field and c["value"] is not None]
        assert len(observed) == score["count"][field]["predicted"]
        if observed:
            mae = statistics.fmean(abs(c["value"] - c["gold"]) for c in observed)
            assert abs(mae - score["count"][field]["mae"]) < 1e-8
    return out


def quantiles(values):
    if not values:
        return None, None
    values.sort()
    return values[int(0.025 * (len(values) - 1))], values[
        int(0.975 * (len(values) - 1))
    ]


def paired(
    rows: list[dict], left: str, right: str, panel: str, scope: str, field: str
) -> dict:
    compatible = {}
    for row in rows:
        if (
            row["panel"] != panel
            or row["scope"] != scope
            or row["field"] != field
            or row["method"] not in {left, right}
        ):
            continue
        key = (row["pmid"], row["gold_row"])
        compatible.setdefault(key, {})[row["method"]] = row
    errors = defaultdict(list)
    left_present = right_present = 0
    for (pmid, _), r in compatible.items():
        # Any pairwise metric requires the same paper to complete in both arms.
        if left not in r or right not in r:
            continue
        a, b = r[left], r[right]
        assert a["gold"] == b["gold"]
        left_present += a["value"] is not None
        right_present += b["value"] is not None
        if a["value"] is not None and b["value"] is not None:
            errors[pmid].append(
                (abs(a["value"] - a["gold"]), abs(b["value"] - b["gold"]))
            )
    common = [pair for g in errors.values() for pair in g]
    n = len(common)
    left_mae = sum(a for a, b in common) / n if n else None
    right_mae = sum(b for a, b in common) / n if n else None
    # Seed and sampling unit stay fixed: uniformly resample the common PMIDs
    # with replacement, then reweight by the number of observed pairs per paper.
    rng = random.Random(20261130)
    summed = [(sum(b - a for a, b in xs), len(xs)) for xs in errors.values()]
    bootstrap = []
    if len(summed) >= 5:
        for _ in range(2000):
            sampled = rng.choices(summed, k=len(summed))
            bootstrap.append(
                sum(delta for delta, _ in sampled) / sum(count for _, count in sampled)
            )
    low, high = quantiles(bootstrap)
    return {
        "panel": panel,
        "scope": scope,
        "field": field,
        "baseline": left,
        "candidate": right,
        "baseline_supplied_on_common_papers": left_present,
        "candidate_supplied_on_common_papers": right_present,
        "common_cells": n,
        "papers_with_common_cells": len(errors),
        "baseline_common_mae": left_mae,
        "candidate_common_mae": right_mae,
        "delta_candidate_minus_baseline": right_mae - left_mae if n else None,
        "bootstrap_samples": len(bootstrap),
        "paired_95pct_lower": low,
        "paired_95pct_upper": high,
    }


def paired_identity(papers, left, right, panel):
    by_method = {}
    for method in (left, right):
        by_method[method] = {
            r["pmid"]: (r["tp"], r["fp"], r["fn"])
            for r in papers
            if r["method"] == method
            and r["panel"] == panel
            and r["field"] == "carriers"
        }
    common = sorted(set(by_method[left]) & set(by_method[right]))
    if not common:
        return []

    def extract(pmids, method, denominator):
        tp = sum(by_method[method][p][0] for p in pmids)
        total = tp + sum(by_method[method][p][denominator] for p in pmids)
        return tp / total if total else None

    output = []
    for metric, denominator in (("precision_vs_reference", 1), ("recall", 2)):
        a, b = (extract(common, m, denominator) for m in (left, right))
        bs = []
        rng = random.Random(20261130)
        if len(common) >= 5:
            for _ in range(2000):
                draw = rng.choices(common, k=len(common))
                x, y = (extract(draw, m, denominator) for m in (left, right))
                if x is not None and y is not None:
                    bs.append(y - x)
        low, high = quantiles(bs)
        output.append(
            {
                "panel": panel,
                "baseline": left,
                "candidate": right,
                "metric": metric,
                "common_papers": len(common),
                "baseline_value": a,
                "candidate_value": b,
                "delta_candidate_minus_baseline": b - a
                if a is not None and b is not None
                else None,
                "bootstrap_samples": len(bs),
                "paired_95pct_lower": low,
                "paired_95pct_upper": high,
            }
        )
    return output


def summarize(scores: Path, evidence: Path, comparisons: list[str]):
    summaries, papers, cells, receipts = [], [], [], {}
    verified_status = []
    broad_observations = []
    with (evidence / "source_audit.csv").open(newline="") as f:
        audit = {r["pmid"]: r for r in csv.DictReader(f)}
    with (evidence / "count_evaluable.tsv").open(newline="") as f:
        observed_alias = {
            (r["pmid"], r["variant"]): r["co_printed_alias"]
            for r in csv.DictReader(f, delimiter="\t")
            if r["co_printed_alias"]
        }
    release_version = None
    for path in sorted(scores.glob("*/*/score.json")):
        method = path.parent.parent.name
        panel = path.parent.name
        mf = evidence / (
            "manifest.v3.json" if panel == "broad" else "manifest.strict.json"
        )
        if panel not in {"strict", "broad"}:
            continue
        rep = json.loads(path.read_text())
        lock = json.loads((path.parent / "lock.json").read_text())
        if rep["missing_pmids"]:
            raise ValueError(f"Release tables require a complete paper roster: {path}")
        if rep["manifest_sha256"] != hashlib.sha256(mf.read_bytes()).hexdigest():
            raise ValueError(f"{path} references a different manifest")
        version = (rep["scorer_sha256"], rep["matcher_file_sha256"], rep["gold_sha256"])
        if release_version is not None and version != release_version:
            raise ValueError(
                f"{path} uses a different scorer, matcher or historical reference"
            )
        release_version = version
        if panel == "strict":
            target_hash = hashlib.sha256(
                (evidence / "count_evaluable.tsv").read_bytes()
            ).hexdigest()
            if rep["targets_sha256"] != target_hash:
                raise ValueError(f"{path} uses a different source-verified target key")
        inputs = [Path(k) for k in lock["prediction_file_sha256"]]
        expected = {x["pmid"]: x for x in json.loads(mf.read_text())["papers"]}
        pred, hashes, _ = read_inputs(inputs, expected)
        if hashes != lock["prediction_file_sha256"]:
            raise ValueError(f"Prediction changed after scoring of {method}")
        receipts[f"{method}/{panel}"] = {
            "score_path": path.resolve().relative_to(REPO).as_posix()
            if path.resolve().is_relative_to(REPO)
            else str(path.resolve()),
            "score_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "manifest_sha256": rep["manifest_sha256"],
            "targets_sha256": rep["targets_sha256"],
            "gold_sha256": rep["gold_sha256"],
            "scorer_sha256": rep["scorer_sha256"],
            "matcher_file_sha256": rep["matcher_file_sha256"],
            "prediction_file_sha256": lock["prediction_file_sha256"],
            "missing": rep["missing_pmids"],
        }
        for s in rep["paper_scores"]:
            counts = cell_rows(s, pred[s["pmid"]])
            if panel == "broad":
                witness = audit[s["pmid"]]
                target = witness["witness_variant"]
                alias = observed_alias.get((s["pmid"], target))
                matched = any(
                    ev.matches(row["variant"], target, s["gene"])
                    or (alias and ev.twin_identical(row["variant"], alias, s["gene"]))
                    for row in pred[s["pmid"]]["variants"]
                )
                broad_observations.append(
                    dict(
                        method=method,
                        gene=s["gene"],
                        pmid=s["pmid"],
                        variant=target,
                        source_line=witness["witness_line"],
                        matched=matched,
                    )
                )
            cells.extend(
                dict(method=method, panel=panel, scope="whole_reference", **c)
                for c in counts
            )
            for field in FIELDS:
                c = s["count"][field]
                papers.append(
                    dict(
                        method=method,
                        panel=panel,
                        gene=s["gene"],
                        pmid=s["pmid"],
                        tp=s["tp"],
                        fp=s["fp"],
                        fn=s["fn"],
                        field=field,
                        eligible=c["gold_asserted"],
                        supplied=c["predicted"],
                        mae=c["mae"],
                    )
                )
        a = rep["whole_cardiac"]
        if not a:
            continue
        for f in FIELDS:
            c = a["count"][f]
            summaries.append(
                {
                    "method": method,
                    "panel": panel,
                    "scope": "whole_reference",
                    "papers": a["papers"],
                    "TP": a["tp"],
                    "unmatched_predictions": a["fp"],
                    "FN": a["fn"],
                    "precision_vs_reference": a["precision"],
                    "recall": a["recall"],
                    "field": f,
                    "eligible": c["gold_asserted"],
                    "supplied": c["predicted"],
                    "exact": c["exact"],
                    "mae": c["mae"],
                }
            )
        br = rep["reviewed_brca2"]
        if br:
            c = br["carrier_counts"]
            summaries.append(
                {
                    "method": method,
                    "panel": panel,
                    "scope": "BRCA2_reviewed_positives",
                    "papers": 1,
                    "TP": br["matched"],
                    "unmatched_predictions": None,
                    "FN": br["reviewed_positives"] - br["matched"],
                    "precision_vs_reference": None,
                    "recall": br["matched"] / br["reviewed_positives"],
                    "field": "carriers",
                    "eligible": c["eligible"],
                    "supplied": c["supplied"],
                    "exact": c["exact"],
                    "mae": c["mae"],
                }
            )
        v = rep["verified"]
        if v:
            for r in v["rows"]:
                for c in r["cells"]:
                    verified_status.append(
                        {
                            "method": method,
                            "panel": panel,
                            "gene": r["gene"],
                            "pmid": r["pmid"],
                            "gold_variant": r["variant"],
                            "field": c["field"],
                            "status": c["status"],
                            "gold": c["gold"],
                            "value": c["value"],
                        }
                    )
                    cells.append(
                        dict(
                            method=method,
                            panel=panel,
                            scope="source_verified_targets",
                            pmid=r["pmid"],
                            gene=r["gene"],
                            gold_row=1,
                            variant=r["variant"],
                            field=c["field"],
                            gold=c["gold"],
                            identity_matched=r["matched"],
                            value=c["value"],
                        )
                    )
            for f, c in v["count"].items():
                summaries.append(
                    {
                        "method": method,
                        "panel": panel,
                        "scope": "source_verified_targets",
                        "papers": v["completed"],
                        "TP": v["matched"],
                        "unmatched_predictions": None,
                        "FN": v["completed"] - v["matched"],
                        "precision_vs_reference": None,
                        "recall": v["matched"] / v["completed"],
                        "field": f,
                        "eligible": c["eligible"],
                        "supplied": c["supplied"],
                        "exact": c["exact"],
                        "mae": c["mae"],
                    }
                )
    paired_results = []
    identity_results = []
    for pair in comparisons:
        a, b = pair.split(",")
        for panel in ("broad", "strict"):
            identity_results.extend(paired_identity(papers, a, b, panel))
        for panel, scope in (
            ("broad", "whole_reference"),
            ("strict", "whole_reference"),
            ("strict", "source_verified_targets"),
        ):
            if not {a, b}.issubset(
                {r["method"] for r in summaries if r["panel"] == panel}
            ):
                continue
            for field in FIELDS:
                paired_results.append(paired(cells, a, b, panel, scope, field))
    write_csv(evidence / "count_pairs.csv", cells)
    write_csv(evidence / "broad_observations.csv", broad_observations)
    write_csv(evidence / "metrics.csv", summaries)
    write_csv(evidence / "verified_field_status.csv", verified_status)
    reasons = {}
    for c in verified_status:
        key = (c["method"], c["field"])
        counts = reasons.setdefault(
            key,
            dict.fromkeys(
                ["supplied", "identity_missing", "field_null", "conflicting_values"], 0
            ),
        )
        counts[c["status"]] += 1
    write_csv(
        evidence / "verified_missingness.csv",
        [
            {
                "method": k[0],
                "field": k[1],
                "eligible_on_completed_papers": sum(v.values()),
                **v,
            }
            for k, v in reasons.items()
        ],
    )
    write_csv(evidence / "paper_metrics.csv", papers)
    write_csv(evidence / "paired_counts.csv", paired_results)
    write_csv(evidence / "paired_identity.csv", identity_results)
    (evidence / "score_receipts.json").write_text(json.dumps(receipts, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, required=True)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument(
        "--compare",
        action="append",
        default=[],
        help="Two method directory names, baseline,candidate",
    )
    args = parser.parse_args()
    summarize(args.scores, args.evidence, args.compare)
