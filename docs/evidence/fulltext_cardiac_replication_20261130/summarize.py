"""Regenerate compact replication metrics from three locked scorer outputs."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FIELDS = ("carriers", "affected", "unaffected")


def write_csv(name, rows):
    with (HERE / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def ratio(num, den):
    return num / den if den else None


def intervals(counts, idx):
    sampled = counts[idx].sum(axis=1)
    valid = sampled[:, 1] > 0
    if not valid.any():
        return None, None
    values = sampled[valid, 0] / sampled[valid, 1]
    return tuple(np.quantile(values, [0.025, 0.975]))


def summarize(score_dir):
    papers = json.loads((HERE / "manifest.json").read_text())["papers"]
    gold = list(csv.DictReader((HERE / "provenance.tsv").open(), delimiter="\t"))
    targets = list(
        csv.DictReader((HERE / "count_evaluable.tsv").open(), delimiter="\t")
    )
    prior = list(
        csv.DictReader((HERE / "prior_registry_overlap.tsv").open(), delimiter="\t")
    )
    previously_opened = {
        r["pmid"] for r in prior if r["tranche_previously_opened"] == "True"
    }
    pmids = [p["pmid"] for p in papers]
    largest = {
        r["pmid"] for r in sorted(gold, key=lambda r: -int(r["historical_count"]))[:2]
    }
    by_gene = {}
    for index, paper in enumerate(papers):
        by_gene.setdefault(paper["gene"], []).append(index)
    rng = np.random.default_rng(20261130)
    idx = np.concatenate(
        [rng.choice(group, (10000, len(group))) for group in by_gene.values()], axis=1
    )
    metrics, papers_out, cells, locks = [], [], [], {}
    method_series = {}
    for method in ("gvf", "azure", "codex"):
        path = score_dir / method / "score.json"
        report = json.loads(path.read_text())
        if (
            report["manifest_sha256"]
            != hashlib.sha256((HERE / "manifest.json").read_bytes()).hexdigest()
        ):
            raise ValueError(f"{method}: incorrect cohort")
        if (
            report["targets_sha256"]
            != hashlib.sha256((HERE / "count_evaluable.tsv").read_bytes()).hexdigest()
        ):
            raise ValueError(f"{method}: incorrect count key")
        locks[method] = {
            "score_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "predictions": json.loads((path.parent / "lock.json").read_text()),
        }
        scores = {s["pmid"]: s for s in report["paper_scores"]}
        witnesses = {s["pmid"]: s for s in report["verified"]["rows"]}
        series = {}

        def record(label, i, value, denominator):
            series.setdefault(label, np.zeros((len(papers), 2)))[i] = [
                value,
                denominator,
            ]

        for i, pmid in enumerate(pmids):
            gene = papers[i]["gene"]
            truth = int(gold[i]["historical_count"])
            assert gold[i]["pmid"] == targets[i]["pmid"] == pmid
            result = scores.get(pmid, {})
            tp, fp, fn = (
                result.get("tp", 0),
                result.get("fp", 0),
                result.get("fn", truth),
            )
            assert tp + fn == truth
            record("historical_recall", i, tp, truth)
            record("precision_vs_reference", i, tp, tp + fp)
            record("mean_paper_recall", i, tp / truth, 1)
            if pmid not in previously_opened:
                record("recall_outside_previously_opened_tranches", i, tp, truth)
                record("precision_outside_previously_opened_tranches", i, tp, tp + fp)
            if pmid not in largest:
                record("recall_without_two_largest", i, tp, truth)
                record("precision_without_two_largest", i, tp, tp + fp)
            witness = witnesses.get(pmid, {})
            record("witness_identity", i, int(witness.get("matched", False)), 1)
            papers_out.append(
                dict(
                    method=method,
                    gene=gene,
                    pmid=pmid,
                    completed=bool(result),
                    tp=tp,
                    unmatched_predictions=fp,
                    fn=fn,
                    witness_identity=bool(witness.get("matched")),
                )
            )
            for field in FIELDS:
                if not targets[i][field]:
                    continue
                c = next(
                    (c for c in witness.get("cells", []) if c["field"] == field), {}
                )
                expected = int(targets[i][field])
                value = c.get("value")
                supplied = value is not None
                record(f"{field}_coverage", i, int(supplied), 1)
                record(f"{field}_exact_all", i, int(value == expected), 1)
                record(
                    f"{field}_mae_supplied",
                    i,
                    abs(expected - value) if supplied else 0,
                    int(supplied),
                )
                cells.append(
                    dict(
                        method=method,
                        gene=gene,
                        pmid=pmid,
                        field=field,
                        reference=expected,
                        value=value,
                        status=c.get("status", "paper_missing"),
                    )
                )
        method_series[method] = series
        for label, values in series.items():
            num, den = values.sum(axis=0)
            num = float(num) if label == "mean_paper_recall" else int(num)
            den = int(den)
            lo, hi = intervals(values, idx)
            metrics.append(
                dict(
                    method=method,
                    metric=label,
                    numerator=num,
                    denominator=den,
                    estimate=ratio(num, den),
                    lower_95=lo,
                    upper_95=hi,
                )
            )
    paired = []
    for method in ("azure", "codex"):
        for metric in (
            "historical_recall",
            "precision_vs_reference",
            "carriers_coverage",
            "carriers_exact_all",
        ):

            def bootstrap_estimate(series):
                a = series[metric][idx].sum(axis=1)
                return np.divide(
                    a[:, 0], a[:, 1], out=np.full(len(a), np.nan), where=a[:, 1] > 0
                )

            values = bootstrap_estimate(method_series[method]) - bootstrap_estimate(
                method_series["gvf"]
            )

            def point(name):
                sums = method_series[name][metric].sum(axis=0)
                return sums[0] / sums[1]

            lo, hi = np.nanquantile(values, [0.025, 0.975])
            paired.append(
                dict(
                    method=method,
                    comparator="gvf",
                    metric=metric,
                    difference=point(method) - point("gvf"),
                    lower_95=lo,
                    upper_95=hi,
                )
            )
    write_csv("paired_differences.csv", paired)
    write_csv("metrics.csv", metrics)
    write_csv("paper_metrics.csv", papers_out)
    write_csv("verified_counts.csv", cells)
    (HERE / "score_receipts.json").write_text(json.dumps(locks, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("score_dir", type=Path)
    summarize(parser.parse_args().score_dir)
