"""Build paired micro metrics, paper-cluster intervals, error decomposition and prices.

Run score_efforts.py to validate and seal all used inputs first. This script reads
only frozen local results and can be re-run without any reader or provider call.
"""

from collections import Counter, defaultdict, deque
from decimal import Decimal
import csv
from itertools import combinations
from statistics import median
import numpy as np

from score_efforts import (
    HERE,
    ROOT,
    EFFORTS,
    PRICE_FIELDS,
    csv_write,
    file_ref,
    locked_matcher,
    read,
    sha,
    table,
)

FIELDS = ("carriers", "affected", "unaffected")
NBOOT = 10000
SEED = 20261201
THIRD_LARGE_CATALOGS = {"28404607", "32893267"}
PANEL_GROUPS = {
    "first50": {"first"},
    "second50": {"second"},
    "third50": {"third"},
    "previous100": {"first", "second"},
    "pooled150": {"first", "second", "third"},
    "third_registry_unopened26": {"third"},
    "third_excluding_two_catalogs48": {"third"},
}


def load_inputs():
    seal = read(HERE / "score_lock.json")
    for ref in [
        seal["scoring_recipe"],
        seal["rates"],
        seal["receipts"],
        seal["costs"],
        *seal["historical_attempt_ledgers"],
        *([seal["terminal_failures"]] if seal["terminal_failures"] else []),
    ]:
        assert file_ref(ROOT / ref["path"]) == ref
    scores = {}
    for entry in seal["scores"]:
        for field in ("score", "lock"):
            ref = entry[field]
            assert file_ref(ROOT / ref["path"]) == ref
        scores[(entry["kind"], entry["effort"])] = read(ROOT / entry["score"]["path"])
    assert set(scores) == {(k, e) for k in ("previous", "third") for e in EFFORTS}
    papers = []
    labels = {}
    for name in ("previous100", "third50"):
        manifest = HERE / (name + ".json")
        target = HERE / (name + "_targets.tsv")
        for e in EFFORTS:
            score = scores["previous" if name == "previous100" else "third", e]
            assert score["manifest_sha256"] == sha(manifest.read_bytes()) and score[
                "targets_sha256"
            ] == sha(target.read_bytes())
        papers.extend(read(manifest)["papers"])
        with target.open(newline="") as f:
            labels.update({r["pmid"]: r for r in csv.DictReader(f, delimiter="\t")})
    assert len(papers) == len(labels) == 150 and len({p["pmid"] for p in papers}) == 150
    return scores, papers, labels


def collect(prepared=None, attempts=None, receipt_rows=None, efforts=EFFORTS):
    scores, papers, labels = prepared or load_inputs()

    def key(r):
        return (r["pmid"], r["effort"])

    costs = defaultdict(list)
    for row in attempts if attempts is not None else table(HERE / "cost_attempts.csv"):
        costs[key(row)].append(row)
    receipts = {
        key(r): r
        for r in (
            receipt_rows
            if receipt_rows is not None
            else table(HERE / "reader_receipts.csv")
        )
    }
    assert len(receipts) == len(papers) * len(efforts)
    paper_out = []
    cell_out = []
    data = {e: [] for e in efforts}
    cost_out = []
    with locked_matcher() as s:
        gold_digests = {
            gene: sha(s.ev.gold_csv_path(s.ev.DEFAULT_GOLD, gene).read_bytes())
            for gene in s.ev.CARDIAC_GENES
        }
        if any(report["gold_sha256"] != gold_digests for report in scores.values()):
            raise ValueError("Historical variant annotations changed after scoring")
        for paper in papers:
            pmid = paper["pmid"]
            gene = paper["gene"]
            panel = paper["panel"]
            target = labels[pmid]
            gold = s.ev.load_gold(s.ev.DEFAULT_GOLD, gene, pmid)
            gold_n = len(gold)
            if gold_n == 0:
                raise ValueError("Missing human reference")
            for e in efforts:
                score = scores["third" if panel == "third" else "previous", e]
                results = {r["pmid"]: r for r in score["paper_scores"]}
                witnesses = {r["pmid"]: r for r in score["verified"]["rows"]}
                res = results.get(pmid, {})
                w = witnesses.get(pmid, {})
                completed = int(bool(res))
                tp = res.get("tp", 0)
                fp = res.get("fp", 0)
                fn = res.get("fn", gold_n)
                assert tp + fn == gold_n and completed == int(
                    receipts[pmid, e]["completed"]
                )
                keyfields = dict(panel=panel, gene=gene, pmid=pmid, effort=e)
                srow = dict(
                    complete=(completed, 1),
                    historical_recall=(tp, gold_n),
                    precision_vs_reference=(tp, tp + fp),
                    historical_f1=(2 * tp, 2 * tp + fp + fn),
                    mean_paper_recall=(tp / gold_n, 1),
                    witness_identity=(int(bool(w.get("matched"))), 1),
                )
                gold_by_name = defaultdict(deque)
                for g in gold:
                    gold_by_name[g["variant"]].append(g)
                matched_gold = [
                    gold_by_name[pair["gold"]].popleft()
                    for pair in res.get("matched_variants", [])
                ]
                historical_eligible = sum(g["carriers"] is not None for g in gold)
                historical_matched_eligible = sum(
                    g["carriers"] is not None for g in matched_gold
                )
                historical_num = (
                    res.get("count", {}).get("carriers", {}).get("predicted", 0)
                )
                wrong = [
                    x for x in res.get("count_errors", []) if x["field"] == "carriers"
                ]
                assert (
                    historical_num <= historical_matched_eligible <= historical_eligible
                )
                record_counts(
                    srow,
                    "historical_carriers",
                    historical_eligible,
                    historical_num,
                    historical_num - len(wrong),
                    sum(abs(x["error"]) for x in wrong),
                )
                srow["historical_carriers_coverage_matched"] = (
                    historical_num,
                    historical_matched_eligible,
                )
                by_field = {c["field"]: c for c in w.get("cells", [])}
                eligible = observed = exact = ae = 0
                for field in FIELDS:
                    has = int(target[field] != "")
                    c = by_field.get(field, {})
                    assert not c or (has and c["gold"] == int(target[field]))
                    val = c.get("value")
                    n = int(has and val is not None)
                    ok = int(bool(n and val == int(target[field])))
                    error = abs(val - int(target[field])) if n else 0
                    eligible += has
                    observed += n
                    exact += ok
                    ae += error
                    record_counts(srow, field, has, n, ok, error)
                    srow[field + "_coverage_matched"] = (
                        n,
                        has * int(bool(w.get("matched"))),
                    )
                    if has:
                        if not completed:
                            status = "paper_missing"
                        elif not w.get("matched"):
                            status = "witness_identity_missing"
                        elif c.get("conflicting_values"):
                            status = "conflicting_values"
                        elif val is None:
                            status = "numeric_value_missing"
                        else:
                            status = "exact" if ok else "numeric_disagreement"
                        cell_out.append(
                            {
                                **keyfields,
                                "variant": target["variant"],
                                "field": field,
                                "gold": int(target[field]),
                                "value": val,
                                "scorer_status": c.get("status", "paper_missing"),
                                "audit_status": status,
                                "absolute_error": error if n else None,
                            }
                        )
                record_counts(srow, "all_fields", eligible, observed, exact, ae)
                calls = costs[pmid, e]
                assert len(calls) == int(receipts[pmid, e]["attempts"])
                charge = {
                    **keyfields,
                    "attempts": len(calls),
                    "selected": sum(c["mode"] == "selected" for c in calls),
                    "extra_or_failed_attempts": sum(
                        c["mode"] != "selected" for c in calls
                    ),
                    "unmetered_attempts": sum(not c["metered_usd"] for c in calls),
                }
                for f in (
                    "input_total",
                    "input",
                    "cache_read",
                    "cache_write",
                    "output",
                    "reasoning",
                ):
                    charge[f] = sum(int(c[f]) for c in calls if c.get(f))
                for f in PRICE_FIELDS:
                    charge[f] = sum(
                        (Decimal(c[f]) for c in calls if c.get(f)), Decimal(0)
                    )
                    srow[f + "_per_paper"] = (float(charge[f]), 1)
                charge["selected_metered_usd"] = sum(
                    (
                        Decimal(c["metered_usd"])
                        for c in calls
                        if c["mode"] == "selected" and c["metered_usd"]
                    ),
                    Decimal(0),
                )
                charge["extra_metered_usd"] = (
                    charge["metered_usd"] - charge["selected_metered_usd"]
                )
                cost_out.append(charge)
                paper_out.append(
                    {
                        **keyfields,
                        "complete": completed,
                        "historical_gold": gold_n,
                        "tp": tp,
                        "fp": fp,
                        "fn": fn,
                        "witness_variant": target["variant"],
                        "witness_matched": int(bool(w.get("matched"))),
                        "verified_eligible": eligible,
                        "verified_numeric": observed,
                        "verified_exact": exact,
                        "verified_absolute_error": ae,
                        **{f: charge[f] for f in PRICE_FIELDS},
                    }
                )
                data[e].append(srow)
    for (kind, effort), report in scores.items():

        def in_group(r):
            return r["effort"] == effort and (r["panel"] == "third") == (
                kind == "third"
            )

        subset = [r for r in paper_out if in_group(r)]
        raw = report["whole_cardiac"]
        for field in ("tp", "fp", "fn"):
            missed = (
                sum(report["missing_reference_rows_by_gene"].values())
                if field == "fn"
                else 0
            )
            assert sum(r[field] for r in subset) == raw[field] + missed
        for field, rolled in report["verified"]["count"].items():
            field_cells = [r for r in cell_out if in_group(r) and r["field"] == field]
            numbers = [r for r in field_cells if r["value"] is not None]
            assert (
                len(field_cells)
                == rolled["eligible"] + report["missing_verified_cells_by_field"][field]
            )
            assert len(numbers) == rolled["supplied"]
            assert sum(r["absolute_error"] == 0 for r in numbers) == rolled["exact"]
            if numbers:
                assert np.isclose(
                    sum(r["absolute_error"] for r in numbers) / len(numbers),
                    rolled["mae"],
                )
    return papers, data, paper_out, cell_out, cost_out


def record_counts(row, prefix, eligible, observed, exact, error):
    row[prefix + "_coverage"] = (observed, eligible)
    row[prefix + "_exact_all"] = (exact, eligible)
    row[prefix + "_exact_supplied"] = (exact, observed)
    row[prefix + "_mae_supplied"] = (error, observed)


def ratio(num, den):
    return np.divide(
        num,
        den,
        out=np.full(
            np.broadcast_shapes(np.shape(num), np.shape(den)), np.nan, dtype=float
        ),
        where=den != 0,
    )


def interval(series):
    good = series[np.isfinite(series)]
    if not len(good):
        return None, None, 0
    lo, hi = np.percentile(good, [2.5, 97.5])
    return float(lo), float(hi), int(len(good))


def bounded(x):
    return float(x) if np.isfinite(x) else None


def summarize(papers, data, per_paper, cells, costs, efforts=EFFORTS):
    metrics = []
    delta = []
    cost_summaries = []
    failures = []
    drivers = []
    names = list(data[efforts[0]][0])
    A = np.array(
        [[[r[m] for m in names] for r in data[e]] for e in efforts], dtype=float
    )
    sums_by_key = {(r["pmid"], r["effort"]): r for r in per_paper}
    cell_status_by_key = {(r["pmid"], r["effort"], r["field"]): r for r in cells}
    with (HERE / "registry_overlap.tsv").open(newline="") as f:
        unopened = {
            r["pmid"]
            for r in csv.DictReader(f, delimiter="\t")
            if r["panel"] == "third" and r["tranche_previously_opened"] == "False"
        }
    if len(unopened) != 26:
        raise ValueError("Unexpected previously unopened third-panel subset")
    third = [r for r in per_paper if r["panel"] == "third" and r["effort"] == "max"]
    if (
        len(third) != 50
        or sum(r["historical_gold"] for r in third if r["pmid"] in THIRD_LARGE_CATALOGS)
        != 521
    ):
        raise ValueError("Third-panel catalog selection changed")
    for group, panels in PANEL_GROUPS.items():
        for gene in ["all", *sorted({p["gene"] for p in papers})]:
            idx = [
                i
                for i, p in enumerate(papers)
                if p["panel"] in panels
                and (gene == "all" or p["gene"] == gene)
                and (group != "third_registry_unopened26" or p["pmid"] in unopened)
                and (
                    group != "third_excluding_two_catalogs48"
                    or p["pmid"] not in THIRD_LARGE_CATALOGS
                )
            ]
            if not idx:
                continue
            sub = A[:, idx, :, :]
            # A row of W contains multiplicities from a paired bootstrap of whole
            # papers. Preserve each panel × gene stratum's original paper count.
            local = defaultdict(list)
            for j, i in enumerate(idx):
                local[papers[i]["panel"], papers[i]["gene"]].append(j)
            rng = np.random.default_rng(SEED)
            W = np.zeros((NBOOT, len(idx)), dtype=float)
            for _, ids in sorted(local.items()):
                W[:, ids] = rng.multinomial(
                    len(ids), np.repeat(1 / len(ids), len(ids)), size=NBOOT
                )
            obs = sub.sum(axis=1)
            estimates = ratio(obs[:, :, 0], obs[:, :, 1])
            bs = []
            for j, e in enumerate(efforts):
                weighted = (W @ sub[j].reshape(len(idx), -1)).reshape(
                    NBOOT, len(names), 2
                )
                bs.append(ratio(weighted[:, :, 0], weighted[:, :, 1]))
                for m, name in enumerate(names):
                    lo, hi, n = interval(bs[j][:, m])
                    metrics.append(
                        dict(
                            group=group,
                            gene=gene,
                            papers=len(idx),
                            effort=e,
                            metric=name,
                            numerator=float(obs[j, m, 0]),
                            denominator=float(obs[j, m, 1]),
                            estimate=bounded(estimates[j, m]),
                            lower95=lo,
                            upper95=hi,
                            valid_bootstrap=n,
                        )
                    )
            for ja, jb in combinations(range(len(efforts)), 2):
                for m, name in enumerate(names):
                    lo, hi, n = interval(bs[ja][:, m] - bs[jb][:, m])
                    dv = bounded(estimates[ja, m] - estimates[jb, m])
                    delta.append(
                        dict(
                            group=group,
                            gene=gene,
                            papers=len(idx),
                            arm=efforts[ja],
                            reference=efforts[jb],
                            metric=name,
                            delta=dv,
                            lower95=lo,
                            upper95=hi,
                            valid_bootstrap=n,
                            lower_bound_at_least_minus_2pp=(lo >= -0.02)
                            if (
                                lo is not None
                                and name
                                in (
                                    "historical_recall",
                                    "precision_vs_reference",
                                    "carriers_exact_all",
                                )
                                and efforts[jb] == "max"
                            )
                            else "",
                        )
                    )
            if gene != "all":
                continue
            selected_papers = {papers[i]["pmid"] for i in idx}
            for e in efforts:
                c = [
                    r
                    for r in costs
                    if r["pmid"] in selected_papers and r["effort"] == e
                ]
                row = dict(group=group, effort=e, papers=len(c))
                for field in (
                    "attempts",
                    "selected",
                    "extra_or_failed_attempts",
                    "unmetered_attempts",
                    "input_total",
                    "input",
                    "cache_read",
                    "cache_write",
                    "output",
                    "reasoning",
                    *PRICE_FIELDS,
                    "selected_metered_usd",
                    "extra_metered_usd",
                ):
                    row[field] = sum(r[field] for r in c)
                row["median_metered_usd_per_paper"] = median(
                    r["metered_usd"] for r in c
                )
                for field in PRICE_FIELDS:
                    row["mean_" + field + "_per_paper"] = row[field] / len(c)
                    row[field + "_per_1000_papers"] = row[field] * 1000 / len(c)
                cost_summaries.append(row)
                for field in ("all_fields", *FIELDS):
                    counts = Counter(
                        r["audit_status"]
                        for r in cells
                        if r["pmid"] in selected_papers
                        and r["effort"] == e
                        and (field == "all_fields" or r["field"] == field)
                    )
                    failures.append(
                        dict(
                            group=group,
                            effort=e,
                            field=field,
                            total=sum(counts.values()),
                            **{
                                k: counts[k]
                                for k in (
                                    "exact",
                                    "numeric_disagreement",
                                    "numeric_value_missing",
                                    "conflicting_values",
                                    "witness_identity_missing",
                                    "paper_missing",
                                )
                            },
                        )
                    )
            for e in [a for a in efforts if a != "max"]:
                rows = []
                for pm in sorted(selected_papers):
                    x, y = sums_by_key[pm, e], sums_by_key[pm, "max"]
                    rows.append(
                        dict(
                            group=group,
                            effort=e,
                            reference="max",
                            gene=x["gene"],
                            pmid=pm,
                            historical_tp_delta=x["tp"] - y["tp"],
                            historical_fp_delta=x["fp"] - y["fp"],
                            verified_exact_delta=x["verified_exact"]
                            - y["verified_exact"],
                            carrier_change=f"{cell_status_by_key[pm, 'max', 'carriers']['audit_status']} to {cell_status_by_key[pm, e, 'carriers']['audit_status']}"
                            if (pm, e, "carriers") in cell_status_by_key
                            else "ineligible",
                        )
                    )
                for key in (
                    "historical_tp_delta",
                    "historical_fp_delta",
                    "verified_exact_delta",
                ):
                    changed = [r for r in rows if r[key]]
                    for row in sorted(changed, key=lambda r: (-abs(r[key]), r["pmid"]))[
                        :8
                    ]:
                        drivers.append({"ranked_by": key, **row})
    return metrics, delta, cost_summaries, failures, drivers


def main():
    papers, data, per_paper, cells, costs = collect()
    m, d, c, f, v = summarize(papers, data, per_paper, cells, costs)
    for name, rows in [
        ("metrics", m),
        ("paired_deltas", d),
        ("cost_summary", c),
        ("failure_census", f),
        ("largest_paper_changes", v),
        ("per_paper", per_paper),
        ("verified_cells", cells),
        ("cost_per_paper", costs),
    ]:
        csv_write(HERE / (name + ".csv"), rows)
    print(
        f"{len(per_paper)} paper-effort records; {len(cells)} verified cells; {NBOOT} paired replicates per estimand."
    )


if __name__ == "__main__":
    main()
