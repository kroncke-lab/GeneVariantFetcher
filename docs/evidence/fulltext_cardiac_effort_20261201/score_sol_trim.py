"""Pair existing valid full Sol max receipts with identical or freshly trimmed Sol max packets."""

import argparse
import csv
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

import numpy as np

from score_cli_third import bootstrap_weights, points, series
from score_efforts import (
    HERE,
    ROOT,
    RUN,
    attempts,
    checked_resume,
    csv_write,
    file_ref,
    locked_matcher,
    read,
    same_binding,
    sha,
    table,
)
from score_sol import MODEL, setup_tariff
from score_trim import FIELDS, PRICE, TOKEN, bounded, interval, ratio

LOCAL = ROOT / "tmp/effort_20261201_screen/sol_trim_scores"


def verified_sources(failures):
    setup_tariff()
    seal = read(HERE / "sol_score_lock.json")
    for ref in [
        seal["roster"],
        seal["targets"],
        seal["tariff"],
        seal["receipts"],
        seal["costs"],
        seal["shared_validation"],
        *([seal["terminal_failures"]] if seal["terminal_failures"] else []),
    ]:
        assert file_ref(ROOT / ref["path"]) == ref
    for ref in read(HERE / "trim_lock.json")["assets"]:
        assert file_ref(ROOT / ref["path"]) == ref
    full = read(ROOT / seal["roster"]["path"])["papers"]
    trim = read(HERE / "trim_manifest.json")["papers"]
    assert len(full) == len(trim) == 150
    original = {r["pmid"]: r for r in table(ROOT / seal["receipts"]["path"])}
    billed = defaultdict(list)
    for call in table(ROOT / seal["costs"]["path"]):
        billed[call["pmid"]].append(call)
    paths = []
    receipts = []
    charges = []
    for before, after in zip(full, trim):
        pid = before["pmid"]
        assert pid == after["pmid"]
        unchanged = before["prompt_sha256"] == after["prompt_sha256"]
        assert unchanged == (before["source_sha256"] == after["source_sha256"])
        assert sha((ROOT / after["source"]).read_bytes()) == after["source_sha256"]
        assert (
            original[pid]["prompt_sha256"] == before["prompt_sha256"]
            and original[pid]["source_sha256"] == before["source_sha256"]
        )
        folder = RUN / ("sol150" if unchanged else "sol_trim") / "max"
        path = folder / (pid + ".json")
        saved = read(path) if path.exists() else None
        if not saved or not saved.get("response_id"):
            saved = None
            if not failures.get(pid):
                raise ValueError(f"Sol max {pid} is pending")
        elif failures.get(pid):
            raise ValueError(f"Sol max {pid} completed despite a terminal declaration")
        if saved:
            assert (
                saved["gene"] == after["gene"]
                and str(saved["pmid"]) == pid
                and saved["provider"] == "azure_openai_responses"
            )
            same_binding(after, "max", saved["request_binding"], MODEL)
            checked_resume(
                path,
                folder / "receipts" / pid,
                saved["request_binding"],
                after["gene"],
                pid,
            )
            paths.append(path.relative_to(ROOT))
        if unchanged:
            assert (
                path.exists()
                and file_ref(path)["sha256"] == original[pid]["prediction_sha256"]
            )
            calls = billed[pid]
        else:
            calls = attempts(after, folder, "max", saved, MODEL)
        assert calls and sum(c["mode"] == "selected" for c in calls) == int(bool(saved))
        charges.extend(
            dict(
                c, method="trim", reused_identical=int(unchanged), panel=before["panel"]
            )
            for c in calls
        )
        charges.extend(
            dict(c, method="full", reused_identical=0, panel=before["panel"])
            for c in billed[pid]
        )
        receipts.append(
            dict(
                panel=before["panel"],
                gene=before["gene"],
                pmid=pid,
                completed=int(bool(saved)),
                reused_identical=int(unchanged),
                raw_source_sha256=before["source_sha256"],
                source_sha256=after["source_sha256"],
                prompt_sha256=after["prompt_sha256"],
                calls=len(calls),
                prediction_sha256=file_ref(path)["sha256"] if saved else "",
                prediction=str(path.relative_to(ROOT)) if saved else "",
                terminal_reason=failures.get(pid, ""),
            )
        )
    assert (
        len(paths) + len(failures) == 150
        and sum(r["reused_identical"] for r in receipts) == 72
    )
    csv_write(HERE / "sol_trim_receipts.csv", receipts)
    csv_write(HERE / "sol_trim_cost_attempts.csv", charges)
    return seal, full, paths, charges


def summarize(scores, papers, labels, charges):
    data = {}
    cells = {}
    costs = {}
    paper_rows = []
    cell_rows = []
    by_key = defaultdict(list)
    for c in charges:
        by_key[c["method"], c["pmid"]].append(c)
    with locked_matcher() as scorer:
        for method, score in scores.items():
            matrix, per_paper, observations = series(scorer, score, papers, labels)
            data[method] = matrix
            for i, r in enumerate(per_paper):
                pid = r["pmid"]
                calls = by_key[method, pid]
                price = {
                    k: sum(
                        (
                            Decimal(str(c[k]))
                            for c in calls
                            if c.get(k) not in (None, "")
                        ),
                        Decimal(0),
                    )
                    for k in (*PRICE, *TOKEN)
                }
                price.update(
                    attempts=len(calls),
                    unmetered_attempts=sum(
                        c.get("input_total") in ("", None) for c in calls
                    ),
                    incremental_usd=sum(
                        (
                            Decimal(str(c["metered_usd"]))
                            for c in calls
                            if c.get("metered_usd")
                            and method == "trim"
                            and not c["reused_identical"]
                        ),
                        Decimal(0),
                    ),
                )
                costs[method, pid] = price
                for k in PRICE:
                    matrix[i][k + "_per_paper"] = (float(price[k]), 1)
                paper_rows.append(
                    dict(method=method, panel=papers[i]["panel"], **r, **price)
                )
            for c in observations:
                cell_rows.append(dict(method=method, **c))
                cells[method, c["pmid"], c["field"]] = c
    metrics = []
    paired = []
    totals = []
    for group, chosen in [
        ("first50", {"first"}),
        ("second50", {"second"}),
        ("third50", {"third"}),
        ("previous100", {"first", "second"}),
        ("pooled150", {"first", "second", "third"}),
    ]:
        idx = [i for i, p in enumerate(papers) if p["panel"] in chosen]
        members = [papers[i] for i in idx]
        W = bootstrap_weights(
            [dict(p, gene=p["panel"] + "_" + p["gene"]) for p in members]
        )
        means = {}
        samples = {}
        for method in ("full", "trim"):
            out, samples[method] = points([data[method][i] for i in idx], W)
            means[method] = {r["metric"]: r["estimate"] for r in out}
            metrics.extend(dict(group=group, method=method, **r) for r in out)
            priced = [costs[method, p["pmid"]] for p in members]
            totals.append(
                dict(
                    group=group,
                    method=method,
                    papers=len(idx),
                    **{k: sum(c[k] for c in priced) for k in priced[0]},
                )
            )
        for name, v in means["full"].items():
            delta = (
                None
                if v is None or means["trim"][name] is None
                else means["trim"][name] - v
            )
            lo, hi, n = interval(samples["trim"][name] - samples["full"][name])
            paired.append(
                dict(
                    group=group,
                    metric=name,
                    delta_trim_minus_full=delta,
                    lower95=lo,
                    upper95=hi,
                    valid_bootstrap=n,
                    common_fields="",
                )
            )
        for role in ("all", *FIELDS):
            observations = []
            for p in members:
                err = both = 0
                for f in FIELDS if role == "all" else (role,):
                    old = cells.get(("full", p["pmid"], f), {})
                    new = cells.get(("trim", p["pmid"], f), {})
                    if (
                        old.get("observed") is not None
                        and new.get("observed") is not None
                    ):
                        assert old["reference"] == new["reference"]
                        both += 1
                        err += abs(new["reference"] - new["observed"]) - abs(
                            old["reference"] - old["observed"]
                        )
                observations.append((err, both))
            a = np.array(observations)
            s = a.sum(axis=0)
            b = W @ a
            lo, hi, n = interval(ratio(b[:, 0], b[:, 1]))
            paired.append(
                dict(
                    group=group,
                    metric=role + "_common_supplied_mae",
                    delta_trim_minus_full=bounded(ratio(*s)),
                    lower95=lo,
                    upper95=hi,
                    valid_bootstrap=n,
                    common_fields=int(s[1]),
                )
            )
    for suffix, rows in [
        ("metrics", metrics),
        ("paired", paired),
        ("cost_summary", totals),
        ("per_paper", paper_rows),
        ("verified_cells", cell_rows),
    ]:
        csv_write(HERE / ("sol_trim_" + suffix + ".csv"), rows)


def main(failures):
    seal, papers, paths, charges = verified_sources(failures)
    target = ROOT / seal["targets"]["path"]
    labels = {r["pmid"]: r for r in csv.DictReader(target.open(), delimiter="\t")}
    full_ref = next(r["score"] for r in seal["scores"] if r["kind"] == "pooled")
    assert file_ref(ROOT / full_ref["path"]) == full_ref
    with locked_matcher() as scorer:
        scorer.score_panel(
            HERE / "trim_manifest.json", paths, LOCAL, target, bool(failures)
        )
    full = read(ROOT / full_ref["path"])
    trim = read(LOCAL / "score.json")
    assert (
        set(failures) == set(trim["missing_pmids"])
        and full["matcher_file_sha256"] == trim["matcher_file_sha256"]
        and full["gold_sha256"] == trim["gold_sha256"]
        and full["targets_sha256"] == trim["targets_sha256"]
    )
    summarize({"full": full, "trim": trim}, papers, labels, charges)
    files = [
        HERE / "sol_score_lock.json",
        HERE / "trim_lock.json",
        Path(__file__).resolve(),
        HERE / "sol_trim_receipts.csv",
        HERE / "sol_trim_cost_attempts.csv",
        *[
            HERE / ("sol_trim_" + s + ".csv")
            for s in (
                "metrics",
                "paired",
                "cost_summary",
                "per_paper",
                "verified_cells",
            )
        ],
    ]
    with locked_matcher() as scorer:
        scorer.save_once(
            HERE / "sol_trim_lock.json",
            dict(
                scores={"full": full_ref, "trim": file_ref(LOCAL / "score.json")},
                prediction_lock=file_ref(LOCAL / "lock.json"),
                files=[file_ref(p) for p in files],
                terminal_failures=failures,
            ),
        )
    print("Sealed", len(paths), "accepted trimmed/reused Sol max responses out of 150.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--terminal",
        help="Optional JSON mapping of officially declared terminal PMIDs to reasons.",
    )
    args = parser.parse_args()
    main(read(Path(args.terminal)) if args.terminal else {})
