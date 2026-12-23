"""Offline paired evaluation of full vs shortened Astra medium on all 150 fixed papers."""

import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path

import numpy as np

from score_efforts import (
    HERE,
    OLD,
    ROOT,
    RUN,
    attempts,
    checked_resume,
    csv_write,
    file_ref,
    load_panel,
    locked_matcher,
    read,
    same_binding,
    sha,
)
from score_cli_third import bootstrap_weights, points, series
from summarize_efforts import FIELDS, bounded, interval, ratio
from trim_packets import BASE, POLICY

PRICE = ("metered_usd", "fresh_cache_usd", "no_cache_usd")
TOKEN = ("input_total", "input", "cache_read", "cache_write", "output", "reasoning")
LOCAL = ROOT / "tmp/effort_20261201_screen/trim_scores"


def merge_tables(raw_paths, out):
    rows = []
    for path in raw_paths:
        rows.extend(csv.DictReader(path.open(), delimiter="\t"))
    with out.open("w") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    return {r["pmid"]: r for r in rows}


def read_calls(paper, folder, terminal):
    pmid = paper["pmid"]
    path = folder / (pmid + ".json")
    saved = read(path) if path.is_file() else None
    if saved and not saved.get("response_id"):
        saved = None
    if saved and terminal:
        raise ValueError(
            f"Terminal declaration conflicts with an accepted response for {pmid}"
        )
    if saved is None and not terminal:
        raise ValueError(f"Pending medium source for {pmid} in {folder}")
    if saved:
        assert saved["gene"] == paper["gene"] and str(saved["pmid"]) == pmid
        assert saved["provider"] == "azure_openai_responses"
        same_binding(paper, "medium", saved["request_binding"])
        checked_resume(
            path,
            folder / "receipts" / pmid,
            saved["request_binding"],
            paper["gene"],
            pmid,
        )
    data = attempts(paper, folder, "medium", saved)
    assert data and sum(c["mode"] == "selected" for c in data) == int(bool(saved))
    return path.relative_to(ROOT) if saved else None, data


def inputs(terminal):
    assert sha((HERE / "TRIM_PROTOCOL.md").read_bytes()) == POLICY
    for file, expected in read(HERE / "cohort_lock.json").items():
        assert sha((ROOT / file).read_bytes()) == expected, file
    p1, t1, first = load_panel("previous")
    p2, t2, third = load_panel("third")
    raw = first + third
    trim = read(HERE / "trim_manifest.json")["papers"]
    assert [v["pmid"] for v in raw] == [v["pmid"] for v in trim] and len(trim) == 150
    audit = {r["pmid"]: r for r in csv.DictReader((HERE / "trim_audit.csv").open())}
    checks = list(csv.DictReader((HERE / "trim_witness_check.csv").open()))
    assert checks and all(r["equivalent"] == "1" for r in checks)
    labels = merge_tables((t1, t2), LOCAL / "targets.tsv")
    assert set(labels) == set(audit)
    (LOCAL / "raw.json").write_text(json.dumps({"papers": raw}, indent=2) + "\n")
    capture = {"full": [], "trim": [], "trim_fallback": []}
    fallback_manifest = []
    receipts = []
    charges = []
    prices = {}
    for before, after in zip(raw, trim):
        pid = before["pmid"]
        same = before["prompt_sha256"] == after["prompt_sha256"]
        assert same == (audit[pid]["unchanged_prompt"] == "1") and (
            not same or before["source_sha256"] == after["source_sha256"]
        )
        current = ROOT / after["source"]
        assert sha(current.read_bytes()) == after["source_sha256"]
        folder = (
            RUN / ("third" if before["panel"] == "third" else "previous") / "medium"
        )
        for name, paper, base in [
            ("full", before, folder),
            ("trim", after, folder if same else BASE / "medium"),
        ]:
            path, calls = read_calls(
                paper, base, terminal.get((name if not same else "full", pid))
            )
            if path:
                capture[name].append(path)
            receipts.append(
                dict(
                    panel=before["panel"],
                    gene=before["gene"],
                    pmid=pid,
                    method=name,
                    raw_source_sha256=before["source_sha256"],
                    source_sha256=paper["source_sha256"],
                    prompt_sha256=paper["prompt_sha256"],
                    reused_identical_medium=int(name == "trim" and same),
                    prediction_sha256=sha((ROOT / path).read_bytes()) if path else "",
                    prediction=str(path) if path else "",
                    attempts=len(calls),
                    completed=int(bool(path)),
                    terminal_reason=""
                    if path
                    else terminal.get((name if not same else "full", pid)),
                )
            )
            sums = {
                f: sum(
                    (Decimal(str(c[f])) for c in calls if c.get(f) not in ("", None)),
                    Decimal(0),
                )
                for f in PRICE + TOKEN
            }
            sums.update(
                attempts=len(calls),
                unmetered_attempts=sum(
                    c.get("input_total") in ("", None) for c in calls
                ),
                incremental_usd=sums["metered_usd"]
                if name == "trim" and not same
                else Decimal(0),
            )
            prices[name, pid] = sums
            charges.extend(
                dict(
                    method=name,
                    panel=before["panel"],
                    reused=int(name == "trim" and same),
                    **c,
                )
                for c in calls
            )
        full_receipt, trim_receipt = receipts[-2:]
        failed_changed = (
            not same
            and not trim_receipt["completed"]
            and any(
                call["status"] == "completed_invalid_schema" and call.get("reason") for call in calls
            )
        )
        chosen = full_receipt if failed_changed else trim_receipt
        fallback_manifest.append(before if failed_changed else after)
        if chosen["completed"]:
            capture["trim_fallback"].append(Path(chosen["prediction"]))
        fallback = dict(prices["trim", pid])
        fallback_add = Decimal(0)
        if failed_changed:
            fallback_add = prices["full", pid]["metered_usd"]
            for key in fallback:
                if key != "incremental_usd":
                    fallback[key] += prices["full", pid][key]
        receipts.append(
            dict(
                chosen,
                method="trim_fallback",
                attempts=fallback["attempts"],
                fallback_triggered=int(failed_changed),
            )
        )
        for c in list(charges):
            if c["pmid"] == pid and (
                c["method"] == "trim" or (failed_changed and c["method"] == "full")
            ):
                charges.append(dict(c, method="trim_fallback", route=c["method"]))
        prices["trim_fallback", pid] = fallback
        for name in ("full", "trim", "trim_fallback"):
            prices[name, pid]["fallback_added_standalone_usd"] = (
                fallback_add if name == "trim_fallback" else Decimal(0)
            )
    (LOCAL / "fallback_manifest.json").write_text(
        json.dumps({"papers": fallback_manifest}, indent=2) + "\n"
    )
    csv_write(HERE / "trim_receipts.csv", receipts)
    csv_write(HERE / "trim_cost_attempts.csv", charges)
    return raw, labels, capture, prices


def score(terminal):
    LOCAL.mkdir(parents=True, exist_ok=True)
    raw, labels, inputs_by, prices = inputs(terminal)
    all_matrix = {}
    per_paper = []
    all_cells = []
    scores = {}
    targets = LOCAL / "targets.tsv"
    with locked_matcher() as s:
        for name, manifest in [
            ("full", LOCAL / "raw.json"),
            ("trim", HERE / "trim_manifest.json"),
            ("trim_fallback", LOCAL / "fallback_manifest.json"),
        ]:
            dest = LOCAL / name
            s.score_panel(
                manifest, inputs_by[name], dest, targets, len(inputs_by[name]) < 150
            )
            report = read(dest / "score.json")
            scores[name] = file_ref(dest / "score.json")
            assert report["missing_pmids"] == sorted(
                {p["pmid"] for p in raw} - {p.stem for p in inputs_by[name]}
            )
            matrix, papers, cells = series(s, report, raw, labels)
            all_matrix[name] = matrix
            for i, r in enumerate(papers):
                amounts = prices[name, r["pmid"]]
                per_paper.append(
                    dict(method=name, panel=raw[i]["panel"], **r, **amounts)
                )
                for f in PRICE + ("incremental_usd",):
                    matrix[i][f + "_per_paper"] = (float(amounts[f]), 1)
            all_cells.extend(dict(method=name, **c) for c in cells)
    csv_write(HERE / "trim_per_paper.csv", per_paper)
    csv_write(HERE / "trim_verified_cells.csv", all_cells)
    metrics = []
    diffs = []
    cost_summary = []
    keyed = {(c["method"], c["pmid"], c["field"]): c for c in all_cells}
    for group, wanted in [
        ("first50", {"first"}),
        ("second50", {"second"}),
        ("third50", {"third"}),
        ("previous100", {"first", "second"}),
        ("pooled150", {"first", "second", "third"}),
    ]:
        indices = [i for i, p in enumerate(raw) if p["panel"] in wanted]
        sample = [raw[i] for i in indices]
        weights = bootstrap_weights(
            [dict(p, gene=p["panel"] + "_" + p["gene"]) for p in sample]
        )
        for method in ("full", "trim", "trim_fallback"):
            matrix = [all_matrix[method][i] for i in indices]
            rows, reps = points(matrix, weights)
            metric = {r["metric"]: r["estimate"] for r in rows}
            metrics.extend(dict(group=group, method=method, **r) for r in rows)
            costs = [prices[method, p["pmid"]] for p in sample]
            totals = {k: sum(c[k] for c in costs) for k in costs[0]}
            cost_summary.append(
                dict(group=group, method=method, papers=len(sample), **totals)
            )
            if method == "full":
                full, full_reps = metric, reps
            else:
                for key in metric:
                    delta = (
                        metric[key] - full[key]
                        if metric[key] is not None and full[key] is not None
                        else None
                    )
                    lo, hi, n = interval(reps[key] - full_reps[key])
                    diffs.append(
                        dict(
                            group=group,
                            metric=key,
                            method=method,
                            delta_trim_minus_full=delta,
                            lower95=lo,
                            upper95=hi,
                            valid_bootstrap=n,
                            common_fields="",
                        )
                    )
        for method in ("trim", "trim_fallback"):
            for role in ("all", *FIELDS):
                paired = []
                for p in sample:
                    err = both = 0
                    for f in FIELDS if role == "all" else (role,):
                        old = keyed.get(("full", p["pmid"], f), {})
                        new = keyed.get((method, p["pmid"], f), {})
                        if old.get("observed") is None or new.get("observed") is None:
                            continue
                        assert old["reference"] == new["reference"]
                        both += 1
                        err += abs(new["reference"] - new["observed"]) - abs(
                            old["reference"] - old["observed"]
                        )
                    paired.append((err, both))
                vals = np.array(paired)
                total = vals.sum(axis=0)
                b = weights @ vals
                lo, hi, n = interval(ratio(b[:, 0], b[:, 1]))
                diffs.append(
                    dict(
                        group=group,
                        method=method,
                        metric=role + "_common_supplied_mae",
                        delta_trim_minus_full=bounded(ratio(*total)),
                        lower95=lo,
                        upper95=hi,
                        valid_bootstrap=n,
                        common_fields=int(total[1]),
                    )
                )
    csv_write(HERE / "trim_metrics.csv", metrics)
    csv_write(HERE / "trim_paired.csv", diffs)
    csv_write(HERE / "trim_cost_summary.csv", cost_summary)
    artifacts = [
        "trim_terminal.json",
        "trim_manifest.json",
        "trim_changed.json",
        "TRIM_PROTOCOL.md",
        "TRIM_FALLBACK.md",
        "trim_packets.py",
        "test_trim_packets.py",
        "score_trim.py",
        "trim_audit.csv",
        "trim_witness_check.csv",
        "trim_line_map.jsonl",
        "trim_receipts.csv",
        "trim_cost_attempts.csv",
        "trim_metrics.csv",
        "trim_paired.csv",
        "trim_cost_summary.csv",
        "trim_per_paper.csv",
        "trim_verified_cells.csv",
    ]
    with locked_matcher() as s:
        s.save_once(
            HERE / "trim_lock.json",
            dict(
                scores=scores,
                source_line_map=file_ref(BASE / "line_map.json"),
                assets=[file_ref(HERE / f) for f in artifacts],
                rates=file_ref(OLD / "cost_rates.json"),
            ),
        )
    print("Scored full, trimmed and fallback on all 150 papers.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--terminal",
        type=Path,
        help="Explicitly signed off failed-paper list with method, pmid and reason.",
    )
    arg = parser.parse_args()
    failures = (
        {(r["method"], r["pmid"]): r["reason"] for r in read(arg.terminal)}
        if arg.terminal
        else {}
    )
    score(failures)
