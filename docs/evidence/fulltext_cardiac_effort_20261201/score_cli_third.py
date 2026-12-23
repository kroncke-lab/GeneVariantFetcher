"""Verify and summarize the third panel's existing single-turn CLI receipts. No provider calls."""

import csv
import json
import re
from collections import Counter
from decimal import Decimal
from pathlib import Path
import numpy as np

from score_efforts import (
    HERE,
    OLD,
    ROOT,
    RUN,
    csv_write,
    file_ref,
    load_panel,
    locked_matcher,
    read,
    sha,
)
from summarize_efforts import (
    NBOOT,
    SEED,
    FIELDS,
    bounded,
    interval,
    ratio,
    record_counts,
)
from benchmarks.codex_paper_eval.whole_paper import parse_response, render_prompt
from benchmarks.codex_paper_eval.whole_paper_codex import read_response
from meter_costs import metered

ARM = RUN / "codex_third"
MODEL = "gpt-6.2-astra"


def verify(papers, manifest):
    probe = read(ARM / "runtime_probe.json")
    assert probe["exit_code"] == 0 and probe["reply"].strip().lower() == "ready"
    for k, v in [
        ("model", MODEL),
        ("reasoning effort", "ultra"),
        ("sandbox", "read-only"),
        ("provider", "openai"),
    ]:
        assert re.search(rf"^{k}: {v}$", probe["header"], re.M)
    status = read(ARM / "run_status.json")
    assert status["manifest_sha256"] == sha(manifest.read_bytes()) and status[
        "requested"
    ] == len(papers)
    attempts = []
    paper_receipts = []
    closed = set()
    for p in papers:
        pmid = p["pmid"]
        src = ROOT / p["source"]
        raw = src.read_bytes()
        prompt = render_prompt(p["gene"], pmid, src, raw)
        expected = {
            k: p[k]
            for k in (
                "gene",
                "pmid",
                "source",
                "source_sha256",
                "source_bytes",
                "prompt_sha256",
            )
        }
        expected.update(model=MODEL, reasoning_effort="ultra")
        assert (
            sha(raw) == expected["source_sha256"]
            and sha(prompt.encode()) == expected["prompt_sha256"]
        )
        work = ARM / "runtime" / pmid
        output = ARM / (pmid + ".json")
        doc = read(output) if output.exists() else {}
        prov = doc.get("run_provenance", {})
        if doc:
            assert (
                doc["completion_status"] == "whole_packet_response"
                and prov["request"] == expected
            )
            assert (
                doc["source_sha256"] == p["source_sha256"]
                and prov["runtime_probe"]["cli_header"] == probe["header"]
            )
        tries = sorted(work.glob("attempt-*"))
        assert tries, pmid
        reason = ""
        selected = 0
        for a in tries:
            req = read(a / "request.json")
            assert req == expected
            trace = a / "events.jsonl"
            events = [json.loads(line) for line in trace.read_text().splitlines()]
            turns = [e["usage"] for e in events if e["type"] == "turn.completed"]
            assert len(turns) <= 1
            used = a.name == prov.get("attempt")
            if used:
                final, turn = read_response(trace)
                assert prov["response_sha256"] == sha(final.encode()) and prov[
                    "events_sha256"
                ] == sha(trace.read_bytes())
                assert (
                    all(prov[k] == v for k, v in turn.items())
                    and turn["usage"] == turns[0]
                )
                assert all(
                    doc[k] == v
                    for k, v in parse_response(final, p["gene"], pmid).items()
                )
                assert not (a / "failure.json").exists()
                selected += 1
            else:
                failed = read(a / "failure.json")
                assert failed["request"] == expected
                reason = failed["error"]
                stderr = (a / "stderr.log").read_text(errors="replace")
                m = re.search(
                    r'"input_error_code":"input_too_large","max_chars":(\d+),"actual_chars":(\d+)',
                    stderr,
                )
                if m:
                    assert len(prompt) == int(m[2]) and not turns
                    reason = f"input_too_large: {m[2]} characters exceeds limit {m[1]}"
            cost = metered(
                "codex_cli",
                pmid,
                "codex-astra-ultra",
                "accepted" if used else "failure",
                "selected" if used else "other_attempt",
                sha(trace.read_bytes()),
                str(a.relative_to(ROOT)),
                turns[0] if turns else {},
            )
            attempts.append(
                dict(
                    pmid=pmid,
                    attempt=a.name,
                    events_path=str(trace.relative_to(ROOT)),
                    request_sha256=sha((a / "request.json").read_bytes()),
                    stderr_sha256=sha((a / "stderr.log").read_bytes()),
                    failure_sha256=sha((a / "failure.json").read_bytes())
                    if not used
                    else "",
                    reason="" if used else reason,
                    **{k: v for k, v in cost.items() if k != "pmid"},
                )
            )
        assert selected == bool(doc) and bool(doc) == (pmid not in status["failures"])
        if selected:
            closed.add(pmid)
        paper_receipts.append(
            dict(
                gene=p["gene"],
                pmid=pmid,
                source_sha256=p["source_sha256"],
                prompt_sha256=p["prompt_sha256"],
                completed=selected,
                attempts=len(tries),
                selected_attempt=prov.get("attempt", ""),
                prediction_sha256=sha(output.read_bytes()) if doc else "",
                response_sha256=prov.get("response_sha256", ""),
                terminal_failure="" if doc else reason,
            )
        )
    assert len(closed) == status["completed"]
    return attempts, paper_receipts


def bootstrap_weights(papers):
    rng = np.random.default_rng(SEED)
    weights = np.zeros((NBOOT, len(papers)), dtype=int)
    for gene in sorted({p["gene"] for p in papers}):
        indices = [i for i, p in enumerate(papers) if p["gene"] == gene]
        weights[:, indices] = rng.multinomial(
            len(indices), np.full(len(indices), 1 / len(indices)), size=NBOOT
        )
    return weights


def series(scorer, score, papers, targets):
    hist = {r["pmid"]: r for r in score["paper_scores"]}
    verified = {r["pmid"]: r for r in score["verified"]["rows"]}
    matrix = []
    paper_rows = []
    cells = []
    for p in papers:
        pmid = p["pmid"]
        gene = p["gene"]
        key = {"gene": gene, "pmid": pmid}
        n = len(scorer.ev.load_gold(scorer.ev.DEFAULT_GOLD, gene, pmid))
        r = hist.get(pmid, {})
        w = verified.get(pmid, {})
        tp = r.get("tp", 0)
        fp = r.get("fp", 0)
        fn = r.get("fn", n)
        assert n == tp + fn
        row = dict(
            completed=(int(bool(r)), 1),
            historical_recall=(tp, n),
            precision_vs_reference=(tp, tp + fp),
            historical_f1=(2 * tp, 2 * tp + fp + fn),
            mean_paper_recall=(tp / n, 1),
            witness_identity=(int(bool(w.get("matched"))), 1),
        )
        total = np.zeros(4, dtype=int)
        for field in FIELDS:
            eligible = targets[pmid][field] != ""
            cell = next((c for c in w.get("cells", []) if c["field"] == field), {})
            val = cell.get("value")
            supplied = int(eligible and val is not None)
            expected = int(targets[pmid][field]) if eligible else None
            correct = int(supplied and val == expected)
            err = abs(val - expected) if supplied else 0
            counts = (int(eligible), supplied, correct, err)
            record_counts(row, field, *counts)
            total += counts
            if eligible:
                if not r:
                    status = "paper_missing"
                elif not w.get("matched"):
                    status = "witness_identity_missing"
                elif cell.get("conflicting_values"):
                    status = "conflicting_values"
                elif not supplied:
                    status = "numeric_value_missing"
                else:
                    status = "exact" if correct else "numeric_disagreement"
                cells.append(
                    dict(
                        **key,
                        variant=targets[pmid]["variant"],
                        field=field,
                        reference=expected,
                        observed=val,
                        status=status,
                    )
                )
        record_counts(row, "verified_all", *total)
        matrix.append(row)
        paper_rows.append(
            dict(
                **key,
                completed=int(bool(r)),
                tp=tp,
                fp=fp,
                fn=fn,
                witness_identity=int(bool(w.get("matched"))),
                eligible=int(total[0]),
                supplied=int(total[1]),
                exact=int(total[2]),
            )
        )
    return matrix, paper_rows, cells


def points(matrix, weights):
    results = []
    replicates = {}
    for name in matrix[0]:
        a = np.array([r[name] for r in matrix])
        s = a.sum(axis=0)
        b = weights @ a
        bs = ratio(b[:, 0], b[:, 1])
        lo, hi, n = interval(bs)
        results.append(
            dict(
                metric=name,
                numerator=s[0],
                denominator=int(s[1]),
                estimate=bounded(ratio(*s)),
                lower95=lo,
                upper95=hi,
                valid_bootstrap=n,
            )
        )
        replicates[name] = bs
    return results, replicates


def main():
    manifest, target, papers = load_panel("third")
    attempts, receipts = verify(papers, manifest)
    csv_write(HERE / "cli_third_attempts.csv", attempts)
    csv_write(HERE / "cli_third_receipts.csv", receipts)
    summary = json.loads((ARM / "run_status.json").read_text())
    with target.open() as fp:
        targets = {r["pmid"]: r for r in csv.DictReader(fp, delimiter="\t")}
    # The scored artifact contains references and predictions, and is always separate from source packets.
    directory = ROOT / "tmp/effort_20261201_screen/codex_third_scores"
    weights = bootstrap_weights(papers)
    with locked_matcher() as s:
        s.score_panel(
            manifest, [ARM], directory, target, summary["completed"] < len(papers)
        )
        score = read(directory / "score.json")
        matrix, per_paper, cells = series(s, score, papers, targets)
    assert set(score["missing_pmids"]) == set(summary["failures"])
    metrics, _ = points(matrix, weights)
    csv_write(HERE / "cli_third_metrics.csv", metrics)
    csv_write(HERE / "cli_third_per_paper.csv", per_paper)
    csv_write(HERE / "cli_third_verified_cells.csv", cells)
    charged = [r for r in attempts if r.get("codex_equiv_usd") is not None]
    usage = {
        key: sum(int(r.get(key) or 0) for r in charged)
        for key in (
            "input_total",
            "input",
            "cache_read",
            "cache_write",
            "output",
            "reasoning",
        )
    }
    usd = sum(Decimal(r["codex_equiv_usd"]) for r in charged)
    credits = sum(Decimal(r["codex_equiv_credits"]) for r in charged)
    rates = read(OLD / "cost_rates.json")["codex_reference"]["usd_per_million"]
    stats = {
        **summary,
        "extraction_attempts": len(attempts),
        "usage_bearing": len(charged),
        "usage": usage,
        "missing_reference_rows_by_gene": score["missing_reference_rows_by_gene"],
        "missing_verified_cells_by_field": score["missing_verified_cells_by_field"],
        "completed_only_historical_tp": sum(
            r["tp"] for r in per_paper if r["completed"]
        ),
        "completed_only_historical_gold": sum(
            r["tp"] + r["fn"] for r in per_paper if r["completed"]
        ),
        "enterprise_equivalent_usd": str(usd),
        "equivalent_credits": str(credits),
        "equivalent_per_requested_paper_usd": str(usd / len(papers)),
        "equivalent_per_completed_paper_usd": str(usd / summary["completed"]),
        "uncached_equivalent_usd": str(
            (
                Decimal(usage["input_total"]) * Decimal(str(rates["input"]))
                + Decimal(usage["output"]) * Decimal(str(rates["output"]))
            )
            / 10**6
        ),
        "bootstrap_replicates": NBOOT,
        "bootstrap_seed": SEED,
        "bootstrap_unit": "paper, stratified by gene",
        "missing_reason_counts": dict(
            Counter(r["terminal_failure"] for r in receipts if not r["completed"])
        ),
        "model": MODEL,
        "effort": "ultra",
        "speed": "Standard",
        "actual_subscription_charge": None,
        "runtime_probe": file_ref(ARM / "runtime_probe.json"),
        "rate_card": file_ref(OLD / "cost_rates.json"),
        "cli_binary_sha256": "e1c3d034b7fd295d160d6ab412357f9c54241c8ed7a2a861f4730b8a4dd88ddb",
        "score": file_ref(directory / "score.json"),
        "lock": file_ref(directory / "lock.json"),
        "scorer_sha256": score["scorer_sha256"],
        "matcher_sha256": score["matcher_file_sha256"],
        "source_manifest": file_ref(manifest),
        "witness_targets": file_ref(target),
        "runner": file_ref(ROOT / "benchmarks/codex_paper_eval/whole_paper_codex.py"),
        "grading_artifacts": [
            file_ref(HERE / f)
            for f in (
                "cli_third_attempts.csv",
                "cli_third_receipts.csv",
                "cli_third_metrics.csv",
                "cli_third_per_paper.csv",
                "cli_third_verified_cells.csv",
            )
        ],
    }
    (HERE / "cli_third_summary.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(
        f"{summary['completed']}/{len(papers)} returned. {len(charged)} metered attempts, {usd} Enterprise-equivalent USD."
    )


def compare_azure():
    """Compare only sealed, identically scored third-panel Azure and CLI results."""
    manifest, target, papers = load_panel("third")
    cli = read(HERE / "cli_third_summary.json")
    seal = read(HERE / "score_lock.json")
    with target.open() as fp:
        labels = {r["pmid"]: r for r in csv.DictReader(fp, delimiter="\t")}
    outputs = []
    weights = bootstrap_weights(papers)
    by_method = {"codex_ultra": cli["score"]}
    by_method.update(
        {
            item["effort"]: item["score"]
            for item in seal["scores"]
            if item["kind"] == "third"
        }
    )
    assert set(by_method) == {"codex_ultra", "low", "medium", "max"}
    sol_seal = read(HERE / "sol_score_lock.json")
    by_method["sol_max"] = next(
        r["score"] for r in sol_seal["scores"] if r["kind"] == "third"
    )

    with locked_matcher() as scorer:
        for name, ref in by_method.items():
            path = ROOT / ref["path"]
            assert file_ref(path) == ref
            result = read(path)
            assert result["manifest_sha256"] == sha(manifest.read_bytes()) and result[
                "targets_sha256"
            ] == sha(target.read_bytes())
            assert (
                result["matcher_file_sha256"] == cli["matcher_sha256"]
                and result["scorer_sha256"] == cli["scorer_sha256"]
            )
            matrix, _, cells = series(scorer, result, papers, labels)
            by_cell = {(r["pmid"], r["field"]): r for r in cells}
            metrics, replicates = points(matrix, weights)
            point = {m["metric"]: m["estimate"] for m in metrics}
            if name == "codex_ultra":
                cli_point, cli_replicates = point, replicates
                cli_cells = by_cell
                continue
            for metric, numbers in replicates.items():
                lo, hi, n = interval(cli_replicates[metric] - numbers)
                diff = (
                    cli_point[metric] - point[metric]
                    if cli_point[metric] is not None and point[metric] is not None
                    else None
                )
                outputs.append(
                    dict(
                        method="codex_ultra",
                        comparator="azure_" + name,
                        metric=metric,
                        delta=diff,
                        lower95=lo,
                        upper95=hi,
                        valid_bootstrap=n,
                    )
                )
            for role in ("all", *FIELDS):
                paired = []
                for paper in papers:
                    both = err_cli = err_azure = 0
                    for field in FIELDS if role == "all" else (role,):
                        cellkey = (paper["pmid"], field)
                        a = cli_cells.get(cellkey, {})
                        b = by_cell.get(cellkey, {})
                        if (
                            a.get("observed") is not None
                            and b.get("observed") is not None
                        ):
                            assert a["reference"] == b["reference"]
                            both += 1
                            err_cli += abs(a["reference"] - a["observed"])
                            err_azure += abs(b["reference"] - b["observed"])
                    paired.append((err_cli - err_azure, both))
                values = np.array(paired)
                sums = values.sum(axis=0)
                resampled = weights @ values
                lo, hi, n = interval(ratio(resampled[:, 0], resampled[:, 1]))
                outputs.append(
                    dict(
                        method="codex_ultra",
                        comparator="azure_" + name,
                        metric=role + "_common_supplied_mae",
                        delta=bounded(ratio(*sums)),
                        lower95=lo,
                        upper95=hi,
                        valid_bootstrap=n,
                        common_eligible_cells=int(sums[1]),
                    )
                )
    csv_write(HERE / "cli_third_paired_vs_azure.csv", outputs)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compare-azure",
        action="store_true",
        help="Also compare with the locked Azure third-panel results.",
    )
    args = parser.parse_args()
    main()
    if args.compare_azure:
        compare_azure()
