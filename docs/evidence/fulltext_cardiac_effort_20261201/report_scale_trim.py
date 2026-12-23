"""Price measured local packet lengths for Sol and report the effect of the frozen trim."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path

from project_cost import category

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BANDS = ("up to 10k", "10k to 30k", "30k to 272k", "above 272k")


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def amount(n, to):
    return n * to / 1_000_000


def ledger_inputs():
    calibration = {
        r["input_band"]: (
            int(r["benchmark_papers"]),
            float(r["input_token_multiplier_including_retries"]),
            float(r["mean_billed_output_including_retries"]),
        )
        for r in rows(HERE / "scale_projections.csv")
        if r["method"] == "sol_max"
    }
    assert set(calibration) == set(BANDS)
    return calibration


def trimmed_ledger():
    lock = json.loads((HERE / "sol_trim_lock.json").read_bytes())
    cost = HERE / "sol_trim_cost_attempts.csv"
    assert any(
        f["path"] == str(cost.relative_to(ROOT)) and f["sha256"] == digest(cost)
        for f in lock["files"]
    )
    totals = defaultdict(lambda: [0, 0])
    for r in rows(cost):
        if r["method"] == "trim" and r["input_total"]:
            totals[r["pmid"]][0] += int(r["input_total"])
            totals[r["pmid"]][1] += int(r["output"])
    sources = json.loads((HERE / "trim_manifest.json").read_bytes())["papers"]
    assert set(totals) == {p["pmid"] for p in sources}
    # Use real retained request token sizes. Some benchmark repair packets differ from the run-queue copy.
    expected = {r["pmid"]: r for r in sources}
    unique = {}
    for r in rows(cost):
        if r["method"] == "trim" and r["input_total"]:
            k = r["pmid"]
            if k in unique and unique[k] != int(r["input_total"]):
                raise ValueError(
                    "Repeated calls for the same paper changed input tokens"
                )
            unique[k] = int(r["input_total"])
    assert len(expected) == len(unique) == 150
    out = {}
    for band in BANDS:
        ids = [k for k, n in unique.items() if category(n) == band]
        if not ids:
            continue
        out[band] = (
            len(ids),
            sum(totals[k][0] for k in ids) / sum(unique[k] for k in ids),
            sum(totals[k][1] for k in ids) / len(ids),
        )
    return out


def priced(data, field, rates, calibration):
    detail = {}
    for band in BANDS:
        sample, mult, output = calibration[band]
        spend = rates["long_meters" if band == "above 272k" else "meters"]
        group = [r for r in data if category(r[field + "_tokens"]) == band]
        n = sum(r[field + "_tokens"] for r in group)
        input_usd = amount(n, spend["cache_write"]["usd_per_million"])
        nocache = amount(n, spend["input"]["usd_per_million"])
        outs = amount(len(group) * output, spend["output"]["usd_per_million"])
        detail[band] = {
            "jobs": len(group),
            "tokens": n,
            "calibration_papers": sample,
            "input_multiplier": mult,
            "mean_output_tokens_per_job": output,
            "first_pass_fresh_input_usd": input_usd,
            "first_pass_uncached_input_usd": nocache,
            "input_with_retries_usd": input_usd * mult,
            "output_with_retries_usd": outs,
        }
    fields = (
        "jobs",
        "tokens",
        "first_pass_fresh_input_usd",
        "first_pass_uncached_input_usd",
        "input_with_retries_usd",
        "output_with_retries_usd",
    )
    sums = {f: sum(r[f] for r in detail.values()) for f in fields}
    sums["with_output_and_retries_usd"] = (
        sums["input_with_retries_usd"] + sums["output_with_retries_usd"]
    )
    sums["projected_input_fraction"] = (
        sums["input_with_retries_usd"] / sums["with_output_and_retries_usd"]
    )
    return {"bands": detail, "total": sums}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--trim-receipts",
        action="store_true",
        help="Also project with the separately locked, measured trimmed Sol output and repeat-input model.",
    )
    opt = ap.parse_args()
    receipt = json.loads((HERE / "scale_trim_measurement.json").read_bytes())
    file = HERE / "scale_trim_jobs.csv"
    assert receipt["rows_sha256"] == digest(file)
    data = rows(file)
    assert all(r["trim_tier"] != "unevaluated" for r in data)
    for r in data:
        for f in ("raw_tokens", "trim_tokens", "raw_bytes", "trim_bytes"):
            r[f] = int(r[f])
    costs = json.loads((HERE / "sol_rates.json").read_bytes())
    old = ledger_inputs()
    trim_cal = trimmed_ledger() if opt.trim_receipts else {}
    calibration = {**old, **trim_cal}
    before = [r for r in data if r["raw_tier"] != "over"]
    after = [r for r in data if r["trim_tier"] != "over"]
    newly = [r for r in after if r["raw_tier"] == "over"]
    remain = sorted(
        (r for r in data if r["trim_tier"] == "over"),
        key=lambda r: (-r["trim_tokens"], r["gene"]),
    )
    assert {(r["gene"], r["pmid"]) for r in before} <= {
        (r["gene"], r["pmid"]) for r in after
    }
    scenarios = {
        "full": priced(before, "raw", costs, old),
        "trim_same": priced(before, "trim", costs, calibration),
        "trim_all": priced(after, "trim", costs, calibration),
        "trim_all_original_calibration": priced(after, "trim", costs, old),
    }
    if opt.trim_receipts:
        assert set(old) - set(trim_cal) == {"above 272k"}
        lighter = {**calibration, "above 272k": trim_cal["30k to 272k"]}
        scenarios["trim_all_highest_measured_trimmed_band_for_long"] = priced(
            after, "trim", costs, lighter
        )
    transitions = Counter((r["raw_tier"], r["trim_tier"]) for r in data)
    total_tokens = {t: sum(r[t + "_tokens"] for r in data) for t in ("raw", "trim")}
    total_bytes = {t: sum(r[t + "_bytes"] for r in data) for t in ("raw", "trim")}
    sums = {
        t: {
            b: {
                "jobs": sum(r[t + "_tier"] == b for r in data),
                "input_tokens": sum(
                    r[t + "_tokens"] for r in data if r[t + "_tier"] == b
                ),
            }
            for b in ("short", "long", "over")
        }
        for t in ("raw", "trim")
    }
    budget = {}
    for baseline, key in (("raw", "full"), ("trim", "trim_all")):
        added = sums[baseline]["over"]["input_tokens"]
        base = scenarios[key]["total"]["first_pass_fresh_input_usd"]
        budget[baseline] = {
            name: base + amount(added, costs[tier]["cache_write"]["usd_per_million"])
            for name, tier in (
                ("all_oversize_tokens_in_short_requests", "meters"),
                ("all_oversize_tokens_in_long_requests", "long_meters"),
            )
        }
    sol_full = scenarios["full"]["total"]
    same = scenarios["trim_same"]["total"]
    expanded = scenarios["trim_all"]["total"]
    changed = sum(r["source_sha256"] != r["trim_sha256"] for r in data)
    out = {
        "jobs": len(data),
        "distinct_publications": len({r["pmid"] for r in data}),
        "changed_packet_jobs": changed,
        "tier_counts": sums,
        "total_queue_tokens": total_tokens,
        "total_queue_source_bytes": total_bytes,
        "transitions": {" -> ".join(k): v for k, v in transitions.items()},
        "newly_admitted": [
            {k: r[k] for k in ("gene", "pmid", "raw_tokens", "trim_tokens")}
            for r in newly
        ],
        "remaining_over_limit": [
            {k: r[k] for k in ("gene", "pmid", "raw_tokens", "trim_tokens")}
            for r in remain
        ],
        "oversize_segmentation_input_only_scenarios_usd": budget,
        "sol_budget_scenarios": scenarios,
        "uses_trimmed_sol_calibration": opt.trim_receipts,
        "bands_with_direct_trimmed_sol_calibration": sorted(trim_cal),
        "long_band_calibration": "one full-packet Sol paper"
        if opt.trim_receipts
        else "original full-packet Sol measurements",
        "measurement_sha256": digest(HERE / "scale_trim_measurement.json"),
        "sol_full_calibration_sha256": digest(HERE / "scale_projections.csv"),
        "sol_trim_calibration_sha256": digest(HERE / "sol_trim_cost_attempts.csv")
        if opt.trim_receipts
        else None,
        "rates_sha256": digest(HERE / "sol_rates.json"),
        "report_recipe_sha256": digest(Path(__file__)),
    }
    (HERE / "scale_trim_budget.json").write_text(json.dumps(out, indent=2) + "\n")

    def money(x):
        return f"${x:,.2f}"

    def nums(x):
        return f"{x:,}"

    lines = [
        "# Local queue sizing after conservative source trimming",
        "",
        f"All {len(data):,} cardiac gene–paper jobs were measured. The frozen trim altered {changed:,} job packets and brought **{len(newly)} of the {len(newly) + len(remain)} originally over-limit jobs** inside the 922,000-input-token window. The queue gains six single-request jobs while the Sol fresh input estimate for all runnable jobs falls from **{money(sol_full['first_pass_fresh_input_usd'])} to {money(expanded['first_pass_fresh_input_usd'])}**. On the same {len(before):,} jobs the trimmed input estimate is **{money(same['first_pass_fresh_input_usd'])}**, a {100 * (1 - same['first_pass_fresh_input_usd'] / sol_full['first_pass_fresh_input_usd']):.1f}% saving. These are modeled costs from local token counts. No corpus inference was run.",
        "",
        "## Measured input volume",
        "",
        "| Pricing or capacity group | Original jobs | Original tokens | Trimmed jobs | Trimmed tokens |",
        "|---|---:|---:|---:|---:|",
    ]
    for k, label in (
        ("short", "Short, up to 272,000"),
        ("long", "Long, 272,001–922,000"),
        ("over", "Over the model input limit"),
    ):
        a = sums["raw"][k]
        b = sums["trim"][k]
        lines.append(
            f"| {label} | {a['jobs']:,} | {a['input_tokens']:,} | {b['jobs']:,} | {b['input_tokens']:,} |"
        )
    lines.extend(
        [
            f"| **Entire queue** | **{len(data):,}** | **{total_tokens['raw']:,}** | **{len(data):,}** | **{total_tokens['trim']:,}** |",
            "",
            f"The full queue loses {(total_tokens['raw'] - total_tokens['trim']) / 1e6:.2f} million input tokens ({100 * (1 - total_tokens['trim'] / total_tokens['raw']):.1f}%). Source bytes fall from {total_bytes['raw'] / 1e9:.2f} GB to {total_bytes['trim'] / 1e9:.2f} GB ({100 * (1 - total_bytes['trim'] / total_bytes['raw']):.1f}%). Long padding runs already compress into comparatively few tokens. Eleven originally runnable long-context jobs move into the short tier. Six newly runnable jobs enter the long tier and cost {money(expanded['first_pass_fresh_input_usd'] - same['first_pass_fresh_input_usd'])} in combined fresh input. The remaining {len(remain)} jobs account for {100 * sums['trim']['over']['input_tokens'] / total_tokens['trim']:.1f}% of all trimmed tokens. One publication can contribute separately to more than one gene. [Per-job measurements](scale_trim_jobs.csv)",
            "",
            "## Sol maximum-effort budget",
            "",
            "The input-only columns price one pass per runnable job. Fresh input uses the 30-minute write price, while uncached input uses the standard input rate. The remaining columns use observed Sol output and repeat-input volume by input-size band, including cap retries. Output includes reasoning tokens. [Pricing ledger](sol_rates.json) · [Calibration by size](scale_trim_budget.json)",
            "",
            "| Scenario | Jobs | Fresh input only | Uncached input only | Fresh input incl. retries | Output incl. retries | Combined estimate | Input share of combined estimate |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for label, s in (
        ("Original, all runnable", sol_full),
        ("Trimmed, same original jobs", same),
        ("Trimmed, all runnable", expanded),
    ):
        lines.append(
            "| "
            + " | ".join(
                [
                    label,
                    nums(s["jobs"]),
                    *(
                        money(s[f])
                        for f in (
                            "first_pass_fresh_input_usd",
                            "first_pass_uncached_input_usd",
                            "input_with_retries_usd",
                            "output_with_retries_usd",
                            "with_output_and_retries_usd",
                        )
                    ),
                    f"{s['projected_input_fraction']:.1%}",
                ]
            )
            + " |"
        )
    calibration_note = (
        "The original row uses full-packet Sol readings. The trimmed rows use measured output and repeat-input volumes from the separately sealed trimmed Sol run for the three bands through 272,000 tokens. Its largest input had 175,850 tokens. For the 23 trimmed jobs above 272,000, the table retains the full-packet long-band observation from one paper. Applying the highest observed trimmed short-band behavior to those 23 long jobs, at their long-tier prices, yields "
        + money(
            scenarios["trim_all_highest_measured_trimmed_band_for_long"]["total"][
                "with_output_and_retries_usd"
            ]
        )
        + " for the 3,583 jobs. Applying the original full-packet behavior to every band gives "
        + money(
            scenarios["trim_all_original_calibration"]["total"][
                "with_output_and_retries_usd"
            ]
        )
        + ". [Trimmed reader receipts](sol_trim_lock.json)"
        if opt.trim_receipts
        else "The estimates use the same original-packet Sol calibration for both packet formats. Trimming may alter the actual answer length and retry rate. [Original calibration](scale_projections.csv)"
    )
    lines.extend(
        [
            "",
            calibration_note,
            "",
            "One long-context benchmark paper sets the long-tier output and repeat-input estimate. The measured input-only columns require no output assumptions. Actual admission also depends on provider throughput. Image reads, clinical curation and nonclinical sources in the structurally screened queue require separate assessment.",
            "",
            f"Processing all {len(data):,} jobs would require splitting oversized packets. As an input-volume sensitivity, charging every remaining token once at the short or long fresh-input rate gives **{money(budget['trim']['all_oversize_tokens_in_short_requests'])} or {money(budget['trim']['all_oversize_tokens_in_long_requests'])}** across the trimmed queue. The original-volume equivalents are {money(budget['raw']['all_oversize_tokens_in_short_requests'])} and {money(budget['raw']['all_oversize_tokens_in_long_requests'])}. These scenarios omit extra instructions, overlap, outputs and retries from segmentation. No segmented reader was evaluated.",
            "",
            "## Newly runnable and still oversized",
            "",
            "| Gene | PMID | Original tokens | Trimmed tokens |",
            "|---|---:|---:|---:|",
        ]
    )
    for r in newly:
        lines.append(
            f"| {r['gene']} | {r['pmid']} | {r['raw_tokens']:,} | {r['trim_tokens']:,} |"
        )
    lines.extend(
        [
            "",
            f"All {len(remain)} remaining over-limit gene–paper jobs, in descending trimmed input size.",
            "",
            "| Gene | PMID | Original tokens | Trimmed tokens |",
            "|---|---:|---:|---:|",
        ]
    )
    for r in remain:
        lines.append(
            f"| {r['gene']} | {r['pmid']} | {r['raw_tokens']:,} | {r['trim_tokens']:,} |"
        )
    lines.extend(
        [
            "",
            "## Reproduce locally",
            "",
            f"The original {len(data):,} jobs have {receipt['unique_sources']:,} distinct source digests. Each source was checked against its frozen digest. Files up to 10 MB used the original transformer. The {sum(r['method'] == 'stream' for r in data)} larger files used two line-bounded passes, first locating duplicate supplement spans and then emitting the frozen omission markers and compacted rows directly to the tokenizer. The transformed output for each of the {receipt['benchmark_packets_matched']} benchmark papers matched the frozen source digest and byte length. Three additional 10–15 MB packets matched the original transformer in output digest, bytes and token count. The run applied the original o200k tokenizer, 256 KiB newline-bounded batches and six estimated API framing tokens. No article copies or new annotations were saved. [Frozen policy](TRIM_PROTOCOL.md) · [Measurement receipt](scale_trim_measurement.json) · [Sizing code](measure_scale_trim.py) · [Budget code](report_scale_trim.py)",
            "",
            "```sh",
            "audit_dir=docs/evidence/fulltext_cardiac_effort_20261201",
            '.venv/bin/python "$audit_dir/measure_scale_trim.py" --workers 5',
            '.venv/bin/python "$audit_dir/report_scale_trim.py"'
            + (" --trim-receipts" if opt.trim_receipts else ""),
            "```",
        ]
    )
    (HERE / "SCALE_TRIM.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
