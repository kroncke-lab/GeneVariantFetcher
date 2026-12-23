"""Budget the source-only queue from observed output usage and local tokenized input sizes."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def category(n):
    if n <= 10000:
        return "up to 10k"
    if n <= 30000:
        return "10k to 30k"
    if n <= 272000:
        return "30k to 272k"
    return "above 272k"


def main():
    source = rows(HERE / "table_padding.csv")
    queue = [
        r
        for r in rows(ROOT / "tmp/effort_20261201_screen/queue_tokens.csv")
        if r["single_call"] == "1"
    ]
    astra = rows(HERE / "cost_attempts.csv")
    sol = rows(HERE / "sol_cost_attempts.csv")
    observed = [
        (e, [r for r in astra if r["effort"] == e], 1.0)
        for e in ("low", "medium", "max")
    ] + [("sol_max", sol, 0.25)]
    output = []
    for method, ledger, unit in observed:
        attempts = defaultdict(list)
        for r in ledger:
            if r.get("input_total") not in (None, ""):
                attempts[r["pmid"]].append(r)
        for band in ["up to 10k", "10k to 30k", "30k to 272k", "above 272k"]:
            tests = [
                r for r in source if category(int(r["original_est_tokens"])) == band
            ]
            jobs = [
                r for r in queue if category(int(r["estimated_input_tokens"])) == band
            ]
            assert tests and all(attempts[r["pmid"]] for r in tests)
            input_tokens = sum(int(r["estimated_input_tokens"]) for r in jobs)
            input_multiple = sum(
                sum(int(a["input_total"]) for a in attempts[r["pmid"]]) for r in tests
            ) / sum(int(r["original_est_tokens"]) for r in tests)
            output_mean = mean(
                sum(int(a["output"]) for a in attempts[r["pmid"]]) for r in tests
            )
            long = band == "above 272k"
            i = input_tokens * input_multiple * (20 if long else 10) * unit / 1e6
            o = output_mean * len(jobs) * (60 if long else 40) * unit / 1e6
            output.append(
                dict(
                    method=method,
                    input_band=band,
                    benchmark_papers=len(tests),
                    queue_jobs=len(jobs),
                    queue_input_tokens=input_tokens,
                    input_token_multiplier_including_retries=input_multiple,
                    mean_billed_output_including_retries=output_mean,
                    estimated_input_usd=i,
                    estimated_output_usd=o,
                    projected_usd=i + o,
                )
            )
    with (HERE / "scale_projections.csv").open("w") as f:
        w = csv.DictWriter(f, output[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(output)
    for m in [x[0] for x in observed]:
        print(m, round(sum(r["projected_usd"] for r in output if r["method"] == m), 2))


if __name__ == "__main__":
    main()
