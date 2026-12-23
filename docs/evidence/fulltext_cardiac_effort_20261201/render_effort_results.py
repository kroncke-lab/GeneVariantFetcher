"""Write a compact readout of the locked paired analyses. Run after summarize_efforts.py."""

from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
GROUPS = ("first50", "second50", "third50", "previous100", "pooled150")
EFFORTS = ("low", "medium", "max")
LABELS = {
    "first50": "First 50",
    "second50": "Second 50",
    "third50": "Third 50",
    "previous100": "Previous 100",
    "pooled150": "Pooled 150",
    "third_registry_unopened26": "Third, 26 outside opened tranches",
    "third_excluding_two_catalogs48": "Third, 48 excluding two large catalogs",
}


def rows(name):
    with (HERE / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def pct(r):
    return "—" if r["estimate"] == "" else f"{100 * float(r['estimate']):.1f}%"


def count(r):
    return f"{int(float(r['numerator']))}/{int(float(r['denominator']))}"


def err(r):
    return "—" if not r["estimate"] else f"{float(r['estimate']):.2f}"


def change(r):
    if not r["lower95"]:
        return "—"
    return f"{float(r['delta']) * 100:+.1f} [{float(r['lower95']) * 100:+.1f}, {float(r['upper95']) * 100:+.1f}]"


def main():
    m = {
        (r["group"], r["effort"], r["metric"]): r
        for r in rows("metrics")
        if r["gene"] == "all"
    }
    paired = {
        (r["group"], r["arm"], r["reference"], r["metric"]): r
        for r in rows("paired_deltas")
        if r["gene"] == "all"
    }
    prices = {(r["group"], r["effort"]): r for r in rows("cost_summary")}
    census = {(r["group"], r["effort"], r["field"]): r for r in rows("failure_census")}
    paper = rows("per_paper")
    receipts = {(r["pmid"], r["effort"]): r for r in rows("reader_receipts")}
    drivers = rows("largest_paper_changes")
    out = [
        "# Paired Azure effort results",
        "",
        "The comparison includes 150 distinct local papers, each assigned to three reasoning settings. The first and second panels contain previously validated maximum-effort responses. The third panel supplies independent papers for all three settings. Each setting scores against the same historical variant list and the same source-verified target per paper.",
        "",
        "## Reference agreement and source-verified carrier counts",
        "",
        "Carrier exactness uses all eligible cells, including missed identities and missing counts. Mean absolute error (MAE) uses only numeric carrier predictions and is measured in people. Reference precision is the fraction of reported identities that match the historical list.",
        "",
        "| Panel | Effort | Completed | Reference recall | Reference precision | Exact carriers | Carrier coverage | Carrier MAE |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for g in GROUPS:
        for e in EFFORTS:

            def q(name):
                return m[g, e, name]

            out.append(
                f"| {LABELS[g]} | {e} | {count(q('complete'))} | {count(q('historical_recall'))} ({pct(q('historical_recall'))}) | {pct(q('precision_vs_reference'))} | {count(q('carriers_exact_all'))} | {count(q('carriers_coverage'))} | {err(q('carriers_mae_supplied'))} |"
            )
    out += [
        "",
        "## Influence of two large third-panel catalogs",
        "",
        "RYR2 PMID 28404607 and KCNQ1 PMID 32893267 together contribute 521 of 654 third-panel historical identities. This post-hoc sensitivity preserves every other paper. Micro recall weights historical identities equally. Mean paper recall gives each paper equal weight and assigns zero to incomplete papers.",
        "",
        "| Subset | Effort | Historical recall | Mean paper recall | Reference precision | Exact verified carriers |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for g in ("third50", "third_excluding_two_catalogs48"):
        for e in EFFORTS:
            v = m[g, e, "historical_recall"]
            out.append(
                "| "
                + " | ".join(
                    [
                        LABELS[g],
                        e,
                        count(v) + " (" + pct(v) + ")",
                        pct(m[g, e, "mean_paper_recall"]),
                        pct(m[g, e, "precision_vs_reference"]),
                        count(m[g, e, "carriers_exact_all"]),
                    ]
                )
                + " |"
            )
    out += [
        "",
        "## Paired differences from maximum effort",
        "",
        "Values are percentage-point differences with 95% percentile intervals from 10,000 paired draws. Each draw resamples papers within their panel and gene. The same paper multiplicities apply to all three settings and all of the paper’s variants and count cells. The lower confidence bound can be compared with the preregistered −2 percentage-point decision aid.",
        "",
        "| Panel | Effort | Reference recall | Reference precision | Exact carriers, all eligible |",
        "|---|---|---:|---:|---:|",
    ]
    for g in (
        "previous100",
        "third50",
        "third_registry_unopened26",
        "third_excluding_two_catalogs48",
        "pooled150",
    ):
        for e in ("low", "medium"):
            cols = [
                change(paired[g, e, "max", n])
                for n in (
                    "historical_recall",
                    "precision_vs_reference",
                    "carriers_exact_all",
                )
            ]
            out.append("| " + " | ".join([LABELS[g], e, *cols]) + " |")
    out += [
        "",
        "## Phenotype counts",
        "",
        "| Panel | Effort | Exact affected | Supplied affected | Affected MAE | Exact unaffected | Supplied unaffected | Unaffected MAE |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for g in ("previous100", "third50", "pooled150"):
        for e in EFFORTS:

            def q(n):
                return m[g, e, n]

            cols = [
                v
                for f in ("affected", "unaffected")
                for v in (
                    count(q(f + "_exact_all")),
                    count(q(f + "_coverage")),
                    err(q(f + "_mae_supplied")),
                )
            ]
            out.append("| " + " | ".join([LABELS[g], e, *cols]) + " |")
    out += [
        "",
        "## Where exact counts were lost",
        "",
        "| Pooled 150 | Eligible cells | Exact | Wrong number | Number missing | Conflicting numbers | Identity missing | Paper missing |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for e in EFFORTS:
        r = census["pooled150", e, "all_fields"]
        out.append(
            "| "
            + " | ".join(
                [
                    e,
                    *[
                        r[k]
                        for k in (
                            "total",
                            "exact",
                            "numeric_disagreement",
                            "numeric_value_missing",
                            "conflicting_values",
                            "witness_identity_missing",
                            "paper_missing",
                        )
                    ],
                ]
            )
            + " |"
        )
    out += [
        "",
        "Largest absolute changes in reference-matched identities per paper, relative to maximum effort. A negative value means fewer historical identities recovered at the listed setting.",
        "",
    ]
    for e in ("low", "medium"):
        d = [
            r
            for r in drivers
            if r["group"] == "pooled150"
            and r["effort"] == e
            and r["ranked_by"] == "historical_tp_delta"
        ][:3]
        out.append(
            "- "
            + e.capitalize()
            + " effort. "
            + ", ".join(
                f"{r['gene']} PMID {r['pmid']} ({int(r['historical_tp_delta']):+d})"
                for r in d
            )
            + "."
        )
    incomplete = [r for r in paper if r["complete"] == "0"]
    if incomplete:
        out += [
            "",
            "## Incomplete paper assignments",
            "",
            "These papers contribute all historical identities to the recall denominator and all eligible cells to the exact-count denominator.",
            "",
            "| Panel | Gene | PMID | Effort | Historical identities | Eligible count cells | Retained outcome |",
            "|---|---|---:|---|---:|---:|---|",
        ]
        for r in incomplete:
            note = receipts[r["pmid"], r["effort"]]["terminal_reason"].replace(
                "|", "\\|"
            )
            out.append(
                f"| {r['panel']} | {r['gene']} | {r['pmid']} | {r['effort']} | {r['historical_gold']} | {r['verified_eligible']} | {note} |"
            )
    out += [
        "",
        "## Price applied to recorded usage",
        "",
        "USD amounts apply the dated Global Standard list rates to recorded token usage. Totals include retained extraction retries and malformed responses. Operational capacity probes, human review and acquisition fall outside the extraction totals. Reasoning tokens are included in output. The fresh-cache scenario prices every cache read as a write at the request’s original input-size tier. The no-cache scenario prices all input at the standard input rate for the tier. Errors without token telemetry are counted as unmetered attempts. The resulting estimates can differ from the invoice. [Rate ledger](../fulltext_cardiac_replication_20261130/cost_rates.json)",
        "",
        "| Panel | Effort | Attempts | Unmetered | Metered USD | Fresh-cache USD | No-cache USD | Fresh-cache USD per 1,000 papers |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for g in ("previous100", "third50", "pooled150"):
        for e in EFFORTS:
            r = prices[g, e]
            out.append(
                "| "
                + " | ".join(
                    [
                        LABELS[g],
                        e,
                        r["attempts"],
                        r["unmetered_attempts"],
                        *[
                            f"{float(r[k]):,.2f}"
                            for k in (
                                "metered_usd",
                                "fresh_cache_usd",
                                "no_cache_usd",
                                "fresh_cache_usd_per_1000_papers",
                            )
                        ],
                    ]
                )
                + " |"
            )
    out += [
        "",
        "Per-gene rows, all paired comparisons, every effort–PMID result and count-level disagreement are available in the supporting tables. Sparse unaffected cells give wide intervals. Recall and precision are indexed to the historical annotation, whose omissions were demonstrated by the prior source audit. All 150 papers were selected for a directly locatable numeric target, so whole-corpus performance may differ. [Metrics](metrics.csv) · [Paired intervals](paired_deltas.csv) · [Paper outcomes](per_paper.csv) · [Verified counts](verified_cells.csv) · [Failure census](failure_census.csv) · [Largest paper changes](largest_paper_changes.csv) · [All cost groups](cost_summary.csv) · [Attempt ledger](cost_attempts.csv) · [Receipt seal](score_lock.json)",
        "",
        "## Reproduce from retained local records",
        "",
        "Run from the repository root with the frozen source packets, prior annotations and original response receipts mounted. The first command validates the returned model, effort, prompt, source, prediction and metering receipts, then checks the frozen scores. The second builds all metrics and intervals. The third renders this document.",
        "",
        "```sh",
        "audit_dir=docs/evidence/fulltext_cardiac_effort_20261201",
        '.venv/bin/python "$audit_dir/score_efforts.py" --terminal-failures "$audit_dir/terminal_failures.json"',
        '.venv/bin/python "$audit_dir/summarize_efforts.py"',
        '.venv/bin/python "$audit_dir/render_effort_results.py"',
        "```",
    ]
    (HERE / "EFFORT_RESULTS.md").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
