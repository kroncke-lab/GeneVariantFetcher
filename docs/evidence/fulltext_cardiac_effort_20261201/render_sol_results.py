"""Render the independent Sol comparison alongside the paired Astra settings."""

from render_effort_results import HERE, count, pct, err, change, rows


def main():
    groups = {
        "previous100": "Previous 100",
        "third50": "Third 50",
        "third_excluding_two_catalogs48": "Third, excluding two large catalogs",
        "pooled150": "Pooled 150",
    }
    arms = {"sol_max": "Sol max", "medium": "Astra medium", "max": "Astra max"}
    metrics = {
        (r["group"], r["effort"], r["metric"]): r
        for r in rows("sol_metrics")
        if r["gene"] == "all"
    }
    pairs = {
        (r["group"], r["arm"], r["reference"], r["metric"]): r
        for r in rows("sol_paired_deltas")
        if r["gene"] == "all"
    }
    costs = {(r["group"], r["effort"]): r for r in rows("sol_cost_summary")}
    text = [
        "# Sol maximum effort compared with Astra",
        "",
        "The three settings read the same 150 paper–gene packets and use the same frozen matcher and target cells. Each missed identity and each incomplete paper stays in the roster denominators. The previous 100 include historical Astra max runs. All three settings ran during the current experiment on the third 50.",
        "",
        "| Panel | Model and effort | Complete | Historical recall | Reference precision | Exact verified carriers | Verified carriers supplied | Supplied / identity-matched verified carriers | MAE when supplied |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for group, name in groups.items():
        for e, arm in arms.items():

            def m(field):
                return metrics[group, e, field]

            text.append(
                "| "
                + " | ".join(
                    [
                        name,
                        arm,
                        count(m("complete")),
                        count(m("historical_recall"))
                        + " ("
                        + pct(m("historical_recall"))
                        + ")",
                        pct(m("precision_vs_reference")),
                        count(m("carriers_exact_all")),
                        count(m("carriers_coverage")),
                        count(m("carriers_coverage_matched")),
                        err(m("carriers_mae_supplied")),
                    ]
                )
                + " |"
            )
    text += [
        "",
        "## Historical carrier counts",
        "",
        "These values compare carrier counts with all historical human annotation rows that contain a number. The first coverage denominator includes missed identities, while the second restricts to identities matched by the frozen scorer. Conditional MAE measures the average absolute error in people where both the historical count and the extraction are numeric. Historical values can include older zero-encoding conventions. The verified counts above use one separately source-checked target per paper.",
        "",
        "| Panel | Model and effort | Numeric / all eligible | Numeric / matched eligible | Exact / all eligible | Conditional MAE |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for group, name in groups.items():
        for e, arm in arms.items():

            def m(field):
                return metrics[group, e, "historical_carriers_" + field]

            text.append(
                "| "
                + " | ".join(
                    [
                        name,
                        arm,
                        count(m("coverage")),
                        count(m("coverage_matched")),
                        count(m("exact_all")),
                        err(m("mae_supplied")),
                    ]
                )
                + " |"
            )
    text += [
        "",
        "## Paired Sol minus Astra differences",
        "",
        "Estimates and 95% percentile intervals are in percentage points. Each of 10,000 paired replicates resamples complete papers within panel and gene, reusing their multiplicities across settings.",
        "",
        "| Panel | Reference | Historical recall | Reference precision | Verified carrier exactness |",
        "|---|---|---:|---:|---:|",
    ]
    for group, name in groups.items():
        for e in ("medium", "max"):
            text.append(
                "| "
                + " | ".join(
                    [
                        name,
                        arms[e],
                        *(
                            change(pairs[group, "sol_max", e, metric])
                            for metric in (
                                "historical_recall",
                                "precision_vs_reference",
                                "carriers_exact_all",
                            )
                        ),
                    ]
                )
                + " |"
            )
    text += [
        "",
        "## Extraction cost",
        "",
        "Estimates apply Global Standard list rates to all retained attempts with usage, including reasoning tokens in output. Fresh-cache costs price reported cache reads as 30-minute writes at each call’s input-size tier. The probe and unmetered attempts carry no amount in the extraction estimate. [Microsoft Foundry rates](https://techcommunity.microsoft.com/blog/azure-ai-foundry-blog/gpt-6-2-astra-and-gpt-6-2-sol-now-generally-available-in-microsoft-foundry/4574122) · [Sol context-tier rule](https://developers.openai.com/api/docs/models/gpt-6.2-sol)",
        "",
        "| Panel | Model and effort | Attempts | Without telemetry | Billed output tokens | Metered USD | Fresh-cache USD | No-cache USD |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for group, name in groups.items():
        for e, arm in arms.items():
            row = costs[group, e]
            text.append(
                "| "
                + " | ".join(
                    [
                        name,
                        arm,
                        row["attempts"],
                        row["unmetered_attempts"],
                        f"{int(row['output']):,}",
                        *(
                            f"{float(row[k]):,.2f}"
                            for k in ("metered_usd", "fresh_cache_usd", "no_cache_usd")
                        ),
                    ]
                )
                + " |"
            )
    text += [
        "",
        "All four genes and individual 50-paper panels appear in the machine-readable tables. [All metrics and denominators](sol_metrics.csv) · [Paired comparisons](sol_paired_deltas.csv) · [Per-paper results](sol_per_paper.csv) · [Source-checked cells](sol_verified_cells.csv) · [Costs](sol_cost_summary.csv) · [Verified response receipts](sol_score_lock.json)",
        "",
        "Run `score_sol.py` and then `render_sol_results.py` with the repository’s Python environment from its root. If the Sol run has terminal exceptions, give the scorer the path recorded under `terminal_failures` in its receipt seal.",
    ]
    (HERE / "SOL_RESULTS.md").write_text("\n".join(text) + "\n")


if __name__ == "__main__":
    main()
