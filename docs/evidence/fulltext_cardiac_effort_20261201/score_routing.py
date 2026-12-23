"""Replay two source- or validation-driven decisions on sealed per-paper predictions."""

import csv
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def main():
    all_predictions = {(r["pmid"], r["effort"]): r for r in rows("per_paper.csv")}
    cells = {
        (r["pmid"], r["effort"]): r
        for r in rows("verified_cells.csv")
        if r["field"] == "carriers"
    }
    sources = rows("source_panels.csv")
    assert len(all_predictions) == 450 and len(sources) == 150
    outcomes = []
    for rule in ("source_complexity", "medium_on_invalid_low", "max_on_invalid_medium"):
        for s in sources:
            pid = s["pmid"]
            if rule == "source_complexity":
                difficult = (
                    int(s["source_bytes"]) >= 200000
                    or int(s["packet_pipe_table_blocks"]) >= 5
                )
                effort = "max" if difficult else "low"
                billed = [effort]
            else:
                first, fallback = (
                    ("low", "medium")
                    if rule == "medium_on_invalid_low"
                    else ("medium", "max")
                )
                retry = all_predictions[pid, first]["complete"] == "0"
                effort = fallback if retry else first
                billed = [first, fallback] if retry else [first]
            result = all_predictions[pid, effort]
            cell = cells.get((pid, effort), {})
            val = cell.get("value", "")
            outcomes.append(
                dict(
                    rule=rule,
                    panel=s["panel"],
                    pmid=pid,
                    effort=effort,
                    complete=int(result["complete"]),
                    tp=int(result["tp"]),
                    fp=int(result["fp"]),
                    fn=int(result["fn"]),
                    carrier_eligible=int(bool(cell)),
                    carrier_supplied=int(val != ""),
                    carrier_exact=int(val != "" and int(val) == int(cell["gold"])),
                    carrier_ae=int(cell.get("absolute_error") or 0),
                    observed_usd=sum(
                        Decimal(all_predictions[pid, e]["metered_usd"]) for e in billed
                    ),
                    fresh_usd=sum(
                        Decimal(all_predictions[pid, e]["fresh_cache_usd"])
                        for e in billed
                    ),
                )
            )
    with (HERE / "routing_metrics.csv").open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            "rule group n fallback_or_max_routed complete tp fp fn recall precision carrier_exact carrier_eligible carrier_supplied carrier_mae metered_usd fresh_cache_usd".split()
        )
        for rule in sorted({r["rule"] for r in outcomes}):
            for key, panels in {
                "prior100": {"first", "second"},
                "third50": {"third"},
                "all150": {"first", "second", "third"},
            }.items():
                sub = [
                    r for r in outcomes if r["rule"] == rule and r["panel"] in panels
                ]

                def total(k):
                    return sum(r[k] for r in sub)

                tp, fp, fn = map(total, ("tp", "fp", "fn"))
                writer.writerow(
                    [
                        rule,
                        key,
                        len(sub),
                        sum(
                            r["effort"]
                            == ("medium" if rule == "medium_on_invalid_low" else "max")
                            for r in sub
                        ),
                        total("complete"),
                        tp,
                        fp,
                        fn,
                        tp / (tp + fn),
                        tp / (tp + fp),
                        total("carrier_exact"),
                        total("carrier_eligible"),
                        total("carrier_supplied"),
                        total("carrier_ae") / total("carrier_supplied"),
                        total("observed_usd"),
                        total("fresh_usd"),
                    ]
                )


if __name__ == "__main__":
    main()
