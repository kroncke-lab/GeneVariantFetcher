"""Score the sealed paired caption/image pilot with the historical matcher and published rates."""

import csv
from decimal import Decimal
import json
import sys

from figure_pilot import HERE, ROOT, OUT, read, sha

sys.path.insert(0, str(HERE.parent / "fulltext_cardiac_replication_20261130"))
from frozen_score import locked_matcher
from meter_costs import metered


def usd(path, pmid):
    if not path.is_file():
        return None
    response = read(path)
    if response.get("usage") is None:
        return None
    item = metered(
        "figure",
        pmid,
        "gpt-6.2-astra",
        response["status"],
        "pilot",
        sha(path.read_bytes()),
        response["id"],
        response["usage"],
    )
    amount = Decimal(item["list_usd"])
    if "sol" in response["model"]:
        amount /= 4
    return amount


def save_table(name, rows):
    with (HERE / name).open("w") as f:
        wr = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def main():
    subjects = read(HERE / "figure_selection.json")["papers"]
    with (HERE / "all150_targets.tsv").open() as f:
        targets = {r["pmid"]: r for r in csv.DictReader(f, delimiter="\t")}
    paper_rows = []
    cells = []
    records = []
    with locked_matcher() as scorer:
        for subject in subjects:
            p = subject["pmid"]
            gene = subject["gene"]
            key = dict(
                gene=gene, pmid=p, figure=subject["label"], category=subject["category"]
            )
            receipt = {}
            for arm in ("selector", "caption", "image"):
                d = OUT / arm / p
                req = read(d / "request.json")
                assert req["source_sha256"] == subject["source_sha256"]
                if arm == "image":
                    assert req["image_sha256"] == subject["image_sha256"]
                receipt[arm] = req
                rec = d / "response.json"
                price = usd(rec, p)
                if not rec.exists():
                    raise ValueError(f"{p}/{arm}: no provider response")
                result = d / "parsed.json"
                records.append(
                    dict(
                        **key,
                        arm=arm,
                        response_file=str(rec.relative_to(ROOT)),
                        response_sha256=sha(rec.read_bytes()),
                        parsed_sha256=sha(result.read_bytes())
                        if result.exists()
                        else "",
                        usd=price,
                    )
                )
            assert (
                receipt["caption"]["prompt_sha256"] == receipt["image"]["prompt_sha256"]
            )
            selector = read(OUT / "selector" / p / "parsed.json")
            deterministic = subject["category"] == "family"
            decision = bool(selector["request"]) or deterministic
            gold = scorer.ev.load_gold(scorer.ev.DEFAULT_GOLD, gene, p)
            for arm in ("caption", "image"):
                path = OUT / arm / p / "parsed.json"
                pred = read(path) if path.exists() else {"variants": []}
                ev = scorer.ev.score_one(gene, p, pred, gold)
                target = scorer.score_target(pred, targets[p], gold)
                counts = target["cells"]
                by_value = [c for c in counts if c["value"] is not None]
                paper_rows.append(
                    dict(
                        **key,
                        arm=arm,
                        complete=int(path.exists()),
                        model_requested=int(selector["request"]),
                        hybrid_open=int(decision),
                        tp=ev["tp"],
                        fp=ev["fp"],
                        fn=ev["fn"],
                        exact=sum(c["value"] == c["gold"] for c in counts),
                        supplied=len(by_value),
                        eligible=len(counts),
                        absolute_error=sum(
                            abs(c["gold"] - c["value"]) for c in by_value
                        ),
                        request_reason=selector["question"],
                    )
                )
                for c in counts:
                    cells.append(
                        dict(
                            **key,
                            arm=arm,
                            field=c["field"],
                            gold=c["gold"],
                            value=c["value"],
                            status=c["status"],
                        )
                    )
    save_table("figure_paper_metrics.csv", paper_rows)
    save_table("figure_cells.csv", cells)
    save_table("figure_receipts.csv", records)
    stats = {}
    for method in ("caption", "image", "model_only", "hybrid"):
        chosen = [
            r
            for r in paper_rows
            if r["arm"]
            == (
                method
                if method in ("caption", "image")
                else "image"
                if r["model_requested" if method == "model_only" else "hybrid_open"]
                else "caption"
            )
        ]
        stats[method] = {
            k: sum(r[k] for r in chosen)
            for k in (
                "complete",
                "tp",
                "fp",
                "fn",
                "exact",
                "supplied",
                "eligible",
                "absolute_error",
            )
        }
        s = stats[method]
        s.update(
            recall=s["tp"] / (s["tp"] + s["fn"]),
            precision=s["tp"] / (s["tp"] + s["fp"]),
            mae=s["absolute_error"] / s["supplied"] if s["supplied"] else None,
            opened=sum(r["arm"] == "image" for r in chosen),
        )
        ids = {(r["pmid"], r["arm"]) for r in chosen}
        s["known_usd"] = float(
            sum(
                (
                    r["usd"]
                    for r in records
                    if (r["pmid"], r["arm"]) in ids
                    or method in ("model_only", "hybrid")
                    and r["arm"] == "selector"
                ),
                Decimal(0),
            )
        )
    stats["selector_usd"] = float(
        sum(r["usd"] for r in records if r["arm"] == "selector")
    )
    stats["experiment_usd"] = float(sum(r["usd"] for r in records))
    (HERE / "figure_summary.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
