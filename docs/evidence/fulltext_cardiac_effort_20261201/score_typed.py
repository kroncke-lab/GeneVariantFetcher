"""Score the post hoc wire-format fallback independently of the frozen primary arms."""

import csv
from pathlib import Path
import sys
from decimal import Decimal
from openai.types.responses import Response

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE.parent / "fulltext_cardiac_replication_20261130"))
from benchmarks.codex_paper_eval.structured_azure import decode
from frozen_score import locked_matcher
from meter_costs import metered
from typed_fallback import JOBS, read


def main():
    target = {
        r["pmid"]: r
        for r in csv.DictReader((HERE / "all150_targets.tsv").open(), delimiter="\t")
    }
    data = []
    with locked_matcher() as scorer:
        for kind, effort, pid in JOBS:
            d = (
                ROOT
                / "validation_runs/fulltext_effort150/typed_fallback"
                / kind
                / effort
                / pid
            )
            r = read(d / "request.json")
            gold = scorer.ev.load_gold(scorer.ev.DEFAULT_GOLD, r["gene"], pid)
            cost = Decimal(0)
            pred = None
            for cap in (32000, 96000):
                path = d / f"response-{cap}.json"
                if not path.exists():
                    continue
                raw = read(path)
                resp = Response.model_validate(raw, by_alias=True, by_name=True)
                assert resp.reasoning.effort == effort and resp.model.startswith(
                    "gpt-6.2-astra"
                )
                item = metered(
                    "typed", pid, resp.model, resp.status, "pilot", "", "", raw["usage"]
                )
                cost += Decimal(item["list_usd"])
                if resp.status == "completed":
                    pred = decode(resp.output_text, r["gene"], pid)
                    break
            if pred is None:
                raise ValueError(
                    f"Missing completed typed response {kind}/{effort}/{pid}"
                )
            s = scorer.ev.score_one(r["gene"], pid, pred, gold)
            w = scorer.score_target(pred, target[pid], gold)
            data.append(
                dict(
                    source=kind,
                    effort=effort,
                    pmid=pid,
                    returned_rows=len(pred["variants"]),
                    tp=s["tp"],
                    fp=s["fp"],
                    fn=s["fn"],
                    eligible=len(w["cells"]),
                    supplied=sum(c["value"] is not None for c in w["cells"]),
                    exact=sum(c["value"] == c["gold"] for c in w["cells"]),
                    incremental_usd=cost,
                )
            )
    with (HERE / "typed_fallback_metrics.csv").open("w") as f:
        w = csv.DictWriter(f, data[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    print(data)


if __name__ == "__main__":
    main()
