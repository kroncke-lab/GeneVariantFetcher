"""Explore retaining individually valid rows from completed, rejected provider responses."""

from collections import Counter
import csv
import json
from pathlib import Path
import sys
from openai.types.responses import Response

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE.parent / "fulltext_cardiac_replication_20261130"))
from frozen_score import locked_matcher
from benchmarks.codex_paper_eval.whole_paper import parse_response


def valid_rows(text, gene, pmid):
    body = text.strip()
    if body.startswith("```json\n") and body.endswith("\n```"):
        body = body[8:-4]
    content = json.loads(body)
    # Validate the envelope independently before considering any individual row.
    if not isinstance(content, dict) or not isinstance(content.get("variants"), list):
        raise ValueError("Incomplete or invalid paper envelope")
    ok = parse_response(json.dumps(dict(content, variants=[])), gene, pmid)
    errors = Counter()
    for r in content["variants"]:
        try:
            checked = parse_response(
                json.dumps({"pmid": pmid, "gene": gene, "variants": [r]}), gene, pmid
            )
        except ValueError as exc:
            errors[str(exc)] += 1
        else:
            ok["variants"].extend(checked["variants"])
    return ok, errors


def main():
    run = ROOT / "validation_runs/fulltext_effort150"
    sources = {
        r["pmid"]: r for r in json.loads((HERE / "all150.json").read_bytes())["papers"]
    }
    targets = {
        r["pmid"]: r
        for r in csv.DictReader((HERE / "all150_targets.tsv").open(), delimiter="\t")
    }
    output = []
    with locked_matcher() as scorer:
        for kind in ("previous", "third", "sol150", "trim150"):
            for path in sorted((run / kind).glob("*/receipts/*/attempt-*/error.json")):
                rpath = path.with_name("response.json")
                if not rpath.exists():
                    continue
                effort = path.parents[3].name
                pid = path.parents[1].name
                response = Response.model_validate_json(rpath.read_bytes())
                if (
                    response.status != "completed"
                    or (path.parents[3] / (pid + ".json")).exists()
                ):
                    continue
                gene = sources[pid]["gene"]
                try:
                    pred, err = valid_rows(response.output_text, gene, pid)
                except ValueError as exc:
                    pred = {"variants": []}
                    err = Counter({str(exc): 1})
                gold = scorer.ev.load_gold(scorer.ev.DEFAULT_GOLD, gene, pid)
                s = scorer.ev.score_one(gene, pid, pred, gold)
                w = scorer.score_target(pred, targets[pid], gold)
                output.append(
                    dict(
                        arm=kind,
                        effort=effort,
                        pmid=pid,
                        returned_valid_rows=len(pred["variants"]),
                        reasons=json.dumps(err, sort_keys=True),
                        historical_matches=s["tp"],
                        extras=s["fp"],
                        missed=s["fn"],
                        verified_exact=sum(c["value"] == c["gold"] for c in w["cells"]),
                        verified_eligible=len(w["cells"]),
                    )
                )
    if output:
        with (HERE / "quarantined_rows.csv").open("w") as f:
            w = csv.DictWriter(f, output[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(output)
    print(output)


if __name__ == "__main__":
    main()
