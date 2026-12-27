"""Score heterogeneous Sol v1 archives selected by audit_reader_inventory.py.

Usage costs in these outputs correspond to the accepted responses only. The
original ledgers, not this reanalysis, account for retries and booked charges.
"""

from __future__ import annotations
import argparse
from pathlib import Path
import os
import sys
import json
from collections import Counter

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    os.environ.update(
        GVF_DISABLE_GOLD_DERIVED_ALIASES="1", LITELLM_LOCAL_MODEL_COST_MAP="True"
    )

    def offline(event, args):
        if event in {"socket.connect", "socket.getaddrinfo"}:
            raise RuntimeError(f"blocked {event}")

    sys.addaudithook(offline)

from utils.carrier_holdout import held_out
from scripts import audit_reader_inventory as inv
from scripts import score_reader_jobs as scorer
from scripts.freeze_reader_jobs import dependencies
from pipeline.reader_release import digest
from pipeline import whole_paper_runner as runner


def score(inventory, out, control_carriers_only=True):
    selected = inventory / "verified_v1.csv"
    census = inventory / "inventory.csv"
    jobs = inv.unique(inv.csv_rows(selected))
    data = inv.unique(inv.csv_rows(census))
    scorer.require(
        jobs
        and set(jobs) == {k for k, r in data.items() if r["status"] == "verified_v1"},
        "Selection differs from verified inventory",
    )
    # Verify the inventory first, then take the development subset before reading replies.
    jobs = {k: v for k, v in jobs.items() if not held_out(k[1])}
    scorer.require(jobs, "No development jobs remain")
    rates = scorer.read(scorer.DEFAULT_RATES)
    files = dependencies([])
    for f in (
        Path(__file__),
        Path(inv.__file__),
        Path(scorer.__file__),
        selected,
        census,
        scorer.DEFAULT_RATES,
        inventory / "input_hashes.json",
    ):
        files[str(f)] = digest(f)
    for k, h in scorer.read(inventory / "input_hashes.json").items():
        scorer.require(digest(Path(k)) == h, f"Inventory input changed: {k}")
    plan = runner.prepare_jobs(jobs.values(), prompt_version="v1")
    raw = {}
    meter = []
    for j in plan:
        g, m = k = inv.key(j)
        record = jobs[k]
        lane = record["lane"]
        scorer.require(
            all(record[f] == data[k][f] for f in ("source", "source_sha256", "lane")),
            f"Inventory changed {k}",
        )
        original = Path(record["response"])
        audit = inv.audit_one(j, original)
        scorer.require(
            all(record[f] == str(val) for f, val in audit.items()),
            f"Receipt changed {k}",
        )
        raw[k] = scorer.read(original)
        req = Path(audit["raw_receipt"]).parent / "request.json"
        files.update(
            {
                str(original): audit["response_sha256"],
                audit["raw_receipt"]: audit["receipt_sha256"],
                str(req): digest(req),
                j["source"]: j["source_sha256"],
            }
        )
        accepted = runner.list_price(raw[k]["usage"], rates)
        meter.append(
            dict(
                run="archive_v1",
                group=lane,
                gene=g,
                pmid=m,
                status="complete",
                cost=accepted,
                model=audit["model"],
                effort=audit["effort"],
                prompt="v1",
                source=j["source"],
                source_sha256=j["source_sha256"],
                prompt_sha256=j["prompt_sha256"],
            )
        )
    out.mkdir(parents=True, exist_ok=False)
    inv.write(out / "jobs.csv", meter)
    # Do not let aliases discovered in later panels change an earlier panel's
    # database identities. Combine exported rows only, never pooled SQLite IDs.
    grouped = {m["group"] for m in meter}
    for lane in sorted(grouped):
        print(f"Checking {lane}", flush=True)
        part = out / lane
        part.mkdir()
        local = [m for m in meter if m["group"] == lane]
        keys = set(map(inv.key, local))
        files.update(
            scorer.score_jobs(
                [j for j in plan if inv.key(j) in keys],
                {k: raw[k] for k in keys},
                local,
                part,
                control_carriers_only=control_carriers_only,
            )
        )
    for table in ("aggregate", "by_gene", "by_paper", "reference_rows", "extras"):
        inv.write(
            out / (table + ".csv"),
            [
                r
                for lane in sorted(grouped)
                for r in inv.csv_rows(out / lane / (table + ".csv"))
            ],
        )
    papers = inv.csv_rows(out / "by_paper.csv")
    n = Counter()
    drift = []
    for r in papers:
        k = inv.key(r)
        scorer.require(r["group"] == data[k]["lane"], f"Wrong lane {k}")
        n[(k, r["stage"])] += 1
        if (
            int(r["reference"]) != int(data[k]["reference_rows"])
            and r["stage"] == "trusted"
        ):
            drift.append(
                dict(
                    gene=k[0],
                    pmid=k[1],
                    planned=data[k]["reference_rows"],
                    matched_universe=r["reference"],
                )
            )
    scorer.require(
        n == Counter((k, s) for k in jobs for s in ("raw", "db_all", "trusted")),
        "Incomplete or duplicate scores",
    )
    if drift:
        inv.write(out / "reference_scope_differences.csv", drift)
    summary = dict(
        evaluation_scope="development_excluding_cardiac_v1",
        jobs=len(plan),
        pmids=len({j["pmid"] for j in plan}),
        model="gpt-6.2-sol",
        effort="max",
        prompt_version="v1",
        databases="independent per lane and gene",
        reanalysis_cost_usd=0,
        reference_scope_differences=len(drift),
        accepted_responses_only_list_usd=round(sum(m["cost"] for m in meter), 6),
        control_policy="control_carriers_only"
        if control_carriers_only
        else "original_projection",
    )
    scorer.dump(out / "operations.json", summary)
    scorer.dump(out / "input_hashes.json", files)
    print(summary)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inventory", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument(
        "--original-projection",
        action="store_true",
        help="Recreate the historical clinical control projection for comparison",
    )
    args = p.parse_args()
    score(args.inventory, args.output, not args.original_projection)
