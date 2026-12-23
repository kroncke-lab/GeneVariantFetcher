"""Separate an intact frozen v1 plan into a new, publication-disjoint queue and a hold list. No sending."""

from __future__ import annotations
import argparse
import json
import sys
import os
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    os.environ["LITELLM_LOCAL_MODEL_COST_MAP"] = "True"

    def offline(event, args):
        if event in ("socket.getaddrinfo", "socket.connect"):
            raise RuntimeError("plan preparation must stay offline")

    sys.addaudithook(offline)

from scripts import audit_reader_inventory as inv, reader_source_screen as screen
from pipeline.reader_release import digest, release_path, verify_release
from pipeline.whole_paper_runner import prepare_jobs, worst_case, FIRST_CAP
from scripts.freeze_reader_jobs import freeze, DEFAULT_RATES


def split(jobs, observations):
    full = inv.unique(jobs)
    audited = inv.unique(observations)
    if set(full) != set(audited) or not full:
        raise ValueError("screen must cover every original job exactly once")
    excluded = set()
    for k, r in audited.items():
        j = full[k]
        if (
            j["source"] != r["source"]
            or j["source_sha256"] != r["source_sha256"]
            or j["source_sha256"] != r["observed_sha256"]
        ):
            raise ValueError(f"unaligned packet {k}")
        if r["action"] not in {"pass", "review", "hold"}:
            raise ValueError(f"invalid screen action {k}")
        if r["action"] != "pass":
            excluded.add(k[1])
    ready = []
    review = []
    for k, j in full.items():
        if k[1] in excluded:
            review.append(
                dict(
                    **audited[k],
                    hold_reason=audited[k]["reason"] or "other_gene_same_publication",
                )
            )
        else:
            ready.append(j)
    return ready, review


def run(args):
    original = inv.lines(args.manifest)
    plan = prepare_jobs(original, prompt_version="v1")
    params = dict(
        model="gpt-6.2-sol",
        effort="max",
        prompt_version="v1",
        max_input_tokens=350000,
        rates_sha256=digest(DEFAULT_RATES),
    )
    verify_release(args.manifest, plan, params, require=True)
    inputs = json.loads(release_path(args.manifest).read_text())["dependencies"]
    prices = inv.unique(inv.csv_rows(args.pricing))
    observed = inv.csv_rows(args.screen)
    ready, review = split(original, observed)
    for r in observed:
        text = Path(r["source"]).read_bytes().decode("utf-8", "replace")
        decision = screen.screen_packet(text)
        if decision["action"] != r["action"] or decision["reason"] != r["reason"]:
            raise ValueError(f"Re-screen disagrees at {inv.key(r)}")
    dest = args.output
    dest.mkdir(parents=True, exist_ok=False)
    for f in [
        Path(__file__).relative_to(Path(__file__).resolve().parents[1])
        if Path(__file__).is_absolute()
        else Path(__file__),
        Path("scripts/audit_reader_inventory.py"),
        Path("scripts/reader_source_screen.py"),
        args.manifest,
        release_path(args.manifest),
        args.screen,
        args.pricing,
    ]:
        if f.is_absolute() or ".." in f.parts:
            raise ValueError("Only repo-relative release paths are supported")
        inputs[str(f)] = digest(f)
    if ready:
        new = dest / "screened_v1.jsonl"
        with new.open("x") as f:
            for r in ready:
                f.write(json.dumps(r) + "\n")
        freeze(new, "v1", inputs)
        verify_release(
            new, prepare_jobs(ready, prompt_version="v1"), params, require=True
        )
    inv.write(dest / "holds.csv", review)
    rows = []
    rates = json.loads(DEFAULT_RATES.read_text())
    index = inv.unique(plan)
    checked = inv.unique(observed)
    for status, group in [("screened", ready), ("review", review), ("full", original)]:
        keys = [inv.key(r) for r in group]
        if any(int(prices[k]["tokens"]) != index[k]["input_tokens"] for k in keys):
            raise ValueError("Pricing requires re-estimation for changed inputs")
        rows.append(
            dict(
                status=status,
                jobs=len(group),
                papers=len({k[1] for k in keys}),
                reference_rows=sum(int(checked[k]["reference_rows"]) for k in keys),
                projection_usd=round(
                    sum(float(prices[k]["point_usd"]) for k in keys), 4
                ),
                cache_scenario_usd=round(
                    sum(
                        float(prices[k]["point_usd_cache_write_pricing"]) for k in keys
                    ),
                    4,
                ),
                first_attempt_bound_usd=round(
                    sum(
                        worst_case(index[k]["input_tokens"], FIRST_CAP, rates)
                        for k in keys
                    ),
                    4,
                ),
            )
        )
    inv.write(dest / "cost.csv", rows)
    print(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("manifest", "screen", "pricing", "output"):
        p.add_argument("--" + arg, type=Path, required=True)
    run(p.parse_args())
