"""Reconcile planned and previously executed GVF jobs without making requests.

An inventory entry records exposure. Only a raw response, matching request and
successfully re-rendered packet count toward the comparable Sol v1 analysis.
This script never constructs a client or edits a corpus or frozen manifest.
"""

from __future__ import annotations
import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))


def key(row):
    return row["gene"], str(row["pmid"])


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def lines(path):
    with path.open() as f:
        return [json.loads(line) for line in f if line.strip()]


def unique(rows):
    d = {}
    for r in rows:
        k = key(r)
        if k in d:
            raise ValueError(f"duplicate inventory key {k}")
        d[k] = r
    return d


def write(path, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        if rows:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


def partition(dispositions, balanced, remaining):
    """Split unread exactly once, reject drift, never pool across studies by PMID."""
    d = unique(dispositions)
    a, b = unique(balanced), unique(remaining)
    if {k[1] for k in a} & {k[1] for k in b}:
        raise ValueError("publication overlap between balanced and remaining")
    if a.keys() | b.keys() != {k for k, v in d.items() if v["disposition"] == "unread"}:
        raise ValueError("unread partitions do not reconcile to inventory")
    for k, j in {**a, **b}.items():
        if (j["source"], j["source_sha256"]) != (d[k]["source"], d[k]["source_sha256"]):
            raise ValueError(f"{k} source drift")
    return {
        k: ("balanced" if k in a else "remaining" if k in b else v["disposition"])
        for k, v in d.items()
    }


def audit_one(job, file):
    """A previous name or matching path alone cannot establish reusable evidence."""
    from benchmarks.codex_paper_eval.whole_paper_azure import checked_resume
    from pipeline.reader_release import digest

    answer = json.loads(file.read_text())
    b = answer["request_binding"]
    g, m = key(job)
    if key(answer) != (g, m):
        raise ValueError("wrong_identity")
    if b["source_sha256"] != job["source_sha256"]:
        raise ValueError("different_source")
    if b["requested_model"] != "gpt-6.2-sol" or b["reasoning_effort"] != "max":
        raise ValueError("other_model_or_effort")
    if b["prompt_sha256"] != job["prompt_sha256"]:
        raise ValueError("different_render")
    log = file.parent / "receipts" / m
    if checked_resume(file, log, b, g, m, prompt_version="v1") != "resumed":
        raise ValueError("no_matching_receipt")
    matches = [
        r
        for r in log.glob("attempt-*/response.json")
        if json.loads(r.read_text()).get("id") == answer.get("response_id")
    ]
    if len(matches) != 1:
        raise ValueError("ambiguous_receipt")
    response = json.loads(matches[0].read_text())
    if response.get("usage") != answer.get("usage") or not response.get("usage"):
        raise ValueError("usage_disagreement")
    return dict(
        response=str(file),
        response_sha256=digest(file),
        raw_receipt=str(matches[0]),
        receipt_sha256=digest(matches[0]),
        model=answer["model"],
        effort=b["reasoning_effort"],
        prompt_sha256=job["prompt_sha256"],
        input_tokens=job["input_tokens"],
    )


def audit(args):
    from pipeline.whole_paper_runner import prepare_jobs
    from pipeline.reader_release import digest

    d = args.readiness
    files = [
        d / "release/dispositions.csv",
        d / "operations/balanced100_v1.jsonl",
        d / "operations/remaining410_v1.jsonl",
        args.earlier,
        args.completed,
    ]
    rows = csv_rows(files[0])
    groups = partition(rows, lines(files[1]), lines(files[2]))
    refs = unique(rows)
    # Choose before seeing correctness. Candidate priority is lexical path order,
    # not better extraction performance or a synthetic "best replicate".
    paths = defaultdict(set)
    for r in lines(args.earlier):
        k = key(r)
        if groups.get(k) == "prior_read":
            paths[k].add(Path(r["path"]))
    comparisons = defaultdict(set)
    for r in csv_rows(args.completed):
        k = key(r)
        if k not in groups:
            raise ValueError(f"{k} missing inventory row")
        comparisons[k].add(r["panel"])
        if r["panel"] in ("recovery_v1", "balanced100_v1"):
            if r["source_sha256"] != refs[k]["source_sha256"]:
                raise ValueError(f"{k} source digest changed")
            paths[k].add(Path(r["response"]))
    for k, r in refs.items():
        if groups[k] == "prior_pilot":
            g, m = k
            paths[k].add(
                args.pilot
                / f"tranche_{int(r['previous_tranche']):02}"
                / g
                / (m + ".json")
            )
    target = {"balanced", "prior_read", "prior_pilot", "recovery"}
    blocked = set(groups[k] for k in paths if groups[k] not in target)
    if blocked:
        raise ValueError(f"unexpected membership {blocked}")
    plan = unique(
        prepare_jobs(
            [r for k, r in refs.items() if groups[k] in target], prompt_version="v1"
        )
    )
    outcomes = []
    selected = []
    attempts = []
    for k, r in refs.items():
        lane = groups[k]
        eligible = []
        for f in sorted(paths[k]):
            try:
                checked = audit_one(plan[k], f)
            except (OSError, KeyError, ValueError, TypeError) as e:
                status = str(e)[:160]
            else:
                eligible.append(checked)
                status = "selected" if len(eligible) == 1 else "redundant_valid"
            attempts.append(
                dict(gene=k[0], pmid=k[1], lane=lane, response=str(f), status=status)
            )
        if eligible:
            selected.append(
                dict(
                    gene=k[0],
                    pmid=k[1],
                    lane=lane,
                    source=r["source"],
                    source_sha256=r["source_sha256"],
                    **eligible[0],
                )
            )
        if eligible:
            decision = "verified_v1"
        elif lane in target:
            decision = "unverified_v1"
        elif lane in ("control", "workshop"):
            decision = "other_protocol"
        else:
            decision = lane
        outcomes.append(
            dict(
                gene=k[0],
                pmid=k[1],
                lane=lane,
                reference_rows=r["reference_rows"],
                v1_candidates=len(paths[k]),
                valid_replicates=len(eligible),
                status=decision,
                associated_panels="|".join(sorted(comparisons[k])),
                previous_read=r["previous_read"],
                flags=r["old_or_current_flags"],
                source=r["source"],
                source_sha256=r["source_sha256"],
            )
        )
    selected_keys = unique(selected)

    def summarize(tag, items):
        return dict(
            lane=tag,
            jobs=len(items),
            publications=len({q["pmid"] for q in items}),
            reference_rows=sum(int(q["reference_rows"]) for q in items),
            verified_v1_jobs=sum(key(q) in selected_keys for q in items),
            verified_v1_pmids=len(
                {q["pmid"] for q in items if key(q) in selected_keys}
            ),
            verified_v1_reference_rows=sum(
                int(q["reference_rows"]) for q in items if key(q) in selected_keys
            ),
        )

    summary = [
        summarize(x, [r for r in outcomes if r["lane"] == x])
        for x in sorted(set(groups.values()))
    ]
    summary.append(summarize("ALL", outcomes))
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    write(out / "inventory.csv", outcomes)
    write(out / "summary.csv", summary)
    write(out / "verified_v1.csv", selected)
    write(out / "attempts.csv", attempts)
    write(
        out / "exceptions.csv", [r for r in outcomes if r["status"] == "unverified_v1"]
    )
    (out / "input_hashes.json").write_text(
        json.dumps({str(f): digest(f) for f in files + [Path(__file__)]}, indent=2)
        + "\n"
    )
    print(summary[-1], Counter(a["status"] for a in attempts).most_common(8))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--readiness", type=Path, required=True)
    p.add_argument("--earlier", type=Path, required=True)
    p.add_argument(
        "--completed",
        type=Path,
        required=True,
        help="Paired experiment source_manifest.csv",
    )
    p.add_argument("--pilot", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    os.environ["LITELLM_LOCAL_MODEL_COST_MAP"] = "True"

    def offline(event, values):
        if event in ("socket.connect", "socket.getaddrinfo"):
            raise RuntimeError(f"offline audit blocked {event}")

    sys.addaudithook(offline)
    audit(args)


if __name__ == "__main__":
    main()
