"""Cross-check the two independently sealed score sets and their reports."""

from collections import Counter, defaultdict
from decimal import Decimal
import json
from pathlib import Path

from score_efforts import HERE, file_ref, read, table


def main():
    astra = table(HERE / "reader_receipts.csv")
    sol = table(HERE / "sol_reader_receipts.csv")
    joint = [("astra_" + r["effort"], r) for r in astra] + [("sol_max", r) for r in sol]
    arms = ("astra_low", "astra_medium", "astra_max", "sol_max")
    paper_ids = {r["pmid"] for r in sol}
    assert len(paper_ids) == 150 and len(joint) == 600
    assert {(a, r["pmid"]) for a, r in joint} == {
        (a, k) for a in arms for k in paper_ids
    }
    bindings = defaultdict(set)
    for _, r in joint:
        assert r["completed"] in ("0", "1")
        assert bool(r["prediction_sha256"]) == bool(int(r["completed"]))
        assert bool(r["response_sha256"]) == bool(int(r["completed"]))
        bindings[r["pmid"]].add((r["gene"], r["source_sha256"], r["prompt_sha256"]))
    assert all(len(x) == 1 for x in bindings.values())
    attempts = [
        ("astra_" + r["effort"], r) for r in table(HERE / "cost_attempts.csv")
    ] + [("sol_max", r) for r in table(HERE / "sol_cost_attempts.csv")]
    assert len({r["request_key"] for _, r in attempts}) == len(attempts)
    attempts_by_key = Counter((a, r["pmid"]) for a, r in attempts)
    assert attempts_by_key == {(a, r["pmid"]): int(r["attempts"]) for a, r in joint}
    selected = Counter((a, r["pmid"]) for a, r in attempts if r["mode"] == "selected")
    assert all(selected[a, r["pmid"]] == int(r["completed"]) for a, r in joint)
    results = {}
    files = []
    for suffix in (
        "metrics",
        "cost_summary",
        "per_paper",
        "cost_per_paper",
        "verified_cells",
        "failure_census",
    ):
        first = HERE / (suffix + ".csv")
        second = HERE / ("sol_" + suffix + ".csv")
        files.extend([first, second])

        # Independent Sol analysis regenerates Astra comparators from the saved raw scores.
        # Identical reported tokens, paper rows, cells, and intervals must survive the rejoin.
        def shared(path):
            return [r for r in table(path) if r["effort"] in ("medium", "max")]

        assert shared(first) == shared(second), suffix
    for arm in arms:
        effort = arm.removeprefix("astra_")
        pre = "sol_" if arm == "sol_max" else ""
        papers = [
            r for r in table(HERE / (pre + "per_paper.csv")) if r["effort"] == effort
        ]
        cells = [
            r
            for r in table(HERE / (pre + "verified_cells.csv"))
            if r["effort"] == effort
        ]
        price = next(
            r
            for r in table(HERE / (pre + "cost_summary.csv"))
            if r["group"] == "pooled150" and r["effort"] == effort
        )
        calls = [r for a, r in attempts if a == arm]
        assert len(papers) == 150 and len(cells) == 233
        assert Counter(r["field"] for r in cells) == {
            "carriers": 139,
            "affected": 80,
            "unaffected": 14,
        }
        assert sum(int(r["historical_gold"]) for r in papers) == 1269
        assert sum(int(r["tp"]) + int(r["fn"]) for r in papers) == 1269
        assert sum(int(r["verified_exact"]) for r in papers) == sum(
            r["audit_status"] == "exact" for r in cells
        )
        assert len(calls) == int(price["attempts"])
        assert sum(not c["metered_usd"] for c in calls) == int(
            price["unmetered_attempts"]
        )
        for f in ("metered_usd", "fresh_cache_usd", "no_cache_usd"):
            assert sum(Decimal(c[f]) for c in calls if c[f]) == Decimal(price[f])
        results[arm] = {
            "assigned_papers": len(papers),
            "completed": sum(int(r["complete"]) for r in papers),
            "historical_identities": 1269,
            "matched": sum(int(r["tp"]) for r in papers),
            "extra_vs_reference": sum(int(r["fp"]) for r in papers),
            "source_verified_cells": len(cells),
            "exact_source_verified_cells": sum(
                r["audit_status"] == "exact" for r in cells
            ),
            "physical_extraction_attempts": len(calls),
            "attempts_without_telemetry": int(price["unmetered_attempts"]),
            **{
                field: price[field]
                for field in ("metered_usd", "fresh_cache_usd", "no_cache_usd")
            },
        }
    for seal in ("score_lock.json", "sol_score_lock.json"):
        obj = read(HERE / seal)
        for entry in obj["scores"]:
            for k in ("score", "lock"):
                ref = entry[k]
                assert file_ref(HERE.parents[2] / ref["path"]) == ref
        files.append(HERE / seal)
    for name in (
        "paired_deltas.csv",
        "sol_paired_deltas.csv",
        "EFFORT_RESULTS.md",
        "SOL_RESULTS.md",
        "summarize_efforts.py",
        "score_efforts.py",
        "score_sol.py",
        "render_effort_results.py",
        "render_sol_results.py",
    ):
        files.append(HERE / name)
    out = {
        "assignments": 600,
        "distinct_pmids": len(paper_ids),
        "papers_with_identical_source_and_prompt_across_all_four": len(bindings),
        "distinct_physical_attempts": len(attempts),
        "arms": results,
        "shared_astra_comparators_regenerated_identically": True,
        "bootstrap_replicates_per_estimand": 10000,
        "artifacts": [file_ref(p) for p in files + [Path(__file__).resolve()]],
    }
    path = HERE / "joint_validation.json"
    serialized = json.dumps(out, ensure_ascii=False, indent=2) + "\n"
    if path.exists() and path.read_text() != serialized:
        raise ValueError("The previously sealed cross-check changed")
    path.write_text(serialized)
    print(
        f"Verified {len(joint)} assignments, {len(attempts)} distinct physical extraction attempts and four source-identical readers."
    )


if __name__ == "__main__":
    main()
