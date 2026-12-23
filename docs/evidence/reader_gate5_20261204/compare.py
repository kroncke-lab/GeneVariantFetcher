"""Compare the second reading of each Gate 5 paper with the first.  No model call.

    .venv/bin/python docs/evidence/reader_gate5_20261204/compare.py

The first reading is the saved Sol max response of the 150-paper evaluation;
the second is ``validation_runs/reader_gate5_20261204``.  Both answer the same
request: same packet digest, same prompt hash.  Writes ``repeat.json``,
``by_paper.csv`` and ``verified_cells.csv`` here.

Identity overlap of a paper is the number of variants paired one-to-one between
the two readings (maximum matching, the scorer's own equivalence) over the
number of distinct variants in either.  A verified cell is a count that a
person checked against the paper and that the first reading had exactly right.
"""

from __future__ import annotations

import csv
import json
import statistics
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402

RUN = REPO / "validation_runs/reader_gate5_20261204"
CELLS = REPO / "docs/evidence/fulltext_cardiac_effort_20261201/sol_verified_cells.csv"
FIELDS = ev.COUNT_FIELDS


def pair(first: list[dict], second: list[dict], gene: str) -> list[tuple[int, int]]:
    """Maximum one-to-one pairing of two row lists (augmenting paths)."""
    edges = [
        [
            j
            for j, b in enumerate(second)
            if ev.matches(a["variant"], b["variant"], gene)
        ]
        for a in first
    ]
    owner: dict[int, int] = {}

    def place(i: int, seen: set[int]) -> bool:
        for j in edges[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in owner or place(owner[j], seen):
                owner[j] = i
                return True
        return False

    sys.setrecursionlimit(max(sys.getrecursionlimit(), 10_000))
    for i in range(len(first)):
        place(i, set())
    return sorted((i, j) for j, i in owner.items())


def rows_of(result: dict, gene: str) -> list[dict]:
    rows, _ = ev.merge_notation_twins(list(result.get("variants") or []), gene)
    return rows


def main() -> int:
    jobs = [
        json.loads(line)
        for line in (HERE / "jobs.jsonl").read_text().splitlines()
        if line.strip()
    ]
    ledger = json.loads((RUN / "ledger.json").read_text())
    status = {(j["gene"], j["pmid"]): j for j in ledger["jobs"]}
    with CELLS.open(newline="") as fh:
        verified = [
            r
            for r in csv.DictReader(fh)
            if r["effort"] == "sol_max" and r["audit_status"] == "exact"
        ]

    papers, cell_rows = [], []
    for job in jobs:
        gene, pmid = key = job["gene"], job["pmid"]
        state = status.get(key, {})
        entry = {
            "gene": gene,
            "pmid": pmid,
            "role": job["role"],
            "run_status": state.get("status", "absent"),
            "attempts": len(state.get("attempts") or []),
            "metered_usd": state.get("metered_usd"),
        }
        saved = RUN / gene / f"{pmid}.json"
        if not saved.is_file():
            papers.append(entry)
            continue
        first_raw = json.loads((REPO / job["first_generation"]).read_text())
        second_raw = json.loads(saved.read_text())
        # The output cap is a limit on the answer, not part of the question.
        same_request = (
            "source_sha256",
            "prompt_sha256",
            "requested_model",
            "reasoning_effort",
        )
        if any(
            second_raw["request_binding"][k] != first_raw["request_binding"][k]
            for k in same_request
        ):
            entry["same_request"] = False
        first, second = rows_of(first_raw, gene), rows_of(second_raw, gene)
        pairs = pair(first, second, gene)
        union = len(first) + len(second) - len(pairs)
        same = Counter()
        compared = Counter()
        for i, j in pairs:
            for name in FIELDS:
                a, b = ev.to_int(first[i].get(name)), ev.to_int(second[j].get(name))
                if a is None and b is None:
                    continue
                compared[name] += 1
                same[name] += a == b
        gold = ev.load_gold(ev.DEFAULT_GOLD, gene, pmid)
        s1 = ev.score_one(gene, pmid, first_raw, gold)
        s2 = ev.score_one(gene, pmid, second_raw, gold)
        entry.update(
            {
                "first_rows": len(first),
                "second_rows": len(second),
                "paired": len(pairs),
                "identity_overlap": round(len(pairs) / union, 4) if union else 1.0,
                "first_only": "; ".join(
                    str(first[i]["variant"])
                    for i in range(len(first))
                    if i not in {a for a, _ in pairs}
                ),
                "second_only": "; ".join(
                    str(second[j]["variant"])
                    for j in range(len(second))
                    if j not in {b for _, b in pairs}
                ),
                "first_matched_reference": s1["tp"],
                "second_matched_reference": s2["tp"],
                "reference_rows": len(gold),
                **{f"{n}_cells_compared": compared[n] for n in FIELDS},
                **{f"{n}_cells_same": same[n] for n in FIELDS},
            }
        )
        papers.append(entry)
        for cell in verified:
            if (cell["gene"], cell["pmid"]) != key:
                continue
            hits = [
                r for r in second if ev.matches(r["variant"], cell["variant"], gene)
            ]
            value = ev.to_int(hits[0].get(cell["field"])) if hits else None
            cell_rows.append(
                {
                    "gene": gene,
                    "pmid": pmid,
                    "variant": cell["variant"],
                    "field": cell["field"],
                    "verified_value": cell["gold"],
                    "second_value": value,
                    "second_reading": "unchanged"
                    if value is not None and value == ev.to_int(cell["gold"])
                    else "variant_absent"
                    if not hits
                    else "withheld"
                    if value is None
                    else "changed",
                }
            )

    answered = [p for p in papers if "identity_overlap" in p]
    overlaps = [p["identity_overlap"] for p in answered]
    unchanged = sum(c["second_reading"] == "unchanged" for c in cell_rows)
    cells = {
        name: {
            "compared": sum(p[f"{name}_cells_compared"] for p in answered),
            "same": sum(p[f"{name}_cells_same"] for p in answered),
        }
        for name in FIELDS
    }
    report = {
        "jobs": len(jobs),
        "valid_second_readings": len(answered),
        "not_answered": [
            {k: p[k] for k in ("gene", "pmid", "role", "run_status")}
            for p in papers
            if "identity_overlap" not in p
        ],
        "valid_on_first_attempt": sum(p["attempts"] == 1 for p in answered),
        "different_request": [
            (p["gene"], p["pmid"]) for p in answered if p.get("same_request") is False
        ],
        "identity_overlap": {
            "median": statistics.median(overlaps) if overlaps else None,
            "minimum": min(overlaps) if overlaps else None,
            "papers_identical": sum(o == 1.0 for o in overlaps),
            "papers_below_0.90": sum(o < 0.90 for o in overlaps),
            "pooled": round(
                sum(p["paired"] for p in answered)
                / (
                    sum(
                        p["first_rows"] + p["second_rows"] - p["paired"]
                        for p in answered
                    )
                    or 1
                ),
                4,
            ),
        },
        "matched_reference_rows": {
            "first": sum(p["first_matched_reference"] for p in answered),
            "second": sum(p["second_matched_reference"] for p in answered),
            "reference_rows": sum(p["reference_rows"] for p in answered),
        },
        "counts_on_paired_variants": cells,
        "verified_cells": {
            "exact_in_first_reading": len(cell_rows),
            "unchanged": unchanged,
            "share_unchanged": round(unchanged / len(cell_rows), 4)
            if cell_rows
            else None,
            "by_outcome": dict(Counter(c["second_reading"] for c in cell_rows)),
        },
        "run": {
            "state": ledger["state"],
            "metered_usd": ledger["metered_usd"],
            "ceiling_usd": ledger["ceiling_usd"],
            "status_counts": dict(Counter(j["status"] for j in ledger["jobs"])),
        },
    }
    (HERE / "repeat.json").write_text(json.dumps(report, indent=2) + "\n")
    columns = sorted(
        {k for p in papers for k in p},
        key=lambda k: (k not in ("gene", "pmid", "role"), k),
    )
    with (HERE / "by_paper.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns)
        writer.writeheader()
        writer.writerows(papers)
    with (HERE / "verified_cells.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "gene",
                "pmid",
                "variant",
                "field",
                "verified_value",
                "second_value",
                "second_reading",
            ],
        )
        writer.writeheader()
        writer.writerows(cell_rows)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
