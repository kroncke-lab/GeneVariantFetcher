"""Gate 1: how many reference rows the reader job list reaches.

    .venv/bin/python scripts/build_reader_jobs.py \\
        --genes KCNH2 KCNQ1 RYR2 SCN5A --output validation_runs/reader_scale/jobs
    .venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/gate1_admission.py

Reads the job and acquisition lists and the four cardiac reference files. It
makes no model call and never feeds a reference into the job list: the builder
is run first and this script only counts. Writes ``gate1_admission.json``
beside this file.
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
PASS_SHARE = 0.89
# Body-screen labels of the 2026-12-01 audit, in the builder's vocabulary.
AUDIT_LABELS = {
    "structured_body_candidate": "structured_body",
    "review_unstructured": "unstructured",
    "review_abstract_or_short": "abstract_or_short",
    "review_access": "access_page",
}


def lines(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines()]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--jobs", type=Path, default=REPO / "validation_runs/reader_scale/jobs"
    )
    parser.add_argument(
        "--audit",
        type=Path,
        default=REPO / "tmp/effort_20261201_screen/cardiac_source_queue.audit.csv",
        help="Earlier screen audit, compared when present.",
    )
    args = parser.parse_args()

    reference: Counter = Counter()
    for gene in GENES:
        path = (
            REPO
            / f"gene_variant_fetcher_gold_standard/normalized/{gene}_recall_input.csv"
        )
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                reference[(gene, str(row["pmid"]))] += 1
    total = sum(reference.values())

    jobs = lines(args.jobs / "jobs.jsonl")
    waiting = lines(args.jobs / "acquisition.jsonl")
    sent = {(j["gene"], j["pmid"]) for j in jobs}
    if len(sent) != len(jobs):
        raise ValueError("A gene and PMID appears twice in the job list")

    def reach(rows: list[dict], key: str) -> list[dict]:
        groups: dict = defaultdict(Counter)
        for row in rows:
            pair = (row["gene"], row["pmid"])
            group = groups[row[key]]
            group["papers"] += 1
            group["reference_papers"] += pair in reference
            group["reference_rows"] += reference.get(pair, 0)
        return [
            {
                key: name,
                **dict(values),
                "share_of_reference_rows": round(values["reference_rows"] / total, 4),
            }
            for name, values in sorted(
                groups.items(), key=lambda item: -item[1]["reference_rows"]
            )
        ]

    reached = sum(reference.get(pair, 0) for pair in sent)
    # A paper sent with an incomplete supplement is in both lists.
    held = [w for w in waiting if (w["gene"], w["pmid"]) not in sent]
    listed = sent | {(w["gene"], w["pmid"]) for w in held}
    report = {
        "reference_rows": total,
        "reference_papers": len(reference),
        "jobs": len(jobs),
        "reference_rows_in_jobs": reached,
        "share_of_reference_rows_in_jobs": round(reached / total, 4),
        "pass_share": PASS_SHARE,
        "passes": reached / total >= PASS_SHARE,
        "reference_papers_in_jobs": sum(pair in sent for pair in reference),
        "jobs_without_a_reference_row": sum(pair not in reference for pair in sent),
        "jobs_by_gene": reach(jobs, "gene"),
        "jobs_by_body_screen": reach(jobs, "body_screen"),
        "not_sent_by_reason": reach(held, "reason"),
        "reference_rows_with_no_corpus_folder": sum(
            rows for pair, rows in reference.items() if pair not in listed
        ),
    }
    if args.audit.is_file():
        with args.audit.open(newline="") as handle:
            audit = {(r["gene"], r["pmid"]): r for r in csv.DictReader(handle)}
        compared = [j for j in jobs if (j["gene"], j["pmid"]) in audit]
        same_packet = [
            j
            for j in compared
            if audit[j["gene"], j["pmid"]]["sha256"] == j["source_sha256"]
        ]
        report["against_the_earlier_screen"] = {
            "jobs_also_in_audit": len(compared),
            "same_packet_bytes": len(same_packet),
            "same_body_screen_label": sum(
                AUDIT_LABELS.get(audit[j["gene"], j["pmid"]]["screen"])
                == j["body_screen"]
                for j in same_packet
            ),
            "earlier_queue_jobs": sum(
                r["screen"] == "structured_body_candidate"
                or r["panel_body_verified"] == "True"
                for r in audit.values()
            ),
        }
    text = json.dumps(report, indent=2) + "\n"
    (HERE / "gate1_admission.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
