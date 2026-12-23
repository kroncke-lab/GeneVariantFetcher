"""List the papers that test the December 4 patient-carrier ruling.  No model call.

    .venv/bin/python docs/evidence/independent_check_20261204/select_patient_carrier_check.py

The ruling can only change a row the reader returned with no count.  A paper
is listed when its saved reading holds such a row and the adapter's own screen
calls the paper clinical (``is_nonclinical_study`` returns nothing), in three
scored sets: the 150 development papers, the Gate 3 full-text papers and the
40 papers never used before.  Four cell-based papers from the two Gate 4
samples that returned rows are added, to see that their rows stay without a
count, and the one donor-cell paper of the 150 whose patient the reference
counts.  Writes ``patient_carrier_jobs.jsonl``.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

HERE = Path(os.path.abspath(__file__)).parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from pipeline.clinical_row_carrier import is_nonclinical_study  # noqa: E402
from pipeline.whole_paper_adapter import _extract_title_from_packet  # noqa: E402
from utils.local_storage import recorded_storage_path  # noqa: E402

EVID = REPO / "docs/evidence"
COUNTS = ("carriers", "affected", "unaffected", "uncertain")
#: (set name, job list, saved readings to look at, newest last)
SETS = (
    (
        "panel150",
        EVID / "fulltext_cardiac_effort_20261201/all150.json",
        ("validation_runs/fulltext_effort150/sol150/max/{pmid}.json",),
    ),
    (
        "gate3_full_text",
        EVID / "reader_gate3_20261204/jobs.jsonl",
        ("validation_runs/reader_gate3_20261204/{gene}/{pmid}.json",),
    ),
    (
        "unused40",
        EVID / "cardiac_fulltext_improvements_20261204/oos_40.jsonl",
        (
            "validation_runs/oos40_v1_20261204/{gene}/{pmid}.json",
            "validation_runs/oos40_v2clinical_20261204/{gene}/{pmid}.json",
        ),
    ),
)
#: Cell-based papers that returned rows in the Gate 4 samples, and the donor-cell paper.
CELL_STUDIES = (
    (
        "gate4_cell_study",
        EVID / "independent_check_20261204/gate4_fresh_jobs.jsonl",
        ("30988392", "24366185", "34398210"),
    ),
    ("gate4_cell_study", EVID / "reader_gate4_20261204/jobs.jsonl", ("29305421",)),
    (
        "panel150_donor_cells",
        EVID / "fulltext_cardiac_effort_20261201/all150.json",
        ("23684427",),
    ),
)
FULL_TEXT = ("structured_body", "unstructured")


def read_jobs(path: Path) -> list[dict]:
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".jsonl":
        return [json.loads(line) for line in text.splitlines() if line.strip()]
    return json.loads(text)["papers"]


def empty_row_in_clinical_paper(job: dict, patterns: tuple[str, ...]) -> bool:
    source = recorded_storage_path(REPO / job["source"])
    text = source.read_bytes().decode("utf-8-sig", errors="replace")
    title = job.get("title") or _extract_title_from_packet(text) or ""
    for pattern in patterns:
        saved = REPO / pattern.format(gene=job["gene"], pmid=job["pmid"])
        if not saved.is_file():
            continue
        reading = json.loads(saved.read_text())
        if is_nonclinical_study(reading, text, title) is not None:
            continue
        if any(
            all(row.get(name) is None for name in COUNTS)
            for row in reading.get("variants") or []
        ):
            return True
    return False


def main() -> int:
    chosen, seen = [], set()

    def add(job: dict, why: str) -> None:
        key = job["gene"], str(job["pmid"])
        if key in seen:
            return
        seen.add(key)
        chosen.append(
            {
                "gene": job["gene"],
                "pmid": str(job["pmid"]),
                "set": why,
                "source": job["source"],
                "source_sha256": job["source_sha256"],
                "title": job.get("title", ""),
            }
        )

    for name, path, patterns in SETS:
        for job in read_jobs(path):
            job["pmid"] = str(job["pmid"])
            if name == "gate3_full_text" and job.get("group") not in FULL_TEXT:
                continue
            if empty_row_in_clinical_paper(job, patterns):
                add(job, name)
    for name, path, pmids in CELL_STUDIES:
        for job in read_jobs(path):
            if str(job["pmid"]) in pmids:
                add(job, name)

    out = HERE / "patient_carrier_jobs.jsonl"
    out.write_text("".join(json.dumps(job, sort_keys=True) + "\n" for job in chosen))
    by_set: dict[str, int] = {}
    for job in chosen:
        by_set[job["set"]] = by_set.get(job["set"], 0) + 1
    size = sum(
        recorded_storage_path(REPO / job["source"]).stat().st_size for job in chosen
    )
    print(json.dumps({"jobs": len(chosen), "by_set": by_set, "source_bytes": size}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
