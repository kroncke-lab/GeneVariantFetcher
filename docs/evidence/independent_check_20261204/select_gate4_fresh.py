"""Freeze a second Gate 4 sample of papers that should return nothing.

    .venv/bin/python docs/evidence/independent_check_20261204/select_gate4_fresh.py

The first Gate 4 sample is where the review exclusion and the ``v2_clinical``
prompt were written, so its pass says nothing about other papers.  This draws
20 review and 20 functional papers the same way (same title rules, imported
from the first selector), with a new seed, from jobs the non-clinical filter
admits, leaving out every paper already read by the reader in a gate or panel.
Papers that the filter removes are counted, not sent.  Makes no model call.
Writes ``gate4_fresh_jobs.jsonl`` and ``gate4_fresh_selection.json``; a second
run verifies them.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from pipeline.whole_paper_jobs import build_jobs, read_packet  # noqa: E402
from pipeline.whole_paper_runner import prepare_jobs  # noqa: E402

SEED = "GVF-gate4-fresh-20261204"
GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
PER_GROUP = 20
INPUT_LIMIT = 350_000
EVIDENCE = REPO / "docs/evidence"
ALREADY_READ = (
    EVIDENCE / "reader_gate3_20261204/jobs.jsonl",
    EVIDENCE / "reader_gate4_20261204/jobs.jsonl",
    EVIDENCE / "cardiac_fulltext_improvements_20261204/oos_40.jsonl",
)


def first_selector():
    path = EVIDENCE / "reader_gate4_20261204/select.py"
    spec = importlib.util.spec_from_file_location("gate4_first_select", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def order(group: str, job: dict) -> str:
    text = f"{SEED}|{group}|{job['gene']}|{job['pmid']}"
    return hashlib.sha256(text.encode()).hexdigest()


def main() -> int:
    first = first_selector()
    seen = {
        str(p["pmid"])
        for p in json.loads(
            (EVIDENCE / "fulltext_cardiac_effort_20261201/all150.json").read_text()
        )["papers"]
    }
    for path in ALREADY_READ:
        seen |= {
            str(json.loads(line)["pmid"])
            for line in path.read_text().splitlines()
            if line.strip()
        }

    built = build_jobs(REPO / "corpus", GENES, filter_non_clinical=True)
    pools: dict[str, list[dict]] = {"review": [], "functional": []}
    for job in built.jobs:
        pmid = str(job["pmid"])
        if pmid in seen or job["source_bytes"] > 800_000:
            continue
        if any(ev.load_gold(ev.DEFAULT_GOLD, gene, pmid) for gene in GENES):
            continue
        _, _, head = read_packet(REPO / job["source"])
        title, opening = first.extract_title(head), head[:5000]
        if first.REVIEW_TITLE_RE.search(title):
            if not first.CASE_OR_COHORT_RE.search(opening):
                pools["review"].append({**job, "title": title})
        elif (
            first.FUNCTIONAL_TITLE_RE.search(title)
            and not first.HUMAN_CARRIER_WORD_RE.search(opening)
            and not first.CASE_OR_COHORT_RE.search(opening)
            and not first.FERTILITY_NOISE_RE.search(title)
        ):
            pools["functional"].append({**job, "title": title})

    chosen, taken = [], set()
    for group, pool in pools.items():
        pool.sort(key=lambda job: order(group, job))
        picked = 0
        for job in pool:
            if picked == PER_GROUP:
                break
            if job["pmid"] in taken:
                continue
            plan = prepare_jobs([job], prompt_version="v2_clinical")[0]
            if plan["input_tokens"] > INPUT_LIMIT:
                continue
            taken.add(job["pmid"])
            picked += 1
            chosen.append(
                {
                    "gene": job["gene"],
                    "pmid": str(job["pmid"]),
                    "group": group,
                    "title": job["title"],
                    "source": job["source"],
                    "source_sha256": job["source_sha256"],
                    "input_tokens": plan["input_tokens"],
                }
            )
        if picked < PER_GROUP:
            raise SystemExit(f"{group}: only {picked} of {PER_GROUP} available")

    text = "".join(json.dumps(job, sort_keys=True) + "\n" for job in chosen)
    selection = {
        "seed": SEED,
        "jobs": len(chosen),
        "by_group": dict(Counter(job["group"] for job in chosen)),
        "by_gene": dict(Counter(job["gene"] for job in chosen)),
        "pools": {group: len(pool) for group, pool in pools.items()},
        "removed_by_the_non_clinical_filter": dict(
            Counter(row["reason"] for row in built.filtered)
        ),
        "input_tokens": sum(job["input_tokens"] for job in chosen),
        "jobs_sha256": hashlib.sha256(text.encode()).hexdigest(),
    }
    frozen = HERE / "gate4_fresh_jobs.jsonl"
    if frozen.exists():
        if frozen.read_text() != text:
            raise SystemExit("gate4_fresh_jobs.jsonl is frozen and differs")
        print("verified: gate4_fresh_jobs.jsonl matches")
    else:
        frozen.write_text(text)
        (HERE / "gate4_fresh_selection.json").write_text(
            json.dumps(selection, indent=2) + "\n"
        )
    print(json.dumps(selection, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
