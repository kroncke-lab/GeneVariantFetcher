"""List every curated paper with article text, and what is left to read.

    .venv/bin/python docs/evidence/reader_curated_fulltext_20261204/select.py
    .venv/bin/python docs/evidence/reader_curated_fulltext_20261204/select.py --freeze

A paper is listed when the reference holds at least one row for its gene and
``build_jobs`` sends its corpus packet.  ``group`` records the body screen.
The headline is scored on ``structured_body`` and ``unstructured`` (an article
body).  A few ``abstract_or_short`` and ``access_page`` packets are sent
because a folded supplement prints variants; they are scored in a separate
lane.  Papers with no packet, or a packet with nothing to read, are the
acquisition lane and are not listed.

A paper already answered by the same request (same packet digest, same prompt
hash, Sol max) is not sent again: its saved result is recorded in
``papers.jsonl`` and scored with the rest.  ``jobs.jsonl`` holds what remains
to send.  Makes no model call.  Without ``--freeze`` it prints the summary and
writes nothing; with it, a second run verifies the frozen files.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from pipeline.whole_paper_jobs import build_jobs  # noqa: E402
from pipeline.whole_paper_runner import prepare_jobs  # noqa: E402

GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
#: Earlier Sol max runs, newest last; ``{gene}`` and ``{pmid}`` are filled in.
EARLIER = (
    ("panel150", "validation_runs/fulltext_effort150/sol150/max/{pmid}.json"),
    ("gate3", "validation_runs/reader_gate3_20261204/{gene}/{pmid}.json"),
)
INPUT_LIMIT = 350_000
SAME_REQUEST = {"requested_model": "gpt-6.2-sol", "reasoning_effort": "max"}


def earlier_answer(job: dict) -> tuple[str, str] | None:
    for name, pattern in EARLIER:
        path = REPO / pattern.format(gene=job["gene"], pmid=job["pmid"])
        if not path.is_file():
            continue
        saved = json.loads(path.read_text())
        binding = saved.get("request_binding") or {}
        if (
            saved.get("gene") == job["gene"]
            and binding.get("source_sha256") == job["source_sha256"]
            and binding.get("prompt_sha256") == job["prompt_sha256"]
            and all(binding.get(k) == v for k, v in SAME_REQUEST.items())
        ):
            return name, str(path.relative_to(REPO))
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", action="store_true")
    args = parser.parse_args()

    built = build_jobs(REPO / "corpus", GENES)
    admitted = []
    for job in built.jobs:
        rows = len(ev.load_gold(ev.DEFAULT_GOLD, job["gene"], job["pmid"]))
        if rows:
            admitted.append({**job, "reference_rows": rows})
    planned = {(j["gene"], j["pmid"]): j for j in prepare_jobs(admitted)}

    papers = []
    for job in admitted:
        plan = planned[job["gene"], job["pmid"]]
        paper = {
            "gene": job["gene"],
            "pmid": job["pmid"],
            "group": job["body_screen"],
            "reference_rows": job["reference_rows"],
            "source": job["source"],
            "source_sha256": job["source_sha256"],
            "prompt_sha256": plan["prompt_sha256"],
            "input_tokens": plan["input_tokens"],
        }
        found = earlier_answer(paper)
        paper["answered_in"], paper["result"] = found or ("this_run", None)
        papers.append(paper)
    papers.sort(key=lambda p: (p["gene"], len(p["pmid"]), p["pmid"]))

    to_send = [p for p in papers if p["answered_in"] == "this_run"]
    jobs_text = "".join(
        json.dumps(
            {k: p[k] for k in ("gene", "pmid", "source", "source_sha256")},
            sort_keys=True,
        )
        + "\n"
        for p in to_send
    )
    papers_text = "".join(json.dumps(p, sort_keys=True) + "\n" for p in papers)
    summary = {
        "curated_papers_with_article_text": len(papers),
        "reference_rows": sum(p["reference_rows"] for p in papers),
        "by_gene": dict(Counter(p["gene"] for p in papers)),
        "by_group": dict(Counter(p["group"] for p in papers)),
        "answered_in": dict(Counter(p["answered_in"] for p in papers)),
        "to_send": len(to_send),
        "to_send_input_tokens": sum(p["input_tokens"] for p in to_send),
        "to_send_over_input_limit": [
            {k: p[k] for k in ("gene", "pmid", "input_tokens", "reference_rows")}
            for p in to_send
            if p["input_tokens"] > INPUT_LIMIT
        ],
        "jobs_sha256": hashlib.sha256(jobs_text.encode()).hexdigest(),
        "papers_sha256": hashlib.sha256(papers_text.encode()).hexdigest(),
        "corpus_index_sha256": built.summary.get("index_sha256"),
    }
    print(json.dumps(summary, indent=2))
    if not args.freeze:
        return 0
    frozen = HERE / "jobs.jsonl"
    if frozen.exists():
        if (
            frozen.read_text() != jobs_text
            or (HERE / "papers.jsonl").read_text() != papers_text
        ):
            raise SystemExit("the frozen lists differ from this selection")
        print("verified: frozen lists match")
        return 0
    frozen.write_text(jobs_text)
    (HERE / "papers.jsonl").write_text(papers_text)
    (HERE / "selection.json").write_text(json.dumps(summary, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
