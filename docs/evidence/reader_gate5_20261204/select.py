"""Freeze the Gate 5 sample: papers the reader has answered once, sent again.

    .venv/bin/python docs/evidence/reader_gate5_20261204/select.py

Takes the third panel of the 150-paper evaluation (50 papers).  The two papers
with the most reference rows are the "large catalogs"; the other 48 are put in
SHA-256 order and the first 20 kept.  A paper qualifies only when its packet on
disk still has the digest of the first request and the prompt renders to the
stored hash, so the second request is the same request.  Makes no model call.
Writes ``jobs.jsonl`` and ``selection.json`` here; a second run verifies them.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from pipeline.whole_paper_runner import prepare_jobs  # noqa: E402

SEED = "GVF-gate5-20261204"
PANEL = REPO / "docs/evidence/fulltext_cardiac_effort_20261201/all150.json"
FIRST = "validation_runs/fulltext_effort150/sol150/max"
PAPERS = 20
CATALOGS = 2


def main() -> int:
    third = [
        p for p in json.loads(PANEL.read_text())["papers"] if p["panel"] == "third"
    ]
    rows = {
        (p["gene"], p["pmid"]): len(ev.load_gold(ev.DEFAULT_GOLD, p["gene"], p["pmid"]))
        for p in third
    }
    by_size = sorted(third, key=lambda p: -rows[p["gene"], p["pmid"]])
    catalogs, rest = by_size[:CATALOGS], by_size[CATALOGS:]
    rest.sort(
        key=lambda p: hashlib.sha256(
            f"{SEED}|{p['gene']}|{p['pmid']}".encode()
        ).hexdigest()
    )
    chosen = [(p, "panel_paper") for p in rest[:PAPERS]] + [
        (p, "large_catalog") for p in catalogs
    ]

    # prepare_jobs raises when a packet's bytes differ from the first request.
    planned = {(j["gene"], j["pmid"]): j for j in prepare_jobs([p for p, _ in chosen])}
    jobs = []
    for paper, role in chosen:
        key = paper["gene"], paper["pmid"]
        plan = planned[key]
        if plan["prompt_sha256"] != paper["prompt_sha256"]:
            raise SystemExit(f"{key}: the prompt no longer renders to the stored hash")
        first = Path(FIRST) / f"{paper['pmid']}.json"
        if not (REPO / first).is_file():
            raise SystemExit(f"{key}: no first-generation result")
        jobs.append(
            {
                "gene": paper["gene"],
                "pmid": paper["pmid"],
                "role": role,
                "source": paper["source"],
                "source_sha256": paper["source_sha256"],
                "prompt_sha256": plan["prompt_sha256"],
                "input_tokens": plan["input_tokens"],
                "reference_rows": rows[key],
                "first_generation": str(first),
            }
        )

    text = "".join(json.dumps(j, sort_keys=True) + "\n" for j in jobs)
    selection = {
        "seed": SEED,
        "panel": str(PANEL.relative_to(REPO)),
        "third_panel_papers": len(third),
        "jobs": len(jobs),
        "jobs_sha256": hashlib.sha256(text.encode()).hexdigest(),
        "large_catalogs": [
            {k: j[k] for k in ("gene", "pmid", "reference_rows", "input_tokens")}
            for j in jobs
            if j["role"] == "large_catalog"
        ],
    }
    frozen = HERE / "jobs.jsonl"
    if frozen.exists():
        if frozen.read_text() != text:
            raise SystemExit("jobs.jsonl is frozen and differs from this selection")
        print("verified: jobs.jsonl matches")
    else:
        frozen.write_text(text)
        (HERE / "selection.json").write_text(json.dumps(selection, indent=2) + "\n")
    print(json.dumps(selection, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
