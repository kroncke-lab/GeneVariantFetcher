"""Count what the second Gate 4 sample returned.  No model call.

    .venv/bin/python docs/evidence/independent_check_20261204/score_gate4_fresh.py

Each saved ``v2_clinical`` reading goes through the adapter, the SQLite load,
VariantFeatures and the trust gate, as in the first Gate 4 audit.  Writes
``gate4_fresh.json`` and ``gate4_fresh_rows.csv`` (every returned row with its
quote, for a person to judge).
"""

from __future__ import annotations

import csv
import json
import os
import shutil
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from pipeline.whole_paper_adapter import (  # noqa: E402
    adapt_whole_paper_result,
    load_and_gate_gene,
)
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402

RUN = REPO / "validation_runs/gate4_fresh_v2clinical_20261204"
WORK = REPO / "tmp/working/verify_gemini_20261204/gate4_fresh_score"
COUNTS = ("carriers", "affected", "unaffected")


def main() -> int:
    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise SystemExit("VariantFeatures DB not found")
    jobs = [
        json.loads(line)
        for line in (HERE / "gate4_fresh_jobs.jsonl").read_text().splitlines()
        if line.strip()
    ]
    ledger = json.loads((RUN / "ledger.json").read_text())
    if WORK.exists():
        shutil.rmtree(WORK)

    raw, docs = {}, defaultdict(list)
    for job in jobs:
        key = job["gene"], job["pmid"]
        saved = RUN / job["gene"] / f"{job['pmid']}.json"
        if not saved.is_file():
            continue
        raw[key] = json.loads(saved.read_text())
        doc, _ = adapt_whole_paper_result(raw[key], source_path=REPO / job["source"])
        docs[job["gene"]].append(doc)
    trusted = {}
    for gene, gene_docs in sorted(docs.items()):
        gated = load_and_gate_gene(gene, gene_docs, WORK / gene, vf_db=vf_db)
        for pmid, rows in gated["post_trust_rows"].items():
            trusted[gene, str(pmid)] = rows

    groups, returned = {}, []
    for group in sorted({job["group"] for job in jobs}):
        mine = [job for job in jobs if job["group"] == group]
        read = [job for job in mine if (job["gene"], job["pmid"]) in raw]
        rows_raw = [raw[j["gene"], j["pmid"]].get("variants") or [] for j in read]
        rows_out = [trusted.get((j["gene"], j["pmid"]), []) for j in read]
        groups[group] = {
            "papers": len(mine),
            "read": len(read),
            "raw_empty_papers": sum(not rows for rows in rows_raw),
            "raw_rows": sum(len(rows) for rows in rows_raw),
            "trusted_empty_papers": sum(not rows for rows in rows_out),
            "trusted_rows": sum(len(rows) for rows in rows_out),
            "trusted_counts": sum(
                row.get(name) is not None
                for rows in rows_out
                for row in rows
                for name in COUNTS
            ),
            "trusted_rows_per_10_papers": round(
                10 * sum(len(rows) for rows in rows_out) / max(len(read), 1), 2
            ),
        }
        for job, rows in zip(read, rows_out):
            answer = raw[job["gene"], job["pmid"]]
            quotes = {
                str(v.get("variant")): v.get("evidence_quote")
                for v in answer.get("variants") or []
            }
            for row in rows:
                returned.append(
                    {
                        "group": group,
                        "gene": job["gene"],
                        "pmid": job["pmid"],
                        "title": job["title"],
                        "study_design": answer.get("study_design"),
                        "variant": row["variant"],
                        **{name: row.get(name) for name in COUNTS},
                        "evidence_quote": quotes.get(str(row["variant"]), ""),
                    }
                )

    total_read = sum(g["read"] for g in groups.values())
    total_rows = sum(g["trusted_rows"] for g in groups.values())
    report = {
        "jobs": len(jobs),
        "read": total_read,
        "run": {
            "state": ledger["state"],
            "metered_usd": round(ledger["metered_usd"], 4),
            "ceiling_usd": ledger["ceiling_usd"],
        },
        "groups": groups,
        "trusted_rows": total_rows,
        "trusted_rows_per_10_papers": round(10 * total_rows / max(total_read, 1), 2),
        "papers_returning_rows": len({(r["gene"], r["pmid"]) for r in returned}),
    }
    (HERE / "gate4_fresh.json").write_text(json.dumps(report, indent=2) + "\n")
    fields = [
        "group",
        "gene",
        "pmid",
        "title",
        "study_design",
        "variant",
        *COUNTS,
        "evidence_quote",
    ]
    with (HERE / "gate4_fresh_rows.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(returned)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
