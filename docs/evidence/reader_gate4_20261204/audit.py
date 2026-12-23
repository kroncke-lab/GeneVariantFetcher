"""Audit the Gate 4 negative-control run offline.  No model call.

    .venv/bin/python docs/evidence/reader_gate4_20261204/audit.py

Reads ``validation_runs/reader_gate4_20261204``, passes every result through
the adapter, SQLite loader, VariantFeatures enrichment and trust gate, and
writes:

* ``audit.json`` — per-group counts of empty papers, returned raw rows,
  database rows, trusted rows, non-null counts, and DB integrity checks;
* ``by_paper.csv`` — one row per paper of the 60 Gate 4 jobs;
* ``returned_rows.csv`` — every returned variant row with its quote, locator,
  counts, trusted status, and paper title for curator adjudication.
"""

from __future__ import annotations

import csv
import json
import os
import re
import sys
from collections import Counter, defaultdict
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

RUN = REPO / "validation_runs/reader_gate4_20261204"
WORK = REPO / "tmp/working/reader_gate4_20261204_audit"

GENE_ALIASES = {
    "KCNH2": re.compile(r"\b(?:KCNH2|hERG|HERG|Kv11\.1|LQT2)\b", re.I),
    "KCNQ1": re.compile(r"\b(?:KCNQ1|KvLQT1|KVLQT1|Kv7\.1|LQT1)\b", re.I),
    "RYR2": re.compile(r"\b(?:RYR2|RyR2|ryanodine\s+receptor\s*2|CPVT1?)\b", re.I),
    "SCN5A": re.compile(r"\b(?:SCN5A|Nav1\.5|NaV1\.5|LQT3)\b", re.I),
}


def count_nonnull_counts(rows: list[dict]) -> int:
    return sum(
        row.get(f) is not None
        for row in rows
        for f in ("carriers", "affected", "unaffected")
    )


def main() -> int:
    jobs = [
        json.loads(line)
        for line in (HERE / "jobs.jsonl").read_text().splitlines()
        if line.strip()
    ]
    ledger = json.loads((RUN / "ledger.json").read_text())
    status = {(j["gene"], j["pmid"]): j for j in ledger["jobs"]}
    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise SystemExit("The trusted export needs the local VariantFeatures database")

    raw: dict[tuple[str, str], dict] = {}
    docs: dict[str, list[dict]] = defaultdict(list)
    audits: dict[tuple[str, str], dict] = {}
    for job in jobs:
        key = gene, pmid = job["gene"], job["pmid"]
        saved = RUN / gene / f"{pmid}.json"
        if not saved.is_file():
            raw[key] = {"variants": []}
            continue
        res = json.loads(saved.read_text())
        raw[key] = res
        doc, audit = adapt_whole_paper_result(res, source_path=REPO / job["source"])
        docs[gene].append(doc)
        audits[key] = audit

    pre_trust: dict[tuple[str, str], list[dict]] = {k: [] for k in raw}
    post_trust: dict[tuple[str, str], list[dict]] = {k: [] for k in raw}
    checks: dict[str, dict] = {}
    WORK.mkdir(parents=True, exist_ok=True)
    for gene, gene_docs in sorted(docs.items()):
        gated = load_and_gate_gene(gene, gene_docs, WORK / gene, vf_db=vf_db)
        checks[gene] = {
            "second_load_inserts_nothing": gated["idempotency"]["idempotent"],
            "every_masked_count_names_its_rule": gated["trust_audit"][
                "all_masked_have_rules"
            ],
            "trust_reasons": gated["trust_audit"]["reason_counts"],
        }
        for pmid, rows in gated["pre_trust_rows"].items():
            pre_trust[gene, pmid] = rows
        for pmid, rows in gated["post_trust_rows"].items():
            post_trust[gene, pmid] = rows

    by_paper = []
    returned_rows = []
    group_stats: dict[str, dict] = {}
    groups = sorted({j["group"] for j in jobs})
    for grp in groups:
        group_stats[grp] = {
            "papers": 0,
            "raw_empty_papers": 0,
            "raw_papers_with_rows": 0,
            "raw_rows": 0,
            "raw_rows_with_counts": 0,
            "raw_nonnull_counts": 0,
            "db_rows": 0,
            "trusted_empty_papers": 0,
            "trusted_papers_with_rows": 0,
            "trusted_rows": 0,
            "trusted_rows_with_counts": 0,
            "trusted_nonnull_counts": 0,
        }

    for job in jobs:
        key = gene, pmid = job["gene"], job["pmid"]
        grp = job["group"]
        res = raw[key]
        raw_vars = list(res.get("variants") or [])
        db_vars = pre_trust[key]
        tr_vars = post_trust[key]
        st = group_stats[grp]
        st["papers"] += 1
        st["raw_empty_papers"] += int(len(raw_vars) == 0)
        st["raw_papers_with_rows"] += int(len(raw_vars) > 0)
        st["raw_rows"] += len(raw_vars)
        st["raw_rows_with_counts"] += sum(
            any(r.get(f) is not None for f in ("carriers", "affected", "unaffected"))
            for r in raw_vars
        )
        st["raw_nonnull_counts"] += count_nonnull_counts(raw_vars)
        st["db_rows"] += len(db_vars)
        st["trusted_empty_papers"] += int(len(tr_vars) == 0)
        st["trusted_papers_with_rows"] += int(len(tr_vars) > 0)
        st["trusted_rows"] += len(tr_vars)
        st["trusted_rows_with_counts"] += sum(
            any(r.get(f) is not None for f in ("carriers", "affected", "unaffected"))
            for r in tr_vars
        )
        st["trusted_nonnull_counts"] += count_nonnull_counts(tr_vars)

        src_text = (REPO / job["source"]).read_text(encoding="utf-8", errors="replace")
        gene_in_pkt = bool(GENE_ALIASES[gene].search(src_text))
        st_entry = status.get(key, {})
        by_paper.append(
            {
                "group": grp,
                "subgroup": job.get("subgroup", ""),
                "gene": gene,
                "pmid": pmid,
                "original_benchmark_gene": job.get("original_benchmark_gene", ""),
                "run_status": st_entry.get("status", "absent"),
                "metered_usd": st_entry.get("metered_usd"),
                "gene_mentioned_in_packet": gene_in_pkt,
                "study_type": (res.get("study_type") or "")[:120],
                "raw_rows": len(raw_vars),
                "db_rows": len(db_vars),
                "trusted_rows": len(tr_vars),
                "trusted_nonnull_counts": count_nonnull_counts(tr_vars),
                "title": job.get("title", ""),
            }
        )

        # Record every raw returned row for curator adjudication.
        tr_by_quote = defaultdict(list)
        for tr in tr_vars:
            tr_by_quote[tr.get("variant", "")].append(tr)
        for v in raw_vars:
            returned_rows.append(
                {
                    "group": grp,
                    "subgroup": job.get("subgroup", ""),
                    "gene": gene,
                    "pmid": pmid,
                    "original_benchmark_gene": job.get("original_benchmark_gene", ""),
                    "gene_mentioned_in_packet": gene_in_pkt,
                    "study_type": (res.get("study_type") or "")[:120],
                    "raw_variant": v.get("variant"),
                    "protein_notation": v.get("protein_notation"),
                    "cdna_notation": v.get("cdna_notation"),
                    "raw_carriers": v.get("carriers"),
                    "raw_affected": v.get("affected"),
                    "raw_unaffected": v.get("unaffected"),
                    "trusted_rows_for_paper": len(tr_vars),
                    "source_location": str(v.get("source_location") or "")[:180],
                    "evidence_quote": str(v.get("evidence_quote") or "")[:300],
                    "coverage_notes": str(res.get("coverage_notes") or "")[:240],
                    "title": job.get("title", ""),
                }
            )

    report = {
        "groups": group_stats,
        "first_two_groups_combined": {
            "papers": group_stats["different_gene"]["papers"]
            + group_stats["non_clinical"]["papers"],
            "raw_rows": group_stats["different_gene"]["raw_rows"]
            + group_stats["non_clinical"]["raw_rows"],
            "trusted_rows": group_stats["different_gene"]["trusted_rows"]
            + group_stats["non_clinical"]["trusted_rows"],
            "raw_rows_per_10_papers": round(
                10
                * (
                    group_stats["different_gene"]["raw_rows"]
                    + group_stats["non_clinical"]["raw_rows"]
                )
                / max(
                    1,
                    group_stats["different_gene"]["papers"]
                    + group_stats["non_clinical"]["papers"],
                ),
                3,
            ),
            "trusted_rows_per_10_papers": round(
                10
                * (
                    group_stats["different_gene"]["trusted_rows"]
                    + group_stats["non_clinical"]["trusted_rows"]
                )
                / max(
                    1,
                    group_stats["different_gene"]["papers"]
                    + group_stats["non_clinical"]["papers"],
                ),
                3,
            ),
        },
        "database_checks": checks,
        "run": {
            "jobs": len(jobs),
            "status_counts": dict(Counter(j["status"] for j in ledger["jobs"])),
            "metered_usd": ledger["metered_usd"],
            "ceiling_usd": ledger["ceiling_usd"],
            "not_complete": [
                {"gene": g, "pmid": p, "status": s["status"]}
                for (g, p), s in sorted(status.items())
                if s["status"] != "complete"
            ],
        },
    }
    (HERE / "audit.json").write_text(json.dumps(report, indent=2) + "\n")

    with (HERE / "by_paper.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(by_paper[0].keys()))
        w.writeheader()
        w.writerows(by_paper)

    row_fields = [
        "group",
        "subgroup",
        "gene",
        "pmid",
        "original_benchmark_gene",
        "gene_mentioned_in_packet",
        "study_type",
        "raw_variant",
        "protein_notation",
        "cdna_notation",
        "raw_carriers",
        "raw_affected",
        "raw_unaffected",
        "trusted_rows_for_paper",
        "source_location",
        "evidence_quote",
        "coverage_notes",
        "title",
    ]
    with (HERE / "returned_rows.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=row_fields)
        w.writeheader()
        w.writerows(returned_rows)

    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
