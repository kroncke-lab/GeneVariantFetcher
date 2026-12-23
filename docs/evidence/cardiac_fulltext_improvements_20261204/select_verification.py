#!/usr/bin/env python3
"""Freeze two small, strictly-capped paid verification panels:

1. ``gate4_nonclinical_13.jsonl`` — the 13 non-animal ``non_clinical`` Gate 4
   papers that pass deterministic ``triage_packet`` (testing ``v2_clinical`` to
   close Gate 4 at <= 1.0 unsupported row per 10 papers across Groups 1+2).
2. ``oos_40.jsonl`` — 40 brand-new, strictly unseen full-text cardiac reference
   papers (10 per gene: KCNH2, KCNQ1, RYR2, SCN5A), selected deterministically
   by SHA-256 hash blind to gold counts or difficulty, excluding every paper
   from panel150, gate3, gate4, blinded_v3, scn5a_family, and gold120.
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from pipeline.whole_paper_jobs import build_jobs, read_packet, triage_packet  # noqa: E402
from pipeline.whole_paper_runner import prepare_jobs  # noqa: E402

GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
SEED = "GVF-cardiac-oos-20261204"
PER_GENE = 10
INPUT_LIMIT = 350_000


def collect_exclusions() -> set[tuple[str, str]]:
    excluded: set[tuple[str, str]] = {("SCN5A", "29709101")}
    for p in json.loads(
        (
            REPO / "docs/evidence/fulltext_cardiac_effort_20261201/all150.json"
        ).read_text()
    )["papers"]:
        excluded.add((p["gene"], str(p["pmid"])))
    for path in (
        REPO / "docs/evidence/reader_gate3_20261204/jobs.jsonl",
        REPO / "docs/evidence/reader_gate4_20261204/jobs.jsonl",
    ):
        for line in path.read_text().splitlines():
            if line.strip():
                j = json.loads(line)
                excluded.add((j["gene"], str(j["pmid"])))
    for p in json.loads(
        (REPO / "docs/evidence/blinded_cardiac_v3_20261203/manifest.json").read_text()
    )["papers"]:
        excluded.add((p["gene"], str(p["pmid"])))
    # Also exclude any paper already scored in earlier gold120 / verticalfix manifests
    for mf in (REPO / "benchmarks/codex_paper_eval").glob("*manifest*.json"):
        try:
            data = json.loads(mf.read_text())
            for item in data.get("papers") or []:
                if item.get("gene") and item.get("pmid"):
                    excluded.add((item["gene"], str(item["pmid"])))
        except Exception:
            pass
    # Also exclude PMIDs referenced anywhere in tests/unit/
    unit_pmids: set[str] = set()
    for tf in (REPO / "tests/unit").glob("*.py"):
        unit_pmids.update(re.findall(r"\b\d{7,8}\b", tf.read_text(errors="replace")))
    for g in GENES:
        for p in unit_pmids:
            excluded.add((g, p))
    return excluded


def main() -> int:
    # 1. Gate 4 non_clinical subset passing triage_packet
    g4_jobs = [
        json.loads(line)
        for line in (REPO / "docs/evidence/reader_gate4_20261204/jobs.jsonl")
        .read_text()
        .splitlines()
        if line.strip()
    ]
    g4_nc_13 = []
    for j in g4_jobs:
        if j["group"] != "non_clinical":
            continue
        _, _, head = read_packet(REPO / j["source"])
        tl, _ = triage_packet(j["gene"], head)
        if tl == "clinical_candidate":
            g4_nc_13.append(
                {k: j[k] for k in ("gene", "pmid", "source", "source_sha256", "group")}
            )

    # 2. Unseen stratified 40-paper cardiac full-text panel
    excluded = collect_exclusions()
    built = build_jobs(
        REPO / "corpus",
        GENES,
        exclude_non_article_screens=True,
        filter_non_clinical=True,
    )
    candidates_by_gene: dict[str, list[dict]] = {g: [] for g in GENES}
    for job in built.jobs:
        key = (job["gene"], str(job["pmid"]))
        if key in excluded:
            continue
        gold_rows = ev.load_gold(ev.DEFAULT_GOLD, job["gene"], str(job["pmid"]))
        if not gold_rows:
            continue
        sel_hash = hashlib.sha256(
            f"{SEED}:{job['gene']}:{job['pmid']}".encode("utf-8")
        ).hexdigest()
        candidates_by_gene[job["gene"]].append(
            {
                "gene": job["gene"],
                "pmid": str(job["pmid"]),
                "body_screen": job["body_screen"],
                "source": job["source"],
                "source_sha256": job["source_sha256"],
                "source_bytes": job["source_bytes"],
                "reference_rows": len(gold_rows),
                "selection_hash": sel_hash,
            }
        )

    selected: list[dict] = []
    pool_counts = {}
    for g in GENES:
        cands = sorted(candidates_by_gene[g], key=lambda x: x["selection_hash"])
        pool_counts[g] = len(cands)
        # Filter out packets above the 350k single-call token cap
        planned = prepare_jobs(cands[: PER_GENE * 3], prompt_version="v2_clinical")
        tok_map = {(p["gene"], p["pmid"]): p["input_tokens"] for p in planned}
        chosen = []
        for c in cands:
            tok = tok_map.get((c["gene"], c["pmid"]))
            if tok is None:
                continue
            if tok <= INPUT_LIMIT:
                chosen.append({**c, "input_tokens_v2_clinical": tok})
            if len(chosen) == PER_GENE:
                break
        if len(chosen) != PER_GENE:
            raise RuntimeError(f"Only found {len(chosen)} unseen papers for {g}")
        selected.extend(chosen)

    g4_path = HERE / "gate4_nonclinical_13.jsonl"
    oos_path = HERE / "oos_40.jsonl"
    g4_text = "".join(json.dumps(r, sort_keys=True) + "\n" for r in g4_nc_13)
    oos_text = "".join(json.dumps(r, sort_keys=True) + "\n" for r in selected)
    g4_path.write_text(g4_text, encoding="utf-8")
    oos_path.write_text(oos_text, encoding="utf-8")

    summary = {
        "seed": SEED,
        "excluded_gene_pmids": len(excluded),
        "unseen_fulltext_pool_by_gene": pool_counts,
        "gate4_nonclinical_13": {
            "count": len(g4_nc_13),
            "sha256": hashlib.sha256(g4_text.encode()).hexdigest(),
        },
        "oos_40": {
            "count": len(selected),
            "by_gene": dict(Counter(r["gene"] for r in selected)),
            "by_body_screen": dict(Counter(r["body_screen"] for r in selected)),
            "total_reference_rows": sum(r["reference_rows"] for r in selected),
            "total_input_tokens_v2_clinical": sum(
                r["input_tokens_v2_clinical"] for r in selected
            ),
            "sha256": hashlib.sha256(oos_text.encode()).hexdigest(),
        },
    }
    (HERE / "selection.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
