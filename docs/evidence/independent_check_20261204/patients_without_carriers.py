"""Matched rows where the reference gives a carrier count and the trusted export gives none.  No model call.

    .venv/bin/python docs/evidence/independent_check_20261204/patients_without_carriers.py

Writes ``patients_without_carriers.json``.
"""

import importlib.util
import json
import os
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(os.path.abspath(__file__)).parents[3]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")
from benchmarks.codex_paper_eval import run_eval as ev
from utils.gene_metadata import default_variantfeatures_db_path

spec = importlib.util.spec_from_file_location(
    "g3", REPO / "docs/evidence/reader_gate3_20261204/score.py"
)
g3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g3)
vf = default_variantfeatures_db_path()
WORK = REPO / "tmp/working/verify_gemini_20261204/patients_without_carriers"
if WORK.exists():
    shutil.rmtree(WORK)


def jobs_of(path):
    return [
        json.loads(line)
        for line in (REPO / path).read_text().splitlines()
        if line.strip()
    ]


SUITES = [
    (
        "gate3_full_text",
        [
            j
            for j in jobs_of("docs/evidence/reader_gate3_20261204/jobs.jsonl")
            if j["group"] in g3.FULL_TEXT
        ],
        lambda j: (
            REPO
            / "validation_runs/reader_gate3_20261204"
            / j["gene"]
            / f"{j['pmid']}.json"
        ),
    ),
    (
        "oos40_frozen",
        jobs_of("docs/evidence/cardiac_fulltext_improvements_20261204/oos_40.jsonl"),
        lambda j: (
            REPO / "validation_runs/oos40_v1_20261204" / j["gene"] / f"{j['pmid']}.json"
        ),
    ),
    (
        "oos40_v2clinical",
        jobs_of("docs/evidence/cardiac_fulltext_improvements_20261204/oos_40.jsonl"),
        lambda j: (
            REPO
            / "validation_runs/oos40_v2clinical_20261204"
            / j["gene"]
            / f"{j['pmid']}.json"
        ),
    ),
]
report = {}
for name, jobs, saved in SUITES:
    for j in jobs:
        j["pmid"] = str(j["pmid"])
    gold, arms, audits, checks = g3.load_arms(jobs, saved, WORK / name, vf)
    rows, tally = [], Counter()
    for j in jobs:
        key = gene, pmid = j["gene"], j["pmid"]
        raw = arms["raw_response"][key]
        pred, _ = ev.merge_notation_twins(
            arms["trusted_export"][key].get("variants", []), gene
        )
        used = set()
        for p in pred:
            hit = next(
                (
                    i
                    for i, g in enumerate(gold[key])
                    if i not in used and ev.matches(p["variant"], g["variant"], gene)
                ),
                None,
            )
            if hit is None:
                continue
            used.add(hit)
            g = gold[key][hit]
            gc, pc = g.get("carriers"), p.get("carriers")
            cell = (
                ("ref>=1" if (gc or 0) >= 1 else "ref0")
                + "/"
                + ("none" if pc is None else ("exact" if pc == gc else "wrong"))
            )
            tally[cell] += 1
            if (gc or 0) >= 1 and pc is None:
                rawrow = next(
                    (
                        r
                        for r in raw.get("variants") or []
                        if ev.matches(str(r.get("variant")), g["variant"], gene)
                    ),
                    {},
                )
                rows.append(
                    {
                        "gene": gene,
                        "pmid": pmid,
                        "design": raw.get("study_design"),
                        "study_type": str(raw.get("study_type"))[:80],
                        "variant": p["variant"],
                        "ref_carriers": gc,
                        "ref_affected": g.get("affected"),
                        "raw_carriers": rawrow.get("carriers"),
                        "where": str(rawrow.get("source_location"))[:60],
                        "quote": str(rawrow.get("evidence_quote"))[:160].replace(
                            "\n", " "
                        ),
                    }
                )
    report[name] = {"tally": dict(sorted(tally.items())), "rows": rows}
    print("==", name, dict(sorted(tally.items())))
    by = defaultdict(list)
    for r in rows:
        by[r["gene"], r["pmid"], r["design"], r["study_type"]].append(r)
    for (gene, pmid, design, st), rs in sorted(by.items()):
        print(f"  {gene} {pmid} design={design} | {st}")
        for r in rs[:4]:
            print(
                f"     {r['variant']} ref {r['ref_carriers']}/{r['ref_affected']} raw {r['raw_carriers']} @ {r['where']} | {r['quote']}"
            )
        if len(rs) > 4:
            print(f"     ... {len(rs)} rows")
(Path(os.path.abspath(__file__)).parent / "patients_without_carriers.json").write_text(
    json.dumps(report, indent=1)
)
