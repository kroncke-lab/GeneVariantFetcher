"""Simulate 'a patient named with no count is one carrier' on saved readings.  No model call.

    .venv/bin/python docs/evidence/independent_check_20261204/simulate_code_rule.py

For every trusted-export row whose counts are all empty (and were empty in the
reader's answer), ask whether the paper is a clinical study, and tally what a
floor of one carrier would do against the reference.  Writes
``simulated_code_rule.json``.  The rule was not adopted.
"""

import importlib.util
import json
import logging
import os
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(os.path.abspath(__file__)).parents[3]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")
logging.disable(logging.CRITICAL)
from benchmarks.codex_paper_eval import run_eval as ev
from pipeline.clinical_row_carrier import (
    is_nonclinical_study,
    _CLINICAL_COHORT_STUDY_TYPE_RE,
)
from pipeline.whole_paper_adapter import _extract_title_from_packet
from utils.gene_metadata import default_variantfeatures_db_path
from utils.local_storage import recorded_storage_path

spec = importlib.util.spec_from_file_location(
    "g3", REPO / "docs/evidence/reader_gate3_20261204/score.py"
)
g3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g3)
vf = default_variantfeatures_db_path()
WORK = REPO / "tmp/working/verify_gemini_20261204/simulate_patient_floor"
if WORK.exists():
    shutil.rmtree(WORK)
CLIN_DESIGNS = {"case_report", "case_series", "family_segregation", "case_control"}


def jobs_of(path):
    return [
        json.loads(line)
        for line in (REPO / path).read_text().splitlines()
        if line.strip()
    ]


panel = json.loads(
    (REPO / "docs/evidence/fulltext_cardiac_effort_20261201/all150.json").read_text()
)["papers"]
panel_jobs = [
    {
        "gene": p["gene"],
        "pmid": str(p["pmid"]),
        "source": str(recorded_storage_path(REPO / p["source"])),
        "title": p.get("title"),
    }
    for p in panel
]
oos = "docs/evidence/cardiac_fulltext_improvements_20261204/oos_40.jsonl"
SUITES = [
    (
        "panel150 (development)",
        panel_jobs,
        lambda j: (
            REPO / "validation_runs/fulltext_effort150/sol150/max" / f"{j['pmid']}.json"
        ),
    ),
    (
        "gate3 full text 70",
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
        "unused 40, frozen prompt",
        jobs_of(oos),
        lambda j: (
            REPO / "validation_runs/oos40_v1_20261204" / j["gene"] / f"{j['pmid']}.json"
        ),
    ),
    (
        "unused 40, v2_clinical",
        jobs_of(oos),
        lambda j: (
            REPO
            / "validation_runs/oos40_v2clinical_20261204"
            / j["gene"]
            / f"{j['pmid']}.json"
        ),
    ),
]


def EMPTY(r):
    return all(r.get(f) is None for f in ("carriers", "affected", "unaffected"))


out = {}
for name, jobs, saved in SUITES:
    for j in jobs:
        j["pmid"] = str(j["pmid"])
    gold, arms, audits, checks = g3.load_arms(jobs, saved, WORK / name.split()[0], vf)
    res = {}
    for mode in ("not_nonclinical", "positively_clinical"):
        t = Counter()
        err_before = err_after = n_ref = 0
        exact_before = exact_after = 0
        papers = set()
        detail = []
        for j in jobs:
            key = gene, pmid = j["gene"], j["pmid"]
            raw = arms["raw_response"][key]
            text = (
                (REPO / j["source"]).read_bytes().decode("utf-8-sig", errors="replace")
            )
            title = j.get("title") or _extract_title_from_packet(text) or ""
            design = str(raw.get("study_design") or "").strip().lower()
            ok = is_nonclinical_study(raw, text, title) is None
            if mode == "positively_clinical":
                ok = ok and (
                    design in CLIN_DESIGNS
                    if design
                    else bool(
                        _CLINICAL_COHORT_STUDY_TYPE_RE.search(
                            str(raw.get("study_type") or "")
                        )
                    )
                )
            rawrows = raw.get("variants") or []

            def floor(p):
                if not ok or not EMPTY(p):
                    return False
                rr = next(
                    (
                        r
                        for r in rawrows
                        if ev.matches(str(r.get("variant")), p["variant"], gene)
                    ),
                    None,
                )
                return rr is not None and EMPTY(rr) and rr.get("uncertain") is None

            pred, _ = ev.merge_notation_twins(
                arms["trusted_export"][key].get("variants", []), gene
            )
            used = {}
            for p in pred:
                hit = next(
                    (
                        i
                        for i, g in enumerate(gold[key])
                        if i not in used
                        and ev.matches(p["variant"], g["variant"], gene)
                    ),
                    None,
                )
                f = floor(p)
                if hit is None:
                    if f:
                        t["unmatched_row_gains_count"] += 1
                        papers.add(key)
                    continue
                used[hit] = (p, f)
            for i, g in enumerate(gold[key]):
                gc = g.get("carriers")
                if gc is None:
                    continue
                n_ref += 1
                p, f = used.get(i, (None, False))
                before = (p or {}).get("carriers") or 0
                after = 1 if f else before
                err_before += abs(before - gc)
                err_after += abs(after - gc)
                exact_before += (
                    before == gc and p is not None and p.get("carriers") is not None
                )
                exact_after += (
                    (after == gc)
                    and p is not None
                    and (f or p.get("carriers") is not None)
                )
                if f:
                    papers.add(key)
                    t[
                        "ref1_becomes_exact"
                        if gc == 1
                        else ("ref_above1_closer" if gc > 1 else "ref0_becomes_wrong")
                    ] += 1
                    detail.append((gene, pmid, p["variant"], gc))
        res[mode] = {
            "tally": dict(t),
            "papers_where_it_fires": len(papers),
            "reference_rows_with_carriers": n_ref,
            "carrier_error_missing_as_zero": [
                round(err_before / n_ref, 4),
                round(err_after / n_ref, 4),
            ],
            "exact_carriers": [int(exact_before), int(exact_after)],
        }
        if mode == "not_nonclinical":
            res["detail"] = detail
    out[name] = res
logging.disable(logging.NOTSET)
(Path(os.path.abspath(__file__)).parent / "simulated_code_rule.json").write_text(
    json.dumps(out, indent=1)
)
for name, res in out.items():
    print("==", name)
    for mode in ("not_nonclinical", "positively_clinical"):
        print("  ", mode, json.dumps(res[mode]))
