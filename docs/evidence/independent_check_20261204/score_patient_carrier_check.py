"""Score the patient-carrier check against the earlier readings.  No model call.

    .venv/bin/python docs/evidence/independent_check_20261204/score_patient_carrier_check.py

Each paper in ``patient_carrier_jobs.jsonl`` has an earlier reading (frozen
prompt for the 150 and Gate 3, ``v2_clinical`` for the unused 40 and the Gate 4
cell studies) and a new one under ``v2_clinical_patient``.  Both go through
the adapter, the SQLite load, VariantFeatures and the trust gate, and are
paired with the reference.  Writes ``patient_carrier_check.json`` and
``patient_carrier_rows.csv`` (every row whose carrier count differs between
the two readings).
"""

from __future__ import annotations

import csv
import importlib.util
import json
import logging
import os
import shutil
import sys
from collections import Counter
from pathlib import Path

HERE = Path(os.path.abspath(__file__)).parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402

RUN = REPO / "validation_runs/patient_carrier_check_20261204"
WORK = REPO / "tmp/working/verify_gemini_20261204/patient_carrier_score"
BEFORE = {
    "panel150": "validation_runs/fulltext_effort150/sol150/max/{pmid}.json",
    "panel150_donor_cells": "validation_runs/fulltext_effort150/sol150/max/{pmid}.json",
    "gate3_full_text": "validation_runs/reader_gate3_20261204/{gene}/{pmid}.json",
    "unused40": "validation_runs/oos40_v2clinical_20261204/{gene}/{pmid}.json",
    "gate4_cell_study": (
        "validation_runs/gate4_fresh_v2clinical_20261204/{gene}/{pmid}.json",
        "validation_runs/gate4_v2clinical_20261204/{gene}/{pmid}.json",
    ),
}
COUNTS = ("carriers", "affected", "unaffected")


def before_path(job: dict) -> Path:
    patterns = BEFORE[job["set"]]
    if isinstance(patterns, str):
        patterns = (patterns,)
    for pattern in patterns:
        path = REPO / pattern.format(gene=job["gene"], pmid=job["pmid"])
        if path.is_file():
            return path
    return REPO / "missing"


def pair(rows: list[dict], gold: list[dict], gene: str):
    """Reference index -> returned row, and the returned rows left over."""
    merged, _ = ev.merge_notation_twins(rows, gene)
    used, extra = {}, []
    for row in merged:
        hit = next(
            (
                i
                for i, ref in enumerate(gold)
                if i not in used and ev.matches(row["variant"], ref["variant"], gene)
            ),
            None,
        )
        if hit is None:
            extra.append(row)
        else:
            used[hit] = row
    return used, extra


def main() -> int:
    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise SystemExit("VariantFeatures DB not found")
    spec = importlib.util.spec_from_file_location(
        "gate3_score", REPO / "docs/evidence/reader_gate3_20261204/score.py"
    )
    g3 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(g3)

    jobs = [
        json.loads(line)
        for line in (HERE / "patient_carrier_jobs.jsonl").read_text().splitlines()
        if line.strip()
    ]
    read = [j for j in jobs if (RUN / j["gene"] / f"{j['pmid']}.json").is_file()]
    ledger = json.loads((RUN / "ledger.json").read_text())
    if WORK.exists():
        shutil.rmtree(WORK)
    logging.disable(logging.CRITICAL)
    gold, before, _, _ = g3.load_arms(read, before_path, WORK / "before", vf_db)
    _, after, _, _ = g3.load_arms(
        read, lambda j: RUN / j["gene"] / f"{j['pmid']}.json", WORK / "after", vf_db
    )
    logging.disable(logging.NOTSET)

    sets, changed = {}, []
    for name in sorted({j["set"] for j in jobs}):
        tally = Counter()
        mine = [j for j in read if j["set"] == name]
        for job in mine:
            key = gene, pmid = job["gene"], job["pmid"]
            ref = gold[key]
            b_used, b_extra = pair(before["trusted_export"][key]["variants"], ref, gene)
            a_used, a_extra = pair(after["trusted_export"][key]["variants"], ref, gene)
            after_raw = after["raw_response"][key]
            tally["reference_rows"] += len(ref)
            tally["matched_before"] += len(b_used)
            tally["matched_after"] += len(a_used)
            tally["unmatched_before"] += len(b_extra)
            tally["unmatched_after"] += len(a_extra)
            tally["unmatched_with_a_count_before"] += sum(
                any(r.get(f) is not None for f in COUNTS) for r in b_extra
            )
            tally["unmatched_with_a_count_after"] += sum(
                any(r.get(f) is not None for f in COUNTS) for r in a_extra
            )
            for i, g in enumerate(ref):
                b, a = b_used.get(i), a_used.get(i)
                for field in COUNTS:
                    want = g.get(field)
                    if want is None:
                        continue
                    tally[f"{field}_reference"] += 1
                    for arm, row in (("before", b), ("after", a)):
                        got = None if row is None else row.get(field)
                        tally[f"{field}_exact_{arm}"] += got == want and got is not None
                        tally[f"{field}_abs_error_{arm}"] += abs((got or 0) - want)
                want, bc, ac = (
                    g.get("carriers"),
                    None if b is None else b.get("carriers"),
                    None if a is None else a.get("carriers"),
                )
                if b is not None and a is not None and bc is None and want is not None:
                    kind = "reference_has_carriers" if want >= 1 else "reference_zero"
                    outcome = (
                        "still_none"
                        if ac is None
                        else "now_exact"
                        if ac == want
                        else "now_a_different_number"
                    )
                    tally[f"empty_before__{kind}__{outcome}"] += 1
                if b is not None and a is not None and bc != ac:
                    raw_row = next(
                        (
                            r
                            for r in after_raw.get("variants") or []
                            if ev.matches(str(r.get("variant")), a["variant"], gene)
                        ),
                        {},
                    )
                    proof = (raw_row.get("count_evidence") or {}).get("carriers") or {}
                    quote = proof.get("quote") or ""
                    if quote == "=":
                        quote = raw_row.get("evidence_quote") or ""
                    changed.append(
                        {
                            "set": name,
                            "gene": gene,
                            "pmid": pmid,
                            "variant": a["variant"],
                            "reference_carriers": want,
                            "carriers_before": bc,
                            "carriers_after": ac,
                            "affected_after": a.get("affected"),
                            "reference_affected": g.get("affected"),
                            "study_design_after": after_raw.get("study_design"),
                            "carrier_quote_after": " ".join(str(quote).split())[:300],
                        }
                    )
            # Rows with no reference match: the cell-study papers have none at all.
            for row in a_extra:
                was = next(
                    (
                        r
                        for r in b_extra
                        if ev.matches(r["variant"], row["variant"], gene)
                    ),
                    None,
                )
                if was is not None and was.get("carriers") != row.get("carriers"):
                    changed.append(
                        {
                            "set": name,
                            "gene": gene,
                            "pmid": pmid,
                            "variant": row["variant"],
                            "reference_carriers": "no reference row",
                            "carriers_before": was.get("carriers"),
                            "carriers_after": row.get("carriers"),
                            "affected_after": row.get("affected"),
                            "reference_affected": "",
                            "study_design_after": after_raw.get("study_design"),
                            "carrier_quote_after": "",
                        }
                    )
        out = {"papers": len([j for j in jobs if j["set"] == name]), "read": len(mine)}
        out.update(sorted(tally.items()))
        for field in COUNTS:
            n = tally[f"{field}_reference"]
            if n:
                for arm in ("before", "after"):
                    out[f"{field}_error_per_reference_row_{arm}"] = round(
                        tally[f"{field}_abs_error_{arm}"] / n, 4
                    )
        sets[name] = out

    report = {
        "jobs": len(jobs),
        "read": len(read),
        "run": {
            "prompt_version": "v2_clinical_patient",
            "state": ledger["state"],
            "metered_usd": round(ledger["metered_usd"], 4),
            "ceiling_usd": ledger["ceiling_usd"],
        },
        "sets": sets,
        "rows_whose_carrier_count_changed": len(changed),
    }
    (HERE / "patient_carrier_check.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    fields = [
        "set",
        "gene",
        "pmid",
        "variant",
        "reference_carriers",
        "carriers_before",
        "carriers_after",
        "reference_affected",
        "affected_after",
        "study_design_after",
        "carrier_quote_after",
    ]
    with (HERE / "patient_carrier_rows.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(changed)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
