"""What the curated reference records for carriers in cell-based papers.  No model call.

    .venv/bin/python docs/evidence/independent_check_20261204/cell_study_reference_rows.py

A paper is cell-based when its reading says so: ``study_design`` of
``functional_invitro``, or for the frozen prompt a free-text study type that
names an assay and no patients.  Writes ``cell_study_reference_rows.json``.
"""

import json
import os
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(os.path.abspath(__file__)).parents[3]
sys.path.insert(0, str(REPO))
os.environ.setdefault("GVF_DISABLE_LOCAL_DATA", "0")
from benchmarks.codex_paper_eval import run_eval as ev

RUNS = [
    ("panel150", "validation_runs/fulltext_effort150/sol150/max", False),
    ("gate3", "validation_runs/reader_gate3_20261204", True),
    ("oos40_v1", "validation_runs/oos40_v1_20261204", True),
    ("oos40_v2c", "validation_runs/oos40_v2clinical_20261204", True),
]
CELL = re.compile(
    r"functional|in[- ]vitro|electrophysiolog|patch[- ]clamp|heterologous|expression (study|system)|cellular|mutagenesis|biophysic",
    re.I,
)
CLIN = re.compile(
    r"case|cohort|famil|pedigree|proband|patient|clinical|registry|screen", re.I
)
seen, out = set(), []
for name, rel, by_gene in RUNS:
    root = REPO / rel
    files = sorted(root.glob("*/*.json")) if by_gene else sorted(root.glob("*.json"))
    for f in files:
        if f.name in ("ledger.json",) or not f.stem.isdigit():
            continue
        d = json.loads(f.read_text())
        gene, pmid = d.get("gene"), str(d.get("pmid"))
        if not gene or (gene, pmid, name) in seen:
            continue
        seen.add((gene, pmid, name))
        st = str(d.get("study_type") or "")
        sd = d.get("study_design")
        cell = (
            sd == "functional_invitro"
            if sd
            else bool(CELL.search(st)) and not CLIN.search(st)
        )
        if not cell:
            continue
        gold = ev.load_gold(ev.DEFAULT_GOLD, gene, pmid)
        out.append((name, gene, pmid, sd, st[:70], gold, d.get("variants") or []))
tally = Counter()
for name, gene, pmid, sd, st, gold, rows in out:
    gc = [g["carriers"] for g in gold]
    rc = [r.get("carriers") for r in rows]
    for c in gc:
        tally[
            name,
            "none" if c is None else ("0" if c == 0 else ("1" if c == 1 else "2+")),
        ] += 1
    print(
        f"{name:10} {gene:6} {pmid:9} design={sd} | {st!r}\n    gold rows {len(gold)} carriers {gc[:14]} aff {[g['affected'] for g in gold][:14]}\n    reader rows {len(rows)} carriers {rc[:14]}"
    )
HERE = Path(os.path.abspath(__file__)).parent
(HERE / "cell_study_reference_rows.json").write_text(
    json.dumps(
        {
            "reference_rows_by_set_and_carriers": {
                f"{a}|{b}": n for (a, b), n in sorted(tally.items())
            },
            "papers": [
                {
                    "set": n,
                    "gene": g,
                    "pmid": p,
                    "reference_carriers": [x["carriers"] for x in gold],
                }
                for n, g, p, _sd, _st, gold, _rows in out
            ],
        },
        indent=1,
    )
    + "\n"
)
print(sorted(tally.items()))
