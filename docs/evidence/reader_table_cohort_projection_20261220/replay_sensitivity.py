#!/usr/bin/env python3
"""$0 sensitivity replay for two cohort rulings that are still open.

Measurement only: each arm relaxes ONE refusal of the reader-lane projection by
patching the imported module in this process. No repository code is changed.

- allow_registry: the reader's "registry" study description no longer vetoes.
- allow_association_caption: "<disease>-associated mutations" captions are no
  longer stripped before the classifier reads them (the compendium question).

Usage: replay_projection.py <code_root> <data_root> <out_root>
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

CODE = Path(sys.argv[1]).resolve()
DATA = Path(sys.argv[2])
OUT_ROOT = Path(sys.argv[3])
sys.path.insert(0, str(CODE))
os.chdir(CODE)
from dotenv import load_dotenv  # noqa: E402

load_dotenv(DATA / ".env")  # the isolated code copy has no .env beside it
os.environ["GVF_DISABLE_GOLD_DERIVED_ALIASES"] = "1"
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")
os.environ["GVF_MAF_TRUST_POLICY"] = "asymmetric_gnomad"

from pipeline.whole_paper_adapter import adapt_whole_paper_result  # noqa: E402
from scripts.evaluate_whole_paper_gate2 import load_and_gate_gene  # noqa: E402
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402
from utils.local_storage import recorded_storage_path  # noqa: E402

BASE = DATA / "results" / "cardiac4_sol62_high_20261218"
JOBS_FILE = BASE / "jobs_gold4_complete.jsonl"
RUN_DIR = BASE / "run_gold4_sol62_high"
GENES = ["RYR2", "KCNH2", "KCNQ1", "SCN5A"]
PYTHON = DATA / ".venv" / "bin" / "python"
TS = "20261220_table_cohort_projection"


import re  # noqa: E402

import pipeline.table_cohort_phenotype as tcp  # noqa: E402
import pipeline.whole_paper_adapter as wpa  # noqa: E402

_STRICT_VETO = wpa._PROJECTION_STUDY_VETO_RE
_NO_REGISTRY_VETO = re.compile(
    _STRICT_VETO.pattern.replace("registr(?:y|ies)|", ""), _STRICT_VETO.flags
)
assert _NO_REGISTRY_VETO.pattern != _STRICT_VETO.pattern
_STRICT_ASSOC = tcp._without_variant_disease_associations


def _apply_patch(arm: str) -> None:
    wpa._PROJECTION_STUDY_VETO_RE = (
        _NO_REGISTRY_VETO if arm == "allow_registry" else _STRICT_VETO
    )
    tcp._without_variant_disease_associations = (
        (lambda text, run_disease: text)
        if arm == "allow_association_caption"
        else _STRICT_ASSOC
    )


AS_READ = DATA / "results" / "supplement_block_restore_20261220" / "as_read"


def packet_as_read(job: dict) -> Path:
    """The packet the reader was sent: the corpus copy unless it has changed.

    Three packets had recovered supplement text restored on 2026-12-20; the
    text the reader actually saw is kept under ``as_read``.
    """
    source = recorded_storage_path(DATA / job["source"])
    if hashlib.sha256(source.read_bytes()).hexdigest() == job["source_sha256"]:
        return source
    kept = AS_READ / str(job["gene"]).upper() / f"{source.name}.as_read"
    assert (
        kept.is_file()
        and hashlib.sha256(kept.read_bytes()).hexdigest() == job["source_sha256"]
    ), (job["gene"], job["pmid"], "corpus packet changed and no as-read copy")
    return kept


def main() -> int:
    t0 = time.time()
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    shutil.copy2(Path(__file__), OUT_ROOT / "replay_sensitivity.py")

    plan = [
        json.loads(ln)
        for ln in JOBS_FILE.read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert len(plan) == 1387, len(plan)
    vf_db = default_variantfeatures_db_path()
    assert vf_db and vf_db.is_file(), vf_db

    arms = {"allow_registry": True, "allow_association_caption": True}
    docs = {arm: defaultdict(list) for arm in arms}
    pmids_by_gene = defaultdict(list)
    projected_rows: list[dict] = []
    refused = Counter()
    refused_carriers = Counter()
    vetoes = Counter()

    for i, job in enumerate(plan, 1):
        gene = str(job["gene"]).upper()
        pmid = str(job["pmid"])
        source = packet_as_read(job)
        reply = json.loads(
            (RUN_DIR / gene / f"{pmid}.json").read_text(encoding="utf-8")
        )
        assert reply["request_binding"]["source_sha256"] == job["source_sha256"]
        pmids_by_gene[gene].append(pmid)
        for arm, flag in arms.items():
            _apply_patch(arm)
            doc, audit = adapt_whole_paper_result(
                json.loads(json.dumps(reply)),
                source_path=source,
                project_table_cohort=flag,
            )
            docs[arm][gene].append(doc)
            for row in audit.get("projected_table_cohort_rows", []):
                projected_rows.append({"arm": arm, "gene": gene, "pmid": pmid, **row})
            for reason, tally in audit.get(
                "refused_table_cohort_projections", {}
            ).items():
                refused[reason] += tally["rows"]
                refused_carriers[reason] += tally["carriers"]
            veto = audit.get("table_cohort_projection", {}).get("study_veto")
            if veto:
                vetoes[veto] += 1
        if i % 200 == 0:
            print(f"  adapted {i}/1387 ({time.time() - t0:.0f}s)", flush=True)

    (OUT_ROOT / "projected_rows.json").write_text(
        json.dumps(projected_rows, indent=1), encoding="utf-8"
    )
    (OUT_ROOT / "refusals.json").write_text(
        json.dumps(
            {
                "rows": dict(refused.most_common()),
                "carriers": dict(refused_carriers.most_common()),
                "paper_vetoes": dict(vetoes.most_common()),
            },
            indent=1,
        ),
        encoding="utf-8",
    )
    print(
        f"adapted both arms in {time.time() - t0:.0f}s; projected rows="
        f"{len(projected_rows)}",
        flush=True,
    )

    for arm in arms:
        root = OUT_ROOT / arm
        for g in GENES:
            g_dir = root / g / TS
            g_dir.mkdir(parents=True)
            res = load_and_gate_gene(g, docs[arm][g], g_dir, vf_db=vf_db)
            src_db = Path(res["db_path"])
            std_db = g_dir / f"{g}.db"
            if src_db != std_db:
                os.link(src_db, std_db)
            (g_dir / f"{g}_pmids.txt").write_text(
                "\n".join(sorted(set(pmids_by_gene[g]), key=int)) + "\n",
                encoding="utf-8",
            )
            c = sqlite3.connect(f"file:{std_db}?mode=ro", uri=True)
            integ = [r[0] for r in c.execute("PRAGMA integrity_check").fetchall()]
            fks = c.execute("PRAGMA foreign_key_check").fetchall()
            c.close()
            assert integ == ["ok"] and not fks, (arm, g, integ, fks)
            print(f"  [{arm}/{g}] DB ready ({time.time() - t0:.0f}s)", flush=True)
        env = os.environ.copy()
        cmd = [
            str(PYTHON),
            str(CODE / "scripts" / "run_recall_suite.py"),
            "--results-dir",
            str(root),
            "--outdir",
            str(root / "recall_scores"),
            "--genes",
            ",".join(GENES),
            "--trust-tier",
            "trusted",
            "--review-gold-sync",
            "off",
        ]
        proc = subprocess.run(
            cmd, cwd=str(CODE), env=env, capture_output=True, text=True
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"run_recall_suite failed ({arm}):\n{proc.stderr[-2000:]}"
            )
        print(f"  [{arm}] scored ({time.time() - t0:.0f}s)", flush=True)

    print(f"DONE in {time.time() - t0:.0f}s -> {OUT_ROOT}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
