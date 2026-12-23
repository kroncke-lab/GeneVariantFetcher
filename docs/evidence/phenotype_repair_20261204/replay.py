"""Replay the December 3 blinded panel's saved responses through the current adapter.

Reads the frozen responses, receipts, manifest and locked reference. Writes only
to this folder and to validation_runs/phenotype_repair_20261204. No model call.

    .venv/bin/python docs/evidence/phenotype_repair_20261204/replay.py
"""

import importlib.util
import json
import os
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
FROZEN = HERE.parent / "blinded_cardiac_v3_20261203"
FROZEN_RUN = REPO / "validation_runs/blinded_cardiac_v3_20261203"
RUN = REPO / "validation_runs/phenotype_repair_20261204/panel"
OUTPUTS = (
    "cells.csv",
    "people.csv",
    "identities.csv",
    "unmatched_people.csv",
    "unmatched_variants.csv",
    "scores.json",
    "by_paper.csv",
)
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(FROZEN))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")


def load_module(name):
    spec = importlib.util.spec_from_file_location(name, FROZEN / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def export(panel):
    """The December 3 export step, reading the frozen run and writing a new one."""
    from pipeline.whole_paper_adapter import (
        adapt_whole_paper_result,
        load_and_gate_gene,
    )
    from utils.gene_metadata import default_variantfeatures_db_path
    from utils.local_storage import recorded_storage_path

    azure = panel.azure
    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise ValueError("Trusted export requires the local VariantFeatures database")
    papers = panel.read(FROZEN / "manifest.json")["papers"]
    groups = defaultdict(list)
    for arm in panel.ARMS:
        for paper in papers:
            pmid, gene = str(paper["pmid"]), paper["gene"]
            saved = FROZEN_RUN / arm / f"{pmid}.json"
            result = panel.read(saved)
            binding = panel.expected_binding(paper, arm)
            if result.get("request_binding") != binding:
                raise ValueError(f"Unexpected result: {saved}")
            azure.checked_resume(
                saved,
                FROZEN_RUN / arm / "receipts" / pmid,
                binding,
                gene,
                pmid,
                prompt_version=arm,
                saved=result,
            )
            doc, audit = adapt_whole_paper_result(
                result,
                source_path=recorded_storage_path(REPO / paper["source"]),
                disease=paper["target_disease"],
            )
            groups[arm, gene].append((pmid, doc, audit, binding))
    RUN.mkdir(parents=True, exist_ok=True)
    for arm in panel.ARMS:  # the path audit reads raw responses beside the export
        link = RUN / arm
        if not link.is_symlink():
            link.symlink_to(FROZEN_RUN / arm, target_is_directory=True)
    fresh = Path(tempfile.mkdtemp(prefix="gated-", dir=RUN))
    staged = fresh / "trusted"
    staged.mkdir()
    gene_checks, summary = [], []
    for (arm, gene), items in groups.items():
        gated = load_and_gate_gene(
            gene, [p[1] for p in items], fresh / arm / gene, vf_db=vf_db
        )
        if (
            not gated["idempotency"]["idempotent"]
            or not gated["trust_audit"]["all_masked_have_rules"]
        ):
            raise ValueError(f"Database integrity check failed: {arm} {gene}")
        gene_checks.append(
            {
                "arm": arm,
                "gene": gene,
                "database": str(gated["db_path"]),
                "idempotency": gated["idempotency"],
                "trust_audit": gated["trust_audit"],
            }
        )
        dest = staged / arm
        dest.mkdir(parents=True, exist_ok=True)
        for pmid, _, audit, binding in items:
            rows = gated["post_trust_rows"][pmid]
            azure.save(
                dest / f"{pmid}.json",
                {
                    "gene": gene,
                    "pmid": pmid,
                    "variants": rows,
                    "adapter_audit": audit,
                    "trust_audit": gated["trust_audit"],
                    "request_binding": binding,
                },
            )
            summary.append(
                {"arm": arm, "gene": gene, "pmid": pmid, "trusted_rows": len(rows)}
            )
    azure.save(
        staged / "status.json",
        {
            "db_directory": str(fresh),
            "gene_checks": gene_checks,
            "exported": summary,
            "missing": [],
        },
    )
    link = RUN / f".{fresh.name}-trusted"
    link.symlink_to(staged.relative_to(RUN), target_is_directory=True)
    link.replace(RUN / "trusted")
    return len(summary)


def score(module):
    """Run the locked scorer on a view of its frozen inputs; keep its outputs here."""
    view = Path(tempfile.mkdtemp(prefix="score-view-", dir=RUN))
    locked = json.loads((FROZEN / "reference_lock.json").read_text())["files"]
    for name in {"reference_lock.json", "manifest.json", *locked}:
        (view / name).symlink_to(FROZEN / name)
    module.HERE = view
    sys.argv = ["score.py", str(RUN)]
    module.main()
    for name in OUTPUTS:
        shutil.copyfile(view / name, HERE / name)
    shutil.rmtree(view)
    module.HERE = FROZEN  # the path audit reads the frozen folder


def main():
    before = {
        name: (FROZEN / name).read_bytes()
        for name in OUTPUTS
        if (FROZEN / name).exists()
    }
    panel = load_module("run_panel")
    exported = export(panel)
    scorer = load_module("score")
    score(scorer)
    audit = load_module("audit_path")
    (HERE / "path_audit.json").write_text(
        json.dumps(audit.report(RUN), indent=2, ensure_ascii=False) + "\n"
    )
    changed = [n for n, data in before.items() if (FROZEN / n).read_bytes() != data]
    if changed:
        raise SystemExit(f"Frozen evidence changed: {changed}")
    print(f"Replayed {exported} paper-arms; frozen December 3 files unchanged")


if __name__ == "__main__":
    main()
