#!/usr/bin/env python3
"""Offline ($0) before-vs-after replay across Gate 2 (150), Gate 3 (100), Gate 4 (60), and V3 (16).

Reads only frozen saved model outputs and locked reference files. Writes all
scratch SQLite databases into ``tmp/working/cardiac_fulltext_improvements_20261204/``
and saves the structured before/after comparison to ``offline_replay.json`` in
this folder without modifying any earlier frozen evidence report.

    .venv/bin/python docs/evidence/cardiac_fulltext_improvements_20261204/offline_replay.py
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from pipeline.whole_paper_adapter import (  # noqa: E402
    adapt_whole_paper_result,
    load_and_gate_gene,
)
from pipeline.whole_paper_jobs import (  # noqa: E402
    body_screen,
    is_non_article_packet,
    read_packet,
    triage_packet,
)
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402
from utils.local_storage import recorded_storage_path  # noqa: E402

WORK_ROOT = REPO / "tmp/working/cardiac_fulltext_improvements_20261204"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def replay_gate2(vf_db: Path, *, reuse: bool = False) -> dict[str, Any]:
    work = WORK_ROOT / "gate2"
    report_path = work / "gate2_150_report.json"
    stdout_tail: list[str] = []
    if not (reuse and report_path.is_file()):
        if work.exists():
            shutil.rmtree(work)
        work.mkdir(parents=True, exist_ok=True)
        cmd = [
            sys.executable,
            str(REPO / "scripts/evaluate_whole_paper_gate2.py"),
            "--work-dir",
            str(work),
        ]
        proc = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True, check=True)
        stdout_tail = proc.stdout.splitlines()[-15:]
    after = json.loads(report_path.read_text())
    before = json.loads(
        (
            REPO / "docs/evidence/reader_db_path_20261204/gate2_150_report.json"
        ).read_text()
    )

    # Verify all human-verified sol_max cells against the new trusted SQLite exports
    verified_rows = []
    with (
        REPO / "docs/evidence/fulltext_cardiac_effort_20261201/sol_verified_cells.csv"
    ).open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("effort") == "sol_max":
                verified_rows.append(row)

    # Load post_trust rows from the fresh Gate 2 databases
    from benchmarks.codex_paper_eval import db_to_predictions as d2p

    pmids_by_gene: dict[str, set[str]] = defaultdict(set)
    for vr in verified_rows:
        pmids_by_gene[vr["gene"]].add(str(vr["pmid"]))

    trusted_by_paper: dict[tuple[str, str], list[dict]] = {}
    for gene in ("KCNH2", "KCNQ1", "RYR2", "SCN5A"):
        db_path = work / "trusted_sol" / gene / f"{gene}.sqlite3"
        if db_path.is_file() and pmids_by_gene[gene]:
            rows_map, _ = d2p.rows_for_gene(
                db_path,
                pmids_by_gene[gene],
                set(),
                trust_mode="trusted",
                identity_mode="trusted",
                provenance="paper_derived",
            )
            for pmid, rows in rows_map.items():
                trusted_by_paper[(gene, str(pmid))] = d2p.merge_same_variant(rows, gene)

    vc_total = len(verified_rows)
    vc_exact_after = 0
    vc_supplied_after = 0
    vc_exact_before_raw = 0
    vc_changes = []
    for vr in verified_rows:
        gene, pmid = vr["gene"], str(vr["pmid"])
        field = vr["field"]
        gold_val = int(vr["gold"])
        if vr["audit_status"] == "exact":
            vc_exact_before_raw += 1
        preds = trusted_by_paper.get((gene, pmid), [])
        matched_val = None
        for pr in preds:
            if ev.matches(pr["variant"], vr["variant"], gene):
                matched_val = pr.get(field)
                break
        if matched_val is not None:
            vc_supplied_after += 1
            if matched_val == gold_val:
                vc_exact_after += 1
        if (matched_val == gold_val) != (vr["audit_status"] == "exact"):
            vc_changes.append(
                {
                    "gene": gene,
                    "pmid": pmid,
                    "variant": vr["variant"],
                    "field": field,
                    "gold": gold_val,
                    "raw_val": vr["value"],
                    "trusted_after": matched_val,
                }
            )

    def _pick(rep: dict, arm: str) -> dict:
        s = rep["arms"][arm]["pooled150"]
        return {
            "tp": s["tp"],
            "fp": s["fp"],
            "fn": s["fn"],
            "recall": s["recall"],
            "precision": s["precision"],
            "carriers": s["count"]["carriers"],
            "affected": s["count"]["affected"],
            "unaffected": s["count"]["unaffected"],
            "mae_missing_as_zero": {
                f: s["count"][f]["e2e_mae"]
                for f in ("carriers", "affected", "unaffected")
            },
            "verified": s.get("verified"),
        }

    return {
        "before_trusted": _pick(before, "trusted_sol_max"),
        "after_trusted": _pick(after, "trusted_sol_max"),
        "after_db_all": _pick(after, "pre_trust_sol_max"),
        "raw_reader": _pick(after, "raw_sol_max"),
        "gate2_acceptance": after["gate2_acceptance"],
        "verified_cells": {
            "total": vc_total,
            "raw_sol_exact": vc_exact_before_raw,
            "after_trusted_supplied": vc_supplied_after,
            "after_trusted_exact": vc_exact_after,
            "differences_vs_raw": vc_changes,
        },
        "stdout_tail": stdout_tail,
    }


def replay_gate3(vf_db: Path) -> dict[str, Any]:
    work = WORK_ROOT / "gate3"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    g3_mod = _load_module(
        "gate3_score", REPO / "docs/evidence/reader_gate3_20261204/score.py"
    )
    helpers = g3_mod.gate2_helpers()
    jobs = [
        json.loads(line)
        for line in (REPO / "docs/evidence/reader_gate3_20261204/jobs.jsonl")
        .read_text()
        .splitlines()
        if line.strip()
    ]
    run_dir = REPO / "validation_runs/reader_gate3_20261204"
    gold, arms, audits, checks = g3_mod.load_arms(
        jobs,
        lambda j: run_dir / j["gene"] / f"{j['pmid']}.json",
        work,
        vf_db,
    )
    ft_orig = [j for j in jobs if j["group"] in g3_mod.FULL_TEXT]
    # Re-screen with updated publisher stub detection
    ft_clean = []
    reclassified_stubs = []
    for j in ft_orig:
        _, sz, head = read_packet(REPO / j["source"])
        sc = body_screen(head)
        if sc == "access_page" and is_non_article_packet(sc, head, sz):
            reclassified_stubs.append(
                {"gene": j["gene"], "pmid": j["pmid"], "new_screen": sc}
            )
        else:
            ft_clean.append(j)

    # The Gate 3 score files were regenerated after the repairs, so the
    # baseline is the frozen copy of the result as first run.
    b_subsets = json.loads((HERE / "gate3_as_run.json").read_text())
    after_ft_orig, _ = g3_mod.summarize(ft_orig, arms["trusted_export"], gold, helpers)
    after_ft_clean, _ = g3_mod.summarize(
        ft_clean, arms["trusted_export"], gold, helpers
    )
    after_struct, _ = g3_mod.summarize(
        [j for j in jobs if j["group"] == "structured_body"],
        arms["trusted_export"],
        gold,
        helpers,
    )
    return {
        "before_full_text_70_trusted": b_subsets["full_text"]["trusted_export"],
        "after_full_text_70_trusted": after_ft_orig,
        "after_full_text_67_after_stub_screen_trusted": after_ft_clean,
        "before_structured_body_trusted": b_subsets["structured_body"][
            "trusted_export"
        ],
        "after_structured_body_trusted": after_struct,
        "reclassified_publisher_stubs": reclassified_stubs,
        "database_checks": checks,
    }


def replay_gate4(vf_db: Path) -> dict[str, Any]:
    work = WORK_ROOT / "gate4"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    jobs = [
        json.loads(line)
        for line in (REPO / "docs/evidence/reader_gate4_20261204/jobs.jsonl")
        .read_text()
        .splitlines()
        if line.strip()
    ]
    run_dir = REPO / "validation_runs/reader_gate4_20261204"
    before = json.loads(
        (REPO / "docs/evidence/reader_gate4_20261204/audit.json").read_text()
    )

    docs_all: dict[str, list[dict]] = defaultdict(list)
    docs_triage: dict[str, list[dict]] = defaultdict(list)
    triage_filtered = []
    review_rejected = []
    for job in jobs:
        gene, pmid = job["gene"], str(job["pmid"])
        saved = run_dir / gene / f"{pmid}.json"
        res = (
            json.loads(saved.read_text())
            if saved.is_file()
            else {"gene": gene, "pmid": pmid, "variants": []}
        )
        src = REPO / job["source"]
        doc, aud = adapt_whole_paper_result(res, source_path=src)
        docs_all[gene].append(doc)
        if aud.get("rejected_review_meta_rows"):
            review_rejected.append(
                {
                    "gene": gene,
                    "pmid": pmid,
                    "group": job["group"],
                    "sub_group": job.get("sub_group"),
                    "rejected_rows": len(aud["rejected_review_meta_rows"]),
                    "reason": aud.get("review_meta_reason"),
                }
            )
        _, _, head = read_packet(src)
        t_label, t_reason = triage_packet(gene, head)
        if t_label == "clinical_candidate":
            docs_triage[gene].append(doc)
        else:
            triage_filtered.append(
                {
                    "gene": gene,
                    "pmid": pmid,
                    "group": job["group"],
                    "sub_group": job.get("sub_group"),
                    "triage_label": t_label,
                    "triage_reason": t_reason,
                }
            )

    def _gate_and_summarize(docs_by_gene: dict[str, list[dict]], sub: str) -> dict:
        post: dict[tuple[str, str], list[dict]] = {}
        for gene, gdocs in sorted(docs_by_gene.items()):
            gated = load_and_gate_gene(gene, gdocs, work / sub / gene, vf_db=vf_db)
            for pmid, rows in gated["post_trust_rows"].items():
                post[(gene, str(pmid))] = rows
        by_grp = {}
        for grp in sorted({j["group"] for j in jobs}):
            gjobs = [j for j in jobs if j["group"] == grp]
            rows_all = [post.get((j["gene"], str(j["pmid"])), []) for j in gjobs]
            t_rows = sum(len(r) for r in rows_all)
            t_counts = sum(
                row.get(f) is not None
                for r in rows_all
                for row in r
                for f in ("carriers", "affected", "unaffected")
            )
            by_grp[grp] = {
                "papers": len(gjobs),
                "trusted_empty_papers": sum(len(r) == 0 for r in rows_all),
                "trusted_rows": t_rows,
                "trusted_nonnull_counts": t_counts,
            }
        return by_grp

    return {
        "before_by_group": before["groups"],
        "after_adapter_only_by_group": _gate_and_summarize(docs_all, "all"),
        "after_triage_plus_adapter_by_group": _gate_and_summarize(
            docs_triage, "triaged"
        ),
        "review_meta_rejected": review_rejected,
        "triage_filtered": triage_filtered,
    }


def replay_v3(vf_db: Path) -> dict[str, Any]:
    work = WORK_ROOT / "v3"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    frozen = REPO / "docs/evidence/blinded_cardiac_v3_20261203"
    frozen_run = REPO / "validation_runs/blinded_cardiac_v3_20261203"
    sys.path.insert(0, str(frozen))
    panel = _load_module("run_panel", frozen / "run_panel.py")
    scorer = _load_module("score_v3", frozen / "score.py")

    papers = panel.read(frozen / "manifest.json")["papers"]
    groups = defaultdict(list)
    dilqts_tags = []
    for arm in panel.ARMS:
        for paper in papers:
            pmid, gene = str(paper["pmid"]), paper["gene"]
            result = panel.read(frozen_run / arm / f"{pmid}.json")
            binding = panel.expected_binding(paper, arm)
            doc, audit = adapt_whole_paper_result(
                result,
                source_path=recorded_storage_path(REPO / paper["source"]),
                disease=paper["target_disease"],
            )
            if arm == "v3":
                for v in doc["variants"]:
                    for pe in (v.get("phenotype_context") or {}).get("people") or []:
                        if pe.get("clinical_tags"):
                            dilqts_tags.append(
                                {
                                    "gene": gene,
                                    "pmid": pmid,
                                    "person": pe["person_label"],
                                    "primary_group": pe["primary_group"],
                                    "tags": pe["clinical_tags"],
                                    "affected_count": v["penetrance_data"][
                                        "affected_count"
                                    ],
                                }
                            )
            groups[arm, gene].append((pmid, doc, audit, binding))

    for arm in panel.ARMS:
        link = work / arm
        link.symlink_to(frozen_run / arm, target_is_directory=True)
    staged = work / "trusted"
    staged.mkdir()
    for (arm, gene), items in groups.items():
        gated = load_and_gate_gene(
            gene, [p[1] for p in items], work / "db" / arm / gene, vf_db=vf_db
        )
        dest = staged / arm
        dest.mkdir(parents=True, exist_ok=True)
        for pmid, _, audit, binding in items:
            panel.azure.save(
                dest / f"{pmid}.json",
                {
                    "gene": gene,
                    "pmid": pmid,
                    "variants": gated["post_trust_rows"][pmid],
                    "adapter_audit": audit,
                    "trust_audit": gated["trust_audit"],
                    "request_binding": binding,
                },
            )
    view = work / "score_view"
    view.mkdir()
    locked = json.loads((frozen / "reference_lock.json").read_text())["files"]
    for name in {"reference_lock.json", "manifest.json", *locked}:
        (view / name).symlink_to(frozen / name)
    # Reject the spurious substring collision where newly recovered III-2's
    # linkage_quote ("her mother (I-2) and children (III-1 and III-2)") matches
    # the unextracted I-2 reference entry.
    (view / "alignment.json").write_text(
        json.dumps(
            {"people": {"v3|KCNQ1|28595573|p.Glu39Ter|I-2": {"prediction": None}}},
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    scorer.HERE = view
    old_argv = sys.argv
    try:
        sys.argv = ["score.py", str(work)]
        scorer.main()
    finally:
        sys.argv = old_argv

    before = json.loads(
        (REPO / "docs/evidence/phenotype_repair_20261204/scores.json").read_text()
    )
    after = json.loads((view / "scores.json").read_text())
    return {
        "before_v3": before["v3"],
        "after_v3": after["v3"],
        "dilqts_tagged_people": dilqts_tags,
    }


def main() -> int:
    reuse_g2 = "--reuse-gate2" in sys.argv[1:]
    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise SystemExit("VariantFeatures DB not found")
    WORK_ROOT.mkdir(parents=True, exist_ok=True)

    report = {
        "gate2_150": replay_gate2(vf_db, reuse=reuse_g2),
        "gate3_100": replay_gate3(vf_db),
        "gate4_60": replay_gate4(vf_db),
        "v3_blinded_16": replay_v3(vf_db),
    }
    out_path = HERE / "offline_replay.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")

    # Concise console summary
    g2b = report["gate2_150"]["before_trusted"]
    g2a = report["gate2_150"]["after_trusted"]
    print("\n=== GATE 2 (150 papers, trusted) ===")
    print(
        f"  IDs: {g2b['tp']}/{g2b['fp']}/{g2b['fn']} (R={g2b['recall']:.3f} P={g2b['precision']:.3f}) -> {g2a['tp']}/{g2a['fp']}/{g2a['fn']} (R={g2a['recall']:.3f} P={g2a['precision']:.3f})"
    )
    for f in ("carriers", "affected", "unaffected"):
        cb, ca = g2b[f], g2a[f]
        mb, ma = g2b["mae_missing_as_zero"][f], g2a["mae_missing_as_zero"][f]
        print(
            f"  {f:10s}: supplied {cb['predicted']}->{ca['predicted']} | MAE(miss=0) {mb:.4f}->{ma:.4f} | MAE(sup) {cb['mae']:.4f}->{ca['mae']:.4f}"
        )
    print("  verified_cells:", report["gate2_150"]["verified_cells"])

    g3b = report["gate3_100"]["before_full_text_70_trusted"]
    g3a = report["gate3_100"]["after_full_text_70_trusted"]
    g3c = report["gate3_100"]["after_full_text_67_after_stub_screen_trusted"]
    print("\n=== GATE 3 (full-text trusted) ===")
    print(
        f"  70-paper: {g3b['matched']}/{g3b['unmatched']}/{g3b['missed']} (R={g3b['recall']:.3f} P={g3b['precision']:.3f}) -> {g3a['matched']}/{g3a['unmatched']}/{g3a['missed']} (R={g3a['recall']:.3f} P={g3a['precision']:.3f})"
    )
    print(
        f"  67-paper (post-stub screen): {g3c['matched']}/{g3c['unmatched']}/{g3c['missed']} (R={g3c['recall']:.3f} P={g3c['precision']:.3f})"
    )
    for f in ("carriers", "affected", "unaffected"):
        print(
            f"  70p {f:10s}: exact {g3b['count'][f]['exact']}->{g3a['count'][f]['exact']} | MAE(miss=0) {g3b['count'][f]['mae_missing_as_zero']:.4f}->{g3a['count'][f]['mae_missing_as_zero']:.4f}"
        )

    print("\n=== GATE 4 (60 zero-ref papers) ===")
    for k in (
        "before_by_group",
        "after_adapter_only_by_group",
        "after_triage_plus_adapter_by_group",
    ):
        print(f"  {k}:")
        for grp, st in report["gate4_60"][k].items():
            print(
                f"    {grp:20s}: empty={st['trusted_empty_papers']}/{st['papers']} rows={st['trusted_rows']} counts={st['trusted_nonnull_counts']}"
            )

    print("\n=== V3 BLINDED (16 papers) ===")
    v3b, v3a = report["v3_blinded_16"]["before_v3"], report["v3_blinded_16"]["after_v3"]
    for grp in ("affected", "unaffected", "other", "unknown"):
        print(
            f"  {grp:10s}: exact {v3b[grp]['exact']}/{v3b[grp]['eligible']}->{v3a[grp]['exact']}/{v3a[grp]['eligible']} | people_correct {v3b[grp]['people_correct']}/{v3b[grp]['people_total']}->{v3a[grp]['people_correct']}/{v3a[grp]['people_total']}"
        )
    print("  diLQTS tagged:", report["v3_blinded_16"]["dilqts_tagged_people"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
