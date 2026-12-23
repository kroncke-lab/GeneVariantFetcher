"""Score completed source-bound paper predictions against the historical human annotations.

Each input is a completed per-PMID JSON directory or a JSON object with a papers
array. Multiple inputs allow appended batches. A roster can be a subset of a
larger extraction. Predictions and source digests are locked before scoring.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import sqlite3
import statistics
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from utils.local_storage import recorded_storage_path  # noqa: E402
from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def save_once(path: Path, contents: dict) -> None:
    """Atomically create a reproducible receipt. Differing prior results are retained."""
    payload = (
        json.dumps(contents, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    ).encode()
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        temp_path = Path(tmp.name)
        tmp.write(payload)
    try:
        try:
            os.link(temp_path, path)
        except FileExistsError:
            if path.read_bytes() != payload:
                raise ValueError(f"{path} already exists with different contents")
    finally:
        temp_path.unlink(missing_ok=True)


def read_inputs(paths: list[Path], panel: dict) -> tuple[dict, dict, list]:
    files = []
    for path in paths:
        if path.is_dir():
            files.extend(sorted(f for f in path.glob("*.json") if f.stem.isdigit()))
        else:
            files.append(path)
    predictions, digests, outside = {}, {}, set()
    for path in files:
        data = path.read_bytes()
        digests[str(path)] = digest(data)
        obj = json.loads(data)
        rows = obj.get("papers", [obj])
        for row in rows:
            pmid = str(row["pmid"])
            if pmid not in panel:
                outside.add(pmid)
                continue
            if pmid in predictions:
                raise ValueError(f"Duplicate prediction for PMID {pmid}")
            paper = panel[pmid]
            hashes = (
                [row["source_sha256"]]
                if row.get("source_sha256")
                else [s["sha256"] for s in row.get("source_files", [])]
            )
            if row["gene"] != paper["gene"] or hashes != [paper["source_sha256"]]:
                raise ValueError(
                    f"Prediction uses another gene or source for PMID {pmid}"
                )
            if not isinstance(row.get("variants"), list):
                raise ValueError(f"Missing variant list for PMID {pmid}")
            for variant in row["variants"]:
                if (
                    not isinstance(variant.get("variant"), str)
                    or not variant["variant"].strip()
                ):
                    raise ValueError(f"Missing variant identity for PMID {pmid}")
                for field in ev.COUNT_FIELDS:
                    n = variant.get(field)
                    if n is not None and (type(n) is not int or n < 0):
                        raise ValueError(f"Invalid {field} for PMID {pmid}")
            predictions[pmid] = row
    return predictions, digests, sorted(outside)


def summarize_cells(cells: list[dict]) -> dict:
    observed = [c for c in cells if c["value"] is not None]
    errors = [abs(c["value"] - c["gold"]) for c in observed]
    return {
        "eligible": len(cells),
        "supplied": len(observed),
        "exact": sum(error == 0 for error in errors),
        "coverage": len(observed) / len(cells) if cells else None,
        "mae": statistics.fmean(errors) if errors else None,
    }


def score_target(predicted: dict, target: dict, gold: list[dict]) -> dict:
    """The verified target is a positive subset, so other study variants remain ungraded."""
    gene, pmid, label = target["gene"], target["pmid"], target["variant"]
    truth = [g for g in gold if g["variant"].upper() == label.upper()]
    if not truth:
        raise ValueError(f"Absent human reference for {gene}/{pmid}/{label}")
    alias = target.get("co_printed_alias")
    variants = [
        v
        for v in predicted["variants"]
        if ev.matches(v["variant"], label, gene)
        or (alias and ev.twin_identical(v["variant"], alias, gene))
    ]
    cells = []
    for field in ev.COUNT_FIELDS:
        if not target[field]:
            continue
        expected = int(target[field])
        if {g[field] for g in truth} != {expected}:
            raise ValueError(
                f"Source-concordant key disagrees with human {field} for {pmid}"
            )
        supplied = sorted({v[field] for v in variants if v.get(field) is not None})
        cells.append(
            {
                "field": field,
                "gold": expected,
                "value": supplied[0] if len(supplied) == 1 else None,
                "conflicting_values": len(supplied) > 1,
                "status": (
                    "identity_missing"
                    if not variants
                    else "field_null"
                    if not supplied
                    else "conflicting_values"
                    if len(supplied) > 1
                    else "supplied"
                ),
            }
        )
    return {
        "gene": gene,
        "pmid": pmid,
        "variant": label,
        "matched": bool(variants),
        "cells": cells,
    }


def chinese_reference() -> list[dict]:
    # The CSV shortens two frameshifts. The historical human review retains the
    # full protein and cDNA for the three approved Table 3 positives.
    db_path = (
        REPO / "gene_variant_fetcher_gold_standard/adjudications/review_gold.sqlite3"
    )
    sql = """SELECT record_key, payload_json FROM review_gold_records
             WHERE gene='BRCA2' AND pmid='26848529' AND status='gold_standard' ORDER BY record_key"""
    result = []
    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as db:
        for key, payload in db.execute(sql):
            record = json.loads(payload)
            if record["verdict"] != "confirm":
                raise ValueError(f"Unexpected review verdict for {key}")
            names = [
                v[k]
                for v in record["source_variants"]
                for k in ("cdna", "protein")
                if v.get(k)
            ]
            counts = {
                int(f["fact_value"])
                for f in record["reviewed_fact_provenance"]
                if f.get("count_type") == "per_variant_carrier"
                and f.get("source_table") == "Table 3"
            }
            if not names or len(counts) != 1:
                raise ValueError(f"Ambiguous Table 3 evidence in reviewed record {key}")
            result.append({"aliases": names, "carriers": counts.pop()})
    if len(result) != 3:
        raise ValueError("The pre-registered three-positive BRCA2 reference changed")
    return result


def molecular_names(row: dict) -> set[str]:
    names = [
        row.get(field)
        for field in ("variant", "cdna_notation", "protein_notation", "source_notation")
    ] + list(row.get("aliases") or [])
    tokens = set()
    amino_acid = "(?:" + "|".join(ev.AA3_TO_1) + "|[A-Z])"
    for name in names:
        if not isinstance(name, str):
            continue
        normalized = name.replace("(", "").replace(")", "").replace("−", "-")
        for match in re.finditer(
            r"(?<![A-Za-z0-9])(?:c\.)?\d+(?:_\d+)?(?:del[ACGT]+|[ACGT]>[ACGT])"
            rf"(?![A-Za-z0-9])|(?<![A-Za-z0-9])(?:p\.)?{amino_acid}"
            rf"\d+{amino_acid}(?:fs(?:\*|Ter)\d+)?(?![A-Za-z0-9])",
            normalized,
            re.I,
        ):
            token = match.group().upper().removeprefix("C.").removeprefix("P.")
            for long_name, short_name in ev.AA3_TO_1.items():
                token = token.replace(long_name.upper(), short_name)
            tokens.add(token.replace("TER", "*"))
    return tokens


def score_chinese_review(predicted: dict) -> dict:
    cells, matches = [], 0
    ref = chinese_reference()
    for target in ref:
        names = molecular_names(target)
        rows = [v for v in predicted["variants"] if molecular_names(v) & names]
        values = {v["carriers"] for v in rows if v.get("carriers") is not None}
        matches += bool(rows)
        cells.append(
            {
                "aliases": target["aliases"],
                "gold": target["carriers"],
                "value": next(iter(values)) if len(values) == 1 else None,
            }
        )
    return {
        "pmid": "26848529",
        "reviewed_positives": len(ref),
        "matched": matches,
        "carrier_counts": summarize_cells(cells),
        "cells": cells,
        "whole_paper_precision": None,
        "affected_unaffected_evaluable": False,
    }


def score_panel(
    manifest: Path,
    inputs: list[Path],
    output: Path,
    targets: Path | None,
    partial: bool,
) -> None:
    raw = manifest.read_bytes()
    papers = json.loads(raw)["papers"]
    panel = {str(p["pmid"]): p for p in papers}
    if len(papers) != len(panel):
        raise ValueError("Duplicate PMID in panel")
    for p in panel.values():
        if (
            digest(recorded_storage_path(REPO / p["source"]).read_bytes())
            != p["source_sha256"]
        ):
            raise ValueError(f"Source changed for PMID {p['pmid']}")
    predictions, hashes, outside = read_inputs(inputs, panel)
    missing = sorted(set(panel) - set(predictions))
    if not predictions or (missing and not partial):
        raise ValueError(
            f"No complete result for {len(missing)} selected papers: {missing}"
        )
    output.mkdir(parents=True, exist_ok=True)
    save_once(
        output / "lock.json",
        {
            "manifest_sha256": digest(raw),
            "prediction_file_sha256": hashes,
            "missing": missing,
            "out_of_scope_ignored": outside,
        },
    )
    target_rows = {}
    if targets:
        with targets.open(newline="") as f:
            t = list(csv.DictReader(f, delimiter="\t"))
        target_rows = {r["pmid"]: r for r in t}
        if len(t) != len(target_rows) or set(target_rows) != set(panel):
            raise ValueError(
                "The source-verified panel requires exactly one target per selected paper"
            )
    scores, verified = [], []
    brca2 = None
    for pmid, p in panel.items():
        if pmid not in predictions:
            continue
        pred = predictions[pmid]
        if p["gene"] == "BRCA2":
            if pmid != "26848529":
                raise ValueError(f"No registered BRCA2 scoring scope for {pmid}")
            brca2 = score_chinese_review(pred)
            continue
        if p["gene"] not in ev.CARDIAC_GENES:
            raise ValueError(f"Unsupported human reference for {p['gene']}")
        gold = ev.load_gold(ev.DEFAULT_GOLD, p["gene"], pmid)
        if not gold:
            raise ValueError(f"No historical annotation for {pmid}")
        scores.append(ev.score_one(p["gene"], pmid, pred, gold))
        if target_rows:
            verified.append(score_target(pred, target_rows[pmid], gold))

    def aggregate(rows):
        if not rows:
            return None
        totals = ev.aggregate(rows)
        for field in ev.COUNT_FIELDS:
            c = totals["count"][field]
            wrong = sum(e["field"] == field for r in rows for e in r["count_errors"])
            c["exact"] = c["predicted"] - wrong
        return totals

    report = {
        "manifest_sha256": digest(raw),
        "targets_sha256": digest(targets.read_bytes()) if targets else None,
        "gold_sha256": {
            g: digest(ev.gold_csv_path(ev.DEFAULT_GOLD, g).read_bytes())
            for g in ev.CARDIAC_GENES
        },
        "scorer_sha256": digest(Path(__file__).read_bytes()),
        "matcher_file_sha256": digest(Path(ev.__file__).read_bytes()),
        "completed_pmids": sorted(predictions),
        "missing_pmids": missing,
        "missing_reference_rows_by_gene": {
            gene: sum(
                len(ev.load_gold(ev.DEFAULT_GOLD, gene, pid))
                for pid in missing
                if panel[pid]["gene"] == gene
            )
            for gene in ev.CARDIAC_GENES
        },
        "missing_verified_cells_by_field": {
            field: sum(
                bool(target_rows[pid][field]) for pid in missing if pid in target_rows
            )
            for field in ev.COUNT_FIELDS
        },
        "whole_cardiac": aggregate(scores),
        "by_gene": {
            g: aggregate([s for s in scores if s["gene"] == g])
            for g in ev.CARDIAC_GENES
        },
        "reviewed_brca2": brca2,
        "verified": {
            "target_papers": len(target_rows),
            "completed": len(verified),
            "matched": sum(r["matched"] for r in verified),
            "count": {
                field: summarize_cells(
                    [c for r in verified for c in r["cells"] if c["field"] == field]
                )
                for field in ev.COUNT_FIELDS
            },
            "rows": verified,
        }
        if target_rows
        else None,
        "paper_scores": scores,
    }
    save_once(output / "score.json", report)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--input", action="append", required=True, type=Path)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument(
        "--targets",
        type=Path,
        help="Count-evaluable positive targets TSV for strict panel",
    )
    ap.add_argument(
        "--allow-partial",
        action="store_true",
        help="Score only completed papers and retain missing PMID list",
    )
    args = ap.parse_args()
    score_panel(
        args.manifest, args.input, args.output, args.targets, args.allow_partial
    )
