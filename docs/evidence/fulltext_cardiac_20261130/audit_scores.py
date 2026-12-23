"""Verify a complete release against its local source, prediction and score files.

Run from the repo root with .venv/bin/python docs/evidence/fulltext_cardiac_20261130/audit_scores.py.
"""

import csv
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

EVIDENCE = Path(__file__).resolve().parent
ROOT = EVIDENCE.parents[2]
sys.path.insert(0, str(ROOT))

from benchmarks.codex_paper_eval import run_eval as evaluator  # noqa: E402
from benchmarks.codex_paper_eval import score_fulltext_panel  # noqa: E402


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def csv_rows(filename):
    with (EVIDENCE / filename).open(newline="") as handle:
        return list(csv.DictReader(handle))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_papers(manifest):
    papers = json.loads((EVIDENCE / manifest).read_bytes())["papers"]
    by_pmid = {row["pmid"]: row for row in papers}
    check(len(by_pmid) == len(papers), f"Duplicate papers in {manifest}")
    return by_pmid


def verify_release():
    panels = {"broad": "manifest.v3.json", "strict": "manifest.strict.json"}
    selected = {panel: read_papers(manifest) for panel, manifest in panels.items()}
    union = read_papers("manifest.union.json")
    check(
        set(union) == set(selected["broad"]) | set(selected["strict"]),
        "Union differs from panels",
    )
    for pmid, row in union.items():
        packet = ROOT / row["source"]
        check(
            sha(packet) == row["source_sha256"]
            and packet.stat().st_size == row["source_bytes"],
            f"Source changed for {pmid}",
        )
    for alias in csv_rows("brca2_reference.csv"):
        check(
            sha(ROOT / alias["human_annotation"]) == alias["annotation_sha256"],
            "BRCA2 historical source changed",
        )
    scorer = sha(score_fulltext_panel.__file__)
    matcher = sha(evaluator.__file__)
    gold = {
        gene: sha(evaluator.gold_csv_path(evaluator.DEFAULT_GOLD, gene))
        for gene in evaluator.CARDIAC_GENES
    }
    targets = sha(EVIDENCE / "count_evaluable.tsv")
    receipts = json.loads((EVIDENCE / "score_receipts.json").read_text())
    file_hashes, completed = {}, {}
    for arm, receipt in receipts.items():
        _, panel = arm.split("/")
        path = ROOT / receipt["score_path"]
        report = json.loads(path.read_text())
        check(
            sha(path) == receipt["score_sha256"] and not receipt["missing"],
            f"Changed or partial score for {arm}",
        )
        check(
            set(report["completed_pmids"]) == set(selected[panel]),
            f"Wrong completed roster for {arm}",
        )
        expected = {
            "manifest_sha256": sha(EVIDENCE / panels[panel]),
            "scorer_sha256": scorer,
            "matcher_file_sha256": matcher,
            "gold_sha256": gold,
            "targets_sha256": targets if panel == "strict" else None,
        }
        check(
            all(receipt[k] == report[k] == v for k, v in expected.items()),
            f"Different gold, roster or grader for {arm}",
        )
        for filename, value in receipt["prediction_file_sha256"].items():
            if filename not in file_hashes:
                file_hashes[filename] = sha(ROOT / filename)
            check(file_hashes[filename] == value, f"Prediction changed: {filename}")
        completed[arm] = len(report["completed_pmids"])

    pairs = csv_rows("count_pairs.csv")
    cells = defaultdict(list)
    for row in pairs:
        cells[row["method"], row["panel"], row["scope"], row["field"]].append(row)
        check(
            not row["value"] or row["identity_matched"] == "True",
            "Count assigned to a missing identity",
        )
    for row in csv_rows("metrics.csv"):
        if row["scope"] == "BRCA2_reviewed_positives":
            continue
        key = tuple(row[name] for name in ("method", "panel", "scope", "field"))
        values = cells[key]
        errors = [
            abs(int(cell["gold"]) - int(cell["value"]))
            for cell in values
            if cell["value"] != ""
        ]
        check(
            len(values) == int(row["eligible"]) and len(errors) == int(row["supplied"]),
            f"Count denominator mismatch for {key}",
        )
        check(errors.count(0) == int(row["exact"]), f"Exact count mismatch for {key}")
        check(
            math.isclose(sum(errors) / len(errors), float(row["mae"]))
            if errors
            else row["mae"] == "",
            f"MAE mismatch for {key}",
        )
    status = csv_rows("verified_field_status.csv")
    for row in csv_rows("verified_missingness.csv"):
        counts = Counter(
            cell["status"]
            for cell in status
            if cell["method"] == row["method"] and cell["field"] == row["field"]
        )
        check(
            sum(counts.values())
            == int(row["eligible_on_completed_papers"])
            == {"carriers": 47, "affected": 11, "unaffected": 1}[row["field"]],
            "Missing verified fields",
        )
        check(
            all(
                counts[key] == int(row[key])
                for key in (
                    "supplied",
                    "identity_missing",
                    "field_null",
                    "conflicting_values",
                )
            ),
            "Verified field outcomes disagree",
        )
    for row in csv_rows("paired_counts.csv"):
        scope = tuple(row[k] for k in ("panel", "scope", "field"))
        arm_errors = {}
        for arm in ("baseline", "candidate"):
            values = cells[row[arm], *scope]
            errors = {
                (v["pmid"], v["gold_row"]): abs(int(v["gold"]) - int(v["value"]))
                for v in values
                if v["value"] != ""
            }
            check(
                len(errors) == int(row[f"{arm}_supplied_on_common_papers"]),
                f"Paired {arm} coverage mismatch for {scope}",
            )
            arm_errors[arm] = errors
        shared = arm_errors["baseline"].keys() & arm_errors["candidate"].keys()
        check(
            len(shared) == int(row["common_cells"]),
            f"Paired intersection mismatch for {scope}",
        )
        if shared:
            for arm, errors in arm_errors.items():
                mae = sum(errors[k] for k in shared) / len(shared)
                check(
                    math.isclose(mae, float(row[f"{arm}_common_mae"])),
                    f"Common-cell MAE mismatch for {scope}",
                )
    matrices = (
        "metrics.csv",
        "paper_metrics.csv",
        "count_pairs.csv",
        "paired_counts.csv",
        "paired_identity.csv",
        "score_receipts.json",
        "verified_missingness.csv",
        "verified_field_status.csv",
        "broad_observations.csv",
    )
    return {
        "unique_paper_packets": len(union),
        "source_files_sha256_verified": len(union),
        "scorer_sha256": scorer,
        "matcher_file_sha256": matcher,
        "cardiac_historical_gold_sha256": gold,
        "strict_target_sha256": targets,
        "checked_complete_score_receipts": len(receipts),
        "unique_prediction_files_sha256_verified": len(file_hashes),
        "method_panels_completed": completed,
        "verified_count_ledger_rows": len(status),
        "numeric_pair_rows_checked": len(pairs),
        "source_and_annotation_registers_sha256": {
            name: sha(EVIDENCE / name)
            for name in (
                *panels.values(),
                "manifest.union.json",
                "source_audit.csv",
                "count_evaluable.tsv",
                "annotation_provenance.csv",
                "brca2_reference.csv",
            )
        },
        "summary_sha256": {f: sha(EVIDENCE / f) for f in matrices},
    }


if __name__ == "__main__":
    report = verify_release()
    (EVIDENCE / "audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(
        f"Validated {report['checked_complete_score_receipts']} completed panel results."
    )
