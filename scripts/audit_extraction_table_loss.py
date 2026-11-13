#!/usr/bin/env python3
"""Inventory recorded table/scanner truncation without reading or changing gold.

Counts describe historical extraction metadata, not newly recovered variants.
Run with one or more explicit extraction roots; no workstation discovery occurs.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path


def audit(roots: list[Path], output: Path) -> dict:
    rows = []
    errors = []
    seen: set[Path] = set()
    for root in roots:
        if not root.is_dir():
            raise ValueError(f"Missing input directory: {root}")
        for path in sorted(root.rglob("*.json")):
            # Shard trees also hold source artifacts, manifests and LLM traces.
            if path.parent.name != "extractions" or path.resolve() in seen:
                continue
            seen.add(path.resolve())
            try:
                raw = path.read_bytes()
                data = json.loads(raw)
                meta = data.get("extraction_metadata", {})
                paper = data.get("paper_metadata", {})
                overflow = meta.get("table_merge_overflow") or {}
                scanner = meta.get("scanner_merge_skipped") or {}
                if not isinstance(scanner, dict):
                    scanner = {"reason": str(scanner)}
                # Some deterministic short-circuit outputs omit the paper gene.
                # The extraction filename records the requested target, whereas
                # variant genes can contain the very contamination being audited.
                filename_gene = re.fullmatch(r"(.+)_PMID_\d+", path.stem)
                gene = paper.get("gene_symbol") or (
                    filename_gene.group(1) if filename_gene else "UNKNOWN"
                )
                rows.append(
                    {
                        "gene": gene,
                        "pmid": str(paper.get("pmid", "")),
                        "extraction_file": str(path.resolve()),
                        "extraction_sha256": hashlib.sha256(raw).hexdigest(),
                        "source_file": meta.get("source_file", ""),
                        "source_sha256": meta.get("source_sha256", ""),
                        "variants_emitted": len(data.get("variants", [])),
                        "table_overflow_recorded": bool(overflow),
                        "table_candidate_count": overflow.get("candidate_count", ""),
                        "table_deduped_count": overflow.get("deduped_count", ""),
                        "table_selected": overflow.get("selected_for_merge", ""),
                        "table_omitted": overflow.get("omitted_after_dedupe", 0),
                        "table_cap": overflow.get("overflow_merge_cap", ""),
                        "scanner_skip_recorded": bool(scanner),
                        "scanner_skip_reason": scanner.get("reason", ""),
                        "study_design": meta.get("study_design", "unreported"),
                        "cohort_source": meta.get("cohort_source", ""),
                    }
                )
            except (OSError, ValueError, TypeError, AttributeError) as exc:
                errors.append({"path": str(path), "error": str(exc)})
    if not rows:
        raise ValueError("No extraction JSON artifacts found in explicit roots")
    by_gene: dict = defaultdict(
        lambda: {
            "extraction_artifacts": 0,
            "table_overflow_artifacts": 0,
            "table_truncated_artifacts": 0,
            "omitted_table_candidates": 0,
            "scanner_skip_artifacts": 0,
        }
    )
    for row in rows:
        stats = by_gene[row["gene"]]
        stats["extraction_artifacts"] += 1
        stats["table_overflow_artifacts"] += int(row["table_overflow_recorded"])
        stats["table_truncated_artifacts"] += int(int(row["table_omitted"]) > 0)
        stats["omitted_table_candidates"] += int(row["table_omitted"])
        stats["scanner_skip_artifacts"] += int(row["scanner_skip_recorded"])
    summary = {
        "schema_version": 1,
        "roots": [str(p.resolve()) for p in roots],
        "by_gene": dict(sorted(by_gene.items())),
        "read_errors": errors,
        "interpretation": "Historical recorded omissions are candidate observations, not distinct missed variants or recall. Missing metadata is not proof of complete extraction. Repeated runs are separate artifacts; counts are not pooled people.",
    }
    output.mkdir(parents=True, exist_ok=True)
    with (output / "extraction_table_loss.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(audit(args.root, args.output), indent=2))


if __name__ == "__main__":
    main()
