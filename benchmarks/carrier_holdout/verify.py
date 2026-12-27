"""Check the fixed cohort. Print aggregate weights only and never score predictions."""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from utils.carrier_holdout import (
    check_gold,
    digest,
    held_out,
    manifest,
    signature,
    verify_panel,
)
from utils.gold_standard import authoritative_gold_count, gold_row_excluded


def verify(root=ROOT, archive=None):
    ref = root / "gene_variant_fetcher_gold_standard"
    frozen = manifest()
    keys = set()
    by_gene = Counter()
    test = Counter()
    observed = Counter()
    n = 0
    for gene in frozen["gold_sha256"]:
        path = ref / "normalized" / f"{gene}_recall_input.csv"
        check_gold(gene, path)
        with path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                if gold_row_excluded(row):
                    continue
                p = row["pmid"]
                c = authoritative_gold_count(
                    row, "carriers", parser=lambda v: int(v or 0)
                )
                if c < 0 or not p.isdigit():
                    raise ValueError("Invalid reference input")
                keys.add((gene, p))
                by_gene[gene] += c
                if held_out(p):
                    n += 1
                    observed[p] += c
                    test[gene] += c
    papers = {p for _, p in keys}
    assigned = {(g, p) for g, p in keys if held_out(p)}
    data = dict(
        papers=len(papers),
        paper_genes=len(keys),
        carrier_observations=sum(by_gene.values()),
        by_gene=dict(by_gene),
    )
    selected = dict(
        papers=len(observed),
        paper_genes=len(assigned),
        source_rows=n,
        carrier_observations=sum(test.values()),
        by_gene=dict(test),
        papers_without_positive_weight=sum(v == 0 for v in observed.values()),
    )
    if (
        data != frozen["universe"]
        or selected != frozen["held_out"]
        or signature(assigned) != frozen["jobs_sha256"]
    ):
        raise ValueError("Reference coverage or assignments changed")
    if not 0.05 <= sum(test.values()) / sum(by_gene.values()) <= 0.10:
        raise ValueError("Carrier coverage outside approved range")
    raw = ref / "raw/SCN5A_papers.csv"
    if digest(raw.read_bytes()) != frozen["overlap_sha256"]:
        raise ValueError("Recheck overlapping cohorts in updated source")
    with raw.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            for other in re.findall(r"(?<!\d)\d{6,9}(?!\d)", r["OverlapsWith"] or ""):
                if (
                    r["PMID"] in papers
                    and other in papers
                    and held_out(r["PMID"]) != held_out(other)
                ):
                    raise ValueError("Cohort overlap crosses the partition")
    if archive is not None:
        data_bytes = (archive / "manifests/active_jobs.jsonl").read_bytes()
        if digest(data_bytes) != frozen["archive_manifest_sha256"]:
            raise ValueError("Archive manifest changed")
        jobs = [json.loads(line) for line in data_bytes.splitlines()]
        subset = [j for j in jobs if held_out(j["pmid"])]
        verify_panel(subset, test=True)
        seen = {}
        for j in jobs:
            packet = (
                archive / "packets" / j["gene"] / (str(j["pmid"]) + "_FULL_CONTEXT.md")
            )
            if digest(packet.read_bytes()) != j["source_sha256"]:
                raise ValueError("Source bytes changed")
            is_test = held_out(j["pmid"])
            if seen.setdefault(j["source_sha256"], is_test) != is_test:
                raise ValueError("Source bytes occur on both sides")
    return dict(universe=data, held_out=selected, archive_checked=archive is not None)


def stage(archive: Path, output: Path) -> None:
    """Write source pointers only. Use a private new path away from the checkout."""
    jobs = []
    for line in (archive / "manifests/active_jobs.jsonl").read_text().splitlines():
        r = json.loads(line)
        if held_out(r["pmid"]):
            g, p = r["gene"], str(r["pmid"])
            source = (archive / "packets" / g / f"{p}_FULL_CONTEXT.md").resolve()
            jobs.append(
                dict(
                    gene=g, pmid=p, source=str(source), source_sha256=r["source_sha256"]
                )
            )
    verify_panel(jobs, test=True)
    if output.suffix != ".jsonl":
        raise ValueError("Use a new .jsonl path")
    with output.open("x", encoding="utf-8") as f:
        for job in jobs:
            print(json.dumps(job, sort_keys=True), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Unpacked December archive")
    parser.add_argument(
        "--stage-test",
        type=Path,
        help="Evaluation custodian only. Write a private manifest of source pointers.",
    )
    args = parser.parse_args()
    if args.stage_test and not args.archive:
        parser.error("--stage-test requires --archive")
    print(json.dumps(verify(archive=args.archive), indent=2))
    if args.stage_test:
        stage(args.archive, args.stage_test)
