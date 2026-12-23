"""Select a reproducible sample from the official scorer's unmatched predictions."""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path


def sampled_rows(score, method, limit=8):
    raw = score.read_bytes()
    results = json.loads(raw)
    keys = {
        (paper["gene"], str(paper["pmid"]), variant)
        for paper in results["paper_scores"]
        for variant in paper["extra_predictions"]
    }
    ranked = sorted(
        (
            hashlib.sha256(
                "|".join(("gvf-replication-precision-audit-v1", *key)).encode("utf-8")
            ).hexdigest(),
            *key,
        )
        for key in keys
    )
    for rank, (order_hash, gene, pmid, variant) in enumerate(ranked[:limit], 1):
        yield dict(
            method=method,
            draw_rank=rank,
            gene=gene,
            pmid=pmid,
            variant=variant,
            selection_sha256=order_hash,
            eligible_distinct_keys=len(ranked),
            score_sha256=hashlib.sha256(raw).hexdigest(),
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("score", type=Path)
    ap.add_argument("method")
    args = ap.parse_args()
    rows = list(sampled_rows(args.score, args.method))
    if rows:
        w = csv.DictWriter(
            sys.stdout, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)
