"""Prepare source-bound, resume-safe, per-gene manifests without making extraction calls."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval.whole_paper import render_prompt


def sha(data):
    return sha256(data).hexdigest()


def write_once(path, obj):
    raw = (json.dumps(obj, indent=2) + "\n").encode()
    if path.exists():
        if path.read_bytes() != raw:
            raise ValueError(f"Refusing to replace a changed shard: {path}")
    else:
        path.write_bytes(raw)
    return sha(raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("queue", type=Path)
    parser.add_argument("sizes", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(exist_ok=True, parents=True)
    expected = json.loads((HERE / "corpus_queue_summary.json").read_bytes())
    budget = json.loads((HERE / "scale_budget.json").read_bytes())
    source = args.queue.read_bytes()
    if (
        sha(source) != expected["queue_sha256"]
        or sha(args.sizes.read_bytes()) != budget["queue_estimates_sha256"]
    ):
        raise ValueError(
            "Queue/size fingerprints differ from the locally audited inventory"
        )
    with args.sizes.open() as f:
        sizes = {(r["gene"], r["pmid"]): r for r in csv.DictReader(f)}
    partitions = {}
    large = []
    seen = set()
    for row in map(json.loads, source.splitlines()):
        key = row["gene"], row["pmid"]
        if key in seen:
            raise ValueError(f"Duplicate target {key}")
        seen.add(key)
        size = sizes[key]
        assert row["sha256"] == size["source_sha256"]
        if size["single_call"] != "1":
            large.append(
                {**row, "estimated_input_tokens": int(size["estimated_input_tokens"])}
            )
            continue
        path = ROOT / row["source"]
        raw = path.read_bytes()
        if len(raw) != row["source_bytes"] or sha(raw) != row["sha256"]:
            raise ValueError(f"Changed input {key}")
        estimate = int(size["estimated_input_tokens"])
        # The deployment's admission controller also uses the source character count.
        lane = "large" if len(raw) >= 800000 else "normal"
        group = partitions.setdefault((key[0], lane), [])
        group.append(
            dict(
                gene=key[0],
                pmid=key[1],
                source=row["source"],
                source_sha256=row["sha256"],
                source_bytes=len(raw),
                estimated_input_tokens=estimate,
                prompt_sha256=sha(render_prompt(*key, path, raw).encode()),
            )
        )
    assert seen == set(sizes)
    shards = {}
    for (gene, lane), group in sorted(partitions.items()):
        batch = 1 if lane == "large" else 25
        group.sort(key=lambda r: sha(f"GVF-scale-v1|{gene}|{r['pmid']}".encode()))
        for i in range(0, len(group), batch):
            stem = f"{gene}-{lane}-{i // batch + 1:03d}"
            selected = group[i : i + batch]
            shards[stem] = {
                "papers": len(selected),
                "sha256": write_once(
                    args.output_dir / (stem + ".json"), {"papers": selected}
                ),
            }
    limits = write_once(args.output_dir / "over_input_limit.json", {"papers": large})
    index = {
        "jobs": len(seen),
        "single_call_jobs": sum(r["papers"] for r in shards.values()),
        "oversize_jobs": len(large),
        "oversize_manifest_sha256": limits,
        "shards": shards,
    }
    print(
        write_once(args.output_dir / "index.json", index),
        len(shards),
        index["single_call_jobs"],
        len(large),
    )


if __name__ == "__main__":
    main()
