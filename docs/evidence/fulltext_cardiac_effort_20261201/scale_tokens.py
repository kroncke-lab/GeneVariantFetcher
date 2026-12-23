"""Estimate Azure payload sizes for a source-only queue using the locally bundled o200k vocabulary."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval.whole_paper import render_prompt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("queue", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    import importlib.util
    import tiktoken

    if "TIKTOKEN_CACHE_DIR" not in os.environ:
        bundled = (
            Path(importlib.util.find_spec("litellm").origin).parent
            / "litellm_core_utils/tokenizers"
        )
        os.environ["TIKTOKEN_CACHE_DIR"] = str(bundled)
    if not (
        Path(os.environ["TIKTOKEN_CACHE_DIR"])
        / "fb374d419588a4632f3f557e76b4b70aebbca790"
    ).is_file():
        raise ValueError(
            "Supply the installed o200k vocabulary through TIKTOKEN_CACHE_DIR"
        )
    enc = tiktoken.get_encoding("o200k_base")
    queue = args.queue.read_bytes()
    assert (
        sha256(queue).hexdigest()
        == json.loads((HERE / "corpus_queue_summary.json").read_bytes())["queue_sha256"]
    )
    lengths = {}
    totals = Counter()
    with args.output.open("w") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            [
                "gene",
                "pmid",
                "source_sha256",
                "source_bytes",
                "estimated_input_tokens",
                "price_tier",
                "single_call",
            ]
        )
        for line in queue.splitlines():
            r = json.loads(line)
            path = ROOT / r["source"]
            dig = r["sha256"]
            if dig not in lengths:
                digest = sha256()
                n = 0
                batch = bytearray()
                with path.open("rb") as inp:
                    for row in inp:
                        digest.update(row)
                        batch.extend(row)
                        if len(batch) >= 262144:
                            n += len(enc.encode_ordinary(batch.decode("utf-8-sig")))
                            batch.clear()
                    n += len(enc.encode_ordinary(batch.decode("utf-8-sig")))
                assert dig == digest.hexdigest()
                lengths[dig] = n
            overhead = len(
                enc.encode_ordinary(render_prompt(r["gene"], r["pmid"], path, b""))
            )
            n = lengths[dig] + overhead + 6
            tier = "long" if n > 272000 else "short"
            eligible = n <= 922000
            totals["jobs"] += 1
            if eligible:
                totals[tier + "_jobs"] += 1
                totals[tier + "_input_tokens"] += n
            else:
                totals["over_input_limit"] += 1
            writer.writerow(
                [r["gene"], r["pmid"], dig, r["source_bytes"], n, tier, int(eligible)]
            )
    print(dict(totals))


if __name__ == "__main__":
    main()
