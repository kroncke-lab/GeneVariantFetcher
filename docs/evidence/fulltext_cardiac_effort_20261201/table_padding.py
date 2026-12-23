"""Measure a future, text-only price optimization on frozen packets without sending model requests."""

import csv
import importlib.util
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval.whole_paper import render_prompt


def compact(line):
    if not line.startswith("|") or "\\|" in line:
        return line
    content = line.rstrip("\r\n")
    if not content.endswith("|") or content.count("|") < 3:
        return line
    cells = content[1:-1].split("|")
    rewritten = "|" + "|".join(cell.strip(" ") for cell in cells) + "|"
    return rewritten + line[len(content) :]


def main():
    import tiktoken

    bundled = (
        Path(importlib.util.find_spec("litellm").origin).parent
        / "litellm_core_utils/tokenizers"
    )
    os.environ.setdefault("TIKTOKEN_CACHE_DIR", str(bundled))
    if not (
        Path(os.environ["TIKTOKEN_CACHE_DIR"])
        / "fb374d419588a4632f3f557e76b4b70aebbca790"
    ).is_file():
        raise ValueError("A local o200k vocabulary is required")
    enc = tiktoken.get_encoding("o200k_base")
    with (HERE / "table_padding.csv").open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            "panel gene pmid changed_lines original_bytes compact_bytes original_est_tokens compact_est_tokens".split()
        )
        for name in ("previous100", "third50"):
            for row in json.loads((HERE / (name + ".json")).read_bytes())["papers"]:
                p = ROOT / row["source"]
                raw = p.read_bytes()
                lines = raw.decode("utf-8-sig").splitlines(keepends=True)
                transformed = list(map(compact, lines))
                changes = sum(a != b for a, b in zip(lines, transformed))
                for a, b in zip(lines, transformed):
                    if a != b:
                        assert [x.strip(" ") for x in a.split("|")] == [
                            x.strip(" ") for x in b.split("|")
                        ]
                small = "".join(transformed).encode()

                def size(data):
                    return (
                        len(
                            enc.encode_ordinary(
                                render_prompt(row["gene"], row["pmid"], p, data)
                            )
                        )
                        + 6
                    )

                before = size(raw)
                after = size(small) if changes else before
                writer.writerow(
                    [
                        row["panel"],
                        row["gene"],
                        row["pmid"],
                        changes,
                        len(raw),
                        len(small),
                        before,
                        after,
                    ]
                )


if __name__ == "__main__":
    main()
