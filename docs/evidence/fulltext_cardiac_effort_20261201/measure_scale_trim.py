"""Measure the frozen source-only trim on the local cardiac queue without saving article text."""

import argparse
import csv
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256, file_digest
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
from time import monotonic

from trim_packets import (
    HERE,
    ROOT,
    POLICY,
    REFERENCE,
    CITATION,
    YEAR,
    BIB_MARK,
    DATA_WORD,
    FILE,
    WRAP,
    NAV_SET,
    bare,
    compact,
    nav_token,
    transform,
    render_prompt,
)

SCAN = ROOT / "tmp/effort_20261201_screen"
QUEUE = SCAN / "cardiac_source_queue.jsonl"
ORIGINAL = SCAN / "queue_tokens.csv"
BATCH = 262144
NATIVE_LIMIT = 10_000_000
MAX_TEXT_LINE = 2_000_000
ENC = None


def setup():
    global ENC
    import tiktoken

    cache = (
        Path(importlib.util.find_spec("litellm").origin).parent
        / "litellm_core_utils/tokenizers"
    )
    os.environ["TIKTOKEN_CACHE_DIR"] = str(cache)
    if not (cache / "fb374d419588a4632f3f557e76b4b70aebbca790").is_file():
        raise ValueError("The local tokenizer vocabulary is required")
    ENC = tiktoken.get_encoding("o200k_base")


def source_sha(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def source_lines(path):
    # Preserve all 11 Python splitlines delimiters, including CRLF as a single boundary.
    with path.open(encoding="utf-8-sig", newline="") as f:
        while row := f.readline(MAX_TEXT_LINE + 1):
            if len(row) > MAX_TEXT_LINE:
                raise ValueError(f"Physical line exceeds {MAX_TEXT_LINE} characters")
            yield from row.splitlines(keepends=True)


def duplicates(path):
    seen, dup, protected = {}, [], set()
    block = False
    left = right = 0
    has_content = False
    trailing = None

    def finish():
        if block and left and right - left + 1 >= 3 and has_content:
            key = (right - left + 1, (trailing or state).digest())
            first = seen.setdefault(key, left)
            if first != left:
                dup.append((left, right, first))
                protected.add((first, first + right - left))

    for i, line in enumerate(source_lines(path), 1):
        if FILE.match(line) or WRAP.match(line):
            finish()
            block = bool(FILE.match(line))
            left = right = 0
            has_content = False
            trailing = None
            state = sha256()
        elif block:
            value = bare(compact(line))
            nonblank = bool(value.strip())
            if not left:
                if not nonblank:
                    continue
                left = i
            if nonblank:
                right = i
                has_content |= not value.lstrip().startswith(
                    ("#", "<!--", "[File available", "[Invalid")
                )
                trailing = None
            elif trailing is None:
                trailing = state.copy()
            raw = value.encode()
            state.update(len(raw).to_bytes(8, "big"))
            state.update(raw)
    finish()
    return dup, sorted(protected)


def stream_transform(path):
    dup, protected = duplicates(path)
    j = k = 0
    recent = deque(maxlen=10)
    future = deque()
    source = enumerate(source_lines(path), 1)

    def ahead():
        for i, line in source:
            future.append((i, line, nav_token(line)))
            break

    for _ in range(11):
        ahead()
    in_ref = False
    pending = None

    def marker(span):
        kind, start, end, first = span
        tail = (
            f"; retained at original lines {first}-{first + end - start}"
            if kind == "duplicate"
            else ""
        )
        return f"[Omitted {kind}, original lines {start}-{end}{tail}]\n".encode()

    with path.open("rb") as f:
        if f.read(3) == b"\xef\xbb\xbf":
            yield b"\xef\xbb\xbf"
    while future:
        i, line, token = future.popleft()
        new = compact(line)
        norm = bare(new)
        while j < len(dup) and dup[j][1] < i:
            j += 1
        while k < len(protected) and protected[k][1] < i:
            k += 1
        is_dup = j < len(dup) and dup[j][0] <= i
        keep = k < len(protected) and protected[k][0] <= i
        kind, alias = None, 0
        if is_dup:
            kind = "duplicate"
            alias = dup[j][2] + i - dup[j][0]
        if REFERENCE.fullmatch(norm.strip()):
            in_ref = True
        else:
            if norm.lstrip().startswith(("#", "<!--")):
                in_ref = False
            if not is_dup and not keep:
                if (
                    in_ref
                    and CITATION.match(norm.strip())
                    and YEAR.search(norm)
                    and BIB_MARK.search(norm)
                    and not DATA_WORD.search(norm)
                ):
                    kind = "reference"
                elif token in NAV_SET:
                    nearby = set(recent) | {token} | {x[2] for x in future}
                    if len(nearby & NAV_SET) >= 3:
                        kind = "navigation"
        if pending and (
            kind != pending[0]
            or (kind == "duplicate" and alias != pending[3] + i - pending[1])
        ):
            yield marker(pending)
            pending = None
        if kind is None:
            yield new.encode()
        elif pending:
            pending[2] = i
        else:
            pending = [kind, i, i, alias]
        recent.append(token)
        ahead()
    if pending:
        yield marker(pending)


def measure_bytes(parts):
    stream = sha256()
    buffer = bytearray()
    size = tokens = 0
    for part in parts:
        stream.update(part)
        size += len(part)
        buffer.extend(part)
        if len(buffer) >= BATCH and part.endswith(b"\n"):
            tokens += len(ENC.encode_ordinary(buffer.decode("utf-8-sig")))
            buffer.clear()
    tokens += len(ENC.encode_ordinary(buffer.decode("utf-8-sig")))
    return stream.hexdigest(), size, tokens


def measure(r):
    path = ROOT / r["source"]
    if path.stat().st_size != r["source_bytes"] or source_sha(path) != r["sha256"]:
        raise ValueError(f"Source changed: {path}")
    try:
        if r["source_bytes"] > NATIVE_LIMIT:
            small_hash, size, tokens = measure_bytes(stream_transform(path))
            method = "stream"
        else:
            small, _, _ = transform(path.read_bytes())
            small_hash, size, tokens = measure_bytes(io.BytesIO(small))
            method = "frozen"
        return r["sha256"], small_hash, size, tokens, method
    except ValueError as e:
        # A resource cap produces an explicit excluded row, never an estimate disguised as a measurement.
        if "Physical line exceeds" not in str(e):
            raise
        return r["sha256"], "", None, None, str(e)


def verify():
    checked = []
    raw = json.loads((HERE / "all150.json").read_bytes())["papers"]
    frozen = {
        r["pmid"]: r
        for r in json.loads((HERE / "trim_manifest.json").read_bytes())["papers"]
    }
    for row in raw:
        path = ROOT / row["source"]
        h, size, _ = measure_bytes(stream_transform(path))
        expected = frozen[row["pmid"]]
        if (h, size) != (expected["source_sha256"], expected["source_bytes"]):
            raise ValueError(f"Streaming output differs for {row['pmid']}")
        checked.append((row["pmid"], h))
    return checked


def bucket(n):
    return "over" if n > 922000 else "long" if n > 272000 else "short"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    assert source_sha(HERE / "TRIM_PROTOCOL.md") == POLICY
    assert (
        source_sha(QUEUE)
        == json.loads((HERE / "corpus_queue_summary.json").read_bytes())["queue_sha256"]
    )
    assert (
        source_sha(ORIGINAL)
        == json.loads((HERE / "scale_budget.json").read_bytes())[
            "queue_estimates_sha256"
        ]
    )
    rows = [json.loads(line) for line in QUEUE.read_bytes().splitlines()]
    t = monotonic()
    setup()
    verified = verify()
    print(
        f"Streaming matched all {len(verified)} frozen benchmark packet digests in {monotonic() - t:.1f}s",
        flush=True,
    )
    sources = {r["sha256"]: r for r in rows}
    with ORIGINAL.open() as f:
        sizes = {(r["gene"], r["pmid"]): r for r in csv.DictReader(f)}
    assert len(sizes) == len(rows) == 3605
    # Distinct paths with equal frozen hashes share one source token calculation.
    for r in rows:
        if (
            r["source"] != sources[r["sha256"]]["source"]
            and source_sha(ROOT / r["source"]) != r["sha256"]
        ):
            raise ValueError(f"Secondary copy changed: {r['source']}")
    results = {}
    with ProcessPoolExecutor(max_workers=args.workers, initializer=setup) as executor:
        from concurrent.futures import as_completed

        todo = {
            executor.submit(measure, r): r
            for r in sorted(sources.values(), key=lambda x: -x["source_bytes"])
        }
        for future in as_completed(todo):
            digest, *rest = future.result()
            results[digest] = rest
            if len(results) % 300 == 0 or todo[future]["source_bytes"] > 32_000_000:
                print(
                    f"{len(results)}/{len(todo)} unique files, {monotonic() - t:.1f}s; latest {todo[future]['pmid']}",
                    flush=True,
                )
    # Cross-check three streamed outliers directly, including one near the input ceiling.
    outlier_checks = {}
    for pmid in ("24713161", "41445606", "24183960"):
        r = next(x for x in rows if x["gene"] == "KCNQ1" and x["pmid"] == pmid)
        assert NATIVE_LIMIT < r["source_bytes"] < 15_000_000
        small, _, _ = transform((ROOT / r["source"]).read_bytes())
        h, nb, nt = measure_bytes(io.BytesIO(small))
        assert results[r["sha256"]] == [h, nb, nt, "stream"]
        outlier_checks[pmid] = {"trim_sha256": h, "bytes": nb, "source_tokens": nt}
    out = []
    for r in rows:
        prev = sizes[r["gene"], r["pmid"]]
        assert prev["source_sha256"] == r["sha256"]
        n0 = int(prev["estimated_input_tokens"])
        digest, size, source_tokens, method = results[r["sha256"]]
        if digest:
            overhead = (
                len(
                    ENC.encode_ordinary(
                        render_prompt(r["gene"], r["pmid"], ROOT / r["source"], b"")
                    )
                )
                + 6
            )
            n1 = source_tokens + overhead
            if n1 != n0 and digest == r["sha256"]:
                raise ValueError("Identical bytes yielded a different token count")
        else:
            n1 = None
        out.append(
            dict(
                gene=r["gene"],
                pmid=r["pmid"],
                source_sha256=r["sha256"],
                trim_sha256=digest,
                raw_bytes=r["source_bytes"],
                trim_bytes=size,
                raw_tokens=n0,
                trim_tokens=n1,
                raw_tier=bucket(n0),
                trim_tier=bucket(n1) if n1 is not None else "unevaluated",
                method=method,
            )
        )
    with (HERE / "scale_trim_jobs.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, list(out[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    info = {
        "raw_queue_sha256": source_sha(QUEUE),
        "full_sizes_sha256": source_sha(ORIGINAL),
        "frozen_trim_policy_sha256": POLICY,
        "frozen_transform_sha256": source_sha(HERE / "trim_packets.py"),
        "frozen_cell_compactor_sha256": source_sha(HERE / "table_padding.py"),
        "jobs": len(rows),
        "unique_sources": len(sources),
        "benchmark_packets_matched": len(verified),
        "outlier_direct_comparisons": outlier_checks,
        "verification_sha256": sha256(
            json.dumps(verified, separators=(",", ":")).encode()
        ).hexdigest(),
        "native_transform_max_bytes": NATIVE_LIMIT,
        "stream_max_physical_line_characters": MAX_TEXT_LINE,
        "rows_sha256": source_sha(HERE / "scale_trim_jobs.csv"),
        "recipe_sha256": source_sha(Path(__file__)),
    }
    (HERE / "scale_trim_measurement.json").write_text(json.dumps(info, indent=2) + "\n")
    print("Finished", len(rows), "jobs in", round(monotonic() - t, 1), "seconds")


if __name__ == "__main__":
    main()
