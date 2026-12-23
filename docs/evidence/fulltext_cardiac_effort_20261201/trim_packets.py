"""Safely shorten source packets, then independently verify preregistered locators."""

import csv
import hashlib
import os
import json
import re
import sys
from collections import Counter
from pathlib import Path

from table_padding import compact

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval.whole_paper import render_prompt
from benchmarks.codex_paper_eval.score_fulltext_panel import save_once

BASE = ROOT / "validation_runs/fulltext_effort150/trim150"
POLICY = "8b325725e01443d83173b56cf7f8071a2f5a1451d0ce414976a53e651d5d817f"
REFERENCE = re.compile(
    r"^(?:#{1,6}\s+)?(?:references|bibliography|literature cited)\s*$", re.I
)
CITATION = re.compile(r"^(?:-\s*(?:\d+[.)]\s*)?|\[\d+\]\s+|\d+[.)]\s+|\|\s*\d+\s*\|)\S")
YEAR = re.compile(r"\b(?:18|19|20)\d\d\b")
BIB_MARK = re.compile(
    r"\b(?:doi\s*:|PubMed|Google Scholar|Crossref)|\b\d{1,4}\s*(?:\(\d+\))?\s*:\s*\d+[–—-]\d+",
    re.I,
)
DATA_WORD = re.compile(
    r"\b(?:our (?:proband|patient|study)|patient\s*\d+|case\s*\d+|figure\s*\d+|table\s*\d+|footnote)\b",
    re.I,
)
FILE = re.compile(r"^(?:# SUPPLEMENTAL FILE \d+:|##### Nested file:)")
WRAP = re.compile(
    r"^(?:<!-- GVF_FOLDED_SUPPLEMENTS_(?:BEGIN|END) -->|# FOLDED SUPPLEMENTS(?:\s|$))"
)
NAV_SET = {
    "email alerts",
    "add to alerts",
    "permissions",
    "request permissions",
    "sign in",
    "personal account",
    "article contents",
    "journal article activity alert",
    "new journal issues alert",
    "download citation",
    "article metrics",
    "more on this topic",
    "email this article",
    "share this article",
    "sign in to access",
    "skip to main content",
    "view metrics",
    "advertisement",
    "related articles",
    "citing articles via",
}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def bare(line):
    return line.rstrip("\n\r\f\v\x1c\x1d\x1e\x85\u2028\u2029")


def nav_token(line):
    return re.sub(r"^#{1,6}\s+", "", bare(line).strip()).casefold()


def transform(raw):
    """Return the transformed bytes, each original line’s new index, and its disposition."""
    bom = raw.startswith(b"\xef\xbb\xbf")
    lines = raw.decode("utf-8-sig").splitlines(keepends=True)
    compacted = [compact(line) for line in lines]
    norm = [bare(line) for line in compacted]
    kinds = ["padding" if a != b else "kept" for a, b in zip(lines, compacted)]
    alias = {}
    seen = {}
    boundaries = [
        i for i, line in enumerate(norm) if FILE.match(line) or WRAP.match(line)
    ]
    for begin, end in zip(boundaries, boundaries[1:] + [len(lines)]):
        if not FILE.match(norm[begin]):
            continue
        left, right = begin + 1, end
        while left < right and not norm[left].strip():
            left += 1
        while right > left and not norm[right - 1].strip():
            right -= 1
        if right - left < 3:
            continue
        payload = tuple(norm[left:right])
        if not any(
            line.strip()
            and not line.lstrip().startswith(
                ("#", "<!--", "[File available", "[Invalid")
            )
            for line in payload
        ):
            continue
        first = seen.setdefault(payload, left)
        if first == left:
            continue
        for idx in range(left, right):
            kinds[idx] = "duplicate"
            alias[idx] = first + idx - left
    in_ref = False
    nav = [nav_token(line) for line in lines]
    for i, line in enumerate(norm):
        if REFERENCE.fullmatch(line.strip()):
            in_ref = True
            continue
        if line.lstrip().startswith(("#", "<!--")):
            in_ref = False
        if kinds[i] == "duplicate":
            continue
        if (
            in_ref
            and CITATION.match(line.strip())
            and YEAR.search(line)
            and BIB_MARK.search(line)
            and not DATA_WORD.search(line)
        ):
            kinds[i] = "reference"
        elif nav[i] in NAV_SET:
            neighborhood = {n for n in nav[max(0, i - 10) : i + 11] if n in NAV_SET}
            if len(neighborhood) >= 3:
                kinds[i] = "navigation"
    # A retained duplicate target must survive intact even if it happens to resemble boilerplate.
    for i in alias.values():
        kinds[i] = "padding" if lines[i] != compacted[i] else "kept"
    out = []
    idxmap = [0] * len(lines)
    i = 0
    while i < len(lines):
        kind = kinds[i]
        if kind in ("reference", "navigation", "duplicate"):
            end = i + 1
            while (
                end < len(lines)
                and kinds[end] == kind
                and (kind != "duplicate" or alias[end] == alias[i] + end - i)
            ):
                end += 1
            note = (
                f"; retained at original lines {alias[i] + 1}-{alias[end - 1] + 1}"
                if kind == "duplicate"
                else ""
            )
            out.append(f"[Omitted {kind}, original lines {i + 1}-{end}{note}]\n")
            i = end
        else:
            out.append(compacted[i])
            idxmap[i] = len(out)
            i += 1
    for i, src in alias.items():
        idxmap[i] = idxmap[src]
    if (
        "reference" not in kinds
        and "navigation" not in kinds
        and not alias
        and "padding" not in kinds
    ):
        assert "".join(out) == raw.decode("utf-8-sig")
    return (b"\xef\xbb\xbf" if bom else b"") + "".join(out).encode(), idxmap, kinds


def compress_map(idxmap, kinds):
    spans = []
    i = 0
    while i < len(kinds):
        end = i + 1
        pos = idxmap[i]
        while (
            end < len(kinds)
            and kinds[end] == kinds[i]
            and idxmap[end] == (pos + end - i if pos else 0)
        ):
            end += 1
        spans.append((i + 1, end, pos, kinds[i]))
        i = end
    return spans


def lines_at(locator):
    for raw in re.split("[,;]", locator):
        if not raw.strip():
            continue
        nums = re.split("[-–—]", raw.strip())
        yield from range(int(nums[0]), int(nums[-1]) + 1)


def write_rows(path, rows):
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def publish_map(mapped):
    """One source-only line per paper, each span stores start/end/new start/action."""
    path = HERE / "trim_line_map.jsonl"
    lines = [
        json.dumps({"pmid": pmid, "spans": spans}, separators=(",", ":"))
        for pmid, spans in mapped.items()
    ]
    path.write_text("\n".join(lines) + "\n")


def main():
    assert digest((HERE / "TRIM_PROTOCOL.md").read_bytes()) == POLICY
    BASE.mkdir(exist_ok=True, parents=True)
    out = []
    audit = []
    mapped = {}
    oldpapers = {}
    source_files = {}
    for f in ("previous100", "third50"):
        originals = json.loads((HERE / (f + ".json")).read_bytes())["papers"]
        for p in originals:
            pmid = p["pmid"]
            assert pmid not in oldpapers
            raw_path = ROOT / p["source"]
            raw = raw_path.read_bytes()
            assert digest(raw) == p["source_sha256"]
            original_prompt = render_prompt(p["gene"], pmid, raw_path, raw)
            assert digest(original_prompt.encode()) == p["prompt_sha256"]
            new, idx, kinds = transform(raw)
            dest = BASE / "sources" / p["gene"] / pmid / raw_path.name
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists() and dest.read_bytes() != new:
                raise ValueError(f"Existing trimmed source differs for {pmid}")
            if not dest.exists():
                dest.write_bytes(new)
            oldpapers[pmid] = p
            prompt = render_prompt(p["gene"], pmid, dest, new)
            item = dict(
                p,
                source=str(dest.relative_to(ROOT)),
                source_bytes=len(new),
                source_sha256=digest(new),
                prompt_sha256=digest(prompt.encode()),
            )
            out.append(item)
            counts = Counter(kinds)
            audit.append(
                dict(
                    gene=p["gene"],
                    panel=p["panel"],
                    pmid=pmid,
                    raw_source=p["source"],
                    raw_sha256=p["source_sha256"],
                    trimmed_source=item["source"],
                    trimmed_sha256=item["source_sha256"],
                    raw_prompt_sha256=p["prompt_sha256"],
                    trim_prompt_sha256=item["prompt_sha256"],
                    raw_bytes=len(raw),
                    trim_bytes=len(new),
                    unchanged_prompt=int(original_prompt == prompt),
                    padding_lines=counts["padding"],
                    reference_lines=counts["reference"],
                    nav_lines=counts["navigation"],
                    duplicate_lines=counts["duplicate"],
                )
            )
            mapped[pmid] = compress_map(idx, kinds)
            source_files[pmid] = (raw_path, dest)
    assert len(out) == 150
    # Independent second phase: no evidence annotations were read by the transformer.
    witnesses = []
    for name in ("previous100_targets.tsv", "third50_targets.tsv"):
        for ref in csv.DictReader((HERE / name).open(), delimiter="\t"):
            pmid = ref["pmid"]
            a, b = source_files[pmid]
            before = a.read_bytes().decode("utf-8-sig").splitlines()
            after = b.read_bytes().decode("utf-8-sig").splitlines()
            for role in ("source_lines", "alias_source_line"):
                for line in lines_at(ref[role]):
                    orig, end, dest, typ = next(
                        v for v in mapped[pmid] if v[0] <= line <= v[1]
                    )
                    new = dest + line - orig if dest else 0
                    ok = new > 0 and (
                        before[line - 1] == after[new - 1]
                        or compact(before[line - 1]) == compact(after[new - 1])
                    )
                    witnesses.append(
                        dict(
                            pmid=pmid,
                            locator=role,
                            original_line=line,
                            trim_line=new,
                            kind=typ,
                            equivalent=int(ok),
                        )
                    )
    witness_path = HERE / "trim_witness_check.csv"
    write_rows(witness_path, witnesses)
    bad = [r for r in witnesses if not r["equivalent"]]
    if bad:
        raise ValueError(f"{len(bad)} witness failures, e.g. {bad[:4]}")
    write_rows(HERE / "trim_audit.csv", audit)
    save_once(BASE / "line_map.json", mapped)
    publish_map(mapped)
    save_once(HERE / "trim_manifest.json", {"papers": out})
    changed = [
        p for p in out if p["prompt_sha256"] != oldpapers[p["pmid"]]["prompt_sha256"]
    ]
    assert all(
        p["source_sha256"] != oldpapers[p["pmid"]]["source_sha256"] for p in changed
    )
    save_once(HERE / "trim_changed.json", {"papers": changed})
    print(
        "Changed, reused, verified witness/alias lines:",
        len(changed),
        len(out) - len(changed),
        len(witnesses),
    )
    print(
        "Largest:",
        [
            (p["pmid"], p["source_bytes"])
            for p in sorted(out, key=lambda v: -v["source_bytes"])[:4]
        ],
    )


if __name__ == "__main__":
    main()
