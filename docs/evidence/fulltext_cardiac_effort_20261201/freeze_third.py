"""Reproduce the new 50-paper roster and reconcile each witness with the local human annotation."""

import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OLDER = HERE.parent / "fulltext_cardiac_replication_20261130"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(OLDER))
from frozen_score import locked_matcher
from benchmarks.codex_paper_eval.whole_paper import render_prompt

QUOTAS = {"SCN5A": 13, "KCNH2": 13, "KCNQ1": 12, "RYR2": 12}
TARGET_FIELDS = "gene pmid variant carriers affected unaffected source_lines co_printed_alias alias_source_line clinical_scope".split()


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(b):
    return sha256(b).hexdigest()


def save(relative, contents):
    path = HERE / relative
    raw = contents.encode()
    if path.exists() and path.read_bytes() != raw:
        raise ValueError(f"Frozen file changed: {path}")
    if not path.exists():
        path.write_bytes(raw)


def table(records, fields):
    with io.StringIO() as s:
        writer = csv.DictWriter(
            s, fields, extrasaction="ignore", delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)
        return s.getvalue()


def freeze():
    previous = json.loads((HERE / "previous100.json").read_bytes())["papers"]
    seen = {p["pmid"] for p in previous}
    assert len(seen) == 100
    excluded = seen.union(
        r["pmid"]
        for file in ("excluded_pmids.tsv", "screening.tsv")
        for r in rows(OLDER / file)
    )
    ranking = {
        (r["gene"], r["pmid"]): r
        for r in rows(ROOT / "validation_runs/fulltext_next50/ranking.tsv")
    }
    papers, targets, audit = [], [], []
    with locked_matcher() as scorer:
        for gene, quota in QUOTAS.items():
            eligible = sorted(
                rows(HERE / f"staging_{gene}.tsv"), key=lambda r: int(r["rank"])
            )
            count = 0
            for r in eligible:
                pmid = r["pmid"]
                if (
                    r["decision"] not in ("selected", "reserve")
                    or pmid in seen
                    or count == quota
                ):
                    continue
                assert pmid not in excluded and r["gene"] == gene
                choice = ranking[gene, pmid]
                assert (
                    int(choice["rank"]) == int(r["rank"])
                    and choice["source"] == r["source"]
                )
                path = ROOT / r["source"]
                body = path.read_bytes()
                assert r["source_sha256"] == digest(body)
                lines = body.decode("utf-8-sig").splitlines()
                locs = [int(n) for n in re.findall(r"\d+", r["source_lines"])]
                assert locs and min(locs) >= 1 and max(locs) <= len(lines)
                gold_file = scorer.ev.gold_csv_path(scorer.ev.DEFAULT_GOLD, gene)
                assert (ROOT / r["gold_file"]).resolve() == gold_file.resolve()
                gold = scorer.ev.load_gold(scorer.ev.DEFAULT_GOLD, gene, pmid)
                target = {
                    k: (
                        ""
                        if k in ("carriers", "affected", "unaffected") and v == "0"
                        else v
                    )
                    for k, v in r.items()
                }
                cells = scorer.score_target({"variants": []}, target, gold)["cells"]
                assert cells and all(c["gold"] > 0 for c in cells)
                prompt = render_prompt(gene, pmid, path, body)
                papers.append(
                    {
                        "panel": "third",
                        "gene": gene,
                        "pmid": pmid,
                        "title": r["title"],
                        "source": r["source"],
                        "source_sha256": digest(body),
                        "source_bytes": len(body),
                        "prompt_sha256": digest(prompt.encode()),
                    }
                )
                targets.append(target)
                audit.append(dict(r, historical_rows=len(gold)))
                count += 1
                seen.add(pmid)
            assert count == quota, (gene, count)
    assert len(seen) == 150
    save("third50_targets.tsv", table(targets, TARGET_FIELDS))
    save(
        "third50_provenance.tsv",
        table(
            audit,
            [
                "gene",
                "pmid",
                "rank",
                "gold_file",
                "gold_line",
                "historical_rows",
                "body_identity_check",
                "source_sha256",
            ],
        ),
    )
    save(
        "third50.json",
        json.dumps({"papers": papers}, indent=2, ensure_ascii=False) + "\n",
    )
    files = [
        HERE / f
        for f in (
            "third50.json",
            "third50_targets.tsv",
            "third50_provenance.tsv",
            "previous100.json",
            "previous100_targets.tsv",
            "prior_max_receipts.json",
            "PROTOCOL.md",
        )
    ]
    files.extend(HERE / f"staging_{g}.tsv" for g in QUOTAS)
    files.extend(
        ROOT / "gene_variant_fetcher_gold_standard/normalized" / f"{g}_recall_input.csv"
        for g in QUOTAS
    )
    files.extend(
        [
            OLDER / "cohort_lock.json",
            ROOT / "docs/EXTRACTION_CONTRACT.md",
            ROOT / "benchmarks/codex_paper_eval/whole_paper.py",
            ROOT / "benchmarks/codex_paper_eval/score_fulltext_panel.py",
        ]
    )
    save(
        "cohort_lock.json",
        json.dumps(
            {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in files}, indent=2
        )
        + "\n",
    )
    print(
        f"{len(papers)} distinct new papers; {sum(r['historical_rows'] for r in audit)} reference identities."
    )


if __name__ == "__main__":
    freeze()
