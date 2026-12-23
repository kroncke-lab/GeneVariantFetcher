"""Offline validation of the replication cohort, molecular cell keys and published scores."""

import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from frozen_score import MATCHER, locked_matcher


def tsv(name):
    with (HERE / name).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(scorer):
    for name, expected in json.loads((HERE / "cohort_lock.json").read_text()).items():
        path = Path(scorer.ev.__file__) if name == MATCHER else ROOT / name
        assert digest(path) == expected, name
    for name, expected in json.loads(
        (HERE / "screening_hashes.json").read_text()
    ).items():
        assert digest(HERE / name) == expected, name
    cohort = json.loads((HERE / "manifest.json").read_text())["papers"]
    prev = {r["pmid"] for r in tsv("excluded_pmids.tsv")}
    targets = {r["pmid"]: r for r in tsv("count_evaluable.tsv")}
    provenance = {r["pmid"]: r for r in tsv("provenance.tsv")}
    assert len(cohort) == len(targets) == len(provenance) == 50
    assert set(targets) == set(provenance) == {r["pmid"] for r in cohort}
    assert set(targets).isdisjoint(prev)
    total = 0
    for r in cohort:
        pmid, gene = r["pmid"], r["gene"]
        source = ROOT / r["source"]
        assert (
            digest(source) == r["source_sha256"]
            and source.stat().st_size == r["source_bytes"]
        ), pmid
        gold = scorer.ev.load_gold(scorer.ev.DEFAULT_GOLD, gene, pmid)
        assert len(gold) == int(provenance[pmid]["historical_count"])
        verified = scorer.score_target({"variants": []}, targets[pmid], gold)
        assert verified["cells"] and all(c["gold"] > 0 for c in verified["cells"])
        line_count = len(source.read_text().splitlines())
        for citation in targets[pmid]["source_lines"].split(","):
            for number in citation.strip().replace("–", "-").split("-"):
                assert 0 < int(number) <= line_count, (pmid, number)
        total += len(gold)
    assert total == 320
    print(
        f"Verified {len(cohort)} source packets, {total} historical rows and all preregistered count keys."
    )
    if not (HERE / "metrics.csv").exists():
        return
    with (HERE / "paper_metrics.csv").open() as handle:
        scores = list(csv.DictReader(handle))
    assert len(scores) == 150 and len({(r["method"], r["pmid"]) for r in scores}) == 150
    with (HERE / "metrics.csv").open() as handle:
        metrics = list(csv.DictReader(handle))
    for method in ("gvf", "azure", "codex"):
        by_paper = [r for r in scores if r["method"] == method]
        assert {r["pmid"] for r in by_paper} == set(targets)
        tp = sum(int(r["tp"]) for r in by_paper)
        fp = sum(int(r["unmatched_predictions"]) for r in by_paper)
        fn = sum(int(r["fn"]) for r in by_paper)
        assert tp + fn == total
        expected = {
            "historical_recall": (tp, total),
            "precision_vs_reference": (tp, tp + fp),
        }
        for label, (num, denom) in expected.items():
            row = next(
                r for r in metrics if (r["method"], r["metric"]) == (method, label)
            )
            assert num == int(row["numerator"]) and denom == int(row["denominator"])
    print(
        "Verified the released recall and precision numerators against all 150 paper-method records."
    )


if __name__ == "__main__":
    with locked_matcher() as scorer:
        verify(scorer)
