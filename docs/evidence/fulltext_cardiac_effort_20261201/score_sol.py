"""Verify full-text Sol max, score on the same papers, and compare with sealed Astra."""

import argparse
import csv
from pathlib import Path

from score_efforts import (
    HERE,
    ROOT,
    RUN,
    MODEL as ASTRA,
    RATE_CARD,
    csv_write,
    file_ref,
    load_panel,
    locked_matcher,
    read,
    table,
    verify_panel,
)
from summarize_efforts import collect, load_inputs, summarize

MODEL = "gpt-6.2-sol"
EFFORTS = ("sol_max", "medium", "max")


def setup_tariff():
    tariff = read(HERE / "sol_rates.json")
    astra = RATE_CARD["models"][ASTRA]
    assert (
        tariff["long_context_min_input_tokens"]
        == astra["long_context_min_input_tokens"]
    )
    for tier in ("meters", "long_meters"):
        for meter, price in tariff[tier].items():
            assert 4 * price["usd_per_million"] == astra[tier][meter]["usd_per_million"]
    # The prior meter shares this in-memory rate table. The original rate file is immutable.
    RATE_CARD["models"][MODEL] = tariff


def targets(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--terminal-failures",
        type=Path,
        help="Optional explicit JSON object mapping each unprocessable Sol PMID to its terminal outcome.",
    )
    p.add_argument(
        "--seal-only",
        action="store_true",
        help="Seal Sol results, defer comparison pending Astra scores",
    )
    args = p.parse_args()
    failures = read(args.terminal_failures) if args.terminal_failures else {}
    if not isinstance(failures, dict) or not all(failures.values()):
        raise ValueError(
            "Every terminal Sol failure must have a distinct PMID and explanation"
        )
    setup_tariff()
    manifest, target, paths, receipts, charges, missing = verify_panel(
        "sol150",
        "max",
        {("sol150", "max", str(k)): v for k, v in failures.items()},
        MODEL,
    )
    if missing:
        raise ValueError(f"{len(missing)} unresolved Sol papers: {missing[:8]}")
    if set(failures) != {r["pmid"] for r in receipts if not r["completed"]}:
        raise ValueError("Sol exceptions and missing responses disagree")
    by_kind = {kind: load_panel(kind) for kind in ("previous", "third")}
    combined_papers = read(manifest)["papers"]
    if combined_papers != sum((v[2] for v in by_kind.values()), []) or targets(
        target
    ) != sum((targets(v[1]) for v in by_kind.values()), []):
        raise ValueError(
            "The combined roster and clinical targets must equal the frozen component inputs"
        )
    assert len(receipts) == len({r["pmid"] for r in receipts}) == 150
    refs = []
    with locked_matcher() as scorer:
        for kind, (man, labels, papers) in {
            "pooled": (manifest, target, combined_papers),
            **by_kind,
        }.items():
            pmids = {r["pmid"] for r in papers}
            inputs = [f for f in paths if f.stem in pmids]
            output = RUN / "scores" / "sol150" / kind
            scorer.score_panel(man, inputs, output, labels, bool(set(failures) & pmids))
            report = read(output / "score.json")
            if set(report["missing_pmids"]) != set(failures) & pmids:
                raise ValueError("Scorer lost papers")
            refs.append(
                {
                    "kind": kind,
                    "score": file_ref(output / "score.json"),
                    "lock": file_ref(output / "lock.json"),
                }
            )
        for name, rows in [
            ("sol_reader_receipts", receipts),
            ("sol_cost_attempts", charges),
        ]:
            csv_write(HERE / (name + ".csv"), rows)
        lock = {
            "model": MODEL,
            "effort": "max",
            "roster": file_ref(manifest),
            "targets": file_ref(target),
            "tariff": file_ref(HERE / "sol_rates.json"),
            "scores": refs,
            "receipts": file_ref(HERE / "sol_reader_receipts.csv"),
            "costs": file_ref(HERE / "sol_cost_attempts.csv"),
            "terminal_failures": file_ref(args.terminal_failures.resolve())
            if args.terminal_failures
            else None,
            "recipe": file_ref(Path(__file__).resolve()),
            "shared_validation": file_ref(HERE / "score_efforts.py"),
        }
        scorer.save_once(HERE / "sol_score_lock.json", lock)
    if args.seal_only:
        print(f"Sol max verified and sealed: {len(paths)}/150 complete")
        return
    scores, papers, labels = load_inputs()
    scores = {key: v for key, v in scores.items() if key[1] in EFFORTS}
    for ref in refs:
        if ref["kind"] != "pooled":
            scores[ref["kind"], "sol_max"] = read(ROOT / ref["score"]["path"])
    all_receipts = [
        r
        for r in table(HERE / "reader_receipts.csv")
        if r["effort"] in ("medium", "max")
    ]
    all_costs = [
        r for r in table(HERE / "cost_attempts.csv") if r["effort"] in ("medium", "max")
    ]
    for name, out in [
        ("sol_reader_receipts", all_receipts),
        ("sol_cost_attempts", all_costs),
    ]:
        out.extend({**r, "effort": "sol_max"} for r in table(HERE / (name + ".csv")))
    bundle = collect((scores, papers, labels), all_costs, all_receipts, EFFORTS)
    metrics, deltas, costs, failures, drivers = summarize(*bundle, efforts=EFFORTS)
    for name, rows in [
        ("sol_metrics", metrics),
        ("sol_paired_deltas", deltas),
        ("sol_cost_summary", costs),
        ("sol_failure_census", failures),
        ("sol_largest_paper_changes", drivers),
        ("sol_per_paper", bundle[2]),
        ("sol_verified_cells", bundle[3]),
        ("sol_cost_per_paper", bundle[4]),
    ]:
        csv_write(HERE / (name + ".csv"), rows)
    print(f"Sol max verified, scored and compared: {len(paths)}/150 complete")


if __name__ == "__main__":
    main()
