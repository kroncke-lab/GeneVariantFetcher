"""Score sealed GVF predictions on the same sources and annotations as the effort arms."""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "fulltext_cardiac_replication_20261130"))
from frozen_score import locked_matcher

RUN = ROOT / "validation_runs" / "fulltext_effort150"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table_subset(output):
    """Select only by the previously inventoried, nonempty packet pipe-table blocks."""
    source_rows = list(csv.DictReader((HERE / "source_panels.csv").open()))
    eligible = {
        r["pmid"] for r in source_rows if int(r["packet_pipe_table_blocks"]) > 0
    }
    assert len(source_rows) == 150 and len(eligible) == 62
    raw = json.loads((HERE / "all150.json").read_bytes())
    raw["papers"] = [p for p in raw["papers"] if p["pmid"] in eligible]
    manifest = output / "pipe62.json"
    targets = output / "pipe62_targets.tsv"
    output.mkdir(exist_ok=True, parents=True)
    manifest.write_text(json.dumps({"papers": raw["papers"]}, indent=2) + "\n")
    with (
        (HERE / "all150_targets.tsv").open(newline="") as src,
        targets.open("w", newline="") as dst,
    ):
        reader = csv.DictReader(src, delimiter="\t")
        writer = csv.DictWriter(
            dst, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(r for r in reader if r["pmid"] in eligible)
    return manifest, targets


def overlap_medium():
    """Count the same reference identities, including duplicate historical labels."""
    component = json.loads((RUN / "scores/tables150/all150/score.json").read_bytes())
    papers = {
        r["pmid"]: r for r in json.loads((HERE / "all150.json").read_bytes())["papers"]
    }
    files = [
        path
        for parent in (RUN / "previous/medium", RUN / "third/medium")
        for path in sorted(parent.glob("[0-9]*.json"))
    ]
    with locked_matcher() as scorer:
        medium = []
        for path in files:
            pred = json.loads(path.read_bytes())
            if not pred.get("response_id"):
                continue
            pmid = pred["pmid"]
            p = papers[pmid]
            assert pred["request_binding"]["reasoning_effort"] == "medium"
            assert pred["model"].startswith("gpt-6.2-astra")
            assert pred["request_binding"]["prompt_sha256"] == p["prompt_sha256"]
            scorer.read_inputs([path], {pmid: p})
            gold = scorer.ev.load_gold(scorer.ev.DEFAULT_GOLD, p["gene"], pmid)
            medium.append(scorer.ev.score_one(p["gene"], pmid, pred, gold))
    completed = {r["pmid"] for r in medium}
    assert len(completed) == len(medium)
    panel_files = {
        "all150": HERE / "all150.json",
        "pipe62": RUN / "scores/tables150/sources/pipe62.json",
        "third50": HERE / "third50.json",
    }
    result = {}
    for name, source in panel_files.items():
        eligible = {r["pmid"] for r in json.loads(source.read_bytes())["papers"]}
        paired = completed & eligible

        def matches(rows):
            return Counter(
                (r["pmid"], v["gold"])
                for r in rows
                if r["pmid"] in paired
                for v in r["matched_variants"]
            )

        tables = matches(component["paper_scores"])
        api = matches(medium)
        result[name] = dict(
            eligible=len(eligible),
            paired_papers=len(paired),
            missing=sorted(eligible - paired),
            table_only=(tables - api).total(),
            medium_only=(api - tables).total(),
            both=(tables & api).total(),
            examples_table_only=sorted(tables - api)[:8],
            examples_medium_only=sorted(api - tables)[:8],
        )
    print(json.dumps(result, indent=2))


def posthoc(arm):
    """Keep one diagnostic projection distinct from the measured native fallback."""
    diagnostic = arm == "gvf_third_catalog_hybrid"
    replacement = "gvf_evs_final_source_bound" if diagnostic else "gvf_evs_fresh"
    inputs = []
    fingerprints = set()
    others = "gvf_third49_catalog_final"
    if arm == "gvf_third_source_final":
        others, replacement = "gvf_third49_source_final", "gvf_evs_final_replay"
    for dirname, expected in [(others, 49), (replacement, 1)]:
        folder = RUN / dirname
        lock = json.loads((folder / "lock.json").read_bytes())
        native = folder / "predictions.json"
        assert sha(native) == lock["predictions_sha256"]
        fingerprints.add(lock["protocol_fingerprint"])
        assert len(json.loads(native.read_bytes())["papers"]) == expected
        if dirname != "gvf_evs_final_source_bound":
            assert lock["method"] == "gvf_trusted_paper_rows"
            assert sha(folder / "provider_usage.jsonl") == lock["provider_usage_sha256"]
        inputs.append(native)
    assert len(fingerprints) == 1
    with locked_matcher() as scorer:
        scorer.score_panel(
            HERE / "third50.json",
            inputs,
            RUN / "scores" / arm,
            HERE / "third50_targets.tsv",
            False,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "arm",
        choices=[
            "tables150",
            "gvf_third",
            "gvf_third_guarded",
            "overlap-medium",
            "gvf_third_catalog_hybrid",
            "gvf_third_catalog_native",
            "gvf_third_source_final",
        ],
    )
    arm = parser.parse_args().arm
    if arm in (
        "gvf_third_catalog_hybrid",
        "gvf_third_catalog_native",
        "gvf_third_source_final",
    ):
        return posthoc(arm)
    if arm == "overlap-medium":
        return overlap_medium()
    run = RUN / arm
    lock = json.loads((run / "lock.json").read_bytes())
    native = run / "predictions.json"
    component = arm == "tables150"
    name = "all150" if component else "third50"
    assert lock["method"] == (
        "gvf_markdown_table" if component else "gvf_trusted_paper_rows"
    )
    assert sha(native) == lock["predictions_sha256"]
    assert sha(HERE / (name + ".json")) == lock["manifest_sha256"]
    assert sha(run / "provider_usage.jsonl") == lock["provider_usage_sha256"]
    panels = [(name, HERE / (name + ".json"), HERE / (name + "_targets.tsv"))]
    scores = RUN / "scores" / arm
    if component:
        assert (run / "provider_usage.jsonl").stat().st_size == 0
        panels.append(("pipe62", *table_subset(scores / "sources")))
        panels.append(("third50", HERE / "third50.json", HERE / "third50_targets.tsv"))
    with locked_matcher() as scorer:
        for panel, manifest, targets in panels:
            scorer.score_panel(
                manifest,
                [native],
                scores / panel if component else scores,
                targets,
                False,
            )


if __name__ == "__main__":
    main()
