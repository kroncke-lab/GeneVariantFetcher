"""Zero-cost checks of the saved Sol max results before a corpus-scale run.

Run from the repository root with the project environment:

    .venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/scale_readiness.py

It makes no model call. It reads the 150 saved Sol max results, their source
packets, the saved pooled score, the four cardiac reference files and the
source-screen audit that ``source_coverage.py --queue`` writes, and prints one
JSON document (also written beside this file as ``scale_readiness.json``).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
from benchmarks.codex_paper_eval import whole_paper  # noqa: E402

GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
COUNT_FIELDS = ("carriers", "affected", "unaffected")
BANDS = (
    (0, 10_000, "up to 10k"),
    (10_000, 30_000, "10k to 30k"),
    (30_000, 272_000, "30k to 272k"),
    (272_000, 10**12, "above 272k"),
)


def normalize(text: str) -> str:
    """Compare quotes and packets without table pipes or layout whitespace."""
    text = unicodedata.normalize("NFKC", text).replace("…", "...")
    return re.sub(r"[\s|]+", " ", text).strip().lower()


def quoted_in(quote: str, packet: str) -> bool:
    wanted = normalize(quote)
    if wanted and wanted in packet:
        return True
    parts = [p.strip() for p in re.split(r"\.\.\.|\[\.\.\.\]", wanted)]
    parts = [p for p in parts if len(p) >= 8]
    return bool(parts) and all(p in packet for p in parts)


def freeze_and_grounding(papers: list[dict], results: Path) -> dict:
    prompt_matches = binding_matches = 0
    identity = Counter()
    counts = Counter()
    for paper in papers:
        pmid = str(paper["pmid"])
        source = REPO / paper["source"]
        raw = source.read_bytes()
        prompt = whole_paper.render_prompt(paper["gene"], pmid, source, raw)
        prompt_sha = hashlib.sha256(prompt.encode()).hexdigest()
        prompt_matches += (
            hashlib.sha256(raw).hexdigest() == paper["source_sha256"]
            and prompt_sha == paper["prompt_sha256"]
        )
        saved = json.loads((results / f"{pmid}.json").read_text())
        binding = saved["request_binding"]
        binding_matches += (
            binding["prompt_sha256"] == paper["prompt_sha256"]
            and binding["requested_model"] == "gpt-6.2-sol"
            and binding["reasoning_effort"] == "max"
        )
        packet = normalize(raw.decode("utf-8-sig", errors="replace"))
        for row in saved["variants"]:
            quote = row.get("evidence_quote") or ""
            identity["rows"] += 1
            identity["verbatim"] += quoted_in(quote, packet)
            for field, proof in (row.get("count_evidence") or {}).items():
                if not isinstance(proof, dict) or not proof.get("quote"):
                    continue
                text = quote if proof["quote"] == "=" else proof["quote"]
                counts["quotes"] += 1
                counts["verbatim"] += quoted_in(text, packet)
    return {
        "papers": len(papers),
        "packets_rendering_to_stored_prompt_hash": prompt_matches,
        "results_bound_to_that_prompt_sol_max": binding_matches,
        "identity_quotes": dict(identity),
        "count_evidence_quotes": dict(counts),
    }


def count_supply(score: dict) -> dict:
    """Counts against every historical row, not only the one witness per paper."""
    papers = score["paper_scores"]
    whole = score["whole_cardiac"]
    out = {
        "matched": whole["tp"],
        "unmatched": whole["fp"],
        "missed": whole["fn"],
        "papers_with_full_recall": sum(p["recall"] == 1.0 for p in papers),
        "papers_below_half_recall": sum(p["recall"] < 0.5 for p in papers),
    }
    missing = sorted(
        (
            p["count"]["carriers"]["gold_asserted"]
            - p["count"]["carriers"]["predicted"],
            p["gene"],
            p["pmid"],
        )
        for p in papers
    )[::-1]
    out["reference_rows_without_a_carrier_count"] = sum(m[0] for m in missing)
    out["largest_sources_of_missing_carrier_counts"] = [
        {"gene": gene, "pmid": pmid, "rows": rows} for rows, gene, pmid in missing[:3]
    ]
    for field in COUNT_FIELDS:
        cell = whole["count"][field]
        wrong = sum(e["field"] == field for p in papers for e in p["count_errors"])
        out[field] = {
            "reference_rows": cell["gold_asserted"],
            "supplied": cell["predicted"],
            "exact": cell["predicted"] - wrong,
            "reference_nonzero": cell["gold_asserted_nonzero"],
            "supplied_on_reference_nonzero": cell["predicted_on_nonzero_gold"],
        }
    return out


def token_calibration(papers: list[dict], results: Path, estimates: Path) -> list:
    with estimates.open(newline="") as handle:
        estimated = {
            (r["gene"], r["pmid"]): float(r["estimated_input_tokens"])
            for r in csv.DictReader(handle)
        }
    bands = {name: Counter() for _, _, name in BANDS}
    for paper in papers:
        guess = estimated.get((paper["gene"], str(paper["pmid"])))
        if guess is None:
            continue
        usage = json.loads((results / f"{paper['pmid']}.json").read_text())["usage"]
        name = next(n for low, high, n in BANDS if low <= guess < high)
        bands[name]["papers"] += 1
        bands[name]["estimated_input_tokens"] += round(guess)
        bands[name]["billed_input_tokens"] += usage["input_tokens"]
        bands[name]["billed_output_tokens"] += usage["output_tokens"]
    return [{"band": name, **dict(values)} for name, values in bands.items()]


def reference_reach(audit: Path) -> dict:
    """How many historical rows sit in papers the prepared queue would send."""
    reference = Counter()
    for gene in GENES:
        path = (
            REPO
            / f"gene_variant_fetcher_gold_standard/normalized/{gene}_recall_input.csv"
        )
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                reference[(gene, str(row["pmid"]))] += 1
    total = sum(reference.values())
    groups = defaultdict(Counter)
    seen = set()
    with audit.open(newline="") as handle:
        for row in csv.DictReader(handle):
            key = (row["gene"], row["pmid"])
            seen.add(key)
            group = groups[(row["screen"], row["index_status"])]
            group["jobs"] += 1
            group["reference_papers"] += key in reference
            group["reference_rows"] += reference.get(key, 0)
    table = [
        {
            "screen": screen,
            "index_status": status,
            **dict(values),
            "share_of_reference_rows": round(values["reference_rows"] / total, 4),
        }
        for (screen, status), values in sorted(
            groups.items(), key=lambda item: -item[1]["reference_rows"]
        )
    ]
    return {
        "reference_rows": total,
        "reference_papers": len(reference),
        "reference_rows_without_a_corpus_directory": sum(
            rows for key, rows in reference.items() if key not in seen
        ),
        "by_screen": table,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--results",
        type=Path,
        default=REPO / "validation_runs/fulltext_effort150/sol150/max",
    )
    parser.add_argument(
        "--score",
        type=Path,
        default=REPO
        / "validation_runs/fulltext_effort150/scores/sol150/pooled/score.json",
    )
    parser.add_argument(
        "--screen",
        type=Path,
        default=REPO / "tmp/effort_20261201_screen",
        help="Directory holding cardiac_source_queue.audit.csv and queue_tokens.csv",
    )
    args = parser.parse_args()
    papers = json.loads((HERE / "all150.json").read_text())["papers"]
    report = {
        "freeze_and_grounding": freeze_and_grounding(papers, args.results),
        "counts_on_every_reference_row": count_supply(
            json.loads(args.score.read_text())
        ),
        "token_estimate_against_billing": token_calibration(
            papers, args.results, args.screen / "queue_tokens.csv"
        ),
        "reference_rows_reached_by_screen": reference_reach(
            args.screen / "cardiac_source_queue.audit.csv"
        ),
    }
    text = json.dumps(report, indent=2) + "\n"
    (HERE / "scale_readiness.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
