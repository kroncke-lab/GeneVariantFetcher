"""Freeze the Gate 3 sample: 100 reference papers the reader was not developed on.

    .venv/bin/python docs/evidence/reader_gate3_20261204/select.py

Reads the corpus, the reference rows and the repository's own lists of papers
used before.  Makes no model call.  Writes ``jobs.jsonl`` and
``selection.json`` here; a second run verifies them.

A paper qualifies when the reference holds at least one row for its gene and
the whole-paper reader has not been developed or measured on it: its PMID is
in no reader evaluation manifest, no curated benchmark list, no test, script
or pipeline module, and no guidance document.  Within each source group the
first papers in SHA-256 order are taken, with no screen on gene, packet size,
completeness or content.

Papers scored in runs of the earlier pipeline are kept and flagged
(``in_earlier_scored_run``).  The trust gate, the table parser and the matcher
were tuned on those runs, but the reader, its prompt and its adapter never
read the papers.  Excluding them as well leaves a remainder that is three
quarters SCN5A, holds no KCNH2 paper and averages 1.4 reference rows a paper,
which cannot stand for the reference set.  Results are reported for both
subsets.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from pipeline.whole_paper_jobs import build_jobs  # noqa: E402

SEED = "GVF-gate3-20261204"
GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
#: Source group -> papers wanted, as Gate 3 in TASKS.md states them.
QUOTA = {
    "structured_body": 40,
    "unstructured": 30,
    "access_or_short_page": 15,
    "abstract_only": 15,
}
PMID = re.compile(rb"(?<![a-zA-Z0-9])([1-9][0-9]{6,7})(?![a-zA-Z0-9])")


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def named_in(paths, known: set[str]) -> tuple[set[str], int]:
    found: set[str] = set()
    files = 0
    for path in sorted(set(paths)):
        if not path.is_file() or path.is_relative_to(HERE):
            continue
        files += 1
        found.update(m.decode() for m in PMID.findall(path.read_bytes()))
    return found & known, files


def earlier_scored_runs(known: set[str]) -> set[str]:
    """Papers in a scored run of the earlier pipeline.  Flagged, not excluded."""
    runs = REPO / "benchmarks/codex_paper_eval/runs"
    return named_in(
        [*runs.glob("*/selection.json"), *runs.glob("*/pmids/*.txt")], known
    )[0]


def used_before(known: set[str]) -> tuple[set[str], dict]:
    """PMIDs the whole-paper reader path was developed or measured on."""
    groups: dict[str, list[Path]] = {
        "curated_benchmark_lists": list(
            (REPO / "benchmarks/curated_extraction_eval").glob("**/*pmid*/*.txt")
        )
        + list((REPO / "benchmarks/curated_extraction_eval").glob("**/*manifest.csv")),
        "reader_evaluation_manifests": list(
            (REPO / "docs/evidence").glob("*/manifest*.json")
        )
        + list((REPO / "docs/evidence").glob("*/all150.json"))
        + list((REPO / "docs/evidence").glob("*/source_panels.csv"))
        + [REPO / "tmp/working/unaffected_pilot_20261202/pilot_manifest.json"],
        "guidance_tests_and_scripts": [
            *REPO.glob("*.md"),
            *(REPO / "docs").glob("*.md"),
            *(REPO / "docs/evidence").glob("fulltext_*/*.md"),
            *(REPO / "docs/evidence").glob("blinded_cardiac_v3_20261203/*.md"),
            *(REPO / "docs/evidence").glob("scn5a_family_v3_20261203/*.md"),
            *(REPO / "docs/evidence").glob("phenotype_repair_20261204/*"),
            *(REPO / "docs/evidence").glob("reader_db_path_20261204/*"),
            *(REPO / "tests").rglob("*.py"),
            # ``*_gold_pmids.txt`` lists a gene's whole reference set.
            *(
                p
                for p in (REPO / "tests/fixtures/pmids").glob("*.txt")
                if "gold_pmids" not in p.name
            ),
            *(REPO / "benchmarks/curated_extraction_eval").glob("*.py"),
            *(REPO / "scripts").glob("*.py"),
            *(REPO / "pipeline").glob("*.py"),
        ],
    }
    blocked: set[str] = set()
    log = {}
    for label, paths in groups.items():
        found, files = named_in(paths, known)
        log[label] = {"files": files, "pmids": len(found)}
        blocked |= found
    fixtures = {
        m.decode()
        for base in (
            "tests/fixtures",
            "benchmarks/curated_extraction_eval/sources",
            "benchmarks/curated_extraction_eval/negative_cases",
        )
        for p in (REPO / base).rglob("*")
        for m in PMID.findall(str(p.relative_to(REPO)).encode())
    } & known
    log["fixture_and_benchmark_source_filenames"] = {"pmids": len(fixtures)}
    return blocked | fixtures, log


def main() -> int:
    reference: Counter = Counter()
    for gene in GENES:
        path = (
            REPO
            / f"gene_variant_fetcher_gold_standard/normalized/{gene}_recall_input.csv"
        )
        with path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                reference[gene, str(row["pmid"])] += 1

    built = build_jobs(
        REPO / "corpus",
        GENES,
        exclude_non_article_screens=False,
        filter_non_clinical=False,
    )
    group_of = {
        "structured_body": "structured_body",
        "unstructured": "unstructured",
        "access_page": "access_or_short_page",
        "abstract_or_short": "access_or_short_page",
    }
    candidates = []
    for job in built.jobs:
        candidates.append((group_of[job["body_screen"]], job))
    for item in built.acquisition:
        if item.get("reason") == "no_article_text" and item.get("source_sha256"):
            candidates.append(("abstract_only", item))

    known = {job["pmid"] for _, job in candidates}
    blocked, exclusion_log = used_before(known)
    earlier = earlier_scored_runs(known)
    pools: dict[str, list] = defaultdict(list)
    counts: dict[str, Counter] = defaultdict(Counter)
    for group, job in candidates:
        key = job["gene"], job["pmid"]
        counts[group]["packets"] += 1
        if not reference[key]:
            continue
        counts[group]["reference_papers"] += 1
        counts[group]["reference_rows"] += reference[key]
        if job["pmid"] in blocked:
            continue
        counts[group]["not_used_before"] += 1
        order = sha(f"{SEED}|{job['gene']}|{job['pmid']}".encode())
        pools[group].append((order, job))

    taken: set[str] = set()
    jobs = []
    for group, wanted in QUOTA.items():
        picked = 0
        for order, job in sorted(pools[group], key=lambda item: item[0]):
            if picked == wanted:
                break
            if job["pmid"] in taken:  # one gene per paper
                continue
            source = REPO / job["source"]
            raw = source.read_bytes()
            if sha(raw) != job["source_sha256"]:
                raise ValueError(f"{job['gene']} {job['pmid']}: packet changed")
            taken.add(job["pmid"])
            picked += 1
            jobs.append(
                {
                    "gene": job["gene"],
                    "pmid": job["pmid"],
                    "group": group,
                    "body_screen": job.get("body_screen"),
                    "source": job["source"],
                    "source_sha256": job["source_sha256"],
                    "source_bytes": len(raw),
                    "reference_rows": reference[job["gene"], job["pmid"]],
                    "in_earlier_scored_run": job["pmid"] in earlier,
                    "selection_hash": order,
                }
            )
        counts[group]["selected"] = picked
        if picked < wanted:
            raise ValueError(f"{group}: {picked} of {wanted} papers available")

    lines = "".join(json.dumps(job, sort_keys=True) + "\n" for job in jobs)
    selection = {
        "seed": SEED,
        "ranking": "SHA-256 of seed|gene|PMID, ascending, within each source group; one gene per paper",
        "quota": QUOTA,
        "groups": {group: dict(counts[group]) for group in QUOTA},
        "papers_used_before": len(blocked),
        "used_before_sources": exclusion_log,
        "used_before_sha256": sha("\n".join(sorted(blocked)).encode()),
        "corpus_index_sha256": built.summary["index_sha256"],
        "jobs_by_gene": dict(Counter(job["gene"] for job in jobs)),
        "jobs_in_earlier_scored_runs": sum(
            job["in_earlier_scored_run"] for job in jobs
        ),
        "reference_rows_selected": sum(job["reference_rows"] for job in jobs),
        "jobs_sha256": sha(lines.encode()),
    }
    text = json.dumps(selection, indent=2, sort_keys=True) + "\n"
    for name, body in (("jobs.jsonl", lines), ("selection.json", text)):
        target = HERE / name
        if target.exists() and target.read_text() != body:
            raise ValueError(f"{name} differs from the frozen selection")
        target.write_text(body)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
