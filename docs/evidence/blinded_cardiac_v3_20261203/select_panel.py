"""Freeze a source-only stratified panel; re-running verifies existing artifacts."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval.whole_paper import render_prompt  # noqa: E402

SEED = "GVF-blind-V3-20261203"
JOBS = ROOT / "validation_runs/reader_scale/jobs/jobs.jsonl"
ENDPOINTS = {
    "KCNH2": ("long QT syndrome", r"long[ -]?QT|LQTS|LQT2", r"KCNH2|HERG|Kv11"),
    "KCNQ1": ("long QT syndrome", r"long[ -]?QT|LQTS|LQT1", r"KCNQ1|KVLQT1|Kv7\.1"),
    "RYR2": (
        "catecholaminergic polymorphic ventricular tachycardia",
        r"catecholaminergic polymorphic|CPVT",
        r"RyR2|ryanodine receptor",
    ),
    "SCN5A": ("Brugada syndrome", r"Brugada|BrS\b", r"SCN5A|Na[Vv]1\.5"),
}
CASE = r"\bfamil(?:y|ies|ial)\b|\bcase(?:s|[- ]report)?\b|\bkindred|pedigree|proband|\b(?:a|an|one) (?:young |older |elderly |adult )?(?:patient|male|female|boy|girl|man|woman|child|infant|neonate)\b|year[- ]old"
CLINICAL = r"clinical|patients?|syndrome|tachycardia|arrhythmi|sudden (?:cardiac )?death|famil|case|cohort|phenotyp|atrial fibrillation|cardiac arrest|QT interval|cardiomyopathy|heart block|epilepsy|seizure|syncope"
NONCLINICAL = r"\b(?:review|guidelines?|consensus|commentary|mice|mouse|murine|rat|zebrafish|canine|rabbit|in vitro|in silico|oocytes?|molecular dynamics|computational|simulation|cryo-em|HEK293|systematic review|meta-analysis)\b"
NUMBER = re.compile(rb"(?<![a-zA-Z0-9])([1-9][0-9]{6,7})(?![a-zA-Z0-9])")
PRIOR_AUDIT = {
    "19841300",
    "29688407",
    "33686871",
    "30403697",
    "22338672",
    "21138517",
    "15973763",
    "18675227",
    "28491806",
    "29709101",
    "27256466",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def title_only(path):
    """Use article header only. Stop at prose or abstract, never select on findings."""
    wrappers = {
        "main text",
        "primary source",
        "full text",
        "reharvested full text",
        "article",
        "article title",
        "title",
    }
    with path.open("rb") as handle:
        for raw in range(14):
            line = handle.readline(900).decode("utf-8-sig", "replace").strip()
            if not line:
                continue
            if line.startswith(("#", "Title:", "**Title:**")):
                title = re.sub(
                    r"^(?:#+\s*|\*\*Title:\*\*\s*|Title:\s*)", "", line
                ).strip()
                if title.lower().strip(" :") in wrappers:
                    continue
                if re.search(
                    r"^(?:abstract|introduction|methods|results|discussion|supplement|section|figure|table|metadata|PMID|PMC|source|copyright|repository|reharvested|abstract-only)\b",
                    title,
                    re.I,
                ):
                    return ""
                if 18 <= len(title) <= 350:
                    return title
            elif not line.startswith(("PMID:", "DOI:", "---")):
                return ""
    return ""


def exclusions(index_ids):
    groups = defaultdict(set)
    provenance = {}

    def record(label, paths, mode):
        details = []
        for path in sorted(set(paths)):
            if not path.is_file() or path.is_relative_to(HERE):
                continue
            rel = str(path.relative_to(ROOT))
            if any(
                x in rel.lower() for x in ("answer_key", "predictions", "frozen_corpus")
            ):
                continue
            raw = path.read_bytes()
            if mode == "column":
                header = raw.splitlines()[0].decode()
                delim = "\t" if "\t" in header else ","
                with path.open() as stream:
                    ids = {
                        str(row.get("pmid") or row.get("PMID") or "")
                        for row in csv.DictReader(stream, delimiter=delim)
                    }
            else:
                ids = {m.decode() for m in NUMBER.findall(raw)}
            groups[label].update(ids & index_ids)
            details.append((rel, sha(raw)))
        provenance[label] = {
            "file_count": len(details),
            "files_and_hashes_sha256": sha(json.dumps(details).encode()),
        }

    record(
        "published_tier_registries_and_PMID_lists",
        [
            p
            for p in (ROOT / "benchmarks").rglob("*.tsv")
            if "runs" not in p.parts and "source" not in p.parts
        ]
        + list((ROOT / "benchmarks/curated_extraction_eval").glob("**/*pmid*/*.txt"))
        + list((ROOT / "benchmarks/codex_paper_eval/runs").glob("*/pmids/*.txt")),
        "numbers",
    )
    record(
        "benchmark_selection_manifests",
        list((ROOT / "benchmarks/codex_paper_eval/runs").glob("*/selection.json"))
        + list((ROOT / "benchmarks/curated_extraction_eval").glob("**/*manifest.csv"))
        + list((ROOT / "docs/evidence").glob("fulltext_cardiac*/manifest*.json"))
        + [ROOT / "tmp/working/unaffected_pilot_20261202/pilot_manifest.json"],
        "numbers",
    )
    record(
        "source_inventory_of_legacy_gold_and_150_reader_jobs",
        [
            ROOT / "corpus/gold_source_worklist.csv",
            ROOT / "docs/evidence/fulltext_cardiac_effort_20261201/source_panels.csv",
        ],
        "column",
    )
    record(
        "PMID_literals_in_repo_guidance_and_test_code",
        [
            *ROOT.glob("*.md"),
            *(ROOT / "docs").glob("*.md"),
            *(ROOT / "docs/evidence").glob("**/README.md"),
            *(ROOT / "tests").rglob("*.py"),
            *(ROOT / "tests/fixtures/pmids").glob("*.txt"),
            *(ROOT / "benchmarks/curated_extraction_eval").glob("*.py"),
            *(ROOT / "scripts").glob("*.py"),
        ],
        "numbers",
    )
    groups["fixture_and_benchmark_source_filenames"].update(
        {
            m.decode()
            for base in (
                "tests/fixtures",
                "benchmarks/curated_extraction_eval/sources",
                "benchmarks/curated_extraction_eval/negative_cases",
            )
            for p in (ROOT / base).rglob("*")
            for m in NUMBER.findall(str(p.relative_to(ROOT)).encode())
        }
        & index_ids
    )
    groups["Gemini_audit_and_pilot_PMIDs"].update(PRIOR_AUDIT)
    return set().union(*groups.values()), {
        k: {"pmids": len(v), **provenance.get(k, {})} for k, v in sorted(groups.items())
    }


def freeze(name, data):
    target = HERE / name
    raw = (json.dumps(data, indent=2, ensure_ascii=False) + "\n").encode()
    if target.exists() and target.read_bytes() != raw:
        raise ValueError(f"Frozen {name} differs from reconstruction")
    if not target.exists():
        target.write_bytes(raw)
    return sha(raw)


def main():
    jobs = [json.loads(s) for s in JOBS.read_text().splitlines()]
    ids = {j["pmid"] for j in jobs}
    metadata = HERE / "selection_metadata.json"
    snapshot = json.loads(metadata.read_text()) if metadata.is_file() else {}
    if "prior_exposure_pmids" in snapshot:
        blocked, log = (
            set(snapshot["prior_exposure_pmids"]),
            snapshot["exclusion_sources"],
        )
    else:
        blocked, log = exclusions(ids)
    used = set()
    selection = []
    sizes = {}
    for gene, (target, endpoint, gene_names) in ENDPOINTS.items():
        pool = []
        counts = Counter()
        for job in jobs:
            if job["gene"] != gene:
                continue
            counts["manifest_jobs"] += 1
            if job["pmid"] in blocked:
                continue
            if (
                job["body_screen"] != "structured_body"
                or not 12_000 <= job["source_bytes"] <= 110_000
            ):
                continue
            counts["unexposed_structured_in_size_band"] += 1
            title = title_only(ROOT / job["source"])
            if (
                not title
                or re.search(NONCLINICAL, title, re.I)
                or re.search(
                    r"stem[- ]cell|cardiomyocytes?|transgenic|cellular model|animal model|computer model",
                    title,
                    re.I,
                )
            ):
                continue
            case = bool(re.search(CASE, title, re.I)) and not re.search(
                r"case[- –]control|case[- –]cohort", title, re.I
            )
            end = bool(re.search(endpoint, title, re.I))
            named = bool(re.search(gene_names, title, re.I))
            if not (end or named) or not re.search(CLINICAL, title, re.I):
                continue
            counts["eligible_by_clinical_title"] += 1
            counts["endpoint_named"] += end
            counts["endpoint_named_case_family"] += end and case
            pool.append(
                (
                    sha(f"{SEED}|{gene}|{job['pmid']}".encode()),
                    job,
                    title,
                    case,
                    end,
                    named,
                )
            )
        sizes[gene] = counts
        pool.sort(key=lambda r: r[0])
        strata = [
            (
                "case_or_family_1",
                [
                    ("case_gene_and_endpoint", lambda c, e, n: c and e and n),
                    ("case_endpoint", lambda c, e, n: c and e),
                    ("case_gene", lambda c, e, n: c and n),
                    ("other_endpoint", lambda c, e, n: e),
                ],
            ),
            (
                "case_or_family_2",
                [
                    ("case_gene_and_endpoint", lambda c, e, n: c and e and n),
                    ("case_endpoint", lambda c, e, n: c and e),
                    ("case_gene", lambda c, e, n: c and n),
                    ("other_endpoint", lambda c, e, n: e),
                ],
            ),
            (
                "other_target_clinical",
                [
                    ("noncase_gene_and_endpoint", lambda c, e, n: e and n and not c),
                    ("noncase_endpoint", lambda c, e, n: e and not c),
                    ("any_endpoint", lambda c, e, n: e),
                    ("gene_clinical", lambda c, e, n: n),
                ],
            ),
            (
                "broader_gene_clinical",
                [
                    ("gene_named_other_endpoint", lambda c, e, n: n and not e),
                    ("gene_named", lambda c, e, n: n),
                    ("any_eligible", lambda c, e, n: True),
                ],
            ),
        ]
        for stratum, tiers in strata:
            for tier, match in tiers:
                row = next(
                    (r for r in pool if r[1]["pmid"] not in used and match(*r[3:])),
                    None,
                )
                if row:
                    break
            if row is None:
                raise ValueError(f"Insufficient eligible jobs for {gene}/{stratum}")
            order, job, title, *_ = row
            pmid = job["pmid"]
            used.add(pmid)
            source = ROOT / job["source"]
            data = source.read_bytes()
            if sha(data) != job["source_sha256"]:
                raise ValueError(f"Source digest changed for {gene}/{pmid}")
            paper = {
                k: job[k]
                for k in ("gene", "pmid", "source", "source_sha256", "source_bytes")
            }
            paper.update(
                title=title,
                target_disease=target,
                stratum=stratum,
                selection_tier=tier,
                selection_hash=order,
            )
            for v in ("v2", "v3"):
                prompt = render_prompt(
                    gene,
                    pmid,
                    source,
                    data,
                    prompt_version=v,
                    target_disease=target if v == "v3" else None,
                )
                paper[f"{v}_prompt_sha256"] = sha(prompt.encode())
            selection.append(paper)
    digest = freeze("manifest.json", {"papers": selection})
    freeze(
        "selection_metadata.json",
        {
            "seed": SEED,
            "ranking": "SHA-256 of seed|gene|PMID (UTF-8), ascending; no PMID reused across genes.",
            "input_jobs_sha256": sha(JOBS.read_bytes()),
            "parent_manifest": str(JOBS.relative_to(ROOT)),
            "eligibility": "structured_body, 12,000–110,000 packet bytes, primary header names endpoint or gene/alias and matches a clinical keyword. The selector defines regexes, fixed gene/stratum order and fallback tiers.",
            "prior_exposure_pmids": sorted(blocked),
            "prior_exposures_excluded_pmids": len(blocked),
            "exclusion_sources": log,
            "exclusions_sha256": sha("\n".join(sorted(blocked)).encode()),
            "eligibility_counts": sizes,
            "selection_uses": "Source titles, size, preexisting body screen, gene, identifiers and previous-exposure membership only.",
            "prerelease_title_QA": "Before reference or model work, the title screen was tightened to exclude cellular model studies, keep case-control titles out of the case/family stratum and prefer explicit gene plus endpoint for the first three slots. Original unreleased draft SHA-256 77464ac9afd8bdaf5a657f5bc13812957611dd1b38d0c242f2936304dc7a6e33.",
            "scope": "New to enumerated development and benchmark sets. Prior legacy pipeline contact outside these sets or foundation model pretraining cannot be ruled out.",
            "manifest_sha256": digest,
        },
    )
    print(digest)


if __name__ == "__main__":
    main()
