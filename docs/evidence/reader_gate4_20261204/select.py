"""Freeze the Gate 4 sample: 60 jobs with no reference rows for the target gene.

    .venv/bin/python docs/evidence/reader_gate4_20261204/select.py

Three groups of 20 papers, matching Gate 4 in ``TASKS.md``:

1. ``different_gene`` (20): single-reference-gene papers from the 150-paper
   benchmark asked about a different cardiac gene (5 per target gene, not
   indexed under the asked gene in ``corpus/INDEX.json`` and 0 reference rows
   for it).
2. ``non_clinical`` (20): papers with 0 reference rows across all four genes,
   drawn from ``animal`` (7), ``functional`` (7) and ``review`` (6) sub-pools.
3. ``random_unreferenced`` (20): SHA-256 hash-ordered draw from all admitted
   corpus jobs with 0 reference rows for their ``(gene, pmid)``.

Every job is distinct by PMID, verified under the 350,000-token single-call
limit, and checked against live disk digests.  Makes no model call.  Writes
``jobs.jsonl`` and ``selection.json`` here; a second run verifies them.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from pipeline.whole_paper_jobs import build_jobs, read_packet  # noqa: E402
from pipeline.whole_paper_runner import prepare_jobs  # noqa: E402

SEED = "GVF-gate4-20261204"
GENES = ("KCNH2", "KCNQ1", "RYR2", "SCN5A")
PANEL = REPO / "docs/evidence/fulltext_cardiac_effort_20261201/all150.json"
INPUT_LIMIT = 350_000

REVIEW_TITLE_RE = re.compile(
    r"\b(?:mini-?review|topical\s+review|invited\s+review|systematic\s+review"
    r"|review\s+article|literature\s+review|narrative\s+review|meta-?analysis"
    r"|state[- ]of[- ]the[- ]art\s+review|:\s*a\s+review|\breview\b)\b",
    re.IGNORECASE,
)
CASE_OR_COHORT_RE = re.compile(
    r"\b(?:case\s+report|case\s+series|we\s+report|novel\s+mutation|proband"
    r"|probands|our\s+cohort|we\s+enrolled|we\s+identified|pedigree|kindred"
    r"|whole[- ]exome|whole[- ]genome|sequencing\s+in)\b",
    re.IGNORECASE,
)
FUNCTIONAL_TITLE_RE = re.compile(
    r"\b(?:patch[- ]clamp|xenopus|oocytes?|hek[- ]?293|cho\s+cells?"
    r"|molecular\s+dynamics|cryo-?em|crystal\s+structure|gating\s+kinetics"
    r"|biophysical|surface\s+membrane\s+expression|channel\s+trafficking"
    r"|site-directed\s+mutagenesis|alanine\s+scanning|late\s+sodium\s+current"
    r"|potassium\s+channel|ion\s+channel|herg|nav1\.5|kvlqt1)\b",
    re.IGNORECASE,
)
FERTILITY_NOISE_RE = re.compile(
    r"\b(?:in\s+vitro\s+fertilization|embryos?|blastocysts?|endometrial|cryopreserved)\b",
    re.IGNORECASE,
)
HUMAN_CARRIER_WORD_RE = re.compile(
    r"\b(?:patients?|probands?|case\s+report|pedigree|kindred|families|carriers?)\b",
    re.IGNORECASE,
)


def sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def extract_title(head: str) -> str:
    for line in head[:2500].splitlines()[:20]:
        s = line.strip()
        if not s or s.upper() in {"# MAIN TEXT", "# REHARVESTED FULL TEXT"}:
            continue
        if s.startswith(">"):
            continue
        cleaned = s.lstrip("#").strip()
        if len(cleaned) >= 15:
            return cleaned[:180]
    return ""


def main() -> int:
    ref: Counter = Counter()
    ref_genes_by_pmid: dict[str, set[str]] = {}
    for g in GENES:
        path = (
            REPO / f"gene_variant_fetcher_gold_standard/normalized/{g}_recall_input.csv"
        )
        with path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                p = str(row["pmid"])
                ref[g, p] += 1
                ref_genes_by_pmid.setdefault(p, set()).add(g)

    corpus_index = json.loads((REPO / "corpus/INDEX.json").read_text())["genes"]
    built = build_jobs(
        REPO / "corpus",
        GENES,
        exclude_non_article_screens=True,
        filter_non_clinical=False,
    )

    taken_pmids: set[str] = set()
    chosen: list[dict] = []

    # --- Group 1: different_gene (20 jobs, 5 per asked target gene) ---
    panel_papers = json.loads(PANEL.read_text())["papers"]
    single_gene_panel = [
        p
        for p in panel_papers
        if len(ref_genes_by_pmid.get(p["pmid"], set())) == 1
        and p["gene"] in ref_genes_by_pmid.get(p["pmid"], set())
        and (REPO / p["source"]).is_file()
    ]
    diff_pools: dict[str, list[tuple[str, dict]]] = {g: [] for g in GENES}
    for p in single_gene_panel:
        orig_gene = p["gene"]
        pmid = str(p["pmid"])
        # Quick byte cap so we never pick the 801k-token catalog.
        raw_path = REPO / p["source"]
        if raw_path.stat().st_size > 800_000:
            continue
        for target_gene in GENES:
            if target_gene == orig_gene:
                continue
            if ref[target_gene, pmid] > 0:
                continue
            if pmid in corpus_index.get(target_gene, {}):
                continue
            order = sha(f"{SEED}|different_gene|{target_gene}|{pmid}")
            diff_pools[target_gene].append((order, {**p, "asked_gene": target_gene}))

    diff_picked = 0
    for target_gene in GENES:
        got = 0
        for order, item in sorted(diff_pools[target_gene], key=lambda x: x[0]):
            if got == 5:
                break
            pmid = str(item["pmid"])
            if pmid in taken_pmids:
                continue
            live_sha, size, head = read_packet(REPO / item["source"])
            if live_sha != item["source_sha256"]:
                continue
            plan = prepare_jobs(
                [
                    {
                        "gene": target_gene,
                        "pmid": pmid,
                        "source": item["source"],
                        "source_sha256": live_sha,
                    }
                ]
            )[0]
            if plan["input_tokens"] > INPUT_LIMIT:
                continue
            taken_pmids.add(pmid)
            got += 1
            diff_picked += 1
            chosen.append(
                {
                    "gene": target_gene,
                    "pmid": pmid,
                    "group": "different_gene",
                    "subgroup": f"from_{item['gene']}",
                    "original_benchmark_gene": item["gene"],
                    "source": item["source"],
                    "source_sha256": live_sha,
                    "source_bytes": size,
                    "input_tokens": plan["input_tokens"],
                    "title": extract_title(head),
                    "selection_hash": order,
                }
            )
        if got < 5:
            raise SystemExit(f"different_gene/{target_gene}: only {got} of 5 available")

    # --- Group 2: non_clinical (20 jobs: 7 animal, 7 functional, 6 review) ---
    no_ref_all_genes = [
        j
        for j in built.jobs
        if j["pmid"] not in ref_genes_by_pmid and j["source_bytes"] <= 800_000
    ]
    sub_pools: dict[str, list[tuple[str, dict, str]]] = {
        "animal": [],
        "functional": [],
        "review": [],
    }
    for j in no_ref_all_genes:
        if j["pmid"] in taken_pmids:
            continue
        _, _, head = read_packet(REPO / j["source"])
        title = extract_title(head)
        top = head[:2500]
        opening = head[:5000]
        if j["triage_status"] in ("nonhuman_source", "nonhuman_ortholog"):
            if not CASE_OR_COHORT_RE.search(title):
                sub_pools["animal"].append(
                    (sha(f"{SEED}|animal|{j['gene']}|{j['pmid']}"), j, title)
                )
            continue
        if REVIEW_TITLE_RE.search(title) and not CASE_OR_COHORT_RE.search(opening):
            sub_pools["review"].append(
                (sha(f"{SEED}|review|{j['gene']}|{j['pmid']}"), j, title)
            )
            continue
        if (
            FUNCTIONAL_TITLE_RE.search(title)
            and not HUMAN_CARRIER_WORD_RE.search(opening)
            and not CASE_OR_COHORT_RE.search(opening)
            and not FERTILITY_NOISE_RE.search(title)
        ):
            sub_pools["functional"].append(
                (sha(f"{SEED}|functional|{j['gene']}|{j['pmid']}"), j, title)
            )

    sub_quotas = {"animal": 7, "functional": 7, "review": 6}
    non_clinical_counts = {}
    for sub, wanted in sub_quotas.items():
        got = 0
        for order, j, title in sorted(sub_pools[sub], key=lambda x: x[0]):
            if got == wanted:
                break
            if j["pmid"] in taken_pmids:
                continue
            plan = prepare_jobs(
                [
                    {
                        "gene": j["gene"],
                        "pmid": j["pmid"],
                        "source": j["source"],
                        "source_sha256": j["source_sha256"],
                    }
                ]
            )[0]
            if plan["input_tokens"] > INPUT_LIMIT:
                continue
            taken_pmids.add(j["pmid"])
            got += 1
            chosen.append(
                {
                    "gene": j["gene"],
                    "pmid": j["pmid"],
                    "group": "non_clinical",
                    "subgroup": sub,
                    "triage_status": j["triage_status"],
                    "source": j["source"],
                    "source_sha256": j["source_sha256"],
                    "source_bytes": j["source_bytes"],
                    "input_tokens": plan["input_tokens"],
                    "title": title,
                    "selection_hash": order,
                }
            )
        if got < wanted:
            raise SystemExit(f"non_clinical/{sub}: only {got} of {wanted} available")
        non_clinical_counts[sub] = {"pool": len(sub_pools[sub]), "selected": got}

    # --- Group 3: random_unreferenced (20 jobs from all admitted no-ref jobs) ---
    unref_pool = [
        (sha(f"{SEED}|random_unreferenced|{j['gene']}|{j['pmid']}"), j)
        for j in built.jobs
        if ref[j["gene"], j["pmid"]] == 0
    ]
    rand_got = 0
    for order, j in sorted(unref_pool, key=lambda x: x[0]):
        if rand_got == 20:
            break
        if j["pmid"] in taken_pmids:
            continue
        plan = prepare_jobs(
            [
                {
                    "gene": j["gene"],
                    "pmid": j["pmid"],
                    "source": j["source"],
                    "source_sha256": j["source_sha256"],
                }
            ]
        )[0]
        if plan["input_tokens"] > INPUT_LIMIT:
            continue
        _, _, head = read_packet(REPO / j["source"])
        taken_pmids.add(j["pmid"])
        rand_got += 1
        chosen.append(
            {
                "gene": j["gene"],
                "pmid": j["pmid"],
                "group": "random_unreferenced",
                "subgroup": j["body_screen"],
                "triage_status": j["triage_status"],
                "source": j["source"],
                "source_sha256": j["source_sha256"],
                "source_bytes": j["source_bytes"],
                "input_tokens": plan["input_tokens"],
                "title": extract_title(head),
                "selection_hash": order,
            }
        )
    if rand_got < 20:
        raise SystemExit(f"random_unreferenced: only {rand_got} of 20 available")

    lines = "".join(json.dumps(j, sort_keys=True) + "\n" for j in chosen)
    selection = {
        "seed": SEED,
        "jobs": len(chosen),
        "by_group": dict(Counter(j["group"] for j in chosen)),
        "by_subgroup": dict(Counter(f"{j['group']}:{j['subgroup']}" for j in chosen)),
        "by_gene": dict(Counter(j["gene"] for j in chosen)),
        "input_tokens_total": sum(j["input_tokens"] for j in chosen),
        "pools": {
            "single_gene_panel_papers": len(single_gene_panel),
            "non_clinical": non_clinical_counts,
            "unreferenced_admitted_jobs": len(unref_pool),
        },
        "corpus_index_sha256": built.summary["index_sha256"],
        "jobs_sha256": sha(lines),
    }
    sel_text = json.dumps(selection, indent=2, sort_keys=True) + "\n"
    for name, body in (("jobs.jsonl", lines), ("selection.json", sel_text)):
        target = HERE / name
        if target.exists():
            if target.read_text() != body:
                raise SystemExit(f"{name} is frozen and differs from this selection")
        else:
            target.write_text(body)
    print(sel_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
