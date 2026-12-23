"""Score locked reference allele cells and linked carriers against the trusted exports."""

import argparse
import csv
import hashlib
import json
import re
import sys
import unicodedata
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval.run_eval import matches

GROUPS = ("affected", "unaffected", "other", "unknown")
VERSIONS = ("v2", "v3")


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def norm(text):
    return " ".join(
        re.findall(r"[^\W_]+", unicodedata.normalize("NFKC", text or "").casefold())
    )


def allele_match(gene, reference, actual):
    return any(
        matches(a, b, gene)
        for a in [reference["variant"], *reference.get("aliases", [])]
        for b in [actual["variant"], *(actual.get("merged_notations") or [])]
        if a and b
    )


def contexts(row):
    if not row:
        return []
    return [
        c
        for c in [
            row.get("phenotype_context"),
            *(row.get("additional_phenotype_contexts") or []),
        ]
        if c
    ]


def individual_matches(ref, pred):
    labels = {norm(s) for s in [ref["label"], *ref.get("aliases", [])]} - {""}
    if norm(pred["person_label"]) in labels:
        return True
    evidence = " ".join(
        norm(s)
        for s in [
            pred["linkage_quote"],
            pred["status_quote"],
            *[f["quote"] for f in pred["findings"]],
        ]
    )
    anchor = norm(ref.get("anchor"))
    return len(anchor.split()) >= 4 and anchor in evidence


def projected_count(row, context, group):
    if row is None:
        return None
    if group in ("affected", "unaffected"):
        return row.get(group)
    if len(context) != 1:
        return None
    people = context[0]["people"]
    if (
        not people
        or row.get("carriers") != len(people)
        or any(p.get("primary_group") not in GROUPS for p in people)
        or len({norm(p["person_label"]) for p in people}) != len(people)
    ):
        return None
    return sum(p["primary_group"] == group for p in people)


def save_csv(path, rows, fields=None):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    lock = load(HERE / "reference_lock.json")
    for filename, digest in lock["files"].items():
        if hashlib.sha256((HERE / filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"changed after source-only review: {filename}")
    papers = load(HERE / "manifest.json")["papers"]
    roster = [(p["gene"], str(p["pmid"])) for p in papers]
    reference = {}
    for path in sorted(HERE.glob("reference_*.json")):
        if path.name == "reference_lock.json":
            continue
        for p in load(path):
            key = (p["gene"], str(p["pmid"]))
            if key in reference:
                raise ValueError(f"duplicate reference {key}")
            reference[key] = p
    if set(roster) != set(reference) or len(roster) != len(set(roster)):
        raise ValueError("Reference and manifest rosters differ")
    # After reference lock, an adjudication can resolve equivalent labels/notations
    # or reject a spurious automatic match. Never edit a reference class or count.
    mapping_path = HERE / "alignment.json"
    mappings = load(mapping_path) if mapping_path.exists() else {}
    cells, people_rows, identities, extra_people, extra_variants = [], [], [], [], []
    for gene, pmid in roster:
        for arm in VERSIONS:
            path = args.run_dir / "trusted" / arm / f"{pmid}.json"
            predictions = load(path)["variants"] if path.exists() else []
            used_variants = set()
            for ref in reference[gene, pmid]["variants"]:
                key = "|".join([arm, gene, pmid, ref["variant"]])
                base = dict(arm=arm, gene=gene, pmid=pmid, variant=ref["variant"])
                candidates = [
                    i
                    for i, row in enumerate(predictions)
                    if allele_match(gene, ref, row)
                ]
                if key in mappings.get("variants", {}):
                    target = mappings["variants"][key]["prediction"]
                    candidates = [
                        i
                        for i, row in enumerate(predictions)
                        if row["variant"] == target
                    ]
                if len(candidates) > 1 or (
                    candidates and candidates[0] in used_variants
                ):
                    raise ValueError(f"Resolve allele alignment {key}: {candidates}")
                row = predictions[candidates[0]] if candidates else None
                used_variants.update(candidates)
                identities.append(
                    dict(
                        **base,
                        matched=int(row is not None),
                        prediction=row["variant"] if row else "",
                    )
                )
                ctx = contexts(row)
                for group in GROUPS:
                    truth, pred = ref[group], projected_count(row, ctx, group)
                    cells.append(
                        dict(
                            **base,
                            group=group,
                            reference=truth,
                            predicted=pred,
                            eligible=truth is not None,
                            exact=truth is not None and truth == pred,
                        )
                    )
                predicted = [p for c in ctx for p in c["people"]]
                used = set()
                for r in ref["people"]:
                    pk = key + "|" + r["label"]
                    ix = [
                        j for j, p in enumerate(predicted) if individual_matches(r, p)
                    ]
                    if pk in mappings.get("people", {}):
                        target = mappings["people"][pk]["prediction"]
                        ix = [
                            j
                            for j, p in enumerate(predicted)
                            if p["person_label"] == target
                        ]
                    if len(ix) > 1 or (ix and ix[0] in used):
                        raise ValueError(f"Resolve person alignment {pk}: {ix}")
                    used.update(ix)
                    pred = predicted[ix[0]] if ix else {}
                    people_rows.append(
                        dict(
                            **base,
                            person=r["label"],
                            reference=r["group"],
                            predicted=pred.get("primary_group", "unrecovered"),
                            predicted_person=pred.get("person_label", ""),
                        )
                    )
                for j, person in enumerate(predicted):
                    if j not in used:
                        extra_people.append(
                            dict(
                                **base,
                                person=person["person_label"],
                                group=person["primary_group"],
                            )
                        )
            for i, row in enumerate(predictions):
                if i not in used_variants:
                    extra_variants.append(
                        dict(
                            arm=arm,
                            gene=gene,
                            pmid=pmid,
                            variant=row["variant"],
                            no_reference_alleles=not reference[gene, pmid]["variants"],
                        )
                    )
    save_csv(HERE / "cells.csv", cells)
    save_csv(HERE / "people.csv", people_rows)
    save_csv(HERE / "identities.csv", identities)
    save_csv(
        HERE / "unmatched_people.csv",
        extra_people,
        ["arm", "gene", "pmid", "variant", "person", "group"],
    )
    save_csv(
        HERE / "unmatched_variants.csv",
        extra_variants,
        ["arm", "gene", "pmid", "variant", "no_reference_alleles"],
    )
    scores = {}
    for arm in VERSIONS:
        scores[arm] = {}
        for group in GROUPS:
            selected = [c for c in cells if c["arm"] == arm and c["group"] == group]
            eligible = [c for c in selected if c["eligible"]]
            people = [
                p for p in people_rows if p["arm"] == arm and p["reference"] == group
            ]
            scores[arm][group] = dict(
                exact=sum(c["exact"] for c in eligible),
                eligible=len(eligible),
                supplied=sum(c["predicted"] is not None for c in eligible),
                issued_on_indeterminate=sum(
                    c["predicted"] is not None for c in selected if not c["eligible"]
                ),
                people_correct=sum(p["reference"] == p["predicted"] for p in people),
                people_total=len(people),
                papers_with_people=len({p["pmid"] for p in people}),
                outcomes=dict(Counter(p["predicted"] for p in people)),
            )
    (HERE / "scores.json").write_text(json.dumps(scores, indent=2) + "\n")
    by_paper = []
    for gene, pmid in roster:
        for arm in VERSIONS:
            units = [i for i in identities if i["pmid"] == pmid and i["arm"] == arm]
            paper = dict(
                gene=gene,
                pmid=pmid,
                arm=arm,
                alleles=len(units),
                alleles_recovered=sum(i["matched"] for i in units),
            )
            for group in GROUPS:
                counted = [
                    c
                    for c in cells
                    if c["pmid"] == pmid
                    and c["arm"] == arm
                    and c["group"] == group
                    and c["eligible"]
                ]
                classified = [
                    p
                    for p in people_rows
                    if p["pmid"] == pmid and p["arm"] == arm and p["reference"] == group
                ]
                paper[group + "_count_eligible"] = len(counted)
                paper[group + "_count_exact"] = sum(c["exact"] for c in counted)
                paper[group + "_people_eligible"] = len(classified)
                paper[group + "_people_correct"] = sum(
                    p["predicted"] == group for p in classified
                )
            by_paper.append(paper)
    save_csv(HERE / "by_paper.csv", by_paper)
    print(json.dumps(scores, indent=2))


if __name__ == "__main__":
    main()
