"""Trace the locked reference alleles from reader JSON through the adapter and trusted export."""

import argparse
import hashlib
import json
import os
import re
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from score import (
    GROUPS,
    HERE,
    VERSIONS,
    allele_match,
    contexts,
    individual_matches,
    load,
    norm,
)
from benchmarks.codex_paper_eval.db_to_predictions import notation

PRIMARY = ("affected", "unaffected")
NONPOSITIVE = re.compile(
    r"\b(?:not|negative|without|no|absence of|absent|ruled out|possible|possibly|"
    r"borderline|uncertain|suspected|equivocal)\b",
    re.I,
)
REJECTIONS = ("rejected_ungrounded_rows", "rejected_external_db_rows")


def raw_group(person):
    """Pre-verification application of the group policy to the reader's proposed status/findings."""
    if person["target_status"] == "positive":
        return "affected"
    if any(
        f["role"] == "adjacent" and not NONPOSITIVE.search(f["phenotype"])
        for f in person["findings"]
    ):
        return "other"
    return "unaffected" if person["target_status"] == "negative" else "unknown"


def unique_people(rows, *, raw=False):
    by_label = defaultdict(list)
    for row in rows:
        for ctx in contexts(row):
            for person in ctx["people"]:
                by_label[norm(person["person_label"])].append(person)
    result = {}
    for label, people in by_label.items():
        groups = {raw_group(p) if raw else p["primary_group"] for p in people}
        result[label] = {
            "label": people[0]["person_label"],
            "group": next(iter(groups)) if len(groups) == 1 else "conflicting",
            "evidence": people,
        }
    return result


def raw_index(raw, gene, ref):
    indices = []
    for i, row in enumerate(raw):
        names = [
            row.get(f) for f in ("protein_notation", "cdna_notation", "source_notation")
        ]
        view = {**row, "merged_notations": [*names, *row["aliases"]]}
        if allele_match(gene, ref, view):
            indices.append(i)
    return indices


def trace_people(stages, reference, adjudicated):
    unions = sorted(set().union(*(people.keys() for people in stages.values())))
    flow = [
        {
            "label": next(p[k]["label"] for p in stages.values() if k in p),
            **{stage: p[k]["group"] if k in p else None for stage, p in stages.items()},
        }
        for k in unions
    ]
    # Use the same scorer and published manual alignment on the trusted end.
    # Report ambiguity explicitly if a label/anchor points to more than one person.
    links = [{"label": r["label"], "reference": r["group"]} for r in reference]
    for stage, people in stages.items():
        candidates = []
        # On the diagnostic stages, reserve exact labels for their own reference
        # person before trying a quote that might also mention a typed relative.
        direct = {
            r["label"]: set(people).intersection(
                norm(label) for label in [r["label"], *r.get("aliases", [])]
            )
            for r in reference
        }
        reserved = set().union(*direct.values()) if direct else set()
        for r in reference:
            mapping = adjudicated.get(r["label"])
            hits = [
                k
                for k, p in people.items()
                if any(individual_matches(r, item) for item in p["evidence"])
            ]
            if stage != "trusted":
                hits = sorted(direct[r["label"]]) or [
                    k for k in hits if k not in reserved
                ]
            if mapping and stage == "trusted":
                hits = [
                    k for k, p in people.items() if p["label"] == mapping["prediction"]
                ]
            elif (
                mapping
                and mapping["prediction"]
                and norm(mapping["prediction"]) in people
            ):
                hits = [norm(mapping["prediction"])]
            candidates.append(hits)
        used = Counter(k for hits in candidates for k in hits)
        for link, hits in zip(links, candidates):
            if len(hits) == 1 and used[hits[0]] == 1:
                person = people[hits[0]]
                link[stage] = {"label": person["label"], "group": person["group"]}
            else:
                link[stage] = {
                    "group": "ambiguous" if hits else "unrecovered",
                    "candidates": [people[k]["label"] for k in hits],
                }
    return flow, links


def allele_rules(audit, indices):
    rules = Counter()
    for events in audit.values():
        if not isinstance(events, list):
            continue
        for e in events:
            if not isinstance(e, dict) or e.get("row_index") not in indices:
                continue
            rules.update(e.get("rules", []))
            if e.get("rule"):
                suffix = "/" + e["field"] if e.get("field") else ""
                rules[e["rule"] + suffix] += 1
    return dict(sorted(rules.items()))


def database_evidence(db, pmid, gene, ref):
    with sqlite3.connect(f"{db.as_uri()}?mode=ro", uri=True) as con:
        con.row_factory = sqlite3.Row
        rows = con.execute(
            """
            SELECT DISTINCT v.variant_id, v.protein_notation, v.cdna_notation,
                   v.legacy_notation, v.genomic_position, v.variant_class, v.structural_description,
                   f.matched, f.fp_class, p.trust_tier, p.field_trust, p.trust_reasons,
                   ctx.context_json
            FROM variant_papers a JOIN variants v ON a.variant_id=v.variant_id
            LEFT JOIN vf_enrichment f ON f.variant_id=v.variant_id
            LEFT JOIN penetrance_data p ON p.variant_id=v.variant_id AND p.pmid=a.pmid
            LEFT JOIN variant_phenotype_context ctx ON ctx.variant_id=v.variant_id AND ctx.pmid=a.pmid
            WHERE a.pmid=? ORDER BY v.variant_id
        """,
            (pmid,),
        ).fetchall()
    out = []
    for r in rows:
        name = notation(
            r["protein_notation"],
            r["cdna_notation"],
            r["structural_description"],
            r["variant_class"],
            legacy=r["legacy_notation"],
        )
        display_name = name or r["genomic_position"]
        if display_name and allele_match(
            gene,
            ref,
            {"variant": display_name, "merged_notations": [r["genomic_position"]]},
        ):
            out.append(
                {
                    "variant": display_name,
                    "exportable_notation": name or None,
                    "variant_id": r["variant_id"],
                    "stored_person_labels": [
                        p["person_label"]
                        for p in (json.loads(r["context_json"] or "null") or {}).get(
                            "people", []
                        )
                    ],
                    "vf_matched": r["matched"],
                    "vf_class": r["fp_class"],
                    "trust_tier": r["trust_tier"],
                    "field_trust": json.loads(r["field_trust"] or "{}"),
                    "trust_reasons": json.loads(r["trust_reasons"] or "[]"),
                }
            )
    return out


def numeric(rows, *, adapted=False):
    # Keep distinct proposals visible if several spellings collide. Never sum aliases.
    values = {}
    for field in PRIMARY:
        numbers = [
            (r["penetrance_data"].get(field + "_count") if adapted else r.get(field))
            for r in rows
        ]
        values[field] = list(dict.fromkeys(numbers))
    return values


def audit_allele(arm, gene, pmid, ref, raw, trusted, adapted, db, mappings):
    key = "|".join((arm, gene, pmid, ref["variant"]))
    audit = trusted.get("adapter_audit", {})
    indices = raw_index(raw, gene, ref)
    rejects = {e["row_index"] for name in REJECTIONS for e in audit.get(name, [])}
    kept = [i for i in range(len(raw)) if i not in rejects]
    if len(kept) != len(adapted):
        raise ValueError(f"Could not trace adapter row order: {key}")
    raw_rows = [raw[i] for i in indices]
    adapted_rows = [row for i, row in zip(kept, adapted) if i in indices]
    variant_mapping = mappings.get("variants", {}).get(key)
    if variant_mapping:
        trusted_rows = [
            r
            for r in trusted["variants"]
            if r["variant"] == variant_mapping["prediction"]
        ]
    else:
        trusted_rows = [r for r in trusted["variants"] if allele_match(gene, ref, r)]
    if len(trusted_rows) > 1:
        raise ValueError(f"Resolve trusted allele alignment: {key}")
    stage_people = {
        "raw": unique_people(raw_rows, raw=True),
        "adapted": unique_people(adapted_rows),
        "trusted": unique_people(trusted_rows),
    }
    people_mappings = {
        r["label"]: mappings["people"][key + "|" + r["label"]]
        for r in ref["people"]
        if key + "|" + r["label"] in mappings.get("people", {})
    }
    flow, links = trace_people(stage_people, ref["people"], people_mappings)
    return {
        "arm": arm,
        "gene": gene,
        "pmid": pmid,
        "variant": ref["variant"],
        "reference_primary": {f: ref[f] for f in PRIMARY},
        "raw_labels": [r["variant"] for r in raw_rows],
        "adapted_rows": len(adapted_rows),
        "trusted_labels": [r["variant"] for r in trusted_rows],
        "primary": {
            "raw": numeric(raw_rows),
            "adapted": numeric(adapted_rows, adapted=True),
            "trusted": numeric(trusted_rows),
        },
        "unique_people_by_group": {
            s: dict(Counter(p["group"] for p in persons.values()))
            for s, persons in stage_people.items()
        },
        "people_flow": flow,
        "reference_people": links,
        "adapter_rules": allele_rules(audit, indices),
        "adapter_flags": [r.get("whole_paper_adapter_flags", {}) for r in adapted_rows],
        "db_evidence": database_evidence(db, pmid, gene, ref) if db else [],
    }


def report(run):
    lock_path = HERE / "reference_lock.json"
    lock = load(lock_path)
    references = {}
    for filename, digest in lock["files"].items():
        file = HERE / filename
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed locked file: {file}")
        if filename.startswith("reference_") and filename.endswith(".json"):
            for paper in load(file):
                key = (paper["gene"], str(paper["pmid"]))
                if key in references:
                    raise ValueError(f"Duplicate reference paper: {key}")
                references[key] = paper
    roster = {
        (p["gene"], str(p["pmid"])) for p in load(HERE / "manifest.json")["papers"]
    }
    if roster != set(references):
        raise ValueError("Reference and manifest rosters differ")
    trust_dir = (run / "trusted").resolve(strict=True)
    status = load(trust_dir / "status.json")
    missing = {(r["arm"], r["gene"], r["pmid"]) for r in status["missing"]}
    dbs = {
        (d["arm"], d["gene"]): Path(d["database"]).resolve(strict=True)
        for d in status["gene_checks"]
    }
    mapping_file = HERE / "alignment.json"
    mappings = load(mapping_file) if mapping_file.exists() else {}
    rows = []
    for (gene, pmid), paper in references.items():
        for arm in VERSIONS:
            if (arm, gene, pmid) in missing:
                if (run / arm / f"{pmid}.json").exists():
                    raise ValueError(f"Source changed after export: {arm} {pmid}")
                raw, trusted, adapted, db = [], {"variants": []}, [], None
            else:
                saved = load(run / arm / f"{pmid}.json")
                trusted = load(trust_dir / arm / f"{pmid}.json")
                if saved["request_binding"] != trusted["request_binding"]:
                    raise ValueError(
                        f"Raw result and trusted export differ: {arm} {pmid}"
                    )
                db = dbs[arm, gene]
                adapted = load(db.parent / "extractions" / f"{gene}_PMID_{pmid}.json")[
                    "variants"
                ]
                raw = saved["variants"]
            for ref in paper["variants"]:
                rows.append(
                    audit_allele(
                        arm, gene, pmid, ref, raw, trusted, adapted, db, mappings
                    )
                )
    by_arm = {}
    for arm in VERSIONS:
        arm_rows = [r for r in rows if r["arm"] == arm]
        agg = {}
        for stage in ("raw", "adapted", "trusted"):
            people = [p for r in arm_rows for p in r["reference_people"]]
            unique = Counter()
            for r in arm_rows:
                unique.update(r["unique_people_by_group"][stage])
            agg[stage] = {
                "unique_people_by_group": dict(unique),
                "reference_person_correct": {
                    g: sum(p["reference"] == p[stage]["group"] == g for p in people)
                    for g in GROUPS
                },
                "primary_exact": {
                    g: sum(
                        r["reference_primary"][g] is not None
                        and r["primary"][stage][g] == [r["reference_primary"][g]]
                        for r in arm_rows
                    )
                    for g in PRIMARY
                },
            }
        for before, after in (("raw", "adapted"), ("adapted", "trusted")):
            transitions = Counter(
                (p[before] or "absent") + " -> " + (p[after] or "absent")
                for r in arm_rows
                for p in r["people_flow"]
                if p[before] != p[after]
            )
            agg[before + "_to_" + after] = dict(sorted(transitions.items()))
        by_arm[arm] = agg
    return {
        "reference_lock_sha256": hashlib.sha256(lock_path.read_bytes()).hexdigest(),
        "alignment_sha256": hashlib.sha256(mapping_file.read_bytes()).hexdigest()
        if mappings
        else None,
        "method": "Diagnostic on locked alleles. Raw group is derived from the proposed target status and adjacent finding phrase before source validation. Distinct normalized labels are counted once per allele/PMID. Array [] means no matched row; [null] means a matched row abstained. Adapter rules are per allele, not adjudicated per-person causes.",
        "missing": status["missing"],
        "summary": by_arm,
        "alleles": rows,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--output", type=Path, default=HERE / "path_audit.json")
    args = ap.parse_args()
    args.output.write_text(
        json.dumps(report(args.run_dir), indent=2, ensure_ascii=False) + "\n"
    )
