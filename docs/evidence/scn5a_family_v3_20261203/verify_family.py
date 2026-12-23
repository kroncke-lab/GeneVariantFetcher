"""Replay the saved Azure extraction offline and check the trusted family export."""

import argparse
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from benchmarks.codex_paper_eval.export_whole_paper import replay_trusted_paper
from benchmarks.codex_paper_eval.run_eval import matches
from benchmarks.codex_paper_eval.whole_paper_azure import save


# Independent reference, from Table 2 and section 3.5. Search the actual
# phenotype labels so a quotation about a second finding cannot stand in for it.
FIRST_BROTHER = {
    "presyncopal atrial fibrillation": r"atrial fibrillation",
    "first-degree AV block": r"first.degree (?:av|atrioventricular) block",
    "type 2 Brugada pattern": r"type 2 brugada",
    "provoked atrial flutter": r"atrial flutter",
    "negative flecainide challenge": r"flecainide.*did not induce",
    "negative ventricular stimulation": r"ventricular stimulation protocol was negative",
    "borderline AH and HV intervals": r"ah.*hv.*borderline",
    "sudden death during exercise": r"died suddenly|sudden death",
}
INDEX_BROTHER = {
    "atrial flutter": r"atrial flutter",
    "first-degree AV block": r"first.degree (?:av|atrioventricular) block",
    "intraventricular block": r"intraventricular",
    "right bundle branch block": r"right bundle branch block",
    "no resting Brugada pattern": r"no signs of any brugada pattern",
    "negative procainamide challenge": r"procainamide test was negative",
    "PR and QRS lengthening during provocation": r"qrs and pr lengthening",
    "conduction disease during electrophysiology study": r"evidence for conduction disease",
    "negative ventricular stimulation": r"ventricular stimulation protocol was negative",
    "sustained monomorphic ventricular tachycardia": r"ventricular tachycardia",
}


def has_label(person, pattern):
    return any(
        re.search(pattern, finding["phenotype"], re.I) for finding in person["findings"]
    )


def family_checks(row):
    context = row.get("phenotype_context") or {}
    people = context.get("people", [])
    partition = context.get("reported_partition") or {}
    checks = {
        "Brugada syndrome is the recorded endpoint": context.get("target_disease")
        == "Brugada syndrome",
        "12 carriers, 6 primary affected, primary unaffected unknown": (
            row.get("carriers") == 12
            and row.get("affected") == 6
            and row.get("unaffected") is None
        ),
        "published 6 Brugada-positive and 6 Brugada-negative": (
            partition.get("positive") == 6 and partition.get("negative") == 6
        ),
        "two distinct people with an adjacent finding": len(
            {p["person_label"] for p in people if p["primary_group"] == "other"}
        )
        == 2,
    }
    found = {}
    for brother, expectations, unique_finding in (
        ("first brother", FIRST_BROTHER, "presyncopal atrial fibrillation"),
        ("index brother", INDEX_BROTHER, "right bundle branch block"),
    ):
        matches = [p for p in people if has_label(p, expectations[unique_finding])]
        checks[f"{brother} has one record"] = len(matches) == 1
        if len(matches) != 1:
            continue
        person = matches[0]
        found[brother] = person["person_label"]
        checks[f"{brother} is Brugada-negative with adjacent findings"] = (
            person["target_status"] == "negative"
            and person["primary_group"] == "other"
            and bool(
                person["status_quote"] and person["linkage_quote"] and person["locator"]
            )
        )
        for name, pattern in expectations.items():
            checks[f"{brother} | {name}"] = has_label(person, pattern)
        other_exclusive = (
            r"right bundle branch block|ventricular tachycardia"
            if expectations is FIRST_BROTHER
            else r"atrial fibrillation|died suddenly"
        )
        checks[f"{brother} has no findings transferred from sibling"] = not has_label(
            person, other_exclusive
        )
        checks[f"{brother} has findings with quotes and locators"] = all(
            f["quote"].strip() and f["locator"].strip() for f in person["findings"]
        )
        qualifiers = (
            (
                ("atrial fibrillation", ("presyncopal", "16")),
                ("atrial flutter", ("provoked",)),
                ("died suddenly|sudden death", ("exercise", "21")),
            )
            if expectations is FIRST_BROTHER
            else (
                ("atrial flutter", ("22",)),
                ("right bundle branch block", ("alternating",)),
                ("ventricular tachycardia", ("sustained", "monomorphic", "shock")),
            )
        )
        for label, details in qualifiers:
            evidence = " ".join(
                f["quote"] + " " + (f["timing"] or "")
                for f in person["findings"]
                if re.search(label, f["phenotype"], re.I)
            ).lower()
            checks[f"{brother} | {label} qualifiers"] = all(
                d in evidence for d in details
            )
    checks["brothers' records are distinct"] = len(set(found.values())) == 2
    return {key: bool(value) for key, value in checks.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reader_run", type=Path)
    parser.add_argument("export_dir", type=Path)
    args = parser.parse_args()
    (paper,) = json.loads((HERE / "manifest.json").read_text())["papers"]
    gene, pmid = paper["gene"], paper["pmid"]
    result, audit, gated = replay_trusted_paper(paper, args.reader_run, args.export_dir)
    binding = result["request_binding"]
    rows = gated["post_trust_rows"][pmid]
    save(
        args.export_dir / "trusted.json", {"gene": gene, "pmid": pmid, "variants": rows}
    )
    save(args.export_dir / "adapter_audit.json", audit)
    family = [r for r in rows if matches(r["variant"], "R376H", gene)]
    checks = family_checks(family[0]) if len(family) == 1 else {}
    reader_family = [
        r for r in result["variants"] if matches(r["variant"], "R376H", gene)
    ]
    if len(family) == len(reader_family) == 1:
        source_people = reader_family[0]["phenotype_context"]["people"]
        exported = {
            p["person_label"]: p
            for p in (family[0].get("phenotype_context") or {}).get("people", [])
        }
        for person in source_people:
            target = exported.get(person["person_label"], {})
            fields = ("target_status", "status_quote", "linkage_quote", "locator")
            checks[f"{person['person_label']} | original person evidence preserved"] = (
                all(target.get(field) == person[field] for field in fields)
            )
            findings = target.get("findings", [])
            checks[
                f"{person['person_label']} | every original finding, qualifier and locator preserved"
            ] = len(findings) == len(person["findings"]) and all(
                any(
                    all(candidate.get(k) == v for k, v in original.items())
                    for candidate in findings
                )
                for original in person["findings"]
            )
            tests = [
                f
                for f in findings
                if "stimulation protocol was negative" in f["phenotype"]
            ]
            checks[
                f"{person['person_label']} | negative stimulation test carries negative polarity"
            ] = len(tests) == 1 and tests[0].get("assertion") == "negated"
    checks.update(
        {
            "one trusted p.Arg376His row": len(family) == 1,
            "second database load idempotent": gated["idempotency"]["idempotent"],
            "all masked counts have named rules": gated["trust_audit"][
                "all_masked_have_rules"
            ],
        }
    )
    report = {
        "gene": gene,
        "pmid": pmid,
        "source_sha256": paper["source_sha256"],
        "request_binding": binding,
        "response_id": result["response_id"],
        "model": result["model"],
        "usage": result["usage"],
        "db": str(gated["db_path"]),
        "trusted_variant_rows": len(rows),
        "checks": checks,
    }
    save(args.export_dir / "verification.json", report)
    save(
        args.export_dir / "trusted_family.json",
        {"gene": gene, "pmid": pmid, "variants": family},
    )
    failures = [name for name, passed in checks.items() if not passed]
    for failure in failures:
        print(f"FAILED {failure}")
    print(f"{len(checks) - len(failures)}/{len(checks)} checks passed")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
