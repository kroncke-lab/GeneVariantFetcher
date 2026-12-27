#!/usr/bin/env python3
"""Replay a completed, frozen whole-paper run without creating a client.

    .venv/bin/python scripts/score_reader_jobs.py --jobs JOBS.jsonl \
        --run-dir RUN_FOLDER --output NEW_FOLDER [--control-carriers-only]

Every manifest job must have a validated answer. A partial run is refused,
since omitted jobs could inflate agreement. Costs refer to the original
requests. The three stages reuse those requests and must not be summed.
References are provisional. The pair measure includes zero as an assertion,
requires a positive sum and retains unanswered eligible rows in its denominator.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path


def _offline(event, _args):
    if event in {"socket.connect", "socket.getaddrinfo"}:
        raise RuntimeError(f"Offline scoring blocked {event}")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.addaudithook(_offline)
    os.environ.update(
        GVF_DISABLE_GOLD_DERIVED_ALIASES="1", LITELLM_LOCAL_MODEL_COST_MAP="True"
    )

from benchmarks.codex_paper_eval import run_eval as ev  # noqa: E402
from benchmarks.codex_paper_eval.whole_paper import requested_disease  # noqa: E402
from benchmarks.codex_paper_eval.whole_paper_azure import checked_resume  # noqa: E402
from pipeline import whole_paper_runner as runner  # noqa: E402
from pipeline.reader_release import digest, release_path, verify_release  # noqa: E402
from pipeline.whole_paper_adapter import adapt_whole_paper_result, load_and_gate_gene  # noqa: E402
from scripts.run_reader_jobs import DEFAULT_RATES, read_jobs  # noqa: E402
from utils.carrier_holdout import verify_panel, check_gold
from utils.gene_metadata import default_variantfeatures_db_path  # noqa: E402
from utils.local_storage import recorded_storage_path  # noqa: E402

CONTROL_RULES = {
    "source_table_row_control_poly_v1",
    "source_table_row_control_stratum_v1",
}
OUTCOMES = ("affected", "unaffected")


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def key(row):
    return row["gene"], str(row["pmid"])


def read(path):
    return json.loads(path.read_bytes())


def dump(path, value):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def write_table(path, rows, fields=()):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else fields)
        writer.writeheader()
        writer.writerows(rows)


def hold_control_outcomes(doc):
    """Keep printed control totals. Remove imputed outcomes and their facts before SQLite.

    Only adapter-generated flags are eligible. This is an isolated sensitivity
    analysis. Independent phenotype evidence and the original response stay intact.
    """
    withheld = []
    for i, row in enumerate(doc["variants"]):
        flags = row.get("whole_paper_adapter_flags", {})
        rule = flags.get("carriers", {}).get("rule")
        if rule not in CONTROL_RULES:
            continue
        data = row["penetrance_data"]
        require(
            all(
                flags.get(f, {}).get("rule") == rule and flags[f]["raw"] is None
                for f in OUTCOMES
            ),
            "Inconsistent control projection provenance",
        )
        withheld.append(dict(index=i, rule=rule, **data))
        for field in OUTCOMES:
            data[f"{field}_count"] = None
            flags.pop(field)
            row.get("source_verified_claims", {}).pop(field, None)
        row["count_provenance"] = {
            k: v
            for k, v in row["count_provenance"].items()
            if not k.startswith(("affected_", "unaffected_"))
        }
        row["count_provenance"]["carriers_count_type"] = "per_variant_carrier"
        row["fact_provenance"] = [
            fact
            for fact in row["fact_provenance"]
            if fact["fact_type"] not in {"affected_count", "unaffected_count"}
        ]
        for fact in row["fact_provenance"]:
            if fact["fact_type"] == "total_carriers_observed":
                fact["count_type"] = "per_variant_carrier"
    return withheld


def audit_plan(manifest, run_dir, rates_file, *, carrier_holdout=False):
    """Re-render the packets and check the release, request order and final ledger."""
    lock = release_path(manifest)
    ledger_file, status_file, plan_file = (
        run_dir / n for n in ("ledger.json", "RUN_STATUS.json", "run_plan.json")
    )
    files = {
        str(p): digest(p)
        for p in (
            manifest,
            lock,
            rates_file,
            ledger_file,
            status_file,
            plan_file,
            Path(__file__),
        )
    }
    settings = read(lock)["parameters"]
    rates = read(rates_file)
    require(
        settings["rates_sha256"] == digest(rates_file),
        "Rate card differs from frozen release",
    )
    jobs = read_jobs(manifest)
    verify_panel(jobs, test=carrier_holdout)
    require(
        jobs
        and all(
            g in ev.CARDIAC_GENES and m.isascii() and m.isdigit()
            for g, m in map(key, jobs)
        ),
        "Expected cardiac gene and numeric PMID for each job",
    )
    plan = runner.prepare_jobs(jobs, prompt_version=settings["prompt_version"])
    verify_release(manifest, plan, settings, require=True)
    require(
        all(j["input_tokens"] <= settings["max_input_tokens"] for j in plan),
        "Manifest includes held over-limit packets",
    )
    expected = {f: settings[f] for f in ("model", "effort", "prompt_version")}
    expected.update(
        first_output_cap=runner.FIRST_CAP,
        retry_output_cap=runner.RETRY_CAP,
        rates_sha256=runner.sha256(json.dumps(rates, sort_keys=True).encode()),
        jobs=[
            {f: j[f] for f in ("gene", "pmid", "source_sha256", "prompt_sha256")}
            for j in plan
        ],
    )
    require(read(plan_file) == expected, "Runner plan differs from frozen requests")
    ledger, status = read(ledger_file), read(status_file)
    n = len(plan)
    entries = {key(r): r for r in ledger["jobs"]}
    require(
        ledger["state"] == status["state"] == "complete"
        and ledger["status_counts"] == status["status_counts"] == {"complete": n}
        and len(ledger["jobs"]) == status["jobs"] == status["complete"] == n
        and not status["not_complete"]
        and set(entries) == set(map(key, plan))
        and all(r["status"] == "complete" for r in entries.values()),
        "Expected a complete run with one ledger entry per frozen job",
    )
    require(
        ledger["metered_usd"] == status["metered_usd"]
        and ledger["ceiling_usd"] == status["ceiling_usd"],
        "Ledger differs from run status",
    )
    return plan, settings, rates, status, entries, files


def audit_job(root, job, settings, rates, entry, files):
    """Verify each attempted request, including failed attempts with billed usage."""
    gene, pmid = key(job)
    result = root / gene / f"{pmid}.json"
    log = root / gene / "receipts" / pmid
    version = settings["prompt_version"]
    attempts = runner.read_attempts(log)
    require(
        attempts
        and entry["attempts"] == [{"cap": a.cap, "kind": a.kind} for a in attempts]
        and attempts[-1].kind == "completed"
        and entry["served_model"] == attempts[-1].served_model,
        f"{gene} {pmid}: receipts differ from ledger",
    )
    for path in (result, *log.glob("attempt-*/*.json")):
        files[str(path)] = digest(path)
    source = recorded_storage_path(runner.REPO / job["source"])
    files[str(source)] = job["source_sha256"]
    saved = read(result)
    binding = dict(
        source_sha256=job["source_sha256"],
        prompt_sha256=job["prompt_sha256"],
        requested_model=settings["model"],
        deployment=settings["model"],
        reasoning_effort=settings["effort"],
    )
    if version != "v1":
        binding["prompt_version"] = version
    disease = requested_disease(job, version, None)
    if disease:
        binding["target_disease"] = disease
    rows = []
    for i, a in enumerate(attempts):
        step = runner.next_step(attempts[:i], False)
        binding["max_output_tokens"] = step.cap
        require(
            step.action == "send" and read(log / a.name / "request.json") == binding,
            f"{gene} {pmid}: unexpected request {a.name}",
        )
        u = a.usage or {}
        rows.append(
            dict(
                attempt=a.name,
                status=a.kind,
                cap=a.cap,
                model=a.served_model,
                effort=settings["effort"],
                input_tokens=u.get("input_tokens"),
                cached=(u.get("input_tokens_details") or {}).get("cached_tokens"),
                output_tokens=u.get("output_tokens"),
                cost=runner.list_price(a.usage, rates),
            )
        )
    final = read(log / attempts[-1].name / "response.json")
    require(
        key(saved) == key(job)
        and saved.get("response_id")
        and saved["response_id"] == final["id"]
        and saved["usage"] == final["usage"]
        and rows[-1]["cost"] is not None,
        f"{gene} {pmid}: saved result or usage mismatch",
    )
    checked_resume(
        result, log, binding, gene, pmid, prompt_version=version, saved=saved
    )
    cost = sum(r["cost"] or 0 for r in rows)
    require(
        round(cost, 6) == entry["metered_usd"], f"{gene} {pmid}: metered cost mismatch"
    )
    return saved, source, rows, cost


def valid_pair(a, b):
    return a is not None and b is not None and min(a, b) >= 0 and a + b > 0


def score_paper(gene, pmid, variants, gold):
    """Retain row indices even for duplicate reference labels. Check against score_one."""
    merged, _ = ev.merge_notation_twins(variants, gene)
    hits, extra = {}, []
    for p in merged:
        i = next(
            (
                i
                for i, g in enumerate(gold)
                if i not in hits and ev.matches(p["variant"], g["variant"], gene)
            ),
            None,
        )
        if i is None:
            extra.append(
                dict(
                    pred_variant=p["variant"],
                    **{f"pred_{f}": p.get(f) for f in ev.COUNT_FIELDS},
                )
            )
        else:
            hits[i] = p
    score = ev.score_one(gene, pmid, {"variants": variants}, gold)
    require(
        (len(hits), len(extra), len(gold) - len(hits))
        == (score["tp"], score["fp"], score["fn"]),
        "Reference matcher drift",
    )
    refs = []
    for i, g in enumerate(gold):
        p = hits.get(i, {})
        row = dict(
            ref_index=i,
            ref_variant=g["variant"],
            matched=i in hits,
            pred_variant=p.get("variant", ""),
        )
        for f in ev.COUNT_FIELDS:
            row[f"gold_{f}"] = g.get(f)
            row[f"pred_{f}"] = p.get(f)
        row["eligible"] = valid_pair(g.get("affected"), g.get("unaffected"))
        row["supplied"] = row["eligible"] and valid_pair(
            p.get("affected"), p.get("unaffected")
        )
        row["exact"] = row["supplied"] and all(g[f] == p[f] for f in OUTCOMES)
        refs.append(row)
    metrics = dict(
        reference=len(gold),
        matched=len(hits),
        unmatched=len(extra),
        missed=len(gold) - len(hits),
        returned=len(merged),
    )
    for f in ev.COUNT_FIELDS:
        gt, pr = f"gold_{f}", f"pred_{f}"
        pos = [r for r in refs if (r[gt] or 0) > 0]
        metrics[f"{f}_positive"] = len(pos)
        metrics[f"{f}_supplied"] = sum(r[pr] is not None for r in pos)
        metrics[f"{f}_exact"] = sum(r[pr] == r[gt] for r in pos)
        metrics[f"{f}_higher_at_zero"] = sum(
            r[gt] == 0 and (r[pr] or 0) > 0 for r in refs
        )
        require(
            metrics[f"{f}_supplied"] == score["count"][f]["predicted_on_nonzero_gold"],
            "Count matcher drift",
        )
    for field in ("eligible", "supplied", "exact"):
        metrics["pair_" + field] = sum(r[field] for r in refs)
    metrics.update(
        literal_match=sum(
            r["matched"]
            and r["ref_variant"].strip().lower() == r["pred_variant"].strip().lower()
            for r in refs
        ),
        complete_explicit_predictions=sum(
            valid_pair(r.get("affected"), r.get("unaffected")) for r in variants
        ),
        phenotype_assertions=sum(
            any(r.get(f) is not None for f in OUTCOMES) for r in variants
        ),
        positive_carrier_predictions=sum(
            (r.get("carriers") or 0) > 0 for r in variants
        ),
    )
    return metrics, refs, extra


def summarize(papers, keys):
    groups = defaultdict(list)
    for row in papers:
        groups[tuple(row[k] for k in keys)].append(row)
    summaries = []
    for group, rows in sorted(groups.items()):
        item = dict(zip(keys, group))
        for field, value in rows[0].items():
            if isinstance(value, (int, float)):
                item[field] = (
                    math.fsum(r[field] for r in rows)
                    if field == "cost"
                    else sum(r[field] for r in rows)
                )
        item["papers"] = len({r["pmid"] for r in rows})
        item["recall"] = (
            item["matched"] / item["reference"] if item["reference"] else None
        )
        item["precision"] = (
            item["matched"] / item["returned"] if item["returned"] else None
        )
        summaries.append(item)
    return summaries


def score_jobs(
    plan,
    raw,
    meter,
    output,
    *,
    control_carriers_only=False,
    vf_db=None,
    carrier_holdout=False,
):
    """Score preverified replies. Archive callers must first verify their receipts.

    The CLI uses audit_plan and audit_job. Archive callers with different
    receipt layouts provide the same plan, saved replies keyed by gene/PMID,
    and one numeric-cost meter record per job. All sources are bound again.
    """
    require(
        os.environ.get("GVF_DISABLE_GOLD_DERIVED_ALIASES") == "1",
        "Disable gold-derived aliases before scoring",
    )
    verify_panel(plan, test=carrier_holdout)
    vf = vf_db or default_variantfeatures_db_path()
    require(
        vf and vf.is_file(), "VariantFeatures database required for trusted scoring"
    )
    stat = vf.stat()
    rates = {key(r): r for r in meter}
    require(
        plan
        and len(plan) == len(meter) == len(rates)
        and set(map(key, plan)) == set(rates) == set(raw),
        "Jobs, ledger and replies must correspond one to one",
    )
    docs = defaultdict(list)
    papers, refs, extra, audits, predictions = [], [], [], [], []
    stages = {"raw": {}, "db_all": {}, "trusted": {}}
    files = {str(Path(__file__)): digest(Path(__file__))}
    headers = {}
    for job in plan:
        gene, pmid = k = key(job)
        require(
            gene in ev.CARDIAC_GENES and pmid.isascii() and pmid.isdigit(),
            f"Invalid cardiac job {k}",
        )
        r, reply = rates[k], raw[k]
        require(
            r["status"] == "complete" and math.isfinite(r["cost"]) and r["cost"] >= 0,
            f"Incomplete metering for {k}",
        )
        require(
            key(reply) == k
            and all(
                job[f] == reply["request_binding"][f]
                for f in ("source_sha256", "prompt_sha256")
            ),
            f"Reply binding mismatch for {k}",
        )
        headers[k] = dict(run=r["run"], group=r["group"], gene=gene, pmid=pmid)
        source = recorded_storage_path(runner.REPO / job["source"])
        files[str(source)] = job["source_sha256"]
        doc, audit = adapt_whole_paper_result(reply, source_path=source)
        if control_carriers_only:
            audit["control_outcomes_withheld"] = hold_control_outcomes(doc)
        docs[gene].append(doc)
        stages["raw"][k] = reply["variants"]
        for action, items in audit.items():
            if isinstance(items, list):
                audits.extend(
                    dict(**headers[k], action=action, detail=json.dumps(v))
                    for v in items
                )

    # load_and_gate_gene replaces an existing database, so always allocate a new root.
    dbroot = output / "db"
    dbroot.mkdir(parents=True, exist_ok=False)
    checks = {}
    for gene, batch in sorted(docs.items()):
        result = load_and_gate_gene(gene, batch, dbroot / gene, vf_db=vf)
        require(
            result["idempotency"]["idempotent"]
            and result["trust_audit"]["all_masked_have_rules"],
            f"Failed database checks for {gene}",
        )
        checks[gene] = dict(
            second_load_inserts_nothing=True,
            every_masked_count_names_its_rule=True,
            trust_reasons=result["trust_audit"]["reason_counts"],
        )
        files[str(result["db_path"])] = digest(result["db_path"])
        for stage, field in [
            ("db_all", "pre_trust_rows"),
            ("trusted", "post_trust_rows"),
        ]:
            stages[stage].update({(gene, str(m)): v for m, v in result[field].items()})
    require(
        (stat.st_size, stat.st_mtime_ns) == (vf.stat().st_size, vf.stat().st_mtime_ns),
        "VariantFeatures changed during replay",
    )
    dump(
        output / "trust.json",
        dict(
            genes=checks,
            vf_path=str(vf),
            vf_bytes=stat.st_size,
            vf_mtime_ns=stat.st_mtime_ns,
            control_carriers_only=control_carriers_only,
        ),
    )
    # Reference comparison begins only after import and trust decisions finish.
    for gene in docs:
        path = ev.gold_csv_path(ev.DEFAULT_GOLD, gene)
        if carrier_holdout:
            check_gold(gene, path)
        files[str(path)] = digest(path)
    for k, header in headers.items():
        gold = ev.load_gold(ev.DEFAULT_GOLD, *k)
        for stage, stage_rows in stages.items():
            variants = stage_rows[k]
            metrics, rows, unmatched = score_paper(*k, variants, gold)
            h = dict(**header, stage=stage)
            papers.append(
                dict(**h, status=rates[k]["status"], cost=rates[k]["cost"], **metrics)
            )
            refs.extend(dict(**h, **q) for q in rows)
            extra.extend(dict(**h, **q) for q in unmatched)
            for row in variants:
                predictions.append(
                    dict(
                        **h,
                        variant=row.get("variant"),
                        **{f: row.get(f) for f in ev.COUNT_FIELDS},
                        source_location=row.get("source_location"),
                        count_evidence=json.dumps(row.get("count_evidence") or {}),
                    )
                )
    if carrier_holdout:
        # Do not turn the test into a list of paper-specific tuning targets.
        write_table(output / "by_gene.csv", summarize(papers, ["stage", "gene"]))
        write_table(output / "aggregate.csv", summarize(papers, ["stage"]))
        return files
    base = ["run", "group", "gene", "pmid"]
    write_table(output / "by_paper.csv", papers)
    write_table(
        output / "reference_rows.csv",
        refs,
        base
        + [
            "stage",
            "ref_index",
            "ref_variant",
            "matched",
            "pred_variant",
            *(prefix + f for f in ev.COUNT_FIELDS for prefix in ("gold_", "pred_")),
            "eligible",
            "supplied",
            "exact",
        ],
    )
    write_table(
        output / "extras.csv",
        extra,
        base + ["stage", "pred_variant", *("pred_" + f for f in ev.COUNT_FIELDS)],
    )
    write_table(output / "adaptation.csv", audits, base + ["action", "detail"])
    write_table(
        output / "predictions.csv",
        predictions,
        base
        + ["stage", "variant", *ev.COUNT_FIELDS, "source_location", "count_evidence"],
    )
    write_table(output / "by_gene.csv", summarize(papers, ["group", "stage", "gene"]))
    write_table(output / "aggregate.csv", summarize(papers, ["group", "stage"]))
    return files


def score_run(args):
    require(not args.output.exists(), "Specify a new output directory")
    carrier_holdout = getattr(args, "carrier_holdout", False)
    plan, settings, rates, status, entries, files = audit_plan(
        args.jobs, args.run_dir, args.rates, carrier_holdout=carrier_holdout
    )
    if carrier_holdout and args.controls:
        raise ValueError("Test papers cannot be partitioned into ad hoc controls")
    controls = set()
    if args.controls:
        files[str(args.controls)] = digest(args.controls)
        controls = set(map(key, read_jobs(args.controls)))
        require(
            controls <= entries.keys(), "Control list includes jobs outside this run"
        )
    receipts, meter, raw = [], [], {}
    label = args.label or args.run_dir.name
    for j in plan:
        gene, pmid = k = key(j)
        entry = entries[k]
        saved, source, attempts, cost = audit_job(
            args.run_dir, j, settings, rates, entry, files
        )
        raw[k] = saved
        h = dict(
            run=label,
            group="control" if k in controls else "candidate",
            gene=gene,
            pmid=pmid,
        )
        meter.append(
            dict(
                **h,
                status=entry["status"],
                valid_within_two=len(attempts) <= 2,
                attempts=len(attempts),
                cost=cost,
                model=entry["served_model"],
                effort=settings["effort"],
                prompt=settings["prompt_version"],
                source=j["source"],
                source_sha256=j["source_sha256"],
                prompt_sha256=j["prompt_sha256"],
                seconds=entry.get("elapsed_seconds"),
            )
        )
        receipts.extend(dict(**h, **a) for a in attempts)
    total = math.fsum(row["cost"] for row in meter)
    require(
        round(total, 6) == status["metered_usd"] and total <= status["ceiling_usd"],
        "Run metering mismatch",
    )
    require(
        Counter(r["status"] for r in receipts) == status["attempt_kinds"]
        and sorted({r["model"] for r in receipts if r["model"]})
        == status["served_models"],
        "Attempt totals or served models differ",
    )
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    files.update(
        score_jobs(
            plan,
            raw,
            meter,
            out,
            control_carriers_only=args.control_carriers_only,
            vf_db=args.vf_db,
            carrier_holdout=carrier_holdout,
        )
    )
    for path, sha in files.items():
        require(digest(Path(path)) == sha, f"Input changed during scoring: {path}")
    verify_release(args.jobs, plan, settings, require=True)
    if not carrier_holdout:
        write_table(out / "receipts.csv", receipts)
        write_table(out / "jobs.csv", meter)
    if carrier_holdout:
        # Keep the audit trail without exporting individual receipt paths.
        from utils.carrier_holdout import signature

        dump(
            out / "input_hashes.json",
            {"inputs": len(files), "sha256": signature(files.items())},
        )
    else:
        dump(out / "input_hashes.json", files)
    summary = dict(
        arm=label,
        evaluation_scope="cardiac-v1"
        if carrier_holdout
        else "development_excluding_cardiac_v1",
        jobs=len(plan),
        pmids=len({j["pmid"] for j in plan}),
        by_gene=Counter(j["gene"] for j in plan),
        actual=round(total, 6),
        cap=status["ceiling_usd"],
        status=status["status_counts"],
        attempts=len(receipts),
        missing_usage=sum(r["cost"] is None for r in receipts),
        within_two=sum(r["valid_within_two"] for r in meter),
        models=status["served_models"],
        effort=settings["effort"],
        prompt_version=settings["prompt_version"],
        control_policy="control_carriers_only"
        if args.control_carriers_only
        else "original",
        reference="provisional",
        gold_derived_aliases=False,
        manifest_sha256=files[str(args.jobs)],
        release_sha256=files[str(release_path(args.jobs))],
    )
    dump(out / "operations.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--jobs", type=Path, required=True)
    parser.add_argument(
        "--carrier-holdout",
        action="store_true",
        help="Final evaluation only. Require the entire frozen test panel and report aggregate comparisons.",
    )
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--label", help="Run label, defaults to run directory name")
    parser.add_argument("--rates", type=Path, default=DEFAULT_RATES)
    parser.add_argument("--vf-db", type=Path)
    parser.add_argument(
        "--controls",
        type=Path,
        help="Manifest subset scored as a separate control group",
    )
    parser.add_argument(
        "--control-carriers-only",
        action="store_true",
        help="Withhold disease status projected solely from a study control stratum",
    )
    try:
        summary = score_run(parser.parse_args())
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
