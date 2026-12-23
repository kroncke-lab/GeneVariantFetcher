"""Rebuild cost ledgers from benchmark-local provider receipts. No account-wide logs."""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PRIOR = ROOT / "validation_runs/fulltext52"
NEXT = ROOT / "validation_runs/fulltext_next50"
RATE_CARD = json.loads((HERE / "cost_rates.json").read_text())
RATES = RATE_CARD["models"]
METERS = ("input", "cache_read", "cache_write", "output")
COLUMNS = (
    "scope",
    "pmid",
    "model",
    "status",
    "mode",
    "receipt_sha256",
    "request_key",
    "input_total",
    "input",
    "cache_read",
    "cache_write",
    "output",
    "reasoning",
    "cache_partition",
    "context_price",
    "cli_footer",
    "list_usd",
    "codex_equiv_usd",
    "codex_equiv_credits",
)
HISTORY = (
    "baseline",
    "baseline_replacement",
    "baseline_strict",
    "baseline_retry",
    "baseline_retry2",
    "baseline_retry3",
    "candidate",
    "candidate_replacement",
    "candidate_strict",
    "candidate_retry",
    "candidate_retry2",
    "allele_guard",
    "allele_guard_strict",
    "final",
    "final_strict",
    "final_paired",
    "final_paired_refresh",
    "final_catalog",
    "final_catalog_final",
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_text())


def key(identifier):
    return digest(identifier.encode()) if identifier else ""


def family(model):
    name = (model or "").lower()
    return next((m for m in RATES if m in name), model or "unknown")


def metered(scope, pmid, model, status, mode, receipt, identifier, usage):
    model = family(model)
    item = dict(
        scope=scope,
        pmid=str(pmid),
        model=model,
        status=status,
        mode=mode,
        receipt_sha256=receipt,
        request_key=key(identifier),
    )
    if not usage:
        return item
    supplied = usage.get("input_tokens", usage.get("prompt_tokens"))
    if supplied is None:
        raise ValueError(f"unrecognized provider input fields: {list(usage)}")
    details = (
        usage.get("input_tokens_details") or usage.get("prompt_tokens_details") or {}
    )
    cached = details.get("cached_tokens", usage.get("cached_input_tokens"))
    written = (
        details.get("cache_write_tokens", usage.get("cache_write_input_tokens")) or 0
    )
    output = usage.get("output_tokens", usage.get("completion_tokens"))
    if usage.get("total_tokens") is not None:
        # Grok lists reasoning separately from completion_tokens; other providers
        # include it. total - input bills each emitted token once for all four.
        output = usage["total_tokens"] - supplied
    thought = (
        usage.get("output_tokens_details")
        or usage.get("completion_tokens_details")
        or {}
    )
    item.update(
        input_total=supplied,
        input=supplied - (cached or 0) - written,
        cache_read=cached or 0,
        cache_write=written,
        output=output,
        reasoning=thought.get(
            "reasoning_tokens",
            usage.get("reasoning_tokens", usage.get("reasoning_output_tokens")),
        ),
        cache_partition="reported"
        if cached is not None
        else "unknown_read_assumed_standard",
    )
    if output is None or any(item[k] < 0 for k in METERS):
        raise ValueError(f"invalid token account for {scope}/{pmid}/{model}")
    if model == "codex-astra-ultra":
        item["context_price"] = "codex_standard_equivalent"
        reference = RATE_CARD["codex_reference"]
        for source, field in (
            ("usd_per_million", "codex_equiv_usd"),
            ("credits_per_million", "codex_equiv_credits"),
        ):
            rate = reference[source]
            amount = (
                sum(Decimal(item[k]) * Decimal(str(rate[k])) for k in METERS) / 10**6
            )
            item[field] = format(amount, ".9f")
        return item
    tariff = RATES[model]
    threshold = tariff.get("long_context_min_input_tokens")
    long_context = threshold is not None and supplied >= threshold
    item["context_price"] = "long" if long_context else "standard"
    values = tariff["long_meters" if long_context else "meters"]
    for k in METERS:
        if item[k] and k not in values:
            raise ValueError(f"no {k} retail rate for {model}")
    usd = sum(
        Decimal(item[k]) * Decimal(str(values[k]["usd_per_million"])) for k in values
    ) / Decimal(10**6)
    item["list_usd"] = format(usd, ".9f")
    return item


def azure_attempts(papers, panel):
    prior = panel == "prior"
    root = PRIOR / "azure/primary" if prior else NEXT / "azure"
    lock = read(PRIOR / "azure/sealed_primary/LOCK.json")["papers"] if prior else {}
    capacity_file = HERE / "azure_capacity.json"
    capacity = read(capacity_file) if not prior and capacity_file.exists() else None
    for pmid, paper in papers.items():
        if prior:
            attempts = lock[pmid]["attempts"]
            selected = {x["attempt_dir"] for x in attempts if x["selected"]}
            paths = [root / "receipts" / pmid / x["attempt_dir"] for x in attempts]
            sealed = {x["attempt_dir"]: x.get("response_sha256") for x in attempts}
            output_id = None
        else:
            requests = sorted(
                (root / "receipts" / pmid).glob("attempt-*/request.json"),
                key=lambda f: (f.stat().st_mtime_ns, f.parent.name),
            )
            paths = [f.parent for f in requests]
            output = root / f"{pmid}.json"
            retained = read(output) if output.exists() else {}
            output_id = (
                retained.get("response_id")
                if retained.get("completion_status") != "failed"
                else None
            )
            selected, sealed = set(), {}
        for attempt_number, path in enumerate(paths, start=1):
            request = path / "request.json"
            if not request.is_file():  # atomic writes may still be in flight
                continue
            if read(request)["source_sha256"] != paper["source_sha256"]:
                raise ValueError(f"Azure source mismatch {pmid}")
            response = path / "response.json"
            error = path / "error.json"
            raw = read(response) if response.exists() else {}
            sha = digest(
                (response if raw else error if error.exists() else request).read_bytes()
            )
            if sealed.get(path.name) and sealed[path.name] != sha:
                raise ValueError(f"Azure receipt changed {pmid}")
            status = raw.get("status") or (
                read(error).get("error_type") if error.exists() else "pending"
            )
            chosen = (
                path.name in selected
                if prior
                else bool(output_id and raw.get("id") == output_id)
            )
            item = metered(
                "azure_all_attempts",
                pmid,
                raw.get("model") or "gpt-6.2-astra",
                status,
                "selected" if chosen else "other_attempt",
                sha,
                raw.get("id") or path.name,
                raw.get("usage"),
            )
            yield item
            if capacity:
                original = (
                    pmid != str(capacity["pmid"])
                    or attempt_number <= capacity["outcomes_at_original_capacity"]
                )
                scope = (
                    "azure_original_capacity" if original else "azure_capacity_retry"
                )
                yield {**item, "scope": scope}
            if chosen:
                yield {**item, "scope": "azure_selected"}


def check_azure_seal(papers, manifest, rows):
    """Bind final cost to every request in the independent extraction release."""
    path = HERE / "azure_receipts.json"
    seal = read(path)
    assert seal["manifest_sha256"] == digest(manifest.read_bytes())
    assert {p["pmid"] for p in seal["papers"]} == set(papers)
    expected = Counter()
    for p in seal["papers"]:
        pmid = p["pmid"]
        base = NEXT / "azure/receipts" / pmid
        assert {a["folder"] for a in p["attempts"]} == {
            f.name for f in base.glob("attempt-*")
        }
        for a in p["attempts"]:
            folder = base / a["folder"]
            assert digest((folder / "request.json").read_bytes()) == a["request_sha256"]
            if a.get("response_sha256"):
                h = digest((folder / "response.json").read_bytes())
                assert h == a["response_sha256"]
            else:
                h = digest((folder / "error.json").read_bytes())
            expected[(pmid, h)] += 1
        chosen = [
            r for r in rows if r["scope"] == "azure_selected" and r["pmid"] == pmid
        ]
        if p["selected"]:
            assert len(chosen) == 1 and chosen[0]["request_key"] == key(
                p["selected"]["response_id"]
            )
        else:
            assert not chosen
    actual = Counter(
        (r["pmid"], r["receipt_sha256"])
        for r in rows
        if r["scope"] == "azure_all_attempts"
    )
    assert actual == expected
    assert seal["completed"] == sum(r["scope"] == "azure_selected" for r in rows)
    return path


def capacity_probes():
    """Small deployment probes have their own scope outside clinical extraction."""
    seen = set()
    for file in sorted(
        [*HERE.glob("azure*quota_probe.json"), *HERE.glob("azure_capacity*.json")]
    ):
        if not file.is_file():
            continue
        record = read(file)
        probes = (
            [record]
            if file.name.endswith("quota_probe.json")
            else record.get("probes", [])
        )
        for n, probe in enumerate(probes):
            identity = probe.get("response_id") or f"{file.stem}/{n}"
            assert identity not in seen
            seen.add(identity)
            raw = json.dumps(probe, sort_keys=True, separators=(",", ":")).encode()
            yield metered(
                "azure_quota_probes",
                record.get("pmid", "33500567"),
                "gpt-6.2-astra",
                probe.get("status") or probe.get("error") or "probe",
                file.stem,
                digest(raw),
                identity,
                probe.get("usage"),
            )


def historical_gvf(papers):
    base = PRIOR / "repo"
    plans = {s: read(base / f"{s}_source_plan.json") for s in ("baseline", "catalog")}
    replay = Counter()
    for line in (base / "final_catalog/request_reuse.jsonl").read_text().splitlines():
        rec = json.loads(line)
        if rec["mode"] == "exact_response_replay" and str(rec["pmid"]) in papers:
            env = read(ROOT / rec["source_trace"])["response"]["envelope"]
            replay[(str(rec["pmid"]), env["id"])] += 1
    dedup = {}
    for run in HISTORY:
        for trace in sorted((base / run / "traces").glob("*/*/*.json")):
            pmid = trace.parent.name
            if pmid not in papers:
                continue
            raw = trace.read_bytes()
            data = json.loads(raw)
            if data["record_type"] != "llm_call":
                continue
            ctx, resp = data["context"], data["response"]
            assert str(ctx["pmid"]) == pmid and ctx["gene"] == papers[pmid]["gene"]
            env = resp.get("envelope") or {}
            rid = env.get("id")
            usage = env.get("usage") or resp.get("usage")
            item = metered(
                "",
                pmid,
                env.get("model") or ctx.get("model"),
                "success" if resp["success"] else "trace_error",
                run,
                digest(raw),
                rid,
                usage,
            )
            if rid and usage:
                if rid in dedup:
                    old = dedup[rid]
                    assert all(
                        old[k] == item[k]
                        for k in (*METERS, "list_usd", "pmid", "model")
                    )
                else:
                    dedup[rid] = item
            else:
                # No physical identifier on failed traces. SDK retries at the time
                # had no separate meter; these logical errors are not deduplicable.
                yield {**item, "scope": "gvf_historical_unidentified_traces"}
            if plans["baseline"][pmid] == run:
                yield {**item, "scope": "gvf_baseline_pass"}
            if plans["catalog"][pmid] == run:
                pair = (pmid, rid)
                reused = replay[pair] > 0
                if reused:
                    replay[pair] -= 1
                candidate = {
                    **item,
                    "scope": "gvf_final_pass",
                    "mode": "replay" if reused else "live",
                }
                yield candidate
                if not reused:
                    yield {**candidate, "scope": "gvf_final_increment"}
    assert not +replay
    for row in dedup.values():
        yield {**row, "scope": "gvf_historical_distinct_responses"}


def native(papers, prior):
    for pmid in papers:
        if prior:
            available = [
                PRIOR / arm / "runtime" / pmid / "stderr.log"
                for arm in ("astra", "astra_strict")
            ]
            (path,) = [p for p in available if p.exists()]
            raw = path.read_bytes()
            footer = re.search(rb"tokens used\s*\n\s*([\d,]+)\s*$", raw)
            if not footer:
                raise ValueError(f"missing Codex footer {pmid}")
            yield dict(
                scope="codex_cli",
                pmid=pmid,
                model="codex-astra-ultra",
                mode="selected",
                status="turn_completed",
                receipt_sha256=digest(raw),
                cli_footer=int(footer[1].replace(b",", b"")),
            )
        else:
            output = NEXT / "codex" / f"{pmid}.json"
            selected = (
                (read(output).get("run_provenance") or {}).get("attempt")
                if output.exists()
                else None
            )
            for path in sorted(
                (NEXT / "codex/runtime" / pmid).glob("attempt-*/events.jsonl")
            ):
                raw = path.read_bytes()
                done = []
                for line in raw.splitlines():
                    try:
                        event = json.loads(line)
                    except ValueError:
                        continue
                    if event.get("type") == "turn.completed":
                        done.append(event["usage"])
                for u in done or [None]:
                    yield metered(
                        "codex_cli",
                        pmid,
                        "codex-astra-ultra",
                        "turn_completed" if u else "missing_usage",
                        "selected" if selected == path.parent.name else "other_attempt",
                        digest(raw),
                        path.parent.name,
                        u,
                    )


def transport_diagnostics(papers):
    """The resumed CLI reports cumulative session usage in each completed turn."""
    for attempt in sorted(NEXT.glob("codex_transport_[0-9]*/attempt-*")):
        request = read(attempt / "request.json")
        pmid = str(request["pmid"])
        assert papers[pmid]["source_sha256"] == request["source_sha256"]
        previous = {}
        for path in sorted(
            attempt.glob("turn-*/events.jsonl"), key=lambda p: int(p.parent.name[5:])
        ):
            raw = path.read_bytes()
            completed = [
                x["usage"]
                for line in raw.splitlines()
                if line.endswith(b"}")
                and (x := json.loads(line)).get("type") == "turn.completed"
            ]
            totals = completed[0] if completed else {}
            assert len(completed) <= 1
            delta = {k: v - previous.get(k, 0) for k, v in totals.items()}
            assert all(v >= 0 for v in delta.values())
            if totals:
                previous = totals
            yield metered(
                "codex_transport_diagnostic",
                pmid,
                "codex-astra-ultra",
                "turn_completed" if totals else "missing_usage",
                path.parent.name,
                digest(raw),
                attempt.name + "/" + path.parent.name,
                delta,
            )


def wire(papers, runs):
    ids, done = set(), set()
    started = {}
    for run in runs:
        path = NEXT / run / "provider_usage.jsonl"
        for raw in path.read_bytes().splitlines():
            event = json.loads(raw)
            pid = event["physical_request_id"]
            pmid = str(event["pmid"])
            if pmid not in papers:
                raise ValueError(
                    f"physical request not assigned to replication panel: {pmid}"
                )
            if event["event"] == "sent":
                assert pid not in ids
                ids.add(pid)
                started[pid] = (event, raw, run)
                continue
            assert pid in ids and pid not in done
            done.add(pid)
            yield metered(
                "gvf_physical",
                pmid,
                event.get("served_model") or event["requested_model"],
                str(event.get("status") or event.get("error_class") or event["event"]),
                run,
                digest(raw),
                pid,
                event.get("usage"),
            )
    for pid in sorted(ids - done):
        event, raw, run = started[pid]
        yield metered(
            "gvf_physical",
            event["pmid"],
            event["requested_model"],
            "pending",
            run,
            digest(raw),
            pid,
            None,
        )


def stats(rows):
    amounts = [Decimal(x["list_usd"]) for x in rows if "list_usd" in x]
    by_paper = defaultdict(Decimal)
    for x in rows:
        if "list_usd" in x:
            by_paper[x["pmid"]] += Decimal(x["list_usd"])
    return {
        "paper_ids": len({x["pmid"] for x in rows}),
        "requests_or_events": len(rows),
        "priced": len(amounts),
        "list_usd": float(sum(amounts)) if amounts else None,
        "priced_papers": len(by_paper),
        "median_usd_per_priced_paper": float(median(by_paper.values()))
        if by_paper
        else None,
        "status": dict(sorted(Counter(x["status"] for x in rows).items())),
        "mode": dict(sorted(Counter(x["mode"] for x in rows).items())),
        "context_price": dict(
            sorted(
                Counter(
                    x["context_price"] for x in rows if x.get("context_price")
                ).items()
            )
        ),
        "max_input_per_request": max(
            (x["input_total"] for x in rows if "input_total" in x), default=None
        ),
        **{
            k: float(sum(Decimal(x[k]) for x in rows if x.get(k)))
            for k in ("codex_equiv_usd", "codex_equiv_credits")
            if any(x.get(k) for x in rows)
        },
        "unknown_cache_input_tokens": sum(
            x.get("input_total", 0)
            for x in rows
            if x.get("cache_partition") == "unknown_read_assumed_standard"
        ),
        "reasoning_exceeds_billed_output": sum(
            x.get("reasoning") is not None and x["reasoning"] > x["output"]
            for x in rows
        ),
        "tokens": {
            k: sum(x[k] for x in rows if x.get(k) is not None)
            for k in ("input_total", *METERS, "reasoning", "cli_footer")
            if any(x.get(k) is not None for x in rows)
        },
    }


def paper_costs(panel, papers, rows, gvf_closed):
    gvf_scope = "gvf_final_pass" if panel == "prior" else "gvf_physical"
    for pmid, paper in papers.items():
        data = {"gene": paper["gene"], "pmid": pmid}
        for label, scope in (
            ("gvf", gvf_scope),
            ("azure_all", "azure_all_attempts"),
            ("azure_selected", "azure_selected"),
            ("codex", "codex_cli"),
        ):
            subset = [r for r in rows if r["scope"] == scope and r["pmid"] == pmid]
            key = "codex_equiv_usd" if label == "codex" else "list_usd"
            priced = [Decimal(x[key]) for x in subset if key in x]
            no_gvf_calls = label == "gvf" and gvf_closed and not subset
            data[label + "_attempts"] = len(subset)
            data[label + "_priced"] = len(priced)
            data[label + ("_equivalent_usd" if label == "codex" else "_list_usd")] = (
                format(sum(priced, Decimal(0)), ".9f") if priced or no_gvf_calls else ""
            )
        yield data


def audit_saved(panel, manifest, folder):
    """Verify arithmetic and provenance bindings from the released, text-free files."""
    report = read(folder / f"{panel}_cost_summary.json")
    csv_path = folder / f"{panel}_cost_calls.csv"
    assert digest(csv_path.read_bytes()) == report["ledger_sha256"]
    by_paper_path = folder / f"{panel}_cost_per_paper.csv"
    assert digest(by_paper_path.read_bytes()) == report["per_paper_sha256"]
    assert digest(manifest.read_bytes()) == report["manifest_sha256"]
    assert digest((HERE / "cost_rates.json").read_bytes()) == report["rates_sha256"]
    for source_key, expected in report["input_receipts"].items():
        release_path = ROOT / source_key
        if release_path.parent == HERE:
            assert digest(release_path.read_bytes()) == expected
    roster = {str(p["pmid"]) for p in read(manifest)["papers"]}
    per_scope = defaultdict(list)
    with csv_path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            assert row["pmid"] in roster and re.fullmatch(
                r"[a-f0-9]{64}", row["receipt_sha256"]
            )
            for name in ("input_total", *METERS, "reasoning", "cli_footer"):
                row[name] = int(row[name]) if row[name] else None
            if row["input_total"] is not None:
                assert row["input_total"] == sum(row[k] for k in METERS[:3])
                if row["reasoning"] is not None:
                    assert row["reasoning"] >= 0
                if row["model"] == "codex-astra-ultra":
                    reference = RATE_CARD["codex_reference"]["usd_per_million"]
                    value = row["codex_equiv_usd"]
                    assert not row["list_usd"]
                else:
                    tariff = RATES[row["model"]]
                    threshold = tariff.get("long_context_min_input_tokens")
                    long = threshold is not None and row["input_total"] >= threshold
                    assert row["context_price"] == ("long" if long else "standard")
                    fees = tariff["long_meters" if long else "meters"]
                    reference = {k: v["usd_per_million"] for k, v in fees.items()}
                    value = row["list_usd"]
                assert Decimal(value) == sum(
                    Decimal(row[k]) * Decimal(str(rate))
                    for k, rate in reference.items()
                ) / Decimal(10**6)
            per_scope[row["scope"]].append(
                {k: v for k, v in row.items() if v not in ("", None)}
            )
    assert set(per_scope) == set(report["scopes"])
    for scope, data in per_scope.items():
        expected = report["scopes"][scope]
        assert stats(data) == {k: v for k, v in expected.items() if k != "by_model"}
        for model, bucket in expected["by_model"].items():
            assert stats([r for r in data if r["model"] == model]) == bucket
    papers = {str(p["pmid"]): p for p in read(manifest)["papers"]}
    expected = list(
        paper_costs(
            panel,
            papers,
            [r for segment in per_scope.values() for r in segment],
            report["gvf_run_closed"],
        )
    )
    with by_paper_path.open(newline="") as handle:
        assert list(csv.DictReader(handle)) == [
            {k: str(v) for k, v in r.items()} for r in expected
        ]
    print(f"Verified all {sum(map(len, per_scope.values())):,} ledger rows in {panel}.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("panel", choices=("prior", "replication"))
    ap.add_argument("--output", type=Path, default=HERE)
    ap.add_argument("--gvf-runs", nargs="+", default=["gvf_blocked_network", "gvf"])
    ap.add_argument(
        "--audit",
        action="store_true",
        help="Verify the released tables without raw receipts",
    )
    args = ap.parse_args()
    prior = args.panel == "prior"
    manifest = (
        HERE.parent / "fulltext_cardiac_20261130/manifest.strict.json"
        if prior
        else HERE / "manifest.json"
    )
    if args.audit:
        audit_saved(args.panel, manifest, args.output)
        return
    papers = {str(p["pmid"]): p for p in read(manifest)["papers"]}
    assert len(papers) == 50
    rows = list(azure_attempts(papers, args.panel))
    rows += list(historical_gvf(papers) if prior else wire(papers, args.gvf_runs))
    rows += list(native(papers, prior))
    gvf_closed = prior
    if not prior:
        gvf_lock = NEXT / "gvf/lock.json"
        audit = NEXT / "gvf_usage.final.json"
        if gvf_lock.is_file() and audit.is_file():
            lock = read(gvf_lock)
            assert lock["provider_usage_sha256"] == digest(
                (NEXT / "gvf/provider_usage.jsonl").read_bytes()
            )
            assert lock["manifest_sha256"] == digest(manifest.read_bytes())
            physical = read(audit)
            assert physical["totals"]["in_flight"] == 0
            assert physical["trace_audit"]["trace_id_without_wire"] == 0
            assert physical["trace_audit"]["wire_id_without_trace"] == 0
            assert set(str(NEXT / run) for run in args.gvf_runs) == {
                str(ROOT / entry["run"]) for entry in physical["ledgers"]
            }
            assert all(
                entry["meter_sha256"]
                == digest((ROOT / entry["run"] / "provider_usage.jsonl").read_bytes())
                for entry in physical["ledgers"]
            )
            gvf_closed = True
        rows += list(transport_diagnostics(papers))
        rows += list(capacity_probes())
        if args.output.resolve() == HERE:
            azure_seal = check_azure_seal(papers, manifest, rows)
            if not gvf_closed:
                raise ValueError("GVF meter reconciliation is still pending")
            for label in ("azure_all_attempts", "codex_cli"):
                matching = [r for r in rows if r["scope"] == label]
                if {r["pmid"] for r in matching} != set(papers) or any(
                    r["status"] == "pending" for r in matching
                ):
                    raise ValueError(
                        f"{label} still running; use --output for a partial snapshot"
                    )
    rows.sort(key=lambda x: (x["scope"], x["pmid"], x["receipt_sha256"]))
    args.output.mkdir(parents=True, exist_ok=True)
    csv_path = args.output / f"{args.panel}_cost_calls.csv"
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    paper_path = args.output / f"{args.panel}_cost_per_paper.csv"
    paper_rows = list(paper_costs(args.panel, papers, rows, gvf_closed))
    with paper_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(paper_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(paper_rows)
    scopes = {}
    for label in sorted({x["scope"] for x in rows}):
        subset = [r for r in rows if r["scope"] == label]
        scopes[label] = {
            **stats(subset),
            "by_model": {
                m: stats([r for r in subset if r["model"] == m])
                for m in sorted({r["model"] for r in subset})
            },
        }
    report = {
        "panel": args.panel,
        "papers": len(papers),
        "manifest_sha256": digest(manifest.read_bytes()),
        "rates_sha256": digest((HERE / "cost_rates.json").read_bytes()),
        "ledger_sha256": digest(csv_path.read_bytes()),
        "per_paper_sha256": digest(paper_path.read_bytes()),
        "gvf_run_closed": gvf_closed,
        "scopes": scopes,
    }
    receipts = (
        [
            PRIOR / "azure/sealed_primary/LOCK.json",
            PRIOR / "repo/baseline_source_plan.json",
            PRIOR / "repo/catalog_source_plan.json",
            PRIOR / "repo/final_catalog/request_reuse.jsonl",
        ]
        if prior
        else [NEXT / run / "provider_usage.jsonl" for run in args.gvf_runs]
    )
    report["input_receipts"] = {
        str(path.relative_to(ROOT)): digest(path.read_bytes()) for path in receipts
    }
    if not prior and gvf_closed:
        for path in (gvf_lock, audit):
            report["input_receipts"][str(path.relative_to(ROOT))] = digest(
                path.read_bytes()
            )
    if not prior and args.output.resolve() == HERE:
        report["input_receipts"][str(azure_seal.relative_to(ROOT))] = digest(
            azure_seal.read_bytes()
        )
        for path in sorted(
            [*HERE.glob("azure*quota_probe.json"), *HERE.glob("azure_capacity*.json")]
        ):
            if not path.is_file():
                continue
            record = read(path)
            if record.get("temporary"):
                assert record["restored"] == record["original"], (
                    f"Open allocation change: {path.name}"
                )
            report["input_receipts"][str(path.relative_to(ROOT))] = digest(
                path.read_bytes()
            )
    (args.output / f"{args.panel}_cost_summary.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    print(
        json.dumps(
            {
                s: [x["requests_or_events"], x["priced"], x["list_usd"]]
                for s, x in scopes.items()
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
