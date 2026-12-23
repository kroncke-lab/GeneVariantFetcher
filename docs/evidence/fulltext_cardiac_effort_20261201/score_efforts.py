"""Validate reader receipts, lock completed scores and meter all retained extraction attempts.

From the repository root, run .venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/score_efforts.py
and then summarize_efforts.py. This program makes no provider calls.
"""

import argparse
import csv
import hashlib
import json
import os
import tempfile
from decimal import Decimal
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OLD = HERE.parent / "fulltext_cardiac_replication_20261130"
RUN = ROOT / "validation_runs/fulltext_effort150"
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(OLD))
from frozen_score import locked_matcher
from meter_costs import metered, RATE_CARD
from benchmarks.codex_paper_eval.whole_paper import render_prompt
from benchmarks.codex_paper_eval.whole_paper_azure import checked_resume

EFFORTS = ("low", "medium", "max")
MODEL = "gpt-6.2-astra"
PRICE_FIELDS = ("metered_usd", "fresh_cache_usd", "no_cache_usd")


def read(path):
    return json.loads(path.read_bytes())


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def file_ref(path):
    return {"path": str(path.relative_to(ROOT)), "sha256": sha(path.read_bytes())}


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def csv_write(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with tempfile.NamedTemporaryFile(
        "w", dir=path.parent, delete=False, newline=""
    ) as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    Path(f.name).replace(path)


def same_binding(paper, effort, binding, model=MODEL):
    expected = dict(
        source_sha256=paper["source_sha256"],
        prompt_sha256=paper["prompt_sha256"],
        requested_model=model,
        deployment=model,
        reasoning_effort=effort,
    )
    if any(binding.get(k) != v for k, v in expected.items()) or binding.get(
        "max_output_tokens"
    ) not in (32000, 96000):
        raise ValueError(f"{paper['pmid']}/{effort}: unexpected request binding")


def price_row(item):
    out = dict(item)
    if item.get("input_total") in ("", None):
        out.update({k: "" for k in PRICE_FIELDS})
        return out
    tariff = RATE_CARD["models"][item["model"]]
    total = int(item["input_total"])
    tier = (
        "long_meters" if total >= tariff["long_context_min_input_tokens"] else "meters"
    )
    weights = {
        k: Decimal(str(m["usd_per_million"])) / 10**6 for k, m in tariff[tier].items()
    }
    standard, read_tokens, written, output = (
        int(item[k]) for k in ("input", "cache_read", "cache_write", "output")
    )
    if total != standard + read_tokens + written:
        raise ValueError("Input count does not reconcile")
    amounts = (
        weights["input"] * standard
        + weights["cache_read"] * read_tokens
        + weights["cache_write"] * written
        + weights["output"] * output,
        weights["input"] * standard
        + weights["cache_write"] * (written + read_tokens)
        + weights["output"] * output,
        weights["input"] * total + weights["output"] * output,
    )
    if item.get("list_usd") and abs(Decimal(item["list_usd"]) - amounts[0]) > Decimal(
        "0.000000001"
    ):
        raise ValueError("Historical pricing disagrees with locked tariff")
    out.update({k: format(v, ".9f") for k, v in zip(PRICE_FIELDS, amounts)})
    return out


def load_panel(kind):
    name = {"previous": "previous100", "third": "third50", "sol150": "all150"}[kind]
    manifest = HERE / (name + ".json")
    target = HERE / (name + "_targets.tsv")
    papers = read(manifest)["papers"]
    for paper in papers:
        src = ROOT / paper["source"]
        data = src.read_bytes()
        if len(data) != paper["source_bytes"] or sha(data) != paper["source_sha256"]:
            raise ValueError(f"Changed source {paper['pmid']}")
        prompt = render_prompt(paper["gene"], paper["pmid"], src, data)
        if sha(prompt.encode()) != paper["prompt_sha256"]:
            raise ValueError(f"Changed prompt {paper['pmid']}")
    return manifest, target, papers


def attempts(paper, folder, effort, saved, model=MODEL):
    pmid = paper["pmid"]
    out = []
    valid = []
    for a in sorted((folder / "receipts" / pmid).glob("attempt-*")):
        binding = read(a / "request.json")
        same_binding(paper, effort, binding, model)
        response = a / "response.json"
        error_file = a / "error.json"
        if not (response.is_file() or error_file.is_file()):
            raise ValueError(f"Open request in {a}")
        raw = read(response) if response.is_file() else {}
        err = read(error_file) if error_file.is_file() else {}
        if raw.get("status") == "completed" and not err:
            valid.append(((a / "request.json").stat().st_mtime_ns, a.name, raw["id"]))
        if (
            raw.get("model")
            and raw["model"] != model
            and not raw["model"].startswith(model + "-")
        ):
            raise ValueError(f"Unexpected response model in {a}")
        served_effort = (raw.get("reasoning") or {}).get("effort")
        if served_effort is not None and served_effort != effort:
            raise ValueError(f"Unexpected response effort in {a}")
        chosen = saved is not None and raw.get("id") == saved.get("response_id")
        if chosen and raw.get("usage") != saved.get("usage"):
            raise ValueError(f"Saved usage differs in {a}")
        cause = (
            (raw.get("incomplete_details") or {}).get("reason")
            or (raw.get("error") or {}).get("code")
            or err.get("validation")
            or err.get("error_type")
            or ""
        )
        evidence = response if response.is_file() else error_file
        item = metered(
            "azure_all_attempts",
            pmid,
            model,
            "completed_invalid_schema"
            if raw.get("status") == "completed" and err.get("validation")
            else raw.get("status") or err.get("error_type", "error"),
            "selected" if chosen else "other_attempt",
            sha(evidence.read_bytes()),
            raw.get("id") or str(a.relative_to(ROOT)),
            raw.get("usage"),
        )
        out.append(
            {
                **price_row(item),
                "reason": cause,
                "request_sha256": sha((a / "request.json").read_bytes()),
                "requested_max_output_tokens": binding["max_output_tokens"],
                "artifact": str(evidence.relative_to(ROOT)),
            }
        )
    if sum(row["mode"] == "selected" for row in out) != int(saved is not None):
        raise ValueError(f"{pmid}/{effort}: wrong number of selected receipts")
    if valid and (saved is None or min(valid)[-1] != saved.get("response_id")):
        raise ValueError(
            f"{pmid}/{effort}: the earliest valid request differs from the chosen output"
        )
    return out


def historical_inputs(papers):
    frozen = {r["pmid"]: r for r in read(HERE / "prior_max_receipts.json")}
    if set(frozen) != {p["pmid"] for p in papers}:
        raise ValueError("Historical max prediction seal does not match roster")
    calls = {}
    for panel, name in [("first", "prior"), ("second", "replication")]:
        for row in table(OLD / (name + "_cost_calls.csv")):
            if row["scope"] != "azure_all_attempts":
                continue
            pmid = row["pmid"]
            if frozen[pmid]["panel"] != panel:
                raise ValueError("Historical meter belongs to wrong panel")
            calls.setdefault(pmid, []).append(price_row(row))
    return frozen, calls


def verify_panel(kind, effort, failures, model=MODEL):
    manifest, target, papers = load_panel(kind)
    sources, costs, receipts, missing = [], [], [], []
    historical = kind == "previous" and effort == "max"
    hist, prior_costs = historical_inputs(papers) if historical else ({}, {})
    for paper in papers:
        pmid = paper["pmid"]
        if historical:
            path = ROOT / hist[pmid]["path"]
            if file_ref(path)["sha256"] != hist[pmid]["sha256"]:
                raise ValueError("Historical prediction seal changed")
            receipt_base = (
                ROOT / "validation_runs/fulltext52/azure/primary"
                if paper["panel"] == "first"
                else ROOT / "validation_runs/fulltext_next50/azure"
            )
        else:
            receipt_base = RUN / kind / effort
            path = receipt_base / (pmid + ".json")
        saved = read(path) if path.exists() else None
        if saved and not saved.get("response_id"):
            saved = None
        if not saved and (kind, effort, pmid) not in failures:
            missing.append(pmid)
            continue
        if saved:
            if saved["gene"] != paper["gene"] or str(saved["pmid"]) != pmid:
                raise ValueError("Wrong gene or PMID")
            same_binding(paper, effort, saved["request_binding"], model)
            if saved.get("provider") != "azure_openai_responses":
                raise ValueError("Unexpected provider")
            if saved.get("source_files") != [
                {
                    "path": paper["source"],
                    "sha256": paper["source_sha256"],
                    "bytes": paper["source_bytes"],
                }
            ]:
                raise ValueError(
                    "The reader's recorded source differs from the frozen packet"
                )
            checked_resume(
                path,
                receipt_base / "receipts" / pmid,
                saved["request_binding"],
                paper["gene"],
                pmid,
            )
            sources.append(path.relative_to(ROOT))
        calls = (
            prior_costs[pmid]
            if historical
            else attempts(paper, receipt_base, effort, saved, model)
        )
        selected = [c for c in calls if c["mode"] == "selected"]
        if len(selected) != int(bool(saved)) or (
            saved and selected[0]["request_key"] != sha(saved["response_id"].encode())
        ):
            raise ValueError(
                f"Price ledger does not match selected response {pmid}/{effort}"
            )
        receipts.append(
            dict(
                panel=paper["panel"],
                gene=paper["gene"],
                pmid=pmid,
                effort=effort,
                completed=int(bool(saved)),
                terminal_reason="" if saved else failures[(kind, effort, pmid)],
                source_sha256=paper["source_sha256"],
                prompt_sha256=paper["prompt_sha256"],
                response_sha256=selected[0]["receipt_sha256"] if saved else "",
                prediction_sha256=sha(path.read_bytes()) if saved else "",
                attempts=len(calls),
            )
        )
        for call in calls:
            costs.append(
                dict(panel=paper["panel"], gene=paper["gene"], effort=effort, **call)
            )
    return manifest, target, sources, receipts, costs, missing


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--terminal-failures",
        type=Path,
        help="Optional signed-off JSON list of {kind,effort,pmid,reason} for exhausted failures.",
    )
    ap.add_argument(
        "--status", action="store_true", help="Show file counts only; do not write"
    )
    ap.add_argument(
        "--score-only",
        nargs=2,
        metavar=("KIND", "EFFORT"),
        help="Validate and score one finished arm; postpone combined tables",
    )
    args = ap.parse_args()
    os.chdir(ROOT)
    for filename, expected in read(HERE / "cohort_lock.json").items():
        if sha((ROOT / filename).read_bytes()) != expected:
            raise ValueError("Frozen cohort asset changed: " + filename)
    failures = (
        {
            (r["kind"], r["effort"], str(r["pmid"])): r["reason"]
            for r in read(args.terminal_failures)
        }
        if args.terminal_failures
        else {}
    )
    if args.terminal_failures and (
        len(failures) != len(read(args.terminal_failures)) or not all(failures.values())
    ):
        raise ValueError("Each terminal exception must be unique and explained")
    pairs = (
        [tuple(args.score_only)]
        if args.score_only
        else [(k, e) for k in ("previous", "third") for e in EFFORTS]
    )
    for k, e in pairs:
        if k not in ("previous", "third") or e not in EFFORTS:
            ap.error("Unknown panel/effort")
    if args.status:
        for k, e in pairs:
            if k == "previous" and e == "max":
                print(k, e, 100, "historical")
                continue
            paths = list((RUN / k / e).glob("[0-9]*.json"))
            print(
                k,
                e,
                sum(bool(read(p).get("response_id")) for p in paths),
                "completed",
                len(paths),
                "files",
            )
        return
    all_receipts, all_costs, score_hashes = [], [], []
    with locked_matcher() as scorer:
        for kind, effort in pairs:
            manifest, target, inputs, receipts, charges, missing = verify_panel(
                kind, effort, failures
            )
            if missing:
                raise ValueError(
                    f"{kind}/{effort}: {len(missing)} unfinished papers, {missing[:8]}"
                )
            score_dir = RUN / "scores" / kind / effort
            scorer.score_panel(
                manifest,
                inputs,
                score_dir,
                target,
                any(not r["completed"] for r in receipts),
            )
            report = read(score_dir / "score.json")
            assert set(report["missing_pmids"]) == {
                r["pmid"] for r in receipts if not r["completed"]
            }
            all_receipts.extend(receipts)
            all_costs.extend(charges)
            score_hashes.append(
                {
                    "kind": kind,
                    "effort": effort,
                    "score": file_ref(score_dir / "score.json"),
                    "lock": file_ref(score_dir / "lock.json"),
                }
            )
            print(kind, effort, "scored", len(inputs), flush=True)
    if not args.score_only:
        if (
            len(all_receipts) != 450
            or len({(r["effort"], r["pmid"]) for r in all_receipts}) != 450
        ):
            raise ValueError("Expected 450 distinct paper-effort results")
        final_failures = {
            ("third" if r["panel"] == "third" else "previous", r["effort"], r["pmid"])
            for r in all_receipts
            if not r["completed"]
        }
        if final_failures != set(failures):
            raise ValueError("Terminal exceptions do not match failed responses")
        csv_write(HERE / "reader_receipts.csv", all_receipts)
        csv_write(HERE / "cost_attempts.csv", all_costs)
        seal = {
            "scores": score_hashes,
            "terminal_failures": file_ref(args.terminal_failures.resolve())
            if args.terminal_failures
            else None,
            "rates": file_ref(OLD / "cost_rates.json"),
            "scoring_recipe": file_ref(Path(__file__).resolve()),
            "historical_attempt_ledgers": [
                file_ref(OLD / (x + "_cost_calls.csv"))
                for x in ("prior", "replication")
            ],
            "receipts": file_ref(HERE / "reader_receipts.csv"),
            "costs": file_ref(HERE / "cost_attempts.csv"),
        }
        scorer.save_once(HERE / "score_lock.json", seal)


if __name__ == "__main__":
    main()
