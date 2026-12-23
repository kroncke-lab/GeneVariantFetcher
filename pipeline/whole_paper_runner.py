"""Run whole-paper reader jobs under a spend ceiling, with stop rules and a ledger.

One job is one (gene, PMID) packet sent to the reader in one request.  Results
land in ``<run>/<GENE>/<PMID>.json`` with every attempt's receipt beside them,
so a paper read for two genes has two results.  The runner

* checks every packet against the job list's digest and renders every prompt
  before the first request, and freezes that plan in ``run_plan.json``;
* reserves each request's worst-case list price before it is sent, and stops
  sending when the next request could cross the ceiling;
* stops on a high share of unusable responses or of rate-limited attempts, and
  when the served model changes during the run;
* rebuilds its state from the receipts on restart, so an interrupted run
  resumes without paying twice;
* writes ``ledger.json`` after every job and ``RUN_STATUS.json`` at the end,
  naming every job that did not complete.

The request itself, its receipts and the response check stay in
``benchmarks/codex_paper_eval/whole_paper_azure.py``.
"""

from __future__ import annotations

import fcntl
import hashlib
import json
import os
import threading
import time
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Callable, Iterable, Optional

REPO = Path(__file__).resolve().parents[1]

FIRST_CAP = 32_000
#: A response that stops at the first cap is asked once more with this cap.
RETRY_CAP = 96_000
#: Requests that returned a response, per job.  Each one is billed.
MAX_ANSWERED_ATTEMPTS = 2
#: Requests that returned no response (rate limit, timeout, 5xx), per job.
MAX_UNANSWERED_ATTEMPTS = 3
TRANSIENT_STATUS = frozenset({408, 429, 500, 502, 503, 504})
TRANSIENT_ERRORS = frozenset({"APIConnectionError", "APITimeoutError"})

#: Job outcomes that count against the unusable-response stop rule.
UNUSABLE = frozenset({"invalid_response", "truncated", "incomplete"})
HELD = frozenset({"held_ceiling", "held_stop", "held_input_limit"})


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def o200k_encoding():
    """The o200k vocabulary bundled with litellm; no download."""
    import importlib.util

    import tiktoken

    if "TIKTOKEN_CACHE_DIR" not in os.environ:
        bundled = (
            Path(importlib.util.find_spec("litellm").origin).parent
            / "litellm_core_utils/tokenizers"
        )
        os.environ["TIKTOKEN_CACHE_DIR"] = str(bundled)
    return tiktoken.get_encoding("o200k_base")


def list_price(usage: Optional[dict], rates: dict) -> Optional[float]:
    """Metered list price in USD of one response, or None without usage."""
    if not usage:
        return None
    sent, out = usage["input_tokens"], usage["output_tokens"]
    cached = (usage.get("input_tokens_details") or {}).get("cached_tokens") or 0
    long = sent >= rates["long_context_min_input_tokens"]
    meters = rates["long_meters" if long else "meters"]
    return (
        (sent - cached) * meters["input"]["usd_per_million"]
        + cached * meters["cache_read"]["usd_per_million"]
        + out * meters["output"]["usd_per_million"]
    ) / 1e6


def worst_case(input_tokens: int, cap: int, rates: dict) -> float:
    """Upper bound on one request's list price: every input token written to
    the cache at its tier's rate and the whole output cap used."""
    long = input_tokens >= rates["long_context_min_input_tokens"]
    meters = rates["long_meters" if long else "meters"]
    per_input = max(
        meters["input"]["usd_per_million"], meters["cache_write"]["usd_per_million"]
    )
    return (input_tokens * per_input + cap * meters["output"]["usd_per_million"]) / 1e6


@dataclass(frozen=True)
class Attempt:
    """One request, read back from its receipt folder."""

    name: str
    cap: int
    kind: str
    usage: Optional[dict] = None
    served_model: Optional[str] = None

    @property
    def answered(self) -> bool:
        return self.usage is not None or self.kind in {
            "completed",
            "invalid",
            "truncated",
            "incomplete",
        }


def read_attempts(receipts: Path) -> list[Attempt]:
    """Every attempt of one job, oldest first."""
    found = []
    requests = sorted(
        receipts.glob("attempt-*/request.json"), key=lambda p: p.stat().st_mtime_ns
    )
    for request in requests:
        folder = request.parent
        cap = json.loads(request.read_bytes())["max_output_tokens"]
        response, error = folder / "response.json", folder / "error.json"
        usage = served = None
        if response.exists():
            raw = json.loads(response.read_bytes())
            usage, served = raw.get("usage"), raw.get("model")
            if raw.get("status") != "completed":
                reason = (raw.get("incomplete_details") or {}).get("reason")
                kind = "truncated" if reason == "max_output_tokens" else "incomplete"
            else:
                kind = "invalid" if error.exists() else "completed"
        elif error.exists():
            problem = json.loads(error.read_bytes())
            if problem.get("status_code") == 429:
                kind = "rate_limited"
            elif (
                problem.get("status_code") in TRANSIENT_STATUS
                or problem.get("error_type") in TRANSIENT_ERRORS
            ):
                kind = "transient"
            else:
                kind = "provider_error"
        else:
            # Sent, and no word back on disk: it may have been billed.
            kind = "open"
        found.append(Attempt(folder.name, cap, kind, usage, served))
    return found


@dataclass(frozen=True)
class Step:
    """What to do next for one job."""

    action: str  # "send", "rebuild" or "stop"
    cap: int = FIRST_CAP
    wait: float = 0.0
    status: str = ""


def next_step(attempts: list[Attempt], saved: bool) -> Step:
    """Decide the next action from a job's attempts alone."""
    if saved:
        return Step("stop", status="complete")
    if not attempts:
        return Step("send", FIRST_CAP)
    last = attempts[-1]
    answered = sum(a.answered for a in attempts)
    unanswered = len(attempts) - answered
    if last.kind == "completed":
        # The response reached disk and the result did not: rebuild it from
        # the receipt without a request.
        return Step("rebuild", last.cap)
    if last.kind == "invalid":
        return Step("stop", status="invalid_response")
    if last.kind == "incomplete":
        return Step("stop", status="incomplete")
    if last.kind == "truncated":
        if last.cap < RETRY_CAP and answered < MAX_ANSWERED_ATTEMPTS:
            return Step("send", RETRY_CAP)
        return Step("stop", status="truncated")
    if last.kind in {"rate_limited", "transient"}:
        if unanswered < MAX_UNANSWERED_ATTEMPTS:
            return Step("send", last.cap, wait=min(90.0, 30.0 * unanswered))
        return Step("stop", status="transient_exhausted")
    if last.kind == "provider_error":
        return Step("stop", status="provider_error")
    return Step("stop", status="unresolved_attempt")


class Budget:
    """Spend against a ceiling.  A request is sent only when its worst case
    fits under the ceiling beside every request still in flight."""

    def __init__(self, ceiling: float, spent: float = 0.0):
        self.ceiling, self.spent, self.reserved = ceiling, spent, 0.0
        self._lock = threading.Lock()

    def reserve(self, amount: float) -> bool:
        with self._lock:
            if self.spent + self.reserved + amount > self.ceiling:
                return False
            self.reserved += amount
            return True

    def settle(self, reserved: float, actual: float) -> None:
        with self._lock:
            self.reserved -= reserved
            self.spent += actual


@dataclass
class StopRules:
    """Stop sending when responses are unusable, the deployment is refusing
    requests, or the served model changes."""

    min_jobs: int = 10
    max_unusable_share: float = 0.10
    min_attempts: int = 10
    max_rate_limited_share: float = 0.30
    jobs: Counter = field(default_factory=Counter)
    attempts: Counter = field(default_factory=Counter)
    served_models: set = field(default_factory=set)
    _lock: threading.Lock = field(default_factory=threading.Lock, repr=False)

    def record_attempt(self, attempt: Attempt) -> None:
        with self._lock:
            self.attempts[attempt.kind] += 1
            if attempt.served_model:
                self.served_models.add(attempt.served_model)

    def record_job(self, status: str) -> None:
        with self._lock:
            self.jobs[status] += 1

    def reason(self) -> Optional[str]:
        with self._lock:
            if len(self.served_models) > 1:
                return "served model changed: " + ", ".join(sorted(self.served_models))
            finished = sum(n for s, n in self.jobs.items() if s not in HELD)
            unusable = sum(self.jobs[s] for s in UNUSABLE)
            if (
                finished >= self.min_jobs
                and unusable > self.max_unusable_share * finished
            ):
                return f"{unusable} of {finished} finished jobs gave no usable response"
            sent = sum(self.attempts.values())
            limited = self.attempts["rate_limited"]
            if (
                sent >= self.min_attempts
                and limited > self.max_rate_limited_share * sent
            ):
                return f"{limited} of {sent} requests were rate limited"
            return None


class Pacer:
    """Keep the input tokens sent in any minute under the deployment's limit."""

    def __init__(self, tokens_per_minute: int, clock=time.monotonic, sleep=time.sleep):
        self.limit, self._clock, self._sleep = tokens_per_minute, clock, sleep
        self._sent: deque = deque()
        self._lock = threading.Lock()

    def wait_for(self, tokens: int) -> None:
        while True:
            with self._lock:
                now = self._clock()
                while self._sent and now - self._sent[0][0] >= 60:
                    self._sent.popleft()
                used = sum(n for _, n in self._sent)
                # A request larger than the whole limit goes alone.
                if not self._sent or used + tokens <= self.limit:
                    self._sent.append((now, tokens))
                    return
                pause = 60 - (now - self._sent[0][0])
            self._sleep(max(pause, 0.5))


def prepare_jobs(
    jobs: Iterable[dict],
    *,
    prompt_version: str = "v1",
    render: Optional[Callable[..., str]] = None,
    count_tokens: Optional[Callable[[str], int]] = None,
    root: Path = REPO,
) -> list[dict]:
    """Check every packet and render every prompt.  No request is made.

    Raises when a (gene, PMID) pair repeats, a packet is missing, or a
    packet's bytes differ from the digest in the job list.
    """
    from utils.local_storage import recorded_storage_path

    if render is None:
        from benchmarks.codex_paper_eval import whole_paper_azure as azure
        from benchmarks.codex_paper_eval.whole_paper import requested_disease

        def render(job, source, raw):
            return azure.render_reader_prompt(
                job["gene"],
                str(job["pmid"]),
                source,
                raw,
                prompt_version=prompt_version,
                target_disease=requested_disease(job, prompt_version, None),
            )

    if count_tokens is None:
        encoding = o200k_encoding()

        def count_tokens(text):
            return len(encoding.encode_ordinary(text)) + 6

    planned, seen = [], set()
    for job in jobs:
        gene, pmid = job["gene"], str(job["pmid"])
        if (gene, pmid) in seen:
            raise ValueError(f"{gene} {pmid}: listed twice")
        seen.add((gene, pmid))
        source = recorded_storage_path(root / job["source"])
        if not source.is_file():
            raise ValueError(f"{gene} {pmid}: packet missing at {job['source']}")
        raw = source.read_bytes()
        if sha256(raw) != job["source_sha256"]:
            raise ValueError(f"{gene} {pmid}: packet differs from the job list")
        prompt = render(job, source, raw)
        entry = {
            "gene": gene,
            "pmid": pmid,
            "source": job["source"],
            "source_sha256": job["source_sha256"],
            "source_bytes": len(raw),
            "prompt_sha256": sha256(prompt.encode()),
            "input_tokens": count_tokens(prompt),
        }
        if job.get("target_disease"):
            entry["target_disease"] = job["target_disease"]
        planned.append(entry)
    return planned


def _save(path: Path, value: Any) -> None:
    pending = path.with_name(f".{path.name}.{os.getpid()}.{threading.get_ident()}")
    pending.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")
    pending.replace(path)


def _job_cost(attempts: list[Attempt], rates: dict) -> float:
    return sum(list_price(a.usage, rates) or 0.0 for a in attempts)


def run_jobs(
    planned: list[dict],
    run_dir: Path,
    *,
    ceiling_usd: float,
    rates: dict,
    extract: Callable[[Any, dict, Any], Any],
    client: Any = None,
    model: str = "gpt-6.2-sol",
    effort: str = "max",
    prompt_version: str = "v1",
    workers: int = 3,
    max_input_tokens: int = 350_000,
    tokens_per_minute: int = 320_000,
    rules: Optional[StopRules] = None,
    sleep: Callable[[float], None] = time.sleep,
    log: Callable[[str], None] = print,
) -> dict:
    """Send every job that is not finished, within the ceiling.  Returns the
    run status that is also written to ``RUN_STATUS.json``."""
    run_dir.mkdir(parents=True, exist_ok=True)
    plan = {
        "model": model,
        "effort": effort,
        "prompt_version": prompt_version,
        "first_output_cap": FIRST_CAP,
        "retry_output_cap": RETRY_CAP,
        "rates_sha256": sha256(json.dumps(rates, sort_keys=True).encode()),
        "jobs": [
            {k: j[k] for k in ("gene", "pmid", "source_sha256", "prompt_sha256")}
            for j in planned
        ],
    }
    with (run_dir / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        frozen = run_dir / "run_plan.json"
        if frozen.exists():
            if json.loads(frozen.read_bytes()) != plan:
                raise ValueError(f"{run_dir} holds a run with a different plan")
        else:
            _save(frozen, plan)
        return _run_locked(
            planned,
            run_dir,
            ceiling_usd=ceiling_usd,
            rates=rates,
            extract=extract,
            client=client,
            model=model,
            effort=effort,
            prompt_version=prompt_version,
            workers=workers,
            max_input_tokens=max_input_tokens,
            pacer=Pacer(tokens_per_minute, sleep=sleep),
            rules=rules or StopRules(),
            sleep=sleep,
            log=log,
        )


def _run_locked(
    planned,
    run_dir,
    *,
    ceiling_usd,
    rates,
    extract,
    client,
    model,
    effort,
    prompt_version,
    workers,
    max_input_tokens,
    pacer,
    rules,
    sleep,
    log,
):
    def paths(job):
        root = run_dir / job["gene"]
        return root, root / f"{job['pmid']}.json", root / "receipts" / job["pmid"]

    # Everything already paid for in this folder counts against the ceiling.
    already = 0.0
    for job in planned:
        for attempt in read_attempts(paths(job)[2]):
            already += list_price(attempt.usage, rates) or 0.0
            rules.record_attempt(attempt)
    budget = Budget(ceiling_usd, already)
    records: dict[tuple[str, str], dict] = {}
    ledger_lock = threading.Lock()

    def params(job, cap, receipt_only):
        return SimpleNamespace(
            run_dir=paths(job)[0],
            model=model,
            deployment=None,
            effort=effort,
            max_output_tokens=cap,
            prompt_version=prompt_version,
            target_disease=None,
            guidance=None,
            contract=None,
            receipt_only=receipt_only,
            expected_prompt_sha256=job["prompt_sha256"],
        )

    def record(job, status, started, detail=None):
        attempts = read_attempts(paths(job)[2])
        entry = {
            "gene": job["gene"],
            "pmid": job["pmid"],
            "status": status,
            "input_tokens_estimate": job["input_tokens"],
            "attempts": [{"cap": a.cap, "kind": a.kind} for a in attempts],
            "metered_usd": round(_job_cost(attempts, rates), 6),
            "served_model": next(
                (a.served_model for a in reversed(attempts) if a.served_model), None
            ),
            "elapsed_seconds": round(time.monotonic() - started, 1),
        }
        if detail:
            entry["detail"] = detail
        return entry

    def run(job):
        started = time.monotonic()
        root, saved, receipts = paths(job)
        root.mkdir(parents=True, exist_ok=True)
        if job["input_tokens"] > max_input_tokens:
            return record(job, "held_input_limit", started)
        while True:
            attempts = read_attempts(receipts)
            step = next_step(attempts, saved.is_file())
            if step.action == "stop" and step.status == "complete":
                # Check the saved result against its own receipt.
                cap = json.loads(saved.read_bytes())["request_binding"][
                    "max_output_tokens"
                ]
                try:
                    extract(client, job, params(job, cap, True))
                except Exception as exc:
                    return record(job, "saved_result_rejected", started, str(exc))
                return record(job, "complete", started)
            if step.action == "stop":
                return record(job, step.status, started)
            if step.action == "rebuild":
                try:
                    extract(client, job, params(job, step.cap, True))
                except Exception as exc:
                    return record(job, "invalid_response", started, str(exc))
                continue
            stopped = rules.reason()
            if stopped:
                return record(job, "held_stop", started, stopped)
            bound = worst_case(job["input_tokens"], step.cap, rates)
            if not budget.reserve(bound):
                return record(job, "held_ceiling", started)
            before = {a.name for a in attempts}
            try:
                if step.wait:
                    sleep(step.wait)
                pacer.wait_for(job["input_tokens"])
                extract(client, job, params(job, step.cap, False))
            except Exception:
                pass  # the attempt's receipt says what happened
            finally:
                fresh = [a for a in read_attempts(receipts) if a.name not in before]
                budget.settle(bound, _job_cost(fresh, rates))
                for attempt in fresh:
                    rules.record_attempt(attempt)
            if not fresh:
                # Nothing was sent: the request was refused before the call.
                return record(job, "not_sent", started)

    def write_ledger(state):
        entries = [records[k] for k in sorted(records)]
        _save(
            run_dir / "ledger.json",
            {
                "state": state,
                "ceiling_usd": ceiling_usd,
                "metered_usd": round(budget.spent, 6),
                "status_counts": dict(Counter(e["status"] for e in entries)),
                "jobs": entries,
            },
        )

    with ThreadPoolExecutor(workers) as pool:
        pending = {pool.submit(run, job): job for job in planned}
        for future in as_completed(pending):
            job = pending[future]
            entry = future.result()
            rules.record_job(entry["status"])
            with ledger_lock:
                records[(job["gene"], job["pmid"])] = entry
                write_ledger("running")
            log(
                f"{job['gene']} {job['pmid']} {entry['status']} "
                f"${entry['metered_usd']:.4f} (run ${budget.spent:.2f})"
            )

    counts = Counter(e["status"] for e in records.values())
    unfinished = [
        {k: e[k] for k in ("gene", "pmid", "status") if k in e}
        | ({"detail": e["detail"]} if "detail" in e else {})
        for e in (records[k] for k in sorted(records))
        if e["status"] != "complete"
    ]
    state = (
        "complete"
        if not unfinished
        else "stopped"
        if rules.reason()
        else "ceiling_reached"
        if counts["held_ceiling"]
        else "incomplete"
    )
    status = {
        "state": state,
        "stop_reason": rules.reason(),
        "jobs": len(planned),
        "complete": counts["complete"],
        "status_counts": dict(counts),
        "ceiling_usd": ceiling_usd,
        "metered_usd": round(budget.spent, 6),
        "served_models": sorted(rules.served_models),
        "attempt_kinds": dict(rules.attempts),
        "not_complete": unfinished,
    }
    write_ledger(state)
    _save(run_dir / "RUN_STATUS.json", status)
    return status
