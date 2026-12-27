"""Build the whole-paper reader job list from the corpus index.

One job is one (gene, PMID) packet the reader receives in a single request.
The corpus index and live body screen decide admission: a record marked ``ok``
or ``body_only`` whose live packet has real article text (``structured_body``
or ``unstructured``) becomes a job; a ``stub`` or non-article screen
(``access_page``, ``abstract_or_short``, ``abstract_fallback``,
``empty_or_short``) goes to the acquisition list and is not sent to a paid
model. Optional deterministic triage screens non-human orthologs, veterinary
sources, and zero-clinical-signal packets before paid inference.

Digests, byte counts and supplement counts are read from disk, so a job binds
the bytes that exist now. A supplement file that is a download stub
(``harvesting/supplement_integrity.py``) is not counted; it is listed under the
row's ``supplement_stubs`` with the reason. When a packet no longer matches the index digest, its status is
derived again from the live file with the same checks
``scripts/build_source_corpus.py`` uses.

Nothing here reads a reference file, a prediction or a model client, and
nothing is written to the corpus.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, Optional

from config.constants import SCOUT_CLINICAL_KEYWORDS
from harvesting.content_validation import (
    has_substantive_supplement_content,
    publisher_shell_reason,
)
from harvesting.supplement_integrity import audit_supplement_dir
from pipeline.filters import names_nonhuman_ortholog
from pipeline.source_quality import (
    is_reusable_fulltext_source,
    is_usable_fulltext_source,
)

PACKET_SUFFIX = "_FULL_CONTEXT.md"
SENT_STATUSES = ("ok", "body_only")
NON_ARTICLE_BODY_SCREENS = frozenset(
    {
        "access_page",
        "abstract_or_short",
        "abstract_fallback",
        "empty_or_short",
        "abstract_reference_shell",
        "publisher_login",
        "database_navigation",
    }
)
SCREEN_BYTES = 2_000_000

_TRIAGE_CLINICAL_TERMS = (
    *SCOUT_CLINICAL_KEYWORDS,
    "patients",
    "probands",
    "carriers",
    "families",
    "kindred",
    "kindreds",
    "cohort",
    "registry",
    "case report",
    "case series",
    "index case",
    "index cases",
    "mutation",
    "mutations",
    "variant",
    "variants",
    "missense",
    "nonsense",
    "frameshift",
    "splice",
    "deletion",
    "duplication",
    "polymorphism",
    "pathogenic",
    "genotype",
    "genotyped",
    "genotyping",
    "sequencing",
    "sequenced",
    "exome",
    "autopsy",
    "sudden death",
    "syndrome",
    "cardiomyopathy",
    "arrhythmia",
    "long qt",
    "brugada",
    "cpvt",
)
_CLINICAL_TRIAGE_RE = re.compile(
    r"\b(?:"
    + "|".join(sorted({re.escape(term.lower()) for term in _TRIAGE_CLINICAL_TERMS}))
    + r")\b",
    re.IGNORECASE,
)
_VARIANT_TOKEN_RE = re.compile(
    r"\b(?:p\.[A-Z][a-z]{2}\d+[A-Za-z*]|c\.\d+(?:[+-]\d+)?[ACGT]>[ACGT]"
    r"|c\.\d+(?:_\d+)?(?:del|dup|ins)|IVS\d+[+-]\d+|rs\d{4,}"
    r"|[ACDEFGHIKLMNPQRSTVWY]\d{2,4}[ACDEFGHIKLMNPQRSTVWY*X])\b"
)
_PURE_SIMULATION_RE = re.compile(
    r"\b(?:molecular\s+dynamics\s+simulation|homology\s+model(?:ing|ling)"
    r"|in\s+silico\s+docking|quantum\s+mechanical)\b",
    re.IGNORECASE,
)

# Body-screen patterns match the 2026-12-01 source audit
# (docs/evidence/fulltext_cardiac_effort_20261201/source_coverage.py). By
# default, ``build_jobs`` routes ``NON_ARTICLE_BODY_SCREENS`` to acquisition
# rather than sending login walls or short stubs to a paid model.
_FOLD = re.compile(
    r"(?im)^(?:# SUPPLEMENTAL FILE\s+\d+:|# FOLDED SUPPLEMENTS\b"
    r"|# RECOVERED SUPPLEMENT\b|## Recovered Supplemental Data\b"
    r"|## SUPPLEMENTARY MATERIAL \(recovered)"
)
_BOUNDARY = re.compile(
    r"(?im)^\s*(?:#{1,6}\s*)?(?:references|bibliography|cited by"
    r"|articles citing this|similar articles|related articles"
    r"|recommended articles|article preview|FIGURE CAPTIONS|TABLE CAPTIONS"
    r"|SUPPLEMENT DESCRIPTIONS)\s*$"
)
_SECTION = re.compile(
    r"(?im)^\s*(?:#{1,6}\s*)?(?:\d[.\d]*\.?\s+)?(materials? and methods?"
    r"|patients? and methods?|methods?|results?|findings|discussion"
    r"|conclusions?|case (?:report|presentation|description|history)"
    r"|clinical (?:presentation|evaluation|report|findings)"
    r"|family (?:history|studies)|study population)(?:\s+and\s+\w+)?\s*$"
)
_ABSTRACT = re.compile(r"(?im)^(?:#{1,4}\s*)?abstract\s*$")
_WALL = re.compile(
    r"(?im)^(?:#{1,4}\s*)?(?:access this article|buy now|sign in"
    r"|article preview|sign in to access|purchase this article"
    r"|preview of subscription content)\s*$"
)


def _is_publisher_landing_stub(prefix: str) -> bool:
    """Detect publisher metadata/navigation shells that lack article headings."""
    low = prefix.lower()
    if "j-stage home" in low and "article overview" in low:
        return True
    if "empty dropzone" in low and "search for more papers by this author" in low:
        return True
    return False


def body_screen(head: str) -> str:
    """Label the article body in the first bytes of a packet.

    Returns ``structured_body``, ``unstructured``, ``abstract_or_short``,
    ``access_page``, ``abstract_fallback`` or ``empty_or_short``.
    """
    if len(head.strip()) < 300:
        return "empty_or_short"
    opening = head[:4096].lower()
    if (
        "# abstract-only fallback" in opening
        or "contains only the pubmed abstract" in opening
    ):
        return "abstract_fallback"
    shell = publisher_shell_reason(head)
    if shell:
        return shell
    fold = _FOLD.search(head)
    main = head[: fold.start()] if fold else head
    stop = _BOUNDARY.search(main)
    if stop:
        main = main[: stop.start()]
    if _WALL.search(main[:6000]):
        return "access_page"
    matches = list(_SECTION.finditer(main))
    if not matches:
        if _is_publisher_landing_stub(main[:6000]):
            return "access_page"
        return "unstructured"
    first = matches[0].start()
    # Section labels inside a short structured abstract are not an article
    # body; require a section heading after the abstract.
    if (
        _ABSTRACT.search(main[:first])
        and first < 1000
        and len(main[:first].split()) < 130
    ):
        later = [m for m in matches if m.start() > 1700]
        if not later:
            return "abstract_or_short"
        first = later[0].start()
    words = len(main[first:].split())
    if words < 240:
        return "abstract_or_short"
    classes = {m[1].lower() for m in matches if m.start() >= first}
    if len(classes) >= 2 or (
        any(name.startswith("case ") for name in classes) and words >= 320
    ):
        return "structured_body"
    return "unstructured"


_EMAIL_ALERT_WALL_RE = re.compile(
    r"(?i)email\s+alert[^\n]{0,120}(?:\n\s*){1,4}(?:#{1,4}\s*)?sign\s+in\b"
)
_PIPE_TABLE_ROW_RE = re.compile(r"(?m)^\|[^|\n]+\|[^|\n]+\|")
#: Variant notations a folded supplement must print for a publisher landing
#: page to be read anyway.
_SUPPLEMENT_VARIANT_TOKENS = 5
_HUMAN_CLINICAL_RESCUE_RE = re.compile(
    r"\b(?:human\s+(?:patients?|subjects?|probands?|cohort|carriers?|families|"
    r"long[- ]qt|lqt\d*|brugada|cpvt|cardiomyopathy|arrhythmia|heart|cardiac)"
    r"|(?:index\s+)?probands?"
    r"|(?:long[- ]qt|brugada|cpvt|cardiomyopathy|arrhythmia)\s+(?:patients?|probands?|cohort|families))\b",
    re.IGNORECASE,
)


def is_non_article_packet(screen: str, head: str, size_bytes: int) -> bool:
    """Return True when ``screen`` confirms the packet lacks usable article text.

    ``empty_or_short`` and ``abstract_fallback`` are always excluded. For
    ``access_page`` and ``abstract_or_short``, guard against false-positive
    exclusions on free articles carrying a sidebar ``### Sign in`` email-alert
    widget or compact clinical case reports / table-heavy articles that contain
    real variant tables or full-text variant evidence.
    """
    if screen in {"empty_or_short", "abstract_fallback"}:
        return True
    if screen not in NON_ARTICLE_BODY_SCREENS:
        return False
    if screen in {"abstract_reference_shell", "publisher_login", "database_navigation"}:
        return not has_substantive_supplement_content(head)

    fold = _FOLD.search(head)
    main = head[: fold.start()] if fold else head
    stop = _BOUNDARY.search(main)
    if stop:
        main = main[: stop.start()]
    # Supplement-only or caption-leading packets leave an empty main prefix;
    # fall back to the raw packet head so real variant tables are not dropped.
    if len(main.strip()) < 300:
        main = head

    has_pipe_table = len(_PIPE_TABLE_ROW_RE.findall(head[:100_000])) >= 4
    has_variant_token = bool(_VARIANT_TOKEN_RE.search(head[:40_000]))

    if screen == "access_page":
        # Ignore footer/sidebar "email alert -> ### Sign in" widgets on free
        # articles if removing them removes the paywall hit or if substantial
        # article prose / tables are present. Publisher landing shells without
        # article headings stay excluded.
        if not _SECTION.search(main) and _is_publisher_landing_stub(main[:6000]):
            # The landing page has no article, but a folded supplement that
            # prints variants is still worth reading (RYR2 29925740: the
            # per-patient table is the supplement).
            supplement = head[fold.start() :] if fold else ""
            return (
                len(_VARIANT_TOKEN_RE.findall(supplement)) < _SUPPLEMENT_VARIANT_TOKENS
            )
        cleaned_main = _EMAIL_ALERT_WALL_RE.sub("", main[:6000])
        if not _WALL.search(cleaned_main):
            return False
        if has_pipe_table and size_bytes >= 8_000:
            return False
        return True

    if screen == "abstract_or_short":
        # Compact case reports and table-heavy short communications (>= 5 KB
        # with pipe tables or explicit variant tokens + Case/Results heading)
        # carry real patient data and should not be mistaken for abstract stubs.
        if has_pipe_table:
            return False
        if size_bytes >= 10_000 and has_variant_token:
            return False
        if (
            size_bytes >= 5_000
            and re.search(
                r"(?im)^(?:#{1,6}\s*)?case\s+(?:report|presentation)\s*$", main
            )
            and has_variant_token
        ):
            return False
        return True

    return True


def read_packet(path: Path) -> tuple[str, int, str]:
    """Return the SHA-256, byte count and screened head of a packet."""
    digest = hashlib.sha256()
    size = 0
    head = bytearray()
    with path.open("rb") as stream:
        while chunk := stream.read(1 << 20):
            digest.update(chunk)
            size += len(chunk)
            if len(head) < SCREEN_BYTES:
                head.extend(chunk[: SCREEN_BYTES - len(head)])
    return digest.hexdigest(), size, bytes(head).decode("utf-8", "replace")


def live_status(path: Path) -> str:
    """The corpus builder's status for the bytes on disk."""
    if is_reusable_fulltext_source(path):
        return "ok"
    if is_usable_fulltext_source(path):
        return "body_only"
    return "stub"


def triage_packet(gene: str, head: str) -> tuple[str, str]:
    """Cheap $0 deterministic pre-screen for non-human or non-clinical packets.

    Conservative by design (fail-open for clinical recall): only excludes
    packets that name a non-human target-gene ortholog in the title/opening,
    trigger GVF's veterinary/non-human source guard, or carry zero clinical
    genetics / variant signals in the screened article body.
    """
    from pipeline.steps import _nonhuman_veterinary_source_reason

    fold = _FOLD.search(head)
    main = head[: fold.start()] if fold else head
    stop = _BOUNDARY.search(main)
    if stop:
        main = main[: stop.start()]
    # Supplement-only or caption-leading packets leave an empty main prefix;
    # fall back to the raw packet head so real variant tables are not dropped.
    if len(main.strip()) < 300:
        main = head

    title_lines = []
    for line in main[:2500].splitlines()[:30]:
        stripped = line.strip()
        if not stripped:
            continue
        if _ABSTRACT.match(stripped) or _SECTION.match(stripped):
            break
        title_lines.append(stripped)
    title_block = "\n".join(title_lines[:8])
    if names_nonhuman_ortholog(title_block, gene) and not re.search(
        r"\b(?:humans?|patients?|probands?|kindreds?)\b",
        title_block,
        re.IGNORECASE,
    ):
        return "nonhuman_ortholog", f"title names non-human {gene} ortholog"

    vet_reason = _nonhuman_veterinary_source_reason(main)
    if vet_reason and not _HUMAN_CLINICAL_RESCUE_RE.search(main[:15_000]):
        return "nonhuman_source", vet_reason

    body_sample = main[:40_000]
    has_clinical = bool(_CLINICAL_TRIAGE_RE.search(body_sample))
    has_variant = bool(_VARIANT_TOKEN_RE.search(body_sample))
    if not has_clinical and not has_variant:
        if _PURE_SIMULATION_RE.search(body_sample):
            return (
                "low_clinical_signal",
                "computational simulation without clinical or variant terms",
            )
        return (
            "low_clinical_signal",
            "no clinical genetics or variant notation terms in body",
        )

    return "clinical_candidate", "passed_deterministic_triage"


@dataclass
class JobList:
    jobs: list[dict] = field(default_factory=list)
    acquisition: list[dict] = field(default_factory=list)
    filtered: list[dict] = field(default_factory=list)
    summary: dict = field(default_factory=dict)


def build_jobs(
    corpus: Path,
    genes: Optional[Iterable[str]] = None,
    *,
    estimate_tokens: Optional[Callable[[str, str, Path], int]] = None,
    input_limit_tokens: Optional[int] = None,
    exclude_non_article_screens: bool = True,
    filter_non_clinical: bool = False,
    include_pmid: Optional[Callable[[str], bool]] = None,
) -> JobList:
    """Sort every indexed and on-disk paper of ``genes`` into jobs, acquisition, or filtered.

    ``exclude_non_article_screens`` (default True) routes packets labelled
    ``access_page`` or ``abstract_or_short`` by ``body_screen`` to
    ``acquisition`` instead of paying a whole-paper LLM call on a login wall or
    short stub. ``filter_non_clinical`` (default False) routes packets that fail
    ``triage_packet`` into ``filtered``; triage labels are always recorded on
    admitted jobs.

    ``estimate_tokens(gene, pmid, path)`` is optional; with it each job also
    records ``estimated_input_tokens`` and, when ``input_limit_tokens`` is
    given, ``single_call``.
    """
    outside_scope = 0
    index_path = corpus / "INDEX.json"
    index_bytes = index_path.read_bytes()
    index = json.loads(index_bytes)["genes"]
    wanted = sorted(genes) if genes else sorted(index)
    unknown = [g for g in wanted if g not in index]
    if unknown:
        raise ValueError(f"Genes absent from {index_path}: {', '.join(unknown)}")

    out = JobList()
    status_counts: Counter = Counter()
    screen_counts: Counter = Counter()
    triage_counts: Counter = Counter()
    filtered_reasons: Counter = Counter()
    reasons: Counter = Counter()
    mismatches = []
    stub_papers = 0
    for gene in wanted:
        records = index[gene]
        for pmid in sorted(records, key=lambda p: (len(p), p)):
            if include_pmid is not None and not include_pmid(pmid):
                outside_scope += 1
                continue
            record = records[pmid]
            path = corpus / gene / pmid / f"{pmid}{PACKET_SUFFIX}"
            row = {
                "gene": gene,
                "pmid": pmid,
                "source": record.get("fulltext")
                or f"corpus/{gene}/{pmid}/{pmid}{PACKET_SUFFIX}",
                "index_status": record.get("full_text_status"),
            }
            if not path.is_file():
                out.acquisition.append({**row, "reason": "packet_missing"})
                reasons["packet_missing"] += 1
                continue
            sha, size, head = read_packet(path)
            matches = sha == record.get("source_sha256")
            status = row["index_status"] if matches else live_status(path)
            if not matches:
                mismatches.append(
                    {
                        "gene": gene,
                        "pmid": pmid,
                        "index_status": row["index_status"],
                        "live_status": status,
                    }
                )
            screen = body_screen(head)
            triage_status, triage_reason = triage_packet(gene, head)
            row.update(
                source_sha256=sha,
                source_bytes=size,
                index_digest_matches=matches,
                status=status,
                body_screen=screen,
                triage_status=triage_status,
                triage_reason=triage_reason,
                n_figures=record.get("n_figures", 0),
                n_supplement_files=record.get("n_supplement_files", 0),
            )
            if row["n_supplement_files"]:
                # The index counts files. A service error saved under an
                # archive name, or a login page saved as a document, is a
                # file and not a supplement, so count what is on disk now.
                usable, stubs = audit_supplement_dir(
                    path.with_name(f"{pmid}_supplements")
                )
                row["n_supplement_files"] = len(usable)
                if stubs:
                    row["supplement_stubs"] = [
                        {"file": s["file"], "reason": s["reason"]} for s in stubs
                    ]
                    stub_papers += 1
            status_counts[status] += 1
            if status not in SENT_STATUSES:
                out.acquisition.append({**row, "reason": "no_article_text"})
                reasons["no_article_text"] += 1
                continue
            if exclude_non_article_screens and is_non_article_packet(
                screen, head, size
            ):
                out.acquisition.append({**row, "reason": screen})
                reasons[screen] += 1
                continue
            if filter_non_clinical and triage_status != "clinical_candidate":
                out.filtered.append({**row, "reason": triage_status})
                filtered_reasons[triage_status] += 1
                continue
            if status == "body_only":
                out.acquisition.append({**row, "reason": "supplement_incomplete"})
                reasons["supplement_incomplete"] += 1
            if estimate_tokens is not None:
                tokens = estimate_tokens(gene, pmid, path)
                row["estimated_input_tokens"] = tokens
                if input_limit_tokens is not None:
                    row["single_call"] = tokens <= input_limit_tokens
            screen_counts[screen] += 1
            triage_counts[triage_status] += 1
            out.jobs.append(row)
        gene_dir = corpus / gene
        on_disk = {
            p.name for p in gene_dir.iterdir() if p.is_dir() and p.name.isdigit()
        }
        for pmid in sorted(on_disk - set(records), key=lambda p: (len(p), p)):
            if include_pmid is not None and not include_pmid(pmid):
                outside_scope += 1
                continue
            out.acquisition.append(
                {
                    "gene": gene,
                    "pmid": pmid,
                    "source": f"corpus/{gene}/{pmid}/{pmid}{PACKET_SUFFIX}",
                    "index_status": None,
                    "reason": "not_in_index",
                }
            )
            reasons["not_in_index"] += 1

    genes_by_pmid = defaultdict(list)
    for job in out.jobs:
        genes_by_pmid[job["pmid"]].append(job["gene"])
    for job in out.jobs:
        job["other_genes"] = [g for g in genes_by_pmid[job["pmid"]] if g != job["gene"]]

    by_gene = Counter(job["gene"] for job in out.jobs)
    out.summary = {
        "index_sha256": hashlib.sha256(index_bytes).hexdigest(),
        "genes": wanted,
        "exclude_non_article_screens": exclude_non_article_screens,
        "filter_non_clinical": filter_non_clinical,
        "jobs": len(out.jobs),
        "distinct_pmids": len(genes_by_pmid),
        "jobs_sharing_a_pmid": sum(bool(job["other_genes"]) for job in out.jobs),
        "jobs_by_gene": {gene: by_gene[gene] for gene in wanted},
        "jobs_by_body_screen": dict(sorted(screen_counts.items())),
        "jobs_by_triage_status": dict(sorted(triage_counts.items())),
        "source_bytes": sum(job["source_bytes"] for job in out.jobs),
        "packets_by_status": dict(sorted(status_counts.items())),
        "acquisition": len(out.acquisition),
        "acquisition_by_reason": dict(sorted(reasons.items())),
        "filtered": len(out.filtered),
        "filtered_by_reason": dict(sorted(filtered_reasons.items())),
        "index_digest_mismatches": mismatches,
        "papers_with_supplement_stubs": stub_papers,
    }
    if include_pmid is not None:
        out.summary["outside_evaluation_scope"] = outside_scope
    if estimate_tokens is not None:
        out.summary["estimated_input_tokens"] = sum(
            job["estimated_input_tokens"] for job in out.jobs
        )
        if input_limit_tokens is not None:
            out.summary["input_limit_tokens"] = input_limit_tokens
            out.summary["jobs_over_input_limit"] = sum(
                not job["single_call"] for job in out.jobs
            )
    return out


def write_job_list(result: JobList, directory: Path) -> dict:
    """Write ``jobs.jsonl``, ``acquisition.jsonl``, ``filtered.jsonl`` and ``summary.json``.

    Returns the summary with the digests of the lists added. The content
    is deterministic for an unchanged corpus.
    """
    directory.mkdir(parents=True, exist_ok=True)
    summary = dict(result.summary)
    for name, rows in (
        ("jobs", result.jobs),
        ("acquisition", result.acquisition),
        ("filtered", result.filtered),
    ):
        payload = "".join(json.dumps(row, sort_keys=True) + "\n" for row in rows)
        _replace(directory / f"{name}.jsonl", payload)
        summary[f"{name}_sha256"] = hashlib.sha256(payload.encode()).hexdigest()
    _replace(directory / "summary.json", json.dumps(summary, indent=2) + "\n")
    return summary


def _replace(path: Path, text: str) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)
