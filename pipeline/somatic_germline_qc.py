"""Somatic-vs-germline QC for variant records (gold-free, cancer-gene-safe).

For cardiac/Mendelian genes a variant listed in a clinical table is almost
always a constitutional (germline) carrier. Cancer genes (BRCA2, etc.) are
different: their literature mixes germline hereditary cohorts with SOMATIC
tumor-sequencing — tumor biopsies, ctDNA/cfDNA, cell lines, xenografts, loss of
heterozygosity. A somatic tumor variant is NOT a heritable carrier, so counting
it as one corrupts carrier/penetrance numbers.

Two classifiers live here, with different jobs:

* **Screening estimate** — ``classify_text`` / ``classify_variant`` /
  ``annotate_variants`` flag extraction-JSON records as ``germline`` /
  ``somatic`` / ``ambiguous`` / ``unknown`` by term presence, optionally with
  paper-level context, so ``scripts/apply_somatic_germline_qc.py`` can MEASURE
  somatic contamination in a run. A bare "biopsy", "cell line" or "loss of
  heterozygosity" counts as a somatic term, which is acceptable for an estimate
  and unacceptable for a gate. It is flag-only by default; ``drop_somatic`` is
  an explicit script policy that the pipeline never uses.
* **Observation decision** — ``classify_observation`` and
  ``apply_somatic_germline_check`` (gvf-run Step 3.65) label each
  ``penetrance_data`` row from that observation's own evidence only, never the
  whole paper. ``somatic`` requires an explicit, non-negated statement that the
  variant was somatic or was observed in tumour material, and no germline,
  constitutional, familial, blood/saliva or segregation signal in the same
  evidence. The trust gate masks that row's counts (``somatic_observation``);
  every other label is a recorded flag that changes nothing.

Public API:
    classify_text(text) -> ClassifierHit
    classify_variant(variant, paper_context="") -> ClassifierHit
    annotate_variants(variants, paper_context="", policy="flag") -> dict  # summary
    classify_observation(texts) -> ClassifierHit
    apply_somatic_germline_check(db_path) -> dict  # summary

The variant dict shape matches ``pipeline.extraction`` output: each variant may
carry ``source_location`` (str), ``key_quotes`` (list[str]), and
``individual_records`` (list of objects with ``evidence_sentence`` /
``phenotype_details``). All are optional; missing text yields ``unknown``.
"""

from __future__ import annotations

import json
import re
import sqlite3
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Optional

# High-precision SOMATIC (tumor-derived, non-heritable) indicators. Chosen to be
# safe as case-insensitive substrings (stems match plurals, e.g. "tumor" ->
# "tumors"/"tumoral"); short ambiguous acronyms are intentionally omitted.
SOMATIC_TERMS: tuple[str, ...] = (
    "somatic",
    "tumor",
    "tumour",
    "ctdna",
    "cfdna",
    "circulating tumor",
    "cell line",
    "cell-line",
    "xenograft",
    "loss of heterozygosity",
    "biopsy",
    "biopsies",
    "tcga",
    "tumor tissue",
    "tumour tissue",
    "tumor specimen",
    "tumor sample",
    "metastas",
    "metastat",
    "ffpe",
    "formalin-fixed",
    "tumor-normal",
    "tumor-only",
    "neoplas",
    "somatic mutation",
    "tumor dna",
)

# GERMLINE / constitutional / heritable-carrier indicators.
GERMLINE_TERMS: tuple[str, ...] = (
    "germline",
    "constitutional",
    "inherited",
    "hereditary",
    "carrier",
    "proband",
    "pedigree",
    "familial",
    "family history",
    "family member",
    "segregat",
    "peripheral blood",
    "blood sample",
    "blood-derived",
    "leukocyte",
    "lymphocyte",
    "saliva",
    "heterozygous carrier",
    "de novo",
    "unaffected relative",
    "autosomal dominant",
    "autosomal recessive",
)

GERMLINE = "germline"
SOMATIC = "somatic"
AMBIGUOUS = "ambiguous"
UNKNOWN = "unknown"


@dataclass
class ClassifierHit:
    """The somatic/germline verdict for one record plus its supporting terms."""

    label: str
    somatic_terms: list[str]
    germline_terms: list[str]

    def to_dict(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "somatic_terms": self.somatic_terms,
            "germline_terms": self.germline_terms,
        }


def _matches(text_lower: str, terms: Iterable[str]) -> list[str]:
    return sorted({t for t in terms if t in text_lower})


def classify_text(text: str | None) -> ClassifierHit:
    """Classify a blob of evidence text as somatic / germline / ambiguous / unknown.

    Both signals present -> ``ambiguous`` (a paper discussing tumor AND germline
    cohorts); exactly one -> that label; neither -> ``unknown``. The matched
    terms are returned so a human or a downstream gate can adjudicate.
    """
    text_lower = (text or "").lower()
    somatic = _matches(text_lower, SOMATIC_TERMS)
    germline = _matches(text_lower, GERMLINE_TERMS)
    return ClassifierHit(
        label=_label(somatic, germline), somatic_terms=somatic, germline_terms=germline
    )


def _label(somatic: list[str], germline: list[str]) -> str:
    if somatic and germline:
        return AMBIGUOUS
    if somatic:
        return SOMATIC
    if germline:
        return GERMLINE
    return UNKNOWN


def _variant_text(variant: dict[str, Any], paper_context: str = "") -> str:
    """Collect every text field on a variant record that carries cohort context."""
    parts: list[str] = [paper_context or ""]
    sl = variant.get("source_location")
    if isinstance(sl, str):
        parts.append(sl)
    quotes = variant.get("key_quotes")
    if isinstance(quotes, list):
        parts.extend(str(q) for q in quotes)
    records = variant.get("individual_records")
    if isinstance(records, list):
        for rec in records:
            if not isinstance(rec, dict):
                continue
            for key in ("evidence_sentence", "phenotype_details"):
                val = rec.get(key)
                if isinstance(val, str):
                    parts.append(val)
    return "\n".join(p for p in parts if p)


def classify_variant(variant: dict[str, Any], paper_context: str = "") -> ClassifierHit:
    """Classify one variant record using all of its evidence text + paper context."""
    return classify_text(_variant_text(variant, paper_context))


def annotate_variants(
    variants: list[dict[str, Any]],
    paper_context: str = "",
    policy: str = "flag",
) -> dict[str, Any]:
    """Annotate (and optionally filter) variants by somatic/germline status.

    ``policy="flag"`` (default) writes ``variant["somatic_germline_flag"]`` on
    every variant and changes nothing else. ``policy="drop_somatic"`` ALSO
    removes records labelled ``somatic`` (ambiguous/unknown are kept — never
    dropped on a guess). Returns a summary with per-label counts and the
    ``somatic_fraction`` contamination estimate (somatic+ambiguous / total).
    """
    if policy not in ("flag", "drop_somatic"):
        raise ValueError(f"unknown policy: {policy!r}")

    counts = {GERMLINE: 0, SOMATIC: 0, AMBIGUOUS: 0, UNKNOWN: 0}
    kept: list[dict[str, Any]] = []
    dropped = 0
    for variant in variants:
        hit = classify_variant(variant, paper_context)
        variant["somatic_germline_flag"] = hit.to_dict()
        counts[hit.label] += 1
        if policy == "drop_somatic" and hit.label == SOMATIC:
            dropped += 1
            continue
        kept.append(variant)

    if policy == "drop_somatic":
        variants[:] = kept

    total = sum(counts.values())
    contaminated = counts[SOMATIC] + counts[AMBIGUOUS]
    return {
        "policy": policy,
        "total": total,
        "counts": counts,
        "dropped_somatic": dropped,
        "somatic_fraction": (contaminated / total) if total else 0.0,
    }


# --------------------------------------------------------------------------- #
# Observation decision (gvf-run Step 3.65, consumed by the trust gate)
# --------------------------------------------------------------------------- #

#: Stored with every label, so a label records the rule generation behind it.
OBSERVATION_RULE_VERSION = "somatic_observation_v1"
#: ``penetrance_data`` columns written by ``apply_somatic_germline_check``.
ORIGIN_LABEL_COLUMN = "origin_label"
ORIGIN_EVIDENCE_COLUMN = "origin_evidence"

_VARIANT_NOUNS = (
    r"mutations?|variants?|alterations?|substitutions?|changes?|snvs?|indels?|"
    r"deletions?|insertions?|duplications?|frameshifts?|events?"
)

# Each pattern is an explicit statement that this variant is somatic. The flag
# says whether the statement is itself built on a negation ("absent from the
# matched normal sample"), so the negation check must not cancel it.
_SOMATIC_STATEMENTS: tuple[tuple[re.Pattern[str], bool], ...] = (
    (
        re.compile(
            r"\bsomatic(?:ally)?[\s-]+(?:acquired\s+|arising\s+)?"
            rf"(?:{_VARIANT_NOUNS})\b"
            r"|\bsomatically\s+(?:acquired|arising|derived|mutated)\b"
            r"|\bof\s+somatic\s+origin\b",
            re.IGNORECASE,
        ),
        False,
    ),
    (
        re.compile(
            r"\b(?:is|was|were|are|been)\s+(?:(?:likely|probably|presumably|"
            r"presumed|confirmed|considered|shown|found|determined|deemed)\s+"
            r"(?:to\s+be\s+|as\s+)?)?somatic\b(?![\s-]+mosaic)",
            re.IGNORECASE,
        ),
        False,
    ),
    (
        re.compile(r"\btumou?r[\s-]+(?:only|specific|restricted)\b", re.IGNORECASE),
        False,
    ),
    (
        re.compile(r"\bct[\s-]?DNA\b|\bcirculating\s+tumou?r\s+DNA\b", re.IGNORECASE),
        False,
    ),
    (
        re.compile(
            r"\b(?:absent|not\s+(?:detected|found|present|identified|observed|seen))"
            r"\s+(?:in|from)\s+(?:the\s+|a\s+)?(?:patient'?s\s+)?(?:matched\s+|"
            r"paired\s+|corresponding\s+)?(?:normal|germ[\s-]?line|constitutional|"
            r"blood|leu[ck]ocyte|lymphocyte)",
            re.IGNORECASE,
        ),
        True,
    ),
)
# Tumour material named as where a variant was seen. Counts only in a clause
# that also names a variant or an observation verb, so "tumor necrosis factor",
# "a brain tumour in 2001" or "tumour suppressor genes" never qualify.
_TUMOUR_SPECIMEN_RE = re.compile(
    r"\btumou?r\s+(?:tissues?|specimens?|samples?|DNA|biops(?:y|ies)|blocks?|"
    r"material|genomes?|exomes?|sequencing)\b"
    r"|\b(?:in|from|within)\s+(?:(?:the|a|an|his|her|their|its|each|both|all|"
    r"matched|paired|primary|resected|corresponding)\s+)*(?:[a-z]+\s+)?tumou?rs?\b"
    r"(?!\s+(?:suppressor|necrosis|marker|board|grade|stage|size|type|registry|"
    r"lysis|growth|burden|risk|formation|predisposition|syndromes?|spectrum|"
    r"phenotypes?|histor(?:y|ies)))"
    r"|\btumou?rs?\s+(?:harbou?r\w*|carr(?:y|ies|ied)|contain\w*|show(?:ed|s)?|"
    r"revealed)\b",
    re.IGNORECASE,
)
_OBSERVATION_CUE_RE = re.compile(
    rf"\b(?:{_VARIANT_NOUNS})\b|\b(?:identified|detected|found|observed|present|"
    r"seen|harbou?r\w*|carr(?:y|ies|ied|ying)|sequenced|revealed|confirmed)\b",
    re.IGNORECASE,
)
# Clauses that never establish a somatic origin for this observation: a second
# hit or loss of the wild-type allele in the tumour of a germline carrier, and
# an external somatic database annotation.
_NOT_THIS_OBSERVATION_RE = re.compile(
    r"\bloss\s+of\s+heterozygosity\b|\bLOH\b|\bsecond[\s-]hit\b|"
    r"\bloss\s+of\s+the\s+(?:wild[\s-]?type|normal|second|remaining|other)\s+allele\b|"
    r"\b(?:COSMIC|TCGA|cBioPortal|ICGC|databases?|catalogu?e)\b",
    re.IGNORECASE,
)
_GERMLINE_SIGNAL_RE = re.compile(
    r"\bgerm[\s-]?line\b|\bconstitution(?:al|ally)\b|\bconstitutive\b|"
    r"\binherit(?:ed|ance|able)\b|\bheritable\b|\bhereditary\b|\bfamilial\b|"
    r"\bfamil(?:y|ies)\s+(?:members?|histor(?:y|ies)|screening|stud(?:y|ies)|"
    r"cascade)\b|\bpedigrees?\b|\b(?:co-?)?segregat\w*|\bprobands?\b|"
    r"\bcarriers?\b|\b(?:mothers?|fathers?|parents?|parental|maternal(?:ly)?|"
    r"paternal(?:ly)?|siblings?|sisters?|brothers?|sons?|daughters?|offspring|"
    r"relatives?|cousins?|twins?)\b|\bde\s+novo\b|\bmosaic(?:ism)?\b|"
    r"\bautosomal\b|\bblood\b|\bleu[ck]ocytes?\b|\blymphocytes?\b|\bsaliva\b|"
    r"\bbuccal\b|\bmouthwash\b",
    re.IGNORECASE,
)
_NEGATOR_RE = re.compile(
    r"\b(?:no|not|non|nor|neither|never|without|absent|absence|lack\w*|negative|"
    r"exclud\w*|free|unlikely|cannot|rather\s+than|instead\s+of|ruled\s+out)\b",
    re.IGNORECASE,
)
_POST_NEGATION_RE = re.compile(
    r"^[\s-]*(?:negative|absent|free)\b"
    r"|^\W*(?:[\w'-]+\W+){0,3}?(?:was|were|is|are|has\s+been|have\s+been)\s+"
    r"(?:not|never|absent|negative|excluded|ruled\s+out)\b",
    re.IGNORECASE,
)
_CLAUSE_SPLIT_RE = re.compile(
    r"(?<=[.!?])\s+(?=[A-Z(\[])|[;\n]+|,?\s+(?i:but|whereas|while|however|although)\s+"
)
_NEGATION_WINDOW_WORDS = 5


def _negated(clause: str, start: int, end: int) -> bool:
    """Whether a negator governs the match: a few words before it, or a
    ``was not`` / ``negative`` predicate right after it, in the same clause."""
    before = re.findall(r"[\w'-]+", clause[:start])[-_NEGATION_WINDOW_WORDS:]
    if _NEGATOR_RE.search(" ".join(before)):
        return True
    return bool(_POST_NEGATION_RE.match(clause[end : end + 80]))


def classify_observation(texts: Iterable[Optional[str]]) -> ClassifierHit:
    """Label one count observation from its own evidence texts.

    ``somatic`` needs at least one explicit, non-negated somatic statement and
    no non-negated germline signal; both present is ``ambiguous``; a germline
    signal alone is ``germline``; neither is ``unknown``. The matched phrases
    are returned for the audit record.
    """
    somatic: list[str] = []
    germline: list[str] = []
    for text in texts:
        if not text:
            continue
        for clause in _CLAUSE_SPLIT_RE.split(str(text)):
            if not clause or not clause.strip():
                continue
            if not _NOT_THIS_OBSERVATION_RE.search(clause):
                for pattern, negation_defined in _SOMATIC_STATEMENTS:
                    for match in pattern.finditer(clause):
                        if negation_defined or not _negated(
                            clause, match.start(), match.end()
                        ):
                            somatic.append(match.group(0))
                if _OBSERVATION_CUE_RE.search(clause):
                    for match in _TUMOUR_SPECIMEN_RE.finditer(clause):
                        if not _negated(clause, match.start(), match.end()):
                            somatic.append(match.group(0))
            for match in _GERMLINE_SIGNAL_RE.finditer(clause):
                if not _negated(clause, match.start(), match.end()):
                    germline.append(match.group(0))
    somatic_terms = sorted({" ".join(term.lower().split()) for term in somatic})
    germline_terms = sorted({" ".join(term.lower().split()) for term in germline})
    return ClassifierHit(
        label=_label(somatic_terms, germline_terms),
        somatic_terms=somatic_terms,
        germline_terms=germline_terms,
    )


def _as_int(value: Any) -> Optional[int]:
    if value is None or value == "":
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


# Count facts bind to the penetrance field holding the same value.
_COUNT_FACT_FIELDS = {
    "total_carriers_observed": "carriers",
    "patient_count": "carriers",
    "affected_count": "affected",
    "unaffected_count": "unaffected",
    "uncertain_count": "uncertain",
}
_MAX_REPORTED_PMIDS = 20


def _columns(conn: sqlite3.Connection, table: str) -> set[str]:
    return {row[1] for row in conn.execute(f"PRAGMA table_info({table})")}


def apply_somatic_germline_check(db_path: str | Path) -> dict[str, Any]:
    """Label every ``penetrance_data`` observation's origin for the trust gate.

    The evidence for one row is its own: the quotes, locations and table
    captions of the ``fact_provenance`` count facts whose value equals one of
    the row's counts, plus — only when the row is the variant's sole count
    observation in that paper — the variant-paper key quotes and source
    location and the variant's individual-record evidence. Paper context, other
    variants and model notes are never read.

    Writes ``origin_label`` and ``origin_evidence`` (rule version and matched
    phrases) on every row and never changes a count. Previous labels are
    cleared and committed first, so an error part-way leaves no label for the
    gate to act on. Returns per-label counts.
    """
    conn = sqlite3.connect(str(db_path))
    try:
        conn.row_factory = sqlite3.Row
        tables = {
            row[0]
            for row in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")
        }
        summary: dict[str, Any] = {
            "rule_version": OBSERVATION_RULE_VERSION,
            "observations": 0,
            SOMATIC: 0,
            AMBIGUOUS: 0,
            GERMLINE: 0,
            UNKNOWN: 0,
            "somatic_pmids": [],
        }
        if "penetrance_data" not in tables:
            summary["note"] = "no penetrance_data table"
            return summary

        pd_cols = _columns(conn, "penetrance_data")
        for column in (ORIGIN_LABEL_COLUMN, ORIGIN_EVIDENCE_COLUMN):
            if column not in pd_cols:
                conn.execute(f"ALTER TABLE penetrance_data ADD COLUMN {column} TEXT")
        conn.execute(
            f"UPDATE penetrance_data SET {ORIGIN_LABEL_COLUMN} = NULL, "
            f"{ORIGIN_EVIDENCE_COLUMN} = NULL"
        )
        conn.commit()

        uncertain_sql = "uncertain_count" if "uncertain_count" in pd_cols else "NULL"
        rows = [
            dict(row)
            for row in conn.execute(
                f"""
                SELECT penetrance_id, variant_id, pmid,
                       total_carriers_observed AS carriers,
                       affected_count AS affected,
                       unaffected_count AS unaffected,
                       {uncertain_sql} AS uncertain
                FROM penetrance_data
                ORDER BY penetrance_id
                """
            )
        ]
        observations_per_link = Counter(
            (row["variant_id"], str(row["pmid"])) for row in rows
        )

        count_facts: dict[tuple[Any, str], list[tuple[str, int, list[Any]]]] = (
            defaultdict(list)
        )
        if "fact_provenance" in tables and {
            "fact_type",
            "fact_value",
            "evidence_quote",
            "source_location",
            "source_table",
        } <= _columns(conn, "fact_provenance"):
            placeholders = ",".join("?" for _ in _COUNT_FACT_FIELDS)
            for fact in conn.execute(
                f"""
                SELECT variant_id, pmid, fact_type, fact_value, evidence_quote,
                       source_location, source_table
                FROM fact_provenance
                WHERE fact_type IN ({placeholders})
                """,
                tuple(_COUNT_FACT_FIELDS),
            ):
                value = _as_int(fact["fact_value"])
                if value is None:
                    continue
                count_facts[(fact["variant_id"], str(fact["pmid"]))].append(
                    (
                        _COUNT_FACT_FIELDS[fact["fact_type"]],
                        value,
                        [
                            fact["evidence_quote"],
                            fact["source_location"],
                            fact["source_table"],
                        ],
                    )
                )

        shared: dict[tuple[Any, str], list[Any]] = defaultdict(list)
        if "variant_papers" in tables:
            vp_cols = _columns(conn, "variant_papers")
            quote_sql = "key_quotes" if "key_quotes" in vp_cols else "NULL"
            location_sql = "source_location" if "source_location" in vp_cols else "NULL"
            for link in conn.execute(
                f"SELECT variant_id, pmid, {quote_sql} AS key_quotes, "
                f"{location_sql} AS source_location FROM variant_papers"
            ):
                key = (link["variant_id"], str(link["pmid"]))
                if observations_per_link.get(key) != 1:
                    continue
                shared[key].append(link["source_location"])
                try:
                    quotes = json.loads(link["key_quotes"] or "[]")
                except (TypeError, ValueError):
                    quotes = [link["key_quotes"]]
                if isinstance(quotes, list):
                    shared[key].extend(str(quote) for quote in quotes if quote)
                elif quotes:
                    shared[key].append(str(quotes))
        if "individual_records" in tables:
            ir_cols = _columns(conn, "individual_records")
            text_cols = [
                col
                for col in ("evidence_sentence", "phenotype_details")
                if col in ir_cols
            ]
            if text_cols:
                for record in conn.execute(
                    f"SELECT variant_id, pmid, {', '.join(text_cols)} "
                    "FROM individual_records"
                ):
                    key = (record["variant_id"], str(record["pmid"]))
                    if observations_per_link.get(key) == 1:
                        shared[key].extend(record[col] for col in text_cols)

        updates: list[tuple[str, str, int]] = []
        somatic_pmids: set[str] = set()
        for row in rows:
            key = (row["variant_id"], str(row["pmid"]))
            values = {
                field: _as_int(row[field])
                for field in ("carriers", "affected", "unaffected", "uncertain")
            }
            texts: list[Any] = []
            for field, value, fact_texts in count_facts.get(key, ()):
                if values.get(field) == value:
                    texts.extend(fact_texts)
            texts.extend(shared.get(key, ()))
            evidence = list(dict.fromkeys(str(t) for t in texts if t))
            hit = classify_observation(evidence)
            summary["observations"] += 1
            summary[hit.label] += 1
            if hit.label == SOMATIC:
                somatic_pmids.add(str(row["pmid"]))
            updates.append(
                (
                    hit.label,
                    json.dumps(
                        {
                            "rule": OBSERVATION_RULE_VERSION,
                            "somatic": hit.somatic_terms,
                            "germline": hit.germline_terms,
                            "evidence_texts": len(evidence),
                        },
                        sort_keys=True,
                    ),
                    row["penetrance_id"],
                )
            )
        conn.executemany(
            f"UPDATE penetrance_data SET {ORIGIN_LABEL_COLUMN} = ?, "
            f"{ORIGIN_EVIDENCE_COLUMN} = ? WHERE penetrance_id = ?",
            updates,
        )
        conn.commit()
        summary["somatic_pmids"] = sorted(somatic_pmids)[:_MAX_REPORTED_PMIDS]
        return summary
    finally:
        conn.close()
