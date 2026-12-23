"""Table-routing extraction.

Replacement for the "load whole paper into the LLM" extraction path, in three
steps:

  1. Enumerate every markdown table in the paper, capture its caption + header +
     a small data-row preview.
  2. Map each table's columns to fields. A table whose own headers and data
     identify its columns is mapped in code. Only the remaining tables go, as a
     compact inventory, to the provider-aware table-router model
     (``Settings.get_table_router_model``), which returns which of them hold
     variant data and a column→field mapping for each one (e.g. "col 2 = cdna,
     col 3 = protein, col 4 = patient_count").
  3. Run a deterministic parser over the routed tables — no LLM cell reads.

For papers with no usable variant tables (case reports, narrative-only studies)
the caller falls back to the existing full-text extraction path, so we never
*lose* recall, we just stop spending tokens on the easy cases.

Design notes:
  - The router prompt is intentionally small (~1-2k tokens in, <500 tokens out)
    so 8-way concurrency at Azure barely registers against TPM ceilings.
  - Column mapping comes back as integer indices into the header row's
    pipe-split cells. The parser still reads header text for the decisions it
    owns: it drops a mapped count column whose header names an ID, a
    denominator or an allele frequency, chooses the carrier-phenotype columns
    by the shared row-phenotype rule (``pipeline.phenotype_cells``), and keeps
    alternative count columns as separate source views.
  - The parser preserves the existing variant schema produced by
    `ExpertExtractor._parse_markdown_table_variants`, so downstream
    aggregation / SQLite migration code is unchanged.
"""

from __future__ import annotations

import json
import logging
import re
from dataclasses import dataclass, field, replace
from decimal import Decimal, InvalidOperation
from functools import lru_cache
from typing import Any, Dict, List, Optional, Sequence, Tuple

from pipeline.phenotype_cells import (
    EXPLICIT_UNAFFECTED_HEADER_KEYS,
    names_genotype_positive_phenotype_negative,
    row_phenotype_columns,
    row_phenotype_status,
)
from utils.gene_metadata import (
    gene_alias_regex,
    get_gene_aliases,
    known_gene_aliases,
    max_cdna_position,
)
from utils.legacy_notation import (
    gene_supports_legacy_notation,
    normalize_legacy_notation,
)
from utils.source_text import normalize_header_text, normalize_notation_token
from utils.variant_normalizer import AA_MAP_REVERSE

logger = logging.getLogger(__name__)


# Headers we accept in the column mapping — also used to validate router output.
_KNOWN_FIELDS = {
    "gene",
    "cdna",
    "protein",
    "patient_count",
    "affected",
    "unaffected",
    "uncertain",
    "phenotype",
    "clinical_significance",
}

_INFER_ROW_PATIENT_COUNT = -1


@dataclass
class MarkdownTable:
    """One markdown table sliced out of a paper's full-text markdown."""

    table_id: str
    caption: Optional[str]
    header_line: str
    header_cells: List[str]
    data_lines: List[str]
    char_start: int
    char_end: int
    section: Optional[str] = None
    # Title row lifted off a pandas-rendered spreadsheet by
    # `_promote_spreadsheet_title_header`. Kept apart from `caption` on purpose:
    # a title may AFFIRM that a table is scoped to the extraction target (which
    # disables a destructive row-level gene guard), but it must never be able to
    # whole-table-reject, because it is not an anchored "Table N." caption.
    sheet_title: Optional[str] = None
    # Converter-supplied workbook digest and physical row coordinates. Empty
    # for ordinary Markdown/HTML tables; these are locators, never trust stamps.
    spreadsheet_source: Optional[Dict[str, Any]] = None

    def header_preview(self, max_chars: int = 240) -> str:
        # Render parsed cells with `|` separators and per-cell trimming so the
        # router sees useful content even when the original markdown was padded
        # with hundreds of spaces per cell (PMC-converted supplementary tables).
        cells = [c.strip()[:60] for c in self.header_cells if c.strip()]
        h = "| " + " | ".join(cells) + " |" if cells else self.header_line.strip()
        return h if len(h) <= max_chars else h[: max_chars - 1] + "…"

    def data_preview(self, n_rows: int = 2, max_chars: int = 240) -> List[str]:
        out: List[str] = []
        for row in self.data_lines[:n_rows]:
            cells = [c.strip()[:60] for c in _split_pipe_row(row)]
            r = "| " + " | ".join(cells) + " |" if cells else row.strip()
            if len(r) > max_chars:
                r = r[: max_chars - 1] + "…"
            out.append(r)
        return out


@dataclass
class RoutedTable:
    """A table the router flagged as containing variant data, plus its column mapping."""

    table_id: str
    column_mapping: Dict[str, int]
    confidence: Optional[float] = None
    notes: Optional[str] = None
    table: Optional[MarkdownTable] = None


@dataclass
class RouterResult:
    """Outcome of the routing phase."""

    routed_tables: List[RoutedTable] = field(default_factory=list)
    error: Optional[str] = None
    used_fallback: bool = False
    # Every table id `enumerate_markdown_tables` produced for this paper, routed
    # or not. Recorded so a decline can be told apart from "there was nothing to
    # route" when auditing the router after the fact.
    enumerated_table_ids: List[str] = field(default_factory=list)


# Outcome codes written to extraction_metadata["table_router_outcome"].
ROUTER_OUTCOME_APPROVED = "approved"
# Router approved tables, but the caller found too few variants to short-circuit
# the full-text path, so the router output was demoted to extraction hints.
ROUTER_OUTCOME_APPROVED_BELOW_THRESHOLD = "approved_below_threshold"
ROUTER_OUTCOME_NO_USABLE_TABLES = "no_usable_tables"
ROUTER_OUTCOME_LLM_ERROR = "llm_error"
ROUTER_OUTCOME_CRASHED = "crashed"
ROUTER_OUTCOME_DISABLED = "disabled"
# Feature flag on, but a precondition (gene symbol, source text) was missing.
ROUTER_OUTCOME_SKIPPED = "skipped"

# Test hook: the closed set of outcome codes written to ``table_router_outcome``.
# Runtime code uses the individual constants; a unit test reads this tuple to
# pin the wire values.
ROUTER_OUTCOMES = (
    ROUTER_OUTCOME_APPROVED,
    ROUTER_OUTCOME_APPROVED_BELOW_THRESHOLD,
    ROUTER_OUTCOME_NO_USABLE_TABLES,
    ROUTER_OUTCOME_LLM_ERROR,
    ROUTER_OUTCOME_CRASHED,
    ROUTER_OUTCOME_DISABLED,
    ROUTER_OUTCOME_SKIPPED,
)

# Caps so papers with dozens of supplementary tables cannot bloat the
# extraction JSON. Counts stay exact; only the per-table detail is capped.
MAX_ROUTER_DETAIL_TABLES = 12
MAX_ROUTER_NOTE_CHARS = 200
MAX_ROUTER_ERROR_CHARS = 300


def build_router_decision_metadata(
    *,
    model: Optional[str],
    outcome: str,
    routed: Optional[Sequence[RoutedTable]] = None,
    enumerated_table_ids: Optional[Sequence[str]] = None,
    variants_parsed: int = 0,
    error: Optional[str] = None,
    max_detail_tables: int = MAX_ROUTER_DETAIL_TABLES,
) -> Dict[str, Any]:
    """Build a compact, JSON-safe record of one router decision.

    The router's column->field mapping is applied deterministically to every row
    of a routed table, so a single mapping error scales to hundreds of rows.
    Persisting the mapping (plus what was enumerated but declined) is what makes
    that judgment call auditable and scorable after the run.

    Observability only: nothing here feeds back into routing.
    """
    routed_tables = list(routed or [])
    enumerated = [str(t) for t in (enumerated_table_ids or [])]
    routed_ids = {r.table_id for r in routed_tables}
    declined = [t for t in enumerated if t not in routed_ids]

    mappings: Dict[str, Dict[str, int]] = {}
    confidences: Dict[str, float] = {}
    notes: Dict[str, str] = {}
    for r in routed_tables[:max_detail_tables]:
        mappings[r.table_id] = dict(r.column_mapping or {})
        if r.confidence is not None:
            confidences[r.table_id] = r.confidence
        if r.notes:
            notes[r.table_id] = str(r.notes)[:MAX_ROUTER_NOTE_CHARS]

    meta: Dict[str, Any] = {
        "table_router_model": model,
        "table_router_outcome": outcome,
        "table_router_tables_enumerated": len(enumerated),
        "table_router_tables_routed": len(routed_tables),
        "table_router_variants_parsed": int(variants_parsed),
        "table_router_mappings": mappings,
        "table_router_confidences": confidences,
        "table_router_notes": notes,
    }
    if declined:
        meta["table_router_tables_declined"] = declined[:max_detail_tables]
    if len(routed_tables) > max_detail_tables or len(declined) > max_detail_tables:
        meta["table_router_detail_truncated"] = True
    if error:
        meta["table_router_error"] = str(error)[:MAX_ROUTER_ERROR_CHARS]
    return meta


_TABLE_CAPTION_RE = re.compile(
    r"^\s*(?:\*\*)?(?:(?:supplementary|supplemental)\s+)?"
    r"(e?table\s+s?\d+[a-z]?[.:]|tbl\.?\s*s?\d+[.:])",
    re.IGNORECASE,
)

# Some publishers separate a numbered label from its title with only a space.
# A noun phrase immediately above the header distinguishes this form from body
# references such as "Table 2 summarizes the KCNQ1 observations."
_UNPUNCTUATED_SUMMARY_CAPTION_RE = re.compile(
    r"^(?:\*\*)?(?:(?:supplementary|supplemental)\s+)?"
    r"(?:e?table|tbl\.?)\s+s?\d+[a-z]?\s+summary\s+of\s+\S",
    re.IGNORECASE,
)

# A markdown heading that names a table ("### Table 1", "## eTable 2A"). PMC's
# XML→markdown conversion emits the label as a heading and the descriptive
# caption as a separate paragraph beneath it.
_TABLE_HEADING_RE = re.compile(
    r"^\s*#{1,6}\s*(e?table\s+s?\d+[a-z]?|tbl\.?\s*s?\d+[a-z]?)\s*[.:]?\s*$",
    re.IGNORECASE,
)


def _split_pipe_row(line: str) -> List[str]:
    """Split a markdown row on `|`, dropping empty leading/trailing cells."""
    parts = [c.strip() for c in line.split("|")]
    if parts and parts[0] == "":
        parts = parts[1:]
    if parts and parts[-1] == "":
        parts = parts[:-1]
    return parts


def _is_separator(line: str) -> bool:
    """Detect markdown table separator rows like `|---|---|` or `|:--|--:|`.

    Linear-time character scan — replaced an earlier regex that exhibited
    catastrophic backtracking on long non-separator lines.
    """
    s = line.strip()
    if not s:
        return False
    if "|" not in s:
        return False
    if "-" not in s:
        return False
    # Every non-pipe character must be one of -, :, or whitespace
    for ch in s:
        if ch not in "|-: \t":
            return False
    # Must contain at least one stretch of >=3 dashes, e.g. ---
    return "---" in s


# Header content cues that suggest a candidate is actually a variant / patient
# data table rather than artifact text rendered as a pipe-table.
_TABLE_CONTENT_KEYWORDS = (
    "variant",
    "mutation",
    "cdna",
    "protein",
    "amino acid",
    "aachange",
    "patient",
    "carrier",
    "proband",
    "family",
    "subject",
    "case",
    "kindred",
    "affected",
    "unaffected",
    "genotype",
    "phenotype",
    "lqt",
    "syndrome",
    "snv",
    "snp",
    "allele",
    "exon",
    "intron",
    "nucleotide",
    "missense",
    "nonsense",
    "frameshift",
    "splice",
    "deletion",
    "insertion",
    "lqts",
    "p.",
    "c.",
)

_GWAS_OR_ASSAY_HEADERS = {
    "chr",
    "chromosome",
    "bp",
    "position",
    "snp",
    "snv",
    "rsid",
    "locus",
    "ea",
    "eaf",
    "beta",
    "se",
    "p",
    "pvalue",
    "construct",
    "current",
    "activation",
    "tailcurrent",
}

_HEADER_FIELD_KEYWORDS = {
    "gene": ("gene", "symbol"),
    "cdna": (
        "cdna",
        "codingdna",
        "nucleotide",
        "dna",
        "ntchange",
        "cdnachange",
        # Clinical-panel and ClinVar-style exports label the columns by HGVS
        # level ("HGVSc" / "HGVSp"); nothing else in the header says "cDNA".
        "hgvsc",
        "hgvscoding",
    ),
    "protein": (
        "protein",
        "aminoacid",
        "aachange",
        "proteinchange",
        "mutation",
        "variant",
        "hgvsp",
        "hgvsprotein",
    ),
    "patient_count": (
        "carrier",
        "patient",
        "proband",
        "subject",
        "individual",
        "family",
        "kindred",
        "ncarrier",
        "number",
        "count",
        "total",
    ),
    "affected": (
        "affected",
        "symptomatic",
        "case",
        "lqt",
        "cpvt",
        "brs",
        "disease",
    ),
    # Matched before "affected", so "Not affected" is never an affected column.
    "unaffected": tuple(
        dict.fromkeys(
            (
                "unaffected",
                "asymptomatic",
                "control",
                "healthy",
                "normal",
                "nonaffected",
                *EXPLICIT_UNAFFECTED_HEADER_KEYS,
            )
        )
    ),
    "uncertain": ("uncertain", "unknown", "equivocal", "borderline", "ambiguous"),
    # The mapped phenotype column keeps its cells out of the off-target gene
    # guard. The cells read as the carrier's phenotype are chosen separately,
    # by ``phenotype_cells.row_phenotype_columns``, where a bare "clinical"
    # names no phenotype.
    "phenotype": ("phenotype", "diagnosis", "clinical", "symptom"),
    "clinical_significance": (
        "pathogenic",
        "classification",
        "significance",
        "interpretation",
    ),
}

# Subsets of the affected/unaffected keyword lists that are ambiguous between a
# per-variant clinical count and a case-control *cohort* total. On assay /
# case-control tables, a column whose header matches ONLY these (e.g. "Cases",
# "Controls") is a cohort column, not a per-variant affected/unaffected count;
# mapping it inflates counts (the worst MAE axis). Gated by strict_cohort_labels.
_AMBIGUOUS_COHORT_KEYWORDS = {
    "affected": ("case", "disease"),
    "unaffected": ("control", "healthy", "normal"),
}


def _field_header_match(
    header: str,
    field: str,
    *,
    strict_cohort_labels: bool,
    has_assay_or_gwas_cue: bool,
) -> bool:
    """True when ``header`` maps to ``field``, honoring the cohort-label guard.

    Equivalent to ``any(kw in header for kw in _HEADER_FIELD_KEYWORDS[field])``
    except that, when ``strict_cohort_labels`` is set and the table looks like a
    case-control / assay table, an affected/unaffected header matching ONLY
    ambiguous cohort terms (case/disease, control/healthy/normal) is rejected so
    a cohort total is not assigned as a per-variant count.
    """
    matches = [kw for kw in _HEADER_FIELD_KEYWORDS[field] if kw in header]
    if not matches:
        return False
    if (
        strict_cohort_labels
        and has_assay_or_gwas_cue
        and field in _AMBIGUOUS_COHORT_KEYWORDS
        and all(kw in _AMBIGUOUS_COHORT_KEYWORDS[field] for kw in matches)
    ):
        return False
    return True


def _strict_cohort_labels_enabled() -> bool:
    """Read the strict_cohort_labels flag from Settings (default False)."""
    try:
        from config.settings import get_settings

        return bool(getattr(get_settings(), "strict_cohort_labels", False))
    except Exception:
        return False


_ROW_LEVEL_SUBJECT_KEYWORDS = (
    "patient",
    "patientnumber",
    "patientno",
    "patientid",
    "proband",
    "probandnumber",
    "probandno",
    "probandid",
    "subject",
    "subjectnumber",
    "subjectno",
    "subjectid",
    "caseid",
    "case",
    "casenumber",
    "caseno",
    "family",
    "kindred",
    "individual",
    "adultnumber",
    "childnumber",
    "participant",
    "pedigree",
    "member",
)

_CLINICAL_CONTEXT_KEYWORDS = (
    "age",
    "sex",
    "gender",
    "phenotype",
    "diagnosis",
    "clinical",
    "symptom",
    "syncope",
    "qtc",
    "qtinterval",
    "ecg",
    "arrhythmia",
    "onset",
    "sudden",
    "death",
    "therapy",
    "treatment",
    "schwartz",
    "score",
)

_FAMILY_HISTORY_CONTEXT_TOKENS = (
    "infamily",
    "familyhistory",
    "familial",
    "familymember",
    "affectedrelative",
    "relativewith",
    "pedigreehistory",
    "kindredhistory",
)

_CLINICAL_TIMING_TOKENS = (
    "age",
    "onset",
    "diagnosis",
    "duration",
    "followup",
)

_CLINICAL_MEASURE_TOKENS = (
    "age",
    "case",
    "cancer",
    "diagnosis",
    "duration",
    "event",
    "family",
    "followup",
    "month",
    "onset",
    "relative",
    "year",
)

# Caption can also be embedded as the first cell of the header row, e.g.
#   | Table S3: rare variants ... | ... |
_EMBEDDED_TABLE_LABEL_RE = re.compile(
    r"\btable\s*(?:s|supp|supplementary)?\s*\d", re.IGNORECASE
)


def _looks_like_variant_table(table: "MarkdownTable") -> bool:
    """Heuristic: is this candidate worth shipping to the LLM router?

    The router only judges *which* table holds variant data, but many markdown
    docs contain dozens of pseudo-tables (text formatted with pipes). Cheap
    Python-side filtering keeps the router prompt small and the LLM call fast.
    """
    if len(table.header_cells) < 2 or len(table.data_lines) < 1:
        return False
    if table.caption and (
        _TABLE_CAPTION_RE.match(table.caption)
        or _UNPUNCTUATED_SUMMARY_CAPTION_RE.match(table.caption)
    ):
        return True
    header_text = " ".join(table.header_cells).lower()
    # Embedded "Table N:" label inside the header itself counts as a real table
    if _EMBEDDED_TABLE_LABEL_RE.search(header_text):
        return True
    return any(kw in header_text for kw in _TABLE_CONTENT_KEYWORDS)


def _normalize_header(value: str) -> str:
    """Normalize a header cell for deterministic field matching.

    Delegates the character policy to :mod:`utils.source_text` so a header that
    differs from its twin only by a no-break space maps to the same key.
    """
    return normalize_header_text(value)


def _column_values(table: MarkdownTable, idx: int, limit: int = 8) -> List[str]:
    values: List[str] = []
    for row in table.data_lines[:limit]:
        cells = _split_pipe_row(row)
        if 0 <= idx < len(cells):
            values.append(cells[idx].strip())
    return values


def _looks_numeric_column(values: List[str]) -> bool:
    non_empty = [v for v in values if v and v not in {"-", "–", "—"}]
    if not non_empty:
        return False
    numeric = sum(1 for value in non_empty if _coerce_int(value) is not None)
    return numeric >= max(1, len(non_empty) // 2)


_EXPLICIT_CARRIER_COUNT_HEADERS = (
    "carrier",
    "carriers",
    "ncarrier",
    "ncarriers",
    "numberofcarriers",
    "noofcarriers",
)

_ROW_IDENTIFIER_HEADERS = (
    "adultnumber",
    "childnumber",
    "patientnumber",
    "patientno",
    "patientid",
    "probandnumber",
    "probandno",
    "probandid",
    "subjectnumber",
    "subjectno",
    "subjectid",
    "individualnumber",
    "individualno",
    "individualid",
    "participantnumber",
    "participantno",
    "participantid",
    "casenumber",
    "caseno",
    "caseid",
    "familynumber",
    "familyno",
    "familyid",
    "kindrednumber",
    "kindredno",
    "kindredid",
    "pedigreenumber",
    "pedigreeno",
    "pedigreeid",
    "sampleid",
)

_POPULATION_FREQUENCY_HEADERS = (
    "maf",
    "minorallelefrequency",
    "allelefrequency",
    "alternateallelefrequency",
    "effectallelefrequency",
    "eaf",
    "frequency",
    "freq",
    "occurrence",
    "occurrences",
    "numberofoccurrences",
    "noofoccurrences",
    "allelecount",
    "allelenumber",
    "numberofalleles",
    "alleles",
    "exac",
    "gnomad",
    "1000genomes",
    "topmed",
    "clinvar",
    "dbsnp",
)

# In-silico pathogenicity predictors. A numeric column under one of these is a
# computational score, never a human carrier/person count (extraction rule 3).
# Tokens are matched as substrings of normalized (lowercased, punctuation-
# stripped) headers, so keep them long enough to avoid colliding with real
# count headers (e.g. "sift", "cadd", "revel" are safe; bare "score" is not and
# stays out — it is a clinical-context cue, e.g. Schwartz score).
_PREDICTION_SCORE_HEADERS = (
    "sift",
    "polyphen",
    "cadd",
    "revel",
    "provean",
    "mutationtaster",
    "mutationassessor",
    "alphamissense",
    "fathmm",
    "phylop",
    "phastcons",
    "gerp",
    "metasvm",
    "metalr",
    "primateai",
    "condel",
    "insilico",
)

_DENOMINATOR_HEADERS_WHEN_CARRIER_PRESENT = (
    "totalcase",
    "totalcases",
    "case",
    "cases",
    "totalcontrol",
    "totalcontrols",
    "control",
    "controls",
    "totalsample",
    "samplesize",
    "cohortsize",
    "screened",
    "screenedn",
    "ntested",
    "numbertested",
)


def _has_explicit_carrier_header(headers: List[str]) -> bool:
    return any(
        any(token in header for token in _EXPLICIT_CARRIER_COUNT_HEADERS)
        for header in headers
    )


def _is_row_identifier_header(header: str) -> bool:
    return any(token in header for token in _ROW_IDENTIFIER_HEADERS)


def _is_population_frequency_header(header: str) -> bool:
    return any(token in header for token in _POPULATION_FREQUENCY_HEADERS)


def _is_prediction_score_header(header: str) -> bool:
    return any(token in header for token in _PREDICTION_SCORE_HEADERS)


def _is_variant_annotation_header(header: str) -> bool:
    """True for columns that annotate a variant rather than count people.

    Population-frequency allele counts (gnomAD/ExAC/TOPMed…) and in-silico
    pathogenicity predictors (SIFT/PolyPhen/CADD/REVEL…) are variant metadata,
    never carrier/person counts (extraction rules 2-3).
    """
    return _is_population_frequency_header(header) or _is_prediction_score_header(
        header
    )


# --- Clinical frequency columns that state their own denominator -------------
#
# "Carrier frequency in 7,051 cases" is a carrier COUNT expressed as a fraction:
# count = round(freq x 7051). That is categorically different from a population
# allele frequency (gnomAD/ExAC/MAF), which has no within-study denominator and
# must keep being rejected. Two guards would otherwise kill it —
# `_is_population_frequency_header` (bare token "frequency") and
# `_is_denominator_header_when_carrier_present` (the header holds both "carrier"
# and "cases") — so this is checked FIRST, and only for an anchored shape.
_CLINICAL_FREQUENCY_DENOMINATOR_RE = re.compile(
    r"\b(?:freq(?:uency|uencies)?|proportion|percent(?:age)?|rate)\b"
    r"[^|]{0,40}?"
    r"\bin\s+(?P<n>\d[\d,]{0,8})\s+"
    r"(?P<noun>cases?|controls?|patients?|probands?|individuals?|subjects?"
    r"|women|men|participants?|carriers?)"
    r"(?P<tail>\b.*)?$",
    re.IGNORECASE,
)
# Anything naming an external reference population: no within-study denominator.
_POPULATION_SOURCE_RE = re.compile(
    r"gnomad|exac|topmed|1000\s*genomes|\besp\b|\bhgvd\b|\btommo\b|"
    r"\bmaf\b|minor\s*allele|reference\s*population|public\s*database",
    re.IGNORECASE,
)
# An ALLELE frequency is per-chromosome: its denominator is 2N, not N. Reading
# it against the stated cohort size mints exactly half the true carrier count —
# an integer, so it would slip past every rounding check.
_PER_ALLELE_RE = re.compile(
    r"\ballele\s*(?:freq|frequency|frequencies)\b", re.IGNORECASE
)
# A qualifier after the cohort noun means a SUB-cohort ("in 500 cases with a
# family history"), whose denominator is not the column's population.
_SUBCOHORT_TAIL_RE = re.compile(
    r"^\s*(?:with|who|having|aged|under|over|younger|older|carrying|diagnosed|from|<|>)",
    re.IGNORECASE,
)
_CONTROL_NOUN_RE = re.compile(r"controls?|unaffected|healthy|normal", re.IGNORECASE)
_CASE_NOUN_RE = re.compile(r"cases?|patients?|probands?|affected", re.IGNORECASE)


def _clinical_frequency_denominator(header: str) -> Optional[tuple[str, int, bool]]:
    """Return (role, denominator, header_says_percent) for a self-describing
    within-study frequency column, else None.

    Deliberately conservative: a false positive here mints a fabricated carrier
    count for every row of a table, which is far worse than declining to convert.
    """
    if not header:
        return None
    text = " ".join(str(header).split())
    if _POPULATION_SOURCE_RE.search(text) or _PER_ALLELE_RE.search(text):
        return None
    match = _CLINICAL_FREQUENCY_DENOMINATOR_RE.search(text)
    if not match:
        return None
    if _SUBCOHORT_TAIL_RE.match(match.group("tail") or ""):
        return None
    try:
        denominator = int(match.group("n").replace(",", ""))
    except ValueError:
        return None
    if denominator <= 0:
        return None
    noun = match.group("noun")
    if _CONTROL_NOUN_RE.search(noun):
        role = "unaffected"
    elif _CASE_NOUN_RE.search(noun):
        role = "affected"
    else:
        # "individuals"/"subjects"/"participants"/"carriers" name a cohort
        # without saying which side of the phenotype split it is.
        return None
    says_percent = "%" in text or bool(re.search(r"percent", text, re.IGNORECASE))
    return role, denominator, says_percent


def _frequency_column_is_percent(
    values: List[str], header_says_percent: bool
) -> Optional[bool]:
    """Decide whether a frequency column is a percentage or a fraction.

    Returns None when the two signals disagree — a 0-1 column labelled "%" is
    ambiguous (0.8 could be 0.8% or 80%), and guessing either way is a silent
    order-of-magnitude error.
    """
    numeric: List[float] = []
    for value in values:
        try:
            numeric.append(float(str(value).strip().rstrip("%")))
        except (TypeError, ValueError):
            continue
    if not numeric:
        return None
    data_says_percent = max(numeric) > 1.0
    if data_says_percent and max(numeric) > 100.0:
        return None
    if header_says_percent and not data_says_percent:
        return None
    return data_says_percent or header_says_percent


def _count_from_frequency(
    value: Optional[str], denominator: int, is_percent: bool
) -> tuple[Optional[int], str]:
    """Convert a frequency cell to a carrier count, or abstain with a reason.

    The abstention rule is precision-aware. A frequency printed to D decimals
    carries an uncertainty of half an ulp, so the count it pins is only unique
    when `denominator x half_ulp < 0.5`. Beyond that the string simply does not
    determine an integer. A residual larger than the ulp window means the true
    per-variant denominator differed from the stated cohort size (genotyping
    call rate), which is tolerated up to `_FREQUENCY_APPROX_TOLERANCE` and
    recorded as approximate.

    NEVER returns 0 on an abstention: a fabricated `unaffected=0` in a
    case-control design is an unsupported 100%-penetrance claim (see
    trust_gate.UNAFFECTED_EXPECTED_DESIGNS).
    """
    if value is None:
        return None, "missing"
    text = str(value).strip().rstrip("%").replace(",", "")
    if not text or text.lower() in {"-", "na", "n/a", "none", "nan", "."}:
        return None, "missing"
    try:
        parsed = Decimal(text)
    except (InvalidOperation, ValueError):
        return None, "unparsable"
    fraction = float(parsed) / 100.0 if is_percent else float(parsed)
    if not 0.0 <= fraction <= 1.0:
        return None, "out_of_range"
    # An exact zero is a stated observation, not a rounding artifact: the column
    # prints 0.00014 for a single carrier, so a bare 0 means none were seen.
    # This is a SOURCED zero (a real cell in a real control column), which is
    # what trust_gate's unaffected-expected rule wants — unlike a zero inferred
    # from the absence of a column.
    if fraction == 0.0:
        return 0, "ok"
    half_ulp = float(Decimal(1).scaleb(parsed.as_tuple().exponent)) / 2.0
    if is_percent:
        half_ulp /= 100.0
    window = half_ulp * denominator
    if window >= 0.5:
        return None, "precision_too_coarse"
    exact = fraction * denominator
    residual = abs(exact - round(exact))
    if residual > _FREQUENCY_APPROX_TOLERANCE:
        return None, "ambiguous_rounding"
    return int(round(exact)), ("ok" if residual <= window else "approximate")


# Residual above which the stated denominator cannot be reconciled with any
# nearby integer, so no count is emitted.
_FREQUENCY_APPROX_TOLERANCE = 0.25


def _is_denominator_header_when_carrier_present(
    header: str, normalized_headers: List[str]
) -> bool:
    if not _has_explicit_carrier_header(normalized_headers):
        return False
    return any(token in header for token in _DENOMINATOR_HEADERS_WHEN_CARRIER_PRESENT)


# Counts of earlier reports of a variant: other cohorts, the literature and
# variant databases. "Other reports in Korean patients (number)", "Previously
# reported" and "BIC entries" count observations made outside this study, never
# its own carriers. ClinVar and dbSNP are population sources already.
_EXTERNAL_REPORT_COUNT_TOKENS = (
    "otherreport",
    "otherstud",
    "previousreport",
    "previouslyreported",
    "reportedpreviously",
    "previouslypublished",
    "literature",
    "database",
    "entries",
    "bicentry",
    "hgmd",
    "lovd",
)


def _is_external_report_count_header(header: str) -> bool:
    return any(token in header for token in _EXTERNAL_REPORT_COUNT_TOKENS)


# A singular subject label identifies a row. Unlike "case count" it is
# not evidence that the column holds a count of people carrying the variant.
_SUBJECT_LABELS = {"case", "patient", "subject", "individual", "proband", "participant"}
_FAMILY_LABELS = {"family", "kindred", "pedigree"}
_COUNT_PROXY_HEADERS = (
    _SUBJECT_LABELS
    | _FAMILY_LABELS
    | {
        "n",
        "samples",
        "samplecount",
        "numberofsamples",
        "noofsamples",
        "samplesize",
        "cohortsize",
        "cohortn",
        "ntested",
        "numberscreened",
        "numbertested",
        "totaltested",
        "totalscreened",
        "allelenumber",
        "numberofalleles",
        "studynumber",
        "studyid",
    }
)


def _has_subject_identifier(headers: List[str]) -> bool:
    return any(
        h in _SUBJECT_LABELS or h in _FAMILY_LABELS or _is_row_identifier_header(h)
        for h in headers
    )


def _is_non_variant_count_header(
    header: str,
    normalized_headers: List[str],
    *,
    raw_header: Optional[str] = None,
) -> bool:
    """Reject numeric columns that are visibly not per-variant carrier counts.

    `raw_header` is the un-normalized label. It is needed because
    `_normalize_header` strips the digits' commas and all whitespace, which
    destroys the "in 7,051 cases" phrase this exception keys on.
    """
    # A within-study frequency column that names its own denominator is a
    # carrier count in disguise. Checked first: it would otherwise be rejected
    # twice over, by the bare "frequency" token and — when the same header says
    # "carrier" and "cases" — by the carrier-present denominator rule.
    if raw_header and _clinical_frequency_denominator(raw_header):
        return False
    # Population exports tabulate genotype classes beside alternate-allele
    # counts and the number of callable chromosomes. Each ancestry stratum
    # repeats the columns. None describes the paper's clinical carriers.
    # Keep an independently labelled patient count eligible in a mixed table.
    if header in {"ac", "an", "af", "nhomalt"} or re.search(
        r"(?:homo|hemi|hetero)zygotes?(?:count|number)|"
        r"(?:number|count)of(?:homo|hemi|hetero)zygotes",
        header,
    ):
        has_allele_columns = "an" in normalized_headers and (
            "ac" in normalized_headers or "af" in normalized_headers
        )
        if has_allele_columns or any(
            "allelenumber" in item
            or "numberofalleles" in item
            or "allelefrequency" in item
            or _POPULATION_SOURCE_RE.search(item)
            for item in normalized_headers
        ):
            return True
    row_identifier = _is_row_identifier_header(header)
    # ``Family (No.)`` is usually an identifier, but mutation-list tables can
    # also use it as a family count when a separate serial-number column is the
    # actual row identifier.  Resolve that role from the table schema rather
    # than from any paper, gene, or caption identity.
    if (
        row_identifier
        and header in {"familyno", "familynumber"}
        and any(
            candidate in {"no", "number", "rowno", "serialno"}
            for candidate in normalized_headers
        )
    ):
        row_identifier = False
    # Clinical-characteristics tables often put a mutation next to numeric
    # phenotype summaries such as age at diagnosis, affected relatives, and
    # early-onset events.  A fuzzy ``cases`` match must not turn those measures
    # into variant carriers.
    # Require the table-level combination here rather than blacklisting every
    # ``cases`` column: ordinary per-variant case tables remain valid.
    clinical_characteristics_table = any(
        any(token in candidate for token in _FAMILY_HISTORY_CONTEXT_TOKENS)
        for candidate in normalized_headers
    ) and any(
        any(token in candidate for token in _CLINICAL_TIMING_TOKENS)
        for candidate in normalized_headers
    )
    clinical_measure = clinical_characteristics_table and any(
        token in header for token in _CLINICAL_MEASURE_TOKENS
    )
    return (
        row_identifier
        or header in _COUNT_PROXY_HEADERS
        # "Age at CPVT diagnosis" names a disease but measures time, not cases.
        or header.startswith(("ageat", "ageof", "meanage", "medianage", "ageinyears"))
        # "normalization_factor" is an assay measurement; substring matching
        # "normal" must never create an unaffected-person count (nor should a
        # normalized continuous measurement be truncated to an integer).
        or "normaliz" in header
        or "normalis" in header
        or _is_population_frequency_header(header)
        or _is_external_report_count_header(header)
        or _is_denominator_header_when_carrier_present(header, normalized_headers)
        or clinical_measure
    )


def _has_header_keyword(headers: List[str], keywords: tuple[str, ...]) -> bool:
    return any(any(kw in header for kw in keywords) for header in headers)


def _looks_like_row_level_clinical_list(
    table: MarkdownTable, mapping: Dict[str, int], has_assay_or_gwas_cue: bool
) -> bool:
    """Detect clinical mutation-list tables where each row is one carrier.

    Many curated clinical papers list one proband/patient/family per row with
    mutation + phenotype columns but no explicit ``n`` column. In that shape,
    the row itself is the carrier count. Keep the rule conservative so variant
    definition tables, assay tables, and GWAS summaries do not become fake
    patient counts.
    """
    if not any(k in mapping for k in ("cdna", "protein")):
        return False
    if any(k in mapping for k in ("patient_count", "affected", "unaffected")):
        return False

    headers = [_normalize_header(c) for c in table.header_cells]
    caption = _normalize_header(table.caption or "")
    subject_cue = _has_header_keyword(headers, _ROW_LEVEL_SUBJECT_KEYWORDS)
    clinical_cue = _has_header_keyword(headers, _CLINICAL_CONTEXT_KEYWORDS) or any(
        kw in caption for kw in _CLINICAL_CONTEXT_KEYWORDS
    )

    # The identifier is not itself a count. Use a person-per-clinical-row
    # inference only when the table independently supports that reading.
    if any(h in _COUNT_PROXY_HEADERS or _is_row_identifier_header(h) for h in headers):
        # A bare Case key plus age/manifestations does not identify which
        # phenotype (or tested population) the case number refers to.
        person_id = any(
            (h in _SUBJECT_LABELS and h != "case")
            or (
                _is_row_identifier_header(h)
                and not h.startswith(("family", "kindred", "pedigree", "sample"))
            )
            for h in headers
        )
        if not (person_id and clinical_cue):
            return False
    if has_assay_or_gwas_cue and not subject_cue:
        return False
    # An annotation/summary table keyed by variant-annotation columns
    # (population-frequency allele counts like gnomAD/ExAC, or in-silico
    # predictors like SIFT/PolyPhen/CADD/REVEL) with no subject column is
    # variant annotation, not a one-carrier-per-row clinical list. A bare
    # clinical caption/"score" cue must not mint a carrier for every annotated
    # row (e.g. PMID 33013630 Table 1: gnomAD allele count + SIFT/PolyPhen,
    # zero patient columns; or a "REVEL score | CADD score" prediction table).
    has_annotation_header = any(_is_variant_annotation_header(h) for h in headers)
    if has_annotation_header and not subject_cue:
        return False
    return subject_cue or clinical_cue


def _infer_column_mapping_from_headers(
    table: MarkdownTable,
    *,
    strict_cohort_labels: bool = False,
    target_gene: Optional[str] = None,
) -> Optional[Dict[str, int]]:
    """Infer a table mapping without an LLM when headers/data are unambiguous."""
    mapping: Dict[str, int] = {}
    normalized_headers = [_normalize_header(c) for c in table.header_cells]

    # A labeled cDNA/nucleotide column is stronger than a value-shaped guess in
    # an earlier Sample/ID column. This matters for BRCA tables whose sample IDs
    # can themselves resemble BIC indels (for example ``4184del4``).
    for idx, header in enumerate(normalized_headers):
        if any(kw in header for kw in _HEADER_FIELD_KEYWORDS["cdna"]):
            mapping["cdna"] = idx
            break

    # Avoid obvious GWAS/assay tables unless their data columns contain actual
    # HGVS-like variant notation. This keeps "AA/n" allele-frequency tables out.
    has_assay_or_gwas_cue = any(h in _GWAS_OR_ASSAY_HEADERS for h in normalized_headers)

    for idx, header in enumerate(normalized_headers):
        values = _column_values(table, idx)
        protein_by_data = any(_normalize_protein(v) for v in values)
        cdna_by_data = any(
            _looks_like_cdna_or_legacy(v, target_gene)
            or re.match(r"^(?:[NX]M_\d+(?:\.\d+)?:)?c\.", v, re.I)
            for v in values
        )
        non_variant_count_header = _is_non_variant_count_header(
            header, normalized_headers
        )

        if "gene" not in mapping and any(
            kw in header for kw in _HEADER_FIELD_KEYWORDS["gene"]
        ):
            # Substring matching on the normalized header alone is not enough:
            # "Generation" and "General comments" both contain "gene". A false
            # gene column is worse than none, because it (a) suppresses the
            # whole-table caption reject and (b) makes the per-row gene filter
            # compare variant rows against values like "F1"/"F2" and drop every
            # one — a table with a Generation column lost ALL of its own rows.
            if _column_values_look_like_genes(values):
                mapping["gene"] = idx

        # "G+/P-" keeps only "gp" once normalized, so the signed header is read
        # from the printed cell.
        if (
            not non_variant_count_header
            and "unaffected" not in mapping
            and (
                _field_header_match(
                    header,
                    "unaffected",
                    strict_cohort_labels=strict_cohort_labels,
                    has_assay_or_gwas_cue=has_assay_or_gwas_cue,
                )
                or names_genotype_positive_phenotype_negative(table.header_cells[idx])
            )
        ):
            mapping["unaffected"] = idx
            continue

        if (
            not non_variant_count_header
            and "affected" not in mapping
            and _field_header_match(
                header,
                "affected",
                strict_cohort_labels=strict_cohort_labels,
                has_assay_or_gwas_cue=has_assay_or_gwas_cue,
            )
        ):
            mapping["affected"] = idx
            continue

        if "cdna" not in mapping and (
            any(kw in header for kw in _HEADER_FIELD_KEYWORDS["cdna"]) or cdna_by_data
        ):
            mapping["cdna"] = idx
            continue

        if "protein" not in mapping and (
            any(kw in header for kw in _HEADER_FIELD_KEYWORDS["protein"])
            or protein_by_data
        ):
            mapping["protein"] = idx
            continue

        if "uncertain" not in mapping and any(
            kw in header for kw in _HEADER_FIELD_KEYWORDS["uncertain"]
        ):
            mapping["uncertain"] = idx
            continue

        if "phenotype" not in mapping and any(
            kw in header for kw in _HEADER_FIELD_KEYWORDS["phenotype"]
        ):
            mapping["phenotype"] = idx
            continue

        if "clinical_significance" not in mapping and any(
            kw in header for kw in _HEADER_FIELD_KEYWORDS["clinical_significance"]
        ):
            mapping["clinical_significance"] = idx
            continue

        if (
            not non_variant_count_header
            and "patient_count" not in mapping
            and any(kw in header for kw in _HEADER_FIELD_KEYWORDS["patient_count"])
        ):
            if _looks_numeric_column(values):
                mapping["patient_count"] = idx

    # Converters can erase the header of a rowspan-like gene column. Recover it
    # from column structure so parse_routed_table can forward-fill groups and
    # keep off-target rows out of any target-gene extraction.
    if "gene" not in mapping:
        inferred_gene_idx = _infer_unnamed_gene_column(
            table.header_cells,
            table.data_lines,
            target_gene=target_gene,
        )
        if inferred_gene_idx is not None:
            mapping["gene"] = inferred_gene_idx

    # If a notation column has a generic "mutation/variant" header, data decides
    # whether it is cDNA or protein. Prefer explicit cDNA/protein when present.
    for idx, _header in enumerate(normalized_headers):
        if "cdna" in mapping and "protein" in mapping:
            break
        values = _column_values(table, idx)
        if "cdna" not in mapping and any(
            _looks_like_cdna_or_legacy(v, target_gene) for v in values
        ):
            mapping["cdna"] = idx
        if "protein" not in mapping and any(_normalize_protein(v) for v in values):
            mapping["protein"] = idx

    # Within-study frequency columns that state their own denominator. Run AFTER
    # the loop above so an EXPLICIT integer count column always wins: a derived
    # count carries the paper's rounding, so letting it shadow a stated integer
    # would trade exact numbers for approximate ones.
    for idx, raw_header in enumerate(table.header_cells):
        resolved = _clinical_frequency_denominator(raw_header)
        if not resolved:
            continue
        role, _denominator, says_percent = resolved
        if role in mapping:
            continue
        if (
            _frequency_column_is_percent(_column_values(table, idx), says_percent)
            is None
        ):
            # Percent-vs-fraction could not be resolved; converting would risk a
            # 100x error, so leave the column unmapped.
            continue
        mapping[role] = idx

    if _looks_like_row_level_clinical_list(table, mapping, has_assay_or_gwas_cue):
        mapping["patient_count"] = _INFER_ROW_PATIENT_COUNT

    has_notation = any(k in mapping for k in ("cdna", "protein"))
    has_count = any(k in mapping for k in ("patient_count", "affected", "unaffected"))
    if not (
        has_notation and (has_count or _has_subject_identifier(normalized_headers))
    ):
        return None
    if has_assay_or_gwas_cue and not any(
        any(
            _looks_like_cdna_or_legacy(v, target_gene) or _normalize_protein(v)
            for v in _column_values(table, i)
        )
        for i in range(len(table.header_cells))
    ):
        return None
    return mapping


# A separator-less pipe block needs at least this many consecutive `|` rows
# (header + >=2 data rows) before we treat it as a table. Office-format
# supplements (.doc/.docx) converted to text emit pipe-delimited rows with no
# `|---|` separator at all, so requiring one made every such table invisible.
_MIN_BORDERLESS_ROWS = 3


# --- Spreadsheet title rows -------------------------------------------------
#
# pandas renders an xlsx sheet whose first row is a merged title as
#
#     | Supplementary Data 1: ... | Unnamed: 1 | Unnamed: 2 | ... |
#     |:--------------------------|:-----------|:-----------| ... |
#     | Chr | Pos | ... | Carrier frequency | Carrier frequency | ... |
#     |     |     | ... | in 7,051 cases    | in 11,241 controls| ... |
#     | 8   | ... |
#
# so the markdown header is the TITLE and the real column names are data row 0,
# with any wrapped header fragment on data row 1. `_join_wrapped_header` cannot
# reach them because the `|:---|` separator sits in between.
_UNNAMED_COLUMN_RE = re.compile(r"^unnamed:?\s*\d+$", re.IGNORECASE)

# A sheet title reads like a caption. A *spanned group label* ("Cases",
# "Controls") also renders its continuation cells as "Unnamed: N", and
# promoting under one of those would destroy the group distinction the header
# encodes — so require the first cell to actually look like a title.
_SHEET_TITLE_HINT_RE = re.compile(
    r"\b(?:table|supplement\w*|data|dataset|list|appendix|file|sheet)\b",
    re.IGNORECASE,
)
_MIN_SHEET_TITLE_CHARS = 25
# The promoted row has to look like a header, not like data. Require at least
# this many cells that a field matcher recognizes.
_MIN_PROMOTED_FIELD_HITS = 2


def _is_spreadsheet_title_header(header_cells: List[str]) -> bool:
    """Is this markdown header a spreadsheet title row rather than column names?"""
    if len(header_cells) < 4:
        return False
    first = header_cells[0].strip()
    rest = [c.strip() for c in header_cells[1:]]
    # EVERY non-first cell must be a pandas placeholder (or blank). A real
    # hierarchical header keeps at least one named group in the tail
    # ("| Cases | Unnamed: 1 | Controls | Unnamed: 3 |"), which fails here.
    if not all(not c or _UNNAMED_COLUMN_RE.match(c) for c in rest):
        return False
    if not any(_UNNAMED_COLUMN_RE.match(c) for c in rest):
        return False
    return len(first) >= _MIN_SHEET_TITLE_CHARS and bool(
        _SHEET_TITLE_HINT_RE.search(first)
    )


def _promoted_field_hits(cells: List[str]) -> int:
    """How many cells read as a recognizable column name?"""
    hits = 0
    for cell in cells:
        normalized = _normalize_header(cell)
        if not normalized:
            continue
        if any(
            any(kw in normalized for kw in keywords)
            for keywords in _HEADER_FIELD_KEYWORDS.values()
        ):
            hits += 1
    return hits


def _promote_spreadsheet_title_header(table: MarkdownTable) -> MarkdownTable:
    """Promote the real header out from under a spreadsheet title row.

    Returns `table` unchanged when the shape does not apply. The discarded
    title becomes the caption when the table had none, so caption-scoped gene
    guards keep working.
    """
    if not table.data_lines or not _is_spreadsheet_title_header(table.header_cells):
        return table

    # Historical conversions left title notes and blank rows above the labels.
    # Search only a short preamble, and never step past a notation-bearing row.
    header_offset = 0
    while header_offset < min(20, len(table.data_lines)):
        candidate = [
            c.strip() for c in _split_pipe_row(table.data_lines[header_offset])
        ]
        if _promoted_field_hits(candidate) >= _MIN_PROMOTED_FIELD_HITS:
            break
        if any(
            _normalize_protein(c) or _looks_like_cdna_or_legacy(c) for c in candidate
        ):
            return table
        header_offset += 1
    if header_offset >= min(20, len(table.data_lines)):
        return table
    promoted = [c.strip() for c in _split_pipe_row(table.data_lines[header_offset])]
    if _promoted_field_hits(promoted) < _MIN_PROMOTED_FIELD_HITS:
        # Row 0 is data, not a header. Leave the table alone.
        return table

    idx = header_offset + 1
    while idx < len(table.data_lines):
        fragment = [c.strip() for c in _split_pipe_row(table.data_lines[idx])]
        if not fragment or not _is_header_continuation(fragment):
            break
        for col, piece in enumerate(fragment):
            if piece and col < len(promoted):
                promoted[col] = (promoted[col] + " " + piece).strip()
        idx += 1

    # The discarded title is worth keeping as a caption, but only when it names
    # no gene. `parse_routed_table` whole-table-rejects a captioned table whose
    # caption scopes to a gene other than the target, so a sheet title such as
    # "...11 breast cancer genes..." would newly trigger that on any promoted
    # table that did not also gain a gene column. Enumeration does not know the
    # target gene, so the safe rule is target-agnostic: adopt the title only
    # when it introduces no gene scope at all.
    title = table.header_cells[0].strip()
    caption = table.caption
    if caption is None and not _caption_gene_scope(title):
        caption = title

    return replace(
        table,
        header_line=table.data_lines[header_offset],
        header_cells=promoted,
        data_lines=table.data_lines[idx:],
        caption=caption,
        sheet_title=title,
    )


def _is_header_continuation(cells: List[str]) -> bool:
    """Is this row a wrapped fragment of the header above it, not a data row?

    Office-to-text conversion wraps a long header cell across physical lines,
    leaving every *other* cell blank::

        |Region |Nucleotide |Variant |Mutation Type |Location |No. of |
        |       |           |        |              |         |patient|
        |       |           |        |              |         |s      |

    A data row fills most of its cells; a wrapped header fragment fills one or
    two. Callers only consult this *before* the first real data row, so a
    mostly-blank continuation of a data row can never reach it.
    """
    if not cells:
        return False
    non_blank = sum(1 for c in cells if c.strip())
    if non_blank == 0:
        return False
    # An in-band gene divider is, by definition, a row with exactly one
    # populated cell — the same shape as a wrapped header fragment. In the
    # separator-less branch it was therefore concatenated into the header
    # ("Nucleotide" + "BRCA1" -> "NucleotideBRCA1") and the table never
    # partitioned, so the second gene's rows leaked into the first gene's run.
    # A cell that reads as a bare gene label is a divider, not a header.
    if _gene_section_divider(cells) is not None:
        return False
    return non_blank <= max(1, len(cells) // 3)


def _join_wrapped_header(
    lines: List[str], header_idx: int, stop_idx: int
) -> Tuple[List[str], int]:
    """Rebuild a header split across physical lines.

    Returns ``(header_cells, next_index)`` where ``next_index`` is the first
    line that is *not* part of the header.

    Fragments are concatenated with no separator. Whether the break was
    mid-word (``patient`` + ``s``) or between words (``No. of`` + ``patients``)
    is undecidable from the text alone, but the choice is immaterial for
    matching: ``_normalize_header`` keeps only alphanumerics, so both
    ``"No. ofpatients"`` and ``"No. of patient s"`` normalize to
    ``noofpatients``. No-space join is preferred so a mid-word break — the
    common case, since conversion wraps on width — stays one readable token in
    the preview shipped to the router.
    """
    header_cells = _split_pipe_row(lines[header_idx])
    idx = header_idx + 1
    while idx < stop_idx:
        cells = _split_pipe_row(lines[idx])
        if not cells or not _is_header_continuation(cells):
            break
        for col, frag in enumerate(cells):
            frag = frag.strip()
            if not frag or col >= len(header_cells):
                continue
            header_cells[col] = (header_cells[col].rstrip() + frag).strip()
        idx += 1
    return header_cells, idx


def _lookback_caption(lines: List[str], header_index: int) -> Optional[str]:
    """Return the caption above a table header, or None when unanchored.

    Two shapes occur in practice and both must be captured, because the caption
    is the ONLY gene-scoping signal for a table with no gene column:

        (a) inline      "Table 1. Mutations in BRCA1 gene"
        (b) PMC/XML→md  "### Table 1" / blank / "Mutations in BRCA1 gene"

    Shape (b) is what the PMC converter emits and it was invisible to the
    original lookback, which required `_TABLE_CAPTION_RE` to match the first
    non-blank line and then `break`ed unconditionally. Across a 400-paper corpus
    sample that scanner captured 0 captions out of 330 tables, which silently
    disabled every caption-derived guard — see the cross-gene reject in
    `parse_routed_table`.

    Deliberately anchored, not greedy: a descriptive line is accepted only when
    it sits under a "Table N" label. Treating arbitrary preceding prose as a
    caption lets a body paragraph naming another gene reject a legitimate table,
    which is a measured recall loss, not a hypothetical one.
    """
    preceding: List[tuple[int, str]] = []
    for back in range(1, 8):
        idx = header_index - back
        if idx < 0:
            break
        candidate = lines[idx].strip()
        if not candidate:
            continue
        if candidate.startswith("|"):
            break
        preceding.append((idx, candidate))
        if len(preceding) >= 3:
            break

    for pos, (_, candidate) in enumerate(preceding):
        if _TABLE_CAPTION_RE.match(candidate) or (
            pos == 0 and _UNPUNCTUATED_SUMMARY_CAPTION_RE.match(candidate)
        ):
            return candidate
        heading = _TABLE_HEADING_RE.match(candidate)
        if heading:
            label = heading.group(1).strip()
            descriptive = preceding[pos - 1][1] if pos > 0 else ""
            if descriptive and not _TABLE_HEADING_RE.match(descriptive):
                return f"{label}. {descriptive}"
            return label
    return None


def enumerate_markdown_tables(
    text: str, *, only_variant_like: bool = True
) -> List[MarkdownTable]:
    """Walk a markdown document and slice out every pipe-table.

    A "table" here is a stretch of consecutive `|`-rows containing a separator
    row (`|---|---|`). We capture the caption (immediately preceding line that
    matches "Table N." or starts with "Table" + a digit) plus all data rows.

    With ``only_variant_like=True`` (default) we drop candidates that have no
    "Table N." caption *and* no variant-ish keyword in their header — these are
    almost always paragraph text that happens to contain `|` separators in the
    PMC XML→markdown conversion.
    """
    lines = text.splitlines()
    cum_offsets = [0]
    for line in lines:
        cum_offsets.append(cum_offsets[-1] + len(line) + 1)  # +1 for newline

    tables: List[MarkdownTable] = []
    i = 0
    counter = 0
    while i < len(lines):
        line = lines[i]
        # Detect a separator → step back one line to find the header
        if _is_separator(line) and i > 0:
            header_line = lines[i - 1]
            if not header_line.strip().startswith("|"):
                i += 1
                continue
            header_cells = _split_pipe_row(header_line)
            if len(header_cells) < 2:
                i += 1
                continue
            # Walk forward collecting data rows until we hit a non-pipe line
            data_lines: List[str] = []
            j = i + 1
            while j < len(lines):
                row = lines[j]
                if not row.strip().startswith("|") and not row.strip().startswith("|"):
                    if not row.strip():
                        # blank line ends the table (markdown convention)
                        break
                    if not row.lstrip().startswith("|"):
                        break
                if _is_separator(row):
                    j += 1
                    continue
                if row.strip().startswith("|"):
                    data_lines.append(row)
                    j += 1
                    continue
                break

            caption = _lookback_caption(lines, i - 1)

            char_start = cum_offsets[max(0, i - 1)]
            char_end = cum_offsets[min(len(lines), j)]
            counter += 1
            tables.append(
                MarkdownTable(
                    table_id=f"T{counter}",
                    caption=caption,
                    header_line=header_line,
                    header_cells=header_cells,
                    data_lines=data_lines,
                    char_start=char_start,
                    char_end=char_end,
                )
            )
            i = j
            continue

        # Separator-less pipe block. Office-format supplements (.doc/.docx)
        # converted to text emit pipe-delimited rows with no `|---|` row at
        # all, so the branch above never fired and the table was invisible to
        # the router — the whole document scored as "no usable variant tables".
        # Only claim a run that contains NO separator, so a bordered table is
        # still handled by the branch above (which needs to see the separator
        # first) and can never be emitted twice.
        if line.strip().startswith("|") and not _is_separator(line):
            j = i
            saw_separator = False
            while j < len(lines) and lines[j].strip().startswith("|"):
                if _is_separator(lines[j]):
                    saw_separator = True
                    break
                j += 1
            run_len = j - i
            if saw_separator or run_len < _MIN_BORDERLESS_ROWS:
                i += 1
                continue

            # A one-column text export (for example a CSV rendered inside a
            # Markdown cell) cannot supply a two-column mapping. Consume the
            # block once: retrying every suffix repeatedly concatenated tens of
            # thousands of rows as a wrapped header, taking minutes or longer.
            if len(_split_pipe_row(lines[i])) < 2:
                i = j
                continue

            header_cells, data_start = _join_wrapped_header(lines, i, j)
            data_lines = [
                row for row in lines[data_start:j] if row.strip().startswith("|")
            ]
            if len(header_cells) < 2 or not data_lines:
                i = j
                continue

            # Same anchored lookback as the bordered branch above — this
            # branch was added in the same series and kept the pre-fix logic
            # (first non-blank line, caption regex only, unconditional break),
            # so borderless tables stayed captionless and unscoped.
            caption = _lookback_caption(lines, i)

            counter += 1
            tables.append(
                MarkdownTable(
                    table_id=f"T{counter}",
                    caption=caption,
                    header_line=lines[i],
                    header_cells=header_cells,
                    data_lines=data_lines,
                    char_start=cum_offsets[i],
                    char_end=cum_offsets[min(len(lines), j)],
                )
            )
            i = j
            continue
        i += 1

    # Applied to BOTH construction branches above (bordered and borderless) and
    # BEFORE the variant-like filter, so a promoted table is judged on its real
    # column names rather than on "Unnamed: 3".
    tables = [_promote_spreadsheet_title_header(t) for t in tables]

    # Comments are emitted once per converted worksheet block. Do not borrow a
    # previous block's coordinates across another table or worksheet heading.
    previous_end = 0
    for table in tables:
        prefix = text[previous_end : table.char_start]
        markers = list(re.finditer(r"<!-- gvf-spreadsheet (\{[^\n]+\}) -->", prefix))
        if markers:
            try:
                metadata = json.loads(markers[-1].group(1))
                if isinstance(metadata, dict) and isinstance(
                    metadata.get("data_start_row"), int
                ):
                    table.spreadsheet_source = metadata
                    table.sheet_title = metadata.get("sheet_title") or table.sheet_title
            except (ValueError, TypeError):
                pass
        previous_end = table.char_end

    if only_variant_like:
        tables = [t for t in tables if _looks_like_variant_table(t)]
    return tables


def build_router_prompt(
    tables: List[MarkdownTable],
    gene_symbol: str,
    *,
    sample_rows: int = 3,
) -> str:
    """Compact JSON-friendly inventory of every detected table.

    The router only sees: caption, header, and a few sample rows per table — plus
    the gene we are extracting. It never sees the full paper text. Sample rows
    are critical for tables exported from Excel/CSV where the markdown header is
    just `Unnamed: 1 | Unnamed: 2 | ...` (a common PMC supplementary artifact);
    the router then infers column types from the data values.
    """
    lines: List[str] = []
    for t in tables:
        block = [f"### {t.table_id}"]
        if t.caption:
            block.append(f"caption: {t.caption.strip()[:240]}")
        block.append(f"header: {t.header_preview(max_chars=320)}")
        previews = t.data_preview(n_rows=sample_rows, max_chars=320)
        for k, row in enumerate(previews, 1):
            block.append(f"row{k}: {row}")
        lines.append("\n".join(block))
    inventory = "\n\n".join(lines)

    instructions = f"""You are routing markdown tables for downstream deterministic
extraction of variant data. You will NOT extract any variants yourself. The
target gene of interest is {gene_symbol}, but multi-gene tables (LQTS panels,
arrhythmia panels, supplementary variant lists across many genes) ALSO qualify
as long as they have a "Gene" column — the parser will filter rows by gene.

Output each qualifying table's column→field mapping using 0-based column
indices into the header row.

Allowed field names (omit a field if no column matches):
  - gene              — column listing the gene symbol (KCNH2, SCN5A, etc.)
  - cdna              — column with c. or HGVS coding-DNA notation
  - protein           — column with p. or short-form amino acid notation
  - patient_count     — explicit variant-specific carriers / patients / probands
                        / "n detected" counts
  - affected          — affected/symptomatic carrier count
  - unaffected        — unaffected/asymptomatic carrier count
  - uncertain         — equivocal/borderline carrier count
  - phenotype         — clinical phenotype text
  - clinical_significance — pathogenicity classification

A table qualifies if it has at least one of {{cdna, protein}} AND at least one
of {{patient_count, affected, unaffected}}. A clinical mutation-list table with
one patient/proband/family/subject/case per row also qualifies even if it has no
explicit count column; in that case set "patient_count": -1 to tell the parser
to count one carrier per row. Multi-gene panel tables qualify even if the
preview rows show non-{gene_symbol} variants. Tables that list functional
assays, drug screens, primer sequences, in silico predictions,
GWAS/association statistics, allele-frequency summaries, lead SNPs, or columns
such as Locus/SNV/CHR/BP/EA/AA/EAF/beta/SE/p/n do NOT qualify — skip them.
In those tables, AA usually means alternate allele and n is cohort size, not a
patient/carrier count.
Do NOT map denominator, row-ID, or population-frequency columns to patient_count:
"Total case(s)" is a screened/case denominator when a "Carrier(s)" column is
present; use "Carrier(s)" instead. "Adult number", "child number", "patient ID",
and "case no." are row identifiers; for one-patient-per-row clinical lists set
"patient_count": -1. "MAF", "allele frequency", "No. of occurrences",
ExAC/gnomAD/1000 Genomes counts, and allele denominators are population data,
not clinical carrier counts.

Return strict JSON. No prose. No markdown fences. Schema:

{{
  "variant_tables": [
    {{
      "table_id": "T1",
      "column_mapping": {{
        "cdna": 0,
        "protein": 1,
        "patient_count": 2,
        "affected": 3,
        "unaffected": 4
      }},
      "confidence": 0.0_to_1.0,
      "notes": "optional short reason"
    }}
  ]
}}

If no table qualifies, return {{"variant_tables": []}} exactly.

Tables to route:

{inventory}
"""
    return instructions.strip()


def parse_router_response(raw: str) -> List[RoutedTable]:
    """Parse the router's JSON output into RoutedTable objects.

    Tolerates fenced JSON, leading prose, and trailing chatter. Drops mappings
    that violate the field allowlist or use non-integer indices.
    """
    if not raw:
        return []

    text = raw.strip()
    # Strip ```json fences if present
    if text.startswith("```"):
        text = re.sub(r"^```[a-zA-Z0-9_]*\s*", "", text)
        text = re.sub(r"\s*```\s*$", "", text)
    # Locate the first decodable JSON object so prose-prefixed responses work
    # even when the prose itself contains braces. raw_decode ignores trailing
    # prose after the object; rfind('}') was unsafe when trailing analysis
    # embedded braces (e.g. "I picked table {ID: 5}").
    candidate_starts = [idx for idx, char in enumerate(text) if char == "{"]
    if not candidate_starts:
        return []

    data = None
    decoder = json.JSONDecoder()
    last_error = None
    for start in candidate_starts:
        try:
            parsed, _end = decoder.raw_decode(text[start:])
        except json.JSONDecodeError as e:
            last_error = e
            continue
        if isinstance(parsed, dict):
            data = parsed
            break

    if data is None:
        if last_error:
            logger.warning("table_router: JSON parse failed: %s", last_error)
        return []

    items = data.get("variant_tables") or []
    out: List[RoutedTable] = []
    for item in items:
        tid = item.get("table_id")
        mapping = item.get("column_mapping") or {}
        if not tid or not isinstance(mapping, dict):
            continue
        clean: Dict[str, int] = {}
        for field_name, idx in mapping.items():
            if field_name not in _KNOWN_FIELDS:
                continue
            try:
                parsed_idx = int(idx)
            except (TypeError, ValueError):
                continue
            if parsed_idx < 0 and not (
                field_name == "patient_count" and parsed_idx == _INFER_ROW_PATIENT_COUNT
            ):
                continue
            clean[field_name] = parsed_idx
        if not clean:
            continue
        # Must have at least one notation column AND one count column
        has_notation = any(k in clean for k in ("cdna", "protein"))
        has_count = any(k in clean for k in ("patient_count", "affected", "unaffected"))
        if not (has_notation and has_count):
            continue
        out.append(
            RoutedTable(
                table_id=str(tid),
                column_mapping=clean,
                confidence=item.get("confidence"),
                notes=item.get("notes"),
            )
        )
    return out


def _coerce_int(value: Any) -> Optional[int]:
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        return int(value)
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return int(value)
    s = str(value).strip()
    # Strip footnote markers, percent signs, and trailing parenthetical notes
    s = re.sub(r"[  ]", "", s)
    s = re.sub(r"\([^)]*\)", "", s).strip()
    s = s.rstrip("*†‡§¶")
    try:
        return int(s)
    except ValueError:
        try:
            return int(float(s))
        except ValueError:
            return None


_AA_TOKEN = r"(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY])"
_PROTEIN_VARIANT_RE = re.compile(
    r"^(?:"
    # Stop-loss extensions: p.*1160Argext*12, p.Ter1160Lysext*?
    rf"(?:p\.)?(?:\*|Ter|Stop)\d{{1,5}}(?:{_AA_TOKEN})?ext(?:\*|Ter|Stop)?(?:\d+|\?)"
    # Legacy splice labels: L799splice, Q530spl, A344sp
    rf"|(?:p\.)?{_AA_TOKEN}\d{{1,5}}(?:splice|spl|sp)"
    # Standard point/range substitutions, nonsense, synonymous '=', start-loss '?', frameshift, indels, delins
    r"|(?:p\.)?"
    rf"{_AA_TOKEN}\d{{1,5}}"
    rf"(?:_{_AA_TOKEN}\d{{1,5}})?"
    r"(?:"
    rf"(?:{_AA_TOKEN}|[ACDEFGHIKLMNPQRSTVWY])?"
    r"fs(?:(?:Ter|Stop|[+/\*X])*\d*[X\*]?|\d+(?:X|\*))"
    rf"|delins(?:(?:{_AA_TOKEN})+|[*X])"
    rf"|{_AA_TOKEN}"
    r"|Ter|Stop"
    r"|[ACDEFGHIKLMNPQRSTVWY*X?=]"
    r"|del\d*"
    r"|dup"
    rf"|ins(?:{_AA_TOKEN}|[ACDEFGHIKLMNPQRSTVWY]+)?"
    r")"
    r"|(?:p\.)?\d{1,5}_\d{1,5}"
    r"ins(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY]+)"
    r"|p\.\d{1,5}_\d{1,5}"
    r"dup(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY]+)"
    r")$",
    re.IGNORECASE,
)

_CDNA_VARIANT_RE = re.compile(
    r"^c\.[\*-]?\d+(?:[+-]\d+)?[ACGT]>[ACGT]$"
    r"|^c\.[\*-]?\d+(?:[+-]\d+)?(?:del|dup|ins)(?:[ACGT]*|\d{1,6})$"
    r"|^c\.[\*-]?\d+(?:_(?:c\.)?[\*-]?\d+)?(?:del|dup|ins)(?:[ACGT]*|\d{1,6})$"
    # delins / indel (including intronic/UTR/numeric length)
    r"|^c\.[\*-]?\d+(?:[+-](?:\d+|\?))?(?:_(?:c\.)?[\*-]?\d+(?:[+-](?:\d+|\?))?)?del(?:[ACGT]*|\d{1,6})ins[ACGT]+$"
    # Intronic / uncertain exon breakpoint range (c.169-198_273+820del, c.169-?_273+?del)
    r"|^c\.\d+[+-](?:\d+|\?)_(?:c\.)?\d+[+-](?:\d+|\?)(?:del|dup|ins)(?:[ACGT]*|\d{1,6})$"
    # Legacy IVS splice notation (IVS9+1G>A, IVS24+1delG, IVS2as-24C>T)
    r"|^IVS\d+(?:as|ds)?[+-]?\d+(?:[ACGT]>[ACGT]|(?:del|dup|ins)[ACGT0-9]*)$",
    re.IGNORECASE,
)

# A common single cell holds one cDNA identity with its protein consequence.
# Require the complete paired shape so narrative/compound cells cannot be
# truncated into a fabricated single allele.
_PAIRED_HGVS_CELL_RE = re.compile(
    r"^\s*((?:[NX]M_\d+(?:\.\d+)?:)?c\.[^\s()]+)\s+"
    r"\(((?:[NX]P_\d+(?:\.\d+)?:)?p\..+)\)\s*$",
    re.I,
)


# U+204E is a publisher's low asterisk footnote, including on stop-gain rows.
_TABLE_FOOTNOTE_MARKERS = ("*", "⁎", "†", "‡", "§", "¶")


def _normalize_cdna(value: str, gene_symbol: Optional[str] = None) -> Optional[str]:
    # Shared character policy first: publisher cells carry no-break/thin
    # spaces, non-breaking hyphens, zero-width joiners and fullwidth glyphs,
    # and this route used to reject every one of them while other routes
    # accepted them. ``normalize_notation_token`` also refuses to fuse a cell
    # that holds two whitespace-separated alleles.
    pair = _PAIRED_HGVS_CELL_RE.fullmatch(str(value or ""))
    if pair and _normalize_protein(pair.group(2)):
        value = pair.group(1)
    value = re.sub(r"^[NX]M_\d+(?:\.\d+)?:\s*(?=c\.)", "", str(value or ""), flags=re.I)
    s = normalize_notation_token(value, strip_trailing_markers=False)
    if s is None:
        return None
    # Clinical mutation tables commonly suffix novel alleles with a footnote
    # glyph (``c.1149insT*``). Strip only a terminal marker and only when the
    # remaining token validates as a coding-DNA identity.
    for marker in _TABLE_FOOTNOTE_MARKERS:
        if not s.endswith(marker):
            continue
        candidate = s[: -len(marker)]
        prefixed = candidate if candidate.lower().startswith("c.") else "c." + candidate
        if _CDNA_VARIANT_RE.match(prefixed):
            s = candidate
            break
    if not s.lower().startswith("c.") and not s.upper().startswith("IVS"):
        # BIC/source-coordinate indels are not HGVS. They remain useful, but
        # prefixing them with ``c.`` invents a coordinate system the paper did
        # not supply and can merge a different allele downstream.
        if gene_supports_legacy_notation(gene_symbol) and normalize_legacy_notation(s):
            return None
        s = "c." + s
    if not _CDNA_VARIANT_RE.match(s):
        return None
    return s


def _looks_like_cdna_or_legacy(value: str, gene_symbol: Optional[str] = None) -> bool:
    return bool(
        _normalize_cdna(value, gene_symbol)
        or (
            gene_supports_legacy_notation(gene_symbol)
            and normalize_legacy_notation(value)
        )
    )


# ``p.(Glu101Lys)`` / ``p.(Arg943Ter)`` / ``p.(Y1136*)``; never ``p.(?)`` or
# ``p.(=)``, which are HGVS for "unknown" and "no protein change".
_PREDICTED_PROTEIN_PARENS_RE = re.compile(r"^p\.\(((?:[A-Z][a-z]{2}|[A-Z])\d.*)\)$")


def _normalize_protein(value: str) -> Optional[str]:
    pair = _PAIRED_HGVS_CELL_RE.fullmatch(str(value or ""))
    if pair:
        value = pair.group(2)
    value = re.sub(r"^[NX]P_\d+(?:\.\d+)?:\s*(?=p\.)", "", str(value or ""), flags=re.I)
    s = normalize_notation_token(value, strip_trailing_markers=False)
    if s is None:
        return None
    # HGVS writes a protein change predicted from the cDNA as ``p.(Glu101Lys)``.
    # Clinical-panel tables use that form for every row; a column of them must
    # still be recognised as the protein column and each value kept.
    predicted = _PREDICTED_PROTEIN_PARENS_RE.fullmatch(s)
    if predicted:
        s = f"p.{predicted.group(1)}"
    for marker in _TABLE_FOOTNOTE_MARKERS:
        if not s.endswith(marker):
            continue
        without_footnote = s[: -len(marker)]
        if without_footnote and _PROTEIN_VARIANT_RE.match(without_footnote):
            s = without_footnote
            break
    if not _PROTEIN_VARIANT_RE.match(s):
        return None
    # A ref-less protein range must not be a cDNA sequence accidentally routed
    # through the protein column. Long A/C/G/T-only payloads are nucleotides,
    # not duplicated amino-acid runs.
    ref_less_dup = re.fullmatch(r"p\.\d{1,4}_\d{1,4}dup([A-Z]+)", s, re.IGNORECASE)
    if (
        ref_less_dup
        and len(ref_less_dup.group(1)) >= 3
        and set(ref_less_dup.group(1).upper()) <= set("ACGT")
    ):
        return None
    return s


def _split_variant_cell(value: Optional[str]) -> List[str]:
    """Split cells that list parallel cDNA/protein pairs."""
    if not value:
        return []
    return [
        part.strip()
        for part in re.split(r"\s*(?:,|;)\s*", value)
        if part and part.strip()
    ]


_WRITTEN_CDNA_PREFIX_RE = re.compile(r"(?<![A-Za-z])c\.", re.IGNORECASE)
_CDNA_BASE_POSITION_RE = re.compile(r"(?:^c\.|_)(\d+)", re.IGNORECASE)
_CDNA_CODING_SUBSTITUTION_RE = re.compile(r"^c\.(\d+)[ACGT]>[ACGT]$", re.IGNORECASE)
# Real residue codes only: `_normalize_protein` also accepts gene-symbol-shaped
# tokens such as ``SCN5A`` (three letters, digit, letter), and a gene column
# mapped as the protein column must not veto that row's coding change.
_PROTEIN_FIRST_POSITION_RE = re.compile(
    r"^(?:p\.)?(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|"
    r"Ser|Thr|Trp|Tyr|Val|Ter|[ACDEFGHIKLMNPQRSTVWY*])(\d+)",
    re.IGNORECASE,
)


def _normalize_cdna_identities(
    value: Optional[str], gene_symbol: Optional[str] = None
) -> List[Dict[str, Optional[str]]]:
    """Preserve bare BIC labels as legacy identities, never fabricated cDNA."""

    identities: List[Dict[str, Optional[str]]] = []
    for part in _split_variant_cell(value):
        legacy = None
        if gene_supports_legacy_notation(
            gene_symbol
        ) and not part.strip().lower().startswith("c."):
            legacy = normalize_legacy_notation(part)
        if legacy:
            identities.append(
                {
                    "cdna": None,
                    "legacy": legacy,
                    "source_notation": part.strip(),
                }
            )
            continue
        cdna = _normalize_cdna(part, gene_symbol)
        if cdna:
            identities.append(
                {
                    "cdna": cdna,
                    "legacy": None,
                    "source_notation": part if ":" in part else None,
                    # A bare ``1032G>A`` only becomes ``c.1032G>A`` because
                    # this parser assumed coding-DNA coordinates.
                    "coding_prefix_assumed": not _WRITTEN_CDNA_PREFIX_RE.search(part),
                }
            )
    return identities


def _implausible_cdna_reason(
    cdna: str,
    protein: Optional[str],
    *,
    coding_prefix_assumed: bool,
    max_position: Optional[int],
) -> Optional[str]:
    """Say why a parsed ``c.`` identity cannot be the row's coding-DNA change.

    Two independent checks, each catching rows the other cannot:

    * ``beyond_coding_sequence`` -- an exonic position (intronic offsets aside)
      past the gene's coding sequence (`max_cdna_position`). It catches genomic
      coordinates, exon numbers fused onto positions by PDF table extraction
      (KCNQ1 ``7`` + ``1003 T>C`` read as ``71003 T>C``), garbled cells and
      other genes' rows, written with or without ``c.``. Skipped when the
      gene's length is unknown, so a gene without metadata loses nothing.
    * ``codon_disagrees_with_protein`` -- the parser assumed coding coordinates
      for a bare substitution, yet the row's own protein change sits at a
      different codon. That catches what the length bound cannot: BRCA BIC
      nucleotide numbering (``300T>G`` beside ``Cys61Gly``) and fused positions
      that still fall inside the coding sequence (``1328 G>A`` beside
      ``V110I``). A ``c.`` the paper wrote itself is left to the bound: its
      coordinate system is the source's claim, not this parser's guess.

    Pass as ``protein`` the change `_pair_row_alleles` names for the
    comparison; with ``None`` only the bound applies.
    """
    bases = [int(value) for value in _CDNA_BASE_POSITION_RE.findall(cdna)]
    if max_position and bases and max(bases) > max_position:
        return "beyond_coding_sequence"
    if coding_prefix_assumed and protein:
        substitution = _CDNA_CODING_SUBSTITUTION_RE.match(cdna)
        residue = _PROTEIN_FIRST_POSITION_RE.match(protein)
        if (
            substitution
            and residue
            and (int(substitution.group(1)) + 2) // 3 != int(residue.group(1))
        ):
            return "codon_disagrees_with_protein"
    return None


# One comma/semicolon part of a cell read both ways: (coding-DNA identity,
# protein change). "c.5266dupC (p.Gln1756Profs)" reads as both.
CellPart = Tuple[Optional[Dict[str, Any]], Optional[str]]

# The first base of a coding-DNA change places it at a codon. An intronic
# offset ("c.1588+1G>A") or an untranslated position ("c.-5G>A", "c.*5G>A")
# places it at none.
_CDNA_FIRST_EXONIC_BASE_RE = re.compile(r"^c\.(\d+)(?![\d+-])", re.IGNORECASE)


def _cdna_codon(identity: Optional[Dict[str, Any]]) -> Optional[int]:
    match = _CDNA_FIRST_EXONIC_BASE_RE.match((identity or {}).get("cdna") or "")
    return (int(match.group(1)) + 2) // 3 if match else None


def _protein_residue(protein: Optional[str]) -> Optional[int]:
    match = _PROTEIN_FIRST_POSITION_RE.match(protein or "")
    return int(match.group(1)) if match else None


def _changes_of_kind(cell_parts: Sequence[CellPart], kind: int) -> List[Any]:
    """One kind of change in a cell (0 coding DNA, 1 protein), one per part.

    A part written only in the other notation is not an allele of this kind
    and is left out, so "c.569G>A, p.R190Q" lists one allele in each notation.
    A part that reads as neither (a placeholder such as "-") keeps its position
    as ``None``, so parallel cells still line up.
    """
    return [part[kind] for part in cell_parts if part[kind] or not part[1 - kind]]


_SUBSTITUTION_CHANGE_RE = re.compile(r"^(?:c\.)?\d+([ACGT]>[ACGT])$", re.IGNORECASE)
_INDEL_CHANGE_RE = re.compile(
    r"^(?:c\.)?(\d+)(?:_(\d+))?(del|ins|dup)([ACGT]+|\d+)?$", re.IGNORECASE
)
_THREE_LETTER_RESIDUE_RE = re.compile(
    "|".join(sorted(AA_MAP_REVERSE, key=len, reverse=True)), re.IGNORECASE
)


def _identity_text(identity: Dict[str, Any]) -> str:
    text = identity.get("cdna") or identity.get("legacy") or ""
    return re.sub(r"^c\.", "", re.sub(r"\s+", "", text), flags=re.IGNORECASE).lower()


def _writes_coding_prefix(identity: Dict[str, Any]) -> bool:
    return bool(identity.get("cdna")) and not identity.get("coding_prefix_assumed")


def _same_written_change(first: Dict[str, Any], second: Dict[str, Any]) -> bool:
    """Whether two parts of a cell write one change at one position.

    "c.4712del" and "c.4712delT" differ only in spelling out the bases,
    "c.1535_1536insATGA" and "1535_1536insATGA" only in the prefix, and
    "c.66dup", "c.66dupA" and "c.66_67insA" only in how they name one base
    added after position 66.
    """
    short, long = sorted((_identity_text(first), _identity_text(second)), key=len)
    if not short:
        return False
    if long.startswith(short) and re.fullmatch(r"[acgt]*", long[len(short) :]):
        return True
    added = [_INDEL_CHANGE_RE.match(text) for text in (short, long)]
    if not all(match and match.group(3).lower() != "del" for match in added):
        return False
    bases = {match.group(4).upper() for match in added if match.group(4)}
    return added[0].group(1) == added[1].group(1) and len(bases) <= 1


def _change_signature(identity: Dict[str, Any]) -> Optional[Tuple[str, Any]]:
    """What a change does apart from where: the bases substituted, the number
    deleted, the bases inserted. ``None`` when the notation does not say.

    "c.4065_4068del" and "4184delTCAA" both delete four bases; a duplicated
    base is that base inserted ("c.5266dupC", "5382insC").
    """
    text = _identity_text(identity)
    substitution = _SUBSTITUTION_CHANGE_RE.match(text)
    if substitution:
        return ("substitution", substitution.group(1).upper())
    indel = _INDEL_CHANGE_RE.match(text)
    if not indel:
        return None
    start, end, kind, what = indel.groups()
    if kind.lower() != "del":
        return ("insertion", what.upper()) if what and not what.isdigit() else None
    if what:
        return ("deletion", int(what) if what.isdigit() else len(what))
    return ("deletion", int(end) - int(start) + 1 if end else 1)


def _protein_spelling_key(protein: str) -> str:
    """One key for "p.Arg366Trp", "p.(Arg366Trp)" and "R366W"."""
    body = re.sub(r"^p\.", "", protein.strip(), flags=re.IGNORECASE).strip("()")
    body = _THREE_LETTER_RESIDUE_RE.sub(
        lambda match: AA_MAP_REVERSE[match.group(0).title()], body
    )
    return re.sub(r"(?<=\d)X$", "*", body.upper())


def _written_once(cdna_parts: List[Any], protein_parts: List[Any]) -> Tuple[List, List]:
    """Drop a part that repeats a change an earlier part of its cell wrote.

    A cell may write one change twice (with and without its bases, with and
    without ``c.``, as "p.Arg366Trp" and "R366W"); it is still one allele. The
    spelling that writes ``c.`` is the one kept. Placeholders stay.
    """
    cdnas: List[Any] = []
    for cdna in cdna_parts:
        twin = next(
            (
                idx
                for idx, kept in enumerate(cdnas)
                if cdna and kept and _same_written_change(kept, cdna)
            ),
            None,
        )
        if twin is None:
            cdnas.append(cdna)
        elif _writes_coding_prefix(cdna) and not _writes_coding_prefix(cdnas[twin]):
            cdnas[twin] = cdna
    proteins: List[Any] = []
    for protein in protein_parts:
        if protein and any(
            kept and _protein_spelling_key(kept) == _protein_spelling_key(protein)
            for kept in proteins
        ):
            continue
        proteins.append(protein)
    return cdnas, proteins


def _listed_in_another_order(
    cdna_parts: Sequence[Optional[Dict[str, Any]]],
    protein_parts: Sequence[Optional[str]],
) -> bool:
    """Whether a positional pair disagrees on codon and codon agreement pairs
    one of its two changes with another change in the row."""
    codons = [_cdna_codon(cdna) for cdna in cdna_parts]
    residues = [_protein_residue(protein) for protein in protein_parts]
    for idx, (codon, residue) in enumerate(zip(codons, residues)):
        if codon is None or residue is None or codon == residue:
            continue
        if codon in residues[:idx] + residues[idx + 1 :]:
            return True
        if residue in codons[:idx] + codons[idx + 1 :]:
            return True
    return False


def _pair_row_alleles(
    cdna_cell: Sequence[CellPart], protein_cell: Sequence[CellPart]
) -> List[Tuple[Optional[Dict[str, Any]], Optional[str], Optional[str]]]:
    """Pair a row's coding-DNA changes with its protein changes, each once.

    Each cell is given as one `CellPart` per comma/semicolon part; the two may
    be the same cell. Returns ``(cdna_identity, protein, codon_protein)`` per
    allele. ``codon_protein`` is the protein change `_implausible_cdna_reason`
    compares the coding-DNA change with, ``None`` when the row offers none.

    A change a cell writes twice is one change (`_written_once`). Cells then
    listing as many changes as each other pair by position, as parallel cells
    do; a part that reads as neither notation holds its position only while
    that keeps the two cells the same length. Position yields to codon
    agreement when a positional pair disagrees and one of its changes agrees
    with another change in the row (the same alleles in a different order).

    Otherwise the cells do not say which change belongs to which, and nothing
    is copied onto several alleles:

    * a coding-DNA change pairs with the protein change at its codon (an
      insertion or deletion can leave that codon's residue as it was, so its
      protein change may also be named at the next residue);
    * a change not written with ``c.`` that does what a ``c.`` change of the
      cell or a paired change does (the same bases substituted, as many
      deleted, the same inserted) is that allele under another numbering
      ("c.1465G>T, 1584G>T"; "c.3450delT, 3569delT") and is no allele of its
      own; nor is a bare number in a cell that writes ``c.`` on another
      change, since the cell marks its coding positions itself;
    * one remaining change whose codon its notation does not fix (an
      insertion, a deletion, a legacy label) and one remaining protein change
      are the same allele;
    * every other change stands alone, and a coding-DNA change left alone
      while a protein change is left alone too is compared with that protein:
      its number is at the codon of no protein change the row could pair it
      with.
    """
    cdna_parts, protein_parts = _written_once(
        _changes_of_kind(cdna_cell, 0), _changes_of_kind(protein_cell, 1)
    )
    if len(cdna_parts) != len(protein_parts):
        cdna_parts = [cdna for cdna in cdna_parts if cdna]
        protein_parts = [protein for protein in protein_parts if protein]
    if len(cdna_parts) == len(protein_parts) and not _listed_in_another_order(
        cdna_parts, protein_parts
    ):
        return [
            (cdna, protein, protein)
            for cdna, protein in zip(cdna_parts, protein_parts)
            if cdna or protein
        ]
    residues = [_protein_residue(protein) for protein in protein_parts]
    protein_for: Dict[int, int] = {}
    for cdna_idx, cdna in enumerate(cdna_parts):
        codon = _cdna_codon(cdna)
        codons = (
            ()
            if codon is None
            else (codon,)
            if _SUBSTITUTION_CHANGE_RE.match(_identity_text(cdna))
            else (codon, codon + 1)
        )
        protein_idx = next(
            (
                idx
                for idx, residue in enumerate(residues)
                if residue in codons and idx not in protein_for.values()
            ),
            None,
        )
        if protein_idx is not None:
            protein_for[cdna_idx] = protein_idx

    named = [
        _change_signature(cdna)
        for idx, cdna in enumerate(cdna_parts)
        if cdna and (idx in protein_for or _writes_coding_prefix(cdna))
    ]
    cell_writes_prefix = any(
        cdna and _writes_coding_prefix(cdna) for cdna in cdna_parts
    )
    alone = [
        idx
        for idx, cdna in enumerate(cdna_parts)
        if cdna
        and idx not in protein_for
        and (
            _writes_coding_prefix(cdna)
            or not (
                (cell_writes_prefix and cdna.get("cdna"))
                or (
                    _change_signature(cdna) is not None
                    and _change_signature(cdna) in named
                )
            )
        )
    ]
    unpaired_proteins = [
        idx
        for idx, protein in enumerate(protein_parts)
        if protein and idx not in protein_for.values()
    ]
    codon_unfixed = [
        idx
        for idx in alone
        if not _SUBSTITUTION_CHANGE_RE.match(_identity_text(cdna_parts[idx]))
    ]
    if len(alone) == len(codon_unfixed) == len(unpaired_proteins) == 1:
        protein_for[alone.pop()] = unpaired_proteins.pop()

    unpaired_at_a_residue = next(
        (protein_parts[idx] for idx in unpaired_proteins if residues[idx] is not None),
        None,
    )
    alleles: List[Tuple[Optional[Dict[str, Any]], Optional[str], Optional[str]]] = []
    for idx, cdna in enumerate(cdna_parts):
        if idx in protein_for:
            protein = protein_parts[protein_for[idx]]
            alleles.append((cdna, protein, protein))
        elif idx in alone:
            alleles.append((cdna, None, unpaired_at_a_residue))
    alleles.extend((None, protein_parts[idx], None) for idx in unpaired_proteins)
    return alleles


def _routed_cell_parts(
    value: Optional[str], gene_symbol: Optional[str]
) -> List[CellPart]:
    """Read each comma/semicolon part of a routed cell as one `CellPart`.

    A part is read as a protein change beside its coding-DNA change only when
    it holds more than one word ("c.5266dupC (p.Gln1756Profs)"): a lone
    coding-DNA or legacy label is not also a protein change.
    """
    parts: List[CellPart] = []
    for part in _split_variant_cell(value):
        identity = next(iter(_normalize_cdna_identities(part, gene_symbol)), None)
        protein = (
            next(iter(_normalize_protein_values(part)), None)
            if not identity or re.search(r"[\s(]", part)
            else None
        )
        parts.append((identity, protein))
    return parts


def _normalize_protein_values(value: Optional[str]) -> List[str]:
    return [
        normalized
        for part in _split_variant_cell(value)
        if (normalized := _normalize_protein(part))
    ]


_GENE_SYMBOL_CELL_RE = re.compile(r"^[A-Z][A-Z0-9-]{2,11}$")
_GENE_TOKEN_PROTEIN_LIKE_RE = re.compile(
    r"^(?:p\.)?(?:(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|"
    r"Phe|Pro|Ser|Thr|Trp|Tyr|Val)|[ACDEFGHIKLMNPQRSTVWY])\d{1,5}"
    r"(?:[A-Z*?]|[a-z]{2}|fs|del|dup|ins)",
    re.IGNORECASE,
)
_GENE_SYMBOL_IGNORE = {
    "ALL",
    "DNA",
    "RNA",
    "ECG",
    "QT",
    "QTC",
    "LQT",
    "LQTS",
    "CPVT",
    "SCD",
    "WT",
    "NA",
    "PMID",
    "EXON",
    "INTRON",
    "DELETION",
    "DUPLICATION",
    "INSERTION",
    "GRCH37",
    "GRCH38",
    "HG19",
    "HG38",
    # Mutation-type and protein-domain COLUMN VALUES. `_GENE_SYMBOL_CELL_RE`
    # matches any 3-12 character uppercase token, so a `Mutation Type` cell
    # reading "Missense" and a `Location` cell reading "N-Terminal" both
    # registered as "some other gene" — and because
    # `_row_has_off_target_gene_without_target` then saw an off-target token
    # with no target token, it discarded EVERY row of the table. Any variant
    # table carrying a mutation-type or domain column but no mapped Gene column
    # lost all of its rows; PMID 26496715 (99 count-bearing cardiac gold rows)
    # is the type specimen.
    #
    # This stays a denylist rather than a "must look like a gene symbol"
    # allowlist because digit-free real symbols (LMNA, TTN, ENG, MYH7's
    # all-alpha peers) must keep tripping the guard — that is the cross-gene
    # contamination defense pinned by
    # tests/unit/test_extraction_table_parser.py. The vocabulary below is a
    # closed class (the value space of two column kinds), not open English.
    # In a table declared the target's, ordinary words in other columns are
    # kept out by how they are written, not by name: see
    # `_table_names_only_target`.
    "MISSENSE",
    "NONSENSE",
    "FRAMESHIFT",
    "SYNONYMOUS",
    "SILENT",
    "TRUNCATING",
    "SPLICE",
    "SPLICING",
    "INFRAME",
    "INDEL",
    "STOPGAIN",
    "STOPLOSS",
    "REGULATORY",
    "INTRONIC",
    "EXONIC",
    "UTR",
    "PROMOTER",
    "TERMINAL",
    "N-TERMINAL",
    "C-TERMINAL",
    "DOMAIN",
    "LINKER",
    "PORE",
    "HELIX",
    "TRANSMEMBRANE",
    "CYTOPLASMIC",
    "EXTRACELLULAR",
    "TYPE",
    "REGION",
    "LOCATION",
}


def _target_gene_tokens(gene_symbol: str) -> set[str]:
    gene = (gene_symbol or "").strip().upper()
    aliases = get_gene_aliases(gene, include_query_aliases=True)
    return {alias.upper() for alias in aliases if alias} | {gene}


# Query aliases that also read as ordinary clinical prose. "FH" is "family
# history" far more often than it is familial hypercholesterolaemia, and this
# scope drives a whole-table reject, so an ambiguous alias alone must not scope
# a caption.
_CAPTION_AMBIGUOUS_ALIASES = {"FH", "IRIS"}


def _query_only_aliases(gene: str) -> tuple:
    """Aliases a gene has ONLY as discovery/query terms, not as core synonyms."""
    from utils.gene_metadata import BUILTIN_GENE_METADATA

    meta = BUILTIN_GENE_METADATA.get(str(gene).strip().upper())
    if not meta:
        return ()
    core = {a.upper() for a in (meta.aliases or ())}
    return tuple(a for a in (meta.query_aliases or ()) if a.upper() not in core)


def _caption_gene_scope(caption: Optional[str]) -> set[str]:
    """Return target genes explicitly implied by a table caption."""
    if not caption:
        return set()
    # Query aliases mostly EARN their place in a caption: "LQT1" reliably means
    # KCNQ1, "CPVT1" means RYR2, and those captions are the only gene signal a
    # table without a gene column has.
    #
    # A few are ordinary prose, though, and this scope drives a whole-table
    # reject. LDLR's query alias "FH" matches "probands with FH of sudden
    # cardiac death" (family history), which scoped a cardiac mutation table to
    # {LDLR} and discarded all of it. BRCA1's "IRIS" is the same shape. So a
    # gene is admitted on a query alias only when at least one NON-ambiguous
    # alias matched.
    scope: set[str] = set()
    for gene in known_gene_aliases(include_query_aliases=True):
        if gene_alias_regex(gene, include_query_aliases=False).search(caption):
            scope.add(gene)
            continue
        if not gene_alias_regex(gene, include_query_aliases=True).search(caption):
            continue
        informative = [
            alias
            for alias in _query_only_aliases(gene)
            if alias.upper() not in _CAPTION_AMBIGUOUS_ALIASES
            and re.search(
                rf"(?<![A-Za-z0-9]){re.escape(alias)}(?![A-Za-z0-9])",
                caption,
                re.IGNORECASE,
            )
        ]
        if informative:
            scope.add(gene)
    return scope


# A divider cell may carry benign qualifiers around the gene symbol; real
# corpus dividers include "BRCA1 Gene" and "BRCA1 gene mutations", so exact
# match is too strict and reopens the cross-gene leak.
_DIVIDER_BENIGN_WORDS = {
    "gene",
    "genes",
    "mutation",
    "mutations",
    "variant",
    "variants",
    "alteration",
    "alterations",
    "sequence",
    "carriers",
}

# ...but a cell that NEGATES or subsets the gene is not a divider at all.
# "BRCA1 negative subgroup" describes patients WITHOUT the gene's mutations;
# reading it as a divider flips the section gene for the rest of the table and
# silently deletes the target gene's remaining rows.
_DIVIDER_NEGATION_WORDS = {
    "negative",
    "without",
    "non",
    "excluding",
    "excluded",
    "wild",
    "wt",
    "vs",
    "versus",
    "free",
    "absent",
    "no",
    "not",
    "control",
    "controls",
    "unrelated",
}


def _looks_like_gene_symbol(token: str) -> bool:
    """Open-vocabulary gene-symbol shape test for a single token."""
    token = token.strip().strip("*: ").upper()
    if not (2 < len(token) <= 15):
        return False
    if not token[0].isalpha() or not token.replace("-", "").isalnum():
        return False
    if re.fullmatch(r"[A-Z]{1,2}\d{1,3}", token):  # F1, P040 — sample IDs
        return False
    return sum(c.isalpha() for c in token) >= 3


def _gene_section_divider(
    cells: List[str],
    *,
    target_gene: Optional[str] = None,
    allow_unknown: bool = False,
) -> Optional[str]:
    """Return the gene named by an in-band section-divider row, else None.

    Papers that report two genes in one table partition it with a row whose only
    populated cell is a bare gene symbol::

        | BRCA1 |  |  |  |
        | 710 C > T | c.591C > T | C197C | ... |
        | BRCA2 |  |  |  |
        | 1093A > C | c.865A > C | N289H | ... |

    Such a table has no gene *column*, so without recognising the divider every
    row inherits the run's target gene and half the table is attributed to the
    wrong one. PMID 21232165 Table 3 is the reference case.
    """
    populated = [c.strip() for c in cells if c.strip()]
    if len(populated) != 1:
        return None
    token = populated[0].strip().strip("*: ")
    if not token or len(token) > 40:
        return None

    words = [w for w in re.split(r"[\s,;/()\-]+", token.lower()) if w]
    if any(word in _DIVIDER_NEGATION_WORDS for word in words):
        return None

    genes = {
        gene
        for gene in known_gene_aliases(include_query_aliases=False)
        if gene_alias_regex(gene, include_query_aliases=False).search(token)
    }
    if len(genes) > 1:
        return None
    if not genes:
        # Off-roster genes must be able to partition a table too. Only 14 genes
        # are registered, so without this a `| TTN |` or `| LMNA |` row after a
        # `| BRCA1 |` row is not a divider, `section_gene` stays BRCA1, and the
        # TTN run loses every one of its rows while BRCA1 absorbs them.
        #
        # Two anchors keep this from becoming an open-vocabulary guess: the
        # token is the gene we are extracting for, or this table has ALREADY
        # demonstrated the bare-gene-cell partition idiom with a known gene.
        # A gene-shaped token with neither anchor is left alone.
        candidate = token.strip().strip("*: ")
        if not _looks_like_gene_symbol(candidate):
            return None
        if target_gene and candidate.upper() == target_gene.strip().upper():
            return candidate.upper()
        if allow_unknown and len(words) == 1:
            return candidate.upper()
        return None
    gene = next(iter(genes))

    gene_lower = gene.lower()
    leftover = [
        word
        for word in words
        if word not in _DIVIDER_BENIGN_WORDS
        and word not in gene_lower
        and gene_lower not in word
    ]
    if leftover:
        return None
    return gene


def _cell_mentions_target_gene(value: Optional[str], gene_symbol: str) -> bool:
    if not value or not gene_symbol:
        return False
    return bool(gene_alias_regex(gene_symbol, include_query_aliases=True).search(value))


def _gene_symbol_candidates(
    value: Optional[str], *, strip_marks: bool = False
) -> List[Tuple[str, str]]:
    """Return each gene-looking token of a cell as written and upper-cased.

    ``strip_marks`` also removes Markdown emphasis, footnote marks and status
    signs around a token, so an italic "*TTN*", a flagged "†MYPN" or a
    "CASQ2-" result reads as its symbol.
    """
    if not value:
        return []
    out: List[Tuple[str, str]] = []
    edge_marks = "[]{}:.'\"" + ("*_`†‡§¶⁎#+-" if strip_marks else "")
    for part in re.split(r"[\s,;/()]+", str(value)):
        written = part.strip().strip(edge_marks)
        token = written.upper()
        if not token or token in _GENE_SYMBOL_IGNORE:
            continue
        if (
            re.match(r"^[A-Z]\d", token)
            or _GENE_TOKEN_PROTEIN_LIKE_RE.match(token)
            or _looks_like_cdna_or_legacy(token)
        ):
            continue
        if _GENE_SYMBOL_CELL_RE.match(token) and sum(ch.isalpha() for ch in token) >= 2:
            out.append((written, token))
    return out


def _gene_symbol_tokens(value: Optional[str]) -> set[str]:
    """Return gene-looking tokens from a cell, excluding variant notation."""
    return {token for _written, token in _gene_symbol_candidates(value)}


# Clinical and data abbreviations that variant tables print in capitals beside
# the variant: diagnoses, devices and findings (CPA, ICD, HCM, LVH, IDC),
# classifications and data sources (VUS, SNV, OMIM, CLINVAR), and amino-acid
# codes. None is a gene symbol; MET and TYR are, so they are not listed.
_CLINICAL_DATA_ABBREVIATIONS = frozenset(
    {
        # Cardiac diagnoses, events, findings and devices.
        "ACA",
        "ARVC",
        "ARVD",
        "AVB",
        "CPA",
        "DCM",
        "HCM",
        "ICD",
        "LBBB",
        "LGE",
        "LVH",
        "LVNC",
        "MRI",
        "NSVT",
        "RBBB",
        "SIDS",
        "SUD",
        "VSD",
        # Other diagnoses printed beside germline variants.
        "ADHD",
        "BPH",
        "DCIS",
        "HBP",
        "IDC",
        "LCIS",
        "MBC",
        "TNBC",
        # Classification, assay and data-source labels.
        "CLINVAR",
        "CHEBI",
        "CSGE",
        "IVS",
        "NONE",
        "OMIM",
        "PCR",
        "SNP",
        "SNV",
        "SSCP",
        "STOP",
        "VUS",
        "YES",
        # Amino-acid codes.
        "ALA",
        "ARG",
        "ASN",
        "ASP",
        "CYS",
        "GLN",
        "GLU",
        "GLY",
        "HIS",
        "ILE",
        "LEU",
        "LYS",
        "PHE",
        "PRO",
        "SER",
        "THR",
        "TRP",
        "VAL",
    }
)
# Capitalised shapes that are never gene symbols: intron numbers ("IVS6"),
# ACMG/AMP evidence codes ("PM2", "PVS1") and stage or class numerals ("III",
# "IIIC").
_NON_GENE_CAPITALS_RE = re.compile(
    r"^(?:IVS\d+|(?:PVS|PS|PM|PP|BA|BS|BP)\d|(?:I{1,3}|IV|VI{0,3}|IX|XI{0,3})[A-C]?)$"
)


# Open reading frame symbols ("C12orf57", "CXorf56") start like a protein change
# ("C1..."), so `_gene_symbol_candidates` never yields them.
_OPEN_READING_FRAME_NAME_RE = re.compile(
    r"(?<![A-Za-z0-9])C(?:\d{1,2}|X|Y)orf\d{1,3}[A-Z]?(?![A-Za-z0-9])"
)
# "BRCA1/2" names BRCA1 and BRCA2; split on the slash it reads as BRCA1 only.
_PAIRED_SYMBOL_SHORTHAND_RE = re.compile(
    r"(?<![A-Za-z0-9])([A-Z][A-Z0-9-]*[A-Z])(\d{1,2})/(\d{1,2})(?![A-Za-z0-9])"
)


def _written_like_gene_symbol(written: str) -> bool:
    """Whether a token is printed the way gene symbols are printed.

    Symbols are written in capitals ("KCNQ1", "LMNA", "CACNA1C"); open reading
    frame names keep a lowercase "orf" ("CXorf22"). Every symbol has two
    letters side by side, which a family-design label such as "P-M" has not.
    """
    letters = re.sub(r"(?<=[A-Z0-9])orf(?=\d)", "", written)
    return letters == letters.upper() and bool(re.search(r"[A-Z]{2}", letters))


@dataclass(frozen=True)
class _RosterNames:
    """The rostered genes' aliases, indexed for reading table cells.

    ``label_genes`` maps each one-word alias written as a symbol or a locus
    label, upper-cased, to the genes it names ("LQT1" to KCNQ1, "NAV1.5" to
    SCN5A); a syndrome's name ("Andersen-Tawil") is not one. ``alias_tokens``
    are the ones a gene-shaped cell token can spell ("HERG", "MINK", "LQT1").
    ``core_pattern`` finds any core alias in any case, names in words included
    ("ryanodine receptor 2"), and ``core_genes`` maps what it matched to the
    genes.
    """

    label_genes: Dict[str, frozenset]
    alias_tokens: frozenset
    core_pattern: "re.Pattern[str]"
    core_genes: Dict[str, frozenset]


def _alias_key(text: str) -> str:
    return " ".join(text.split()).casefold()


@lru_cache(maxsize=1)
def _roster_names() -> _RosterNames:
    """Index the built-in roster, which is fixed for the life of the process."""
    label_genes: Dict[str, set] = {}
    for gene, aliases in known_gene_aliases(include_query_aliases=True).items():
        for alias in aliases:
            upper = alias.strip().upper()
            if (
                upper
                and not re.search(r"\s", upper)
                and upper not in _CAPTION_AMBIGUOUS_ALIASES
                and (upper in _gene_symbol_tokens(upper) or re.search(r"\d", upper))
            ):
                label_genes.setdefault(upper, set()).add(gene)
    core_genes: Dict[str, set] = {}
    for gene, aliases in known_gene_aliases(include_query_aliases=False).items():
        for alias in aliases:
            if alias.strip():
                core_genes.setdefault(_alias_key(alias), set()).add(gene)
    alternatives = sorted(core_genes, key=len, reverse=True)
    core_pattern = re.compile(
        r"(?<![A-Za-z0-9])(?:"
        + "|".join(re.escape(alias).replace(r"\ ", r"\s+") for alias in alternatives)
        + r")(?![A-Za-z0-9])",
        re.IGNORECASE,
    )
    return _RosterNames(
        label_genes={alias: frozenset(genes) for alias, genes in label_genes.items()},
        alias_tokens=frozenset(
            alias for alias in label_genes if alias in _gene_symbol_tokens(alias)
        ),
        core_pattern=core_pattern,
        core_genes={alias: frozenset(genes) for alias, genes in core_genes.items()},
    )


def _written_gene_symbol_tokens(value: Optional[str]) -> set[str]:
    """Return the gene-looking tokens of a cell that are written as symbols.

    `_gene_symbol_tokens` upper-cases every word before matching, so ordinary
    words ("Syncope", "Trio", "Maternal", "nan") read as other genes' symbols.
    Here a token counts only when the cell prints it in capitals, or when it is
    a rostered gene's alias in any case ("hERG", "RyR2"). Capitalised clinical
    and data abbreviations (CPA, ICD, VUS, "PM2", "IIIC") never count. A paired
    shorthand ("BRCA1/2") names both genes.
    """
    aliases = _roster_names().alias_tokens
    text = str(value or "")
    out: set[str] = {name.upper() for name in _OPEN_READING_FRAME_NAME_RE.findall(text)}
    for stem, first, second in _PAIRED_SYMBOL_SHORTHAND_RE.findall(text):
        out.update({f"{stem}{first}", f"{stem}{second}"})
    for written, token in _gene_symbol_candidates(value, strip_marks=True):
        if token in aliases:
            out.add(token)
        elif (
            token not in _CLINICAL_DATA_ABBREVIATIONS
            and not _NON_GENE_CAPITALS_RE.match(token)
            and _written_like_gene_symbol(written)
        ):
            out.add(token)
    return out


def _other_genes_named(text: str, gene_symbol: str) -> set[str]:
    """Genes other than the target that a table's text names.

    Each cell is read on its own: a symbol printed against a cell border
    ("|MYH7       |") still names its gene, and a name in words never runs from
    one cell or line into the next ("| Breast cancer | 1 |" names no BRCA1).
    """
    cells = str(text or "").replace("\n", "|")
    named = _written_gene_symbol_tokens(cells.replace("|", " "))
    named |= _rostered_genes_named(cells)
    return named - _target_gene_tokens(gene_symbol)


def _rostered_genes_named(text: str) -> set[str]:
    """Rostered genes any of whose core aliases the text names, in any case.

    A name in words matches within a cell or line only: it never runs across a
    "|" cell border or a line break.
    """
    names = _roster_names()
    out: set[str] = set()
    for match in names.core_pattern.finditer(str(text or "").replace("\n", "|")):
        out |= names.core_genes.get(_alias_key(match.group(0)), frozenset())
    return out


def _table_names_only_target(table: "MarkdownTable", gene_symbol: str) -> bool:
    """Whether a table is declared the target's and names no other gene.

    The target must be named where a table states its subject: the caption,
    the sheet title or the header ("RYR2 mutation", "VUS (BRCA1)"), by an
    alias other than one that also reads as clinical prose ("FH", see
    `_CAPTION_AMBIGUOUS_ALIASES`). A data cell naming it is not enough: the
    comments of an MYH7 table ("Associated with S928L ( MYBPC3 )") name the
    MYBPC3 variant some of its probands also carry (PMID 22857948 Table 5,
    whose caption did not reach the parser). No other gene may be named
    anywhere, rows included, read cell by cell (`_other_genes_named`).
    """
    declared = "|".join(
        [table.caption or "", table.sheet_title or "", table.header_line]
    )
    target_names = gene_alias_regex(gene_symbol, include_query_aliases=True)
    if not any(
        match.group(0).upper() not in _CAPTION_AMBIGUOUS_ALIASES
        for match in target_names.finditer(declared)
    ):
        return False
    text = "|".join([declared, *table.data_lines])
    return not _other_genes_named(text, gene_symbol)


# A genotype label may carry emphasis or a footnote mark ("LQT1‡", "*KCNQ1*")
# and qualifying words ("KCNQ1 mutation carrier", "LQT1 + LQT2"). A status sign
# ("KCNQ1-") makes it a test result, so signs are not stripped.
_LABEL_EDGE_MARKS = "[]{}:.'\"*_`†‡§¶⁎#"
_LABEL_QUALIFIER_WORDS = frozenset(
    _DIVIDER_BENIGN_WORDS | {"carrier", "and", "or", "+", "&"}
)


def _genes_labelled_by(
    value: Optional[str],
    gene_symbol: str,
    target_tokens: Optional[set] = None,
) -> set[str]:
    """Genes that a count, phenotype or classification cell labels its row with.

    A genotype column can be mapped as one of those columns: "LQT1", "CPVT1" or
    "KCNQ1" there says whose variant the row is. A cell counts only when it is
    such a label and nothing else: rostered symbols, protein names and locus
    labels written in capitals or with a digit ("LQT2", "HERG", "Nav1.5"), or
    the target's own symbol, beside "gene", "mutation" or "carrier". A cell that
    mentions a gene among other words ("APOE e3/e4", "BRCA2 negative", a cited
    title), a syndrome ("Timothy syndrome", "Andersen-Tawil"), a name in words
    ("breast cancer 1") or a count labels nothing, and cells are never read
    together.
    """
    target = (gene_symbol or "").strip().upper()
    if target_tokens is None:
        target_tokens = _target_gene_tokens(gene_symbol)
    label_genes = _roster_names().label_genes
    genes: set[str] = set()
    for part in re.split(r"[\s,;/()]+", str(value or "")):
        token = part.strip(_LABEL_EDGE_MARKS)
        if not token or token.lower() in _LABEL_QUALIFIER_WORDS:
            continue
        upper = token.upper()
        if token != upper and not any(ch.isdigit() for ch in token):
            return set()
        if upper in label_genes:
            genes |= label_genes[upper]
        elif upper in target_tokens and upper not in _CAPTION_AMBIGUOUS_ALIASES:
            genes.add(target)
        else:
            return set()
    return genes


def _genotype_label_columns(
    table: "MarkdownTable", columns: Sequence[int], gene_symbol: str
) -> set[int]:
    """The columns among ``columns`` that hold genotype labels in two rows.

    Such a column says whose each row is (`_genes_labelled_by`). One label
    among prose split into cells is a word of a sentence: PMID 28720088 prints
    "carriers of the KCNQ1 A341V pathogenic variant (n = 205) from a South
    African founder population" across a two-column page, and the cell holding
    "KCNQ1" cites another study's carriers.
    """
    target_tokens = _target_gene_tokens(gene_symbol)
    labelled: Dict[int, int] = {}
    for line in table.data_lines:
        cells = _split_pipe_row(line)
        for idx in columns:
            if idx < len(cells) and _genes_labelled_by(
                cells[idx], gene_symbol, target_tokens
            ):
                labelled[idx] = labelled.get(idx, 0) + 1
    return {idx for idx, count in labelled.items() if count >= 2}


def _column_values_look_like_genes(values: List[str]) -> bool:
    """True when a column's cells read as gene symbols rather than IDs/prose.

    Deliberately open-vocabulary: a rostered symbol is strong evidence, but a
    panel column naming genes GVF has never seen must still qualify, so an
    all-caps alphanumeric token carrying a letter and not looking like a short
    family/sample ID also counts.
    """
    seen = [v.strip() for v in values if v and v.strip()]
    if not seen:
        return False
    recognized = {
        str(gene).strip().upper()
        for gene in known_gene_aliases(include_query_aliases=False)
    }
    for value in seen:
        token = value.strip().strip("*: ").upper()
        if not token or len(token) > 15:
            continue
        if token in recognized:
            return True
        # Gene-shaped: >=3 chars, starts with a letter, alphanumeric, and not a
        # bare enumeration like F1/P040/S3.
        if (
            len(token) >= 3
            and token[0].isalpha()
            and token.replace("-", "").isalnum()
            and not re.fullmatch(r"[A-Z]{1,2}\d{1,3}", token)
            and any(c.isalpha() for c in token)
            and sum(c.isalpha() for c in token) >= 3
        ):
            return True
    return False


def _infer_unnamed_gene_column(
    header_cells: List[str],
    data_lines: List[str],
    *,
    target_gene: Optional[str] = None,
) -> Optional[int]:
    """Infer a blank-header gene column from table structure.

    Known symbols and aliases remain strong evidence, but are not required.
    Two distinct cells that consist solely of gene-looking tokens are enough to
    identify an open-vocabulary multi-gene grouping column.  Requiring a blank
    header plus repeated token-only cells avoids treating prose, phenotype, or
    family-ID columns as genes while allowing previously unseen panel genes.
    """
    recognized_genes = {
        str(gene).strip().upper()
        for gene in known_gene_aliases(include_query_aliases=True)
        if str(gene).strip()
    }
    if target_gene:
        recognized_genes.update(_target_gene_tokens(target_gene))

    for idx, header in enumerate(header_cells):
        if _normalize_header(header):
            continue

        observed_tokens: set[str] = set()
        token_only_values: set[str] = set()
        saw_blank_continuation = False
        for row in data_lines:
            cells = _split_pipe_row(row)
            if idx >= len(cells):
                continue
            value = cells[idx].strip()
            if not value:
                saw_blank_continuation = True
                continue
            tokens = _gene_symbol_tokens(value)
            observed_tokens.update(tokens)
            cleaned = re.sub(r"[*_`\\]", "", value).strip().upper()
            if len(tokens) == 1 and cleaned in tokens:
                token_only_values.update(tokens)

        if observed_tokens & recognized_genes or (
            saw_blank_continuation and len(token_only_values) >= 2
        ):
            return idx
    return None


def _row_has_off_target_gene_without_target(
    cells: List[str],
    gene_symbol: str,
    *,
    context_cells: Sequence[str] = (),
) -> bool:
    """Detect rows with an explicit non-target gene token but no target token.

    This is deliberately narrower than "row must mention the target gene".
    Single-gene clinical tables often list only variant notations per row, so a
    hard positive target mention would destroy true positives. The guard only
    drops rows that visibly name another gene, covering misrouted panel tables
    whose gene column was not mapped by the router. A table declared the
    target's that names no other gene never reaches it
    (`_table_names_only_target`).

    Every gene-shaped token counts here, ordinary words included: a table that
    is not declared the target's alone gives no evidence that its unnamed rows
    are the target's. A BRCA2 supplement whose rows name no gene must not pass
    into a BRCA1 run because its "Novel" and "Class 5" cells are words, nor the
    MYH7 rows of an HCM table above its first recognised gene divider into an
    MYBPC3 run. Any rostered gene's alias names that gene in any case, names in
    words included ("hERG", "ryanodine receptor 2"), and a symbol keeps naming
    its gene in italics or behind a footnote mark ("*TTN*", "†MYPN"). Every
    cell is read on its own, so a name in words never runs from one cell into
    the next: a phenotype "Breast cancer" beside a count "1" names no BRCA1.

    ``cells`` leave out the row's count, phenotype and classification cells;
    ``context_cells`` are those of them that stand in a column holding
    genotype labels (`_genotype_label_columns`). Their words are not read for
    genes; only a cell that is a genotype label and nothing else
    (`_genes_labelled_by`: "LQT1" in a genotype column mapped as phenotype)
    decides the row. Another gene's label drops it. Labels that name the target
    alone keep it unless the other cells print another gene's symbol, as a
    transposed gene list does; labels naming the target beside another gene
    ("LQT1 + LQT2") do not say which variant is whose.
    """
    target = (gene_symbol or "").strip().upper()
    target_tokens = _target_gene_tokens(gene_symbol)
    # "|" keeps the cells apart for the alias patterns, which allow whitespace
    # inside a name; a space is enough for the one-token readers.
    row_cells = "|".join(cells)
    if _cell_mentions_target_gene(row_cells, gene_symbol):
        return False
    row_words = " ".join(cells)
    written_tokens = _rostered_genes_named(row_cells) | _written_gene_symbol_tokens(
        row_words
    )
    context_genes: set[str] = set()
    for cell in context_cells:
        context_genes |= _genes_labelled_by(cell, gene_symbol, target_tokens)
    if context_genes == {target} and not written_tokens - target_tokens:
        return False
    row_tokens = (
        (context_genes - {target}) | written_tokens | _gene_symbol_tokens(row_words)
    )
    if not row_tokens:
        return False
    if row_tokens & target_tokens:
        return False
    return bool(row_tokens - target_tokens)


def _sum_optional_int(a: Optional[int], b: Optional[int]) -> Optional[int]:
    if a is None and b is None:
        return None
    return (a or 0) + (b or 0)


def route_tables(
    text: str,
    gene_symbol: str,
    *,
    model: str,
    llm_caller: Optional[Any] = None,
    max_tokens: int = 8192,
    temperature: float = 0.0,
    reasoning_effort: Optional[str] = None,
    pmid: Optional[str] = None,
) -> RouterResult:
    """Run the full enumerate → LLM-route flow and return parsed routes.

    `llm_caller` is any callable matching the `litellm.completion` shape — it
    receives `model`, `messages`, `temperature`, and `max_tokens` kwargs and
    returns an object whose `.choices[0].message.content` is the model
    response. Plumbed as a parameter so tests can stub it out.

    Routing runs under its own trace stage and emits a
    ``table_routing_decision`` event. Previously the router's prompt/response
    record carried no stage or component at all, so it was indistinguishable
    from primary extraction, and the routing outcome existed only inside
    ``extraction_metadata`` — not as a normalized decision a curator could
    follow. ``pmid`` is accepted for standalone callers; inside extraction the
    enclosing paper scope already supplies gene and PMID.
    """
    from utils.llm_trace import (
        attempt_link_summary,
        llm_attempt_ledger,
        llm_trace_scope,
        record_trace_event,
    )

    with (
        llm_trace_scope(
            gene=gene_symbol,
            pmid=pmid,
            stage="clinical_table_routing",
            component="table_router",
        ),
        llm_attempt_ledger(),
    ):
        result = _route_tables_impl(
            text,
            gene_symbol,
            model=model,
            llm_caller=llm_caller,
            max_tokens=max_tokens,
            temperature=temperature,
            reasoning_effort=reasoning_effort,
        )
        routed_ids = [r.table_id for r in result.routed_tables]
        links = attempt_link_summary()
        if links["provider_attempts"] == 0:
            # Every table mapped deterministically (or there were none), so no
            # model was consulted. Say so instead of implying a model call.
            decision_source = "deterministic"
        elif result.error:
            decision_source = "router_call_failed"
        elif links["accepted_response_trace_id"] is None:
            decision_source = "router_response_unusable"
        else:
            decision_source = "model_routed"
        record_trace_event(
            "table_routing_decision",
            {
                "model": model if links["provider_attempts"] else None,
                "enumerated_table_ids": list(result.enumerated_table_ids or []),
                "routed_table_ids": routed_ids,
                "declined_table_ids": [
                    table_id
                    for table_id in (result.enumerated_table_ids or [])
                    if table_id not in set(routed_ids)
                ],
                "routed_table_count": len(routed_ids),
                "deterministic_route_count": len(routed_ids)
                - len(
                    [
                        r
                        for r in result.routed_tables
                        if r.notes != "deterministic header/data mapping"
                    ]
                ),
                "used_fallback": result.used_fallback,
                "error": result.error,
                "decision_source": decision_source,
                "selection_policy": (
                    "Deterministic header/data mapping first; only unmapped "
                    "tables are offered to the router model. A router failure "
                    "or unusable response falls back to the deterministic routes."
                ),
                **links,
            },
        )
        return result


def _route_tables_impl(
    text: str,
    gene_symbol: str,
    *,
    model: str,
    llm_caller: Optional[Any] = None,
    max_tokens: int = 8192,
    temperature: float = 0.0,
    reasoning_effort: Optional[str] = None,
) -> RouterResult:
    tables = enumerate_markdown_tables(text)
    if not tables:
        return RouterResult(routed_tables=[], used_fallback=True)

    enumerated_ids = [t.table_id for t in tables]
    deterministic: List[RoutedTable] = []
    llm_candidates: List[MarkdownTable] = []
    strict_cohort_labels = _strict_cohort_labels_enabled()
    for table in tables:
        mapping = _infer_column_mapping_from_headers(
            table,
            strict_cohort_labels=strict_cohort_labels,
            target_gene=gene_symbol,
        )
        if mapping:
            deterministic.append(
                RoutedTable(
                    table_id=table.table_id,
                    column_mapping=mapping,
                    confidence=1.0,
                    notes="deterministic header/data mapping",
                    table=table,
                )
            )
        else:
            llm_candidates.append(table)

    if not llm_candidates:
        # Every table mapped from its own headers; no model call is needed.
        return RouterResult(
            routed_tables=deterministic,
            used_fallback=False,
            enumerated_table_ids=enumerated_ids,
        )

    if llm_caller is None:
        from utils.llm_utils import litellm_completion as llm_caller  # type: ignore

    prompt = build_router_prompt(llm_candidates, gene_symbol)

    try:
        from utils.llm_utils import (
            build_reasoning_effort_kwargs,
            wait_for_llm_rate_limit,
        )
        from utils.llm_trace import (
            OUTCOME_DISCARDED,
            OUTCOME_ERROR,
            OUTCOME_PARSE_FAILED,
            OUTCOME_PARSED,
            last_llm_trace,
            note_llm_attempt,
            note_llm_outcome,
        )
        from utils.retry_utils import llm_retry

        # The router calls litellm_completion DIRECTLY (it is not a
        # BaseLLMCaller), so nothing registered its calls in the ledger: its
        # decision event carried no accepted link and its empty-response retry
        # and parse failures were invisible. Register each call here.
        @llm_retry
        def _call(role: str) -> tuple[Any, Optional[str]]:
            wait_for_llm_rate_limit(model)
            try:
                response = llm_caller(
                    model=model,
                    messages=[
                        {
                            "role": "system",
                            "content": (
                                "You are a careful router for biomedical table "
                                "extraction. Output strict JSON. No prose."
                            ),
                        },
                        {"role": "user", "content": prompt},
                    ],
                    temperature=temperature,
                    max_tokens=max_tokens,
                    **build_reasoning_effort_kwargs(model, reasoning_effort),
                )
            except BaseException:
                note_llm_outcome(
                    note_llm_attempt(last_llm_trace(), role=role), OUTCOME_ERROR
                )
                raise
            return response, note_llm_attempt(last_llm_trace(), role=role)

        response, router_trace_id = _call("table_router")
        raw = response.choices[0].message.content or ""
        if not raw.strip():
            logger.warning(
                "table_router: empty LLM response from %s; retrying once", model
            )
            note_llm_outcome(router_trace_id, OUTCOME_DISCARDED)
            response, router_trace_id = _call("empty_content_retry")
            raw = response.choices[0].message.content or ""
    except Exception as e:  # noqa: BLE001
        logger.warning("table_router: LLM call failed: %s", e)
        return RouterResult(
            routed_tables=deterministic,
            error=str(e),
            used_fallback=not deterministic,
            enumerated_table_ids=enumerated_ids,
        )

    if not raw.strip():
        error = f"empty LLM response from table router model {model}"
        logger.warning("table_router: %s", error)
        note_llm_outcome(router_trace_id, OUTCOME_DISCARDED)
        return RouterResult(
            routed_tables=deterministic,
            error=error,
            used_fallback=not deterministic,
            enumerated_table_ids=enumerated_ids,
        )

    routed = parse_router_response(raw)
    if not routed:
        # Non-empty content that yielded no usable route is a parse failure, not
        # an accepted response — the deterministic routes are what get used.
        note_llm_outcome(router_trace_id, OUTCOME_PARSE_FAILED)
    else:
        note_llm_outcome(router_trace_id, OUTCOME_PARSED)
    # Attach the corresponding MarkdownTable for downstream parsing
    by_id = {t.table_id: t for t in llm_candidates}
    for r in routed:
        r.table = by_id.get(r.table_id)
    routed = [r for r in routed if r.table is not None]
    return RouterResult(
        routed_tables=deterministic + routed,
        enumerated_table_ids=enumerated_ids,
    )


def extract_via_router(
    text: str,
    gene_symbol: str,
    *,
    model: str,
    llm_caller: Optional[Any] = None,
    max_tokens: int = 8192,
    reasoning_effort: Optional[str] = None,
    pmid: Optional[str] = None,
) -> Dict[str, Any]:
    """End-to-end: route, then deterministically parse, returning a variant list.

    Returns a dict with keys:
      - ``routed`` (list[RoutedTable]): tables the router selected
      - ``variants`` (list[dict]): variant records produced by the parser
      - ``used_fallback`` (bool): True if no usable tables were found
      - ``error`` (str|None): set when the router LLM call failed
      - ``enumerated_table_ids`` (list[str]): every table id offered to the
        router, so callers can record what was declined, not just what was kept
    """
    result = route_tables(
        text,
        gene_symbol,
        model=model,
        llm_caller=llm_caller,
        max_tokens=max_tokens,
        reasoning_effort=reasoning_effort,
        pmid=pmid,
    )
    variants: List[Dict[str, Any]] = []
    seen_table_content: set[tuple[tuple[str, ...], tuple[str, ...]]] = set()
    duplicate_routed_table_ids: list[str] = []
    for routed in result.routed_tables:
        if routed.table is None:
            continue
        # A converted supplement/archive can expose the same table twice under
        # different enumerated IDs. Parsing both doubles every variant and count
        # while looking like two independent evidence sources. Deduplicate the
        # complete normalized cell matrix here, before any count aggregation;
        # genuinely different tables that happen to mention the same variant
        # remain separate observations.
        content_key = (
            tuple(_normalize_header(cell) for cell in routed.table.header_cells),
            tuple(
                "|".join(
                    " ".join(cell.split()).casefold() for cell in _split_pipe_row(line)
                )
                for line in routed.table.data_lines
            ),
        )
        parsed_variants = parse_routed_table(
            routed.table, routed.column_mapping, gene_symbol
        )
        # An off-target caption or unusable mapping can make one archive alias
        # unparseable while a later alias with the same matrix is correctly
        # target-scoped. Only a copy that actually yielded target-gene evidence
        # may claim the content key.
        if not parsed_variants:
            continue
        if content_key in seen_table_content:
            duplicate_routed_table_ids.append(routed.table.table_id)
            continue
        seen_table_content.add(content_key)
        variants.extend(parsed_variants)
    return {
        "routed": result.routed_tables,
        "variants": variants,
        "used_fallback": result.used_fallback or not result.routed_tables,
        "error": result.error,
        "enumerated_table_ids": result.enumerated_table_ids,
        "duplicate_routed_table_ids": duplicate_routed_table_ids,
    }


def _header_label(table: MarkdownTable, idx: Optional[int]) -> Optional[str]:
    if idx is None or idx < 0 or idx >= len(table.header_cells):
        return None
    label = table.header_cells[idx].strip()
    return label or None


def _usable_count_index(
    table: MarkdownTable,
    idx: Optional[int],
    normalized_headers: List[str],
) -> Optional[int]:
    """Drop routed count columns that are clearly IDs, denominators, or AFs."""
    if idx is None or idx == _INFER_ROW_PATIENT_COUNT:
        return idx
    if idx < 0 or idx >= len(normalized_headers):
        return None
    if _is_non_variant_count_header(
        normalized_headers[idx],
        normalized_headers,
        raw_header=_header_label(table, idx),
    ):
        logger.debug(
            "table_router: ignoring non-carrier count column %r in %s",
            _header_label(table, idx),
            table.table_id,
        )
        return None
    return idx


# Header tokens that say a per-variant count column counts PEOPLE carrying the
# variant (a case series), as opposed to alleles, families, or a cohort size.
_CASE_SERIES_PEOPLE_TOKENS = (
    "case",
    "patient",
    "proband",
    "subject",
    "individual",
    "carrier",
    "affected",
    "person",
    "people",
)
_CASE_SERIES_EXCLUDE_TOKENS = (
    "family",
    "families",
    "kindred",
    "control",
    "unaffected",
    "allele",
    "total",
    "cohort",
    "screened",
)


# A people token alone is not enough: a case-control table's bare "Cases"
# column is a cohort denominator, not a per-variant count. The header must say
# it counts ("Case count", "No. of patients", "Probands (n)", "n patients") or
# name carriers outright.
_CASE_SERIES_COUNT_WORDS = ("count", "number", "noof", "numberof", "nof")
_CASE_SERIES_N_RE = re.compile(r"(?:^|[^a-z])n(?:$|[^a-z])")


def _is_case_series_people_header(label: Optional[str]) -> bool:
    """True when an affected-mapped column header counts individual cases.

    "Case count", "No. of patients", "Probands (n)" count people who carry the
    variant and have the disease. When such a column is the ONLY count column
    (no carrier column, no unaffected/control column), every counted case is an
    observed carrier, so the carrier total is that same number: a direct
    reading, not a partition completed by arithmetic. Family, cohort, allele,
    and control headers are excluded because they count something else, and a
    bare "Cases"/"Patients" header (no count word) is left alone because a
    case-control cohort column looks exactly like that.
    """
    normalized = _normalize_header(label or "")
    if not normalized:
        return False
    if _is_population_frequency_header(normalized):
        return False
    if any(token in normalized for token in _CASE_SERIES_EXCLUDE_TOKENS):
        return False
    if not any(token in normalized for token in _CASE_SERIES_PEOPLE_TOKENS):
        return False
    if "carrier" in normalized:
        return True
    raw = re.sub(r"[^a-z0-9()]+", "", (label or "").lower())
    if any(word in normalized for word in _CASE_SERIES_COUNT_WORDS):
        return True
    return bool(_CASE_SERIES_N_RE.search(raw)) or "(n)" in raw or raw.startswith("n")


def _router_count_type_for_label(label: Optional[str], role: str) -> Optional[str]:
    normalized = _normalize_header(label or "")
    if not normalized:
        return None
    if role == "unaffected" and any(
        token in normalized
        for token in (
            "control",
            "healthy",
            "normal",
            "unaffected",
            "asymptomatic",
        )
    ):
        return "unaffected_control"
    if role == "affected" and normalized in {
        "case",
        "cases",
        "brs",
        "lqt",
        "brslqt",
        "disease",
        "diseased",
    }:
        return "case"
    if "family" in normalized or "families" in normalized or "kindred" in normalized:
        return "family_count"
    if "proband" in normalized:
        return "proband_count"
    if any(
        token in normalized
        for token in ("screened", "ntested", "numbertested", "screenedn")
    ):
        return "screened_N"
    if any(
        token in normalized
        for token in (
            "totalcase",
            "totalcontrol",
            "totalsample",
            "samplesize",
            "cohortsize",
        )
    ):
        return "cohort_total"
    return "per_variant_carrier"


def _router_count_provenance(
    table: MarkdownTable,
    count_idx: Optional[int],
    aff_idx: Optional[int],
    unaff_idx: Optional[int],
    *,
    case_series: bool = False,
) -> Dict[str, Optional[str]]:
    carrier_label = (
        "implicit one carrier per clinical row"
        if count_idx == _INFER_ROW_PATIENT_COUNT
        else _header_label(table, count_idx)
    )
    affected_label = _header_label(table, aff_idx)
    unaffected_label = _header_label(table, unaff_idx)
    # In a closed case series the one count column counts cases carrying the
    # variant, so it is both the carrier total and the affected count. Declare
    # the affected type as ``case`` (the contract's closed-population rule);
    # otherwise the phenotype guard sees affected == carriers under the same
    # label and clears it as a copied total (19 of 74 MYBPC3 33673806 rows on
    # the tranche 01 candidate).
    affected_type = (
        "case"
        if case_series
        else _router_count_type_for_label(affected_label, "affected")
    )
    return {
        "carriers_column_label": carrier_label,
        "carriers_count_type": _router_count_type_for_label(carrier_label, "carriers"),
        "affected_column_label": affected_label,
        "affected_count_type": affected_type,
        "unaffected_column_label": unaffected_label,
        "unaffected_count_type": _router_count_type_for_label(
            unaffected_label, "unaffected"
        ),
    }


def _router_fact_rows(
    *,
    table: MarkdownTable,
    row_number: int,
    row_text: str,
    cdna: Optional[str],
    legacy: Optional[str],
    protein: Optional[str],
    total: Optional[int],
    affected: Optional[int],
    unaffected: Optional[int],
    uncertain: Optional[int],
    count_idx: Optional[int],
    aff_idx: Optional[int],
    unaff_idx: Optional[int],
    unc_idx: Optional[int],
    source_location: str,
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    source_table = table.caption or f"Table {table.table_id}"
    base = {
        "source_location": source_location,
        "source_table": source_table,
        "source_row": str(row_number),
        "evidence_quote": row_text.strip(),
        "source_layer": "llm_table",
    }
    if table.spreadsheet_source:
        base.update(
            {
                "source_file": table.spreadsheet_source.get("source_file"),
                "source_sha256": table.spreadsheet_source.get("source_sha256"),
                "source_sheet": table.spreadsheet_source.get("sheet"),
            }
        )
    for value in (protein, cdna, legacy):
        if value:
            rows.append(
                {
                    **base,
                    "fact_type": "variant_identity",
                    "fact_value": value,
                }
            )

    source_cells = _split_pipe_row(row_text)

    def add_count(
        fact_type: str, value: Optional[int], idx: Optional[int], count_type: str
    ) -> None:
        if value is None:
            return
        rows.append(
            {
                **base,
                "fact_type": fact_type,
                "fact_value": value,
                "source_column": (
                    "implicit one carrier per clinical row"
                    if idx == _INFER_ROW_PATIENT_COUNT
                    else _header_label(table, idx)
                ),
                "count_type": count_type,
                **(
                    {"source_column_index": idx + 1, "source_cell": source_cells[idx]}
                    if idx is not None and 0 <= idx < len(source_cells)
                    else {}
                ),
            }
        )

    add_count(
        "patient_count",
        total,
        count_idx,
        _router_count_type_for_label(
            "implicit one carrier per clinical row"
            if count_idx == _INFER_ROW_PATIENT_COUNT
            else _header_label(table, count_idx),
            "carriers",
        )
        or "per_variant_carrier",
    )
    add_count(
        "total_carriers_observed",
        total,
        count_idx,
        _router_count_type_for_label(
            "implicit one carrier per clinical row"
            if count_idx == _INFER_ROW_PATIENT_COUNT
            else _header_label(table, count_idx),
            "carriers",
        )
        or "per_variant_carrier",
    )
    add_count(
        "affected_count",
        affected,
        aff_idx if aff_idx is not None else count_idx,
        _router_count_type_for_label(
            _header_label(table, aff_idx)
            or (
                "implicit one carrier per clinical row"
                if count_idx == _INFER_ROW_PATIENT_COUNT
                else _header_label(table, count_idx)
            ),
            "affected",
        )
        or "per_variant_carrier",
    )
    add_count(
        "unaffected_count",
        unaffected,
        unaff_idx if unaff_idx is not None else count_idx,
        _router_count_type_for_label(
            _header_label(table, unaff_idx)
            or (
                "implicit one carrier per clinical row"
                if count_idx == _INFER_ROW_PATIENT_COUNT
                else _header_label(table, count_idx)
            ),
            "unaffected",
        )
        or "per_variant_carrier",
    )
    add_count("uncertain_count", uncertain, unc_idx, "per_variant_carrier")
    return rows


def _router_observation_provenance(
    table: MarkdownTable,
    row_number: int,
    count_idx: Optional[int],
) -> Dict[str, Any]:
    source_ref = table.caption or f"Table {table.table_id}"
    source_container = (
        "supplement"
        if re.search(
            r"\bsupp(?:lement(?:ary|al)?)?\b|etable|e-table", source_ref, re.IGNORECASE
        )
        else "main"
    )
    column_ref = (
        "implicit one carrier per clinical row"
        if count_idx == _INFER_ROW_PATIENT_COUNT
        else _header_label(table, count_idx)
    )
    return {
        "source_container": source_container,
        "source_kind": "table",
        "source_ref": source_ref,
        "row_ordinal": row_number,
        "column_ref": column_ref,
        "locator_extra": {
            "parser": "table_router",
            "table_id": table.table_id,
            **(
                {"spreadsheet": table.spreadsheet_source}
                if table.spreadsheet_source
                else {}
            ),
        },
    }


def _read_count_cell(
    table: MarkdownTable, idx: Optional[int], cell: Any
) -> Optional[int]:
    """Read one count cell, converting a self-describing frequency to a count.

    Falls back to the plain integer coercion for every ordinary column, so this
    is a no-op on tables that carry stated integers.
    """
    if idx is None or idx == _INFER_ROW_PATIENT_COUNT:
        return _coerce_int(cell(idx)) if idx is not None else None
    resolved = _clinical_frequency_denominator(_header_label(table, idx) or "")
    if not resolved:
        return _coerce_int(cell(idx))
    _role, denominator, says_percent = resolved
    is_percent = _frequency_column_is_percent(_column_values(table, idx), says_percent)
    if is_percent is None:
        return None
    value, _reason = _count_from_frequency(cell(idx), denominator, is_percent)
    return value


def parse_routed_table(
    table: MarkdownTable, mapping: Dict[str, int], gene_symbol: str
) -> List[Dict[str, Any]]:
    """Run the deterministic cell parser over a router-approved table.

    The variant dict shape matches what `ExpertExtractor._parse_markdown_table_variants`
    produces, so downstream aggregation/SQLite paths don't need to change.

    When the router supplied a `gene` column, rows whose gene cell does not
    match `gene_symbol` (case-insensitive, boundary-aware match against the
    gene symbol and its aliases) are skipped — multi-gene panel tables
    therefore contribute only the relevant variants.
    """
    gene_idx = mapping.get("gene")
    cdna_idx = mapping.get("cdna")
    protein_idx = mapping.get("protein")
    normalized_headers = [_normalize_header(c) for c in table.header_cells]
    count_idx = _usable_count_index(
        table, mapping.get("patient_count"), normalized_headers
    )
    aff_idx = _usable_count_index(table, mapping.get("affected"), normalized_headers)
    unaff_idx = _usable_count_index(
        table, mapping.get("unaffected"), normalized_headers
    )
    unc_idx = _usable_count_index(table, mapping.get("uncertain"), normalized_headers)
    pheno_idx = mapping.get("phenotype")
    # The columns describing the carrier's own phenotype are chosen from the
    # headers by the rule the Markdown parser uses; the mapped phenotype column
    # only keeps its cells out of the off-target gene guard below. A column
    # mapped to the variant, the gene or a count is read as that, never as the
    # phenotype.
    phenotype_indices = row_phenotype_columns(
        table.header_cells,
        taken=[idx for field, idx in mapping.items() if field != "phenotype"],
    )
    clin_idx = mapping.get("clinical_significance")
    # Retain explicitly labelled alternative count columns (for example
    # training/final or two registry views) as source cells. They are not
    # additional carriers and must not be pooled merely because they share a
    # row. Primary scalar fields retain the router's selected mapping.
    count_view_columns: Dict[str, List[int]] = {}
    for role in ("patient_count", "affected", "unaffected"):
        candidates = [
            idx
            for idx, header in enumerate(normalized_headers)
            if any(word in header for word in _HEADER_FIELD_KEYWORDS[role])
            and not _is_non_variant_count_header(header, normalized_headers)
            and not (
                role == "affected"
                and any(word in header for word in _HEADER_FIELD_KEYWORDS["unaffected"])
            )
        ]
        if len(candidates) > 1:
            count_view_columns[role] = candidates

    if count_idx is None and aff_idx is None and unaff_idx is None:
        sanitized_mapping = {
            key: value
            for key, value in mapping.items()
            if key
            not in {
                "patient_count",
                "affected",
                "unaffected",
                "uncertain",
            }
        }
        has_assay_or_gwas_cue = any(
            h in _GWAS_OR_ASSAY_HEADERS for h in normalized_headers
        )
        if _looks_like_row_level_clinical_list(
            table, sanitized_mapping, has_assay_or_gwas_cue
        ):
            count_idx = _INFER_ROW_PATIENT_COUNT
        elif not _has_subject_identifier(normalized_headers):
            return []

    variants: List[Dict[str, Any]] = []
    by_key: Dict[tuple[str, ...], Dict[str, Any]] = {}
    # Repeated, explicitly labelled subgroup rows need not contain disjoint
    # people. Keep their source claims; never add them to a printed total.
    group_cols = [
        i
        for i, h in enumerate(normalized_headers)
        if h in {"group", "subgroup", "cohort", "stratum", "strata"}
        and i
        not in {gene_idx, cdna_idx, protein_idx, count_idx, aff_idx, unaff_idx, unc_idx}
    ]
    grouped: dict[tuple[str, ...], list[tuple[bool, dict]]] = {}
    target_gene_lower = gene_symbol.strip().lower() if gene_symbol else ""
    max_coding_position = max_cdna_position(gene_symbol) if gene_symbol else None
    caption_scope = _caption_gene_scope(table.caption)
    # Reject a table whose caption names a DIFFERENT gene — but only when that
    # absence is actually informative.
    #
    # `_caption_gene_scope` can only resolve genes in the built-in roster (14).
    # For an off-roster TARGET (TTN, LMNA, MYH7, PKP2, DSP — LMNA alone has
    # ~1,149 corpus papers) the target can never appear in any caption scope, so
    # this test degenerates into "reject every captioned table" and the gene
    # yields nothing at all. That breaks the standing requirement that GVF work
    # turnkey on genes with no gold standard.
    #
    # A mapped Gene column is also strictly better evidence than the caption: it
    # adjudicates per row, so a two-gene table keeps the target's rows instead of
    # losing all of them. Let the row filter below handle those.
    target_upper = gene_symbol.strip().upper()
    target_is_rostered = target_upper in known_gene_aliases(include_query_aliases=True)
    if (
        caption_scope
        and target_is_rostered
        and gene_idx is None
        and target_upper not in caption_scope
    ):
        return []
    # A caption that affirmatively scopes the table to the target gene ("Summary
    # of putative LQT1-associated mutations in KCNQ1") has already answered the
    # question the row-level off-target guard exists to answer, and answered it
    # from a more reliable signal. Running the row guard anyway is not merely
    # redundant, it is destructive: `_gene_symbol_tokens` accepts any 3-12
    # character uppercase token, so protein-domain shorthand (CNBD, DII, DI-S6,
    # PAC, SAR), mutation-type fragments (FRAME, SHIFT, DEL, INS, DUP, SITE) and
    # even raw nucleotide runs (CGGGGCGAC) all read as "some other gene" and
    # delete the row. That vocabulary is open-ended — the ignore-list cannot
    # converge on it — but it only ever appears in tables whose gene is already
    # established. PMID 26496715 lost 33 of 99 count-bearing gold rows this way
    # even after the common mutation-type words were excluded by name.
    #
    # The guard still runs on captions that name no gene, which is the misrouted
    # panel case it was written for, and a caption naming a DIFFERENT gene is
    # rejected outright above (the cross-gene defense pinned by
    # tests/unit/test_extraction_table_parser.py).
    #
    # UNAMBIGUOUS captions only. A caption naming SEVERAL genes ("Variant
    # Calling of Germline Mutations in BRCA1 and BRCA2 in FFPE Samples") does
    # NOT answer the question the row guard exists to answer — it says the
    # table is about both, so the rows still need separating. Treating that as
    # "scoped to the target" skipped the guard for the whole table and returned
    # an identical row set for either gene. This was latent while captions were
    # never captured; capturing them made it live, and it regressed
    # PMID 27767231 (a BRCA1 review-queue paper whose gene lives in a
    # "Germline mutation" column that `_infer_column_mapping_from_headers`
    # maps to `protein`, not `gene`, so there is no gene-column guard either).
    #
    # A promoted sheet title affirms scope the same way an anchored caption
    # does. It is deliberately consulted HERE and not in the reject above: a
    # title naming another gene must not delete a whole table, but a title
    # naming THIS gene is exactly the evidence that makes the row guard
    # redundant — and running that guard anyway costs every row of a table with
    # no gene column (PMID 26848529 Supplementary table 4 lost all 160).
    title_scope = _caption_gene_scope(table.sheet_title)
    caption_scopes_to_target = (
        len(caption_scope) == 1 and gene_symbol.strip().upper() in caption_scope
    ) or (len(title_scope) == 1 and gene_symbol.strip().upper() in title_scope)
    # A table declared the target's that names no other gene anywhere
    # (`_table_names_only_target`) has answered the row guard's question the
    # same way, so the guard does not run on it either. Its ordinary words read
    # as other genes' symbols there: "Syncope", "Trio" and "Maternal" cost a
    # proband table headed "RYR2 mutation" every row (PMID 33606749).
    row_guard_applies = (
        gene_idx is None
        and bool(target_gene_lower)
        and not caption_scopes_to_target
        and not _table_names_only_target(table, gene_symbol)
    )
    # The guard reads the count, phenotype and classification cells only for
    # genotype labels, and only in a column that holds them
    # (`_genotype_label_columns`).
    non_gene_context_indices = {
        idx
        for idx in (count_idx, aff_idx, unaff_idx, unc_idx, pheno_idx, clin_idx)
        if idx is not None and idx >= 0
    }
    label_columns = (
        _genotype_label_columns(
            table,
            sorted(non_gene_context_indices - {cdna_idx, protein_idx}),
            gene_symbol,
        )
        if row_guard_applies
        else set()
    )
    # Markdown rowspan: a blank Gene cell inherits the gene from the row above
    # (gene-grouped tables list the gene once, then leave continuation rows
    # blank). Forward-fill so the gene-filter below sees the true gene of every
    # row; otherwise off-target continuation rows (e.g. HCN4 Val759Ile under a
    # KCNH2 extraction) leak through and are mis-stamped with the target gene.
    last_gene_cell = ""
    # In-band gene partition: set by a section-divider row, applies to every
    # row until the next divider. Independent of caption scope, because a
    # caption naming BOTH genes ("Polymorphisms in BRCA1 and BRCA2 genes")
    # legitimately passes the cross-gene reject yet still needs its rows split.
    section_gene: Optional[str] = None
    seen_divider = False

    for row_number, row in enumerate(table.data_lines, start=1):
        if table.spreadsheet_source:
            row_number += table.spreadsheet_source["data_start_row"] - 1
        cells = _split_pipe_row(row)
        if not cells or len(cells) < 2:
            continue
        if all(not c.strip() for c in cells):
            continue

        divider_gene = _gene_section_divider(
            cells, target_gene=gene_symbol, allow_unknown=seen_divider
        )
        if divider_gene is not None:
            section_gene = divider_gene
            seen_divider = True
            continue
        if (
            section_gene is not None
            and gene_symbol
            and section_gene.upper() != gene_symbol.strip().upper()
        ):
            continue

        def cell(idx: Optional[int]) -> Optional[str]:
            if idx is None or idx < 0 or idx >= len(cells):
                return None
            return cells[idx]

        # Gene-filter: skip rows that explicitly belong to a different gene.
        if gene_idx is not None and target_gene_lower:
            gene_cell = (cell(gene_idx) or "").strip()
            if gene_cell:
                last_gene_cell = gene_cell
            else:
                gene_cell = last_gene_cell  # inherit markdown rowspan
            gene_tokens = _gene_symbol_tokens(gene_cell.upper())
            if (
                gene_cell
                and not _cell_mentions_target_gene(gene_cell, gene_symbol)
                and not (gene_tokens & _target_gene_tokens(gene_symbol))
            ):
                continue
        elif row_guard_applies:
            cells_for_gene_guard = [
                value
                for idx, value in enumerate(cells)
                if idx not in non_gene_context_indices
            ]
            if _row_has_off_target_gene_without_target(
                cells_for_gene_guard,
                gene_symbol,
                context_cells=[
                    value for idx, value in enumerate(cells) if idx in label_columns
                ],
            ):
                continue

        cdna_identities = _normalize_cdna_identities(cell(cdna_idx), gene_symbol)
        protein_values = _normalize_protein_values(cell(protein_idx))

        if not cdna_identities and not protein_values:
            continue

        infer_one_carrier = count_idx == _INFER_ROW_PATIENT_COUNT
        total = 1 if infer_one_carrier else _read_count_cell(table, count_idx, cell)
        affected = _read_count_cell(table, aff_idx, cell)
        unaffected = _read_count_cell(table, unaff_idx, cell)
        uncertain = _read_count_cell(table, unc_idx, cell)
        phenotype_cells = [
            (table.header_cells[idx], cell(idx) or "") for idx in phenotype_indices
        ]
        phenotype = "; ".join(
            value.strip() for _, value in phenotype_cells if value.strip()
        )
        clinical = cell(clin_idx)

        # A carrier/patient total does not establish either phenotype partition.
        # Only the row's phenotype cells (``row_phenotype_columns``), read
        # together, can populate one. Reading clinical status out of the whole
        # row let an unrelated functional-effect cell ("normal trafficking",
        # "control-like kinetics") record a symptomatic proband as a confirmed
        # unaffected carrier. `clinical` is deliberately not consulted:
        # `clinical_significance` is the variant's pathogenicity call, not the
        # carrier's phenotype.
        if (
            infer_one_carrier
            and total is not None
            and affected is None
            and unaffected is None
        ):
            status = row_phenotype_status(phenotype_cells)
            if status == "unaffected":
                affected = 0
                unaffected = total
            elif status == "affected":
                affected = total

        # If we have affected + unaffected but no total, derive it.
        carrier_idx = count_idx
        case_series = False
        if total is None and affected is not None and unaffected is not None:
            total = affected + unaffected + (uncertain or 0)
            if total == 0:
                total = None
        elif (
            total is None
            and affected is not None
            and unaffected is None
            and uncertain is None
            and count_idx is None
            and unaff_idx is None
            and unc_idx is None
            and _is_case_series_people_header(_header_label(table, aff_idx))
        ):
            # Closed case series: the only count column counts cases carrying
            # the variant, so those cases are the observed carriers. MYBPC3
            # 33673806 ("Case count") supplied 74 affected values and zero
            # carrier values before this; carriers were the same integers.
            total = affected
            carrier_idx = aff_idx
            case_series = True

        # Each part of the two cells is read where it stands, so a placeholder
        # ("-") keeps its position, and `_pair_row_alleles` pairs the parts
        # without copying either side onto several alleles.
        for cdna_identity, protein, codon_protein in _pair_row_alleles(
            _routed_cell_parts(cell(cdna_idx), gene_symbol),
            _routed_cell_parts(cell(protein_idx), gene_symbol),
        ):
            cdna = cdna_identity.get("cdna") if cdna_identity else None
            legacy = cdna_identity.get("legacy") if cdna_identity else None
            source_notation = (
                cdna_identity.get("source_notation") if cdna_identity else None
            )

            # A coding-DNA label the row cannot support is dropped the way an
            # unparseable cell is; the row keeps any protein identity it has.
            # Never convert the number into another coordinate system.
            if cdna and _implausible_cdna_reason(
                cdna,
                codon_protein,
                coding_prefix_assumed=bool(cdna_identity.get("coding_prefix_assumed")),
                max_position=max_coding_position,
            ):
                cdna = None
                source_notation = None

            if not cdna and not legacy and not protein:
                continue

            source_table = table.caption or f"Table {table.table_id}"
            source_location = f"{source_table}, row {row_number} (router+deterministic)"
            observation_provenance = _router_observation_provenance(
                table, row_number, carrier_idx
            )
            fact_rows = _router_fact_rows(
                table=table,
                row_number=row_number,
                row_text=row,
                cdna=cdna,
                legacy=legacy,
                protein=protein,
                total=total,
                affected=affected,
                unaffected=unaffected,
                uncertain=uncertain,
                count_idx=carrier_idx,
                aff_idx=aff_idx,
                unaff_idx=unaff_idx,
                unc_idx=unc_idx,
                source_location=source_location,
            )
            dedup_key = (
                (cdna or "").lower(),
                (legacy or "").lower(),
                (protein or "").lower(),
            )
            if dedup_key in by_key:
                existing = by_key[dedup_key]
                existing.setdefault("fact_provenance", []).extend(fact_rows)
                existing["patients"]["count"] = _sum_optional_int(
                    existing["patients"].get("count"), total
                )
                pen = existing["penetrance_data"]
                pen["total_carriers_observed"] = _sum_optional_int(
                    pen.get("total_carriers_observed"), total
                )
                pen["affected_count"] = _sum_optional_int(
                    pen.get("affected_count"), affected
                )
                pen["unaffected_count"] = _sum_optional_int(
                    pen.get("unaffected_count"), unaffected
                )
                pen["uncertain_count"] = _sum_optional_int(
                    pen.get("uncertain_count"), uncertain
                )
                continue

            variant = {
                "gene_symbol": gene_symbol,
                "cdna_notation": cdna,
                "legacy_notation": legacy,
                "source_notation": source_notation,
                "protein_notation": protein,
                # A listed variant or carrier count is not a pathogenicity
                # assertion. Preserve only a source classification column;
                # table absence must not classify every recovered allele P/LP.
                "clinical_significance": clinical.strip().lower()
                if clinical and clinical.strip()
                else None,
                "patients": {
                    "count": total,
                    "phenotype": phenotype.strip() if phenotype else None,
                    **observation_provenance,
                },
                "penetrance_data": {
                    "total_carriers_observed": total,
                    "affected_count": affected,
                    "unaffected_count": unaffected,
                    "uncertain_count": uncertain,
                    "penetrance_percentage": None,
                    "age_dependent_penetrance": [],
                },
                "individual_records": [],
                "functional_data": {"summary": "", "assays": []},
                "segregation_data": None,
                "population_frequency": None,
                "evidence_level": "medium",
                "source_location": source_location,
                **observation_provenance,
                "additional_notes": (
                    f"Parsed deterministically from {table.table_id}; "
                    f"caption={table.caption!r}"
                    if table.caption
                    else f"Parsed deterministically from {table.table_id}"
                ),
                "key_quotes": [],
                "count_provenance": _router_count_provenance(
                    table, carrier_idx, aff_idx, unaff_idx, case_series=case_series
                ),
                "fact_provenance": fact_rows,
            }
            if count_view_columns:
                variant["count_view_audit"] = {
                    "policy": "alternative_source_columns_not_added",
                    "columns": [
                        {
                            "role": role,
                            "source_column_index": idx + 1,
                            "source_column": _header_label(table, idx),
                            "source_cell": cell(idx),
                            "selected": mapping.get(role) == idx,
                        }
                        for role, indices in count_view_columns.items()
                        for idx in indices
                    ],
                }
            if group_cols:
                labels = [(cell(i) or "").strip() for i in group_cols]
                for fact in fact_rows:
                    if fact["fact_type"] != "variant_identity":
                        fact["source_group"] = " | ".join(labels)
                is_total = all(
                    x.casefold() in {"all", "total", "overall", "all participants"}
                    for x in labels
                )
                grouped.setdefault(dedup_key, []).append((is_total, variant))
            else:
                by_key[dedup_key] = variant
                variants.append(variant)

    for observations in grouped.values():
        totals = [v for is_total, v in observations if is_total]
        chosen = totals[0] if len(totals) == 1 else observations[0][1]
        if len(observations) > 1:
            chosen["fact_provenance"] = [
                f for _, v in observations for f in v["fact_provenance"]
            ]
            if len(totals) != 1:
                chosen["patients"]["count"] = None
                for field in (
                    "total_carriers_observed",
                    "affected_count",
                    "unaffected_count",
                    "uncertain_count",
                ):
                    chosen["penetrance_data"][field] = None
        variants.append(chosen)

    return variants
