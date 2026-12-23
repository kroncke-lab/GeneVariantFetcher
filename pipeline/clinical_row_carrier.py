"""Deterministic, source-grounded clinical table-row resolution and review screening.

Every rule in this module is gold-free, fail-closed, and verified directly
against the paper's own source text:

1. **Review / meta-analysis exclusion** (``is_review_meta_paper``): identifies
   systematic reviews, meta-analyses, and literature syntheses with no primary
   clinical genotyping so cited prior-study rows do not enter the clinical
   database. Never excludes case reports/case series that also include a
   literature review or retrospective clinical chart reviews.
2. **Non-clinical study guard** (``is_nonclinical_study``): blocks implicit
   carrier inference on in-vitro functional, animal, in-silico, GWAS, biobank,
   and review studies.
3. **Source-grounded clinical table-row resolution**
   (``inspect_clinical_table_row``):
   - *Case stratum certification* (``case_stratum``): in a present-study
     case-control compendium table that explicitly segregates cases and
     controls via a ``Status``/``Group`` column, verifies that a quoted row's
     own stratum cell marks it as ``Case`` (with no control/polymorphism label).
   - *Control stratum count extraction* (``control_stratum``): in the same
     present-study case-control table, when the reader left counts null on an
     explicit control-arm row (``Rare control`` / ``Control`` /
     ``Healthy control``, or ``Polymorphism`` when the paper's own text
     explicitly defines polymorphisms as control-only variants), reads the
     row's verbatim printed integer count ``N`` as ``carriers=N, affected=0,
     unaffected=N``.
   - *Implicit single carrier on uncounted clinical rows*
     (``implicit_carrier``): on primary clinical studies only, when a listed
     clinical table row has no printed count column in its source table and
     carries an explicit individual-level genotype/zygosity or patient-ID
     marker, resolves ``carriers=1`` (leaving ``affected`` and ``unaffected``
     null unless independently sourced).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any, Mapping, Optional

# Maximum lines to scan upward from a matched row to locate its table header
# (PDF-linearized multi-page tables can span ~2,000 lines across pages).
_MAX_HEADER_LOOKBACK = 2500
_MAX_BALANCE_LOOKAHEAD = 300
_MAX_CONTROL_ROW_COUNT = 5000

_NONCLINICAL_DESIGNS = frozenset(
    {
        "functional_invitro",
        "review_meta",
        "gwas",
        "cohort_population",
        "cohort_biobank",
    }
)

_NO_PRIMARY_RE = re.compile(
    r"\bno\s+primary\s+(?:genotyping|patients?|cases?|subjects?|clinical\s+data|sequencing)\b",
    re.IGNORECASE,
)
_REVIEW_META_RE = re.compile(
    r"\b(?:systematic\s+review|literature\s+review|"
    r"narrative\s+review|scoping\s+review|umbrella\s+review|"
    r"pooled\s+analysis\s+of\s+published|review\s+of\s+(?:the\s+)?literature|"
    r"meta-?analysis\s+of\s+(?:published|human\s+genetic\s+association|"
    r"(?:published\s+)?(?:human\s+)?case[-– ]control\s+genetic\s+association|"
    r"randomized\s+controlled\s+trials?))\b",
    re.IGNORECASE,
)
_PRIMARY_PATIENT_RE = re.compile(
    r"\b(?:case\s+report|case\s+series|chart\s+review|medical[- ]record\s+review|"
    r"clinical\s+review\s+of\s+(?:patients|cases)|"
    r"retrospective\s+review\s+of\s+(?:patients|cases|records|probands|families)|"
    r"with\s+(?:a\s+|an\s+)?(?:new|novel|additional|updated)\s+"
    r"(?:case|patient|family|cohort|[\w\s-]{0,30}(?:count|data))|"
    r"and\s+(?:a\s+)?case\s+report|primary\s+genotyping|"
    r"rare[- ]variant\s+burden\s+meta-?analysis)\b",
    re.IGNORECASE,
)

_NONCLINICAL_STUDY_TYPE_RE = re.compile(
    r"\b(?:in\s+vitro|preclinical|experimental\s+animal|animal\s+model|"
    r"knock[- ]?in|transgenic|murine|\bmouse\b|\bmice\b|zebrafish|canine|"
    r"in\s+silico|computational\s+(?:modeling|simulation)|"
    r"genome-wide\s+association|\bgwas\b|genetic\s+association\s+study|"
    r"site-directed\s+mutagenesis|mutagenesis\s+study|"
    r"heterologous\s+expression|functional\s+(?:electrophysiology\s+)?study|"
    r"functional\s+characterization\s+in\s+(?:hek|cho|oocytes?|xenopus))\b",
    re.IGNORECASE,
)
_CLINICAL_COHORT_STUDY_TYPE_RE = re.compile(
    r"\b(?:case\s+report|case\s+series|clinical\s+(?:cohort|referral|genetic|whole[- ]exome)|"
    r"referral\s+cohort|proband|probands|patients|case[- ]control|"
    r"family[- ]based|segregation|molecular\s+autopsy|forensic\s+autopsy|"
    r"postmortem|post-mortem|sequencing\s+study|mutation\s+screening|"
    r"genetic\s+screening|registry)\b",
    re.IGNORECASE,
)
_NONCLINICAL_TITLE_RE = re.compile(
    r"\b(?:mouse|mice|murine|zebrafish|canine|\brat\b|\brats\b|"
    r"in\s+silico|genome-wide\s+association|meta-?analysis|systematic\s+review|"
    r"xenopus\s+oocytes?|hek[- ]?293)\b",
    re.IGNORECASE,
)
_CLINICAL_TITLE_RE = re.compile(
    r"\b(?:patients?|probands?|famil(?:y|ies)|case\s+report|case\s+series|cohort|clinical)\b",
    re.IGNORECASE,
)

_TABLE_LOC_RE = re.compile(
    r"^(?:s\d+/\d+|(?:supplementa\w+|supp\.?|online)\s+table|e?table\s+[a-z]?\d)",
    re.IGNORECASE,
)
_SECTION_BREAK_RE = re.compile(r"^#{1,2}\s+")
_PAGE_MARKER_RE = re.compile(r"^#{3,4}\s+page\s+\d+\b", re.IGNORECASE)
_TABLE_CAPTION_RE = re.compile(
    r"^(?:(?:supplementa\w+|supp\.?|online)\s+)?e?table\s+[a-z]?\d+[a-z]?\b",
    re.IGNORECASE,
)

# Case-control stratum headers and cell tokens
_STATUS_HEADER_RE = re.compile(
    r"\b(?:status|group|cohort|category|classification|case\s*/\s*control)\b",
    re.IGNORECASE,
)
_PEOPLE_COUNT_HEADER_RE = re.compile(
    r"\b(?:number|no\.?|count|counts|n|patients?|subjects?|carriers?|individuals?)\b",
    re.IGNORECASE,
)
_NOT_PEOPLE_COUNT_HEADER_RE = re.compile(
    r"\b(?:allele|freq|frequency|maf|total|screened|tested|age|qtc|exon|nucleotide|position|accession|id)\b",
    re.IGNORECASE,
)
_EXTERNAL_DB_HEADER_RE = re.compile(
    r"\b(?:gnomad|exac|topmed|clinvar|hgmd|1000\s*genomes?|evs|esp6500|dbsnp)\b",
    re.IGNORECASE,
)

_CASE_STRATUM_CELL_RE = re.compile(
    r"^(?:(?:lqts?\d*|brs\d?|cpvt\d?|clinical\s+)?cases?|affected|proband|patient)s?$",
    re.IGNORECASE,
)
_CONTROL_STRATUM_CELL_RE = re.compile(
    r"^(?:(?:rare|healthy|unaffected|normal|reference|volunteer)\s+)*controls?$|"
    r"^(?:healthy\s+)?unaffected$",
    re.IGNORECASE,
)
_POLYMORPHISM_CELL_RE = re.compile(r"^polymorphisms?$", re.IGNORECASE)

# The paper's own prose explicitly defines polymorphisms as control-group
# variants (e.g. "Variants seen in controls more than once were considered
# polymorphisms" / "polymorphisms observed more than once among the controls").
_CONTROL_DEFINED_POLY_RE = re.compile(
    r"(?:variants?\s+(?:seen|observed|found)\s+(?:in|among)\s+(?:the\s+|our\s+)?controls?"
    r"[^.\n]{0,80}\bpolymorphisms?\b"
    r"|\bpolymorphisms?\b[^.\n]{0,80}(?:seen|observed|found)\s+(?:more\s+than\s+once\s+)?"
    r"(?:in|among)\s+(?:the\s+|our\s+)?controls?)",
    re.IGNORECASE,
)

# Number cell in a control-stratum row: e.g. "1", "1 W", "5 B>H", "29 A>B", "32 B>A>H", "1 (0.1%)"
_CONTROL_NUMBER_CELL_RE = re.compile(
    r"^(?P<n>\d{1,4})(?:\s*\(\s*\d+(?:\.\d+)?\s*%?\s*\)|\s+[A-Za-z]{1,4}(?:[>/,][A-Za-z]{1,4})*)?$"
)

# Implicit 1-carrier table checks (Brett's Dec 4 Ruling #1)
_NONCODING_OR_INTERGENIC_RE = re.compile(
    r"\b(?:intergenic|dist=\d+|upstream_gene|downstream_gene)\b",
    re.IGNORECASE,
)
_CODING_OR_SPLICE_VARIANT_RE = re.compile(
    r"(?:\bc\.\s*[\d*+-]|\bp\.\s*[A-Za-z]|\bIVS\d|\bExon\s+\d+\b|"
    r"\b[A-Z][a-z]{2}\d+[A-Z][a-z]{2}\b|\b[A-Z]\d+(?:[A-Z*X]|fs|del|ins|dup)\b)",
)
_ZYGOSITY_HEADER_RE = re.compile(r"\b(?:zygosity|genotype)\b", re.IGNORECASE)
_ZYGOSITY_CELL_RE = re.compile(
    r"^(?:het(?:erozygous)?|hom(?:ozygous)?|hemi(?:zygous)?|comp(?:ound)?\.?\s*het)$",
    re.IGNORECASE,
)
_PERSON_ID_HEADER_RE = re.compile(
    r"^(?:patient|proband|case|subject|individual)\s*(?:id|no\.?|#|number)?$",
    re.IGNORECASE,
)
_AGGREGATE_ROW_TOKEN_RE = re.compile(
    r"^(?:total|all|sum|mean|median|overall|summary)$",
    re.IGNORECASE,
)
_ANY_COUNT_COLUMN_HEADER_RE = re.compile(
    r"^(?:n|no\.?|number|count|counts|frequency|freq|total)$|"
    r"\b(?:no\.?\s*of|number\s+of|count\s+of|carriers?|patients?|probands?|"
    r"subjects?|individuals?|cases?|controls?|families|kindreds|alleles?)\b",
    re.IGNORECASE,
)
_ASSAY_OR_STAT_HEADER_RE = re.compile(
    r"\b(?:pa/pf|ic50|ec50|v1/2|v0\.5|current\s+density|conductance|"
    r"inactivation|activation|tau\b|patch|oocyte|hek|odds\s+ratio|\bor\b|"
    r"p[- ]?value|\bbeta\b|\bmaf\b|allele\s+freq|gnomad|exac|1000g|topmed|"
    r"clinvar|hgmd|evs|mean\s+qtc|qtc\s+mean)\b",
    re.IGNORECASE,
)
_IMPLICIT_CAPTION_EXCLUDE_RE = re.compile(
    r"\b(?:gnomad|exac|topmed|clinvar|hgmd|1000\s*genomes?|evs|"
    r"previously\s+reported|literature|in\s+vitro|electrophysiology|"
    r"functional\s+(?:assay|study|analysis|properties)|patch[- ]clamp|"
    r"oocyte|hek[- ]?293|mouse|mice|murine|controls?|healthy\s+volunteers?|"
    r"polymorphisms?|gwas|association\s+results?)\b",
    re.IGNORECASE,
)
_TABLE_HEADER_WORD_RE = re.compile(
    r"\b(?:position|chr|gene|exon|location|nucleotide|cdna|amino\s+acid|"
    r"protein|variant|mutation|change|zygosity|genotype|patient|proband|case|"
    r"status|number|desig|classification)\b",
    re.IGNORECASE,
)


@dataclass(frozen=True)
class ClinicalTableRowResolution:
    """Deterministic source-table resolution for one quoted variant row."""

    kind: str  # "case_stratum" | "control_stratum" | "implicit_carrier"
    carriers: Optional[int] = None
    affected: Optional[int] = None
    unaffected: Optional[int] = None
    column_label: str = ""
    count_type: str = ""
    rule: str = ""
    quote: str = ""


def _squash(text: str) -> str:
    return re.sub(r"\s+", " ", (text or "").strip())


def _split_row_cells(line: str) -> list[str]:
    stripped = line.strip()
    if "|" in stripped:
        stripped = stripped.removeprefix("|").removesuffix("|")
        return [_squash(c) for c in stripped.split("|")]
    return [_squash(c) for c in re.split(r"\t+|\s{2,}", stripped) if c.strip()]


def is_review_meta_paper(
    result: Mapping[str, Any],
    source_text: str = "",
    title: str = "",
) -> Optional[str]:
    """Return a reason string when the paper is a pure review/meta-analysis."""
    design = str(result.get("study_design") or "").strip().lower()
    if design == "review_meta":
        return "study_design:review_meta"
    if design:
        return None

    study_type = _squash(str(result.get("study_type") or ""))
    title_clean = _squash(title)
    if study_type and _NO_PRIMARY_RE.search(study_type):
        return "study_type:no_primary_genotyping"
    if study_type and _REVIEW_META_RE.search(study_type):
        if not _PRIMARY_PATIENT_RE.search(study_type):
            return "study_type:review_meta"
    if title_clean and _REVIEW_META_RE.search(title_clean):
        if not _PRIMARY_PATIENT_RE.search(
            title_clean
        ) and not _PRIMARY_PATIENT_RE.search(study_type):
            # Guard against a clinical cohort paper whose study_type describes
            # primary patients/probands despite "review" in the title.
            if not (
                study_type
                and _CLINICAL_COHORT_STUDY_TYPE_RE.search(study_type)
                and not _REVIEW_META_RE.search(study_type)
            ):
                return "title:review_meta"
    return None


def is_nonclinical_study(
    result: Mapping[str, Any],
    source_text: str = "",
    title: str = "",
) -> Optional[str]:
    """Return a reason string when implicit clinical carrier inference must refuse."""
    design = str(result.get("study_design") or "").strip().lower()
    if design in _NONCLINICAL_DESIGNS:
        return f"study_design:{design}"
    review_reason = is_review_meta_paper(result, source_text, title)
    if review_reason:
        return review_reason
    if design:
        return None

    study_type = _squash(str(result.get("study_type") or ""))
    title_clean = _squash(title)
    if study_type and _NONCLINICAL_STUDY_TYPE_RE.search(study_type):
        # Allow clinical case series/cohorts that ALSO perform in-vitro assays,
        # unless the study is explicitly GWAS/association or animal-only.
        is_gwas_or_animal = bool(
            re.search(
                r"\b(?:genome-wide\s+association|\bgwas\b|genetic\s+association\s+study|"
                r"preclinical|experimental\s+animal|knock[- ]?in|transgenic|murine|"
                r"mouse|mice|in\s+silico)\b",
                study_type,
                re.IGNORECASE,
            )
        )
        if is_gwas_or_animal or not _CLINICAL_COHORT_STUDY_TYPE_RE.search(study_type):
            return "study_type:non_clinical"
    if (
        title_clean
        and _NONCLINICAL_TITLE_RE.search(title_clean)
        and not _CLINICAL_TITLE_RE.search(title_clean)
        and not _CLINICAL_COHORT_STUDY_TYPE_RE.search(study_type)
    ):
        return "title:non_clinical"
    return None


def _find_quote_line_spans(
    lines: list[str], quote: str, flat: Optional[list[str]] = None
) -> list[tuple[int, int]]:
    """Locate every verbatim line span ``(start, end)`` inclusive matching ``quote``."""
    raw_q_lines = [_squash(ln) for ln in (quote or "").splitlines() if _squash(ln)]
    if not raw_q_lines:
        return []

    flat_lines = flat if flat is not None else [_squash(ln) for ln in lines]
    spans: list[tuple[int, int]] = []
    if len(raw_q_lines) == 1:
        needle = raw_q_lines[0]
        if len(needle) < 6:
            return []
        for i, fl in enumerate(flat_lines):
            if needle in fl:
                spans.append((i, i))
        return spans

    # Multi-line quote: match consecutive non-empty source lines (allowing
    # intervening blank lines or page-break headers).
    n_q = len(raw_q_lines)
    for i, fl in enumerate(flat_lines):
        if raw_q_lines[0] not in fl:
            continue
        q_idx = 1
        j = i + 1
        while j < len(flat_lines) and q_idx < n_q and j - i <= n_q + 6:
            if not flat_lines[j] or _PAGE_MARKER_RE.match(flat_lines[j]):
                j += 1
                continue
            if raw_q_lines[q_idx] in flat_lines[j]:
                q_idx += 1
                if q_idx == n_q:
                    spans.append((i, j))
                    break
            else:
                break
            j += 1
    return spans


def _table_caption_above(lines: list[str], header_idx: int) -> str:
    """Return any table caption lines printed directly above ``header_idx``."""
    caption_lines: list[str] = []
    for i in range(header_idx - 1, max(-1, header_idx - 8), -1):
        txt = _squash(lines[i])
        if not txt:
            if caption_lines:
                break
            continue
        if _SECTION_BREAK_RE.match(txt):
            break
        caption_lines.append(txt)
        if _TABLE_CAPTION_RE.match(txt):
            break
    caption_lines.reverse()
    return " ".join(caption_lines)


def _find_stratum_table_context(
    lines: list[str], start_idx: int, end_idx: int
) -> Optional[dict[str, Any]]:
    """Detect whether ``lines[start_idx:end_idx+1]`` sits in a present-study
    case-control table with explicit ``Status`` and people-count headers."""
    row_line = lines[start_idx]
    is_pipe = "|" in row_line and start_idx == end_idx
    min_idx = max(0, start_idx - _MAX_HEADER_LOOKBACK)

    if is_pipe:
        top = start_idx
        while top > min_idx and "|" in lines[top - 1]:
            top -= 1
        if top == start_idx:
            return None
        header_cells = _split_row_cells(lines[top])
        if any(_EXTERNAL_DB_HEADER_RE.search(h) for h in header_cells):
            return None
        status_col = next(
            (i for i, h in enumerate(header_cells) if _STATUS_HEADER_RE.search(h)),
            None,
        )
        count_col = next(
            (
                i
                for i, h in enumerate(header_cells)
                if _PEOPLE_COUNT_HEADER_RE.search(h)
                and not _NOT_PEOPLE_COUNT_HEADER_RE.search(h)
            ),
            None,
        )
        if status_col is None or count_col is None or status_col == count_col:
            return None
        # Verify the table actually contains both case and control rows.
        has_case = False
        has_control = False
        scan_end = min(len(lines), end_idx + _MAX_BALANCE_LOOKAHEAD)
        for k in range(top + 1, scan_end):
            if "|" not in lines[k]:
                break
            cells = _split_row_cells(lines[k])
            if status_col < len(cells):
                st = cells[status_col]
                if _CASE_STRATUM_CELL_RE.fullmatch(st):
                    has_case = True
                elif _CONTROL_STRATUM_CELL_RE.fullmatch(st):
                    has_control = True
            if has_case and has_control:
                break
        if not (has_case and has_control):
            return None
        return {
            "mode": "pipe",
            "header_idx": top,
            "status_col": status_col,
            "count_col": count_col,
            "count_header": header_cells[count_col],
            "caption": _table_caption_above(lines, top),
        }

    # Multi-line PDF-linearized table (e.g., stacked column header lines ending
    # with "Number [Ethnicity]" / "Status" above multi-line rows).
    if end_idx <= start_idx:
        return None
    header_status_idx: Optional[int] = None
    count_header: str = ""
    for i in range(start_idx - 1, min_idx - 1, -1):
        txt = _squash(lines[i])
        if not txt or _PAGE_MARKER_RE.match(txt):
            continue
        if _SECTION_BREAK_RE.match(txt):
            break
        if _STATUS_HEADER_RE.fullmatch(txt):
            # Look at the 1-8 lines directly above "Status" for the rest of the
            # stacked table header (must include a people-count header and at
            # least one variant/gene header, and no external-DB headers).
            window = [
                _squash(lines[k]) for k in range(max(0, i - 10), i) if _squash(lines[k])
            ]
            if any(_EXTERNAL_DB_HEADER_RE.search(w) for w in window):
                return None
            # Check the line(s) right before Status for a count column label.
            matched_count = ""
            for w in reversed(window[-4:]):
                if _PEOPLE_COUNT_HEADER_RE.search(
                    w
                ) and not _NOT_PEOPLE_COUNT_HEADER_RE.search(w):
                    matched_count = w
                    break
            has_variant_header = any(
                re.search(
                    r"\b(?:gene|mutation|variant|nucleotide|exon|amino\s+acid)\b",
                    w,
                    re.IGNORECASE,
                )
                for w in window
            )
            if matched_count and has_variant_header:
                header_status_idx = i
                count_header = matched_count
                break

    if header_status_idx is None:
        return None

    # Confirm the table contains BOTH Case and Control stratum lines.
    has_case = False
    has_control = False
    scan_end = min(len(lines), end_idx + _MAX_BALANCE_LOOKAHEAD)
    for k in range(header_status_idx + 1, scan_end):
        txt = _squash(lines[k])
        if _SECTION_BREAK_RE.match(txt):
            break
        if _CASE_STRATUM_CELL_RE.fullmatch(txt):
            has_case = True
        elif _CONTROL_STRATUM_CELL_RE.fullmatch(txt):
            has_control = True
        if has_case and has_control:
            break
    if not (has_case and has_control):
        return None

    return {
        "mode": "stacked",
        "header_idx": header_status_idx,
        "count_header": count_header,
        "caption": _table_caption_above(lines, max(0, header_status_idx - 8)),
    }


def _resolve_stratum_at_span(
    lines: list[str],
    start_idx: int,
    end_idx: int,
    has_control_defined_poly: bool,
    evidence_quote: str,
) -> Optional[ClinicalTableRowResolution]:
    ctx = _find_stratum_table_context(lines, start_idx, end_idx)
    if ctx is None:
        return None
    if _EXTERNAL_DB_HEADER_RE.search(ctx["caption"]):
        return None

    if ctx["mode"] == "pipe":
        cells = _split_row_cells(lines[start_idx])
        if ctx["status_col"] >= len(cells) or ctx["count_col"] >= len(cells):
            return None
        status_cell = cells[ctx["status_col"]]
        number_cell = cells[ctx["count_col"]]
    else:
        row_lines = [
            _squash(lines[k])
            for k in range(start_idx, end_idx + 1)
            if _squash(lines[k]) and not _PAGE_MARKER_RE.match(_squash(lines[k]))
        ]
        if len(row_lines) < 3:
            return None
        status_cell = row_lines[-1]
        number_cell = row_lines[-2]

    if _CASE_STRATUM_CELL_RE.fullmatch(status_cell):
        return ClinicalTableRowResolution(
            kind="case_stratum",
            column_label=ctx["count_header"],
            count_type="case",
            rule="source_table_row_case_stratum_v1",
            quote=evidence_quote,
        )

    is_control = bool(_CONTROL_STRATUM_CELL_RE.fullmatch(status_cell))
    is_control_poly = bool(
        _POLYMORPHISM_CELL_RE.fullmatch(status_cell) and has_control_defined_poly
    )
    if is_control or is_control_poly:
        m = _CONTROL_NUMBER_CELL_RE.fullmatch(number_cell)
        if not m:
            return None
        n_val = int(m.group("n"))
        if not (1 <= n_val <= _MAX_CONTROL_ROW_COUNT):
            return None
        return ClinicalTableRowResolution(
            kind="control_stratum",
            carriers=n_val,
            affected=0,
            unaffected=n_val,
            column_label=ctx["count_header"],
            count_type="unaffected_control",
            rule=(
                "source_table_row_control_poly_v1"
                if is_control_poly
                else "source_table_row_control_stratum_v1"
            ),
            quote=evidence_quote,
        )
    return None


def _find_uncounted_table_header(
    lines: list[str], line_idx: int, row_cells: list[str]
) -> Optional[tuple[int, list[str]]]:
    """Locate the table header above a single-line pipe or aligned table row."""
    row_line = lines[line_idx]
    width = len(row_cells)
    if width < 3:
        return None
    min_idx = max(0, line_idx - _MAX_HEADER_LOOKBACK)

    if "|" in row_line:
        top = line_idx
        while top > min_idx and "|" in lines[top - 1]:
            top -= 1
        if top == line_idx:
            return None
        header_cells = _split_row_cells(lines[top])
        if len(header_cells) != width:
            return None
        return top, header_cells

    # Whitespace-aligned fixed-width table: walk up across rows (skipping blank
    # lines / page breaks) until we hit the header line with the same width and
    # header vocabulary (and no coding variant tokens like c.123A>G).
    for i in range(line_idx - 1, min_idx - 1, -1):
        txt = lines[i].strip()
        if not txt or _PAGE_MARKER_RE.match(txt):
            continue
        if _SECTION_BREAK_RE.match(txt) or _TABLE_CAPTION_RE.match(txt):
            break
        if "|" in txt:
            break
        cells = _split_row_cells(lines[i])
        if len(cells) != width:
            return None
        if any(re.search(r"\bc\.\s*\d|\bp\.\s*[A-Z]", c) for c in cells):
            continue
        header_hits = sum(1 for c in cells if _TABLE_HEADER_WORD_RE.search(c))
        if header_hits >= 2:
            return i, cells
        return None
    return None


def _resolve_implicit_carrier_at_span(
    lines: list[str],
    start_idx: int,
    end_idx: int,
    evidence_quote: str,
    caption_hint: str,
) -> Optional[ClinicalTableRowResolution]:
    """Verify a single clinical table row with no count column -> carriers=1."""
    if start_idx != end_idx:
        return None
    if _NONCODING_OR_INTERGENIC_RE.search(evidence_quote):
        return None
    if not _CODING_OR_SPLICE_VARIANT_RE.search(evidence_quote):
        return None

    row_line = lines[start_idx]
    row_cells = _split_row_cells(row_line)
    found = _find_uncounted_table_header(lines, start_idx, row_cells)
    if found is None:
        return None
    header_idx, header_cells = found

    # Refuse any table carrying a count, frequency, population, or assay column.
    for hdr in header_cells:
        if _ASSAY_OR_STAT_HEADER_RE.search(hdr):
            return None
        if _ANY_COUNT_COLUMN_HEADER_RE.search(
            hdr
        ) and not _PERSON_ID_HEADER_RE.fullmatch(hdr):
            return None

    # Refuse external-DB, functional, control, or literature tables by caption.
    local_caption = _table_caption_above(lines, header_idx)
    full_caption = f"{caption_hint} {local_caption}".strip()
    if full_caption and _IMPLICIT_CAPTION_EXCLUDE_RE.search(full_caption):
        return None

    # Require an explicit individual-row carrier signal: either a Zygosity
    # column with a clinical zygosity cell (Het/Hom/...) or a Patient/Proband
    # ID column with a non-aggregate identifier.
    zyg_col = next(
        (i for i, h in enumerate(header_cells) if _ZYGOSITY_HEADER_RE.search(h)),
        None,
    )
    if zyg_col is not None and zyg_col < len(row_cells):
        if _ZYGOSITY_CELL_RE.fullmatch(row_cells[zyg_col]):
            return ClinicalTableRowResolution(
                kind="implicit_carrier",
                carriers=1,
                affected=None,
                unaffected=None,
                column_label="implicit_row_carrier",
                count_type="per_variant_carrier",
                rule="clinical_row_implicit_carrier_v1",
                quote=evidence_quote,
            )

    person_col = next(
        (i for i, h in enumerate(header_cells) if _PERSON_ID_HEADER_RE.fullmatch(h)),
        None,
    )
    if person_col is not None and person_col < len(row_cells):
        pid = row_cells[person_col]
        if pid and not _AGGREGATE_ROW_TOKEN_RE.fullmatch(pid):
            return ClinicalTableRowResolution(
                kind="implicit_carrier",
                carriers=1,
                affected=None,
                unaffected=None,
                column_label="implicit_row_carrier",
                count_type="per_variant_carrier",
                rule="clinical_row_implicit_carrier_v1",
                quote=evidence_quote,
            )

    return None


class ClinicalRowIndex:
    """Precomputed line index for repeated row checks on a single paper."""

    def __init__(self, source_text: str):
        self.lines = source_text.splitlines() if source_text else []
        self.flat = [_squash(ln) for ln in self.lines]
        self.has_control_defined_poly = bool(
            source_text and _CONTROL_DEFINED_POLY_RE.search(source_text)
        )

    def inspect(
        self,
        evidence_quote: str,
        source_location: str = "",
        *,
        allow_implicit_carrier: bool = False,
        allow_stratum: bool = True,
        caption: str = "",
    ) -> Optional[ClinicalTableRowResolution]:
        if not self.lines or not evidence_quote:
            return None
        spans = _find_quote_line_spans(self.lines, evidence_quote, self.flat)
        if not spans:
            return None

        if allow_stratum:
            stratum_hits: list[Optional[ClinicalTableRowResolution]] = [
                _resolve_stratum_at_span(
                    self.lines, s, e, self.has_control_defined_poly, evidence_quote
                )
                for s, e in spans
            ]
            if all(h is not None for h in stratum_hits):
                unique = set(stratum_hits)
                if len(unique) == 1:
                    return stratum_hits[0]

        if allow_implicit_carrier:
            if not (
                _TABLE_LOC_RE.search(source_location or "")
                or any(
                    "|" in self.lines[s] or len(_split_row_cells(self.lines[s])) >= 4
                    for s, _ in spans
                )
            ):
                return None
            implicit_hits: list[Optional[ClinicalTableRowResolution]] = [
                _resolve_implicit_carrier_at_span(
                    self.lines, s, e, evidence_quote, caption
                )
                for s, e in spans
            ]
            if all(h is not None for h in implicit_hits):
                unique = set(implicit_hits)
                if len(unique) == 1:
                    return implicit_hits[0]

        return None


def inspect_clinical_table_row(
    source_text: str,
    evidence_quote: str,
    source_location: str = "",
    *,
    allow_implicit_carrier: bool = False,
    allow_stratum: bool = True,
    caption: str = "",
) -> Optional[ClinicalTableRowResolution]:
    """Inspect a verbatim-quoted table row in ``source_text`` (fail-closed).

    Every occurrence of ``evidence_quote`` in ``source_text`` must agree on the
    resolved table-row classification; any ambiguity returns ``None``.
    """
    return ClinicalRowIndex(source_text).inspect(
        evidence_quote,
        source_location,
        allow_implicit_carrier=allow_implicit_carrier,
        allow_stratum=allow_stratum,
        caption=caption,
    )
