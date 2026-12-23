"""Gate 2 adapter: bring whole-paper reader JSON into GVF's trusted SQLite stack.

A whole-paper reader (e.g. ``gpt-6.2-sol`` or ``gpt-6.2-astra`` via
``benchmarks/codex_paper_eval/whole_paper_azure.py``) outputs one flat JSON
document per ``(gene, pmid)``.  Before those rows can enter the curated
database or downstream browser, they must pass the same gold-free safety stack
as ``gvf-run``:

1. **Packet binding & verbatim quote grounding**: verify ``source_sha256`` when
   present, reject any row whose ``evidence_quote`` is absent from the packet,
   and null any non-null count whose ``count_evidence`` quote is absent from
   the packet.
2. **External-database origin exclusion**: reject rows drawn from tables whose
   anchored caption/quote attributes variants to an external repository (EVS,
   gnomAD, ExAC, ClinVar, HGMD, 1000 Genomes) without naming the present study.
3. **Closed-enum study metadata honesty**: pass validated closed-enum
   ``study_design`` and ``ascertainment`` into ``extraction_metadata`` when
   present (V2 prompt).  For legacy V1 outputs carrying only free-text
   ``study_type``, keep ``study_design=None`` / ``ascertainment=None`` rather
   than guessing from free text, and explicitly report which ``trust_gate``
   rules remain dormant.
4. **Code-owned table-cohort verification**: strip model-authored code stamps
   (``strip_model_code_owned_phenotype_sources``) and verify any model-claimed
   table ``affected == carriers`` (``count_type`` ``case`` / ``proband_count``)
   sharing the carrier column and quote against
   ``pipeline.table_cohort_phenotype.classify_table_cohort``.  If the code
   classifier refuses the table (e.g. referral/association catalogue), demote
   the unverified ``case`` label so ``phenotype_count_guard`` withholds
   undocumented diagnoses with explicit rule attribution.
5. **Canonical SQLite migration + VF + Somatic + Trust Gate**: write standard
   ``{gene}_PMID_{pmid}.json`` files, migrate idempotently into SQLite, enrich
   with VariantFeatures (when available), run ``step_somatic_check`` and
   ``step_trust_gate``, and project both pre-trust and post-trust rows through
   ``db_to_predictions.rows_for_gene``.
"""

from __future__ import annotations

import hashlib
import json
import re
import sqlite3
import unicodedata
from collections import defaultdict
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

from harvesting.migrate_to_sqlite import (
    CDNA_NOTATION_RE,
    STRUCTURAL_ONLY_VARIANT_CLASS_VALUES,
    create_database_schema,
    migrate_extraction_directory,
    phenotype_evidence_digest,
)
from pipeline.clinical_row_carrier import (
    ClinicalRowIndex,
    is_nonclinical_study,
    is_review_meta_paper,
)
from pipeline.count_provenance import (
    PATIENT_ROW_PHENOTYPE_SOURCE,
    TABLE_COHORT_PHENOTYPE_SOURCE,
    strip_model_code_owned_phenotype_sources,
)
from pipeline.extraction import _EXTERNAL_VARIANT_ORIGIN_RE, _PRESENT_STUDY_CAPTION
from pipeline.reference_validation import load_reference_protein
from pipeline.steps import (
    _apply_nonhuman_clinical_count_guard,
    _apply_phenotype_count_guard,
)
from pipeline.table_cohort_phenotype import (
    METHOD as TABLE_COHORT_METHOD,
    _resolve_caption,
    classify_table_cohort,
    paper_context,
    table_cohort_phenotype_enabled,
    title_ascertainment_tier_enabled,
)
from pipeline.target_gene_specificity import apply_target_gene_specificity
from pipeline.whole_paper_phenotypes import (
    PacketPhenotypes,
    primary_unaffected_supported,
    validate_context,
)
from utils.legacy_notation import normalize_legacy_notation, protein_legacy_label
from utils.protein_notation import is_supported_protein_notation
from utils.structural_alleles import (
    _AA3_TO_1,
    _unique_peptide_span,
    protein_range_key,
)
from utils.variant_normalizer import structural_variant_identity

STUDY_DESIGN_VALUES = frozenset(
    {
        "case_report",
        "case_series",
        "case_control",
        "cohort_population",
        "cohort_biobank",
        "family_segregation",
        "functional_invitro",
        "gwas",
        "review_meta",
        "other",
    }
)
ASCERTAINMENT_VALUES = frozenset(
    {
        "proband_referral",
        "population_screening",
        "biobank",
        "family_cascade",
        "unknown",
    }
)
DORMANT_V1_TRUST_RULES = (
    "study_type_mismatch",
    "implied_unaffected_zero",
    "population_count_study_floor",
)

_COUNT_FIELDS = ("carriers", "affected", "unaffected", "uncertain")
_TABLE_LOCATOR_RE = re.compile(
    r"\b((?:(?:supplementa\w+|supp\.?|online)\s+)?e?table\s+[a-z]?\d+[a-z]?)\b",
    re.IGNORECASE,
)
_TABLE_HINT_RE = re.compile(
    r"\b(?:e?table\s+[a-z]?\d|supplementa\w+\s+table|supp\.?\s*table)\b",
    re.IGNORECASE,
)
_PRESENT_STUDY_RE = re.compile(_PRESENT_STUDY_CAPTION, re.IGNORECASE)
_TRANSCRIPT_PREFIX_RE = re.compile(
    r"^(?:(?:NM|NP|NC|NG)_[0-9A-Za-z.]+|(?:ENST|ENSP|ENSG)[0-9A-Za-z.]+):"
)
_SLASH_FS_RE = re.compile(
    r"^(?P<prefix>p\.)?(?P<ref>[A-Z][a-z]{2}|[A-Z])(?P<pos>\d{1,5})"
    r"(?P<alt>[A-Z][a-z]{2}|[A-Z])?fs/(?:X|\*)?(?P<stop>\d{1,4})(?:X|\*|Ter|aa)?$",
    re.IGNORECASE,
)
# The 2009 long-QT compendium writes a frameshift as ``F36fs+247X``: the same
# grammar as the slash form, with the count of codons to the stop after a plus.
_PLUS_FS_RE = re.compile(
    r"^(?P<prefix>p\.)?(?P<ref>[A-Z][a-z]{2}|[A-Z])(?P<pos>\d{1,5})"
    r"(?P<alt>[A-Z][a-z]{2}|[A-Z])?fs\+(?P<stop>\d{1,4})(?:X|\*|Ter)?$",
    re.IGNORECASE,
)
# ``p.Glu346stop``: a stop spelled as a word.  The scorer and the trust gate
# read ``Ter`` / ``*``.
_STOP_WORD_RE = re.compile(
    r"^(?:[pP]\.)?(?P<ref>[A-Z][a-z]{2}|[A-Z])(?P<pos>\d{1,5})(?i:stop)$"
)
_PREFIX_FS_RE = re.compile(
    r"^fs(?P<ref>[A-Z][a-z]{2}|[A-Z])(?P<pos>\d{1,5})(?:/(?P<stop>\d{1,4})(?:aa)?)?$",
    re.IGNORECASE,
)
_NUM_BEFORE_X_FS_RE = re.compile(
    r"^(?P<prefix>p\.)?(?P<ref>[A-Z][a-z]{2}|[A-Z])(?P<pos>\d{1,5})"
    r"(?P<alt>[A-Z][a-z]{2}|[A-Z])?fs(?P<stop>\d{1,4})(?:X|\*|Ter)$",
    re.IGNORECASE,
)
_FS_STAR_Q_RE = re.compile(
    r"^(?P<head>(?:p\.)?(?:[A-Z][a-z]{2}|[A-Z])\d{1,5}(?:[A-Z][a-z]{2}|[A-Z])?fs)\*\?$",
    re.IGNORECASE,
)
_GENOMIC_OR_RS_RE = re.compile(
    r"^(?:rs\d{3,}|(?:chr)?(?:[1-9]|1\d|2[0-2]|X|Y|M|MT)[:\s]\d+.*|g\.\d+.*)$",
    re.IGNORECASE,
)
_CASE_CLAIM_TYPES = frozenset({"case", "proband_count", "case_series", "table_cohort"})
_CONTROL_CLAIM_TYPES = frozenset({"control", "unaffected_control"})
_FAMILY_COUNT_HINTS = frozenset(
    {
        "family_count",
        "families",
        "family",
        "kindred",
        "kindreds",
        "pedigree",
        "pedigrees",
    }
)
_DENOM_COUNT_HINTS = frozenset(
    {"cohort_total", "screened_n", "study_total", "total", "denominator"}
)
_EXPLICIT_CASE_COLUMN_RE = re.compile(
    r"\b(?:affected|symptomatic|cases?|lqts?\d*|brugada|brs\d?|cpvt\d?|hcm|dcm|arvc)\b",
    re.IGNORECASE,
)
_GENERIC_PATIENT_COLUMN_RE = re.compile(
    r"^(?:no\.?\s*of\s+|number\s+of\s+|#\s*)?"
    r"(?:patients?|probands?|carriers?|individuals?|subjects?|persons?|n|total|count)s?$",
    re.IGNORECASE,
)
# --- Reader-lane table-cohort projection ------------------------------------ #
# The reader prompt tells the model that code owns the case-table projection,
# so a careful reader leaves ``affected`` null on a table that lists one people
# count per variant.  The lane below is that code: it reuses the classifier the
# deterministic table parser uses (``classify_table_cohort``) and adds refusals
# that only the reader path needs, because here the sibling column headers are
# not available and the caption is often an unresolved bare label.
_PROJECTION_CARRIER_TYPES = frozenset({"per_variant_carrier", "proband_count"})
_PROJECTION_BLOCKING_DESIGNS = frozenset(
    {
        "family_segregation",
        "cohort_population",
        "cohort_biobank",
        "functional_invitro",
        "gwas",
        "review_meta",
    }
)
_PROJECTION_BLOCKING_ASCERTAINMENT = frozenset(
    {"family_cascade", "population_screening", "biobank"}
)
# The reader's own description of who was enrolled.  Each term names a cohort
# whose counted people are not all diagnosed cases: relatives and cascade
# testing, genotype-defined registries and carrier cohorts, decedents, and
# unselected sequencing.  A count of such people is a carrier count.
_PROJECTION_STUDY_VETO_RE = re.compile(
    r"\b(?:famil(?:y|ies)[- ](?:based|follow[- ]?up|testing|screening|members?|"
    r"cascade|stud(?:y|ies)|segregation|linkage)|pedigrees?|kindreds?|"
    r"segregation|cascade|relatives|registr(?:y|ies)|carriers?|"
    r"genotype[- ]positive|mutation[- ]positive|"
    r"(?:genetically|molecularly)\s+(?:confirmed|defined|proven)|"
    r"post-?mortem|autops\w*|decedents?|stillbirths?|sids|"
    r"(?:f(?:o)?etal|sudden(?:\s+\w+){0,2})\s+deaths?|"
    r"population[- ]based|general\s+population|biobank|"
    r"exomes?|genome[- ]wide|gwas)\b",
    re.IGNORECASE,
)
# "Case number", "Patient ID": the noun comes first, so the cell identifies a
# person.  "No. of cases" puts the count word first and is a count.
_IDENTIFIER_COLUMN_RE = re.compile(
    r"^\s*(?:case|patient|proband|subject|individual|family|pedigree|sample)s?"
    r"\s*(?:numbers?|no\.?|nr\.?|ids?|#|codes?)(?![A-Za-z])",
    re.IGNORECASE,
)


def reader_projection_study_veto(
    result: Mapping[str, Any],
    study_design: Optional[str],
    ascertainment: Optional[str],
) -> Optional[str]:
    """Why this paper's reader description rules out a case-table projection.

    Returns ``None`` when nothing in the reader's own study metadata says the
    counted people include relatives, carriers ascertained by genotype,
    decedents or unselected sequencing subjects.
    """
    if study_design in _PROJECTION_BLOCKING_DESIGNS:
        return f"study_design:{study_design}"
    if ascertainment in _PROJECTION_BLOCKING_ASCERTAINMENT:
        return f"ascertainment:{ascertainment}"
    study_type = str(result.get("study_type") or "")
    hit = _PROJECTION_STUDY_VETO_RE.search(study_type)
    if hit:
        token = re.sub(r"\s+", " ", hit.group(0).strip().lower())
        return f"study_type:{token}"
    return None


def _tables_with_phenotype_split(variants: Sequence[Any]) -> set[str]:
    """Table labels where the reader read a phenotype split on at least one row.

    A table that prints unaffected or uncertain carriers, or fewer affected
    than carriers, for any variant is a phenotype table.  Its other rows must
    be read, not projected.
    """
    labels: set[str] = set()
    for row in variants:
        if not isinstance(row, Mapping):
            continue
        car = _coerce_nonneg_int(row.get("carriers"))
        aff = _coerce_nonneg_int(row.get("affected"))
        una = _coerce_nonneg_int(row.get("unaffected"))
        unc = _coerce_nonneg_int(row.get("uncertain"))
        split = (
            bool(una)
            or bool(unc)
            or (aff is not None and car is not None and aff < car)
        )
        if not split:
            continue
        evidence = row.get("count_evidence")
        locators = [_format_locator(row.get("source_location"))]
        if isinstance(evidence, Mapping):
            for proof in evidence.values():
                if isinstance(proof, Mapping):
                    locators.append(_format_locator(proof.get("locator")))
        for locator in locators:
            label = _extract_table_label(locator)
            if label:
                labels.add(label.casefold())
    return labels


_STRUCTURAL_CANONICAL_RE = re.compile(r"^(del|dup):(?:exon\d+(?:-\d+)?|wholegene)$")
_GENE_COLON_PREFIX_RE = re.compile(r"^(?P<gene>[A-Z][A-Z0-9]{1,11}):(?P<rest>.+)$")
_DELTA_PEPTIDE_AA1_RE = re.compile(
    r"^(?:(?i:delta|del)|Δ|∆)\s*-?\s*(?P<pep>[ACDEFGHIKLMNPQRSTVWY]{3,12})$"
)
_DELTA_PEPTIDE_AA3_RE = re.compile(
    r"^(?:(?i:delta|del)|Δ|∆)\s*-?\s*"
    r"(?P<pep>(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val){3,12})$"
)
_RESIDUE_TOKEN_PAT = (
    r"(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|"
    r"[ACDEFGHIKLMNPQRSTVWY])\d{1,5}"
)
_HYPHEN_MULTI_RESIDUE_INDEL_RE = re.compile(
    rf"^(?:p\.)?(?P<chain>{_RESIDUE_TOKEN_PAT}(?:-{_RESIDUE_TOKEN_PAT}){{1,11}})(?P<op>del|dup)$"
)


_MARKDOWN_ESCAPE_RE = re.compile(r"\\([*_><\[\]()~`|\\-])")
_QUOTE_DASH_RE = re.compile(r"[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]")
_QUOTE_WORD_STOP = frozenset(
    {
        "the",
        "and",
        "for",
        "with",
        "was",
        "were",
        "that",
        "this",
        "from",
        "into",
        "have",
        "has",
        "had",
        "not",
        "are",
        "but",
        "all",
        "one",
        "two",
        "our",
    }
)


def normalize_for_quote_match(text: str) -> str:
    """Compare quotes and packets without table pipes, Markdown escapes, or layout whitespace."""
    cleaned = unicodedata.normalize("NFKC", text).replace("…", "...")
    cleaned = _QUOTE_DASH_RE.sub("-", cleaned)
    cleaned = (
        cleaned.replace("\u2192", ">")
        .replace("\u21d2", ">")
        .replace("->", ">")
        .replace("\u2206", "Δ")
        .replace("\u2217", "*")
        .replace("\u204e", "*")
    )
    cleaned = _MARKDOWN_ESCAPE_RE.sub(r"\1", cleaned)
    return re.sub(r"[\s|]+", " ", cleaned).strip().lower()


def quoted_in_packet(quote: str, normalized_packet: str) -> bool:
    """Return True when ``quote`` appears verbatim (or via ``...`` spans) in packet."""
    wanted = normalize_for_quote_match(quote)
    if not wanted:
        return False
    if wanted in normalized_packet:
        return True
    raw_parts = [p.strip() for p in re.split(r"\.\.\.|\[\.\.\.\]", wanted) if p.strip()]
    parts_8 = [p for p in raw_parts if len(p) >= 8]
    if len(parts_8) >= 2 and all(p in normalized_packet for p in parts_8):
        return True
    # Short ellipsis segments (e.g. "p7 | M/0 | ... | c.14301C>G | p.L4767L"):
    # allow segments >= 4 chars when at least one segment is >= 8 chars and all
    # segments appear verbatim in the packet.
    parts_4 = [p for p in raw_parts if len(p) >= 4]
    if (
        len(parts_4) >= 2
        and any(len(p) >= 8 for p in parts_4)
        and all(p in normalized_packet for p in parts_4)
    ):
        return True
    # Multiple non-adjacent pipe-table rows quoted on separate lines (e.g.
    # summing a variant's rows across two lines of a Markdown table): accept
    # only when every non-empty line is a full pipe row present verbatim.
    if "\n" in quote:
        raw_lines = [ln.strip() for ln in quote.splitlines() if ln.strip()]
        if len(raw_lines) >= 2 and all(
            ln.startswith("|") and ln.endswith("|") for ln in raw_lines
        ):
            norm_lines = [normalize_for_quote_match(ln) for ln in raw_lines]
            if all(len(nl) >= 12 and nl in normalized_packet for nl in norm_lines):
                return True
    return False


def _extract_identity_anchors(
    quote: str, row: Optional[Mapping[str, Any]] = None
) -> list[str]:
    """Return concrete, non-generic variant identity tokens to anchor PDF grounding."""
    anchors: list[str] = []
    seen: set[str] = set()

    def _add(tok: str) -> None:
        norm = normalize_for_quote_match(tok)
        if not norm or len(norm) < 3 or norm in seen:
            return
        # Require at least one digit or explicit delta/exon/ivs/fs/del/dup/ins marker.
        if not (
            any(ch.isdigit() for ch in norm)
            or any(k in norm for k in ("del", "dup", "ins", "ivs", "exon", "kpq"))
        ):
            return
        seen.add(norm)
        anchors.append(norm)

    if isinstance(row, Mapping):
        for key in ("source_notation", "variant", "protein_notation", "cdna_notation"):
            val = row.get(key)
            if isinstance(val, str) and val.strip():
                _add(val.strip())
                # Also add prefix-stripped token (e.g. p.Arg863Ter -> r863x handled from quote below)
                for sub in re.split(r"[\s;,/()]+", val.strip()):
                    if len(sub) >= 4:
                        _add(sub)
    # Extract digit-bearing variant-like tokens directly from the quote itself.
    for tok in re.findall(r"[A-Za-z0-9_.*+>/-]{3,}", quote):
        if any(ch.isdigit() for ch in tok) and any(ch.isalpha() for ch in tok):
            _add(tok)
    for tok in re.findall(r"\b[A-Za-z]{1,3}\d{2,5}[A-Za-z0-9*+/=-]*\b", quote):
        _add(tok)
    for tok in re.findall(r"\b\d{1,2},\d{3}\b|\b\d{3,5}\b", quote):
        _add(tok)
    # Sort longest/most-specific anchors first so we don't anchor on bare numbers first.
    anchors.sort(key=lambda s: (any(c.isalpha() for c in s), len(s)), reverse=True)
    return anchors[:12]


def _word_matches_in_window(
    word: str, window: str, pos: int, *, max_gap: Optional[int] = None
) -> int:
    """Return earliest end index in ``window`` if ``word`` matches at or after ``pos``, else -1.

    Supports PDF two-column line-break hyphenation (``mu- ... tation`` matching
    ``mutation``) strictly within a short gap (<= 180 chars) so adjacent-column
    interleaving does not break true verbatim sentences, and caps per-step jump
    distance via ``max_gap`` so a later repeat of a word never skips the rest
    of the sentence.
    """
    limit = len(window) if max_gap is None else min(len(window), pos + max_gap)
    best_end: Optional[int] = None

    idx = window.find(word, pos, limit)
    if idx >= 0:
        best_end = idx + len(word)

    # Also tolerate whitespace differences around punctuation inside variant tokens
    # (e.g. "p.k638del" vs "p. k638del" or "c.3251delc" vs "c. 3251delc").
    if best_end is None and ("." in word or "+" in word or "-" in word or ">" in word):
        spaced_pat = "".join(
            (r"\s*" + re.escape(ch) + r"\s*") if ch in ".+>/-" else re.escape(ch)
            for ch in word
        )
        m = re.search(spaced_pat, window[pos:limit])
        if m:
            best_end = pos + m.end()

    # Hyphenated word split across interleaved PDF columns (e.g. "mu- ... tation").
    if len(word) >= 6 and word.isalpha():
        for split_at in range(2, len(word) - 2):
            prefix = word[:split_at] + "-"
            suffix = word[split_at:]
            p_idx = window.find(prefix, pos, limit)
            if p_idx >= 0:
                s_idx = window.find(
                    suffix,
                    p_idx + len(prefix),
                    min(len(window), p_idx + len(prefix) + 180),
                )
                if s_idx >= 0:
                    cand_end = s_idx + len(suffix)
                    if best_end is None or cand_end < best_end:
                        best_end = cand_end

    return best_end if best_end is not None else -1


def identity_quoted_in_packet(
    quote: str,
    normalized_packet: str,
    row: Optional[Mapping[str, Any]] = None,
) -> bool:
    """Disciplined identity-only grounding check for whole-paper rows.

    Accepts:
      1. Exact verbatim / ellipsis / multi-line pipe match (``quoted_in_packet``).
      2. Column-major or slightly-edited pipe-table rows when a concrete
         variant anchor cell appears verbatim in ``normalized_packet`` and
         >=75% of all non-separator cells appear verbatim inside a local table
         window (<= 3500 chars) around that anchor.
      3. Two-column PDF interleaved prose when a concrete variant anchor
         appears verbatim in ``normalized_packet`` and >=80% of content words
         (including all variant-like tokens) appear in sequential order within
         a tight local window around that anchor (allowing PDF line-break
         hyphenation across the interleaved column).

    NEVER used for numeric count grounding, which remains strictly verbatim via
    ``quoted_in_packet``.
    """
    if quoted_in_packet(quote, normalized_packet):
        return True
    wanted = normalize_for_quote_match(quote)
    if not wanted or len(wanted) < 4:
        return False

    anchors = _extract_identity_anchors(quote, row)
    if not anchors:
        return False

    # Find candidate anchor positions in normalized_packet (cap occurrences to stay O(1)).
    anchor_hits: list[tuple[str, int]] = []
    for anc in anchors:
        # Also test spaced punctuation version (e.g. "p.k638del" -> "p. k638del").
        search_forms = [anc]
        if "p." in anc:
            search_forms.append(anc.replace("p.", "p. "))
        if "c." in anc:
            search_forms.append(anc.replace("c.", "c. "))
        for form in search_forms:
            start = 0
            found_for_form = 0
            while found_for_form < 8:
                idx = normalized_packet.find(form, start)
                if idx < 0:
                    break
                anchor_hits.append((form, idx))
                start = idx + max(1, len(form))
                found_for_form += 1
        if len(anchor_hits) >= 24:
            break

    if not anchor_hits:
        return False

    # Case 2: Pipe-table row (e.g. column-major PDF table serialization or
    # single-cell prediction mismatch on a long Markdown table row).
    if "|" in quote:
        raw_cells = [normalize_for_quote_match(c) for c in re.split(r"[|\n]+", quote)]
        cells = [
            c
            for c in raw_cells
            if c and not re.fullmatch(r"[-–—:.\s]+", c) and c != "..."
        ]
        if len(cells) >= 2:
            for anc, hit_idx in anchor_hits:
                win_start = max(0, hit_idx - 1500)
                win_end = min(len(normalized_packet), hit_idx + 2500)
                win = normalized_packet[win_start:win_end]
                matched = sum(1 for c in cells if c in win)
                # Require 100% match on small 2-3 cell rows, >=75% on wider rows.
                needed = (
                    len(cells)
                    if len(cells) <= 3
                    else max(3, int(len(cells) * 0.75 + 0.999))
                )
                if matched >= needed:
                    return True

    # Case 3: PDF two-column interleaved prose (or prose split by a table/header).
    # De-hyphenate the quote itself and tokenize into content words.
    q_clean = re.sub(r"([a-z])-\s+([a-z])", r"\1\2", wanted)
    tokens = [
        t
        for t in re.findall(r"[a-z0-9][a-z0-9_.*+>/,-]*[a-z0-9*]|[a-z0-9]{2,}", q_clean)
        if len(t) >= 3 or any(ch.isdigit() for ch in t)
    ]
    content_tokens = [t for t in tokens if t not in _QUOTE_WORD_STOP]
    if len(content_tokens) < 3:
        return False

    window_radius = max(900, 4 * len(wanted))
    for anc, hit_idx in anchor_hits:
        win_start = max(0, hit_idx - window_radius)
        win_end = min(len(normalized_packet), hit_idx + window_radius)
        win = normalized_packet[win_start:win_end]
        cursor = 0
        matched_count = 0
        for tok in content_tokens:
            step_gap = None if matched_count == 0 else 280
            nxt = _word_matches_in_window(tok, win, cursor, max_gap=step_gap)
            if nxt >= 0:
                matched_count += 1
                cursor = nxt
        ratio = matched_count / len(content_tokens)
        if matched_count >= 4 and ratio >= 0.80:
            return True
        # Handle short 3-4 content-word phrases where 100% match sequentially.
        if len(content_tokens) <= 4 and matched_count == len(content_tokens):
            return True

    return False


def _format_locator(value: Any) -> str:
    if isinstance(value, str):
        return value.strip()
    if isinstance(value, dict):
        parts = [
            f"{k}={v}"
            for k, v in value.items()
            if isinstance(v, (str, int, float)) and str(v).strip()
        ]
        return ", ".join(parts)
    return str(value or "").strip()


def _extract_title_from_packet(source_text: str) -> Optional[str]:
    for line in source_text[:4000].splitlines()[:25]:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#"):
            candidate = stripped.lstrip("#").strip()
            if len(candidate) >= 12 and candidate.lower() not in {
                "abstract",
                "introduction",
                "full text",
            }:
                return candidate
        elif len(stripped) >= 20 and not stripped.startswith(("PMID", "DOI", "---")):
            return stripped
    return None


def _clean_notation_token(raw: Any) -> str:
    text = str(raw or "").strip()
    if not text or text.lower() in {"none", "null", "n/a", "na", "unknown", "-"}:
        return ""
    text = (
        text.replace("\u2192", ">")
        .replace("\u21d2", ">")
        .replace("->", ">")
        .replace("\u2212", "-")
        .replace("\u2010", "-")
        .replace("\u2011", "-")
        .replace("\u2012", "-")
        .replace("\u2013", "-")
        .replace("\u2014", "-")
        .replace("\u2015", "-")
        .replace("\u2206", "Δ")
        .replace("\u2217", "*")
        .strip()
    )
    # Preserve low asterisk immediately after a digit as a stop codon; strip as footnote elsewhere.
    text = re.sub(r"(?<=\d)⁎", "*", text)
    text = text.replace("⁎", "")
    # PDF Symbol-font OCR of '+' in IVS splice coordinates (e.g. "IVS13 \x87 1G > A").
    text = re.sub(r"(?i)(IVS\s*\d+\s*)[\x87‡](\s*\d+)", r"\1+\2", text)
    text = re.sub(r"(,\s*)[\x87‡](\s*\d+(?:del|dup|ins))", r"\1+\2", text, flags=re.I)
    text = _TRANSCRIPT_PREFIX_RE.sub("", text).strip()
    return text


_MISSING_DOT_P_AA3_RE = re.compile(
    r"^p((?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Ter|Stop)\d{1,5}.*)$"
)
_PREFIX_DEL_SINGLE_RE = re.compile(
    r"^(?:p\.)?(?:Δ|∆|delta|del)\s*-?\s*(?P<ref>Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|[ACDEFGHIKLMNPQRSTVWY])(?P<pos>\d{1,5})$",
    re.IGNORECASE,
)
_POS_FIRST_DEL_PROTEIN_RE = re.compile(
    r"^(?P<p>p\.)?(?P<pos>\d{1,5})del(?P<ref>Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|[ACDEFGHIKLMNPQRSTVWY])$",
    re.IGNORECASE,
)
_RANGE_DEL_COUNT_RE = re.compile(
    r"^(?:p\.)?(?P<r1>Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|[ACDEFGHIKLMNPQRSTVWY])(?P<p1>\d{1,5})"
    r"[_-](?P<r2>Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|[ACDEFGHIKLMNPQRSTVWY])(?P<p2>\d{1,5})"
    r"-?(?P<op>del|dup)(?P<cnt>\d+)$",
    re.IGNORECASE,
)
_PROTEIN_SPLICE_SLASH_RE = re.compile(
    r"^(?:(?:sp|spl|splice)/(?P<r1>[A-Z])(?P<p1>\d{1,5})(?P=r1)?"
    r"|(?P<r2>[A-Z])(?P<p2>\d{1,5})(?P=r2)?/(?:sp|spl|splice))$",
    re.IGNORECASE,
)


def _normalize_protein_candidate(raw: str) -> Optional[str]:
    compact = re.sub(r"\s+", "", raw)
    if not compact:
        return None
    # Missing dot after lowercase "p" before a 3-letter amino acid:
    # e.g. "pGly1031fs*27" -> "p.Gly1031fs*27", "pArg43*" -> "p.Arg43*".
    m_nodot = _MISSING_DOT_P_AA3_RE.fullmatch(compact)
    if m_nodot:
        compact = f"p.{m_nodot.group(1)}"
    predicted = re.fullmatch(r"p\.\((.+)\)", compact, re.IGNORECASE)
    if predicted:
        compact = f"p.{predicted.group(1)}"
    # Prefix deletion / delta single residue: p.delPhe1617, ΔE1784, delF340.
    m_pdel = _PREFIX_DEL_SINGLE_RE.fullmatch(compact)
    if m_pdel:
        compact = f"p.{m_pdel.group('ref')}{m_pdel.group('pos')}del"
    # Position-first protein deletion: p.340delF or 277delS (strictly require
    # explicit "p." prefix OR a non-nucleotide residue letter so cDNA "453delC",
    # "1382delA", "643delG" are NEVER mistaken for protein deletions).
    m_posdel = _POS_FIRST_DEL_PROTEIN_RE.fullmatch(compact)
    if m_posdel:
        ref = m_posdel.group("ref")
        if (
            m_posdel.group("p")
            or len(ref) == 3
            or ref.upper() not in {"A", "C", "G", "T"}
        ):
            compact = f"p.{ref}{m_posdel.group('pos')}del"
    # Protein range del/dup with explicit residue count: N57_G91del35, p.Asn57_Gly91-del35.
    m_rcnt = _RANGE_DEL_COUNT_RE.fullmatch(compact)
    if m_rcnt:
        p1, p2, cnt = (
            int(m_rcnt.group("p1")),
            int(m_rcnt.group("p2")),
            int(m_rcnt.group("cnt")),
        )
        if p1 <= p2 and (p2 - p1 + 1) == cnt:
            compact = f"p.{m_rcnt.group('r1')}{p1}_{m_rcnt.group('r2')}{p2}{m_rcnt.group('op').lower()}"
    # Legacy protein-splice slash forms: sp/A344A, A344/sp, A344A/splice -> p.A344sp.
    m_pspl = _PROTEIN_SPLICE_SLASH_RE.fullmatch(compact)
    if m_pspl:
        ref = (m_pspl.group("r1") or m_pspl.group("r2") or "").upper()
        pos = m_pspl.group("p1") or m_pspl.group("p2")
        compact = f"p.{ref}{pos}sp"
    slash_fs = _SLASH_FS_RE.fullmatch(compact)
    if slash_fs:
        prefix = slash_fs.group("prefix") or "p."
        alt = slash_fs.group("alt") or ""
        compact = f"{prefix}{slash_fs.group('ref')}{slash_fs.group('pos')}{alt}fs*{slash_fs.group('stop')}"
    plus_fs = _PLUS_FS_RE.fullmatch(compact)
    if plus_fs:
        prefix = plus_fs.group("prefix") or "p."
        alt = plus_fs.group("alt") or ""
        compact = f"{prefix}{plus_fs.group('ref')}{plus_fs.group('pos')}{alt}fs*{plus_fs.group('stop')}"
    stop_word = _STOP_WORD_RE.fullmatch(compact)
    if stop_word:
        ref = stop_word.group("ref")
        compact = f"p.{ref}{stop_word.group('pos')}{'Ter' if len(ref) == 3 else '*'}"
    prefix_fs = _PREFIX_FS_RE.fullmatch(compact)
    if prefix_fs:
        stop = prefix_fs.group("stop")
        suffix = f"fs*{stop}" if stop else "fs"
        compact = f"p.{prefix_fs.group('ref')}{prefix_fs.group('pos')}{suffix}"
    num_x_fs = _NUM_BEFORE_X_FS_RE.fullmatch(compact)
    if num_x_fs:
        prefix = num_x_fs.group("prefix") or "p."
        alt = num_x_fs.group("alt") or ""
        compact = f"{prefix}{num_x_fs.group('ref')}{num_x_fs.group('pos')}{alt}fs*{num_x_fs.group('stop')}"
    star_q = _FS_STAR_Q_RE.fullmatch(compact)
    if star_q:
        compact = f"{star_q.group('head')}*"
    hyphen_indel = _HYPHEN_MULTI_RESIDUE_INDEL_RE.fullmatch(compact)
    if hyphen_indel:
        parts = hyphen_indel.group("chain").split("-")
        parsed: list[tuple[str, int]] = []
        for piece in parts:
            m_pos = re.fullmatch(r"([A-Za-z]+)(\d{1,5})", piece)
            if not m_pos:
                parsed = []
                break
            parsed.append((m_pos.group(1), int(m_pos.group(2))))
        if len(parsed) >= 3 and all(
            parsed[i + 1][1] == parsed[i][1] + 1 for i in range(len(parsed) - 1)
        ):
            compact = (
                f"p.{parsed[0][0]}{parsed[0][1]}_{parsed[-1][0]}{parsed[-1][1]}"
                f"{hyphen_indel.group('op')}"
            )
        elif len(parsed) == 2 and parsed[0][1] < parsed[1][1] <= parsed[0][1] + 100:
            compact = (
                f"p.{parsed[0][0]}{parsed[0][1]}_{parsed[1][0]}{parsed[1][1]}"
                f"{hyphen_indel.group('op')}"
            )
    if is_supported_protein_notation(compact):
        return compact
    if not compact.lower().startswith("p.") and is_supported_protein_notation(
        f"p.{compact}"
    ):
        return f"p.{compact}"
    return None


def _normalize_cdna_candidate(raw: str) -> Optional[str]:
    compact = re.sub(r"\s+", "", raw)
    if not compact:
        return None
    # Handle c.(...) predicted wrapper if emitted.
    predicted = re.fullmatch(r"c\.\((.+)\)", compact, re.IGNORECASE)
    if predicted:
        compact = f"c.{predicted.group(1)}"
    # Normalize IVS as/ds donor/acceptor shorthands & slash alleles:
    # IVS2as-24C>T -> IVS2-24C>T, IVS24ds28C>T -> IVS24+28C>T, IVS9-28A/G -> IVS9-28A>G.
    m_ivs = re.fullmatch(
        r"(?:c\.)?IVS(\d+)(as|ds)?([+-])?(\d+)"
        r"([ACGT](?:>|/)[ACGT]|(?:del|dup|ins)[ACGT0-9]*(?:ins[ACGT]+)?)",
        compact,
        re.IGNORECASE,
    )
    if m_ivs:
        n, site, sign, off, chg = m_ivs.groups()
        if not sign and site:
            sign = "-" if site.lower() == "as" else "+"
        if sign:
            chg_norm = chg.replace("/", ">")
            compact = f"IVS{n}{sign}{off}{chg_norm}"
    # Base-first intronic splice SNV: T1945+6C -> c.1945+6T>C (unambiguously intronic).
    m_bf_splice = re.fullmatch(r"([ACGT])(\d+[+-]\d+)([ACGT])", compact, re.IGNORECASE)
    if m_bf_splice:
        compact = (
            f"c.{m_bf_splice.group(2)}"
            f"{m_bf_splice.group(1).upper()}>{m_bf_splice.group(3).upper()}"
        )
    # Unambiguous multi-base coding hyphen range (e.g. c.3005-3012delCCAGCTGG,
    # c.2184-2186delACT, c.1017-1019delCTT) where explicit bases match range length.
    m_hr = re.fullmatch(
        r"(c\.)(\d+)-(\d+)(del|dup|ins)([ACGT]+)", compact, re.IGNORECASE
    )
    if m_hr:
        s_i, e_i = int(m_hr.group(2)), int(m_hr.group(3))
        op_l, bases = m_hr.group(4).lower(), m_hr.group(5)
        if e_i == s_i + 1 or (
            e_i > s_i and op_l in {"del", "dup"} and (e_i - s_i + 1) == len(bases)
        ):
            compact = f"{m_hr.group(1)}{s_i}_{e_i}{op_l}{bases}"
    if CDNA_NOTATION_RE.fullmatch(compact):
        return compact
    # Accept bare cDNA substitution like 1744C>T -> c.1744C>T when clearly nucleotide.
    if re.fullmatch(r"\d+(?:[+-]\d+)?[ACGT]>[ACGT]", compact, re.IGNORECASE):
        prefixed = f"c.{compact}"
        if CDNA_NOTATION_RE.fullmatch(prefixed):
            return prefixed
    return None


_EXON_TAIL_OP_RE = re.compile(
    r"\bex(?:ons?)?\s*(\d+(?:\s*(?:[-–—_]|to|through)\s*(?:ex(?:ons?)?\s*)?\d+)?)\s*_?\s*"
    r"(?!ivs\b)(deletion|duplication|del|dup)\b",
    re.IGNORECASE,
)
_EXON_HEAD_OP_RE = re.compile(
    r"\b(deletion|duplication|del|dup)(?:\s*\(\s*|\s+(?:(?:of|involving|encompassing|spanning(?:\s+from)?)\s+)?(?:(?:the\s+)?[A-Za-z0-9'-]+\s+){0,3})"
    r"ex(?:ons?)?\s*(\d+(?:\s*(?:[-–—_]|to|through)\s*(?:ex(?:ons?)?\s*)?\d+)?)\s*\)?",
    re.IGNORECASE,
)


def _canonicalize_structural_phrase(cand: str, gene: str = "") -> str:
    from utils.structural_alleles import (
        parse_cdna_exon_span,
        parse_exon_event,
        parse_whole_gene_event,
    )

    stripped = cand.strip()
    if len(stripped) > 220:
        return cand
    ev = parse_exon_event(stripped)
    if ev:
        op, first, last = ev
        op_word = "deletion" if op == "del" else "duplication"
        return (
            f"{op_word} of exons {first}-{last}"
            if first != last
            else f"{op_word} of exon {first}"
        )
    if gene:
        cdna_ev = parse_cdna_exon_span(stripped, gene)
        if cdna_ev:
            op, first, last = cdna_ev
            op_word = "deletion" if op == "del" else "duplication"
            return (
                f"{op_word} of exons {first}-{last}"
                if first != last
                else f"{op_word} of exon {first}"
            )
    wg = parse_whole_gene_event(stripped, gene)
    if wg:
        return (
            "whole-gene deletion" if wg.startswith("del") else "whole-gene duplication"
        )
    return cand


def _extract_structural(
    candidates: Sequence[str],
    gene: str = "",
) -> tuple[Optional[str], Optional[str]]:
    for cand in candidates:
        if not cand:
            continue
        canonical_phrase = _canonicalize_structural_phrase(cand, gene)
        identity = structural_variant_identity(canonical_phrase)
        match = _STRUCTURAL_CANONICAL_RE.fullmatch(identity)
        if not match:
            continue
        op = match.group(1)
        if "wholegene" in identity:
            vclass = "large_deletion" if op == "del" else "large_duplication"
        else:
            vclass = "exon_deletion" if op == "del" else "exon_duplication"
        return vclass, canonical_phrase
    return None, None


_OCR_DELTA_CHAIN_RE = re.compile(
    r"^(?:[DA]|Δ|∆)(?P<chain>(?:[ACDEFGHIKLMNPQRSTVWY]\d{1,5}){2,12})$"
)
_OCR_DELTA_PEPTIDE_RE = re.compile(
    r"^(?P<ocr>[DA])(?P<pep>[ACDEFGHIKLMNPQRSTVWY]{3,8})(?:\s+(?:deletion|del))?$"
)


def _resolve_unique_delta_peptide(raw: str, gene: str) -> Optional[str]:
    """Resolve an isolated delta-peptide deletion (e.g. ``ΔKPQ``, PDF OCR ``DKPQ``/``AKPQ``) onto canonical protein HGVS.

    Fails closed unless the gene has a cached reference protein and the deleted
    peptide (3-12 residues) occurs at strictly one position in that sequence.
    """
    token = raw.strip()
    gene_upper = str(gene or "").strip().upper()
    if not token or not gene_upper:
        return None
    colon = _GENE_COLON_PREFIX_RE.fullmatch(token)
    if colon:
        if colon.group("gene").upper() != gene_upper:
            return None
        token = colon.group("rest").strip()
    elif token.upper().startswith(f"{gene_upper}-"):
        token = token[len(gene_upper) + 1 :].strip()
    elif token.upper().endswith(f"-{gene_upper}"):
        token = token[: -(len(gene_upper) + 1)].strip()

    sequence = load_reference_protein(gene_upper)
    if not sequence:
        return None

    # PDF Symbol-font OCR of Δ + explicit residue-position chain (e.g. AK1505P1506Q1507):
    # verify consecutive positions AND exact reference residue match at every site.
    m_chain = _OCR_DELTA_CHAIN_RE.fullmatch(token)
    if m_chain:
        pairs = [
            (aa, int(pos))
            for aa, pos in re.findall(
                r"([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})", m_chain.group("chain")
            )
        ]
        if (
            len(pairs) >= 2
            and all(pairs[i + 1][1] == pairs[i][1] + 1 for i in range(len(pairs) - 1))
            and all(
                1 <= pos <= len(sequence) and sequence[pos - 1] == aa
                for aa, pos in pairs
            )
        ):
            resolved = f"p.{protein_range_key(sequence, pairs[0][1], pairs[-1][1])}"
            return resolved if is_supported_protein_notation(resolved) else None

    peptide: Optional[str] = None
    m1 = _DELTA_PEPTIDE_AA1_RE.fullmatch(token)
    if m1:
        peptide = m1.group("pep")
    else:
        m3 = _DELTA_PEPTIDE_AA3_RE.fullmatch(token)
        if m3:
            residues = re.findall(r"[A-Z][a-z]{2}", m3.group("pep"))
            letters = [_AA3_TO_1.get(res.upper()) for res in residues]
            if letters and all(letters):
                peptide = "".join(letters)  # type: ignore[arg-type]
        else:
            # PDF Symbol-font OCR maps Greek Δ to 'D' or 'A' (e.g. DKPQ, AKPQ, AKPQ deletion).
            # Fail closed unless the full string (D/A + pep) is absent from the protein and
            # pep itself occurs strictly once in the target gene's canonical sequence.
            m_ocr = _OCR_DELTA_PEPTIDE_RE.fullmatch(token)
            if m_ocr:
                full_str = m_ocr.group("ocr") + m_ocr.group("pep")
                cand_pep = m_ocr.group("pep")
                if full_str not in sequence and _unique_peptide_span(
                    sequence, cand_pep
                ):
                    peptide = cand_pep

    if not peptide or len(peptide) < 3:
        return None
    span = _unique_peptide_span(sequence, peptide)
    if not span:
        return None
    resolved = f"p.{protein_range_key(sequence, *span)}"
    return resolved if is_supported_protein_notation(resolved) else None


_COREP_PAREN_RE = re.compile(
    r"\([^)]*\b(?:co-?reported|along\s+with|compound\s+het|in\s+(?:cis|trans)\s+with)\b[^)]*\)",
    re.IGNORECASE,
)


def _split_compound_tokens(text: str) -> list[str]:
    if not text:
        return []
    # Strip parenthetical co-reported partner notes (e.g. "intronic (family b,
    # co-reported with p.D1690N)") so a variant never steals a partner allele.
    scrubbed = _COREP_PAREN_RE.sub("", text).strip()
    if not scrubbed:
        return []
    tokens = [scrubbed]
    for piece in re.split(r"[\s;/,()]+", scrubbed):
        cleaned = _clean_notation_token(piece)
        if cleaned and cleaned not in tokens:
            tokens.append(cleaned)
    return tokens


def map_variant_notations(
    row: Mapping[str, Any], gene: str
) -> dict[str, Optional[str]]:
    """Map whole-paper row identity strings onto GVF's canonical notation slots.

    Preserves the verbatim ``source_notation`` while populating valid
    ``protein_notation``, ``cdna_notation``, structural fields, or strict
    legacy/genomic fallback so ``sanitize_variant_notation`` retains every
    source-backed identity without inventing unsupported HGVS.
    """
    raw_protein = _clean_notation_token(row.get("protein_notation"))
    raw_cdna = _clean_notation_token(row.get("cdna_notation"))
    raw_variant = _clean_notation_token(row.get("variant"))
    raw_source = _clean_notation_token(row.get("source_notation"))
    raw_aliases = [
        _clean_notation_token(a)
        for a in (row.get("aliases") or [])
        if isinstance(a, str) and _clean_notation_token(a)
    ]

    protein: Optional[str] = None
    cdna: Optional[str] = None
    genomic: Optional[str] = None
    legacy: Optional[str] = None
    variant_class: Optional[str] = None
    structural_description: Optional[str] = None

    # 1. Structural events (exon deletions/duplications, whole-gene CNVs).
    # Detect structural identity before scanning aliases for short 1-letter
    # protein tokens so an exon-deletion shorthand such as "E3D" ("exon 3
    # deletion") is never mistaken for missense p.Glu3Asp.
    structural_pool = [raw_variant, raw_source, raw_protein, raw_cdna, *raw_aliases]
    variant_class, structural_description = _extract_structural(
        structural_pool, gene=gene
    )
    exon_del_shorthand: Optional[str] = None
    if variant_class == "exon_deletion" and structural_description:
        m_ex = re.search(r"\bexon\s+(\d+)\b", structural_description, re.IGNORECASE)
        if m_ex:
            exon_del_shorthand = f"E{m_ex.group(1)}D"

    # 2. Try dedicated fields first, then compound variant/source/aliases.
    protein_pool = [raw_protein, raw_variant, raw_source, *raw_aliases]
    for item in protein_pool:
        for tok in _split_compound_tokens(item):
            if exon_del_shorthand and tok.upper() == exon_del_shorthand:
                continue
            cand = _normalize_protein_candidate(tok)
            if cand:
                protein = cand
                break
        if protein:
            break

    cdna_pool = [raw_cdna, raw_variant, raw_source, *raw_aliases]
    for item in cdna_pool:
        for tok in _split_compound_tokens(item):
            cand = _normalize_cdna_candidate(tok)
            if cand:
                cdna = cand
                break
        if cdna:
            break

    # 2b. Uniquely-located delta-peptide deletions (e.g. ``ΔKPQ`` / ``SCN5A:ΔKPQ``)
    # resolved against the gene's cached canonical reference protein. Fails closed
    # whenever the peptide is absent, non-unique, or prefixed by another gene.
    if not protein and not cdna and not structural_description:
        for item in (raw_protein, raw_variant, raw_source, *raw_aliases):
            if not item:
                continue
            cand = _resolve_unique_delta_peptide(item, gene)
            if cand:
                protein = cand
                break

    # 3. Genomic / rsID / strict legacy fallback when point/structural absent.
    if not protein and not cdna and not structural_description:
        for item in (raw_variant, raw_source, raw_cdna, raw_protein, *raw_aliases):
            if not item:
                continue
            leg = normalize_legacy_notation(item)
            if leg:
                legacy = leg
                break
            if _GENOMIC_OR_RS_RE.fullmatch(item):
                genomic = item
                break

    # 3b. A protein name was mapped, but the paper's nucleotide name is a bare
    # indel in the reader's cDNA field ("108insT" beside "F36fs+247X").  Keep
    # it as the strict legacy label, as step 3 does when it stands alone; the
    # loader gives it the c. prefix for genes whose literature omits it.
    if protein and not cdna and not structural_description and not legacy:
        bare_cdna = normalize_legacy_notation(raw_cdna) if raw_cdna else None
        if bare_cdna:
            legacy = bare_cdna

    # 4. Last-resort fallback: if a row still lacks any accepted slot (e.g. an
    # unusual intronic/legacy label like "IVS7-2A>G" or "1795insD" or "delKPQ"),
    # keep the verbatim token in genomic_position? No: db_to_predictions reads
    # protein/cdna/structural/legacy. Only populate legacy when no other field
    # exists, and preserve source_notation unconditionally.
    if not any((protein, cdna, structural_description, legacy, genomic)):
        fallback = raw_variant or raw_source or raw_cdna or raw_protein
        if fallback:
            # A protein-level label with no HGVS form: an amino-acid indel by
            # position ("1795insD") or a stop named by codon alone ("593stop",
            # KCNH2 11854117).  It is the paper's only spelling, so it is kept
            # in the slot the loader and the exporter both read; no residue is
            # filled in.
            legacy = protein_legacy_label(fallback)
            if not legacy:
                genomic = fallback

    source_notation = raw_source or raw_variant or raw_protein or raw_cdna or None
    return {
        "protein_notation": protein,
        "cdna_notation": cdna,
        "legacy_notation": legacy,
        "genomic_position": genomic,
        "variant_class": variant_class,
        "structural_description": structural_description,
        "source_notation": source_notation,
    }


def _normalize_count_type(raw: Any, column: str = "") -> str:
    text = re.sub(r"[\s-]+", "_", str(raw or "").strip().lower())
    col_lower = column.strip().lower()
    if text in _FAMILY_COUNT_HINTS or (
        not text and re.search(r"\bfamil(?:y|ies)|kindreds?|pedigrees?\b", col_lower)
    ):
        return "family_count"
    if text in _DENOM_COUNT_HINTS:
        return "cohort_total"
    if text in {
        "per_variant_carrier",
        "carrier",
        "carriers",
        "person",
        "persons",
        "patient",
        "patients",
        "individual",
        "individuals",
        "subject",
        "subjects",
        "alleles",
        "allele",
    }:
        return "per_variant_carrier"
    if text in _CASE_CLAIM_TYPES:
        return "proband_count" if text == "proband_count" else "case"
    if text in _CONTROL_CLAIM_TYPES:
        return text
    if text in {"derived_from_patient_rows", "closed_variant_partition", "unknown"}:
        return text
    if "family" in text or "kindred" in text or "pedigree" in text:
        return "family_count"
    if "control" in text or "unaffected" in text or "asymptomatic" in text:
        return "unaffected_control"
    if "case" in text or "affected" in text or "proband" in text:
        return "case"
    return "per_variant_carrier" if text else "unknown"


def _extract_table_label(locator: str) -> str:
    match = _TABLE_LOCATOR_RE.search(locator or "")
    return match.group(1).strip() if match else ""


def _is_external_db_origin(caption: str, quote: str) -> Optional[str]:
    for text in (caption, quote):
        if not text:
            continue
        if _PRESENT_STUDY_RE.search(text):
            continue
        match = _EXTERNAL_VARIANT_ORIGIN_RE.search(text)
        if match:
            return match.group(0)[:160]
    return None


def _coerce_nonneg_int(value: Any) -> Optional[int]:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, int) and value >= 0:
        return value
    return None


def _clean_enum(value: Any, allowed: frozenset[str]) -> Optional[str]:
    if not isinstance(value, str):
        return None
    norm = value.strip().lower()
    return norm if norm in allowed else None


_PHENOTYPE_GUARD_MAX_SOURCE_CHARS = 500_000


class _GroundedPhenotypeExtraction(dict):
    """A verified in-memory result. Its attestation is never read from model JSON."""

    def __init__(self, doc: dict):
        super().__init__(doc)
        self.phenotype_evidence_sha256 = phenotype_evidence_digest(doc)


def adapt_whole_paper_result(
    result: Mapping[str, Any],
    *,
    source_path: Path,
    source_bytes: Optional[bytes] = None,
    title: Optional[str] = None,
    disease: Optional[str] = None,
    verify_quotes: bool = True,
    require_count_evidence: bool = True,
    exclude_external_db: bool = True,
    exclude_review_meta: bool = True,
    resolve_clinical_rows: bool = True,
    scrub_unverified_case: bool = True,
    run_guards: bool = True,
    project_table_cohort: Optional[bool] = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Adapt one whole-paper JSON result into GVF's canonical extraction schema.

    ``project_table_cohort`` turns the reader-lane case-table projection on or
    off; ``None`` follows ``GVF_TABLE_COHORT_PHENOTYPE``, the switch that also
    governs the table parser's projection.

    Returns ``(gvf_extraction_dict, audit_dict)``.
    """
    gene = str(result.get("gene") or "").strip().upper()
    pmid = str(result.get("pmid") or "").strip()
    if not gene or not pmid:
        raise ValueError("Whole-paper result requires non-empty gene and pmid")

    raw_bytes = source_bytes if source_bytes is not None else source_path.read_bytes()
    live_sha = hashlib.sha256(raw_bytes).hexdigest()
    binding = result.get("request_binding") or {}
    bound_sha = binding.get("source_sha256")
    if bound_sha and bound_sha != live_sha:
        raise ValueError(
            f"PMID {pmid}: source digest mismatch (bound={bound_sha}, live={live_sha})"
        )

    source_text = raw_bytes.decode("utf-8-sig", errors="replace")
    normalized_packet = normalize_for_quote_match(source_text)
    phenotype_packet = (
        PacketPhenotypes(source_text) if binding.get("prompt_version") == "v3" else None
    )
    bound_target = binding.get("target_disease")
    if (
        phenotype_packet is not None
        and bound_target
        and disease
        and bound_target.casefold() != disease.casefold()
    ):
        raise ValueError(
            "Requested target disease conflicts with the bound phenotype endpoint"
        )
    if phenotype_packet is not None and bound_target:
        disease = bound_target
    paper_title = title or _extract_title_from_packet(source_text) or f"Paper {pmid}"
    pctx = paper_context(source_text, title=paper_title, sentences=False)

    raw_study_design = _clean_enum(result.get("study_design"), STUDY_DESIGN_VALUES)
    raw_ascertainment = _clean_enum(result.get("ascertainment"), ASCERTAINMENT_VALUES)
    dormant_rules = [] if raw_study_design else list(DORMANT_V1_TRUST_RULES)
    review_meta_reason = (
        is_review_meta_paper(result, source_text, paper_title)
        if exclude_review_meta
        else None
    )
    nonclinical_reason = is_nonclinical_study(result, source_text, paper_title)
    row_index = ClinicalRowIndex(source_text) if resolve_clinical_rows else None

    if project_table_cohort is None:
        project_table_cohort = table_cohort_phenotype_enabled()
    projection_veto = reader_projection_study_veto(
        result, raw_study_design, raw_ascertainment
    ) or (f"nonclinical:{nonclinical_reason}" if nonclinical_reason else None)
    split_tables = _tables_with_phenotype_split(result.get("variants") or [])
    allow_title_projection = title_ascertainment_tier_enabled()
    # A "<disease>-associated mutations" caption does not by itself refuse a
    # table whose paper title ascertains the cohort for that same disease
    # (SCN5A 20129283, the Brugada referral compendium). Reader lane only, and
    # never when the reader described a family, registry, carrier, population
    # or post-mortem cohort.
    title_outranks_association = bool(
        project_table_cohort and allow_title_projection and not projection_veto
    )
    projection_cache: dict[tuple[str, str], Any] = {}

    audit: dict[str, Any] = {
        "gene": gene,
        "pmid": pmid,
        "source_sha256": live_sha,
        "input_rows": len(result.get("variants") or []),
        "adapted_rows": 0,
        "rejected_ungrounded_rows": [],
        "rejected_external_db_rows": [],
        "rejected_review_meta_rows": [],
        "review_meta_reason": review_meta_reason,
        "nulled_counts": [],
        "inferred_clinical_row_counts": [],
        "demoted_unverified_case_rows": [],
        "verified_table_cohort_rows": 0,
        "verified_case_stratum_rows": 0,
        "projected_table_cohort_rows": [],
        "refused_table_cohort_projections": {},
        "table_cohort_projection": {
            "enabled": bool(project_table_cohort),
            "title_tier_enabled": bool(allow_title_projection),
            "study_veto": projection_veto,
        },
        "arithmetic_violations_nulled": [],
        "study_design": raw_study_design,
        "ascertainment": raw_ascertainment,
        "dormant_trust_rules": dormant_rules,
    }

    adapted_variants: list[dict[str, Any]] = []
    caption_cache: dict[str, tuple[str, str]] = {}

    def resolved_caption(table_label: str) -> tuple[str, str]:
        if not table_label:
            return "", "unresolved"
        if table_label not in caption_cache:
            caption_cache[table_label] = _resolve_caption(table_label, source_text)
        return caption_cache[table_label]

    for idx, row in enumerate(result.get("variants") or []):
        if not isinstance(row, Mapping):
            continue
        variant_label = str(row.get("variant") or "").strip()
        evidence_quote = str(row.get("evidence_quote") or "").strip()
        source_location = _format_locator(row.get("source_location"))

        # 0. Pure review / meta-analysis exclusion (cited prior literature).
        if review_meta_reason:
            audit["rejected_review_meta_rows"].append(
                {
                    "row_index": idx,
                    "variant": variant_label,
                    "rule": "review_meta_no_primary_patients",
                    "reason": review_meta_reason,
                }
            )
            continue

        # 1. Verbatim / PDF-layout-aware identity-quote check.
        if verify_quotes and (
            not evidence_quote
            or not identity_quoted_in_packet(evidence_quote, normalized_packet, row)
        ):
            audit["rejected_ungrounded_rows"].append(
                {
                    "row_index": idx,
                    "variant": variant_label,
                    "rule": "ungrounded_identity_quote",
                    "quote": evidence_quote[:200],
                }
            )
            continue

        # 2. External-DB table/quote exclusion.
        table_label = _extract_table_label(source_location)
        caption, _ = resolved_caption(table_label)
        if exclude_external_db:
            ext_hit = _is_external_db_origin(caption, evidence_quote)
            if ext_hit:
                audit["rejected_external_db_rows"].append(
                    {
                        "row_index": idx,
                        "variant": variant_label,
                        "rule": "external_database_origin",
                        "matched": ext_hit,
                        "source_location": source_location,
                    }
                )
                continue

        # 3. Map identity notations cleanly.
        notations = map_variant_notations(row, gene)
        source_layer = (
            "llm_table"
            if (table_label or _TABLE_HINT_RE.search(source_location))
            else "llm_text"
        )

        # 4. Validate and ground every numeric count field.
        raw_evidence = row.get("count_evidence")
        count_evidence = raw_evidence if isinstance(raw_evidence, Mapping) else {}
        counts: dict[str, Optional[int]] = {
            f: _coerce_nonneg_int(row.get(f)) for f in _COUNT_FIELDS
        }
        resolved_proofs: dict[str, dict[str, str]] = {}
        adapter_flags: dict[str, dict[str, Any]] = {}

        for field in _COUNT_FIELDS:
            val = counts[field]
            if val is None:
                continue
            proof = count_evidence.get(field)
            if not isinstance(proof, Mapping):
                if verify_quotes and require_count_evidence:
                    counts[field] = None
                    reason = "missing_count_evidence"
                    adapter_flags[field] = {"raw": val, "rule": reason}
                    audit["nulled_counts"].append(
                        {
                            "row_index": idx,
                            "variant": variant_label,
                            "field": field,
                            "raw": val,
                            "rule": reason,
                        }
                    )
                continue
            raw_q = str(proof.get("quote") or "").strip()
            resolved_q = evidence_quote if raw_q == "=" else raw_q
            raw_loc = _format_locator(proof.get("locator"))
            resolved_loc = source_location if raw_loc in ("", "=") else raw_loc
            col = str(proof.get("column") or "").strip()
            ctype_raw = str(proof.get("count_type") or "").strip()
            audit_note = str(proof.get("audit") or "").strip()
            if verify_quotes and (
                not resolved_q or not quoted_in_packet(resolved_q, normalized_packet)
            ):
                counts[field] = None
                reason = "ungrounded_count_quote"
                adapter_flags[field] = {
                    "raw": val,
                    "rule": reason,
                    "quote": resolved_q[:200],
                }
                audit["nulled_counts"].append(
                    {
                        "row_index": idx,
                        "variant": variant_label,
                        "field": field,
                        "raw": val,
                        "rule": reason,
                    }
                )
                continue
            resolved_proofs[field] = {
                "quote": resolved_q,
                "locator": resolved_loc,
                "column": col,
                "count_type_raw": ctype_raw,
                "count_type": _normalize_count_type(ctype_raw, col),
                "audit": audit_note,
            }

        # 5. Arithmetic sanity check: parts cannot exceed total carriers.
        car = counts["carriers"]
        aff = counts["affected"]
        una = counts["unaffected"]
        unc = counts["uncertain"]
        if car is not None:
            parts = [v for v in (aff, una, unc) if v is not None]
            if any(v > car for v in parts) or sum(parts) > car:
                for bad_field in ("affected", "unaffected", "uncertain"):
                    if counts[bad_field] is not None:
                        old_val = counts[bad_field]
                        counts[bad_field] = None
                        adapter_flags[bad_field] = {
                            "raw": old_val,
                            "rule": "arith_parts_exceed_carriers",
                        }
                        audit["arithmetic_violations_nulled"].append(
                            {
                                "row_index": idx,
                                "variant": variant_label,
                                "field": bad_field,
                                "raw": old_val,
                                "carriers": car,
                                "rule": "arith_parts_exceed_carriers",
                            }
                        )
                aff = counts["affected"]
                una = counts["unaffected"]
                unc = counts["uncertain"]

        # 5b. Source-grounded clinical table-row resolution when all counts are
        # null: (a) explicit control-arm row in a present-study case-control
        # compendium table -> carriers=N, affected=0, unaffected=N; or (b)
        # listed clinical table row with no printed count column -> carriers=1.
        code_certified_sources: set[str] = set()
        if (
            row_index is not None
            and phenotype_packet is None
            and evidence_quote
            and car is None
            and aff is None
            and una is None
            and unc is None
            and not adapter_flags
        ):
            row_res = row_index.inspect(
                evidence_quote,
                source_location,
                allow_implicit_carrier=(nonclinical_reason is None),
                allow_stratum=True,
                caption=caption,
            )
            if row_res is not None and row_res.kind in {
                "implicit_carrier",
                "control_stratum",
            }:
                source_layer = "llm_table"
                if row_res.kind == "implicit_carrier" and row_res.carriers is not None:
                    counts["carriers"] = row_res.carriers
                    car = row_res.carriers
                    resolved_proofs["carriers"] = {
                        "quote": evidence_quote,
                        "locator": source_location,
                        "column": row_res.column_label,
                        "count_type_raw": row_res.count_type,
                        "count_type": row_res.count_type,
                        "audit": row_res.rule,
                    }
                    adapter_flags["carriers"] = {
                        "raw": None,
                        "resolved": row_res.carriers,
                        "rule": row_res.rule,
                    }
                    audit["inferred_clinical_row_counts"].append(
                        {
                            "row_index": idx,
                            "variant": variant_label,
                            "kind": row_res.kind,
                            "carriers": row_res.carriers,
                            "affected": None,
                            "unaffected": None,
                            "rule": row_res.rule,
                        }
                    )
                elif (
                    row_res.kind == "control_stratum"
                    and row_res.carriers is not None
                    and row_res.unaffected is not None
                ):
                    counts["carriers"] = row_res.carriers
                    counts["affected"] = 0
                    counts["unaffected"] = row_res.unaffected
                    car, aff, una = row_res.carriers, 0, row_res.unaffected
                    for f_name, c_type in (
                        ("carriers", "unaffected_control"),
                        ("affected", "control"),
                        ("unaffected", "unaffected_control"),
                    ):
                        resolved_proofs[f_name] = {
                            "quote": evidence_quote,
                            "locator": source_location,
                            "column": row_res.column_label,
                            "count_type_raw": c_type,
                            "count_type": c_type,
                            "audit": row_res.rule,
                        }
                        adapter_flags[f_name] = {
                            "raw": None,
                            "resolved": counts[f_name],
                            "rule": row_res.rule,
                        }
                    code_certified_sources.update(
                        {"affected_source", "unaffected_source"}
                    )
                    audit["inferred_clinical_row_counts"].append(
                        {
                            "row_index": idx,
                            "variant": variant_label,
                            "kind": row_res.kind,
                            "carriers": row_res.carriers,
                            "affected": 0,
                            "unaffected": row_res.unaffected,
                            "rule": row_res.rule,
                        }
                    )

        # 6. Build GVF count_provenance and enforce code-owned table-cohort check.
        count_prov: dict[str, Any] = {}
        for field in ("carriers", "affected", "unaffected"):
            if counts[field] is None or field not in resolved_proofs:
                continue
            pf = resolved_proofs[field]
            if pf["column"]:
                count_prov[f"{field}_column_label"] = pf["column"]
            count_prov[f"{field}_count_type"] = pf["count_type"]
        if "affected_source" in code_certified_sources:
            count_prov["affected_source"] = TABLE_COHORT_PHENOTYPE_SOURCE
        if "unaffected_source" in code_certified_sources:
            count_prov["unaffected_source"] = TABLE_COHORT_PHENOTYPE_SOURCE

        # Legacy receipts projected this model field onto count provenance.
        # V3 leaves code-owned stamps exclusively to the deterministic lanes.
        raw_deriv = row.get("phenotype_derivation")
        if (
            phenotype_packet is None
            and isinstance(raw_deriv, Mapping)
            and str(raw_deriv.get("protocol_version") or "").strip().lower()
            == PATIENT_ROW_PHENOTYPE_SOURCE
        ):
            for field in ("affected", "unaffected"):
                if counts[field] is not None:
                    count_prov[f"{field}_count_type"] = "derived_from_patient_rows"
                    count_prov[f"{field}_source"] = PATIENT_ROW_PHENOTYPE_SOURCE
                    code_certified_sources.add(f"{field}_source")

        # Gap 2 check: verify table-sourced affected == carriers case claims
        # against GVF's deterministic table-cohort classifier.
        if (
            scrub_unverified_case
            and car is not None
            and car > 0
            and aff is not None
            and aff == car
            and (una is None or una == 0)
            and "affected" in resolved_proofs
        ):
            aff_pf = resolved_proofs["affected"]
            car_pf = resolved_proofs.get("carriers")
            same_col = bool(
                car_pf
                and (
                    not aff_pf["column"]
                    or aff_pf["column"].strip().casefold()
                    == car_pf["column"].strip().casefold()
                )
            )
            same_quote = bool(
                car_pf
                and normalize_for_quote_match(aff_pf["quote"])
                == normalize_for_quote_match(car_pf["quote"])
            )
            aff_audit_l = aff_pf["audit"].lower()
            claims_table_cohort = (
                "table-cohort" in aff_audit_l
                or "table cohort" in aff_audit_l
                or "deterministic" in aff_audit_l
            )
            aff_table_label = _extract_table_label(aff_pf["locator"]) or table_label
            is_table_row = bool(aff_table_label or source_layer == "llm_table")
            aff_col_is_generic = not aff_pf["column"] or bool(
                _GENERIC_PATIENT_COLUMN_RE.fullmatch(aff_pf["column"].strip())
            )
            aff_col_names_cases = bool(
                aff_pf["column"]
                and _EXPLICIT_CASE_COLUMN_RE.search(aff_pf["column"])
                and not aff_col_is_generic
            )

            if (
                is_table_row
                and not aff_col_names_cases
                and (
                    (
                        same_col
                        and same_quote
                        and count_prov.get("affected_count_type")
                        in {"case", "proband_count"}
                    )
                    or claims_table_cohort
                )
            ):
                # A failed resolution must not turn into an unqualified bare
                # label, which could inherit the paper title's case cohort.
                tab_caption, caption_status = resolved_caption(aff_table_label)
                decision = classify_table_cohort(
                    tab_caption,
                    aff_pf["column"] or (car_pf["column"] if car_pf else ""),
                    headers=(),
                    caption_status=caption_status,
                    paper=pctx,
                    allow_paper_tier=False,
                    allow_title_tier=True,
                    title_outranks_variant_association=title_outranks_association,
                )
                if decision.role == "case":
                    count_prov["affected_count_type"] = "case"
                    count_prov["affected_source"] = TABLE_COHORT_PHENOTYPE_SOURCE
                    code_certified_sources.add("affected_source")
                    audit["verified_table_cohort_rows"] += 1
                else:
                    row_case_stratum = None
                    if row_index is not None and decision.reason in {
                        "no_cohort_evidence",
                        "caption_mixes_cases_and_controls",
                        "case_and_control_columns_present",
                    }:
                        row_case_stratum = row_index.inspect(
                            aff_pf["quote"],
                            aff_pf["locator"] or source_location,
                            allow_implicit_carrier=False,
                            allow_stratum=True,
                            caption=tab_caption,
                        )
                    if (
                        row_case_stratum is not None
                        and row_case_stratum.kind == "case_stratum"
                    ):
                        count_prov["affected_count_type"] = "case"
                        count_prov["affected_source"] = TABLE_COHORT_PHENOTYPE_SOURCE
                        code_certified_sources.add("affected_source")
                        audit["verified_table_cohort_rows"] += 1
                        audit["verified_case_stratum_rows"] += 1
                    else:
                        # Code refused this table's case projection (e.g., referral /
                        # variant-association catalogue without documented diagnosis).
                        count_prov["affected_count_type"] = "per_variant_carrier"
                        count_prov.pop("affected_source", None)
                        refusal_rule = (
                            f"refused_table_cohort_projection:{decision.reason}"
                        )
                        audit["demoted_unverified_case_rows"].append(
                            {
                                "row_index": idx,
                                "variant": variant_label,
                                "carriers": car,
                                "affected": aff,
                                "table": aff_table_label,
                                "column": aff_pf["column"],
                                "rule": refusal_rule,
                            }
                        )
                        # Clear immediately when model claimed a refused table-cohort
                        # projection or when the table caption explicitly failed
                        # variant-association/exclusion checks on a copied carrier cell.
                        # A bare singular "Genotype" column on a per-patient roster
                        # names the mutation cell rather than a population genotype
                        # frequency table; leave N=1 singletons to phenotype_count_guard.
                        bare_genotype_col = (
                            decision.reason == "count_column_excluded:genotype"
                            and aff_pf["column"].strip().casefold() == "genotype"
                        )
                        if not bare_genotype_col and (
                            claims_table_cohort
                            or decision.reason.startswith(
                                (
                                    "variant_association_without_case_ascertainment",
                                    "caption_excluded:",
                                    "count_column_excluded:",
                                )
                            )
                        ):
                            counts["affected"] = None
                            adapter_flags["affected"] = {
                                "raw": aff,
                                "rule": refusal_rule,
                            }
                            if counts["unaffected"] == 0 and (
                                "unaffected" not in resolved_proofs
                                or normalize_for_quote_match(
                                    resolved_proofs["unaffected"]["quote"]
                                )
                                == normalize_for_quote_match(
                                    car_pf["quote"] if car_pf else ""
                                )
                            ):
                                counts["unaffected"] = None
                                adapter_flags["unaffected"] = {
                                    "raw": 0,
                                    "rule": f"implied_unaffected_zero:{decision.reason}",
                                }

        # Gap 3: the reader left ``affected`` null on a per-variant people
        # count (the prompt reserves that projection for code).  Fill it only
        # when the classifier certifies the table as a disease case series and
        # nothing the reader reported says the counted people include
        # relatives, genotype-ascertained carriers or decedents.  The decision
        # is made per table and column, so a table is projected whole or not
        # at all.  ``unaffected`` stays null: nobody else was assessed.
        projection_derivation: Optional[dict[str, Any]] = None
        if (
            project_table_cohort
            and phenotype_packet is None
            and car is not None
            and car > 0
            and aff is None
            and una is None
            and unc is None
            and all(row.get(f) is None for f in ("affected", "unaffected", "uncertain"))
            and "carriers" in resolved_proofs
            and "carriers" not in adapter_flags
            and count_prov.get("carriers_count_type") in _PROJECTION_CARRIER_TYPES
        ):
            car_pf = resolved_proofs["carriers"]
            proj_label = _extract_table_label(car_pf["locator"]) or table_label
            decision = None
            refusal = ""
            if not proj_label:
                refusal = "not_a_table_row"
            elif projection_veto:
                refusal = f"reader_{projection_veto}"
            elif proj_label.casefold() in split_tables:
                refusal = "table_reports_phenotype_split"
            elif _IDENTIFIER_COLUMN_RE.match(car_pf["column"]):
                refusal = "count_column_is_identifier"
            else:
                cache_key = (proj_label.casefold(), car_pf["column"].strip().casefold())
                if cache_key not in projection_cache:
                    tab_caption, caption_status = resolved_caption(proj_label)
                    projection_cache[cache_key] = classify_table_cohort(
                        tab_caption,
                        car_pf["column"],
                        headers=(),
                        caption_status=caption_status,
                        paper=pctx,
                        allow_paper_tier=False,
                        allow_title_tier=allow_title_projection,
                        title_outranks_variant_association=title_outranks_association,
                    )
                decision = projection_cache[cache_key]
                if decision.role == "control":
                    refusal = "control_table_left_to_reader"
                elif decision.role != "case":
                    refusal = decision.reason
                elif decision.count_unit != "people":
                    refusal = "count_unit_is_not_people"
            if refusal or decision is None:
                bucket = audit["refused_table_cohort_projections"].setdefault(
                    refusal, {"rows": 0, "carriers": 0}
                )
                bucket["rows"] += 1
                bucket["carriers"] += car
            else:
                counts["affected"] = car
                aff = car
                rule = f"table_cohort_projection:{decision.tier}"
                resolved_proofs["affected"] = {
                    "quote": car_pf["quote"],
                    "locator": car_pf["locator"],
                    "column": car_pf["column"],
                    "count_type_raw": "case",
                    "count_type": "case",
                    "audit": rule,
                }
                if car_pf["column"]:
                    count_prov["affected_column_label"] = car_pf["column"]
                count_prov["affected_count_type"] = "case"
                count_prov["affected_source"] = TABLE_COHORT_PHENOTYPE_SOURCE
                # The tier says how the cohort was established, so an analysis
                # can keep caption- or column-named case series and drop
                # title-ascertained referral series, or the reverse.
                count_prov["affected_cohort_tier"] = decision.tier
                code_certified_sources.add("affected_source")
                adapter_flags["affected"] = {
                    "raw": None,
                    "resolved": car,
                    "rule": rule,
                }
                projection_derivation = {
                    "protocol_version": TABLE_COHORT_PHENOTYPE_SOURCE,
                    "method": TABLE_COHORT_METHOD,
                    "lane": "whole_paper_reader",
                    "cohort_role": decision.role,
                    "tier": decision.tier,
                    "source_table": decision.caption[:600] or proj_label,
                    "count_column": decision.count_label[:200],
                    "count_unit": decision.count_unit,
                    "evidence_quote": decision.quote[:600],
                    "guarded_counts_without_projection": {
                        "affected": None,
                        "unaffected": None,
                    },
                    "operational_rule": (
                        "A case-series count column counts disease-ascertained "
                        "people, so the per-variant count is the affected count; "
                        "unaffected is left unassessed."
                    ),
                }
                audit["projected_table_cohort_rows"].append(
                    {
                        "row_index": idx,
                        "variant": variant_label,
                        "carriers": car,
                        "table": proj_label,
                        "column": car_pf["column"],
                        "tier": decision.tier,
                    }
                )

        phenotype_context = None
        hold_unaffected = False
        hold_affected = False
        if phenotype_packet is not None:
            phenotype_context, context_errors = validate_context(
                row,
                phenotype_packet,
                disease,
                gene=gene,
                siblings=[
                    other
                    for n, other in enumerate(result.get("variants") or [])
                    if n != idx and isinstance(other, Mapping)
                ],
            )
            if context_errors:
                audit.setdefault("phenotype_context_reductions", []).append(
                    {
                        "row_index": idx,
                        "variant": variant_label,
                        "rules": context_errors,
                    }
                )
            printed = (phenotype_context or {}).get("reported_partition") or {}
            ctx_people = (phenotype_context or {}).get("people") or []
            dilqts_only_affected = (
                "drug_induced_lqts_not_inherited" in context_errors
                and printed.get("positive") is None
                and bool(ctx_people)
                and not any(p.get("target_status") == "positive" for p in ctx_people)
            )
            if counts["affected"] is not None and (
                ("target_disease_mismatch" in context_errors)
                or ("unverified_reported_partition" in context_errors)
                or dilqts_only_affected
                or (
                    printed.get("positive") is not None
                    and printed["positive"] != counts["affected"]
                )
            ):
                hold_affected = True
                rule = (
                    "drug_induced_lqts_not_inherited"
                    if dilqts_only_affected
                    else "unverified_primary_affected"
                )
                adapter_flags["affected"] = {"raw": counts["affected"], "rule": rule}
                audit["nulled_counts"].append(
                    {
                        "row_index": idx,
                        "variant": variant_label,
                        "field": "affected",
                        "raw": counts["affected"],
                        "rule": rule,
                    }
                )
                counts["affected"] = None
            if not primary_unaffected_supported(
                counts["unaffected"],
                phenotype_context,
                context_errors,
                counts["carriers"],
            ):
                hold_unaffected = True
                if counts["unaffected"] is not None:
                    rule = "unverified_primary_unaffected"
                    adapter_flags["unaffected"] = {
                        "raw": counts["unaffected"],
                        "rule": rule,
                    }
                    audit["nulled_counts"].append(
                        {
                            "row_index": idx,
                            "variant": variant_label,
                            "field": "unaffected",
                            "raw": counts["unaffected"],
                            "rule": rule,
                        }
                    )
                    counts["unaffected"] = None

        # 7. Build fact_provenance rows for full SQLite traceability.
        fact_rows: list[dict[str, Any]] = []
        fact_type_map = {
            "carriers": "total_carriers_observed",
            "affected": "affected_count",
            "unaffected": "unaffected_count",
            "uncertain": "uncertain_count",
        }
        for field, fact_type in fact_type_map.items():
            if counts[field] is None or field not in resolved_proofs:
                continue
            pf = resolved_proofs[field]
            fact_rows.append(
                {
                    "fact_type": fact_type,
                    "fact_value": counts[field],
                    "source_location": pf["locator"] or source_location,
                    "source_column": pf["column"] or None,
                    "evidence_quote": pf["quote"],
                    "count_type": count_prov.get(f"{field}_count_type")
                    or pf["count_type"],
                    "source_layer": source_layer,
                }
            )

        penetrance_data: dict[str, Any] = {
            "total_carriers_observed": counts["carriers"],
            "affected_count": counts["affected"],
            "unaffected_count": counts["unaffected"],
            "uncertain_count": counts["uncertain"],
        }
        variant_doc: dict[str, Any] = {
            "gene_symbol": gene,
            **notations,
            "source_location": source_location or "unspecified",
            "source_layer": source_layer,
            "evidence_quote": evidence_quote,
            "key_quotes": [evidence_quote] if evidence_quote else [],
            "patients": {"count": counts["carriers"]},
            "penetrance_data": penetrance_data,
            "count_provenance": count_prov,
            "fact_provenance": fact_rows,
            "aliases": list(row.get("aliases") or []),
        }
        if phenotype_packet is not None:
            variant_doc["phenotype_context"] = phenotype_context
            if hold_affected:
                variant_doc["unverified_primary_affected"] = True
            if hold_unaffected:
                variant_doc["unverified_primary_unaffected"] = True
            elif counts["unaffected"] == 0:
                # A validated printed negative zero closes this primary group.
                # The usual guard still applies to every other field.
                variant_doc["source_verified_claims"] = {"unaffected": {"value": 0}}
        if projection_derivation is not None:
            variant_doc["phenotype_derivation"] = projection_derivation
        if adapter_flags:
            variant_doc["whole_paper_adapter_flags"] = adapter_flags
        # Strip any leftover model-authored code stamps unless we just stamped
        # them deterministically above.
        if not code_certified_sources:
            strip_model_code_owned_phenotype_sources({"variants": [variant_doc]})
        else:
            preserved = {
                k: count_prov[k] for k in code_certified_sources if k in count_prov
            }
            strip_model_code_owned_phenotype_sources({"variants": [variant_doc]})
            count_prov.update(preserved)
        adapted_variants.append(variant_doc)

    extracted: dict[str, Any] = {
        "paper_metadata": {
            "pmid": pmid,
            "title": paper_title,
            "gene_symbol": gene,
            "extraction_summary": str(result.get("coverage_notes") or "").strip()
            or None,
        },
        "variants": adapted_variants,
        "extraction_metadata": {
            "total_variants_found": len(adapted_variants),
            "source_type": "fulltext",
            "abstract_only": False,
            "source_file": str(source_path),
            "source_sha256": live_sha,
            "model_used": str(
                result.get("model") or binding.get("requested_model") or "whole_paper"
            ),
            "study_type": str(result.get("study_type") or "").strip() or None,
            "study_design": raw_study_design,
            "ascertainment": raw_ascertainment,
            "notes": json.dumps(
                {
                    "adapter": "whole_paper_adapter_v1",
                    "prompt_sha256": binding.get("prompt_sha256"),
                    "reasoning_effort": binding.get("reasoning_effort"),
                    "response_id": result.get("response_id"),
                    "dormant_trust_rules": dormant_rules,
                },
                sort_keys=True,
            ),
            "challenges": list(result.get("source_limitations") or []),
        },
    }

    if run_guards and extracted["variants"]:
        apply_target_gene_specificity(
            extracted, gene_symbol=gene, source_text=source_text
        )
        _apply_nonhuman_clinical_count_guard(extracted, source_text=source_text)
        guard_source = (
            source_text if len(source_text) <= _PHENOTYPE_GUARD_MAX_SOURCE_CHARS else ""
        )
        _apply_phenotype_count_guard(
            extracted, source_text=guard_source, disease=disease
        )
        # The legacy prose guard can reconstruct a bare negative count from a
        # target-specific partition. Preserve V3's independently adjudicated
        # primary group when its overlap was unresolved.
        if phenotype_packet is not None:
            for variant in extracted["variants"]:
                for field in ("affected", "unaffected"):
                    if variant.get(f"unverified_primary_{field}"):
                        variant["penetrance_data"][f"{field}_count"] = None
                        variant.get("source_verified_claims", {}).pop(field, None)

    audit["adapted_rows"] = len(extracted["variants"])
    audit["phenotype_count_guard"] = extracted.get("extraction_metadata", {}).get(
        "phenotype_count_guard"
    )
    audit["nonhuman_count_guard"] = extracted.get("extraction_metadata", {}).get(
        "nonhuman_count_guard"
    )
    if phenotype_packet is not None and all(
        (
            verify_quotes,
            require_count_evidence,
            exclude_external_db,
            scrub_unverified_case,
            run_guards,
        )
    ):
        extracted = _GroundedPhenotypeExtraction(extracted)
    return extracted, audit


def find_cross_gene_quote_collisions(
    docs: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    """Flag identical quoted observations claimed under multiple genes on one PMID."""
    claims: dict[tuple[str, str], dict[str, list[str]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for doc in docs:
        pmid = str(
            (doc.get("paper_metadata") or {}).get("pmid") or doc.get("pmid") or ""
        )
        for var in doc.get("variants") or []:
            gene = str(var.get("gene_symbol") or doc.get("gene") or "").upper()
            quote = normalize_for_quote_match(str(var.get("evidence_quote") or ""))
            if not pmid or not gene or len(quote) < 12:
                continue
            label = (
                var.get("protein_notation")
                or var.get("cdna_notation")
                or var.get("source_notation")
                or var.get("variant")
                or ""
            )
            claims[(pmid, quote)][gene].append(str(label))

    collisions: list[dict[str, Any]] = []
    for (pmid, quote), by_gene in sorted(claims.items()):
        if len(by_gene) > 1:
            collisions.append(
                {
                    "pmid": pmid,
                    "genes": sorted(by_gene),
                    "variants_by_gene": {
                        g: sorted(set(vs)) for g, vs in by_gene.items()
                    },
                    "quote": quote[:200],
                }
            )
    return collisions


def db_table_counts(db_path: Path) -> dict[str, int]:
    """Return row counts for every core GVF table in ``db_path``."""
    tables = (
        "papers",
        "variants",
        "variant_papers",
        "penetrance_data",
        "variant_phenotype_context",
        "fact_provenance",
        "extraction_metadata",
        "tables_processed",
    )
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        existing = {
            row[0]
            for row in con.execute("SELECT name FROM sqlite_master WHERE type='table'")
        }
        return {
            table: int(con.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0])
            for table in tables
            if table in existing
        }
    finally:
        con.close()


def verify_idempotent_reload(
    db_path: Path,
    extraction_dir: Path,
    *,
    verified_phenotype_documents: frozenset[str] = frozenset(),
) -> dict[str, Any]:
    """Re-migrate ``extraction_dir`` with ``replace_existing_paper=False`` and verify 0 inserts."""
    before = db_table_counts(db_path)
    conn = create_database_schema(str(db_path))
    try:
        stats = migrate_extraction_directory(
            conn,
            extraction_dir,
            replace_existing_paper=False,
            verified_phenotype_documents=verified_phenotype_documents,
        )
    finally:
        conn.close()
    after = db_table_counts(db_path)
    deltas = {k: after.get(k, 0) - before.get(k, 0) for k in after}
    return {
        "idempotent": all(delta == 0 for delta in deltas.values()),
        "before": before,
        "after": after,
        "deltas": deltas,
        "reload_stats": stats,
    }


def audit_trust_rules_in_db(db_path: Path) -> dict[str, Any]:
    """Verify every masked/quarantined value in ``penetrance_data`` names its rule."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        rows = con.execute(
            """
            SELECT penetrance_id, pmid, variant_id,
                   total_carriers_observed, affected_count, unaffected_count,
                   trust_tier, field_trust, trust_reasons
            FROM penetrance_data
            """
        ).fetchall()
    finally:
        con.close()

    total_rows = len(rows)
    quarantined_rows = 0
    masked_fields = 0
    unnamed_masks = 0
    reason_counts: dict[str, int] = defaultdict(int)
    for r in rows:
        reasons = json.loads(r["trust_reasons"]) if r["trust_reasons"] else []
        field_trust = json.loads(r["field_trust"]) if r["field_trust"] else {}
        is_q = r["trust_tier"] == "quarantine"
        row_masked = [f for f, status in field_trust.items() if status == "quarantine"]
        if is_q or row_masked:
            quarantined_rows += 1
            masked_fields += len(row_masked) if row_masked else 1
            if not reasons:
                unnamed_masks += 1
            for reason in reasons:
                reason_counts[str(reason)] += 1

    return {
        "total_penetrance_rows": total_rows,
        "quarantined_rows": quarantined_rows,
        "masked_fields": masked_fields,
        "unnamed_masks": unnamed_masks,
        "all_masked_have_rules": unnamed_masks == 0,
        "reason_counts": dict(sorted(reason_counts.items())),
    }


def load_and_gate_gene(
    gene: str,
    adapted_docs: Sequence[Mapping[str, Any]],
    work_dir: Path,
    *,
    vf_db: Optional[Path] = None,
    check_idempotency: bool = True,
) -> dict[str, Any]:
    """Write adapted JSONs, load SQLite, run VF + somatic + trust gate, and project rows."""
    from benchmarks.codex_paper_eval.db_to_predictions import (
        merge_same_variant,
        rows_for_gene,
    )
    from cli.gvf_run import step_somatic_check, step_trust_gate, step_vf_enrich

    gene = gene.upper()
    attestations = set()
    for doc in adapted_docs:
        if isinstance(doc, _GroundedPhenotypeExtraction):
            digest = phenotype_evidence_digest(doc)
            if digest != doc.phenotype_evidence_sha256:
                raise ValueError(
                    "Whole-paper phenotype evidence changed after source verification"
                )
            attestations.add(digest)
    verified_phenotype_documents = frozenset(attestations)
    work_dir.mkdir(parents=True, exist_ok=True)
    extraction_dir = work_dir / "extractions"
    extraction_dir.mkdir(parents=True, exist_ok=True)
    db_path = work_dir / f"{gene}.sqlite3"
    if db_path.exists():
        db_path.unlink()

    pmids: list[str] = []
    for doc in adapted_docs:
        pmid = str((doc.get("paper_metadata") or {}).get("pmid") or "").strip()
        if not pmid:
            raise ValueError("Adapted doc missing paper_metadata.pmid")
        pmids.append(pmid)
        out_file = extraction_dir / f"{gene}_PMID_{pmid}.json"
        out_file.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")

    conn = create_database_schema(str(db_path))
    try:
        migration_stats = migrate_extraction_directory(
            conn,
            extraction_dir,
            replace_existing_paper=False,
            verified_phenotype_documents=verified_phenotype_documents,
        )
    finally:
        conn.close()
    if migration_stats.get("failed"):
        raise RuntimeError(
            f"SQLite migration failed for {gene}: {migration_stats.get('errors')}"
        )

    idempotency = (
        verify_idempotent_reload(
            db_path,
            extraction_dir,
            verified_phenotype_documents=verified_phenotype_documents,
        )
        if check_idempotency
        else None
    )

    vf_stats = None
    if vf_db is not None:
        vf_stats = step_vf_enrich(gene, db_path, vf_db)
        if not vf_stats.get("enriched") or not vf_stats.get("quarantined"):
            raise RuntimeError(
                f"VariantFeatures enrichment or quarantine failed for {gene}: {vf_stats}"
            )

    somatic_stats = step_somatic_check(db_path)
    trust_stats = step_trust_gate(db_path)
    trust_audit = audit_trust_rules_in_db(db_path)

    pmid_set = set(pmids)
    pre_raw, pre_dropped = rows_for_gene(
        db_path,
        pmid_set,
        set(),
        trust_mode="all",
        identity_mode="all",
        provenance="paper_derived",
    )
    post_raw, post_dropped = rows_for_gene(
        db_path,
        pmid_set,
        set(),
        trust_mode="trusted",
        identity_mode="trusted" if vf_db is not None else "all",
        provenance="paper_derived",
    )

    pre_rows = {pmid: merge_same_variant(pre_raw.get(pmid, []), gene) for pmid in pmids}
    post_rows = {
        pmid: merge_same_variant(post_raw.get(pmid, []), gene) for pmid in pmids
    }
    for mapping in (pre_rows, post_rows):
        for variants in mapping.values():
            for variant in variants:
                if "evidence" in variant:
                    variant["evidence_quote"] = variant.pop("evidence", "")

    return {
        "gene": gene,
        "db_path": db_path,
        "extraction_dir": extraction_dir,
        "migration": migration_stats,
        "idempotency": idempotency,
        "variantfeatures": vf_stats,
        "somatic": somatic_stats,
        "trust": trust_stats,
        "trust_audit": trust_audit,
        "pre_trust_rows": pre_rows,
        "pre_trust_dropped": dict(pre_dropped),
        "post_trust_rows": post_rows,
        "post_trust_dropped": dict(post_dropped),
    }
