"""
Expert Extractor module (Tier 3) for the Tiered Biomedical Extraction Pipeline.

The heavy lifter that processes full-text papers and extracts structured
genetic variant data using advanced LLM prompting.
"""

import copy
import json
import logging
import re
from pathlib import Path
from typing import Any, Dict, List, Optional
from urllib.parse import unquote, urlsplit

from config.constants import (
    ADAPTIVE_TABLE_THRESHOLD,
    CONTINUATION_VARIANT_GAP,
    DETERMINISTIC_PARSER_MIN_VARIANTS,
    GENE_CONTEXT_WINDOW_LINES,
    LARGE_TABLE_ROW_THRESHOLD,
    MAX_MARKUP_DENSITY,
    MIN_ALPHANUMERIC_RATIO,
    MIN_CONDENSED_SIZE,
    MIN_EXTRACTION_INPUT_SIZE,
    SCANNER_MAX_HINTS,
    SCANNER_MERGE_MIN_CONFIDENCE,
    TABLE_MIN_COLUMNS,
    TEXT_TRUNCATION_MAX_CHARS,
)
from config.settings import get_settings
from pipeline.count_provenance import strip_model_code_owned_phenotype_sources
from pipeline.phenotype_cells import (
    EXPLICIT_UNAFFECTED_HEADER_PHRASES,
    names_genotype_positive_phenotype_negative,
    row_phenotype_columns,
    row_phenotype_status,
)
from pipeline.prompts import (
    COMPACT_EXTRACTION_SYSTEM_PROMPT,
    COMPACT_EXTRACTION_USER_PROMPT,
    CONTINUATION_PROMPT,
    CONTINUATION_SYSTEM_PROMPT,
    EXTRACTION_SYSTEM_PROMPT,
    EXTRACTION_USER_PROMPT,
    HIGH_VARIANT_THRESHOLD,
)
from utils.gene_metadata import gene_alias_regex, known_gene_aliases
from utils.llm_trace import (
    attempt_link_summary,
    finalize_attempt_selection,
    ledger_mark,
    ledger_trace_ids_since,
    llm_attempt_ledger,
    llm_trace_scope,
    record_trace_event,
)
from utils.llm_utils import BaseLLMCaller, clamp_max_tokens
from utils.models import ExtractionResult, Paper
from utils.paper_scope import NONHUMAN_ORTHOLOG_REASON
from utils.env_utils import get_env_int
from utils.protein_notation import (
    is_supported_protein_notation,
    normalize_partial_protein_insertion,
)
from utils.source_layers import infer_source_layer_from_text
from utils.source_text import normalize_notation_token, normalize_source_text
from utils.variant_scanner import (
    merge_scanner_results,
    scan_document_for_variants,
)

logger = logging.getLogger(__name__)

TABLE_HINT_MAX_VARIANTS = SCANNER_MAX_HINTS
TABLE_REGEX_MERGE_MAX_VARIANTS = 500
SCANNER_REGEX_MERGE_MAX_VARIANTS = 150
TABLE_REGEX_OVERFLOW_MERGE_MAX_VARIANTS = get_env_int(
    "GVF_TABLE_OVERFLOW_MERGE_MAX_VARIANTS", 2000
)
TABLE_REGEX_OVERFLOW_CHUNK_SIZE = get_env_int("GVF_TABLE_OVERFLOW_CHUNK_SIZE", 250)


def _normalize_llm_extraction_shape(extracted_data: Any) -> Dict[str, Any]:
    """Enforce the container types required by extraction post-processing.

    JSON mode guarantees valid JSON, not the requested nested schema. A model
    can still return e.g. ``"patients": "one affected carrier"``; allowing that
    value to reach the count guards turns one malformed paper into a failed
    extraction when they call ``patients.get(...)``. Normalize only container
    shape here. Ambiguous strings are never promoted to structured facts, and
    every repair is recorded for curator review.
    """
    if not isinstance(extracted_data, dict):
        raise ValueError(
            f"LLM extraction must be a JSON object, got {type(extracted_data).__name__}"
        )

    normalized = copy.deepcopy(extracted_data)
    flags: list[dict[str, str]] = []

    def flag(path: str, value: Any, action: str) -> None:
        flags.append(
            {
                "path": path,
                "received_type": type(value).__name__,
                "action": action,
            }
        )

    for field in ("paper_metadata", "extraction_metadata"):
        value = normalized.get(field)
        if not isinstance(value, dict):
            if value is not None:
                flag(field, value, "replaced_with_object")
            normalized[field] = {}

    raw_variants = normalized.get("variants")
    if isinstance(raw_variants, dict):
        flag("variants", raw_variants, "wrapped_single_object_in_list")
        raw_variants = [raw_variants]
    elif not isinstance(raw_variants, list):
        if raw_variants is not None:
            flag("variants", raw_variants, "replaced_with_list")
        raw_variants = []

    variants: list[dict[str, Any]] = []
    dict_fields = (
        "patients",
        "penetrance_data",
        "count_provenance",
        "functional_data",
    )
    list_fields = ("individual_records", "fact_provenance")
    for idx, raw_variant in enumerate(raw_variants):
        if not isinstance(raw_variant, dict):
            flag(f"variants[{idx}]", raw_variant, "dropped_non_object_variant")
            continue
        variant = raw_variant
        for field in dict_fields:
            value = variant.get(field)
            if not isinstance(value, dict):
                if value is not None:
                    flag(
                        f"variants[{idx}].{field}",
                        value,
                        "replaced_with_object",
                    )
                variant[field] = {}

        for field in list_fields:
            value = variant.get(field)
            if isinstance(value, dict):
                flag(
                    f"variants[{idx}].{field}",
                    value,
                    "wrapped_single_object_in_list",
                )
                value = [value]
            elif not isinstance(value, list):
                if value is not None:
                    flag(
                        f"variants[{idx}].{field}",
                        value,
                        "replaced_with_list",
                    )
                value = []
            kept = [item for item in value if isinstance(item, dict)]
            if len(kept) != len(value):
                flag(
                    f"variants[{idx}].{field}[]",
                    value,
                    "dropped_non_object_items",
                )
            variant[field] = kept

        quotes = variant.get("key_quotes")
        if isinstance(quotes, str):
            flag(
                f"variants[{idx}].key_quotes",
                quotes,
                "wrapped_string_in_list",
            )
            quotes = [quotes]
        elif not isinstance(quotes, list):
            if quotes is not None:
                flag(
                    f"variants[{idx}].key_quotes",
                    quotes,
                    "replaced_with_list",
                )
            quotes = []
        variant["key_quotes"] = [quote for quote in quotes if isinstance(quote, str)]

        penetrance = variant["penetrance_data"]
        age_points = penetrance.get("age_dependent_penetrance")
        if not isinstance(age_points, list):
            if age_points is not None:
                flag(
                    f"variants[{idx}].penetrance_data.age_dependent_penetrance",
                    age_points,
                    "replaced_with_list",
                )
            age_points = []
        penetrance["age_dependent_penetrance"] = [
            point for point in age_points if isinstance(point, dict)
        ]

        assays = variant["functional_data"].get("assays")
        if not isinstance(assays, list):
            if assays is not None:
                flag(
                    f"variants[{idx}].functional_data.assays",
                    assays,
                    "replaced_with_list",
                )
            variant["functional_data"]["assays"] = []
        variants.append(variant)

    normalized["variants"] = variants

    tables = normalized.get("tables_processed")
    if tables is not None:
        if isinstance(tables, dict):
            flag("tables_processed", tables, "wrapped_single_object_in_list")
            tables = [tables]
        elif not isinstance(tables, list):
            flag("tables_processed", tables, "replaced_with_list")
            tables = []
        normalized["tables_processed"] = [
            table for table in tables if isinstance(table, dict)
        ]

    if flags:
        normalized["extraction_metadata"].setdefault(
            "schema_shape_guard_flags", []
        ).extend(flags)
    return normalized


def _deterministic_study_summary(
    *,
    title: Optional[str],
    gene_symbol: str,
    variants: List[Dict[str, Any]],
    route_label: str = "deterministic table parsing",
) -> str:
    """Build the reviewer-facing study summary for LLM-bypass paths.

    Large-table and router-approved papers intentionally bypass the narrative
    extractor.  They still need a concise, paper-specific explanation in the
    review database, so summarize only facts the deterministic result can prove:
    the paper identity, target gene, variant-row count, and whether any rows
    contain carrier/phenotype counts.  The explicit route caveat prevents this
    fallback from masquerading as a source-grounded study interpretation.
    """
    clean_title = " ".join(str(title or "").split())
    if clean_title.casefold() in {"", "unknown title"}:
        subject = "This paper"
    else:
        subject = f'"{clean_title}"'

    variant_count = len(variants)
    count_bearing = 0
    for variant in variants:
        penetrance = variant.get("penetrance_data") or {}
        patients = variant.get("patients") or {}
        if any(
            value is not None
            for value in (
                penetrance.get("total_carriers_observed"),
                penetrance.get("affected_count"),
                penetrance.get("unaffected_count"),
                patients.get("count"),
            )
        ):
            count_bearing += 1

    variant_word = "variant record" if variant_count == 1 else "variant records"
    if count_bearing:
        count_word = "record includes" if count_bearing == 1 else "records include"
        count_sentence = (
            f"{count_bearing} {count_word} at least one carrier or phenotype count"
        )
    else:
        count_sentence = "No variant record includes a carrier or phenotype count"

    return (
        f"{subject} yielded {variant_count} {gene_symbol} {variant_word} from "
        f"{route_label}. {count_sentence}; reviewers should confirm the table "
        "headers and source locations before adjudication."
    )


def _quoted_percentage(quote: str, expected: Any) -> bool:
    """Return whether a quote explicitly states ``expected`` as a percentage."""
    try:
        target = float(expected)
    except (TypeError, ValueError):
        return False
    for match in re.finditer(
        r"(?<![\d.])(\d+(?:\.\d+)?)\s*(?:%|percent\b)",
        quote or "",
        re.IGNORECASE,
    ):
        try:
            if abs(float(match.group(1)) - target) <= 0.05:
                return True
        except ValueError:
            continue
    return False


def _quote_is_source_verbatim(quote: str, source_text: str) -> bool:
    """Whitespace-tolerant exact-source check for a claimed evidence quote."""
    normalized_quote = " ".join(str(quote or "").split()).casefold()
    normalized_source = " ".join(str(source_text or "").split()).casefold()
    return bool(normalized_quote and normalized_quote in normalized_source)


def _quote_names_variant(quote: str, variant: Dict[str, Any]) -> bool:
    """Require the percentage quote to identify the variant it is attached to."""
    quote_key = re.sub(r"\s+", "", quote or "").casefold()
    for field in (
        "source_notation",
        "legacy_notation",
        "cdna_notation",
        "protein_notation",
    ):
        notation = re.sub(r"\s+", "", str(variant.get(field) or "")).casefold()
        if notation and notation in quote_key:
            return True
    return False


def _guard_penetrance_claims(
    extracted_data: Dict[str, Any], source_text: str
) -> Dict[str, Any]:
    """Keep only source-quoted, variant-specific penetrance percentages.

    A percentage derived from extracted counts is an analysis result, not a
    paper fact.  The raw rejected value remains in ``penetrance_guard_flags`` so
    the decision is auditable without allowing it into SQLite or review output.
    """
    guarded = 0
    for variant in extracted_data.get("variants") or []:
        if not isinstance(variant, dict):
            continue
        pdata = variant.get("penetrance_data")
        if not isinstance(pdata, dict):
            continue
        facts = variant.get("fact_provenance") or []
        pct = pdata.get("penetrance_percentage")
        if pct is not None:
            supported = any(
                isinstance(fact, dict)
                and str(fact.get("fact_type") or "").casefold()
                == "penetrance_percentage"
                and _quoted_percentage(str(fact.get("evidence_quote") or ""), pct)
                and _quote_is_source_verbatim(
                    str(fact.get("evidence_quote") or ""), source_text
                )
                and _quote_names_variant(str(fact.get("evidence_quote") or ""), variant)
                for fact in facts
            )
            if not supported:
                variant.setdefault("penetrance_guard_flags", []).append(
                    {
                        "field": "penetrance_percentage",
                        "raw_value": pct,
                        "reason": (
                            "not backed by a verbatim, variant-specific "
                            "penetrance_percentage fact"
                        ),
                    }
                )
                pdata["penetrance_percentage"] = None
                guarded += 1

        age_points = pdata.get("age_dependent_penetrance")
        if isinstance(age_points, list):
            kept_points = []
            for point in age_points:
                if not isinstance(point, dict):
                    continue
                point_pct = point.get("penetrance_percentage")
                quote = str(point.get("evidence_quote") or "")
                if (
                    point_pct is not None
                    and _quoted_percentage(quote, point_pct)
                    and _quote_is_source_verbatim(quote, source_text)
                    and _quote_names_variant(quote, variant)
                ):
                    kept_points.append(point)
                    continue
                variant.setdefault("penetrance_guard_flags", []).append(
                    {
                        "field": "age_dependent_penetrance",
                        "raw_value": point,
                        "reason": (
                            "not backed by a verbatim, variant-specific "
                            "percentage quote"
                        ),
                    }
                )
                guarded += 1
            pdata["age_dependent_penetrance"] = kept_points

    if guarded:
        extracted_data.setdefault("extraction_metadata", {})[
            "penetrance_claims_guarded"
        ] = guarded
    return extracted_data


def _find_data_zones_file(
    pmid: str, search_dirs: Optional[List[str]] = None
) -> Optional[Path]:
    """Find a DATA_ZONES.md file only within explicitly supplied directories.

    Production callers pass the run's full-text/scout directory. Broad scanning
    of the repository root and test/output-shaped directories was deprecated
    because it could silently select a stale artifact from another run; that
    fallback has been removed.

    Args:
        pmid: PubMed ID to search for
        search_dirs: Optional list of directories to search in. If provided with
                     a single directory, searches that directory directly first.

    Returns:
        Path to DATA_ZONES.md if found, None otherwise
    """
    filename = f"{pmid}_DATA_ZONES.md"

    # If explicit search directories provided, check them first
    if search_dirs:
        for search_dir in search_dirs:
            if search_dir is None:
                continue
            path = Path(search_dir)
            if path.exists() and path.is_dir():
                # Direct match in the specified directory
                zones_file = path / filename
                if zones_file.exists():
                    logger.debug(f"Found DATA_ZONES.md at {zones_file}")
                    return zones_file

                # Search subdirectories (one level deep)
                for subdir in path.iterdir():
                    if subdir.is_dir():
                        zones_file = subdir / filename
                        if zones_file.exists():
                            logger.debug(f"Found DATA_ZONES.md at {zones_file}")
                            return zones_file

    return None


# A fixed-width/PDF-layout caption often carries no "Table N" label at all —
# "Polymorphisms in the BRCA1 gene among probands", "Supplementary Data 2.
# Variants in HHT genes". Those lines were invisible to the label regex, so the
# table's gene scope stayed EMPTY (fail-open: BRCA1 founder alleles 185delAG
# and 5382insC shipped as BRCA2 with carrier counts) or, worse, STALE from the
# previous table.
#
# Anchored on a caption noun rather than on arbitrary prose, and refused when
# the line reads as a comparison, so "compared with BRCA1 carriers" above a
# BRCA2 table cannot reject it.
_FIXED_WIDTH_CAPTION_NOUNS = (
    "mutation",
    "variant",
    "polymorphism",
    "substitution",
    "allele",
    "sequence change",
)

_FIXED_WIDTH_CAPTION_REFUSALS = (
    "compared",
    "comparison",
    "versus",
    " vs ",
    "unlike",
    "previously reported",
    "in contrast",
    "negative",
    "without",
)


def _table_label_key(text: Optional[str]) -> Optional[str]:
    """Normalise a caption or source_location to a stable table key.

    "Table 3. Polymorphisms in ...", "Table 3 (regex extraction)" and "Table 3"
    must all resolve to the same table so a variant can be matched against the
    table it actually came from.
    """
    if not text:
        return None
    match = re.search(
        r"(e?table\s*\d+[a-z]?|tbl\.?\s*\d+[a-z]?)", str(text), re.IGNORECASE
    )
    if not match:
        return None
    return re.sub(r"\s+", " ", match.group(1)).strip().lower()


# An EXTERNAL variant repository: a named public resource, or a repository the
# caption explicitly marks as public/external/published. A bare "registry" or
# "database" is deliberately absent — disease cohorts in this literature are
# routinely named registries ("the French PAH registry", "the national LQTS
# registry"), and those tables are the study's own primary data.
_EXTERNAL_REPOSITORY = (
    r"(?:\b(?:gnomad|clinvar|hgmd|lovd|dbsnp|exac|bic|umd|"
    r"1000\s*genomes|ensembl|cosmic|leiden)\b"
    r"|\b(?:public|external|published|reference|online|literature)\b"
    r"\s+\S{0,20}\s*\b(?:databases?|registr(?:y|ies)|repositories|resources?)\b)"
)

# The identity is the object observed in an external resource. A mere
# database column or comparative frequency does not establish its origin.
_EXTERNAL_VARIANT_ORIGIN_RE = re.compile(
    rf"\b(?:variants?|mutations?|(?:nonsynonymous|synonymous|sequence|"
    rf"nucleotide|amino[- ]acid)\s+changes?)\b(?P<description>[^.;|]{{0,100}}?)"
    rf"\b(?:from|(?:observed|identified|detected|found|reported|listed|"
    rf"catalog(?:ued|ed))\s+(?:in|by))\s+(?:the\s+)?"
    rf"(?:{_EXTERNAL_REPOSITORY}|\b(?:exome\s+variant\s+server|(?-i:EVS))\b)",
    re.IGNORECASE,
)

# The study's own cohort, stated in the caption. When a caption says the table
# is this study's, no repository phrasing elsewhere in it should delete the
# rows: "catalogue of mutations found in the present study and their frequency
# in public databases" is a primary table with an annotation column.
_PRESENT_STUDY_CAPTION = (
    r"\b(?:present|current|this)\s+(?:study|cohort|series|report|work)\b"
    r"|\bour\s+(?:study|cohort|series|patients?|probands?|centre|center|"
    r"institution|registry|database)\b"
    r"|\b(?:identified|detected|found|observed|carried|screened)\s+in\s+"
    r"(?:our|the\s+present|this|"
    # "variants identified in probands" is by construction an observation this
    # study made, whatever annotation columns sit beside it.
    r"(?:the\s+|\d+\s+)?(?:probands?|patients?|cases?|carriers?|subjects?|"
    r"participants?|individuals?|famil(?:y|ies)|index\s+cases?))\b"
)


def _anchored_table_caption(candidates: list) -> str:
    """Return a table's caption from the lines above it, or "" if unanchored.

    Only a line carrying an explicit table label ("Table 3.", "### Table 3")
    counts. Treating the nearest few non-blank lines as a caption is a recall
    bug, not a heuristic: PDF two-column linearisation and PMC markdown both put
    arbitrary body prose — and de-piped table rows — directly above a table, so a
    sentence such as "Carriers were compared with the KCNQ1 cohort" silently
    rescopes an SCN5A table and every row is discarded. Measured on the cardiac
    gold set this dropped 22 rows across 1,490 PMIDs, including all nine gold
    variants of SCN5A 20541041.

    Unanchored yields NO scope, which is fail-open: attribution then rejects
    nothing, which is the correct direction for a recall-critical filter.
    """
    from pipeline.table_router import _TABLE_CAPTION_RE, _TABLE_HEADING_RE

    preceding = list(reversed(candidates))
    for pos, candidate in enumerate(preceding):
        if _TABLE_CAPTION_RE.match(candidate):
            return candidate
        if _TABLE_HEADING_RE.match(candidate):
            descriptive = preceding[pos - 1] if pos > 0 else ""
            if descriptive and not _TABLE_HEADING_RE.match(descriptive):
                return f"{candidate}. {descriptive}"
            return candidate
    return ""


class ExpertExtractor(BaseLLMCaller):
    """
    Tier 3: Expert-level extraction using the configured Tier-3 model cascade
    (``Settings.get_tier3_models``).
    Handles full-text papers and markdown tables to extract structured variant data.

    Prompts are defined in pipeline/prompts.py for easier maintenance.
    """

    def __init__(
        self,
        models: Optional[List[str]] = None,
        temperature: Optional[float] = None,
        max_tokens: Optional[int] = None,
        reasoning_effort: Optional[str] = None,
        tier_threshold: int = 1,
        fulltext_dir: Optional[str] = None,
    ):
        """
        Initialize the Expert Extractor.

        Args:
            models: List of LiteLLM model identifiers. If None, uses config (TIER3_MODELS).
            temperature: Model temperature. If None, uses config.
            max_tokens: Maximum tokens for response. If None, uses config.
            tier_threshold: If the first model finds fewer variants than this, the next model is tried.
            fulltext_dir: Directory where full-text/DATA_ZONES files are stored.
        """
        settings = get_settings()

        self.models = models or settings.get_tier3_models()
        self.temperature = (
            temperature if temperature is not None else settings.tier3_temperature
        )
        # Store the requested max tokens, but clamp per-model to avoid API errors
        self.requested_max_tokens = (
            max_tokens if max_tokens is not None else settings.tier3_max_tokens
        )
        self.max_tokens = self._clamp_max_tokens(
            self.models[0], self.requested_max_tokens
        )
        self.tier_threshold = tier_threshold
        self.fulltext_dir = fulltext_dir
        self.use_condensed = settings.scout_use_condensed
        self.enable_ensemble_qa = settings.enable_tier3_ensemble_qa
        self.adjudicator_models = settings.get_tier3_adjudicator_models()
        self.adjudication_risk_threshold = settings.tier3_adjudication_risk_threshold
        self.evidence_packet_max_chars = settings.tier3_evidence_packet_max_chars
        self.adjudication_max_tokens = settings.tier3_adjudication_max_tokens
        self.adjudicator_reasoning_effort = (
            settings.tier3_adjudicator_reasoning_effort
            if settings.tier3_adjudicator_reasoning_effort is not None
            else settings.tier3_reasoning_effort
        )
        self.verifier_reasoning_effort = (
            settings.tier3_verifier_reasoning_effort
            if settings.tier3_verifier_reasoning_effort is not None
            else self.adjudicator_reasoning_effort
        )
        self.max_verifier_cards = settings.tier3_max_verifier_cards
        # Table-router decision for the extraction attempt in flight; folded into
        # extraction_metadata so the routing call is auditable after the run.
        self._last_table_router_decision: Optional[Dict[str, Any]] = None
        # {id(ExtractionResult): [trace_id, ...]} for the extraction in flight.
        # Reset per `extract()` call; `pipeline/steps.py` uses a threading.local()
        # extractor, so one instance is never shared across concurrent papers.
        self._candidate_trace_ids: Dict[int, List[str]] = {}

        super().__init__(
            model=self.models[0],
            temperature=self.temperature,
            max_tokens=self.max_tokens,
            reasoning_effort=(
                reasoning_effort
                if reasoning_effort is not None
                else settings.tier3_reasoning_effort
            ),
        )
        logger.debug(
            f"ExpertExtractor initialized with models={self.models}, temp={self.temperature}, max_tokens={self.max_tokens}"
        )

    def _clamp_max_tokens(self, model: str, requested: int) -> int:
        """Clamp max_tokens to model-safe limits to avoid provider errors."""
        return clamp_max_tokens(model, requested)

    # Use centralized constant for minimum condensed size threshold
    MIN_CONDENSED_SIZE = MIN_CONDENSED_SIZE

    def _prepare_full_text(self, paper: Paper) -> str:
        """Canonicalize the extraction input through the shared text policy.

        This is the single funnel for every byte handed to LLM extraction, the
        table router and the regex scanner, so normalizing here means all four
        routes see one spelling of the source. The substitutions are
        presentational (see :mod:`utils.source_text`); prompts therefore change
        only where a cell previously carried a no-break space, non-breaking
        hyphen, zero-width joiner or fullwidth glyph.
        """
        return normalize_source_text(self._prepare_full_text_uncanonicalized(paper))

    def _prepare_full_text_uncanonicalized(self, paper: Paper) -> str:
        """
        Prepare full text for extraction.

        If scout_use_condensed is enabled and a DATA_ZONES.md file exists,
        prefer the condensed version for more focused extraction.

        IMPORTANT: Falls back to full text if DATA_ZONES.md is too small,
        as this indicates Data Scout failed to identify useful zones.
        """
        # Try to use condensed DATA_ZONES.md if enabled
        if self.use_condensed and paper.pmid:
            search_dirs = [self.fulltext_dir] if self.fulltext_dir else None
            zones_file = _find_data_zones_file(paper.pmid, search_dirs)

            if zones_file:
                try:
                    condensed_text = zones_file.read_text(encoding="utf-8")

                    # Check if condensed text is useful (not just headers/metadata)
                    # Look for actual data content, not just "No high-value data zones identified"
                    has_no_zones = (
                        "No high-value data zones identified" in condensed_text
                    )
                    is_too_small = len(condensed_text) < self.MIN_CONDENSED_SIZE

                    # Content-aware safety: reject DATA_ZONES that look "big
                    # enough" but don't even mention the target gene. Without
                    # this we can ship 600-byte zone files identifying
                    # off-target receptors as "high-value" and never see the
                    # real text. Skips when we can't determine the gene.
                    gene = (paper.gene_symbol or "").strip()
                    missing_gene = bool(
                        gene and gene.lower() not in condensed_text.lower()
                    )

                    if has_no_zones or is_too_small or missing_gene:
                        reason = (
                            "no zones identified"
                            if has_no_zones
                            else "too small"
                            if is_too_small
                            else f"target gene {gene!r} not mentioned"
                        )
                        logger.warning(
                            f"PMID {paper.pmid} - DATA_ZONES.md unusable "
                            f"({len(condensed_text)} chars, {reason}); "
                            f"falling back to full text"
                        )
                        print(
                            f"⚠ DATA_ZONES.md insufficient ({len(condensed_text)} chars, {reason}) - using full text instead"
                        )
                        # Fall through to use full text
                    elif (
                        condensed_text and len(condensed_text) > self.MIN_CONDENSED_SIZE
                    ):
                        lines = len(condensed_text.splitlines())
                        logger.info(
                            f"PMID {paper.pmid} - Using condensed {paper.pmid}_DATA_ZONES.md ({len(condensed_text)} chars)"
                        )
                        print(
                            f"Using {paper.pmid}_DATA_ZONES.md for extraction: {len(condensed_text):,} chars, {lines:,} lines"
                        )
                        return condensed_text
                except Exception as e:
                    logger.warning(
                        f"PMID {paper.pmid} - Failed to read {paper.pmid}_DATA_ZONES.md: {e}"
                    )

        # Fall back to paper.full_text
        if paper.full_text:
            lines = len(paper.full_text.splitlines())
            print(
                f"Using {paper.pmid}_FULL_CONTEXT.md for extraction: {len(paper.full_text):,} chars, {lines:,} lines"
            )
            return paper.full_text
        elif paper.abstract:
            logger.warning(
                f"PMID {paper.pmid} - Full text not available, using abstract only"
            )
            print(f"Using ABSTRACT ONLY for extraction: {len(paper.abstract):,} chars")
            return f"[ABSTRACT ONLY - FULL TEXT NOT AVAILABLE]\n\n{paper.abstract}"
        else:
            return "[NO TEXT AVAILABLE]"

    def _merge_segments(self, segments: List[tuple], total_lines: int) -> List[tuple]:
        """Merge overlapping (start, end) line index segments."""
        if not segments:
            return []
        merged = []
        for start, end in sorted(segments, key=lambda x: x[0]):
            start = max(0, start)
            end = min(total_lines, end)
            if not merged or start > merged[-1][1]:
                merged.append([start, end])
            else:
                merged[-1][1] = max(merged[-1][1], end)
        return [(s, e) for s, e in merged]

    _TABLE_CAPTION_START_RE = re.compile(
        r"^\s*(?:(?:\*{1,2}|#{1,6})\s*)?"
        r"(?:supplemental|supplementary|online|e)?\s*table\s+[A-Z]?\d",
        re.I,
    )

    def _gene_focused_truncation(
        self,
        full_text: str,
        gene_symbol: Optional[str],
        max_chars: int,
        context_window: int = GENE_CONTEXT_WINDOW_LINES,
    ) -> Optional[str]:
        """
        Prioritize slices that mention the target gene or contain gene-specific tables.
        Returns concatenated segments if they fit within max_chars; otherwise None.
        """
        if not gene_symbol:
            return None

        lines = full_text.splitlines()
        lower_gene = gene_symbol.lower()
        segments: List[tuple] = []
        # Mutation/variant tables whose caption never names the gene (e.g.
        # "Supplemental Table 1: LQT1 and LQT2 Mutations by Location and
        # Amino Acid Coding") used to vanish here: no gene symbol within the
        # context window means no segment, and the paper's entire mutation
        # table missed the prompt. Capture such captioned table blocks as
        # SECONDARY segments — gene-anchored segments keep priority, and
        # table blocks only fill whatever budget remains.
        secondary_segments: List[tuple] = []

        def table_block_end(caption_idx: int) -> int:
            end = caption_idx + 1
            while end < len(lines) and (
                lines[end].strip() == ""
                or lines[end].lstrip().startswith("|")
                or lines[end].strip().startswith("*")
            ):
                end += 1
            return end

        for idx, line in enumerate(lines):
            lower_line = line.lower()

            # Capture any table caption that pairs the gene with a table label
            if "table" in lower_line and lower_gene in lower_line:
                segments.append((max(0, idx - 5), table_block_end(idx)))
                continue

            # Generic gene mentions get a surrounding window
            if lower_gene in lower_line:
                segments.append((max(0, idx - context_window), idx + context_window))
                continue

            # Gene-less mutation-table captions: keep the caption + its table
            # body only (no prose window), behind the gene-anchored segments.
            # Caption-anchored (line starts with a table label and is short) so
            # a prose sentence mentioning "Supplemental Table 1" never counts.
            stripped = line.strip()
            if (
                len(stripped) < 200
                and self._TABLE_CAPTION_START_RE.match(stripped)
                and re.search(r"\b(mutation|variant|genotype)s?\b", lower_line)
            ):
                end = table_block_end(idx)
                if end == idx + 1:
                    # PDF-wrapped plain-text table body: one cell per line, no
                    # markdown pipes. Scan to the next heading or float
                    # caption, hard-capped, and require digit-bearing lines so
                    # a prose block can never masquerade as a table body.
                    limit = min(len(lines), idx + 1 + 500)
                    end = idx + 1
                    while end < limit:
                        nxt = lines[end].strip()
                        if nxt.startswith("#"):
                            break
                        if self._TABLE_CAPTION_START_RE.match(nxt) or re.match(
                            r"(?i)^figure\s+[A-Z]?\d", nxt
                        ):
                            break
                        end += 1
                    body = [probe for probe in lines[idx + 1 : end] if probe.strip()]
                    digit_lines = sum(
                        1 for probe in body if any(c.isdigit() for c in probe)
                    )
                    # A table body is digit-dense; prose after a caption is not.
                    if digit_lines < 3 or not body or digit_lines / len(body) < 0.3:
                        end = idx + 1
                if end > idx + 1:
                    secondary_segments.append((idx, end))

        merged = self._merge_segments(segments, len(lines))
        if not merged:
            return None

        merged_secondary = self._merge_segments(secondary_segments, len(lines))
        # Reserve a bounded slice of the budget for the mutation-table blocks:
        # gene-anchored prose windows otherwise exhaust max_chars before the
        # paper's actual mutation table gets a single character.
        header = f"[GENE-FOCUSED TRUNCATION for {gene_symbol}]\n\n"
        separator_cost = 7  # "\n\n---\n\n" between pieces
        budget = max_chars - len(header)
        outside_spans = [
            (start, end)
            for start, end in merged_secondary
            if not any(start >= p_start and end <= p_end for p_start, p_end in merged)
        ]
        span_size = lambda start, end: len("\n".join(lines[start:end])) + separator_cost  # noqa: E731
        naive_reserve = sum(span_size(s_, e_) for s_, e_ in outside_spans)
        primary_total = sum(span_size(s_, e_) for s_, e_ in merged)
        if primary_total > budget - min(naive_reserve, max_chars // 4):
            # A primary cut is coming, so table spans nominally covered by a
            # primary window may still be lost — reserve for them too.
            naive_reserve = sum(span_size(s_, e_) for s_, e_ in merged_secondary)
        reserved = min(naive_reserve, max_chars // 4)
        primary_budget = budget - reserved

        pieces = []
        total_len = 0
        fully_emitted: List[tuple] = []
        for start, end in merged:
            block = "\n".join(lines[start:end])
            block_len = len(block) + separator_cost
            if total_len + block_len > primary_budget:
                # Add as much as possible from this block
                remaining = primary_budget - total_len - separator_cost
                if remaining <= 0:
                    break
                block = block[:remaining]
                pieces.append(block)
                total_len += len(block) + separator_cost
                break
            pieces.append(block)
            fully_emitted.append((start, end))
            total_len += block_len
            if total_len >= primary_budget:
                break
        # A secondary block is skipped only when the budgeted primary output
        # actually carried it — nominal window coverage that the budget cut
        # away does not count.
        for start, end in merged_secondary:
            if any(
                start >= p_start and end <= p_end for p_start, p_end in fully_emitted
            ):
                continue
            block = "\n".join(lines[start:end])
            block_len = len(block) + separator_cost
            if total_len + block_len > budget:
                remaining = budget - total_len - separator_cost
                if remaining <= 0:
                    break
                block = block[:remaining]
                block_len = len(block) + separator_cost
            pieces.append(block)
            total_len += block_len
            if total_len >= budget:
                break

        focused = header + "\n\n---\n\n".join(pieces)
        return focused[:max_chars] if focused else None

    def _truncate_text_for_prompt(
        self,
        full_text: str,
        gene_symbol: Optional[str] = None,
        max_chars: int = TEXT_TRUNCATION_MAX_CHARS,
    ) -> str:
        """
        Keep three slices (head/mid/tail) so large supplemental tables aren't dropped.
        The middle slice is centered on the last table/supplement mention when found.
        """
        if len(full_text) <= max_chars:
            return full_text

        focused = self._gene_focused_truncation(full_text, gene_symbol, max_chars)
        if focused:
            return focused

        marker = "\n\n[TRUNCATED FOR PROMPT - non-adjacent segments preserved to keep tables]\n\n"
        mid_header = "### MIDDLE SEGMENT (around tables/supplements) ###\n"
        tail_header = "### TRAILING SEGMENT ###\n"

        # Allocate space across three segments
        fixed_overhead = len(marker) * 2 + len(mid_header) + len(tail_header)
        available = max_chars - fixed_overhead
        if available < 0:
            available = max_chars

        # Distribute roughly evenly
        head_len = available // 3
        mid_len = available // 3
        tail_len = available - head_len - mid_len

        lower_text = full_text.lower()

        # Anchor the middle slice near the last table/supplement mention
        anchors = [
            lower_text.rfind("table 2"),
            lower_text.rfind("table"),
            lower_text.rfind("supplement"),
        ]
        anchor_idx = max(anchors)
        if anchor_idx == -1:
            anchor_idx = len(full_text) // 2

        mid_start = max(0, anchor_idx - mid_len // 2)
        mid_chunk = full_text[mid_start : mid_start + mid_len]

        truncated = (
            f"{full_text[:head_len]}"
            f"{marker}"
            f"{mid_header}"
            f"{mid_chunk}"
            f"{marker}"
            f"{tail_header}"
            f"{full_text[-tail_len:]}"
        )

        return truncated[:max_chars]

    def _estimate_table_rows(self, full_text: str) -> int:
        """
        Estimate how many rows of tabular data are present.

        This is used to detect when we're looking at a large variant table so
        we can be more aggressive about rerunning extraction with stronger
        models if the first attempt undercounts variants.
        """
        count = 0
        for line in full_text.splitlines():
            stripped = line.strip()
            # Count lines that look like real table rows (multiple columns)
            if stripped.startswith("|") and stripped.count("|") >= TABLE_MIN_COLUMNS:
                count += 1
        return count

    @staticmethod
    def _estimate_range(point: int | None, *, low: int | None = None) -> dict:
        if point is None:
            return {"low": None, "point": None, "high": None}
        point = max(0, int(point))
        if point == 0:
            return {"low": 0, "point": 0, "high": 0}
        low_value = max(0, int(low if low is not None else max(0, point // 2)))
        high_value = max(point, int(point * 1.5) + 2)
        return {"low": low_value, "point": point, "high": high_value}

    @staticmethod
    def _markdown_cells(line: str) -> list[str]:
        stripped = line.strip()
        if not stripped.startswith("|"):
            return []
        return [cell.strip() for cell in stripped.strip("|").split("|")]

    @staticmethod
    def _looks_like_separator_row(cells: list[str]) -> bool:
        return bool(cells) and all(
            re.fullmatch(r":?-{2,}:?", cell or "") for cell in cells
        )

    def _estimate_markdown_count_columns(
        self, full_text: str
    ) -> tuple[dict, list[str]]:
        """Return rough count-column sums from markdown tables.

        These are loose paper-level estimates, not extracted facts. They only
        drive fallback/adjudication priority.
        """
        totals = {"carriers": 0, "affected": 0, "unaffected": 0}
        seen = {"carriers": False, "affected": False, "unaffected": False}
        risk_flags: list[str] = []
        lines = full_text.splitlines()
        for idx, line in enumerate(lines):
            header = self._markdown_cells(line)
            if not header or idx + 1 >= len(lines):
                continue
            separator = self._markdown_cells(lines[idx + 1])
            if not self._looks_like_separator_row(separator):
                continue

            column_roles: dict[int, str] = {}
            for col_idx, label in enumerate(header):
                normalized = re.sub(r"[^a-z0-9]+", "", label.lower())
                if not normalized:
                    continue
                if any(
                    token in normalized
                    for token in ("screened", "tested", "cohort", "sample", "family")
                ):
                    risk_flags.append(f"possible_denominator_column:{label}")
                    continue
                if "unaffected" in normalized or "asymptomatic" in normalized:
                    column_roles[col_idx] = "unaffected"
                elif "affected" in normalized or "symptomatic" in normalized:
                    column_roles[col_idx] = "affected"
                elif "control" in normalized or "healthy" in normalized:
                    column_roles[col_idx] = "unaffected"
                    risk_flags.append(f"control_column:{label}")
                elif "case" in normalized:
                    column_roles[col_idx] = "affected"
                    risk_flags.append(f"case_column:{label}")
                elif any(
                    token in normalized
                    for token in ("carrier", "patient", "proband", "individual")
                ):
                    column_roles[col_idx] = "carriers"

            if not column_roles:
                continue

            for row in lines[idx + 2 :]:
                cells = self._markdown_cells(row)
                if not cells:
                    break
                if len(cells) < len(header):
                    continue
                for col_idx, role in column_roles.items():
                    if col_idx >= len(cells):
                        continue
                    match = re.search(r"\b\d{1,5}\b", cells[col_idx].replace(",", ""))
                    if not match:
                        continue
                    value = int(match.group(0))
                    if value > 10000:
                        risk_flags.append(f"implausible_count_cell:{header[col_idx]}")
                        continue
                    totals[role] += value
                    seen[role] = True

        estimates = {
            role: self._estimate_range(totals[role], low=totals[role])
            if seen[role]
            else self._estimate_range(None)
            for role in totals
        }
        return estimates, sorted(set(risk_flags))

    def _estimate_paper_census(
        self,
        full_text: str,
        gene_symbol: Optional[str],
        *,
        table_row_hint: Optional[int] = None,
        scanner_variant_count: int = 0,
        table_hint_variant_count: int = 0,
    ) -> dict[str, Any]:
        """Build a cheap, approximate paper census used only for escalation.

        The census estimates rough ranges for variant rows and counts. It does
        not write extracted facts; downstream code uses it to decide whether a
        paper/claim needs fallback or adjudication.
        """
        text = full_text or ""
        table_rows = (
            table_row_hint
            if table_row_hint is not None
            else self._estimate_table_rows(text)
        )
        protein_tokens = {
            match.group(0)
            for match in re.finditer(
                r"\b(?:p\.)?(?:[A-Z][a-z]{2}|[A-Z])\d{1,5}(?:[A-Z][a-z]{2}|[A-Z]|\*|Ter|fs|del|dup|ins)\b",
                text,
            )
        }
        cdna_tokens = {
            match.group(0)
            for match in re.finditer(
                r"\bc\.\d+(?:[+-]\d+)?(?:[ACGT]>[ACGT]|del|dup|ins|_\d+del)\b",
                text,
                flags=re.IGNORECASE,
            )
        }
        variant_token_count = len(protein_tokens | cdna_tokens)

        count_estimates, count_risks = self._estimate_markdown_count_columns(text)
        basis: list[str] = []
        risk_flags: list[str] = list(count_risks)
        if table_rows:
            basis.append("markdown_table_rows")
        if variant_token_count:
            basis.append("variant_tokens")
        if scanner_variant_count:
            basis.append("regex_scanner_candidates")
        if table_hint_variant_count:
            basis.append("deterministic_table_hints")
        if any(value["point"] is not None for value in count_estimates.values()):
            basis.append("count_columns")
        if self._source_has_missing_table_bodies(text):
            risk_flags.append("source_mentions_tables_but_no_table_bodies")

        gene = (gene_symbol or "").strip()
        if gene and gene.lower() not in text.lower():
            risk_flags.append("no_target_gene_mention")

        variant_point = max(
            table_rows or 0,
            variant_token_count,
            scanner_variant_count,
            table_hint_variant_count,
        )
        variant_low = max(
            table_hint_variant_count,
            min(
                value
                for value in (
                    variant_point,
                    variant_token_count or variant_point,
                    table_rows or variant_point,
                )
                if value is not None
            )
            if variant_point
            else 0,
        )
        unique_point = max(
            variant_token_count, scanner_variant_count, table_hint_variant_count
        )
        if not unique_point and variant_point:
            unique_point = max(1, min(variant_point, table_rows or variant_point))

        if count_estimates["carriers"]["point"] is None and variant_point:
            count_estimates["carriers"] = {
                "low": 0,
                "point": variant_point,
                "high": max(variant_point, variant_point * 2),
            }
            basis.append("row_count_proxy")
            risk_flags.append("no_explicit_carrier_count_columns")

        if not basis:
            confidence = "low"
        elif "count_columns" in basis and (
            "variant_tokens" in basis or table_hint_variant_count
        ):
            confidence = "medium"
        elif "markdown_table_rows" in basis or "variant_tokens" in basis:
            confidence = "medium"
        else:
            confidence = "low"

        return {
            "version": "deterministic_v1",
            "confidence": confidence,
            "basis": sorted(set(basis)),
            "risk_flags": sorted(set(risk_flags)),
            "signals": {
                "markdown_table_rows": table_rows,
                "variant_token_count": variant_token_count,
                "scanner_variant_count": scanner_variant_count,
                "table_hint_variant_count": table_hint_variant_count,
            },
            "estimated_variant_rows": self._estimate_range(
                variant_point, low=variant_low
            ),
            "estimated_unique_variants": self._estimate_range(
                unique_point, low=min(unique_point, variant_low) if unique_point else 0
            ),
            "estimated_carriers": count_estimates["carriers"],
            "estimated_affected": count_estimates["affected"],
            "estimated_unaffected": count_estimates["unaffected"],
        }

    @staticmethod
    def _variants_have_count_observation(variants: List[dict]) -> bool:
        """True when any parsed table row already carries a patient count."""
        for variant in variants:
            penetrance = variant.get("penetrance_data") or {}
            patients = variant.get("patients") or {}
            if any(
                penetrance.get(field) is not None
                for field in (
                    "total_carriers_observed",
                    "affected_count",
                    "unaffected_count",
                )
            ):
                return True
            if isinstance(patients, dict) and patients.get("count") is not None:
                return True
        return False

    @staticmethod
    def _census_saw_explicit_count_columns(census: Optional[dict]) -> bool:
        """True when the cheap census summed a carrier/patient-like column."""
        if not census:
            return False
        basis = set(census.get("basis") or [])
        flags = set(census.get("risk_flags") or [])
        return (
            "count_columns" in basis
            and "no_explicit_carrier_count_columns" not in flags
        )

    def _allow_deterministic_table_short_circuit(
        self,
        parsed_variants: List[dict],
        paper_census: dict,
        min_variants: int,
    ) -> bool:
        """Refuse the LLM bypass when identities landed but counts did not.

        PMID 26496715 is the type specimen: the census sees ``No. of patients``
        and the parser emits the mutation-list identities, then the large-table
        short-circuit ships those rows as the final extract with NULL counts.
        Fall through to router/LLM instead of blessing the half-parse.
        """
        if len(parsed_variants) < min_variants:
            return False
        if self._census_saw_explicit_count_columns(
            paper_census
        ) and not self._variants_have_count_observation(parsed_variants):
            logger.info(
                "Refusing deterministic table short-circuit: census saw count "
                "columns but parsed %d identities carry no counts",
                len(parsed_variants),
            )
            return False
        return True

    def _extract_variants_from_tables(
        self, full_text: str, gene_symbol: Optional[str]
    ) -> List[dict]:
        """
        Extract variants directly from markdown tables using regex patterns.

        This is a supplemental extraction pass that catches variants the LLM might miss,
        especially in large tables with many rows.

        Returns a list of minimal variant dicts.

        RE-ENABLED (2026-02-10): Now uses VariantNormalizer.is_non_target_variant()
        to filter out non-target gene variants (TP53, KRAS, BRAF hotspots etc.) and
        validates position against gene-specific protein length.
        """
        from utils.variant_normalizer import (
            VariantNormalizer,
            normalize_variant,
            protein_substitution_frameshift_alias,
        )

        if not gene_symbol:
            return []

        # Create normalizer for validation
        normalizer = VariantNormalizer(gene_symbol)
        target_gene = gene_symbol.upper()

        variants = []
        seen_variants = set()
        filtered_count = 0
        row_gene_filtered_count = 0

        # Pre-process: normalize Unicode arrows (same as variant_scanner)
        full_text = (
            full_text.replace("\u2192", ">")
            .replace("\u2190", "<")
            .replace("\u21d2", ">")
            .replace("\\_", "_")
            .replace("\\*", "*")
        )

        # Variant patterns to look for in table cells
        protein_pattern = re.compile(
            r"p\.\(?("
            r"(?:[A-Z][a-z]{2}|[A-Z])\d{1,4}"
            r"(?:_(?:[A-Z][a-z]{2}|[A-Z])\d{1,4})?"
            r"(?:"
            r"(?:[A-Z][a-z]{2}|[A-Z*])(?:fs(?:Ter|X|\*)?\d*)?|"
            r"fs(?:Ter|X|\*)?\d*|"
            r"del|dup|ins(?:[A-Z][a-z]{2}|[A-Z])*"
            r")"
            r")\)?",
            re.IGNORECASE,
        )
        cdna_pattern = re.compile(
            r"c\.\s*("
            r"\d+\s*(?:[+-]\s*\d+)?"
            r"(?:\s*[_-]\s*\d+\s*(?:[+-]\s*\d+)?)?"
            r"(?:\s*[ACGT]\s*>\s*[ACGT]"
            r"|\s*(?:"
            r"del(?:\s*(?:[ACGT]+|\d+))?(?:\s*ins\s*(?:[ACGT]+|\d+))?"
            r"|dup(?:\s*(?:[ACGT]+|\d+))?"
            r"|ins\s*(?:[ACGT]+|\d+)"
            r"))"
            r")",
            re.IGNORECASE,
        )
        short_protein_pattern = re.compile(r"\b([A-Z]\d{2,4}(?:[A-Z*]|fs|del|dup))\b")

        def genes_mentioned_in_cells(cells: list[str]) -> set[str]:
            genes = set()
            for cell in cells:
                searchable = re.sub(r"[*_`\\]", " ", cell)
                searchable_upper = searchable.upper()
                for alias, official in self.TABLE_LABEL_GENE_ALIASES.items():
                    if re.search(
                        rf"(?<![A-Z0-9]){re.escape(alias)}(?![A-Z0-9])",
                        searchable_upper,
                    ):
                        genes.add(official)
                for gene in known_gene_aliases(include_query_aliases=False):
                    if gene_alias_regex(gene, include_query_aliases=False).search(
                        searchable
                    ):
                        genes.add(gene)
                for explicit_gene in self.TABLE_LABEL_EXPLICIT_GENES:
                    if re.search(
                        rf"(?<![A-Z0-9]){re.escape(explicit_gene)}(?![A-Z0-9])",
                        searchable_upper,
                    ):
                        genes.add(explicit_gene)
            return genes

        def grouped_header_gene_scopes(cells: list[str]) -> list[set[str]]:
            """Bind grouped multi-gene headers to their descendant columns.

            JATS commonly renders a two-level header as ``BRCA1 | | | BRCA2
            | |`` followed by repeated ``Exon | Nucleotide | Count`` labels.
            Row-level gene scope is ambiguous in that layout; the nearest gene
            heading to the left is the only safe attribution for each column.
            Require at least two distinct header genes before carrying a scope
            across blank cells so ordinary single-gene headers are unaffected.
            """

            anchors: list[set[str]] = []
            distinct: set[str] = set()
            for cell in cells:
                found = genes_mentioned_in_cells([cell])
                anchor = found if len(found) == 1 else set()
                anchors.append(anchor)
                distinct.update(anchor)
            if len(distinct) < 2:
                return []

            scopes: list[set[str]] = []
            current: set[str] = set()
            for anchor in anchors:
                if anchor:
                    current = set(anchor)
                scopes.append(set(current))
            return scopes

        active_table_genes: set[str] = set()

        # Table/row provenance bookkeeping. The scanner already walks each markdown
        # row, so it knows which table block and row a hit came from — thread that
        # through instead of the old constant "Table (regex extraction)". Every hit
        # then carries a within-paper locator (source_table / source_row /
        # source_column + the verbatim row) that migrate_to_sqlite folds into
        # fact_provenance.
        table_ordinal = 0
        row_ordinal = 0
        in_table = False
        header_cells: List[str] = []
        header_gene_scopes: List[set[str]] = []
        header_gene_indices: List[int] = []
        carried_gene_cells: Dict[int, str] = {}
        current_table_label: Optional[str] = None
        current_table_caption = ""
        current_source_file: Optional[str] = None
        caption_candidates: List[str] = []
        table_label_re = re.compile(
            r"((?:Supplementary\s+|Supplemental\s+|Supp\.?\s+)?(?:e|S)?"
            r"Table\s+S?\d+[A-Za-z]?)",
            re.IGNORECASE,
        )

        def _table_label(candidates: List[str]) -> Optional[str]:
            for candidate in reversed(candidates):
                found = table_label_re.search(candidate)
                if found:
                    return re.sub(r"\s+", " ", found.group(1)).strip()
            return None

        def _column_ref(
            row_cells: List[str],
            head_cells: List[str],
            header_row: bool,
            needle: str,
        ) -> Optional[str]:
            for idx, cell in enumerate(row_cells):
                if _cell_contains_notation(cell, needle):
                    if not header_row and idx < len(head_cells) and head_cells[idx]:
                        return head_cells[idx][:80]
                    return f"column {idx + 1}"
            return None

        def _column_gene_scope(row_cells: List[str], needle: str) -> set[str]:
            if not header_gene_scopes:
                return set()
            for idx, cell in enumerate(row_cells):
                if _cell_contains_notation(cell, needle) and idx < len(
                    header_gene_scopes
                ):
                    return header_gene_scopes[idx]
            return set()

        def _cell_contains_notation(cell: str, needle: str) -> bool:
            """Match a notation token without suffix collisions across columns."""

            if not needle:
                return False
            return bool(
                re.search(
                    rf"(?<![A-Za-z0-9]){re.escape(needle)}(?![A-Za-z0-9])",
                    cell,
                    re.IGNORECASE,
                )
            )

        def _table_variant(
            notation_key: str,
            notation: str,
            *,
            source_location: str,
            source_table: Optional[str],
            source_row: str,
            row_index: Optional[int],
            source_column: Optional[str],
            evidence_quote: str,
            source_notation: Optional[str] = None,
        ) -> dict:
            variant = {
                "gene_symbol": gene_symbol,
                notation_key: notation,
                "source_location": source_location,
                # Explicit layer so the improved location text never re-classifies
                # these away from regex_table (guardrails + scoring depend on it).
                "source_layer": "regex_table",
            }
            # Verbatim token as written in the paper, kept beside the normalized
            # notation for traceability (persisted to variant_papers.source_notation).
            if source_notation:
                variant["source_notation"] = source_notation
            if notation_key == "protein_notation" and evidence_quote:
                # A regex pass emits cDNA and protein hits independently. When
                # one clinical row contains exactly one cDNA identity, bind it
                # to the protein hit so the later identity merge can recognize
                # both as the same source variant. Without this, aliases such
                # as V231S beside c.690dup became extra variants even though the
                # LLM had already extracted c.690dup/p.Val231Serfs*25.
                row_cdnas = {
                    re.sub(r"\s+", "", f"c.{match.group(1)}")
                    for match in cdna_pattern.finditer(evidence_quote)
                }
                if len(row_cdnas) == 1:
                    variant["cdna_notation"] = next(iter(row_cdnas))
            if source_table:
                variant["source_table"] = source_table
            if current_table_caption:
                variant["source_table_caption"] = current_table_caption
            if header_cells:
                variant["source_table_headers"] = list(header_cells)
            if source_row:
                variant["source_row"] = source_row
            if row_index is not None:
                variant["row_ordinal"] = row_index
            if source_column:
                variant["source_column"] = source_column
            if evidence_quote:
                variant["evidence_quote"] = evidence_quote
            if current_source_file:
                variant["source_file"] = current_source_file
            return variant

        # Find all markdown table rows
        for line in full_text.splitlines():
            line = line.strip()
            if not line.startswith("|"):
                active_table_genes = set()
                in_table = False
                if line:
                    nested_file = re.match(
                        r"^#{1,6}\s+Nested\s+file:\s*(?P<filename>.+?)"
                        r"(?:\s*\|\s*Sheet\b.*)?$",
                        line,
                        re.IGNORECASE,
                    )
                    if nested_file:
                        current_source_file = Path(
                            nested_file.group("filename").strip()
                        ).name
                    caption_candidates.append(line)
                    del caption_candidates[:-3]  # keep only the last 3 lines
                continue
            if set(line) <= {"|", "-", " ", ":"}:  # Skip separator rows
                continue

            cells = [cell.strip() for cell in line.strip("|").split("|")]

            # First pipe row of a block is its header; the rest are data rows.
            if not in_table:
                in_table = True
                table_ordinal += 1
                row_ordinal = 0
                header_cells = cells
                header_gene_scopes = grouped_header_gene_scopes(cells)
                header_gene_indices = [
                    idx
                    for idx, cell in enumerate(cells)
                    if re.search(
                        r"\bgene(?:\s+(?:symbol|name))?s?\b",
                        re.sub(r"[*_`\\]", " ", cell),
                        re.IGNORECASE,
                    )
                ]
                carried_gene_cells = {}
                current_table_label = _table_label(caption_candidates)
                current_table_caption = _anchored_table_caption(caption_candidates)
                # Seed the table's gene scope from its CAPTION, not just its
                # label. `_table_label` keeps only the matched "Table 1" group
                # and throws the descriptive sentence away, so a table captioned
                # "Mutations in BRCA1 gene in Slovenian population" carried no
                # gene signal at all. A table with no gene column and no in-band
                # divider row (PMID 21232165 Tables 1 and 4) then had nothing to
                # filter on and every row inherited the run's target gene.
                #
                # Seeding rather than hard-rejecting is deliberate: a caption
                # naming BOTH genes ("Polymorphisms in BRCA1 and BRCA2 genes")
                # must stay open, and the in-band divider assignment below
                # overwrites this seed when the table partitions itself.
                # Anchored, for the same reason as _source_gene_attribution:
                # an unanchored seed lets one prose sentence naming another gene
                # delete every row of a table whose rows carry no gene of their
                # own. Verified: "compared with the KCNQ1 cohort" above an
                # SCN5A table returned 0 of 2 rows.
                active_table_genes = self._gene_scope_from_table_label(
                    current_table_caption
                )
                caption_candidates = []
                is_header_row = True
            else:
                is_header_row = False
                row_ordinal += 1

            # A named Gene column is open-vocabulary row attribution. Do not
            # depend on the small built-in metadata roster here: panel papers
            # routinely contain genes that GVF has never processed before.
            # Forward-fill blank cells for markdown rowspan-style tables, then
            # reject any explicitly non-target row before regex hits are stamped
            # with the requested gene. PMID 42001268 exposed the failure mode:
            # SOX17/ATP13A3/TBX4/EIF2AK4 rows were otherwise relabeled BMPR2.
            if not is_header_row and header_gene_indices:
                row_gene_cells: list[str] = []
                for idx in header_gene_indices:
                    raw_gene_cell = cells[idx].strip() if idx < len(cells) else ""
                    if raw_gene_cell and re.search(r"[A-Za-z0-9]", raw_gene_cell):
                        carried_gene_cells[idx] = raw_gene_cell
                    else:
                        raw_gene_cell = carried_gene_cells.get(idx, "")
                    if raw_gene_cell:
                        row_gene_cells.append(raw_gene_cell)
                if row_gene_cells and not any(
                    gene_alias_regex(target_gene, include_query_aliases=False).search(
                        cell
                    )
                    for cell in row_gene_cells
                ):
                    row_gene_filtered_count += 1
                    continue

            mentioned_genes = genes_mentioned_in_cells(cells)
            if mentioned_genes:
                active_table_genes = mentioned_genes

            row_genes = []
            for cell in cells:
                normalized_cell = re.sub(r"[^A-Za-z0-9]", "", cell).upper()
                row_gene = self.TABLE_LABEL_GENE_ALIASES.get(normalized_cell)
                if not row_gene and normalized_cell in self.TABLE_LABEL_EXPLICIT_GENES:
                    row_gene = normalized_cell
                if row_gene:
                    row_genes.append(row_gene)
                row_genes.extend(genes_mentioned_in_cells([cell]))
            context_genes = set(row_genes) or active_table_genes
            if context_genes and target_gene not in context_genes:
                row_gene_filtered_count += 1
                continue

            # Per-row provenance shared by every hit found in this row.
            row_label = (
                "header"
                if is_header_row
                else (next((c for c in cells if c), "") or f"row {row_ordinal}")[:120]
            )
            row_index = None if is_header_row else row_ordinal
            row_quote = line[:300]
            if current_table_label:
                loc_str = f"{current_table_label} (regex extraction)"
            else:
                loc_str = f"Table (regex extraction), block {table_ordinal}" + (
                    "" if is_header_row else f", row {row_ordinal}"
                )

            # Extract variants from this row
            # Look for protein notation
            row_long_proteins = [
                f"p.{protein_match.group(1)}"
                for protein_match in protein_pattern.finditer(line)
            ]
            for match in protein_pattern.finditer(line):
                notation = f"p.{match.group(1)}"
                column_scope = _column_gene_scope(cells, match.group(1))
                if column_scope and target_gene not in column_scope:
                    filtered_count += 1
                    continue
                normalized = normalize_variant(notation, gene_symbol)

                # Validate: skip non-target gene variants
                is_non_target, reason = normalizer.is_non_target_variant(normalized)
                if is_non_target:
                    filtered_count += 1
                    logger.debug(f"Table regex: filtered {notation} - {reason}")
                    continue

                if normalized not in seen_variants:
                    seen_variants.add(normalized)
                    variants.append(
                        _table_variant(
                            "protein_notation",
                            normalized,
                            source_location=loc_str,
                            source_table=current_table_label,
                            source_row=row_label,
                            row_index=row_index,
                            source_column=_column_ref(
                                cells, header_cells, is_header_row, match.group(1)
                            ),
                            evidence_quote=row_quote,
                            source_notation=notation,
                        )
                    )

            # Look for cDNA notation
            for match in cdna_pattern.finditer(line):
                source_notation = f"c.{match.group(1)}"
                notation = re.sub(r"\s+", "", source_notation)
                column_scope = _column_gene_scope(cells, match.group(1))
                if column_scope and target_gene not in column_scope:
                    filtered_count += 1
                    continue
                if notation not in seen_variants:
                    seen_variants.add(notation)
                    variants.append(
                        _table_variant(
                            "cdna_notation",
                            notation,
                            source_location=loc_str,
                            source_table=current_table_label,
                            source_row=row_label,
                            row_index=row_index,
                            source_column=_column_ref(
                                cells, header_cells, is_header_row, match.group(1)
                            ),
                            evidence_quote=row_quote,
                            source_notation=source_notation,
                        )
                    )

            # Look for short protein notation (A561V)
            for match in short_protein_pattern.finditer(line):
                notation = match.group(1)
                # Skip if it looks like a figure/table reference (e.g., "S1", "T1")
                if len(notation) < 4:
                    continue

                column_scope = _column_gene_scope(cells, match.group(1))
                if column_scope and target_gene not in column_scope:
                    filtered_count += 1
                    continue

                normalized = normalize_variant(notation, gene_symbol)
                if any(
                    protein_substitution_frameshift_alias(notation, long_protein)
                    for long_protein in row_long_proteins
                ):
                    # A compact token in the same row/cell is commonly the
                    # parenthetical alias of a richer p.HGVS frameshift. Keep
                    # the richer identity only when ref, position, and alt all
                    # match; codon-only suppression can delete a real event.
                    continue

                # Validate: skip non-target gene variants
                is_non_target, reason = normalizer.is_non_target_variant(normalized)
                if is_non_target:
                    filtered_count += 1
                    logger.debug(f"Table regex: filtered {notation} - {reason}")
                    continue

                if normalized not in seen_variants:
                    seen_variants.add(normalized)
                    variants.append(
                        _table_variant(
                            "protein_notation",
                            normalized,
                            source_location=loc_str,
                            source_table=current_table_label,
                            source_row=row_label,
                            row_index=row_index,
                            source_column=_column_ref(
                                cells, header_cells, is_header_row, match.group(1)
                            ),
                            evidence_quote=row_quote,
                            source_notation=notation,
                        )
                    )

        if variants:
            logger.info(
                f"Table regex extraction found {len(variants)} variants "
                f"(filtered {filtered_count} non-target, "
                f"{row_gene_filtered_count} off-target gene rows)"
            )
        return variants

    @staticmethod
    def _table_variant_label(variant: dict) -> str:
        """Return the most useful human-readable identity for a table candidate."""
        return str(
            variant.get("cdna_notation")
            or variant.get("protein_notation")
            or variant.get("structural_description")
            or variant.get("source_notation")
            or "<unnamed>"
        )

    @staticmethod
    def _table_candidate_target_evidence(evidence_quote: str) -> str:
        """Return only the candidate row from a bounded markdown audit packet.

        Markdown candidates deliberately retain their header and adjacent rows
        for audit.  Those neighbors are not attribution evidence about the
        candidate itself.  Other producers quote only their target row and
        therefore fall back to the original text unchanged.
        """
        evidence = str(evidence_quote or "")
        target_parts: list[str] = []
        in_target = False
        for line in evidence.splitlines():
            if line.startswith("Target row:"):
                in_target = True
                target_parts.append(line.split(":", 1)[1].lstrip())
                continue
            if not in_target:
                continue
            if line.startswith(("Header:", "Previous row:", "Next row:")):
                break
            target_parts.append(line)
        return "\n".join(target_parts) if in_target else evidence

    @classmethod
    def _table_candidate_gene_evidence(cls, evidence_quote: str) -> str:
        """Exclude neighboring rows while preserving gene-bearing headers.

        A header can encode one column per gene.  Until a producer supplies an
        exact source column binding, retaining those header genes makes the
        fallback fail closed.  Previous and next data rows, however, must never
        contaminate the target row.
        """
        evidence = str(evidence_quote or "")
        if not any(line.startswith("Target row:") for line in evidence.splitlines()):
            return evidence
        header_parts = [
            line.split(":", 1)[1].lstrip()
            for line in evidence.splitlines()
            if line.startswith("Header:")
        ]
        target = cls._table_candidate_target_evidence(evidence)
        return "\n".join([*header_parts, target])

    def _secondary_study_table_reason(self, variant: dict) -> Optional[str]:
        """Identify tables that summarize other studies rather than this cohort.

        Regex table extraction is an additive safety net, so it must not turn a
        literature-review table into current-study evidence.  This deliberately
        uses only strong structural signals: a caption explicitly describing a
        study/literature summary, or an ``Author(s), year`` column.  Generic
        ``Reference`` columns remain allowed because primary variant tables often
        cite ClinVar/BIC beside variants actually observed in the current cohort.
        """
        caption = " ".join(
            str(variant.get(key) or "")
            for key in (
                "source_table_caption",
                "source_location",
                "source_table",
                "_linked_supplement_description",
            )
        )
        evidence = str(variant.get("evidence_quote") or "")
        headers_value = variant.get("source_table_headers") or []
        if isinstance(headers_value, str):
            headers = headers_value
        else:
            headers = " | ".join(str(value or "") for value in headers_value)
        if not headers:
            # Router/fixed-layout candidates may retain their header only in the
            # bounded evidence packet rather than a dedicated metadata field.
            headers = evidence

        if variant.get("_linked_supplement_description_collision") and re.search(
            r"\b(?:compil(?:ation|ed)?|previous|previously|prior|literature|"
            r"public|external|gnomad|clinvar|hgmd|lovd|dbsnp|exac|bic)\b",
            caption,
            re.IGNORECASE,
        ):
            # Two distinct supplement paths collapsed to the same on-disk
            # basename. If either description identifies a secondary source,
            # the candidate cannot be safely bound to the cohort workbook.
            return "secondary_study_table"

        # A summary table can include a final row for the paper itself.  That row
        # is current-study evidence and is safe even though its table is otherwise
        # historical.  Inspect only the candidate row: a neighboring row saying
        # "present study" cannot legalize a historical literature row.
        if re.search(
            r"\b(?:present|current|this|our)\s+(?:study|cohort|series)\b",
            self._table_candidate_target_evidence(evidence),
            re.IGNORECASE,
        ):
            return None

        # Exported spreadsheets sometimes place the caption in the first
        # header, with the remaining header cells empty or named "Unnamed: N".
        # A public catalog listed there describes the identities' source.
        # A reference column in a table of study participants does not.
        header_cells = (
            headers_value.split("|")
            if isinstance(headers_value, str)
            else headers_value
        )
        catalog_caption = caption
        if header_cells and all(
            not str(h).strip() or re.fullmatch(r"Unnamed:\s*\d+", str(h).strip(), re.I)
            for h in header_cells[1:]
        ):
            catalog_caption += " " + str(header_cells[0])
        origin = _EXTERNAL_VARIANT_ORIGIN_RE.search(catalog_caption)
        observed_in_study_column = False
        catalog_used_as_annotation = False
        if origin and not re.search(_PRESENT_STUDY_CAPTION, catalog_caption, re.I):
            annotation = re.search(
                r"\b(?:frequenc\w*|annotations?|classifications?|significance|scores?|"
                r"accessions?|predictions?|identifiers?|absent|absence|not|missing|"
                r"excluded|filtered|undetected|compared|comparison)\b",
                origin["description"],
                re.I,
            )
            catalog_used_as_annotation = bool(annotation)
            clinical_column = any(
                re.search(
                    r"\b(?:patients?|probands?|subjects?|participants?|individuals?|carriers?|cases?)\b|"
                    r"\b(?:this|our|study)\s+cohort\b",
                    str(h),
                    re.I,
                )
                for h in header_cells
            )
            if not annotation and not clinical_column:
                return "secondary_study_table"
            if clinical_column:
                from pipeline.table_router import _split_pipe_row

                target_row = self._table_candidate_target_evidence(evidence).strip()
                cells = (
                    _split_pipe_row(target_row) if target_row.startswith("|") else []
                )
                if len(cells) == len(header_cells):
                    study_cells = [
                        cell.strip()
                        for name, cell in zip(header_cells, cells)
                        if re.fullmatch(
                            r"(?:our|this study(?:'s)?|study|current)\s+"
                            r"(?:cases?|carriers?|cohort|participants?|patients?|probands?)"
                            r"(?:\s*\(n\))?",
                            str(name).strip(),
                            re.I,
                        )
                    ]
                    if study_cells and all(
                        re.fullmatch(r"0|none|absent|no", v, re.I) for v in study_cells
                    ):
                        return "secondary_study_table"
                    observed_in_study_column = any(
                        re.fullmatch(r"[1-9]\d*|yes|present", v, re.I)
                        for v in study_cells
                    )

        # A caption that claims the table for this study is not a compilation,
        # even when it also mentions a repository. Only the repository-shaped
        # rules below defer to this: an explicit "previously reported" or
        # "Author, year" table stays rejected regardless of the phrasing, since
        # those describe the rows themselves rather than an annotation column.
        present_study_caption = observed_in_study_column or bool(
            re.search(_PRESENT_STUDY_CAPTION, caption, re.IGNORECASE)
        )

        if re.search(
            r"\b(?:summary|overview|review|comparison|characteristics)\b"
            r".{0,100}\b(?:studies|literature|publications|reports)\b",
            caption,
            re.IGNORECASE,
        ):
            return "secondary_study_table"
        if not present_study_caption and re.search(
            r"\b(?:variants?|mutations?)\b.{0,100}"
            r"\b(?:shared\s+with|matched\s+(?:in|to)|overlap(?:ping)?\s+with)\b"
            r".{0,100}\b(?:populations?|cohorts?|gnomad|databases?)\b",
            caption,
            re.IGNORECASE,
        ):
            # Comparative workbooks commonly place an external-population
            # variant column beside the study-population column.  The regex
            # scanner cannot bind an identity to one side of that comparison,
            # so the whole table must stay out of additive deterministic rows.
            return "secondary_study_table"
        if (
            not present_study_caption
            and not catalog_used_as_annotation
            and re.search(
                r"\b(?:total|all|catalog(?:ue|ed)?|compil(?:ation|ed))\b"
                r".{0,120}\b(?:variants?|mutations?)\b.{0,120}"
                rf"{_EXTERNAL_REPOSITORY}",
                f"{caption} {headers}",
                re.IGNORECASE,
            )
        ):
            # The repository must be an EXTERNAL one. A bare "registry" or
            # "database" is not a secondary-study signal in this literature:
            # disease cohorts are routinely named registries ("all BMPR2
            # variants identified in the French PAH registry"), and that table
            # is the study's own primary data. Requiring a named public
            # resource, or an explicit public/external/published qualifier,
            # keeps the guard on compilations without deleting primary cohorts.
            return "secondary_study_table"
        if not present_study_caption and re.search(
            r"\b(?:variants?|mutations?)\b.{0,100}\b(?:in|from)\b"
            r".{0,60}\b(?:public|external)\b.{0,40}\bdatabases?\b",
            f"{caption} {headers}",
            re.IGNORECASE,
        ):
            return "secondary_study_table"
        if re.search(
            r"\b(?:previous|previously|prior|published|reported)\b"
            r".{0,80}\b(?:studies|literature|publications|reports|variants|mutations)\b",
            caption,
            re.IGNORECASE,
        ):
            return "secondary_study_table"
        if re.search(
            r"\bauthors?\s*[,/]?\s*(?:and\s+)?year\b"
            r"|\byear\s*[,/]?\s*authors?\b",
            headers,
            re.IGNORECASE,
        ):
            return "secondary_study_table"
        return None

    @staticmethod
    def _supplement_basename(value: Any) -> str:
        """Normalize href, relative-path, and on-disk supplement names for joins."""

        raw = str(value or "").strip().strip("<>'\"")
        if not raw:
            return ""
        try:
            path = urlsplit(raw).path or raw
        except ValueError:
            path = raw.split("?", 1)[0].split("#", 1)[0]
        encoded_basename = path.replace("\\", "/").rsplit("/", 1)[-1]
        # Decode after taking the basename so an encoded slash stays part of
        # the filename rather than changing which path is addressed. Disk
        # writers sanitize separators to underscores, so mirror that here.
        return (
            unquote(encoded_basename)
            .replace("/", "_")
            .replace("\\", "_")
            .strip()
            .casefold()
        )

    @classmethod
    def _linked_supplement_descriptions(
        cls, document_text: Optional[str]
    ) -> dict[str, set[str]]:
        """Map linked supplement filenames to their source descriptions.

        PMC deposits often list the semantic title near ``_link_: file.xlsx``
        but later fold the workbook under only ``Nested file: file.xlsx``.  The
        filename is the stable join that lets attribution see that a workbook
        is an external-database compilation instead of the present cohort.
        """

        descriptions: dict[str, set[str]] = {}
        text = str(document_text or "")
        pattern = re.compile(
            r"\*\*(?P<description>[^*\n]{4,500})\*\*"
            r"(?:(?!^#{1,6}\s|\*\*).){0,2000}?"
            r"^\s*_link_:\s*(?P<filename>\S.*?)[ \t]*$",
            re.IGNORECASE | re.MULTILINE | re.DOTALL,
        )
        for match in pattern.finditer(text):
            filename = cls._supplement_basename(match.group("filename"))
            if filename:
                descriptions.setdefault(filename, set()).add(
                    " ".join(match.group("description").split())
                )
        return descriptions

    def _table_variant_source_genes(self, variant: dict, attribution: dict) -> set[str]:
        """Return source-grounded genes for one table candidate, when known."""
        table_key = _table_label_key(
            variant.get("source_table") or variant.get("source_location")
        )
        source_genes: set[str] = set()
        tokens = {
            re.sub(r"\s+", "", str(variant.get(key) or "")).upper()
            for key in (
                "protein_notation",
                "cdna_notation",
                "legacy_notation",
                "source_notation",
            )
            if variant.get(key)
        }
        tokens |= {token[2:] for token in tokens if token.startswith(("P.", "C."))}
        for token in tokens:
            if table_key and (table_key, token) in attribution:
                source_genes |= set(attribution[(table_key, token)])
            elif token in attribution:
                # Some converted supplements preserve "Table 1" on the
                # candidate but not on the attribution walk.  The notation-wide
                # key is still safe here: multiple source assignments union and
                # are rejected below as ambiguous rather than guessed.
                source_genes |= set(attribution[token])
        return source_genes

    def _filter_table_candidates_for_current_study(
        self,
        table_variants: List[dict],
        *,
        target_gene: Optional[str] = None,
        document_text: Optional[str] = None,
    ) -> tuple[List[dict], List[dict]]:
        """Fail closed before table candidates become hints or additive rows."""
        attribution = (
            self._source_gene_attribution(document_text)
            if target_gene and document_text
            else {}
        )
        target = str(target_gene or "").upper()
        supplement_descriptions = self._linked_supplement_descriptions(document_text)
        accepted: List[dict] = []
        skipped: List[dict] = []
        for variant in table_variants:
            if supplement_descriptions:
                provenance_values = [
                    str(variant.get(key) or "")
                    for key in (
                        "source_table",
                        "source_location",
                        "source_table_caption",
                        "source_file",
                    )
                ]
                candidate_files = {
                    self._supplement_basename(value)
                    for value in provenance_values
                    if self._supplement_basename(value)
                }
                for value in provenance_values:
                    candidate_files.update(
                        self._supplement_basename(match.group(1))
                        for match in re.finditer(
                            r"\bNested\s+file:\s*(.+?)"
                            r"(?:\s*\|\s*Sheet\b|\)|$)",
                            value,
                            re.IGNORECASE,
                        )
                    )
                for filename, descriptions in supplement_descriptions.items():
                    if filename in candidate_files:
                        variant = {
                            **variant,
                            # Preserve every description on basename collision.
                            # If one is a compilation and another is the study
                            # cohort, combining them intentionally fails closed
                            # instead of letting dict insertion order decide.
                            "_linked_supplement_description": " | ".join(
                                sorted(descriptions)
                            ),
                            "_linked_supplement_description_collision": (
                                len(descriptions) > 1
                            ),
                        }
                        break
            reason = self._secondary_study_table_reason(variant)
            source_genes = (
                self._table_variant_source_genes(variant, attribution)
                if attribution
                else set()
            )
            gene_evidence = self._table_candidate_gene_evidence(
                str(variant.get("evidence_quote") or "")
            )
            quote_genes = {
                gene
                for gene in known_gene_aliases(include_query_aliases=False)
                if gene_alias_regex(gene, include_query_aliases=False).search(
                    gene_evidence
                )
            }
            if reason is None and target and source_genes:
                if target not in source_genes:
                    reason = "wrong_gene"
                elif len(source_genes) > 1:
                    # A multi-gene scope without a per-variant binding cannot
                    # safely support an additive row for either gene.
                    reason = "gene_ambiguous"
            elif reason is None and target and len(quote_genes) > 1:
                # The source map stays silent when one cell names several genes.
                # Silence is acceptable for recall-oriented rejection, but not
                # for an additive row: the notation cannot be bound to one gene.
                reason = "gene_ambiguous"
            if reason is None:
                accepted.append(variant)
                continue
            skipped.append(
                {
                    "variant": self._table_variant_label(variant),
                    "reason": reason,
                    "source_table": str(
                        variant.get("source_table")
                        or variant.get("source_location")
                        or ""
                    ),
                    "quote": str(variant.get("evidence_quote") or "")[:300],
                }
            )
        return accepted, skipped

    def _merge_table_variants(
        self,
        extracted_data: dict,
        table_variants: List[dict],
        *,
        allow_new_variants: bool = True,
        repair_grouped_counts: bool = False,
    ) -> dict:
        """
        Merge variants found via table regex extraction with LLM-extracted variants.

        Avoids duplicates by checking normalized notation.
        """
        from utils.variant_normalizer import (
            normalize_variant,
            preferred_alias_protein,
            protein_substitution_frameshift_alias,
            structural_variant_identity,
        )
        from utils.legacy_notation import (
            normalize_legacy_notation,
            preserve_source_only_legacy_identity,
        )

        existing_variants = extracted_data.get("variants", [])
        for variant in existing_variants:
            if isinstance(variant, dict):
                preserve_source_only_legacy_identity(variant)
        for variant in table_variants:
            if isinstance(variant, dict):
                preserve_source_only_legacy_identity(variant)

        # Build independent identity keys. Table parsers often recover only a
        # cDNA value while the LLM row carries cDNA + protein, so combined tuple
        # keys would miss the same variant and create a duplicate.
        existing_keys: set[str] = set()
        existing_by_key: dict[str, list[dict]] = {}
        existing_structural_keys: set[str] = set()
        existing_by_structural_key: dict[str, list[dict]] = {}

        def normalized(v: dict, field: str) -> str | None:
            value = v.get(field, "") or ""
            gene = str(v.get("gene_symbol") or "").strip()
            return normalize_variant(value, gene) if value else None

        def protein_source_notations(v: dict) -> list[str]:
            """Return rich verbatim protein evidence before canonical notation."""
            values: list[str] = []
            for field in ("source_notation", "protein_notation"):
                value = str(v.get(field) or "").strip()
                if value and value not in values:
                    values.append(value)
            return values

        def proteins_are_aliases(left: dict, right: dict) -> bool:
            return any(
                protein_substitution_frameshift_alias(left_value, right_value)
                for left_value in protein_source_notations(left)
                for right_value in protein_source_notations(right)
            )

        for v in existing_variants:
            protein = normalized(v, "protein_notation")
            cdna = normalized(v, "cdna_notation")
            if protein:
                existing_keys.add(protein)
                existing_by_key.setdefault(protein, []).append(v)
            if cdna:
                existing_keys.add(cdna)
                existing_by_key.setdefault(cdna, []).append(v)
            structural = (
                structural_variant_identity(v.get("structural_description"))
                if not (protein or cdna)
                else ""
            )
            if structural:
                existing_structural_keys.add(structural)
                existing_by_structural_key.setdefault(structural, []).append(v)
            legacy = normalize_legacy_notation(v.get("legacy_notation"))
            if legacy:
                legacy_key = f"LEGACY:{legacy}"
                existing_keys.add(legacy_key)
                existing_by_key.setdefault(legacy_key, []).append(v)

        def valid_grouped_count_repair(table: dict) -> bool:
            """Require a complete, internally consistent grouped source row."""

            if not repair_grouped_counts or not bool(
                (table.get("locator_extra") or {}).get("grouped_count_subheaders")
            ):
                return False
            penetrance = table.get("penetrance_data") or {}
            total = penetrance.get("total_carriers_observed")
            affected = penetrance.get("affected_count")
            unaffected = penetrance.get("unaffected_count")
            if not all(
                isinstance(value, int) and not isinstance(value, bool) and value >= 0
                for value in (total, affected, unaffected)
            ):
                return False
            if total != affected + unaffected:
                return False
            patient_count = (table.get("patients") or {}).get("count")
            if patient_count not in (None, total):
                return False
            provenance = table.get("count_provenance") or {}
            affected_label = str(provenance.get("affected_column_label") or "")
            unaffected_label = str(provenance.get("unaffected_column_label") or "")
            return bool(
                re.search(
                    r"(?:brs|lqt|phenotype|disease)\s*[+＋]\s*$", affected_label, re.I
                )
                and re.search(
                    r"(?:brs|lqt|phenotype|disease)\s*[-−–]\s*$",
                    unaffected_label,
                    re.I,
                )
            )

        def enrich_missing_table_evidence(existing: dict, table: dict) -> bool:
            """Fill absent fields, or repair one validated grouped-count row."""

            changed = False
            grouped_count_marked = bool(
                (table.get("locator_extra") or {}).get("grouped_count_subheaders")
            )
            grouped_count_repair = valid_grouped_count_repair(table)
            if (
                repair_grouped_counts
                and grouped_count_marked
                and not grouped_count_repair
            ):
                return False
            for container, fields in (
                ("patients", ("count",)),
                (
                    "penetrance_data",
                    (
                        "total_carriers_observed",
                        "affected_count",
                        "unaffected_count",
                        "uncertain_count",
                    ),
                ),
            ):
                source = table.get(container)
                if not isinstance(source, dict):
                    continue
                target = existing.get(container)
                if not isinstance(target, dict):
                    target = {}
                    existing[container] = target
                for field in fields:
                    if field not in source or source.get(field) is None:
                        continue
                    if grouped_count_repair or target.get(field) is None:
                        if target.get(field) == source.get(field):
                            continue
                        target[field] = source[field]
                        changed = True

            source_count_provenance = table.get("count_provenance")
            if isinstance(source_count_provenance, dict):
                target_count_provenance = existing.get("count_provenance")
                if not isinstance(target_count_provenance, dict):
                    target_count_provenance = {}
                    existing["count_provenance"] = target_count_provenance
                for field, value in source_count_provenance.items():
                    if value is not None and (
                        grouped_count_repair
                        or target_count_provenance.get(field) is None
                    ):
                        if target_count_provenance.get(field) == value:
                            continue
                        target_count_provenance[field] = value
                        changed = True

            for field in (
                "source_table",
                "source_row",
                "row_ordinal",
                "source_column",
                "evidence_quote",
            ):
                if table.get(field) not in (None, "") and existing.get(field) in (
                    None,
                    "",
                ):
                    if existing.get(field) == table.get(field):
                        continue
                    existing[field] = table[field]
                    changed = True

            if grouped_count_repair:
                penetrance = table.get("penetrance_data") or {}
                deterministic_repair = {
                    "fields": {
                        "total_carriers": penetrance.get("total_carriers_observed"),
                        "affected": penetrance.get("affected_count"),
                        "unaffected": penetrance.get("unaffected_count"),
                    },
                    "reason": (
                        "Deterministic grouped-header repair: the parent count "
                        "header spans explicit affected/unaffected subcolumns; "
                        "the carrier total is their sum."
                    ),
                    "evidence_quote": str(table.get("evidence_quote") or "")[:2000],
                    "source": "deterministic_grouped_header",
                }
                if existing.get("deterministic_count_repair") != deterministic_repair:
                    # Preserve the model/verifier decision. This separate audit
                    # record describes only the three source-supplied counts.
                    existing["deterministic_count_repair"] = deterministic_repair
                    changed = True
            return changed

        # Add new variants not already present
        added_count = 0
        enriched_count = 0
        ambiguous_count = 0
        for tv in table_variants:
            protein = normalized(tv, "protein_notation")
            cdna = normalized(tv, "cdna_notation")
            structural = (
                structural_variant_identity(tv.get("structural_description"))
                if not (protein or cdna)
                else ""
            )
            legacy = normalize_legacy_notation(tv.get("legacy_notation"))

            matching_existing = None
            if cdna:
                cdna_candidates = existing_by_key.get(cdna, [])
                compatible = [
                    row
                    for row in cdna_candidates
                    if not protein
                    or not normalized(row, "protein_notation")
                    or normalized(row, "protein_notation") == protein
                    or proteins_are_aliases(row, tv)
                ]
                if len(compatible) == 1:
                    matching_existing = compatible[0]
                elif not protein and len(cdna_candidates) > 1:
                    # A count-only cDNA row cannot choose among conflicting
                    # protein consequences. Do not append a third identity.
                    ambiguous_count += 1
                    continue
            elif protein:
                protein_candidates = existing_by_key.get(protein, [])
                if len(protein_candidates) == 1:
                    matching_existing = protein_candidates[0]
            elif legacy:
                legacy_candidates = existing_by_key.get(f"LEGACY:{legacy}", [])
                if len(legacy_candidates) == 1:
                    matching_existing = legacy_candidates[0]
            elif structural:
                structural_candidates = existing_by_structural_key.get(structural, [])
                if len(structural_candidates) == 1:
                    matching_existing = structural_candidates[0]
            if matching_existing is not None:
                prior_protein = matching_existing.get("protein_notation")
                preferred_protein = prior_protein
                for table_notation in protein_source_notations(tv):
                    preferred_protein = preferred_alias_protein(
                        preferred_protein, table_notation
                    )
                matching_existing["protein_notation"] = preferred_protein
                if preferred_protein and preferred_protein != prior_protein:
                    preferred_key = normalize_variant(
                        preferred_protein,
                        str(matching_existing.get("gene_symbol") or ""),
                    )
                    if preferred_key:
                        rows = existing_by_key.setdefault(preferred_key, [])
                        if matching_existing not in rows:
                            rows.append(matching_existing)
                if enrich_missing_table_evidence(matching_existing, tv):
                    enriched_count += 1
                continue

            if not allow_new_variants:
                ambiguous_count += 1
                continue

            # Add to existing variants. Router-produced table variants already
            # carry patient / penetrance fields, while regex-only hints are
            # intentionally sparse. Preserve rich fields when present and fill
            # only the missing schema defaults.
            new_variant = {
                "gene_symbol": tv.get("gene_symbol"),
                "cdna_notation": tv.get("cdna_notation"),
                "protein_notation": tv.get("protein_notation"),
                "clinical_significance": "unknown",
                "evidence_level": "low",
                "source_location": tv.get("source_location", "Table"),
                "additional_notes": "Added via table regex extraction",
                "patients": {},
                "penetrance_data": {},
                "individual_records": [],
                "functional_data": {"summary": "", "assays": []},
                "key_quotes": [],
            }
            for key, value in tv.items():
                if value is not None:
                    new_variant[key] = value
            new_variant.setdefault("patients", {})
            new_variant.setdefault("penetrance_data", {})
            new_variant.setdefault("individual_records", [])
            new_variant.setdefault("functional_data", {"summary": "", "assays": []})
            new_variant.setdefault("key_quotes", [])
            existing_variants.append(new_variant)
            added_count += 1

            # Update keys
            if protein:
                existing_keys.add(protein)
                existing_by_key.setdefault(protein, []).append(new_variant)
            if cdna:
                existing_keys.add(cdna)
                existing_by_key.setdefault(cdna, []).append(new_variant)
            if structural:
                existing_structural_keys.add(structural)
                existing_by_structural_key.setdefault(structural, []).append(
                    new_variant
                )
            if legacy:
                legacy_key = f"LEGACY:{legacy}"
                existing_keys.add(legacy_key)
                existing_by_key.setdefault(legacy_key, []).append(new_variant)

        if added_count > 0:
            logger.info(
                f"Merged {added_count} additional variants from table extraction"
            )
            # Update metadata
            if "extraction_metadata" in extracted_data:
                extracted_data["extraction_metadata"]["total_variants_found"] = len(
                    existing_variants
                )
                extracted_data["extraction_metadata"]["table_regex_added"] = added_count

        if enriched_count > 0:
            logger.info(
                "Enriched %d existing variants from deterministic table evidence",
                enriched_count,
            )
            metadata = extracted_data.setdefault("extraction_metadata", {})
            metadata["table_merge_enriched"] = (
                int(metadata.get("table_merge_enriched") or 0) + enriched_count
            )

        if ambiguous_count > 0:
            metadata = extracted_data.setdefault("extraction_metadata", {})
            metadata["table_merge_ambiguous_identity_skipped"] = (
                int(metadata.get("table_merge_ambiguous_identity_skipped") or 0)
                + ambiguous_count
            )

        extracted_data["variants"] = existing_variants
        return extracted_data

    def _table_variant_key(self, variant: dict) -> tuple[str, str, str, str]:
        """Return a normalized dedupe key for a table-derived variant."""
        from utils.variant_normalizer import (
            normalize_variant,
            structural_variant_identity,
        )
        from utils.legacy_notation import normalize_legacy_notation

        gene = str(variant.get("gene_symbol") or "").strip()
        protein = normalize_variant(variant.get("protein_notation", "") or "", gene)
        cdna = normalize_variant(variant.get("cdna_notation", "") or "", gene)
        structural = structural_variant_identity(variant.get("structural_description"))
        legacy = normalize_legacy_notation(variant.get("legacy_notation")) or ""
        return (
            cdna.lower(),
            protein.lower(),
            structural if not (cdna or protein) else "",
            legacy if not (cdna or protein or structural) else "",
        )

    def _is_structured_table_variant(self, variant: dict) -> bool:
        """True when a table variant carries row/count provenance, not just regex text."""
        source_location = str(variant.get("source_location") or "").lower()
        patients = variant.get("patients") or {}
        penetrance = variant.get("penetrance_data") or {}
        return (
            "router+deterministic" in source_location
            or bool(variant.get("fact_provenance"))
            or bool(variant.get("count_provenance"))
            or patients.get("count") is not None
            or penetrance.get("total_carriers_observed") is not None
            or penetrance.get("affected_count") is not None
        )

    def _dedupe_table_variants(self, table_variants: List[dict]) -> List[dict]:
        """Dedupe table candidates while preferring richer row-level variants."""
        selected: List[dict] = []
        index_by_key: dict[tuple[str, str, str, str], int] = {}
        for variant in table_variants:
            key = self._table_variant_key(variant)
            if not any(key):
                continue
            if key not in index_by_key:
                index_by_key[key] = len(selected)
                selected.append(variant)
                continue
            existing_index = index_by_key[key]
            existing = selected[existing_index]
            if self._is_structured_table_variant(
                variant
            ) and not self._is_structured_table_variant(existing):
                selected[existing_index] = variant
        return selected

    def _select_table_variants_for_merge(
        self, table_variants: List[dict]
    ) -> tuple[List[dict], Optional[dict]]:
        """Select candidates for table merge and describe overflow decisions."""
        deduped = self._dedupe_table_variants(table_variants)
        if len(table_variants) <= TABLE_REGEX_MERGE_MAX_VARIANTS:
            return deduped, None

        overflow_max = max(
            TABLE_REGEX_MERGE_MAX_VARIANTS, TABLE_REGEX_OVERFLOW_MERGE_MAX_VARIANTS
        )
        structured = [v for v in deduped if self._is_structured_table_variant(v)]
        regex_only = [v for v in deduped if not self._is_structured_table_variant(v)]

        selected: List[dict] = []
        # Source-bound deterministic rows have already passed notation, gene,
        # column and current-study checks. A paper's table length is not a
        # biological exclusion criterion: preserve ALL of these rows, still
        # merging in bounded chunks. Keep the existing budget for loose regex
        # hints, whose provenance is weaker.
        selected.extend(structured)
        remaining_slots = max(0, overflow_max - len(selected))
        if remaining_slots:
            selected.extend(regex_only[:remaining_slots])

        overflow = {
            "candidate_count": len(table_variants),
            "deduped_count": len(deduped),
            "normal_safety_cap": TABLE_REGEX_MERGE_MAX_VARIANTS,
            "overflow_merge_cap": overflow_max,
            "chunk_size": max(1, TABLE_REGEX_OVERFLOW_CHUNK_SIZE),
            "structured_candidate_count": len(structured),
            "structured_omitted": 0,
            "regex_only_candidate_count": len(regex_only),
            "selected_for_merge": len(selected),
            "omitted_after_dedupe": max(0, len(deduped) - len(selected)),
            "reason": "candidate_count_exceeds_safety_cap",
        }
        return selected, overflow

    def _bind_unlabelled_catalog_rows(
        self,
        variants: List[dict],
        target_gene: Optional[str],
        document_text: Optional[str],
    ) -> List[dict]:
        """Require the actual table row as evidence before inheriting its external origin."""

        def unlabelled(row: dict) -> bool:
            return (
                not row.get("source_table_caption")
                and str(row.get("source_location", "")).startswith(
                    "Table (regex extraction), block "
                )
                and bool(row.get("evidence_quote"))
            )

        if (
            not target_gene
            or not document_text
            or not any(unlabelled(v) for v in variants)
        ):
            return variants
        if not _EXTERNAL_VARIANT_ORIGIN_RE.search(document_text):
            return variants

        # The loose regex scanner can lose a split Word caption and a wrapped
        # header. Its quoted row is still exact. Never borrow a caption if an
        # identical row also appears under a first-party or unresolved caption.
        captions = {}
        conflicting = set()
        for bound in self._parse_markdown_table_variants(document_text, target_gene):
            quote = self._table_candidate_target_evidence(
                bound.get("evidence_quote", "")
            ).strip()
            if not quote:
                continue
            if self._secondary_study_table_reason(bound) != "secondary_study_table":
                conflicting.add(quote)
                continue
            caption = bound.get("source_table_caption") or ""
            if not _EXTERNAL_VARIANT_ORIGIN_RE.search(caption):
                conflicting.add(quote)
                continue
            captions[quote] = (caption, bound.get("source_table_headers") or [])

        result = []
        for row in variants:
            quote = str(row.get("evidence_quote") or "").strip()
            if unlabelled(row) and quote in captions and quote not in conflicting:
                caption, headers = captions[quote]
                row = {
                    **row,
                    "source_table_caption": caption,
                    "source_table_headers": headers,
                }
            result.append(row)
        return result

    def _merge_table_variants_with_overflow_qc(
        self,
        extracted_data: dict,
        table_variants: List[dict],
        pmid: Optional[str],
        *,
        target_gene: Optional[str] = None,
        document_text: Optional[str] = None,
    ) -> dict:
        """Merge table candidates; when over cap, merge in bounded chunks with QC."""
        table_variants = self._bind_unlabelled_catalog_rows(
            table_variants, target_gene, document_text
        )
        eligible, skipped = self._filter_table_candidates_for_current_study(
            table_variants,
            target_gene=target_gene,
            document_text=document_text,
        )
        selected, overflow = self._select_table_variants_for_merge(eligible)
        if overflow:
            logger.warning(
                "PMID %s - Table regex/router merge overflow: %d candidates "
                "(deduped=%d), merging %d with overflow cap %d",
                pmid,
                overflow["candidate_count"],
                overflow["deduped_count"],
                overflow["selected_for_merge"],
                overflow["overflow_merge_cap"],
            )

        before_count = len(extracted_data.get("variants", []) or [])
        if selected:
            chunk_size = (
                max(1, TABLE_REGEX_OVERFLOW_CHUNK_SIZE) if overflow else len(selected)
            )
            for start in range(0, len(selected), chunk_size):
                extracted_data = self._merge_table_variants(
                    extracted_data, selected[start : start + chunk_size]
                )

        after_count = len(extracted_data.get("variants", []) or [])
        metadata = extracted_data.setdefault("extraction_metadata", {})
        metadata["table_merge_candidate_count"] = len(table_variants)
        metadata["table_merge_eligible_count"] = len(eligible)
        if skipped:
            metadata["table_merge_skipped"] = skipped
        if overflow:
            overflow["merged_added"] = max(0, after_count - before_count)
            metadata["table_merge_overflow"] = overflow
            metadata["table_regex_added"] = overflow["merged_added"]
        return extracted_data

    def _format_table_hints(
        self, table_variants: List[dict], max_hints: int = TABLE_HINT_MAX_VARIANTS
    ) -> str:
        """
        Format pre-extracted table variants as structured hints for the LLM prompt.

        This gives the LLM a head start by showing variants already detected via regex,
        helping it focus on extracting clinical details and catching any missed variants.
        """
        if not table_variants:
            return ""

        hints = [
            "\n\n--- PRE-EXTRACTED TABLE VARIANTS (regex detection) ---",
            f"The following {len(table_variants)} variant(s) were detected in tables via pattern matching.",
            "Use these as hints - verify and enrich with clinical details from the text:",
            "",
        ]

        shown_variants = table_variants[:max_hints]
        omitted = max(0, len(table_variants) - len(shown_variants))

        for i, v in enumerate(shown_variants, 1):
            parts = [f"{i}."]
            if v.get("cdna_notation"):
                parts.append(v["cdna_notation"])
            if v.get("protein_notation"):
                parts.append(f"/ {v['protein_notation']}")
            if v.get("source_location"):
                parts.append(f"[{v['source_location']}]")
            hints.append(" ".join(parts))

        if omitted:
            hints.append(
                f"... {omitted} additional table-detected variants omitted from prompt hints."
            )

        hints.append("\n--- END PRE-EXTRACTED HINTS ---\n")
        return "\n".join(hints)

    def _source_gene_attribution(self, full_text: str) -> dict:
        """Map each table-borne variant notation to the gene(s) the SOURCE gives it.

        Gene attribution was never grounded in the source. `_filter_by_gene`
        trusts `variant["gene_symbol"]`, but the extractor stamps that field
        with the run's target gene, so the filter was a tautology: every
        variant "matched" whatever gene we happened to be extracting for. On
        PMID 21232165 that published Table 1 ("Mutations in BRCA1 gene") and
        Table 4 ("Unclassified sequence variants in BRCA1 gene") as BRCA2 — and
        the BRCA1 and BRCA2 runs produced byte-identical variant lists that
        differed only in the gene column.

        This walks the markdown tables and records, per notation, which genes
        the paper itself assigns it, from two signals:

          * the table CAPTION ("Mutations in BRCA1 gene ..."), and
          * in-band partition rows (a row whose only populated cell is a bare
            gene symbol), which split a two-gene table such as Table 3.

        Returns ``{NOTATION_UPPER: {"BRCA1", ...}}``. Notations the source does
        not scope to any gene are simply absent, so the caller drops nothing on
        silence — this can only reject a variant the paper positively assigns
        elsewhere.

        Matching is LITERAL on purpose. An earlier version also minted a
        position+event key ("288DEL") so BIC-style `del288N` would match the
        emitted `N288del`. That key carries no gene, no allele and no coordinate
        system, so a KCNQ1 `c.1032delG` and an RYR2 `c.1032_1034delAAG` collapse
        onto one key and the legitimate variant is deleted. The gene-aware
        primitive for this is `utils.structural_alleles.structural_keys_match`.
        Known residual: a structural allele written in a different order than it
        is emitted stays unattributed, so it is kept rather than rejected —
        fail-open, which is the correct direction for a recall-critical filter.
        """
        from pipeline.table_router import (
            _gene_section_divider,
            _genes_labelled_by,
            _infer_unnamed_gene_column,
            _normalize_header,
            _split_pipe_row,
        )
        from utils.gene_metadata import gene_alias_regex, known_gene_aliases

        attribution: dict = {}
        caption_candidates: list[str] = []
        current_label: Optional[str] = None
        table_scope: set = set()
        section_scope: set = set()
        carried_row_scope: set = set()
        gene_column_idx: Optional[int] = None
        genotype_idx: Optional[int] = None
        grouped_header_scopes: list[set[str]] = []
        in_table = False

        def grouped_gene_scopes(cells: list[str]) -> list[set[str]]:
            """Return left-carried scopes for a grouped multi-gene header."""

            anchors: list[set[str]] = []
            distinct: set[str] = set()
            for cell in cells:
                found = {
                    gene
                    for gene in known_gene_aliases(include_query_aliases=False)
                    if gene_alias_regex(gene, include_query_aliases=False).search(cell)
                }
                anchor = found if len(found) == 1 else set()
                anchors.append(anchor)
                distinct.update(anchor)
            if len(distinct) < 2:
                return []

            scopes: list[set[str]] = []
            current: set[str] = set()
            for anchor in anchors:
                if anchor:
                    current = set(anchor)
                scopes.append(set(current))
            return scopes

        notation_re = re.compile(
            r"(?:p\.\s*)?([A-Z][a-z]{2}\d+[A-Za-z*]{0,3}|[A-Z]\d+[A-Za-z*]{0,3})"
            # Allow internal spaces: PMC markdown writes `c.181T > G`, and a
            # space-free class captured only `c.181T`, so the map key never met
            # the emitted `c.181T>G` and the reject silently skipped. Whitespace
            # is stripped from the captured token below.
            # `-` only WITHOUT surrounding spaces. Real HGVS writes intronic
            # offsets tight ("c.68-7A>T"), while a table cell packs two calls
            # into one field with a spaced dash: "c.300T>G - p.C61G". Allowing a
            # spaced dash merged those into one token, so the cDNA half was
            # never keyed and BRCA1's c.300T>G escaped the cross-gene reject
            # even though its protein half (C61G) was caught (PMID 23469205).
            r"|(c\.\s*[\w\[\]]+(?:(?:\s*[>+_*]\s*|-)[\w\[\]]+)*)"
            r"|((?:del|dup|ins)\s*\d+\s*[A-Za-z]*|\d+\s*(?:del|dup|ins)[A-Za-z]*)"
            # BIC/legacy nucleotide columns often omit the c. prefix and add
            # spaces ("649 A>G").  Retain the complete allele as a literal
            # key; unlike a position-only alias this cannot collapse different
            # substitutions or indels onto one another.
            r"|(\d+(?:[+-]\d+)?\s*[ACGT]+\s*>\s*[ACGT]+)"
        )

        def source_notation_aliases(token: str) -> set[str]:
            """Add only lossless aliases for source length-form deletions."""

            aliases = {token}
            match = re.fullmatch(
                r"C\.(?P<start>\d+)(?P<sep>[_-])(?P<end>\d+)DEL(?P<n>\d+)",
                token,
                re.IGNORECASE,
            )
            if match:
                start = int(match.group("start"))
                end = int(match.group("end"))
                deleted_count = int(match.group("n"))
                if end - start + 1 == deleted_count:
                    aliases.add(
                        "C."
                        f"{match.group('start')}{match.group('sep')}"
                        f"{match.group('end')}DEL"
                    )
            return aliases

        lines = full_text.splitlines()
        for line_idx, line in enumerate(lines):
            stripped = line.strip()
            if not stripped.startswith("|"):
                in_table = False
                table_scope = set()
                section_scope = set()
                carried_row_scope = set()
                gene_column_idx = None
                grouped_header_scopes = []
                current_label = None
                if stripped:
                    caption_candidates.append(stripped)
                    del caption_candidates[:-3]
                continue
            if set(stripped) <= {"|", "-", " ", ":"}:
                continue

            cells = _split_pipe_row(line)
            if not in_table:
                in_table = True
                caption = _anchored_table_caption(caption_candidates)
                table_scope = self._gene_scope_from_table_label(caption)
                current_label = _table_label_key(caption)
                section_scope = set()
                carried_row_scope = set()
                grouped_header_scopes = grouped_gene_scopes(cells)
                gene_column_idx = next(
                    (
                        idx
                        for idx, header in enumerate(cells)
                        if self._is_gene_column_header(header)
                    ),
                    None,
                )
                genotype_idx = next(
                    (
                        idx
                        for idx, name in enumerate(cells)
                        if _normalize_header(name) == "genotype"
                    ),
                    None,
                )
                if gene_column_idx is None:
                    data_lines: list[str] = []
                    for candidate in lines[line_idx + 1 :]:
                        candidate_stripped = candidate.strip()
                        if not candidate_stripped.startswith("|"):
                            break
                        if set(candidate_stripped) <= {"|", "-", " ", ":"}:
                            continue
                        data_lines.append(candidate)
                    gene_column_idx = _infer_unnamed_gene_column(cells, data_lines)
                caption_candidates = []
                continue  # header row carries no variant

            # Reuse the router's divider test rather than gene-scoping the
            # cell text. `_gene_scope_from_table_label` uses `.search()`, so
            # "BRCA1 negative subgroup" or "Patients without BRCA1 mutations"
            # read as a BRCA1 divider and flip the section gene for the REST of
            # the table, deleting the target gene's remaining rows.
            divider_gene = _gene_section_divider(cells)
            if divider_gene:
                section_scope = {divider_gene}
                carried_row_scope = set()
                continue

            # Precedence: a gene named in the ROW itself beats the section
            # divider, which beats the caption. A row reading
            # `| BRCA2 | c.9976A>T | K3326X | 12 |` is unambiguous evidence
            # about that row, and must not be overruled by a caption naming
            # another gene — otherwise the row's own gene column gets it
            # deleted. This mirrors the precedence the sibling regex parser
            # already applies at `context_genes = set(row_genes) or ...`.
            # Attribution is per CELL, not per row. Papers pair two genes on
            # one line — PMID 20541041 has
            # `| K  KCNQ1 | G314A | Pore | SCN5A  D1114N | DII/DIII |` — so a
            # row-level scope is genuinely ambiguous and picking either gene
            # mislabels the other one's variant. A notation sitting in a cell
            # that also names exactly one gene belongs to THAT gene.
            #
            # Cells are matched with `_gene_section_divider`-style strictness
            # only for the bare-label case; for a cell that carries both a gene
            # and a notation we accept the gene mention directly, because the
            # pairing is the evidence.
            cell_genes: list = []
            for cell in cells:
                found = {
                    gene
                    for gene in known_gene_aliases(include_query_aliases=False)
                    if gene_alias_regex(gene, include_query_aliases=False).search(cell)
                }
                cell_genes.append(found)

            # The row-level fallback may only draw on cells that ARE a gene
            # label. A prose cell that merely mentions one — a phenotype column
            # reading "BRCA1-associated breast cancer" — must not claim the
            # row, or the legitimate BRCA2 variant beside it is deleted.
            row_genes: set = set()
            for cell in cells:
                label_gene = (
                    _gene_section_divider([cell.strip()]) if cell.strip() else None
                )
                if label_gene:
                    row_genes.add(label_gene)

            # Markdown gene columns commonly use rowspan semantics: the gene is
            # named once and subsequent cells stay blank until the next gene.
            # Carry only the mapped Gene column, mirroring both deterministic
            # parsers. A bare gene in a notes/modifier column may scope its own
            # cell, but must never relabel later rows.
            gene_column_scope: set = set()
            if gene_column_idx is not None:
                gene_cell = (
                    cells[gene_column_idx].strip()
                    if gene_column_idx < len(cells)
                    else ""
                )
                if gene_cell:
                    gene_column = _gene_section_divider([gene_cell])
                    carried_row_scope = {gene_column} if gene_column else set()
                gene_column_scope = set(carried_row_scope)
            if (
                not gene_column_scope
                and genotype_idx is not None
                and genotype_idx < len(cells)
            ):
                # A printed genetic subtype can name a gene, while a zygosity
                # or a variant under the same header says nothing about scope.
                gene_column_scope = _genes_labelled_by(cells[genotype_idx], "")

            for idx, cell in enumerate(cells):
                own = cell_genes[idx]
                if len(own) == 1:
                    scope = own
                elif own:
                    continue  # this cell names several genes — ambiguous
                elif idx < len(grouped_header_scopes) and grouped_header_scopes[idx]:
                    scope = grouped_header_scopes[idx]
                elif gene_column_scope:
                    scope = gene_column_scope
                elif len(row_genes) == 1:
                    scope = set(row_genes)
                elif row_genes:
                    # multi-gene row and this cell names none of them: which
                    # gene the notation belongs to is unknowable here, so stay
                    # silent rather than guess. Silence rejects nothing.
                    continue
                elif carried_row_scope:
                    scope = set(carried_row_scope)
                else:
                    scope = section_scope or table_scope
                if not scope:
                    continue
                for match in notation_re.finditer(cell):
                    token = (
                        match.group(1)
                        or match.group(2)
                        or match.group(3)
                        or match.group(4)
                        or ""
                    ).strip()
                    token = re.sub(r"\s+", "", token)
                    if len(token) < 3:
                        continue
                    if token.upper() in {g.upper() for g in own}:
                        continue
                    for alias in source_notation_aliases(token.upper()):
                        attribution.setdefault(alias, set()).update(scope)
                        if current_label:
                            attribution.setdefault(
                                (current_label, alias), set()
                            ).update(scope)

        return attribution

    def _filter_by_gene(
        self, extracted_data: dict, target_gene: str, full_text: str = ""
    ) -> dict:
        """
        Filter variants to only keep those matching the target gene.

        This removes variants that were extracted for other genes (common in papers
        that study multiple genes). Matching is case-insensitive.

        Args:
            extracted_data: The extraction result dictionary
            target_gene: The target gene symbol to filter for (e.g., "KCNH2")

        Returns:
            Updated extracted_data with filtered variants
        """
        variants = extracted_data.get("variants", [])
        if not variants:
            return extracted_data

        # A paper about a non-human ORTHOLOG contributes no human variants. Its
        # residue numbering does not map: PMID 19944633 ("Single nucleotide
        # variation in exon 11 of canine BRCA2") put 16 dog variants into a
        # human BRCA2 dataset headed for a clinical browser. Checked against the
        # title block only, and only when the species modifies the gene, so a
        # model-system assay OF human variants survives — PMID 30283497
        # ("... BRCA1 and DNA Repair in Yeast") reports human C61G/A1708E/M1775R
        # and is kept.
        if full_text:
            from pipeline.filters import names_nonhuman_ortholog

            head = "\n".join(full_text.split("\n")[:8])
            if names_nonhuman_ortholog(head, target_gene):
                logger.warning(
                    "Dropping all %d variant(s): paper studies a non-human %s "
                    "ortholog, whose numbering does not map to human",
                    len(variants),
                    target_gene,
                )
                extracted_data["variants"] = []
                meta = extracted_data.setdefault("extraction_metadata", {})
                meta["dropped_nonhuman_ortholog"] = len(variants)
                meta["paper_scope_exclusion_reason"] = NONHUMAN_ORTHOLOG_REASON
                return extracted_data

        target_upper = target_gene.upper()
        original_count = len(variants)

        filtered_variants = []
        removed_genes = set()

        # Source-grounded attribution: the self-reported gene_symbol below is
        # stamped with the target gene, so on its own this filter can never
        # reject anything. Consult what the paper's own tables say.
        attribution = self._source_gene_attribution(full_text) if full_text else {}
        misattributed = 0

        for v in variants:
            gene = v.get("gene_symbol", "") or ""
            gene_upper = gene.upper()

            # Attribution is only evidence about the table the row came from.
            # The map is document-global, so a row extracted from prose, a
            # figure, or the LLM's narrative pass was being deleted whenever
            # some unrelated "previously reported in GENE_X" table happened to
            # list the same notation. Only a row that carries table provenance
            # is judged, and it is judged against ITS OWN table when that table
            # is known.
            source_table = _table_label_key(
                v.get("source_table") or v.get("source_location")
            )
            source_genes: set = set()
            for key in ("protein_notation", "cdna_notation", "legacy_notation"):
                token = (v.get(key) or "").replace("p.", "").strip().upper()
                token = re.sub(r"\s+", "", token)
                if not token:
                    continue
                tokens = {token}
                if token.startswith("C."):
                    tokens.add(token[2:])
                table_matches = {
                    candidate
                    for candidate in tokens
                    if source_table and (source_table, candidate) in attribution
                }
                if table_matches:
                    for candidate in table_matches:
                        source_genes |= attribution[(source_table, candidate)]
                elif source_table:
                    for candidate in tokens:
                        if candidate in attribution:
                            source_genes |= attribution[candidate]
                else:
                    # No table provenance. Rows extracted from prose, figures or
                    # the text scanner must not be judged by a table that merely
                    # MENTIONS the same notation — that deletes legitimate hits.
                    # But when every table that carries this notation attributes
                    # it to a different gene, the paper is unanimous and the row
                    # is wrong regardless of which pass produced it.
                    #
                    # This is what let PMID 19563646 publish BRCA1's S1655F and
                    # R1699Q under BRCA2: the source row reads
                    # `| BRCA1 | c.4964C>T | 5083C>T | p.S1655F |`, but the
                    # scanner labelled provenance "Text scan (protein_hgvs_short)"
                    # so the row was never judged at all.
                    for candidate in tokens:
                        if candidate not in attribution:
                            continue
                        unanimous = attribution[candidate]
                        if unanimous and target_upper not in unanimous:
                            source_genes |= unanimous
            if source_genes and target_upper not in source_genes:
                misattributed += 1
                removed_genes.update(source_genes)
                continue

            # Keep if gene matches target or is empty/unknown
            if not gene or gene_upper == target_upper or gene_upper in ("UNKNOWN", ""):
                filtered_variants.append(v)
            else:
                removed_genes.add(gene)

        if misattributed:
            logger.info(
                f"Gene attribution: dropped {misattributed} variant(s) the source "
                f"assigns to a gene other than {target_upper}"
            )

        removed_count = original_count - len(filtered_variants)

        if removed_count > 0:
            logger.info(
                f"Filtered out {removed_count} variants from non-target genes: {removed_genes}"
            )
            # Update metadata
            if "extraction_metadata" in extracted_data:
                extracted_data["extraction_metadata"]["total_variants_found"] = len(
                    filtered_variants
                )
                extracted_data["extraction_metadata"]["filtered_out_by_gene"] = (
                    removed_count
                )
                extracted_data["extraction_metadata"]["filtered_genes"] = list(
                    removed_genes
                )

        extracted_data["variants"] = filtered_variants
        return extracted_data

    # Artifact patterns that indicate failed/invalid extraction
    ARTIFACT_PATTERNS = [
        r"^p\.XXX$",  # Placeholder notation
        r"^p\.unknown$",  # Unknown notation
        r"^p\.null$",  # Null notation
        r"^null$",  # Raw null
        r"^unknown$",  # Raw unknown
        r"^Splicesite$",  # Generic splice label (not actual notation)
        r"^splice$",  # Generic splice label
        r"^N/A$",  # Not applicable
        r"^NA$",  # Not applicable variant
        r"^-$",  # Dash placeholder
        r"^\?$",  # Question mark placeholder
    ]
    # cDNA: point, simple indel, range indel, delins, and legacy IVS splice
    # (scanner stores IVS into cdna_notation; table parser already emits delins).
    CDNA_NOTATION_RE = re.compile(
        r"^c\.[\*-]?\d+(?:[+-](?:\d+|\?))?[ACGT]>[ACGT]$"
        r"|^c\.[\*-]?\d+(?:[+-](?:\d+|\?))?(?:del|dup|ins)(?:[ACGT]*|\d{1,6})$"
        r"|^c\.[\*-]?\d+(?:[+-](?:\d+|\?))?_(?:c\.)?[\*-]?\d+(?:[+-](?:\d+|\?))?(?:del|dup|ins)(?:[ACGT]*|\d{1,6})$"
        r"|^c\.[\*-]?\d+(?:[+-](?:\d+|\?))?(?:_(?:c\.)?[\*-]?\d+(?:[+-](?:\d+|\?))?)?del(?:[ACGT]*|\d{1,6})ins[ACGT]+$"
        r"|^c\.[\*-]?\d+(?:[+-]\d+)?[ACGT]+\[\d+\]$"
        r"|^IVS\d+(?:as|ds)?[+-]?\d+[ACGT]>[ACGT]$"
        r"|^IVS\d+(?:as|ds)?[+-]?\d+(?:del|dup|ins)[ACGT0-9]*(?:ins[ACGT]+)?$",
        re.IGNORECASE,
    )
    STRUCTURAL_ONLY_VARIANT_CLASSES = frozenset(
        {
            "large_deletion",
            "large_duplication",
            "cnv",
            "exon_deletion",
            "exon_duplication",
        }
    )

    def _filter_extraction_artifacts(
        self, extracted_data: dict, target_gene: str
    ) -> dict:
        """
        Filter out extraction artifacts and invalid variants.

        Removes:
        - Placeholder notations: p.XXX, p.unknown, null, Splicesite, etc.
        - Variants with amino acid position exceeding protein length
          (e.g., position > 1159 for KCNH2)

        This is a post-extraction cleanup step that removes noise introduced
        by LLM extraction errors or malformed source data.

        Args:
            extracted_data: The extraction result dictionary
            target_gene: The target gene symbol for position validation

        Returns:
            Updated extracted_data with artifacts removed
        """
        from utils.legacy_notation import (
            preserve_source_only_legacy_identity,
            promote_source_only_protein_identity,
        )
        from utils.variant_normalizer import PROTEIN_LENGTHS, VariantNormalizer

        variants = extracted_data.get("variants", [])

        # Preserve a narrow source-only legacy identity before the generic
        # nameless-row guard. This also reverses an upstream ``c.`` prefix when
        # source_notation proves that the paper supplied only the bare legacy
        # label. Then give a source-only legacy PROTEIN spelling (``L860fsX89``,
        # ``1795insD``) an identity field, so a row the model reported only in
        # the paper's own spelling is not thrown away as nameless.
        for variant in variants:
            if isinstance(variant, dict):
                preserve_source_only_legacy_identity(variant, target_gene)
                promote_source_only_protein_identity(variant, target_gene)

        # A variant with no identifier is not a variant. These reach the public
        # browser as nameless rows: 30 BMPR2, 14 BRCA1 and 9 BRCA2 in the
        # 150-paper re-extraction (5.2% of BMPR2). Nothing downstream can render,
        # match or adjudicate them.
        named = [
            v
            for v in variants
            if (v.get("cdna_notation") or "").strip()
            or (v.get("protein_notation") or "").strip()
            or (v.get("legacy_notation") or "").strip()
            or (v.get("genomic_position") or "").strip()
            # A structural event is legitimately notation-free ("duplication of
            # exons 8-10"), so it must survive on the same predicate the
            # malformed-notation guard below already uses.
            or (
                (v.get("structural_description") or "").strip()
                and (v.get("variant_class") or "").strip().lower()
                in self.STRUCTURAL_ONLY_VARIANT_CLASSES
            )
        ]
        if len(named) != len(variants):
            logger.info(
                "Dropped %d variant(s) with neither cDNA nor protein notation",
                len(variants) - len(named),
            )
            variants = named
            extracted_data["variants"] = variants
        if not variants:
            return extracted_data

        # Compile artifact patterns
        artifact_re = re.compile("|".join(self.ARTIFACT_PATTERNS), re.IGNORECASE)

        # Get protein length for position validation
        protein_length = PROTEIN_LENGTHS.get(target_gene.upper())
        normalizer = VariantNormalizer(target_gene)

        original_count = len(variants)
        filtered_variants = []
        artifact_count = 0
        malformed_count = 0
        position_invalid_count = 0
        artifact_examples = []
        malformed_examples = []
        position_examples = []

        for v in variants:
            protein = v.get("protein_notation", "") or ""
            cdna = v.get("cdna_notation", "") or ""
            genomic = (v.get("genomic_position") or "").strip()
            legacy = (v.get("legacy_notation") or "").strip()

            # Check for artifact patterns
            is_artifact = False
            if protein and artifact_re.match(protein.strip()):
                is_artifact = True
                if len(artifact_examples) < 5:
                    artifact_examples.append(protein)
            if cdna and artifact_re.match(cdna.strip()):
                is_artifact = True
                if len(artifact_examples) < 5:
                    artifact_examples.append(cdna)

            if is_artifact:
                artifact_count += 1
                continue

            # Malformed notation guard. Protein entries need an amino-acid
            # position; cDNA entries need HGVS-like c. / IVS notation. Structural
            # events with a valid variant_class + structural_description are kept
            # even without point-form notation.
            protein_clean = protein.strip().replace(" ", "").replace("∗", "*")
            parenthesized_protein = re.fullmatch(r"p\.\((.+)\)", protein_clean)
            if parenthesized_protein:
                protein_clean = f"p.{parenthesized_protein.group(1)}"
            partial_insertion = normalize_partial_protein_insertion(protein_clean)
            if partial_insertion:
                if not v.get("source_notation"):
                    v["source_notation"] = protein
                protein_clean = partial_insertion
            if protein_clean and protein_clean != protein:
                v["protein_notation"] = protein_clean
            cdna_clean = re.sub(
                r"[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]",
                "-",
                cdna.strip().replace(" ", ""),
            ).replace("→", ">")
            if cdna_clean and cdna_clean != cdna:
                v["cdna_notation"] = cdna_clean
            vclass = (v.get("variant_class") or "").strip().lower()
            structural = (v.get("structural_description") or "").strip()
            has_structural_identity = bool(
                structural and vclass in self.STRUCTURAL_ONLY_VARIANT_CLASSES
            )
            protein_valid = bool(
                not protein_clean or is_supported_protein_notation(protein_clean)
            )
            cdna_valid = bool(
                not cdna_clean or self.CDNA_NOTATION_RE.fullmatch(cdna_clean)
            )
            if not protein_valid:
                if len(malformed_examples) < 5:
                    malformed_examples.append(protein)
                v["protein_notation"] = None
                protein_clean = ""
            if not cdna_valid:
                if len(malformed_examples) < 5:
                    malformed_examples.append(cdna)
                v["cdna_notation"] = None
                cdna_clean = ""

            # Invalid notation is field-local: clear it, then keep the row when
            # another usable identity remains.  This matches the migration
            # backstop and prevents a bad protein string from erasing a valid
            # cDNA/genomic/structural variant.
            if not (
                protein_clean
                or cdna_clean
                or genomic
                or legacy
                or has_structural_identity
            ):
                malformed_count += 1
                if protein_valid and cdna_valid and len(malformed_examples) < 5:
                    malformed_examples.append("<missing variant identity>")
                continue

            # Field-level sanitization above may have cleared a malformed
            # protein_notation; re-read it so the position check runs on the
            # current value, not the dropped string. Otherwise extract_position
            # can pull a number out of junk (e.g. "1500del" -> 1500) and erase
            # a row that still has another valid identity.
            protein = v.get("protein_notation") or ""

            # Check position validity (for protein variants; allow stop-loss at length + 1)
            if protein and protein_length:
                position = normalizer.extract_position(protein)
                is_stop_loss = bool(
                    re.match(
                        r"^(?:p\.)?(?:\*|Ter|Stop)\d+.*ext", protein, re.IGNORECASE
                    )
                )
                max_pos_allowed = protein_length + 1 if is_stop_loss else protein_length
                if position and position > max_pos_allowed:
                    position_invalid_count += 1
                    if len(position_examples) < 5:
                        position_examples.append(f"{protein} (pos={position})")
                    continue

            filtered_variants.append(v)

        removed_count = original_count - len(filtered_variants)

        if removed_count > 0:
            logger.info(
                f"Filtered out {removed_count} artifacts: "
                f"{artifact_count} artifact patterns, "
                f"{malformed_count} malformed notations, "
                f"{position_invalid_count} invalid positions"
            )
            if artifact_examples:
                logger.debug(f"Artifact examples: {artifact_examples}")
            if malformed_examples:
                logger.debug(f"Malformed examples: {malformed_examples}")
            if position_examples:
                logger.debug(f"Position invalid examples: {position_examples}")

            # Update metadata
            if "extraction_metadata" in extracted_data:
                extracted_data["extraction_metadata"]["total_variants_found"] = len(
                    filtered_variants
                )
                extracted_data["extraction_metadata"]["artifacts_filtered"] = (
                    artifact_count
                )
                extracted_data["extraction_metadata"]["malformed_filtered"] = (
                    malformed_count
                )
                extracted_data["extraction_metadata"]["position_invalid_filtered"] = (
                    position_invalid_count
                )

        extracted_data["variants"] = filtered_variants
        return extracted_data

    # Header patterns for variant table detection - broadened to catch more table formats
    # Groups: cdna_headers, protein_headers, count_headers
    VARIANT_CDNA_HEADERS = {
        "nucleotide",
        "nucleotide change",
        "cds",
        "cdna",
        "c.",
        "cdna change",
        "cdna_change",
        "hgvs cdna",
        "hgvs_cdna",
        "dna change",
        "dna mutation",
        "coding change",
        "nt change",
        "base change",
    }
    VARIANT_PROTEIN_HEADERS = {
        "variant",
        "amino acid",
        "protein",
        "p.",
        "aa change",
        "aachange",
        "protein change",
        "mutation",
        "hgvs protein",
        "hgvs_protein",
        "amino acid change",
        "coding effect",
        "protein mutation",
        "missense",
    }

    @staticmethod
    def _is_gene_column_header(header: str) -> bool:
        # "Generation", "Genetic variant" and "General comments" are not
        # gene columns. Comparing their cells with a gene name loses every row.
        return bool(re.search(r"\b(?:genes?|genesymbol|symbols?)\b", header, re.I))

    VARIANT_COUNT_HEADERS = {
        "patient",
        "patients",
        "no. of patients",
        "no. of patient",
        "carrier",
        "carriers",
        "probands",
        "family (no.)",
        "families",
        "subjects",
        "count",
        "cases",
        "individuals",
        "number",
    }
    VARIANT_AFFECTED_HEADERS = {
        "affected",
        "affected carriers",
        "affected_count",
        "naffected",
        "n affected",
        "no. affected",
        "symptomatic",
        "symptomatic carriers",
        "cases",
    }
    # Checked before VARIANT_AFFECTED_HEADERS, so "Not affected" and
    # "Non-affected" are never read as affected columns.
    VARIANT_UNAFFECTED_HEADERS = {
        "unaffected",
        "unaffected carriers",
        "unaffected_count",
        "nunaffected",
        "n unaffected",
        "no. unaffected",
        "asymptomatic",
        "asymptomatic carriers",
        "controls",
        *EXPLICIT_UNAFFECTED_HEADER_PHRASES,
    }
    VARIANT_ROW_LEVEL_HEADERS = {
        "patient",
        "patient id",
        "proband",
        "subject",
        "case",
        "family",
        "kindred",
        "individual",
        "participant",
        "pedigree",
    }
    VARIANT_CLINICAL_CONTEXT_HEADERS = {
        "age",
        "sex",
        "gender",
        "phenotype",
        "diagnosis",
        "clinical",
        "symptom",
        "syncope",
        "qtc",
        "qt interval",
        "ecg",
        "arrhythmia",
        "onset",
        "sudden death",
        "therapy",
        "treatment",
        "schwartz score",
    }
    VARIANT_CLASSIFICATION_HEADERS = {
        "clinicalsignificance",
        "clinicalsignificanceclinvar",
        "clinvarclassification",
        "germlineclassification",
        "acmgclassification",
        "acmgclass",
        "pathogenicityclassification",
        "pathogenicity",
        "classification",
    }
    GWAS_ASSOCIATION_HEADERS = {
        "locus",
        "snv",
        "snp",
        "rsid",
        "rs id",
        "chr",
        "chromosome",
        "bp",
        "position",
        "ea",
        "effect allele",
        "aa",
        "alternate allele",
        "eaf",
        "maf",
        "beta",
        "se",
        "p",
        "p value",
        "p-value",
        "or",
        "odds ratio",
    }
    TABLE_LABEL_GENE_RE = re.compile(r"\b[A-Z][A-Z0-9]{1,11}\b")
    TABLE_LABEL_GENE_STOPWORDS = {
        "AA",
        "AF",
        "ALL",
        "AND",
        "BASIC",
        "BRS",
        "CASES",
        "CANCER",
        "CARRIER",
        "CARRIERS",
        "CDNA",
        "CHR",
        "CLINICAL",
        "CONTROL",
        "CONTROLS",
        "CPVT",
        "DNA",
        "EFFECT",
        "ETABLE",
        "ETABLES",
        "EXON",
        "EXONS",
        "FIG",
        "FIGURE",
        "FUNCTIONAL",
        "GENE",
        "GENES",
        "HGVS",
        "HUMAN",
        "HEREDITARY",
        "IDENTIFIED",
        "IN",
        "INDEL",
        "INCLUDED",
        "LIST",
        "LQTS",
        "MAF",
        "MISSENSE",
        "MUTATION",
        "MUTATIONS",
        "NO",
        "NON",
        "NONSYNONYMOUS",
        "NSSNV",
        "NSSNVS",
        "OF",
        "OBSERVED",
        "PATIENT",
        "PATIENTS",
        "PMID",
        "PROBAND",
        "PROBANDS",
        "PROTEIN",
        "RARE",
        "RNA",
        "SNV",
        "SNVS",
        "SNP",
        "SNPS",
        "SUPP",
        "SUPPLEMENT",
        "SUPPLEMENTAL",
        "SUPPLEMENTARY",
        "TABLE",
        "THE",
        "VARIANT",
        "VARIANTS",
        "WES",
        "WT",
    }
    TABLE_LABEL_GENE_ALIASES = {
        "LQT1": "KCNQ1",
        "LQT2": "KCNH2",
        "LQT3": "SCN5A",
    }
    TABLE_LABEL_CONTEXTUAL_GENE_RE = re.compile(
        r"\b([A-Z][A-Z0-9-]{2,11})\s+"
        r"(?:gene|genes|variant|variants|mutation|mutations)\b"
        r"|"
        r"\b(?:gene|genes|variant|variants|mutation|mutations)\s+"
        r"(?:(?:in|of|for|from)\s+|:\s*)?"
        r"([A-Z][A-Z0-9-]{2,11})\b"
        r"|"
        r"\b([A-Z][A-Z0-9-]{2,11})(?=-(?:associated|related)\b)",
        re.IGNORECASE,
    )
    TABLE_LABEL_EXPLICIT_GENES = {
        "ANK2",
        "CACNA1C",
        "CALM1",
        "CALM2",
        "CALM3",
        "CASQ2",
        "CAV3",
        "KCNE1",
        "KCNE2",
        "KCNH2",
        "KCNJ2",
        "KCNQ1",
        "RYR2",
        "SCN5A",
        "SNTA1",
        "TECRL",
        "TRDN",
    }
    LQTS_COMPENDIUM_MUTATION_TYPES = (
        "Inframe insertion",
        "Inframe deletion",
        "Splice site",
        "Frameshift",
        "Missense",
        "Nonsense",
    )

    PROTEIN_TABLE_VALUE_RE = re.compile(
        r"^(?:p\.)?(?:"
        r"(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY])"
        r"\d{1,4}"
        r"(?:[_-](?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY])\d{1,4})?"
        r"(?:"
        r"(?:(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY]))?fs(?:Ter|X|\*)?\d*"
        r"|(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY])"
        r"|[ACDEFGHIKLMNPQRSTVWY*X?]"
        r"|del(?:\d*|[ACDEFGHIKLMNPQRSTVWY]+)"
        r"|dup"
        r"|ins(?:(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY])+)?"
        r")"
        r"|\d{1,4}_\d{1,4}ins(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY]+)"
        r")$",
        re.IGNORECASE,
    )
    CDNA_TABLE_VALUE_RE = re.compile(
        r"^c\.\d+(?:[+-]\d+)?(?:_\d+(?:[+-]\d+)?)?[ACGT]>[ACGT]$"
        r"|^c\.\d+(?:[+-]\d+)?(?:_\d+(?:[+-]\d+)?)?"
        r"del[ACGT]*ins[ACGT]+$"
        r"|^c\.\d+(?:[+-]\d+)?(?:_\d+(?:[+-]\d+)?)?"
        r"(?:del|dup|ins)[ACGT]*$",
        re.IGNORECASE,
    )

    def _header_matches(self, header: str, candidates: set[str]) -> bool:
        """Match table headers without broad substring hits like `n` in `Unnamed`."""
        normalized = re.sub(r"[^a-z0-9.+/-]+", " ", header.lower()).strip()
        compact = normalized.replace(" ", "")
        tokens = set(normalized.split())

        for candidate in candidates:
            cand = candidate.lower()
            cand_compact = re.sub(r"[^a-z0-9.+/-]+", "", cand)

            # Very short headers are dangerous as substrings. Require exact
            # token/cell matches so GWAS columns like AA/n do not become
            # protein/count columns.
            if len(cand_compact) <= 2:
                if normalized == cand or compact == cand_compact or cand in tokens:
                    return True
                continue

            if cand in normalized or cand_compact in compact:
                return True

        return False

    def _looks_like_gwas_header(self, cells: list[str]) -> bool:
        """Identify association/GWAS summary tables, not clinical carrier tables."""
        normalized_cells = [
            re.sub(r"[^a-z0-9.+/-]+", " ", c.lower()).strip() for c in cells
        ]
        marker_count = 0
        for cell in normalized_cells:
            compact = cell.replace(" ", "")
            if any(
                cell == marker or compact == marker.replace(" ", "")
                for marker in self.GWAS_ASSOCIATION_HEADERS
            ):
                marker_count += 1

        clinical_count = sum(
            1
            for cell in normalized_cells
            if any(
                term in cell
                for term in (
                    "patient",
                    "carrier",
                    "affected",
                    "unaffected",
                    "proband",
                    "case",
                    "family",
                )
            )
        )
        return marker_count >= 4 and clinical_count == 0

    def _is_variant_annotation_header(self, header: str) -> bool:
        """Separate variant annotations from a carrier's clinical phenotype."""
        from pipeline.table_router import (
            _is_variant_annotation_header,
            _normalize_header,
        )

        normalized = _normalize_header(header)
        return (
            _is_variant_annotation_header(normalized)
            or normalized in self.VARIANT_CLASSIFICATION_HEADERS
            or any(
                token in normalized
                for token in (
                    "clinicalsignificance",
                    "clinicalimpact",
                    "germlineclassification",
                    "oncogenicity",
                    "reviewstatus",
                    "datelastevaluated",
                    "variationid",
                    "alleleid",
                )
            )
        )

    def _looks_like_row_level_clinical_header(self, cells: list[str]) -> bool:
        """Detect patient/proband-level mutation lists without count columns."""
        normalized_cells = [
            re.sub(r"[^a-z0-9.+/-]+", " ", c.lower()).strip() for c in cells
        ]
        has_row_subject = any(
            any(term in cell for term in self.VARIANT_ROW_LEVEL_HEADERS)
            for cell in normalized_cells
        )
        # Match the router's annotation-without-subject refusal. A ClinVar
        # export's "Somatic clinical impact" is variant metadata, not a
        # phenotyped person; neither it nor a prediction score mints a carrier.
        if not has_row_subject and any(
            self._is_variant_annotation_header(cell) for cell in cells
        ):
            return False
        has_clinical_context = any(
            any(term in cell for term in self.VARIANT_CLINICAL_CONTEXT_HEADERS)
            for cell in normalized_cells
        )
        return has_row_subject or has_clinical_context

    def _clean_table_cell(self, value: Optional[str]) -> Optional[str]:
        """Canonicalize one table cell through the shared character policy.

        This used to carry its own partial substitution list (NBSP, thin/hair
        space, en dash, minus, one arrow), a different subset than the router
        and the normalizer handled, so the same cell became three different
        identities depending on which route reached it first. The policy now
        lives in :mod:`utils.source_text`; a cell holding two whitespace-
        separated alleles is refused there rather than fused into a chimera.
        """
        return normalize_notation_token(value, strip_trailing_markers=False)

    def _valid_table_protein(self, value: Optional[str]) -> Optional[str]:
        cleaned = self._clean_table_cell(value)
        if not cleaned:
            return None
        # A gene symbol is not a protein change. The notation regex below is
        # IGNORECASE, so "SCN5A" parsed as a protein call (S-5-A) and a bare
        # gene cell became a variant — and, in the vertical parser, the marker
        # that should have ENDED the previous record instead disappeared into
        # it. Checked against the roster and by symbol shape so off-roster
        # panel genes are caught too.
        from pipeline.table_router import _looks_like_gene_symbol
        from utils.gene_metadata import known_gene_aliases

        bare = cleaned.strip().strip("*: ")
        if bare.upper() in {
            str(g).strip().upper()
            for g in known_gene_aliases(include_query_aliases=False)
        }:
            return None
        if _looks_like_gene_symbol(bare) and not re.search(r"\d", bare[1:]):
            return None
        if (
            cleaned.lower().startswith("p")
            and not cleaned.lower().startswith("p.")
            and len(cleaned) > 1
            and cleaned[1].isalpha()
        ):
            cleaned = f"p.{cleaned[1:]}"
        deletion_prefix = re.match(
            r"^del(\d{1,4})([ACDEFGHIKLMNPQRSTVWY])$", cleaned, re.IGNORECASE
        )
        if deletion_prefix:
            cleaned = f"{deletion_prefix.group(2).upper()}{deletion_prefix.group(1)}del"
        deletion_infix = re.match(
            r"^(?:p\.)?(\d{1,4})del([ACDEFGHIKLMNPQRSTVWY])$",
            cleaned,
            re.IGNORECASE,
        )
        if deletion_infix:
            prefix = "p." if cleaned.lower().startswith("p.") else ""
            cleaned = (
                f"{prefix}{deletion_infix.group(2).upper()}{deletion_infix.group(1)}del"
            )
        cleaned = cleaned.rstrip("⁎†‡§")
        residue_range_deletion = re.match(
            r"^(p\.)?([ACDEFGHIKLMNPQRSTVWY]{2,})(\d{1,4})-(\d{1,4})del$",
            cleaned,
            re.IGNORECASE,
        )
        if residue_range_deletion:
            residues = residue_range_deletion.group(2).upper()
            cleaned = (
                f"{residue_range_deletion.group(1) or ''}"
                f"{residues[0]}{residue_range_deletion.group(3)}_"
                f"{residues[-1]}{residue_range_deletion.group(4)}del"
            )
        ocr_terminal_i = re.match(
            r"^(p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d{2,4})1$",
            cleaned,
            re.IGNORECASE,
        )
        if ocr_terminal_i:
            cleaned = (
                f"{ocr_terminal_i.group(1) or ''}"
                f"{ocr_terminal_i.group(2).upper()}{ocr_terminal_i.group(3)}I"
            )
        frameshift_slash = re.match(
            r"^(p\.)?([ACDEFGHIKLMNPQRSTVWY]\d+)fs/\d+$",
            cleaned,
            re.IGNORECASE,
        )
        if frameshift_slash:
            cleaned = f"{frameshift_slash.group(1) or ''}{frameshift_slash.group(2)}fsX"
        splice = re.match(
            r"^(p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d+)/?sp$",
            cleaned,
            re.IGNORECASE,
        )
        if splice:
            cleaned = (
                f"{splice.group(1) or ''}{splice.group(2).upper()}{splice.group(3)}sp"
            )
            return cleaned
        if cleaned.endswith("*"):
            without_footnote = cleaned[:-1]
            if without_footnote and (
                self.PROTEIN_TABLE_VALUE_RE.match(without_footnote)
                or re.search(r"fs\+\d+(?:X|Ter)$", without_footnote, re.IGNORECASE)
            ):
                cleaned = without_footnote
        cleaned = re.sub(
            r"(fs)\+\d+(?:X|Ter|\*)$",
            r"\1X",
            cleaned,
            flags=re.IGNORECASE,
        )
        if self.PROTEIN_TABLE_VALUE_RE.match(cleaned):
            return cleaned
        return None

    def _valid_table_cdna(
        self, value: Optional[str], gene_symbol: Optional[str] = None
    ) -> Optional[str]:
        cleaned = self._clean_table_cell(value)
        if not cleaned:
            return None
        if not cleaned.lower().startswith("c."):
            from utils.legacy_notation import (
                gene_supports_legacy_notation,
                normalize_legacy_notation,
            )

            if gene_supports_legacy_notation(gene_symbol) and normalize_legacy_notation(
                cleaned
            ):
                return None
            if cleaned.lower().startswith("c"):
                cleaned = "c." + cleaned[1:]
            else:
                cleaned = "c." + cleaned
        body = cleaned[2:].upper()
        body = re.sub(
            r"(DEL|DUP|INS)([ACGT]*)",
            lambda match: match.group(1).lower() + match.group(2),
            body,
        )
        cleaned = "c." + body
        if self.CDNA_TABLE_VALUE_RE.match(cleaned):
            return cleaned
        return None

    def _valid_table_cdna_identity(
        self, value: Optional[str], gene_symbol: Optional[str] = None
    ) -> tuple[Optional[str], Optional[str], Optional[str]]:
        """Return honest table identity without upgrading BIC text to HGVS."""

        from utils.legacy_notation import (
            gene_supports_legacy_notation,
            normalize_legacy_notation,
            preserve_source_only_legacy_identity,
        )

        verbatim = str(value or "").strip()
        source_notation = self._clean_table_cell(value)
        if not source_notation:
            return None, None, None
        # Trailing footnote markers ride on table cDNA cells exactly as they
        # do on protein cells ("c.1032_1117dup*"); no valid cDNA ends with
        # one, so strip before identity checks, mirroring _valid_table_protein.
        # Digit footnotes are left alone: a trailing digit is coordinate.
        source_notation = source_notation.rstrip("*⁎†‡§¶")
        if not source_notation:
            return None, None, None
        if gene_supports_legacy_notation(
            gene_symbol
        ) and not source_notation.lower().startswith("c."):
            legacy = normalize_legacy_notation(source_notation)
            if legacy:
                return None, legacy, verbatim
        if gene_supports_legacy_notation(gene_symbol):
            candidate = {
                "gene_symbol": gene_symbol,
                "cdna_notation": source_notation,
                "source_notation": verbatim,
            }
            legacy = preserve_source_only_legacy_identity(candidate, gene_symbol)
            if legacy:
                return None, legacy, verbatim
        return self._valid_table_cdna(source_notation, gene_symbol), None, None

    @staticmethod
    def _normalize_count_label(label: Optional[str]) -> str:
        return re.sub(r"[^a-z0-9]+", "", (label or "").lower())

    @classmethod
    def _table_count_type_for_label(
        cls, label: Optional[str], *, role: Optional[str] = None
    ) -> Optional[str]:
        """Map a raw table count header to the existing count_type vocabulary."""
        normalized = cls._normalize_count_label(label)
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
        if (
            "family" in normalized
            or "families" in normalized
            or "kindred" in normalized
        ):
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
        if role == "affected" and normalized in {"case", "cases"}:
            return "case"
        if role == "unaffected" and "control" in normalized:
            return "unaffected_control"
        return "per_variant_carrier"

    @classmethod
    def _table_count_provenance(
        cls,
        *,
        carriers_label: Optional[str],
        affected_label: Optional[str] = None,
        unaffected_label: Optional[str] = None,
        carriers_count_type: Optional[str] = None,
        affected_count_type: Optional[str] = None,
        unaffected_count_type: Optional[str] = None,
    ) -> dict:
        return {
            "carriers_column_label": carriers_label,
            "carriers_count_type": carriers_count_type
            or cls._table_count_type_for_label(carriers_label, role="carriers"),
            "affected_column_label": affected_label,
            "affected_count_type": affected_count_type
            or cls._table_count_type_for_label(affected_label, role="affected"),
            "unaffected_column_label": unaffected_label,
            "unaffected_count_type": unaffected_count_type
            or cls._table_count_type_for_label(unaffected_label, role="unaffected"),
        }

    @staticmethod
    def _table_source_container(source_ref: Optional[str]) -> str:
        return (
            "supplement"
            if re.search(
                r"\bsupp(?:lement(?:ary|al)?)?\b|etable|e-table",
                source_ref or "",
                re.IGNORECASE,
            )
            else "main"
        )

    @classmethod
    def _table_observation_provenance(
        cls,
        *,
        source_ref: str,
        column_ref: Optional[str],
        parser: str,
        row_label: Optional[str] = None,
        row_ordinal: Optional[int] = None,
        locator_extra: Optional[dict] = None,
    ) -> dict:
        extra = {"parser": parser}
        if locator_extra:
            extra.update(locator_extra)
        return {
            "source_container": cls._table_source_container(source_ref),
            "source_kind": "table",
            "source_ref": source_ref,
            "row_label": row_label,
            "row_ordinal": row_ordinal,
            "column_ref": column_ref,
            "locator_extra": extra,
        }

    @classmethod
    def _attach_table_count_provenance(
        cls,
        variant: dict,
        *,
        source_ref: str,
        parser: str,
        carriers_label: Optional[str],
        affected_label: Optional[str] = None,
        unaffected_label: Optional[str] = None,
        carriers_count_type: Optional[str] = None,
        affected_count_type: Optional[str] = None,
        unaffected_count_type: Optional[str] = None,
        row_label: Optional[str] = None,
        row_ordinal: Optional[int] = None,
        locator_extra: Optional[dict] = None,
    ) -> dict:
        provenance = cls._table_count_provenance(
            carriers_label=carriers_label,
            affected_label=affected_label,
            unaffected_label=unaffected_label,
            carriers_count_type=carriers_count_type,
            affected_count_type=affected_count_type,
            unaffected_count_type=unaffected_count_type,
        )
        variant["count_provenance"] = provenance
        observation_provenance = cls._table_observation_provenance(
            source_ref=source_ref,
            column_ref=carriers_label,
            parser=parser,
            row_label=row_label,
            row_ordinal=row_ordinal,
            locator_extra=locator_extra,
        )
        variant.update(observation_provenance)
        patients = variant.setdefault("patients", {})
        if isinstance(patients, dict):
            for key, value in observation_provenance.items():
                if value is not None:
                    patients.setdefault(key, value)
        return variant

    def _is_variant_table_header(self, line: str) -> bool:
        """
        Check if a line looks like a variant table header row.

        Requires at least one cDNA/protein-like header AND one count-like header,
        OR two different variant notation headers (cDNA + protein).
        """
        if "|" not in line:
            return False

        parts = self._markdown_cells(line)
        if not parts:
            # Some converters omit the outer Markdown border while retaining
            # the column delimiters (``Gene | cDNA | carriers``).  Preserve
            # interior blanks here just as the row parser does; otherwise the
            # header gate rejects a shape the parser can already split.
            parts = [part.strip() for part in line.split("|")]
        if self._looks_like_gwas_header(parts):
            return False

        normalized_parts = [
            re.sub(r"[^a-z0-9.+/-]+", " ", p.lower()).strip() for p in parts
        ]
        unnamed_count = sum(p.startswith("unnamed") for p in normalized_parts)
        if unnamed_count and (
            unnamed_count >= max(2, len(parts) // 2)
            or any(p.startswith("table ") for p in normalized_parts)
        ):
            return False

        has_cdna_header = any(
            self._header_matches(part, self.VARIANT_CDNA_HEADERS) for part in parts
        )
        has_protein_header = any(
            self._header_matches(part, self.VARIANT_PROTEIN_HEADERS) for part in parts
        )
        has_count_header = any(
            self._header_matches(part, self.VARIANT_COUNT_HEADERS) for part in parts
        )
        has_unaffected_header = any(
            self._header_matches(part, self.VARIANT_UNAFFECTED_HEADERS)
            or names_genotype_positive_phenotype_negative(part)
            for part in parts
        )
        has_affected_header = any(
            self._header_matches(part, self.VARIANT_AFFECTED_HEADERS)
            and not self._header_matches(part, self.VARIANT_UNAFFECTED_HEADERS)
            for part in parts
        )
        has_clinical_count_header = (
            has_count_header or has_affected_header or has_unaffected_header
        )
        has_row_level_clinical_header = self._looks_like_row_level_clinical_header(
            parts
        )

        # Accept: (cDNA OR protein) AND count
        # OR: row-level clinical mutation list where each row is one carrier
        # OR: cDNA AND protein (variant mapping table)
        return (has_cdna_header or has_protein_header) and (
            has_clinical_count_header
            or has_row_level_clinical_header
            or (has_cdna_header and has_protein_header)
        )

    def _gene_symbols_in_table_label(self, label: str) -> set[str]:
        """Return likely gene symbols mentioned in a table title/caption."""
        if not label:
            return set()

        symbols: set[str] = set()
        for match in self.TABLE_LABEL_GENE_RE.finditer(label):
            token = match.group(0)
            if token in self.TABLE_LABEL_GENE_STOPWORDS:
                continue
            if re.fullmatch(r"[A-Z]\d+", token):
                continue
            if len(token) <= 3 and token not in {
                "TTN",
                "APC",
                "RET",
                "VHL",
                "NF1",
                "NF2",
            }:
                continue
            if token.startswith("LQT") or token.startswith("SQT"):
                continue
            symbols.add(token)
        return symbols

    def _gene_scope_from_table_label(self, label: str) -> set[str]:
        """Return explicit target genes implied by a table title."""
        symbols = {
            symbol
            for symbol in self._gene_symbols_in_table_label(label)
            if symbol in self.TABLE_LABEL_EXPLICIT_GENES
        }
        label_upper = label.upper()
        for alias, gene in self.TABLE_LABEL_GENE_ALIASES.items():
            if re.search(rf"\b{re.escape(alias)}\b", label_upper):
                symbols.add(gene)
        for gene in known_gene_aliases(include_query_aliases=False):
            if gene_alias_regex(gene, include_query_aliases=False).search(label):
                symbols.add(gene)
        return symbols

    # Rare all-alpha gene symbols worth scoping even without a digit. Mirrors the
    # short-token whitelist in `_gene_symbols_in_table_label` so caption prose
    # (COMPENDIUM/PROPERTIES/TESTING/...) is not mistaken for a gene.
    _OPEN_VOCAB_ALPHA_GENES = {"TTN", "APC", "RET", "VHL", "NF1", "NF2"}

    def _contextual_gene_symbols_in_table_label(self, label: str) -> set[str]:
        """Return all-letter gene tokens when the caption labels them as genes."""
        if not label:
            return set()

        from pipeline.table_router import _gene_symbol_tokens

        symbols: set[str] = set()
        for match in self.TABLE_LABEL_CONTEXTUAL_GENE_RE.finditer(label):
            for raw_token in match.groups():
                token = (raw_token or "").strip()
                if (
                    not token
                    or token != token.upper()
                    or token in self.TABLE_LABEL_GENE_STOPWORDS
                    or token.startswith(("LQT", "SQT"))
                    or token not in _gene_symbol_tokens(token)
                ):
                    continue
                if token.isalpha() and len(token) > 6:
                    continue
                symbols.add(token)
        return symbols

    def _fixed_width_gene_scope_from_table_label(self, label: str) -> set[str]:
        """Open-vocabulary gene scope for the fixed-width off-target guard.

        The markdown parser scopes arbitrary genes via
        `_gene_symbols_in_table_label`, but that helper is too noisy for the
        fixed-width guard's `bool(scope) and target not in scope` logic: it keeps
        ALL-CAPS non-genes (ETABLE/COMPENDIUM/PROPERTIES/...) that would make
        scope non-empty for nearly every caption and over-suppress claimable
        tables. Compose a tighter scope instead:

          explicit cardiac genes + LQT alias resolution
          ∪ confidently gene-shaped tokens from the careful `_gene_symbol_tokens`
            extractor (it excludes protein-/cDNA-like tokens), restricted to
            tokens that carry a digit, are a known all-alpha gene symbol, or are
            all-alpha tokens in a caption context that explicitly labels them as
            genes/variants/mutations.

        `_gene_symbol_tokens` ignores bare LQT/LQTS but still emits LQT1/LQT2/...,
        so drop LQT*/SQT* here and let the alias map resolve them to a gene.
        """
        from pipeline.table_router import _gene_symbol_tokens

        scope = set(self._gene_scope_from_table_label(label))
        for token in _gene_symbol_tokens(label):
            if (
                token in self.TABLE_LABEL_GENE_STOPWORDS
                or token.startswith("LQT")
                or token.startswith("SQT")
            ):
                continue
            if (
                any(ch.isdigit() for ch in token)
                or token in self._OPEN_VOCAB_ALPHA_GENES
            ):
                scope.add(token)
        scope.update(self._contextual_gene_symbols_in_table_label(label))
        return scope

    def _parse_lqt_fixed_width_variant_row(
        self,
        stripped: str,
        gene_symbol: str,
        current_table_label: str,
    ) -> Optional[dict]:
        """Parse LQT registry supplement rows with cDNA/protein/count columns."""
        if not re.search(r"(?:^|[\s*])(?:[cｃ]\.?\s*\d|p\.)", stripped):
            return None

        cdna = None
        cdna_match = re.search(
            r"(?:[cｃ]\.?\s*\d+(?:[+-]\d+|[-_]\d+)?\s*"
            r"(?:[ACGTacgt]\s*>\s*[ACGTacgt]|del\s*[ACGTacgt]*|"
            r"dup\s*[ACGTacgt]*|ins\s*[ACGTacgt]*))",
            stripped,
        )
        if cdna_match:
            cdna_raw = (
                cdna_match.group(0)
                .replace("ｃ", "c")
                .replace(" ", "")
                .replace("\u3000", "")
            )
            cdna = self._valid_table_cdna(cdna_raw, gene_symbol)

        protein = None
        protein_match = re.search(r"\bp\.\s*", stripped, re.IGNORECASE)
        if protein_match:
            protein_tokens: list[str] = []
            for token in stripped[protein_match.end() :].split():
                clean_token = token.strip(",;")
                if (
                    not clean_token
                    or clean_token.startswith("+")
                    or clean_token.isdigit()
                    or clean_token.upper()
                    in {"N", "C", "MS", "TM", "DI", "DII", "DIII", "DIV"}
                    or clean_token.lower() in {"c-loop", "s5", "s6", "diii-div"}
                    or "term" in clean_token.lower()
                    or "pore" in clean_token.lower()
                    or clean_token.lower().startswith("splicing")
                ):
                    break
                protein_tokens.append(clean_token)
            if protein_tokens:
                protein_raw = "p." + "".join(protein_tokens)
                protein = self._valid_table_protein(protein_raw)

        if not cdna and not protein:
            return None

        numeric_tokens = [int(token) for token in stripped.split() if token.isdigit()]
        if len(numeric_tokens) < 3:
            return None
        count = numeric_tokens[0]
        affected_count = numeric_tokens[-2]
        return self._attach_table_count_provenance(
            {
                "gene_symbol": gene_symbol,
                "cdna_notation": cdna,
                "protein_notation": protein,
                "clinical_significance": "pathogenic",
                "patients": {
                    "count": count,
                    "phenotype": f"{gene_symbol}-associated disease",
                },
                "penetrance_data": {
                    "total_carriers_observed": count,
                    "affected_count": affected_count,
                },
                "individual_records": [],
                "functional_data": {"summary": "", "assays": []},
                "segregation_data": None,
                "population_frequency": None,
                "evidence_level": "medium",
                "source_location": current_table_label
                or "Fixed-width LQT mutation table",
                "additional_notes": "Parsed via deterministic fixed-width LQT mutation table parser",
                "key_quotes": [],
            },
            source_ref=current_table_label or "Fixed-width LQT mutation table",
            parser="fixed_width_lqt",
            carriers_label="N",
            affected_label="Syncope",
            unaffected_label=None,
            carriers_count_type="per_variant_carrier",
            affected_count_type="case",
            unaffected_count_type=None,
            row_label=stripped,
        )

    def _normalize_lqts_compendium_protein(
        self, protein_raw: Optional[str]
    ) -> Optional[str]:
        if not protein_raw:
            return None
        compact = re.sub(r"\s+", " ", protein_raw.strip())

        insertion_dup = re.match(
            r"^([ACDEFGHIKLMNPQRSTVWY]+)\s+(\d+)-(\d+)\s+dup$",
            compact,
            re.IGNORECASE,
        )
        if insertion_dup:
            compact = f"{insertion_dup.group(1)[0].upper()}{insertion_dup.group(2)}ins"

        range_deletion = re.match(
            r"^(\d+)-(\d+)\s+del\s+([ACDEFGHIKLMNPQRSTVWY]+)$",
            compact,
            re.IGNORECASE,
        )
        if range_deletion:
            compact = (
                f"{range_deletion.group(3)[-1].upper()}{range_deletion.group(2)}del"
            )

        numeric_deletion = re.match(
            r"^(\d+)\s+del\s+([ACDEFGHIKLMNPQRSTVWY])$",
            compact,
            re.IGNORECASE,
        )
        if numeric_deletion:
            compact = (
                f"{numeric_deletion.group(2).upper()}{numeric_deletion.group(1)}del"
            )

        numeric_insertion = re.match(
            r"^(\d+)\s+ins\s+([ACDEFGHIKLMNPQRSTVWY]+)$",
            compact,
            re.IGNORECASE,
        )
        if numeric_insertion:
            compact = (
                f"{numeric_insertion.group(2)[0].upper()}"
                f"{numeric_insertion.group(1)}ins"
            )

        frameshift = re.match(
            r"^([ACDEFGHIKLMNPQRSTVWY]\d+)fs/\d+$",
            compact,
            re.IGNORECASE,
        )
        if frameshift:
            compact = f"{frameshift.group(1).upper()}fsX"

        splice = re.match(
            r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)sp$",
            compact,
            re.IGNORECASE,
        )
        if splice:
            compact = f"{splice.group(1).upper()}{splice.group(2)}X"

        return self._valid_table_protein(compact)

    def _extract_lqts_compendium_protein(self, prefix: str) -> Optional[str]:
        patterns = [
            r"[ACDEFGHIKLMNPQRSTVWY]+\s+\d+-\d+\s+dup",
            r"\d+-\d+\s+del\s+[ACDEFGHIKLMNPQRSTVWY]+",
            r"\d+\s+del\s+[ACDEFGHIKLMNPQRSTVWY]",
            r"\d+\s+ins\s+[ACDEFGHIKLMNPQRSTVWY]+",
            r"[ACDEFGHIKLMNPQRSTVWY]\d+fs/\d+",
            r"[ACDEFGHIKLMNPQRSTVWY]\d+sp",
            r"[ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWYX]",
        ]
        candidates: list[str] = []
        for pattern in patterns:
            candidates.extend(
                match.group(0)
                for match in re.finditer(pattern, prefix, flags=re.IGNORECASE)
            )
        if not candidates:
            return None
        return max(candidates, key=len)

    def _parse_lqts_compendium_status(
        self, count_ethnicity: str, status: str
    ) -> Optional[tuple[int, int, int, bool]]:
        count_match = re.match(r"\s*(\d+)", count_ethnicity)
        if not count_match:
            return None
        count = int(count_match.group(1))
        control_like = bool(
            re.search(r"\b(rare control|polymorphism)\b", status, re.IGNORECASE)
        )
        if control_like:
            return count, 0, count, True
        return count, count, 0, False

    def _lqts_compendium_variant(
        self,
        *,
        gene_symbol: str,
        protein_raw: Optional[str],
        count_ethnicity: str,
        status: str,
        source_location: str,
    ) -> Optional[dict]:
        protein = self._normalize_lqts_compendium_protein(protein_raw)
        if not protein:
            return None
        parsed_status = self._parse_lqts_compendium_status(count_ethnicity, status)
        if not parsed_status:
            return None
        count, affected_count, unaffected_count, control_like = parsed_status

        count_label = "Number Ethnicity"
        unaffected_label = count_label if control_like else None
        affected_label = None if control_like else count_label
        return self._attach_table_count_provenance(
            {
                "gene_symbol": gene_symbol,
                "cdna_notation": None,
                "protein_notation": protein,
                "clinical_significance": "benign" if control_like else "pathogenic",
                "patients": {
                    "count": count,
                    "phenotype": "unaffected control"
                    if control_like
                    else f"{gene_symbol}-associated disease",
                },
                "penetrance_data": {
                    "total_carriers_observed": count,
                    "affected_count": affected_count,
                    "unaffected_count": unaffected_count,
                },
                "individual_records": [],
                "functional_data": {"summary": "", "assays": []},
                "segregation_data": None,
                "population_frequency": None,
                "evidence_level": "medium",
                "source_location": source_location
                or "LQTS compendium summary of all mutations",
                "additional_notes": "Parsed via deterministic LQTS compendium table parser",
                "key_quotes": [],
            },
            source_ref=source_location or "LQTS compendium summary of all mutations",
            parser="lqts_compendium",
            carriers_label=count_label,
            affected_label=affected_label,
            unaffected_label=unaffected_label,
            carriers_count_type="per_variant_carrier",
            affected_count_type="case" if affected_label else None,
            unaffected_count_type="unaffected_control" if unaffected_label else None,
            row_label=f"{protein_raw or protein} | {count_ethnicity} | {status}",
        )

    def _parse_lqts_compendium_variant_row(
        self,
        stripped: str,
        gene_symbol: str,
        current_table_label: str,
    ) -> Optional[dict]:
        """Parse PMID 19841300-style mixed-gene LQTS compendium rows."""
        if stripped.startswith("|"):
            cells = [cell.strip() for cell in stripped.strip("|").split("|")]
            cells = [cell for cell in cells if cell]
            if (
                len(cells) < 7
                or set("".join(cells)) <= {"-", ":", " "}
                or not cells[0].upper().startswith(gene_symbol.upper())
            ):
                return None
            mutation_type_idx = next(
                (
                    idx
                    for idx, cell in enumerate(cells)
                    if cell.lower()
                    in {kind.lower() for kind in self.LQTS_COMPENDIUM_MUTATION_TYPES}
                ),
                None,
            )
            if mutation_type_idx is None or mutation_type_idx < 2:
                return None
            return self._lqts_compendium_variant(
                gene_symbol=gene_symbol,
                protein_raw=cells[mutation_type_idx - 1],
                count_ethnicity=cells[-2],
                status=cells[-1],
                source_location=current_table_label,
            )

        if not stripped.upper().startswith(gene_symbol.upper()):
            return None
        status_match = re.search(
            r"\s(?P<count_ethnicity>\d+\s*[A-Za-z]+(?:[>=][A-Za-z]+)*)\s+"
            r"(?P<status>Rare control|Polymorphism|Case)\s*$",
            stripped,
            re.IGNORECASE,
        )
        if not status_match:
            return None
        left = stripped[: status_match.start()].rstrip()
        type_match = re.search(
            r"\s(?P<mutation_type>"
            + "|".join(re.escape(kind) for kind in self.LQTS_COMPENDIUM_MUTATION_TYPES)
            + r")\s+",
            left,
            re.IGNORECASE,
        )
        if not type_match:
            return None
        protein_raw = self._extract_lqts_compendium_protein(left[: type_match.start()])
        return self._lqts_compendium_variant(
            gene_symbol=gene_symbol,
            protein_raw=protein_raw,
            count_ethnicity=status_match.group("count_ethnicity"),
            status=status_match.group("status"),
            source_location=current_table_label,
        )

    def _parse_lqts_compendium_vertical_variants(
        self, full_text: str, gene_symbol: str
    ) -> list[dict]:
        """Parse PDF-converted compendium rows emitted one cell per line."""
        lines = [line.strip() for line in full_text.splitlines()]
        variants: list[dict] = []
        current_table_label = ""
        in_compendium = False
        gene_line_re = re.compile(r"^(KCNQ1|KCNH2|SCN5A)(?:\s+intron\s+\d+)?$")
        count_re = re.compile(r"^\d+\s*[A-Za-z]+(?:[>=][A-Za-z]+)*$")
        status_re = re.compile(r"^(Rare control|Polymorphism|Case)$", re.IGNORECASE)
        mutation_type_re = re.compile(
            r"^("
            + "|".join(re.escape(kind) for kind in self.LQTS_COMPENDIUM_MUTATION_TYPES)
            + r")\b",
            re.IGNORECASE,
        )

        i = 0
        while i < len(lines):
            stripped = lines[i]
            if re.match(
                r"^(?:eTable|(?:Supplementary|Supplemental)?\s*Table)\s+\w+",
                stripped,
                re.IGNORECASE,
            ):
                current_table_label = stripped
                in_compendium = (
                    "compendium summary of all mutations" in stripped.lower()
                )
                i += 1
                continue
            if not in_compendium or not gene_line_re.match(stripped):
                i += 1
                continue

            row_gene = stripped.split()[0].upper()
            j = i + 1
            while j < len(lines) and not gene_line_re.match(lines[j]):
                if re.match(r"^#{1,6}\s+", lines[j]):
                    break
                j += 1

            if row_gene != gene_symbol.upper():
                i = j
                continue

            cells = [cell for cell in lines[i + 1 : j] if cell]
            status_idx = next(
                (idx for idx, cell in enumerate(cells) if status_re.match(cell)),
                None,
            )
            if status_idx is None:
                i = j
                continue
            count_idx = next(
                (
                    idx
                    for idx in range(status_idx - 1, -1, -1)
                    if count_re.match(cells[idx])
                ),
                None,
            )
            mutation_type_idx = next(
                (
                    idx
                    for idx, cell in enumerate(cells[:status_idx])
                    if mutation_type_re.match(cell)
                ),
                None,
            )
            if count_idx is None or mutation_type_idx is None or mutation_type_idx == 0:
                i = j
                continue

            variant = self._lqts_compendium_variant(
                gene_symbol=gene_symbol,
                protein_raw=cells[mutation_type_idx - 1],
                count_ethnicity=cells[count_idx],
                status=cells[status_idx],
                source_location=current_table_label,
            )
            if variant:
                variants.append(variant)
            i = j

        return variants

    LINEARIZED_TABLE_CAPTION_RE = re.compile(
        r"^(?:eTable|(?:Supplementary|Supplemental)?\s*Table)\s+\w+.*"
        r"(?:mutation|variant|carrier|patient|proband)",
        re.IGNORECASE,
    )
    LINEARIZED_TABLE_STOP_RE = re.compile(
        r"^(?:eTable|eFigure|(?:Supplementary|Supplemental)?\s*"
        r"(?:Table|Figure))\s+\w+",
        re.IGNORECASE,
    )

    def _augment_pdf_linearized_tables(self, full_text: str) -> str:
        """Append markdown reconstructions of one-cell-per-line PDF tables."""
        # Reset the per-paper cDNA<->protein pairing map. The reconstructed
        # tables carry an explicit cDNA+protein pairing per row; downstream
        # parsers/scanners sometimes emit a row with only one notation, so we
        # stash the pairing here and backfill the missing side after extraction
        # (see _backfill_variant_notation_pairs).
        self._linearized_variant_pairs = {}
        blocks = self._reconstruct_pdf_linearized_tables(full_text)
        if not blocks:
            return full_text
        self._linearized_variant_pairs = self._pairs_from_reconstructed_blocks(blocks)
        logger.info("Reconstructed %d PDF-linearized table(s)", len(blocks))
        appendix = "\n\n".join(blocks)
        return (
            f"{full_text.rstrip()}\n\n"
            "## Reconstructed PDF-linearized tables\n\n"
            f"{appendix}"
        )

    @staticmethod
    def _notation_pair_key(notation: str) -> str:
        """Whitespace-insensitive, case-insensitive key for pairing notations."""
        return re.sub(r"\s+", "", (notation or "")).lower()

    def _pairs_from_reconstructed_blocks(self, blocks: list[str]) -> dict[str, str]:
        """Map each reconstructed cDNA<->protein cell to its row partner.

        Keyed by ``_notation_pair_key`` so a cDNA-only extracted row can recover
        its protein (and vice versa). cDNA and protein notations never collide
        (``c.`` vs ``p.``), so a single dict is unambiguous. First write wins.
        """
        pairs: dict[str, str] = {}
        for block in blocks:
            rows = [line for line in block.splitlines() if line.strip().startswith("|")]
            if len(rows) < 3:  # header, separator, >=1 data row
                continue
            header = [c.strip().lower() for c in rows[0].strip().strip("|").split("|")]
            if "cdna" not in header or "protein" not in header:
                continue
            cdna_idx = header.index("cdna")
            protein_idx = header.index("protein")
            for line in rows[2:]:  # skip header + separator row
                cells = [c.strip() for c in line.strip().strip("|").split("|")]
                if max(cdna_idx, protein_idx) >= len(cells):
                    continue
                cdna, protein = cells[cdna_idx], cells[protein_idx]
                if not cdna or not protein:
                    continue
                pairs.setdefault(self._notation_pair_key(cdna), protein)
                pairs.setdefault(self._notation_pair_key(protein), cdna)
        return pairs

    def _backfill_variant_notation_pairs(
        self, extracted_data: Optional[dict]
    ) -> Optional[dict]:
        """Fill a missing cDNA or protein notation from the reconstructed pairing.

        Only fills the empty side; never overwrites a notation the extractor
        already produced. No-op when no PDF-linearized table was reconstructed.
        """
        pairs = getattr(self, "_linearized_variant_pairs", None)
        if not pairs or not extracted_data:
            return extracted_data
        for variant in extracted_data.get("variants", []) or []:
            if not isinstance(variant, dict):
                continue
            cdna = (variant.get("cdna_notation") or "").strip()
            protein = (variant.get("protein_notation") or "").strip()
            if cdna and not protein:
                partner = pairs.get(self._notation_pair_key(cdna))
                if partner and partner.lower().startswith("p."):
                    variant["protein_notation"] = partner
            elif protein and not cdna:
                partner = pairs.get(self._notation_pair_key(protein))
                if partner and partner.lower().startswith("c"):
                    variant["cdna_notation"] = partner
        return extracted_data

    def _reconstruct_pdf_linearized_tables(self, full_text: str) -> list[str]:
        """Return pipe-table blocks reconstructed from PDF-linearized cell runs.

        These supplements often preserve every table cell on its own line. We
        detect a variant/count header, then rebuild rows by variant-line
        boundaries and header-derived column positions so the existing
        deterministic markdown parser can consume the table.
        """
        lines = full_text.splitlines()
        blocks: list[str] = []
        i = 0
        while i < len(lines):
            header = self._find_linearized_table_header(lines, i)
            if header is None:
                i += 1
                continue

            caption, headers, data_start = header
            rows, end_idx = self._collect_linearized_table_rows(
                lines, data_start, headers
            )
            if rows:
                blocks.append(self._render_reconstructed_table(caption, headers, rows))
                i = max(end_idx, data_start + 1)
            else:
                i += 1
        return blocks

    def _find_linearized_table_header(
        self, lines: list[str], start_idx: int
    ) -> Optional[tuple[str, list[str], int]]:
        first = lines[start_idx].strip()
        if (
            not first
            or "|" in first
            or not self._looks_like_linearized_header_cell(first)
        ):
            return None

        raw_cells: list[str] = []
        j = start_idx
        max_header_lines = min(len(lines), start_idx + 24)
        while j < max_header_lines:
            cell = lines[j].strip()
            if not cell:
                j += 1
                continue
            if "|" in cell:
                return None
            if self._line_has_variant_notation(cell):
                break
            if j != start_idx and self.LINEARIZED_TABLE_STOP_RE.match(cell):
                return None
            if not self._looks_like_linearized_header_cell(cell):
                if raw_cells and re.fullmatch(r"[A-Za-z/]{1,12}", cell):
                    raw_cells.append(cell)
                    j += 1
                    continue
                if len(raw_cells) < 3:
                    return None
                break
            raw_cells.extend(self._split_linearized_header_line(cell))
            j += 1

        if j >= len(lines) or not self._line_has_variant_notation(lines[j].strip()):
            return None

        header_cells = self._normalize_linearized_header_cells(raw_cells)
        if not self._linearized_header_qualifies(header_cells):
            return None

        output_headers = self._linearized_output_headers(header_cells)
        caption = self._nearest_linearized_table_caption(lines, start_idx)
        if not caption and len(output_headers) < 5:
            return None
        return caption, output_headers, j

    def _nearest_linearized_table_caption(
        self, lines: list[str], header_idx: int
    ) -> str:
        for idx in range(header_idx - 1, max(-1, header_idx - 8), -1):
            candidate = lines[idx].strip()
            if not candidate:
                continue
            if self.LINEARIZED_TABLE_CAPTION_RE.match(candidate):
                return candidate
            if candidate.startswith("|"):
                break
        return ""

    def _split_linearized_header_line(self, line: str) -> list[str]:
        return [
            part.strip()
            for part in re.split(r"\t+|\s{2,}", line.strip())
            if part.strip()
        ]

    def _normalize_linearized_header_cells(self, cells: list[str]) -> list[str]:
        normalized: list[str] = []
        join_previous = {
            "acid",
            "change",
            "effect",
            "count",
            "counts",
            "number",
            "patients",
            "carriers",
            "observed",
        }
        previous_prefix = {
            "amino",
            "amino acid",
            "coding",
            "dna",
            "cdna",
            "nucleotide",
            "protein",
            "mean",
            "total",
            "number of",
            "no.",
        }
        for raw in cells:
            cell = re.sub(r"\s+", " ", raw.strip().strip("*")).strip()
            if not cell:
                continue
            lower = cell.lower()
            if normalized and re.fullmatch(r"[A-Za-z]{1,4}\s+\([^)]{1,30}\)", cell):
                normalized[-1] = f"{normalized[-1]}{cell}"
                continue
            if normalized and re.fullmatch(r"\([^)]{1,30}\)", cell):
                normalized[-1] = f"{normalized[-1]} {cell}"
                continue
            if normalized and (
                lower in join_previous or normalized[-1].lower() in previous_prefix
            ):
                normalized[-1] = f"{normalized[-1]} {cell}"
                continue
            normalized.append(cell)
        return normalized

    def _linearized_header_qualifies(self, cells: list[str]) -> bool:
        if len(cells) < 4 or len(cells) > 18:
            return False
        normalized = [re.sub(r"[^a-z0-9./+-]+", " ", c.lower()).strip() for c in cells]
        has_variant = any(
            any(term in cell for term in ("mutation", "variant", "hgvs", "protein"))
            or cell in {"cdna", "c.", "nucleotide"}
            for cell in normalized
        )
        has_count = any(
            cell in {"n", "no", "number"}
            or "(n)" in cell
            or any(
                term in cell
                for term in (
                    "patient",
                    "carrier",
                    "proband",
                    "affected",
                    "unaffected",
                    "syncope",
                    "case",
                )
            )
            for cell in normalized
        )
        return has_variant and has_count

    def _linearized_output_headers(self, cells: list[str]) -> list[str]:
        headers: list[str] = []
        inserted_variant_columns = False
        for cell in cells:
            lower = re.sub(r"[^a-z0-9./+-]+", " ", cell.lower()).strip()
            if (
                not inserted_variant_columns
                and any(term in lower for term in ("mutation", "variant", "hgvs"))
                and "type" not in lower
            ):
                headers.extend(["cDNA", "Protein"])
                inserted_variant_columns = True
                continue
            if lower == "n":
                headers.append("No. of patients")
            elif "syncope" in lower:
                headers.append("affected")
            else:
                headers.append(cell)
        if not inserted_variant_columns:
            headers = ["cDNA", "Protein", *headers]
        return headers

    def _collect_linearized_table_rows(
        self, lines: list[str], data_start: int, headers: list[str]
    ) -> tuple[list[list[str]], int]:
        rows: list[list[str]] = []
        current: Optional[list[str]] = None
        i = data_start
        while i < len(lines):
            cell = lines[i].strip()
            if not cell or self._is_linearized_page_noise(cell):
                i += 1
                continue
            if rows and self.LINEARIZED_TABLE_STOP_RE.match(cell):
                break
            if rows and self._is_linearized_table_footnote_or_prose(cell):
                break
            if "|" in cell and rows:
                break

            if self._line_has_variant_notation(cell):
                if current:
                    aligned = self._align_linearized_row_cells(current, headers)
                    if aligned:
                        rows.append(aligned)
                current = self._split_linearized_variant_cell(cell)
            elif current and self._looks_like_linearized_data_cell(cell):
                current.append(cell)
            elif rows:
                break
            else:
                return [], i + 1
            i += 1

        if current:
            aligned = self._align_linearized_row_cells(current, headers)
            if aligned:
                rows.append(aligned)
        return rows, i

    def _line_has_variant_notation(self, line: str) -> bool:
        cleaned = line.strip()
        if not cleaned or len(cleaned) > 140:
            return False
        return bool(
            re.search(
                r"(?:^|[\s*])(?:[cｃ]\.?\s*\d|p\.\s*"
                r"(?:[A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY0-9]))",
                cleaned,
                re.IGNORECASE,
            )
        )

    def _split_linearized_variant_cell(self, cell: str) -> list[str]:
        cdna = ""
        protein = ""
        consumed_end = 0
        cdna_match = re.search(
            r"(?:[cｃ]\.?\s*\d+(?:[+-]\d+|[-_]\d+)?\s*"
            r"(?:[ACGTacgt]\s*>\s*[ACGTacgt]|del\s*[ACGTacgt]*|"
            r"dup\s*[ACGTacgt]*|ins\s*[ACGTacgt]*))",
            cell,
        )
        if cdna_match:
            cdna = (
                self._valid_table_cdna(
                    cdna_match.group(0).replace("ｃ", "c").replace("\u3000", "")
                )
                or ""
            )
            consumed_end = max(consumed_end, cdna_match.end())

        protein_match = re.search(r"\bp\.\s*", cell, re.IGNORECASE)
        if protein_match:
            protein_tokens: list[str] = []
            cursor = protein_match.end()
            for match in re.finditer(r"\S+", cell[protein_match.end() :]):
                token_end = protein_match.end() + match.end()
                token = match.group(0).strip(",;")
                if self._linearized_variant_token_stops_protein(token):
                    break
                protein_tokens.append(token)
                cursor = token_end
            if protein_tokens:
                protein = (
                    self._valid_table_protein("p." + "".join(protein_tokens)) or ""
                )
                consumed_end = max(consumed_end, cursor)

        cells = [cdna, protein]
        remainder = cell[consumed_end:].strip(" ,;")
        if remainder and self._looks_like_linearized_variant_remainder(remainder):
            cells.append(remainder)
        return cells

    def _linearized_variant_token_stops_protein(self, token: str) -> bool:
        clean = token.strip().strip(",;")
        if not clean or clean.startswith("+") or clean.isdigit():
            return True
        upper = clean.upper()
        lower = clean.lower()
        return (
            upper in {"N", "C", "MS", "TM", "DI", "DII", "DIII", "DIV"}
            or lower in {"c-loop", "s5", "s6", "diii-div"}
            or "term" in lower
            or "pore" in lower
            or lower.startswith("splicing")
            or lower == "error"
        )

    def _looks_like_linearized_variant_remainder(self, value: str) -> bool:
        lower = value.lower()
        if "splicing" in lower or "error" in lower:
            return False
        if len(value) > 35:
            return False
        return bool(
            re.fullmatch(r"[A-Za-z0-9/().+-]+(?:\s+[A-Za-z0-9/().+-]+)?", value)
        )

    def _align_linearized_row_cells(
        self, cells: list[str], headers: list[str]
    ) -> Optional[list[str]]:
        if not any(cells[:2]) or not any(self._is_integer_cell(c) for c in cells[2:]):
            return None

        count_idx = self._linearized_count_header_index(headers)
        if count_idx is None or count_idx < 2:
            row = cells[: len(headers)]
            return row + [""] * (len(headers) - len(row))

        row = cells[:2]
        rest = cells[2:]
        if (
            row[1]
            and re.search(r"fs(?:x|ter|\*)$", row[1], re.IGNORECASE)
            and rest
            and re.fullmatch(r"\d{2,4}", rest[0])
            and len(rest) > 1
            and not self._is_integer_cell(rest[1])
        ):
            row[1] = f"{row[1]}{rest.pop(0)}"
        descriptor_slots = max(0, count_idx - 2)
        descriptors: list[str] = []
        while rest and len(descriptors) < descriptor_slots:
            if self._is_integer_cell(rest[0]):
                break
            descriptors.append(rest.pop(0))
        descriptors.extend([""] * (descriptor_slots - len(descriptors)))

        numeric_slots = len(headers) - count_idx
        numeric = rest[:]
        mean_qtc_idx = next(
            (
                idx
                for idx, header in enumerate(headers)
                if "qtc" in header.lower() or "qt interval" in header.lower()
            ),
            None,
        )
        if len(numeric) == numeric_slots - 1 and mean_qtc_idx is not None:
            relative_qtc_idx = mean_qtc_idx - count_idx
            if 0 <= relative_qtc_idx <= len(numeric):
                qtc_value = (
                    int(numeric[relative_qtc_idx])
                    if relative_qtc_idx < len(numeric)
                    and numeric[relative_qtc_idx].isdigit()
                    else None
                )
                if qtc_value is None or qtc_value < 100:
                    numeric.insert(relative_qtc_idx, "")
        numeric = numeric[:numeric_slots]
        numeric.extend([""] * (numeric_slots - len(numeric)))

        row.extend(descriptors)
        row.extend(numeric)
        row = row[: len(headers)]
        row.extend([""] * (len(headers) - len(row)))
        return row

    def _linearized_count_header_index(self, headers: list[str]) -> Optional[int]:
        for idx, header in enumerate(headers):
            normalized = re.sub(r"[^a-z0-9]+", " ", header.lower()).strip()
            if normalized in {"n", "no of patients", "number of patients"}:
                return idx
            if "patient" in normalized or "carrier" in normalized:
                return idx
        return None

    def _is_integer_cell(self, value: str) -> bool:
        return bool(re.fullmatch(r"\d+", value.strip()))

    def _looks_like_linearized_header_cell(self, cell: str) -> bool:
        if len(cell) > 80 or cell.startswith("#"):
            return False
        lower = cell.lower().strip()
        if re.fullmatch(r"\([^)]{1,30}\)", cell) or re.fullmatch(
            r"[A-Za-z]{1,4}\s+\([^)]{1,30}\)", cell
        ):
            return True
        return bool(
            re.search(
                r"\b(mutation|variant|hgvs|protein|nucleotide|cdna|site|"
                r"female|male|proband|patient|carrier|mean|qtc|syncope|"
                r"ca/vf|affected|unaffected|number|count|n)\b",
                lower,
            )
        )

    def _looks_like_linearized_data_cell(self, cell: str) -> bool:
        if len(cell) > 90 or cell.startswith("#"):
            return False
        if self._is_integer_cell(cell):
            return True
        if re.fullmatch(r"[A-Za-z0-9/().+-]+(?:\s+[A-Za-z0-9/().+-]+){0,4}", cell):
            return True
        return False

    def _is_linearized_page_noise(self, cell: str) -> bool:
        return bool(
            re.match(r"^#{1,6}\s+Page\s+\d+", cell, re.IGNORECASE)
            or cell.startswith("©")
            or "all rights reserved" in cell.lower()
        )

    def _is_linearized_table_footnote_or_prose(self, cell: str) -> bool:
        if re.match(r"^[A-Z]:\s", cell):
            return True
        if len(cell) > 90 and not self._line_has_variant_notation(cell):
            return True
        if cell.endswith(".") and len(cell.split()) > 7:
            return True
        return False

    def _render_reconstructed_table(
        self, caption: str, headers: list[str], rows: list[list[str]]
    ) -> str:
        def clean(value: str) -> str:
            cleaned = re.sub(r"\s+", " ", (value or "").replace("|", "/")).strip()
            return cleaned or "-"

        block: list[str] = []
        if caption:
            block.append(clean(caption))
        else:
            block.append("Reconstructed PDF-linearized variant table")
        block.append("| " + " | ".join(clean(header) for header in headers) + " |")
        block.append("| " + " | ".join("---" for _ in headers) + " |")
        for row in rows:
            block.append("| " + " | ".join(clean(cell) for cell in row) + " |")
        return "\n".join(block)

    @staticmethod
    def _join_wrapped_markdown_table_lines(lines: list[str]) -> list[str]:
        """Join DOC/PDF-converted markdown table rows split across physical lines.

        Word-to-markdown conversion often wraps a header or long nucleotide cell:

            | Region | Nucleotide | Variant | Mutation
                            Type | Location | No. of patients |

        The parser expects one logical table row per line. Join only continuations
        after a pipe-starting row and only when the continuation still contains a
        pipe, which keeps ordinary prose outside tables untouched.
        """
        joined: list[str] = []
        idx = 0
        while idx < len(lines):
            line = lines[idx]
            if not line.lstrip().startswith("|"):
                joined.append(line)
                idx += 1
                continue

            current = line.rstrip()
            idx += 1
            while idx < len(lines):
                nxt = lines[idx]
                stripped = nxt.strip()
                if not stripped:
                    break
                if nxt.lstrip().startswith("|"):
                    break
                if "|" not in nxt:
                    break
                current = f"{current} {stripped}"
                idx += 1
            joined.append(current)
        return joined

    @classmethod
    def _markdown_table_caption_queue(cls, lines: list[str]) -> list[str]:
        """Return table captions in document order for unlabeled table blocks.

        Some folded supplements emit all captions first, then a sequence of bare
        markdown tables. Capturing captions in order lets the parser scope table
        block 1 to caption 1, block 2 to caption 2, and so on.
        """

        def clean_caption(value: str) -> str:
            return value.lstrip("#").strip().replace("*", "").strip()

        def is_caption_start(value: str, next_value: str = "") -> bool:
            cleaned = clean_caption(value)
            if not cleaned or cleaned.startswith("|") or len(cleaned) > 220:
                return False
            if re.match(
                r"^(?:eTable|(?:Supplementary|Supplemental|Online)\s+Table|Table)\b"
                r"\s*[\w\d]+(?:[\.:]|\s|$)",
                cleaned,
                re.IGNORECASE,
            ):
                return True
            if cleaned.lower() == "table":
                nxt = clean_caption(next_value)
                return bool(re.match(r"^\d+[\.:]?\s+", nxt))
            return False

        captions: list[str] = []
        idx = 0
        while idx < len(lines):
            line = lines[idx]
            next_line = lines[idx + 1] if idx + 1 < len(lines) else ""
            if not is_caption_start(line, next_line):
                idx += 1
                continue

            parts = [clean_caption(line)]
            idx += 1
            while idx < len(lines):
                current = lines[idx]
                stripped = current.strip()
                following = lines[idx + 1] if idx + 1 < len(lines) else ""
                if not stripped or stripped.startswith("|"):
                    break
                if is_caption_start(current, following):
                    break
                cleaned = clean_caption(current)
                if cleaned:
                    parts.append(cleaned)
                idx += 1

            caption = re.sub(r"\s+", " ", " ".join(parts)).strip()
            if caption:
                captions.append(caption)
        return captions

    def _parse_markdown_table_variants(
        self, full_text: str, gene_symbol: Optional[str]
    ) -> List[dict]:
        """
        Best-effort parser for simple markdown tables (fast path for very large tables).

        Returns a minimal variant list without calling the LLM. Intended for papers
        like PMID 19716085 where a single giant table lists hundreds of variants.

        BROADENED (2026-02-10): Now recognizes many more header patterns:
        - cDNA: nucleotide, cDNA, c., HGVS cdna, etc.
        - Protein: variant, amino acid, protein, p., AAChange, mutation, etc.
        - Counts: patient(s), N, affected, carriers, probands, families, subjects, etc.
        """
        if not gene_symbol:
            return []

        lines = self._join_wrapped_markdown_table_lines(full_text.splitlines())
        table_caption_queue = self._markdown_table_caption_queue(lines)
        table_block_index = 0
        table_started = False
        variants = []
        header_idx = {}
        header_mapping = {}  # Maps our standard keys to actual column indices
        header_multi = {"count": [], "affected": [], "unaffected": []}
        active_headers = []
        table_row_ordinal = 0
        row_level_clinical_table = False
        annotation_only_table = False
        current_table_label = ""
        current_table_label_line: Optional[int] = None
        active_table_label = ""
        active_header_line = ""
        normalized_active_headers = []
        active_row_gene_cell = ""
        previous_table_data_line = ""
        active_section_gene: Optional[str] = None
        seen_section_gene_divider = False
        active_grouped_count_subheaders = False
        pending_grouped_gene_scopes: list[set[str]] = []
        pending_grouped_gene_header_line: Optional[int] = None

        from pipeline.table_router import (
            _cell_mentions_target_gene,
            _genes_labelled_by,
            _gene_symbol_tokens,
            _gene_section_divider,
            _infer_unnamed_gene_column,
            _is_non_variant_count_header,
            _normalize_header,
            _split_pipe_row,
            _target_gene_tokens,
        )

        target_gene_tokens = _target_gene_tokens(gene_symbol)

        def grouped_gene_header_scopes(parts: list[str]) -> list[set[str]]:
            """Carry open-vocabulary gene headings across repeated subcolumns."""

            anchors: list[set[str]] = []
            distinct: set[str] = set()
            for cell in parts:
                tokens = _gene_symbol_tokens(cell)
                anchor = tokens if len(tokens) == 1 else set()
                anchors.append(anchor)
                distinct.update(anchor)
            if len(distinct) < 2:
                return []

            scopes: list[set[str]] = []
            current: set[str] = set()
            for anchor in anchors:
                if anchor:
                    current = set(anchor)
                scopes.append(set(current))
            return scopes

        def count_type_for_header(label: Optional[str]) -> Optional[str]:
            if not label:
                return None
            normalized = _normalize_header(label)
            if not normalized:
                return None
            if "family" in normalized or "kindred" in normalized:
                return "family_count"
            if "proband" in normalized:
                return "proband_count"
            if "control" in normalized:
                return "unaffected_control"
            if normalized in {"case", "cases"}:
                return "case"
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
            if any(
                token in normalized for token in ("screened", "ntested", "numbertested")
            ):
                return "screened_N"
            return "per_variant_carrier"

        def update_table_label(text: str, line_number: int) -> None:
            nonlocal current_table_label, current_table_label_line
            candidate = text
            # Captions are frequently emitted as a single-cell table row, e.g.
            # `| **Supplemental Table 1. KCNQ1 variants ...** | | | |`. Pull the
            # first non-empty cell so a gene named only in the caption (and not
            # in a per-row Gene column) still scopes the table.
            if candidate.lstrip().startswith("|"):
                row_cells = [c.strip() for c in candidate.split("|") if c.strip()]
                candidate = row_cells[0] if row_cells else ""
            heading = candidate.lstrip("#").strip().replace("*", "").strip()
            if re.match(
                r"^(?:etable|(?:supplement\w*\s+)?table)\s+\w+(?:[\.:]|\s|$)",
                heading,
                re.IGNORECASE,
            ):
                current_table_label = heading
                current_table_label_line = line_number

        def table_label_matches_target(label: str) -> bool:
            if not label:
                return True
            mentioned = set(self._gene_scope_from_table_label(label))
            mentioned.update(self._contextual_gene_symbols_in_table_label(label))
            if not mentioned:
                mentioned = self._gene_symbols_in_table_label(label)
            return not mentioned or gene_symbol.upper() in mentioned

        for line_number, line in enumerate(lines, start=1):
            stripped_line = line.strip()
            if not table_started:
                update_table_label(stripped_line, line_number)

                if (
                    stripped_line.startswith("|")
                    and not (set(stripped_line) <= {"|", "-", " ", ":"})
                    and not self._is_variant_table_header(line)
                ):
                    candidate_scopes = grouped_gene_header_scopes(_split_pipe_row(line))
                    if candidate_scopes:
                        pending_grouped_gene_scopes = candidate_scopes
                        pending_grouped_gene_header_line = line_number
                elif stripped_line and not stripped_line.startswith("|"):
                    pending_grouped_gene_scopes = []
                    pending_grouped_gene_header_line = None

                # Detect header row using broadened patterns
                if self._is_variant_table_header(line):
                    parts = _split_pipe_row(line)
                    if self._looks_like_gwas_header(parts):
                        table_started = False
                        header_mapping = {}
                        header_idx = {}
                        header_multi = {"count": [], "affected": [], "unaffected": []}
                        row_level_clinical_table = False
                        continue
                    row_level_clinical_table = (
                        self._looks_like_row_level_clinical_header(parts)
                    )
                    annotation_only_table = not row_level_clinical_table and any(
                        self._is_variant_annotation_header(part) for part in parts
                    )
                    queued_table_label = (
                        table_caption_queue[table_block_index]
                        if table_block_index < len(table_caption_queue)
                        else ""
                    )
                    table_block_index += 1
                    local_table_label = (
                        current_table_label
                        if current_table_label_line is not None
                        and line_number - current_table_label_line <= 8
                        else ""
                    )
                    active_table_label = local_table_label or queued_table_label
                    preceding_line = next(
                        (
                            line.strip()
                            for line in reversed(
                                lines[max(0, line_number - 5) : line_number - 1]
                            )
                            if line.strip()
                        ),
                        "",
                    )
                    control_table = any(
                        re.search(
                            r"\bcontrol variants?\b|\bvariants? (?:found|identified|observed) in "
                            r"(?:(?:healthy|unaffected) )?controls\b",
                            label,
                            re.IGNORECASE,
                        )
                        for label in (active_table_label, preceding_line)
                        if not label.startswith("|")
                    )
                    active_header_line = line.strip()
                    active_headers = parts
                    normalized_active_headers = [
                        _normalize_header(header) for header in active_headers
                    ]
                    table_row_ordinal = 0
                    active_row_gene_cell = ""
                    previous_table_data_line = ""
                    active_section_gene = None
                    seen_section_gene_divider = False
                    active_grouped_count_subheaders = False
                    grouped_scopes = (
                        pending_grouped_gene_scopes
                        if pending_grouped_gene_header_line is not None
                        and line_number - pending_grouped_gene_header_line <= 3
                        and len(pending_grouped_gene_scopes) == len(parts)
                        else []
                    )
                    pending_grouped_gene_scopes = []
                    pending_grouped_gene_header_line = None
                    for idx, name in enumerate(parts):
                        if grouped_scopes and not (
                            grouped_scopes[idx] & target_gene_tokens
                        ):
                            continue
                        name_lower = name.lower().strip()
                        header_idx[name_lower] = idx

                        # Map to standard keys for retrieval
                        if self._header_matches(name, self.VARIANT_CDNA_HEADERS):
                            header_mapping["cdna"] = idx
                        if (
                            self._header_matches(name, self.VARIANT_PROTEIN_HEADERS)
                            and "type" not in name_lower
                        ):
                            header_mapping["protein"] = idx
                        if self._is_gene_column_header(name):
                            header_mapping["gene"] = idx
                        if _normalize_header(name) == "genotype":
                            header_mapping["genotype"] = idx
                        if (
                            _normalize_header(name)
                            in self.VARIANT_CLASSIFICATION_HEADERS
                        ):
                            header_mapping["clinical_significance"] = idx
                        if self._header_matches(name, self.VARIANT_COUNT_HEADERS):
                            header_mapping["count"] = idx
                            header_multi["count"].append(idx)
                        if self._header_matches(name, self.VARIANT_ROW_LEVEL_HEADERS):
                            header_mapping["row_subject"] = idx
                        is_unaffected_header = self._header_matches(
                            name, self.VARIANT_UNAFFECTED_HEADERS
                        ) or names_genotype_positive_phenotype_negative(name)
                        if is_unaffected_header:
                            header_mapping["unaffected"] = idx
                            header_multi["unaffected"].append(idx)
                        elif self._header_matches(name, self.VARIANT_AFFECTED_HEADERS):
                            header_mapping["affected"] = idx
                            header_multi["affected"].append(idx)

                    # A count column named for one phenotype ("Affected
                    # patients", "Unaffected carriers") is that phenotype's
                    # count, not part of the carrier total, whenever the table
                    # also prints a plain count of this study's carriers the
                    # rows can be read from. An allele or gnomAD count is not
                    # one, nor is a count of earlier reports (other cohorts,
                    # the literature, BIC or LOVD entries). When those are the
                    # only other counts, as beside "Affected families/patients
                    # (number)", the phenotype-named column is the table's
                    # people count and stays in the carrier total.
                    #
                    # A count of families is a carrier count only for columns
                    # that name carriers themselves ("Affected carriers"):
                    # beside "BC families (n = 741)" a column of cases is one
                    # more cohort of the same row, not a part of the families.
                    def phenotype_columns_beside_a_plain_count(
                        phenotype_columns: set, people_only: bool
                    ) -> Optional[List[int]]:
                        plain = [
                            idx
                            for idx in header_multi["count"]
                            if idx not in phenotype_columns
                        ]
                        if phenotype_columns.intersection(
                            header_multi["count"]
                        ) and any(
                            not _is_non_variant_count_header(
                                normalized_active_headers[idx],
                                normalized_active_headers,
                            )
                            and not (
                                people_only
                                and re.search(
                                    r"famil|kindred|pedigree",
                                    normalized_active_headers[idx],
                                )
                            )
                            for idx in plain
                        ):
                            return plain
                        return None

                    phenotype_named = set(header_multi["affected"]) | set(
                        header_multi["unaffected"]
                    )
                    plain_count_columns = phenotype_columns_beside_a_plain_count(
                        phenotype_named, people_only=True
                    ) or phenotype_columns_beside_a_plain_count(
                        {
                            idx
                            for idx in phenotype_named
                            if "carrier" in normalized_active_headers[idx]
                        },
                        people_only=False,
                    )
                    if plain_count_columns:
                        header_multi["count"] = plain_count_columns
                        header_mapping["count"] = plain_count_columns[-1]

                    if "gene" not in header_mapping:
                        table_data_lines: list[str] = []
                        for candidate in lines[line_number:]:
                            candidate_stripped = candidate.strip()
                            if not candidate_stripped.startswith("|"):
                                break
                            if set(candidate_stripped) <= {"|", "-", " ", ":"}:
                                continue
                            table_data_lines.append(candidate)
                        inferred_gene_idx = _infer_unnamed_gene_column(
                            parts,
                            table_data_lines,
                            target_gene=gene_symbol,
                        )
                        if inferred_gene_idx is not None:
                            header_mapping["gene"] = inferred_gene_idx

                    table_started = True
                continue

            # Stop when table ends
            if not stripped_line.startswith("|"):
                table_started = False
                header_mapping = {}
                header_idx = {}
                header_multi = {"count": [], "affected": [], "unaffected": []}
                active_headers = []
                normalized_active_headers = []
                table_row_ordinal = 0
                row_level_clinical_table = False
                annotation_only_table = False
                active_table_label = ""
                active_header_line = ""
                active_row_gene_cell = ""
                previous_table_data_line = ""
                active_section_gene = None
                seen_section_gene_divider = False
                active_grouped_count_subheaders = False
                update_table_label(stripped_line, line_number)
                continue

            # Skip separator rows
            if set(line.strip()) <= {"|", "-", " ", ":"}:
                continue

            cells = _split_pipe_row(line)
            if len(cells) < 2:  # Relaxed from 3 to 2 for simpler tables
                continue

            # HTML-to-markdown can flatten a colspan header into two rows while
            # left-aligning the child labels. For example, a parent ``Number of
            # patients`` at column 4 followed by ``BrS+ | BrS-`` actually means
            # columns 4/5 are affected/unaffected subgroups. Recover that exact
            # structural relationship before treating the child row as data.
            # The guard is intentionally narrow: exactly one parent count
            # column, exactly two non-empty child cells, opposite +/- phenotype
            # labels, and no variant identity on the child row.
            nonempty_child_headers = [cell.strip() for cell in cells if cell.strip()]
            count_parents = list(dict.fromkeys(header_multi.get("count", [])))

            def phenotype_subheader_role(label: str) -> Optional[str]:
                compact = re.sub(r"\s+", "", label).casefold()
                if re.search(r"(?:brs|lqt|phenotype|disease)[+＋]$", compact):
                    return "affected"
                if re.search(r"(?:brs|lqt|phenotype|disease)[\-−–]$", compact):
                    return "unaffected"
                return None

            child_roles = [
                phenotype_subheader_role(label) for label in nonempty_child_headers
            ]
            if (
                table_row_ordinal == 0
                and len(count_parents) == 1
                and len(nonempty_child_headers) == 2
                and set(child_roles) == {"affected", "unaffected"}
                and count_parents[0] + 1 < len(active_headers)
            ):
                parent_idx = count_parents[0]
                role_to_label = dict(zip(child_roles, nonempty_child_headers))
                parent_label = active_headers[parent_idx].strip() or "count"
                affected_idx = parent_idx + child_roles.index("affected")
                unaffected_idx = parent_idx + child_roles.index("unaffected")
                header_multi["count"] = [parent_idx, parent_idx + 1]
                header_multi["affected"] = [affected_idx]
                header_multi["unaffected"] = [unaffected_idx]
                header_mapping["count"] = parent_idx
                header_mapping["affected"] = affected_idx
                header_mapping["unaffected"] = unaffected_idx
                active_headers[affected_idx] = (
                    f"{parent_label} / {role_to_label['affected']}"
                )
                active_headers[unaffected_idx] = (
                    f"{parent_label} / {role_to_label['unaffected']}"
                )
                normalized_active_headers = [
                    _normalize_header(header) for header in active_headers
                ]
                active_header_line = f"{active_header_line}\nSubheaders: {line.strip()}"
                active_grouped_count_subheaders = True
                continue

            divider_gene = _gene_section_divider(
                cells,
                target_gene=gene_symbol,
                allow_unknown=seen_section_gene_divider,
            )
            if divider_gene is not None:
                active_section_gene = divider_gene
                seen_section_gene_divider = True
                continue
            if (
                active_section_gene is not None
                and active_section_gene.upper() != gene_symbol.strip().upper()
            ):
                continue
            table_row_ordinal += 1
            prior_table_data_line = previous_table_data_line
            previous_table_data_line = line.strip()

            def usable_indices(key: str) -> List[int]:
                raw_indices = list(header_multi.get(key, []))
                mapped_idx = header_mapping.get(key)
                if mapped_idx is not None and mapped_idx not in raw_indices:
                    raw_indices.append(mapped_idx)
                if not raw_indices:
                    direct_idx = header_idx.get(key)
                    if direct_idx is not None:
                        raw_indices.append(direct_idx)

                indices: List[int] = []
                for idx in raw_indices:
                    if idx is None or idx >= len(cells):
                        continue
                    if (
                        key in {"count", "affected", "unaffected"}
                        and idx < len(normalized_active_headers)
                        and _is_non_variant_count_header(
                            normalized_active_headers[idx], normalized_active_headers
                        )
                    ):
                        continue
                    indices.append(idx)
                return indices

            def get_col(key: str) -> Optional[str]:
                indices = usable_indices(key)
                if not indices:
                    return None
                idx = indices[0]
                return cells[idx] or None

            def get_cols(key: str) -> List[str]:
                values = []
                for idx in usable_indices(key):
                    if idx < len(cells) and cells[idx]:
                        values.append(cells[idx])
                return values

            def header_labels(key: str) -> List[str]:
                labels = []
                for idx in usable_indices(key):
                    if idx < len(active_headers):
                        label = active_headers[idx].strip()
                        if label:
                            labels.append(label)
                return labels

            def header_label(key: str) -> Optional[str]:
                labels = header_labels(key)
                return "; ".join(labels) if labels else None

            cdna = get_col("cdna")
            protein = get_col("protein")
            row_gene = get_col("gene")
            patient_count_raw = get_col("count")
            affected_raw = get_col("affected")
            unaffected_raw = get_col("unaffected")

            # Gene-grouped tables often use a rowspan-like gene cell: name the
            # gene once, leave continuation rows blank, then name the next gene.
            # Carry the raw cell forward and filter it without requiring either
            # gene to exist in the built-in metadata registry.
            if header_mapping.get("gene") is not None:
                explicit_gene_cell = (row_gene or "").strip()
                if explicit_gene_cell:
                    active_row_gene_cell = explicit_gene_cell
                else:
                    explicit_gene_cell = active_row_gene_cell
                gene_tokens = _gene_symbol_tokens(explicit_gene_cell)
                if (
                    explicit_gene_cell
                    and not _cell_mentions_target_gene(explicit_gene_cell, gene_symbol)
                    and not (gene_tokens & _target_gene_tokens(gene_symbol))
                ):
                    continue

            elif subtype := _genes_labelled_by(get_col("genotype"), gene_symbol):
                if subtype != {gene_symbol.strip().upper()}:
                    continue
            if not table_label_matches_target(active_table_label):
                continue
            # A modifier or variant classification can be a polymorphism in an
            # affected patient. Only the study's control-status field can label
            # a numbered observation as control.
            row_status = (
                get_col("status") if len(cells) == len(active_headers) else None
            )
            control_label = (row_status or "").strip().casefold()
            row_control_like = control_label in {"rare control", "control variant"} or (
                control_label in {"polymorphism", "common polymorphism"}
                and control_table
            )

            # Validate actual cell values. Header cues alone are not enough:
            # GWAS tables use AA=alternate allele and n=participants, which
            # previously produced fake variants like A/G/T/C with huge counts.
            cdna, legacy, source_notation = self._valid_table_cdna_identity(
                cdna, gene_symbol
            )
            protein = self._valid_table_protein(protein)

            if not cdna and not legacy and not protein:
                continue

            def parse_count(value: Optional[str]) -> Optional[int]:
                if not value:
                    return None
                cleaned = value.strip().replace(",", "")
                suffix = (
                    r"(?:\s*[a-z]|\s*[*⁎†‡§¶])?"
                    if active_grouped_count_subheaders
                    else ""
                )
                match = re.fullmatch(rf"(?P<count>\d+){suffix}", cleaned, re.IGNORECASE)
                if match:
                    return int(match.group("count"))
                return None

            def parse_count_sum(values: List[str]) -> Optional[int]:
                parsed = [parse_count(value) for value in values]
                parsed = [value for value in parsed if value is not None]
                if not parsed:
                    return None
                return sum(parsed)

            def parsed_count_columns(
                key: str, fallback: Optional[str]
            ) -> Optional[int]:
                """Prefer all mapped cells without treating an asserted zero as absent."""
                summed = parse_count_sum(get_cols(key))
                return summed if summed is not None else parse_count(fallback)

            patient_count = parsed_count_columns("count", patient_count_raw)
            affected_count = parsed_count_columns("affected", affected_raw)
            unaffected_count = parsed_count_columns("unaffected", unaffected_raw)
            inferred_one_carrier = False

            # A count cell printing several numbers ("1/2/12": found in cases,
            # found in all, tested) is a count this parser does not read; its
            # row is not one carrier.
            prints_unread_counts = any(
                re.search(r"\d\s*/\s*\d", value)
                for key in ("count", "affected", "unaffected")
                for value in get_cols(key)
            )
            if (
                patient_count is None
                and affected_count is None
                and unaffected_count is None
                and row_level_clinical_table
                and not prints_unread_counts
            ):
                patient_count = 1
                inferred_one_carrier = True
                # Every column describing this carrier's own phenotype, chosen by
                # the rule the routed-table parser uses: never a variant
                # classification, a genetic test, the family, a course or
                # outcome, or a bare age; an age column dating the diagnosis of
                # a named condition is read as that diagnosis. A column mapped
                # to the variant, the gene or a count is read as that.
                phenotype_cells = [
                    (active_headers[idx], cells[idx])
                    for idx in row_phenotype_columns(
                        active_headers,
                        taken=[
                            idx
                            for field, idx in header_mapping.items()
                            if field != "row_subject"
                        ],
                    )
                    if idx < len(cells)
                ]
                phenotype_status = row_phenotype_status(phenotype_cells)
                if phenotype_status == "unaffected":
                    affected_count = 0
                    unaffected_count = 1
                elif phenotype_status == "affected":
                    affected_count = 1

            if (
                patient_count is None
                and affected_count is not None
                and unaffected_count is not None
            ):
                patient_count = affected_count + unaffected_count

            if (
                row_control_like
                and patient_count is not None
                and affected_count in (None, 0)
                and unaffected_count in (None, patient_count)
            ):
                affected_count = 0
                unaffected_count = patient_count

            source_ref = active_table_label or "Markdown table"
            carrier_label = header_label("count")
            if inferred_one_carrier:
                carrier_label = "implicit one carrier per clinical row"
            affected_label = header_label("affected")
            unaffected_label = header_label("unaffected")

            next_table_data_line = ""
            if line_number < len(lines):
                following = lines[line_number].strip()
                if following.startswith("|") and not set(following) <= {
                    "|",
                    "-",
                    " ",
                    ":",
                }:
                    next_table_data_line = following
            evidence_parts = [f"Header: {active_header_line or 'unknown'}"]
            if prior_table_data_line:
                evidence_parts.append(f"Previous row: {prior_table_data_line}")
            evidence_parts.append(f"Target row: {line.strip()}")
            if next_table_data_line:
                evidence_parts.append(f"Next row: {next_table_data_line}")
            table_evidence = "\n".join(evidence_parts)[:1600]

            observation_provenance = {
                "source_container": "supplement"
                if re.search(
                    r"\bsupp(?:lement(?:ary|al)?)?\b|etable|e-table",
                    source_ref,
                    re.IGNORECASE,
                )
                else "main",
                "source_kind": "table",
                "source_ref": source_ref,
                "row_ordinal": table_row_ordinal,
                "column_ref": carrier_label,
                "locator_extra": {
                    "parser": "markdown_table",
                    "line_number": line_number,
                    "grouped_count_subheaders": active_grouped_count_subheaders,
                },
            }
            # Keep the actual classification cell intact: "conflicting
            # classifications of pathogenicity" is not a pathogenic call.
            # Misaligned or missing cells cannot justify a default P label.
            classification = (
                get_col("clinical_significance")
                if len(cells) == len(active_headers)
                else None
            )
            if classification and classification.strip().casefold() not in {
                "nan",
                "null",
                "none",
                "n/a",
                "na",
                "-",
                ".",
            }:
                clinical_significance = classification.strip().lower()
            elif annotation_only_table or "clinical_significance" in header_mapping:
                clinical_significance = "uncertain"
            else:
                clinical_significance = "benign" if row_control_like else "pathogenic"
            variant = {
                "gene_symbol": gene_symbol,
                "cdna_notation": cdna,
                "legacy_notation": legacy,
                "source_notation": source_notation,
                "protein_notation": protein,
                "clinical_significance": clinical_significance,
                "patients": {
                    "count": patient_count,
                    "phenotype": "unaffected control"
                    if row_control_like
                    else f"{gene_symbol}-associated disease",
                    **observation_provenance,
                },
                "penetrance_data": {
                    "total_carriers_observed": patient_count,
                    "affected_count": affected_count,
                    "unaffected_count": unaffected_count,
                },
                "individual_records": [],
                "functional_data": {"summary": "", "assays": []},
                "segregation_data": None,
                "population_frequency": None,
                "evidence_level": "medium",
                "source_location": active_table_label or "Markdown table",
                **observation_provenance,
                "source_table": source_ref,
                "source_table_caption": active_table_label,
                "source_table_headers": list(active_headers),
                "source_row": str(table_row_ordinal),
                "source_column": carrier_label,
                "evidence_quote": table_evidence,
                "additional_notes": "Parsed via deterministic table parser",
                "key_quotes": [table_evidence],
                "count_provenance": {
                    "carriers_column_label": carrier_label,
                    "carriers_count_type": count_type_for_header(carrier_label),
                    "affected_column_label": affected_label,
                    "affected_count_type": count_type_for_header(affected_label),
                    "unaffected_column_label": unaffected_label,
                    "unaffected_count_type": count_type_for_header(unaffected_label),
                },
            }
            variants.append(variant)

        if variants:
            logger.info(
                f"Parsed {len(variants)} variants via deterministic markdown table parser"
            )
        return variants

    def _parse_vertical_gene_table_variants(
        self, full_text: str, gene_symbol: Optional[str]
    ) -> List[dict]:
        """
        Parse stacked PDF/HTML supplement tables where each cell is on its own line.

        Example shape after text extraction:

            Gene
            Nucleotide
            Amino acids
            ...
            RYR2
            1258c>t
            R420W
            NT

        This is common in publisher/PDF supplements that are not valid markdown
        tables or fixed-width rows. We only emit rows where the target gene is an
        isolated cell and a valid cDNA or protein token appears immediately after.
        """
        if not gene_symbol:
            return []

        from pipeline.table_router import (
            _WRITTEN_CDNA_PREFIX_RE,
            _implausible_cdna_reason,
            _pair_row_alleles,
        )
        from utils.gene_metadata import max_cdna_position

        # A part of a multi-allele cell that stands for "no change given".
        allele_placeholder = re.compile(
            r"^(?:[^A-Za-z0-9]+|n/?a|n\.?d\.?|none)$", re.IGNORECASE
        )

        variants: List[dict] = []
        by_key: dict[tuple[str, str, str], dict] = {}
        current_table_label = ""
        current_table_context: list[str] = []
        current_table_has_patient_rows: Optional[bool] = None
        target_gene = gene_symbol.strip().upper()
        max_coding_position = max_cdna_position(gene_symbol)
        lines = full_text.splitlines()

        def table_has_patient_rows() -> bool:
            """Whether this table proves one carrier-bearing person per row.

            A vertical layout preserves cell order but not column boundaries.
            Merely seeing ``GENE`` followed by a variant proves identity, not a
            carrier.  Require explicit subject-row semantics and reject common
            variant-catalogue/classification contexts before inferring one.
            """
            if not current_table_label:
                return False
            context = " ".join(current_table_context).lower()
            has_person_axis = bool(
                re.search(
                    r"\b(?:patient|subject|proband|individual|participant|"
                    r"family|kindred)s?\b",
                    context,
                )
            )
            catalogue_axis = bool(
                re.search(
                    r"\b(?:variant(?:s)?\s+identified|classification|designation|"
                    r"pathogenicity|functional|laborator(?:y|ies)|allele\s+"
                    r"frequency|population)\b",
                    context,
                )
            )
            return has_person_axis and not catalogue_axis

        def add_variant(
            cdna: Optional[str],
            legacy: Optional[str],
            source_notation: Optional[str],
            protein: Optional[str],
            *,
            one_carrier_per_row: bool,
        ) -> None:
            key = (
                (cdna or "").lower(),
                (legacy or "").lower(),
                (protein or "").lower(),
            )
            if not any(key):
                return
            if key in by_key:
                if not one_carrier_per_row:
                    return
                existing = by_key[key]
                patients = existing.setdefault("patients", {})
                pdata = existing.setdefault("penetrance_data", {})
                for obj, field in (
                    (patients, "count"),
                    (pdata, "total_carriers_observed"),
                ):
                    value = obj.get(field)
                    obj[field] = 1 if value is None else value + 1
                return

            variant = {
                "gene_symbol": gene_symbol,
                "cdna_notation": cdna,
                "legacy_notation": legacy,
                "source_notation": source_notation,
                "protein_notation": protein,
                # A bare supplement variant catalogue carries no pathogenicity
                # evidence per row; do not assert "pathogenic" for every listed
                # variant (over-attribution). Scoring ignores this field.
                "clinical_significance": "uncertain",
                "patients": {
                    "count": 1 if one_carrier_per_row else None,
                    "phenotype": (
                        f"{gene_symbol}-associated disease"
                        if one_carrier_per_row
                        else ""
                    ),
                },
                "penetrance_data": {
                    "total_carriers_observed": 1 if one_carrier_per_row else None,
                },
                "individual_records": [],
                "functional_data": {"summary": "", "assays": []},
                "segregation_data": None,
                "population_frequency": None,
                "evidence_level": "medium",
                "source_location": current_table_label or "Vertical gene table",
                "additional_notes": (
                    "Parsed via deterministic vertical gene-table parser"
                    if one_carrier_per_row
                    else "Parsed variant identity only via deterministic vertical "
                    "gene-table parser; no patient-row semantics proven"
                ),
                "key_quotes": [],
            }
            if one_carrier_per_row:
                source_ref = current_table_label or "Vertical gene table"
                variant = self._attach_table_count_provenance(
                    variant,
                    source_ref=source_ref,
                    parser="vertical_gene_table",
                    carriers_label="implicit one carrier per clinical row",
                    affected_label="implicit one affected carrier per clinical row",
                    unaffected_label=None,
                    carriers_count_type="per_variant_carrier",
                    affected_count_type="per_variant_carrier",
                    row_label=(
                        f"{target_gene} {cdna or legacy or ''} {protein or ''}".strip()
                    ),
                )
            by_key[key] = variant
            variants.append(variant)

        for idx, line in enumerate(lines):
            stripped = line.strip()
            if re.match(
                r"^(?:eTable|(?:Supplementary|Supplemental)?\s*Table)\s+\w+",
                stripped,
                re.IGNORECASE,
            ):
                current_table_label = stripped[:240]
                current_table_context = [current_table_label]
                current_table_has_patient_rows = None

            if stripped.upper() != target_gene:
                if current_table_label and current_table_has_patient_rows is None:
                    current_table_context.append(stripped[:240])
                continue

            if current_table_has_patient_rows is None:
                current_table_has_patient_rows = table_has_patient_rows()

            # Stop the lookahead at the next record's gene marker. Without a
            # terminator the 8-line window ran past the end of this record and
            # paired this gene's cDNA with the NEXT gene's protein change —
            # `KCNQ1 / c.1032G>A / - / KCNH2 / c.1841C>T / A614V` yielded the
            # chimera `KCNQ1 c.1032G>A A614V`, a variant that does not exist.
            from pipeline.table_router import _gene_section_divider

            window: list[str] = []
            for raw in lines[idx + 1 : idx + 9]:
                cell = raw.strip()
                if not cell:
                    continue
                if _gene_section_divider([cell]) is not None:
                    break
                window.append(cell)
                if len(window) >= 6:
                    break

            # The record's coding-DNA changes come from the first cell that
            # lists one, its protein changes from the first cell that lists
            # one (often the same cell), each cell read part by part between
            # commas and semicolons. `_pair_row_alleles` pairs them as the
            # routed-table parser does, so "300T>G, Cys61Gly" is one allele and
            # a lone coding-DNA change joins only the protein at its codon.
            # A cell lists alleles when every part is a change or a
            # placeholder; from a cell with other words in it (a sentence, an
            # annotated change) only the first change of each notation is read.
            cdna_cell = protein_cell = None
            for value in window:
                parts = []
                lists_alleles = True
                for part in re.split(r"\s*[,;]\s*", value):
                    if not part:
                        continue
                    cdna, legacy, source_notation = self._valid_table_cdna_identity(
                        part, gene_symbol
                    )
                    identity = (
                        {
                            "cdna": cdna,
                            "legacy": legacy,
                            "source_notation": source_notation,
                            "coding_prefix_assumed": not _WRITTEN_CDNA_PREFIX_RE.search(
                                part
                            ),
                        }
                        if cdna or legacy
                        else None
                    )
                    protein = self._valid_table_protein(part)
                    if identity and protein:
                        # A label that reads both ways ("4158delA", "C328del")
                        # is the record's nucleotide change until an earlier
                        # cell has given one, and its protein change after.
                        if cdna_cell is None:
                            protein = None
                        else:
                            identity = None
                    if identity or protein or allele_placeholder.match(part):
                        parts.append((identity, protein))
                    else:
                        lists_alleles = False
                if not lists_alleles:
                    first_cdna = next((part for part in parts if part[0]), None)
                    first_protein = next((part for part in parts if part[1]), None)
                    parts = [part for part in (first_cdna, first_protein) if part]
                    if first_cdna is first_protein:
                        parts = parts[:1]
                if cdna_cell is None and any(identity for identity, _ in parts):
                    cdna_cell = parts
                if protein_cell is None and any(protein for _, protein in parts):
                    protein_cell = parts
                if cdna_cell is not None and protein_cell is not None:
                    break

            for identity, protein, codon_protein in _pair_row_alleles(
                cdna_cell or [], protein_cell or []
            ):
                cdna = identity.get("cdna") if identity else None
                legacy = identity.get("legacy") if identity else None
                source_notation = identity.get("source_notation") if identity else None
                # A coding-DNA label the row cannot support is dropped, as the
                # routed-table parser drops it: an exon number fused onto the
                # position ("1 153 C>G" read as c.1153C>G beside Y51X), a
                # position past the coding sequence, or a codon the allele's
                # own protein change contradicts. The allele keeps its protein.
                if cdna and _implausible_cdna_reason(
                    cdna,
                    codon_protein,
                    coding_prefix_assumed=identity["coding_prefix_assumed"],
                    max_position=max_coding_position,
                ):
                    cdna = None
                    source_notation = None
                if cdna or legacy or protein:
                    add_variant(
                        cdna,
                        legacy,
                        source_notation,
                        protein,
                        one_carrier_per_row=bool(current_table_has_patient_rows),
                    )

        if variants:
            logger.info(
                f"Parsed {len(variants)} variants via deterministic vertical gene-table parser"
            )
        return variants

    def _parse_fixed_width_table_variants(
        self, full_text: str, gene_symbol: Optional[str]
    ) -> List[dict]:
        """
        Parse pdftotext -layout style variant tables.

        Some recovered publisher/manuscript PDFs preserve tables as fixed-width
        rows rather than markdown pipes, e.g.:

            c5350G>A  28  pGlu1784Lys  Gain of function  69

        This keeps large supplement tables on the deterministic path instead of
        asking the LLM to reconstruct hundreds of row-aligned variants.
        """
        if not gene_symbol:
            return []

        from utils.gene_metadata import gene_alias_regex, known_gene_aliases

        variants: List[dict] = []
        seen = set()
        current_table_label = ""
        protein_count_table = False
        nssnv_case_control_table = False
        functional_status_table = False
        clinical_mutation_table = False
        target_gene_lower = gene_symbol.lower()
        target_gene_upper = gene_symbol.upper()
        current_table_gene_scope: set[str] = set()
        effect_phrases = [
            ("Gain", "and", "loss"),
            ("Loss", "of", "function"),
            ("Gain", "of", "function"),
        ]

        for line in full_text.splitlines():
            stripped = line.strip()
            labelled = re.match(
                r"^(?:eTable|(?:Supplementary|Supplemental)?\s*Table)\s+\w+",
                stripped,
                re.IGNORECASE,
            )
            unlabelled_caption = False
            if not labelled and 0 < len(stripped) <= 160:
                low = stripped.lower()
                if (
                    any(n in low for n in _FIXED_WIDTH_CAPTION_NOUNS)
                    and not any(r in low for r in _FIXED_WIDTH_CAPTION_REFUSALS)
                    # A data row is not a caption. Header and body rows carry
                    # variant notation and count columns; a caption does not.
                    and not re.search(r"\d+\s*[ACGT]\s*>\s*[ACGT]", stripped)
                    and not re.search(r"\bc\.?\s*\d", stripped, re.IGNORECASE)
                    # A caption is prose; a header row is columns. Fixed-width
                    # headers keep their column gaps ("# Patient   RyR2
                    # Mutation   Blood glucose"), and such a row names the gene
                    # and says "Mutation" while being nothing like a caption.
                    and len(re.findall(r"\s{2,}", stripped)) <= 1
                    and not stripped.lstrip().startswith("#")
                ):
                    # Rostered genes ONLY. `_fixed_width_gene_scope_from_table_label`
                    # accepts any gene-shaped token, so the header row
                    # "Status  e Change  Variant  Region" resolved "Change" to a
                    # gene and rescoped the table to nothing real — the same
                    # open-vocabulary trap an earlier iteration already hit with
                    # `_GENE_SYMBOL_IGNORE`.
                    named = {
                        gene
                        for gene in known_gene_aliases(include_query_aliases=False)
                        if gene_alias_regex(gene, include_query_aliases=False).search(
                            stripped
                        )
                    }
                    if gene_symbol:
                        target = gene_symbol.strip().upper()
                        if re.search(
                            rf"(?<![A-Za-z0-9]){re.escape(target)}(?![A-Za-z0-9])",
                            stripped,
                            re.IGNORECASE,
                        ):
                            named.add(target)
                    unlabelled_caption = len(named) == 1
            if labelled or unlabelled_caption:
                current_table_label = stripped
                label_lower = current_table_label.lower()
                if "continued" not in label_lower:
                    current_table_gene_scope = (
                        self._fixed_width_gene_scope_from_table_label(
                            current_table_label
                        )
                    )
                    protein_count_table = (
                        "list of mutations by coding effect" in label_lower
                        and "frequency" in label_lower
                    )
                    label_mentions_target = (
                        target_gene_lower in label_lower
                        or target_gene_upper in current_table_gene_scope
                    )
                    nssnv_case_control_table = (
                        label_mentions_target
                        and "nssnv" in label_lower
                        and ("properties" in label_lower or "variant" in label_lower)
                    )
                    functional_status_table = (
                        label_mentions_target
                        and "functionally characterized" in label_lower
                    )
                    clinical_mutation_table = (
                        label_mentions_target
                        and "mutation" in label_lower
                        and "variant" in label_lower
                    )

            lower = stripped.lower()
            table_has_off_target_gene_scope = (
                bool(current_table_gene_scope)
                and target_gene_upper not in current_table_gene_scope
            )
            if protein_count_table and lower.startswith("total"):
                protein_count_table = False
                continue
            if (
                current_table_label
                and "list of mutations by coding effect" in current_table_label.lower()
                and "coding effect" in lower
                and "count" in lower
            ):
                protein_count_table = True
                continue
            if "nucleotide" in lower and "coding effect" in lower:
                clinical_mutation_table = True
                continue
            if (
                "status" in lower
                and "variant" in lower
                and "control" in lower
                and ("case" in lower or "brs" in lower or "lqt" in lower)
            ):
                nssnv_case_control_table = True
                continue
            if table_has_off_target_gene_scope:
                continue

            tokens = line.strip().split()
            lqt_mutation_table = (
                target_gene_upper in current_table_gene_scope
                and "mutations or rare variants" in current_table_label.lower()
            )
            if lqt_mutation_table:
                if stripped.startswith("|"):
                    continue
                variant = self._parse_lqt_fixed_width_variant_row(
                    stripped,
                    gene_symbol,
                    current_table_label,
                )
                if variant:
                    key = (
                        variant.get("cdna_notation") or "",
                        variant.get("protein_notation") or "",
                    )
                    if key in seen:
                        continue
                    seen.add(key)
                    variants.append(variant)
                    continue

            lqts_compendium_table = (
                "compendium summary of all mutations" in current_table_label.lower()
            )
            if lqts_compendium_table:
                variant = self._parse_lqts_compendium_variant_row(
                    stripped,
                    gene_symbol,
                    current_table_label,
                )
                if variant:
                    key = (
                        variant.get("cdna_notation") or "",
                        variant.get("protein_notation") or "",
                    )
                    if key in seen:
                        continue
                    seen.add(key)
                    variants.append(variant)
                    continue

            if protein_count_table and len(tokens) >= 3 and tokens[-1].isdigit():
                protein = self._valid_table_protein(tokens[0])
                if not protein:
                    continue
                count = int(tokens[-1])
                key = ("", protein)
                if key in seen:
                    continue
                seen.add(key)
                variants.append(
                    self._attach_table_count_provenance(
                        {
                            "gene_symbol": gene_symbol,
                            "cdna_notation": None,
                            "protein_notation": protein,
                            "clinical_significance": "pathogenic",
                            "patients": {
                                "count": count,
                                "phenotype": f"{gene_symbol}-associated disease",
                            },
                            "penetrance_data": {
                                "total_carriers_observed": count,
                            },
                            "individual_records": [],
                            "functional_data": {"summary": "", "assays": []},
                            "segregation_data": None,
                            "population_frequency": None,
                            "evidence_level": "medium",
                            "source_location": current_table_label
                            or "Supplemental coding-effect count table",
                            "additional_notes": "Parsed via deterministic fixed-width coding-effect count table parser",
                            "key_quotes": [],
                        },
                        source_ref=current_table_label
                        or "Supplemental coding-effect count table",
                        parser="fixed_width_coding_effect_count",
                        carriers_label="COUNT",
                        affected_label=None,
                        unaffected_label=None,
                        carriers_count_type="per_variant_carrier",
                        affected_count_type=None,
                        row_label=stripped,
                    )
                )
                continue

            if clinical_mutation_table:
                match = re.match(
                    r"^(?P<cdna>(?:\d+(?:_\d+)?\s*(?:[ACGT]>[ACGT]|del[ACGT]+|dup[ACGT]+|ins[ACGT]+)|IVS\d+[+-]\d+\s*(?:[ACGT]>[ACGT]|del[ACGT]+)))"
                    r"\s+(?P<protein>\S+)?"
                    r"(?:\s+\((?P<count>\d+)\))?\b",
                    stripped,
                    re.IGNORECASE,
                )
                if match:
                    cdna_raw = re.sub(r"\s+", "", match.group("cdna"))
                    protein_raw = match.group("protein")
                    count_match = None
                    if protein_raw:
                        count_match = re.match(
                            r"\s+\((\d+)\)", stripped[match.end("protein") :]
                        )
                    count = int(
                        count_match.group(1)
                        if count_match
                        else match.group("count") or "1"
                    )
                    legacy = None
                    source_notation = None
                    if cdna_raw.upper().startswith("IVS"):
                        cdna = cdna_raw
                    else:
                        cdna, legacy, source_notation = self._valid_table_cdna_identity(
                            cdna_raw, gene_symbol
                        )
                    protein = self._valid_table_protein(protein_raw)
                    if not cdna and not legacy and not protein:
                        continue
                    key = (
                        cdna or (f"LEGACY:{legacy}" if legacy else ""),
                        protein or "",
                    )
                    if key in seen:
                        continue
                    seen.add(key)
                    variants.append(
                        self._attach_table_count_provenance(
                            {
                                "gene_symbol": gene_symbol,
                                "cdna_notation": cdna,
                                "legacy_notation": legacy,
                                "source_notation": source_notation,
                                "protein_notation": protein,
                                "clinical_significance": "pathogenic",
                                "patients": {
                                    "count": count,
                                    "phenotype": f"{gene_symbol}-associated disease",
                                },
                                "penetrance_data": {
                                    "total_carriers_observed": count,
                                },
                                "individual_records": [],
                                "functional_data": {"summary": "", "assays": []},
                                "segregation_data": None,
                                "population_frequency": None,
                                "evidence_level": "medium",
                                "source_location": current_table_label
                                or "Fixed-width clinical mutation table",
                                "additional_notes": "Parsed via deterministic fixed-width clinical mutation table parser",
                                "key_quotes": [],
                            },
                            source_ref=current_table_label
                            or "Fixed-width clinical mutation table",
                            parser="fixed_width_clinical_mutation",
                            # No printed count: the parser asserts one proband
                            # per row. Say so, instead of naming a text column
                            # as if it were a people-count header.
                            carriers_label="implicit one carrier per clinical row"
                            if count_match is None and match.group("count") is None
                            else "Coding Effect count",
                            affected_label=None,
                            unaffected_label=None,
                            carriers_count_type="per_variant_carrier",
                            affected_count_type=None,
                            row_label=stripped,
                        )
                    )
                    continue

            if nssnv_case_control_table:
                match = re.match(
                    r"^(case\s+nsSNV|control\s+nsSNV|Polymorphism)\s+"
                    r"(\d+)\s+([ACGT]>[ACGT])\s+(\S+)\s+\S+\s+"
                    r"(\d+)\s+(\d+)\s+(\d+)\b",
                    stripped,
                    re.IGNORECASE,
                )
                if match:
                    status, pos, change, protein_raw, brs, lqt, control = match.groups()
                    protein = self._valid_table_protein(protein_raw)
                    if not protein:
                        continue
                    cdna = self._valid_table_cdna(f"{pos}{change}", gene_symbol)
                    affected_count = int(brs) + int(lqt)
                    unaffected_count = int(control)
                    patient_count = affected_count + unaffected_count
                    key = (cdna or "", protein)
                    if key in seen:
                        continue
                    seen.add(key)
                    variants.append(
                        self._attach_table_count_provenance(
                            {
                                "gene_symbol": gene_symbol,
                                "cdna_notation": cdna,
                                "protein_notation": protein,
                                "clinical_significance": "pathogenic"
                                if affected_count
                                else "benign",
                                "patients": {
                                    "count": patient_count,
                                    "phenotype": f"{gene_symbol} nsSNV carrier",
                                },
                                "penetrance_data": {
                                    "total_carriers_observed": patient_count,
                                    "affected_count": affected_count,
                                    "unaffected_count": unaffected_count,
                                },
                                "individual_records": [],
                                "functional_data": {"summary": "", "assays": []},
                                "segregation_data": None,
                                "population_frequency": None,
                                "evidence_level": "medium",
                                "source_location": current_table_label
                                or f"Supplemental {gene_symbol} nsSNV table",
                                "additional_notes": f"Parsed via deterministic fixed-width nsSNV table parser; status={status}",
                                "key_quotes": [],
                            },
                            source_ref=current_table_label
                            or f"Supplemental {gene_symbol} nsSNV table",
                            parser="fixed_width_nssnv",
                            carriers_label="BrS + LQT + Control",
                            affected_label="BrS; LQT",
                            unaffected_label="Control",
                            carriers_count_type="per_variant_carrier",
                            affected_count_type="case",
                            unaffected_count_type="unaffected_control",
                            row_label=stripped,
                        )
                    )
                    continue

            if functional_status_table:
                match = re.match(
                    r"^((?:p\.)?[A-Z][a-z]{0,2}\d+[A-Z][a-z]{0,2})\s+"
                    r"\d+(?:\.\d+)?%\s+"
                    r"(Wildtype|Abnormal|Conflicting(?:\s+Data)?)\b",
                    stripped,
                    re.IGNORECASE,
                )
                if match:
                    protein_raw, ep_status = match.groups()
                    protein = self._valid_table_protein(protein_raw)
                    if not protein:
                        continue
                    if any(existing_protein == protein for _, existing_protein in seen):
                        continue
                    key = ("", protein)
                    seen.add(key)
                    ep_status_clean = re.sub(r"\s+", " ", ep_status).lower()
                    significance = {
                        "abnormal": "pathogenic",
                        "wildtype": "benign",
                    }.get(ep_status_clean, "unknown")
                    variants.append(
                        {
                            "gene_symbol": gene_symbol,
                            "cdna_notation": None,
                            "protein_notation": protein,
                            "clinical_significance": significance,
                            "patients": {
                                "count": None,
                                "phenotype": f"{gene_symbol} functionally characterized nsSNV",
                            },
                            "penetrance_data": {
                                "total_carriers_observed": None,
                                "affected_count": None,
                                "unaffected_count": None,
                            },
                            "individual_records": [],
                            "functional_data": {
                                "summary": ep_status_clean,
                                "assays": [],
                            },
                            "segregation_data": None,
                            "population_frequency": None,
                            "evidence_level": "low",
                            "source_location": current_table_label
                            or f"Supplemental {gene_symbol} functional variant table",
                            "additional_notes": "Parsed via deterministic fixed-width functional-status table parser",
                            "key_quotes": [],
                        }
                    )
                    continue

            if (
                current_table_label
                and gene_symbol.upper() in current_table_label.upper()
                and len(tokens) >= 3
                and tokens[0].startswith("#")
            ):
                protein = self._valid_table_protein(tokens[1])
                if not protein:
                    continue
                key = ("", protein)
                if key in seen:
                    continue
                seen.add(key)
                variants.append(
                    self._attach_table_count_provenance(
                        {
                            "gene_symbol": gene_symbol,
                            "cdna_notation": None,
                            "protein_notation": protein,
                            "clinical_significance": "pathogenic",
                            "patients": {
                                "count": 1,
                                "phenotype": f"{gene_symbol}-associated disease",
                            },
                            "penetrance_data": {
                                "total_carriers_observed": 1,
                            },
                            "individual_records": [],
                            "functional_data": {"summary": "", "assays": []},
                            "segregation_data": None,
                            "population_frequency": None,
                            "evidence_level": "medium",
                            "source_location": current_table_label,
                            "additional_notes": "Parsed via deterministic fixed-width patient table parser",
                            "key_quotes": [],
                        },
                        source_ref=current_table_label,
                        parser="fixed_width_patient_table",
                        carriers_label="implicit one carrier per clinical row",
                        affected_label=None,
                        unaffected_label=None,
                        carriers_count_type="per_variant_carrier",
                        affected_count_type=None,
                        row_label=stripped,
                    )
                )
                continue

            if len(tokens) >= 8 and tokens[0].startswith("Chr") and ":" in tokens[0]:
                if tokens[3].upper() != gene_symbol.upper():
                    continue
                location = tokens[4]
                cdna_idx = 6 if location.lower() == "exon" else 5
                if cdna_idx >= len(tokens):
                    continue
                cdna_raw = tokens[cdna_idx]
                protein_raw = (
                    tokens[cdna_idx + 1] if cdna_idx + 1 < len(tokens) else None
                )
                cdna, legacy, source_notation = self._valid_table_cdna_identity(
                    cdna_raw, gene_symbol
                )
                protein = self._valid_table_protein(protein_raw)
                if not cdna and not legacy and not protein:
                    continue

                key = (
                    cdna or (f"LEGACY:{legacy}" if legacy else ""),
                    protein or "",
                )
                if key in seen:
                    continue
                seen.add(key)
                variants.append(
                    self._attach_table_count_provenance(
                        {
                            "gene_symbol": gene_symbol,
                            "cdna_notation": cdna,
                            "legacy_notation": legacy,
                            "source_notation": source_notation,
                            "protein_notation": protein,
                            "clinical_significance": "unknown",
                            "patients": {
                                "count": 1,
                                "phenotype": f"{gene_symbol} variant carrier",
                            },
                            "penetrance_data": {
                                "total_carriers_observed": 1,
                            },
                            "individual_records": [],
                            "functional_data": {"summary": "", "assays": []},
                            "segregation_data": None,
                            "population_frequency": None,
                            "evidence_level": "medium",
                            "source_location": "Supplemental Table 1",
                            "additional_notes": "Parsed via deterministic fixed-width WES table parser",
                            "key_quotes": [],
                        },
                        source_ref=current_table_label or "Supplemental Table 1",
                        parser="fixed_width_wes",
                        carriers_label="implicit one carrier per clinical row",
                        affected_label=None,
                        unaffected_label=None,
                        carriers_count_type="per_variant_carrier",
                        affected_count_type=None,
                        row_label=stripped,
                    )
                )
                continue

            if len(tokens) < 4 or not tokens[0].lower().startswith("c"):
                continue
            if not tokens[-1].isdigit():
                continue

            exon_idx = None
            for idx in range(1, min(len(tokens), 5)):
                if tokens[idx].isdigit():
                    exon_idx = idx
                    break
            if exon_idx is None:
                continue

            cdna_raw = " ".join(tokens[:exon_idx])
            count = int(tokens[-1])
            middle = tokens[exon_idx + 1 : -1]

            for phrase in effect_phrases:
                if (
                    len(middle) >= len(phrase)
                    and tuple(middle[-len(phrase) :]) == phrase
                ):
                    middle = middle[: -len(phrase)]
                    break

            protein_raw = middle[0] if middle else None
            cdna = self._valid_table_cdna(
                cdna_raw, gene_symbol
            ) or self._valid_table_cdna(tokens[0], gene_symbol)
            protein = self._valid_table_protein(protein_raw)
            if not cdna and not protein:
                continue

            key = (cdna or "", protein or "")
            if key in seen:
                continue
            seen.add(key)

            variants.append(
                self._attach_table_count_provenance(
                    {
                        "gene_symbol": gene_symbol,
                        "cdna_notation": cdna,
                        "protein_notation": protein,
                        "clinical_significance": "pathogenic",
                        "patients": {
                            "count": count,
                            "phenotype": f"{gene_symbol}-associated disease",
                        },
                        "penetrance_data": {
                            "total_carriers_observed": count,
                        },
                        "individual_records": [],
                        "functional_data": {"summary": "", "assays": []},
                        "segregation_data": None,
                        "population_frequency": None,
                        "evidence_level": "medium",
                        "source_location": "Fixed-width table",
                        "additional_notes": "Parsed via deterministic fixed-width table parser",
                        "key_quotes": [],
                    },
                    source_ref=current_table_label or "Fixed-width table",
                    parser="fixed_width_table",
                    carriers_label="n",
                    affected_label=None,
                    unaffected_label=None,
                    carriers_count_type="per_variant_carrier",
                    affected_count_type=None,
                    row_label=stripped,
                )
            )

        for variant in self._parse_lqts_compendium_vertical_variants(
            full_text, gene_symbol
        ):
            key = (
                variant.get("cdna_notation") or "",
                variant.get("protein_notation") or "",
            )
            if key in seen:
                continue
            seen.add(key)
            variants.append(variant)

        if variants:
            logger.info(
                f"Parsed {len(variants)} variants via deterministic fixed-width table parser"
            )
        return variants

    def _get_extracted_variants_summary(self, variants: list) -> str:
        """Create a compact summary of extracted variants for continuation prompts."""
        summaries = []
        for v in variants:
            cdna = v.get("cdna_notation", "") or ""
            protein = v.get("protein_notation", "") or ""
            legacy = v.get("legacy_notation", "") or ""
            structural = v.get("structural_description", "") or ""
            summaries.append(f"- {cdna} / {protein} / {legacy} / {structural}")
        return "\n".join(summaries)

    def _merge_continuation_results(
        self, base_data: dict, continuation_data: dict
    ) -> dict:
        """Merge continuation extraction results into base results."""
        # Add continuation variants
        base_variants = base_data.get("variants", [])
        continuation_variants = continuation_data.get("variants", [])

        # Structural-only events have no cDNA/protein notation, so their
        # description must participate in continuation deduplication.
        from utils.variant_normalizer import structural_variant_identity

        # ``or ""`` on every component: producers may materialize an explicit
        # ``None`` (e.g. ``legacy_notation`` set by
        # preserve_source_only_legacy_identity) while other rows lack the key
        # entirely, and a None/"" mismatch would defeat tuple equality.
        def _continuation_key(v: dict) -> tuple:
            return (
                v.get("cdna_notation") or "",
                v.get("protein_notation") or "",
                v.get("legacy_notation") or "",
                structural_variant_identity(v.get("structural_description"))
                if not (
                    v.get("cdna_notation")
                    or v.get("protein_notation")
                    or v.get("legacy_notation")
                )
                else "",
            )

        existing_keys = set()
        for v in base_variants:
            existing_keys.add(_continuation_key(v))

        new_variants = []
        for v in continuation_variants:
            key = _continuation_key(v)
            if key not in existing_keys:
                new_variants.append(v)
                existing_keys.add(key)

        base_variants.extend(new_variants)
        base_data["variants"] = base_variants

        # Update metadata
        if "extraction_metadata" in base_data:
            base_data["extraction_metadata"]["total_variants_found"] = len(
                base_variants
            )
            continuation_count = continuation_data.get("extraction_metadata", {}).get(
                "continuation_variants_found", len(new_variants)
            )
            base_data["extraction_metadata"]["notes"] = (
                base_data["extraction_metadata"].get("notes", "")
                + f" [Continuation added {continuation_count} variants]"
            ).strip()

        return base_data

    def _attempt_continuation(
        self, paper: Paper, base_data: dict, full_text: str
    ) -> dict:
        """Attempt to extract remaining variants after truncation."""
        variants = base_data.get("variants", [])
        expected_count = base_data.get("extraction_metadata", {}).get(
            "total_variants_found", len(variants)
        )

        # Only continue if we're missing a significant number of variants
        if (
            len(variants) >= expected_count
            or expected_count - len(variants) < CONTINUATION_VARIANT_GAP
        ):
            return base_data

        logger.info(
            f"PMID {paper.pmid} - Truncation detected: extracted {len(variants)} of {expected_count} variants. "
            f"Attempting continuation extraction."
        )

        prompt = CONTINUATION_PROMPT.format(
            extracted_count=len(variants),
            expected_count=expected_count,
            extracted_variants_list=self._get_extracted_variants_summary(variants),
            gene_symbol=paper.gene_symbol or "UNKNOWN",
            title=paper.title or "Unknown Title",
            full_text=self._truncate_text_for_prompt(
                full_text, gene_symbol=paper.gene_symbol
            ),
        )

        try:
            # Its own stage: a continuation call asks a different question of the
            # same model, and inheriting "paper_variant_extraction" made it
            # indistinguishable from the primary call in the trace.
            with llm_trace_scope(
                stage="paper_extraction_continuation",
                component=f"{self.__class__.__name__}.continuation",
            ):
                continuation_data = self.call_llm_json(
                    prompt, system_message=CONTINUATION_SYSTEM_PROMPT
                )
            continuation_data = _normalize_llm_extraction_shape(continuation_data)
            merged = self._merge_continuation_results(base_data, continuation_data)
            logger.info(
                f"PMID {paper.pmid} - Continuation successful. Total variants now: {len(merged.get('variants', []))}"
            )
            return merged
        except Exception as e:
            logger.warning(f"PMID {paper.pmid} - Continuation extraction failed: {e}")
            return base_data

    def _normalize_stop_codon_notation(self, extracted_data: dict) -> dict:
        """
        Normalize stop codon notation in extracted variants.

        Converts various stop codon representations to the standard '*' notation:
        - 'X' -> '*' (e.g., p.Arg412X -> p.Arg412*)
        - 'Ter' -> '*' (e.g., p.Arg412Ter -> p.Arg412*)
        - 'Stop' -> '*'
        - Handles frameshift notation

        Also handles novel mutation markers (asterisk AFTER the mutation).
        """
        for variant in extracted_data.get("variants", []):
            protein = variant.get("protein_notation", "")
            if not protein:
                continue

            original = protein

            # Convert 'Ter' (termination) at the end of protein notation to '*'
            # e.g., p.Arg412Ter -> p.Arg412*, p.R412Ter -> p.R412*
            protein = re.sub(
                r"([A-Za-z]{1,3}\d+)Ter$", r"\1*", protein, flags=re.IGNORECASE
            )

            # Convert 'Stop' at the end to '*'
            protein = re.sub(
                r"([A-Za-z]{1,3}\d+)Stop$", r"\1*", protein, flags=re.IGNORECASE
            )

            # Convert X at the end of protein notation to '*' (stop codon)
            # e.g., p.Arg412X -> p.Arg412*, p.R412X -> p.R412*
            protein = re.sub(r"([A-Za-z]{1,3}\d+)X$", r"\1*", protein)

            # Pattern for frameshift with X or Ter: fs + digits + X/Ter
            # e.g., p.Gly24fs+34X -> p.Gly24fs*34, p.Gly24fsTer58 -> p.Gly24fs*58
            protein = re.sub(r"fs\+?(\d*)X$", r"fs*\1", protein)
            protein = re.sub(r"fs\+?(\d*)Ter$", r"fs*\1", protein, flags=re.IGNORECASE)
            protein = re.sub(r"fs/(\d+)X?$", r"fs*\1", protein, flags=re.IGNORECASE)
            protein = re.sub(r"(fs)\*(\d+)X$", r"\1*\2", protein)

            # Handle cases where frameshift shows as fs*NUMBER or fsX NUMBER
            # Normalize fs*58 format (already correct but might have extra chars)
            protein = re.sub(r"(fs)\s*\*\s*(\d+)", r"\1*\2", protein)

            # Handle truncating mutations that end with unusual patterns
            # Sometimes 'stop gained' is written as the amino acid that replaces (incorrectly)
            # This is harder to detect without context, but we can flag suspicious patterns

            # If notation changed, update it
            if protein != original:
                variant["protein_notation"] = protein
                notes = variant.get("additional_notes", "") or ""
                if notes:
                    notes += " "
                notes += f"[Stop codon notation normalized: {original} -> {protein}]"
                variant["additional_notes"] = notes

        return extracted_data

    def _populate_penetrance_from_patient_count(self, extracted_data: dict) -> dict:
        """
        Fill penetrance_data.total_carriers_observed from patients.count.

        Applies only when total_carriers_observed and affected_count are both
        missing and patients.count is a positive number. Only the carrier total
        is set: a disease-associated context does not establish that every
        reported patient was phenotyped, so affected and unaffected are left
        as they are. For a disease-associated variant the inference is recorded
        in additional_notes.
        """
        for variant in extracted_data.get("variants", []):
            patients = variant.get("patients", {})
            patient_count = patients.get("count") if patients else None

            # Skip if no patient count
            if patient_count is None or patient_count == 0:
                continue

            # Get or create penetrance_data
            pdata = variant.get("penetrance_data", {})
            if pdata is None:
                pdata = {}
                variant["penetrance_data"] = pdata

            # Only populate if fields are missing/null
            total_carriers = pdata.get("total_carriers_observed")
            affected_count = pdata.get("affected_count")

            if total_carriers is None and affected_count is None:
                # Determine if this is a pathogenic/disease-associated variant
                significance = (variant.get("clinical_significance") or "").lower()
                phenotype = (patients.get("phenotype") or "").lower()
                source_location = (variant.get("source_location") or "").lower()

                # Check if from a disease-associated context
                is_disease_associated = any(
                    [
                        "pathogenic" in significance,
                        "lqt" in phenotype,  # Long QT syndrome
                        "brugada" in phenotype,
                        "arrhythmia" in phenotype,
                        "syndrome" in phenotype,
                        "disease" in phenotype,
                        "affected" in phenotype,
                        "mutation" in source_location,
                        "lqt" in source_location,
                    ]
                )

                # Disease association does not establish that every reported
                # patient was phenotyped, nor that unmentioned carriers were
                # unaffected. Preserve the carrier total without manufacturing
                # either phenotype partition.
                if is_disease_associated:
                    pdata["total_carriers_observed"] = patient_count

                    # Add note about the mapping
                    notes = variant.get("additional_notes", "") or ""
                    if notes:
                        notes += " "
                    notes += (
                        "[Carrier total inferred from patient count; affected and "
                        f"unaffected remain unassessed: {patient_count}]"
                    )
                    variant["additional_notes"] = notes
                else:
                    # For uncertain significance, just set total carriers
                    pdata["total_carriers_observed"] = patient_count

        return extracted_data

    @staticmethod
    def _coerce_count(value) -> int | None:
        if value is None or value == "":
            return None
        if isinstance(value, bool):
            return None
        if isinstance(value, (int, float)):
            return int(value)
        match = re.search(r"\d+", str(value))
        return int(match.group()) if match else None

    @staticmethod
    def _count_source_is_deterministic(variant: dict) -> bool:
        text = " ".join(
            str(variant.get(key) or "")
            for key in ("additional_notes", "source_location", "extraction_source")
        ).lower()
        return any(
            marker in text
            for marker in (
                "deterministic",
                "table regex",
                "fixed-width",
                "router-first",
            )
        )

    @staticmethod
    def _infer_source_layer(variant: dict) -> str:
        return infer_source_layer_from_text(
            source_location=variant.get("source_location"),
            additional_notes=variant.get("additional_notes"),
            extraction_source=variant.get("extraction_source"),
            source_layer=variant.get("source_layer"),
        )

    def _annotate_source_layers(self, extracted_data: dict | None) -> dict | None:
        if not extracted_data:
            return extracted_data
        for variant in extracted_data.get("variants", []) or []:
            if isinstance(variant, dict):
                variant["source_layer"] = self._infer_source_layer(variant)
        return extracted_data

    def _suppress_repeated_study_wide_counts(self, extracted_data: dict) -> dict:
        """
        Clear likely cohort-wide totals copied onto every variant by the LLM.

        A recurring recall failure is an abstract/table statement such as
        "43 carriers: 28 affected, 15 unaffected" getting repeated on each
        variant in the paper. Row-level deterministic parsers are protected;
        this only acts on non-deterministic variants with the same moderate/large
        count tuple repeated across several variants.
        """
        groups: dict[tuple[int, int | None, int | None], list[dict]] = {}
        for variant in extracted_data.get("variants", []):
            if self._count_source_is_deterministic(variant):
                continue
            patients = variant.get("patients") or {}
            pdata = variant.get("penetrance_data") or {}
            total = self._coerce_count(
                pdata.get("total_carriers_observed", patients.get("count"))
            )
            affected = self._coerce_count(pdata.get("affected_count"))
            unaffected = self._coerce_count(pdata.get("unaffected_count"))
            if total is None or total < 10:
                continue
            groups.setdefault((total, affected, unaffected), []).append(variant)

        suppressed = 0
        for (total, affected, unaffected), variants in groups.items():
            if len(variants) < 3 or total < len(variants) * 2:
                continue
            for variant in variants:
                patients = variant.setdefault("patients", {})
                pdata = variant.setdefault("penetrance_data", {})
                if self._coerce_count(patients.get("count")) == total:
                    patients["count"] = None
                if self._coerce_count(pdata.get("total_carriers_observed")) == total:
                    pdata["total_carriers_observed"] = None
                if (
                    affected is not None
                    and self._coerce_count(pdata.get("affected_count")) == affected
                ):
                    pdata["affected_count"] = None
                if (
                    unaffected is not None
                    and self._coerce_count(pdata.get("unaffected_count")) == unaffected
                ):
                    pdata["unaffected_count"] = None
                if self._coerce_count(pdata.get("uncertain_count")) == total:
                    pdata["uncertain_count"] = None
                notes = variant.get("additional_notes", "") or ""
                if notes:
                    notes += " "
                notes += (
                    "[Cleared repeated cohort-wide count tuple copied across "
                    f"{len(variants)} variants: total={total}, affected={affected}, "
                    f"unaffected={unaffected}]"
                )
                variant["additional_notes"] = notes
                suppressed += 1

        if suppressed and "extraction_metadata" in extracted_data:
            extracted_data["extraction_metadata"]["study_wide_count_suppressed"] = (
                suppressed
            )
        return extracted_data

    def _suppress_repeated_study_wide_context_fields(
        self, extracted_data: dict
    ) -> dict:
        """Clear cohort-summary phenotype/demographics broadcast to many rows."""
        study_wide_markers = re.compile(
            r"\b(overall|cohort|study population|entire|all carriers|"
            r"designated variant carriers|median|mean|average|percent)\b|%",
            re.IGNORECASE,
        )
        groups: dict[tuple[str, str], list[dict]] = {}
        for variant in extracted_data.get("variants", []):
            if self._count_source_is_deterministic(variant):
                continue
            patients = variant.get("patients") or {}
            for field in ("phenotype", "demographics"):
                value = patients.get(field)
                if not isinstance(value, str):
                    continue
                normalized = re.sub(r"\s+", " ", value).strip()
                if len(normalized) < 16 or not study_wide_markers.search(normalized):
                    continue
                groups.setdefault((field, normalized.lower()), []).append(variant)

        suppressed = 0
        for (field, value), variants in groups.items():
            if len(variants) < 5:
                continue
            for variant in variants:
                patients = variant.setdefault("patients", {})
                current = patients.get(field)
                if not isinstance(current, str):
                    continue
                if re.sub(r"\s+", " ", current).strip().lower() != value:
                    continue
                patients[field] = None
                notes = variant.get("additional_notes", "") or ""
                if notes:
                    notes += " "
                notes += (
                    f"[Cleared repeated cohort-wide {field} copied across "
                    f"{len(variants)} variants]"
                )
                variant["additional_notes"] = notes
                suppressed += 1

        if suppressed and "extraction_metadata" in extracted_data:
            extracted_data["extraction_metadata"]["study_wide_context_suppressed"] = (
                suppressed
            )
        return extracted_data

    @staticmethod
    def _source_has_missing_table_bodies(text: str) -> bool:
        table_refs = len(re.findall(r"\bTables?\s+\d+(?:\s*(?:and|,|-)\s*\d+)?", text))
        table_body_markers = len(
            re.findall(r"(?m)^\s*\|.+\|\s*$", text)
            + re.findall(r"(?m)^\s*(?:#{1,6}\s*)?(?:Table|TABLE)\s+\d+[.:]", text)
            + re.findall(r"(?i)<table\b", text)
        )
        return table_refs >= 3 and table_body_markers == 0 and len(text) > 5_000

    @staticmethod
    def _compact_variant_for_evidence(variant: dict) -> dict[str, Any]:
        return {
            "gene_symbol": variant.get("gene_symbol"),
            "cdna_notation": variant.get("cdna_notation"),
            "protein_notation": variant.get("protein_notation"),
            "legacy_notation": variant.get("legacy_notation"),
            "genomic_position": variant.get("genomic_position"),
            "clinical_significance": variant.get("clinical_significance"),
            "patients": variant.get("patients"),
            "penetrance_data": variant.get("penetrance_data"),
            "source_location": variant.get("source_location"),
            "additional_notes": variant.get("additional_notes"),
        }

    def _count_tuple(
        self, variant: dict
    ) -> tuple[int | None, int | None, int | None, int | None]:
        patients = variant.get("patients") or {}
        pdata = variant.get("penetrance_data") or {}
        total = self._coerce_count(
            pdata.get("total_carriers_observed", patients.get("count"))
        )
        affected = self._coerce_count(pdata.get("affected_count"))
        unaffected = self._coerce_count(pdata.get("unaffected_count"))
        uncertain = self._coerce_count(pdata.get("uncertain_count"))
        return total, affected, unaffected, uncertain

    @staticmethod
    def _count_provenance_type(variant: dict, field: str) -> str | None:
        provenance = variant.get("count_provenance")
        if not isinstance(provenance, dict):
            return None
        key_map = {
            "total_carriers": "carriers_count_type",
            "affected": "affected_count_type",
            "unaffected": "unaffected_count_type",
        }
        value = provenance.get(key_map.get(field, ""))
        if value is None:
            return None
        normalized = str(value).strip().lower()
        return normalized or None

    @classmethod
    def _has_non_per_variant_count_provenance(cls, variant: dict) -> bool:
        total, affected, unaffected, _uncertain = cls._count_tuple_static(variant)
        for field, value in (
            ("total_carriers", total),
            ("affected", affected),
            ("unaffected", unaffected),
        ):
            if value is None:
                continue
            declared = cls._count_provenance_type(variant, field)
            if declared and declared != "per_variant_carrier":
                return True
        return False

    @staticmethod
    def _count_tuple_static(
        variant: dict,
    ) -> tuple[int | None, int | None, int | None, int | None]:
        patients = variant.get("patients") or {}
        pdata = variant.get("penetrance_data") or {}
        total = ExpertExtractor._coerce_count(
            pdata.get("total_carriers_observed", patients.get("count"))
        )
        affected = ExpertExtractor._coerce_count(pdata.get("affected_count"))
        unaffected = ExpertExtractor._coerce_count(pdata.get("unaffected_count"))
        uncertain = ExpertExtractor._coerce_count(pdata.get("uncertain_count"))
        return total, affected, unaffected, uncertain

    def _claim_verification_candidate_score(
        self,
        variant: dict,
        *,
        repeated_count_tuples: set[tuple[int, int | None, int | None]],
    ) -> tuple[int, list[str]]:
        """Rank no-gold claim-verification candidates by count-risk signals."""
        total, affected, unaffected, uncertain = self._count_tuple(variant)
        counts = [value for value in (total, affected, unaffected, uncertain)]
        non_null_counts = [value for value in counts if value is not None]
        if not non_null_counts:
            return 0, []

        score = 0
        reasons: list[str] = []
        source_layer = self._infer_source_layer(variant)

        score += 2
        reasons.append("count_bearing")

        if source_layer in {"regex_table", "regex_text"}:
            score += 7
            reasons.append(f"source_layer:{source_layer}")
        elif source_layer == "figure":
            score += 5
            reasons.append("source_layer:figure")
        elif source_layer == "mixed":
            score += 4
            reasons.append("source_layer:mixed")
        elif source_layer == "llm_table":
            score += 2
            reasons.append("source_layer:llm_table")

        largest = max(non_null_counts)
        if largest >= 100:
            score += 4
            reasons.append("very_large_count")
        elif largest >= 50:
            score += 3
            reasons.append("large_count")
        elif largest >= 10:
            score += 1
            reasons.append("moderate_count")

        if (
            total is not None
            and affected is not None
            and unaffected is not None
            and affected + unaffected + (uncertain or 0) != total
        ):
            score += 6
            reasons.append("count_arithmetic_mismatch")

        if total is not None and (total, affected, unaffected) in repeated_count_tuples:
            score += 5
            reasons.append("repeated_large_count_tuple")

        provenance = variant.get("count_provenance")
        if not isinstance(provenance, dict):
            score += 2
            reasons.append("missing_count_provenance")
        elif self._has_non_per_variant_count_provenance(variant):
            score += 6
            reasons.append("non_per_variant_count_provenance")
        else:
            for field, value in (
                ("total_carriers", total),
                ("affected", affected),
                ("unaffected", unaffected),
            ):
                if value is None:
                    continue
                declared = self._count_provenance_type(variant, field)
                if declared is None:
                    score += 1
                    reasons.append(f"unknown_{field}_provenance")

        text = " ".join(
            str(variant.get(key) or "")
            for key in ("source_location", "additional_notes", "extraction_source")
        ).lower()
        if "auto-detected" in text or "pattern scanning" in text:
            score += 3
            reasons.append("scanner_detected")
        if "regex" in text:
            score += 2
            reasons.append("regex_extraction")

        return score, reasons

    def _rank_claim_verification_candidates(
        self, variants: list[dict]
    ) -> list[tuple[int, int, list[str]]]:
        repeated_groups: dict[tuple[int, int | None, int | None], int] = {}
        for variant in variants:
            if not isinstance(variant, dict):
                continue
            total, affected, unaffected, _uncertain = self._count_tuple(variant)
            if total is not None and total >= 10:
                key = (total, affected, unaffected)
                repeated_groups[key] = repeated_groups.get(key, 0) + 1
        repeated_count_tuples = {
            count_tuple
            for count_tuple, count in repeated_groups.items()
            if count >= 3 and count_tuple[0] >= count * 2
        }

        ranked: list[tuple[int, int, list[str]]] = []
        for idx, variant in enumerate(variants):
            if not isinstance(variant, dict):
                continue
            score, reasons = self._claim_verification_candidate_score(
                variant,
                repeated_count_tuples=repeated_count_tuples,
            )
            if score <= 0:
                continue
            ranked.append((idx, score, reasons))
        return sorted(ranked, key=lambda item: (-item[1], item[0]))

    def _assess_extraction_risk(
        self,
        *,
        extracted_data: dict,
        source_text: str,
        estimated_variants: int | None = None,
        scanner_variant_count: int = 0,
        paper_census: Optional[dict[str, Any]] = None,
    ) -> dict[str, Any]:
        """Score whether an extraction should get second-model adjudication."""
        variants = extracted_data.get("variants") or []
        if not isinstance(variants, list):
            variants = []

        reasons: list[str] = []
        source_blockers: list[str] = []
        score = 0

        if self._source_has_missing_table_bodies(source_text):
            source_blockers.append("source_mentions_tables_but_no_table_bodies")

        if estimated_variants and estimated_variants >= 8:
            if len(variants) < max(2, estimated_variants // 4):
                score += 2
                reasons.append(
                    f"low_variant_yield_vs_table_hint:{len(variants)}/{estimated_variants}"
                )

        if scanner_variant_count >= 5 and len(variants) < max(
            2, scanner_variant_count // 2
        ):
            score += 1
            reasons.append(
                f"low_variant_yield_vs_scanner:{len(variants)}/{scanner_variant_count}"
            )

        if paper_census:
            census_rows = paper_census.get("estimated_variant_rows") or {}
            census_point = self._coerce_count(census_rows.get("point"))
            census_low = self._coerce_count(census_rows.get("low"))
            if (
                census_point
                and census_point >= 5
                and len(variants) < max(2, census_point // 3)
            ):
                score += 2
                reasons.append(
                    f"low_variant_yield_vs_census:{len(variants)}/{census_point}"
                )
            elif census_low and len(variants) < census_low:
                score += 1
                reasons.append(
                    f"below_census_low_variant_rows:{len(variants)}/{census_low}"
                )
            census_flags = set(paper_census.get("risk_flags") or [])
            if "source_mentions_tables_but_no_table_bodies" in census_flags:
                source_blockers.append("source_mentions_tables_but_no_table_bodies")
            denominator_flags = [
                flag
                for flag in census_flags
                if flag.startswith("possible_denominator_column")
                or flag.startswith("case_column")
                or flag.startswith("control_column")
            ]
            if denominator_flags and variants:
                score += 1
                reasons.append("paper_census_denominator_columns")

        repeated_groups: dict[tuple[int, int | None, int | None], int] = {}
        arithmetic_mismatches = 0
        variants_with_counts = 0
        high_risk_count_rows = 0
        non_per_variant_count_rows = 0
        unknown_large_count_rows = 0
        for variant in variants:
            total, affected, unaffected, uncertain = self._count_tuple(variant)
            if any(
                value is not None for value in (total, affected, unaffected, uncertain)
            ):
                variants_with_counts += 1
                source_layer = self._infer_source_layer(variant)
                if source_layer in {"regex_table", "regex_text", "figure", "mixed"}:
                    high_risk_count_rows += 1
                if self._has_non_per_variant_count_provenance(variant):
                    non_per_variant_count_rows += 1
                provenance = variant.get("count_provenance")
                largest = max(
                    value
                    for value in (total, affected, unaffected, uncertain)
                    if value is not None
                )
                if largest >= 50 and not isinstance(provenance, dict):
                    unknown_large_count_rows += 1
            if (
                total is not None
                and affected is not None
                and unaffected is not None
                and affected + unaffected + (uncertain or 0) != total
            ):
                arithmetic_mismatches += 1
            if (
                total is not None
                and total >= 10
                and not self._count_source_is_deterministic(variant)
            ):
                repeated_groups[(total, affected, unaffected)] = (
                    repeated_groups.get((total, affected, unaffected), 0) + 1
                )

        repeated = [
            (count_tuple, count)
            for count_tuple, count in repeated_groups.items()
            if count >= 3 and count_tuple[0] >= count * 2
        ]
        if repeated:
            score += 2
            reasons.append(
                "repeated_large_count_tuple:"
                + ";".join(
                    f"{count_tuple}x{count}" for count_tuple, count in repeated[:3]
                )
            )

        if arithmetic_mismatches:
            score += 2
            reasons.append(f"count_arithmetic_mismatch:{arithmetic_mismatches}")

        if high_risk_count_rows:
            score += 2 if high_risk_count_rows >= 3 else 1
            reasons.append(
                f"count_bearing_high_risk_source_layer:{high_risk_count_rows}"
            )

        if non_per_variant_count_rows:
            score += 2
            reasons.append(
                f"non_per_variant_count_provenance:{non_per_variant_count_rows}"
            )

        if unknown_large_count_rows:
            score += 2
            reasons.append(f"unknown_large_count_provenance:{unknown_large_count_rows}")

        if paper_census:
            extracted_carrier_sum = 0
            for variant in variants:
                total, _affected, _unaffected, _uncertain = self._count_tuple(variant)
                if total is not None:
                    extracted_carrier_sum += total
            carrier_high = self._coerce_count(
                (paper_census.get("estimated_carriers") or {}).get("high")
            )
            if (
                carrier_high
                and carrier_high > 0
                and extracted_carrier_sum > max(carrier_high * 3, carrier_high + 20)
                and len(variants) >= 3
            ):
                score += 2
                reasons.append(
                    f"extracted_carrier_sum_above_census:{extracted_carrier_sum}/{carrier_high}"
                )

        meta = extracted_data.get("extraction_metadata") or {}
        if meta.get("study_wide_count_suppressed"):
            score += 2
            reasons.append(
                f"study_wide_count_suppressed:{meta['study_wide_count_suppressed']}"
            )

        if len(variants) >= 5 and variants_with_counts <= len(variants) // 3:
            score += 1
            reasons.append(
                f"many_variants_missing_counts:{variants_with_counts}/{len(variants)}"
            )

        return {
            "score": score,
            "reasons": reasons,
            "source_blockers": sorted(set(source_blockers)),
            "estimated_variants": estimated_variants,
            "scanner_variant_count": scanner_variant_count,
            "paper_census": paper_census,
            "variant_count": len(variants),
            "requires_adjudication": score >= self.adjudication_risk_threshold,
        }

    def _select_evidence_lines(
        self,
        *,
        source_text: str,
        gene_symbol: str | None,
        variants: list[dict],
        max_chars: int,
    ) -> str:
        variant_terms = set()
        for variant in variants:
            for key in (
                "protein_notation",
                "cdna_notation",
                "legacy_notation",
                "genomic_position",
            ):
                value = str(variant.get(key) or "").strip()
                if value:
                    variant_terms.add(value)
                    if value.startswith("p."):
                        variant_terms.add(value[2:])

        gene = (gene_symbol or "").strip().lower()
        count_terms = (
            "carrier",
            "carriers",
            "affected",
            "unaffected",
            "asymptomatic",
            "symptomatic",
            "patient",
            "patients",
            "proband",
            "probands",
            "control",
            "controls",
            "table",
            "mutation",
            "variant",
        )
        selected: list[str] = []
        seen: set[int] = set()
        lines = source_text.splitlines()
        for idx, line in enumerate(lines):
            lower = line.lower()
            hit = (gene and gene in lower) or any(
                term.lower() in lower for term in variant_terms
            )
            hit = hit or any(term in lower for term in count_terms)
            if not hit:
                continue
            for nearby in range(max(0, idx - 1), min(len(lines), idx + 2)):
                if nearby in seen:
                    continue
                seen.add(nearby)
                selected.append(f"L{nearby + 1}: {lines[nearby][:500]}")
            if sum(len(item) + 1 for item in selected) >= max_chars:
                break
        return "\n".join(selected)[:max_chars]

    def _build_adjudication_prompt(
        self,
        *,
        paper: Paper,
        primary_model: str,
        extracted_data: dict,
        source_text: str,
        risk: dict[str, Any],
    ) -> str:
        variants = extracted_data.get("variants") or []
        compact_variants = [
            self._compact_variant_for_evidence(variant)
            for variant in variants[:150]
            if isinstance(variant, dict)
        ]
        primary_json = json.dumps(compact_variants, ensure_ascii=False, indent=2)
        evidence_budget = max(
            4_000,
            self.evidence_packet_max_chars - min(len(primary_json), 12_000) - 4_000,
        )
        evidence_lines = self._select_evidence_lines(
            source_text=source_text,
            gene_symbol=paper.gene_symbol,
            variants=variants,
            max_chars=evidence_budget,
        )

        prompt = f"""You are a careful biomedical variant-extraction adjudicator.

You receive a compact evidence packet, not the full paper. Your job is to correct
the primary extraction only when the provided evidence supports the correction.
Do not invent counts. Do not copy study-wide totals onto each variant. If a count
is aggregate for the whole study, family set, table, domain, or mutation class,
set the variant-level count fields to null and explain that in additional_notes.

Target gene: {paper.gene_symbol or "UNKNOWN"}
PMID: {paper.pmid}
Title: {paper.title or "Unknown Title"}
Primary extraction model: {primary_model}
Risk assessment: {json.dumps(risk, ensure_ascii=False)}

Primary extracted variants:
{primary_json[:12000]}

Evidence snippets:
{evidence_lines}

Return strict JSON with this schema:
{{
  "variants": [
    {{
      "gene_symbol": "{paper.gene_symbol or "UNKNOWN"}",
      "cdna_notation": "string or null",
      "protein_notation": "string or null",
      "genomic_position": "string or null",
      "clinical_significance": "string or null",
      "patients": {{"count": "integer or null", "phenotype": "string or null", "demographics": "string or null"}},
      "penetrance_data": {{
        "total_carriers_observed": "integer or null",
        "affected_count": "integer or null",
        "unaffected_count": "integer or null",
        "uncertain_count": "integer or null",
        "penetrance_percentage": "float or null; only when explicitly stated by the source, never calculated from counts",
        "age_dependent_penetrance": []
      }},
      "source_location": "specific table/line/section if supported",
      "additional_notes": "brief evidence rationale, including why counts are null"
    }}
  ],
  "extraction_metadata": {{
    "adjudication_confidence": "high/medium/low",
    "adjudication_notes": "brief summary of changes and unresolved evidence gaps"
  }}
}}
"""
        return prompt[: self.evidence_packet_max_chars]

    def _adjudicator_candidates(self, primary_model: str) -> list[str]:
        seen = {primary_model}
        out: list[str] = []
        for model in [*self.adjudicator_models, *self.models]:
            if not model or model in seen:
                continue
            out.append(model)
            seen.add(model)
        return out

    def _call_adjudicator(self, model: str, prompt: str) -> dict[str, Any]:
        """Run one Tier-3 adjudication under its own trace stage.

        Without the distinct stage the adjudicator's prompt/response record was
        indistinguishable from primary extraction: same stage, same component,
        different model. ``reasoning_effort`` is swapped too — the adjudicator
        runs a different model, so inheriting the primary extractor's effort was
        a silent mismatch (TIER3_ADJUDICATOR_REASONING_EFFORT now controls it).
        """
        saved_model, saved_max_tokens, saved_temperature, saved_effort = (
            self.model,
            self.max_tokens,
            self.temperature,
            self.reasoning_effort,
        )
        try:
            self.model = model
            self.max_tokens = self._clamp_max_tokens(
                model, self.adjudication_max_tokens
            )
            self.temperature = 0.0
            self.reasoning_effort = self.adjudicator_reasoning_effort
            with llm_trace_scope(
                stage="paper_extraction_adjudication",
                component=f"{self.__class__.__name__}.adjudicator",
                adjudicator_model=model,
            ):
                return _normalize_llm_extraction_shape(self.call_llm_json(prompt))
        finally:
            self.model = saved_model
            self.max_tokens = saved_max_tokens
            self.temperature = saved_temperature
            self.reasoning_effort = saved_effort

    def _merge_adjudicated_extraction(
        self,
        *,
        extracted_data: dict,
        adjudicated_data: dict[str, Any],
        adjudicator_model: str,
        risk: dict[str, Any],
    ) -> dict:
        adjudicated_variants = adjudicated_data.get("variants")
        if not isinstance(adjudicated_variants, list) or not adjudicated_variants:
            raise ValueError("Adjudicator returned no variants")

        merged = copy.deepcopy(extracted_data)
        merged["variants"] = adjudicated_variants
        metadata = merged.setdefault("extraction_metadata", {})
        metadata.update(adjudicated_data.get("extraction_metadata") or {})
        metadata["total_variants_found"] = len(adjudicated_variants)
        metadata["adjudication_applied"] = True
        metadata["adjudication_model"] = adjudicator_model
        metadata["adjudication_risk"] = risk
        return merged

    @staticmethod
    def _result_model_label(primary_model: str, extracted_data: dict) -> str:
        metadata = extracted_data.get("extraction_metadata", {})
        if metadata.get("claim_verification_applied"):
            return (
                f"{primary_model}+verified:{metadata.get('claim_verification_model')}"
            )
        if not metadata.get("adjudication_applied"):
            return primary_model
        return f"{primary_model}+adjudicated:{metadata.get('adjudication_model')}"

    def _verify_claim_cards_for_extraction(
        self,
        *,
        paper: Paper,
        primary_model: str,
        extracted_data: dict,
        source_text: str,
        verifier_model: str,
    ) -> dict:
        from pipeline.claim_verifier import (
            VariantClaimVerifier,
            apply_verification_to_variant,
            build_claim_card,
        )

        variants = extracted_data.get("variants") or []
        if not isinstance(variants, list) or not variants:
            raise ValueError("No variants available for claim verification")

        verifier = VariantClaimVerifier(
            model=verifier_model,
            max_tokens=min(self.adjudication_max_tokens, 2500),
            # The verifier runs the adjudicator model, so it takes an
            # adjudicator-appropriate effort rather than the primary
            # extractor's — the same silent cross-model mismatch the
            # adjudication path already corrects. It keeps its own knob
            # because verification is per-card and high volume: raising
            # adjudicator effort must not multiply verification cost.
            reasoning_effort=self.verifier_reasoning_effort,
        )
        updated_variants: list[dict] = list(variants)
        verification_results: list[dict[str, Any]] = []
        field_changes: list[dict[str, Any]] = []
        verified_count = 0
        candidate_order = self._rank_claim_verification_candidates(variants)
        selected_candidates: list[dict[str, Any]] = []

        for idx, score, reasons in candidate_order:
            if verified_count >= self.max_verifier_cards:
                break
            variant = variants[idx]
            card = build_claim_card(
                source_text=source_text,
                gene=paper.gene_symbol or variant.get("gene_symbol") or "UNKNOWN",
                disease=paper.disease,
                pmid=paper.pmid,
                title=paper.title,
                variant=variant,
                max_evidence_chars=max(2_000, self.evidence_packet_max_chars // 6),
            )
            if card is None or not card.evidence.strip():
                updated = dict(variant)
                updated["claim_verification"] = {
                    "verdict": "source_missing",
                    "field_verdicts": {
                        "variant": "ambiguous",
                        "total_carriers": "source_missing",
                        "affected": "source_missing",
                        "unaffected": "source_missing",
                    },
                    "corrected_values": {
                        "total_carriers": None,
                        "affected": None,
                        "unaffected": None,
                    },
                    "reason": "No compact evidence lines found for this claim.",
                    "evidence_quote": "",
                }
                updated_variants[idx] = updated
                selected_candidates.append(
                    {
                        "variant_index": idx,
                        "score": score,
                        "reasons": reasons,
                        "verdict": "source_missing",
                    }
                )
                continue

            verification = verifier.verify(card)
            updated, changes = apply_verification_to_variant(variant, verification)
            updated_variants[idx] = updated
            verified_count += 1
            selected_candidates.append(
                {
                    "variant_index": idx,
                    "variant": card.variant,
                    "score": score,
                    "reasons": reasons,
                    "verdict": verification.get("verdict"),
                }
            )
            verification_results.append(
                {
                    "variant_index": idx,
                    "variant": card.variant,
                    "candidate_score": score,
                    "candidate_reasons": reasons,
                    "extracted": card.extracted,
                    "verification": verification,
                }
            )
            if changes:
                field_changes.append(
                    {
                        "variant_index": idx,
                        "variant": card.variant,
                        "changes": changes,
                    }
                )

        merged = copy.deepcopy(extracted_data)
        merged["variants"] = updated_variants
        metadata = merged.setdefault("extraction_metadata", {})
        metadata["claim_verification_applied"] = True
        metadata["claim_verification_model"] = verifier_model
        metadata["claim_verification_primary_model"] = primary_model
        metadata["claim_verification_cards"] = verified_count
        metadata["claim_verification_candidate_policy"] = "risk_ranked"
        metadata["claim_verification_candidates_considered"] = len(candidate_order)
        metadata["claim_verification_selected_candidates"] = selected_candidates[
            : self.max_verifier_cards
        ]
        metadata["claim_verification_field_changes"] = field_changes
        metadata["claim_verification_results"] = verification_results[
            : self.max_verifier_cards
        ]
        return merged

    def _maybe_adjudicate_extraction(
        self,
        *,
        paper: Paper,
        primary_model: str,
        extracted_data: dict,
        source_text: str,
        estimated_variants: int | None,
        scanner_variant_count: int,
        paper_census: Optional[dict[str, Any]] = None,
    ) -> dict:
        risk = self._assess_extraction_risk(
            extracted_data=extracted_data,
            source_text=source_text,
            estimated_variants=estimated_variants,
            scanner_variant_count=scanner_variant_count,
            paper_census=paper_census,
        )
        metadata = extracted_data.setdefault("extraction_metadata", {})
        metadata["extraction_risk"] = risk

        if not self.enable_ensemble_qa:
            metadata["adjudication_skipped_reason"] = "ensemble_qa_disabled"
            return extracted_data
        if not risk["requires_adjudication"]:
            metadata["adjudication_skipped_reason"] = "risk_below_threshold"
            return extracted_data
        if risk["source_blockers"] and not risk["reasons"]:
            metadata["adjudication_skipped_reason"] = (
                "source_blocker_without_extraction_risk"
            )
            return extracted_data

        candidates = self._adjudicator_candidates(primary_model)
        if not candidates:
            metadata["adjudication_skipped_reason"] = "no_adjudicator_model_available"
            return extracted_data

        claim_errors: list[str] = []
        for verifier_model in candidates[:1]:
            try:
                return self._verify_claim_cards_for_extraction(
                    paper=paper,
                    primary_model=primary_model,
                    extracted_data=extracted_data,
                    source_text=source_text,
                    verifier_model=verifier_model,
                )
            except Exception as exc:  # noqa: BLE001
                claim_errors.append(f"{verifier_model}: {exc}")
                logger.warning(
                    "PMID %s - claim verification with %s failed: %s",
                    paper.pmid,
                    verifier_model,
                    exc,
                )

        prompt = self._build_adjudication_prompt(
            paper=paper,
            primary_model=primary_model,
            extracted_data=extracted_data,
            source_text=source_text,
            risk=risk,
        )
        errors: list[str] = []
        for adjudicator_model in candidates[:1]:
            try:
                adjudicated = self._call_adjudicator(adjudicator_model, prompt)
                return self._merge_adjudicated_extraction(
                    extracted_data=extracted_data,
                    adjudicated_data=adjudicated,
                    adjudicator_model=adjudicator_model,
                    risk=risk,
                )
            except Exception as exc:  # noqa: BLE001
                errors.append(f"{adjudicator_model}: {exc}")
                logger.warning(
                    "PMID %s - adjudication with %s failed: %s",
                    paper.pmid,
                    adjudicator_model,
                    exc,
                )

        metadata["adjudication_skipped_reason"] = "adjudication_failed"
        metadata["adjudication_errors"] = [*claim_errors, *errors]
        return extracted_data

    # Patterns that indicate failed content extraction
    FAILED_EXTRACTION_PATTERNS = [
        "[PDF file available at:",
        "[Error converting",
        "[Error reading",
        "[Legacy .doc file available at:",
        "text extraction failed",
        "manual review required",
        "[NO TEXT AVAILABLE]",
        "[ABSTRACT ONLY",
        "Access Denied",
        "403 Forbidden",
        "404 Not Found",
        "Page not found",
        "Unable to retrieve",
        "Subscription required",
        "Please login",
        "Session expired",
    ]

    # Residual-content floor for the failed-marker circuit breaker: with two
    # or more distinct marker lines, the paper survives only when the text
    # BESIDES those lines could plausibly be an article body. Paywall/failed
    # conversion stubs carry well under this much prose; real articles with a
    # couple of failed-supplement notices carry far more.
    FAILED_MARKER_RESIDUAL_FLOOR = 5_000

    # Patterns indicating HTML/markup garbage.
    #
    # These are measured as character spans, not as presence flags: what matters
    # is how much of the document sits inside markup, not how many of the
    # patterns appear somewhere in it. Presence-counting is why `html_open` and
    # `html_close` used to be worth two independent signals despite matching the
    # two halves of the same tag pair, and why `json_frag` -- which also matches
    # ordinary prose such as "{Table 1: ..." -- could cast the deciding vote.
    HTML_GARBAGE_PATTERNS = [
        r"<(?:div|span|script|style|html|body|head)[^>]*>",
        r"</(?:div|span|script|style|html|body|head)>",
        r"\{[\s]*[\"\']?[a-zA-Z_]+[\"\']?\s*:",  # JSON-like fragments
        r"class=[\"\'][^\"\']+[\"\']",
        r"style=[\"\'][^\"\']+[\"\']",
    ]

    # Markup whose *body* is unusable too, so the whole element counts against
    # the document rather than just its opening tag. A 40 KB inline script is
    # 40 KB of markup, not the ~30 chars of `<script ...>`.
    HTML_GARBAGE_BLOCK_TAGS = ("script", "style")

    def _markup_block_spans(self, text: str) -> List[tuple[int, int]]:
        """Locate `<script>`/`<style>` elements, bodies included.

        Scanned with ``str.find`` rather than a regex because a non-greedy
        ``<script\\b[^>]*>.*?</script>`` backtracks quadratically over openers
        that never close -- and unclosed openers are exactly what a truncated
        HTML dump is full of. An opener with no closer falls through to the tag
        patterns, contributing only its own length.
        """
        spans: List[tuple[int, int]] = []
        lowered = text.lower()
        for tag in self.HTML_GARBAGE_BLOCK_TAGS:
            opener, closer = f"<{tag}", f"</{tag}"
            cursor = 0
            while True:
                start = lowered.find(opener, cursor)
                if start == -1:
                    break
                after_name = start + len(opener)
                # `<scriptural>` is prose, not a tag.
                if lowered[after_name : after_name + 1] not in {
                    " ",
                    "\t",
                    "\r",
                    "\n",
                    "/",
                    ">",
                }:
                    cursor = after_name
                    continue
                tag_end = lowered.find(">", after_name)
                if tag_end == -1:
                    break
                close_start = lowered.find(closer, tag_end)
                close_end = lowered.find(">", close_start) if close_start != -1 else -1
                if close_end == -1:
                    # No usable closer at or after `tag_end`, so no opener later
                    # in the document can have one either -- stop rather than
                    # re-scanning the tail once per unclosed opener.
                    break
                spans.append((start, close_end + 1))
                cursor = close_end + 1
        return spans

    def _markup_profile(self, text: str) -> tuple[float, int]:
        """Measure how much of ``text`` is markup and how much prose survives it.

        Returns ``(markup_density, content_chars)``: the fraction of characters
        inside a recognized markup span, and the length of the
        whitespace-collapsed remainder.

        Overlapping matches are merged before measuring, so a
        ``<div class="x">`` that matches both the tag pattern and the attribute
        pattern is counted once, and an open/close tag pair contributes only the
        characters it actually occupies.
        """
        if not text:
            return 0.0, 0

        spans: List[tuple[int, int]] = self._markup_block_spans(text)
        for pattern in self.HTML_GARBAGE_PATTERNS:
            for match in re.finditer(pattern, text):
                spans.append(match.span())

        if not spans:
            return 0.0, len(" ".join(text.split()))

        spans.sort()
        merged: List[tuple[int, int]] = []
        start, end = spans[0]
        for span_start, span_end in spans[1:]:
            if span_start > end:
                merged.append((start, end))
                start, end = span_start, span_end
            else:
                end = max(end, span_end)
        merged.append((start, end))

        markup_chars = sum(span_end - span_start for span_start, span_end in merged)

        remainder: List[str] = []
        cursor = 0
        for span_start, span_end in merged:
            remainder.append(text[cursor:span_start])
            cursor = span_end
        remainder.append(text[cursor:])
        content_chars = len(" ".join("".join(remainder).split()))

        return markup_chars / len(text), content_chars

    def _assess_input_quality(
        self, text: str, gene_symbol: Optional[str]
    ) -> tuple[bool, str]:
        """
        Assess whether the input text is of sufficient quality for extraction.

        This is a circuit breaker that prevents wasting LLM calls on garbage input.
        Checks for:
        - Minimum content length
        - Failed extraction placeholders
        - Markup that has crowded out the prose (density, not mere presence)
        - Sufficient alphanumeric content ratio
        - Relevant variant or gene content

        Every rejection here costs a whole paper, so each check is written to
        fire on documents that carry no extractable text rather than on
        documents that merely look untidy.

        Returns:
            (is_usable, reason) - whether text is usable and why/why not
        """
        # Check 1: Minimum length threshold
        if not text:
            return False, "No text provided"

        text_len = len(text)
        if text_len < MIN_EXTRACTION_INPUT_SIZE:
            return (
                False,
                f"Text too short ({text_len} chars, min={MIN_EXTRACTION_INPUT_SIZE})",
            )

        # Check 2: Failed extraction placeholders
        # Count placeholder *lines*, not matching substrings. A single folded
        # supplement notice can contain several overlapping phrases such as
        # ``[PDF file available at:]``, ``text extraction failed``, and
        # ``manual review required``. Treating those as three independent
        # failures discarded an otherwise readable full article.
        # Two refinements, both from papers this check wrongly discarded:
        # identical notice lines are ONE fact (the same supplement notice can
        # be folded in twice), and per-supplement notices attached to a full
        # readable article are not evidence about the article itself — the
        # breaker fires only when nothing substantive remains beside them.
        lines = text.splitlines()
        marker_lines = [
            line
            for line in lines
            if any(pattern in line for pattern in self.FAILED_EXTRACTION_PATTERNS)
        ]
        unique_markers = len({line.strip() for line in marker_lines})
        if unique_markers >= 2:
            remaining = "\n".join(
                line
                for line in lines
                if not any(
                    pattern in line for pattern in self.FAILED_EXTRACTION_PATTERNS
                )
            )
            if len(remaining) < self.FAILED_MARKER_RESIDUAL_FLOOR:
                return (
                    False,
                    (
                        f"Contains {unique_markers} failed extraction markers "
                        "and no substantive text besides them"
                    ),
                )

        # Check 3: markup-dominated input
        # Density plus a content floor, not pattern presence. Trace markup in an
        # otherwise readable paper is not a reason to discard it; markup only
        # disqualifies the input when it has crowded the prose out, leaving less
        # real text behind it than Check 1 demands of any input at all.
        markup_density, content_chars = self._markup_profile(text)
        if (
            markup_density >= MAX_MARKUP_DENSITY
            and content_chars < MIN_EXTRACTION_INPUT_SIZE
        ):
            return (
                False,
                f"Markup-dominated input ({markup_density:.0%} markup, "
                f"only {content_chars} chars of text outside it)",
            )

        # Check 4: Alphanumeric content ratio
        # Filters out text that's mostly punctuation, whitespace, or special chars
        alphanumeric_chars = sum(1 for c in text if c.isalnum() or c.isspace())
        ratio = alphanumeric_chars / text_len if text_len > 0 else 0
        if ratio < MIN_ALPHANUMERIC_RATIO:
            return (
                False,
                f"Low alphanumeric ratio ({ratio:.2f}, min={MIN_ALPHANUMERIC_RATIO})",
            )

        # Check 5: Variant-like or gene content
        variant_patterns = [
            r"c\.\d+",
            r"p\.[A-Z]",
            r"[A-Z]\d+[A-Z]",  # Basic variant patterns
            r"mutation",
            r"variant",
            r"carrier",  # Clinical terms
        ]
        has_variant_content = any(
            re.search(p, text, re.IGNORECASE) for p in variant_patterns
        )

        if not has_variant_content:
            # Check if gene is at least mentioned
            if gene_symbol and gene_symbol.upper() in text.upper():
                return True, "Gene mentioned but no variant patterns found"
            return False, "No variant patterns or gene mentions in text"

        return True, "Text appears usable"

    def _record_table_router_decision(self, decision: Dict[str, Any]) -> None:
        """Stash the router decision for the extraction attempt in flight.

        `_attempt_extraction` folds it into the returned result's
        extraction_metadata, which is how a decline (the overwhelmingly common
        outcome) ends up on disk at all — the decline path returns None here and
        the answer comes from the full-text Tier 3 path.
        """
        self._last_table_router_decision = decision

    @property
    def last_table_router_decision(self) -> Optional[Dict[str, Any]]:
        """Test hook: router decision recorded by the most recent attempt."""
        return self._last_table_router_decision

    def _apply_table_router_metadata(
        self, result: ExtractionResult
    ) -> ExtractionResult:
        """Fold the recorded router decision into a result's extraction_metadata.

        Existing keys win, so the approved path's inlined copy is authoritative.
        Failed attempts carry no extracted_data, so their decision stays in the
        logs only.
        """
        decision = self._last_table_router_decision
        data = result.extracted_data
        if not decision or not isinstance(data, dict):
            return result
        metadata = data.get("extraction_metadata")
        if metadata is None:
            metadata = {}
            data["extraction_metadata"] = metadata
        if not isinstance(metadata, dict):
            return result
        for key, value in decision.items():
            metadata.setdefault(key, value)
        return result

    def _try_table_router(
        self, paper: Paper, scanner_text: str
    ) -> Optional[ExtractionResult]:
        """Router-first extraction. Returns None to fall through to full-text Tier 3.

        Caller is responsible for the feature flag + gene-symbol guard. We only
        return a successful ExtractionResult if the router found ≥ 1 variant
        across the routed tables — anything less means the paper is either
        narrative-only or has tables the router rejected, and the existing
        full-text path is a better answer.

        Every path records a router decision via `_record_table_router_decision`
        (observability only — routing and fallback behaviour are unchanged).
        """
        from pipeline.table_router import (
            ROUTER_OUTCOME_APPROVED,
            ROUTER_OUTCOME_CRASHED,
            ROUTER_OUTCOME_LLM_ERROR,
            ROUTER_OUTCOME_NO_USABLE_TABLES,
            build_router_decision_metadata,
            extract_via_router,
        )

        settings = get_settings()
        router_model = settings.get_table_router_model()
        try:
            outcome = extract_via_router(
                scanner_text,
                paper.gene_symbol or "UNKNOWN",
                model=router_model,
                max_tokens=settings.table_router_max_tokens,
                reasoning_effort=settings.table_router_reasoning_effort,
            )
        except Exception as e:  # noqa: BLE001
            logger.warning(
                "PMID %s - Table router crashed (%s); falling back to full-text path",
                paper.pmid,
                e,
            )
            self._record_table_router_decision(
                build_router_decision_metadata(
                    model=router_model,
                    outcome=ROUTER_OUTCOME_CRASHED,
                    error=str(e),
                )
            )
            return None

        variants = outcome.get("variants") or []
        routed = outcome.get("routed", []) or []

        def _decision(outcome_code: str) -> Dict[str, Any]:
            return build_router_decision_metadata(
                model=router_model,
                outcome=outcome_code,
                routed=routed,
                enumerated_table_ids=outcome.get("enumerated_table_ids") or [],
                variants_parsed=len(variants),
                error=outcome.get("error"),
            )

        if outcome.get("error"):
            logger.info(
                "PMID %s - Router LLM error (%s); falling back",
                paper.pmid,
                outcome["error"],
            )
            self._record_table_router_decision(_decision(ROUTER_OUTCOME_LLM_ERROR))
            return None
        if not variants:
            logger.info(
                "PMID %s - Router found no usable variant tables (%d candidates routed); "
                "falling back to full-text Tier 3",
                paper.pmid,
                len(routed),
            )
            self._record_table_router_decision(
                _decision(ROUTER_OUTCOME_NO_USABLE_TABLES)
            )
            return None

        table_ids = ", ".join(r.table_id for r in routed)
        logger.info(
            "PMID %s - Router approved tables [%s]; deterministically parsed %d variants",
            paper.pmid,
            table_ids,
            len(variants),
        )
        decision = _decision(ROUTER_OUTCOME_APPROVED)
        self._record_table_router_decision(decision)

        extracted_data = {
            "paper_metadata": {
                "pmid": paper.pmid,
                "title": paper.title or "Unknown Title",
                "first_author": (paper.authors or [None])[0],
                "journal": paper.journal,
                "publication_date": paper.publication_date,
                "doi": paper.doi,
                "pmc_id": paper.pmc_id,
                "extraction_summary": (
                    f"Router+deterministic parse of {len(variants)} variants from "
                    f"{len(routed)} routed table(s)"
                ),
            },
            "variants": variants,
            "extraction_metadata": {
                "total_variants_found": len(variants),
                "extraction_confidence": "medium",
                "study_summary": _deterministic_study_summary(
                    title=paper.title,
                    gene_symbol=paper.gene_symbol,
                    variants=variants,
                    route_label="router-selected deterministic table parsing",
                ),
                "compact_mode": True,
                "notes": (
                    f"Router-first path: tables {table_ids} parsed deterministically "
                    f"using {router_model}"
                ),
                **decision,
            },
        }
        return ExtractionResult(
            pmid=paper.pmid,
            success=True,
            extracted_data=extracted_data,
            model_used=f"router+{router_model}",
        )

    def _attempt_extraction(
        self,
        paper: Paper,
        model: str,
        prepared_full_text: Optional[str] = None,
        estimated_variants: Optional[int] = None,
    ) -> ExtractionResult:
        """Attempt extraction with a single model, with continuation for truncated responses.

        Uses compact extraction mode for papers with many variants to avoid output truncation.
        """
        logger.info(f"PMID {paper.pmid} - Starting expert extraction with {model}")
        saved_model, saved_max_tokens = self.model, self.max_tokens
        # Clear any decision left over from a previous paper/model attempt so a
        # result can never inherit another attempt's routing metadata.
        self._last_table_router_decision = None
        try:
            self.model = model
            self.max_tokens = self._clamp_max_tokens(model, self.requested_max_tokens)

            result = self._do_attempt_extraction(
                paper, model, prepared_full_text, estimated_variants
            )
            result = self._apply_table_router_metadata(result)
            if result.success:
                # Apply the audited patient-row lane to every successful
                # extraction shape, including non-human abstentions and the
                # router/deterministic fast paths that return before the
                # model-backed branch below.  Keeping this at the common
                # success boundary makes protocol coverage itself auditable.
                from pipeline.patient_row_phenotype import (
                    derive_patient_row_phenotype_counts,
                )

                stripped_sources = strip_model_code_owned_phenotype_sources(
                    result.extracted_data or {}
                )
                if stripped_sources:
                    metadata = (result.extracted_data or {}).setdefault(
                        "extraction_metadata", {}
                    )
                    metadata["model_code_owned_phenotype_sources_stripped"] = (
                        int(
                            metadata.get(
                                "model_code_owned_phenotype_sources_stripped", 0
                            )
                        )
                        + stripped_sources
                    )
                source_text = paper.full_text or prepared_full_text or ""
                source_text = self._augment_pdf_linearized_tables(source_text)
                result.extracted_data = derive_patient_row_phenotype_counts(
                    result.extracted_data or {}, source_text
                )
                # Code-owned table-cohort projection: a case-series count
                # column becomes ``affected``, a control table's count becomes
                # ``unaffected``. Runs after the patient-row lane so an audited
                # partition is never overwritten, and before the always-on
                # phenotype guard, which keeps the stamped values.
                from pipeline.table_cohort_phenotype import (
                    derive_table_cohort_phenotype_counts,
                )

                result.extracted_data = derive_table_cohort_phenotype_counts(
                    result.extracted_data or {},
                    source_text,
                    gene_symbol=paper.gene_symbol,
                    disease=paper.disease,
                    title=paper.title,
                )
                result.extracted_data = self._backfill_variant_notation_pairs(
                    result.extracted_data
                )
                result.extracted_data = self._annotate_source_layers(
                    result.extracted_data
                )
                if str(result.model_used or "").startswith(
                    ("deterministic-", "router+")
                ):
                    from pipeline.table_phenotype_coverage import (
                        audit_table_phenotype_coverage,
                    )

                    result.extracted_data.setdefault("extraction_metadata", {})[
                        "table_phenotype_coverage"
                    ] = audit_table_phenotype_coverage(
                        result.extracted_data,
                        paper.full_text or prepared_full_text or "",
                    )
            return result
        finally:
            self.model, self.max_tokens = saved_model, saved_max_tokens

    def _do_attempt_extraction(
        self,
        paper: Paper,
        model: str,
        prepared_full_text: Optional[str] = None,
        estimated_variants: Optional[int] = None,
    ) -> ExtractionResult:
        """Inner extraction logic called with self.model/self.max_tokens already set."""
        full_text = (
            prepared_full_text
            if prepared_full_text is not None
            else self._prepare_full_text(paper)
        )
        if full_text == "[NO TEXT AVAILABLE]":
            return ExtractionResult(
                pmid=paper.pmid,
                success=False,
                error="No text available",
                model_used=model,
            )

        # Gate non-human ortholog papers HERE, before any extraction runs. Doing
        # it in `_filter_by_gene` was too late: that guard dropped all 24
        # variants for PMID 19944633 (canine BRCA2) and a later merge stage put
        # 8 back, because merges append after the filter. Gating up front also
        # saves the LLM call entirely.
        from pipeline.filters import names_nonhuman_ortholog

        if paper.gene_symbol and names_nonhuman_ortholog(
            "\n".join(full_text.split("\n")[:8]), paper.gene_symbol
        ):
            logger.warning(
                "PMID %s studies a non-human %s ortholog; extracting nothing "
                "(its residue numbering does not map to human)",
                paper.pmid,
                paper.gene_symbol,
            )
            return ExtractionResult(
                pmid=paper.pmid,
                success=True,
                extracted_data={
                    "paper_metadata": {"pmid": paper.pmid},
                    "variants": [],
                    "extraction_metadata": {
                        "skipped_nonhuman_ortholog": True,
                        "paper_scope_exclusion_reason": NONHUMAN_ORTHOLOG_REASON,
                    },
                },
                model_used="skipped-nonhuman-ortholog",
            )

        # SCANNER TEXT: Always use the original full text for regex scanning
        # and table extraction, even when the LLM gets condensed DATA_ZONES.
        # The scanner is pure regex (no API cost), so it should see everything.
        # This prevents table data from being lost during Scout condensation.
        scanner_text = paper.full_text if paper.full_text else full_text
        raw_scanner_text = scanner_text
        scanner_text = self._augment_pdf_linearized_tables(scanner_text)
        if scanner_text != raw_scanner_text:
            augmented_table_rows = self._estimate_table_rows(scanner_text)
            if estimated_variants is None or augmented_table_rows > estimated_variants:
                estimated_variants = augmented_table_rows
            reconstructed_appendix = scanner_text[len(raw_scanner_text) :].lstrip()
            if full_text == raw_scanner_text:
                full_text = scanner_text
            elif (
                reconstructed_appendix
                and reconstructed_appendix.strip() not in full_text
            ):
                full_text = f"{full_text.rstrip()}\n\n{reconstructed_appendix}"

        # Assess input quality before sending to LLM
        is_usable, quality_reason = self._assess_input_quality(
            full_text, paper.gene_symbol
        )
        if not is_usable:
            logger.warning(
                f"PMID {paper.pmid} - Input quality check failed: {quality_reason}"
            )
            print(f"⚠ PMID {paper.pmid}: Skipping LLM extraction - {quality_reason}")
            return ExtractionResult(
                pmid=paper.pmid,
                success=False,
                error=f"Input quality insufficient: {quality_reason}",
                model_used=model,
            )

        # Estimate variant count if not provided
        # Use scanner_text (original full text) for table row estimation
        if estimated_variants is None:
            estimated_variants = self._estimate_table_rows(scanner_text)
        paper_census = self._estimate_paper_census(
            scanner_text,
            paper.gene_symbol,
            table_row_hint=estimated_variants,
        )

        # Fast path: deterministic table parser for very large tables to avoid slow LLM calls
        deterministic_min_variants = (
            1 if self.tier_threshold <= 0 else DETERMINISTIC_PARSER_MIN_VARIANTS
        )
        markdown_table_variants: List[dict] = []
        if estimated_variants >= LARGE_TABLE_ROW_THRESHOLD:
            parsed_variants = self._parse_markdown_table_variants(
                scanner_text, paper.gene_symbol
            )
            short_circuit_variants, short_circuit_skips = (
                self._filter_table_candidates_for_current_study(
                    parsed_variants,
                    target_gene=paper.gene_symbol,
                    document_text=scanner_text,
                )
            )
            # Attribute observations before merging equal allele names. An
            # external catalogue can precede a current-study table for the same
            # variant. Its row must never displace that primary observation.
            short_circuit_variants = self._dedupe_table_variants(short_circuit_variants)
            markdown_table_variants = short_circuit_variants
            if short_circuit_skips:
                # The later hint filter audits rejected rows as well. Put the
                # eligible sightings first when retaining a copy for that path.
                markdown_table_variants = self._dedupe_table_variants(
                    [*short_circuit_variants, *parsed_variants]
                )
            if self._allow_deterministic_table_short_circuit(
                short_circuit_variants,
                paper_census,
                deterministic_min_variants,
            ):
                extracted_data = {
                    "paper_metadata": {
                        "pmid": paper.pmid,
                        "title": paper.title or "Unknown Title",
                        "first_author": (paper.authors or [None])[0],
                        "journal": paper.journal,
                        "publication_date": paper.publication_date,
                        "doi": paper.doi,
                        "pmc_id": paper.pmc_id,
                        "extraction_summary": f"Deterministic table parse of {len(short_circuit_variants)} variants",
                    },
                    "variants": short_circuit_variants,
                    "extraction_metadata": {
                        "total_variants_found": len(short_circuit_variants),
                        "extraction_confidence": "medium",
                        "study_summary": _deterministic_study_summary(
                            title=paper.title,
                            gene_symbol=paper.gene_symbol,
                            variants=short_circuit_variants,
                        ),
                        "compact_mode": True,
                        "notes": "Bypassed LLM using markdown table parser for large table",
                        "paper_census": paper_census,
                    },
                }
                if short_circuit_skips:
                    extracted_data["extraction_metadata"]["table_candidate_filter"] = {
                        "policy": "target_gene_current_study_v1",
                        "candidate_count": len(parsed_variants),
                        "eligible_count": len(short_circuit_variants),
                        "skipped": short_circuit_skips,
                    }
                # Ground the gene before returning. This path bypasses the
                # LLM entirely, so it also bypassed the only source-grounded
                # gene check in the pipeline (`_filter_by_gene`, reached far
                # below): a large two-gene table returned every row stamped with
                # the run's target gene. Already observed in production —
                # results/BMPR2/20260807_163246 PMID 29650961, 120 variants,
                # model_used="deterministic-table-parser".
                if paper.gene_symbol:
                    extracted_data = self._filter_by_gene(
                        extracted_data, paper.gene_symbol, scanner_text
                    )
                return ExtractionResult(
                    pmid=paper.pmid,
                    success=True,
                    extracted_data=extracted_data,
                    model_used="deterministic-table-parser",
                )

        grouped_count_repair_rows: List[dict] = []
        if not markdown_table_variants and re.search(
            r"number\s+of\s+(?:patients|carriers).{0,500}"
            r"(?:brs|lqt|phenotype|disease)\s*[+＋].{0,100}"
            r"(?:brs|lqt|phenotype|disease)\s*[-−–]",
            scanner_text,
            re.IGNORECASE | re.DOTALL,
        ):
            # Moderate tables are parsed only for the narrowly recognizable
            # grouped-count repair. Their identities are never additive.
            parsed_moderate_rows = self._dedupe_table_variants(
                self._parse_markdown_table_variants(scanner_text, paper.gene_symbol)
            )
            grouped_count_repair_rows = [
                variant
                for variant in parsed_moderate_rows
                if bool(
                    (variant.get("locator_extra") or {}).get("grouped_count_subheaders")
                )
            ]

        fixed_width_min_variants = (
            1
            if self.tier_threshold <= 0
            else min(DETERMINISTIC_PARSER_MIN_VARIANTS, 20)
        )
        fixed_width_variants = self._parse_fixed_width_table_variants(
            scanner_text, paper.gene_symbol
        )
        if fixed_width_variants:
            logger.info(
                "deterministic_fixed_width_parser_hit pmid=%s gene=%s variants=%d",
                paper.pmid,
                paper.gene_symbol,
                len(fixed_width_variants),
            )
        fixed_width_has_lqts_compendium = any(
            "deterministic LQTS compendium table parser"
            in (variant.get("additional_notes") or "")
            for variant in fixed_width_variants
        )
        vertical_variants = (
            []
            if fixed_width_has_lqts_compendium
            else self._parse_vertical_gene_table_variants(
                scanner_text, paper.gene_symbol
            )
        )
        deterministic_variants = list(fixed_width_variants)
        deterministic_keys = {
            (
                (variant.get("cdna_notation") or "").lower(),
                (variant.get("protein_notation") or "").lower(),
            )
            for variant in deterministic_variants
        }
        for variant in vertical_variants:
            key = (
                (variant.get("cdna_notation") or "").lower(),
                (variant.get("protein_notation") or "").lower(),
            )
            if key not in deterministic_keys:
                deterministic_variants.append(variant)
                deterministic_keys.add(key)

        deterministic_short_variants, deterministic_short_skips = (
            self._filter_table_candidates_for_current_study(
                deterministic_variants,
                target_gene=paper.gene_symbol,
                document_text=scanner_text,
            )
        )
        if self._allow_deterministic_table_short_circuit(
            deterministic_short_variants,
            paper_census,
            fixed_width_min_variants,
        ):
            extracted_data = {
                "paper_metadata": {
                    "pmid": paper.pmid,
                    "title": paper.title or "Unknown Title",
                    "first_author": (paper.authors or [None])[0],
                    "journal": paper.journal,
                    "publication_date": paper.publication_date,
                    "doi": paper.doi,
                    "pmc_id": paper.pmc_id,
                    "extraction_summary": f"Deterministic table parse of {len(deterministic_short_variants)} variants",
                },
                "variants": deterministic_short_variants,
                "extraction_metadata": {
                    "total_variants_found": len(deterministic_short_variants),
                    "extraction_confidence": "medium",
                    "study_summary": _deterministic_study_summary(
                        title=paper.title,
                        gene_symbol=paper.gene_symbol,
                        variants=deterministic_short_variants,
                    ),
                    "compact_mode": True,
                    "notes": "Bypassed LLM using deterministic parser for large PDF/vertical table",
                    "deterministic_parser_counts": {
                        "fixed_width": len(fixed_width_variants),
                        "vertical": len(vertical_variants),
                    },
                    "paper_census": paper_census,
                },
            }
            if deterministic_short_skips:
                extracted_data["extraction_metadata"]["table_candidate_filter"] = {
                    "policy": "target_gene_current_study_v1",
                    "candidate_count": len(deterministic_variants),
                    "eligible_count": len(deterministic_short_variants),
                    "skipped": deterministic_short_skips,
                }
            parser_model = (
                "deterministic-fixed-width-table-parser"
                if fixed_width_variants and not vertical_variants
                else "deterministic-table-layout-parser"
            )
            # Same grounding gap as the markdown large-table path above.
            if paper.gene_symbol:
                extracted_data = self._filter_by_gene(
                    extracted_data, paper.gene_symbol, scanner_text
                )
            return ExtractionResult(
                pmid=paper.pmid,
                success=True,
                extracted_data=extracted_data,
                model_used=parser_model,
            )

        # Router-first extraction: ask a cheap LLM to classify tables, then
        # parse them deterministically. Cuts ~10× tokens per typical paper
        # vs sending 60k chars of full text. Falls through to full-text Tier 3
        # below if the router finds no usable tables OR the router LLM fails.
        from pipeline.table_router import (
            ROUTER_OUTCOME_APPROVED_BELOW_THRESHOLD,
            ROUTER_OUTCOME_DISABLED,
            ROUTER_OUTCOME_SKIPPED,
            build_router_decision_metadata,
        )

        settings = get_settings()
        router_variants: List[dict] = []
        router_enabled = bool(settings.enable_table_router)
        if router_enabled and paper.gene_symbol and scanner_text:
            router_outcome = self._try_table_router(paper, scanner_text)
            if router_outcome is not None:
                routed_data = router_outcome.extracted_data or {}
                router_variants = routed_data.get("variants", []) or []
                router_short_variants, router_short_skips = (
                    self._filter_table_candidates_for_current_study(
                        router_variants,
                        target_gene=paper.gene_symbol,
                        document_text=scanner_text,
                    )
                )
                routed_data.setdefault("extraction_metadata", {})["paper_census"] = (
                    paper_census
                )
                if router_short_skips:
                    routed_data["extraction_metadata"]["table_candidate_filter"] = {
                        "policy": "target_gene_current_study_v1",
                        "candidate_count": len(router_variants),
                        "eligible_count": len(router_short_variants),
                        "skipped": router_short_skips,
                    }
                if len(router_short_variants) >= deterministic_min_variants:
                    routed_data["variants"] = router_short_variants
                    # The router applies its own caption/divider guards, but a
                    # table it routed with no gene column and no divider is
                    # still ungrounded; run the source check before returning.
                    if paper.gene_symbol:
                        router_outcome.extracted_data = self._filter_by_gene(
                            routed_data, paper.gene_symbol, scanner_text
                        )
                    return router_outcome
                logger.info(
                    "PMID %s - Router parsed only %d variants; continuing with "
                    "full-text extraction and using router output as merge hints",
                    paper.pmid,
                    len(router_variants),
                )
                # Router approved tables but its output was demoted to hints;
                # record that so "approved" never overstates what was used.
                if self._last_table_router_decision is not None:
                    self._last_table_router_decision["table_router_outcome"] = (
                        ROUTER_OUTCOME_APPROVED_BELOW_THRESHOLD
                    )
        else:
            # We reached the router step but did not run it. Record why, so a
            # flag-off or missing-gene run is distinguishable from a real
            # decline. (Papers that short-circuit earlier — no text, unusable
            # input, large-table deterministic parse — never reach this step and
            # carry no table_router_* fields at all.)
            self._record_table_router_decision(
                build_router_decision_metadata(
                    model=settings.get_table_router_model(),
                    outcome=(
                        ROUTER_OUTCOME_SKIPPED
                        if router_enabled
                        else ROUTER_OUTCOME_DISABLED
                    ),
                )
            )

        truncated_text = self._truncate_text_for_prompt(
            full_text, gene_symbol=paper.gene_symbol
        )

        # Pre-extract variants from tables BEFORE LLM call (provides hints to improve extraction)
        # Use scanner_text (original full text) so we see tables even if condensed
        pre_extracted_variants = self._extract_variants_from_tables(
            scanner_text, paper.gene_symbol
        )
        raw_table_hint_variants = (
            router_variants
            + deterministic_variants
            + markdown_table_variants
            + pre_extracted_variants
        )
        table_hint_variants, table_candidate_skips = (
            self._filter_table_candidates_for_current_study(
                raw_table_hint_variants,
                target_gene=paper.gene_symbol,
                document_text=scanner_text,
            )
        )
        grouped_count_repair_rows, grouped_repair_skips = (
            self._filter_table_candidates_for_current_study(
                grouped_count_repair_rows,
                target_gene=paper.gene_symbol,
                document_text=scanner_text,
            )
        )
        if grouped_repair_skips:
            table_candidate_skips.extend(grouped_repair_skips)
        if table_candidate_skips:
            logger.warning(
                "PMID %s - Excluded %d/%d table candidates from hints and "
                "additive merge because source attribution was not current-study safe",
                paper.pmid,
                len(table_candidate_skips),
                len(raw_table_hint_variants),
            )
        table_hints = self._format_table_hints(table_hint_variants)
        if table_hint_variants:
            logger.info(
                f"PMID {paper.pmid} - Pre-extracted {len(table_hint_variants)} variants from tables as LLM hints"
            )
            print(f"Pre-extracted {len(table_hint_variants)} variant hints from tables")

        # Run comprehensive variant scanner on ORIGINAL full text (catches narrative mentions + tables)
        # Uses scanner_text to bypass condensation and see all content
        scanner_result = scan_document_for_variants(
            scanner_text,
            gene_symbol=paper.gene_symbol or "UNKNOWN",
            source=f"PMID_{paper.pmid}",
            audit_dir=Path(self.fulltext_dir) / "variant_scan_audit"
            if self.fulltext_dir
            else None,
        )
        scanner_variant_count = len(scanner_result.variants)
        paper_census = self._estimate_paper_census(
            scanner_text,
            paper.gene_symbol,
            table_row_hint=estimated_variants,
            scanner_variant_count=scanner_variant_count,
            table_hint_variant_count=len(table_hint_variants),
        )
        paper_census["scanner_status"] = scanner_result.to_metadata()["status"]
        scanner_merge_enabled = (
            scanner_variant_count <= SCANNER_REGEX_MERGE_MAX_VARIANTS
        )
        if scanner_variant_count and not scanner_merge_enabled:
            logger.warning(
                "PMID %s - Skipping additive scanner merge for %d candidates; "
                "candidate count exceeds safety cap %d",
                paper.pmid,
                scanner_variant_count,
                SCANNER_REGEX_MERGE_MAX_VARIANTS,
            )
            print(
                f"Variant scanner found {scanner_variant_count} potential variants; "
                "keeping bounded hints but skipping additive merge due safety cap"
            )
        scanner_hints = scanner_result.get_hints_for_prompt(max_hints=SCANNER_MAX_HINTS)

        if scanner_variant_count:
            logger.info(
                f"PMID {paper.pmid} - Variant scanner found {scanner_variant_count} candidates"
            )
            if scanner_merge_enabled:
                print(
                    f"Variant scanner found {scanner_variant_count} potential variants in text"
                )

        # Combine all hints (table + scanner)
        all_hints = table_hints + scanner_hints

        # Use compact mode for high-variant papers to avoid output truncation
        use_compact = estimated_variants >= HIGH_VARIANT_THRESHOLD
        if use_compact:
            logger.info(
                f"PMID {paper.pmid} - Using COMPACT extraction mode ({estimated_variants} estimated variants)"
            )
            print(
                f"High-variant paper detected ({estimated_variants}+ rows) - using compact extraction mode"
            )
            system_prompt = COMPACT_EXTRACTION_SYSTEM_PROMPT
            prompt = COMPACT_EXTRACTION_USER_PROMPT.format(
                gene_symbol=paper.gene_symbol or "UNKNOWN",
                title=paper.title or "Unknown Title",
                full_text=truncated_text + all_hints,
                pmid=paper.pmid,
                estimated_variants=estimated_variants,
            )
        else:
            system_prompt = EXTRACTION_SYSTEM_PROMPT
            prompt = EXTRACTION_USER_PROMPT.format(
                gene_symbol=paper.gene_symbol or "UNKNOWN",
                title=paper.title or "Unknown Title",
                full_text=truncated_text + all_hints,
                pmid=paper.pmid,
            )

        try:
            # Use the new method that tracks truncation status
            extracted_data, was_truncated, raw_text = self.call_llm_json_with_status(
                prompt, system_message=system_prompt
            )
            extracted_data = _normalize_llm_extraction_shape(extracted_data)
            # Record the mode the pipeline actually used. A continuation runs
            # under its own CONTINUATION_SYSTEM_PROMPT, and trusting the model to
            # echo ``compact_mode`` back is exactly the field a truncated
            # response drops — which is when continuation runs.
            extracted_data.setdefault("extraction_metadata", {})["compact_mode"] = (
                use_compact
            )
            paper_metadata = extracted_data["paper_metadata"]
            # The pipeline's PMID is authoritative. The schema no longer
            # interpolates it (the system prompt is byte-stable for caching),
            # so a model echo of the schema placeholder must never survive.
            if paper.pmid:
                paper_metadata["pmid"] = paper.pmid
            if paper.title:
                paper_metadata.setdefault("title", paper.title)
            if paper.gene_symbol:
                paper_metadata.setdefault("gene_symbol", paper.gene_symbol)

            if table_candidate_skips:
                extracted_data.setdefault("extraction_metadata", {})[
                    "table_candidate_filter"
                ] = {
                    "policy": "target_gene_current_study_v1",
                    "candidate_count": len(raw_table_hint_variants),
                    "eligible_count": len(table_hint_variants),
                    "skipped": table_candidate_skips,
                }

            # Normalize stop codon notation
            extracted_data = self._normalize_stop_codon_notation(extracted_data)
            extracted_data.setdefault("extraction_metadata", {})["paper_census"] = (
                paper_census
            )
            # Populate penetrance data from patient counts
            extracted_data = self._populate_penetrance_from_patient_count(
                extracted_data
            )

            # Check if we need continuation extraction
            variants = extracted_data.get("variants", [])
            expected_count = extracted_data.get("extraction_metadata", {}).get(
                "total_variants_found", len(variants)
            )

            if was_truncated and len(variants) < expected_count:
                extracted_data = self._attempt_continuation(
                    paper, extracted_data, full_text
                )
                # Normalize again after continuation
                extracted_data = self._normalize_stop_codon_notation(extracted_data)
                extracted_data = self._populate_penetrance_from_patient_count(
                    extracted_data
                )

            # Merge pre-extracted table variants to catch any the LLM missed.
            # Above the normal cap, keep a bounded deterministic overflow path
            # instead of dropping the entire table safety-net.
            if table_hint_variants:
                extracted_data = self._merge_table_variants_with_overflow_qc(
                    extracted_data,
                    table_hint_variants,
                    paper.pmid,
                    target_gene=paper.gene_symbol,
                    document_text=scanner_text,
                )

            # NEW: Merge scanner-found variants (catches narrative mentions the LLM missed)
            if scanner_result.variants and scanner_merge_enabled:
                extracted_data = merge_scanner_results(
                    extracted_data,
                    scanner_result,
                    paper.gene_symbol or "UNKNOWN",
                    min_confidence=SCANNER_MERGE_MIN_CONFIDENCE,
                    document_text=scanner_text,
                )
            elif scanner_result.variants:
                metadata = extracted_data.setdefault("extraction_metadata", {})
                metadata["scanner_merge_skipped"] = {
                    "candidate_count": scanner_variant_count,
                    "safety_cap": SCANNER_REGEX_MERGE_MAX_VARIANTS,
                    "reason": "candidate_count_exceeds_safety_cap",
                }

            extracted_data = self._suppress_repeated_study_wide_counts(extracted_data)
            extracted_data = self._suppress_repeated_study_wide_context_fields(
                extracted_data
            )

            # Filter variants to only keep those matching the target gene
            if paper.gene_symbol:
                extracted_data = self._filter_by_gene(
                    extracted_data, paper.gene_symbol, scanner_text
                )
                # Filter out extraction artifacts (p.XXX, invalid positions, etc.)
                extracted_data = self._filter_extraction_artifacts(
                    extracted_data, paper.gene_symbol
                )

            stripped_sources = strip_model_code_owned_phenotype_sources(extracted_data)
            if stripped_sources:
                extracted_data.setdefault("extraction_metadata", {})[
                    "model_code_owned_phenotype_sources_stripped"
                ] = stripped_sources

            extracted_data = self._maybe_adjudicate_extraction(
                paper=paper,
                primary_model=model,
                extracted_data=extracted_data,
                source_text=scanner_text,
                estimated_variants=estimated_variants,
                scanner_variant_count=scanner_variant_count,
                paper_census=paper_census,
            )
            grouped_count_rows = grouped_count_repair_rows + [
                variant
                for variant in table_hint_variants
                if bool(
                    (variant.get("locator_extra") or {}).get("grouped_count_subheaders")
                )
            ]
            if grouped_count_rows:
                # The model verifier can repeat the same colspan-flattening
                # mistake that deterministic parsing repaired. Repair only a
                # uniquely matching surviving identity; never add a row after
                # gene/artifact filters or replace the verifier decision.
                extracted_data = self._merge_table_variants(
                    extracted_data,
                    self._dedupe_table_variants(grouped_count_rows),
                    allow_new_variants=False,
                    repair_grouped_counts=True,
                )
            extracted_data = self._suppress_repeated_study_wide_counts(extracted_data)
            extracted_data = self._suppress_repeated_study_wide_context_fields(
                extracted_data
            )

            extracted_data.setdefault("extraction_metadata", {})["variant_scan"] = (
                scanner_result.to_metadata()
            )

            num_variants = len(extracted_data.get("variants", []))
            logger.info(
                f"PMID {paper.pmid} - Extraction with {model} successful. Found {num_variants} variants."
            )
            return ExtractionResult(
                pmid=paper.pmid,
                success=True,
                extracted_data=extracted_data,
                model_used=self._result_model_label(model, extracted_data),
            )
        except json.JSONDecodeError as e:
            logger.error(f"PMID {paper.pmid} - JSON parsing error with {model}: {e}")
            return ExtractionResult(
                pmid=paper.pmid,
                success=False,
                error=f"JSON error: {e}",
                model_used=model,
            )
        except Exception as e:
            logger.error(f"PMID {paper.pmid} - Extraction failed with {model}: {e}")
            return ExtractionResult(
                pmid=paper.pmid,
                success=False,
                error=f"Extraction error: {e}",
                model_used=model,
            )

    def extract(self, paper: Paper) -> ExtractionResult:
        """Extract one paper inside a PMID-scoped LLM/decision trace.

        The attempt ledger spans the whole model-fallback loop, so the emitted
        ``paper_extraction_selection`` event names the exact trace id that
        produced the stored extraction and lists the ones that did not. Without
        it a curator faced up to ~16 identically-scoped ``llm_call`` records
        (``@llm_retry`` attempts, an empty-content retry, a JSON repair whose
        output can become the accepted data) with no way to tell them apart.
        """
        with (
            llm_trace_scope(
                gene=paper.gene_symbol,
                pmid=paper.pmid,
                stage="paper_variant_extraction",
                component=self.__class__.__name__,
            ),
            llm_attempt_ledger(),
        ):
            self._candidate_trace_ids = {}
            try:
                result = self._extract_with_model_fallback(paper)
                if result.success and result.extracted_data:
                    result.extracted_data = _guard_penetrance_claims(
                        result.extracted_data,
                        paper.full_text or "",
                    )
                # Finalize only AFTER the winner is chosen. The fallback loop can
                # run model B successfully and still keep model A's higher-yield
                # result; without this, B's call (the last one to parse) was
                # reported as accepted and A's was never marked discarded.
                finalize_attempt_selection(
                    self._candidate_trace_ids.get(id(result), [])
                )
                extracted = result.extracted_data or {}
                record_trace_event(
                    "paper_extraction_selection",
                    {
                        "success": result.success,
                        "configured_models_in_order": list(self.models),
                        "selected_model": result.model_used,
                        "variant_count": len(extracted.get("variants") or []),
                        "error": result.error,
                        "selection_policy": (
                            "Try configured models in order; continue after a "
                            "failure or when variant yield is below the adaptive "
                            "threshold, and retain the highest-yield successful "
                            "extraction. accepted_response_trace_ids names the "
                            "call(s) that produced the RETAINED result, which is "
                            "not necessarily the last call made."
                        ),
                        **attempt_link_summary(),
                    },
                )
                return result
            finally:
                self._candidate_trace_ids = {}

    def _attempt_extraction_traced(
        self, paper: Paper, model: str, **kwargs
    ) -> ExtractionResult:
        """One model attempt, remembering which provider calls it produced.

        The association is by ``id(result)`` because the fallback loop compares
        and returns whole ``ExtractionResult`` objects; the winner is identified
        by object identity, so that is the correct key.
        """
        mark = ledger_mark()
        result = self._attempt_extraction(paper, model, **kwargs)
        trace_ids = ledger_trace_ids_since(mark)
        if getattr(self, "_candidate_trace_ids", None) is None:
            self._candidate_trace_ids = {}
        self._candidate_trace_ids[id(result)] = trace_ids
        return result

    def _extract_with_model_fallback(self, paper: Paper) -> ExtractionResult:
        """
        Extract structured variant data from a paper using a tiered model approach.
        """
        if not self.models:
            return ExtractionResult(
                pmid=paper.pmid,
                success=False,
                error="No models configured for extraction",
            )

        best_successful_result: Optional[ExtractionResult] = None
        best_successful_count = -1
        prepared_full_text = self._prepare_full_text(paper)
        # Keep original full text for scanner (bypasses condensation)
        scanner_full_text = paper.full_text if paper.full_text else prepared_full_text

        # Circuit breaker: Check input quality BEFORE attempting any model
        # This prevents wasting LLM calls on garbage/unusable input
        is_usable, quality_reason = self._assess_input_quality(
            prepared_full_text, paper.gene_symbol
        )
        if not is_usable:
            logger.warning(
                f"PMID {paper.pmid} - Circuit breaker triggered: {quality_reason}"
            )
            print(f"⚡ PMID {paper.pmid}: SKIPPED (circuit breaker) - {quality_reason}")
            return ExtractionResult(
                pmid=paper.pmid,
                success=False,
                error=f"SKIPPED: {quality_reason}",
                model_used=None,
            )

        table_row_count = self._estimate_table_rows(scanner_full_text)
        # A large clinical table can enumerate patients rather than variants.
        # Using every markdown row as a variant estimate forced those papers
        # into compact catalogue mode and explicitly deprioritized the clinical
        # detail the table exists to provide.  The deterministic parser already
        # distinguishes variant-bearing rows, so use its deduplicated yield for
        # model mode and fallback thresholds while retaining the raw row count
        # only as an observability signal.
        table_variant_hint = len(
            self._dedupe_table_variants(
                self._parse_markdown_table_variants(
                    scanner_full_text, paper.gene_symbol
                )
            )
        )

        # If we detect a large table, raise the bar so we try the next (stronger) model
        adaptive_threshold = self.tier_threshold
        if table_variant_hint >= ADAPTIVE_TABLE_THRESHOLD:
            table_based_threshold = min(50, max(5, table_variant_hint // 3))
            adaptive_threshold = max(self.tier_threshold, table_based_threshold)
            logger.info(
                f"PMID {paper.pmid} - Detected {table_row_count} table-like rows "
                f"including {table_variant_hint} parsed variant rows; "
                f"using adaptive variant threshold {adaptive_threshold}"
            )

        for idx, model in enumerate(self.models):
            result = self._attempt_extraction_traced(
                paper,
                model,
                prepared_full_text=prepared_full_text,
                estimated_variants=table_variant_hint,
            )

            if not result.success:
                if idx + 1 < len(self.models):
                    logger.info(
                        f"PMID {paper.pmid} - Extraction with {model} failed ({result.error}). Trying next model."
                    )
                    continue
                # If we have a previous successful result, return it instead of the failure
                if best_successful_result is not None:
                    logger.info(
                        f"PMID {paper.pmid} - Later model failed, falling back to previous successful result "
                        f"from {best_successful_result.model_used}."
                    )
                    return best_successful_result
                return result

            extracted_data = result.extracted_data or {}
            variants = extracted_data.get("variants", [])
            num_variants = len(variants) if isinstance(variants, list) else 0
            if num_variants > best_successful_count:
                best_successful_result = result
                best_successful_count = num_variants
            threshold = adaptive_threshold
            if num_variants < threshold and idx + 1 < len(self.models):
                next_model = self.models[idx + 1]
                logger.info(
                    f"PMID {paper.pmid} - Found {num_variants} variants with {model} "
                    f"(threshold: {threshold}). Retrying with {next_model}."
                )
                continue

            if best_successful_result is not result:
                logger.info(
                    f"PMID {paper.pmid} - Keeping prior extraction from "
                    f"{best_successful_result.model_used} with {best_successful_count} variants; "
                    f"{model} found {num_variants}."
                )
                return best_successful_result
            return result

        # If we looped through all models and have a successful result, return it
        if best_successful_result is not None:
            return best_successful_result

        return ExtractionResult(
            pmid=paper.pmid, success=False, error="Extraction failed with all models"
        )
