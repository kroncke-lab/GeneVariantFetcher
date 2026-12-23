"""
Pedigree Extractor Module

Uses vision-capable LLMs to transcribe the people in a paper's pedigree
figures, then decides in code which of them may be counted.

Pedigree figures are where a paper most often shows a genotype-positive
relative who was examined and is unaffected. The model only transcribes what is
drawn and printed: each person's symbol, the genotype evidence printed next to
them, and the figure's own legend. Code then applies the counting rules:

* only a person with their own genotype evidence that shows the variant is a
  carrier; untested relatives, non-carriers, and obligate, inferred or presumed
  carriers count for nothing, whether a printed label or the legend says so;
* a carrier is affected or unaffected only when the figure's legend (a key in
  the image, or the caption) gives that status to that person's own symbol;
  with no usable legend, a symbol the legend does not describe, or a legend
  that describes it two ways, the status is uncertain, never guessed from fill
  conventions.

The read runs from the figure recovery layer
(``scripts/extract_figure_variants.py --pedigrees``), behind the
``EXTRACT_PEDIGREES`` setting. Which variant a pedigree belongs to, and whether
its counts may be adopted or trusted, is decided downstream: there by binding
to variants the paper's text or tables already carry, and in
``pipeline.count_repair`` by a corroboration audit against non-figure text.
"""

import base64
import json
import logging
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import requests

from config.settings import get_settings
from harvesting.figure_text_extractor import (
    normalize_responses_usage,
    responses_incomplete_reason,
)
from utils.llm_trace import (
    OUTCOME_DISCARDED,
    OUTCOME_ERROR,
    OUTCOME_PARSE_FAILED,
    OUTCOME_PARSED,
    attempt_link_summary,
    capture_llm_call,
    last_llm_trace,
    llm_attempt_ledger,
    llm_trace_scope,
    note_llm_attempt,
    note_llm_outcome,
    record_trace_event,
)
from utils.llm_utils import (
    azure_connection_for_model,
    azure_responses_api_url,
    build_reasoning_effort_kwargs,
    build_responses_reasoning_param,
    litellm_completion,
    parse_llm_json_response,
)
from utils.redact import redact_exception, redact_sensitive_text
from utils.vision_image import (
    TransientVisionAPIError,
    extract_retry_after_header,
    image_to_data_url,
    is_retryable_vision_http_status,
    run_bounded_vision_request,
)

logger = logging.getLogger(__name__)


# Models that use the Azure AI Foundry Responses API rather than chat
# completions. gpt-5 family deployments (gpt-5, gpt-5-codex, gpt-5.3-codex-1)
# return "operation unsupported" on /chat/completions and must be called via
# /openai/v1/responses.
_RESPONSES_API_PREFIXES = (
    "gpt-5",
    "azure_ai/gpt-5",
    "gpt-6-astra",
    "azure_ai/gpt-6-astra",
)


def _uses_responses_api(model: str) -> bool:
    name = model.lower()
    return any(name.startswith(p) for p in _RESPONSES_API_PREFIXES)


def _strip_provider_prefix(model: str) -> str:
    """Drop a 'azure_ai/' prefix to get the bare deployment name."""
    if model.startswith("azure_ai/"):
        return model[len("azure_ai/") :]
    return model


def _call_azure_responses_api_vision(
    *,
    deployment: str,
    prompt: str,
    image_data_url: str,
    max_output_tokens: int,
    status_out: Optional[Dict[str, Optional[str]]] = None,
    attempt_role: str = "pedigree_extract",
) -> Optional[Dict]:
    """Call Azure AI Foundry Responses API with a single image input.

    Uses the api-version=v1 route since Azure-hosted gpt-5 deployments only
    accept that version for the Responses API. Returns the parsed JSON the
    model emitted, or None on transport / non-200 / incomplete / parse errors.
    When ``status_out`` is supplied, records ``status`` and ``error`` so
    callers can distinguish transport timeouts, output truncations, empty
    replies and JSON parse errors.
    """

    def _set_status(status: str, error: Optional[str] = None) -> None:
        if status_out is not None:
            status_out["status"] = status
            status_out["error"] = error

    base, key = azure_connection_for_model(deployment)
    if not base or not key:
        msg = "Responses API call requires AZURE_AI_API_BASE and AZURE_AI_API_KEY"
        logger.error(msg)
        _set_status("call_failed", msg)
        return None

    url = azure_responses_api_url(base)
    body = {
        "model": deployment,
        "input": [
            {
                "role": "user",
                "content": [
                    {"type": "input_text", "text": prompt},
                    {"type": "input_image", "image_url": image_data_url},
                ],
            }
        ],
        "max_output_tokens": max_output_tokens,
        **build_responses_reasoning_param(
            deployment, get_settings().vision_reasoning_effort
        ),
    }

    def send_request() -> dict:
        response = requests.post(
            url,
            headers={"api-key": key, "Content-Type": "application/json"},
            json=body,
            timeout=120,
        )
        if response.status_code != 200:
            msg = redact_sensitive_text(
                f"Responses API returned {response.status_code}: {response.text[:300]}"
            )
            if is_retryable_vision_http_status(response.status_code):
                raise TransientVisionAPIError(
                    msg,
                    status_code=response.status_code,
                    retry_after=extract_retry_after_header(response),
                )
            raise RuntimeError(msg)
        try:
            payload = response.json()
        except json.JSONDecodeError as exc:
            raise RuntimeError(
                redact_sensitive_text(
                    f"Responses API returned invalid JSON: {response.text[:300]}"
                )
            ) from exc
        # Aliased before capture so the trace's usage carries the counter
        # names cost tooling sums (input_tokens alone summed as zero).
        return normalize_responses_usage(payload)

    def _attempt() -> dict:
        captured, _trace = capture_llm_call(
            provider="azure_openai_responses_http",
            requested_model=deployment,
            resolved_model=deployment,
            request={"endpoint": redact_sensitive_text(url), "body": body},
            call=send_request,
        )
        return captured

    try:
        data = run_bounded_vision_request(
            _attempt,
            attempt_role=attempt_role,
            model=deployment,
        )
    except (requests.RequestException, RuntimeError) as e:
        safe_err = redact_exception(e)
        logger.error("Responses API request failed: %s", safe_err)
        _set_status("call_failed", safe_err)
        return None

    incomplete = responses_incomplete_reason(data)
    if incomplete:
        logger.warning(
            "Responses API pedigree read stopped early (incomplete=%s)", incomplete
        )
        _set_status("truncated_response", f"truncated:{incomplete}")
        return None

    # The Responses API returns an "output" array. Find the first output_text
    # block inside the first message-shaped item.
    text_payload: Optional[str] = None
    for item in data.get("output", []) or []:
        if item.get("type") == "message":
            for content in item.get("content", []) or []:
                if content.get("type") == "output_text":
                    text_payload = content.get("text")
                    break
        if text_payload:
            break

    if text_payload is None:
        logger.warning(
            f"Responses API returned no output_text; keys={list(data.keys())}"
        )
        _set_status("empty_output", "empty_output")
        return None

    try:
        parsed = parse_llm_json_response(text_payload)
    except (json.JSONDecodeError, ValueError) as e:
        safe_err = redact_exception(e)
        logger.error("Responses API pedigree JSON parse failed: %s", safe_err)
        _set_status("unparseable_response", safe_err)
        return None
    _set_status("parsed", None)
    return parsed


# The model transcribes; it does not count and it does not interpret symbols
# from convention. Every rule that turns this transcription into a count lives
# in code below, so a curator can audit the decision against the roster.
PEDIGREE_EXTRACTION_PROMPT = """\
You are reading one figure from a biomedical article about the {gene} gene. \
The figure's printed caption is reproduced between the markers below; it may \
be missing or describe only part of the image.

<<<CAPTION
{caption}
CAPTION>>>

If the image contains one or more family pedigrees, transcribe every person in \
every pedigree. Do not count people and do not summarize; list them.

Symbol meanings must come from THIS figure's own legend: a key drawn in the \
image, or the caption above. Never apply a textbook convention (filled = \
affected, open = unaffected, half-filled = carrier) that the legend does not \
state.

1. "legend": copy the legend text exactly as printed. "source" is "caption" \
when the legend is in the caption above, "image" when it is drawn in the \
figure, and "none" when the figure has no legend. List each symbol the legend \
defines with exactly one category: affected, unaffected, phenotype_unknown, \
carrier, non_carrier, obligate_carrier, not_tested, deceased, proband, other.
2. "pedigrees": one object per family. "family_label" is the family or kindred \
name as printed (null if none); "panel" is the panel letter (null if none); \
"variant_labels" lists every {gene} variant printed in or above that pedigree, \
copied exactly (e.g. "G604S", "c.1810G>A"); [] if none is printed.
3. "individuals": one object per person symbol, including people with no \
annotations.
   - "id": the printed identifier (e.g. "II-3"); if none is printed, the \
generation numeral and left-to-right position (e.g. "II-3").
   - "symbol": the symbol as drawn (e.g. "filled square", "open circle with \
central dot").
   - "status": "affected" or "unaffected" only when the legend defines this \
person's symbol that way; otherwise "unknown". With no legend, every status \
is "unknown".
   - "genotype_evidence": the genotype text printed next to this person, \
exactly as shown (e.g. "+/-", "M/N", "G604S/+", "WT"), or the genotype marker \
drawn on the symbol; null when nothing about this person's genotype is shown.
   - "genotype_source": "printed_label" for printed genotype text, \
"symbol_marker" for a drawn marker that the legend defines, null when there \
is no genotype evidence.
   - "genotype": "carrier" only when this person's own genotype evidence, read \
with the legend, shows that they carry the variant; "non_carrier" when it \
shows that they do not; otherwise "untested_or_unknown". A person with no \
genotype evidence is never "carrier", whatever their symbol. An obligate or \
inferred carrier who was not tested is "untested_or_unknown".
   - "is_proband", "is_deceased": true or false.

Return JSON only, with no commentary and no markdown fences:
{{"legend": {{"source": "caption", "text": "...", "entries": [{{"symbol": "...", \
"meaning": "...", "category": "affected"}}]}}, "pedigrees": [{{"family_label": \
"...", "panel": null, "variant_labels": ["..."], "individuals": [{{"id": "II-3", \
"symbol": "...", "status": "unknown", "genotype_evidence": null, \
"genotype_source": null, "genotype": "untested_or_unknown", "is_proband": false, \
"is_deceased": false}}]}}]}}
If the image contains no pedigree, return {{"legend": {{"source": "none", \
"text": "", "entries": []}}, "pedigrees": []}}."""

#: Categories a legend entry may define; anything else is recorded as "other".
LEGEND_CATEGORIES = frozenset(
    {
        "affected",
        "unaffected",
        "phenotype_unknown",
        "carrier",
        "non_carrier",
        "obligate_carrier",
        "not_tested",
        "deceased",
        "proband",
        "other",
    }
)
#: Where a legend may be printed. "none" (or anything else) means no legend.
LEGEND_SOURCES = frozenset({"caption", "image"})
#: The statuses a carrier may be counted under once the legend defines them.
STATUS_CATEGORIES = ("affected", "unaffected")

#: Printed genotype labels that say the person does not carry the variant, was
#: not tested, or has an unknown genotype. Compared after case folding, removing
#: whitespace, and mapping every dash or minus sign to "-". "+/+" is absent on
#: purpose: papers use "+" for both the variant and the wild-type allele, so only
#: the legend can say which.
NEGATIVE_GENOTYPE_LABELS = frozenset(
    {
        "-",
        "--",
        "-/-",
        "wt",
        "wt/wt",
        "n/n",
        "n",
        "neg",
        "negative",
        "normal",
        "noncarrier",
        "non-carrier",
        "nt",
        "n.t.",
        "nottested",
        "untested",
        "na",
        "n/a",
        "?",
        "unknown",
    }
)
_DASHES_RE = re.compile("[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]")
_WS_RE = re.compile(r"\s+")
_MAX_TEXT_CHARS = 1000
#: Words marking a carrier that was inferred rather than genotyped. A legend
#: marker that also covers such people ("genotyped or obligate carrier") cannot
#: tell a tested relative from an untested one, so it defines no carrier, and a
#: printed label that says so ("presumed carrier", "not genotyped") is not
#: genotype evidence.
_NOT_GENOTYPED_RE = re.compile(
    r"obligate|inferred|presumed|assumed|putative|probable|suspected|deduced|"
    r"un-?tested|not[\s-]*tested|un-?genotyped|not[\s-]*genotyped",
    re.IGNORECASE,
)
#: Legend categories that say a person was not shown to carry the variant.
_NOT_GENOTYPE_POSITIVE_CATEGORIES = frozenset(
    {"non_carrier", "obligate_carrier", "not_tested"}
)
#: Legend categories describing a phenotype, as opposed to genotype or other
#: annotations; two of them defining one symbol differently leave it uncertain.
_PHENOTYPE_CATEGORIES = frozenset({"affected", "unaffected", "phenotype_unknown"})
#: Words naming a pedigree symbol's shape. The words before the first of them
#: describe how the symbol is filled ("filled", "open", "half-filled", "grey");
#: markers drawn on it ("with central dot", "with slash") follow it.
_SHAPE_WORDS = frozenset(
    {
        "square",
        "squares",
        "circle",
        "circles",
        "diamond",
        "diamonds",
        "triangle",
        "triangles",
        "rhombus",
        "symbol",
        "symbols",
        "shape",
        "shapes",
    }
)
#: Words that describe nothing about a symbol's fill.
_FILL_FILLER_WORDS = frozenset(
    {
        "a",
        "an",
        "the",
        "and",
        "or",
        "of",
        "in",
        "with",
        "male",
        "males",
        "female",
        "females",
        "individual",
        "individuals",
        "person",
        "persons",
        "people",
    }
)
_NOT_FILL_WORDS = _SHAPE_WORDS | _FILL_FILLER_WORDS
#: Words for the same fill, so a legend's "solid symbols" describes a person's
#: "filled square". Shades ("grey", "shaded", "hatched") stay distinct fills.
_FILL_SYNONYMS = {
    "solid": "filled",
    "black": "filled",
    "blackened": "filled",
    "darkened": "filled",
    "unfilled": "open",
    "empty": "open",
    "white": "open",
    "clear": "open",
    "hollow": "open",
    "blank": "open",
}
#: Glyphs a legend or transcription may use for a whole symbol.
_SYMBOL_GLYPHS = {
    "■": " filled ",
    "●": " filled ",
    "▲": " filled ",
    "◆": " filled ",
    "□": " open ",
    "○": " open ",
    "△": " open ",
    "◇": " open ",
}
_QUESTION_MARK_RE = re.compile(r"\?|question[\s-]*mark", re.IGNORECASE)


def _clean_text(value: Any, limit: int = _MAX_TEXT_CHARS) -> Optional[str]:
    """A stripped, length-bounded string, or None for empty/missing values."""
    if value is None or isinstance(value, (dict, list)):
        return None
    text = _WS_RE.sub(" ", str(value)).strip()
    return text[:limit] or None


def _token(value: Any) -> str:
    """Lower-case category token: "Non-carrier" -> "non_carrier"."""
    text = _clean_text(value) or ""
    return re.sub(r"[\s-]+", "_", text.lower())


def _fold(text: str) -> str:
    """Case- and dash-insensitive form used to find legend text in a caption."""
    return _WS_RE.sub(" ", _DASHES_RE.sub("-", text.casefold())).strip()


def _genotype_label_key(text: str) -> str:
    return _WS_RE.sub("", _DASHES_RE.sub("-", text.casefold()))


def normalize_legend(raw: Any, caption: Optional[str]) -> Dict[str, Any]:
    """Record the legend the model transcribed and decide whether statuses may rest on it.

    A legend is *captured* when the model located it in the image or in the
    caption and listed what its symbols mean. A legend the model says is in the
    caption must actually be there: the caption is code-read text, so a
    paraphrase or an invented key is caught rather than trusted.
    """
    raw = raw if isinstance(raw, dict) else {}
    source = _token(raw.get("source")) or "none"
    text = _clean_text(raw.get("text")) or ""
    entries: List[Dict[str, Any]] = []
    for entry in raw.get("entries") or []:
        if not isinstance(entry, dict):
            continue
        category = _token(entry.get("category"))
        entries.append(
            {
                "symbol": _clean_text(entry.get("symbol"), 200),
                "meaning": _clean_text(entry.get("meaning"), 200),
                "category": category if category in LEGEND_CATEGORIES else "other",
            }
        )

    reason: Optional[str] = None
    if source not in LEGEND_SOURCES or not entries:
        reason = "no_legend"
    elif source == "caption" and not (
        text and caption and _fold(text) in _fold(caption)
    ):
        reason = "legend_not_found_in_caption"
    captured = reason is None
    categories = {entry["category"] for entry in entries} if captured else set()
    carrier_marker_defined = captured and any(
        entry["category"] == "carrier"
        and not _NOT_GENOTYPED_RE.search(
            f"{entry['symbol'] or ''} {entry['meaning'] or ''}"
        )
        for entry in entries
    )
    return {
        "source": source,
        "text": text,
        "entries": entries,
        "captured": captured,
        "uncaptured_reason": reason,
        "status_categories": [c for c in STATUS_CATEGORIES if c in categories],
        "carrier_marker_defined": carrier_marker_defined,
    }


def _legend_says_not_genotyped(label_key: str, legend: Dict[str, Any]) -> bool:
    """Whether the legend defines this printed label as untested, inferred or negative."""
    return any(
        _genotype_label_key(entry.get("symbol") or "") == label_key
        and (
            entry.get("category") in _NOT_GENOTYPE_POSITIVE_CATEGORIES
            or _NOT_GENOTYPED_RE.search(
                f"{entry.get('symbol') or ''} {entry.get('meaning') or ''}"
            )
        )
        for entry in legend.get("entries") or []
    )


def _carrier_call(person: Dict[str, Any], legend: Dict[str, Any]) -> Tuple[bool, str]:
    """Whether this person is genotype-positive, and the reason in plain words."""
    genotype = _token(person.get("genotype"))
    evidence = _clean_text(person.get("genotype_evidence"), 200)
    source = _token(person.get("genotype_source"))
    if genotype != "carrier":
        return False, f"genotype {genotype or 'not reported'}"
    if not evidence:
        return False, "no genotype evidence shown for this person"
    key = _genotype_label_key(evidence)
    if key in NEGATIVE_GENOTYPE_LABELS or _NOT_GENOTYPED_RE.search(evidence):
        return False, "genotype evidence is negative, untested or inferred"
    if _legend_says_not_genotyped(key, legend):
        return False, "the legend defines this label as untested, inferred or negative"
    if source == "printed_label":
        return True, "printed genotype label"
    if legend["carrier_marker_defined"]:
        return True, "genotype marker the legend defines as carrier"
    return False, "genotype marker without a legend definition"


def _fill_words(symbol: Any) -> frozenset:
    """The words describing how a symbol is filled, without its shape or markers.

    "filled square with diagonal line" -> {"filled"}; "half-filled circle" ->
    {"half", "filled"}; a legend's "Solid symbols" -> {"filled"}. A description
    that names no shape is read whole ("open", "circle, open" -> {"open"}).
    """
    text = _clean_text(symbol, 200) or ""
    for glyph, words in _SYMBOL_GLYPHS.items():
        text = text.replace(glyph, words)
    words = re.findall(r"[a-z0-9]+", _fold(text))
    shape_at = next(
        (index for index, word in enumerate(words) if word in _SHAPE_WORDS), None
    )
    if shape_at:
        words = words[:shape_at]
    return frozenset(
        _FILL_SYNONYMS.get(word, word) for word in words if word not in _NOT_FILL_WORDS
    )


def _status_call(person: Dict[str, Any], legend: Dict[str, Any]) -> str:
    """The status the legend gives this person's own symbol, else "uncertain".

    The reported status stands only when the words describing the person's
    fill equal those of the legend's phenotype entries for exactly that status.
    A symbol no phenotype entry describes, one that two entries define
    differently, a status that disagrees with the legend's for the symbol, and
    a symbol carrying a question mark all stay uncertain.
    """
    status = _token(person.get("status"))
    symbol = person.get("symbol")
    if status not in legend["status_categories"] or _QUESTION_MARK_RE.search(
        str(symbol or "")
    ):
        return "uncertain"
    fill = _fill_words(symbol)
    defined = {
        entry.get("category")
        for entry in legend.get("entries") or []
        if entry.get("category") in _PHENOTYPE_CATEGORIES
        and _fill_words(entry.get("symbol")) == fill
    }
    return status if fill and defined == {status} else "uncertain"


def normalize_individuals(
    raw_individuals: Any, legend: Dict[str, Any]
) -> List[Dict[str, Any]]:
    """Apply the carrier and status rules to one pedigree's transcribed people.

    A person listed twice under the same identifier is kept once. A person
    without an identifier gets a positional one so they stay distinct.
    """
    people: List[Dict[str, Any]] = []
    seen: set = set()
    for position, person in enumerate(raw_individuals or [], start=1):
        if not isinstance(person, dict):
            continue
        person_id = _clean_text(person.get("id"), 40) or f"#{position}"
        if person_id in seen:
            continue
        seen.add(person_id)
        carrier, carrier_basis = _carrier_call(person, legend)
        people.append(
            {
                "id": person_id,
                "symbol": _clean_text(person.get("symbol"), 200),
                "status": _status_call(person, legend),
                "reported_status": _token(person.get("status")) or None,
                "carrier": carrier,
                "carrier_basis": carrier_basis,
                "genotype_evidence": _clean_text(person.get("genotype_evidence"), 200),
                "genotype_source": _token(person.get("genotype_source")) or None,
                "is_proband": person.get("is_proband") is True,
                "is_deceased": person.get("is_deceased") is True,
            }
        )
    return people


#: The counts a pedigree roster states, per family and per variant.
ROSTER_COUNT_KEYS = ("carriers", "affected", "unaffected", "uncertain")


def pedigree_counts(
    individuals: List[Dict[str, Any]], status_categories: List[str]
) -> Dict[str, Optional[int]]:
    """Count one pedigree's genotype-positive people.

    Only carriers enter any count; non-carriers and untested relatives are
    reported separately so the exclusion is visible. ``uncertain`` is the
    carriers whose status the legend does not establish, so the partition
    always closes. ``affected`` and ``unaffected`` are None when the legend
    does not define that status, and a zero is None while any carrier is
    uncertain: a counted zero claims that no carrier had the status, which
    holds only once every carrier's status is known.
    """
    carriers = [person for person in individuals if person.get("carrier") is True]
    affected = sum(1 for person in carriers if person.get("status") == "affected")
    unaffected = sum(1 for person in carriers if person.get("status") == "unaffected")
    uncertain = len(carriers) - affected - unaffected

    def reported(status: str, count: int) -> Optional[int]:
        if status not in status_categories or (count == 0 and uncertain):
            return None
        return count

    return {
        "carriers": len(carriers),
        "affected": reported("affected", affected),
        "unaffected": reported("unaffected", unaffected),
        "uncertain": uncertain,
        "not_counted": len(individuals) - len(carriers),
    }


def combine_family_counts(
    family_counts: List[Dict[str, Optional[int]]],
) -> Dict[str, Optional[int]]:
    """Sum distinct families; a status total exists only if every family states it."""

    def total(key: str) -> Optional[int]:
        values = [counts.get(key) for counts in family_counts]
        return None if any(value is None for value in values) else sum(values)

    return {key: total(key) for key in ROSTER_COUNT_KEYS}


def normalize_pedigree_read(
    raw: Dict[str, Any], caption: Optional[str]
) -> Dict[str, Any]:
    """Turn the model's transcription into a code-decided roster per family."""
    legend = normalize_legend(raw.get("legend"), caption)
    families: List[Dict[str, Any]] = []
    for pedigree in raw.get("pedigrees") or []:
        if not isinstance(pedigree, dict):
            continue
        individuals = normalize_individuals(pedigree.get("individuals"), legend)
        labels = []
        for label in pedigree.get("variant_labels") or []:
            text = _clean_text(label, 80)
            if text and text not in labels:
                labels.append(text)
        families.append(
            {
                "family_label": _clean_text(pedigree.get("family_label"), 80),
                "panel": _clean_text(pedigree.get("panel"), 20),
                "variant_labels": labels,
                "individuals": individuals,
                "counts": pedigree_counts(individuals, legend["status_categories"]),
            }
        )
    return {"legend": legend, "families": families}


class PedigreeExtractor:
    """Transcribe pedigree figures with a vision model and apply the counting rules."""

    def __init__(
        self,
        model: Optional[str] = None,
        *,
        gene: Optional[str] = None,
        pmid: Optional[str] = None,
    ):
        """
        Initialize the PedigreeExtractor.

        Args:
            model: Vision-capable model to use. If None, uses the provider-aware
                   settings.get_vision_model(). Must support image input.
            gene: Target gene symbol; names the gene in the prompt and scopes
                  the vision trace.
            pmid: PubMed ID, used only to scope the vision trace. Without it the
                  trace lands in ``_unscoped/`` and a curator cannot tell which
                  paper a pedigree read belongs to.
        """
        settings = get_settings()
        self.model = model or settings.get_vision_model()
        self.gene = gene
        self.pmid = pmid
        # Why the last vision call produced no usable result, so the decision
        # event can distinguish empty output / unparseable JSON / a failed call.
        self._last_vision_status: Optional[str] = None
        self._last_vision_error: Optional[str] = None
        #: Why the last extract_pedigree() returned None (its decision source).
        self.last_failure: Optional[str] = None

        logger.info(f"PedigreeExtractor initialized with model={self.model}")

    def _image_to_base64_url(self, image_path: Path) -> str:
        """
        Convert an image file to a bounded base64 data URL for vision API calls.

        Oversized figures exceeding provider patch/edge/byte limits (or non-web
        formats like TIFF/BMP) are downscaled/converted via ``utils.vision_image``;
        standard images within bounds pass through untouched.
        """
        return image_to_data_url(image_path)

    def _call_vision_model(
        self,
        prompt: str,
        image_path: Path,
        max_tokens: int = 2000,
        *,
        stage: str = "pedigree_vision",
        role: str = "pedigree_vision",
    ) -> Optional[Dict]:
        """
        Make a vision API call with an image.

        Routes Azure gpt-5 family deployments through the Responses API
        (`/openai/v1/responses?api-version=v1`) since chat completions returns
        "operation unsupported" for those models. Other vision-capable models
        continue to use the standard chat-completions path via LiteLLM.

        ``stage``/``role`` name the call in the trace so a curator can find the
        request and response behind a roster.

        Args:
            prompt: Text prompt for the model
            image_path: Path to the image file
            max_tokens: Maximum tokens in response

        Returns:
            Parsed JSON response, or None on failure
        """
        responses_path = _uses_responses_api(self.model)
        with llm_trace_scope(
            gene=self.gene,
            pmid=self.pmid,
            stage=stage,
            component=self.__class__.__name__,
            operation="responses_api" if responses_path else "chat_completions",
            image_path=str(image_path),
        ):
            trace_id: Optional[str] = None
            try:
                image_url = self._image_to_base64_url(image_path)
                if responses_path:
                    status_out: Dict[str, Optional[str]] = {}
                    parsed = _call_azure_responses_api_vision(
                        deployment=_strip_provider_prefix(self.model),
                        prompt=prompt,
                        image_data_url=image_url,
                        # gpt-5 family uses reasoning tokens — give it a generous
                        # budget so the visible output isn't pre-empted.
                        max_output_tokens=max(max_tokens * 4, 4096),
                        status_out=status_out,
                        attempt_role=role,
                    )
                    trace_id = note_llm_attempt(last_llm_trace(), role=role)
                    status = status_out.get("status") or (
                        "parsed" if parsed else "unparseable_response"
                    )
                    self._last_vision_status = status
                    self._last_vision_error = status_out.get("error")
                    if status == "parsed" and parsed:
                        note_llm_outcome(trace_id, OUTCOME_PARSED)
                    elif status == "call_failed":
                        note_llm_outcome(trace_id, OUTCOME_ERROR)
                    elif status in ("truncated_response", "empty_output"):
                        note_llm_outcome(trace_id, OUTCOME_DISCARDED)
                    else:
                        note_llm_outcome(trace_id, OUTCOME_PARSE_FAILED)
                    return parsed

                response = litellm_completion(
                    model=self.model,
                    messages=[
                        {
                            "role": "user",
                            "content": [
                                {"type": "text", "text": prompt},
                                {"type": "image_url", "image_url": {"url": image_url}},
                            ],
                        }
                    ],
                    temperature=0,
                    max_tokens=max_tokens,
                    response_format={"type": "json_object"},
                    **build_reasoning_effort_kwargs(
                        self.model, get_settings().vision_reasoning_effort
                    ),
                )
                trace_id = note_llm_attempt(last_llm_trace(), role=role)
                choice = response.choices[0]
                if getattr(choice, "finish_reason", None) == "length":
                    note_llm_outcome(trace_id, OUTCOME_DISCARDED)
                    self._last_vision_status = "truncated_response"
                    self._last_vision_error = "truncated:length"
                    logger.error(
                        f"Vision API truncated output (finish_reason=length) for {image_path.name}"
                    )
                    return None
                result_text = choice.message.content
                if not (result_text or "").strip():
                    note_llm_outcome(trace_id, OUTCOME_DISCARDED)
                    self._last_vision_status = "empty_output"
                    self._last_vision_error = "empty_output"
                    logger.error(
                        f"Vision API returned no content for {image_path.name}"
                    )
                    return None
                try:
                    parsed = parse_llm_json_response(result_text)
                except (json.JSONDecodeError, ValueError) as e:
                    safe_err = redact_exception(e)
                    note_llm_outcome(trace_id, OUTCOME_PARSE_FAILED)
                    self._last_vision_status = "unparseable_response"
                    self._last_vision_error = safe_err
                    logger.error(
                        "Vision API JSON parse failed for %s: %s",
                        image_path.name,
                        safe_err,
                    )
                    return None
                note_llm_outcome(trace_id, OUTCOME_PARSED)
                self._last_vision_status = "parsed"
                return parsed

            except Exception as e:
                safe_err = redact_exception(e)
                if trace_id is None:
                    trace_id = note_llm_attempt(last_llm_trace(), role=role)
                note_llm_outcome(trace_id, OUTCOME_ERROR)
                self._last_vision_status = "call_failed"
                self._last_vision_error = safe_err
                logger.error(
                    "Vision API call failed for %s: %s", image_path.name, safe_err
                )
                return None

    def _reset_vision_status(self) -> None:
        self._last_vision_status: Optional[str] = None
        self._last_vision_error: Optional[str] = None

    def _record_pedigree_decision(
        self,
        event_type: str,
        image_path: Path,
        data: Dict,
        *,
        decision_source: str,
    ) -> None:
        record_trace_event(
            event_type,
            {
                "image": image_path.name,
                "image_path": str(image_path),
                "model": self.model,
                "decision_source": decision_source,
                "error": getattr(self, "_last_vision_error", None),
                **data,
                **attempt_link_summary(),
            },
        )

    def extract_pedigree(
        self, image_path: Path, caption: Optional[str] = None
    ) -> Optional[Dict]:
        """
        Transcribe the pedigrees in one figure image and apply the counting rules.

        Args:
            image_path: Path to the figure image
            caption: The figure's printed caption, read from the paper's text.
                     It is shown to the model as a possible legend and is the
                     text a caption-sourced legend is checked against.

        Returns:
            ``{"legend": {...}, "families": [...]}`` from
            :func:`normalize_pedigree_read` (``families`` is empty when the
            image holds no pedigree), or None when the call failed or the
            response had no ``pedigrees`` list.
        """
        prompt = PEDIGREE_EXTRACTION_PROMPT.format(
            gene=self.gene or "target",
            caption=(caption or "").strip() or "(no caption available)",
        )
        with llm_attempt_ledger():
            self._reset_vision_status()
            self.last_failure = None
            self.last_failure_detail = None
            result = self._call_vision_model(
                prompt,
                image_path,
                max_tokens=8000,
                stage="pedigree_extraction",
                role="pedigree_extract",
            )

            if result is None:
                self.last_failure = self._last_vision_status or "call_failed"
                self.last_failure_detail = self._last_vision_error
                self._record_pedigree_decision(
                    "pedigree_extraction_decision",
                    image_path,
                    {"family_count": 0, "individual_count": 0},
                    decision_source=self.last_failure,
                )
                return None

            if not isinstance(result, dict) or not isinstance(
                result.get("pedigrees"), list
            ):
                logger.warning(f"Pedigree read missing 'pedigrees' for {image_path}")
                self.last_failure = "missing_pedigrees_field"
                self._record_pedigree_decision(
                    "pedigree_extraction_decision",
                    image_path,
                    {
                        "family_count": 0,
                        "individual_count": 0,
                        "returned_keys": (
                            sorted(result)[:20] if isinstance(result, dict) else []
                        ),
                    },
                    decision_source=self.last_failure,
                )
                return None

            read = normalize_pedigree_read(result, caption)
            families = read["families"]
            self._record_pedigree_decision(
                "pedigree_extraction_decision",
                image_path,
                {
                    "family_count": len(families),
                    "individual_count": sum(len(f["individuals"]) for f in families),
                    "carrier_count": sum(f["counts"]["carriers"] for f in families),
                    "legend_source": read["legend"]["source"],
                    "legend_captured": read["legend"]["captured"],
                    "legend_uncaptured_reason": read["legend"]["uncaptured_reason"],
                    "selection_policy": (
                        "Transcribe pedigree people; count only people whose own "
                        "genotype evidence shows the variant, and give a status "
                        "only where the figure's legend defines the symbol."
                    ),
                },
                decision_source="model_extraction",
            )
            return read
