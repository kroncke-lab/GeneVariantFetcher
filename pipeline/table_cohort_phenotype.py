"""Project a code-classified table cohort onto affected / unaffected counts.

The deterministic table parsers can read a per-variant people count without
assigning a phenotype. A case-series caption or explicit case count can supply
that context. A patient/proband noun by itself cannot: mutation catalogues may
include several phenotypes or observations compiled from other publications.

This module closes that gap without a model call and without arithmetic on
other counts. It classifies the SOURCE TABLE's cohort from what the paper
itself printed -- the caption (looked up in the source text when the parser
stored only ``Table N``) and the count-column header -- and only then projects
the row's people count onto the phenotype class that cohort defines:

* ``case``    -> ``affected = N``; ``unaffected`` stays NULL because the paper
  never assessed anyone else, and a zero it did not count is not emitted.
* ``control`` -> ``unaffected = N`` and, when the count is people rather than
  alleles, ``affected = 0``: the cohort is defined as unaffected, so the
  partition is closed by the study design rather than derived.

Tables that signal a different population refuse: family / relative /
segregation tables, mutation-carrier characteristic tables, phenotype-split
columns, population or biobank screening, allele and frequency columns,
functional catalogues, per-person clinical rows, and captions that mix cases
with controls. Paper-level ascertainment from a sentence in the head of the
text is a separate tier that is OFF by default: reviewers judged that
projecting the abstract's cohort onto a table that names no cohort is the
manufactured partition the extraction contract forbids. Ascertainment from
the paper's own title is its own tier and is ON by default
(``GVF_TABLE_COHORT_TITLE_ASCERTAINMENT``).

Every derived value is distinguishable from a literal phenotype column. It
carries ``count_type`` ``case`` / ``control`` / ``unaffected_control``, the
code-owned source stamp ``table_cohort_phenotype_v1`` (scrubbed from model
output before this runs), a ``phenotype_derivation`` audit block quoting the
caption and column, and ``fact_provenance`` rows.

Public API::

    derive_table_cohort_phenotype_counts(extracted_data, source_text, ...)
    classify_table_cohort(caption, count_label, headers, ...) -> TableCohort
"""

from __future__ import annotations

import copy
import re
from functools import lru_cache
from dataclasses import dataclass, field, replace
from typing import Any, Iterable, Optional

from pipeline.count_provenance import TABLE_COHORT_PHENOTYPE_SOURCE
from pipeline.phenotype_count_guard import phenotype_fields_to_clear

PROTOCOL_VERSION = TABLE_COHORT_PHENOTYPE_SOURCE
METHOD = "derived_from_table_cohort"
IMPLICIT_ROW_CARRIER_LABEL = "implicit one carrier per clinical row"

# Tiers, strongest evidence first. ``paper_ascertainment`` and
# ``title_ascertainment`` read outside the table itself; the former is disabled
# unless the setting turns it on, the latter is on by default.
TIER_COLUMN = "count_column_names_cases"
TIER_CAPTION = "caption_names_disease_cases"
TIER_CAPTION_DISEASE = "caption_names_disease_column_counts_people"
TIER_PAPER = "paper_ascertainment"
# The paper's own title defines a disease proband/patient cohort ("Probands
# With Brugada Syndrome"). Stronger than a sentence anywhere in the head of the
# text, and the only paper-level evidence that may certify one-row-per-person
# mutation catalogues.
TIER_TITLE = "title_ascertainment"

_ROUTER_LOCATION_SUFFIX_RE = re.compile(
    r",\s*row\s+\d+\s*\(router\+deterministic\)\s*$", re.IGNORECASE
)
_ROUTER_TABLE_ID_RE = re.compile(r"^Table\s+(T\d+)$", re.IGNORECASE)
_TABLE_LABEL_RE = re.compile(
    r"^(?:#+\s*)?(?:\*\*)?\s*(?:e|supplementa\w+\s+|supp\.?\s+|online\s+)?table\s+"
    r"[a-z]?\d+[a-z]?(?:\s*[\.:]|\s|$)",
    re.IGNORECASE,
)
# "Table 2. Continued" / "Table 2 (cont.)": a PDF page break, not a caption.
# The rows under it belong to the table whose caption was printed first.
_CONTINUED_CAPTION_RE = re.compile(
    r"^(?:#+\s*)?(?:\*\*)?\s*((?:e|supplementa\w+\s+|supp\.?\s+|online\s+)?table\s+"
    r"[a-z]?\d+[a-z]?)\s*[\.:]?\s*[\(\[]?\s*cont(?:inued|d|\.)?\s*[\)\]]?\s*\.?\s*(?:\*\*)?\s*$",
    re.IGNORECASE,
)
_BARE_TABLE_LABEL_RE = re.compile(
    r"^(?:#+\s*)?(?:\*\*)?\s*(?:e|supplementa\w+\s+|supp\.?\s+|online\s+)?table\s+"
    r"[a-z]?\d+[a-z]?\s*[\.:]?\s*(?:\*\*)?\s*$",
    re.IGNORECASE,
)

# The people the lab counts as affected in a case series.
_CASE_NOUN_RE = re.compile(
    r"\b(?:patients?|probands?|cases?|index[- ]cases?|index[- ]patients?)\b",
    re.IGNORECASE,
)
# Weaker people nouns: acceptable only when the caption names the disease.
_PEOPLE_NOUN_RE = re.compile(
    r"\b(?:individuals?|subjects?|persons?|people|participants?)\b", re.IGNORECASE
)
_CONTROL_RE = re.compile(
    r"\b(?:controls?|healthy|ostensibly\s+healthy|reference\s+alleles?|"
    r"reference\s+(?:individuals?|subjects?|population|samples?)|"
    r"normal\s+(?:individuals?|subjects?|volunteers?|controls?))\b",
    re.IGNORECASE,
)
_ALLELE_UNIT_RE = re.compile(r"\balleles?\b|\bchromosomes?\b", re.IGNORECASE)

# Cardiac and oncology disease names plus the generic "syndrome". Sudden-death
# vocabulary is deliberately absent: a molecular-autopsy victim is not a
# diagnosed case of the target channelopathy (RYR2 22677073).
_BUILTIN_DISEASE_RE = re.compile(
    r"\b(?:brugada|brs\d?|long[- ]qt|lqts?\d*|romano[- ]ward|jervell|"
    r"cpvt\d?|catecholaminergic|sqts?\d?|short[- ]qt|"
    r"hypertrophic\s+cardiomyopathy|hcm|dilated\s+cardiomyopathy|dcm|"
    r"arvc|arvd|arrhythmogenic|cardiomyopathy|conduction\s+(?:disease|defect|disorder)|"
    r"sick\s+sinus|atrial\s+fibrillation|"
    r"pulmonary\s+arterial\s+hypertension|pah|"
    r"breast\s+cancer|ovarian\s+cancer|cancer|carcinoma|tumou?rs?|syndrome)\b",
    re.IGNORECASE,
)
_DISEASE_STOPWORDS = frozenset(
    {
        "with",
        "and",
        "the",
        "type",
        "disease",
        "disorder",
        "familial",
        "hereditary",
        "syndrome",
        "cardiac",
        "heart",
        "gene",
        "variant",
        "mutation",
    }
)

# Caption vocabulary that says the table is NOT a plain case series.
_CAPTION_EXCLUDE_RE = re.compile(
    r"\b(?:famil(?:y|ies|ial)|kindreds?|pedigrees?|relatives?|segregat\w*|cascade|"
    r"carriers?|genotype[- ]positive|mutation[- ]positive|asymptomatic|symptomatic|"
    r"unaffected|penetran\w*|sub-?clinical|"
    r"clinical\s+(?:characteristics|features|data|findings|presentation|course)|"
    r"ecgs?|electrocardiograph\w*|qtc|"
    r"population|biobank|exomes?|genomes?|sequencing|wes|wgs|gnomad|exac|esp|"
    r"1000\s+genomes|topmed|dbsnp|clinvar|hgmd|"
    r"alleles?|allelic|allele\s+frequenc\w*|maf|minor\s+allele|"
    r"gwas|association\s+stud\w*|odds\s+ratio|"
    r"in[- ]vitro|functional|electrophysiolog\w*|expression|trafficking|"
    r"current\s+density|patch[- ]clamp|hek\s*293|xenopus|oocytes?|cho\s+cells|cells?|"
    r"transfect\w*|assays?|primers?|oligonucleotides?|"
    r"sudden\s+(?:cardiac|unexplained|arrhythmic|infant)?\s*deaths?|autops\w*|"
    r"post-?mortem|scd|suds?|sudy|sids|decedents?|victims?|"
    r"literature|published|previously\s+reported|reported\s+(?:in|by)|"
    r"meta-?analys\w*|review|incidental|secondary\s+findings?|"
    r"characteristics\s+of|"
    # Two patient groups, or a group defined by NOT having the phenotype
    # ("CTEPH patients and PE without PH patients"), are not one case series.
    r"without|versus|vs\.?|compared\s+(?:with|to))\b",
    re.IGNORECASE,
)
# Header vocabulary that marks a case-control layout: a bound "Cases" count
# next to a "Controls" count is a two-arm table, and the row's people count
# is one arm's denominator-side reading, not a phenotype partition.
_CASE_HEADER_RE = re.compile(r"\bcases?\b|\bpatients?\b|\bprobands?\b", re.IGNORECASE)
_CONTROL_HEADER_RE = re.compile(r"\bcontrols?\b|\bhealthy\b", re.IGNORECASE)
# A second column that carries clinical structure means the table is not a
# bare count list; leave it to the explicit-column and patient-row lanes.
_HEADER_EXCLUDE_RE = re.compile(
    r"affected|unaffected|symptom|phenotyp|diagnos|status|ecg|qtc|"
    r"relative|famil|kindred|pedigree|penetran|carrier|onset|event|"
    r"syncope|arrest|death|icd|therapy|treatment|followup|follow-up",
    re.IGNORECASE,
)
_COLUMN_EXCLUDE_TOKENS = (
    "famil",
    "kindred",
    "pedigree",
    "relative",
    "carrier",
    "screened",
    "tested",
    "cohort",
    "samplesize",
    "allele",
    "chromosome",
    "frequenc",
    "freq",
    "maf",
    "percent",
    "gnomad",
    "exac",
    "esp",
    "topmed",
    "clinvar",
    "dbsnp",
    "occurrence",
    "homozyg",
    "heterozyg",
    "genotype",
    "age",
    "year",
    "score",
    # The selected count header is skipped by the sibling-header check. It
    # must not turn a symptom/negative/assessed subset into the whole case
    # cohort merely because it also says "patients" or "controls". Use the
    # normalized label to cover converter-glued headers too.
    "affected",
    "symptom",
    "phenotyp",
    "diagnos",
    "ecg",
    "onset",
    "event",
    "syncope",
    "arrest",
    "death",
    "deceased",
    "therapy",
    "treatment",
    "followup",
    "without",
    "negative",
    "positive",
)
_COUNT_WORD_TOKENS = ("noof", "numberof", "number", "count", "nof", "total")
_BARE_COUNT_LABELS = frozenset({"n", "no", "number", "count", "counts", "total"})
_N_LABEL_RE = re.compile(r"^\s*n\s*(?:\(.*\))?\s*$|\(n\)|\bn\s*=", re.IGNORECASE)
# Column headers arrive glued by converters ("No. ofpatients",
# "No. of unrelatedindividuals"), so nouns in a header are matched as
# substrings of the normalized label, not with word boundaries.
_CASE_NOUN_TOKENS = ("patient", "proband", "indexcase", "case")
_PEOPLE_NOUN_TOKENS = ("individual", "subject", "person", "people", "participant")
_FIXED_WIDTH_COLUMN_GAP_RE = re.compile(r"\S {3,}\S")
_SENTENCE_END_RE = re.compile(r"[.!?](?=\s+[A-Z(])")
# A caption sentence carries ordinary lowercase words ("found in", "and",
# "variants"); a collapsed Title-Case header fragment does not.
_PROSE_WORD_RE = re.compile(r"(?:^|\s)[a-z][a-z-]{2,}\b|\.\s")
_CAPTION_HEADER_FRAGMENT_RE = re.compile(
    r"^(?:(?:patient|subject|participant)\s+(?:id|number|no\.?)(?:\s|$)|"
    r"(?:mutation|variant|mutation\s+or\s+(?:rare\s+)?variant)\s+"
    r"(?:site|location)(?:\s|$))",
    re.IGNORECASE,
)

_ASCERTAINMENT_RE = re.compile(
    r"\b(?:\d[\d,]*\s+)?(?:unrelated\s+|consecutive\s+|index\s+)?"
    r"(?:patients?|probands?|index\s+cases?|cases?)\s+"
    r"(?:with|referred\s+for|diagnosed\s+with|fulfilling|meeting|who\s+(?:were|had|met)|"
    r"carrying|affected\s+by)\b",
    re.IGNORECASE,
)
_TITLE_ASCERTAINMENT_RE = re.compile(
    r"\b(?:patients?|probands?|index\s+cases?|cases?)\s+"
    r"(?:with|referred\s+for|diagnosed\s+with|affected\s+by|fulfilling|meeting)\b",
    re.IGNORECASE,
)
_TITLE_COHORT_NOUN_RE = re.compile(
    r"\b(?:patients?|probands?|index\s+cases?|cases?)\b", re.IGNORECASE
)
# A caption that describes people rather than a mutation catalogue. One
# implicit carrier per row in such a table is a clinical roster (probands and
# relatives, screened individuals, follow-up subjects) whose phenotype must be
# read from the rows, never projected from the paper.
_ROSTER_CAPTION_RE = re.compile(
    r"\b(?:clinical|characteristics?|phenotyp\w*|demograph\w*|subjects?|"
    r"individuals?|persons?|participants?|carriers?|relatives?|famil\w*|kindreds?|"
    r"pedigrees?|cohorts?|registry|registries|ecgs?|symptoms?|diagnos\w*|"
    r"follow[- ]?up|outcomes?|genotype[- ]positive|screen\w*|tested)\b",
    re.IGNORECASE,
)
# A disease word next to an indication for testing need not describe a
# confirmed diagnosis. Such tables require review of the actual case criteria.
_UNCERTAIN_COHORT_RE = re.compile(
    r"\b(?:suspected|possible|referred|referrals?|screened|tested|excluded|"
    r"not\s+(?:included|diagnosed|assessed|enrolled|studied))\b",
    re.IGNORECASE,
)
_NEGATIVE_COHORT_RE = re.compile(r"\b(?:unaffected|asymptomatic|without)\b", re.I)
_CATALOGUE_NOUN_RE = re.compile(
    r"\b(?:mutations?|variants?|substitutions?|alterations?)\b", re.IGNORECASE
)
_PAPER_EXCLUDE_RE = re.compile(
    r"\b(?:population|biobank|general\s+population|community|"
    r"exome|genome|sequencing\s+of|family\s+members|relatives|cascade|"
    r"molecular\s+autopsy|sudden\s+(?:cardiac|unexplained)\s+death|decedents?)\b",
    re.IGNORECASE,
)
_SENTENCE_SPLIT_RE = re.compile(r"(?<=[.!?])\s+")
_PAPER_CONTEXT_CHARS = 8000


@dataclass(frozen=True)
class TableCohort:
    """Classification of one source table's cohort."""

    role: Optional[str]  # "case" | "control" | None
    tier: Optional[str]
    reason: str
    caption: str = ""
    count_label: str = ""
    quote: str = ""
    count_unit: str = "people"  # "people" | "alleles"

    def as_dict(self) -> dict[str, Any]:
        return {
            "role": self.role,
            "tier": self.tier,
            "reason": self.reason,
            "caption": self.caption[:600],
            "count_label": self.count_label[:200],
            "quote": self.quote[:600],
            "count_unit": self.count_unit,
        }


@dataclass
class PaperContext:
    """Paper-level ascertainment evidence for the optional second tier."""

    quote: str = ""
    excluded_by: str = ""
    disease_terms: list[str] = field(default_factory=list)
    from_title: bool = False


# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #


def _setting(name: str, default: bool) -> bool:
    try:
        from config.settings import get_settings

        return bool(getattr(get_settings(), name, default))
    except Exception:  # pragma: no cover - settings unavailable in odd contexts
        return default


def table_cohort_phenotype_enabled() -> bool:
    return _setting("table_cohort_phenotype_enabled", True)


def paper_ascertainment_tier_enabled() -> bool:
    return _setting("table_cohort_paper_ascertainment_enabled", False)


def title_ascertainment_tier_enabled() -> bool:
    return _setting("table_cohort_title_ascertainment_enabled", True)


# --------------------------------------------------------------------------- #
# Text helpers
# --------------------------------------------------------------------------- #


def _normalize_label(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value or "").lower())


def _squash(value: Any) -> str:
    return re.sub(r"\s+", " ", str(value or "")).strip()


def _clean_caption_line(line: str) -> str:
    return _squash(line.lstrip("#").replace("**", "").replace("*", "").strip())


# --- Captions whose spaces a PDF conversion dropped --------------------------
# A justified line can lose every space: "Table1 Mutationsfoundin78patients
# withBrugadasyndrome" (SCN5A 21273195).  The caption regexes all read words,
# so such a caption named no cohort and its case table was refused.  The words
# are the paper's own and the rest of the packet prints them with spaces, so
# they are put back from that vocabulary; nothing is guessed from outside it
# except a short list of function words.
_RESPACE_COMMON_WORDS = frozenset(
    """a an the of in on at to for from with without and or by as is are was
    were be been has had have this that these those our their its all no not
    non who which each per between among both but may can did any due use we
    it if than one two three four five six seven eight nine ten eleven twelve
    thirteen fourteen fifteen sixteen seventeen eighteen nineteen twenty thirty
    forty fifty hundred age sex men
    women new old low high mean found identified detected observed reported
    novel patients patient probands proband carriers carrier individuals
    subjects families family cases case controls control mutations mutation
    variants variant cohort study table data clinical characteristics syndrome
    genes gene""".split()
)
_ALNUM_RUN_RE = re.compile(r"[A-Za-z0-9]+")
_LONG_LETTER_RUN_RE = re.compile(r"[A-Za-z]{22,}")
_COLLAPSED_RUN_MIN = 15
_UNKNOWN_CHUNK_MIN = 4
_GLUED_TABLE_LABEL_RE = re.compile(
    r"^((?:supplementa\w+\s*|supp\.?\s*|online\s*|e)?table)(?=[a-z]?\d)",
    re.IGNORECASE,
)
# "Table 1 shows ..." at the start of a line is a body sentence, not a caption.
_CAPTION_REPORTING_VERBS = frozenset(
    """shows show lists list summarizes summarises summarize summarise provides
    presents gives depicts contains reports displays includes describes
    details compares illustrates demonstrates indicates outlines""".split()
)


def _glued_content_words(word: str, words: set[str]) -> bool:
    """True when ``word`` is two or more known words of five letters or more."""
    size = len(word)
    reachable = [True] + [False] * size
    for end in range(5, size + 1):
        reachable[end] = any(
            reachable[start] and word[start:end] in words for start in range(0, end - 4)
        )
    return reachable[size] and word not in words


@lru_cache(maxsize=16)
def _source_vocabulary(source_text: str) -> tuple[frozenset[str], frozenset[str]]:
    """Words the packet prints with their spaces intact.

    Returns lower-cased words of four or more letters and, apart, short
    acronyms in their printed case (``BrS``, ``QT``).  A word counts when it
    stands alone at least twice, or once on a line that is not itself
    collapsed: a glued fragment such as ``andthe`` does neither.
    """
    seen: dict[str, int] = {}
    clean: set[str] = set()
    for line in source_text.splitlines():
        collapsed = bool(_LONG_LETTER_RUN_RE.search(line))
        for token in line.split():
            stripped = token.strip(".,;:()[]{}|*\"'\u201c\u201d\u2018\u2019")
            for word in re.split(r"[-/]", stripped):
                if 2 <= len(word) <= 16 and re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", word):
                    seen[word] = seen.get(word, 0) + 1
                    if not collapsed:
                        clean.add(word)
    words = set(_RESPACE_COMMON_WORDS)
    acronyms: set[str] = set()
    # Shortest first, so a glued pair is judged against its own two halves.
    for word in sorted(seen, key=lambda item: (len(item), item)):
        if word not in clean and seen[word] < 2:
            continue
        if len(word) < 4:
            if sum(ch.isupper() or ch.isdigit() for ch in word) >= 2:
                acronyms.add(word)
            continue
        if _glued_content_words(word.casefold(), words):
            # "Brugadasyndrome", "Clinicalcharacteristics": two content words
            # a collapsed line left standing as one token.  A real compound
            # has a short half ("without", "pacemaker") and is kept.
            continue
        words.add(word.casefold())
    return frozenset(words), frozenset(acronyms)


def _segment_collapsed_run(
    run: str, words: frozenset[str], acronyms: frozenset[str]
) -> str:
    """Split one glued run into the fewest known words; unchanged if it cannot.

    A stretch nobody recognises may stand as one word of four or more
    characters ("Eighteen" before "novel mutations"); it is never cut finer,
    so a known word is not carved out of the middle of an unknown one.
    """
    lowered = run.casefold()
    size = len(run)
    longest = max(16, max((len(word) for word in words), default=1))
    best: list[float] = [0.0] + [float("inf")] * size
    back: list[tuple[int, bool]] = [(0, True)] * (size + 1)
    for end in range(1, size + 1):
        for start in range(0, end):
            piece = lowered[start:end]
            span = end - start
            known = span <= longest and (
                (piece in words and (span > 1 or piece == "a"))
                or run[start:end] in acronyms
            )
            digits = (
                piece.isdigit()
                and (start == 0 or not lowered[start - 1].isdigit())
                and (end == size or not lowered[end].isdigit())
            )
            if known or digits:
                cost = best[start] + 1.0 + (0.6 if span <= 2 and not digits else 0.0)
                recognised = True
            elif span >= _UNKNOWN_CHUNK_MIN:
                # A capital, or the start of the run, is where a word begins.
                begins_word = start == 0 or run[start].isupper()
                cost = best[start] + 3.0 + 0.5 * span - (0.25 if begins_word else 0.0)
                recognised = False
            else:
                continue
            if cost < best[end]:
                best[end] = cost
                back[end] = (start, recognised)
    if best[size] == float("inf"):
        return run
    pieces: list[tuple[str, bool]] = []
    cursor = size
    while cursor > 0:
        start, recognised = back[cursor]
        pieces.append((run[start:cursor], recognised))
        cursor = start
    pieces.reverse()
    unknown = sum(len(text) for text, recognised in pieces if not recognised)
    if len(pieces) < 2 or unknown > 0.4 * size:
        return run
    return " ".join(text for text, _ in pieces)


def respace_collapsed_text(text: str, source_text: str) -> str:
    """Put back spaces a PDF conversion dropped, using the packet's own words.

    Only a glued run of 15 or more letters and digits that is not itself a
    word of the packet is touched, so ordinary text comes back unchanged.
    """
    if not text or not source_text:
        return text
    words, acronyms = _source_vocabulary(source_text)

    def fix(token: str) -> str:
        out: list[str] = []
        position = 0
        for match in _ALNUM_RUN_RE.finditer(token):
            out.append(token[position : match.start()])
            run = match.group(0)
            if len(run) >= _COLLAPSED_RUN_MIN and run.casefold() not in words:
                run = _segment_collapsed_run(run, words, acronyms)
            out.append(run)
            position = match.end()
        out.append(token[position:])
        return "".join(out)

    return " ".join(fix(token) for token in text.split())


@lru_cache(maxsize=8)
def _boundary_free(pattern: re.Pattern[str]) -> re.Pattern[str]:
    """The same vocabulary, read where neither spaces nor word edges survive."""
    source = pattern.pattern.replace(r"\b", "").replace(r"\s+", r"\s*")
    source = source.replace("[- ]", "[- ]?")
    return re.compile(source, pattern.flags)


def _respaced_caption_is_safe(original: str, respaced: str) -> bool:
    """Refuse a re-spaced caption that could have hidden an exclusion term.

    The re-spacing can miss or mis-cut a word.  If the glued text contains an
    exclusion or control term anywhere, and the re-spaced text no longer shows
    one, reject the projection. Even the original can contain enough intact
    words to trigger a case assignment for the wrong cohort.
    """
    # Even a short run left untouched by the segmenter ("and100controls")
    # may encode the second arm. For unmodified text keep word boundaries
    # on short exclusion tokens such as "ESP" that occur inside other words.
    glued = re.sub(r"\s+", "", original) if original != respaced else original
    for pattern in (
        _CAPTION_EXCLUDE_RE if original != respaced else _NEGATIVE_COHORT_RE,
        _CONTROL_RE,
        _ROSTER_CAPTION_RE,
        _UNCERTAIN_COHORT_RE,
    ):
        if _boundary_free(pattern).search(glued) and not pattern.search(respaced):
            return False
    return True


def _coerce_count(value: Any) -> Optional[int]:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value if value >= 0 else None
    if isinstance(value, float) and value.is_integer() and value >= 0:
        return int(value)
    if isinstance(value, str):
        cleaned = value.strip().replace(",", "")
        if cleaned.isdigit():
            return int(cleaned)
    return None


def disease_pattern(disease: Optional[str]) -> Optional[re.Pattern[str]]:
    """Regex for the run's own disease phrase (whole phrase plus content words)."""
    text = _squash(disease)
    if not text:
        return None
    alternatives = [re.escape(text)]
    for token in re.findall(r"[A-Za-z][A-Za-z0-9-]{3,}", text):
        if token.lower() in _DISEASE_STOPWORDS:
            continue
        alternatives.append(re.escape(token))
    return re.compile(r"\b(?:" + "|".join(alternatives) + r")\b", re.IGNORECASE)


def _disease_hit(text: str, run_disease: Optional[re.Pattern[str]]) -> str:
    match = _BUILTIN_DISEASE_RE.search(text)
    if match:
        return match.group(0)
    if run_disease is not None:
        match = run_disease.search(text)
        if match:
            return match.group(0)
    return ""


def _variant_disease_association_re(
    run_disease: Optional[re.Pattern[str]],
) -> re.Pattern[str]:
    """Match a disease name that describes variants ("LQT2-associated variants")."""
    diseases = _BUILTIN_DISEASE_RE.pattern
    if run_disease is not None:
        diseases = f"(?:{diseases}|{run_disease.pattern})"
    disease = rf"(?:{diseases})(?:\s+syndrome)?(?:\s+type\s+\d+)?"
    variant = r"(?:sequence\s+)?(?:variants?|mutations?|genes?|genotypes?)\b"
    separator = r"[-‐‑‒–—\s]+"
    gene_modifier = r"(?:(?-i:[A-Z][A-Z0-9-]{1,15})\s+)?"
    association = (
        rf"(?:associated|related|linked|causing){separator}{gene_modifier}{variant}"
    )
    reverse = rf"{variant}\s+(?:(?:previously|potentially)\s+)?(?:associated\s+with|related\s+to|linked\s+to|causing)\s+"
    return re.compile(
        rf"{disease}{separator}{association}|{reverse}{disease}", re.IGNORECASE
    )


def _without_variant_disease_associations(
    text: str, run_disease: Optional[re.Pattern[str]]
) -> str:
    """Remove disease names that describe variants, retaining independent patient qualifiers."""
    if not re.search(r"\b(?:associated|related|linked|causing)\b", text, re.IGNORECASE):
        return text
    return _variant_disease_association_re(run_disease).sub(" ", text)


# One key per disease, so a caption's "BrS1-associated" and a title's "Brugada
# syndrome" compare equal. A generic word names no single disease and never
# matches; a run-supplied disease name outside this list compares verbatim.
_DISEASE_FAMILY_RES = tuple(
    (name, re.compile(pattern, re.IGNORECASE))
    for name, pattern in (
        ("brugada", r"brugada|brs\d?"),
        ("long_qt", r"long[- ]qt|lqts?\d*|romano[- ]ward|jervell"),
        ("cpvt", r"cpvt\d?|catecholaminergic"),
        ("short_qt", r"sqts?\d?|short[- ]qt"),
        ("hcm", r"hypertrophic\s+cardiomyopathy|hcm"),
        ("dcm", r"dilated\s+cardiomyopathy|dcm"),
        ("arvc", r"arvc|arvd|arrhythmogenic"),
        ("conduction", r"conduction\s+(?:disease|defect|disorder)"),
        ("sick_sinus", r"sick\s+sinus"),
        ("atrial_fibrillation", r"atrial\s+fibrillation"),
        ("pah", r"pulmonary\s+arterial\s+hypertension|pah"),
        ("breast_cancer", r"breast\s+cancer"),
        ("ovarian_cancer", r"ovarian\s+cancer"),
    )
)
_GENERIC_DISEASE_WORDS = frozenset(
    {"syndrome", "cardiomyopathy", "cancer", "carcinoma"}
    | {"tumor", "tumors", "tumour", "tumours"}
)


def _disease_family(term: str) -> str:
    text = _squash(term).casefold()
    for name, pattern in _DISEASE_FAMILY_RES:
        if pattern.fullmatch(text):
            return name
    return "" if text in _GENERIC_DISEASE_WORDS else text


def _title_ascertains_every_associated_disease(
    texts: Iterable[str],
    paper: Optional[PaperContext],
    run_disease: Optional[re.Pattern[str]],
) -> bool:
    """True when the paper's title ascertains its cohort for the very disease
    the caption attaches to the variants, and for no other."""
    if paper is None or not (paper.from_title and paper.quote):
        return False
    title_disease = (
        paper.disease_terms[0]
        if paper.disease_terms
        else title_ascertains(paper.quote, run_disease)
    )
    title_family = _disease_family(title_disease)
    if not title_family:
        return False
    associated = [
        _disease_family(_disease_hit(match.group(0), run_disease))
        for text in texts
        for match in _variant_disease_association_re(run_disease).finditer(text)
    ]
    return bool(associated) and all(family == title_family for family in associated)


def _is_deterministic_table_row(variant: dict[str, Any]) -> bool:
    """Only code-parsed table rows are eligible; model rows keep model rules."""
    if str(variant.get("source_layer") or "").strip().lower() == "regex_table":
        return True
    for holder in (variant, variant.get("patients")):
        if not isinstance(holder, dict):
            continue
        extra = holder.get("locator_extra")
        if isinstance(extra, dict) and str(extra.get("parser") or "").strip():
            return True
    notes = str(variant.get("additional_notes") or "").lower()
    return "deterministic" in notes and "parsed" in notes


# Extraction JSON written before 2026-09-08 by the fixed-width clinical
# mutation parser labelled an implicit one-carrier row with the "Coding Effect"
# text column. Archived runs keep that label; read it as the implicit-row label
# it always meant so replay and refresh classify those rows exactly as a fresh
# extraction would. A printed count ("Coding Effect count") is untouched.
_LEGACY_IMPLICIT_ROW_LABELS = frozenset(
    {("fixed_width_clinical_mutation", "coding effect")}
)


def _row_parser(variant: dict[str, Any]) -> str:
    for holder in (variant, variant.get("patients")):
        if not isinstance(holder, dict):
            continue
        extra = holder.get("locator_extra")
        if isinstance(extra, dict) and str(extra.get("parser") or "").strip():
            return str(extra["parser"]).strip().lower()
    return ""


def _count_label(variant: dict[str, Any]) -> str:
    label = _raw_count_label(variant)
    if (_row_parser(variant), label.casefold()) in _LEGACY_IMPLICIT_ROW_LABELS:
        penetrance = variant.get("penetrance_data")
        patients = variant.get("patients")
        carriers = _coerce_count(
            (penetrance or {}).get("total_carriers_observed")
            if isinstance(penetrance, dict)
            else None
        )
        if carriers is None and isinstance(patients, dict):
            carriers = _coerce_count(patients.get("count"))
        if carriers == 1:
            return IMPLICIT_ROW_CARRIER_LABEL
    return label


def _raw_count_label(variant: dict[str, Any]) -> str:
    provenance = variant.get("count_provenance")
    if isinstance(provenance, dict):
        label = _squash(provenance.get("carriers_column_label"))
        if label:
            return label
    patients = variant.get("patients")
    if isinstance(patients, dict):
        return _squash(patients.get("column_ref"))
    return ""


def _table_label(variant: dict[str, Any]) -> str:
    """The most descriptive table label the parser attached to this row."""
    candidates: list[str] = []
    for key in ("source_table", "source_table_caption", "source_ref"):
        candidates.append(_squash(variant.get(key)))
    patients = variant.get("patients")
    if isinstance(patients, dict):
        candidates.append(_squash(patients.get("source_ref")))
    location = _squash(variant.get("source_location"))
    location = _ROUTER_LOCATION_SUFFIX_RE.sub("", location)
    location = re.sub(r"\s*\((?:regex|router)[^)]*\)\s*$", "", location)
    candidates.append(location)
    candidates = [c for c in candidates if c and _TABLE_LABEL_RE.match(c)]
    if not candidates:
        return ""
    return max(candidates, key=len)


def _table_headers(variant: dict[str, Any]) -> list[str]:
    headers = variant.get("source_table_headers")
    if isinstance(headers, list):
        return [_squash(h) for h in headers if _squash(h)]
    return []


def _router_table_id(variant: dict[str, Any]) -> Optional[str]:
    for holder in (variant, variant.get("patients")):
        if not isinstance(holder, dict):
            continue
        extra = holder.get("locator_extra")
        if isinstance(extra, dict) and extra.get("table_id"):
            return str(extra["table_id"])
    return None


def _single_caption_cell(line: str) -> str:
    """Read a caption or continuation occupying one Markdown cell."""
    cells = [
        cell.strip() for cell in line.strip().strip("|").split("|") if cell.strip()
    ]
    if len(cells) != 1 or re.fullmatch(r":?-+:?", cells[0]):
        return ""
    return _clean_caption_line(cells[0])


def _resolve_caption(
    label: str, source_text: str, *, max_lines: int = 3
) -> tuple[str, str]:
    """Resolve a caption only when every matching source anchor agrees.

    Parsers frequently keep only the anchor (``Table 2``) or the first wrapped
    line (``... Frequency in 406``). The descriptive sentence is what names the
    cohort, so look it up: find the label's occurrences, then append the
    wrapped lines, including a continuation in the sole occupied table cell.
    Do not certify a truncated or uncertain reconstruction.
    """
    label = _squash(label)
    if not label or not source_text:
        return label, "unresolved"
    lines = source_text.splitlines()
    wanted = _normalize_label(label)
    bare = bool(_BARE_TABLE_LABEL_RE.match(label))
    candidates: dict[str, str] = {}
    for index, raw in enumerate(lines):
        sole_cell = raw.lstrip().startswith("|")
        line = _single_caption_cell(raw) if sole_cell else _clean_caption_line(raw)
        if not line:
            continue
        if not _normalize_label(line).startswith(wanted):
            continue
        unglued = _GLUED_TABLE_LABEL_RE.sub(r"\1 ", line)
        glued_label = unglued != line
        respaced = respace_collapsed_text(unglued, source_text)
        line = respaced
        if bare and not _BARE_TABLE_LABEL_RE.match(line):
            # Accept an inline caption ("Table 2. ..."), but never a
            # different table number or a body sentence ("Table 2 shows...").
            anchor = _TABLE_LABEL_RE.match(line)
            if anchor is None or _normalize_label(anchor.group(0)) != wanted:
                continue
            if not anchor.group(0).rstrip().endswith((".", ":")):
                # No full stop after the label.  It is still a caption when
                # the label was typeset glued to its number ("Table1 Clinical
                # data ...") or stands alone in a table cell, and a
                # title follows. A number may introduce a competing caption
                # ("Table1 100 healthy controls") in an appendix.
                title = line[anchor.end() :].lstrip()
                first_word = re.match(r"[A-Za-z]+", title)
                if not (glued_label or sole_cell) or not title:
                    continue
                if (
                    first_word
                    and first_word.group(0).casefold() in _CAPTION_REPORTING_VERBS
                ):
                    continue
                if not (
                    title[0].isupper()
                    or title[0].isdigit()
                    or _CONTROL_RE.search(title)
                    or _UNCERTAIN_COHORT_RE.search(title)
                    or _CAPTION_EXCLUDE_RE.search(title)
                ):
                    continue
        if not _respaced_caption_is_safe(unglued, respaced):
            return label, "unsafe"
        parts = [line]
        taken = 0
        cursor = index + 1
        anchor_only = bool(_BARE_TABLE_LABEL_RE.match(line))
        while cursor < len(lines):
            candidate = lines[cursor]
            stripped = candidate.strip()
            cursor += 1
            if not stripped:
                if taken == 0 and anchor_only:
                    # "### Table 2" / blank / "Control variants ..."
                    continue
                break
            if stripped.startswith("#"):
                break
            if stripped.startswith("|"):
                cleaned = _single_caption_cell(stripped)
            elif _FIXED_WIDTH_COLUMN_GAP_RE.search(stripped):
                # Fixed-width text: the caption is followed by column header
                # fragments separated by runs of spaces, not by prose.
                break
            else:
                cleaned = _clean_caption_line(candidate)
            if (
                not cleaned
                or _TABLE_LABEL_RE.match(cleaned)
                or _GLUED_TABLE_LABEL_RE.match(cleaned)
            ):
                break
            if _CAPTION_HEADER_FRAGMENT_RE.search(cleaned):
                # Linearized headers can contain lowercase words, so the
                # prose-word check alone cannot distinguish a second copy's
                # "Mutation site ... Mean QTc" from a caption continuation.
                break
            respaced_tail = respace_collapsed_text(cleaned, source_text)
            if not _respaced_caption_is_safe(cleaned, respaced_tail):
                return label, "unsafe"
            # A title-case header fragment ("History of Cardiac") is usually
            # the start of the table. Never discard a cohort qualifier solely
            # because of capitalization or the absence of prose.
            if not any(
                pattern.search(respaced_tail)
                for pattern in (
                    _PROSE_WORD_RE,
                    _CAPTION_EXCLUDE_RE,
                    _CONTROL_RE,
                    _UNCERTAIN_COHORT_RE,
                )
            ):
                break
            if taken >= max_lines:
                return label, "unsafe"
            parts.append(respaced_tail)
            taken += 1
            if respaced_tail.endswith((".", ":")):
                break
        text = _squash(" ".join(parts))
        if not bare:
            # Keep the caption sentence only; a wrapped caption often runs on
            # into the table's descriptive paragraph.
            anchor_end = len(_squash(line))
            match = _SENTENCE_END_RE.search(text, max(anchor_end - 1, 0))
            if match:
                text = text[: match.end()]
        if bare and _normalize_label(text) == wanted:
            # An empty anchor/table-of-contents entry supplies no caption and
            # cannot contradict a descriptive occurrence later in the source.
            continue
        if _CONTINUED_CAPTION_RE.match(text):
            # A continuation heading repeats the label without describing the
            # table; it neither names a cohort nor contradicts the caption.
            continue
        if len(text) > 1200:
            return label, "unsafe"
        candidates.setdefault(_normalize_label(text), text)
    if len(candidates) > 1:
        # Main text and supplements frequently reuse Table 1/2. A bare label
        # cannot choose between them, even if the first happens to name cases.
        return label, "ambiguous"
    if candidates:
        return next(iter(candidates.values())), "resolved"
    return label, "unresolved"


def expand_caption(label: str, source_text: str, *, max_lines: int = 3) -> str:
    """Test hook: the caption text ``_resolve_caption`` settles on.

    Expands a source-unique caption and preserves the label when it is
    ambiguous. The projection calls ``_resolve_caption`` itself, because it
    also needs the resolution status.
    """
    return _resolve_caption(label, source_text, max_lines=max_lines)[0]


def _is_bare_count_label(label: str) -> bool:
    normalized = _normalize_label(label)
    return normalized in _BARE_COUNT_LABELS or bool(_N_LABEL_RE.search(label or ""))


def _has_count_word(label: str) -> bool:
    normalized = _normalize_label(label)
    if any(token in normalized for token in _COUNT_WORD_TOKENS):
        return True
    return bool(_N_LABEL_RE.search(label or ""))


def _label_has_case_noun(label: str) -> bool:
    normalized = _normalize_label(label)
    return any(token in normalized for token in _CASE_NOUN_TOKENS)


def _label_has_people_noun(label: str) -> bool:
    normalized = _normalize_label(label)
    return any(token in normalized for token in _PEOPLE_NOUN_TOKENS)


def _column_excluded(label: str) -> str:
    normalized = _normalize_label(label)
    for token in _COLUMN_EXCLUDE_TOKENS:
        if token in normalized:
            return token
    if re.search(r"\bqtc\b", label, re.IGNORECASE):
        return "qtc"
    # Caption exclusions describe incompatible units/populations wherever
    # they are printed, including inside the selected count column. Keep
    # word boundaries here so ordinary words such as "individuals" survive.
    context_exclusion = _CAPTION_EXCLUDE_RE.search(label)
    if context_exclusion:
        return context_exclusion.group(0).lower()
    return ""


def _column_counts_people(label: str) -> bool:
    """A per-variant people count: a people/case noun with a count word, or N."""
    if not label:
        return False
    if _is_bare_count_label(label):
        return True
    if _label_has_case_noun(label) or _label_has_people_noun(label):
        return _has_count_word(label) or _is_bare_count_label(label)
    return False


def title_ascertains(
    title: Optional[str], run_disease: Optional[re.Pattern[str]] = None
) -> str:
    """Return the disease a paper title ascertains its cohort for, or ``""``.

    Accepts "probands with Brugada syndrome", "patients referred for long QT
    syndrome", or "long-QT syndrome patients": a people noun bound to a disease
    name within the title. A title that names an exome/genome/population/
    autopsy/relatives design is enrollment, not diagnosis, and never qualifies.
    """
    title_text = _squash(title)
    if not title_text or _PAPER_EXCLUDE_RE.search(title_text):
        return ""
    match = _TITLE_ASCERTAINMENT_RE.search(title_text)
    if match:
        disease = _disease_hit(title_text[match.end() : match.end() + 80], run_disease)
        if disease:
            return disease
    for noun in _TITLE_COHORT_NOUN_RE.finditer(title_text):
        disease = _disease_hit(
            title_text[max(0, noun.start() - 40) : noun.start()], run_disease
        )
        if disease:
            return disease
    return ""


def paper_context(
    source_text: str,
    *,
    title: Optional[str] = None,
    run_disease: Optional[re.Pattern[str]] = None,
    sentences: bool = True,
) -> PaperContext:
    """Find the title or one sentence that ascertains a disease case cohort."""
    context = PaperContext()
    head = _squash(source_text[:_PAPER_CONTEXT_CHARS])
    title_text = _squash(title)
    disease = title_ascertains(title_text, run_disease)
    if disease:
        context.quote = title_text[:400]
        context.disease_terms.append(disease)
        context.from_title = True
        return context
    if not sentences:
        return context
    for sentence in _SENTENCE_SPLIT_RE.split(head):
        if not _ASCERTAINMENT_RE.search(sentence):
            continue
        disease = _disease_hit(sentence, run_disease)
        if not disease:
            continue
        if _PAPER_EXCLUDE_RE.search(sentence):
            context.excluded_by = _PAPER_EXCLUDE_RE.search(sentence).group(0)  # type: ignore[union-attr]
            continue
        context.quote = _squash(sentence)[:400]
        context.disease_terms.append(disease)
        break
    return context


# --------------------------------------------------------------------------- #
# Classification
# --------------------------------------------------------------------------- #


def classify_table_cohort(
    caption: str,
    count_label: str,
    headers: Iterable[str] = (),
    *,
    caption_status: Optional[str] = None,
    run_disease: Optional[re.Pattern[str]] = None,
    paper: Optional[PaperContext] = None,
    allow_paper_tier: bool = False,
    allow_title_tier: bool = False,
    title_outranks_variant_association: bool = False,
) -> TableCohort:
    """Decide whether a count table enumerates cases, controls, or neither.

    ``caption`` is the printed caption (already expanded), ``count_label`` the
    header of the per-variant people-count column, ``headers`` every column
    header the parser saw (may be empty for fixed-width text).

    ``title_outranks_variant_association`` (whole-paper reader lane only) lets
    a "<disease>-associated mutations" caption fall through to the title tier
    when the paper's own title ascertains its cohort for that same disease.
    Only the title tier can then certify the table; every other refusal still
    applies to the caption with the association phrase removed.
    """
    caption = _squash(caption)
    count_label = _squash(count_label)
    header_list = [_squash(h) for h in headers if _squash(h)]
    base = {"caption": caption, "count_label": count_label}
    if caption_status in {"ambiguous", "unsafe"}:
        return TableCohort(None, None, f"caption_excluded:{caption_status}", **base)

    # An association printed for an allele does not diagnose the people in
    # its row. Keep a separately named disease cohort or a bound control arm.
    cohort_caption = _without_variant_disease_associations(caption, run_disease)
    cohort_label = _without_variant_disease_associations(count_label, run_disease)
    if (cohort_caption, cohort_label) != (caption, count_label):
        clinical_label = (
            not _UNCERTAIN_COHORT_RE.search(cohort_label)
            and _disease_hit(cohort_label, run_disease)
            and (
                _CASE_NOUN_RE.search(cohort_label)
                or _PEOPLE_NOUN_RE.search(cohort_label)
            )
        )
        clinical_caption = _disease_hit(cohort_caption, run_disease) and (
            _CASE_NOUN_RE.search(cohort_caption)
            or _PEOPLE_NOUN_RE.search(cohort_caption)
        )
        uncertain_cohort = _UNCERTAIN_COHORT_RE.search(cohort_caption)
        if not (
            clinical_label
            or (clinical_caption and not uncertain_cohort)
            or _CONTROL_RE.search(cohort_caption)
            or _CONTROL_RE.search(cohort_label)
        ):
            refused = TableCohort(
                None, None, "variant_association_without_case_ascertainment", **base
            )
            if not (
                title_outranks_variant_association
                and allow_title_tier
                and _title_ascertains_every_associated_disease(
                    (caption, count_label), paper, run_disease
                )
            ):
                return refused
            # "Compendium of Brugada syndrome-associated SCN5A mutations" in a
            # paper titled "... patients referred for Brugada syndrome genetic
            # testing" (SCN5A 20129283): the title, not the caption, says who
            # was counted. Classify the caption without the association and
            # accept nothing weaker than the title tier.
            deferred = classify_table_cohort(
                cohort_caption,
                cohort_label,
                header_list,
                caption_status=caption_status,
                run_disease=run_disease,
                paper=paper,
                allow_paper_tier=False,
                allow_title_tier=True,
            )
            if deferred.role == "case" and deferred.tier == TIER_TITLE:
                return replace(deferred, **base)
            return refused
        caption, count_label = cohort_caption, cohort_label

    for scope, text in (("caption", caption), ("count_column", count_label)):
        uncertain = _UNCERTAIN_COHORT_RE.search(text)
        if uncertain:
            return TableCohort(
                None, None, f"{scope}_excluded:{uncertain.group(0).lower()}", **base
            )

    if count_label.casefold() == IMPLICIT_ROW_CARRIER_LABEL:
        return _classify_per_person_rows(
            caption,
            header_list,
            base,
            run_disease=run_disease,
            paper=paper,
            allow_title_tier=allow_title_tier,
        )
    excluded_token = _column_excluded(count_label)
    if excluded_token:
        return TableCohort(
            None, None, f"count_column_excluded:{excluded_token}", **base
        )

    control_caption = _CONTROL_RE.search(caption)
    control_column = _CONTROL_RE.search(count_label)
    case_in_caption = _CASE_NOUN_RE.search(caption)
    if control_column and (
        _label_has_case_noun(count_label)
        or _disease_hit(count_label, run_disease)
        or re.search(r"[+/&]|\band\b", count_label)
    ):
        # "BrS + LQT + Control" (SCN5A 25904541): a converter joined three
        # count columns into one label. A count that pools cases with controls
        # is neither phenotype class.
        return TableCohort(None, None, "count_column_mixes_cases_and_controls", **base)
    if control_column or control_caption:
        if case_in_caption or _disease_hit(caption, run_disease):
            return TableCohort(None, None, "caption_mixes_cases_and_controls", **base)
        if _ALLELE_UNIT_RE.search(caption + " " + count_label):
            # Preserve the explicit allele-unit abstention; it cannot stamp
            # either phenotype field. People-unit controls must pass the
            # same exclusions as cases below.
            return TableCohort(
                "control",
                TIER_COLUMN if control_column else TIER_CAPTION,
                "control_cohort",
                quote=(control_column or control_caption).group(0),
                count_unit="alleles",
                **base,
            )

    caption_exclusion = _CAPTION_EXCLUDE_RE.search(caption)
    if caption_exclusion:
        return TableCohort(
            None, None, f"caption_excluded:{caption_exclusion.group(0).lower()}", **base
        )
    count_key = _normalize_label(count_label)
    for header in header_list:
        if _normalize_label(header) == count_key:
            continue
        if _HEADER_EXCLUDE_RE.search(header):
            return TableCohort(
                None, None, f"clinical_column_present:{header[:60]}", **base
            )
    if any(_CASE_HEADER_RE.search(h) for h in header_list) and any(
        _CONTROL_HEADER_RE.search(h) for h in header_list
    ):
        return TableCohort(None, None, "case_and_control_columns_present", **base)

    if control_column or control_caption:
        # A control caption does not turn an arbitrary measurement column
        # into people. A bound "Controls" / "Control (8975)" header also
        # names the counted people directly.
        control_count_label = bool(control_column) and (
            _has_count_word(count_label)
            or bool(
                re.fullmatch(
                    r"controls?(?:\s*\(\s*(?:n\s*=?\s*)?\d+\s*\))?",
                    count_label,
                    re.IGNORECASE,
                )
            )
        )
        if not (_column_counts_people(count_label) or control_count_label):
            return TableCohort(None, None, "count_column_not_a_people_count", **base)
        return TableCohort(
            "control",
            TIER_COLUMN if control_column else TIER_CAPTION,
            "control_cohort",
            quote=(control_column or control_caption).group(0),
            **base,
        )

    if not _column_counts_people(count_label):
        return TableCohort(None, None, "count_column_not_a_people_count", **base)

    disease = _disease_hit(caption, run_disease)
    if _label_has_case_noun(count_label) and _has_count_word(count_label):
        if not (
            disease
            or _disease_hit(count_label, run_disease)
            or re.search(r"\bcases?\b", count_label, re.IGNORECASE)
        ):
            # "Number of Patients" in an uncaptioned mutation catalogue can
            # count a mixed-phenotype roster or a literature database. A
            # patient/proband noun alone says nothing about disease status,
            # unless the paper's own title ascertains the disease cohort and
            # the caption names no separate cohort (matching bare "n" below).
            if (
                allow_title_tier
                and paper is not None
                and paper.from_title
                and paper.quote
                and not (case_in_caption or _PEOPLE_NOUN_RE.search(caption))
            ):
                return TableCohort(
                    "case",
                    TIER_TITLE,
                    "title_ascertainment",
                    quote=paper.quote,
                    **base,
                )
            return TableCohort(
                None, None, "patient_count_without_disease_context", **base
            )
        return TableCohort(
            "case",
            TIER_COLUMN,
            "count_column_names_cases",
            quote=count_label,
            **base,
        )
    if disease and case_in_caption:
        return TableCohort(
            "case",
            TIER_CAPTION,
            "caption_names_disease_cases",
            quote=f"{disease}; {case_in_caption.group(0)}",
            **base,
        )
    if disease and (
        _label_has_case_noun(count_label) or _label_has_people_noun(count_label)
    ):
        return TableCohort(
            "case",
            TIER_CAPTION_DISEASE,
            "caption_names_disease_column_counts_people",
            quote=f"{disease}; {count_label}",
            **base,
        )
    if disease and _is_bare_count_label(count_label):
        return TableCohort(None, None, "disease_caption_without_people_noun", **base)

    title_evidence = bool(allow_title_tier and paper is not None and paper.from_title)
    if (allow_paper_tier or title_evidence) and paper is not None and paper.quote:
        if case_in_caption or _PEOPLE_NOUN_RE.search(caption):
            return TableCohort(
                None, None, "caption_names_cohort_without_disease", **base
            )
        return TableCohort(
            "case",
            TIER_TITLE if title_evidence else TIER_PAPER,
            "title_ascertainment" if title_evidence else "paper_ascertainment",
            quote=paper.quote,
            **base,
        )
    return TableCohort(None, None, "no_cohort_evidence", **base)


def _classify_per_person_rows(
    caption: str,
    header_list: list[str],
    base: dict[str, str],
    *,
    run_disease: Optional[re.Pattern[str]],
    paper: Optional[PaperContext],
    allow_title_tier: bool,
) -> TableCohort:
    """Classify a table whose parser inferred one carrier per row.

    A mutation catalogue (one proband's mutation per row, no clinical
    columns) may be projected when its own caption names the disease case
    series, or when the paper's title defines a disease proband cohort and the
    caption names nobody else. A clinical roster -- characteristics, relatives,
    carriers, screened or followed-up people, any phenotype/status column --
    always refuses: its rows carry their own phenotype and must be read.
    """
    refusal = "per_person_clinical_row"
    if _CAPTION_EXCLUDE_RE.search(caption) or _CONTROL_RE.search(caption):
        return TableCohort(None, None, refusal, **base)
    if _ROSTER_CAPTION_RE.search(caption) or not _CATALOGUE_NOUN_RE.search(caption):
        return TableCohort(None, None, refusal, **base)
    for header in header_list:
        if _HEADER_EXCLUDE_RE.search(header) or _CONTROL_HEADER_RE.search(header):
            return TableCohort(None, None, refusal, **base)
    disease = _disease_hit(caption, run_disease)
    if disease and _CASE_NOUN_RE.search(caption):
        return TableCohort(
            "case",
            TIER_CAPTION,
            "per_person_disease_case_catalogue",
            quote=f"{disease}; {caption}",
            **base,
        )
    if _CASE_NOUN_RE.search(caption) or _PEOPLE_NOUN_RE.search(caption):
        return TableCohort(
            None, None, "per_person_cohort_caption_without_disease", **base
        )
    if allow_title_tier and paper is not None and paper.from_title and paper.quote:
        return TableCohort(
            "case",
            TIER_TITLE,
            "per_person_proband_catalogue",
            quote=paper.quote,
            **base,
        )
    return TableCohort(None, None, refusal, **base)


# --------------------------------------------------------------------------- #
# Derivation
# --------------------------------------------------------------------------- #


def _identity(variant: dict[str, Any], index: int) -> str:
    for key in ("source_notation", "protein_notation", "cdna_notation"):
        value = variant.get(key)
        if value:
            return str(value)
    return f"variant_{index + 1}"


def _provenance_stamp(
    provenance: dict[str, Any], field_name: str, count_type: str, label: str
) -> None:
    provenance[f"{field_name}_column_label"] = label[:1000]
    provenance[f"{field_name}_count_type"] = count_type
    provenance[f"{field_name}_source"] = PROTOCOL_VERSION


def _append_fact(
    variant: dict[str, Any],
    *,
    fact_type: str,
    value: int,
    cohort: TableCohort,
    row: Any,
) -> None:
    facts = variant.get("fact_provenance")
    if not isinstance(facts, list):
        facts = []
        variant["fact_provenance"] = facts
    facts.append(
        {
            "fact_type": fact_type,
            "fact_value": str(value),
            "source_location": cohort.caption[:300] or None,
            "source_table": cohort.caption[:300] or None,
            "source_row": str(row) if row is not None else None,
            "source_column": cohort.count_label[:200] or None,
            "count_type": (
                "case"
                if fact_type == "affected_count" and cohort.role == "case"
                else "control"
                if fact_type == "affected_count"
                else "unaffected_control"
            ),
            "evidence_quote": (
                f"{cohort.caption} | column: {cohort.count_label} | "
                f"cohort: {cohort.role} ({cohort.tier}); {cohort.quote}"
            )[:2000],
        }
    )


def derive_table_cohort_phenotype_counts(
    extracted_data: dict[str, Any],
    source_text: str,
    *,
    gene_symbol: Optional[str] = None,
    disease: Optional[str] = None,
    title: Optional[str] = None,
    enabled: Optional[bool] = None,
    allow_paper_tier: Optional[bool] = None,
    allow_title_tier: Optional[bool] = None,
) -> dict[str, Any]:
    """Populate cohort-derived affected/unaffected on eligible table rows.

    Returns a deep copy; the input is not mutated. Rows that already carry a
    phenotype value are left alone, except that a parser-emitted control
    partition (``affected 0 / unaffected N``) or case copy (``affected N``)
    with no provenance is stamped when the table classifies the same way, so
    the always-on guard keeps a value the source actually supports.
    """
    if not isinstance(extracted_data, dict):
        return extracted_data
    variants = extracted_data.get("variants")
    if not isinstance(variants, list):
        return extracted_data
    if enabled is None:
        enabled = table_cohort_phenotype_enabled()
    if allow_paper_tier is None:
        allow_paper_tier = paper_ascertainment_tier_enabled()
    if allow_title_tier is None:
        allow_title_tier = title_ascertainment_tier_enabled()

    result = copy.deepcopy(extracted_data)
    metadata = result.setdefault("extraction_metadata", {})
    if not enabled:
        metadata["table_cohort_phenotype_derivation"] = {
            "protocol_version": PROTOCOL_VERSION,
            "attempted": False,
            "applied": False,
            "reason": "disabled_by_setting",
        }
        return result

    source_text = source_text or ""
    run_disease = disease_pattern(disease)
    paper = (
        paper_context(
            source_text,
            title=title,
            run_disease=run_disease,
            sentences=bool(allow_paper_tier),
        )
        if (allow_paper_tier or allow_title_tier)
        else None
    )
    router_tables: Optional[dict[str, Any]] = None
    table_cache: dict[tuple[str, str, tuple[str, ...]], TableCohort] = {}
    caption_cache: dict[str, tuple[str, str]] = {}
    tables_summary: dict[str, dict[str, Any]] = {}
    outcomes: list[dict[str, Any]] = []
    applied = 0
    stamped = 0

    def router_caption(table_id: str) -> tuple[str, list[str]]:
        nonlocal router_tables
        if router_tables is None:
            router_tables = {}
            try:
                from pipeline.table_router import enumerate_markdown_tables

                for table in enumerate_markdown_tables(
                    source_text, only_variant_like=False
                ):
                    router_tables[table.table_id] = table
            except Exception:  # pragma: no cover - defensive
                router_tables = {}
        table = router_tables.get(table_id)
        if table is None:
            return "", []
        return _squash(table.caption), [_squash(h) for h in table.header_cells]

    for index, variant in enumerate(result["variants"]):
        if not isinstance(variant, dict):
            continue
        identity = _identity(variant, index)
        if not _is_deterministic_table_row(variant):
            outcomes.append({"variant": identity, "status": "model_authored_row"})
            continue
        penetrance = variant.get("penetrance_data")
        if not isinstance(penetrance, dict):
            penetrance = {}
            variant["penetrance_data"] = penetrance
        patients = (
            variant.get("patients") if isinstance(variant.get("patients"), dict) else {}
        )
        carriers = _coerce_count(penetrance.get("total_carriers_observed"))
        if carriers is None:
            carriers = _coerce_count(patients.get("count"))
        if carriers is None or carriers <= 0:
            outcomes.append({"variant": identity, "status": "no_carrier_count"})
            continue
        provenance = variant.get("count_provenance")
        if not isinstance(provenance, dict):
            provenance = {}
            variant["count_provenance"] = provenance
        carrier_type = str(provenance.get("carriers_count_type") or "").strip().lower()
        if carrier_type not in {"", "per_variant_carrier"}:
            outcomes.append(
                {"variant": identity, "status": f"carrier_type_{carrier_type}"}
            )
            continue
        existing_affected = _coerce_count(penetrance.get("affected_count"))
        existing_unaffected = _coerce_count(penetrance.get("unaffected_count"))
        stampable_case_copy = (
            existing_affected == carriers and existing_unaffected is None
        )
        stampable_control = (
            existing_affected in (None, 0) and existing_unaffected == carriers
        )
        if (
            (existing_affected is not None or existing_unaffected is not None)
            and not stampable_case_copy
            and not stampable_control
        ):
            outcomes.append(
                {"variant": identity, "status": "phenotype_already_populated"}
            )
            continue
        count_label = _count_label(variant)
        label = _table_label(variant)
        headers = _table_headers(variant)
        caption = ""
        table_id = _router_table_id(variant)
        if table_id and (not label or _ROUTER_TABLE_ID_RE.match(label)):
            caption, router_headers = router_caption(table_id)
            headers = headers or router_headers
            label = label or f"Table {table_id}"
        if not caption:
            if label not in caption_cache:
                caption_cache[label] = _resolve_caption(label, source_text)
            caption, caption_status = caption_cache[label]
            if caption_status in {"ambiguous", "unsafe"}:
                outcomes.append(
                    {"variant": identity, "status": f"{caption_status}_source_caption"}
                )
                continue
        continued = _CONTINUED_CAPTION_RE.match(caption) if caption else None
        if continued:
            # The parser kept the page-break heading; the table's cohort is
            # named by the caption printed at its first page.
            base_label = _squash(continued.group(1))
            if base_label not in caption_cache:
                caption_cache[base_label] = _resolve_caption(base_label, source_text)
            resolved, caption_status = caption_cache[base_label]
            if caption_status in {"ambiguous", "unsafe"}:
                outcomes.append(
                    {"variant": identity, "status": f"{caption_status}_source_caption"}
                )
                continue
            if caption_status == "resolved":
                caption = resolved
        if not caption and not count_label:
            outcomes.append({"variant": identity, "status": "no_table_context"})
            continue
        key = (caption, count_label, tuple(headers))
        cohort = table_cache.get(key)
        if cohort is None:
            cohort = classify_table_cohort(
                caption,
                count_label,
                headers,
                run_disease=run_disease,
                paper=paper,
                allow_paper_tier=bool(allow_paper_tier),
                allow_title_tier=bool(allow_title_tier),
            )
            table_cache[key] = cohort
        summary = tables_summary.setdefault(
            caption or label or count_label,
            {**cohort.as_dict(), "rows_seen": 0, "rows_applied": 0, "rows_stamped": 0},
        )
        summary["rows_seen"] += 1

        affected = _coerce_count(penetrance.get("affected_count"))
        unaffected = _coerce_count(penetrance.get("unaffected_count"))
        aff_type = str(provenance.get("affected_count_type") or "").strip().lower()
        una_type = str(provenance.get("unaffected_count_type") or "").strip().lower()
        row = variant.get("source_row") or patients.get("row_ordinal")

        if cohort.role is None:
            outcomes.append(
                {"variant": identity, "status": f"not_derived:{cohort.reason}"}
            )
            continue
        if count_label.casefold() == IMPLICIT_ROW_CARRIER_LABEL and carriers != 1:
            # The parser asserted one carrier per row; any other count means
            # the row is not one proband and the catalogue rule does not apply.
            outcomes.append(
                {
                    "variant": identity,
                    "status": "not_derived:per_person_row_count_not_one",
                }
            )
            continue

        # The replay must undo only this lane, including when it certifies
        # a parser value the ordinary guard would already have kept.
        guarded_counts_without_projection = {
            "affected": affected,
            "unaffected": unaffected,
        }
        for cleared in phenotype_fields_to_clear(variant):
            if cleared.field in guarded_counts_without_projection:
                guarded_counts_without_projection[cleared.field] = None

        if cohort.role == "case":
            if unaffected is not None or (
                affected is not None and affected != carriers
            ):
                outcomes.append(
                    {"variant": identity, "status": "phenotype_already_populated"}
                )
                continue
            if (
                affected == carriers
                and aff_type
                and aff_type
                not in {
                    "per_variant_carrier",
                    "unknown",
                }
            ):
                outcomes.append(
                    {"variant": identity, "status": "phenotype_already_populated"}
                )
                continue
            copied = affected == carriers
            penetrance["affected_count"] = carriers
            _provenance_stamp(
                provenance,
                "affected",
                "case",
                f"{cohort.caption} | {cohort.count_label}",
            )
            _append_fact(
                variant,
                fact_type="affected_count",
                value=carriers,
                cohort=cohort,
                row=row,
            )
            if isinstance(variant.get("patients"), dict) and not variant[
                "patients"
            ].get("phenotype"):
                variant["patients"]["phenotype"] = (
                    f"{gene_symbol}-associated disease"
                    if gene_symbol
                    else "disease case"
                )
            status = "case_copy_stamped" if copied else "applied"
        else:  # control
            if affected not in (None, 0) or (
                unaffected is not None and unaffected != carriers
            ):
                outcomes.append(
                    {"variant": identity, "status": "phenotype_already_populated"}
                )
                continue
            if cohort.count_unit != "people":
                # "2,600 reference alleles": an allele count is not a person
                # count, so certify nothing. The parser's own row-level control
                # reading (if any) is left exactly as it was.
                outcomes.append(
                    {
                        "variant": identity,
                        "status": "not_derived:control_count_unit_is_alleles",
                        "source_table": cohort.caption[:200],
                    }
                )
                continue
            if (
                unaffected == carriers
                and una_type
                and una_type not in {"per_variant_carrier", "unknown"}
                and str(provenance.get("unaffected_source") or "")
            ):
                outcomes.append(
                    {"variant": identity, "status": "phenotype_already_populated"}
                )
                continue
            copied = unaffected == carriers
            penetrance["unaffected_count"] = carriers
            _provenance_stamp(
                provenance,
                "unaffected",
                "unaffected_control",
                f"{cohort.caption} | {cohort.count_label}",
            )
            _append_fact(
                variant,
                fact_type="unaffected_count",
                value=carriers,
                cohort=cohort,
                row=row,
            )
            penetrance["affected_count"] = 0
            _provenance_stamp(
                provenance,
                "affected",
                "control",
                f"{cohort.caption} | {cohort.count_label}",
            )
            _append_fact(
                variant,
                fact_type="affected_count",
                value=0,
                cohort=cohort,
                row=row,
            )
            if isinstance(variant.get("patients"), dict):
                variant["patients"]["phenotype"] = "unaffected control"
            status = "control_partition_stamped" if copied else "applied"

        variant["phenotype_derivation"] = {
            "protocol_version": PROTOCOL_VERSION,
            "method": METHOD,
            "cohort_role": cohort.role,
            "tier": cohort.tier,
            "source_table": cohort.caption[:600],
            "count_column": cohort.count_label[:200],
            "count_unit": cohort.count_unit,
            "evidence_quote": cohort.quote[:600],
            "guarded_counts_without_projection": guarded_counts_without_projection,
            "operational_rule": (
                "A case-series count column counts disease-ascertained people, "
                "so the per-variant count is the affected count; unaffected is "
                "left unassessed. A control table's count is unaffected; its "
                "affected is zero only when the unit is people."
            ),
        }
        if status == "applied":
            applied += 1
            summary["rows_applied"] += 1
        else:
            stamped += 1
            summary["rows_stamped"] += 1
        outcomes.append(
            {
                "variant": identity,
                "status": status,
                "cohort_role": cohort.role,
                "tier": cohort.tier,
                "source_table": cohort.caption[:200],
            }
        )

    metadata["table_cohort_phenotype_derivation"] = {
        "protocol_version": PROTOCOL_VERSION,
        "attempted": True,
        "applied": bool(applied or stamped),
        "paper_tier_enabled": bool(allow_paper_tier),
        "title_tier_enabled": bool(allow_title_tier),
        "paper_ascertainment_quote": (paper.quote if paper else ""),
        "paper_ascertainment_from_title": bool(paper.from_title) if paper else False,
        "paper_variant_count": len(variants),
        "applied_variant_count": applied,
        "stamped_variant_count": stamped,
        "tables": tables_summary,
        "outcomes": outcomes,
    }
    return result
