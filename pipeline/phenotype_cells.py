"""Read one carrier's phenotype from a clinical table row (gold-free, no model).

Both deterministic table parsers — the routed-table parser
(``pipeline.table_router.parse_routed_table``) and the Markdown fast path
(``ExpertExtractor._parse_markdown_table_variants``) — call
``row_phenotype_status`` when a table lists one carrier per row and the row's
own phenotype cells must decide ``affected`` or ``unaffected``. The module also
holds the header phrases both parsers, and the phenotype guard, read as a
printed per-variant count of unaffected carriers.

The standard is defensible, not maximal: a cell that does not clearly state
this carrier's own phenotype yields ``None``, and an explicit negative counts
only under a header about this carrier's phenotype.
"""

from __future__ import annotations

import re
from typing import Iterable, Optional

#: Column headers that name a per-variant count of carriers without the
#: phenotype, beyond plain "unaffected"/"asymptomatic". Read as unaffected
#: columns by both table parsers, and as a sourced unaffected label by the
#: phenotype guard so a printed zero under them is kept.
EXPLICIT_UNAFFECTED_HEADER_PHRASES: tuple[str, ...] = (
    "not affected",
    "non-affected",
    "non affected",
    "nonaffected",
    "healthy carriers",
    "phenotype-negative",
    "phenotype negative",
    "g+/p-",
    "g+p-",
    "non-penetrant",
    "nonpenetrant",
)
#: The same phrases as alphanumeric keys for header matchers that strip every
#: other character; keys too short to be specific ("gp") are left out.
EXPLICIT_UNAFFECTED_HEADER_KEYS: tuple[str, ...] = tuple(
    dict.fromkeys(
        key
        for key in (
            re.sub(r"[^a-z0-9]+", "", phrase)
            for phrase in EXPLICIT_UNAFFECTED_HEADER_PHRASES
        )
        if len(key) >= 6
    )
)

# A statement that can only mean "this carrier does not have the phenotype".
# It decides its clause wherever it appears: "asymptomatic LQT2 carrier" is
# the genotype-positive, phenotype-negative row these tables exist to report.
_UNAFFECTED_STATEMENT_RE = re.compile(
    r"\b(?:unaffected|asymptomatic|non[\s-]?affected|not\s+affected|"
    r"symptom[\s-]?free|"
    r"phenotyp(?:e|ically)[\s-]+(?:negative|normal|unaffected)|"
    r"clinically\s+(?:unaffected|asymptomatic|normal|silent|negative)|"
    r"(?:healthy|silent)\s+carriers?|non[\s-]?penetrant)\b"
    r"|\bG\s*\+\s*/?\s*P\s*[-−–](?![\w+])",
    re.IGNORECASE,
)
# "No symptoms", "No clinical phenotype", "No disease" state a status only as
# the whole clause. Followed by another word they describe a course or an
# outcome ("No disease progression", "No disease recurrence", "No
# disease-related events"), which a treated patient has too.
_NO_PHENOTYPE_CLAUSE_RE = re.compile(
    r"^no\s+(?:clinical\s+)?(?:symptoms?|phenotype|disease)$", re.IGNORECASE
)
# "healthy", "normal" and "control" are ordinary assay and cohort English
# ("normal trafficking", "rate control"). They state a status only as a whole
# clause naming the person ("Healthy", "Living control", "normal subject").
_STATUS_PHRASE_RE = re.compile(
    r"^(?:(?:healthy|living|normal|unaffected)\s+)?controls?"
    r"(?:\s+(?:individuals?|subjects?|persons?))?$"
    r"|^(?:healthy|normal)(?:\s+(?:individuals?|subjects?|persons?|volunteers?|"
    r"relatives?))?$",
    re.IGNORECASE,
)
# Anywhere else, "healthy" or "control" next to other words ("Breast/ovary or
# healthy") describes more than one person or more than one state: no status.
_MIXED_STATUS_WORD_RE = re.compile(r"\b(?:healthy|controls?)\b", re.IGNORECASE)
# "normal ECG", "QTc normal": an assessed normal finding, not a status term.
_NORMAL_FINDING_RE = re.compile(r"\bnormal\b", re.IGNORECASE)
# A bare answer states the carrier's status only under a header that names the
# phenotype or the diagnosis itself: "Negative" under "Phenotype", "None" under
# "Diagnosis". Under a symptom, feature or presentation header it says only
# that the carrier had no symptoms, and a symptom-free carrier can be a
# diagnosed patient (an asymptomatic proband with a prolonged QTc). Under
# "Family screening supportive of diagnosis" it says nothing about the carrier.
# "N" is the "No" of a Y/N column.
_BARE_NEGATIVE_RE = re.compile(
    r"^(?:no|n|none|nil|negative|neg|absent)$", re.IGNORECASE
)
_STATUS_HEADER_RE = re.compile(
    r"^(?:(?:clinical\s+|final\s+)?(?:phenotypes?|diagnos[ie]s)"
    r"|(?:affection|disease|phenotype|phenotypic|clinical)\s+status)"
    r"(?:\s+(?:according\s+to|per|by)\s+.+)?$",
    re.IGNORECASE,
)
# Words that make a column about someone or something other than this
# carrier's phenotype: a genetic test ("negative" there is a test result), a
# variant classification or the database it comes from ("Clinically relevant
# (BIC)", "Clinical class (ACMG)", "Clinical designation"), testing criteria
# ("Clinical criteria: HBOC"), the family, parents or other relatives.
_OTHER_SUBJECT_WORDS = (
    r"genetic|molecular|genotyp\w*|importance|relevan(?:ce|t)|interpretation|"
    r"significance|pathogenicity|classif\w*|class|designation|criteri(?:a|on)|"
    r"clinvar|acmg|bic|hgmd|lovd|"
    r"famil(?:y|ies)|relatives?|parents?|parental|mothers?|fathers?|siblings?|"
    r"offspring|screening"
)
_OTHER_SUBJECT_RE = re.compile(rf"\b(?:{_OTHER_SUBJECT_WORDS})\b", re.IGNORECASE)
# How this carrier's own status was judged ("Clinical status according to the
# 2010 Task Force criteria") does not change the column's subject.
_SUBJECT_QUALIFIER_RE = re.compile(
    r"\s*\(?\b(?:according\s+to|based\s+on)\b.*$", re.IGNORECASE
)
# A header whose whole subject is an age, a date or the sex ("Age at
# diagnosis", "Age/sex", "Age, years", "Year of birth"). Beside another subject
# ("Gender, tumor type and age at diagnosis") the column keeps it.
_AGE_SEX_PART_RE = re.compile(
    r"^(?:mean\s+|median\s+)?(?:age|year|date|sex|gender)\b", re.IGNORECASE
)
_UNIT_PART_RE = re.compile(
    r"^(?:years?|yrs?|y|months?|mo|days?|mean|median|range|sd|iqr|n|%)$",
    re.IGNORECASE,
)
_HEADER_PART_SPLIT_RE = re.compile(r"\s*(?:[/,;&+]|\band\b)\s*", re.IGNORECASE)
# "Age at diagnosis of LQTS", "Age of diagnosis of breast cancer", "Age at
# onset of AF", "Age at first diagnosis of breast cancer": the column dates this
# carrier's own diagnosis of a named condition. A bare "Age at diagnosis" or
# "Age at onset" names nothing and stays an age column, as does a qualifier in
# the condition's place ("Age at first diagnosis", "Age at clinical
# diagnosis", "Age at the onset").
_DIAGNOSIS_AGE_HEADER_RE = re.compile(
    r"^age\s+(?:at|of)\s+(?:the\s+)?(?:(?:first|1st|initial|clinical|final|last)\s+)?"
    r"(?:diagnosis|onset)\s+(?:of|with)\s+(?P<named>.+)$"
    r"|^age\s+at\s+(?P<prefixed>.+?)\s+(?:diagnosis|onset)$",
    re.IGNORECASE,
)
# Written before "diagnosis" or "onset", a condition is read only when it names
# a disease, a cancer or the symptoms ("Age at breast cancer diagnosis", "Age at
# symptom onset"): that slot far more often holds a qualifier ("first",
# "clinical", "DNA", "predictive").
_DISEASE_WORD_RE = re.compile(
    r"\b(?:cancers?|carcinomas?|tumou?rs?|malignanc(?:y|ies)|neoplasms?|"
    r"diseases?|syndromes?|symptoms?)\b",
    re.IGNORECASE,
)
# Anywhere in a dated header, these make it about something other than this
# carrier's diagnosis: a genetic, predictive, presymptomatic or cascade
# diagnosis, carrier status, someone else (a family member, the proband, the
# kindred), or an age that may be a censoring age ("or at last follow-up").
_NOT_A_CONDITION_RE = re.compile(
    rf"\b(?:{_OTHER_SUBJECT_WORDS}|mutations?|variants?|test(?:ing)?|"
    rf"sequencing|dna|predictive|pre[\s-]?symptomatic|cascade|carriers?|fm|"
    rf"proband|index|kindred|follow[\s-]?up|censor\w*|death)\b",
    re.IGNORECASE,
)
# An age, and nothing else: a number with an optional comparator, range and
# unit ("47", "<1", "45-50", "3 months", "5 years 3 months", "age 70"), or a
# neonatal word; one or several of them ("41, 52" for two primaries).
_AGE_UNIT = r"(?:y|yrs?|years?|yo|mo|mos|months?|wks?|weeks?|d|days?|h|hrs?|hours?)"
_AGE = (
    rf"(?:age\s*)?(?:[<>≤≥~]\s*)?\d+(?:[.,]\d+)?"
    rf"(?:\s*(?:-|–|—|to)\s*\d+(?:[.,]\d+)?)?"
    rf"(?:\s*{_AGE_UNIT}\.?(?:\s+\d+(?:[.,]\d+)?\s*{_AGE_UNIT}\.?)?(?:\s+old)?)?"
    rf"|(?:at\s+)?(?:birth|neonat\w*|newborn|infan\w*|fetal|fetus|in\s+utero|"
    rf"prenatal|antenatal|perinatal|childhood)"
)
_AGE_RE = re.compile(
    rf"^(?:{_AGE})(?:\s*(?:[,;/&]|\band\b)\s*(?:{_AGE}))*$", re.IGNORECASE
)
# Cells that state no phenotype at all: missing-data placeholders, variant
# classifications and genotype labels.
_FILLER_RE = re.compile(
    r"^(?:unknown|unk|uncertain|unclear|undetermined|not\s+(?:known|reported|"
    r"available|done|determined|assessed|evaluated|examined|tested|applicable|"
    r"recorded|specified)|n\s*/\s*[ad]|n\.?\s?[ad]\.?|n\.?r\.?|nan|null|"
    r"none\s+reported|no\s+(?:data|information)|missing|pending|vus|vous|uv|"
    r"(?:variant\s+of\s+)?(?:uncertain|unknown)\s+significance|"
    r"(?:likely\s+)?(?:pathogenic|benign)|(?:mutation\s+|variant\s+)?carriers?|"
    r"heterozygous|homozygous|het|hom|no|n|none|nil|negative|neg|absent)$",
    re.IGNORECASE,
)
# The carrier's sex, written beside the phenotype in a combined column.
_SEX_RE = re.compile(
    r"^(?:m|f|male|female|man|woman|men|women|boy|girl)$", re.IGNORECASE
)
# Placeholder wording anywhere in the cells has always left the row
# unphenotyped.
_UNINFORMATIVE_RE = re.compile(
    r"\b(?:unknown|uncertain|not reported|n/?a|nan|null|none)\b", re.IGNORECASE
)
# A clause that only denies a finding ("no syncope", "not relevant").
_DENIED_CLAUSE_RE = re.compile(
    r"^(?:no|not|without|free\s+of|denie[sd]|negative\s+for|absence\s+of|absent)"
    r"\s+[a-z]",
    re.IGNORECASE,
)
# A denied finding anywhere in a cell ("normal ECG, no syncope", "LQT2 without
# arrhythmic events") keeps that cell from naming the carrier affected: the
# condition word may be the denied one, or a genotype label beside a
# phenotype-negative carrier. The negator must be followed by a word, so an
# ordinal ("Patient No. 3") is not read as a denial.
_DENIED_FINDING_RE = re.compile(
    r"\b(?:no|without|free\s+of|denie[sd]|negative\s+for|absence\s+of)\s+[a-z]"
    r"|\bnone\b",
    re.IGNORECASE,
)
# Pedigree positions and person labels inside a phenotype cell.
_PERSON_LABEL_RE = re.compile(
    r"^(?:[IVX]+\s*[:.\-]\s*\d+|proband|index(?:\s+case)?|case\s*\d+|"
    r"patient\s*\d+)$",
    re.IGNORECASE,
)
# A bare measurement ("QTc 470 ms") is a finding, not a condition name. An age
# is neither (see ``_AGE_RE``).
_MEASUREMENT_CLAUSE_RE = re.compile(
    r"^(?:(?:qtc[bf]?|qt(?:\s+interval)?|hr|heart\s+rate|lvef|ef|pr|qrs|bmi)"
    r"\s*[:=]?\s*)?[<>≤≥~]?\s*\d+(?:[.,]\d+)?(?:\s*[–-]\s*\d+(?:[.,]\d+)?)?\s*"
    r"(?:ms|msec|bpm|%|mm|cm|kg)?$",
    re.IGNORECASE,
)
_CLAUSE_SPLIT_RE = re.compile(
    r"[;,]|\.\s+|\s+(?:and|with|plus)\s+|\s+\+\s+", re.IGNORECASE
)
# A parenthetical or bracketed aside inside a cell.
_ASIDE_RE = re.compile(r"\(([^)]*)\)|\[([^\]]*)\]")
# An aside about a relative ("mother unaffected") is not about this carrier.
_RELATIVE_RE = re.compile(
    r"\b(?:mothers?|fathers?|parents?|sisters?|brothers?|siblings?|sons?|"
    r"daughters?|child(?:ren)?|offspring|aunts?|uncles?|cousins?|grand\w+|"
    r"nieces?|nephews?|twins?|relatives?|famil(?:y|ies))\b",
    re.IGNORECASE,
)
# An aside that only repeats the unit of an age ("47 (years)").
_UNIT_ASIDE_RE = re.compile(
    r"\(\s*(?:y|yrs?|years?|mo|months?|d|days?)\s*\)", re.IGNORECASE
)


def _clean(value: Optional[str]) -> str:
    """Drop markdown emphasis, parentheticals and trailing footnote markers."""
    text = re.sub(r"[*_]+", " ", value or "")
    text = re.sub(r"\([^)]*\)|\[[^\]]*\]", " ", text)
    text = re.sub(r"\s+", " ", text).strip(" .:")
    return re.sub(r"(?:\s+[a-z]|[†‡§¶#⁎]+)$", "", text).strip()


def _unemphasized(value: Optional[str]) -> str:
    """Drop markdown emphasis only, keeping parenthetical source notes."""
    return re.sub(r"[*_]+", " ", value or "")


def _is_age(value: Optional[str]) -> bool:
    """Whether a cell holds an age and nothing else.

    A bare zero is left out: tables use it for "no" as often as for an age.
    """
    text = _UNIT_ASIDE_RE.sub(" ", _unemphasized(value))
    text = re.sub(r"\s+", " ", text).strip(" .:")
    text = re.sub(r"(?:\s+[a-c]|[†‡§¶#⁎]+)$", "", text).strip()
    return bool(_AGE_RE.match(text)) and not re.fullmatch(r"0+(?:[.,]0+)?", text)


def _states_negative(clause: str, status_header: bool = False) -> bool:
    """Whether one cleaned clause states the carrier does not have the phenotype."""
    return bool(
        _UNAFFECTED_STATEMENT_RE.search(clause)
        or _NO_PHENOTYPE_CLAUSE_RE.match(clause)
        or _STATUS_PHRASE_RE.match(clause)
        or (status_header and _BARE_NEGATIVE_RE.match(clause))
    )


def _is_age_or_sex_only(cleaned_header: str) -> bool:
    """Whether every part of a header is an age, a date or the sex."""
    parts = [part for part in _HEADER_PART_SPLIT_RE.split(cleaned_header) if part]
    return (
        bool(parts)
        and bool(_AGE_SEX_PART_RE.match(parts[0]))
        and all(
            _AGE_SEX_PART_RE.match(part) or _UNIT_PART_RE.match(part) for part in parts
        )
    )


def is_diagnosis_age_header(header: Optional[str]) -> bool:
    """Whether the column dates this carrier's diagnosis of a named condition."""
    match = _DIAGNOSIS_AGE_HEADER_RE.match(_clean(header))
    if not match:
        return False
    if match.group("named") is not None:
        names_condition = bool(re.search(r"[A-Za-z]", match.group("named")))
    else:
        names_condition = bool(_DISEASE_WORD_RE.search(match.group("prefixed")))
    return names_condition and not _NOT_A_CONDITION_RE.search(_unemphasized(header))


def is_non_phenotype_subject_header(header: Optional[str]) -> bool:
    """Whether a phenotype-looking column is about something else.

    True for a genetic or molecular test, a variant classification or the
    database it comes from (parenthetical source notes included), testing
    criteria, the family, parents or other relatives, and a column whose whole
    subject is an age, a date or the sex; never for an age column dating this
    carrier's diagnosis of a named condition.
    """
    if is_diagnosis_age_header(header):
        return False
    subject = _SUBJECT_QUALIFIER_RE.sub("", _unemphasized(header))
    return bool(_OTHER_SUBJECT_RE.search(subject)) or _is_age_or_sex_only(
        _clean(subject)
    )


def row_phenotype_status(cells: Iterable[tuple[str, str]]) -> Optional[str]:
    """Read one carrier's status from the (header, cell) pairs of its row.

    Columns about something other than this carrier's phenotype (see
    ``is_non_phenotype_subject_header``) are skipped. Returns ``"unaffected"``
    for an explicit negative statement, ``"affected"`` when a cell names a
    condition or a finding, or a column dating the diagnosis of a named
    condition holds an age, and ``None`` when the cells hold only placeholders,
    classifications, genotype labels, denied findings, normal findings, the
    sex, an age, or bare answers ("No", "N", "Neg") under a header that names
    neither the phenotype nor the diagnosis (a symptom or presentation column
    included), or when a negative statement and a named condition contradict
    each other in the same row (relatives described in one cell, a diagnosis
    beside a symptom-free note, or a negative aside: "LQTS (asymptomatic)",
    "LQTS (mother unaffected)"). A relative's negative aside never makes the
    carrier unaffected.
    """
    negative = condition = evidence = dated = relative_negative = False
    texts: list[str] = []
    for header, cell in cells:
        cell = cell or ""
        if is_non_phenotype_subject_header(header):
            continue
        if is_diagnosis_age_header(header):
            # Only an age dates the diagnosis, and an explicit negative standing
            # alone denies it. Anything else there ("NA", "Alive, 62",
            # "Censored at 55", a negative beside an age) is no information.
            if _is_age(cell):
                condition = dated = True
            elif not re.search(r"\d", cell) and _states_negative(_clean(cell)):
                negative = True
            continue
        if not re.search(r"[A-Za-z]", cell):
            continue
        texts.append(cell)
        status_header = bool(_STATUS_HEADER_RE.match(_clean(header)))
        denied = bool(_DENIED_FINDING_RE.search(cell))
        # An explicit negative aside contradicts the condition named beside it
        # ("LQTS (asymptomatic)"); one about a relative ("LQTS (mother
        # unaffected)") does only that. An aside never names a condition of its
        # own, and "(normal)" or "(healthy)" there qualifies a finding.
        for aside in (first or second for first, second in _ASIDE_RE.findall(cell)):
            for piece in _CLAUSE_SPLIT_RE.split(aside):
                aside_clause = _clean(piece)
                if _UNAFFECTED_STATEMENT_RE.search(
                    aside_clause
                ) or _NO_PHENOTYPE_CLAUSE_RE.match(aside_clause):
                    if _RELATIVE_RE.search(aside_clause):
                        relative_negative = True
                    else:
                        negative = True
        for clause in _CLAUSE_SPLIT_RE.split(_ASIDE_RE.sub(" ", cell)):
            cleaned = _clean(clause)
            if not re.search(r"[A-Za-z]", cleaned):
                continue
            if _states_negative(cleaned, status_header):
                negative = True
            elif (
                _FILLER_RE.match(cleaned)
                or _DENIED_CLAUSE_RE.match(cleaned)
                or _PERSON_LABEL_RE.match(cleaned)
                or _NORMAL_FINDING_RE.search(cleaned)
                or _SEX_RE.match(cleaned)
                or _is_age(cleaned)
            ):
                continue
            elif _MIXED_STATUS_WORD_RE.search(cleaned):
                negative = condition = True
            elif _MEASUREMENT_CLAUSE_RE.match(cleaned):
                evidence = evidence or not denied
            else:
                condition = True
                evidence = evidence or not denied
    if negative:
        return None if condition else "unaffected"
    if relative_negative and condition:
        return None
    if dated:
        return "affected"
    if _UNINFORMATIVE_RE.search(" ".join(texts)):
        return None
    return "affected" if evidence else None
