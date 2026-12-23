"""Read one carrier's phenotype from a clinical table row (gold-free, no model).

Both deterministic table parsers — the routed-table parser
(``pipeline.table_router.parse_routed_table``) and the Markdown fast path
(``ExpertExtractor._parse_markdown_table_variants``) — read a row this way when
a table lists one carrier per row and the row's own cells must decide
``affected`` or ``unaffected``: ``row_phenotype_columns`` picks, from the
table's headers, every column that describes this carrier's own phenotype, and
``row_phenotype_status`` reads all of those cells together, so the two parsers
give one answer for one row. The module also holds the header phrases both
parsers, and the phenotype guard, read as a printed per-variant count of
unaffected carriers.

The standard is defensible, not maximal: a cell that does not clearly state
this carrier's own phenotype yields ``None``, and an explicit negative counts
only under a header about this carrier's phenotype.
"""

from __future__ import annotations

import re
from functools import lru_cache
from typing import Iterable, Optional, Sequence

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
#: other character; keys too short to be specific ("gp") are left out, which is
#: why ``names_genotype_positive_phenotype_negative`` reads the signed form.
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
# "G+/P-", "G+P-", "G+ / P−": genotype-positive, phenotype-negative.
_SIGNED_UNAFFECTED_RE = re.compile(
    r"(?<![A-Za-z0-9])G\s*\+\s*/?\s*P\s*[-−–](?![\w+])", re.IGNORECASE
)

# A statement that can only mean "this carrier does not have the phenotype".
# It decides its clause wherever it appears: "asymptomatic LQT2 carrier" is
# the genotype-positive, phenotype-negative row these tables exist to report.
_UNAFFECTED_STATEMENT_RE = re.compile(
    r"\b(?:unaffected|asymptomatic|non[\s-]?affected|not\s+affected|"
    r"non[\s-]?symptomatic|symptom[\s-]?free|"
    r"phenotyp(?:e|ically)[\s-]+(?:negative|normal|unaffected)|"
    r"clinically\s+(?:unaffected|asymptomatic|normal|silent|negative)|"
    r"(?:healthy|silent)\s+carriers?|non[\s-]?penetrant)\b"
    r"|\bG\s*\+\s*/?\s*P\s*[-−–](?![\w+])",
    re.IGNORECASE,
)
# A negator anywhere in front of a negative statement in the same clause ("Not
# phenotype-negative", "no longer asymptomatic", "Not considered to be
# phenotype-negative", "No evidence of being unaffected") leaves the status
# open: how far the denial reaches cannot be read reliably. "No." before a
# number is an ordinal.
_NEGATOR_BEFORE_RE = re.compile(
    r"\b(?:not|never|nor|neither|no(?!\.\s*\d)|none|without|cannot|unlikely|"
    r"doubt\w*|den(?:y|ies|ied)|exclud\w+|ruled?\s+out|lack\w*|absence|"
    r"fail\w*)\b|n['’]t\b",
    re.IGNORECASE,
)
# Uncertainty about the status a cell states ("Unaffected?", "Probably
# unaffected", "Presumed unaffected", "possibly non-penetrant", "Possible
# LQTS", "LQTS (borderline)"). A question mark counts only after a word, since
# converted PDFs print "?" for symbols they cannot render ("QTc ?470 ms").
_HEDGE_RE = re.compile(
    r"[A-Za-z]\s*\?(?=\s*(?:$|[),;/\]]))|^\s*\?"
    r"|\b(?:probabl[ey]|possibl[ey]|presum\w*|suspect\w*|suspicio\w*|"
    r"likely(?!\s+(?:pathogenic|benign))|unlikely|apparent(?:ly)?|seemingly|"
    r"reportedly|supposedly|questionabl[ey]|doubtful|unconfirmed|"
    r"not\s+confirmed|borderline|equivocal|indeterminate|by\s+history|"
    r"self[\s-]?reported)\b",
    re.IGNORECASE,
)
# An unaffected label is a clinical finding: one written beside an unknown, or
# beside a note that the carrier was not or never examined or that the status
# was not established ("Unaffected (not examined)", "Unaffected (never
# examined)", "Unaffected (status not established)", "Unaffected (unknown)",
# "Asymptomatic (status uncertain)", "Unaffected (no clinical data)"), does not
# establish one.
_UNEXAMINED_RE = re.compile(
    r"\b(?:unknown|uncertain|unclear|undetermined|unexamined|unevaluated|"
    r"unestablished|unverified|undocumented|unassessed|untested|unscreened|"
    r"(?:not|never)\s+(?:(?:yet|clinically|fully|formally|been|being)\s+)*"
    r"(?:examined|evaluated|assessed|investigated|studied|phenotyped|tested|"
    r"screened|seen|determined|established|verified|documented|ascertained|"
    r"known|clear|available|done|recorded|reported|specified)|"
    r"(?:status|phenotype|diagnosis)\s+(?:(?:is|was|has|had|been)\s+)*"
    r"(?:not|never)|"
    r"no\s+(?:clinical\s+)?(?:data|information|records?|examination|"
    r"evaluation|assessment|follow[\s-]?up)|declined|refused|awaiting|pending)\b",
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
    r"|^healthy(?:\s+(?:individuals?|subjects?|persons?|volunteers?|relatives?))?$"
    r"|^normal\s+(?:individuals?|subjects?|persons?|volunteers?|relatives?)$",
    re.IGNORECASE,
)
# A bare "Normal" is a status only under a status header ("Phenotype: Normal");
# under any other header it reports an assessed finding ("ECG findings:
# Normal"), not the carrier's status.
_BARE_NORMAL_RE = re.compile(r"^normal$", re.IGNORECASE)
# Anywhere else, "healthy" or "control" next to other words ("Breast/ovary or
# healthy") describes more than one person or more than one state: no status.
_MIXED_STATUS_WORD_RE = re.compile(r"\b(?:healthy|controls?)\b", re.IGNORECASE)
# "normal ECG", "QTc normal": an assessed normal finding, not a status term.
_NORMAL_FINDING_RE = re.compile(r"\bnormal\b", re.IGNORECASE)
# A bare answer states the carrier's status only under a header that names the
# phenotype or the diagnosis itself: "Negative" under "Phenotype", "None" under
# "Diagnosis". Under a symptom, feature or presentation header it says only
# that the carrier had no symptoms, and a symptom-free carrier can be a
# diagnosed patient (an asymptomatic proband with a prolonged QTc). "N" is the
# "No" of a Y/N column.
_BARE_NEGATIVE_RE = re.compile(
    r"^(?:no|n|none|nil|negative|neg|absent)$", re.IGNORECASE
)
# Under a header that itself states the negative ("Asymptomatic (Y/N)",
# "Symptom-free", "Phenotype-negative"), a bare answer is inverted: "Yes" there
# means the carrier has no symptoms. Such answers are not read at all.
_BARE_ANSWER_RE = re.compile(
    r"^(?:yes|y|no|n|none|nil|negative|neg|positive|pos|present|absent|"
    r"true|false)$",
    re.IGNORECASE,
)
_STATUS_HEADER_RE = re.compile(
    r"^(?:(?:clinical\s+|final\s+)?(?:phenotypes?|diagnos[ie]s)"
    r"|(?:affection|disease|phenotype|phenotypic|clinical)\s+status)"
    r"(?:\s+(?:according\s+to|per|by)\s+.+)?$",
    re.IGNORECASE,
)
# Header words that name this carrier's phenotype: the phenotype, a diagnosis,
# symptoms, the presentation or manifestations, the clinical features,
# findings or signs, the carrier's own clinical or cancer history ("Clinical
# history: Breast, Ovarian"; a "Medical history" lists other conditions and is
# not read) or cardiac events ("Clinical events: Syncope").
# A bare "clinical" does not ("Clinical course", "Clinical data", "Clinically
# relevant", "Clinical significance"), and neither does an assessed test's
# findings ("ECG findings"). A converter glues a superscript footnote letter
# onto the header's last word ("Clinical Historyc"), so one letter may follow
# the name at the end of the header.
_NAME_END = r"(?:\b|(?=[a-z]\s*$))"
_PHENOTYPE_NAME_RE = re.compile(
    r"phenotyp|diagnos(?:is|es|ed)|symptom|presentation|manifestation"
    r"|\bclinical(?:ly)?\s+(?:features?|findings?|signs?|characteristics?|"
    rf"picture){_NAME_END}"
    r"|\b(?:clinical|personal|cancer|tumou?r|disease)\s+"
    rf"histor(?:y|ies){_NAME_END}"
    r"|\b(?:clinical|cardiac|cardiovascular|arrhythmi\w*|syncopal)\s+"
    rf"events?{_NAME_END}",
    re.IGNORECASE,
)
# A spreadsheet title promoted into the header row ("eTable 3. Mutation
# carrier rates ... with and without a diagnosis of diabetes") is a caption,
# not a column name.
_TITLE_HEADER_RE = re.compile(
    r"^\s*(?:e?table|supplement\w*|figure|fig\.|appendix)\b", re.IGNORECASE
)
_MAX_PHENOTYPE_HEADER_WORDS = 12
# Words that make a column about someone or something other than this
# carrier's phenotype: a genetic test ("negative" there is a test result), a
# variant classification, the database it comes from ("Clinically relevant
# (BIC)", "Clinical class (ACMG)", "Clinical designation") or a prediction,
# testing criteria ("Clinical criteria: HBOC"), a prenatal or preimplantation
# diagnosis (a test of the pregnancy), what other reports or the literature
# describe for the variant ("Other reported phenotypes"), the family, the
# kindred, a spouse, parents or other relatives.
_OTHER_SUBJECT_WORDS = (
    r"genetic|molecular|genotyp\w*|importance|relevan(?:ce|t)|interpretation|"
    r"(?:pre|ante)natal\s+diagnos\w+|pre[\s-]?implantation|"
    r"other\s+reported|previously|literature|published|omim|"
    r"significance|pathogenicity|classif\w*|class|designation|criteri(?:a|on)|"
    r"clinvar|acmg|bic|hgmd|lovd|predict\w*|"
    r"famil(?:y|ies)|relatives?|parents?|parental|mothers?|fathers?|siblings?|"
    r"sisters?|brothers?|sons?|daughters?|child(?:ren)?|offspring|aunts?|"
    r"uncles?|cousins?|grand(?:ma|pa|mothers?|fathers?|parents?|sons?|daughters?|"
    r"child(?:ren)?|nieces?|nephews?|uncles?|aunts?)|"
    r"nieces?|nephews?|twins?|kindreds?|spouses?|"
    r"partners?|husbands?|wi(?:fe|ves)|screening"
)
_OTHER_SUBJECT_RE = re.compile(rf"\b(?:{_OTHER_SUBJECT_WORDS})\b", re.IGNORECASE)
# "Phenotype of the proband", "Phenotype in index case": in a table of
# relatives, the proband is someone else. "Proband phenotype" in a table of
# probands is this carrier's own column and stays readable.
_ANOTHER_PERSON_RE = re.compile(
    r"\b(?:of|in|for)\s+(?:the\s+)?(?:probands?|index"
    r"(?:\s+(?:cases?|patients?|subjects?))?)\b",
    re.IGNORECASE,
)
# What a phenotype-named column reports when it is not the carrier's status:
# the course, outcome or prognosis, a treatment, an evaluation or test, the
# method of diagnosis ("Methods of diagnosis: Sanger sequencing"), the
# availability of data, or free notes. A history counts only as the carrier's
# own clinical or cancer history (see ``_PHENOTYPE_NAME_RE``); the family's
# history is another subject.
_NON_PHENOTYPE_ASPECT_RE = re.compile(
    r"\b(?:course|outcomes?|prognosis|follow[\s-]?ups?|evolution|progression|"
    r"response|treat\w*|therap\w*|management|interventions?|surger\w*|"
    r"surgical|medications?|drugs?|devices?|icds?|implant\w*|evaluat\w*|"
    r"examinations?|exams?|assessments?|investigations?|work[\s-]?ups?|"
    r"tests?|testing|tested|methods?|techniques?|modalit(?:y|ies)|data|"
    r"available|availability|notes?|comments?|"
    r"remarks?|references?|sources?|pre[\s-]?symptomatic|adverse)\b",
    re.IGNORECASE,
)
# When the carrier was assessed ("Phenotype at last follow-up", "Symptoms at
# presentation") does not change the column's subject.
_TIME_QUALIFIER_RE = re.compile(
    r"\s+(?:at|during|on)\s+(?:the\s+)?(?:(?:last|latest|first|initial|most\s+"
    r"recent|time\s+of)\s+)?(?:examination|exam|evaluation|assessment|"
    r"follow[\s-]?up|visit|contact|presentation|diagnosis|enrol\w*|inclusion|"
    r"study\s+entry)\b.*$",
    re.IGNORECASE,
)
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
# diagnosis", "Age at the onset"). Only a unit or an abbreviation may follow
# the condition: "Age at diagnosis of breast cancer (sister)", "... or last
# contact" and "... (age at last contact if unaffected)" do not date it.
_DIAGNOSIS_AGE_HEADER_RE = re.compile(
    r"^age\s+(?:at|of)\s+(?:the\s+)?(?:(?:first|1st|initial|clinical)\s+)?"
    r"(?:diagnosis|onset)\s+of\s+(?P<named>.+)$"
    r"|^age\s+at\s+(?P<prefixed>.+?)\s+(?:diagnosis|onset)$",
    re.IGNORECASE,
)
# A parenthetical that only gives the unit or the summary statistic ("(years)",
# "(Mean, SD)", "(median, range)"), or abbreviates the condition ("(AF)").
_UNIT_PARENTHETICAL_RE = re.compile(
    r"(?i:\s*[(\[]\s*(?:in\s+)?(?:(?:years?|yrs?|y|months?|mos?|days?|mean|"
    r"median|range|sd|iqr|n|%|±|\+/-|min|max)[\s,;/±\-–]*)+[)\]])"
    r"|\s*\(\s*[A-Z][A-Z0-9-]{1,7}\s*\)"
)
_UNIT_SUFFIX_RE = re.compile(r"\s*,\s*(?:in\s+)?(?:years?|yrs?|y)\.?$", re.IGNORECASE)
# Written before "diagnosis" or "onset", a condition is read only when it names
# a disease, a cancer or the symptoms ("Age at breast cancer diagnosis", "Age at
# symptom onset"): that slot far more often holds a qualifier ("first",
# "clinical", "DNA", "predictive"). Alternatives ("ovarian cancer or primary
# peritoneal cancer") are read only when each one names a disease this way.
_DISEASE_WORD_RE = re.compile(
    r"\b(?:cancers?|carcinomas?|tumou?rs?|malignanc(?:y|ies)|neoplasms?|"
    r"diseases?|syndromes?|symptoms?)\b",
    re.IGNORECASE,
)
_ALTERNATIVE_SPLIT_RE = re.compile(r"\s+(?:and/)?or\s+|\s*/\s*", re.IGNORECASE)
# Anywhere in a dated header, these make it about something other than this
# carrier's diagnosis: a genetic, predictive, presymptomatic or cascade
# diagnosis, carrier status, someone else (a relative, the proband, the
# kindred, a spouse), an age that may be a censoring or contact age ("or at
# last follow-up", "/current age", "or age at interview", "if unaffected",
# "or cancer-free age"), the timing of a treatment ("with chemotherapy"), or a
# life event that is no diagnosis ("Age at onset of menopause").
_NOT_A_CONDITION_RE = re.compile(
    rf"\b(?:{_OTHER_SUBJECT_WORDS}|mutations?|variants?|test(?:ing)?|"
    rf"sequencing|dna|predictive|pre[\s-]?symptomatic|cascade|carriers?|fm|"
    rf"proband|index|follow[\s-]?up|censor\w*|death|last|latest|current|"
    rf"present|interview\w*|contact|visits?|exam\w*|evaluat\w*|assess\w*|"
    rf"enrol\w*|entry|inclusion|recruit\w*|ascertain\w*|sampling|study|survey|"
    rf"if|unaffected|treat\w*|therap\w*|chemo\w*|surger\w*|surgical|"
    rf"operation|transplant\w*|medications?|drugs?|implant\w*|icd|devices?|"
    rf"free|without|healthy|alive|menopaus\w*|menarche|puberty|pregnan\w*|"
    rf"childbirth|smok\w*|alcohol\w*|drinking|contracepti\w*)\b",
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
    r"(?:likely\s+)?(?:pathogenic|benign)|(?:(?:common|rare|benign)\s+)?"
    r"polymorphism|(?:mutation\s+|variant\s+)?carriers?|"
    r"heterozygous|homozygous|het|hom|no|n|none|nil|negative|neg|absent)$",
    re.IGNORECASE,
)
# A clause made only of genotype, zygosity, role or relationship words
# ("Heterozygous carrier", "Obligate carrier", "Genotype positive", "Carrier
# only", "Screened relative", "Family member") names no phenotype. A bare
# "Positive" is an answer, not a genotype label, so a role noun is required.
_ROLE_WORD_RE = re.compile(
    r"carriers?|heterozygo\w*|homozygo\w*|hemizygo\w*|compound|het|hom|"
    r"obligate|genotyp\w*|mutations?|mutants?|variants?|alleles?|genes?|"
    r"positive|pos|relatives?|members?|screened|screening|probands?|index|"
    r"cases?|only|of|the|a|an|in|from|by|for|[gm]\+",
    re.IGNORECASE,
)
_ROLE_NOUN_RE = re.compile(
    r"carriers?|genotyp\w*|mutations?|mutants?|variants?|alleles?|genes?|"
    r"relatives?|members?|probands?|index|[gm]\+",
    re.IGNORECASE,
)
# A variant written where the phenotype should be, as in a row shifted under a
# spanning "Phenotype" cell ("c.188 C > T", "p.Ala63Val", "R663C"), names no
# condition. The one-letter protein form needs two digits, so "T2D" stays a
# condition.
_VARIANT_NOTATION_RE = re.compile(
    r"^(?:[cgmnp]\.?|[cgmnp]\.\s*[\dA-Za-z(*?_+-].*|IVS\s*\d+\s*[+-]\s*\d+.*"
    r"|(?:[A-Z][a-z]{2}|[A-Z])\d{2,5}"
    r"(?:[A-Z][a-z]{2}|[A-Z*]|fs\S*|del|dup|ins\S*|ter|stop))$"
)
# A number, however it is written ("0.99999", "-6.23e-05"), names nothing.
_NUMBER_RE = re.compile(r"^[-+−]?\d+(?:[.,]\d+)?(?:e[-+−]?\d+)?$", re.IGNORECASE)
# A clause that reports how the carrier is doing or how they came to be tested,
# not a phenotype: "Alive", "Deceased", "Stable", "Uneventful", "Lost to
# follow-up", "Family screening", "Cascade testing", "Incidental finding".
_NOT_A_FINDING_RE = re.compile(
    r"^(?:alive|living|deceased|dead|died|stable|uneventful|unremarkable|"
    r"lost\s+to\s+follow[\s-]?up|"
    r"(?:(?:family|familial|cascade|genetic|predictive|routine|population|"
    r"pre[\s-]?participation|ecg)\s+)?(?:screening|testing)|"
    r"incidental(?:\s+finding)?)$",
    re.IGNORECASE,
)
# A presymptomatic carrier has no phenotype yet, and the word does not say the
# carrier was examined and found free of it: no status either way.
_PRESYMPTOMATIC_RE = re.compile(r"\bpre[\s-]?symptomatic\b", re.IGNORECASE)
# The carrier's sex, written beside the phenotype in a combined column.
_SEX_RE = re.compile(
    r"^(?:m|f|male|female|man|woman|men|women|boy|girl)$", re.IGNORECASE
)
# Placeholder wording in a cell leaves that cell without a finding of its own.
_UNINFORMATIVE_RE = re.compile(
    r"\b(?:unknown|uncertain|not reported|n/?a|nan|null|none)\b", re.IGNORECASE
)
# A clause that only denies a finding ("no syncope", "never symptomatic",
# "Cancer-free").
_DENIED_CLAUSE_RE = re.compile(
    r"^(?:no|not|never|without|free\s+of|denie[sd]|negative\s+for|absence\s+of|"
    r"absent)\s+[a-z]|^[a-z]+-free\b",
    re.IGNORECASE,
)
# A denied finding anywhere in a cell ("normal ECG, no syncope", "LQT2 without
# arrhythmic events") keeps that cell from naming the carrier affected: the
# condition word may be the denied one, or a genotype label beside a
# phenotype-negative carrier. The negator must be followed by a word, so an
# ordinal ("Patient No. 3") is not read as a denial.
_DENIED_FINDING_RE = re.compile(
    r"\b(?:no|never|without|free\s+of|denie[sd]|negative\s+for|absence\s+of)"
    r"\s+[a-z]|\bnone\b",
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
    r"daughters?|child(?:ren)?|offspring|aunts?|uncles?|cousins?|"
    r"grand(?:ma|pa|mothers?|fathers?|parents?|sons?|daughters?|child(?:ren)?|"
    r"nieces?|nephews?|uncles?|aunts?)|"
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
        or (
            status_header
            and (_BARE_NEGATIVE_RE.match(clause) or _BARE_NORMAL_RE.match(clause))
        )
    )


def _negates_a_negative(clause: str) -> bool:
    """Whether a negator stands in front of a negative statement in the clause."""
    return any(
        _NEGATOR_BEFORE_RE.search(clause[: match.start()])
        for match in _UNAFFECTED_STATEMENT_RE.finditer(clause)
    )


def _is_role_only(clause: str) -> bool:
    """Whether a clause holds only genotype, zygosity, role or relative words."""
    words = re.findall(r"[A-Za-z]+\+?", re.sub(r"['’]s\b", "", clause))
    return (
        bool(words)
        and all(
            _ROLE_WORD_RE.fullmatch(word) or _RELATIVE_RE.fullmatch(word)
            for word in words
        )
        and any(
            _ROLE_NOUN_RE.fullmatch(word) or _RELATIVE_RE.fullmatch(word)
            for word in words
        )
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


def _dated_header_text(header: Optional[str]) -> str:
    """A header without emphasis, unit or abbreviation asides, or footnotes."""
    text = _UNIT_PARENTHETICAL_RE.sub(" ", _unemphasized(header))
    text = re.sub(r"\s+", " ", text).strip(" .:")
    text = re.sub(r"(?:\s+[a-z]|[†‡§¶#⁎]+)$", "", text).strip()
    return _UNIT_SUFFIX_RE.sub("", text).strip(" .:")


def names_genotype_positive_phenotype_negative(header: Optional[str]) -> bool:
    """Whether a header is the signed "G+/P-" (genotype-positive, phenotype-negative).

    Header matchers that keep only letters and digits reduce it to "gp", too
    short to be specific, so the signed form is read before that.
    """
    return bool(_SIGNED_UNAFFECTED_RE.search(_unemphasized(header)))


def is_diagnosis_age_header(header: Optional[str]) -> bool:
    """Whether the column dates this carrier's diagnosis of a named condition."""
    match = _DIAGNOSIS_AGE_HEADER_RE.match(_dated_header_text(header))
    if not match or _NOT_A_CONDITION_RE.search(_unemphasized(header)):
        return False
    named = match.group("named")
    if named is None:
        alternatives = _ALTERNATIVE_SPLIT_RE.split(match.group("prefixed"))
    elif not re.search(r"[A-Za-z]", named) or re.search(r"[()\[\],;:]", named):
        return False
    else:
        alternatives = _ALTERNATIVE_SPLIT_RE.split(named)
        if len(alternatives) == 1:
            return True
    # A later alternative that starts a second age ("or age at ...", "or at
    # ...") is not another name for the condition.
    if any(re.match(r"(?:age|at)\b", part, re.IGNORECASE) for part in alternatives[1:]):
        return False
    return all(_DISEASE_WORD_RE.search(part) for part in alternatives)


def is_non_phenotype_subject_header(header: Optional[str]) -> bool:
    """Whether a phenotype-looking column is about something else.

    True for a genetic or molecular test, a variant classification, the
    database it comes from (parenthetical source notes included) or a
    prediction, testing criteria, the family, the kindred, a spouse, parents or
    other relatives, the proband or index case named as someone else ("of the
    proband"), the course, outcome, treatment, evaluation, test, history, data
    availability or notes, and a column whose whole subject is an age, a date
    or the sex; never for an age column dating this carrier's diagnosis of a
    named condition.
    """
    if is_diagnosis_age_header(header):
        return False
    subject = _SUBJECT_QUALIFIER_RE.sub("", _unemphasized(header))
    return bool(
        _OTHER_SUBJECT_RE.search(subject)
        or _ANOTHER_PERSON_RE.search(subject)
        or _NON_PHENOTYPE_ASPECT_RE.search(_TIME_QUALIFIER_RE.sub("", subject))
    ) or _is_age_or_sex_only(_clean(subject))


@lru_cache(maxsize=4096)
def _is_phenotype_header(header: str) -> bool:
    if is_diagnosis_age_header(header):
        return True
    if is_non_phenotype_subject_header(header):
        return False
    subject = _SUBJECT_QUALIFIER_RE.sub("", re.sub(r"\s+", " ", _unemphasized(header)))
    if (
        _TITLE_HEADER_RE.match(subject)
        or len(subject.split()) > _MAX_PHENOTYPE_HEADER_WORDS
    ):
        return False
    return bool(
        _STATUS_HEADER_RE.match(_clean(header)) or _PHENOTYPE_NAME_RE.search(subject)
    )


def is_phenotype_header(header: Optional[str]) -> bool:
    """Whether a column describes this carrier's own phenotype.

    True for a header naming the phenotype, a diagnosis, symptoms, the
    presentation or manifestations, the clinical features, findings or signs,
    or the affection status, unless the column is about something else (see
    ``is_non_phenotype_subject_header``); and for a column dating this
    carrier's diagnosis of a named condition (see ``is_diagnosis_age_header``).
    """
    return _is_phenotype_header(header or "")


def row_phenotype_columns(
    headers: Sequence[Optional[str]], taken: Iterable[object] = ()
) -> list[int]:
    """Indices of the columns that describe this carrier's own phenotype.

    Both table parsers pass every one of these cells, and only these, to
    ``row_phenotype_status``. ``taken`` holds the columns the parser reads as
    something else (the variant's notation, the gene, a count): whatever its
    header says, such a column holds that in the rows the parser emits (a
    "Phenotype" header over rows shifted under a spanning cell, or over a
    transposed table), so it is never a phenotype column.
    """
    used = {index for index in taken if isinstance(index, int)}
    return [
        index
        for index, header in enumerate(headers)
        if index not in used and is_phenotype_header(header)
    ]


def row_phenotype_status(cells: Iterable[tuple[str, str]]) -> Optional[str]:
    """Read one carrier's status from the (header, cell) pairs of its row.

    Columns that do not describe this carrier's phenotype (see
    ``is_phenotype_header``) are skipped. Returns ``"unaffected"`` for an
    explicit negative statement, ``"affected"`` when a cell names a condition
    or a finding, or a column dating the diagnosis of a named condition holds
    an age, and ``None`` when the cells hold only placeholders,
    classifications, genotype, role or relationship labels, a presymptomatic
    label, a course or vital-status word ("Stable", "Deceased"), denied
    findings, normal findings, a variant's notation, the sex, an age, or bare
    answers ("No", "N", "Neg") under
    a header that names neither the phenotype nor the diagnosis (a symptom or
    presentation column included), or any bare answer under a header that
    itself states the negative ("Asymptomatic (Y/N)").

    It is also ``None`` when a negative statement is negated ("Not
    phenotype-negative"), hedged ("Unaffected?", "Probably unaffected",
    "possibly non-penetrant") or written beside an unknown or an unexamined
    note ("Unaffected (not examined)"), and when a negative statement and a
    named condition or a measurement contradict each other in the same row
    (relatives described in one cell, a diagnosis or a QTc beside a
    symptom-free note, or a negative aside: "LQTS (asymptomatic)",
    "Asymptomatic (QTc 520 ms)", "LQTS (mother unaffected)"). A hedged or
    placeholder cell ("Possible LQTS", "LQTS (uncertain)") names no finding of
    its own, and a relative's negative aside never makes the carrier
    unaffected.
    """
    negative = condition = evidence = dated = relative_negative = False
    measured = open_status = False
    for header, cell in cells:
        cell = cell or ""
        if not is_phenotype_header(header):
            continue
        if is_diagnosis_age_header(header):
            # Only an age dates the diagnosis, and an explicit negative standing
            # alone denies it. Anything else there ("NA", "Alive, 62",
            # "Censored at 55", a negative beside an age) is no information.
            if _is_age(cell):
                condition = dated = True
            elif not re.search(r"\d", cell) and _states_negative(_clean(cell)):
                if (
                    _negates_a_negative(_clean(cell))
                    or _HEDGE_RE.search(cell)
                    or _UNEXAMINED_RE.search(cell)
                ):
                    open_status = True
                else:
                    negative = True
            continue
        if not re.search(r"[A-Za-z]", cell):
            continue
        cleaned_header = _clean(header)
        status_header = bool(_STATUS_HEADER_RE.match(cleaned_header))
        negative_header = _states_negative(cleaned_header)
        denied = bool(_DENIED_FINDING_RE.search(cell))
        cell_negative = cell_evidence = False
        # An explicit negative aside contradicts the condition named beside it
        # ("LQTS (asymptomatic)"); one about a relative ("LQTS (mother
        # unaffected)") does only that. An aside never names a condition of its
        # own, "(normal)" or "(healthy)" there qualifies a finding, and a
        # measurement there ("Asymptomatic (QTc 520 ms)") contradicts a
        # negative.
        for aside in (first or second for first, second in _ASIDE_RE.findall(cell)):
            for piece in _CLAUSE_SPLIT_RE.split(aside):
                aside_clause = _clean(piece)
                if _negates_a_negative(aside_clause):
                    open_status = True
                elif _UNAFFECTED_STATEMENT_RE.search(
                    aside_clause
                ) or _NO_PHENOTYPE_CLAUSE_RE.match(aside_clause):
                    if _RELATIVE_RE.search(aside_clause):
                        relative_negative = True
                    else:
                        cell_negative = True
                elif re.search(r"[A-Za-z]", aside_clause) and (
                    _MEASUREMENT_CLAUSE_RE.match(aside_clause)
                ):
                    measured = True
        for clause in _CLAUSE_SPLIT_RE.split(_ASIDE_RE.sub(" ", cell)):
            cleaned = _clean(clause)
            if not re.search(r"[A-Za-z]", cleaned):
                continue
            if negative_header and _BARE_ANSWER_RE.match(cleaned):
                continue
            if _negates_a_negative(cleaned):
                open_status = True
            elif _RELATIVE_RE.search(cleaned):
                # A clause naming a relative ("mother unaffected", "family
                # history of SCD") is about someone else, as such an aside is.
                if _states_negative(cleaned):
                    relative_negative = True
            elif _states_negative(cleaned, status_header):
                cell_negative = True
            elif (
                _FILLER_RE.match(cleaned)
                or _DENIED_CLAUSE_RE.match(cleaned)
                or _PERSON_LABEL_RE.match(cleaned)
                or _NORMAL_FINDING_RE.search(cleaned)
                or _SEX_RE.match(cleaned)
                or _is_age(cleaned)
                or _NUMBER_RE.match(cleaned)
                or _VARIANT_NOTATION_RE.match(cleaned)
                or _is_role_only(cleaned)
                or _NOT_A_FINDING_RE.match(cleaned)
                or _PRESYMPTOMATIC_RE.search(cleaned)
            ):
                continue
            elif _MIXED_STATUS_WORD_RE.search(cleaned):
                negative = condition = True
            elif _MEASUREMENT_CLAUSE_RE.match(cleaned):
                measured = True
                cell_evidence = cell_evidence or not denied
            else:
                condition = True
                cell_evidence = cell_evidence or not denied
        hedged = bool(_HEDGE_RE.search(cell))
        if cell_negative:
            if hedged or _UNEXAMINED_RE.search(cell):
                open_status = True
            else:
                negative = True
        if cell_evidence and not hedged and not _UNINFORMATIVE_RE.search(cell):
            evidence = True
    if open_status:
        return None
    if negative:
        return None if condition or measured else "unaffected"
    if relative_negative and condition:
        return None
    if dated or evidence:
        return "affected"
    return None
