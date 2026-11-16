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
  whole paper. ``somatic`` requires a sentence that states the variant is
  somatic ("somatic mutation", "was somatic", "tumour-specific variant"), or
  that it was found in tumour material and not in the same patient's matched
  normal or germline sample — with no negation, hedge or question in that
  statement, none elsewhere in the sentence that concerns the origin, and no
  stated aim before it — and no germline, constitutional, familial,
  blood/saliva or segregation signal in the same evidence. Detection in tumour
  material or ctDNA alone, tumour-only testing, absence from population
  controls, database or literature reports and a statement about another
  gene's variant ("the AKT1 E17K somatic mutation" for a BRCA1 observation)
  are never enough. The trust gate masks that row's counts
  (``somatic_observation``); every other label is a recorded flag that
  changes nothing.

Public API:
    classify_text(text) -> ClassifierHit
    classify_variant(variant, paper_context="") -> ClassifierHit
    annotate_variants(variants, paper_context="", policy="flag") -> dict  # summary
    classify_observation(texts, gene=None) -> ClassifierHit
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
OBSERVATION_RULE_VERSION = "somatic_observation_v2"
#: ``penetrance_data`` columns written by ``apply_somatic_germline_check``.
ORIGIN_LABEL_COLUMN = "origin_label"
ORIGIN_EVIDENCE_COLUMN = "origin_evidence"

_VARIANT_NOUNS = (
    r"mutations?|variants?|alterations?|substitutions?|changes?|snvs?|indels?|"
    r"deletions?|insertions?|duplications?|frameshifts?|events?"
)
# Words after "tumour" that make it something other than tumour material.
_NOT_TUMOUR_MATERIAL = (
    r"(?!\s+(?:suppressor|necrosis|marker|board|grade|stage|size|type|registry|"
    r"lysis|growth|burden|risk|formation|predisposition|syndromes?|spectrum|"
    r"phenotypes?|histor(?:y|ies)))"
)

# A statement that the variant itself is somatic: "somatic mutation", "somatic
# BRCA2 variant", "somatically acquired", "of somatic origin", "the variant was
# (likely) somatic", "classified as somatic". "Somatic" followed by any other
# noun ("somatic cells", "somatic mosaic", "somatic hypermutation"),
# "non-somatic", and a method or measure ("somatic mutation analysis",
# "somatic variant calling", "somatic mutation rate") are not one.
_EXPLICIT_SOMATIC_RE = re.compile(
    r"(?<!non-)\bsomatic(?:ally)?[\s-]+(?:acquired\s+|arising\s+|derived\s+)?"
    r"(?:(?!(?:mosaic\w*|and|or|nor|cells?|tissues?)\b)[\w/-]+\s+)?"
    rf"(?:{_VARIANT_NOUNS})\b"
    r"(?![\s-]+(?:analys|test|screen|call|detection\b|profil|sequenc|panels?\b|"
    r"assays?\b|rates?\b|burden|load|signature|frequenc|spectr|pattern|status|"
    r"search))"
    r"|(?<!non-)\bsomatically\s+(?:acquired|arising|derived|mutated)\b"
    r"|(?<!non-)\bsomatic\s+origin\b"
    r"|\b(?:(?:is|was|were|are|be|been)\s+(?:(?:likely|probably|presumably|"
    r"presumed|confirmed|considered|shown|found|determined|deemed|classified|"
    r"interpreted)\s+(?:to\s+be\s+|as\s+)?)?"
    r"|(?:classified|identified|confirmed|designated|called|categori[sz]ed)\s+as\s+)"
    r"somatic\b(?=\s*(?:$|[^\w\s-])|\s+(?:in|and|or|but|rather|since|because|as|"
    r"with)\b)",
    re.IGNORECASE,
)
# A statement that the variant is confined to tumour material.
_TUMOUR_RESTRICTED_RE = re.compile(
    rf"\btumou?r[\s-]+(?:specific|restricted)\s+(?:{_VARIANT_NOUNS})\b"
    r"|\b(?:found|detected|identified|present|observed|seen)\s+(?:only|exclusively|"
    r"solely)\s+(?:in|within)\s+(?:(?:the|a|an|his|her|their|its)\s+)?(?:[a-z]+\s+)?"
    rf"tumou?rs?\b{_NOT_TUMOUR_MATERIAL}"
    r"|\b(?:confined|restricted|limited)\s+to\s+(?:(?:the|a|an|his|her|their|its)\s+)?"
    rf"(?:[a-z]+\s+)?tumou?rs?\b{_NOT_TUMOUR_MATERIAL}",
    re.IGNORECASE,
)
# Tumour material named as where a variant was seen. It counts only together
# with an absence from the same patient's normal sample (below) and a variant
# noun or observation verb in the same sentence, so "tumor necrosis factor",
# "a brain tumour in 2001" or "tumour suppressor genes" never qualify, and
# neither does a variant merely detected in a tumour or in ctDNA, where a
# germline variant is detected too.
_TUMOUR_SPECIMEN_RE = re.compile(
    r"\btumou?r\s+(?:tissues?|specimens?|samples?|DNA|biops(?:y|ies)|blocks?|"
    r"material|genomes?|exomes?|sequencing|cells)\b"
    r"|\b(?:in|from|within)\s+(?:(?:the|a|an|his|her|their|its|each|both|all|"
    r"matched|paired|primary|resected|corresponding)\s+)*(?:[a-z]+\s+)?tumou?rs?\b"
    + _NOT_TUMOUR_MATERIAL
    + r"|\btumou?rs?\s+(?:harbou?r\w*|carr(?:y|ies|ied)|contain\w*|show(?:ed|s)?|"
    r"revealed)\b"
    r"|\bct[\s-]?DNA\b|\bcirculating\s+tumou?r\s+DNA\b",
    re.IGNORECASE,
)
_OBSERVATION_CUE_RE = re.compile(
    rf"\b(?:{_VARIANT_NOUNS})\b|\b(?:identified|detected|found|observed|present|"
    r"seen|harbou?r\w*|carr(?:y|ies|ied|ying)|sequenced|revealed|confirmed)\b",
    re.IGNORECASE,
)
# The same patient's non-tumour sample, named after an absence ("absent from
# the matched normal tissue", "not detected in her blood", "germline testing
# was negative"). A population or a relative is never that sample, so "absent
# from normal controls", "not found in 200 control chromosomes", "not detected
# in blood donors" and "absent in the parents' blood" do not match.
_NORMAL_QUALIFIER = (
    r"(?:matched|paired|corresponding|adjacent|autologous|normal|"
    r"non-?tumou?r(?:ous)?|non-?neoplastic|non-?cancerous|non-?malignant|"
    r"germ[\s-]?line|constitutional)"
)
_SAME_PATIENT_SAMPLE = (
    r"(?:(?:the|a|an|this|each|all|both)\s+)?"
    r"(?:(?:patient|proband|case)'?s?'?\s+(?:own\s+)?|(?:his|her|their)\s+(?:own\s+)?)?"
    r"(?:"
    rf"(?:{_NORMAL_QUALIFIER}[\s-]+)+"
    r"(?:(?!(?:controls?|donors?|populations?|individuals?|subjects?)\b)[a-z]+\s+)?"
    r"(?:tissues?|DNA|samples?|specimens?|cells|mucosa|material)\b"
    rf"|(?:{_NORMAL_QUALIFIER}[\s-]+)*(?:(?:peripheral|whole|venous)\s+)?"
    r"(?:blood|leu[ck]ocytes?|lymphocytes?|saliva|buccal|PBMCs?)\b"
    r"(?:\s+(?:DNA|samples?|cells|specimens?|swabs?))?"
    r"|germ[\s-]?line\b"
    r")"
)
_NOT_THIS_PATIENT = (
    r"(?!\W*(?:[\w'-]+\W+){0,5}?(?:controls?|individuals?|subjects?|persons?|"
    r"people|populations?|chromosomes?|alleles?|donors?|volunteers?|cohorts?|"
    r"databases?|healthy|unrelated|general|parents?|mothers?|fathers?|"
    r"relatives?|famil(?:y|ies)|siblings?|sisters?|brothers?|offspring|"
    r"children|sons?|daughters?)\b)"
)
_ABSENT_FROM_NORMAL_RE = re.compile(
    r"\b(?:absent|undetect(?:ed|able)|"
    r"not\s+(?:been\s+)?(?:detected|detectable|found|present|identified|observed|"
    r"seen|carried|confirmed)|not)\s+(?:in|from|within)\s+"
    + _SAME_PATIENT_SAMPLE
    + _NOT_THIS_PATIENT
    + r"|\b(?:matched|paired|corresponding|adjacent)\s+(?:[a-z]+\s+){0,2}?"
    r"(?:tissues?|DNA|samples?|specimens?|blood)\s+(?:was|were|proved|remained|"
    r"showed|revealed|had)\s+(?:[a-z]+\s+){0,2}?(?:negative|wild[\s-]?type)\b"
    r"|\bgerm[\s-]?line\s+(?:genetic\s+)?(?:testing|tests?|analys[ie]s|"
    r"sequencing|screening|genotyping)\s+(?:[\w'-]+\s+){0,3}?(?:was|were|proved|"
    r"came\s+back|returned)\s+(?:[a-z]+\s+)?negative\b"
    r"|\bnegative\s+germ[\s-]?line\s+(?:genetic\s+)?(?:testing|tests?|"
    r"analys[ie]s|results?|screening|sequencing)\b"
    r"|\bno\s+(?:corresponding\s+|pathogenic\s+|such\s+)?germ[\s-]?line\s+"
    r"(?:[a-z0-9]+\s+)?(?:mutations?|variants?|alterations?)\s+(?:was|were)\s+"
    r"(?:found|detected|identified|observed|present)\b"
    r"|\b(?:not|rather\s+than)\s+(?:of\s+)?germ[\s-]?line(?:\s+origin)?\b"
    r"(?![\s-]+(?:test|analys|sequenc|DNA|samples?|variants?|mutations?|carriers?))",
    re.IGNORECASE,
)
# A negation, hedge or question (once the absences above are set aside)
# withholds the somatic phrases of its own clause: "There was no evidence to
# suggest that the variant was somatic", "The somatic mutation was
# undetectable in the tumour", "may be somatic". In another clause it withholds
# them only when that clause is about the origin or refers back to the
# statement ("but no matched normal was available", "however, this could not
# be confirmed"), not when it is about something else ("; no additional
# variants were identified", ", with no evidence of metastasis").
_DOUBT_RE = re.compile(
    r"\b(?:no|not|nor|neither|never|none|nothing|without|absent|absence|lack\w*|"
    r"undetect\w*|exclud\w*|unlikely|cannot|unable|fail\w*|rather\s+than|instead\s+of|"
    r"ruled\s+out|may|might|could|possibl[ey]|possibility|potential(?:ly)?|"
    r"suspect\w*|suggest\w*|whether|if|unclear|unknown|uncertain|undetermined|"
    r"question\w*|hypothes\w*|speculat\w*|putative(?:ly)?|consistent\s+with)\b"
    r"|n't\b|(?<![\w-])negative\b|\?",
    re.IGNORECASE,
)
# A stated aim is not a finding. It withholds the somatic phrases that follow
# it in its clause ("To confirm the somatic origin, ...", "We searched for
# somatic mutations"), not one stated before it ("This somatic mutation was
# validated to confirm pathogenicity").
_AIM_RE = re.compile(
    r"\b(?:aim(?:s|ed)?|sought)\b"
    r"|\bto\s+(?:test|investigate|assess|examine|explore|evaluate|determine|"
    r"establish|clarify|confirm|verify|check|distinguish|identify|detect|search|"
    r"screen|look)\b"
    r"|\b(?:search|screen|look)(?:ed|ing|s)?\s+for\b",
    re.IGNORECASE,
)
# Where one statement ends and another begins inside a sentence.
_STATEMENT_SPLIT_RE = re.compile(
    r";+|,?\s+(?i:but|whereas|while|however|although)\s+|,\s+(?=(?i:with|without)\b)"
)
# Words that make another clause's doubt a doubt about this variant's origin:
# the comparison material, the origin itself, its confirmation, or a reference
# back to the statement.
_ORIGIN_OR_BACK_REFERENCE_RE = re.compile(
    r"\b(?:normal|germ[\s-]?line|constitutional|matched|blood|saliva|"
    r"leu[ck]ocytes?|somatic\w*|origin|tumou?rs?|confirm\w*|validat\w*|verif\w*|"
    r"sequenc\w*|test\w*|this|that|these|those|it|its|which)\b",
    re.IGNORECASE,
)
# Qualifiers of a variant's pathogenicity, not its origin ("somatic variant of
# unknown significance", "possibly damaging"), set aside before that check.
_PATHOGENICITY_QUALIFIER_RE = re.compile(
    r"\bof\s+(?:unknown|uncertain|undetermined)\s+(?:clinical\s+)?significance\b"
    r"|\b(?:potentially|possibly|probably)\s+(?:deleterious|pathogenic|damaging|"
    r"benign|harmful|disease[\s-]causing)\b",
    re.IGNORECASE,
)
# Sentences that never establish a somatic origin for this observation: a
# second hit or loss of the wild-type allele in a carrier's tumour, a database
# or literature report, tumour-only testing (which detects germline variants
# too), and "somatic" named only as one of two categories.
_NOT_THIS_OBSERVATION_RE = re.compile(
    r"\bloss\s+of\s+heterozygosity\b|\bLOH\b|\bsecond[\s-]hit\b|"
    r"\bloss\s+of\s+the\s+(?:wild[\s-]?type|normal|second|remaining|other)\s+allele\b|"
    r"\b(?:COSMIC|TCGA|cBioPortal|ICGC|O?MIM|UniProt|ClinVar|HGMD|dbSNP|gnomAD|"
    r"ExAC|databases?|catalogu?e[ds]?|literature)\b|"
    r"\bpreviously\b|\b(?:been|was|were)\s+(?:[a-z]+\s+)?(?:reported|described|"
    r"documented|listed|catalogu?ed|annotated|registered|deposited)\b|"
    r"\breported\s+(?:as|in|to)\b|"
    r"\btumou?r[\s-]+only\s+(?:sequencing|testing|tests?|analys[ie]s|panels?|"
    r"assays?|NGS|approach|mode|samples?|profiling|genotyping)\b|"
    r"\bgerm[\s-]?line\s*(?:or|and(?:/or)?|/|vs\.?|versus)\s*somatic\b|"
    r"\bsomatic\s*(?:or|and(?:/or)?|/|vs\.?|versus)\s*germ[\s-]?line\b",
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
# Gene-symbol-like words: a capital followed by capitals and digits with at
# least one digit (TP53, AKT1, PIK3CA, BRCA2), or a common digitless cancer
# gene. A protein change (E17K, R1193Q), an intron label (IVS10) and a short
# figure, table or stage label (S1, T2) are not genes. "BRCA1/2" names both.
_GENE_TOKEN_RE = re.compile(
    r"\b[A-Z][A-Z0-9]*\d[A-Z0-9]*\b"
    r"|\b(?:KRAS|NRAS|HRAS|BRAF|PTEN|ATM|ATR|APC|MYC|EGFR|ALK|RET|MET|KIT|VHL)\b"
)
_NOT_GENE_TOKEN_RE = re.compile(r"(?:[A-Z]\d+[A-Z]?|IVS\d+)")
_GENE_PAIR_RE = re.compile(r"\b([A-Z][A-Z0-9]*?[A-Z])(\d+)/(\d+)\b")
_SENTENCE_SPLIT_RE = re.compile(r"(?<=[.!?])\s+(?=[A-Z(\[])|\n+")
_CLAUSE_SPLIT_RE = re.compile(r";+|,?\s+(?i:but|whereas|while|however|although)\s+")
_NEGATION_WINDOW_WORDS = 5


def _negated(clause: str, start: int, end: int) -> bool:
    """Whether a negator governs a germline signal: a few words before it, or a
    ``was not`` / ``negative`` predicate right after it, in the same clause.

    Germline signals only veto a somatic label, so a local check is the
    conservative one here; somatic phrases use the whole-sentence check."""
    before = re.findall(r"[\w'-]+", clause[:start])[-_NEGATION_WINDOW_WORDS:]
    if _NEGATOR_RE.search(" ".join(before)):
        return True
    return bool(_POST_NEGATION_RE.match(clause[end : end + 80]))


def _blank(text: str, spans: Iterable[tuple[int, int]]) -> str:
    """``text`` with each span replaced by spaces, so offsets are kept."""
    chars = list(text)
    for start, end in spans:
        chars[start:end] = " " * (end - start)
    return "".join(chars)


def _gene_tokens(text: str) -> set[str]:
    tokens = {
        match.group(0)
        for match in _GENE_TOKEN_RE.finditer(text)
        if not _NOT_GENE_TOKEN_RE.fullmatch(match.group(0))
    }
    for prefix, first, second in _GENE_PAIR_RE.findall(text):
        tokens.update((prefix + first, prefix + second))
    return tokens


def _about_another_gene(text: str, gene: Optional[str]) -> bool:
    """Whether ``text`` names a gene but never the observation's ``gene``."""
    if not gene:
        return False
    tokens = _gene_tokens(text)
    return bool(tokens) and gene.strip().upper() not in tokens


def _with_lead_in(text: str, match: re.Match[str]) -> str:
    """A phrase with the three words before it ("the AKT1 E17K somatic ...")."""
    return " ".join(re.findall(r"\S+", text[: match.start()])[-3:] + [match.group(0)])


def _withheld(text: str, start: int) -> bool:
    """Whether a doubt or a stated aim withholds the phrase at ``start``.

    A doubt in the phrase's own statement always does, and so does an aim that
    comes before the phrase there. A doubt in another statement of the sentence
    does only when that statement concerns the origin or refers back."""
    spans: list[tuple[int, int]] = []
    begin = 0
    for split in _STATEMENT_SPLIT_RE.finditer(text):
        spans.append((begin, split.start()))
        begin = split.end()
    spans.append((begin, len(text)))
    own = max((span for span in spans if span[0] <= start), default=spans[0])
    for span in spans:
        statement = text[span[0] : span[1]]
        if span == own:
            if _DOUBT_RE.search(statement) or any(
                span[0] + aim.start() < start for aim in _AIM_RE.finditer(statement)
            ):
                return True
        elif _DOUBT_RE.search(statement) and _ORIGIN_OR_BACK_REFERENCE_RE.search(
            statement
        ):
            return True
    return False


def _somatic_phrases(
    sentence: str, masked: str, absences: list[str], gene: Optional[str]
) -> list[str]:
    """The somatic phrases one sentence asserts about the variant, or none.

    ``masked`` is the sentence with its same-patient absences blanked, so the
    negation inside "absent from the matched normal" does not count against
    the sentence. With the observation's ``gene`` known, a sentence that names
    only other genes asserts nothing about this variant, and neither does a
    phrase whose own words name another gene ("a somatic TP53 mutation")."""
    if _NOT_THIS_OBSERVATION_RE.search(sentence) or _about_another_gene(sentence, gene):
        return []
    qualifiers = (m.span() for m in _PATHOGENICITY_QUALIFIER_RE.finditer(masked))
    judged = _blank(masked, qualifiers)
    found = [
        m.group(0)
        for pattern in (_EXPLICIT_SOMATIC_RE, _TUMOUR_RESTRICTED_RE)
        for m in pattern.finditer(masked)
        if not _withheld(judged, m.start())
        and not _about_another_gene(_with_lead_in(masked, m), gene)
    ]
    if absences and _OBSERVATION_CUE_RE.search(masked):
        tumour = [
            m.group(0)
            for m in _TUMOUR_SPECIMEN_RE.finditer(masked)
            if not _withheld(judged, m.start())
        ]
        if tumour:
            found += tumour + absences
    return found


def classify_observation(
    texts: Iterable[Optional[str]], gene: Optional[str] = None
) -> ClassifierHit:
    """Label one count observation from its own evidence texts.

    ``somatic`` needs at least one sentence that states the variant is somatic,
    or that it was found in tumour material and not in the same patient's
    matched normal or germline sample, and that no negation, hedge, question
    or stated aim withholds (``_withheld``); and no non-negated germline signal
    in the evidence. Both present is ``ambiguous``; a germline signal alone is
    ``germline``; neither is ``unknown``. ``gene``, the observation's gene
    symbol, keeps statements about other genes' variants from counting. The
    matched phrases are returned for the audit record.
    """
    somatic: list[str] = []
    germline: list[str] = []
    for text in texts:
        if not text:
            continue
        for sentence in _SENTENCE_SPLIT_RE.split(str(text)):
            if not sentence or not sentence.strip():
                continue
            absences = list(_ABSENT_FROM_NORMAL_RE.finditer(sentence))
            masked = _blank(sentence, (m.span() for m in absences))
            somatic += _somatic_phrases(
                sentence, masked, [m.group(0) for m in absences], gene
            )
            for clause in _CLAUSE_SPLIT_RE.split(masked):
                if not clause or not clause.strip():
                    continue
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


# A count fact's type names the penetrance field it states.
_COUNT_FACT_FIELDS = {
    "total_carriers_observed": "carriers",
    "patient_count": "carriers",
    "affected_count": "affected",
    "unaffected_count": "unaffected",
    "uncertain_count": "uncertain",
}
_COUNT_FIELDS = ("carriers", "affected", "unaffected", "uncertain")
# fact_provenance columns read as evidence text, and the columns that together
# identify the extracted record a count fact was written from.
_FACT_TEXT_COLUMNS = ("evidence_quote", "source_location", "source_table")
_FACT_RECORD_COLUMNS = _FACT_TEXT_COLUMNS + (
    "source_row",
    "source_layer",
    "provenance_kind",
)
_MAX_REPORTED_PMIDS = 20


@dataclass
class _FactRecord:
    """The count facts one extracted record wrote, with that record's text.

    ``per_cell`` marks the extractor's own per-cell facts (``provenance_kind``
    ``explicit``). Their values can differ from the record's stored counts: the
    table router sums a variant's rows in one table into one record and keeps
    each row's facts with that row's own count."""

    values: dict[str, set[int]]
    texts: list[Any]
    per_cell: bool = False


def _columns(conn: sqlite3.Connection, table: str) -> set[str]:
    return {row[1] for row in conn.execute(f"PRAGMA table_info({table})")}


def _owning_rows(
    rows: list[dict[str, Any]], values: dict[str, set[int]]
) -> list[dict[str, Any]]:
    """The observations of one variant in one paper a fact record may belong to.

    A row is consistent with the record when at least one of its counts equals
    the record's count for that field and none differs; a count the row no
    longer holds is neutral. When several rows are consistent, the one whose
    counts are exactly the record's counts is returned alone. Otherwise every
    consistent row is returned, and the caller treats the record as shared.
    """
    consistent = []
    for row in rows:
        stored = row["counts"]
        agree = False
        for field, accepted in values.items():
            if stored.get(field) is None:
                continue
            if stored[field] not in accepted:
                break
            agree = True
        else:
            if agree:
                consistent.append(row)
    if len(consistent) > 1:
        exact = [
            row
            for row in consistent
            if {f for f, v in row["counts"].items() if v is not None} == set(values)
        ]
        if len(exact) == 1:
            return exact
    return consistent


def apply_somatic_germline_check(db_path: str | Path) -> dict[str, Any]:
    """Label every ``penetrance_data`` observation's origin for the trust gate.

    The evidence for one row is its own. A count fact belongs to the extracted
    record that wrote it (its quote, location, table, row and layer), and that
    record's quote, location and table caption are read for a row only when
    the record belongs to that row alone (``_owning_rows``): a value shared
    with another observation of the same variant in the same paper never
    carries a record to it, and a record consistent with several observations
    is read for none of them. Only when the row is the variant's sole count
    observation in that paper are the extractor's per-cell facts, the
    variant-paper key quotes and source location and the variant's
    individual-record evidence also read. Paper context, other variants and
    model notes are never read.

    Writes ``origin_label`` and ``origin_evidence`` (rule version, matched
    phrases, and the number of shared records left unread) on every row and
    never changes a count. Previous labels are cleared and committed first, so
    an error part-way leaves no label for the gate to act on. Returns
    per-label counts.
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

        uncertain_sql = "pd.uncertain_count" if "uncertain_count" in pd_cols else "NULL"
        has_gene = "variants" in tables and "gene_symbol" in _columns(conn, "variants")
        gene_sql = "v.gene_symbol" if has_gene else "NULL"
        gene_join = (
            "LEFT JOIN variants v ON v.variant_id = pd.variant_id" if has_gene else ""
        )
        rows = [
            dict(row)
            for row in conn.execute(
                f"""
                SELECT pd.penetrance_id, pd.variant_id, pd.pmid,
                       pd.total_carriers_observed AS carriers,
                       pd.affected_count AS affected,
                       pd.unaffected_count AS unaffected,
                       {uncertain_sql} AS uncertain,
                       {gene_sql} AS gene
                FROM penetrance_data pd
                {gene_join}
                ORDER BY pd.penetrance_id
                """
            )
        ]
        rows_per_link: dict[tuple[Any, str], list[dict[str, Any]]] = defaultdict(list)
        for row in rows:
            row["counts"] = {field: _as_int(row[field]) for field in _COUNT_FIELDS}
            rows_per_link[(row["variant_id"], str(row["pmid"]))].append(row)

        fact_records: dict[tuple[Any, str], dict[tuple[Any, ...], _FactRecord]] = (
            defaultdict(dict)
        )
        fact_cols = (
            _columns(conn, "fact_provenance") if "fact_provenance" in tables else set()
        )
        if {"fact_type", "fact_value", *_FACT_TEXT_COLUMNS} <= fact_cols:
            record_cols = [col for col in _FACT_RECORD_COLUMNS if col in fact_cols]
            placeholders = ",".join("?" for _ in _COUNT_FACT_FIELDS)
            for fact in conn.execute(
                f"""
                SELECT variant_id, pmid, fact_type, fact_value,
                       {", ".join(record_cols)}
                FROM fact_provenance
                WHERE fact_type IN ({placeholders})
                """,
                tuple(_COUNT_FACT_FIELDS),
            ):
                value = _as_int(fact["fact_value"])
                if value is None:
                    continue
                record = fact_records[
                    (fact["variant_id"], str(fact["pmid"]))
                ].setdefault(
                    tuple(fact[col] for col in record_cols),
                    _FactRecord(
                        defaultdict(set),
                        [fact[col] for col in _FACT_TEXT_COLUMNS],
                        "provenance_kind" in record_cols
                        and fact["provenance_kind"] == "explicit",
                    ),
                )
                record.values[_COUNT_FACT_FIELDS[fact["fact_type"]]].add(value)

        own_texts: dict[Any, list[Any]] = defaultdict(list)
        shared_records: Counter[Any] = Counter()
        for link, link_rows in rows_per_link.items():
            for record in fact_records.get(link, {}).values():
                if record.per_cell and len(link_rows) > 1:
                    # A per-cell value need not be its record's stored count,
                    # so with several observations it cannot name its own.
                    continue
                owners = _owning_rows(link_rows, record.values)
                if len(owners) == 1:
                    own_texts[owners[0]["penetrance_id"]].extend(record.texts)
                else:
                    for owner in owners:
                        shared_records[owner["penetrance_id"]] += 1

        sole_texts: dict[tuple[Any, str], list[Any]] = defaultdict(list)
        if "variant_papers" in tables:
            vp_cols = _columns(conn, "variant_papers")
            quote_sql = "key_quotes" if "key_quotes" in vp_cols else "NULL"
            location_sql = "source_location" if "source_location" in vp_cols else "NULL"
            for link in conn.execute(
                f"SELECT variant_id, pmid, {quote_sql} AS key_quotes, "
                f"{location_sql} AS source_location FROM variant_papers"
            ):
                key = (link["variant_id"], str(link["pmid"]))
                if len(rows_per_link.get(key, ())) != 1:
                    continue
                sole_texts[key].append(link["source_location"])
                try:
                    quotes = json.loads(link["key_quotes"] or "[]")
                except (TypeError, ValueError):
                    quotes = [link["key_quotes"]]
                if isinstance(quotes, list):
                    sole_texts[key].extend(str(quote) for quote in quotes if quote)
                elif quotes:
                    sole_texts[key].append(str(quotes))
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
                    if len(rows_per_link.get(key, ())) == 1:
                        sole_texts[key].extend(record[col] for col in text_cols)

        updates: list[tuple[str, str, int]] = []
        somatic_pmids: set[str] = set()
        for row in rows:
            key = (row["variant_id"], str(row["pmid"]))
            texts = own_texts.get(row["penetrance_id"], []) + sole_texts.get(key, [])
            evidence = list(dict.fromkeys(str(t) for t in texts if t))
            hit = classify_observation(evidence, gene=row["gene"])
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
                            "shared_records_unread": shared_records[
                                row["penetrance_id"]
                            ],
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
