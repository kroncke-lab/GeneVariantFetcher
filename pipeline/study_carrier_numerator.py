"""Verify a population study's per-variant human numerator against its own Results."""

from __future__ import annotations

import re
from pathlib import Path

from pipeline.count_recovery import VariantGap, _explicitly_binds_target_to_other_gene

PEOPLE = r"(?:participants?|individuals?|patients?|subjects?|people)"
NUMBER = r"\d{1,3}(?:,\d{3})+|\d+"
CARRIER_FRACTION = re.compile(
    rf"(?<![\w.,])(?P<n>{NUMBER})\s+carriers?\s+(?:among|of|in|out of)\s+"
    rf"(?P<d>{NUMBER})\s+(?:(?:study|screened|genotyped)\s+)?{PEOPLE}\b",
    re.I,
)
OTHER_SOURCE = re.compile(
    r"\b(?:gnomad|exac|topmed|clinvar|dbsnp|hgmd|1000\s+genomes|"
    r"previous(?:ly)?|prior|literature|external|reference|published|"
    r"another|earlier|different\s+(?:study|cohort)|other\s+(?:stud(?:y|ies)|cohort)|"
    r"reported\s+by|et\s+al|no|not|none|without|never|non[- ]?carriers?|"
    r"if|would|could|might|hypothetical|projected|"
    r"subset|subgroup|subsample|follow[- ]?up|consented|invited|"
    r"estimated|predicted|expected|simulated|pooled|meta.analysis|"
    r"families|kindreds|allele\s+(?:number|count)|animals|mice)\b",
    re.I,
)
_HEADING = re.compile(r"^(#{1,6})\s+(.+)")
_RESULTS = re.compile(r"^(?:(?:study|clinical)\s+)?(?:results|findings)\b", re.I)


def results_clauses(source_file: str, pmid: str) -> tuple[str, ...]:
    """Read only the extracted paper's own Results, up to secondary attachments."""
    if not source_file:
        return ()
    path = Path(source_file)
    if path.suffix.lower() not in {".md", ".txt"} or not re.match(
        rf"^{re.escape(pmid)}(?:_|\.)", path.name
    ):
        return ()
    try:
        lines = path.read_text().splitlines()
    except (OSError, UnicodeError):
        return ()
    results_level = excluded_level = None
    clauses = []
    for line in lines:
        line = line.strip()
        heading = _HEADING.match(line)
        if heading:
            title = heading[2].strip()
            if re.match(
                r"^(?:supplement(?:al|ary)? (?:file|material)|references|bibliography|vision[- ]extracted)\b",
                title,
                re.I,
            ):
                break
            level = len(heading[1])
            if results_level is not None and level <= results_level:
                results_level = None
            if excluded_level is not None and level <= excluded_level:
                excluded_level = None
            if OTHER_SOURCE.search(title):
                excluded_level = level
            if _RESULTS.match(title):
                results_level = level
            continue
        if results_level is None or excluded_level is not None or "|" in line:
            continue
        # In prose, superscript comparison figures and denominators often
        # follow a semicolon in the very same sentence as the study numerator.
        for clause in re.split(r";\s*|(?<=[.!?])\s+(?=[A-Z(])", line):
            if CARRIER_FRACTION.search(clause) and not OTHER_SOURCE.search(clause):
                clauses.append(" ".join(clause.split()))
    return tuple(clauses)


def verifies_carrier_numerator(
    clauses: tuple[str, ...],
    quote: str,
    value: int,
    gene: str,
    protein: str | None,
    cdna: str | None,
    *,
    structural_description: str | None = None,
    legacy_notation: str | None = None,
) -> bool:
    """Bind the verbatim fact quote, numerator, denominator and allele together."""
    from pipeline.count_repair import _scan_unit, scan_names_only_target

    quote = " ".join((quote or "").split())
    parts = tuple(
        v for v in (protein, cdna, structural_description, legacy_notation) if v
    )
    ratios = list(CARRIER_FRACTION.finditer(quote))
    if len(ratios) != 1 or not parts:
        return False
    ratio = ratios[0]
    n, denominator = (int(ratio[k].replace(",", "")) for k in ("n", "d"))
    if value != n or not 0 < n < denominator:
        return False
    target = VariantGap(0, " ".join(parts), [], parts=parts)
    for clause in clauses:
        matches = list(CARRIER_FRACTION.finditer(clause))
        if (
            quote not in clause
            or len(matches) != 1
            or matches[0].groups() != ratio.groups()
        ):
            continue
        if _explicitly_binds_target_to_other_gene(clause, target, gene):
            continue
        scan = _scan_unit(clause, gene, {})
        if (
            scan.status == "complete"
            and scan.variants
            and scan_names_only_target(scan.variants, target, gene, clause)
        ):
            return True
    return False
