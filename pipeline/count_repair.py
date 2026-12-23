"""Deterministic per-variant count repair over a finalized run database.

One defect in the stored counts is fixable with no model call, no network, and
no re-extraction, because the information is already on disk. It was measured
on the locked Tier-1 baseline (48 cardiac papers, 1,000 gold rows).

``adopt_figure_counts``
    The figure reader is prompted for carriers/affected/unaffected and packs
    them into ``variant_papers.additional_notes`` as JSON. Migration does not
    deserialize that blob (80 figure rows carried counts in it and exactly 1
    reached ``penetrance_data``), so this rule reads it and fills the null
    count fields of the row. Fills only null fields.
    *Measured: 90 of 91 fills exactly match gold (the miss is 19 vs 20 read off
    a Kaplan-Meier at-risk table).*

The former ``refuse_all_unaffected`` rule was retired after review. It cleared
raw affected/unaffected observations whenever *any* structural rule quarantined
the row. Quarantine is not proof that an all-unaffected observation is false,
and deleting the raw value violated the trust gate's audit-preservation
contract. Suspicious observations remain visible in raw data and are excluded
through the field-level trusted projection instead.

**Deliberately not implemented: ``unaffected = carriers - affected``.** It looks
free and it scored 59/61 on cardiac gold, but every one of those 61 derivations
wrote ``0`` — they were all rows where ``carriers == affected``, 45 of them with
a single carrier, and not one had a cohort of 10 or more. So the arithmetic was
never actually exercised; the rule was a "default unaffected to 0" in disguise,
which is the fabrication ``_CORE_RULES`` in ``pipeline/prompts.py`` forbids in
as many words ("Never default it to 0"). On
a population or biobank cohort — BMPR2, BRCA1/2, APOE, TTN, the genes with no
gold standard and therefore the real target — ``carriers - affected`` silently
reclassifies people who were never phenotyped as confirmed unaffected, inflating
apparent non-penetrance in the one direction that would mislead a curator.
``normalize_verification`` in ``pipeline/claim_verifier.py`` already refuses this
inference ("Never complete a partition arithmetically"). Closing that gap needs
an explicit unassessed/unphenotyped partition so that
``carriers = affected + unaffected + unassessed`` can be represented honestly,
not an arithmetic shortcut.

The same rule adopts the pedigree lane's counts. With ``EXTRACT_PEDIGREES`` on,
``scripts/extract_figure_variants.py --pedigrees`` binds each pedigree roster to
a variant the paper's text or tables already carry and stores it under the
``pedigree`` key of the same blob. The counts are recounted here from the roster
itself (genotype-positive people only; a status only where the figure's legend
defines it), and adopted only when every count the row already holds agrees
with the roster, since otherwise the roster describes a different cohort. When
the figure reader's own counts for the row disagree with the roster, neither is
adopted.

Every adopted value is recorded in ``count_repair_log`` with the previous value,
so the pass is reversible and auditable. It is idempotent because it only fills
null fields.

**Corroboration audit.** Each adopted field is checked, in code and without a
model, against the paper's non-figure text (body, tables, captions; never the
vision-derived ``## FIGURE IMAGE TEXT`` section) and against the pedigree
figure's own caption:

* ``same_count_in_text``: a sentence, paragraph, table row or caption states
  the same integer in the same count role for the same variant, as judged by
  the count-recovery literal validator (``pipeline.count_recovery``);
* ``pedigree_partition_text_carriers`` (affected/unaffected from a pedigree
  roster only): the roster's carriers split exactly into affected, unaffected
  and uncertain under a legend that defines the field in every family, and the
  roster's carrier total is itself stated in the text for that variant.

A carrier total that matches the text corroborates carriers only. Two model
reads that agree corroborate nothing. A statement binds to the variant only
when its variant scan completed and names no other variant: a scan that timed
out or failed cannot show that, so the statement corroborates nothing, and each
record counts the scan statuses of the statements it examined
(``variant_scans``). A notation the stored variant does not carry names it only
when its change gives the variant's amino-acid change at the same codon, never
by codon number alone.

The audit runs on every fill and its outcome (rule, quote, locator, or the
reason it failed) is always stored as ``{field}_corroboration``, so the
corroborated fills can be measured against a reference before anything relies
on them. Promotion is separate and opt-in (``FIGURE_COUNT_PROMOTION_ENABLED``,
default off): only then is a corroborated field stamped
``figure_count_corroborated``, and the trust gate lets it into the trusted
projection only while the setting is also on when the gate runs and the record
comes from the current audit version.

**This pass writes values and provenance, never trust.** It runs at Step 3.45,
ahead of the guards and the trust gate, so they judge the adopted numbers. It
marks each field it filled with ``{field}_source``: ``figure_count_repair``, or
``figure_count_corroborated`` for an audited field when promotion is on.
``pipeline/trust_gate.py`` turns ``figure_count_repair`` into a
``figure_count_unverified:<field>`` quarantine of its own accord at Step 3.7.

An earlier version set ``trust_tier``/``field_trust``/``trust_reasons`` here
directly. That accomplished nothing — the gate rebuilds those columns from
scratch and preserves only ``paper_final_check:`` reasons, so the quarantine was
erased inside the same run and the adopted counts landed *trusted*, which is the
opposite of what the code appeared to say. Trust columns belong to the gate; a
step that lands a value states where it came from and lets the gate rule on it.
"""

from __future__ import annotations

import json
import os
import re
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Optional

from pipeline.count_recovery import (
    GROUNDING_QUOTE_MAX_CHARS,
    VariantGap,
    _count_evidence,
    _normalize,
    _notation_matches_target,
    _number_occurrences,
    corpus_root,
    default_source_roots,
    make_source_resolver,
    quote_supports,
)

# The trust gate owns the reason vocabulary, and this source tag is the half of
# it that this module writes. Imported rather than re-spelled so the producer and
# the consumer cannot drift apart — which is exactly how the previous quarantine
# came to be silently discarded. The audit version the gate requires and the
# promotion setting it applies are imported for the same reason.
from pipeline.trust_gate import (
    FIGURE_CORROBORATION_VERSION,
    FIGURE_REPAIR_SOURCE,
    figure_count_promotion_enabled,
)
from utils.env_utils import local_data_discovery_disabled
from utils.source_layers import source_layer_tokens

COUNT_COLUMNS = {
    "carriers": "total_carriers_observed",
    "affected": "affected_count",
    "unaffected": "unaffected_count",
}
RULES = ("adopt_figure_counts",)
COUNT_REPAIR_VERSION = "count-repair-v4"

#: Source stamped on an adopted figure field whose corroboration audit passed,
#: when promotion is on. ``FIGURE_REPAIR_SOURCE`` stays on every other fill.
FIGURE_CORROBORATED_SOURCE = "figure_count_corroborated"
#: Stored on every audit record; the trust gate honours only the current one.
CORROBORATION_VERSION = FIGURE_CORROBORATION_VERSION
#: Source label on the variant scans the corroboration audit runs.
AUDIT_SCAN_SOURCE = "count_repair_audit"
#: Rule (a): the same per-variant count stated in non-figure text.
RULE_SAME_COUNT_IN_TEXT = "same_count_in_text"
#: Rule (b): a closed pedigree partition whose carrier total the text states.
RULE_PEDIGREE_PARTITION = "pedigree_partition_text_carriers"
#: Which lane read an adopted value.
READER_LANE = "figure_reader"
PEDIGREE_LANE = "pedigree_roster"
#: Key of the pedigree lane's roster inside ``variant_papers.additional_notes``.
PEDIGREE_NOTE_KEY = "pedigree"
#: Version of the rules that count and bind a pedigree roster: who is a
#: carrier, which status a carrier's own symbol carries, which variant a family
#: is named by. The figure pass stamps it on each roster; a roster counted
#: under other rules is not adopted.
PEDIGREE_ROSTER_VERSION = "pedigree-roster-v2"

#: Per-variant role stamped on each adopted field, in the vocabulary
#: ``pipeline.trust_gate`` reads. Kept in sync with its ``_RECOVERY_ROLE_BY_FIELD``.
FIGURE_COUNT_ROLES = {
    "carriers": "per_variant_carriers",
    "affected": "per_variant_affected",
    "unaffected": "per_variant_unaffected",
}


def _is_count(value: Any) -> bool:
    """A usable count: a non-negative integer, and not a bool."""
    return isinstance(value, int) and not isinstance(value, bool) and value >= 0


# A figure number is only a per-variant patient count if the figure was
# reporting people, not a curve. The reader records what it was looking at in
# the blob's `context`, and these shapes are the ones whose integers are axis
# annotations, at-risk tallies, or plotted sample sizes rather than carriers.
# KCNQ1 18713323 is the worked example: a Kaplan-Meier at-risk table yielded
# 13/8/25/19, and the one figure fill that missed gold on Tier 1 (19 vs 20) came
# from exactly there.
NON_PATIENT_FIGURE_CONTEXT = (
    "kaplan",
    "at risk",
    "at-risk",
    "survival",
    "cumulative",
    "free survival",
    "hazard",
    "axis",
    "x-axis",
    "y-axis",
    "scale bar",
)


def figure_context_is_patient_level(context: Any) -> bool:
    """Whether a figure's own description denotes people rather than a curve."""
    lowered = context.strip().lower() if isinstance(context, str) else ""
    if not lowered:
        # No description, or one that is not text, is not evidence of a
        # patient-level count. Fail closed: on a gene with no gold standard
        # nobody would catch the difference.
        return False
    return not any(marker in lowered for marker in NON_PATIENT_FIGURE_CONTEXT)


def figure_counts(additional_notes: Optional[str]) -> dict:
    """Counts the figure reader serialized into ``additional_notes``.

    Returns only the fields that carry a usable integer, and only when the
    reader's own recorded context says the figure was counting patients. A
    malformed or non-object blob yields nothing rather than raising: this runs
    over every row of a production database and a bad note must never fail the
    step.
    """
    if not additional_notes:
        return {}
    try:
        blob = json.loads(additional_notes)
    except (ValueError, TypeError):
        return {}
    if not isinstance(blob, dict):
        return {}
    if not figure_context_is_patient_level(blob.get("context")):
        return {}
    return {f: blob[f] for f in COUNT_COLUMNS if _is_count(blob.get(f))}


def _merged_counts_violate_closure(counts: dict, fills: dict) -> bool:
    """Return True when adopting *fills* onto *counts* breaks carrier arithmetic closure.

    Guards against figure reads (e.g. a 3-person pedigree) overwriting or filling
    missing sub-fields on a row that already holds a smaller non-null text/table
    carrier total (or an ``uncertain`` count whose sum with the fill exceeds
    ``carriers``), which would otherwise force ``trust_gate`` to quarantine the
    entire row under ``arith_inconsistent``.
    """
    merged = {
        "carriers": counts.get("carriers")
        if counts.get("carriers") is not None
        else fills.get("carriers"),
        "affected": counts.get("affected")
        if counts.get("affected") is not None
        else fills.get("affected"),
        "unaffected": counts.get("unaffected")
        if counts.get("unaffected") is not None
        else fills.get("unaffected"),
        "uncertain": counts.get("uncertain"),
    }
    carriers = merged["carriers"]
    if carriers is None:
        return False
    affected = merged["affected"]
    unaffected = merged["unaffected"]
    uncertain = merged["uncertain"]
    if affected is not None and affected > carriers:
        return True
    if unaffected is not None and unaffected > carriers:
        return True
    part_sum = (affected or 0) + (unaffected or 0) + (uncertain or 0)
    if part_sum > carriers:
        return True
    return False


def adopt_figure_counts(
    counts: dict, notes: Optional[str], layer: Optional[str]
) -> dict:
    """Fill null counts from the figure reader's own serialized reading.

    Refuses to adopt fills that would violate arithmetic closure against counts
    the row already carries from text/table extraction.
    """
    if "figure" not in source_layer_tokens(layer):
        return {}
    fills = {
        f: value for f, value in figure_counts(notes).items() if counts.get(f) is None
    }
    if not fills:
        return {}
    has_existing = any(
        counts.get(k) is not None
        for k in ("carriers", "affected", "unaffected", "uncertain")
    )
    if has_existing and _merged_counts_violate_closure(counts, fills):
        return {}
    return fills


def pedigree_roster(additional_notes: Optional[str]) -> Optional[dict]:
    """The pedigree lane's roster stored for this variant, or None.

    A roster stamped with another ``PEDIGREE_ROSTER_VERSION`` is None: its
    people were counted under other carrier and status rules.
    """
    blob = _json_value(additional_notes, dict, {})
    roster = blob.get(PEDIGREE_NOTE_KEY)
    if not isinstance(roster, dict):
        return None
    return roster if roster.get("version") == PEDIGREE_ROSTER_VERSION else None


def roster_counts(roster: dict) -> Optional[dict]:
    """Recount a stored pedigree roster's genotype-positive people.

    Applies the pedigree lane's own counting rules
    (``pipeline.pedigree_extractor.pedigree_counts``) to each family's people,
    so only people marked ``carrier`` count and a status total exists only where
    every family's legend defines it. Returns None when the roster is
    malformed, gives a carrier a status its family's legend does not define, or
    disagrees with the counts stored beside it: the stored counts are what the
    figure pass wrote, and a roster that no longer adds up to them cannot be
    adopted.
    """
    # Imported here so a database without pedigree rosters never loads the
    # vision module.
    from pipeline.pedigree_extractor import (
        ROSTER_COUNT_KEYS,
        combine_family_counts,
        pedigree_counts,
    )

    families = roster.get("families")
    if not isinstance(families, list) or not families:
        return None
    recounts = []
    for family in families:
        people = family.get("individuals") if isinstance(family, dict) else None
        if not isinstance(people, list) or not all(isinstance(p, dict) for p in people):
            return None
        categories = family.get("status_categories") or []
        if not isinstance(categories, list):
            return None
        if any(
            person.get("carrier") is True
            and person.get("status") not in ("uncertain", *categories)
            for person in people
        ):
            return None
        recount = pedigree_counts(people, categories)
        stated = family.get("counts")
        if not isinstance(stated, dict) or any(
            stated.get(key) != recount[key] for key in ROSTER_COUNT_KEYS
        ):
            return None
        recounts.append(recount)
    total = combine_family_counts(recounts)
    stated = roster.get("counts")
    if not isinstance(stated, dict) or any(
        stated.get(key) != total[key] for key in ROSTER_COUNT_KEYS
    ):
        return None
    return total


def _stored_counts_disagree(counts: dict, recount: dict) -> bool:
    """Whether a count the row already holds differs from the roster's."""
    return any(
        counts.get(field) is not None
        and recount[field] is not None
        and counts[field] != recount[field]
        for field in COUNT_COLUMNS
    )


def adopt_pedigree_counts(counts: dict, notes: Optional[str]) -> dict:
    """Fill null counts from the pedigree roster bound to this variant.

    Adopts nothing when the roster holds no genotype-positive person, or when a
    count the row already holds differs from the roster's: those numbers then
    describe another cohort, and filling the rest from the roster would mix
    the two.
    """
    roster = pedigree_roster(notes)
    recount = roster_counts(roster) if roster else None
    if (
        not recount
        or not recount["carriers"]
        or _stored_counts_disagree(counts, recount)
    ):
        return {}
    return {
        field: recount[field]
        for field in COUNT_COLUMNS
        if recount[field] is not None and counts.get(field) is None
    }


def figure_fills(
    counts: dict, notes: Optional[str], layer: Optional[str]
) -> tuple[dict[str, tuple[int, str]], Optional[str]]:
    """Null fields to fill from figures, each with the lane that read it.

    Returns ``({field: (value, lane)}, conflict)``. A pedigree roster for the
    row supersedes the figure reader's counts only when every count the reader
    reported equals the roster's, and is adopted only when the row's stored
    counts agree with it; otherwise nothing is adopted and ``conflict`` says
    why. A row without a usable roster adopts the reader's counts as before.
    """
    reader = adopt_figure_counts(counts, notes, layer)
    roster = pedigree_roster(notes)
    recount = roster_counts(roster) if roster else None
    if not recount or not recount["carriers"]:
        return {field: (value, READER_LANE) for field, value in reader.items()}, None
    if "figure" in source_layer_tokens(layer) and any(
        recount.get(field) != value for field, value in figure_counts(notes).items()
    ):
        return {}, "figure_reader_disagrees_with_pedigree_roster"
    if _stored_counts_disagree(counts, recount):
        return {}, "stored_counts_disagree_with_pedigree_roster"
    return {
        field: (value, PEDIGREE_LANE)
        for field, value in adopt_pedigree_counts(counts, notes).items()
    }, None


# --------------------------------------------------------------- corroboration

#: Headings under which a harvest appends a model's reading of figure images.
#: That text is a vision read, so it can never corroborate a figure count.
_VISION_SECTION_HEADINGS = ("figure image text", "pedigree analysis")
_HEADING_RE = re.compile(r"^(#{1,6})\s+(.*)$")
_TABLE_SEPARATOR_RE = re.compile(r"^\|?[\s:|-]+\|?$")
_SENTENCE_SPLIT_RE = re.compile(r"(?<=[.!?;])\s+(?=[A-Z0-9(\[\"'])")


def strip_vision_sections(text: str) -> str:
    """Cut source text at the first vision-derived section.

    Harvests append these sections after the body, captions and supplements,
    and the model's transcription inside them carries headings of its own, so
    no later heading can be trusted to end one. Everything from the first such
    heading on is dropped; at worst that loses text appended after it, which
    can only make the audit stricter.
    """
    lines = (text or "").splitlines()
    for index, line in enumerate(lines):
        heading = _HEADING_RE.match(line.strip())
        if heading and heading.group(2).strip().lower().startswith(
            _VISION_SECTION_HEADINGS
        ):
            return "\n".join(lines[:index])
    return "\n".join(lines)


def corroboration_units(text: str) -> list[tuple[str, str]]:
    """Split source text into the spans a corroborating statement may occupy.

    Table rows become ``header + row`` pairs so the header names the column a
    number sits in; prose becomes paragraphs (when short enough to quote) and
    sentences.
    """
    units: list[tuple[str, str]] = []
    prose: list[str] = []
    header: Optional[str] = None

    def flush_prose() -> None:
        paragraph = " ".join(prose).strip()
        prose.clear()
        if not paragraph:
            return
        if len(paragraph) <= GROUNDING_QUOTE_MAX_CHARS:
            units.append(("paragraph", paragraph))
        for sentence in _SENTENCE_SPLIT_RE.split(paragraph):
            if sentence.strip() and sentence.strip() != paragraph:
                units.append(("sentence", sentence.strip()))

    for raw_line in (text or "").splitlines():
        line = raw_line.strip()
        if line.startswith("|") or line.count("|") >= 2:
            flush_prose()
            if _TABLE_SEPARATOR_RE.match(line):
                continue
            if header is None:
                header = line
            else:
                units.append(("table_row", f"{header}\n{line}"))
            continue
        header = None
        if not line or _HEADING_RE.match(line):
            flush_prose()
            continue
        prose.append(line)
    flush_prose()
    return units


def _variant_target(
    variant_id: int, protein: Optional[str], cdna: Optional[str]
) -> Optional[VariantGap]:
    parts = tuple(dict.fromkeys(p.strip() for p in (protein, cdna) if p and p.strip()))
    if not parts:
        return None
    return VariantGap(variant_id, " ".join(parts), [], parts=parts)


def _position_tokens(target: VariantGap) -> set[str]:
    """Digit runs of the variant's notations; any mention of it contains one."""
    return {run for part in target.parts for run in re.findall(r"\d+", part)}


def _scan_unit(unit: str, gene: str, scans: dict[tuple[str, str], Any]) -> Any:
    """The variant scan of one candidate statement, run once per statement."""
    key = (gene, unit)
    if key not in scans:
        from utils.variant_scanner import ScanResult, scan_document_for_variants

        try:
            scans[key] = scan_document_for_variants(
                unit, gene, source=AUDIT_SCAN_SOURCE
            )
        except Exception:  # noqa: BLE001 - an unscanned statement binds nothing
            scans[key] = ScanResult(status="failed", reason="scanner_raised")
    return scans[key]


def _notation_kind(*tokens: Optional[str]) -> str:
    """``cdna`` for a ``c.`` notation, else ``protein``."""
    return (
        "cdna"
        if any(token and token.strip().lower().startswith("c.") for token in tokens)
        else "protein"
    )


#: The standard genetic code, codons in TCAG order.
_CODON_TABLE = dict(
    zip(
        (
            first + second + third
            for first in "TCAG"
            for second in "TCAG"
            for third in "TCAG"
        ),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)
_CODING_SUBSTITUTION_RE = re.compile(r"c\.\(?(\d+)([ACGT])>([ACGT])\)?", re.IGNORECASE)
_PROTEIN_SUBSTITUTION_RE = re.compile(r"([A-Z])(\d+)([A-Z*])")
#: What may separate two notations a statement writes for one allele:
#: "p.G604S (c.1810G>A)", "c.1810G>A p.(Gly604Ser)", "c.1810G>A/p.G604S".
_ALIAS_GAP = r"[\s()\[\]/]{0,4}"


def _coding_substitution(notation: Optional[str]) -> Optional[tuple[int, str, str]]:
    """``(position, ref, alt)`` of an exonic single-base ``c.`` substitution."""
    match = _CODING_SUBSTITUTION_RE.fullmatch(re.sub(r"\s+", "", notation or ""))
    if match is None:
        return None
    return int(match.group(1)), match.group(2).upper(), match.group(3).upper()


def _protein_substitution(
    notation: Optional[str], gene: str
) -> Optional[tuple[str, int, str]]:
    """``(ref, residue, alt)`` of a single amino-acid substitution or stop gain."""
    from utils.variant_normalizer import normalize_variant

    try:
        short = normalize_variant(notation or "", gene) or ""
    except Exception:  # noqa: BLE001 - an unparseable notation bridges nothing
        return None
    match = _PROTEIN_SUBSTITUTION_RE.fullmatch(short.strip())
    if match is None or match.group(1) == "X":
        return None
    alt = "*" if match.group(3) == "X" else match.group(3)
    return match.group(1), int(match.group(2)), alt


def _codon_relation(cdna: str, protein: str, gene: str) -> Optional[str]:
    """Whether a ``c.`` substitution gives a protein substitution.

    ``"encodes"`` when, at the protein's codon, every codon of its reference
    residue that has the ``c.`` reference base at that position turns into the
    alternate residue under the ``c.`` change; ``"may_encode"`` when only some
    do, so the answer rests on a base neither notation states (``c.1810G>A``
    gives p.G604S from GGT or GGC, p.G604R from GGA or GGG); None when none
    does, the codons differ, or either is not a single substitution.
    """
    substitution = _coding_substitution(cdna)
    change = _protein_substitution(protein, gene)
    if substitution is None or change is None:
        return None
    position, ref_base, alt_base = substitution
    ref_residue, residue, alt_residue = change
    if (position + 2) // 3 != residue:
        return None
    offset = (position - 1) % 3
    outcomes = {
        _CODON_TABLE[codon[:offset] + alt_base + codon[offset + 1 :]]
        for codon, amino_acid in _CODON_TABLE.items()
        if amino_acid == ref_residue and codon[offset] == ref_base
    }
    if alt_residue not in outcomes:
        return None
    return "encodes" if outcomes == {alt_residue} else "may_encode"


def _written_as_alias(text: str, first: str, second: str) -> bool:
    """Whether ``text`` writes the two notations side by side as one allele."""
    return any(
        re.search(re.escape(left) + _ALIAS_GAP + re.escape(right), text)
        for left, right in ((first, second), (second, first))
    )


def scan_names_only_target(
    variants: list, target: VariantGap, gene: str, text: str = ""
) -> bool:
    """Whether every variant a complete scan of ``text`` found denotes ``target``.

    A token denotes the target when it matches one of the target's notations.
    A token written in a notation the target does not carry (``c.1810G>A``
    beside a target stored only as ``p.G604S``) denotes it only when its change
    gives the target's amino-acid change at the target's codon
    (``_codon_relation``). When that rests on a base the notations leave
    unstated, the statement must also write the token as the target's alias,
    directly beside a notation that matches ("p.G604S (c.1810G>A)"). Any other
    token is another variant: ``c.1810G>T`` (p.G604C) or the intronic
    ``c.1810+1G>A`` beside ``p.G604S``, or ``p.G604D`` beside a stored
    ``p.G604S``. This is never looser than
    ``count_recovery.quote_binds_variant`` on a complete scan, so that
    validator's binding on the exact notation, used when its own re-scan does
    not complete, accepts nothing a complete scan would refuse.
    """
    matched = [
        any(
            _notation_matches_target(token, target, gene)
            for token in (variant.raw_text, variant.normalized)
            if token
        )
        for variant in variants
    ]
    if all(matched):
        return True
    parts = target.parts or (target.notation,)
    target_kinds = {_notation_kind(part) for part in parts}
    named = [
        variant.raw_text
        for variant, is_match in zip(variants, matched)
        if is_match and variant.raw_text
    ]
    for variant, is_match in zip(variants, matched):
        if is_match:
            continue
        tokens = [token for token in (variant.raw_text, variant.normalized) if token]
        kind = _notation_kind(*tokens)
        if kind in target_kinds:
            return False
        relations = {
            _codon_relation(token, part, gene)
            if kind == "cdna"
            else _codon_relation(part, token, gene)
            for token in tokens
            for part in parts
        }
        if "encodes" in relations:
            continue
        if (
            "may_encode" in relations
            and variant.raw_text
            and any(_written_as_alias(text, variant.raw_text, other) for other in named)
        ):
            continue
        return False
    return True


def find_text_support(
    units: list[tuple[str, str]],
    target: VariantGap,
    gene: str,
    field: str,
    value: int,
    *,
    scans: Optional[dict[tuple[str, str], Any]] = None,
) -> tuple[Optional[dict], dict[str, int]]:
    """The first unit that states ``value`` as ``field`` for ``target``.

    Returns ``(support, scan_statuses)``: ``support`` is None when no unit
    does, and ``scan_statuses`` counts the variant-scan status of every
    candidate unit examined. A unit binds only when its variant scan completed
    and every variant it found denotes ``target`` (``scan_names_only_target``);
    a scan that timed out, failed or was skipped cannot show that, so the unit
    corroborates nothing. ``scans`` caches each unit's scan across calls.
    """
    scans = {} if scans is None else scans
    statuses: dict[str, int] = {}
    positions = _position_tokens(target)
    for kind, unit in units:
        if positions and not any(position in unit for position in positions):
            continue
        if not _number_occurrences(_normalize(unit), value):
            continue
        # Prose evidence needs both the count statement and the variant binding;
        # check the cheap half first, since binding runs the variant scanner.
        if "|" not in unit and not quote_supports(unit, value, field=field):
            continue
        scanned = _scan_unit(unit, gene, scans)
        statuses[scanned.status] = statuses.get(scanned.status, 0) + 1
        if scanned.status != "complete" or not scan_names_only_target(
            scanned.variants, target, gene, unit
        ):
            continue
        evidence = _count_evidence(unit, target, gene, field, value)
        if evidence is None:
            continue
        return {
            "source_kind": kind,
            "quote": unit[:GROUNDING_QUOTE_MAX_CHARS],
            "locator": evidence["evidence_locator"],
        }, statuses
    return None, statuses


def _uncorroborated(
    lane: str, reason: str, variant_scans: Optional[dict[str, int]] = None
) -> dict:
    return {
        "status": "uncorroborated",
        "lane": lane,
        "reason": reason,
        "variant_scans": dict(variant_scans or {}),
        "version": CORROBORATION_VERSION,
    }


def _add_statuses(total: dict[str, int], statuses: dict[str, int]) -> None:
    for status, count in statuses.items():
        total[status] = total.get(status, 0) + count


def audit_figure_fills(
    fills: dict[str, tuple[int, str]],
    *,
    counts: dict,
    roster: Optional[dict],
    target: Optional[VariantGap],
    gene: Optional[str],
    source_text: Optional[str],
    scans: Optional[dict[tuple[str, str], Any]] = None,
) -> dict[str, dict]:
    """Decide, per adopted field, whether non-figure source corroborates it.

    ``counts`` are the row's stored counts before this fill. Returns one record
    per field of ``fills``: ``status`` (``corroborated``/``uncorroborated``),
    the ``lane`` that read the value, either the ``rule``, ``quote`` and
    ``locator`` that passed or the ``reason`` none did, and ``variant_scans``:
    how many candidate statements examined for the field had each variant-scan
    status (``complete``, ``timed_out``, ``failed``, ``skipped``). Only a
    statement whose scan completed can corroborate. ``scans`` caches each
    statement's scan across calls.
    """
    if target is None or not gene:
        return {
            field: _uncorroborated(lane, "variant notation unavailable")
            for field, (_, lane) in fills.items()
        }
    units: list[tuple[str, str]] = []
    if source_text:
        units.extend(corroboration_units(strip_vision_sections(source_text)))
    for family in (roster or {}).get("families") or []:
        caption = family.get("caption") if isinstance(family, dict) else None
        if isinstance(caption, str) and caption.strip():
            units.append(("figure_caption", caption.strip()))
            units.extend(
                ("figure_caption", sentence)
                for sentence in _SENTENCE_SPLIT_RE.split(caption.strip())
                if sentence.strip() and sentence.strip() != caption.strip()
            )
    if not units:
        return {
            field: _uncorroborated(lane, "no non-figure source text available")
            for field, (_, lane) in fills.items()
        }

    scans = {} if scans is None else scans
    examined: dict[str, dict[str, int]] = {field: {} for field in fills}
    outcomes: dict[str, dict] = {}
    for field, (value, lane) in fills.items():
        support, statuses = find_text_support(
            units, target, gene, field, value, scans=scans
        )
        _add_statuses(examined[field], statuses)
        if support:
            outcomes[field] = {
                "status": "corroborated",
                "lane": lane,
                "rule": RULE_SAME_COUNT_IN_TEXT,
                "variant_scans": dict(examined[field]),
                "version": CORROBORATION_VERSION,
                **support,
            }

    pending = [
        field
        for field, (_, lane) in fills.items()
        if field in ("affected", "unaffected")
        and lane == PEDIGREE_LANE
        and field not in outcomes
    ]
    recount = roster_counts(roster) if roster else None
    if pending and recount:
        carriers = recount["carriers"]
        same_cohort = counts.get("carriers") in (None, carriers)
        closed = (
            recount["affected"] is not None
            and recount["unaffected"] is not None
            and recount["affected"] + recount["unaffected"] + recount["uncertain"]
            == carriers
        )
        support, statuses = (
            find_text_support(units, target, gene, "carriers", carriers, scans=scans)
            if same_cohort and closed
            else (None, {})
        )
        for field in pending:
            _add_statuses(examined[field], statuses)
            if support is None:
                continue
            outcomes[field] = {
                "status": "corroborated",
                "lane": PEDIGREE_LANE,
                "rule": RULE_PEDIGREE_PARTITION,
                "variant_scans": dict(examined[field]),
                "version": CORROBORATION_VERSION,
                "partition": {
                    key: recount[key]
                    for key in ("carriers", "affected", "unaffected", "uncertain")
                },
                **support,
            }

    for field, (_, lane) in fills.items():
        if field in outcomes:
            continue
        if field in pending:
            reason = (
                "no non-figure text states this count, and the roster's "
                "carrier total is not stated in text for a closed partition"
            )
        elif field == "carriers":
            reason = "no non-figure text states this carrier count for the variant"
        else:
            reason = "no non-figure text states this count for the variant"
        unchecked = sum(
            count for status, count in examined[field].items() if status != "complete"
        )
        if unchecked:
            reason += (
                f"; {unchecked} candidate statement(s) left unchecked by an "
                "incomplete variant scan"
            )
        outcomes[field] = _uncorroborated(lane, reason, examined[field])
    return outcomes


def _json_value(raw: Any, expected_type: type, default: Any) -> Any:
    try:
        value = json.loads(raw) if raw else default
    except (TypeError, ValueError, json.JSONDecodeError):
        return default
    return value if isinstance(value, expected_type) else default


#: Columns the driving query needs, per table.
_REQUIRED_INPUTS = {
    "variant_papers": ("variant_id", "pmid", "additional_notes", "source_layer"),
    "penetrance_data": (
        "penetrance_id",
        "variant_id",
        "pmid",
        "total_carriers_observed",
        "affected_count",
        "unaffected_count",
    ),
}


def _missing_inputs(cur: sqlite3.Cursor) -> list[str]:
    """Which tables or columns the driving query needs and this DB lacks."""
    missing: list[str] = []
    for table, columns in _REQUIRED_INPUTS.items():
        present = {info[1] for info in cur.execute(f"PRAGMA table_info({table})")}
        if not present:
            missing.append(f"no {table} table")
            continue
        absent = [name for name in columns if name not in present]
        if absent:
            missing.append(f"{table} is missing {', '.join(absent)}")
    return missing


def _stamp_figure_provenance(
    cur: sqlite3.Cursor,
    variant_id: Any,
    pmid: Any,
    outcomes: dict[str, dict],
    columns: set[str],
    *,
    promote: bool = False,
) -> None:
    """Record which fields this pass filled, so the trust gate can rule on them.

    This pass writes values and provenance; it does not write trust. An earlier
    version set ``trust_tier``/``field_trust``/``trust_reasons`` directly, which
    accomplished nothing: the trust gate (Step 3.7) rebuilds those columns from
    scratch a few steps later and keeps only ``paper_final_check:`` reasons, so
    the quarantine, its reason, and its source tag were all erased inside the
    same run and the adopted counts landed trusted. Stamping provenance instead
    lets the gate re-derive ``figure_count_unverified`` itself, which also makes
    a standalone re-run of the gate idempotent.

    Marks only the fields actually adopted here, not every field the figure
    reader happened to see, so a count that some other layer supplied in the
    meantime is not mistaken for a vision read. ``outcomes`` maps each adopted
    field to its corroboration audit record, always stored beside the source
    tag; the tag says ``figure_count_corroborated`` only when ``promote`` is on
    and the audit passed.
    """
    if "count_provenance" not in columns:
        return
    row = cur.execute(
        "SELECT count_provenance FROM variant_papers WHERE variant_id=? AND pmid=?",
        (variant_id, pmid),
    ).fetchone()
    provenance = _json_value(row[0] if row else None, dict, {})
    for field in sorted(outcomes):
        outcome = outcomes[field]
        provenance[f"{field}_source"] = (
            FIGURE_CORROBORATED_SOURCE
            if promote and outcome.get("status") == "corroborated"
            else FIGURE_REPAIR_SOURCE
        )
        provenance[f"{field}_corroboration"] = outcome
        provenance.setdefault(f"{field}_count_type", FIGURE_COUNT_ROLES[field])
    provenance["figure_count_repair_version"] = COUNT_REPAIR_VERSION
    cur.execute(
        "UPDATE variant_papers SET count_provenance=? WHERE variant_id=? AND pmid=?",
        (json.dumps(provenance, sort_keys=True), variant_id, pmid),
    )


def _default_source_roots(db: Path) -> list[Path]:
    """The run's own source text first; the shared corpus only when allowed.

    ``corpus_root()`` is a guessed workstation path unless ``GVF_CORPUS_DIR``
    names it, so it is dropped when local-data discovery is disabled.
    """
    roots = default_source_roots(db)
    if local_data_discovery_disabled() and not os.environ.get("GVF_CORPUS_DIR"):
        guessed = corpus_root()
        roots = [root for root in roots if root != guessed]
    return roots


def _variant_identity(
    cur: sqlite3.Cursor, variant_id: Any
) -> tuple[Optional[str], Optional[VariantGap]]:
    """``(gene, target)`` naming a stored variant for the corroboration audit."""
    try:
        row = cur.execute(
            "SELECT gene_symbol, protein_notation, cdna_notation FROM variants "
            "WHERE variant_id=?",
            (variant_id,),
        ).fetchone()
    except sqlite3.OperationalError:
        return None, None
    if row is None:
        return None, None
    return row[0], _variant_target(int(variant_id), row[1], row[2])


def apply_count_repair(
    db,
    *,
    rules: Optional[set] = None,
    dry_run: bool = False,
    logger: Optional[Any] = None,
    source_for_pmid: Optional[Callable[[str], Optional[str]]] = None,
    promote_corroborated: Optional[bool] = None,
) -> dict:
    """Repair counts across a run database. Returns a per-rule change summary.

    ``source_for_pmid`` returns a paper's source text for the corroboration
    audit; by default it is read from the run directory beside ``db`` (and the
    shared corpus, when local-data discovery is allowed). The audit runs and is
    recorded on every fill; ``promote_corroborated`` (None = the
    ``FIGURE_COUNT_PROMOTION_ENABLED`` setting, default off) decides whether a
    corroborated fill is stamped ``figure_count_corroborated``.
    """
    db = Path(db)
    enabled = set(RULES) if rules is None else {r for r in rules if r in RULES}
    promote = (
        figure_count_promotion_enabled()
        if promote_corroborated is None
        else bool(promote_corroborated)
    )
    summary = {
        "rows_examined": 0,
        "rows_changed": 0,
        "rows_created": 0,
        "ambiguous_variant_papers": 0,
        "dry_run": dry_run,
        "figure_count_promotion": promote,
        "figure_fields_audited": 0,
        "figure_fields_corroborated": 0,
        "figure_fields_uncorroborated": 0,
        "figure_fields_scan_incomplete": 0,
        "figure_fields_promoted": 0,
        "pedigree_fields_adopted": 0,
        "figure_lane_conflicts": 0,
    }
    summary.update({rule: 0 for rule in RULES})
    if not enabled:
        return summary

    resolvers: dict[str, Callable[[str], Optional[str]]] = {}
    texts: dict[tuple[str, str], Optional[str]] = {}
    scans: dict[tuple[str, str], Any] = {}

    def source_text(gene: str, pmid: str) -> Optional[str]:
        key = (gene, pmid)
        if key not in texts:
            try:
                if source_for_pmid is not None:
                    texts[key] = source_for_pmid(pmid)
                else:
                    if gene not in resolvers:
                        resolvers[gene] = make_source_resolver(
                            gene, _default_source_roots(db)
                        )
                    texts[key] = resolvers[gene](pmid)
            except OSError as exc:
                if logger:
                    logger.warning(
                        "count repair: cannot read PMID %s source: %s", pmid, exc
                    )
                texts[key] = None
        return texts[key]

    con = sqlite3.connect(str(db))
    try:
        con.row_factory = sqlite3.Row
        cur = con.cursor()
        variant_paper_columns = {
            info[1] for info in cur.execute("PRAGMA table_info(variant_papers)")
        }
        observed_layer_expr = (
            "COALESCE(vp.observed_source_layers, vp.source_layer)"
            if "observed_source_layers" in variant_paper_columns
            else "vp.source_layer"
        )
        pd_columns = {
            r[1] for r in cur.execute("PRAGMA table_info(penetrance_data)").fetchall()
        }
        uncertain_expr = (
            "pd.uncertain_count AS uncertain"
            if "uncertain_count" in pd_columns
            else "NULL AS uncertain"
        )
        # Driven from variant_papers, not penetrance_data. A penetrance row only
        # exists once some count was already non-null (harvesting/
        # migrate_to_sqlite.py), so the figure rows this pass exists to rescue
        # have no row to UPDATE — they need one inserted.
        try:
            rows = list(
                cur.execute(
                    f"""SELECT pd.penetrance_id AS penetrance_id,
                              vp.variant_id    AS variant_id,
                              vp.pmid          AS pmid,
                              pd.total_carriers_observed AS carriers,
                              pd.affected_count          AS affected,
                              pd.unaffected_count        AS unaffected,
                              {uncertain_expr},
                              vp.additional_notes AS additional_notes,
                              vp.source_layer     AS source_layer,
                              {observed_layer_expr} AS observed_source_layers,
                              (SELECT COUNT(*) FROM penetrance_data siblings
                               WHERE siblings.variant_id = vp.variant_id
                                 AND siblings.pmid = vp.pmid) AS penetrance_rows
                       FROM variant_papers vp
                       LEFT JOIN penetrance_data pd
                              ON pd.penetrance_id = (
                                  SELECT MIN(parent.penetrance_id)
                                  FROM penetrance_data parent
                                  WHERE parent.variant_id = vp.variant_id
                                    AND parent.pmid = vp.pmid
                              )"""
                )
            )
        except sqlite3.OperationalError as exc:
            # Name what is actually missing. A bare handler here reported "no
            # variant_papers table" for a missing *column* too, so a DB whose
            # variant_papers predates the `source_layer` migration silently
            # produced rows_examined=0 and the run looked like it had nothing to
            # repair rather than like it could not look.
            missing = _missing_inputs(cur)
            message = (
                f"count repair: {', '.join(missing)}; nothing to do"
                if missing
                else f"count repair: cannot read the count tables ({exc}); nothing to do"
            )
            if logger:
                logger.warning(message)
            summary["skipped_reason"] = message
            return summary

        if not dry_run:
            cur.execute(
                """CREATE TABLE IF NOT EXISTS count_repair_log(
                    penetrance_id INTEGER, variant_id INTEGER, pmid TEXT,
                    field TEXT, previous_value INTEGER, new_value INTEGER,
                    rule TEXT, repaired_at TEXT
                )"""
            )

        stamp = datetime.now(timezone.utc).isoformat()
        for row in rows:
            summary["rows_examined"] += 1
            if row["penetrance_rows"] > 1:
                # A single figure observation cannot be assigned safely to an
                # unspecified cohort. Leave every sibling untouched.
                summary["ambiguous_variant_papers"] += 1
                continue
            counts = {f: row[f] for f in COUNT_COLUMNS}
            counts["uncertain"] = row["uncertain"]
            fills, conflict = figure_fills(
                counts, row["additional_notes"], row["observed_source_layers"]
            )
            if conflict:
                summary["figure_lane_conflicts"] += 1
                if logger:
                    logger.info(
                        "count repair: PMID %s variant %s adopts no figure count (%s)",
                        row["pmid"],
                        row["variant_id"],
                        conflict,
                    )
            if not fills:
                continue
            try:
                gene, target = _variant_identity(cur, row["variant_id"])
                outcomes = audit_figure_fills(
                    fills,
                    counts=counts,
                    roster=pedigree_roster(row["additional_notes"]),
                    target=target,
                    gene=gene,
                    source_text=(
                        source_text(gene, str(row["pmid"])) if gene and target else None
                    ),
                    scans=scans,
                )
            except Exception as exc:  # noqa: BLE001 - the audit never blocks a fill
                # The audit only decides a label, so a failure leaves every
                # fill uncorroborated (masked) rather than costing the run the
                # fills themselves.
                if logger:
                    logger.warning(
                        "count repair: corroboration audit failed for PMID %s "
                        "variant %s: %s",
                        row["pmid"],
                        row["variant_id"],
                        exc,
                    )
                reason = f"corroboration audit failed: {type(exc).__name__}: {exc}"
                outcomes = {
                    field: _uncorroborated(lane, reason[:300])
                    for field, (_, lane) in fills.items()
                }
            summary["rows_changed"] += 1
            penetrance_id = row["penetrance_id"]
            if penetrance_id is None and not dry_run:
                cur.execute(
                    "INSERT INTO penetrance_data(variant_id, pmid) VALUES(?,?)",
                    (row["variant_id"], row["pmid"]),
                )
                penetrance_id = cur.lastrowid
                summary["rows_created"] += 1
            elif penetrance_id is None:
                summary["rows_created"] += 1
            for field, (value, lane) in fills.items():
                rule = "adopt_figure_counts"
                summary[rule] += 1
                summary["pedigree_fields_adopted"] += lane == PEDIGREE_LANE
                summary["figure_fields_audited"] += 1
                if outcomes[field]["status"] == "corroborated":
                    summary["figure_fields_corroborated"] += 1
                    summary["figure_fields_promoted"] += promote
                else:
                    summary["figure_fields_uncorroborated"] += 1
                    summary["figure_fields_scan_incomplete"] += any(
                        status != "complete"
                        for status in outcomes[field].get("variant_scans") or {}
                    )
                if dry_run:
                    continue
                cur.execute(
                    f"UPDATE penetrance_data SET {COUNT_COLUMNS[field]} = ? "
                    "WHERE penetrance_id = ?",
                    (value, penetrance_id),
                )
                cur.execute(
                    "INSERT INTO count_repair_log(penetrance_id, variant_id, pmid, "
                    "field, previous_value, new_value, rule, repaired_at) "
                    "VALUES(?,?,?,?,?,?,?,?)",
                    (
                        penetrance_id,
                        row["variant_id"],
                        row["pmid"],
                        field,
                        counts[field],
                        value,
                        rule,
                        stamp,
                    ),
                )
            if not dry_run:
                _stamp_figure_provenance(
                    cur,
                    row["variant_id"],
                    row["pmid"],
                    outcomes,
                    variant_paper_columns,
                    promote=promote,
                )
        if dry_run:
            con.rollback()
        else:
            con.commit()
    finally:
        con.close()

    if logger:
        logger.info(
            "count repair%s: %d/%d rows changed (figure=%d, pedigree=%d, "
            "lane conflicts=%d); corroboration audit: %d audited, %d corroborated, "
            "%d promoted (promotion %s), %d uncorroborated with an incomplete "
            "variant scan",
            " (dry run)" if dry_run else "",
            summary["rows_changed"],
            summary["rows_examined"],
            summary["adopt_figure_counts"],
            summary["pedigree_fields_adopted"],
            summary["figure_lane_conflicts"],
            summary["figure_fields_audited"],
            summary["figure_fields_corroborated"],
            summary["figure_fields_promoted"],
            "on" if promote else "off",
            summary["figure_fields_scan_incomplete"],
        )
    return summary
