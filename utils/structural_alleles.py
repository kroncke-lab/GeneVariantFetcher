"""Generic structural-allele equivalence.

Maps literature spellings (``EXON 3 DELETION``, ``ΔKPQ``, ``INS G 1682``) onto
protein-range events using the gene's cached RefSeq protein and the NCBI exon
map for its canonical transcript. No per-variant or per-gene special cases.

Fail closed when the gene has no map/sequence, an exon span is not an in-frame
coding block, or a delta peptide is missing or occurs more than once.
"""

from __future__ import annotations

import json
import logging
import re
from functools import lru_cache
from importlib.resources import files
from typing import Any, Iterable, Optional

logger = logging.getLogger(__name__)

_AA3_TO_1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

_EXON_EVENT_RE = re.compile(
    r"(?:"
    # Head-op with optional parenthesized exon or gene/connector words in middle:
    # "deletion of exon 3", "complete deletion of RYR2 exon 3",
    # "deletion involving exon 3", "deletion encompassing exons 1 through 4",
    # "duplication spanning from exon 15 to exon 28", "del ex3", "del(exon 3)"
    r"(?P<op>del(?:etion)?|dup(?:lication)?)"
    r"(?:\s*\(\s*|\s+(?:(?:of|involving|encompassing|spanning(?:\s+from)?)\s+)?(?:(?:the\s+)?[A-Za-z0-9'-]+\s+){0,3})"
    r"ex(?:ons?)?\s*(?P<e1>\d+)"
    r"(?:\s*(?:[-–—_]|to|through)\s*(?:ex(?:ons?)?\s*)?(?P<e2>\d+))?\s*\)?"
    # Tail-op: "EXON 3 DELETION", "exon 3 deletions", "EX6-14DEL", "EXON15_28DUP",
    # "EXON23_DELETION", "EX3_DEL", "exons 4 to 15 deletion", "EXON5,6,7XDUP"
    r"|\bex(?:ons?)?\s*(?P<e1b>\d+)"
    r"(?:(?P<elist>(?:\s*,\s*\d+)+)|\s*(?:[-–—_]|to|through)\s*(?:ex(?:ons?)?\s*)?(?P<e2b>\d+))?"
    r"(?:\s*[_x×-]?\s*)(?!ivs\b)(?P<opb>del(?:etions?)?|dup(?:lications?)?)\b"
    # Canonical colon key: del:exon3, dup:exon9-14
    r"|(?P<opc>del|dup):exon(?P<e1c>\d+)(?:-(?P<e2c>\d+))?"
    r")",
    re.IGNORECASE,
)
_EXON_PROSE_BRIDGE_RE = re.compile(
    r"\b(?P<op>del(?:etion)?|dup(?:lication)?)\b[^.]{0,120}?"
    r"\b(?:from\s+)?ex(?:ons?)?\s*(?P<e1>\d+)"
    r"(?:\s*(?:[-–—_]|to|through|and)\s*(?:ex(?:ons?)?\s*)?(?P<e2>\d+))?\b",
    re.IGNORECASE,
)
_EXON_COMMA_PROSE_RE = re.compile(
    r"\b(?P<op>del(?:etion)?|dup(?:lication)?)\b[^.]{0,120}?"
    r"\bex(?:ons?)?\s*(?P<e1>\d+(?:\s*,\s*\d+)+(?:\s*,?\s*and\s+\d+)?)\b",
    re.IGNORECASE,
)
_EXON_TAIL_LONG_RE = re.compile(
    r"\bex(?:ons?)?\s*(?P<e1>\d+)"
    r"(?:\s*(?:[-–—_]|to|through)\s*(?:ex(?:ons?)?\s*)?(?P<e2>\d+))?"
    r"(?:\s+of\s+[A-Za-z0-9-]+)?\s+(?!ivs\b)(?P<op>del(?:etion)?|dup(?:lication)?)\b",
    re.IGNORECASE,
)
_WHOLE_GENE_RE = re.compile(
    r"(?:"
    r"\b(?:whole[- ]?gene|entire(?:\s+gene)?|complete(?:\s+gene)?|full[- ]?gene)\s+"
    r"(?P<op1>del(?:etion)?|dup(?:lication)?)\b"
    r"|\b(?P<op2>del(?:etion)?|dup(?:lication)?)\s+of\s+(?:the\s+)?"
    r"(?:(?:whole|entire|complete)\s+)?(?:[A-Za-z0-9-]+\s+)?gene\b"
    r"|\b(?:complete|entire|whole|heterozygous|homozygous)\s+"
    r"(?P<op3>del(?:etion)?|dup(?:lication)?)\s+of\s+(?:the\s+)?(?P<g3>[A-Z][A-Z0-9]{2,9})(?:\s+gene)?\b"
    r"|\b(?P<g4>[A-Z][A-Z0-9]{2,9})(?:\s+gene\s+|_)(?P<op4>del(?:etion)?|dup(?:lication)?)\b"
    r"|(?P<op5>del|dup):wholegene\b"
    r")",
    re.IGNORECASE,
)
_CYTO_BAND_RE = re.compile(
    r"(?:"
    r"\b(?P<op1>del|dup)\s*\(\s*(?P<chr1>\d{1,2}|[XY])\s*\)"
    r"(?:\s*\(\s*(?P<arm1>[pq]\d+(?:\.\d+)?(?:\s*[-–—]?\s*[pq]?(?:\d+(?:\.\d+)?|ter))?)\s*\))?"
    r"|\b(?P<chr2>\d{1,2}|[XY])(?P<b1>[pq]\d+(?:\.\d+)?)"
    r"(?:\s*[-–—]?\s*(?P<b2>[pq]?(?:\d+(?:\.\d+)?|ter)))?"
    r"\s*(?P<op2>del(?:etion)?|dup(?:lication)?)\b"
    r"|\b(?:interstitial\s+)?(?P<op3>del(?:etion)?|dup(?:lication)?)\s+(?:of\s+)?"
    r"(?P<chr3>\d{1,2}|[XY])(?P<b3>[pq]\d+(?:\.\d+)?)"
    r"(?:\s*[-–—]?\s*(?P<b4>[pq]?(?:\d+(?:\.\d+)?|ter)))?"
    r")",
    re.IGNORECASE,
)
_CDNA_EXON_SPAN_RE = re.compile(
    r"(?:^|[^A-Za-z0-9])(?:c\.)?(?P<p1>\d+)\s*(?P<s1>[+-])\s*(?:\?|\d+)\s*_\s*"
    r"(?:c\.)?(?P<p2>\d+)\s*(?P<s2>[+-])\s*(?:\?|\d+)\s*"
    r"(?P<op>del|dle|dup)(?:\d+)?(?:ins[ACGT]+)?(?=$|[^A-Za-z])",
    re.IGNORECASE,
)
_IVS_RE = re.compile(
    r"^(?:c\.)?IVS\s*(?P<ivs>\d+)\s*"
    r"(?:(?P<site>as|ds)\s*)?"
    r"(?P<sign>[+-])?\s*(?P<off>\d+)\s*"
    r"(?P<change>(?:[ACGT]\s*(?:>|->|/|→)\s*[ACGT])"
    r"|(?:del[ACGT0-9]*ins[ACGT]+)"
    r"|(?:(?:del|dup|ins)[ACGT0-9]*))$",
    re.IGNORECASE,
)
_CDNA_INTRONIC_RE = re.compile(
    r"^c\.(?P<pos>\d+)(?P<sign>[+-])(?P<off>\d+)"
    r"(?P<change>(?:[ACGT]>[ACGT])|(?:del[ACGT0-9]*ins[ACGT]+)|(?:(?:del|dup|ins)[ACGT0-9]*))$",
    re.IGNORECASE,
)
_DELTA_RE = re.compile(
    r"(?:Δ|∆|delta)\s*+-?\s*+([A-Z]{2,}|[A-Z][a-z]{2}(?:[A-Z][a-z]{2})+)",
    re.IGNORECASE,
)
# Public aliases: the variant scanner must iterate matches over free text; the
# parse_* helpers only classify an already-isolated token.
EXON_EVENT_RE = _EXON_EVENT_RE
DELTA_RE = _DELTA_RE
_RANGE_DEL_RE = re.compile(
    r"(?:p\.)?(?:(?P<r1>[A-Z][a-z]{2})|(?P<s1>[A-Z]))(?P<p1>\d+)"
    r"[_-](?:(?P<r2>[A-Z][a-z]{2})|(?P<s2>[A-Z]))(?P<p2>\d+)del\d*",
    re.IGNORECASE,
)
_SINGLE_INDEL_RE = re.compile(
    r"^(?:p\.)?(?:(?P<r1>[A-Z][a-z]{2})|(?P<s1>[A-Z]))(?P<p1>\d+)"
    r"(?:[_-](?:(?P<r2>[A-Z][a-z]{2})|(?P<s2>[A-Z]))(?P<p2>\d+))?"
    r"(?P<op>del|dup)\d*$",
    re.IGNORECASE,
)
_INS_POS_RE = re.compile(
    r"\bins\s+[ACGT]+\s+(\d+)\b",
    re.IGNORECASE,
)


def parse_ncbi_feature_table(
    text: str,
) -> tuple[list[tuple[int, int]], Optional[tuple[int, int]]]:
    """Return ``(exon_spans, cds_span)`` from an NCBI ``rettype=ft`` table."""
    exons: list[tuple[int, int]] = []
    cds: Optional[tuple[int, int]] = None
    for raw in text.splitlines():
        if raw.startswith(">") or raw.startswith("\t"):
            continue
        parts = raw.split("\t")
        if len(parts) < 3 or not parts[0] or not parts[1]:
            continue
        try:
            start, end = int(parts[0]), int(parts[1])
        except ValueError:
            continue
        if start > end:
            start, end = end, start
        kind = parts[2]
        if kind == "exon":
            exons.append((start, end))
        elif kind == "CDS" and cds is None:
            cds = (start, end)
    return exons, cds


def build_exon_records(
    exons: list[tuple[int, int]],
    cds: tuple[int, int],
    sequence: str,
) -> list[dict[str, Any]]:
    """Intersect transcript exons with CDS and attach in-frame protein spans."""
    cds_start, cds_end = cds
    protein_nt = 3 * len(sequence)
    coding_offset = 0
    records: list[dict[str, Any]] = []
    for idx, (estart, eend) in enumerate(exons, start=1):
        ov_start = max(estart, cds_start)
        ov_end = min(eend, cds_end)
        if ov_start > ov_end:
            records.append(
                {
                    "exon": idx,
                    "transcript_start": estart,
                    "transcript_end": eend,
                    "coding_nt": 0,
                    "protein_nt": 0,
                    "codon_aligned": False,
                    "in_frame": False,
                }
            )
            continue
        n_nt = ov_end - ov_start + 1
        protein_here = max(0, min(n_nt, protein_nt - coding_offset))
        aligned = coding_offset % 3 == 0
        in_frame = aligned and protein_here > 0 and protein_here % 3 == 0
        rec: dict[str, Any] = {
            "exon": idx,
            "transcript_start": estart,
            "transcript_end": eend,
            "coding_nt": n_nt,
            "protein_nt": protein_here,
            "cds_nt_start": coding_offset + 1,
            "cds_nt_end": coding_offset + n_nt,
            "codon_aligned": aligned,
            "in_frame": in_frame,
        }
        if in_frame:
            aa_start = coding_offset // 3 + 1
            aa_end = (coding_offset + protein_here) // 3
            rec["aa_start"] = aa_start
            rec["aa_end"] = aa_end
            rec["aa_start_res"] = sequence[aa_start - 1]
            rec["aa_end_res"] = sequence[aa_end - 1]
            rec["protein_del"] = protein_range_key(sequence, aa_start, aa_end)
        records.append(rec)
        coding_offset += n_nt
    return records


def protein_range_key(sequence: str, aa_start: int, aa_end: int) -> str:
    return f"{sequence[aa_start - 1]}{aa_start}_{sequence[aa_end - 1]}{aa_end}del"


@lru_cache(maxsize=32)
def load_exon_maps() -> dict[str, Any]:
    path = files("gvf_data").joinpath("reference_sequences/exon_maps.json")
    if not path.is_file():
        return {}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning("exon map load failed: %s", exc)
        return {}
    genes = payload.get("genes") if isinstance(payload, dict) else None
    return genes if isinstance(genes, dict) else {}


def exon_map_for(gene: str) -> Optional[dict[str, Any]]:
    if not gene:
        return None
    return load_exon_maps().get(gene.upper())


def parse_exon_event(text: str) -> Optional[tuple[str, int, int]]:
    """Return ``(del|dup, first_exon, last_exon)`` or None."""
    if not text:
        return None
    raw = str(text)
    # Do not mistake an intronic splice deletion ("Exon9 IVS del (-12>-2)") for
    # a whole-exon deletion.
    if re.search(r"\bex(?:ons?)?\s*\d+\s+ivs\b", raw, re.IGNORECASE):
        return None
    match = _EXON_EVENT_RE.search(raw)
    if match:
        op = (
            match.group("op") or match.group("opb") or match.group("opc") or ""
        ).lower()
        op = "dup" if op.startswith("dup") else "del"
        start = match.group("e1") or match.group("e1b") or match.group("e1c")
        elist = match.group("elist")
        if start and elist:
            nums = [int(start)] + [int(n) for n in re.findall(r"\d+", elist)]
            if nums and max(nums) - min(nums) + 1 == len(set(nums)):
                return op, min(nums), max(nums)
        end = match.group("e2") or match.group("e2b") or match.group("e2c") or start
        if start:
            first, last = int(start), int(end)
            if first > last:
                first, last = last, first
            return op, first, last

    # Prose forms with intervening descriptors (e.g. "3.6 kb genomic deletion
    # involving exon 3", "tandem duplication ... exons 1 through 4").
    for rx in (_EXON_TAIL_LONG_RE, _EXON_PROSE_BRIDGE_RE):
        m = rx.search(raw)
        if m:
            op = "dup" if m.group("op").lower().startswith("dup") else "del"
            first = int(m.group("e1"))
            last = int(m.group("e2") or m.group("e1"))
            if first > last:
                first, last = last, first
            return op, first, last

    m_comma = _EXON_COMMA_PROSE_RE.search(raw)
    if m_comma:
        nums = [int(n) for n in re.findall(r"\d+", m_comma.group("e1"))]
        if nums and max(nums) - min(nums) + 1 == len(set(nums)):
            op = "dup" if m_comma.group("op").lower().startswith("dup") else "del"
            return op, min(nums), max(nums)

    return None


def parse_whole_gene_event(text: str, gene: str = "") -> Optional[str]:
    """Return ``del:wholegene`` or ``dup:wholegene`` when text names a whole-gene CNV."""
    if not text:
        return None
    raw = str(text)
    # Exclude partial exon-level events that happen to include the gene symbol
    # ("RYR2 exon 3 deletion", "KCNH2 exons 4 to 15 deletion").
    if re.search(r"\bex(?:ons?)?\s*\d+", raw, re.IGNORECASE):
        return None
    m = _WHOLE_GENE_RE.search(raw)
    if not m:
        return None
    op_raw = (
        m.group("op1")
        or m.group("op2")
        or m.group("op3")
        or m.group("op4")
        or m.group("op5")
        or ""
    ).lower()
    mentioned_gene = (m.group("g3") or m.group("g4") or "").upper()
    if mentioned_gene:
        if gene and mentioned_gene != gene.upper():
            # Require the target gene to appear if a different symbol matched.
            if not re.search(rf"\b{re.escape(gene.upper())}\b", raw, re.IGNORECASE):
                return None
        elif mentioned_gene in {"EXON", "EXONS", "INTRON", "BASE", "PAIR", "GENE"}:
            return None
    return "dup:wholegene" if op_raw.startswith("dup") else "del:wholegene"


def parse_cytogenetic_event(text: str) -> set[str]:
    """Return canonical cytogenetic deletion/duplication keys for karyotype/band CNVs."""
    if not text:
        return set()
    raw = str(text)
    m = _CYTO_BAND_RE.search(raw)
    if not m:
        return set()
    op_raw = (m.group("op1") or m.group("op2") or m.group("op3") or "").lower()
    op = "dup" if op_raw.startswith("dup") else "del"
    chrom = (m.group("chr1") or m.group("chr2") or m.group("chr3") or "").upper()
    keys: set[str] = set()
    if m.group("chr1"):
        arm_raw = (m.group("arm1") or "").lower().replace(" ", "")
        if not arm_raw:
            keys.add(f"cyto:{op}:chr{chrom}")
        else:
            norm_arm = re.sub(r"[–—-]", "", arm_raw)
            keys.add(f"cyto:{op}:{chrom}{norm_arm}")
            if "ter" in norm_arm:
                keys.add(f"cyto:{op}:chr{chrom}")
    else:
        b1 = (m.group("b1") or m.group("b3") or "").lower()
        b2 = (m.group("b2") or m.group("b4") or "").lower()
        norm_arm = f"{b1}{b2}"
        keys.add(f"cyto:{op}:{chrom}{norm_arm}")
        if "ter" in norm_arm:
            keys.add(f"cyto:{op}:chr{chrom}")
    return keys


def parse_cdna_exon_span(text: str, gene: str) -> Optional[tuple[str, int, int]]:
    """Map an intronic/uncertain-breakpoint cDNA exon CNV to ``(op, first, last)``.

    Examples (RYR2 exon 3 = c.169..273, exon 2 = c.49..168, exon 19 = c.1828..1961):
      - ``c.169-198_273+823del`` -> ``('del', 3, 3)``
      - ``c.169-?_273+?del`` -> ``('del', 3, 3)``
      - ``c.168-301_c.273+722del1128`` -> ``('del', 3, 3)``
      - ``c.1827+140_1961+426del`` -> ``('del', 19, 19)``
      - ``c.922-?_c.1393+?del`` (KCNQ1) -> ``('del', 7, 10)``
    """
    if not text or not gene:
        return None
    gene_map = exon_map_for(gene)
    records = list((gene_map or {}).get("exons") or [])
    if not records:
        return None
    cleaned = re.sub(r"[\u2010-\u2015\u2212]", "-", str(text))
    m = _CDNA_EXON_SPAN_RE.search(cleaned)
    if not m:
        return None
    p1, s1 = int(m.group("p1")), m.group("s1")
    p2, s2 = int(m.group("p2")), m.group("s2")
    op_raw = m.group("op").lower()
    op = "dup" if op_raw.startswith("dup") else "del"

    by_exon = {
        int(rec["exon"]): rec
        for rec in records
        if rec.get("cds_nt_start") is not None and rec.get("cds_nt_end") is not None
    }
    first: Optional[int] = None
    last: Optional[int] = None
    for ex_num, rec in sorted(by_exon.items()):
        c_start = int(rec["cds_nt_start"])
        c_end = int(rec["cds_nt_end"])
        prev_rec = by_exon.get(ex_num - 1)
        next_rec = by_exon.get(ex_num + 1)
        if first is None:
            if s1 == "-" and p1 == c_start:
                first = ex_num
            elif prev_rec is not None and p1 == int(prev_rec["cds_nt_end"]):
                first = ex_num
        if last is None:
            if s2 == "+" and p2 == c_end:
                last = ex_num
            elif (
                s2 == "-"
                and next_rec is not None
                and p2 == int(next_rec["cds_nt_start"])
            ):
                last = ex_num
    if first is not None and last is not None and first <= last:
        return op, first, last
    return None


def _normalize_splice_change(change: str) -> str:
    cleaned = re.sub(r"\s+", "", change)
    cleaned = cleaned.replace("→", ">").replace("->", ">")
    if re.fullmatch(r"[ACGT]/[ACGT]", cleaned, re.IGNORECASE):
        cleaned = cleaned.replace("/", ">")
    # Preserve lowercase del/dup/ins keywords and uppercase nucleotide letters.
    m_snv = re.fullmatch(r"([ACGT])>([ACGT])", cleaned, re.IGNORECASE)
    if m_snv:
        return f"{m_snv.group(1).upper()}>{m_snv.group(2).upper()}"
    m_delins = re.fullmatch(r"del([ACGT0-9]*)ins([ACGT]+)", cleaned, re.IGNORECASE)
    if m_delins:
        return f"del{m_delins.group(1).upper()}ins{m_delins.group(2).upper()}"
    m_indel = re.fullmatch(r"(del|dup|ins)([ACGT0-9]*)", cleaned, re.IGNORECASE)
    if m_indel:
        return f"{m_indel.group(1).lower()}{m_indel.group(2).upper()}"
    return cleaned


def ivs_to_cdna(variant: str, gene: str) -> Optional[str]:
    """Convert ``IVS<N>±<off><change>`` (or ``IVS<N>as/ds``) to HGVS ``c.`` via ``exon_maps.json``."""
    if not variant or not gene:
        return None
    gene_map = exon_map_for(gene)
    records = list((gene_map or {}).get("exons") or [])
    if not records:
        return None
    cleaned = re.sub(r"[\u2010-\u2015\u2212]", "-", str(variant).strip())
    cleaned = cleaned.replace("\x87", "+").replace("‡", "+")
    m = _IVS_RE.match(cleaned)
    if not m:
        return None
    ivs_num = int(m.group("ivs"))
    site = (m.group("site") or "").lower()
    sign = m.group("sign")
    if not sign:
        if site == "as":
            sign = "-"
        elif site == "ds":
            sign = "+"
        else:
            return None
    off = int(m.group("off"))
    change = _normalize_splice_change(m.group("change"))

    by_exon = {
        int(rec["exon"]): rec
        for rec in records
        if rec.get("cds_nt_start") is not None and rec.get("cds_nt_end") is not None
    }
    if sign == "+":
        rec = by_exon.get(ivs_num)
        if not rec:
            return None
        boundary = int(rec["cds_nt_end"])
        return f"c.{boundary}+{off}{change}"
    else:
        rec = by_exon.get(ivs_num + 1)
        if not rec:
            return None
        boundary = int(rec["cds_nt_start"])
        return f"c.{boundary}-{off}{change}"


def cdna_to_ivs(variant: str, gene: str) -> Optional[str]:
    """Convert intronic ``c.<boundary>±<off><change>`` to ``IVS<N>±<off><change>`` via ``exon_maps.json``."""
    if not variant or not gene:
        return None
    gene_map = exon_map_for(gene)
    records = list((gene_map or {}).get("exons") or [])
    if not records:
        return None
    cleaned = re.sub(r"[\u2010-\u2015\u2212]", "-", str(variant).strip())
    cleaned = re.sub(r"\s+", "", cleaned)
    m = _CDNA_INTRONIC_RE.match(cleaned)
    if not m:
        return None
    pos = int(m.group("pos"))
    sign = m.group("sign")
    off = int(m.group("off"))
    change = _normalize_splice_change(m.group("change"))

    for rec in records:
        ex_num = int(rec.get("exon") or 0)
        if sign == "+" and rec.get("cds_nt_end") == pos:
            return f"IVS{ex_num}+{off}{change}"
        if sign == "-" and rec.get("cds_nt_start") == pos and ex_num > 1:
            return f"IVS{ex_num - 1}-{off}{change}"
    return None


def expand_ivs_cdna_keys(variant: str, gene: str) -> set[str]:
    """Return equivalent IVS and HGVS intronic cDNA keys for *variant* in *gene*."""
    if not variant or not gene:
        return set()
    keys: set[str] = set()
    c_form = ivs_to_cdna(variant, gene)
    if c_form:
        keys.add(c_form)
        # Also include base-omitted form for intronic indels (e.g. c.4299+1del)
        m_indel = re.match(r"^(c\.\d+[+-]\d+(?:del|dup))[ACGT]+$", c_form, re.I)
        if m_indel:
            keys.add(m_indel.group(1))
        ivs_norm = cdna_to_ivs(c_form, gene)
        if ivs_norm:
            keys.add(ivs_norm)
    ivs_form = cdna_to_ivs(variant, gene)
    if ivs_form:
        keys.add(ivs_form)
        c_back = ivs_to_cdna(ivs_form, gene)
        if c_back:
            keys.add(c_back)
    return keys


def expand_3prime_shifted_protein_keys(variant: str, gene: str) -> set[str]:
    """Return HGVS 3'-shift-equivalent single/range protein del/dup keys on RefSeq.

    Two protein deletions or duplications on the same reference sequence that
    produce the exact identical mutant amino-acid string (e.g., ``F339del`` vs
    ``F340del`` on ``FF``, or ``K1505_Q1507del`` vs ``Q1507_P1509del`` on
    ``KPQKP``) represent the same biological allele under the HGVS 3' rule.
    """
    if not variant or not gene:
        return set()
    from pipeline.reference_validation import load_reference_protein

    sequence = load_reference_protein(gene)
    if not sequence:
        return set()

    cleaned = re.sub(r"\s+", "", str(variant))
    m = _SINGLE_INDEL_RE.match(cleaned)
    if not m:
        return set()
    r1_raw = m.group("r1") or m.group("s1") or ""
    r1 = _AA3_TO_1.get(r1_raw.upper(), r1_raw.upper())
    p1 = int(m.group("p1"))
    p2_str = m.group("p2")
    op = m.group("op").lower()

    if p2_str:
        r2_raw = m.group("r2") or m.group("s2") or ""
        r2 = _AA3_TO_1.get(r2_raw.upper(), r2_raw.upper())
        p2 = int(p2_str)
    else:
        r2 = r1
        p2 = p1

    if p1 > p2:
        p1, p2 = p2, p1
        r1, r2 = r2, r1
    if p1 < 1 or p2 > len(sequence):
        return set()
    # Require the reference residues to actually match the target gene sequence
    # before shifting (fail closed on wrong-gene or wrong-residue coordinates).
    if sequence[p1 - 1] != r1 or sequence[p2 - 1] != r2:
        return set()

    span = p2 - p1 + 1
    if span > 30:
        return set()

    def _mutant(s: int, e: int) -> str:
        if op == "del":
            return sequence[: s - 1] + sequence[e:]
        return sequence[:e] + sequence[s - 1 : e] + sequence[e:]

    target = _mutant(p1, p2)
    equiv: set[str] = set()
    # Slide left and right over contiguous identical-mutant windows.
    for direction in (-1, 1):
        s, e = p1 + direction, p2 + direction
        while 1 <= s and e <= len(sequence) and _mutant(s, e) == target:
            if span == 1:
                equiv.add(f"{sequence[s - 1]}{s}{op}")
            else:
                equiv.add(f"{sequence[s - 1]}{s}_{sequence[e - 1]}{e}{op}")
            s += direction
            e += direction
    if equiv:
        if span == 1:
            equiv.add(f"{r1}{p1}{op}")
        else:
            equiv.add(f"{r1}{p1}_{r2}{p2}{op}")
    return equiv


def parse_delta_peptide(text: str) -> Optional[str]:
    if not text:
        return None
    match = _DELTA_RE.search(str(text))
    if not match:
        return None
    raw = match.group(1)
    if raw.isupper() and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", raw):
        return raw
    residues = re.findall(r"[A-Z][a-z]{2}", raw)
    letters = [_AA3_TO_1.get(res.upper()) for res in residues]
    if letters and all(letters):
        return "".join(letters)  # type: ignore[arg-type]
    return None


def parse_protein_range_del(text: str) -> Optional[tuple[int, int]]:
    if not text:
        return None
    match = _RANGE_DEL_RE.search(str(text).replace(" ", ""))
    if not match:
        return None
    start = int(match.group("p1"))
    end = int(match.group("p2"))
    if start > end:
        start, end = end, start
    return start, end


def parse_ins_position(text: str) -> Optional[int]:
    if not text:
        return None
    match = _INS_POS_RE.search(str(text))
    return int(match.group(1)) if match else None


def _exon_protein_span(
    records: Iterable[dict[str, Any]], first: int, last: int
) -> Optional[tuple[int, int]]:
    chosen = [rec for rec in records if first <= int(rec.get("exon") or 0) <= last]
    chosen.sort(key=lambda rec: int(rec["exon"]))
    if not chosen or int(chosen[0]["exon"]) != first or int(chosen[-1]["exon"]) != last:
        return None
    if any(not rec.get("in_frame") for rec in chosen):
        return None
    expected = int(chosen[0]["aa_start"])
    for rec in chosen:
        if int(rec["aa_start"]) != expected:
            return None
        expected = int(rec["aa_end"]) + 1
    return int(chosen[0]["aa_start"]), int(chosen[-1]["aa_end"])


def _unique_peptide_span(sequence: str, peptide: str) -> Optional[tuple[int, int]]:
    if not sequence or not peptide:
        return None
    hits = [
        idx
        for idx in range(len(sequence) - len(peptide) + 1)
        if sequence[idx : idx + len(peptide)] == peptide
    ]
    if len(hits) != 1:
        return None
    start = hits[0] + 1
    return start, start + len(peptide) - 1


def _iter_in_frame_spans(
    records: Iterable[dict[str, Any]],
) -> Iterable[tuple[int, int, int, int]]:
    """Yield ``(first_exon, last_exon, aa_start, aa_end)`` for contiguous in-frame runs."""
    run: list[dict[str, Any]] = []
    for rec in sorted(records, key=lambda item: int(item.get("exon") or 0)):
        if rec.get("in_frame"):
            if run and int(rec["aa_start"]) != int(run[-1]["aa_end"]) + 1:
                run = []
            run.append(rec)
            for i in range(len(run)):
                yield (
                    int(run[i]["exon"]),
                    int(rec["exon"]),
                    int(run[i]["aa_start"]),
                    int(rec["aa_end"]),
                )
        else:
            run = []


def expand_structural_keys(variant: str, gene: str) -> set[str]:
    """Return comparable keys for a structural / named-indel / IVS spelling."""
    if not variant or not gene:
        return set()
    keys: set[str] = set()
    gene_map = exon_map_for(gene)
    records = list((gene_map or {}).get("exons") or [])

    from pipeline.reference_validation import load_reference_protein

    sequence = load_reference_protein(gene)

    def _add_exon_keys(op: str, first: int, last: int) -> None:
        suffix = f"{first}-{last}" if first != last else str(first)
        keys.add(f"{op}:exon{suffix}")
        keys.add(f"EXON{first}{f'_{last}' if first != last else ''}{op.upper()}")
        span = _exon_protein_span(records, first, last) if records else None
        if span and op == "del" and sequence:
            keys.add(protein_range_key(sequence, *span))
        # Whole-gene span equivalence when an exon event covers every exon of
        # the canonical transcript (or all coding exons of a gene with a
        # non-coding exon 1).
        if records:
            max_exon = max(int(rec.get("exon") or 0) for rec in records)
            coding_exons = [
                int(rec["exon"])
                for rec in records
                if int(rec.get("coding_nt") or 0) > 0
            ]
            if (first == 1 and last == max_exon) or (
                coding_exons and first == coding_exons[0] and last == coding_exons[-1]
            ):
                keys.add(f"{op}:wholegene")

    event = parse_exon_event(variant)
    if event:
        _add_exon_keys(*event)

    cdna_exon = parse_cdna_exon_span(variant, gene)
    if cdna_exon:
        _add_exon_keys(*cdna_exon)

    whole_gene = parse_whole_gene_event(variant, gene)
    if whole_gene:
        keys.add(whole_gene)
        op = "dup" if whole_gene.startswith("dup") else "del"
        if records:
            max_exon = max(int(rec.get("exon") or 0) for rec in records)
            keys.add(f"{op}:exon1-{max_exon}")
            keys.add(f"EXON1_{max_exon}{op.upper()}")

    cyto = parse_cytogenetic_event(variant)
    if cyto:
        keys.update(cyto)

    peptide = parse_delta_peptide(variant)
    if peptide:
        keys.add(f"DELTA{peptide}")
        span = _unique_peptide_span(sequence or "", peptide) if sequence else None
        if span and sequence:
            keys.add(protein_range_key(sequence, *span))

    range_del = parse_protein_range_del(variant)
    if range_del:
        start, end = range_del
        if sequence and 1 <= start <= end <= len(sequence):
            keys.add(protein_range_key(sequence, start, end))
        else:
            keys.add(f"{start}_{end}del")
        for first, last, aa_start, aa_end in _iter_in_frame_spans(records):
            if (aa_start, aa_end) == (start, end):
                suffix = f"{first}_{last}" if first != last else str(first)
                keys.add(f"EXON{suffix}DEL")
                keys.add(f"del:exon{first}{f'-{last}' if first != last else ''}")

    ins_pos = parse_ins_position(variant)
    if ins_pos and sequence and 1 <= ins_pos <= len(sequence):
        keys.add(f"{sequence[ins_pos - 1]}{ins_pos}ins")

    keys.update(expand_ivs_cdna_keys(variant, gene))
    keys.update(expand_3prime_shifted_protein_keys(variant, gene))

    return {key for key in keys if key}


def structural_keys_match(left: str, right: str, gene: str) -> bool:
    if not left or not right or not gene:
        return False
    return bool(
        expand_structural_keys(left, gene) & expand_structural_keys(right, gene)
    )
