#!/usr/bin/env python3
"""Match a GVF run DB's variants against the variantFeatures annotation warehouse.

Three outputs, all GVF-side (the browser already builds its identities from the
same warehouse, so matching here canonicalizes names the publish/matcher uses):

  1. Canonical name  — link each GVF variant to its variantFeatures identity
     (canonical hgvs_p + 1-letter aa key + hgvs_c), via protein change then cDNA.
  2. In silico scores — attach annotations_pathogenicity predictors per variant.
  3. False positives — GVF variants with NO variantFeatures match for the gene
     are flagged (wrong-gene / mis-extraction candidates).

Writes a `vf_enrichment` table into the run DB and a FP-report CSV. Read-only on
variantFeatures. Idempotent (drops+rebuilds vf_enrichment).
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from typing import Callable, NamedTuple, Optional
import sqlite3
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from utils.gene_metadata import (  # noqa: E402
    default_variantfeatures_db_path,
    resolve_variantfeatures_gene_symbols,
)

from utils.local_storage import recorded_storage_path  # noqa: E402

# Headline predictors get their own columns; all present ones go in scores_json.
PREDICTORS = (
    "alphamissense",
    "revel",
    "cadd_phred",
    "metasvm",
    "primateai",
    "provean",
    "polyphen2_hvar",
    "eve",
    "clinpred",
    "bayesdel_add_af",
)
HEADLINE = ("alphamissense", "revel", "cadd_phred")

AA3TO1 = {
    "ala": "A",
    "arg": "R",
    "asn": "N",
    "asp": "D",
    "cys": "C",
    "gln": "Q",
    "glu": "E",
    "gly": "G",
    "his": "H",
    "ile": "I",
    "leu": "L",
    "lys": "K",
    "met": "M",
    "phe": "F",
    "pro": "P",
    "ser": "S",
    "thr": "T",
    "trp": "W",
    "tyr": "Y",
    "val": "V",
    "ter": "*",
    "sec": "U",
    "pyl": "O",
    "xaa": "X",
}
# HGVS's ``p.`` prefix is case-insensitive, but a bare uppercase ``P`` is the
# one-letter amino-acid code for proline.  A case-insensitive ``^p\.?`` strips
# that real residue from both ``P1730H`` and ``Pro871Leu``.
_LEAD_P = re.compile(r"^(?:[pP]\.|p(?=[A-Z]))")


_PROTEIN_ACCESSION_PREFIX_EARLY = re.compile(r"^(?:ENSP|NP_)[0-9A-Za-z.]+:")


def parse_protein_key(notation: str) -> str | None:
    """GVF/VF protein notation -> canonical 1-letter key ('C112R', 'K1194*', 'Q90Wfs*14', 'E1784del', 'G189=', 'M1?', '*1160Rext*12'). None if unparseable."""
    if not notation:
        return None
    raw = _PROTEIN_ACCESSION_PREFIX_EARLY.sub("", str(notation).strip())
    s = _LEAD_P.sub("", raw)
    if s.startswith("(") and s.endswith(")"):
        s = s[1:-1]
    if not s:
        return None
    # Start-loss: Met1? / M1?
    if re.fullmatch(r"(?:Met|M)1\?", s, re.IGNORECASE):
        return "M1?"
    # Stop-loss extension: *1160Argext*12, Ter1160Lysext*?
    m = re.fullmatch(
        r"(?:\*|Ter|Stop)(\d+)([A-Za-z]{3}|[A-Za-z])?ext(?:\*|Ter|Stop)?(\d+|\?)",
        s,
        re.IGNORECASE,
    )
    if m:
        alt_raw = m.group(2) or ""
        alt = ""
        if alt_raw:
            alt = (
                alt_raw.upper()
                if len(alt_raw) == 1
                else (AA3TO1.get(alt_raw.lower()) or "")
            )
        return f"*{m.group(1)}{alt}ext*{m.group(3)}"
    # Synonymous: Gly189= / G189=
    m = re.fullmatch(r"([A-Za-z]{3}|[A-Za-z])(\d+)=", s)
    if m:
        wt_raw = m.group(1)
        wt = wt_raw.upper() if len(wt_raw) == 1 else AA3TO1.get(wt_raw.lower())
        if wt and wt in "ACDEFGHIKLMNPQRSTVWY":
            return f"{wt}{m.group(2)}="
    # 3-letter missense / stop: Cys112Arg, Lys1194Ter
    m = re.fullmatch(r"([A-Za-z]{3})(\d+)([A-Za-z]{3})", s)
    if m:
        wt = AA3TO1.get(m.group(1).lower())
        mut = AA3TO1.get(m.group(3).lower())
        if wt and mut:
            return f"{wt}{m.group(2)}{mut}"
    # 3-letter stop with * / X / Ter / Stop
    m = re.fullmatch(r"([A-Za-z]{3})(\d+)(?:\*|Ter|Stop|X)", s, re.IGNORECASE)
    if m and AA3TO1.get(m.group(1).lower()):
        return f"{AA3TO1[m.group(1).lower()]}{m.group(2)}*"
    # 1-letter missense / stop: V629I, K1194X/*
    m = re.fullmatch(r"([A-Za-z])(\d+)([A-Za-z*])", s)
    if m:
        wt, pos, mut = m.group(1).upper(), m.group(2), m.group(3).upper()
        if wt in "ACDEFGHIKLMNPQRSTVWY":
            if mut in ("*", "X"):
                return f"{wt}{pos}*"
            if mut in "ACDEFGHIKLMNPQRSTVWY":
                return f"{wt}{pos}{mut}"
    # Frameshift: Gln90Trpfs*14, Q90WfsTer14, Gln90fs*14, Q90fs
    m = re.fullmatch(
        r"([A-Za-z]{3}|[A-Za-z])(\d+)([A-Za-z]{3}|[A-Za-z])?fs(?:(?:Ter|Stop|\*|X)(\d+|\?))?",
        s,
        re.IGNORECASE,
    )
    if m:
        wt_raw, pos, alt_raw, term = m.groups()
        wt = wt_raw.upper() if len(wt_raw) == 1 else AA3TO1.get(wt_raw.lower())
        alt = ""
        if alt_raw:
            alt = (
                alt_raw.upper()
                if len(alt_raw) == 1
                else (AA3TO1.get(alt_raw.lower()) or "")
            )
            if not alt:
                return None
        if wt and wt in "ACDEFGHIKLMNPQRSTVWY":
            suffix = f"fs*{term}" if term else "fs"
            return f"{wt}{pos}{alt}{suffix}"
    # Single or range del/dup/ins/delins: Glu1784del, Lys55_Ala57del, Arg176delinsLysGly
    m = re.fullmatch(
        r"([A-Za-z]{3}|[A-Za-z])(\d+)(?:_([A-Za-z]{3}|[A-Za-z])(\d+))?"
        r"(delins|del|dup|ins)((?:[A-Z][a-z]{2})+|[ACDEFGHIKLMNPQRSTVWY*]+)?",
        s,
        re.IGNORECASE,
    )
    if m:
        r1_raw, p1, r2_raw, p2, op, seq_raw = m.groups()
        r1 = r1_raw.upper() if len(r1_raw) == 1 else AA3TO1.get(r1_raw.lower())
        r2 = None
        if r2_raw:
            r2 = r2_raw.upper() if len(r2_raw) == 1 else AA3TO1.get(r2_raw.lower())
            if not r2:
                return None
        if r1 and r1 in "ACDEFGHIKLMNPQRSTVWY":
            seq_norm = ""
            if seq_raw:
                if re.fullmatch(r"(?:[A-Z][a-z]{2})+", seq_raw):
                    parts = [
                        AA3TO1.get(t.lower())
                        for t in re.findall(r"[A-Z][a-z]{2}", seq_raw)
                    ]
                    if not all(parts):
                        return None
                    seq_norm = "".join(parts)  # type: ignore[arg-type]
                else:
                    seq_norm = seq_raw.upper()
            span = f"{r1}{p1}_{r2}{p2}" if p2 and r2 else f"{r1}{p1}"
            return f"{span}{op.lower()}{seq_norm}"
    return None


def norm_cdna(hgvs_c: str) -> str | None:
    """Strip transcript prefix: 'ENST..:c.416C>T' -> 'c.416C>T'. Bare 'c.416C>T' passes through."""
    if not hgvs_c:
        return None
    s = str(hgvs_c).strip()
    if ":" in s:
        s = s.split(":", 1)[1]
    s = s.strip()
    return s if s.startswith("c.") else None


# Why a matched row's allele was a choice among several, recorded in
# ``vf_enrichment.match_ambiguity`` (comma-joined when both apply).
MULTI_ALLELE_PROTEIN = "multi_allele_protein"
SCN5A_Q1077_TANDEM = "scn5a_q1077_tandem"

_CDNA_SUBSTITUTION_RE = re.compile(r"c\.(\d+)([ACGT])>([ACGT])", re.IGNORECASE)
_SIMPLE_PROTEIN_KEY_RE = re.compile(
    r"([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY*=])"
)


def allele_protein_keys(record: dict) -> list[str]:
    """Protein lookup keys of one warehouse allele (residue triple, then HGVS)."""
    keys: list[str] = []
    if record.get("aa_ref") and record.get("aa_pos") and record.get("aa_alt"):
        keys.append(f"{record['aa_ref']}{record['aa_pos']}{record['aa_alt']}".upper())
    if record.get("hgvs_p"):
        parsed = parse_protein_key(record["hgvs_p"])
        if parsed and parsed not in keys:
            keys.append(parsed)
    return keys


def _frequency_rank(record: dict) -> tuple[float, float]:
    return (
        float(record.get("gnomad_af_global") or 0.0),
        float(record.get("gnomad_af_popmax") or 0.0),
    )


def protein_candidates(meta: dict) -> dict[str, list[int]]:
    """Every warehouse allele that encodes each protein key, most frequent first.

    Several nucleotide changes can encode one protein change: KCNQ1 K393N is
    both c.1179G>T (gnomAD global AF 0.0011) and c.1179G>C (absent from
    gnomAD), and a synonymous label covers every silent change in its codon.
    A paper that prints only the protein label could mean any of them.

    The first allele in each list has the highest gnomAD frequency. If the
    alleles share a penetrance, a reported carrier is most likely to carry the
    most frequent one, so that allele represents the key. Ties, including the
    case where no allele is in gnomAD, keep warehouse order.
    """
    grouped: dict[str, list[int]] = {}
    for vid, record in meta.items():
        for key in allele_protein_keys(record):
            grouped.setdefault(key, []).append(vid)
    return {
        key: sorted(vids, key=lambda vid: _frequency_rank(meta[vid]), reverse=True)
        for key, vids in grouped.items()
    }


def shift_cdna_substitution(cdna: str | None, delta: int) -> str | None:
    """``c.3308C>A`` moved by ``delta`` bases; None unless a coding substitution."""
    match = _CDNA_SUBSTITUTION_RE.fullmatch((cdna or "").strip())
    if not match:
        return None
    position = int(match.group(1)) + delta
    if position < 1:
        return None
    return f"c.{position}{match.group(2).upper()}>{match.group(3).upper()}"


def _same_cdna(record: dict, cdna: str | None) -> bool:
    known = norm_cdna(record.get("hgvs_c"))
    return bool(known and cdna and known.lower() == cdna.strip().lower())


def scn5a_q1077_tandem_twin_key(protein_key: str | None) -> str | None:
    """The same residue change one position lower, for calls past Q1077."""
    match = _SIMPLE_PROTEIN_KEY_RE.fullmatch(protein_key or "")
    if not match:
        return None
    position = int(match.group(2))
    if not (SCN5A_Q1077_POSITION < position <= SCN5A_Q1077_LONG_LENGTH):
        return None
    return f"{match.group(1)}{position - 1}{match.group(3)}"


class AlleleChoice(NamedTuple):
    """One warehouse allele chosen for a protein label, and what it was chosen from."""

    vf_id: int | None
    candidate_ids: tuple[int, ...]  # empty when exactly one allele fits the row
    ambiguity: tuple[str, ...]
    q1077_offset: bool  # the allele sits one residue below the printed position


def choose_protein_allele(
    protein_key: str,
    cdna: str | None,
    candidates_by_key: dict[str, list[int]],
    meta: dict,
    *,
    q1077del_reference: bool = False,
) -> AlleleChoice:
    """Pick the warehouse allele for a protein label that matched at its position.

    The paper's own cDNA decides when it names one of the alleles. Otherwise
    the most frequent allele is used and the row is flagged
    ``multi_allele_protein`` with every candidate recorded.

    ``q1077del_reference`` is set only for SCN5A when the warehouse is proven
    to hold the 2,015-aa Q1077del reference. Past residue 1077 a paper may
    number on the 2,016-aa isoform, one residue higher, and its cDNA is then
    three bases higher. Where two neighbouring residues are identical the
    label fits both readings: S1103Y is Q1077del S1103Y (c.3308C>A, one gnomAD
    allele) or 2,016-aa S1103Y, which is Q1077del S1102Y (c.3305C>A, popmax
    8%). A cDNA that fits only one reading decides. If it fits both, or there
    is none, the reading with the higher gnomAD frequency is used, the printed
    position wins a tie, and the row is flagged ``scn5a_q1077_tandem``.
    """
    own = list(candidates_by_key.get(protein_key, ()))
    twin_key = scn5a_q1077_tandem_twin_key(protein_key) if q1077del_reference else None
    twin = list(candidates_by_key.get(twin_key, ())) if twin_key else []
    own_named = [vid for vid in own if _same_cdna(meta[vid], cdna)]
    twin_cdna = shift_cdna_substitution(cdna, -3)
    twin_named = [vid for vid in twin if _same_cdna(meta[vid], twin_cdna)]
    if own_named or twin_named:
        own_fit, twin_fit = own_named, twin_named
    else:
        own_fit, twin_fit = own, twin
    use_twin = bool(twin_fit) and (
        not own_fit
        or _frequency_rank(meta[twin_fit[0]]) > _frequency_rank(meta[own_fit[0]])
    )
    chosen = twin_fit if use_twin else own_fit
    if not chosen:
        return AlleleChoice(None, (), (), False)
    ambiguity = []
    if len(chosen) > 1:
        ambiguity.append(MULTI_ALLELE_PROTEIN)
    if own_fit and twin_fit:
        ambiguity.append(SCN5A_Q1077_TANDEM)
    fits = own_fit + twin_fit
    return AlleleChoice(
        chosen[0],
        tuple(sorted(fits)) if len(fits) > 1 else (),
        tuple(ambiguity),
        use_twin,
    )


def load_vf(vf: Path, gene: str) -> tuple[dict, dict, dict, int, set[int]]:
    con = sqlite3.connect(f"file:{vf}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        prot_map, cdna_map, meta = {}, {}, {}
        # Resolve the stored gene-symbol casing once, then bind it as an equality
        # test in both queries below. `upper(gene_symbol)=?` cannot use
        # idx_consequences_gene, so it degraded each query into a full scan --
        # ~5 minutes on the pathogenicity join for byte-identical output.
        symbols = resolve_variantfeatures_gene_symbols(con, gene)
        if not symbols:
            # Gene absent from variantFeatures -- the normal case for a gene with
            # no slice yet. Returning here skips both scans, including the join
            # over annotations_pathogenicity (43.5M rows). Empty maps and a max
            # position of 0 are what the callers already expect for this case:
            # everything reports unmatched and nothing is ever quarantined.
            return {}, {}, {}, 0, set(), {}
        gene_ph = ",".join("?" * len(symbols))
        # Representative consequence per variant: prefer MANE select, then canonical,
        # then aa_ref/hgvs_p completeness and RefSeq NM_ transcripts on ties.
        best: dict[int, tuple[tuple[int, int, int, int, int], sqlite3.Row]] = {}
        for r in con.execute(
            "SELECT variant_id, transcript_id, hgvs_c, hgvs_p, aa_pos, aa_ref, aa_alt, consequence, "
            "is_canonical, is_mane_select FROM variant_consequences "
            f"WHERE gene_symbol IN ({gene_ph})",
            symbols,
        ):
            rank = (
                int(r["is_mane_select"] or 0),
                int(r["is_canonical"] or 0),
                int(bool(r["aa_ref"])),
                int(bool(r["hgvs_p"])),
                int(str(r["transcript_id"] or "").startswith("NM_")),
            )
            cur = best.get(r["variant_id"])
            if cur is None or rank > cur[0]:
                best[r["variant_id"]] = (rank, r)
        stripped_cdna_candidates: dict[str, set[int]] = {}
        for vid, (_rank, r) in best.items():
            meta[vid] = {
                "hgvs_p": r["hgvs_p"],
                "hgvs_c": r["hgvs_c"],
                "consequence": r["consequence"],
                "aa_ref": r["aa_ref"],
                "aa_pos": r["aa_pos"],
                "aa_alt": r["aa_alt"],
                "transcript_id": r["transcript_id"],
                "is_mane_select": r["is_mane_select"],
            }
            # prot_map is filled after the population frequencies load, because
            # the representative allele of a protein key is chosen by frequency
            # (see protein_candidates).
            ck = norm_cdna(r["hgvs_c"])
            if ck:
                cdna_map.setdefault(ck, vid)
                # Also index unambiguous base-stripped indel form (c.1261delC -> c.1261del).
                m_strip = re.fullmatch(
                    r"(c\.[\*-]?\d+(?:[+-]\d+)?(?:_\d+(?:[+-]\d+)?)?(?:del|dup))[ACGT]+",
                    ck,
                    re.IGNORECASE,
                )
                if m_strip:
                    stripped_cdna_candidates.setdefault(m_strip.group(1), set()).add(
                        vid
                    )
        for stripped_key, vids in stripped_cdna_candidates.items():
            if len(vids) == 1 and stripped_key not in cdna_map:
                cdna_map[stripped_key] = next(iter(vids))
        # in silico scores
        ph = ",".join("?" * len(PREDICTORS))
        scores: dict[int, dict] = {}
        for r in con.execute(
            f"SELECT t.variant_id, t.predictor, t.score FROM annotations_pathogenicity t "
            f"JOIN (SELECT DISTINCT variant_id FROM variant_consequences "
            f"WHERE gene_symbol IN ({gene_ph})) c "
            f"ON t.variant_id=c.variant_id WHERE t.predictor IN ({ph})",
            (*symbols, *PREDICTORS),
        ):
            if r["score"] is not None:
                scores.setdefault(r["variant_id"], {})[r["predictor"]] = r["score"]
        for vid in meta:
            meta[vid]["scores"] = scores.get(vid, {})
            meta[vid]["gnomad_af_global"] = None
            meta[vid]["gnomad_af_popmax"] = None
            meta[vid]["gnomad_popmax_pop"] = None
        # Population allele frequencies (gnomAD global & ancestry popmax, AN >= 200)
        has_pop_table = (
            con.execute(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name='annotations_population'"
            ).fetchone()
            is not None
        )
        if has_pop_table:
            pop_global: dict[int, float] = {}
            pop_max: dict[int, tuple[float, str]] = {}
            for r in con.execute(
                f"SELECT p.variant_id, p.pop, p.af, p.an FROM annotations_population p "
                f"JOIN (SELECT DISTINCT variant_id FROM variant_consequences "
                f"WHERE gene_symbol IN ({gene_ph})) c "
                f"ON p.variant_id=c.variant_id WHERE p.af IS NOT NULL",
                symbols,
            ):
                vid_p = int(r["variant_id"])
                pop_lbl = str(r["pop"] or "all")
                af_val = float(r["af"])
                an_val = r["an"]
                if pop_lbl == "all":
                    prev_g = pop_global.get(vid_p)
                    if prev_g is None or af_val > prev_g:
                        pop_global[vid_p] = af_val
                if pop_lbl in ("all", "popmax") or an_val is None or int(an_val) >= 200:
                    prev_m = pop_max.get(vid_p)
                    if prev_m is None or af_val > prev_m[0]:
                        pop_max[vid_p] = (af_val, pop_lbl)
            for vid in meta:
                if vid in pop_global:
                    meta[vid]["gnomad_af_global"] = pop_global[vid]
                if vid in pop_max:
                    meta[vid]["gnomad_af_popmax"] = pop_max[vid][0]
                    meta[vid]["gnomad_popmax_pop"] = pop_max[vid][1]
        prot_map = {key: vids[0] for key, vids in protein_candidates(meta).items()}
        # Canonical protein length (max aa_pos) + the set of positions VF knows a
        # variant at — used to classify unmatched GVF variants (out-of-range = FP).
        max_pos = max((m["aa_pos"] for m in meta.values() if m["aa_pos"]), default=0)
        positions = {m["aa_pos"] for m in meta.values() if m["aa_pos"]}
        # Reference residue by position. Out-of-range was the only wrong-gene
        # signal here, and it is the weaker half: a BRCA1 polymorphism such as
        # P871L sits comfortably inside BRCA2's 3,418 residues, so it was
        # classified "novel_in_range" and never flagged even though BRCA2's
        # residue 871 is not P. Residue identity catches that class.
        residues: dict = {}
        for m in meta.values():
            if m["aa_pos"] and m["aa_ref"]:
                residues.setdefault(int(m["aa_pos"]), set()).add(
                    str(m["aa_ref"]).upper()
                )
        return prot_map, cdna_map, meta, max_pos, positions, residues
    finally:
        con.close()


_RES_RE = re.compile(r"(\d+)")


_PROT_CALL_RE = re.compile(
    r"^([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})(?![0-9])", re.IGNORECASE
)

# A coding-sequence position, taken from the first coordinate in a c. call.
# UTR coordinates (``c.-19``, ``c.*103``) legitimately sit outside the CDS and
# carry a sign prefix, so they are excluded rather than measured.
_CDNA_POS_RE = re.compile(r"c\.\s*(\d+)")
_CDNA_UTR_RE = re.compile(r"c\.\s*[-*]")


def cdna_coding_ceiling(max_pos: int) -> int:
    """Highest c. coordinate this gene's CDS can hold, from its protein length.

    Derived from the same variantFeatures-observed ``max_pos`` the protein guard
    uses, so a new gene needs no registration: three bases per residue plus the
    stop codon.  BRCA1's 1,863 residues give 5,592; BRCA2's 3,418 give 10,257.
    """
    return 3 * int(max_pos) + 3 if max_pos else 0


def cdna_out_of_range(cdna: str, max_pos: int) -> bool:
    """Whether a c. coordinate cannot exist in this gene at any position.

    The protein branch of :func:`classify_unmatched` has always bounded residues
    against ``max_pos``; the cDNA-only branch had no bound at all, so a BRCA2
    allele written only in c. notation entered a BRCA1 run unchallenged.  152 of
    them reached the BRCA1 collaborator queue that way, including the BRCA2
    founder alleles ``c.5946delT`` and ``c.6275_6276delTT``.
    """
    ceiling = cdna_coding_ceiling(max_pos)
    if not ceiling:
        return False
    text = (cdna or "").strip()
    if _CDNA_UTR_RE.search(text):
        return False
    match = _CDNA_POS_RE.search(text)
    return bool(match) and int(match.group(1)) > ceiling


# The local MANE SCN5A slice is the prevalent 2,015-aa Q1077del isoform, while
# a large body of clinical literature numbers the 2,016-aa Q1077-containing
# isoform.  After residue 1077, a literature protein position N therefore maps
# to Q1077del position N-1.  This is one named biological coordinate system,
# not permission to trust the generic +/-3 residue heuristic.
SCN5A_Q1077_POSITION = 1077
SCN5A_Q1077_LONG_LENGTH = 2016
SCN5A_Q1077DEL_RESIDUE_AT_1077 = frozenset({"E"})
# How ``protein_label_alleles`` read a label.
PRINTED_POSITION = "printed_position"
SCN5A_Q1077_LONG_NUMBERING = "scn5a_q1077_long_numbering"
SCN5A_Q1077_TANDEM_LOWER = "scn5a_q1077_tandem_lower_position"


class ProteinAlleles(NamedTuple):
    """Every warehouse allele a protein label can mean, and how it was read."""

    vf_ids: tuple[int, ...]
    reading: str


def protein_label_alleles(
    protein_key: str,
    candidates_by_key: dict[str, list[int]],
    meta: dict,
    *,
    residues: Optional[dict] = None,
    q1077del_reference: bool = False,
    weight: Optional[Callable[[dict], float]] = None,
) -> ProteinAlleles:
    """Every warehouse allele that encodes one simple protein label.

    ``choose_protein_allele`` picks the one allele a paper's row most likely
    reports. A population count for the label needs all of them: K393N is two
    nucleotide changes, and a carrier counted under the label may hold either.
    The answer depends on the label alone, never on a cDNA string, so two
    datasets that print the same label get the same alleles and the same
    population count.

    SCN5A past residue 1077, with the warehouse proven to hold the 2,015-aa
    reference (``q1077del_reference``): a label whose reference residue is
    absent at the printed position and present one below is numbered on the
    2,016-aa isoform and takes the alleles one position lower. Where the
    residue sits at both positions the label fits both readings; the reading
    with the larger total ``weight`` is used and the printed position wins a
    tie, as in ``choose_protein_allele``. ``weight`` scores one allele record
    (default: its gnomAD global frequency).
    """
    own = tuple(candidates_by_key.get(protein_key, ()))
    twin_key = scn5a_q1077_tandem_twin_key(protein_key) if q1077del_reference else None
    if not twin_key:
        return ProteinAlleles(own, PRINTED_POSITION)
    match = _SIMPLE_PROTEIN_KEY_RE.fullmatch(protein_key)
    reference, position = match.group(1), int(match.group(2))
    twin = tuple(candidates_by_key.get(twin_key, ()))
    here = reference in (residues or {}).get(position, ())
    below = reference in (residues or {}).get(position - 1, ())
    if below and not here:
        return ProteinAlleles(twin, SCN5A_Q1077_LONG_NUMBERING)
    if here and below and twin:
        score = weight or (lambda record: _frequency_rank(record)[0])
        if sum(score(meta[vid]) for vid in twin) > sum(score(meta[vid]) for vid in own):
            return ProteinAlleles(twin, SCN5A_Q1077_TANDEM_LOWER)
    return ProteinAlleles(own, PRINTED_POSITION)


_CANONICAL_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def scn5a_q1077del_reference_active(max_pos: int, residues: Optional[dict]) -> bool:
    """Prove the warehouse reference is 2,015 aa plus an optional stop row."""
    if not residues:
        return False
    amino_acid_positions = [
        int(position)
        for position, references in residues.items()
        if set(references) & _CANONICAL_AMINO_ACIDS
    ]
    if not amino_acid_positions or max(amino_acid_positions) != 2015:
        return False
    # VariantFeatures represents a stop-loss at the terminal codon as aa_pos
    # 2016.  That is still a 2,015-aa protein; a real amino acid at 2016 would
    # instead prove the long reference and must disable this bridge.
    if max_pos == 2015:
        return True
    return max_pos == 2016 and frozenset(residues.get(2016, set())) == frozenset({"*"})


def scn5a_q1077_reference_offset(
    gene: str,
    protein: str,
    max_pos: int,
    residues: Optional[dict],
) -> tuple[str, int] | None:
    """Prove a long-isoform SCN5A reference residue maps to Q1077del N-1."""
    if gene.upper() != "SCN5A" or not residues:
        return None
    if not scn5a_q1077del_reference_active(max_pos, residues):
        return None
    if (
        frozenset(residues.get(SCN5A_Q1077_POSITION, set()))
        != SCN5A_Q1077DEL_RESIDUE_AT_1077
    ):
        return None
    bare = _LEAD_P.sub("", (protein or "").strip())
    # Three-letter calls (p.Tyr1795Cys) carry the same proof as one-letter
    # ones; read the residue and position from the normalized key.
    match = _PROT_CALL_RE.match(bare) or _PROT_CALL_RE.match(
        parse_protein_key(protein) or ""
    )
    if not match:
        return None
    reference, raw_position = match.groups()
    reference = reference.upper()
    position = int(raw_position)
    if not (SCN5A_Q1077_POSITION < position <= SCN5A_Q1077_LONG_LENGTH):
        return None
    if reference in residues.get(position, set()):
        return None
    shifted_position = position - 1
    if reference not in residues.get(shifted_position, set()):
        return None
    return reference, shifted_position


def scn5a_q1077_isoform_key(
    gene: str,
    protein: str,
    max_pos: int,
    residues: Optional[dict],
) -> str | None:
    """Return the exact Q1077del lookup key for one long-isoform protein call.

    The emitted/source notation is never changed.  This key is only for a
    VariantFeatures lookup.  Fail closed if the warehouse no longer proves the
    expected 2,015-aa reference, if the call already fits the warehouse at its
    stated position, or if it is not a simple nonsynonymous missense/stop call.
    Structural alleles need a full-span mapping and remain held.
    """
    reference_offset = scn5a_q1077_reference_offset(gene, protein, max_pos, residues)
    if reference_offset is None:
        return None
    key = parse_protein_key(protein)
    if not key:
        return None
    match = re.fullmatch(r"([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY*])", key)
    if not match:
        return None
    reference, _raw_position, alternate = match.groups()
    if reference == alternate:  # synonymous calls are not an isoform bridge
        return None
    _reference, shifted_position = reference_offset
    return f"{reference}{shifted_position}{alternate}"


def scn5a_q1077_long_isoform_key(
    gene: str,
    protein: str,
    max_pos: int,
    residues: Optional[dict],
) -> str | None:
    """Q1077del key of a simple call the reference proves is 2,016-aa numbered.

    Unlike ``scn5a_q1077_isoform_key`` this includes synonymous calls, so it is
    not by itself a licence to match: a synonymous label names no single
    allele. It says which residue change a cDNA hit must encode to be the
    paper's variant.
    """
    reference_offset = scn5a_q1077_reference_offset(gene, protein, max_pos, residues)
    if reference_offset is None:
        return None
    match = _SIMPLE_PROTEIN_KEY_RE.fullmatch(parse_protein_key(protein) or "")
    if not match:
        return None
    reference, shifted_position = reference_offset
    return f"{reference}{shifted_position}{match.group(3)}"


def single_residue_deletion(protein: str | None) -> tuple[str, int] | None:
    """Parse the entire HGVS protein deletion, including a predicted consequence."""
    bare = _LEAD_P.sub("", (protein or "").strip())
    if bare.startswith("(") and bare.endswith(")"):
        bare = bare[1:-1]
    match = re.fullmatch(r"([A-Z]{3}|[A-Z])([1-9]\d*)del", bare, re.I)
    if not match:
        return None
    residue, position = match.groups()
    residue = AA3TO1.get(residue.lower(), residue.upper())
    return (residue, int(position)) if residue in _CANONICAL_AMINO_ACIDS else None


def scn5a_mane_deletions(meta: dict) -> set[tuple[str, int]]:
    """Index only unique, precisely named single-residue events on the known short transcript."""
    candidates: dict[tuple[str, int], set[int]] = {}
    for vid, row in meta.items():
        if (
            not row["is_mane_select"]
            or row["transcript_id"]
            not in {"NM_000335.5", "ENST00000423572.7", "ENST00000423572"}
            or row["consequence"] != "inframe_deletion"
        ):
            continue
        target = single_residue_deletion(row["hgvs_p"])
        if target and target[1] == row["aa_pos"]:
            candidates.setdefault(target, set()).add(vid)
    return {target for target, vids in candidates.items() if len(vids) == 1}


_PROTEIN_ACCESSION_PREFIX = re.compile(r"^(?:ENSP|NP_)[0-9A-Za-z.]+:")


def range_residue_deletion(protein: str | None) -> tuple[str, int, str, int] | None:
    """Parse an HGVS multi-residue protein deletion ``p.Lys1505_Gln1507del``."""
    raw = _PROTEIN_ACCESSION_PREFIX.sub("", (protein or "").strip())
    bare = _LEAD_P.sub("", raw)
    if bare.startswith("(") and bare.endswith(")"):
        bare = bare[1:-1]
    match = re.fullmatch(
        r"([A-Z]{3}|[A-Z])([1-9]\d*)[_-]([A-Z]{3}|[A-Z])([1-9]\d*)del", bare, re.I
    )
    if not match:
        return None
    r1, p1, r2, p2 = match.groups()
    a1 = AA3TO1.get(r1.lower(), r1.upper())
    a2 = AA3TO1.get(r2.lower(), r2.upper())
    start, end = int(p1), int(p2)
    if (
        a1 not in _CANONICAL_AMINO_ACIDS
        or a2 not in _CANONICAL_AMINO_ACIDS
        or start >= end
    ):
        return None
    return (a1, start, a2, end)


def scn5a_mane_range_deletions(meta: dict) -> set[tuple[str, int, str, int]]:
    """Index unique, precisely named multi-residue inframe deletions on MANE SCN5A."""
    candidates: dict[tuple[str, int, str, int], set[int]] = {}
    for vid, row in meta.items():
        if (
            not row["is_mane_select"]
            or row["transcript_id"]
            not in {"NM_000335.5", "ENST00000423572.7", "ENST00000423572"}
            or row["consequence"] != "inframe_deletion"
        ):
            continue
        target = range_residue_deletion(row["hgvs_p"])
        if target and target[1] == row["aa_pos"]:
            candidates.setdefault(target, set()).add(vid)
    return {target for target, vids in candidates.items() if len(vids) == 1}


def _mane_deletions_sequence_equivalent(
    left: tuple[int, int],
    right: tuple[int, int],
    residues: dict,
) -> bool:
    """Return True when deleting ``left`` and ``right`` (inclusive) yields the same MANE peptide."""
    s1, e1 = left
    s2, e2 = right
    if (e1 - s1) != (e2 - s2):
        return False
    if (s1, e1) == (s2, e2):
        return True
    lo, hi = min(s1, s2), max(e1, e2)
    if hi - lo > 30:
        return False
    seq: list[str] = []
    for pos in range(lo, hi + 1):
        aas = residues.get(pos)
        if not aas or len(aas) != 1:
            return False
        aa = next(iter(aas))
        if aa not in _CANONICAL_AMINO_ACIDS:
            return False
        seq.append(aa)
    del1 = seq[: s1 - lo] + seq[e1 - lo + 1 :]
    del2 = seq[: s2 - lo] + seq[e2 - lo + 1 :]
    return del1 == del2


def scn5a_q1077_range_deletion(
    gene: str,
    protein: str | None,
    max_pos: int,
    residues: dict,
    mane_range_deletions: set[tuple[str, int, str, int]],
) -> bool:
    """Verify a Q1077-shifted multi-residue inframe deletion against MANE SCN5A.

    Both endpoints must match the 2,015-aa MANE reference at ``N-1``, and the
    shifted deletion must produce the exact same post-deletion peptide sequence
    (allowing standard HGVS 3'-shift equivalence on repeats such as ``KPQKP``)
    as a unique MANE ``inframe_deletion`` in VariantFeatures.
    """
    if gene.upper() != "SCN5A" or not residues or not mane_range_deletions:
        return False
    if not scn5a_q1077del_reference_active(max_pos, residues):
        return False
    if (
        frozenset(residues.get(SCN5A_Q1077_POSITION, set()))
        != SCN5A_Q1077DEL_RESIDUE_AT_1077
    ):
        return False
    deletion = range_residue_deletion(protein)
    if not deletion:
        return False
    r1, p1, r2, p2 = deletion
    if not (SCN5A_Q1077_POSITION < p1 < p2 <= SCN5A_Q1077_LONG_LENGTH):
        return False
    s1, s2 = p1 - 1, p2 - 1
    if residues.get(s1) != {r1} or residues.get(s2) != {r2}:
        return False
    # Fail closed if the call already matches the unshifted MANE endpoints.
    if r1 in residues.get(p1, set()) and r2 in residues.get(p2, set()):
        return False
    matches = [
        target
        for target in mane_range_deletions
        if _mane_deletions_sequence_equivalent(
            (s1, s2), (target[1], target[3]), residues
        )
    ]
    return len(matches) == 1


def scn5a_q1077_single_deletion(
    gene: str, protein: str | None, max_pos: int, residues: dict, mane_deletions: set
) -> bool:
    """Verify an entire deleted amino acid in the established Q1077 transcript frame."""
    deletion = single_residue_deletion(protein)
    if not deletion or not mane_deletions:
        return False
    residue, position = deletion
    target = scn5a_q1077_reference_offset(
        gene, f"{residue}{position}del", max_pos, residues
    )
    return (
        target in mane_deletions
        and residues.get(position - 1) == {residue}
        and len(residues.get(position, set())) == 1
    )


def classify_unmatched(
    protein: str,
    cdna: str,
    max_pos: int,
    residues: Optional[dict] = None,
    other_gene_residues: Optional[dict] = None,
    legacy: str = "",
    structural_description: str = "",
    variant_class: str = "",
) -> str:
    """High-confidence FP signal from variantFeatures non-coverage."""
    p = (protein or "").strip()
    c = (cdna or "").strip()
    struct = (structural_description or "").strip()
    vcls = (variant_class or "").strip().lower()
    if not p:
        from utils.legacy_notation import normalize_legacy_notation

        if normalize_legacy_notation(legacy):
            return "legacy_source_notation"
        if re.match(r"^IVS\d+", c, re.IGNORECASE):
            return "ivs_splice"
        if "c." not in c:
            if struct and vcls in {
                "large_deletion",
                "large_duplication",
                "cnv",
                "exon_deletion",
                "exon_duplication",
            }:
                return "structural_cnv"
            return "no_notation_suspect"
        # Same bound the protein branch applies below, in coding coordinates.
        # Legacy BIC numbering can push a genuine call a little past the stop
        # (BRCA1 BIC is RefSeq+119), so a handful of real rows are held here
        # too. That is the intended trade for a reviewer queue whose contract
        # is to withhold ambiguous identities rather than present them as
        # reliable: 152 wrong-gene rows leave, ~9 ambiguous ones go with them.
        if cdna_out_of_range(c, max_pos):
            return "cdna_out_of_range"
        return "cdna_only_unmatched"
    bare = p.replace("p.", "")
    m = _RES_RE.search(bare)
    if not m:
        return "no_notation_suspect"
    pos_num = int(m.group(1))
    # Stop-loss extensions legitimately sit at the terminal stop codon (max_pos + 1).
    is_stop_loss = bool(re.match(r"^(?:\*|Ter|Stop)\d+.*ext", bare, re.IGNORECASE))
    effective_max = (max_pos + 1) if (max_pos and is_stop_loss) else max_pos
    if effective_max and pos_num > effective_max:
        return (
            "misparse_out_of_range"  # residue can't exist in this gene -> FP/wrong-gene
        )
    # In range, but is the REFERENCE residue right for this gene? A wrong-gene
    # row usually lands in range and is only betrayed by the residue: BRCA1's
    # P871/E1038/K1183 haplotype under a BRCA2 run scores in-range at every one.
    call = _PROT_CALL_RE.match(bare)
    if call and residues:
        aa = call.group(1).upper()
        pos = int(call.group(2))
        known = residues.get(pos)
        if known and aa not in known:
            # Never assign wrong_gene_residue_mismatch when the same row carries
            # a valid, in-range coding/intronic/UTR cDNA notation for this gene
            # (e.g. a paper's single-letter protein typo like p.P640del paired
            # with valid c.1919_1921delTCT).
            if (
                c
                and ("c." in c or re.match(r"^IVS\d+", c, re.IGNORECASE))
                and not cdna_out_of_range(c, max_pos)
            ):
                return "residue_offset_suspect"
            if other_gene_residues:
                for g, rmap in other_gene_residues.items():
                    if aa in rmap.get(pos, set()):
                        # Positively belongs to a different gene: the confident
                        # wrong-gene class, and the only one safe to quarantine.
                        return "wrong_gene_residue_mismatch"
            for off in (-3, -2, -1, 1, 2, 3):
                if aa in residues.get(pos + off, set()):
                    return "residue_offset_suspect"
            # Disagrees with this gene and matches no other gene we know.
            # Suspect, but not demonstrably misattributed — report, don't remove.
            return "residue_unverified"
    return "novel_in_range"  # valid position, just not in the observed warehouse


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene", required=True)
    ap.add_argument("--db", required=True, type=Path)
    ap.add_argument(
        "--vf",
        default=None,
        type=Path,
        help=(
            "variantFeatures SQLite (default: VARIANTFEATURES_DB, then the "
            "locations utils.gene_metadata.default_variantfeatures_db_path checks)"
        ),
    )
    ap.add_argument(
        "--fp-out", default=None, help="false-positive report CSV (default next to db)"
    )
    args = ap.parse_args()
    args.db = recorded_storage_path(args.db)
    if args.vf is None:
        args.vf = default_variantfeatures_db_path()
    else:
        args.vf = recorded_storage_path(args.vf)
    if args.vf is None:
        print(
            "ERROR: no variantFeatures database found; set VARIANTFEATURES_DB or "
            "pass --vf",
            file=sys.stderr,
        )
        return 2

    prot_map, cdna_map, meta, max_pos, vpos, residues = load_vf(args.vf, args.gene)
    # Residue maps for the other genes GVF knows, so a mismatch can be told
    # apart from a positive match elsewhere. Bounded and indexed by gene_symbol.
    other_residues: dict = {}
    try:
        from utils.gene_metadata import known_gene_aliases

        others = [
            g
            for g in known_gene_aliases(include_query_aliases=False)
            if g.upper() != args.gene.upper()
        ]
        con = sqlite3.connect(f"file:{args.vf}?mode=ro", uri=True)
        for g in others:
            rmap: dict = {}
            for pos, aa in con.execute(
                "SELECT DISTINCT aa_pos, aa_ref FROM variant_consequences "
                "WHERE gene_symbol=? AND aa_pos IS NOT NULL AND aa_ref IS NOT NULL",
                (g,),
            ):
                rmap.setdefault(int(pos), set()).add(str(aa).upper())
            if rmap:
                other_residues[g] = rmap
        con.close()
    except Exception as e:  # noqa: BLE001 - QC must never fail the run
        print(f"  (other-gene residue maps unavailable: {e})")
    print(
        f"variantFeatures[{args.gene}]: {len(meta)} variants  "
        f"(protein keys={len(prot_map)}, cDNA keys={len(cdna_map)}, "
        f"scored={sum(1 for m in meta.values() if m['scores'])})"
    )

    con = sqlite3.connect(str(args.db))
    con.row_factory = sqlite3.Row
    cur = con.cursor()
    cur.execute("DROP TABLE IF EXISTS vf_enrichment")
    cols = ", ".join(f"{p} REAL" for p in HEADLINE)
    cur.execute(f"""CREATE TABLE vf_enrichment(
        variant_id INTEGER PRIMARY KEY, vf_variant_id INTEGER, matched INTEGER,
        match_method TEXT, canonical_hgvs_p TEXT, canonical_aa_key TEXT,
        canonical_hgvs_c TEXT, consequence TEXT, {cols}, scores_json TEXT, fp_class TEXT,
        gnomad_af_global REAL, gnomad_af_popmax REAL, gnomad_popmax_pop TEXT,
        vf_candidate_ids TEXT, match_ambiguity TEXT, gnomad_af_global_sum REAL)""")
    # vf_candidate_ids: JSON list of every warehouse allele the row's notation
    #   fits, when there is more than one. vf_variant_id is the one chosen.
    # match_ambiguity: why the choice was by population frequency and not by
    #   the paper's notation (MULTI_ALLELE_PROTEIN, SCN5A_Q1077_TANDEM).
    # gnomad_af_global_sum: global AF summed over every allele encoding the
    #   chosen allele's protein change, when there is more than one. This is
    #   the population frequency of the protein variant; gnomad_af_global is
    #   the frequency of the one chosen allele.

    # `cur` is the GVF *run* DB, not variantFeatures -- a different `variants`
    # table that does have gene_symbol (variantFeatures.variants does not).
    # upper() stays here on purpose: migrate_to_sqlite stores gene_symbol exactly
    # as extraction emitted it, with no case normalization, so the fold is
    # load-bearing. It costs nothing to leave -- the run DB holds one gene's
    # variants (thousands of rows, not millions).
    variant_columns = {
        row[1] for row in cur.execute("PRAGMA table_info(variants)").fetchall()
    }
    legacy_select = (
        "legacy_notation"
        if "legacy_notation" in variant_columns
        else "NULL AS legacy_notation"
    )
    struct_select = (
        "structural_description"
        if "structural_description" in variant_columns
        else "NULL AS structural_description"
    )
    vclass_select = (
        "variant_class"
        if "variant_class" in variant_columns
        else "NULL AS variant_class"
    )
    rows = list(
        cur.execute(
            "SELECT variant_id, protein_notation, cdna_notation, "
            f"{legacy_select}, {struct_select}, {vclass_select} "
            "FROM variants WHERE upper(gene_symbol)=?",
            (args.gene.upper(),),
        )
    )
    from collections import Counter
    from utils.structural_alleles import ivs_to_cdna

    n_prot = n_cdna = n_isoform = n_isoform_matched = n_unmatched = 0
    fp_class_counts: Counter = Counter()
    ambiguity_counts: Counter = Counter()
    mane_deletions = (
        scn5a_mane_deletions(meta) if args.gene.upper() == "SCN5A" else set()
    )
    mane_range_deletions = (
        scn5a_mane_range_deletions(meta) if args.gene.upper() == "SCN5A" else set()
    )
    candidates_by_key = protein_candidates(meta)
    # Proof that the warehouse holds the 2,015-aa SCN5A reference; without it
    # no row is read on the neighbouring coordinate.
    q1077del_reference = (
        args.gene.upper() == "SCN5A"
        and scn5a_q1077del_reference_active(max_pos, residues)
        and frozenset(residues.get(SCN5A_Q1077_POSITION, set()))
        == SCN5A_Q1077DEL_RESIDUE_AT_1077
    )
    out = []
    for r in rows:
        vid_g = r["variant_id"]
        pkey = parse_protein_key(r["protein_notation"])
        raw_cdna = r["cdna_notation"]
        ck = norm_cdna(raw_cdna)
        if not ck and raw_cdna and re.match(r"^\s*IVS\d+", str(raw_cdna), re.I):
            ck = ivs_to_cdna(str(raw_cdna), args.gene)
        method, vf_id = None, None
        isoform_key = None
        candidate_ids: tuple[int, ...] = ()
        ambiguity: tuple[str, ...] = ()
        if pkey and pkey in prot_map:
            choice = choose_protein_allele(
                pkey,
                ck,
                candidates_by_key,
                meta,
                q1077del_reference=q1077del_reference,
            )
            vf_id = choice.vf_id
            candidate_ids, ambiguity = choice.candidate_ids, choice.ambiguity
            if choice.q1077_offset:
                method = "protein_known_isoform_offset"
                n_isoform += 1
                n_isoform_matched += 1
            else:
                method = "protein"
                n_prot += 1
        else:
            long_key = scn5a_q1077_long_isoform_key(
                args.gene, r["protein_notation"], max_pos, residues
            )
            if long_key:
                # The protein call fits the reference only one residue lower,
                # so the paper numbers SCN5A on the 2,016-aa isoform and its
                # cDNA sits three bases higher than the reference's. The same
                # coordinate in the reference is a different codon: R1512W
                # c.4534C>T is reference R1511W c.4531C>T, while reference
                # c.4534C>T is P1512S. A cDNA hit therefore counts only when
                # the allele encodes the proven residue change. The unshifted
                # cDNA is tried too, for a paper that numbers its protein on
                # one isoform and its cDNA on the other.
                long_candidates = candidates_by_key.get(long_key, [])
                shifted_ck = shift_cdna_substitution(ck, -3)
                named = [
                    vid
                    for vid in long_candidates
                    if _same_cdna(meta[vid], shifted_ck) or _same_cdna(meta[vid], ck)
                ]
                isoform_key = scn5a_q1077_isoform_key(
                    args.gene, r["protein_notation"], max_pos, residues
                )
                if named:
                    vf_id = named[0]
                elif isoform_key and long_candidates:
                    vf_id = long_candidates[0]
                    if len(long_candidates) > 1:
                        candidate_ids = tuple(sorted(long_candidates))
                        ambiguity = (MULTI_ALLELE_PROTEIN,)
                if vf_id is not None or isoform_key:
                    method = "protein_known_isoform_offset"
                    n_isoform += 1
                    n_isoform_matched += int(vf_id is not None)
            elif tandem_named := (
                [
                    vid
                    for vid in candidates_by_key.get(
                        scn5a_q1077_tandem_twin_key(pkey) or "", []
                    )
                    if _same_cdna(meta[vid], shift_cdna_substitution(ck, -3))
                ]
                if q1077del_reference
                else []
            ):
                # Two identical neighbouring residues, and the change does not
                # exist at the printed position: V1763M c.5287G>A. As printed,
                # the reference allele at c.5287G>A is V1763I, which is not the
                # paper's protein. One residue and three bases lower, V1762M
                # c.5284G>A fits both of the paper's notations.
                vf_id, method = tandem_named[0], "protein_known_isoform_offset"
                n_isoform += 1
                n_isoform_matched += 1
            elif ck and ck in cdna_map:
                vf_id, method = cdna_map[ck], "cdna"
                n_cdna += 1
            elif ck:
                # Also try base-stripped lookup for cDNA indels (e.g. c.1261delC -> c.1261del).
                m_st = re.fullmatch(
                    r"(c\.[\*-]?\d+(?:[+-]\d+)?(?:_\d+(?:[+-]\d+)?)?(?:del|dup))[ACGT]+",
                    ck,
                    re.IGNORECASE,
                )
                if m_st and m_st.group(1) in cdna_map:
                    vf_id, method = cdna_map[m_st.group(1)], "cdna"
                    n_cdna += 1
        if vf_id is None:
            n_unmatched += 1
            if isoform_key:
                cls = "known_isoform_offset"
            elif not r["cdna_notation"] and (
                scn5a_q1077_single_deletion(
                    args.gene, r["protein_notation"], max_pos, residues, mane_deletions
                )
                or scn5a_q1077_range_deletion(
                    args.gene,
                    r["protein_notation"],
                    max_pos,
                    residues,
                    mane_range_deletions,
                )
            ):
                # The source protein is resolved. Protein alone cannot establish
                # the nucleotide event, so retain the reported identity and no VF ID.
                cls = "known_isoform_offset"
                method = "protein_known_isoform_deletion"
                n_isoform += 1
            elif scn5a_q1077_reference_offset(
                args.gene, r["protein_notation"], max_pos, residues
            ):
                # The coordinate is explained, but a structural allele needs
                # a full-span translation before it can be trusted. Keep it in
                # the generic held class and out of wrong-gene quarantine.
                cls = "residue_offset_suspect"
            else:
                cls = classify_unmatched(
                    r["protein_notation"],
                    r["cdna_notation"],
                    max_pos,
                    residues,
                    other_residues,
                    legacy=r["legacy_notation"],
                    structural_description=r["structural_description"],
                    variant_class=r["variant_class"],
                )
            fp_class_counts[cls] += 1
            out.append(
                (
                    vid_g,
                    None,
                    0,
                    method,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    cls,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                )
            )
            continue
        m = meta[vf_id]
        sc = m["scores"]
        af_global = m.get("gnomad_af_global")
        af_popmax = m.get("gnomad_af_popmax")
        popmax_pop = m.get("gnomad_popmax_pop")
        # Population frequency of the protein change: every allele that encodes
        # the same residue change as the chosen one, summed.
        same_protein: list[int] = []
        for key in allele_protein_keys(m):
            same_protein = candidates_by_key.get(key, [])
            if same_protein:
                break
        af_global_sum = None
        if len(same_protein) > 1:
            known = [
                meta[vid]["gnomad_af_global"]
                for vid in same_protein
                if meta[vid].get("gnomad_af_global") is not None
            ]
            af_global_sum = sum(known) if known else None
        for flag in ambiguity:
            ambiguity_counts[flag] += 1
        out.append(
            (
                vid_g,
                vf_id,
                1,
                method,
                m["hgvs_p"],
                f"{m['aa_ref']}{m['aa_pos']}{m['aa_alt']}" if m["aa_ref"] else None,
                m["hgvs_c"],
                m["consequence"],
                sc.get("alphamissense"),
                sc.get("revel"),
                sc.get("cadd_phred"),
                json.dumps(sc) if sc else None,
                None,
                af_global,
                af_popmax,
                popmax_pop,
                json.dumps(list(candidate_ids)) if candidate_ids else None,
                ",".join(ambiguity) if ambiguity else None,
                af_global_sum,
            )
        )
    cur.executemany(
        "INSERT INTO vf_enrichment VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        out,
    )
    con.commit()

    scored = cur.execute(
        "SELECT COUNT(*) FROM vf_enrichment WHERE matched=1 AND scores_json IS NOT NULL"
    ).fetchone()[0]
    total = len(rows)
    matched = n_prot + n_cdna + n_isoform_matched
    pct = (100 * matched / total) if total else 0.0
    print(
        f"GVF[{args.gene}]: {total} variants | matched {matched} "
        f"({pct:.1f}%) = protein {n_prot} + cDNA {n_cdna} "
        f"+ known-SCN5A-isoform {n_isoform} | with in-silico score {scored}"
    )
    print(
        f"  unmatched {n_unmatched}: "
        + ", ".join(f"{k}={v}" for k, v in sorted(fp_class_counts.items()))
    )
    if ambiguity_counts:
        print(
            "  allele chosen by population frequency: "
            + ", ".join(f"{k}={v}" for k, v in sorted(ambiguity_counts.items()))
        )

    # High-confidence FP report: out-of-range misparses + junk notation, with #papers (prioritize review).
    fp_out = (
        recorded_storage_path(args.fp_out)
        if args.fp_out
        else args.db.parent / f"{args.gene}_vf_false_positives.csv"
    )
    rep = cur.execute("""
        SELECT v.variant_id, v.protein_notation, v.cdna_notation, e.fp_class,
               (SELECT COUNT(DISTINCT pmid) FROM variant_papers vp WHERE vp.variant_id=v.variant_id) AS papers
        FROM vf_enrichment e JOIN variants v ON v.variant_id=e.variant_id
        WHERE e.fp_class IN ('misparse_out_of_range','no_notation_suspect','wrong_gene_residue_mismatch','residue_unverified')
        ORDER BY papers DESC, v.variant_id""").fetchall()
    with open(fp_out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "gvf_variant_id",
                "protein_notation",
                "cdna_notation",
                "fp_class",
                "n_papers",
            ]
        )
        w.writerows(rep)
    con.close()
    print(f"  high-confidence false positives ({len(rep)}) → {fp_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
