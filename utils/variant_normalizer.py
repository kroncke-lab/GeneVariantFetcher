"""
Variant Normalizer for GeneVariantFetcher

CANONICAL NORMALIZER - Use this module for all variant normalization.
(Consolidated from variant_utils.py and improved_variant_normalizer.py)

Normalizes variant nomenclature to standard HGVS-style forms and validates
positions against known gene/protein lengths.

Features:
- Protein normalization: p.Ala561Val ↔ A561V (both directions)
- cDNA normalization with prefix handling and intronic variants
- Splice variant handling (IVS notation)
- Frameshift normalization (fs, fsX, fs*, fsX10 → fs*)
- Non-target variant detection (TP53/KRAS/BRAF/PIK3CA hotspots)
- KCNH2 variant aliases (built-in list plus the packaged alias map; see
  gvf_data/README.md for that file's provenance)
- Gene-specific validation (protein length, position bounds)

Usage:
    # Standalone function
    from utils.variant_normalizer import normalize_variant
    normalized = normalize_variant("p.Ala561Val")  # Returns "A561V"

    # Class-based for gene-specific validation
    from utils.variant_normalizer import VariantNormalizer
    norm = VariantNormalizer("KCNH2")
    result = norm.get_all_forms("A561V")
"""

import logging
import os
import re
from importlib.resources import files
from typing import Any, Dict, Optional, Set, Tuple

logger = logging.getLogger(__name__)

# Amino acid single-letter to three-letter code mapping
AA_MAP = {
    "A": "Ala",
    "C": "Cys",
    "D": "Asp",
    "E": "Glu",
    "F": "Phe",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "K": "Lys",
    "L": "Leu",
    "M": "Met",
    "N": "Asn",
    "P": "Pro",
    "Q": "Gln",
    "R": "Arg",
    "S": "Ser",
    "T": "Thr",
    "V": "Val",
    "W": "Trp",
    "Y": "Tyr",
    "*": "Ter",
    "X": "Xaa",
}

# Reverse mapping (three-letter to single-letter)
AA_MAP_REVERSE = {v: k for k, v in AA_MAP.items()}
AA_MAP_REVERSE["Ter"] = "*"
AA_MAP_REVERSE["Stop"] = "*"
AA_MAP_REVERSE["Xaa"] = "X"  # Unknown amino acid

_PROTEIN_SUBSTITUTION_RE = re.compile(
    r"^(?:p\.)?([A-Za-z]{1,3})(\d+)([A-Za-z]{1,3})$", re.IGNORECASE
)
_PROTEIN_FRAMESHIFT_WITH_ALT_RE = re.compile(
    r"^(?:p\.)?([A-Za-z]{1,3})(\d+)([A-Za-z]{1,3})"
    r"fs(?:Ter|X|\*)?\d*$",
    re.IGNORECASE,
)


def _protein_notation_body(value: str) -> str:
    """Remove HGVS predicted-consequence parentheses without changing identity."""
    cleaned = str(value or "").strip()
    match = re.fullmatch(r"p\.\((.+)\)", cleaned, re.IGNORECASE)
    return f"p.{match.group(1)}" if match else cleaned.strip("()")


def _amino_acid_letter(token: str) -> Optional[str]:
    cleaned = token.strip()
    if len(cleaned) == 1:
        upper = cleaned.upper()
        return upper if upper in AA_MAP else None
    return AA_MAP_REVERSE.get(cleaned.title())


def _protein_alias_parts(
    pattern: re.Pattern[str], value: str
) -> Optional[Tuple[str, str, str]]:
    match = pattern.fullmatch(_protein_notation_body(value))
    if not match:
        return None
    ref = _amino_acid_letter(match.group(1))
    alt = _amino_acid_letter(match.group(3))
    return (ref, match.group(2), alt) if ref and alt else None


def protein_substitution_frameshift_alias(first: str, second: str) -> bool:
    """True for ``V340G`` and explicit ``p.Val340Glyfs*6`` spellings.

    The match deliberately requires reference residue, position, and new
    residue. It never aliases by codon alone and never treats an alt-less
    frameshift as proof that a short substitution names the same event.
    """

    first_substitution = _protein_alias_parts(_PROTEIN_SUBSTITUTION_RE, first)
    second_substitution = _protein_alias_parts(_PROTEIN_SUBSTITUTION_RE, second)
    first_frameshift = _protein_alias_parts(_PROTEIN_FRAMESHIFT_WITH_ALT_RE, first)
    second_frameshift = _protein_alias_parts(_PROTEIN_FRAMESHIFT_WITH_ALT_RE, second)
    return bool(
        (first_substitution and first_substitution == second_frameshift)
        or (second_substitution and second_substitution == first_frameshift)
    )


def preferred_alias_protein(
    stored: Optional[str], incoming: Optional[str]
) -> Optional[str]:
    """Prefer the explicit frameshift when a proven short alias is folded."""
    if not stored or not incoming:
        return stored or incoming
    if protein_substitution_frameshift_alias(stored, incoming):
        return incoming if re.search(r"fs", incoming, re.IGNORECASE) else stored
    return stored


# Protein lengths for common cardiac genes
PROTEIN_LENGTHS = {
    "APOE": 317,
    "BRCA1": 1863,
    # BRCA2 was the one cardiac-adjacent gene never registered here, so
    # ``variant_scanner`` fell back to its 9999 default and gave BRCA2 no
    # protein-position bound at all. That made BRCA2 look cleaner than BRCA1 in
    # held-identity audits when it was only unmeasured.
    "BRCA2": 3418,
    "MYBPC3": 1274,
    "KCNH2": 1159,
    "KCNQ1": 676,
    "SCN5A": 2016,
    "KCNE1": 129,
    "KCNE2": 123,
    "KCNJ2": 427,
    "CACNA1C": 2221,
    "RYR2": 4967,
    "LDLR": 860,
    # Atrial fibrillation genes
    "NPPA": 151,
    "GJA5": 406,
    "KCNA5": 507,
    "PITX2": 305,
    # Pulmonary arterial hypertension genes
    "BMPR2": 1038,
}

# Hotspot variants that are frequently mentioned as comparator/background
# oncology examples. They should only be filtered when they are not the target
# gene; otherwise TP53/KRAS/BRAF/PIK3CA runs would lose true positives.
NON_TARGET_HOTSPOTS_BY_GENE: Dict[str, Set[str]] = {
    "TP53": {
        "R175H",
        "R248W",
        "R248Q",
        "R249S",
        "R273H",
        "R273C",
        "R282W",
        "G245S",
        "G245D",
        "Y220C",
        "C176F",
        "C176Y",
        "C242F",
        "C242S",
        "H179R",
        "H179Y",
        "M237I",
        "S241F",
        "S241C",
        "C277F",
        "Y163C",
    },
    "KRAS": {
        "G12D",
        "G12V",
        "G12C",
        "G12R",
        "G12A",
        "G12S",
        "G13D",
        "Q61H",
        "Q61L",
        "Q61R",
        "Q61G",
    },
    "BRAF": {"V600E", "V600K"},
    "PIK3CA": {"E545K", "H1047R", "H1047L"},
}
NON_TARGET_HOTSPOT_GENES: Dict[str, Set[str]] = {}
for _gene_symbol, _hotspots in NON_TARGET_HOTSPOTS_BY_GENE.items():
    for _hotspot in _hotspots:
        NON_TARGET_HOTSPOT_GENES.setdefault(_hotspot, set()).add(_gene_symbol)

# KCNH2 variant aliases from ClinVar - maps alternative names to canonical form
# Key: canonical single-letter form, Values: alternative representations
KCNH2_VARIANT_ALIASES = {
    # Well-known founder mutations with multiple names
    "A561V": ["A561V", "p.Ala561Val", "Ala561Val", "c.1682C>T"],
    "R534C": ["R534C", "p.Arg534Cys", "Arg534Cys", "c.1600C>T"],
    "A614V": ["A614V", "p.Ala614Val", "Ala614Val", "c.1841C>T"],
    "G628S": ["G628S", "p.Gly628Ser", "Gly628Ser", "c.1882G>A"],
    "N470D": ["N470D", "p.Asn470Asp", "Asn470Asp", "c.1408A>G"],
    "R176W": ["R176W", "p.Arg176Trp", "Arg176Trp", "c.526C>T"],
    "T613M": ["T613M", "p.Thr613Met", "Thr613Met", "c.1838C>T"],
    "A422T": ["A422T", "p.Ala422Thr", "Ala422Thr", "c.1264G>A"],
    "R784W": ["R784W", "p.Arg784Trp", "Arg784Trp", "c.2350C>T"],
    "Y611H": ["Y611H", "p.Tyr611His", "Tyr611His", "c.1831T>C"],
    # Common splice variants (NM_000238.4 exon boundaries)
    "c.2398+1G>A": ["c.2398+1G>A", "IVS9+1G>A"],
    "c.1129-1G>A": ["c.1129-1G>A", "IVS5-1G>A"],
}

# Build reverse lookup for KCNH2 aliases from hardcoded dict
_KCNH2_ALIAS_LOOKUP = {}
for canonical, aliases in KCNH2_VARIANT_ALIASES.items():
    for alias in aliases:
        _KCNH2_ALIAS_LOOKUP[alias.upper()] = canonical


# Per-gene comprehensive alias dictionary loader.
# Reads ``gvf_data/{gene_lower}_variant_aliases.json`` on first use, caches result.
# JSON shape: ``{"aliases": {"ALIAS_UPPER": "canonical", ...}}``.
# Returns an empty dict for genes without an alias file — never raises.
_DATA_DIR = None
_alias_cache: dict[str, dict[str, str]] = {}


def _load_gene_aliases(gene: str) -> dict[str, str]:
    """Load the per-gene alias map. Returns {} when the JSON is absent."""
    global _DATA_DIR
    gene_upper = gene.upper()
    # Some shipped maps were derived from benchmark gold. A gold-free run must
    # not consult them even if an earlier in-process call populated the cache.
    if os.environ.get("GVF_DISABLE_GOLD_DERIVED_ALIASES") == "1":
        return {}
    if gene_upper in _alias_cache:
        return _alias_cache[gene_upper]
    try:
        import json

        if _DATA_DIR is None:
            _DATA_DIR = files("gvf_data")
        path = _DATA_DIR.joinpath(f"{gene.lower()}_variant_aliases.json")
        if path.is_file():
            with path.open(encoding="utf-8") as f:
                payload = json.load(f)
            aliases = payload.get("aliases", {})
            logger.debug("Loaded %d %s aliases from %s", len(aliases), gene_upper, path)
            _alias_cache[gene_upper] = aliases
            return aliases
    except Exception as exc:
        logger.warning("Alias file load failed for %s: %s", gene_upper, exc)
    _alias_cache[gene_upper] = {}
    return {}


def _lookup_alias(variant: str, gene: str = "KCNH2") -> Optional[str]:
    """Look up *variant* in the alias dictionary for *gene*.

    Returns the canonical form if found, else ``None``. For KCNH2 the
    hardcoded ``KCNH2_VARIANT_ALIASES`` falls in as a second tier; for any
    other gene the result depends solely on the per-gene JSON alias file
    (absent file → no aliases, which is fine for cold-start genes).
    """
    v_upper = variant.upper().strip()
    gene_upper = gene.upper()

    # Primary: per-gene JSON aliases (gene-agnostic; loads any gene's file)
    per_gene = _load_gene_aliases(gene_upper)
    if v_upper in per_gene:
        return per_gene[v_upper]

    # Secondary: legacy hardcoded KCNH2 aliases — only consulted for KCNH2
    if gene_upper == "KCNH2" and v_upper in _KCNH2_ALIAS_LOOKUP:
        return _KCNH2_ALIAS_LOOKUP[v_upper]

    return None


# Legacy KCNH2 donor-boundary map retained for backwards-compatible imports;
# authoritative IVS<->cDNA conversion uses gvf_data/reference_sequences/exon_maps.json
# via utils.structural_alleles.ivs_to_cdna() for ALL mapped genes.
KCNH2_IVS_MAP = {
    "IVS1": "c.76",
    "IVS2": "c.307",
    "IVS3": "c.472",
    "IVS4": "c.916",
    "IVS5": "c.1128",
    "IVS6": "c.1514",
    "IVS7": "c.1945",
    "IVS8": "c.2145",
    "IVS9": "c.2398",
    "IVS10": "c.2592",
    "IVS11": "c.2692",
    "IVS12": "c.2965",
    "IVS13": "c.3107",
    "IVS14": "c.3303",
}

# Patterns for variant parsing
PROTEIN_PATTERNS = [
    # Already normalized three-letter: p.Ala561Val
    re.compile(
        r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|[fs\*]|[delins\*])$", re.IGNORECASE
    ),
    # Three-letter without prefix: Ala561Val
    re.compile(r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$", re.IGNORECASE),
    # Single-letter conversion: A561V -> p.Ala561Val
    re.compile(r"^(?:p\.)?([A-Z])(\d+)([A-Z])$", re.IGNORECASE),
    # Frame-shift with single-letter: A193fsX, A193fsX10, A193fs*10
    re.compile(r"^(?:p\.)?([A-Z])(\d+)(fsX\d*|fs\*\d*|fs)$", re.IGNORECASE),
    # Frame-shift with three-letter: Ala193fsX, Ala193fs*10
    re.compile(r"^(?:p\.)?([A-Z][a-z]{2})(\d+)(fsX\d*|fs\*\d*|fs)$", re.IGNORECASE),
    # Insertion/deletion: G184Del, G184Ins, G184_G185del
    re.compile(r"^(?:p\.)?([A-Z]|[A-Z][a-z]{2})(\d+)(Del|Ins|Dup)$", re.IGNORECASE),
    # Stop/truncation: R864stop, D864sp, R864*, R864X, R864Ter
    re.compile(
        r"^(?:p\.)?([A-Z]|[A-Z][a-z]{2})(\d+)(sp|stop|trunc|\*|Ter|X)$", re.IGNORECASE
    ),
    # Extended deletion/dup with range: p.Gly184_Leu186del
    re.compile(
        r"^(?:p\.)?([A-Z][a-z]{2})(\d+)_([A-Z][a-z]{2})(\d+)(del|dup|ins)$",
        re.IGNORECASE,
    ),
]

CDNA_PATTERNS = [
    # c.1234A>G, c.-25G>A (5' UTR), c.*12C>T (3' UTR)
    re.compile(r"^c\.[\*-]?\d+([ACGT])>([ACGT])$"),
    # c.1234delA, c.1234dupG, c.-25delA, c.*12dupG
    re.compile(r"^c\.[\*-]?\d+(del|dup|ins)([ACGT]*)$", re.IGNORECASE),
    # c.1234_1235delAG, c.169-?_273+?del, c.169-198_273+823del1126
    re.compile(
        r"^c\.[\*-]?\d+(?:[+-](?:\d+|\?))?_(?:c\.)?[\*-]?\d+(?:[+-](?:\d+|\?))?"
        r"(del|dup|ins)([ACGT0-9]*)$",
        re.IGNORECASE,
    ),
    # c.1234delAGinsT / c.1234_1235delAGinsT / c.169-22924_273+14653del37682insCAT
    re.compile(
        r"^c\.[\*-]?\d+(?:[+-](?:\d+|\?))?"
        r"(?:_(?:c\.)?[\*-]?\d+(?:[+-](?:\d+|\?))?)?"
        r"del([ACGT0-9]*)ins([ACGT]+)$",
        re.IGNORECASE,
    ),
    # c.1234+1G>A (intronic - donor)
    re.compile(r"^c\.(\d+[\+]\d+)([ACGT])>([ACGT])$"),
    # c.1234-1G>A (intronic - acceptor)
    re.compile(r"^c\.(\d+[\-]\d+)([ACGT])>([ACGT])$"),
    # c.1234+1del or c.1234-1del (intronic indels)
    re.compile(r"^c\.(\d+[\+\-]\d+)(del|dup|ins)([ACGT]*)$", re.IGNORECASE),
]

# Typographic dashes that publishers substitute for the HGVS minus sign.
_CDNA_DASH_RE = re.compile(r"[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]")
# Single-allele HGVS brackets, optionally with a reference second allele:
# "c.[X]" or "c.[X]+[=]". Multi-allele "c.[X];[Y]" carries real semantics and
# must not match ([^\[\];] excludes it).
_CDNA_SINGLE_ALLELE_BRACKET_RE = re.compile(
    r"^(c\.)\[([^\[\];]+)\](?:\+\[=\])?$", re.IGNORECASE
)


# Hyphen used as an HGVS *range* separator on an indel: "c.2550-2551insTG" is
# the literature spelling of "c.2550_2551insTG". Restricted to strictly
# adjacent coordinates so it can never reinterpret an intronic offset: an
# insertion is by definition between two flanking adjacent nucleotides, whereas
# an acceptor offset ("c.1234-1del", "c.2550-2A>G") has a right operand that is
# a small offset, not the neighbouring coordinate. Anything with a "+"/"-"
# operand of its own, or a wider span, is left alone and fails closed.
_CDNA_HYPHEN_RANGE_RE = re.compile(
    r"^(c\.)(\d+)-(\d+)(del|dup|ins)([ACGT]*)$", re.IGNORECASE
)


def _repair_hyphen_range(cleaned: str) -> str:
    """Rewrite unambiguous hyphenated coding indel ranges to HGVS underscore.

    Rewrites ``c.N-<N+1><op>`` (adjacent coordinates) AND multi-base coding
    ranges ``c.N-M(del|dup)<bases>`` when ``N < M`` and ``len(bases) == M - N + 1``
    (e.g. ``c.3005-3012delCCAGCTGG`` -> ``c.3005_3012delCCAGCTGG``). Bare wide
    spans without explicit matching bases (``c.100-200del``) fail closed.
    """
    match = _CDNA_HYPHEN_RANGE_RE.match(cleaned)
    if not match:
        return cleaned
    prefix, start, end, op, bases = match.groups()
    s_int, e_int = int(start), int(end)
    if e_int == s_int + 1:
        return f"{prefix}{start}_{end}{op}{bases}"
    if (
        e_int > s_int
        and bases
        and op.lower() in {"del", "dup"}
        and (e_int - s_int + 1) == len(bases)
    ):
        return f"{prefix}{start}_{end}{op}{bases}"
    return cleaned


def _preprocess_cdna_token(variant: str) -> str:
    """Character-level cleanup before any cDNA grammar sees the token.

    Publisher text substitutes typographic dashes for the HGVS minus, lets
    whitespace leak inside the token, wraps single alleles in brackets, and
    writes an indel range with a hyphen instead of the HGVS underscore. All
    four are presentation, not identity ("c.[999–424_1338 + 81del]" is
    "c.999-424_1338+81del"; "c.2550-2551insTG" is "c.2550_2551insTG").
    Multi-allele "c.[X];[Y]" is left unchanged.
    """
    # Shared character policy first (spaces, zero-width, dash family,
    # fullwidth, arrows); the local dash regex is kept as a defence in depth
    # for callers that hand us an already-partially-cleaned token.
    from utils.source_text import normalize_source_text, split_glued_notation

    cleaned = _CDNA_DASH_RE.sub("-", normalize_source_text(variant))
    cleaned = cleaned.replace("->", ">").replace("→", ">")
    # Collapsing whitespace joins a token the converter wrapped mid-allele, but
    # it must not join two alleles that a zero-width joiner had glued: the
    # shared policy turns that joiner into a space precisely so they separate,
    # and deleting it here would undo the split and mint a token appearing in
    # no source. Returning the value unjoined lets the grammar below refuse it.
    if len(split_glued_notation(cleaned)) > 1:
        return cleaned.strip()
    cleaned = re.sub(r"\s+", "", cleaned)
    bracket = _CDNA_SINGLE_ALLELE_BRACKET_RE.match(cleaned)
    if bracket:
        cleaned = f"{bracket.group(1)}{bracket.group(2)}"
    return _repair_hyphen_range(cleaned)


class VariantNormalizer:
    """Normalize variant nomenclature to standard forms."""

    def __init__(self, gene_symbol: str):
        """
        Initialize normalizer for a specific gene.

        Args:
            gene_symbol: Gene symbol (e.g., 'KCNH2')
        """
        self.gene_symbol = gene_symbol.upper()
        self.protein_length = PROTEIN_LENGTHS.get(self.gene_symbol)
        try:
            from utils.gene_metadata import get_gene_metadata

            metadata = get_gene_metadata(self.gene_symbol)
            if metadata.protein_length:
                self.protein_length = metadata.protein_length
        except Exception:
            logger.debug(
                "Falling back to static protein length for %s", self.gene_symbol
            )

    def normalize_protein(self, variant: str) -> Optional[str]:
        """
        Normalize protein variant to p.Xxx###Yyy format.

        Args:
            variant: Variant string in various formats including fs, del, ins patterns

        Returns:
            Normalized variant string or None if unparseable

        Examples:
            'A561V' -> 'p.Ala561Val'
            'p.A561V' -> 'p.Ala561Val'
            'Ala561Val' -> 'p.Ala561Val'
            'A193fsX' -> 'p.Ala193fs*'
            'G184Del' -> 'p.Gly184del'
            'R864sp' -> 'p.Arg864*'
        """
        if not variant:
            return None

        variant = variant.strip()
        original_variant = variant

        for pattern in PROTEIN_PATTERNS:
            match = pattern.match(variant)
            if match:
                groups = match.groups()
                if len(groups) != 3:
                    continue

                ref, pos, suffix = groups

                # Convert reference to three-letter code
                ref_3 = self._to_three_letter(ref.upper())
                if not ref_3:
                    continue

                suffix_upper = suffix.upper()

                # Handle different variant types
                if suffix_upper.startswith("FS"):
                    # Frame-shift mutations
                    normalized_suffix = "fs*"
                elif suffix_upper in ["X", "TER"]:
                    # Stop codon
                    normalized_suffix = "*"
                elif suffix_upper in ["SP", "STOP", "TRUNC"]:
                    # Alternative stop annotations
                    normalized_suffix = "*"
                elif suffix_upper in ["DEL", "INS"]:
                    # Insertion/deletion
                    normalized_suffix = suffix_upper.lower()
                elif len(suffix) == 1 and suffix.isalpha():
                    # Single amino acid change
                    alt_3 = self._to_three_letter(suffix.upper())
                    if alt_3:
                        normalized_suffix = alt_3
                    else:
                        continue
                elif len(suffix) == 3 and suffix[0].isupper():
                    # Three-letter amino acid change
                    normalized_suffix = suffix.capitalize()
                elif "*" in suffix:
                    # Stop codon variants
                    normalized_suffix = "*"
                else:
                    continue

                return f"p.{ref_3}{pos}{normalized_suffix}"

        # If no pattern matched, return None
        logger.debug(f"Could not normalize protein variant: {original_variant}")
        return None

    def normalize_to_single_letter(self, variant: str) -> Optional[str]:
        """
        Normalize protein variant to single-letter format: A561V

        Handles: A561V, p.Ala561Val, Ala561Val, p.A561V

        Normalization rules:
        - Strip p. prefix
        - Remove trailing asterisks (DMS artifacts): A561V* → A561V
        - Remove trailing annotations: R176W(het) → R176W
        - Case normalization: a561v → A561V
        - 3-letter → 1-letter: Ala561Val → A561V
        - Frameshift standardization: fs*46 → fsX, fsXNN → fsX, Alafs → AfsX

        Args:
            variant: Variant string in various formats

        Returns:
            Single-letter format (e.g., 'A561V') or None if unparseable
        """
        if not variant:
            return None

        v = variant.strip()

        # Remove p. prefix
        if v.lower().startswith("p."):
            v = v[2:]

        # Remove trailing DMS asterisks (A561V* → A561V, but keep R864* as stop)
        if v.endswith("*") and len(v) >= 2 and v[-2].isalpha():
            v = v[:-1]

        # Remove trailing annotations
        v = re.sub(r"\([^)]*\)$", "", v)  # (het), (hom)
        v = re.sub(r"/[Ww][Tt]$", "", v)  # /WT
        v = re.sub(r"/[\+\-]$", "", v)  # /+, /-
        v = v.strip()

        # Start-loss: p.Met1?, M1?
        m = re.match(r"^(?:Met|M)1\?$", v, re.IGNORECASE)
        if m:
            return "M1?"

        # Stop-loss extension: p.*500Argext*12, p.Ter1160Lysext*?, *500Rext*12
        m = re.match(
            r"^(?:\*|Ter|Stop)(\d+)([A-Z][a-z]{2}|[A-Za-z])?ext(?:\*|Ter|Stop)?(\d+|\?)$",
            v,
            re.IGNORECASE,
        )
        if m:
            pos = m.group(1)
            alt_raw = m.group(2) or ""
            alt = ""
            if alt_raw:
                alt = (
                    alt_raw.upper()
                    if len(alt_raw) == 1
                    else (AA_MAP_REVERSE.get(alt_raw.capitalize()) or "")
                )
            return f"*{pos}{alt}ext*{m.group(3)}"

        # Prefix-delta / prefix-del single-residue deletion: ΔE1784, delE1784, delPhe1617
        m = re.match(
            r"^(?:Δ|∆|delta|del)\s*-?\s*([A-Z][a-z]{2}|[A-Za-z])(\d+)$",
            v,
            re.IGNORECASE,
        )
        if m:
            ref_raw = m.group(1)
            ref = (
                ref_raw.upper()
                if len(ref_raw) == 1
                else AA_MAP_REVERSE.get(ref_raw.capitalize())
            )
            if ref:
                return f"{ref}{m.group(2)}del"

        # HGVS synonymous notation: p.Asn961= and N961= both mean N961N.
        m = re.match(r"^([A-Za-z])(\d+)=$", v, re.IGNORECASE)
        if m:
            ref = m.group(1).upper()
            return f"{ref}{m.group(2)}{ref}"
        m = re.match(r"^([A-Z][a-z]{2})(\d+)=$", v, re.IGNORECASE)
        if m:
            ref = AA_MAP_REVERSE.get(m.group(1).capitalize())
            if ref:
                return f"{ref}{m.group(2)}{ref}"

        # Single-letter format (handles both lowercase and uppercase): A561V, a561v, R864*, R864X
        m = re.match(r"^([A-Za-z])(\d+)([A-Za-z\*X])$", v, re.IGNORECASE)
        if m:
            ref = m.group(1).upper()
            pos = m.group(2)
            alt = m.group(3).upper()
            # Normalize * to X for stop codons
            if alt == "*":
                alt = "X"
            return f"{ref}{pos}{alt}"

        # Three-letter: Ala561Val, Arg864Ter, Arg864Stop, Arg864*
        m = re.match(
            r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|Ter|Stop|X)$", v, re.IGNORECASE
        )
        if m:
            ref = AA_MAP_REVERSE.get(m.group(1).capitalize())
            alt_raw = m.group(3)
            if alt_raw.upper() in ["*", "TER", "STOP", "X"]:
                alt = "X"
            else:
                alt = AA_MAP_REVERSE.get(alt_raw.capitalize())
            if ref and alt:
                return f"{ref}{m.group(2)}{alt}"

        # === FRAMESHIFT STANDARDIZATION ===
        # All frameshift variants → REFposfsX (drop position after fs)
        # Patterns: fs*46, fsX10, fs*10, fs, fsXNN, fs+NX, fs/NX, fsTerN

        # Pattern 1: Three-letter with frameshift: Ala193fs*46, Gly262Alafs*98, Arg518fs*
        m = re.match(
            r"^([A-Z][a-z]{2})(\d+)(?:[A-Z][a-z]{2})?fs(?:Ter|Stop|[+/\*X])*\d*[X\*]?$",
            v,
            re.IGNORECASE,
        )
        if m:
            ref = AA_MAP_REVERSE.get(m.group(1).capitalize())
            if ref:
                return f"{ref}{m.group(2)}fsX"

        # Pattern 2: Single-letter with frameshift, with or without the new AA:
        # A193fsX, A193fs*46, M815Wfs*10, S1722YfsTer4, P400fs/62X, L163fs/X236.
        m = re.match(
            r"^([A-Za-z])(\d+)(?:[A-Za-z])?fs(?:(?:Ter|Stop|[+/\*X])*\d*[X\*]?)?$",
            v,
            re.IGNORECASE,
        )
        if m:
            return f"{m.group(1).upper()}{m.group(2)}fsX"

        # Pattern 3: fs+NX format: A1077fs+X*, A193fs+34X
        m = re.match(r"^([A-Za-z])(\d+)fs\+?\d*X?\*?$", v, re.IGNORECASE)
        if m:
            return f"{m.group(1).upper()}{m.group(2)}fsX"

        # Pattern 4: fsTer format: Gly24fsTer58
        m = re.match(
            r"^([A-Z][a-z]{2})(\d+)(?:[A-Z][a-z]{2})?fsTer\d*$", v, re.IGNORECASE
        )
        if m:
            ref = AA_MAP_REVERSE.get(m.group(1).capitalize())
            if ref:
                return f"{ref}{m.group(2)}fsX"

        # Pattern 5: Three-letter stop: Arg518*
        m = re.match(r"^([A-Z][a-z]{2})(\d+)\*$", v, re.IGNORECASE)
        if m:
            ref = AA_MAP_REVERSE.get(m.group(1).capitalize())
            if ref:
                return f"{ref}{m.group(2)}X"

        # Pattern 6: Three-letter & single-letter del/dup/ins/delins
        # e.g. p.Glu1784del -> E1784del, p.Lys55_Ala57del -> K55_A57del,
        # p.Arg176delinsLysGly -> R176delinsKG, p.Glu1784dup -> E1784dup
        m = re.match(
            r"^([A-Z][a-z]{2}|[A-Za-z])(\d+)"
            r"(?:_([A-Z][a-z]{2}|[A-Za-z])(\d+))?"
            r"(delins|del|dup|ins)"
            r"((?:[A-Z][a-z]{2})+|[ACDEFGHIKLMNPQRSTVWYX\*]+)?$",
            v,
            re.IGNORECASE,
        )
        if m:
            r1_raw, pos1, r2_raw, pos2, op, seq_raw = m.groups()
            r1 = (
                r1_raw.upper()
                if len(r1_raw) == 1
                else AA_MAP_REVERSE.get(r1_raw.capitalize())
            )
            r2 = None
            if r2_raw:
                r2 = (
                    r2_raw.upper()
                    if len(r2_raw) == 1
                    else AA_MAP_REVERSE.get(r2_raw.capitalize())
                )
            if r1 and (not r2_raw or r2):
                op_l = op.lower()
                seq_norm = ""
                if seq_raw:
                    if re.fullmatch(r"(?:[A-Z][a-z]{2})+", seq_raw):
                        parts = [
                            AA_MAP_REVERSE.get(tok.capitalize())
                            for tok in re.findall(r"[A-Z][a-z]{2}", seq_raw)
                        ]
                        if all(parts):
                            seq_norm = "".join(parts)  # type: ignore[arg-type]
                    else:
                        seq_norm = seq_raw.upper()
                if pos2 and r2:
                    if op_l == "dup":
                        range_norm = normalize_duplication(v)
                        if range_norm:
                            return range_norm
                    return f"{r1}{pos1}_{r2}{pos2}{op_l}{seq_norm}"
                if op_l in ("del", "dup") and not seq_norm:
                    return f"{r1}{pos1}{op_l}"
                return f"{r1}{pos1}{op_l}{seq_norm}"

        # Stop variants: R864sp, R864stop, R864Ter
        m = re.match(r"^([A-Za-z])(\d+)(sp|stop|Ter)$", v, re.IGNORECASE)
        if m:
            return f"{m.group(1).upper()}{m.group(2)}X"

        return None

    def normalize_cdna(self, variant: str) -> Optional[str]:
        """
        Normalize cDNA variant to c.###X>Y format.

        Enhanced to handle missing c. prefix and intronic variants.

        Args:
            variant: Variant string

        Returns:
            Normalized variant string or None if unparseable
        """
        if not variant:
            return None

        variant = _preprocess_cdna_token(variant.strip())

        # A strict prefixless BIC-style indel is useful source notation, but it
        # is not HGVS without a transcript/coordinate declaration.  Never
        # fabricate that declaration by prepending ``c.``.
        from utils.legacy_notation import (
            gene_supports_legacy_notation,
            normalize_legacy_notation,
        )

        if gene_supports_legacy_notation(
            self.gene_symbol
        ) and normalize_legacy_notation(variant):
            return None

        # Already has c. prefix - check if valid pattern
        if variant.startswith("c."):
            for pattern in CDNA_PATTERNS:
                if pattern.match(variant):
                    return variant
            # Return as-is if it starts with c. (may be valid but complex)
            return variant

        # Try adding c. prefix if missing
        prefixed = f"c.{variant}"
        for pattern in CDNA_PATTERNS:
            if pattern.match(prefixed):
                return prefixed

        # Check if it looks like cDNA (numbers and nucleotides) - more flexible
        if re.match(r"^\d+[\+\-\d]*[ACGT_>delinsdup]", variant):
            return f"c.{variant}"

        logger.debug(f"Could not normalize cDNA variant: {variant}")
        return None

    def validate_position(self, position: int) -> bool:
        """
        Check if position is valid for this gene's protein.

        Args:
            position: Amino acid position

        Returns:
            True if valid, False otherwise
        """
        if self.protein_length is None:
            # Unknown gene, can't validate
            return True

        return 1 <= position <= self.protein_length

    def extract_position(self, variant: str) -> Optional[int]:
        """
        Extract amino acid position from protein variant.

        Args:
            variant: Variant string

        Returns:
            Position as integer, or None if not extractable
        """
        single = self.normalize_to_single_letter(variant)
        if single:
            m = re.match(r"^[A-Z](\d+)", single)
            if m:
                return int(m.group(1))

        # Fallback: try to extract from three-letter or p. notation
        m = re.search(r"(\d+)", variant)
        if m:
            return int(m.group(1))

        return None

    def is_non_target_variant(self, variant: str) -> Tuple[bool, Optional[str]]:
        """
        Check if variant is likely from a non-target gene.

        Detects common TP53/KRAS/BRAF/PIK3CA hotspots and variants
        with positions exceeding the target gene's protein length.

        Args:
            variant: Variant string

        Returns:
            Tuple of (is_non_target, reason)
        """
        single = self.normalize_to_single_letter(variant)
        if not single:
            return False, None

        # Check hotspots (remove fsX suffix for comparison)
        check_var = re.sub(r"fsX$", "", single)
        hotspot_genes = NON_TARGET_HOTSPOT_GENES.get(check_var)
        if hotspot_genes and self.gene_symbol not in hotspot_genes:
            gene_list = "/".join(sorted(hotspot_genes))
            return True, f"Known hotspot in non-target gene(s): {gene_list}"

        # Check position against protein length (allow stop-loss at length + 1)
        m = re.match(r"^([A-Z\*])(\d+)", single)
        if m:
            pos = int(m.group(2))
            is_stop_loss = single.startswith("*") and "ext*" in single.lower()
            max_pos = (
                self.protein_length + 1
                if (self.protein_length and is_stop_loss)
                else self.protein_length
            )
            if max_pos and pos > max_pos:
                return (
                    True,
                    f"Position {pos} exceeds {self.gene_symbol} length ({self.protein_length})",
                )

        return False, None

    def get_all_forms(self, variant: str) -> Dict[str, str]:
        """
        Get all normalized forms of a variant.

        Args:
            variant: Variant string

        Returns:
            Dict with keys: original, single, three, cdna (as available)
        """
        result = {"original": variant}

        single = self.normalize_to_single_letter(variant)
        if single:
            result["single"] = single

        three = self.normalize_protein(variant)
        if three:
            result["three"] = three

        cdna = self.normalize_cdna(variant)
        if cdna:
            result["cdna"] = cdna

        return result

    def _to_three_letter(self, aa: str) -> Optional[str]:
        """Convert amino acid to three-letter code."""
        if len(aa) == 1:
            return AA_MAP.get(aa.upper())
        elif len(aa) == 3:
            # Already three-letter, just capitalize properly
            return aa.capitalize()
        return None


def normalize_duplication(variant: str) -> Optional[str]:
    """
    Normalize duplication variants to standard form: REFposdup

    Handles:
    - dup552, p.Leu552dup, L552dup → L552dup

    Args:
        variant: Duplication variant in any notation

    Returns:
        Normalized form (L552dup) or None if not a duplication
    """
    if not variant:
        return None

    v = variant.strip()

    # Remove p. prefix
    if v.lower().startswith("p."):
        v = v[2:]

    # Pattern 1: Single letter + position + dup
    m = re.match(r"^([A-Za-z])(\d+)dup$", v, re.IGNORECASE)
    if m:
        return f"{m.group(1).upper()}{m.group(2)}dup"

    # Pattern 2: Three-letter + position + dup
    m = re.match(r"^([A-Z][a-z]{2})(\d+)dup$", v, re.IGNORECASE)
    if m:
        ref = AA_MAP_REVERSE.get(m.group(1).capitalize())
        if ref:
            return f"{ref}{m.group(2)}dup"

    # Pattern 3: Position-only dup
    m = re.match(r"^dup(\d+)$", v, re.IGNORECASE)
    if m:
        return f"?{m.group(1)}dup"  # Mark as ambiguous

    # Pattern 4: Range duplication. Literature sometimes restates the
    # duplicated run after "dup" ("p.R360_Q361dupRQ"). The run is dropped ONLY
    # when its residue count matches the coordinate span: a longer run names a
    # different allele (p.R360_Q361dupQKQR is a four-residue insertion across a
    # two-residue range), and collapsing it would pool distinct identities,
    # their carrier counts, and their dedup keys under one key.
    m = re.match(
        r"^([A-Za-z]|[A-Z][a-z]{2})(\d+)_([A-Za-z]|[A-Z][a-z]{2})(\d+)dup"
        r"((?:[A-Z][a-z]{2})+|[ACDEFGHIKLMNPQRSTVWY]+)?$",
        v,
        re.IGNORECASE,
    )
    if m:
        ref1_raw, pos1, ref2_raw, pos2, run_raw = m.groups()
        if len(ref1_raw) == 1:
            ref1 = ref1_raw.upper()
        else:
            ref1 = AA_MAP_REVERSE.get(ref1_raw.capitalize(), ref1_raw[0].upper())
        if len(ref2_raw) == 1:
            ref2 = ref2_raw.upper()
        else:
            ref2 = AA_MAP_REVERSE.get(ref2_raw.capitalize(), ref2_raw[0].upper())
        span = abs(int(pos2) - int(pos1)) + 1
        run = run_raw or ""
        run_length = (
            len(run) // 3 if re.fullmatch(r"(?:[A-Z][a-z]{2})+", run) else len(run)
        )
        if run and run_length != span:
            # Keep the source identity intact; only the presentation prefix was
            # stripped above.
            return f"{ref1}{pos1}_{ref2}{pos2}dup{run.upper()}"
        return f"{ref1}{pos1}_{ref2}{pos2}dup"

    return None


def get_variant_type(variant: str) -> str:
    """
    Determine the type of a protein variant.

    Returns one of: 'missense', 'nonsense', 'frameshift', 'deletion',
    'duplication', 'insertion', 'splice', 'unknown'
    """
    if not variant:
        return "unknown"

    v = variant.upper()

    if "FS" in v:
        return "frameshift"
    if v.endswith("X") or v.endswith("*") or "TER" in v.upper() or "STOP" in v.upper():
        return "nonsense"
    if "DEL" in v:
        return "deletion"
    if "DUP" in v:
        return "duplication"
    if "INS" in v:
        return "insertion"
    if "IVS" in v or "+" in v or "-" in v:
        return "splice"

    # Missense: single AA change
    if re.match(r"^[A-Z]\d+[A-Z]$", v):
        return "missense"

    return "unknown"


# =============================================================================
# STANDALONE FUNCTIONS (replace the removed variant_utils.py)
# =============================================================================


def structural_variant_identity(description: Any) -> str:
    """Return a stable identity key for a structural-variant description.

    Structural events often have no protein or cDNA notation, so merge and
    migration code must not treat every such row as the same empty key.  Parse
    the structural forms GVF understands into the same compact keys used by the
    scorer; otherwise retain a conservative whitespace/case-normalized fallback
    for novel free-text event descriptions.
    """
    if description is None:
        return ""

    text = str(description).strip()
    if not text:
        return ""
    text = re.sub(r"[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]", "-", text)
    text = re.sub(r"\s*-\s*", "-", text)
    text = re.sub(r"\s+", " ", text).casefold()

    explicit = re.fullmatch(r"(del|dup):(?:exon(\d+)(?:-(\d+))?|wholegene)", text)
    if explicit:
        op = explicit.group(1)
        if text.endswith("wholegene"):
            return f"{op}:wholegene"
        exon1, exon2 = explicit.group(2), explicit.group(3)
        return f"{op}:exon{exon1}{f'-{exon2}' if exon2 else ''}"

    exon_event = re.search(
        r"\b(deletion|del|duplication|dup)(?:\s*\(\s*|\s+(?:(?:of|involving|encompassing|spanning(?:\s+from)?)\s+)?(?:[a-z0-9-]+\s+){0,2})ex(?:ons?)?\s*"
        r"(\d+)(?:\s*(?:-|_|to|through)\s*(?:ex(?:ons?)?\s*)?(\d+))?\s*\)?",
        text,
    )
    if exon_event and not re.search(r"\bex(?:ons?)?\s*\d+\s+ivs\b", text):
        op = "del" if exon_event.group(1) in {"deletion", "del"} else "dup"
        exon1, exon2 = exon_event.group(2), exon_event.group(3)
        return f"{op}:exon{exon1}{f'-{exon2}' if exon2 else ''}"

    exon_tail = re.search(
        r"\bex(?:ons?)?\s*(\d+)(?:\s*(?:-|_|to|through)\s*(?:ex(?:ons?)?\s*)?(\d+))?\s*_?\s*(?!ivs\b)(deletion|del|duplication|dup)\b",
        text,
    )
    if exon_tail:
        op = "del" if exon_tail.group(3) in {"deletion", "del"} else "dup"
        exon1, exon2 = exon_tail.group(1), exon_tail.group(2)
        return f"{op}:exon{exon1}{f'-{exon2}' if exon2 else ''}"

    if re.search(
        r"\b(?:(?:whole[- ]gene|entire gene|complete)\s+(?:deletion|del)"
        r"|(?:deletion|del)\s+of\s+(?:the\s+)?(?:whole|entire|complete)\s+gene"
        r"|[a-z][a-z0-9]{2,9}\s+gene\s+(?:deletion|del))\b",
        text,
    ):
        return "del:wholegene"

    if re.search(
        r"\b(?:(?:whole[- ]gene|entire gene|complete)\s+(?:duplication|dup)"
        r"|(?:duplication|dup)\s+of\s+(?:the\s+)?(?:whole|entire|complete)\s+gene"
        r"|[a-z][a-z0-9]{2,9}\s+gene\s+(?:duplication|dup))\b",
        text,
    ):
        return "dup:wholegene"

    return text


def normalize_variant(variant: str, gene_symbol: str = "KCNH2") -> str:
    """
    Normalize any variant notation to a comparable format.

    This is the primary normalization function - use this for deduplication
    and comparison. Normalizes to single-letter format for protein variants
    (A561V) and c. prefix format for cDNA.

    Current public normalizer; supersedes the removed utils.variant_utils module.

    Normalization rules applied (in order):
    1. Strip whitespace and common prefixes
    2. Remove trailing asterisks from DMS studies: A561V* → A561V
    3. Remove trailing annotations: R176W(het) → R176W, A561V/WT → A561V
    4. Case normalization: a561v → A561V
    5. 3-letter → 1-letter amino acid: p.Ala561Val → A561V
    6. Frameshift standardization: fs*46 → fsX, fsXNN → fsX
    7. p. prefix removal: p.R176W → R176W

    Args:
        variant: Variant in any format (p.Ala561Val, A561V, c.1682C>T, etc.)
        gene_symbol: Gene symbol for context (default: KCNH2)

    Returns:
        Normalized variant string (uppercase, consistent format)

    Examples:
        >>> normalize_variant('p.Ala561Val')
        'A561V'
        >>> normalize_variant('A561V*')
        'A561V'
        >>> normalize_variant('R176W(het)')
        'R176W'
        >>> normalize_variant('a561v')
        'A561V'
        >>> normalize_variant('c.1682C>T')
        'c.1682C>T'
        >>> normalize_variant('IVS10+1G>A')
        'c.2398+1G>A'
    """
    if not variant:
        return ""

    variant = variant.strip()

    # === RULE 1: Remove trailing asterisks (DMS study artifacts) ===
    # A561V* → A561V, p.Arg231Cys* → p.Arg231Cys
    # But preserve * when it's a stop codon: R864* should stay R864* (later normalized to R864X)
    # Pattern: if * is at the very end AFTER a letter (not a number), remove it
    if variant.endswith("*"):
        # Check if this is likely a DMS asterisk vs stop codon
        # Stop codon: ends in digit + * (R864*, Arg864*)
        # DMS artifact: ends in letter + * (A561V*, Cys*)
        if len(variant) >= 2 and variant[-2].isalpha():
            variant = variant[:-1]

    # === RULE 2: Remove trailing annotations ===
    # R176W(het) → R176W, A561V/WT → A561V, G584S(hom) → G584S
    # Remove parenthetical annotations
    variant = re.sub(r"\([^)]*\)$", "", variant)
    # Remove /WT or /wt suffix
    variant = re.sub(r"/[Ww][Tt]$", "", variant)
    # Remove other slash annotations like /+ or /-
    variant = re.sub(r"/[\+\-]$", "", variant)

    variant = variant.strip()

    # === RULE 3: Early case normalization for simple variants ===
    # Handle lowercase variants like a561v → A561V before other processing
    # This catches variants that might not match patterns otherwise
    simple_lower_match = re.match(r"^([a-z])(\d+)([a-z\*])$", variant)
    if simple_lower_match:
        variant = f"{simple_lower_match.group(1).upper()}{simple_lower_match.group(2)}{simple_lower_match.group(3).upper()}"

    # Gene-specific aliases (ClinVar spellings, exon-coordinate maps, …)
    # before any format guessing. Per-gene JSON is consulted for every gene;
    # KCNH2 still falls back to the hardcoded map inside _lookup_alias.
    canonical = _lookup_alias(variant, gene_symbol)
    if canonical:
        if canonical.startswith("c."):
            return canonical
        return canonical

    # Create normalizer for the gene
    normalizer = VariantNormalizer(gene_symbol)

    # Try to detect variant type and normalize
    v_upper = variant.upper()
    v_lower = variant.lower()

    # Handle IVS notation (splice variants) using authoritative exon_maps.json
    # for every mapped gene; falls back to normalized IVS notation when unmapped.
    ivs_match = re.match(
        r"^IVS\s*(\d+)\s*(?:(as|ds)\s*)?([\+\-])?\s*(\d+)\s*"
        r"([ACGT]\s*(?:>|->|/|→)\s*[ACGT]|(?:del|dup|ins)[ACGT0-9]*(?:ins[ACGT]+)?)$",
        variant,
        re.IGNORECASE,
    )
    if ivs_match:
        from utils.structural_alleles import ivs_to_cdna

        converted = ivs_to_cdna(variant, gene_symbol)
        if converted:
            return converted
        ivs_num, site, sign, off, change = ivs_match.groups()
        sign = sign or ("-" if (site or "").lower() == "as" else "+")
        change_norm = re.sub(r"\s+", "", change).replace("->", ">").replace("→", ">")
        if re.fullmatch(r"[ACGT]/[ACGT]", change_norm, re.IGNORECASE):
            change_norm = change_norm.replace("/", ">").upper()
        elif re.fullmatch(r"[ACGT]>[ACGT]", change_norm, re.IGNORECASE):
            change_norm = change_norm.upper()
        return f"IVS{ivs_num}{sign}{off}{change_norm}"

    # === RULE 4: Protein variant detection ===
    # Try normalize_to_single_letter first - it handles most cases now

    # Check for protein-like patterns: p.XXX, Ala123Val, A123V, frameshifts,
    # start/stop-loss, synonymous =, prefix-del/delta
    is_protein_like = (
        v_lower.startswith("p.")
        or re.match(r"^[A-Z][a-z]{2}\d+", variant, re.IGNORECASE)
        or re.match(r"^[A-Za-z]\d+[A-Za-z\*X\?=]$", variant, re.IGNORECASE)
        or re.match(r"^[A-Za-z]\d+fs", variant, re.IGNORECASE)
        or re.match(r"^[A-Za-z]\d+(stop|sp|ter)$", variant, re.IGNORECASE)
        or re.match(r"^(?:\*|Ter|Stop)\d+.*ext", variant, re.IGNORECASE)
        or re.match(r"^(?:Δ|∆|delta|del)\s*-?\s*[A-Za-z]", variant, re.IGNORECASE)
    )

    if is_protein_like:
        single = normalizer.normalize_to_single_letter(variant)
        if single:
            return single

    # cDNA variant detection
    if v_lower.startswith("c.") or re.match(r"^\d+[\+\-]?\d*[ACGT]", variant):
        cdna = normalizer.normalize_cdna(variant)
        if cdna:
            return cdna

    # Short protein format (A561V) - normalize case and stop codon
    # This is a fallback if normalize_to_single_letter didn't catch it
    m = re.match(r"^([A-Za-z])(\d+)([A-Za-z\*X])$", variant, re.IGNORECASE)
    if m:
        ref = m.group(1).upper()
        pos = m.group(2)
        alt = m.group(3).upper()
        if alt == "*":
            alt = "X"
        return f"{ref}{pos}{alt}"

    # Frameshift variants - ensure normalization
    if re.match(r"^[A-Za-z]\d+fs", variant, re.IGNORECASE):
        single = normalizer.normalize_to_single_letter(variant)
        if single:
            return single

    # Stop variants
    if re.match(r"^[A-Za-z]\d+(stop|sp|ter|\*|X)$", variant, re.IGNORECASE):
        single = normalizer.normalize_to_single_letter(variant)
        if single:
            return single

    # Deletion/insertion variants
    if re.match(r"^[A-Za-z]\d+(del|ins|dup)", variant, re.IGNORECASE):
        # Normalize to uppercase with standard suffix
        m = re.match(r"^([A-Za-z])(\d+)(del|ins|dup)(.*)$", variant, re.IGNORECASE)
        if m:
            return f"{m.group(1).upper()}{m.group(2)}{m.group(3).lower()}{m.group(4).upper()}"

    # Range duplication, including a restated residue run ("R360_Q361dupQKQR").
    # The run is redundant with the range, so both spellings must converge here
    # or the verbatim one stays disjoint from every matcher form.
    range_dup = normalize_duplication(variant)
    if range_dup and "_" in range_dup:
        return range_dup

    # Unknown format - return uppercase. A leading p./P. is presentation, not
    # identity: every matcher form is prefix-free, so keeping it would leave a
    # verbatim emission disjoint from all of them.
    if v_lower.startswith("p."):
        variant = variant[2:]
    return variant.upper()


def variants_match(v1: str, v2: str, gene_symbol: str = "KCNH2") -> bool:
    """
    Check if two variant notations refer to the same variant.

    Current public matcher for two variant notations.

    Args:
        v1: First variant notation
        v2: Second variant notation
        gene_symbol: Gene symbol for context

    Returns:
        True if variants match after normalization
    """
    norm1 = normalize_variant(v1, gene_symbol)
    norm2 = normalize_variant(v2, gene_symbol)

    if not norm1 or not norm2:
        return False

    return norm1 == norm2


def create_variant_key(variant: Dict[str, Any], gene_symbol: str = "KCNH2") -> str:
    """
    Create a normalized key for variant grouping/deduplication.

    This is the key function for aggregation - ensures variants in different
    notations (p.Arg534Cys vs R534C) are grouped together.

    Args:
        variant: Variant dict with protein_notation, cdna_notation, etc.
        gene_symbol: Gene symbol for context

    Returns:
        Normalized variant key for grouping
    """
    # Try protein notation first (most common)
    protein = variant.get("protein_notation") or variant.get("protein_change")
    if protein:
        normalized = normalize_variant(protein, gene_symbol)
        if normalized:
            return f"{gene_symbol}:{normalized}"

    # Fall back to cDNA
    cdna = variant.get("cdna_notation") or variant.get("cdna_change")
    if cdna:
        normalized = normalize_variant(cdna, gene_symbol)
        if normalized:
            return f"{gene_symbol}:{normalized}"

    # Last resort: genomic position
    genomic = variant.get("genomic_position")
    if genomic:
        return f"{gene_symbol}:{genomic.strip()}"

    # A strict source-only legacy label is a real identity. Without this,
    # every legacy-only variant in a paper shares "unknown_variant" and the
    # aggregator pools distinct mutations into one group with one
    # representative and summed counts.
    from utils.legacy_notation import normalize_legacy_notation

    legacy = normalize_legacy_notation(variant.get("legacy_notation"))
    if legacy:
        return f"{gene_symbol}:legacy:{legacy}"

    structural = structural_variant_identity(variant.get("structural_description"))
    if structural:
        return f"{gene_symbol}:{structural}"

    return f"{gene_symbol}:unknown_variant"
