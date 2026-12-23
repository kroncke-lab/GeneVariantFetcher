"""Source binding for the opt-in whole-paper reader's phenotype observations."""

from __future__ import annotations

import re
import unicodedata
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from typing import Any

from utils.variant_normalizer import AA_MAP


def _text(value: Any) -> str:
    return value.strip() if isinstance(value, str) else ""


def _plain(value: str) -> str:
    text = unicodedata.normalize("NFKC", value).casefold()
    return " ".join(text.split())


def _includes(text: str, label: str) -> bool:
    return bool(label and re.search(r"(?<!\w)" + re.escape(label) + r"(?!\w)", text))


# Restrict a quotation to one person's paragraph or one printed table row.
# Another expressly introduced patient starts a new account, even if the source
# converter put consecutive clinical histories in one paragraph.
_SUBJECT = re.compile(
    r"(?<=[.;])\s+(?=(?:the\s+)?(?:(?:first|second|third|fourth)\s+patient|"
    r"(?:patient|subject|individual|case)\s+(?:[A-Z]\d*|\d+)\b|"
    r"(?:his|her|their)\s+(?:mother|father|brother|sister|child|son|daughter))\s)",
    re.I,
)
_GROUP_LABEL = re.compile(
    r"\b(?:group|cohort|patients|siblings|brothers|family members)\b", re.I
)
_ELLIPSIS = re.compile(r"\s*(?:\[\.\.\.\]|\.\.\.|…)\s*")
_NO_CARRIER = re.compile(
    r"\b(?:non[ -]?carrier|did not (?:carry|harbo[u]?r)|negative for (?:the )?(?:variant|mutation))\b"
)
_FAMILY_LINK = re.compile(
    r"\b(?:same|familial)\b[^.;]{0,45}\b(?:mutation|variant|allele)\b"
)
_FAMILY_RELATION = re.compile(
    r"\b(?:brother|sister|mother|father|child|son|daughter|sibling)\s+of\b"
)
_PANEL_REF = re.compile(r"\bfig(?:ure)?\.?\s*(\d+)\s*[,;:]?\s*panel\s*\(?([a-z])\b")
_PANEL = re.compile(r"\bpanel\s*\(?([a-z])\b", re.I)
_ALLELE = re.compile(
    r"\b(?:p\.\(?[a-z]{1,3}\d+[a-z*]{1,3}\)?|c\.\d+[acgt]>[acgt])", re.I
)
_RELATION_WORD = (
    r"(?:mother|father|brother|sister|son|daughter|child|children|siblings?|uncle|"
    r"aunt|nephews?|nieces?|cousins?|wife|husband|spouse|twin|grandmother|"
    r"grandfather|grandson|granddaughter|grandchild|relatives?|parents?|offspring|"
    r"family|families)"
)
_PROBAND_WORDS = ("proband", "index patient", "index case", "propositus", "proposita")
_PROBAND = r"(?:proband|index (?:patient|case)|propositus|proposita)"
_PEDIGREE_SEP = r"[\s:.\-\u2010\u2011\u2013]?"
_PEDIGREE_ID = re.compile(r"([ivx]{1,5})" + _PEDIGREE_SEP + r"(\d{1,3})")
_ROLE = (
    r"(patient|control|case|subject|individual|proband|participant|carrier|donor|pt)"
)
_ROLE_HEADER = re.compile(
    r"^" + _ROLE + r"s?(?:\s*(?:no\.?|number|id|#))?[\s*\u2020\u2021\u00a7#]*$"
)
_ROLE_LABEL = re.compile(r"^" + _ROLE + r"\s*#?\s*([a-z]{0,2}\d{1,4}[a-z]?)$")
# A person is not the subject of a clause that only names them as a relative's
# reference point, a comparator, or the source of an inherited allele.
_NOT_OWNER_BEFORE = re.compile(
    r"(?:\b" + _RELATION_WORD + r"\b(?:\s*\([^()]*\))?\s+of"
    r"|\b(?:with|than|unlike|like|similar to|as in)"
    r"|\b(?:inherited|transmitted|passed)\b[^.;,]{0,25}\bfrom)"
    r"\s+(?:the\s+|a\s+|an\s+)?(?:patient\s+|case\s+|subject\s+|individual\s+)?#?$"
)
_NOT_OWNER_AFTER = re.compile(
    r"^['\u2019]s?\s+(?:[\w-]+\s+){0,2}" + _RELATION_WORD + r"\b"
)
_NON_CARRIER = re.compile(
    r"\bnon[ -]?carriers?\b"
    r"|\b(?:did|does|do)(?: not|n['\u2019]t) (?:carry|harbo[u]?r|have|inherit)\b"
    r"|\bnegative for\b[^.;]{0,60}\b(?:mutations?|variants?|deletions?)\b"
    r"|\b(?:mutations?|variants?)\b[^.;]{0,40}\b(?:was|were) (?:not (?:found|detected|identified|present)|absent|excluded)\b"
    r"|\bno (?:mutations?|variants?)\b[^.;]{0,40}\b(?:found|detected|identified)\b"
    r"|\b(?:was|were|is|are) (?:homozygous )?wild[ -]?type\b"
    r"|\bgenotype[ -]negative\b"
)
_SAME_ALLELE = re.compile(
    r"\b(?:same|familial)\s+(?:(?:heterozygous|homozygous|missense|nonsense|frameshift|"
    r"splice|pathogenic|novel|rare|point)\s+){0,2}(?:mutation|variant|allele)\b"
)
_CLAUSE = re.compile(r";|,?\s*\b(?:while|whereas|but|although|however)\b")
_NOT_A_SENTENCE_END = re.compile(
    r"(?:\b(?:fig|figs|al|vs|no|dr|ref|refs|e\.g|i\.e)|(?<![a-z0-9])[a-z])\.$"
)
_HEADING_FILLER = frozenset(
    "the a an of and proband patient case subject individual index mr mrs ms".split()
)
_NUMBER_WORDS = {
    word: n
    for n, word in enumerate(
        "zero one two three four five six seven eight nine ten eleven twelve".split()
    )
}
_COUNT = r"(\d+|" + "|".join(_NUMBER_WORDS) + r")"
_CARRIER_GROUP = re.compile(r"\b(?:carriers?|no (?:mutations?|variants?|deletions?))\b")
_ALIASES = (
    ("brugada syndrome", "brugada", "brs"),
    ("long qt syndrome", "long qt", "lqts"),
    ("catecholaminergic polymorphic ventricular tachycardia", "cpvt"),
)
_DRUG_INDUCED_LQTS_RE = re.compile(
    r"\b(?:drug[- ]induced|medication[- ]induced|acquired)\s+"
    r"(?:long\s+qt(?:\s+syndrome)?|lqts?|qt\s+prolongation|torsades?\s+de\s+pointes)\b"
    r"|\bdi[- ]?lqts\b|\ba[- ]?lqts\b",
    re.IGNORECASE,
)
_RELATIVE_OF_PROBAND_RE = re.compile(
    r"^(?P<rel>(?:maternal\s+|paternal\s+|older\s+|younger\s+|elder\s+)?"
    + _RELATION_WORD
    + r")\s+of\s+(?:the\s+)?"
    + _PROBAND
    + r"(?:\s+[ivx]{1,5}"
    + _PEDIGREE_SEP
    + r"\d{1,3})?$"
)
_PROBAND_POSSESSIVE_REL_RE = re.compile(
    r"^"
    + _PROBAND
    + r"(?:\s+[ivx]{1,5}"
    + _PEDIGREE_SEP
    + r"\d{1,3})?['\u2019]s\s+(?P<rel>(?:maternal\s+|paternal\s+|older\s+|younger\s+|elder\s+)?"
    + _RELATION_WORD
    + r")$"
)
_MULTI_PROBAND_RE = re.compile(
    r"\b(?:patient\s+2|second\s+patient|proband\s+2|family\s+2|index\s+patient\s+2|"
    r"case\s+2\b|pedigree\s+2)\b"
)


def _target_names(disease: str) -> tuple[str, ...]:
    key = _plain(disease)
    subtype = re.fullmatch(
        r"(?:lqts?\s*(?:type\s*)?|long qt syndrome (?:type )?)([1-9]\d*)", key
    )
    if subtype:
        n = subtype[1]
        return (
            f"lqt{n}",
            f"lqts{n}",
            f"lqt type {n}",
            f"lqts type {n}",
            f"long qt syndrome type {n}",
            f"long qt syndrome {n}",
        )
    for group in _ALIASES:
        if key in group:
            return group
    return (key,) if key else ()


def _target_pattern(targets):
    return r"(?<!\w)(?:" + "|".join(re.escape(t) for t in targets) + r")(?!\w)"


def _owners(label: str) -> list[str]:
    """Include the ordinal and numbered renderings of a printed patient label."""
    forms = [_plain(label)]
    ordinals = ("first", "second", "third", "fourth")
    for number, ordinal in enumerate(ordinals, start=1):
        if forms[0] in (
            f"patient {number}",
            f"{ordinal} patient",
            f"the {ordinal} patient",
        ):
            return [f"patient {number}", f"{ordinal} patient"]
    return list(dict.fromkeys(forms))


def _spans(quote: str) -> list[str]:
    return [_plain(v) for v in _ELLIPSIS.split(quote) if v.strip()]


def _number(text: str) -> int:
    return int(text) if text.isdigit() else _NUMBER_WORDS[text]


def _protein_forms(notation: str) -> list[str]:
    """One- and three-letter spellings of the same substitution or stop."""
    m = re.fullmatch(
        r"(?:p\.)?\(?([a-z]{3}|[a-z])(\d+)([a-z]{3}|[a-z]|\*)\)?", notation
    )
    if not m:
        return []
    three = {
        k.casefold(): v.casefold()
        for k, v in AA_MAP.items()
        if k.isalpha() and k != "X"
    }
    one = {v: k for k, v in three.items()}

    def both(code):
        if code in three:
            return code, three[code]
        return (one[code], code) if code in one else None

    ref = both(m[1])
    stop = m[3] in ("*", "x", "ter")
    alt = None if stop else both(m[3])
    if not ref or not (stop or alt):
        return []
    if stop:
        bodies = [f"{ref[0]}{m[2]}{a}" for a in ("x", "*")]
        bodies += [f"{ref[1]}{m[2]}{a}" for a in ("x", "*", "ter")]
    else:
        bodies = [f"{ref[0]}{m[2]}{alt[0]}", f"{ref[1]}{m[2]}{alt[1]}"]
    return [f for body in bodies for f in (f"p.{body}", f"p.({body})", body)]


def _with_equivalents(variants: list[str]) -> list[str]:
    """Add code-derived spellings; these are not model claims about identity."""
    out = list(variants)
    for v in variants:
        out += [f for f in _protein_forms(v) if f not in out]
    return list(dict.fromkeys(out))


def _form_pattern(form: str) -> str:
    """Regex for a printed name: any pedigree separator, modifiers after a possessive."""
    parts = []
    tokens = form.split(" ")
    for n, token in enumerate(tokens):
        m = _PEDIGREE_ID.fullmatch(token)
        if m:
            parts.append(re.escape(m[1]) + _PEDIGREE_SEP + re.escape(m[2]))
        else:
            parts.append(re.sub(r"['\u2019]", "['\u2019]", re.escape(token)))
        if n < len(tokens) - 1:
            possessive = bool(re.search(r"['\u2019]s$", token)) or token in (
                "her",
                "his",
                "their",
            )
            parts.append(r"(?:\s+[\w-]+){0,3}\s+" if possessive else r"\s+")
    return "".join(parts)


def _owner_spans(text: str, patterns: Sequence[str]) -> list[tuple[int, int]]:
    """Occurrences of the person as the subject, not as someone's relative."""
    out = []
    for pattern in patterns:
        for m in re.finditer(r"(?<!\w)" + pattern + r"(?!\w)", text):
            if _NOT_OWNER_BEFORE.search(text[: m.start()]) or _NOT_OWNER_AFTER.match(
                text[m.end() :]
            ):
                continue
            out.append(m.span())
    return out


def _sentence_bounds(block: str) -> list[int]:
    bounds = [0]
    for m in re.finditer(r"[.;!?]\s+", block):
        if block[m.start()] == "." and _NOT_A_SENTENCE_END.search(
            block[: m.start() + 1]
        ):
            continue
        bounds.append(m.end())
    return [*bounds, len(block)]


def _sentence(block: str, span: str) -> str:
    """The sentence or sentences of the block that the quoted span touches."""
    start = block.find(span)
    if start < 0:
        return span
    end = start + len(span)
    bounds = _sentence_bounds(block)
    left = max(b for b in bounds if b <= start)
    right = min(b for b in bounds if b >= end)
    return block[left:right]


def _clauses(text: str) -> list[str]:
    """Sentences split again at a contrast, so each clause has one subject."""
    bounds = _sentence_bounds(text)
    return [
        clause
        for left, right in zip(bounds, bounds[1:])
        for clause in _CLAUSE.split(text[left:right])
        if clause.strip()
    ]


class PacketPhenotypes:
    """Index section titles, prose paragraphs and table rows once per packet."""

    def __init__(self, source: str):
        self.blocks: list[str] = []
        self.headings: list[str] = []
        self.paragraphs: list[int] = []
        self.table_headers: dict[int, list[list[str]]] = {}
        self.panels: dict[int, str] = {}
        self.caption_intros: dict[int, str] = {}
        section = ""
        for number, paragraph in enumerate(re.split(r"\n\s*\n", source)):
            if re.match(
                r"^\s*\*{0,2}(?:Figure\s*[:.]|Figure\s*\d+\b)"
                r"(?!\s+(?:shows?|illustrates?|demonstrates?|depicts?|presents?|"
                r"summari[sz]es?|displays?|provides?|is|are|was|were|and)\b)",
                paragraph,
                re.I,
            ):
                # Keep each caption panel distinct. A sentence about panel C
                # cannot support a claim for the person referenced in panel A.
                current_panel = None
                intro = ""
                for sentence in re.split(r"(?<=[.!?])\s+(?=[A-Z])", paragraph):
                    ref = _PANEL.search(sentence)
                    if ref:
                        current_panel = ref[1].lower()
                    if current_panel is None:
                        intro += " " + sentence
                    elif (
                        self.panels.get(len(self.blocks) - 1) == current_panel
                        and self.paragraphs[-1] == number
                    ):
                        self.blocks[-1] += " " + _plain(sentence)
                    else:
                        idx = len(self.blocks)
                        self.panels[idx] = current_panel
                        self.caption_intros[idx] = _plain(intro)
                        self.blocks.append(_plain(sentence))
                        self.headings.append(section)
                        self.paragraphs.append(number)
                continue
            lines = paragraph.splitlines()
            prose: list[str] = []
            headers: list[list[str]] = []
            for line in [*lines, ""]:
                if line.startswith("#") or line.lstrip().startswith("|") or not line:
                    if prose:
                        for segment in _SUBJECT.split(" ".join(prose)):
                            self.blocks.append(_plain(segment))
                            self.headings.append(section)
                            self.paragraphs.append(number)
                        prose.clear()
                    if line.startswith("#"):
                        section = _plain(line.lstrip("# "))
                    elif line.lstrip().startswith("|"):
                        cells = _cells(line)
                        idx = len(self.blocks)
                        self.blocks.append(_plain(line))
                        self.headings.append(section)
                        self.paragraphs.append(number)
                        if (
                            not any(re.fullmatch(r"\d+(?:\s+[a-z])?", c) for c in cells)
                            and not _ALLELE.search(_plain(line))
                            and any(c.strip("-: ") for c in cells)
                        ):
                            headers.append(cells)
                        else:
                            self.table_headers[idx] = headers[:]
                else:
                    prose.append(line)

    def containing(self, span: str, indexes=None) -> list[int]:
        indexes = range(len(self.blocks)) if indexes is None else indexes
        return [i for i in indexes if span in self.blocks[i]]

    def owns_quote(self, quote: str, indexes: set[int]) -> bool:
        spans = _spans(quote)
        return bool(spans) and all(self.containing(s, indexes) for s in spans)

    def patient_panels(self, idx: int) -> set[int]:
        result = set()
        for fig, panel in _PANEL_REF.findall(self.blocks[idx]):
            candidates = [
                j
                for j, name in self.panels.items()
                if name == panel and self.headings[idx] == self.headings[j]
            ]
            candidates = [
                j
                for j in candidates
                if not re.search(r"figure\s+\d+", self.caption_intros[j])
                or re.search(rf"figure\s+{fig}\b", self.caption_intros[j])
            ]
            if len(candidates) == 1:
                result.add(candidates[0])
        return result

    def proband_id(self) -> str | None:
        """The one pedigree ID the paper prints for its proband, if unambiguous."""
        if not hasattr(self, "_proband_id"):
            pid = (
                r"(?P<gen>[ivx]{1,5})(?P<sep>"
                + _PEDIGREE_SEP
                + r")(?P<num>\d{1,3})(?!\w)"
            )
            subject = _PROBAND + r"(?!['\u2019]s)\b"
            patterns = (
                subject + r"\s*\(?\s*" + pid,  # proband (II-6) / proband II6
                subject
                + r"(?P<gap>[^.;()]{0,60}?)\(\s*"
                + pid,  # proband was a girl (III:1
                r"(?<!\w)" + pid + r"\s*[,(]\s*(?:the\s+)?" + _PROBAND + r"\b",
            )
            found = set()
            for text in [*self.blocks, *set(self.headings)]:
                for pattern in patterns:
                    for m in re.finditer(pattern, text):
                        gap = m.groupdict().get("gap") or ""
                        if re.search(r"\b(?:and|or|" + _RELATION_WORD + r")\b", gap):
                            continue
                        if m["gen"] == "v" and not m["sep"]:
                            continue  # ECG lead V1, not generation V
                        found.add(f"{m['gen']}-{m['num']}")
            self._proband_id = found.pop() if len(found) == 1 else None
        return self._proband_id

    def has_multiple_probands(self) -> bool:
        if not hasattr(self, "_has_multiple_probands"):
            self._has_multiple_probands = any(
                _MULTI_PROBAND_RE.search(text)
                for text in [*self.blocks, *set(self.headings)]
            )
        return self._has_multiple_probands

    def person_forms(self, label: str) -> list[str]:
        """Printed names for one person: the label, its parts, and a proband's ID."""
        base = _plain(label)
        forms = [base, *_owners(label)]
        nested = re.fullmatch(r"(.+?)\s*\(([^()]+)\)", base)
        if nested:
            forms += [
                part.strip()
                for part in nested.groups()
                if re.search(r"\d", part) or part.strip() in _PROBAND_WORDS
            ]
        forms = [re.sub(r"^(?:the|a|an)\s+", "", f) for f in forms]
        pid = self.proband_id()
        if pid:
            ids = {
                "-".join(m.groups()) for f in forms if (m := _PEDIGREE_ID.fullmatch(f))
            }
            if any(f in _PROBAND_WORDS for f in forms):
                forms.append(pid)
            elif pid in ids:
                forms += _PROBAND_WORDS
        # Relative of a single proband: allow both "proband's <rel>" and
        # "<rel> of proband", plus "her/his <rel>" when the paper does not
        # describe multiple numbered probands.
        rel_match = _PROBAND_POSSESSIVE_REL_RE.fullmatch(
            forms[0]
        ) or _RELATIVE_OF_PROBAND_RE.fullmatch(forms[0])
        if rel_match:
            rel = rel_match.group("rel")
            forms.extend([f"proband's {rel}", f"{rel} of proband"])
            if not self.has_multiple_probands():
                forms.extend([f"her {rel}", f"his {rel}"])
        return list(dict.fromkeys(f for f in forms if f))

    def row_view(self, idx: int, role: str, ident: str) -> str | None:
        """Cells of a table row that belong to the person in a role-ID column."""
        cells = _cells(self.blocks[idx])
        for header in reversed(self.table_headers.get(idx) or []):
            roles = {
                j: m[1]
                for j, cell in enumerate(header)
                if (m := _ROLE_HEADER.match(cell))
            }
            mine = [
                j
                for j, name in roles.items()
                if name == role and j < len(cells) and cells[j].strip("*# ") == ident
            ]
            if len(mine) != 1:
                continue
            start = mine[0] if any(j < mine[0] for j in roles) else 0
            later = [j for j in roles if j > mine[0]]
            return " | ".join(cells[start : later[0] if later else len(cells)])
        return None

    def personal_headings(self, patterns: Sequence[str]) -> set[str]:
        """Section titles that name only this person, such as 'Proband (III-3)'."""
        out = set()
        for heading in set(self.headings):
            spans = _owner_spans(heading, patterns)
            if not spans:
                continue
            rest = heading
            for start, end in sorted(spans, reverse=True):
                rest = rest[:start] + " " + rest[end:]
            words = [
                w
                for w in re.sub(r"[()\[\],:;.#]", " ", rest).split()
                if w not in _HEADING_FILLER
                and not re.fullmatch(_RELATION_WORD, w)
                and not re.fullmatch(r"\d+(?:[- ]?(?:years?|yrs?)(?:[- ]?old)?)?", w)
            ]
            if len(words) <= 1:
                out.add(heading)
        return out

    def asymptomatic_carrier_group(self, count: int) -> bool:
        """Whether the paper calls exactly this many carriers asymptomatic."""
        words = [str(count)] + [w for w, n in _NUMBER_WORDS.items() if n == count]
        pattern = (
            r"(?<!\w)(?:" + "|".join(words) + r")\s+asymptomatic\s+"
            r"(?:(?:mutation|variant|gene|genetic)\s+)?carriers\b"
        )
        return any(re.search(pattern, block) for block in self.blocks)

    def describes_unmapped_negative_case(self, variants, targets, units):
        """Flag a directly linked negative carrier history omitted by the reader."""
        for i, b in enumerate(self.blocks):
            if (
                i in units
                or i in self.panels
                or i in self.table_headers
                or not _names_variant(b, variants)
            ):
                continue
            clinical = re.search(
                r"\b(?:diagnosed with|had|showed|developed|suffered)\s+[^.;]{0,65}"
                r"\b(?:block|flutter|fibrillation|conduction disease|cardiac arrest|tachycardia)\b",
                b,
            )
            source = b + " " + self.headings[i]
            if clinical and re.search(
                _target_pattern(targets) + r"\s*(?:[−–-](?!\w)|[ -]negative\b)", source
            ):
                return True
        return False


def _cells(row: str) -> list[str]:
    return [_plain(cell) for cell in row.strip().strip("|").split("|")]


def _names_variant(text: str, variants: list[str]) -> bool:
    return any(_includes(text, variant) for variant in variants)


def _column_roles(header: list[str], targets: tuple[str, ...]) -> dict[str, int]:
    out = {}
    target = _target_pattern(targets)
    for i, cell in enumerate(header):
        if re.search(
            target + r"\s*(?:[−–-](?!\w)|[ -]negative\b)|\bnegative (?:for )?" + target,
            cell,
        ):
            out["negative"] = i
        elif re.search(
            target + r"\s*(?:\+|[ -]positive\b)|\bpositive (?:for )?" + target, cell
        ):
            out["positive"] = i
    return out


def _source_counts(packet, idx, targets):
    block = packet.blocks[idx]
    # For a nested Markdown header, the converter emits both subheaders
    # left-aligned. Bind them beneath the parent 'Number of patients' cell.
    if idx in packet.table_headers:
        data = _cells(block)
        headers = packet.table_headers[idx]
        for h, header in reversed(list(enumerate(headers))):
            roles = _column_roles(header, targets)
            if not roles:
                continue
            shift = 0
            if h and set(roles.values()) == {0, 1} and not any(header[2:]):
                parent = [
                    i
                    for i, cell in enumerate(headers[h - 1])
                    if re.fullmatch(
                        r"(?:number of |no\.? of |n )?(?:patients|carriers|individuals)",
                        cell,
                    )
                ]
                if len(parent) != 1:
                    continue
                shift = parent[0]
            counts = {}
            for role, pos in roles.items():
                if pos + shift < len(data):
                    m = re.fullmatch(r"(\d+)(?:\s+[a-z]|[*†‡])?", data[pos + shift])
                    if m:
                        counts[role] = int(m[1])
            return counts
        return {}
    counts = {}
    target = _target_pattern(targets)
    for role, sign in (
        ("positive", r"(?:[+]|[ -]positive)"),
        ("negative", r"(?:[−–-](?!\w)|[ -]negative)"),
    ):
        term = target + r"\s*" + sign
        patterns = (
            r"(?<!\w)(\d+)\s+(?:were\s+)?" + term,
            term + r"\s*[:=]?\s*(?:\(n\s*=\s*)?(\d+)\b",
        )
        for pat in patterns:
            match = re.search(pat, block)
            if match:
                counts[role] = int(match[1])
                break
    if "negative" not in counts:
        # "7 carriers who were clinically negative for CPVT"
        match = re.search(
            r"(?<!\w)" + _COUNT + r"\s+(?:[\w-]+\s+){0,2}?carriers\s+(?:who\s+)?"
            r"(?:were|are|remained)\s+(?:[\w-]+\s+){0,2}?negative for\s+" + target,
            block,
        )
        if match:
            counts["negative"] = _number(match[1])
    return counts


def _reports_no_unaffected_carrier(packet, idx, targets) -> bool:
    """'No mutation was found in unaffected family members', in a paper on the target."""
    target = _target_pattern(targets)
    return bool(
        re.search(
            r"\bno (?:mutations?|variants?|deletions?|carriers?)\b[^.;]{0,40}\b"
            r"(?:found|detected|identified|observed) in (?:the |all )?"
            r"(?:available |tested |screened )?unaffected "
            r"(?:family members|relatives|members|individuals|subjects)\b",
            packet.blocks[idx],
        )
        and any(
            re.search(target, text)
            for text in [packet.blocks[idx], *set(packet.headings)]
        )
    )


def _partition(raw, packet, variants, targets, sole=False):
    if not isinstance(raw, Mapping):
        return None
    quote, locator = _text(raw.get("quote")), _text(raw.get("locator"))
    spans = _spans(quote)
    if not locator or not spans:
        return None
    # Where the paper reports one allele of the gene, its "carriers" carry it.
    indexes = [
        idx
        for s in spans
        for idx in packet.containing(s)
        if (
            _names_variant(packet.blocks[idx], variants) and _names_variant(s, variants)
        )
        or (sole and _CARRIER_GROUP.search(s))
    ]
    if not indexes:
        return None
    named = {
        role: raw.get(role)
        for role in ("positive", "negative")
        if raw.get(role) is not None
    }
    if not named or any(type(v) is not int or v < 0 for v in named.values()):
        return None
    for i in indexes:
        counts = _source_counts(packet, i, targets)
        if (
            sole
            and named == {"negative": 0}
            and i not in packet.table_headers
            and _reports_no_unaffected_carrier(packet, i, targets)
        ):
            counts = {"negative": 0}
        if all(counts.get(role) == val for role, val in named.items()):
            allowed = {packet.blocks[i], packet.headings[i]}
            allowed.update(" | ".join(h) for h in packet.table_headers.get(i, []))
            if all(
                any(s.strip(" |") in line for line in allowed)
                or (
                    not _names_variant(s, variants)
                    and not "|" in s
                    and len(s) >= 20
                    and packet.containing(s)
                    and not re.search(r"\b\d+\s+(?:patients|carriers)", s)
                )
                for s in spans
            ):
                negative = named.get("negative")
                partition = {
                    "positive": named.get("positive"),
                    "negative": negative,
                    "quote": quote,
                    "locator": locator,
                }
                # The paper itself rules out an adjacent finding in this group.
                # Written only when true, so every other stored partition
                # keeps the four keys the reader gave.
                if sole and negative and packet.asymptomatic_carrier_group(negative):
                    partition["asymptomatic"] = True
                return partition
    return None


def _is_owner(block, names):
    for name in names:
        for match in re.finditer(r"(?<!\w)" + re.escape(name) + r"(?!\w)", block):
            prefix = block[: match.start()]
            if not re.search(r"\b(?:of|with|than|unlike)\s+(?:the\s+)?$", prefix):
                return True
    return False


def _person_units(raw, packet, variants):
    label = _text(raw.get("person_label"))
    names = _owners(label)
    quote = _text(raw.get("linkage_quote"))
    if (
        not label
        or not quote
        or _GROUP_LABEL.search(label)
        or not _text(raw.get("locator"))
    ):
        return set()
    units = {i for i, block in enumerate(packet.blocks) if _is_owner(block, names)}
    candidates = []
    for i in sorted(units):
        anchor = packet.blocks[i]
        if (
            not _names_variant(anchor, variants)
            or _NO_CARRIER.search(anchor)
            # Any tense or wording of a non-carrier statement sends the record
            # to the clause-level check, which knows whose statement it is.
            or _denies_carriage(anchor, variants)
        ):
            continue
        within = {j for j in units if packet.paragraphs[j] == packet.paragraphs[i]}
        if any(
            allele.group() not in variants
            for j in within
            for allele in _ALLELE.finditer(packet.blocks[j])
        ):
            continue
        owned = within.union(*(packet.patient_panels(j) for j in within))
        if packet.owns_quote(quote, owned) and any(
            _names_variant(s, variants) for s in _spans(quote)
        ):
            if owned not in candidates:
                candidates.append(owned)
    if candidates:
        return candidates[0] if len(candidates) == 1 else set()
    # A sibling can be explicitly described as carrying the same mutation
    # as the previous named carrier. Do not assign it from kinship alone.
    for i in units:
        b = packet.blocks[i]
        if i and _FAMILY_LINK.search(b) and _FAMILY_RELATION.search(b):
            shared = re.search(
                r"\b(?:of (?:the )?)((?:first|second|third) patient|patient [a-z0-9]+)\b",
                b,
            )
            previous = {
                j
                for j in range(max(0, i - 6), i)
                if packet.paragraphs[j] == packet.paragraphs[i] - 1
            }
            if not shared or not any(
                _is_owner(packet.blocks[j], [shared[1]])
                and _names_variant(packet.blocks[j], variants)
                for j in previous
            ):
                continue
            owned = {i} | packet.patient_panels(i)
            if any(s in b for s in _spans(quote)) and packet.owns_quote(
                quote, previous | owned
            ):
                return owned
    return set()


def _denies_carriage(
    sentence: str, own: Sequence[str], gene: str | None = None
) -> bool:
    """A clause says the allele is absent, and is not about another allele or gene."""
    target = (gene or "").casefold()
    for clause in _clauses(sentence):
        if not _NON_CARRIER.search(clause):
            continue
        if _names_variant(clause, own):
            return True
        foreign = any(
            not any(a.group() in v for v in own) for a in _ALLELE.finditer(clause)
        )
        elsewhere = re.search(r"\bother\b[^.;]{0,40}\bgenes?\b", clause) or any(
            name != target
            for name in re.findall(r"\bin (?:the )?([a-z0-9]{2,10}) gene\b", clause)
        )
        if not foreign and not elsewhere:
            return True
    return False


def _same_allele(sentence: str, gene: str | None) -> bool:
    """'The same mutation', or the target gene's mutation 'found in the proband'."""
    if _SAME_ALLELE.search(sentence):
        return True
    return bool(
        gene
        and re.search(
            r"(?<!\w)"
            + re.escape(gene.casefold())
            + r"\b[^.;]{0,25}\b(?:mutations?|variants?)\b",
            sentence,
        )
        and re.search(
            r"\b(?:same|familial|(?:found|present|identified|detected) in)\b", sentence
        )
    )


def _consequence_class(notations: Sequence[str]) -> str | None:
    """Broad protein consequence class when unambiguously encoded by notation."""
    for n in notations:
        if re.search(r"fs", n):
            return "frameshift"
        if re.search(r"(?:^|p\.)\(?[a-z]{1,3}\d+(?:ter|x|\*)\)?$", n):
            return "nonsense"
        if re.search(r"del(?:ins)?", n) and not re.search(r"fs", n):
            return "deletion"
    return None


def _unique_class_reference(text: str, unique_class: str | None) -> bool:
    if not unique_class:
        return False
    return bool(
        re.search(
            r"\b(?:the|this|that)\s+"
            + re.escape(unique_class)
            + r"\s+(?:variant|mutation|allele)\b",
            text,
        )
    )


def _general_units(
    raw,
    packet,
    naming,
    own,
    *,
    gene,
    sole,
    other_alleles,
    unique_class: str | None = None,
):
    """Link a person through a pedigree ID, a section, a table row or family prose.

    ``naming`` holds the allele's identity-verified names, ``own`` every notation
    of the row, and ``other_alleles`` the notations of sibling rows that do not
    list this person. Returns the person's blocks and, for a shared table row,
    the cells that are theirs.
    """
    label = _text(raw.get("person_label"))
    quote = _text(raw.get("linkage_quote"))
    if (
        not label
        or not quote
        or _GROUP_LABEL.search(label)
        or not _text(raw.get("locator"))
    ):
        return set(), {}
    forms = packet.person_forms(label)
    patterns = [_form_pattern(f) for f in forms]
    views: dict[int, str] = {}
    dedicated: set[int] = set()
    account: set[int] = set()

    # Prose and table rows that name the person. A paragraph that ties the same
    # label only to another allele describes someone else or another finding.
    by_paragraph = defaultdict(set)
    for i, block in enumerate(packet.blocks):
        if _owner_spans(block, patterns):
            by_paragraph[packet.paragraphs[i]].add(i)
    for indexes in by_paragraph.values():
        texts = [packet.blocks[i] for i in indexes]
        foreign = any(
            not any(a.group() in v for v in own)
            for text in texts
            for a in _ALLELE.finditer(text)
        )
        if (
            foreign
            and not any(_names_variant(text, own) for text in texts)
            and not (sole and any(_same_allele(text, gene) for text in texts))
        ):
            continue
        account |= indexes
        for i in indexes:
            account |= packet.patient_panels(i)
    personal = packet.personal_headings(patterns)
    for i, heading in enumerate(packet.headings):
        if heading in personal:
            account.add(i)
            dedicated.add(i)
    for form in forms:
        role = _ROLE_LABEL.match(form)
        for i in packet.table_headers if role else ():
            view = packet.row_view(i, role[1], role[2])
            if view:
                views[i] = view
                account.add(i)
                dedicated.add(i)
    if not account:
        return set(), {}

    spans = _spans(quote)
    located = {span: packet.containing(span) for span in spans}
    if not spans or not all(located.values()):
        return set(), {}
    # A statement in the person's own account that they lack the allele.
    for i in account - dedicated:
        for clause in _clauses(packet.blocks[i]):
            if _owner_spans(clause, patterns) and _denies_carriage(clause, own, gene):
                return set(), {}

    own_evidence = named = same = False
    for span, indexes in located.items():
        for i in indexes:
            sentence = views.get(i) or _sentence(packet.blocks[i], span)
            mine = i in account
            if _denies_carriage(sentence if mine else span, own, gene):
                continue
            names = _names_variant(sentence, naming)
            if not sole:
                # With several alleles in the paper, one clause, section or row
                # must tie this person to this allele and to no allele that the
                # reader did not also give them.
                parts = [sentence] if i in dedicated else _clauses(sentence)
                if mine and any(
                    (
                        _names_variant(part, naming)
                        or _unique_class_reference(part, unique_class)
                    )
                    and (i in dedicated or _owner_spans(part, patterns))
                    and not _names_variant(part, other_alleles)
                    for part in parts
                ):
                    return account, views
                continue
            own_evidence |= mine
            named |= names
            same |= mine and _same_allele(sentence, gene)
    if sole and own_evidence and (named or same):
        return account, views
    return set(), {}


def _detect_dilqts_quote(
    raw, packet, indexes, targets, *, single_patient: bool
) -> tuple[str, str] | None:
    """Return ``(quote, locator)`` when grounded evidence shows drug-induced/acquired LQTS."""
    if "lqts" not in targets:
        return None
    locator = _text(raw.get("locator")) or "unspecified"
    candidates: list[tuple[str, str]] = []
    for key in ("status_quote", "linkage_quote"):
        q = _text(raw.get(key))
        if q:
            candidates.append((q, locator))
    for finding in raw.get("findings") or []:
        if isinstance(finding, Mapping):
            fq = _text(finding.get("quote"))
            if fq:
                candidates.append((fq, _text(finding.get("locator")) or locator))
    for quote, loc in candidates:
        for span in _spans(quote):
            if not _DRUG_INDUCED_LQTS_RE.search(span):
                continue
            if packet.containing(span, indexes):
                return quote, loc
            if single_patient and packet.containing(span):
                return quote, loc
    return None


def _status(raw, packet, indexes, targets):
    status, quote = raw.get("target_status"), _text(raw.get("status_quote"))
    if status == "unknown":
        return "unknown", quote if packet.owns_quote(quote, indexes) else ""
    if status not in ("negative", "positive") or not quote:
        return "unknown", ""
    spans = _spans(quote)
    headings = {packet.headings[i] for i in indexes} | {
        packet.caption_intros.get(i, "") for i in indexes
    }
    if not all(
        any(s in h for h in headings) or packet.containing(s, indexes) for s in spans
    ):
        return "unknown", ""
    local = " ".join(spans)
    # Status must concern the named target, not a coincidental negative test.
    # Type 1 ECG is a recognized Brugada endpoint only in a Brugada context.
    for span in (clause for s in spans for clause in re.split(r"[.;|]|\bbut\b", s)):
        # Drug-induced / acquired LQTS does NOT count as affected for inherited
        # LQTS (December 4 curation ruling); refuse positive certification here.
        if (
            "lqts" in targets
            and status == "positive"
            and _DRUG_INDUCED_LQTS_RE.search(span)
        ):
            continue
        target_pattern = _target_pattern(targets)
        # A numbered subtype (or autosomal-recessive JLNS/JLNS1/JLNS2) is a
        # diagnosis of the syndrome. Not used for a negative: "LQT2-negative"
        # leaves other subtypes open.
        named = target_pattern
        if "lqts" in targets:
            named = (
                r"(?:"
                + target_pattern
                + r"|(?<!\w)lqts?[ -]?\d{1,2}(?!\w)"
                + r"|(?<!\w)jlns[ -]?\d?(?!\w)"
                + r"|jervell and lange[- ]nielsen syndrome)"
            )
        context = re.search(named if status == "positive" else target_pattern, span)
        if (
            "brs" in targets
            and "type 1" in span
            and ("ecg" in span or "brugada" in span)
        ):
            context = True
        # A positive sodium-channel-blocker challenge is a Brugada diagnosis.
        challenge = "brs" in targets and re.search(
            r"\b(?:ajmaline|flecainide|procainamide|pilsicainide)\b[^.;|]{0,25}"
            r"\b(?:challenge|test|provocation|infusion)\b[^.;|]{0,60}\bpositive\b",
            span,
        )
        if challenge and not re.search(r"\b(?:not|negative)\b", span):
            context = True
        if not context:
            continue
        neg_target = re.search(
            target_pattern + r"\s*(?:[−–-](?!\w)|[ -]negative\b)|"
            r"\b(?:without|negative for|no signs? of(?: any)?|no(?: evidence of)?|did not (?:have|meet criteria for))\s+(?:a |any |the )?"
            + target_pattern,
            span,
        )
        pos_target = re.search(
            named + r"\s*(?:\+|[ -]positive\b)|"
            r"\b(?:diagnosed (?:with|as(?: having)?)|positive for|met(?: the)? criteria for"
            r"|consistent with(?: the)? criteria for|typical features of(?: the)?"
            r"|confirm(?:s|ed)(?: (?:the |a )?diagnosis of)?"
            r"|developed(?: symptoms of)?|(?:is |was )?(?:the )?cause of"
            r"|exhibits?|exhibited|presents? with|presented with)\s+"
            r"(?:a |the |his |her |their )?"
            + named
            + r"|\breclassification of (?:the )?(?:clinical )?diagnosis\b[^.;|]{0,50}\bto\s+"
            + named
            + r"|\b(?:definitive|definite|confirmed)\s+"
            + named
            + r"|\b(?:exhibits?|exhibited)\b[^.;|]{0,45}\band\s+"
            + named,
            span,
        ) or (challenge and not re.search(r"\b(?:not|negative)\b", span))
        # "has an equally convincing LQTS phenotype"
        pos_target = pos_target or re.search(
            r"\b(?:has|had|have|shows?|showed|with)\s+(?:an?\s+|the\s+)?"
            r"(?:[\w-]+\s+){0,3}?" + named + r"\s+phenotype\b",
            span,
        )
        if "brs" in targets and re.search(
            r"(?:did not induce|without induction of|no induction of)\s+a type 1\b",
            span,
        ):
            neg_target = True
        if (status == "negative" and neg_target and not pos_target) or (
            status == "positive" and pos_target and not neg_target
        ):
            return status, quote
    if (
        packet.owns_quote(quote, indexes)
        and any(
            re.search(_target_pattern(targets), packet.headings[i]) for i in indexes
        )
        and re.search(r"\b(?:unaffected|affected)\b", local)
    ):
        if status == (
            "negative" if re.search(r"\bunaffected\b", local) else "positive"
        ):
            return status, quote
    return "unknown", ""


def _finding(raw, packet, indexes, views=None):
    if not isinstance(raw, Mapping):
        return None
    phenotype, quote = _text(raw.get("phenotype")), _text(raw.get("quote"))
    role, locator = raw.get("role"), _text(raw.get("locator"))
    if not phenotype or not locator or role not in ("target", "adjacent", "other"):
        return None
    spans = _spans(quote)
    if not packet.owns_quote(quote, indexes) or not any(
        _includes(s, _plain(phenotype)) for s in spans
    ):
        return None
    # A substring of a negated or relative-only clinical finding is not a
    # positive finding in this person. Inspect the source clause as well as
    # the supplied quotation, which may have omitted its own qualifier.
    for span in spans:
        p = _plain(phenotype)
        if p not in span:
            continue
        for i in packet.containing(span, indexes):
            block = packet.blocks[i]
            if views and i in views and not _includes(views[i], p):
                return None  # the finding sits in another person's cells
            pos = block.index(span) + span.index(p)
            left = re.split(r"[.;|]|\bbut\b", block[:pos])[-1]
            if re.search(
                r"\b(?:no|without|denied|negative for|absence of|family history of|mother had|father had)\s+(?:evidence of\s+|any\s+|signs? of\s+)?$",
                left,
            ):
                return None
            if re.match(
                r"\s+(?:(?:was|were|is)\s+)?(?:absent|negative|excluded|ruled out)\b",
                block[pos + len(p) :],
            ):
                return None
    timing = _text(raw.get("timing"))
    if timing and not any(_plain(timing) in s for s in spans):
        timing = ""
    assertion = "present"
    if re.search(
        r"\b(?:not|negative|without|no|absence of|absent|ruled out)\b",
        _plain(phenotype),
    ):
        assertion = "negated"
    elif re.search(
        r"\b(?:possible|possibly|borderline|uncertain|suspected|equivocal)\b",
        _plain(phenotype),
    ):
        assertion = "uncertain"
    return {
        "phenotype": phenotype,
        "quote": quote,
        "locator": locator,
        "role": role,
        "timing": timing or None,
        "assertion": assertion,
    }


def _row_notations(row: Mapping[str, Any]) -> list[str]:
    return [
        _plain(_text(s))
        for s in (
            row.get("variant"),
            row.get("source_notation"),
            row.get("protein_notation"),
            row.get("cdna_notation"),
            *(row.get("aliases") or []),
        )
        if _text(s)
    ]


def validate_context(
    row: Mapping[str, Any],
    packet: PacketPhenotypes,
    requested_target: str | None,
    *,
    gene: str | None = None,
    siblings: Sequence[Mapping[str, Any]] | None = None,
):
    """Return grounded context and named reductions, retaining supported fields.

    ``siblings`` are the reader's other allele rows for this gene and paper. An
    empty sequence means this is the only allele reported, which lets family
    prose such as "the same mutation" refer to it. ``None`` leaves that unknown.
    """
    errors = []
    raw = row.get("phenotype_context")
    if not isinstance(raw, Mapping):
        return None, errors
    disease = _text(raw.get("target_disease"))
    targets = _target_names(disease)
    if not disease or (requested_target and _plain(requested_target) not in targets):
        return None, ["target_disease_mismatch"]
    notations = _row_notations(row)
    # A model-supplied alias must occur in the same identity evidence as the
    # allele, or be the paper's stated source notation for this row.
    identity_text = _plain(_text(row.get("evidence_quote")))
    variants = [
        v
        for v in notations
        if any(_includes(identity_text, f) for f in (v, *_protein_forms(v)))
    ]
    naming = _with_equivalents(variants)
    own = _with_equivalents(notations)
    sole = siblings is not None and not siblings
    own_class = _consequence_class(own)
    sibling_classes = {
        _consequence_class(_with_equivalents(_row_notations(other)))
        for other in (siblings or [])
    }
    unique_class = (
        own_class if (own_class and own_class not in sibling_classes) else None
    )
    partition = _partition(
        raw.get("reported_partition"), packet, variants, targets, sole
    )
    if raw.get("reported_partition") is not None and partition is None:
        errors.append("unverified_reported_partition")
    people = []
    seen_units = set()
    raw_people = raw.get("people") or []
    labels = Counter(
        _owners(_text(p.get("person_label")))[-1]
        for p in raw_people
        if isinstance(p, Mapping)
    )
    # Two labels for one person, such as "proband" and that proband's pedigree
    # ID, would count the person twice.
    names = Counter(
        form
        for p in raw_people
        if isinstance(p, Mapping)
        for form in packet.person_forms(_text(p.get("person_label")))
    )

    def lists_person(other, forms):
        context = other.get("phenotype_context")
        people = context.get("people") if isinstance(context, Mapping) else None
        return any(
            isinstance(p, Mapping)
            and set(forms) & set(packet.person_forms(_text(p.get("person_label"))))
            for p in people or []
        )

    for person in raw_people:
        if not isinstance(person, Mapping):
            errors.append("invalid_person")
            continue
        label = _text(person.get("person_label"))
        forms = packet.person_forms(label)
        views: dict[int, str] = {}
        units = _person_units(person, packet, variants)
        status_q = _text(person.get("status_quote"))
        if not units or (status_q and not packet.owns_quote(status_q, units)):
            gen_units, gen_views = _general_units(
                person,
                packet,
                naming,
                own,
                gene=gene,
                sole=sole,
                other_alleles=[
                    n
                    for other in siblings or []
                    if not lists_person(other, forms)
                    for n in _with_equivalents(_row_notations(other))
                    if n not in own
                ],
                unique_class=unique_class,
            )
            if gen_units:
                units = units | gen_units
                views = gen_views
        if (
            not units
            or labels[_owners(label)[-1]] != 1
            or any(names[form] != 1 for form in forms)
        ):
            errors.append("unverified_or_duplicate_person")
            continue
        seen_units.update(units)
        status, status_quote = _status(person, packet, units, targets)
        single_patient = sole and len(raw_people) == 1
        dilqts_hit = _detect_dilqts_quote(
            person, packet, units, targets, single_patient=single_patient
        )
        if status != person.get("target_status"):
            if dilqts_hit and person.get("target_status") == "positive":
                errors.append("drug_induced_lqts_not_inherited")
            else:
                errors.append("unverified_target_status")
        findings = []
        incomplete = False
        for evidence in person.get("findings") or []:
            observation = _finding(evidence, packet, units, views)
            if observation:
                if "lqts" in targets and (
                    _DRUG_INDUCED_LQTS_RE.search(observation["phenotype"])
                    or _DRUG_INDUCED_LQTS_RE.search(observation["quote"])
                ):
                    observation = {
                        **observation,
                        "role": "adjacent",
                        "clinical_tag": "diLQTS",
                    }
                if observation not in findings:
                    findings.append(observation)
            if not observation:
                incomplete = True
                errors.append("unverified_finding")
        if dilqts_hit and not any(f.get("clinical_tag") == "diLQTS" for f in findings):
            findings.append(
                {
                    "phenotype": "drug-induced LQTS",
                    "quote": dilqts_hit[0],
                    "locator": dilqts_hit[1],
                    "role": "adjacent",
                    "timing": None,
                    "assertion": "present",
                    "clinical_tag": "diLQTS",
                }
            )
        if status == "positive":
            group = "affected"
        elif dilqts_hit:
            # Drug-induced / acquired LQTS is explicitly NOT affected for
            # inherited LQTS, and is recorded as an adjacent diLQTS phenotype.
            group = "other"
        elif person.get("target_status") == "positive":
            # The reader reported the diagnosis and the source check could not
            # confirm it. That is an open status, not a related phenotype alone.
            group = "unknown"
        elif any(
            f["role"] == "adjacent" and f["assertion"] == "present" for f in findings
        ):
            group = "other"
        elif status == "negative" and not incomplete:
            group = "unaffected"
        else:
            group = "unknown"
        record = {
            "person_label": label,
            "linkage_quote": _text(person.get("linkage_quote")),
            "target_status": status,
            "status_quote": status_quote,
            "locator": _text(person.get("locator")),
            "primary_group": group,
            "findings": findings,
        }
        if dilqts_hit:
            record["clinical_tags"] = ["diLQTS"]
        people.append(record)
    if packet.describes_unmapped_negative_case(variants, targets, seen_units):
        errors.append("unresolved_negative_case_overlap")
    return {
        "target_disease": disease,
        "reported_partition": partition,
        "people": people,
    }, errors


_PERSON_LEVEL_ERRORS = frozenset(
    {"unverified_or_duplicate_person", "unverified_target_status", "unverified_finding"}
)


def primary_unaffected_supported(count, context, errors, carriers):
    """Check a model's primary count against its grounded, non-overlapping evidence."""
    if count is None or context is None:
        return False
    partition = context["reported_partition"] or {}
    negative = partition.get("negative")
    people = context["people"]
    clean = sum(person["primary_group"] == "unaffected" for person in people)
    negative_people = sum(person["target_status"] == "negative" for person in people)
    other = any(person["primary_group"] == "other" for person in people)
    # An unverified person could be a target-negative carrier with an adjacent
    # finding, who would lower the count. That cannot happen when the paper
    # reports no negative carrier, or calls its negative carriers asymptomatic.
    closed = negative == 0 or bool(partition.get("asymptomatic"))
    if errors and not (closed and set(errors) <= _PERSON_LEVEL_ERRORS):
        return False
    if negative is not None:
        if negative_people > negative or clean > count:
            return False
        if (closed or not other) and count == negative:
            return True
        return not errors and negative_people == negative and count == clean
    # An open proband-only roster never establishes a zero. Explicitly
    # assessed negative carriers can support their count on a complete roster.
    return bool(
        clean
        and carriers == len(people)
        and all(p["primary_group"] != "unknown" for p in people)
        and count == clean
    )
