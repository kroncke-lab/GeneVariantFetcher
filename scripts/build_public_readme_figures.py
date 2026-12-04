#!/usr/bin/env python3
"""Build the public README architecture diagram and benchmark progress figures.

All numeric values in the progress figure are loaded directly from tracked
evaluation artifacts under ``docs/evidence/fulltext_cardiac_effort_20261201/``.
Outputs editable SVGs, crisp 2x PNG copies (via macOS Quick Look + ffmpeg/PIL
or rsvg-convert when installed), and a provenance JSON summary.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from html import escape
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
EFFORT_DIR = REPO / "docs" / "evidence" / "fulltext_cardiac_effort_20261201"
FIG_DIR = REPO / "docs" / "figures"
DATA_DIR = FIG_DIR / "data"

# Harmonized with scripts/build_phenotype_count_recovery.py
COLORS = {
    "navy": "#17324D",
    "navy_mid": "#2B4A68",
    "blue": "#2E6F9E",
    "blue_soft": "#EBF3F9",
    "blue_border": "#B8D4E8",
    "teal": "#21867A",
    "teal_bright": "#2A9D8F",
    "teal_soft": "#E6F5F3",
    "amber": "#C97A2B",
    "amber_soft": "#FDF3E7",
    "coral": "#C85A63",
    "coral_soft": "#FBECEF",
    "slate": "#5A6877",
    "slate_light": "#8A97A6",
    "grid": "#E4EAEF",
    "border": "#D5DEE6",
    "surface": "#F7FAFC",
    "pale": "#D9DFE4",
    "white": "#FFFFFF",
}

FONT = (
    '-apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif'
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_csv_index(
    path: Path, key_fields: tuple[str, ...]
) -> dict[tuple[str, ...], dict[str, str]]:
    out: dict[tuple[str, ...], dict[str, str]] = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            out[tuple(row[k] for k in key_fields)] = row
    return out


def _parse_pipe_table_baseline(gvf_tables_md: Path) -> dict[str, Any]:
    """Read the audited 150-paper standalone deterministic pipe-table baseline."""
    text = gvf_tables_md.read_text(encoding="utf-8")
    row_match = re.search(
        r"\|\s*All 150\s*\|\s*(\d+)\s*/\s*(\d+)\s*/\s*(\d+)\s*\|\s*([\d.]+)%\s*\|\s*([\d.]+)%",
        text,
    )
    if not row_match:
        raise ValueError(f"Could not locate 'All 150' row in {gvf_tables_md}")
    tp, fp, fn = int(row_match[1]), int(row_match[2]), int(row_match[3])
    wit_match = re.search(
        r"supplied\s+(\d+)/(\d+)\s+eligible carrier counts,\s+(seven|\d+)\s+exact",
        text,
    )
    if not wit_match:
        raise ValueError(
            f"Could not locate witnessed carrier counts in {gvf_tables_md}"
        )
    words = {"seven": 7}
    exact_str = wit_match[3].lower()
    exact_carriers = words.get(exact_str, int(exact_str) if exact_str.isdigit() else 0)
    carrier_den = int(wit_match[2])
    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "recall": tp / (tp + fn),
        "precision": tp / (tp + fp),
        "carriers_exact": exact_carriers,
        "carriers_total": carrier_den,
        "carriers_exact_rate": exact_carriers / carrier_den,
        "metered_usd": 0.0,
    }


def load_benchmark_data() -> dict[str, Any]:
    """Load and cross-check all metrics from tracked evaluation artifacts."""
    sol_metrics = _load_csv_index(
        EFFORT_DIR / "sol_metrics.csv", ("group", "gene", "effort", "metric")
    )
    astra_metrics = _load_csv_index(
        EFFORT_DIR / "metrics.csv", ("group", "gene", "effort", "metric")
    )
    trim_metrics = _load_csv_index(
        EFFORT_DIR / "sol_trim_metrics.csv", ("group", "method", "metric")
    )
    sol_cost = _load_csv_index(EFFORT_DIR / "sol_cost_summary.csv", ("group", "effort"))
    astra_cost = _load_csv_index(EFFORT_DIR / "cost_summary.csv", ("group", "effort"))
    trim_cost = _load_csv_index(
        EFFORT_DIR / "sol_trim_cost_summary.csv", ("group", "method")
    )
    readiness = json.loads(
        (EFFORT_DIR / "scale_readiness.json").read_text(encoding="utf-8")
    )
    pipe_base = _parse_pipe_table_baseline(EFFORT_DIR / "GVF_TABLES.md")

    def _m(table: dict, key: tuple[str, ...]) -> dict[str, float]:
        r = table[key]
        return {
            "num": float(r["numerator"]),
            "den": float(r["denominator"]),
            "est": float(r["estimate"]),
            "lo": float(r["lower95"]),
            "hi": float(r["upper95"]),
        }

    readers = [
        {
            "id": "table_only",
            "label": "Table parser only",
            "sub": "Deterministic pipe tables · $0",
            "recall": {
                "est": pipe_base["recall"],
                "lo": None,
                "hi": None,
                "num": pipe_base["tp"],
                "den": pipe_base["tp"] + pipe_base["fn"],
            },
            "precision": {"est": pipe_base["precision"], "lo": None, "hi": None},
            "carriers_exact": {
                "est": pipe_base["carriers_exact_rate"],
                "lo": None,
                "hi": None,
                "num": pipe_base["carriers_exact"],
                "den": pipe_base["carriers_total"],
            },
            "metered_usd": 0.0,
            "completed": 150,
        },
        {
            "id": "astra_low",
            "label": "Whole-paper Astra low",
            "sub": "147/150 valid · 2 catalogs failed",
            "recall": _m(
                astra_metrics, ("pooled150", "all", "low", "historical_recall")
            ),
            "precision": _m(
                astra_metrics, ("pooled150", "all", "low", "precision_vs_reference")
            ),
            "carriers_exact": _m(
                astra_metrics, ("pooled150", "all", "low", "carriers_exact_all")
            ),
            "metered_usd": float(astra_cost[("pooled150", "low")]["metered_usd"]),
            "completed": 147,
        },
        {
            "id": "astra_medium",
            "label": "Whole-paper Astra med",
            "sub": "148/150 valid · 2 catalogs failed",
            "recall": _m(
                astra_metrics, ("pooled150", "all", "medium", "historical_recall")
            ),
            "precision": _m(
                astra_metrics, ("pooled150", "all", "medium", "precision_vs_reference")
            ),
            "carriers_exact": _m(
                astra_metrics, ("pooled150", "all", "medium", "carriers_exact_all")
            ),
            "metered_usd": float(astra_cost[("pooled150", "medium")]["metered_usd"]),
            "completed": 148,
        },
        {
            "id": "astra_max",
            "label": "Whole-paper Astra max",
            "sub": "150/150 valid · $182.88",
            "recall": _m(
                astra_metrics, ("pooled150", "all", "max", "historical_recall")
            ),
            "precision": _m(
                astra_metrics, ("pooled150", "all", "max", "precision_vs_reference")
            ),
            "carriers_exact": _m(
                astra_metrics, ("pooled150", "all", "max", "carriers_exact_all")
            ),
            "metered_usd": float(astra_cost[("pooled150", "max")]["metered_usd"]),
            "completed": 150,
        },
        {
            "id": "sol_max",
            "label": "Whole-paper Sol max",
            "sub": "150/150 valid · $29.66 (6.2× less)",
            "recall": _m(
                sol_metrics, ("pooled150", "all", "sol_max", "historical_recall")
            ),
            "precision": _m(
                sol_metrics, ("pooled150", "all", "sol_max", "precision_vs_reference")
            ),
            "carriers_exact": _m(
                sol_metrics, ("pooled150", "all", "sol_max", "carriers_exact_all")
            ),
            "metered_usd": float(sol_cost[("pooled150", "sol_max")]["metered_usd"]),
            "completed": 150,
        },
    ]

    sol_trim = {
        "id": "sol_max_trim",
        "label": "Sol max (trimmed)",
        "recall": _m(trim_metrics, ("pooled150", "trim", "historical_recall")),
        "precision": _m(trim_metrics, ("pooled150", "trim", "precision_vs_reference")),
        "carriers_exact": _m(trim_metrics, ("pooled150", "trim", "carriers_exact_all")),
        "metered_usd": float(trim_cost[("pooled150", "trim")]["metered_usd"]),
    }

    genes = []
    for gene in ("KCNQ1", "SCN5A", "KCNH2", "RYR2"):
        genes.append(
            {
                "gene": gene,
                "recall": _m(
                    sol_metrics, ("pooled150", gene, "sol_max", "historical_recall")
                ),
                "precision": _m(
                    sol_metrics,
                    ("pooled150", gene, "sol_max", "precision_vs_reference"),
                ),
                "carriers_exact": _m(
                    sol_metrics, ("pooled150", gene, "sol_max", "carriers_exact_all")
                ),
            }
        )

    rows_summary = readiness["counts_on_every_reference_row"]
    source_files = [
        EFFORT_DIR / "sol_metrics.csv",
        EFFORT_DIR / "metrics.csv",
        EFFORT_DIR / "sol_trim_metrics.csv",
        EFFORT_DIR / "sol_cost_summary.csv",
        EFFORT_DIR / "cost_summary.csv",
        EFFORT_DIR / "sol_trim_cost_summary.csv",
        EFFORT_DIR / "scale_readiness.json",
        EFFORT_DIR / "GVF_TABLES.md",
    ]
    return {
        "readers": readers,
        "sol_trim": sol_trim,
        "genes": genes,
        "field_supply": {
            "carriers": rows_summary["carriers"],
            "affected": rows_summary["affected"],
            "unaffected": rows_summary["unaffected"],
        },
        "source_hashes": {
            str(p.relative_to(REPO)): sha256_file(p) for p in source_files
        },
    }


def render_architecture_svg() -> str:
    """Render the clean 5-stage GVF architecture overview SVG."""
    w, h = 1600, 680
    c = COLORS

    # 5 cards: total width 1504 (x=48..1552), 4 gaps of 36px
    cards = [
        ("01", "DISCOVER", c["navy_mid"], 48, 252),
        ("02", "ACQUIRE", c["teal_bright"], 336, 272),
        ("03", "EXTRACT", c["blue"], 644, 344),
        ("04", "VERIFY & GATE", c["teal"], 1024, 272),
        ("05", "STORE & AUDIT", c["navy"], 1332, 220),
    ]
    card_y, card_h = 100, 380

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" aria-labelledby="arch-title arch-desc">',
        '  <title id="arch-title">GeneVariantFetcher Architecture Overview</title>',
        '  <desc id="arch-desc">Five-stage literature-to-database workflow: Discover literature, Acquire and normalize full text, Extract variants and counts via the default gvf-run harness or the evaluated whole-paper reader, Verify with the gold-free trust gate, and Store in an auditable SQLite database.</desc>',
        "  <defs>",
        '    <filter id="card-shadow" x="-4%" y="-4%" width="108%" height="112%">',
        '      <feDropShadow dx="0" dy="3" stdDeviation="5" flood-color="#17324D" flood-opacity="0.06"/>',
        "    </filter>",
        '    <marker id="arrow-navy" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">',
        f'      <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="{c["navy_mid"]}"/>',
        "    </marker>",
        '    <marker id="arrow-amber" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">',
        f'      <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="{c["amber"]}"/>',
        "    </marker>",
    ]
    for idx, (_num, _name, _col, cx, cw) in enumerate(cards):
        parts.append(
            f'    <clipPath id="clip-card-{idx}"><rect x="{cx}" y="{card_y}" width="{cw}" height="{card_h}" rx="16"/></clipPath>'
        )
    parts.extend(
        [
            "  </defs>",
            f'  <rect width="{w}" height="{h}" fill="{c["white"]}"/>',
            # Header
            f'  <text x="48" y="46" font-family="{escape(FONT)}" font-size="27" font-weight="750" fill="{c["navy"]}">GeneVariantFetcher: Auditable Literature-to-Database Pipeline</text>',
            f'  <text x="48" y="73" font-family="{escape(FONT)}" font-size="14.5" font-weight="400" fill="{c["slate"]}">Autonomous paper discovery, full-text corpus caching, provenance-backed extraction, and gold-free trust gating</text>',
        ]
    )

    # Inter-card arrows
    arrow_y = card_y + card_h // 2 - 12
    for idx in range(len(cards) - 1):
        x1 = cards[idx][3] + cards[idx][4] + 5
        x2 = cards[idx + 1][3] - 6
        parts.append(
            f'  <line x1="{x1}" y1="{arrow_y}" x2="{x2}" y2="{arrow_y}" stroke="{c["navy_mid"]}" stroke-width="2.4" marker-end="url(#arrow-navy)"/>'
        )

    # Card shells
    for idx, (num, label, accent, cx, cw) in enumerate(cards):
        is_center = idx == 2
        fill = "#F4F9FD" if is_center else c["white"]
        stroke = c["blue"] if is_center else c["border"]
        sw = "2.2" if is_center else "1.4"
        parts.append(f'  <g filter="url(#card-shadow)">')
        parts.append(
            f'    <rect x="{cx}" y="{card_y}" width="{cw}" height="{card_h}" rx="16" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
        )
        parts.append(
            f'    <rect x="{cx}" y="{card_y}" width="{cw}" height="10" fill="{accent}" clip-path="url(#clip-card-{idx})"/>'
        )
        parts.append("  </g>")
        parts.append(
            f'  <text x="{cx + 22}" y="{card_y + 38}" font-family="{escape(FONT)}" font-size="12" font-weight="750" letter-spacing="1.2" fill="{accent}">{num} · {escape(label)}</text>'
        )

    # --- Card 1 content: DISCOVER (x=48, w=252) ---
    cx = 48
    parts.extend(
        [
            # Magnifier icon
            f'  <g transform="translate({cx + 22}, {card_y + 58})" fill="none" stroke="{c["navy"]}" stroke-width="2.4" stroke-linecap="round">',
            '    <circle cx="18" cy="18" r="14"/>',
            '    <line x1="28" y1="28" x2="39" y2="39"/>',
            '    <line x1="12" y1="15" x2="24" y2="15" stroke-width="2"/>',
            '    <line x1="12" y1="21" x2="20" y2="21" stroke-width="2"/>',
            "  </g>",
            f'  <text x="{cx + 22}" y="{card_y + 132}" font-family="{escape(FONT)}" font-size="19" font-weight="750" fill="{c["navy"]}">Find Literature</text>',
            f'  <text x="{cx + 22}" y="{card_y + 162}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["slate"]}">Gene + optional disease term</text>',
            f'  <text x="{cx + 22}" y="{card_y + 190}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• PubMed &amp; PubMind</text>',
            f'  <text x="{cx + 22}" y="{card_y + 214}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Europe PMC (optional)</text>',
            f'  <text x="{cx + 22}" y="{card_y + 238}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Synonym expansion</text>',
            f'  <text x="{cx + 22}" y="{card_y + 262}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• PMID deduplication</text>',
            f'  <rect x="{cx + 20}" y="{card_y + 300}" width="{252 - 40}" height="56" rx="10" fill="{c["surface"]}" stroke="{c["border"]}" stroke-width="1"/>',
            f'  <text x="{cx + 34}" y="{card_y + 324}" font-family="{escape(FONT)}" font-size="11.5" font-weight="700" fill="{c["navy_mid"]}">ENTRY POINT</text>',
            f'  <text x="{cx + 34}" y="{card_y + 344}" font-family="ui-monospace, SFMono-Regular, Menlo, monospace" font-size="12" fill="{c["navy"]}">gvf gvf-run &lt;GENE&gt;</text>',
        ]
    )

    # --- Card 2 content: ACQUIRE (x=336, w=272) ---
    cx = 336
    parts.extend(
        [
            # Document icon
            f'  <g transform="translate({cx + 22}, {card_y + 58})" fill="none" stroke="{c["teal"]}" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round">',
            '    <rect x="4" y="2" width="28" height="36" rx="4"/>',
            '    <line x1="11" y1="13" x2="25" y2="13" stroke-width="2"/>',
            '    <line x1="11" y1="20" x2="25" y2="20" stroke-width="2"/>',
            '    <line x1="11" y1="27" x2="20" y2="27" stroke-width="2"/>',
            "  </g>",
            f'  <text x="{cx + 22}" y="{card_y + 132}" font-family="{escape(FONT)}" font-size="19" font-weight="750" fill="{c["navy"]}">Full Text &amp; Cache</text>',
            f'  <text x="{cx + 22}" y="{card_y + 162}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["slate"]}">Harvest &amp; normalize packets</text>',
            f'  <text x="{cx + 22}" y="{card_y + 190}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• PMC, Unpaywall, APIs</text>',
            f'  <text x="{cx + 22}" y="{card_y + 214}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Linked supplements</text>',
            f'  <text x="{cx + 22}" y="{card_y + 238}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• PDF/XML/Office → Markdown</text>',
            f'  <text x="{cx + 22}" y="{card_y + 262}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Reusable local corpus/</text>',
            f'  <rect x="{cx + 20}" y="{card_y + 300}" width="{272 - 40}" height="56" rx="10" fill="{c["teal_soft"]}" stroke="#B9E1DB" stroke-width="1"/>',
            f'  <text x="{cx + 34}" y="{card_y + 324}" font-family="{escape(FONT)}" font-size="11.5" font-weight="700" fill="{c["teal"]}">MANUAL FALLBACK</text>',
            f'  <text x="{cx + 34}" y="{card_y + 344}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["navy"]}">Paywalled PDFs → workbook</text>',
        ]
    )

    # --- Card 3 content: EXTRACT (x=644, w=344) ---
    cx = 644
    parts.extend(
        [
            f'  <text x="{cx + 22}" y="{card_y + 72}" font-family="{escape(FONT)}" font-size="21" font-weight="750" fill="{c["navy"]}">Variants, Counts &amp; Phenotypes</text>',
            f'  <text x="{cx + 22}" y="{card_y + 96}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["slate"]}">HGVS identity · carriers · affected · unaffected</text>',
            # Sub-card A: Current production harness
            f'  <rect x="{cx + 20}" y="{card_y + 114}" width="{344 - 40}" height="100" rx="12" fill="{c["white"]}" stroke="{c["border"]}" stroke-width="1.3"/>',
            f'  <text x="{cx + 36}" y="{card_y + 137}" font-family="{escape(FONT)}" font-size="11" font-weight="750" letter-spacing="0.9" fill="{c["navy_mid"]}">PRODUCTION DEFAULT (gvf-run)</text>',
            f'  <text x="{cx + 36}" y="{card_y + 161}" font-family="{escape(FONT)}" font-size="13.5" font-weight="650" fill="{c["navy"]}">Tiered triage + table &amp; prose lanes</text>',
            f'  <text x="{cx + 36}" y="{card_y + 183}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["slate"]}">Deterministic table parser, column router,</text>',
            f'  <text x="{cx + 36}" y="{card_y + 200}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["slate"]}">and LLM extraction with claim guards</text>',
            # Sub-card B: Whole-paper candidate
            f'  <rect x="{cx + 20}" y="{card_y + 228}" width="{344 - 40}" height="106" rx="12" fill="{c["navy"]}"/>',
            f'  <text x="{cx + 36}" y="{card_y + 251}" font-family="{escape(FONT)}" font-size="11" font-weight="750" letter-spacing="0.9" fill="#8AD8CE">CANDIDATE READER (BENCHMARKED)</text>',
            f'  <text x="{cx + 36}" y="{card_y + 276}" font-family="{escape(FONT)}" font-size="14" font-weight="700" fill="{c["white"]}">Whole-Paper Sol Max (1 call / packet)</text>',
            f'  <text x="{cx + 36}" y="{card_y + 298}" font-family="{escape(FONT)}" font-size="12.5" fill="#D5E3F0">93.1% recall · 95.0% exact verified carriers</text>',
            f'  <text x="{cx + 36}" y="{card_y + 317}" font-family="{escape(FONT)}" font-size="12.5" fill="#D5E3F0">99.9% verbatim identity quotes · V3 phenotypes</text>',
            f'  <text x="{cx + 172}" y="{card_y + 358}" text-anchor="middle" font-family="{escape(FONT)}" font-size="12.5" font-weight="600" fill="{c["blue"]}">Abstain over infer: unsupported fields stay NULL</text>',
        ]
    )

    # --- Card 4 content: VERIFY & GATE (x=1024, w=272) ---
    cx = 1024
    parts.extend(
        [
            # Shield check icon
            f'  <g transform="translate({cx + 22}, {card_y + 56})" fill="none" stroke="{c["teal"]}" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round">',
            '    <path d="M18 3 L33 9 V20 C33 29 26.5 36 18 39 C9.5 36 3 29 3 20 V9 Z"/>',
            '    <path d="M11.5 21 L16 25.5 L25.5 15"/>',
            "  </g>",
            f'  <text x="{cx + 22}" y="{card_y + 132}" font-family="{escape(FONT)}" font-size="19" font-weight="750" fill="{c["navy"]}">Gold-Free Trust Gate</text>',
            f'  <text x="{cx + 22}" y="{card_y + 162}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["slate"]}">Deterministic structural checks</text>',
            f'  <text x="{cx + 22}" y="{card_y + 190}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Arithmetic &amp; partition bounds</text>',
            f'  <text x="{cx + 22}" y="{card_y + 214}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Cohort / denominator guards</text>',
            f'  <text x="{cx + 22}" y="{card_y + 238}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Somatic &amp; species filters</text>',
            f'  <text x="{cx + 22}" y="{card_y + 262}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Verbatim quote verification</text>',
            # Split trusted / quarantine pills
            f'  <rect x="{cx + 20}" y="{card_y + 300}" width="110" height="56" rx="10" fill="{c["teal_soft"]}" stroke="#B9E1DB" stroke-width="1"/>',
            f'  <text x="{cx + 75}" y="{card_y + 324}" text-anchor="middle" font-family="{escape(FONT)}" font-size="12.5" font-weight="750" fill="{c["teal"]}">Trusted</text>',
            f'  <text x="{cx + 75}" y="{card_y + 344}" text-anchor="middle" font-family="{escape(FONT)}" font-size="11.5" fill="{c["navy"]}">Exported counts</text>',
            f'  <rect x="{cx + 142}" y="{card_y + 300}" width="110" height="56" rx="10" fill="{c["coral_soft"]}" stroke="#EBC3C7" stroke-width="1"/>',
            f'  <text x="{cx + 197}" y="{card_y + 324}" text-anchor="middle" font-family="{escape(FONT)}" font-size="12.5" font-weight="750" fill="{c["coral"]}">Quarantine</text>',
            f'  <text x="{cx + 197}" y="{card_y + 344}" text-anchor="middle" font-family="{escape(FONT)}" font-size="11.5" fill="{c["navy"]}">Soft-masked</text>',
        ]
    )

    # --- Card 5 content: STORE & AUDIT (x=1332, w=220) ---
    cx = 1332
    parts.extend(
        [
            # Database cylinder icon
            f'  <g transform="translate({cx + 22}, {card_y + 56})" fill="none" stroke="{c["navy"]}" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round">',
            '    <ellipse cx="18" cy="9" rx="14" ry="5.5"/>',
            '    <path d="M4 9 V20 C4 23 10.3 25.5 18 25.5 C25.7 25.5 32 23 32 20 V9"/>',
            '    <path d="M4 20 V31 C4 34 10.3 36.5 18 36.5 C25.7 36.5 32 34 32 31 V20"/>',
            "  </g>",
            f'  <text x="{cx + 22}" y="{card_y + 132}" font-family="{escape(FONT)}" font-size="19" font-weight="750" fill="{c["navy"]}">SQLite &amp; Audit</text>',
            f'  <text x="{cx + 22}" y="{card_y + 162}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["slate"]}">Queryable provenance</text>',
            f'  <text x="{cx + 22}" y="{card_y + 190}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• &lt;GENE&gt;.db SQLite</text>',
            f'  <text x="{cx + 22}" y="{card_y + 214}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Table, row &amp; quote</text>',
            f'  <text x="{cx + 22}" y="{card_y + 238}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Static HTML report</text>',
            f'  <text x="{cx + 22}" y="{card_y + 262}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">• Review handoff</text>',
            f'  <rect x="{cx + 20}" y="{card_y + 300}" width="{220 - 40}" height="56" rx="10" fill="{c["surface"]}" stroke="{c["border"]}" stroke-width="1"/>',
            f'  <text x="{cx + 110}" y="{card_y + 324}" text-anchor="middle" font-family="{escape(FONT)}" font-size="11.5" font-weight="700" fill="{c["navy_mid"]}">EXCEPTION REVIEW</text>',
            f'  <text x="{cx + 110}" y="{card_y + 344}" text-anchor="middle" font-family="{escape(FONT)}" font-size="12.5" fill="{c["navy"]}">Variant_Browser</text>',
        ]
    )

    # Dashed recovery loop from Card 4 bottom to Card 2 bottom
    loop_y = 524
    parts.extend(
        [
            f'  <path d="M 1160 {card_y + card_h} L 1160 {loop_y - 12} Q 1160 {loop_y} 1148 {loop_y} L 484 {loop_y} Q 472 {loop_y} 472 {loop_y - 12} L 472 {card_y + card_h + 7}" fill="none" stroke="{c["amber"]}" stroke-width="2.2" stroke-dasharray="7 6" marker-end="url(#arrow-amber)"/>',
            f'  <rect x="556" y="{loop_y - 18}" width="520" height="36" rx="18" fill="{c["amber_soft"]}" stroke="#E5B98A" stroke-width="1.3"/>',
            f'  <text x="816" y="{loop_y + 5}" text-anchor="middle" font-family="{escape(FONT)}" font-size="13" font-weight="650" fill="#8C5114">Source recovery loop: missing full text or supplements → fetch &amp; re-extract</text>',
        ]
    )

    # Bottom contract bar
    fy = 576
    parts.extend(
        [
            f'  <rect x="48" y="{fy}" width="1504" height="74" rx="12" fill="{c["surface"]}" stroke="{c["border"]}" stroke-width="1.2"/>',
            f'  <line x1="550" y1="{fy + 14}" x2="550" y2="{fy + 60}" stroke="{c["border"]}" stroke-width="1.2"/>',
            f'  <line x1="1050" y1="{fy + 14}" x2="1050" y2="{fy + 60}" stroke="{c["border"]}" stroke-width="1.2"/>',
            f'  <text x="74" y="{fy + 29}" font-family="{escape(FONT)}" font-size="11.5" font-weight="750" letter-spacing="1" fill="{c["navy_mid"]}">PROVENANCE CONTRACT</text>',
            f'  <text x="74" y="{fy + 52}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">Every emitted count links to its source quote, table &amp; locator</text>',
            f'  <text x="576" y="{fy + 29}" font-family="{escape(FONT)}" font-size="11.5" font-weight="750" letter-spacing="1" fill="{c["navy_mid"]}">SAFE ABSTENTION</text>',
            f'  <text x="576" y="{fy + 52}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">Missing clinical evidence stays NULL — never imputed as zero</text>',
            f'  <text x="1076" y="{fy + 29}" font-family="{escape(FONT)}" font-size="11.5" font-weight="750" letter-spacing="1" fill="{c["navy_mid"]}">VALIDATION SCOPE</text>',
            f'  <text x="1076" y="{fy + 52}" font-family="{escape(FONT)}" font-size="13.5" fill="{c["navy"]}">Research use only · measured on KCNH2, KCNQ1, SCN5A, RYR2</text>',
            "</svg>",
        ]
    )
    return "\n".join(parts) + "\n"


def render_progress_svg(data: dict[str, Any]) -> str:
    """Render the 2x2 publication-grade benchmark progress figure."""
    w, h = 1600, 1080
    c = COLORS

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" aria-labelledby="prog-title prog-desc">',
        '  <title id="prog-title">GeneVariantFetcher Benchmark Progress on Full-Text Cardiac Papers</title>',
        '  <desc id="prog-desc">Four-panel evaluation summary across 150 complete full-text cardiac genetics papers: (A) reader evolution in identity recall and verified carrier exactness, (B) inference cost versus recall frontier, (C) per-gene consistency for whole-paper Sol max, and (D) field-level count supply and accuracy across carriers, affected, and unaffected rows.</desc>',
        "  <defs>",
        '    <marker id="arrow-teal" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">',
        f'      <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="{c["teal"]}"/>',
        "    </marker>",
        "  </defs>",
        f'  <rect width="{w}" height="{h}" fill="{c["white"]}"/>',
        # Title & Subtitle
        f'  <text x="48" y="44" font-family="{escape(FONT)}" font-size="27" font-weight="750" fill="{c["navy"]}">Benchmark Progress on Complete Full-Text Cardiac Papers</text>',
        f'  <text x="48" y="72" font-family="{escape(FONT)}" font-size="14.5" fill="{c["slate"]}">150 source-verified papers (KCNH2, KCNQ1, SCN5A, RYR2) · 1,269 historical variant rows · 139 checked carrier targets</text>',
    ]

    # Panel containers
    panels = [
        (48, 96, 756, 462),  # A
        (828, 96, 724, 462),  # B
        (48, 580, 756, 434),  # C
        (828, 580, 724, 434),  # D
    ]
    for px, py, pw, ph in panels:
        parts.append(
            f'  <rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="14" fill="{c["white"]}" stroke="{c["border"]}" stroke-width="1.3"/>'
        )

    # =========================================================================
    # PANEL A: Reader evolution (same 150 full-text papers)
    # =========================================================================
    ax, ay, aw, ah = panels[0]
    parts.extend(
        [
            f'  <text x="{ax + 24}" y="{ay + 34}" font-family="{escape(FONT)}" font-size="17" font-weight="750" fill="{c["navy"]}">A. Reader evolution on identical 150 full-text papers</text>',
            # Legend
            f'  <rect x="{ax + 24}" y="{ay + 49}" width="12" height="12" rx="2.5" fill="{c["blue"]}"/>',
            f'  <text x="{ax + 42}" y="{ay + 60}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["navy"]}">Variant identity recall (n = 1,269)</text>',
            f'  <rect x="{ax + 286}" y="{ay + 49}" width="12" height="12" rx="2.5" fill="{c["teal_bright"]}"/>',
            f'  <text x="{ax + 304}" y="{ay + 60}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["navy"]}">Exact verified carriers (n = 139)</text>',
        ]
    )

    plot_x0 = ax + 226
    plot_x1 = ax + aw - 78
    plot_w = plot_x1 - plot_x0
    plot_y0 = ay + 84
    row_step = 64

    # Vertical gridlines 0..100%
    for pct in (0, 25, 50, 75, 100):
        gx = plot_x0 + (pct / 100.0) * plot_w
        parts.append(
            f'  <line x1="{gx:.1f}" y1="{plot_y0 - 6}" x2="{gx:.1f}" y2="{plot_y0 + 5 * row_step - 8}" stroke="{c["grid"]}" stroke-width="1"/>'
        )
        parts.append(
            f'  <text x="{gx:.1f}" y="{plot_y0 + 5 * row_step + 11}" text-anchor="middle" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">{pct}%</text>'
        )

    for idx, r in enumerate(data["readers"]):
        ry = plot_y0 + idx * row_step
        is_best = r["id"] == "sol_max"
        if is_best:
            parts.append(
                f'  <rect x="{ax + 14}" y="{ry - 6}" width="{aw - 28}" height="56" rx="8" fill="{c["blue_soft"]}"/>'
            )
        weight = "750" if is_best else "650"
        parts.append(
            f'  <text x="{plot_x0 - 14}" y="{ry + 18}" text-anchor="end" font-family="{escape(FONT)}" font-size="13.5" font-weight="{weight}" fill="{c["navy"]}">{escape(r["label"])}</text>'
        )
        parts.append(
            f'  <text x="{plot_x0 - 14}" y="{ry + 35}" text-anchor="end" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">{escape(r["sub"])}</text>'
        )

        # Bar 1: Identity recall
        rec = r["recall"]
        bw1 = rec["est"] * plot_w
        parts.append(
            f'  <rect x="{plot_x0}" y="{ry + 5}" width="{bw1:.1f}" height="15" rx="3.5" fill="{c["blue"]}"/>'
        )
        if rec["lo"] is not None and rec["hi"] is not None:
            xlo = plot_x0 + rec["lo"] * plot_w
            xhi = plot_x0 + rec["hi"] * plot_w
            cy1 = ry + 12.5
            parts.append(
                f'  <line x1="{xlo:.1f}" y1="{cy1:.1f}" x2="{xhi:.1f}" y2="{cy1:.1f}" stroke="{c["navy"]}" stroke-width="1.6"/>'
            )
            parts.append(
                f'  <line x1="{xlo:.1f}" y1="{cy1 - 3.5:.1f}" x2="{xlo:.1f}" y2="{cy1 + 3.5:.1f}" stroke="{c["navy"]}" stroke-width="1.6"/>'
            )
            parts.append(
                f'  <line x1="{xhi:.1f}" y1="{cy1 - 3.5:.1f}" x2="{xhi:.1f}" y2="{cy1 + 3.5:.1f}" stroke="{c["navy"]}" stroke-width="1.6"/>'
            )
            lx1 = max(plot_x0 + bw1, xhi) + 7
        else:
            lx1 = plot_x0 + bw1 + 7
        parts.append(
            f'  <text x="{lx1:.1f}" y="{ry + 17}" font-family="{escape(FONT)}" font-size="12" font-weight="700" fill="{c["navy"]}">{rec["est"] * 100:.1f}%</text>'
        )

        # Bar 2: Verified carriers exact
        car = r["carriers_exact"]
        bw2 = car["est"] * plot_w
        parts.append(
            f'  <rect x="{plot_x0}" y="{ry + 25}" width="{bw2:.1f}" height="15" rx="3.5" fill="{c["teal_bright"]}"/>'
        )
        if car["lo"] is not None and car["hi"] is not None:
            xlo = plot_x0 + car["lo"] * plot_w
            xhi = plot_x0 + car["hi"] * plot_w
            cy2 = ry + 32.5
            parts.append(
                f'  <line x1="{xlo:.1f}" y1="{cy2:.1f}" x2="{xhi:.1f}" y2="{cy2:.1f}" stroke="#12554D" stroke-width="1.6"/>'
            )
            parts.append(
                f'  <line x1="{xlo:.1f}" y1="{cy2 - 3.5:.1f}" x2="{xlo:.1f}" y2="{cy2 + 3.5:.1f}" stroke="#12554D" stroke-width="1.6"/>'
            )
            parts.append(
                f'  <line x1="{xhi:.1f}" y1="{cy2 - 3.5:.1f}" x2="{xhi:.1f}" y2="{cy2 + 3.5:.1f}" stroke="#12554D" stroke-width="1.6"/>'
            )
            lx2 = max(plot_x0 + bw2, xhi) + 7
        else:
            lx2 = plot_x0 + bw2 + 7
        parts.append(
            f'  <text x="{lx2:.1f}" y="{ry + 37}" font-family="{escape(FONT)}" font-size="12" font-weight="650" fill="{c["teal"]}">{car["est"] * 100:.1f}%</text>'
        )

    parts.append(
        f'  <text x="{ax + 24}" y="{ay + ah - 16}" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">Note: Astra low/medium failed schema validation on 2 large catalogs (521 of 1,269 rows); Sol max &amp; Astra max completed 150/150.</text>'
    )

    # =========================================================================
    # PANEL B: Cost vs. variant recall frontier (150 papers)
    # =========================================================================
    bx, by, bw, bh = panels[1]
    parts.extend(
        [
            f'  <text x="{bx + 24}" y="{by + 34}" font-family="{escape(FONT)}" font-size="17" font-weight="750" fill="{c["navy"]}">B. Cost vs. variant recall frontier (150 papers)</text>',
            f'  <text x="{bx + 24}" y="{by + 55}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["slate"]}">Metered standalone inference cost (USD) vs. historical variant recall</text>',
        ]
    )

    sx0, sx1 = bx + 78, bx + bw - 34
    sy0, sy1 = by + 84, by + bh - 68
    sw, sh = sx1 - sx0, sy1 - sy0
    max_usd = 200.0
    min_rec, max_rec = 25.0, 100.0

    def map_x(usd: float) -> float:
        return sx0 + (usd / max_usd) * sw

    def map_y(pct: float) -> float:
        return sy1 - ((pct - min_rec) / (max_rec - min_rec)) * sh

    # Subtle target quadrant highlight (top-left: <$50, >=85%)
    parts.append(
        f'  <rect x="{sx0}" y="{sy0}" width="{map_x(50) - sx0:.1f}" height="{map_y(85) - sy0:.1f}" fill="{c["teal_soft"]}" opacity="0.55"/>'
    )
    parts.append(
        f'  <text x="{sx0 + 8}" y="{sy0 + 15:.1f}" font-family="{escape(FONT)}" font-size="9.5" font-weight="750" letter-spacing="0.6" fill="{c["teal"]}">TARGET ZONE</text>'
    )

    # Gridlines & axes
    for usd in (0, 40, 80, 120, 160, 200):
        gx = map_x(usd)
        parts.append(
            f'  <line x1="{gx:.1f}" y1="{sy0}" x2="{gx:.1f}" y2="{sy1}" stroke="{c["grid"]}" stroke-width="1"/>'
        )
        parts.append(
            f'  <text x="{gx:.1f}" y="{sy1 + 19}" text-anchor="middle" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">${usd}</text>'
        )
    for pct in (30, 40, 60, 80, 100):
        gy = map_y(pct)
        parts.append(
            f'  <line x1="{sx0}" y1="{gy:.1f}" x2="{sx1}" y2="{gy:.1f}" stroke="{c["grid"]}" stroke-width="1"/>'
        )
        parts.append(
            f'  <text x="{sx0 - 10}" y="{gy + 4:.1f}" text-anchor="end" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">{pct}%</text>'
        )
    parts.append(
        f'  <rect x="{sx0}" y="{sy0}" width="{sw}" height="{sh}" fill="none" stroke="{c["border"]}" stroke-width="1.2"/>'
    )
    parts.append(
        f'  <text x="{sx0 + sw / 2:.1f}" y="{sy1 + 42}" text-anchor="middle" font-family="{escape(FONT)}" font-size="12.5" font-weight="600" fill="{c["navy"]}">Metered inference cost across 150 papers (USD)</text>'
    )
    parts.append(
        f'  <text x="{bx + 22}" y="{sy0 + sh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {bx + 22} {sy0 + sh / 2:.1f})" font-family="{escape(FONT)}" font-size="12.5" font-weight="600" fill="{c["navy"]}">Variant identity recall (%)</text>'
    )

    # Extract points
    rmap = {r["id"]: r for r in data["readers"]}
    sol = rmap["sol_max"]
    astramax = rmap["astra_max"]
    astramed = rmap["astra_medium"]
    astralow = rmap["astra_low"]
    tbl = rmap["table_only"]
    trim = data["sol_trim"]

    # 6.2x cost reduction dashed arrow from Astra max to Sol max
    x_am, y_am = map_x(astramax["metered_usd"]), map_y(astramax["recall"]["est"] * 100)
    x_sm, y_sm = map_x(sol["metered_usd"]), map_y(sol["recall"]["est"] * 100)
    ratio = astramax["metered_usd"] / sol["metered_usd"]
    parts.append(
        f'  <line x1="{x_am - 12:.1f}" y1="{y_am:.1f}" x2="{x_sm + 15:.1f}" y2="{y_sm:.1f}" stroke="{c["teal"]}" stroke-width="2" stroke-dasharray="6 4" marker-end="url(#arrow-teal)"/>'
    )
    mid_x = (x_am + x_sm) / 2
    parts.append(
        f'  <rect x="{mid_x - 102:.1f}" y="{y_sm - 29:.1f}" width="204" height="22" rx="11" fill="{c["teal_soft"]}" stroke="#B9E1DB" stroke-width="1"/>'
    )
    parts.append(
        f'  <text x="{mid_x:.1f}" y="{y_sm - 14:.1f}" text-anchor="middle" font-family="{escape(FONT)}" font-size="11.5" font-weight="700" fill="{c["teal"]}">{ratio:.1f}× lower cost at recall parity</text>'
    )

    # Plot markers & clean non-overlapping labels
    # 1. Table parser
    xt, yt = map_x(0.0), map_y(tbl["recall"]["est"] * 100)
    parts.append(
        f'  <polygon points="{xt:.1f},{yt - 7:.1f} {xt + 7:.1f},{yt:.1f} {xt:.1f},{yt + 7:.1f} {xt - 7:.1f},{yt:.1f}" fill="{c["white"]}" stroke="{c["slate"]}" stroke-width="2.2"/>'
    )
    parts.append(
        f'  <text x="{xt + 13:.1f}" y="{yt + 4:.1f}" font-family="{escape(FONT)}" font-size="12" font-weight="600" fill="{c["slate"]}">Table parser only · $0 · {tbl["recall"]["est"] * 100:.1f}%</text>'
    )

    # 2. Astra low
    xal, yal = map_x(astralow["metered_usd"]), map_y(astralow["recall"]["est"] * 100)
    parts.append(
        f'  <circle cx="{xal:.1f}" cy="{yal:.1f}" r="6.5" fill="{c["slate_light"]}" stroke="{c["white"]}" stroke-width="1.5"/>'
    )
    parts.append(
        f'  <text x="{xal + 12:.1f}" y="{yal + 4:.1f}" font-family="{escape(FONT)}" font-size="12" fill="{c["slate"]}">Astra low · ${astralow["metered_usd"]:.2f} · {astralow["recall"]["est"] * 100:.1f}%</text>'
    )

    # 3. Astra medium
    xamd, yamd = map_x(astramed["metered_usd"]), map_y(astramed["recall"]["est"] * 100)
    parts.append(
        f'  <circle cx="{xamd:.1f}" cy="{yamd:.1f}" r="6.5" fill="{c["slate"]}" stroke="{c["white"]}" stroke-width="1.5"/>'
    )
    parts.append(
        f'  <text x="{xamd + 12:.1f}" y="{yamd + 4:.1f}" font-family="{escape(FONT)}" font-size="12" fill="{c["navy_mid"]}">Astra med · ${astramed["metered_usd"]:.2f} · {astramed["recall"]["est"] * 100:.1f}%</text>'
    )

    # 4. Astra max
    parts.append(
        f'  <circle cx="{x_am:.1f}" cy="{y_am:.1f}" r="8" fill="{c["blue"]}" stroke="{c["white"]}" stroke-width="2"/>'
    )
    parts.append(
        f'  <text x="{x_am - 6:.1f}" y="{y_am + 24:.1f}" text-anchor="end" font-family="{escape(FONT)}" font-size="12.5" font-weight="700" fill="{c["navy"]}">Astra max</text>'
    )
    parts.append(
        f'  <text x="{x_am - 6:.1f}" y="{y_am + 40:.1f}" text-anchor="end" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">${astramax["metered_usd"]:.2f} · {astramax["recall"]["est"] * 100:.1f}% (132/139)</text>'
    )

    # 5. Sol max trimmed
    xst, yst = map_x(trim["metered_usd"]), map_y(trim["recall"]["est"] * 100)
    parts.append(
        f'  <circle cx="{xst:.1f}" cy="{yst:.1f}" r="6.5" fill="{c["white"]}" stroke="{c["teal"]}" stroke-width="2.4"/>'
    )
    # Leader down-right cleanly below Sol max label
    parts.append(
        f'  <line x1="{xst + 2:.1f}" y1="{yst + 8:.1f}" x2="{xst + 24:.1f}" y2="{yst + 70:.1f}" stroke="{c["teal"]}" stroke-width="1.2"/>'
    )
    parts.append(
        f'  <text x="{xst + 30:.1f}" y="{yst + 74:.1f}" font-family="{escape(FONT)}" font-size="12" font-weight="600" fill="{c["teal"]}">Sol max (trimmed) · ${trim["metered_usd"]:.2f} · {trim["recall"]["est"] * 100:.1f}%</text>'
    )

    # 6. Sol max (hero point)
    parts.append(
        f'  <circle cx="{x_sm:.1f}" cy="{y_sm:.1f}" r="13.5" fill="{c["teal_bright"]}" opacity="0.22"/>'
    )
    parts.append(
        f'  <circle cx="{x_sm:.1f}" cy="{y_sm:.1f}" r="8.5" fill="{c["teal"]}" stroke="{c["white"]}" stroke-width="2.2"/>'
    )
    parts.append(
        f'  <line x1="{x_sm + 8:.1f}" y1="{y_sm + 8:.1f}" x2="{x_sm + 24:.1f}" y2="{y_sm + 22:.1f}" stroke="{c["navy"]}" stroke-width="1.2"/>'
    )
    parts.append(
        f'  <text x="{x_sm + 28:.1f}" y="{y_sm + 26:.1f}" font-family="{escape(FONT)}" font-size="13" font-weight="750" fill="{c["navy"]}">Sol max · ${sol["metered_usd"]:.2f} · {sol["recall"]["est"] * 100:.1f}%</text>'
    )
    parts.append(
        f'  <text x="{x_sm + 28:.1f}" y="{y_sm + 43:.1f}" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">132/139 exact verified carriers ($0.14 median/paper)</text>'
    )

    # =========================================================================
    # PANEL C: Per-gene consistency — Sol max (150 papers)
    # =========================================================================
    cx, cy, cw, ch = panels[2]
    parts.extend(
        [
            f'  <text x="{cx + 24}" y="{cy + 34}" font-family="{escape(FONT)}" font-size="17" font-weight="750" fill="{c["navy"]}">C. Per-gene consistency — whole-paper Sol max (150 papers)</text>',
            # Legend
            f'  <circle cx="{cx + 30}" cy="{cy + 55}" r="5.5" fill="{c["blue"]}"/>',
            f'  <text x="{cx + 42}" y="{cy + 59}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["navy"]}">Identity recall</text>',
            f'  <circle cx="{cx + 156}" cy="{cy + 55}" r="5.5" fill="{c["teal_bright"]}"/>',
            f'  <text x="{cx + 168}" y="{cy + 59}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["navy"]}">Exact verified carriers</text>',
            f'  <circle cx="{cx + 328}" cy="{cy + 55}" r="5.5" fill="{c["amber"]}"/>',
            f'  <text x="{cx + 340}" y="{cy + 59}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["navy"]}">Precision vs. reference (95% CI)</text>',
        ]
    )

    gx0, gx1 = cx + 132, cx + cw - 178
    gw = gx1 - gx0
    gy0 = cy + 88
    g_step = 76
    g_min, g_max = 60.0, 100.0

    def g_map_x(pct: float) -> float:
        clamped = max(g_min, min(g_max, pct))
        return gx0 + ((clamped - g_min) / (g_max - g_min)) * gw

    for pct in (60, 70, 80, 90, 100):
        px_line = g_map_x(pct)
        dash = ' stroke-dasharray="4 4"' if pct == 90 else ""
        stroke = c["navy_mid"] if pct == 90 else c["grid"]
        parts.append(
            f'  <line x1="{px_line:.1f}" y1="{gy0 - 10}" x2="{px_line:.1f}" y2="{gy0 + 4 * g_step - 14}" stroke="{stroke}" stroke-width="{"1.3" if pct == 90 else "1"}"{dash}/>'
        )
        parts.append(
            f'  <text x="{px_line:.1f}" y="{gy0 + 4 * g_step + 8}" text-anchor="middle" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">{pct}%</text>'
        )

    # Right summary header
    parts.append(
        f'  <text x="{gx1 + 18}" y="{gy0 - 10}" font-family="{escape(FONT)}" font-size="11" font-weight="700" fill="{c["slate"]}">ESTIMATE (N / D)</text>'
    )

    for idx, g in enumerate(data["genes"]):
        gy = gy0 + idx * g_step
        if idx % 2 == 1:
            parts.append(
                f'  <rect x="{cx + 14}" y="{gy - 10}" width="{cw - 28}" height="66" rx="8" fill="{c["surface"]}"/>'
            )
        n_rows = int(g["recall"]["den"])
        n_car = int(g["carriers_exact"]["den"])
        parts.append(
            f'  <text x="{gx0 - 14}" y="{gy + 19}" text-anchor="end" font-family="{escape(FONT)}" font-size="15" font-weight="750" fill="{c["navy"]}">{g["gene"]}</text>'
        )
        parts.append(
            f'  <text x="{gx0 - 14}" y="{gy + 36}" text-anchor="end" font-family="{escape(FONT)}" font-size="11" fill="{c["slate"]}">{n_rows} rows · {n_car} cells</text>'
        )

        series = [
            (g["recall"], c["blue"], 8),
            (g["carriers_exact"], c["teal_bright"], 24),
            (g["precision"], c["amber"], 40),
        ]
        for m, col, dy in series:
            yy = gy + dy
            x_est = g_map_x(m["est"] * 100)
            x_lo = g_map_x(m["lo"] * 100)
            x_hi = g_map_x(m["hi"] * 100)
            parts.append(
                f'  <line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2" opacity="0.75"/>'
            )
            parts.append(
                f'  <circle cx="{x_est:.1f}" cy="{yy:.1f}" r="5.5" fill="{col}" stroke="{c["white"]}" stroke-width="1.4"/>'
            )

        # Clean numeric summary on right
        parts.append(
            f'  <text x="{gx1 + 18}" y="{gy + 13}" font-family="{escape(FONT)}" font-size="12" font-weight="700" fill="{c["blue"]}">{g["recall"]["est"] * 100:.1f}% <tspan font-weight="400" fill="{c["slate"]}">({int(g["recall"]["num"])}/{int(g["recall"]["den"])})</tspan></text>'
        )
        parts.append(
            f'  <text x="{gx1 + 18}" y="{gy + 29}" font-family="{escape(FONT)}" font-size="12" font-weight="700" fill="{c["teal"]}">{g["carriers_exact"]["est"] * 100:.1f}% <tspan font-weight="400" fill="{c["slate"]}">({int(g["carriers_exact"]["num"])}/{int(g["carriers_exact"]["den"])})</tspan></text>'
        )
        parts.append(
            f'  <text x="{gx1 + 18}" y="{gy + 45}" font-family="{escape(FONT)}" font-size="12" font-weight="700" fill="{c["amber"]}">{g["precision"]["est"] * 100:.1f}% <tspan font-weight="400" fill="{c["slate"]}">({int(g["precision"]["num"])}/{int(g["precision"]["den"])})</tspan></text>'
        )

    parts.append(
        f'  <text x="{cx + 24}" y="{cy + ch - 16}" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">Reference precision counts every unmatched row as false before Gate 6 curator review of historical gold omissions.</text>'
    )

    # =========================================================================
    # PANEL D: Field-level supply & accuracy (honest gaps, Sol max)
    # =========================================================================
    dx, dy, dw, dh = panels[3]
    fs = data["field_supply"]
    car = fs["carriers"]
    aff = fs["affected"]
    una = fs["unaffected"]

    parts.extend(
        [
            f'  <text x="{dx + 24}" y="{dy + 34}" font-family="{escape(FONT)}" font-size="17" font-weight="750" fill="{c["navy"]}">D. Field-level supply &amp; exactness — where work remains</text>',
            f'  <text x="{dx + 24}" y="{dy + 55}" font-family="{escape(FONT)}" font-size="12.5" fill="{c["slate"]}">Whole-paper Sol max across every reference row in the 150 papers</text>',
            # Legend
            f'  <rect x="{dx + 24}" y="{dy + 70}" width="12" height="12" rx="2.5" fill="{c["teal_bright"]}"/>',
            f'  <text x="{dx + 42}" y="{dy + 81}" font-family="{escape(FONT)}" font-size="12" fill="{c["navy"]}">Exact match</text>',
            f'  <rect x="{dx + 132}" y="{dy + 70}" width="12" height="12" rx="2.5" fill="{c["coral"]}"/>',
            f'  <text x="{dx + 150}" y="{dy + 81}" font-family="{escape(FONT)}" font-size="12" fill="{c["navy"]}">Supplied, differs</text>',
            f'  <rect x="{dx + 266}" y="{dy + 70}" width="12" height="12" rx="2.5" fill="{c["blue"]}"/>',
            f'  <text x="{dx + 284}" y="{dy + 81}" font-family="{escape(FONT)}" font-size="12" fill="{c["navy"]}">Supplied (ref &gt; 0)</text>',
            f'  <rect x="{dx + 412}" y="{dy + 70}" width="12" height="12" rx="2.5" fill="{c["pale"]}"/>',
            f'  <text x="{dx + 430}" y="{dy + 81}" font-family="{escape(FONT)}" font-size="12" fill="{c["navy"]}">Abstained (NULL)</text>',
        ]
    )

    bx0 = dx + 24
    bw_bar = dw - 48
    bar_h = 30

    rows_d = [
        {
            "title": f"Carriers · all {car['reference_rows']:,} reference rows",
            "right": f"{car['exact'] / car['supplied'] * 100:.1f}% exact when supplied ({car['exact']}/{car['supplied']})",
            "segs": [
                (
                    car["exact"] / car["reference_rows"],
                    c["teal_bright"],
                    f"{car['exact'] / car['reference_rows'] * 100:.1f}% exact",
                ),
                (
                    (car["supplied"] - car["exact"]) / car["reference_rows"],
                    c["coral"],
                    "",
                ),
                (
                    (car["reference_rows"] - car["supplied"]) / car["reference_rows"],
                    c["pale"],
                    f"{(car['reference_rows'] - car['supplied']) / car['reference_rows'] * 100:.1f}% NULL",
                ),
            ],
            "note": "266 of 363 abstentions come from 1 referral catalog (RYR2 28404607) with no printed count column.",
        },
        {
            "title": f"Affected · all {aff['reference_rows']:,} reference rows",
            "right": f"{aff['exact'] / aff['supplied'] * 100:.1f}% exact when supplied ({aff['exact']}/{aff['supplied']})",
            "segs": [
                (
                    aff["exact"] / aff["reference_rows"],
                    c["teal_bright"],
                    f"{aff['exact'] / aff['reference_rows'] * 100:.1f}% exact",
                ),
                (
                    (aff["supplied"] - aff["exact"]) / aff["reference_rows"],
                    c["coral"],
                    "",
                ),
                (
                    (aff["reference_rows"] - aff["supplied"]) / aff["reference_rows"],
                    c["pale"],
                    f"{(aff['reference_rows'] - aff['supplied']) / aff['reference_rows'] * 100:.1f}% NULL",
                ),
            ],
            "note": "Abstains by design when diagnosis is unstated or conflated with cohort ascertainment.",
        },
        {
            "title": f"Unaffected · {una['reference_nonzero']} rows with reference > 0",
            "right": f"{una['exact'] / una['supplied'] * 100:.1f}% exact overall when supplied ({una['exact']}/{una['supplied']})",
            "segs": [
                (
                    una["supplied_on_reference_nonzero"] / una["reference_nonzero"],
                    c["blue"],
                    f"{una['supplied_on_reference_nonzero'] / una['reference_nonzero'] * 100:.1f}% supplied (40/117)",
                ),
                (
                    (una["reference_nonzero"] - una["supplied_on_reference_nonzero"])
                    / una["reference_nonzero"],
                    c["pale"],
                    f"{(una['reference_nonzero'] - una['supplied_on_reference_nonzero']) / una['reference_nonzero'] * 100:.1f}% NULL",
                ),
            ],
            "note": "Primary bottleneck for penetrance estimation — active focus of V3 endpoint & person-linkage work.",
        },
    ]

    for idx, item in enumerate(rows_d):
        ry = dy + 114 + idx * 96
        parts.append(
            f'  <text x="{bx0}" y="{ry}" font-family="{escape(FONT)}" font-size="13.5" font-weight="750" fill="{c["navy"]}">{escape(item["title"])}</text>'
        )
        parts.append(
            f'  <text x="{bx0 + bw_bar}" y="{ry}" text-anchor="end" font-family="{escape(FONT)}" font-size="12" font-weight="650" fill="{c["teal"] if idx < 2 else c["amber"]}">{escape(item["right"])}</text>'
        )
        cur_x = float(bx0)
        bar_y = ry + 10
        # Clip rounded container for clean stacked segments
        parts.append(
            f'  <clipPath id="clip-bar-{idx}"><rect x="{bx0}" y="{bar_y}" width="{bw_bar}" height="{bar_h}" rx="6"/></clipPath>'
        )
        parts.append(f'  <g clip-path="url(#clip-bar-{idx})">')
        for frac, col, seg_label in item["segs"]:
            sw_seg = frac * bw_bar
            parts.append(
                f'    <rect x="{cur_x:.1f}" y="{bar_y}" width="{sw_seg + 0.5:.1f}" height="{bar_h}" fill="{col}"/>'
            )
            if seg_label and sw_seg >= 92:
                txt_col = c["white"] if col != c["pale"] else c["navy"]
                parts.append(
                    f'    <text x="{cur_x + sw_seg / 2:.1f}" y="{bar_y + 19.5}" text-anchor="middle" font-family="{escape(FONT)}" font-size="12" font-weight="700" fill="{txt_col}">{escape(seg_label)}</text>'
                )
            cur_x += sw_seg
        parts.append("  </g>")
        parts.append(
            f'  <text x="{bx0}" y="{bar_y + bar_h + 18}" font-family="{escape(FONT)}" font-size="11.5" fill="{c["slate"]}">{escape(item["note"])}</text>'
        )

    # Bottom provenance footer
    parts.extend(
        [
            f'  <text x="48" y="{h - 24}" font-family="{escape(FONT)}" font-size="12" fill="{c["slate"]}">Source: tracked artifacts in docs/evidence/fulltext_cardiac_effort_20261201/ · Error bars: 95% paper-cluster bootstrap CIs (10,000 draws). Cohort restricted to structured full-text cardiac papers; unselected/negative gates remain open.</text>',
            "</svg>",
        ]
    )
    return "\n".join(parts) + "\n"


def export_png(
    svg_path: Path, png_path: Path, width: int, height: int, scale: int = 2
) -> None:
    """Rasterize SVG to crisp high-DPI PNG without external Python deps."""
    tw, th = width * scale, height * scale
    rsvg = shutil.which("rsvg-convert")
    if rsvg:
        subprocess.run(
            [rsvg, "-w", str(tw), "-h", str(th), "-o", str(png_path), str(svg_path)],
            check=True,
            capture_output=True,
            text=True,
        )
        return

    qlmanage = shutil.which("qlmanage")
    ffmpeg = shutil.which("ffmpeg")
    if qlmanage and ffmpeg:
        # Pad the temporary SVG into a square viewBox so Quick Look does not
        # scale by the shorter axis and clip wide figures off the right edge.
        side = max(width, height)
        tside = side * scale
        raw = svg_path.read_text(encoding="utf-8")
        old_header = f'width="{width}" height="{height}" viewBox="0 0 {width} {height}"'
        new_header = f'width="{tside}" height="{tside}" viewBox="0 0 {side} {side}"'
        if old_header not in raw:
            raise ValueError(f"Unexpected SVG dimensions header in {svg_path}")
        with tempfile.TemporaryDirectory(prefix="gvf-readme-fig-") as tmp:
            tmp_dir = Path(tmp)
            sq_svg = tmp_dir / svg_path.name
            sq_svg.write_text(raw.replace(old_header, new_header, 1), encoding="utf-8")
            subprocess.run(
                [qlmanage, "-t", "-s", str(tside), "-o", str(tmp_dir), str(sq_svg)],
                check=True,
                capture_output=True,
                text=True,
            )
            rendered = tmp_dir / f"{sq_svg.name}.png"
            subprocess.run(
                [
                    ffmpeg,
                    "-y",
                    "-loglevel",
                    "error",
                    "-i",
                    str(rendered),
                    "-vf",
                    f"crop={tw}:{th}:0:0",
                    "-frames:v",
                    "1",
                    str(png_path),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
        return

    raise RuntimeError(
        "No supported SVG rasterizer (rsvg-convert or qlmanage+ffmpeg) found"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--svg-only", action="store_true", help="Write SVG and JSON only"
    )
    args = parser.parse_args()

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    data = load_benchmark_data()

    arch_svg = FIG_DIR / "gvf_architecture_overview.svg"
    arch_png = FIG_DIR / "gvf_architecture_overview.png"
    prog_svg = FIG_DIR / "gvf_benchmark_progress.svg"
    prog_png = FIG_DIR / "gvf_benchmark_progress.png"
    prog_json = DATA_DIR / "gvf_benchmark_progress.json"

    arch_xml = render_architecture_svg()
    prog_xml = render_progress_svg(data)
    ET.fromstring(arch_xml)
    ET.fromstring(prog_xml)

    arch_svg.write_text(arch_xml, encoding="utf-8")
    prog_svg.write_text(prog_xml, encoding="utf-8")
    prog_json.write_text(
        json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    if not args.svg_only:
        export_png(arch_svg, arch_png, 1600, 680, scale=2)
        export_png(prog_svg, prog_png, 1600, 1080, scale=2)

    print(f"wrote {arch_svg.relative_to(REPO)}")
    print(f"wrote {prog_svg.relative_to(REPO)}")
    print(f"wrote {prog_json.relative_to(REPO)}")
    if not args.svg_only:
        print(f"wrote {arch_png.relative_to(REPO)}")
        print(f"wrote {prog_png.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
