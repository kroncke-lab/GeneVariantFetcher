#!/usr/bin/env python3
"""Adapt the project's native six-card reference without changing the original.

The SVG stays editable. Pass --node and --sharp-module to render PNG using a
local Node/Sharp installation; --svg-only needs only standard-library Python.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "docs/figures/gene_variant_fetcher_pipeline_simplified.svg"
OUT = ROOT / "docs/figures/extraction_protocol"
RUNTIME = Path.home() / ".cache/codex-runtimes/codex-primary-runtime/dependencies/node"

ESCALATION = """    <g transform="translate(28 603)">
      <rect width="374" height="102" rx="22" fill="#F5FBFE" stroke="#2D91C4" stroke-width="2" stroke-dasharray="8 7"/>
      <text x="187" y="25" text-anchor="middle" class="sans muted" font-size="14" font-weight="700" letter-spacing="1">ESCALATE WHEN NEEDED</text>
      <text x="187" y="55" text-anchor="middle" class="sans navy" font-size="24" font-weight="700">GPT-6 Astra + Opus 5.5</text>
      <text x="187" y="83" text-anchor="middle" class="sans muted" font-size="18">Complex cases · figures · checks</text>
    </g>
"""

FOOTER = """  <!-- Prompt, evaluation and configurable starting route -->
  <g transform="translate(100 1215)">
    <rect width="2225" height="215" rx="28" fill="#FFFFFF" stroke="#D5E0E8" stroke-width="2"/>
    <line x1="715" y1="28" x2="715" y2="187" stroke="#E0E7EC" stroke-width="2"/>
    <line x1="1450" y1="28" x2="1450" y2="187" stroke="#E0E7EC" stroke-width="2"/>
    <g transform="translate(32 35)">
      <text y="20" class="sans navy smallcaps">PROMPT + OUTPUT</text>
      <text y="63" class="sans navy" font-size="23" font-weight="650">Gene + source + rules → JSON</text>
      <text y="102" class="sans muted" font-size="21">Variant · counts · phenotype · source quote</text>
      <text y="148" class="sans muted" font-size="20">Bounded retries. Unsupported: null.</text>
    </g>
    <g transform="translate(751 35)">
      <text y="20" class="sans navy smallcaps">MEASURE + REVIEW</text>
      <text y="63" class="sans navy" font-size="22" font-weight="650">Precision / recall · count error + coverage</text>
      <text y="102" class="sans muted" font-size="21">Curator decisions · time · cost</text>
      <text y="148" class="sans muted" font-size="20">Plan: freeze → test unseen papers.</text>
    </g>
    <g transform="translate(1486 35)">
      <text y="20" class="sans navy smallcaps">PLANNED MODEL LINEUP</text>
      <text y="63" class="sans navy" font-size="22" font-weight="650">Evaluate before adoption</text>
      <text y="102" class="sans muted" font-size="21">Keep sources + prompts fixed.</text>
      <text y="148" class="sans muted" font-size="20">Models may change.</text>
    </g>
  </g>
</svg>
"""


def build_svg() -> Path:
    text = SOURCE.read_text()
    text = text.replace(
        'width="15in" height="9.375in" viewBox="0 0 2400 1500"',
        'width="12in" height="6.25in" viewBox="0 250 2400 1250"',
    )
    text = text.replace(
        "GeneVariantFetcher simplified pipeline",
        "GeneVariantFetcher extraction and evaluation workflow",
    )
    text = re.sub(
        r'<desc id="desc">.*?</desc>',
        '<desc id="desc">A planned six-stage extraction workflow: GPT-6 Luna for high-volume screening and extraction, Kimi table routing with deterministic parsing, and GPT-6 Astra plus Opus 5.5 for complex cases and verification. Missing sources trigger recovery; curators review flagged evidence.</desc>',
        text,
    )
    start = text.index("  <!-- Background and title -->")
    stop = text.index("  <!-- Main process connectors -->", start)
    text = (
        text[:start]
        + '  <rect width="2400" height="1500" fill="#FFFFFF"/>\n\n'
        + text[stop:]
    )
    # Keep the supplied reference's geometry and hierarchy; update only the
    # content needed for the requested methods summary.
    replacements = {
        "Reuse trusted corpus": "Collect source material",
        "Synonyms to PubMind": "Literature databases",
        "+ PubMed": "+ reference lists",
        "Alternate start": "Search strategy",
        "curated PMID list": "Names + synonyms",
        "skips relevance triage": "Deduplicate papers",
        "Use the cheapest reliable route first": "Carriers · phenotype · exact evidence",
        "Normalize to SQLite": "Normalize identities",
        "Add recovery evidence": "Check count evidence",
        ">Trust gate<": ">Counts need evidence<",
        ">Keep raw facts;<": ">Keep raw; flag suspect counts.<",
        ">quarantine suspect counts<": ">Unknown ≠ zero.<",
        "VariantFeatures if available": "Curator review · when enabled",
        "Recovered source is": "Approved corrections",
        "cached for the next run.": "stay beside raw output.",
        "Read variants + counts": "Variants + counts",
        "Scope gate + keywords": "Scope + keywords",
        "Clinical relevance next": "Then clinical relevance",
        "Deterministic checks reduce": "Rules reduce",
        "Publisher / browser recovery": "Try alternate sources",
        "Structured tables avoid a full-paper call.": "Prefer structured evidence.",
        "Primary variant + count extraction": "Volume extraction",
        "GPT-5.6 Luna · xhigh": "GPT-6 Luna",
        ">Grok 4.3<": ">GPT-6 Luna<",
        "Curator review · when enabled": "Review flagged claims",
        "Keep raw; flag suspect counts.": "Flag suspect counts.",
        "stay beside raw output.": "kept with raw output.",
        "Variant database": "Evidence dataset",
        "Run report": "Evidence report",
        "+ LLM trace": "+ audit trail",
        "Review publish · optional": "Export for review",
    }
    for old, new in replacements.items():
        assert old in text, old
        text = text.replace(old, new)
    # User-selected planned escalation tier; the actual configuration snapshot
    # remains separate from the diagram's requested model lineup.
    start = text.index('    <g transform="translate(28 603)">')
    stop = text.index("  </g>\n\n  <!-- Stage 5:", start)
    text = text[:start] + ESCALATION + text[stop:]
    text = re.sub(
        r">0[1-6] · (DISCOVER|TRIAGE|ACQUIRE|EXTRACT|TRUST|DELIVER)<", r">\1<", text
    )
    text = text.replace('<tspan x="28" dy="34">when available</tspan>', "")
    text = text.replace('font-weight="750"', 'font-weight="700"').replace(
        'font-weight="800"', 'font-weight="700"'
    )
    text = text.replace(
        'font-size="36" font-weight="700" letter-spacing="-0.6">Variants + counts',
        'font-size="34" font-weight="700" letter-spacing="-0.6">Variants + counts',
    )
    text = text.replace(
        'class="sans navy detail" font-size="16" font-weight="700">Parser reads cells',
        'class="sans navy" font-size="18" font-weight="700">Parser reads cells',
    )
    # These two sentences are intentionally short enough for the trust card.
    text = text.replace(
        'class="sans muted detail" font-size="15">Flag suspect counts.',
        'class="sans muted" font-size="18">Flag suspect counts.',
    )
    text = text.replace(
        'class="sans muted detail" font-size="15">Unknown ≠ zero.',
        'class="sans muted" font-size="19">Unknown ≠ zero.',
    )
    text = text[: text.index("  <!-- Bottom interpretive band -->")] + FOOTER
    ET.fromstring(text)
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "extraction_protocol_reference.svg"
    path.write_text(text)
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--svg-only", action="store_true")
    parser.add_argument("--node", type=Path, default=RUNTIME / "bin/node")
    parser.add_argument(
        "--sharp-module", type=Path, default=RUNTIME / "node_modules/sharp"
    )
    args = parser.parse_args()
    svg = build_svg()
    print(svg)
    if not args.svg_only:
        png = svg.with_suffix(".png")
        js = "const sharp=require(process.argv[1]); sharp(process.argv[2],{density:300}).resize({width:3600}).png().toFile(process.argv[3]).then(()=>console.log(process.argv[3])).catch(e=>{console.error(e.message);process.exit(1)});"
        subprocess.run(
            [str(args.node), "-e", js, str(args.sharp_module), str(svg), str(png)],
            check=True,
        )


if __name__ == "__main__":
    main()
