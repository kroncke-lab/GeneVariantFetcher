#!/usr/bin/env python3
"""Render the compact extraction protocol; retain the expanded original.

Run: .venv/bin/python scripts/build_compact_extraction_protocol_figure.py
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from build_extraction_protocol_figure import Canvas

OUT = Path(__file__).resolve().parents[1] / "docs/figures/extraction_protocol"
WIDTH, HEIGHT = 1440, 590


def build() -> None:
    data = json.loads((OUT / "compact_content.json").read_text())
    c = Canvas(WIDTH, HEIGHT)
    c.svg[3] = (
        '<desc id="desc">Compact workflow: find sources, extract variants and counts, '
        "verify evidence with human review as needed, and evaluate accuracy, coverage, "
        "cost and review effort. A prompt line, failure response, and proposed "
        "improvement cycle summarize the method.</desc>"
    )
    visible = []
    for i, stage in enumerate(data["stages"]):
        x, y, w, h = 35 + i * 348, 30, 326, 272
        color = "teal" if i < 3 else "purple"
        c.rect(x, y, w, h, "white" if i < 3 else "purple_bg", "line", 16)
        c.text(x + 23, y + 39, f"0{i + 1}", 20, color, True)
        c.text(x + 23, y + 82, stage["title"], 30, "ink", True)
        for row, value in enumerate(stage["lines"]):
            assert c.width(value, 25) <= w - 46, value
            c.text(x + 23, y + 131 + row * 35, value, 25, "muted")
        c.line(x + 23, y + 219, x + w - 23, y + 219)
        assert c.width(stage["model"], 23, True) <= w - 46
        c.text(x + 23, y + 252, stage["model"], 23, color, True)
        if i < 3:
            c.arrow(x + w, y + 135)
        visible.extend([stage["title"], *stage["lines"], stage["model"]])

    c.text(51, 355, "PROMPT", 20, "teal", True)
    c.text(181, 356, data["prompt"], 27, "ink")
    c.rect(35, 389, 1370, 79, "amber_bg", radius=13)
    c.text(51, 438, "FALLBACK", 20, "amber", True)
    c.text(181, 439, data["fallback"], 27, "ink")

    c.line(35, 504, 1405, 504)
    c.text(51, 551, "REFINE", 20, "purple", True)
    c.text(181, 552, data["loop"], 26, "ink")
    visible.extend(
        ["PROMPT", data["prompt"], "FALLBACK", data["fallback"], "REFINE", data["loop"]]
    )
    words = len(re.findall(r"[\w]+(?:[./–-][\w]+)*", " ".join(visible)))
    assert words <= 110, words
    c.save(OUT, "extraction_protocol_compact")
    print(f"Compact figure: {words} words; {WIDTH} × {HEIGHT} layout; SVG + 2× PNG.")


if __name__ == "__main__":
    build()
