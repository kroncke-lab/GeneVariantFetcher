#!/usr/bin/env python3
"""Build a text-editable SVG and matching high-resolution PNG; no model calls.

Run from the repo: .venv/bin/python scripts/build_extraction_protocol_figure.py
Only the Python standard library and Pillow are required. Copy lives in
docs/figures/extraction_protocol/content.json (``--content``) so model snapshots
and wording can be revised separately.
"""

from __future__ import annotations

import argparse
import html
import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "docs/figures/extraction_protocol"
W, H, SCALE = 2400, 1660, 2
C = {
    "ink": "#153449",
    "muted": "#496170",
    "line": "#CBD9E0",
    "teal": "#087F83",
    "teal_bg": "#EBF6F4",
    "blue": "#246799",
    "blue_bg": "#EEF5FB",
    "amber": "#975816",
    "amber_bg": "#FFF6E9",
    "purple": "#69538E",
    "purple_bg": "#F3EFF8",
    "white": "#FFFFFF",
}


def font_paths() -> tuple[Path, Path]:
    candidates = [
        (
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        ),
        (
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        ),
    ]
    for regular, bold in candidates:
        if Path(regular).is_file() and Path(bold).is_file():
            return Path(regular), Path(bold)
    raise RuntimeError("Install Arial or DejaVu Sans to render this figure.")


class Canvas:
    def __init__(self, width: int = W, height: int = H) -> None:
        self.width_px, self.height_px = width, height
        self.font_files = font_paths()
        self.img = Image.new("RGB", (width * SCALE, height * SCALE), C["white"])
        self.draw = ImageDraw.Draw(self.img)
        self.svg = [
            '<?xml version="1.0" encoding="UTF-8"?>',
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width / 200}in" height="{height / 200}in" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
            '<title id="title">GeneVariantFetcher extraction and evaluation protocol</title>',
            '<desc id="desc">Five source-grounded extraction steps, four failure responses, a prompt contract, a dated configurable model roster, and a proposed human evaluation cycle. Unknown values remain null.</desc>',
            f'<rect width="{width}" height="{height}" fill="white"/>',
        ]

    def font(self, size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
        return ImageFont.truetype(str(self.font_files[int(bold)]), size * SCALE)

    def width(self, value: str, size: int, bold: bool = False) -> float:
        return self.draw.textlength(value, font=self.font(size, bold)) / SCALE

    def text(
        self,
        x: float,
        y: float,
        value: str,
        size: int = 28,
        color: str = "ink",
        bold: bool = False,
    ) -> None:
        assert (
            x >= 0
            and y >= size
            and x + self.width(value, size, bold) <= self.width_px - 25
        ), value
        assert y < self.height_px - 15, value
        fill = C.get(color, color)
        self.draw.text(
            (x * SCALE, y * SCALE),
            value,
            font=self.font(size, bold),
            fill=fill,
            anchor="ls",
        )
        family = (
            "Arial, Helvetica, sans-serif"
            if "Arial" in self.font_files[0].name
            else "DejaVu Sans, sans-serif"
        )
        self.svg.append(
            f'<text x="{x}" y="{y}" font-family="{family}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{fill}">{html.escape(value)}</text>'
        )

    def paragraph(
        self,
        x: float,
        y: float,
        value: str,
        width: float,
        size: int = 28,
        leading: int = 38,
        color: str = "muted",
        bold: bool = False,
    ) -> float:
        for segment in value.split("\n"):
            line = ""
            for word in segment.split():
                proposed = f"{line} {word}".strip()
                if line and self.width(proposed, size, bold) > width:
                    self.text(x, y, line, size, color, bold)
                    y += leading
                    line = word
                else:
                    line = proposed
            if line:
                assert self.width(line, size, bold) <= width, line
                self.text(x, y, line, size, color, bold)
                y += leading
        return y

    def rect(
        self,
        x: float,
        y: float,
        w: float,
        h: float,
        fill: str,
        stroke: str | None = None,
        radius: int = 22,
    ) -> None:
        box = (
            round(x * SCALE),
            round(y * SCALE),
            round((x + w) * SCALE),
            round((y + h) * SCALE),
        )
        self.draw.rounded_rectangle(
            box,
            radius=radius * SCALE,
            fill=C.get(fill, fill),
            outline=C.get(stroke, stroke) if stroke else None,
            width=2 * SCALE,
        )
        self.svg.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{C.get(fill, fill)}" stroke="{C.get(stroke, stroke) if stroke else "none"}" stroke-width="2"/>'
        )

    def line(
        self,
        x1: float,
        y1: float,
        x2: float,
        y2: float,
        color: str = "line",
        width: int = 2,
    ) -> None:
        fill = C.get(color, color)
        self.draw.line(
            (x1 * SCALE, y1 * SCALE, x2 * SCALE, y2 * SCALE),
            fill=fill,
            width=width * SCALE,
        )
        self.svg.append(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{fill}" stroke-width="{width}"/>'
        )

    def arrow(self, x: float, y: float) -> None:
        self.line(x, y, x + 22, y, "teal", 3)
        self.line(x + 13, y - 8, x + 22, y, "teal", 3)
        self.line(x + 13, y + 8, x + 22, y, "teal", 3)

    def save(self, out: Path, stem: str = "extraction_protocol") -> None:
        (out / f"{stem}.svg").write_text("\n".join(self.svg + ["</svg>"]) + "\n")
        self.img.save(out / f"{stem}.png", dpi=(400, 400))


def build(content: dict, out: Path) -> None:
    c = Canvas()
    c.rect(55, 30, 2290, 106, "teal_bg", radius=18)
    c.text(82, 69, content["scope_label"], 22, "teal", True)
    c.text(82, 111, content["scope"], 29, "ink")

    card_w, gap = 434, 30
    for i, item in enumerate(content["stages"]):
        x = 55 + i * (card_w + gap)
        color = "teal" if i < 4 else "purple"
        bg = "white" if i < 4 else "purple_bg"
        c.rect(x, 178, card_w, 365, bg, "line")
        c.rect(x + 25, 202, 53, 46, color, radius=12)
        c.text(x + 40, 235, str(i + 1), 29, "white", True)
        if i == 4:
            c.text(x + 98, 233, "WHEN ENABLED", 21, "purple", True)
        c.text(x + 25, 297, item["title"], 34, "ink", True)
        bottom = c.paragraph(x + 25, 342, item["body"], card_w - 50, 28, 38)
        assert bottom <= 496, (item["title"], bottom)
        c.line(x + 25, 480, x + card_w - 25, 480)
        c.text(x + 25, 517, item["tag"], 24, color, True)
        if i < 4:
            c.arrow(x + card_w + 4, 335)

    c.rect(55, 561, 2290, 232, "amber_bg", radius=20)
    c.text(82, 606, "WHEN A STEP FAILS", 23, "amber", True)
    for i, item in enumerate(content["fallbacks"]):
        x = 82 + i * 573
        if i:
            c.line(x - 22, 634, x - 22, 762, "#E4D6C0")
        c.text(x, 653, item["title"], 29, "amber", True)
        bottom = c.paragraph(x, 697, item["body"], 516, 27, 36)
        assert bottom <= 810, (item["title"], bottom)

    xs, panel_w = (55, 829, 1603), 742
    for x, label, color in zip(
        xs,
        ("PROMPT CONTRACT", "STARTING MODELS", "MEASURE PERFORMANCE"),
        ("teal", "blue", "teal"),
    ):
        c.rect(x, 835, panel_w, 536, "white", "line")
        c.text(x + 28, 884, label, 25, color, True)
        c.line(x + 28, 905, x + panel_w - 28, 905)

    y = 946
    for item in content["prompt"]:
        c.text(xs[0] + 28, y, item["label"], 21, "teal", True)
        y = c.paragraph(xs[0] + 28, y + 35, item["body"], panel_w - 56, 27, 34) + 4
    assert y <= 1380, y

    c.text(
        xs[1] + 28,
        945,
        f"Local configuration · {content['snapshot_date']}",
        24,
        "muted",
    )
    y = 995
    for item in content["models"]:
        c.text(xs[1] + 28, y, item["role"], 26, "muted")
        c.text(xs[1] + 28, y + 35, item["model"], 31, "ink", True)
        y += 77
    c.rect(xs[1] + 22, 1279, panel_w - 44, 73, "blue_bg", radius=12)
    bottom = c.paragraph(xs[1] + 35, 1308, content["model_note"], panel_w - 70, 22, 27)
    assert bottom <= 1380, bottom

    y = 947
    for item in content["measures"]:
        c.text(xs[2] + 28, y, item["label"], 21, "teal", True)
        y = c.paragraph(xs[2] + 28, y + 35, item["body"], panel_w - 56, 27, 35) + 12
    assert y <= 1380, y

    c.rect(55, 1415, 2290, 195, "purple_bg", "#D7CDE3", radius=20)
    c.text(82, 1460, content["loop_label"], 23, "purple", True)
    c.text(82, 1514, content["loop"], 33, "ink", True)
    c.text(82, 1570, content["human_plan"], 27, "muted")
    out.mkdir(parents=True, exist_ok=True)
    c.save(out)
    print(f"Saved {out / 'extraction_protocol.svg'}")
    print(f"Saved {out / 'extraction_protocol.png'} ({W * SCALE} × {H * SCALE})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--content", type=Path, default=DEFAULT_OUT / "content.json")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    build(json.loads(args.content.read_text()), args.out_dir)
