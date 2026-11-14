#!/usr/bin/env python3
"""Render the open, illustrated version of the compact extraction protocol."""

from __future__ import annotations

import json
from pathlib import Path

from PIL import ImageFont

from build_extraction_protocol_figure import C, Canvas, SCALE

OUT = Path(__file__).resolve().parents[1] / "docs/figures/extraction_protocol"
W, H = 1480, 680
C.update(
    ink="#183A4B",
    muted="#526B77",
    teal="#087F83",
    teal_bg="#EDF6F5",
    purple="#087F83",
    purple_bg="#F1EEF6",
    amber="#A36E55",
    amber_bg="#FCF5E9",
    line="#DCE6E8",
)


class Artwork(Canvas):
    def __init__(self) -> None:
        super().__init__(W, H)
        self.avenir = Path("/System/Library/Fonts/Avenir Next.ttc")
        self.svg[3] = (
            '<desc id="desc">Four outline icons show discovery, extraction, evidence review and proposed evaluation. A compact model legend and prompt recipe support the process. Two muted return loops represent source recovery and refinement before fresh evaluation.</desc>'
        )

    def font(self, size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
        if self.avenir.is_file():
            return ImageFont.truetype(
                str(self.avenir), size * SCALE, index=2 if bold else 7
            )
        return super().font(size, bold)

    def text(self, x, y, value, size=28, color="ink", bold=False) -> None:
        # Avenir's installed TTC lacks the arrow glyph. Draw it as a vector in
        # both exports so the raster never contains a missing-glyph box.
        if "→" in value:
            for i, part in enumerate(value.split("→")):
                if i:
                    arrow_width = size * 0.85
                    cy = y - size * 0.3
                    self.stroke([(x + 1, cy), (x + arrow_width - 2, cy)], color, 2)
                    self.stroke(
                        [
                            (x + arrow_width - 8, cy - 5),
                            (x + arrow_width - 2, cy),
                            (x + arrow_width - 8, cy + 5),
                        ],
                        color,
                        2,
                    )
                    x += arrow_width
                if part:
                    self.text(x, y, part, size, color, bold)
                    x += super().width(part, size, bold)
            return
        super().text(x, y, value, size, color, bold)
        if self.avenir.is_file():
            self.svg[-1] = (
                self.svg[-1]
                .replace(
                    "Arial, Helvetica, sans-serif", "Avenir Next, Helvetica, sans-serif"
                )
                .replace('font-weight="700"', 'font-weight="600"')
            )

    def width(self, value, size, bold=False):
        return (
            sum(
                super(Artwork, self).width(part, size, bold)
                for part in value.split("→")
            )
            + value.count("→") * size * 0.85
        )

    def centered(self, x, y, value, size=28, color="ink", bold=False) -> None:
        self.text(x - self.width(value, size, bold) / 2, y, value, size, color, bold)

    def circle(self, x, y, r, fill=None, stroke=None, width=3) -> None:
        color = C.get(fill, fill)
        edge = C.get(stroke, stroke)
        self.draw.ellipse(
            ((x - r) * SCALE, (y - r) * SCALE, (x + r) * SCALE, (y + r) * SCALE),
            fill=color,
            outline=edge,
            width=width * SCALE,
        )
        self.svg.append(
            f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color or "none"}" stroke="{edge or "none"}" stroke-width="{width}"/>'
        )

    def outline(
        self, x, y, w, h, fill="white", stroke="ink", radius=5, width=3
    ) -> None:
        self.draw.rounded_rectangle(
            (x * SCALE, y * SCALE, (x + w) * SCALE, (y + h) * SCALE),
            radius=radius * SCALE,
            fill=C.get(fill, fill),
            outline=C.get(stroke, stroke),
            width=width * SCALE,
        )
        self.svg.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{C.get(fill, fill)}" stroke="{C.get(stroke, stroke)}" stroke-width="{width}"/>'
        )

    def stroke(self, points, color="ink", width=3) -> None:
        self.draw.line(
            [(x * SCALE, y * SCALE) for x, y in points],
            fill=C.get(color, color),
            width=width * SCALE,
            joint="curve",
        )
        self.svg.append(
            f'<polyline points="{" ".join(f"{x},{y}" for x, y in points)}" fill="none" stroke="{C.get(color, color)}" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round"/>'
        )
        for x, y in (points[0], points[-1]):
            self.circle(x, y, width / 2, color)

    def arrowhead(self, x, y, color="teal", direction="right") -> None:
        points = (
            [(x - 8, y - 6), (x, y), (x - 8, y + 6)]
            if direction == "right"
            else [(x - 6, y + 8), (x, y), (x + 6, y + 8)]
        )
        self.stroke(points, color, 2)

    def dashed(self, points, color="amber", width=2) -> None:
        for (x1, y1), (x2, y2) in zip(points, points[1:]):
            distance = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5
            for start in range(0, round(distance), 12):
                end = min(start + 6, distance)
                a = (
                    x1 + (x2 - x1) * start / distance,
                    y1 + (y2 - y1) * start / distance,
                )
                b = (x1 + (x2 - x1) * end / distance, y1 + (y2 - y1) * end / distance)
                self.stroke([a, b], color, width)

    def icon(self, kind, cx, cy) -> None:
        shade = "white"
        if kind == 0:
            self.outline(cx - 34, cy - 43, 58, 73, shade, "teal", 5, 2)
            self.outline(cx - 43, cy - 33, 58, 74)
            for dy, length in [(-17, 31), (-4, 25), (9, 19)]:
                self.stroke([(cx - 30, cy + dy), (cx - 30 + length, cy + dy)], "ink", 2)
            self.circle(cx + 25, cy + 15, 21, "white", "teal", 3)
            self.stroke([(cx + 40, cy + 31), (cx + 55, cy + 47)], "teal", 4)
        elif kind == 1:
            self.outline(cx - 44, cy - 36, 88, 72)
            self.rect(cx - 40, cy - 32, 80, 16, "teal_bg", radius=0)
            for yy in [-14, 9]:
                self.stroke([(cx - 43, cy + yy), (cx + 43, cy + yy)], "ink", 2)
            for xx in [-12, 16]:
                self.stroke([(cx + xx, cy - 35), (cx + xx, cy + 35)], "ink", 2)
            self.rect(cx - 8, cy - 10, 20, 15, "teal", radius=2)
            self.rect(cx + 20, cy + 13, 20, 17, "teal", radius=2)
        elif kind == 2:
            self.outline(cx - 37, cy - 41, 61, 79)
            for dy in [-24, -10, 4]:
                self.stroke([(cx - 24, cy + dy), (cx + 9, cy + dy)], "ink", 2)
            self.circle(cx + 28, cy + 20, 24, "white", "teal", 3)
            self.stroke(
                [(cx + 16, cy + 19), (cx + 25, cy + 28), (cx + 42, cy + 10)], "teal", 4
            )
        else:
            self.stroke(
                [(cx - 39, cy - 36), (cx - 39, cy + 36), (cx + 43, cy + 36)], "ink", 3
            )
            self.stroke(
                [
                    (cx - 24, cy + 20),
                    (cx - 5, cy - 4),
                    (cx + 15, cy + 6),
                    (cx + 38, cy - 29),
                ],
                "purple",
                3,
            )
            for x, y in [(-24, 20), (-5, -4), (15, 6), (38, -29)]:
                self.circle(cx + x, cy + y, 5, "white", "purple", 2)


def build() -> None:
    data = json.loads((OUT / "styled_content.json").read_text())
    c = Artwork()
    centers = [185, 555, 925, 1295]
    for i, (cx, item) in enumerate(zip(centers, data["stages"])):
        c.centered(cx, 40, f"0{i + 1}", 18, "muted", True)
        c.icon(i, cx, 137)
        if i < 3:
            c.stroke([(cx + 92, 137), (cx + 278, 137)], "teal", 2)
            c.arrowhead(cx + 278, 137, "teal")
        c.centered(cx, 254, item["title"], 31, "ink", True)
        for row, value in enumerate(item["lines"]):
            assert c.width(value, 23) <= 340, value
            c.centered(cx, 296 + row * 30, value, 23, "muted")
        if i == 3:
            c.centered(cx, 348, "Planned validation", 18, "muted")

    # Source recovery is a loop from verification back to discovery.
    c.dashed([(925, 355), (925, 480), (225, 480), (225, 355)], "amber", 2)
    c.arrowhead(225, 355, "amber", "up")
    c.centered(575, 426, data["recovery"], 23, "amber", True)
    c.centered(575, 456, data["abstain"], 22, "muted")

    # The compact prompt recipe is located under the extraction stage.
    c.centered(575, 385, data["prompt"], 22, "ink")

    c.dashed([(1295, 369), (1295, 577), (145, 577), (145, 355)], "amber", 2)
    c.arrowhead(145, 355, "amber", "up")
    c.centered(740, 550, data["loop"], 24, "ink")
    c.line(45, 609, 1435, 609)
    c.centered(740, 648, data["models"], 21, "muted")
    c.save(OUT, "extraction_protocol_styled")
    print(f"Saved illustrated figure: {W} × {H}; PNG + editable SVG.")


if __name__ == "__main__":
    build()
