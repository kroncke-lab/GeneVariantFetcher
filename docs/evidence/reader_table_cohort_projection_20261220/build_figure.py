#!/usr/bin/env python3
"""Figures for the reader table-cohort projection replay.

Usage: build_figure.py <comparison.json> <abstained_top40.csv> <out_dir>
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPORT = json.loads(Path(sys.argv[1]).read_text())
PAPERS = list(csv.DictReader(Path(sys.argv[2]).open()))
OUT = Path(sys.argv[3])
OUT.mkdir(parents=True, exist_ok=True)

INK = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"
BLUE = "#257de0"
RED = "#ec4647"
BLUE_SOFT = "#9dc8f7"
RED_SOFT = "#f6a9a9"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "svg.fonttype": "none",
    }
)


def style(ax):
    ax.xaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=3)
    ax.axvline(0, color=MUTED, lw=0.9)


# ---- Figure 1: change from the reader as run, four strategies ------------- #
ARMS = [
    ("guarded_projection", "Code-owned projection\n(this change)"),
    ("allow_association_caption", "…and disease-associated\ncompendium captions"),
    ("allow_registry", "…or registry cohorts"),
    ("blanket_carriers_to_affected", "Every abstained carrier\ncount read as affected"),
]
boot = REPORT["bootstrap_95"]
fig, ax = plt.subplots(figsize=(8.6, 3.3))
ys = list(range(len(ARMS)))[::-1]
bar_h = 0.34
for (arm, _label), y in zip(ARMS, ys):
    b = boot[arm]
    gain, gain_ci = b["delta_point_captured_n"], b["delta_captured_n"]
    over, over_ci = b["delta_point_beyond"], b["delta_beyond"]
    ax.barh(y, gain, height=bar_h, color=BLUE, zorder=2)
    ax.barh(y, -over, height=bar_h, color=RED, zorder=2)
    ax.plot(gain_ci, [y, y], color=INK, lw=1.1, zorder=3)
    ax.plot([-over_ci[0], -over_ci[1]], [y, y], color=INK, lw=1.1, zorder=3)
    ax.annotate(
        f"+{gain:,.0f}",
        (gain_ci[1], y),
        xytext=(6, 0),
        textcoords="offset points",
        va="center",
        ha="left",
        color=INK,
    )
    ax.annotate(
        f"{over:,.0f}",
        (-over_ci[1], y),
        xytext=(-6, 0),
        textcoords="offset points",
        va="center",
        ha="right",
        color=INK,
    )
lim = max(
    abs(boot[ARMS[-1][0]]["delta_captured_n"][1]),
    abs(boot[ARMS[-1][0]]["delta_beyond"][1]),
)
ax.set_xlim(-lim * 1.02, lim * 1.28)
ax.set_ylim(-0.6, len(ARMS) - 0.4)
ax.set_yticks(ys)
ax.set_yticklabels([label for _arm, label in ARMS])
ticks = [t for t in ax.get_xticks() if -lim * 1.02 <= t <= lim * 1.28]
ax.set_xticks(ticks)
ax.set_xticklabels([f"{abs(t):,.0f}" for t in ticks])
ax.set_xlabel("Affected individuals (n)")
ax.text(
    0.0,
    -0.2,
    "←  beyond the reference count",
    transform=ax.transAxes,
    ha="left",
    va="top",
    color=MUTED,
)
ax.text(
    1.0,
    -0.2,
    "reference affected newly captured  →",
    transform=ax.transAxes,
    ha="right",
    va="top",
    color=MUTED,
)
style(ax)
fig.tight_layout()
for ext in ("png", "svg"):
    fig.savefig(OUT / f"strategy_tradeoff.{ext}", dpi=220, facecolor="white")
plt.close(fig)

# ---- Figure 2: the abstained papers, if their carrier counts were promoted - #
rows = []
for r in PAPERS:
    agree, beyond = float(r["agree"]), float(r["beyond"])
    rows.append(
        (r["gene"], r["pmid"], agree, beyond, r["status"].startswith("projected"))
    )
rows = sorted(rows, key=lambda t: -(t[2] + t[3]))[:24]
rows = sorted(rows, key=lambda t: t[2] - t[3])  # worst at the bottom of the axis order
fig, ax = plt.subplots(figsize=(8.6, 6.4))
for y, (gene, pmid, agree, beyond, projected) in enumerate(rows):
    ax.barh(y, agree, height=0.62, color=BLUE if projected else BLUE_SOFT, zorder=2)
    ax.barh(y, -beyond, height=0.62, color=RED_SOFT, zorder=2)
    if agree:
        ax.annotate(
            f"{agree:,.0f}",
            (agree, y),
            xytext=(4, 0),
            textcoords="offset points",
            va="center",
            ha="left",
            color=INK,
            fontsize=8.5,
        )
    if beyond:
        ax.annotate(
            f"{beyond:,.0f}",
            (-beyond, y),
            xytext=(-4, 0),
            textcoords="offset points",
            va="center",
            ha="right",
            color=INK,
            fontsize=8.5,
        )
ax.set_yticks(range(len(rows)))
ax.set_yticklabels(
    [f"{g} {p}" + ("  ●" if proj else "") for g, p, _a, _b, proj in rows]
)
lim = max(max(r[2] for r in rows), max(r[3] for r in rows))
ax.set_xlim(-lim * 1.15, lim * 1.15)
ticks = [t for t in ax.get_xticks() if abs(t) <= lim * 1.15]
ax.set_xticks(ticks)
ax.set_xticklabels([f"{abs(t):,.0f}" for t in ticks])
ax.set_xlabel("Affected individuals if promoted (n)")
ax.text(
    0.0,
    -0.075,
    "←  beyond the reference count",
    transform=ax.transAxes,
    ha="left",
    va="top",
    color=MUTED,
)
ax.text(
    1.0,
    -0.075,
    "agreeing with the reference  →",
    transform=ax.transAxes,
    ha="right",
    va="top",
    color=MUTED,
)
style(ax)
fig.tight_layout()
for ext in ("png", "svg"):
    fig.savefig(OUT / f"abstained_papers_if_promoted.{ext}", dpi=220, facecolor="white")
print("wrote", OUT)
