#!/usr/bin/env python3
"""Published penetrance folder before and after it was regenerated (2026-12-21).

Scores every automated stage of ``per_variant_all_stages.csv`` against the
reference stage of the same file, for the table the folder held (original
allele mapping) and the table it holds now (corrected mapping). Universe,
metric and intervals are those of ``compare_penetrance.py``: reference-literature
missense variants aligned to the structure, missense-only model, 95% intervals
from 4,000 bootstrap resamples of variants within gene. A change is paired on
the variants both tables hold.

Usage: compare_regenerated.py <out_dir> <before_csv> <after_csv>
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(sys.argv[1])
BEFORE, AFTER = (Path(p) for p in sys.argv[2:4])
N_BOOT = 4000
SEED = 20261220
LARGE = 20.0
KEY = ["gene", "gold_unit_id"]
STAGES = [
    ("s01", "gvf-run, frozen 17 Dec"),
    ("s02", "gvf-run, patched 18 Dec"),
    ("s03", "Whole-paper reader, before population filter"),
    ("s04", "Whole-paper reader"),
    ("s05", "Whole-paper reader + external layers"),
]


def universe(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, low_memory=False)
    keep = df["is_gold_lit"].eq(True) & df["is_missense_aligned"].eq(True)
    out = df[keep].sort_values(KEY).reset_index(drop=True)
    assert not out.duplicated(KEY).any()
    return out


def errors(df: pd.DataFrame, stage: str) -> np.ndarray:
    return (
        df[f"final_pen_mis_{stage}"].to_numpy(float)
        - df["final_pen_mis_s00"].to_numpy(float)
    ) * 100.0


def draws(genes: np.ndarray) -> np.ndarray:
    """Row indices for each resample, drawn within gene."""
    rng = np.random.default_rng(SEED)
    out = np.empty((N_BOOT, len(genes)), dtype=np.int64)
    for gene in np.unique(genes):
        rows = np.flatnonzero(genes == gene)
        out[:, rows] = rows[rng.integers(0, len(rows), size=(N_BOOT, len(rows)))]
    return out


def interval(values: np.ndarray) -> list[float]:
    return [float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))]


def score(err: np.ndarray, idx: np.ndarray) -> dict:
    e = err[idx]
    return {
        "n": int(len(err)),
        "mae_pp": float(np.abs(err).mean()),
        "mae_pp_interval_95": interval(np.abs(e).mean(axis=1)),
        "n_large": int((np.abs(err) > LARGE).sum()),
        "n_large_interval_95": interval((np.abs(e) > LARGE).sum(axis=1)),
        "pct_within_10pp": float(100 * np.mean(np.abs(err) <= 10.0)),
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    before, after = universe(BEFORE), universe(AFTER)
    keys = before[KEY].merge(after[KEY], on=KEY)
    b_shared = keys.merge(before, on=KEY).reset_index(drop=True)
    a_shared = keys.merge(after, on=KEY).reset_index(drop=True)
    idx_b, idx_a, idx_s = (
        draws(t["gene"].to_numpy()) for t in (before, after, b_shared)
    )

    report: dict = {
        "before": str(BEFORE),
        "after": str(AFTER),
        "n_before": int(len(before)),
        "n_after": int(len(after)),
        "n_shared": int(len(keys)),
        "bootstrap": {"resamples": N_BOOT, "seed": SEED, "unit": "variant within gene"},
        "stages": {},
    }
    for stage, label in STAGES:
        eb, ea = errors(b_shared, stage), errors(a_shared, stage)
        d_mae = np.abs(ea[idx_s]).mean(axis=1) - np.abs(eb[idx_s]).mean(axis=1)
        d_large = (np.abs(ea[idx_s]) > LARGE).sum(axis=1) - (
            np.abs(eb[idx_s]) > LARGE
        ).sum(axis=1)
        report["stages"][stage] = {
            "label": label,
            "before": score(errors(before, stage), idx_b),
            "after": score(errors(after, stage), idx_a),
            "change_on_shared": {
                "mae_pp": float(np.abs(ea).mean() - np.abs(eb).mean()),
                "mae_pp_interval_95": interval(d_mae),
                "n_large": int((np.abs(ea) > LARGE).sum() - (np.abs(eb) > LARGE).sum()),
                "n_large_interval_95": interval(d_large),
            },
        }
    (OUT / "published_before_after.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    figure(report)
    for stage, row in report["stages"].items():
        b, a, c = row["before"], row["after"], row["change_on_shared"]
        print(
            f"{stage}: MAE {b['mae_pp']:.2f} -> {a['mae_pp']:.2f} "
            f"(change {c['mae_pp']:+.2f} [{c['mae_pp_interval_95'][0]:+.2f}, {c['mae_pp_interval_95'][1]:+.2f}]); "
            f">20 pts {b['n_large']} -> {a['n_large']} "
            f"(change {c['n_large']:+d} [{c['n_large_interval_95'][0]:+.0f}, {c['n_large_interval_95'][1]:+.0f}])"
        )
    return 0


def figure(report: dict) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    blue, ink, muted, grid = "#257de0", "#191919", "#666666", "#e6e6e6"
    rows = list(report["stages"].values())[::-1]
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 9.5, "svg.fonttype": "none"}
    )
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(11.6, 0.62 * len(rows) + 1.0),
        sharey=True,
        gridspec_kw={"width_ratios": [1, 1.25]},
    )
    panels = (
        (
            "mae_pp",
            "mae_pp_interval_95",
            "Mean absolute error (percentage points)",
            "{:.1f}",
        ),
        (
            "n_large",
            "n_large_interval_95",
            "Variants more than 20 points from the reference (n)",
            "{:.0f}",
        ),
    )
    offset = 0.17
    for ax, (key, ci, xlabel, fmt) in zip(axes, panels):
        top = max(r[side][ci][1] for r in rows for side in ("before", "after"))
        for i, row in enumerate(rows):
            for side, dy, filled in (
                ("before", offset, False),
                ("after", -offset, True),
            ):
                lo, hi = row[side][ci]
                y = i + dy
                ax.plot([lo, hi], [y, y], color=ink, lw=1)
                for end in (lo, hi):
                    ax.plot([end, end], [y - 0.07, y + 0.07], color=ink, lw=1)
                ax.plot(
                    row[side][key],
                    y,
                    "o",
                    ms=7,
                    mew=1.6 if not filled else 1,
                    color=blue if filled else "white",
                    mec="white" if filled else blue,
                    zorder=3,
                )
                ax.text(
                    hi + 0.025 * top,
                    y,
                    fmt.format(row[side][key]),
                    va="center",
                    color=ink if filled else muted,
                )
        ax.set_xlabel(xlabel)
        ax.set_xlim(0, top * 1.14)
        ax.set_ylim(-0.6, len(rows) - 0.4)
        ax.xaxis.grid(True, color=grid, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0, colors=ink)
        ax.tick_params(axis="x", length=3, colors=muted)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(muted)
        ax.xaxis.label.set_color(ink)
    axes[0].set_yticks(range(len(rows)), [r["label"] for r in rows])
    axes[0].legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                ms=7,
                mew=1.6,
                color="white",
                mec=blue,
                label="Original allele mapping",
            ),
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                ms=7,
                color=blue,
                mec="white",
                label="Corrected allele mapping",
            ),
        ],
        loc="lower left",
        bbox_to_anchor=(0.0, 1.0),
        ncols=2,
        frameon=False,
        handletextpad=0.3,
        columnspacing=1.6,
        borderaxespad=0.2,
    )
    fig.tight_layout(w_pad=2.2)
    for ext in ("png", "svg"):
        fig.savefig(
            OUT / f"published_before_after.{ext}",
            dpi=220,
            facecolor="white",
            bbox_inches="tight",
            pad_inches=0.12,
        )


if __name__ == "__main__":
    raise SystemExit(main())
