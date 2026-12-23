#!/usr/bin/env python3
"""Compare automated and reference penetrance per arm, with intervals and a figure.

Universe and metric follow the published dot-plot audit: reference-literature
missense variants aligned to the structure (``is_gold_lit`` and
``is_missense_aligned``), final penetrance from the missense-only model
(``final_pen_mis_<stage>``), error in percentage points against the reference
stage ``s00`` of the same run. Intervals are 95% from 4,000 bootstrap resamples
of variants within gene; differences between arms are paired on the same
resamples.

The corrected handoff folds two labels of one allele into one variant, so its
universe is slightly smaller than the published one. Each arm is scored on its
own universe; a change between arms is computed on the variants both hold.

Usage:
  compare_penetrance.py <out_dir> <published_csv> <control_csv> <fixed_csv>
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(sys.argv[1])
PUBLISHED, CONTROL, FIXED = (Path(p) for p in sys.argv[2:5])
N_BOOT = 4000
SEED = 20261220
LARGE = 20.0
KEY = ["gene", "gold_unit_id"]
COUNTS = ("A_s00", "U_lit_s00", "G_s00", "A_s04", "U_lit_s04", "G_s04")

# (name, table, stage, compared with, label)
ARMS = [
    ("published", "published", "s04", None, "Whole-paper reader, as published"),
    ("mapping_fixed", "fixed", "s04", "published", "Allele mapping fixed"),
    ("projection", "fixed", "s07", "mapping_fixed", "+ case-table projection"),
    (
        "all_changes",
        "fixed",
        "s08",
        "mapping_fixed",
        "+ compendium rule, false-high fixes",
    ),
    ("three_rereads", "fixed", "s09", "all_changes", "+ three papers re-read"),
]
CONTEXT = [("gvf_run_patched_dec18", "fixed", "s02")]
METRICS = ("mae_pp", "n_large", "n_large_below", "n_large_above")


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


def point(err: np.ndarray) -> dict:
    return {
        "n": int(len(err)),
        "mae_pp": float(np.mean(np.abs(err))),
        "mean_error_pp": float(np.mean(err)),
        "n_large": int(np.sum(np.abs(err) > LARGE)),
        "n_large_below": int(np.sum(err < -LARGE)),
        "n_large_above": int(np.sum(err > LARGE)),
        "pct_within_10pp": float(100 * np.mean(np.abs(err) <= 10.0)),
    }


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


def boot(err: np.ndarray, idx: np.ndarray) -> dict[str, np.ndarray]:
    e = err[idx]
    return {
        "mae_pp": np.abs(e).mean(axis=1),
        "n_large": (np.abs(e) > LARGE).sum(axis=1),
        "n_large_below": (e < -LARGE).sum(axis=1),
        "n_large_above": (e > LARGE).sum(axis=1),
    }


def differing(a: pd.Series, b: pd.Series) -> int:
    return int((a.fillna(-1).to_numpy() != b.fillna(-1).to_numpy()).sum())


def shared(a: pd.DataFrame, b: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Both tables restricted to the variants they share, in the same order."""
    keys = a[KEY].merge(b[KEY], on=KEY)
    return (
        keys.merge(a, on=KEY).reset_index(drop=True),
        keys.merge(b, on=KEY).reset_index(drop=True),
    )


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    tables = {
        "published": universe(PUBLISHED),
        "control": universe(CONTROL),
        "fixed": universe(FIXED),
    }
    published, control, fixed = (tables[k] for k in ("published", "control", "fixed"))
    assert control[KEY].equals(published[KEY]), "control: universe differs"
    pub_shared, fix_shared = shared(published, fixed)
    genes = fixed["gene"].to_numpy(str)
    gene_names = sorted(set(genes))
    only_published = published.merge(fixed[KEY], on=KEY, how="left", indicator=True)
    only_published = only_published[only_published["_merge"] == "left_only"]
    report: dict = {
        "universe": "reference-literature missense aligned to structure",
        "n_variants": {name: int(len(df)) for name, df in tables.items()},
        "n_shared_published_fixed": int(len(pub_shared)),
        "published_variants_folded_into_another_label": sorted(
            f"{r.gene} {r.canonical_variant}" for r in only_published.itertuples()
        ),
        "by_gene_n": {g: int((genes == g).sum()) for g in gene_names},
    }

    # 1. Copies of the scripts, given the published allele mapping, must
    #    reproduce the published stage-04 result.
    report["control_reproduces_published"] = {
        "published": point(errors(published, "s04")),
        "control": point(errors(control, "s04")),
        "count_columns_differing": {
            col: differing(published[col], control[col]) for col in COUNTS
        },
        "max_abs_difference_pp": {
            stage: float(
                100
                * np.max(
                    np.abs(
                        published[f"final_pen_mis_{stage}"].to_numpy(float)
                        - control[f"final_pen_mis_{stage}"].to_numpy(float)
                    )
                )
            )
            for stage in ("s00", "s04")
        },
    }

    # 2. What the mapping fix changed in the inputs.
    inputs: dict = {
        col: {
            "shared_variants_changed": differing(pub_shared[col], fix_shared[col]),
            "sum_published": float(published[col].sum()),
            "sum_fixed": float(fixed[col].sum()),
        }
        for col in COUNTS
    }
    for label, df in (("published", published), ("fixed", fixed)):
        inputs[f"gnomad_differs_reference_vs_reader_{label}"] = differing(
            df["G_s00"], df["G_s04"]
        )
    # Variants whose gnomAD count still differs between the reference and a
    # stage, by how the reference row was matched to the stage.
    inputs["gnomad_still_differs_fixed"] = {}
    for _name, table, stage, _versus, _label in ARMS:
        if table != "fixed":
            continue
        df = tables[table]
        off = df[df["G_s00"].fillna(-1) != df[f"G_{stage}"].fillna(-1)]
        inputs["gnomad_still_differs_fixed"][stage] = [
            {
                "gene": r["gene"],
                "variant": r["canonical_variant"],
                "reference": float(r["G_s00"]),
                "stage": float(r[f"G_{stage}"]),
            }
            for r in off.to_dict("records")
        ]
    report["mapping_fix_input_changes"] = inputs

    # 3. Arms.
    spec = {name: (table, stage) for name, table, stage, _versus, _label in ARMS}
    arms = {}
    for name, table, stage, versus, label in ARMS:
        df = tables[table]
        err = errors(df, stage)
        arm_genes = df["gene"].to_numpy(str)
        row = {"label": label, "table": table, "stage": stage, **point(err)}
        row["interval_95"] = {
            k: interval(v) for k, v in boot(err, draws(arm_genes)).items()
        }
        if versus:
            base_table, base_stage = spec[versus]
            mine, base = shared(df, tables[base_table])
            e_mine, e_base = errors(mine, stage), errors(base, base_stage)
            idx = draws(mine["gene"].to_numpy(str))
            b_mine, b_base = boot(e_mine, idx), boot(e_base, idx)
            p_mine, p_base = point(e_mine), point(e_base)
            row["change"] = {
                "from": versus,
                "n_shared": int(len(mine)),
                **{
                    k: {
                        "value": float(p_mine[k] - p_base[k]),
                        "interval_95": interval(b_mine[k] - b_base[k]),
                    }
                    for k in METRICS
                },
            }
        row["by_gene"] = {g: point(err[arm_genes == g]) for g in gene_names}
        arms[name] = row
    report["arms"] = arms
    report["context"] = {
        name: {"table": table, "stage": stage, **point(errors(tables[table], stage))}
        for name, table, stage in CONTEXT
    }

    # 4. Per-variant movement between the mapping-fixed reader and all changes.
    final = fixed[KEY + ["canonical_variant", "A_s00", "U_lit_s00", "G_s00"]].copy()
    for stage in ("s04", "s08"):
        for col in ("A", "U_lit", "G"):
            final[f"{col}_{stage}"] = fixed[f"{col}_{stage}"]
        final[f"error_pp_{stage}"] = errors(fixed, stage)
    final["reference_pct"] = fixed["final_pen_mis_s00"] * 100
    final["abs_change_pp"] = final["error_pp_s08"].abs() - final["error_pp_s04"].abs()
    final.sort_values("abs_change_pp").round(3).to_csv(
        OUT / "per_variant_change.csv", index=False
    )
    shrank, grew = final["abs_change_pp"] <= -5, final["abs_change_pp"] >= 5
    report["all_changes_vs_mapping_fixed"] = {
        "variants_error_shrank_5pp": int(shrank.sum()),
        "variants_error_grew_5pp": int(grew.sum()),
        "by_gene_shrank_5pp": {
            g: int((shrank & (final["gene"] == g)).sum()) for g in gene_names
        },
        "by_gene_grew_5pp": {
            g: int((grew & (final["gene"] == g)).sum()) for g in gene_names
        },
    }
    report["above_20pp_after_all_changes"] = (
        final[final["error_pp_s08"] > LARGE]
        .sort_values("error_pp_s08", ascending=False)
        .drop(columns=["gold_unit_id"])
        .round(2)
        .to_dict(orient="records")
    )
    (OUT / "penetrance_comparison.json").write_text(
        json.dumps(report, indent=1) + "\n", encoding="utf-8"
    )

    c = report["control_reproduces_published"]
    print("published s04:", c["published"])
    print("control   s04:", c["control"])
    print("  counts differing:", c["count_columns_differing"])
    print("  max diff pp:", c["max_abs_difference_pp"])
    still = inputs.pop("gnomad_still_differs_fixed")
    print("mapping fix inputs:", json.dumps(inputs))
    for stage, rows in still.items():
        print(f"  gnomAD still differs reference vs {stage}: {len(rows)}", rows[:12])
    inputs["gnomad_still_differs_fixed"] = still
    for row in arms.values():
        iv = row["interval_95"]
        print(
            f"{row['label']:38s} MAE {row['mae_pp']:.2f} "
            f"[{iv['mae_pp'][0]:.2f}, {iv['mae_pp'][1]:.2f}]"
            f" | >20pp {row['n_large']} (below {row['n_large_below']} "
            f"{iv['n_large_below']}, above {row['n_large_above']} "
            f"{iv['n_large_above']}) | within 10pp {row['pct_within_10pp']:.1f}%"
        )
        ch = row.get("change")
        if ch:
            print(
                f"{'':38s} vs {ch['from']} (n={ch['n_shared']}): "
                f"MAE {ch['mae_pp']['value']:+.2f} "
                f"{[round(x, 2) for x in ch['mae_pp']['interval_95']]}, >20pp "
                f"{ch['n_large']['value']:+.0f} {ch['n_large']['interval_95']}"
            )
        print(
            f"{'':38s} by gene MAE: "
            + ", ".join(f"{g} {v['mae_pp']:.2f}" for g, v in row["by_gene"].items())
        )
    print("context:", report["context"])
    print("movement:", report["all_changes_vs_mapping_fixed"])
    figure(report)
    return 0


def figure(report: dict) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    blue, red, ink, muted, grid = "#257de0", "#ec4647", "#191919", "#666666", "#e6e6e6"
    arms = report["arms"]
    names = list(arms)[::-1]
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 9.5, "svg.fonttype": "none"}
    )
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(10.4, 0.52 * len(names) + 0.95),
        sharey=True,
        gridspec_kw={"width_ratios": [1, 1.3]},
    )
    top_mae = max(arms[n]["interval_95"]["mae_pp"][1] for n in names)
    top_low = max(arms[n]["interval_95"]["n_large_below"][1] for n in names)
    top_high = max(arms[n]["interval_95"]["n_large_above"][1] for n in names)
    pad = 0.035 * (top_low + top_high)
    for i, name in enumerate(names):
        row = arms[name]
        lo, hi = row["interval_95"]["mae_pp"]
        ax1.plot([lo, hi], [i, i], color=ink, lw=1)
        for end in (lo, hi):
            ax1.plot([end, end], [i - 0.09, i + 0.09], color=ink, lw=1)
        ax1.plot(row["mae_pp"], i, "o", color=blue, ms=7, mec="white", mew=1)
        ax1.text(hi + 0.03 * top_mae, i, f"{row['mae_pp']:.1f}", va="center", color=ink)
        below, above = row["n_large_below"], row["n_large_above"]
        ax2.barh(i, -below, height=0.46, color=blue)
        ax2.barh(i, above, height=0.46, color=red)
        b_lo, b_hi = row["interval_95"]["n_large_below"]
        a_lo, a_hi = row["interval_95"]["n_large_above"]
        ax2.plot([-b_hi, -b_lo], [i, i], color=ink, lw=1)
        ax2.plot([a_lo, a_hi], [i, i], color=ink, lw=1)
        ax2.text(-b_hi - pad, i, f"{below}", va="center", ha="right", color=ink)
        ax2.text(a_hi + pad, i, f"{above}", va="center", ha="left", color=ink)
    ax1.set_yticks(range(len(names)), [arms[n]["label"] for n in names])
    ax1.set_xlabel("Mean absolute error (percentage points)")
    ax1.set_xlim(0, top_mae * 1.16)
    ax2.set_xlim(-top_low - 5 * pad, top_high + 4 * pad)
    ax2.axvline(0, color=muted, lw=0.9)
    step = 100 if top_low > 250 else 50
    ticks = [-t for t in range(0, int(top_low) + step, step) if t <= top_low + 2 * pad]
    ax2.set_xticks(ticks, [str(abs(t)) for t in ticks])
    ax2.set_xlabel("Variants more than 20 points from the reference (n)")
    ax2.legend(
        handles=[
            Patch(color=blue, label="Automated lower"),
            Patch(color=red, label="Automated higher"),
        ],
        loc="lower left",
        bbox_to_anchor=(0.0, 1.0),
        ncols=2,
        frameon=False,
        handlelength=1.1,
        columnspacing=1.6,
        borderaxespad=0.2,
    )
    for ax in (ax1, ax2):
        ax.set_ylim(-0.6, len(names) - 0.4)
        ax.xaxis.grid(True, color=grid, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0, colors=ink)
        ax.tick_params(axis="x", length=3, colors=muted)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(muted)
        ax.xaxis.label.set_color(ink)
    fig.tight_layout(w_pad=2.2)
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"penetrance_by_arm.{ext}", dpi=220, facecolor="white")


if __name__ == "__main__":
    raise SystemExit(main())
