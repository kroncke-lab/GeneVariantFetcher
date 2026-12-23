#!/usr/bin/env python3
"""Score every replay arm against the reference with one set of definitions.

Arms are named score directories (each holding ``<GENE>/discrepancies.csv``).
The first arm is the baseline; every later arm gets its change from the
baseline with a paired, publication-clustered bootstrap interval.

Usage: compare_all_arms.py <out_json> name=<scores_dir> [name=<scores_dir> ...]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GENES = ["RYR2", "KCNH2", "KCNQ1", "SCN5A"]
N_BOOT = 4000
SEED = 20261220


def load(scores: Path) -> pd.DataFrame:
    frames = []
    for g in GENES:
        df = pd.read_csv(
            scores / g / "discrepancies.csv", dtype=str, keep_default_na=False
        )
        df.insert(0, "gene", g)
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    for col in (
        "excel_affected",
        "sqlite_affected",
        "sqlite_carriers_total",
        "sqlite_unaffected",
    ):
        df[col] = pd.to_numeric(
            df[col].replace({"": None, "None": None, "nan": None}), errors="coerce"
        )
    df["gold_row"] = df["missing_in_excel"].str.lower() != "true"
    df["matched"] = (
        df["gold_row"]
        & (df["missing_in_sqlite"].str.lower() != "true")
        & (df["match_type"].replace("", "none") != "none")
    )
    return df


def per_paper(df: pd.DataFrame) -> pd.DataFrame:
    """Per gene-publication sums of the row-level quantities."""
    g = df[df["gold_row"] & df["excel_affected"].notna()].copy()
    supplied = g["matched"] & g["sqlite_affected"].notna()
    a = g["sqlite_affected"].where(supplied)
    g["captured"] = (
        np.minimum(a, g["excel_affected"]).where(g["excel_affected"] > 0).fillna(0)
    )
    g["beyond"] = np.maximum(a - g["excel_affected"], 0).fillna(0)
    g["exact"] = (a == g["excel_affected"]).astype(int)
    g["over_row"] = (a > g["excel_affected"]).astype(int)
    g["reference_affected"] = (
        g["excel_affected"].where(g["excel_affected"] > 0).fillna(0)
    )
    g["rows"] = 1
    cols = ["captured", "beyond", "exact", "over_row", "reference_affected", "rows"]
    return g.groupby(["gene", "pmid"])[cols].sum()


def main() -> int:
    out = Path(sys.argv[1])
    arms = [a.split("=", 1) for a in sys.argv[2:]]
    frames = {name: load(Path(path)) for name, path in arms}
    papers = {name: per_paper(df) for name, df in frames.items()}
    base_name = arms[0][0]
    index = papers[base_name].index
    for name, p in papers.items():
        assert p.index.equals(index), f"{name}: reference rows differ from {base_name}"
    rng = np.random.default_rng(SEED)
    draws = rng.integers(0, len(index), size=(N_BOOT, len(index)))
    report: dict = {"baseline": base_name, "publications": int(len(index)), "arms": {}}
    base = papers[base_name]
    for name, _ in arms:
        df, p = frames[name], papers[name]
        row = {
            "reference_rows": int(df["gold_row"].sum()),
            "identity_matches": int(df["matched"].sum()),
            "rows_without_reference_row": int((~df["gold_row"]).sum()),
            "reference_rows_with_affected": int(p["rows"].sum()),
            "reference_affected_total": float(p["reference_affected"].sum()),
            "affected_captured": float(p["captured"].sum()),
            "affected_captured_pct": float(
                100 * p["captured"].sum() / p["reference_affected"].sum()
            ),
            "exact_affected_rows": int(p["exact"].sum()),
            "affected_beyond_reference": float(p["beyond"].sum()),
            "rows_over_reference": int(p["over_row"].sum()),
        }
        resampled = p[["captured", "reference_affected"]].to_numpy(dtype=float)[draws]
        pct = 100 * resampled[:, :, 0].sum(axis=1) / resampled[:, :, 1].sum(axis=1)
        row["affected_captured_pct_interval_95"] = [
            float(np.percentile(pct, 2.5)),
            float(np.percentile(pct, 97.5)),
        ]
        if name != base_name:
            delta = (p - base)[["captured", "beyond", "exact", "over_row"]]
            changed = int((delta != 0).any(axis=1).sum())
            vals = delta.to_numpy(dtype=float)
            sums = vals[draws].sum(axis=1)
            row["change_from_baseline"] = {
                "publications_changed": changed,
                **{
                    col: {
                        "value": float(vals[:, i].sum()),
                        "interval_95": [
                            float(np.percentile(sums[:, i], 2.5)),
                            float(np.percentile(sums[:, i], 97.5)),
                        ],
                    }
                    for i, col in enumerate(delta.columns)
                },
            }
        report["arms"][name] = row
    out.write_text(json.dumps(report, indent=1), encoding="utf-8")
    for name, row in report["arms"].items():
        print(
            f"{name:28s} id={row['identity_matches']} extras={row['rows_without_reference_row']} "
            f"captured={row['affected_captured']:.0f} ({row['affected_captured_pct']:.1f}%) "
            f"exact={row['exact_affected_rows']} beyond={row['affected_beyond_reference']:.0f} "
            f"over_rows={row['rows_over_reference']}"
        )
        ch = row.get("change_from_baseline")
        if ch:
            print(
                f"{'':28s} vs baseline: papers={ch['publications_changed']} "
                f"captured {ch['captured']['value']:+.0f} {ch['captured']['interval_95']} "
                f"beyond {ch['beyond']['value']:+.0f} {ch['beyond']['interval_95']}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
