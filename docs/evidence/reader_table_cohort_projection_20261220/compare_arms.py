#!/usr/bin/env python3
"""Compare the projection-off and projection-on replay arms against the reference.

Usage: compare_arms.py <replay_root> <frozen_stage04_scores> [out_json]
"""

from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(sys.argv[1])
FROZEN = Path(sys.argv[2])
OUT = Path(sys.argv[3]) if len(sys.argv) > 3 else ROOT / "comparison.json"
GENES = ["RYR2", "KCNH2", "KCNQ1", "SCN5A"]
RNG = np.random.default_rng(20261220)
N_BOOT = 4000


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
        "excel_carriers_total",
        "excel_affected",
        "excel_unaffected",
        "sqlite_carriers_total",
        "sqlite_affected",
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


def gold_key(df: pd.DataFrame) -> pd.Series:
    base = (
        df["gene"]
        + "|"
        + df["pmid"]
        + "|"
        + df["excel_variant_norm"]
        + "|"
        + df["excel_variant_raw"]
    )
    return base + "#" + base.groupby(base).cumcount().astype(str)


def summarise(df: pd.DataFrame, a_col: str = "sqlite_affected") -> dict:
    g = df[df["gold_row"] & df["excel_affected"].notna()]
    sup = g[g["matched"] & g[a_col].notna()]
    exact = int((sup[a_col] == sup["excel_affected"]).sum())
    pos = g[g["excel_affected"] > 0]
    pos_sup = pos[pos["matched"] & pos[a_col].notna()]
    captured = float(np.minimum(pos_sup[a_col], pos_sup["excel_affected"]).sum())
    over = float(np.maximum(sup[a_col] - sup["excel_affected"], 0).sum())
    return {
        "reference_rows_with_affected": int(len(g)),
        "supplied": int(len(sup)),
        "exact": exact,
        "exact_of_reference_rows": exact / len(g),
        "exact_given_supplied": exact / len(sup) if len(sup) else None,
        "reference_affected_total": float(pos["excel_affected"].sum()),
        "affected_captured_row_capped": captured,
        "affected_beyond_reference": over,
        "rows_over_reference": int((sup[a_col] > sup["excel_affected"]).sum()),
    }


def boot(per_paper: pd.DataFrame, num: str, den: str | None = None) -> list[float]:
    vals = per_paper[[num] + ([den] if den else [])].to_numpy(dtype=float)
    idx = RNG.integers(0, len(vals), size=(N_BOOT, len(vals)))
    sums = vals[idx].sum(axis=1)
    stat = sums[:, 0] / sums[:, 1] if den else sums[:, 0]
    return [float(np.percentile(stat, 2.5)), float(np.percentile(stat, 97.5))]


def main() -> int:
    off = load(ROOT / "projection_off" / "recall_scores")
    on = load(ROOT / "projection_on" / "recall_scores")
    frozen = load(FROZEN)
    report: dict = {}

    # 1. Is the off arm the frozen stage-04 result?
    def sig(df):
        g = df[df["gold_row"]].copy()
        g["k"] = gold_key(g)
        return g.set_index("k")[
            ["matched", "sqlite_carriers_total", "sqlite_affected", "sqlite_unaffected"]
        ]

    s_off, s_fro, s_on = sig(off), sig(frozen), sig(on)
    common = s_off.index.intersection(s_fro.index)
    diff = s_off.loc[common].fillna(-999).ne(s_fro.loc[common].fillna(-999)).any(axis=1)
    report["off_vs_frozen_stage04"] = {
        "reference_rows_off": int(len(s_off)),
        "reference_rows_frozen": int(len(s_fro)),
        "rows_in_both": int(len(common)),
        "rows_differing": int(diff.sum()),
        "matched_off": int(s_off["matched"].sum()),
        "matched_frozen": int(s_fro["matched"].sum()),
        "extras_off": int((~off["gold_row"]).sum()),
        "extras_frozen": int((~frozen["gold_row"]).sum()),
    }

    # 2. Identity and extras must not move between arms.
    report["identity"] = {
        "matched_off": int(off["matched"].sum()),
        "matched_on": int(on["matched"].sum()),
        "extras_off": int((~off["gold_row"]).sum()),
        "extras_on": int((~on["gold_row"]).sum()),
    }

    # 3. Row-level change on reference rows.
    assert list(s_off.index) == list(s_on.index) or set(s_off.index) == set(s_on.index)
    j = s_off.join(s_on, lsuffix="_off", rsuffix="_on")
    g_on = on[on["gold_row"]].copy()
    g_on["k"] = gold_key(g_on)
    meta = g_on.set_index("k")[
        [
            "gene",
            "pmid",
            "excel_variant_raw",
            "excel_affected",
            "excel_carriers_total",
            "excel_unaffected",
        ]
    ]
    j = j.join(meta)
    changed = j[
        j["sqlite_affected_off"].fillna(-999) != j["sqlite_affected_on"].fillna(-999)
    ].copy()
    other_changed = j[
        (
            j["sqlite_carriers_total_off"].fillna(-999)
            != j["sqlite_carriers_total_on"].fillna(-999)
        )
        | (
            j["sqlite_unaffected_off"].fillna(-999)
            != j["sqlite_unaffected_on"].fillna(-999)
        )
        | (j["matched_off"] != j["matched_on"])
    ]
    report["rows_with_other_fields_changed"] = int(len(other_changed))
    report["rows_affected_changed_from_non_null"] = int(
        changed["sqlite_affected_off"].notna().sum()
    )

    proj = json.loads((ROOT / "projected_rows.json").read_text())
    tiers_by_paper = defaultdict(Counter)
    for r in proj:
        tiers_by_paper[(r["gene"], str(r["pmid"]))][r.get("tier") or "?"] += 1
    changed["tier"] = [
        "+".join(sorted(tiers_by_paper.get((g, p), {"(merge)": 1})))
        for g, p in zip(changed["gene"], changed["pmid"])
    ]

    def verdict(r):
        ref, new = r["excel_affected"], r["sqlite_affected_on"]
        if pd.isna(new):
            return "now_null"
        if pd.isna(ref):
            return "reference_has_no_affected"
        if new == ref:
            return "exact"
        return "over" if new > ref else "under"

    changed["verdict"] = changed.apply(verdict, axis=1)
    changed["recovered"] = np.minimum(
        changed["sqlite_affected_on"], changed["excel_affected"]
    ).fillna(0)
    changed["beyond"] = np.maximum(
        changed["sqlite_affected_on"] - changed["excel_affected"].fillna(0), 0
    ).fillna(0)
    report["projected_reference_rows"] = {
        "rows": int(len(changed)),
        "papers": int(changed.groupby(["gene", "pmid"]).ngroups),
        "by_verdict": changed["verdict"].value_counts().to_dict(),
        "affected_recovered": float(changed["recovered"].sum()),
        "affected_beyond_reference": float(changed["beyond"].sum()),
    }
    by_tier = {}
    for tier, grp in changed.groupby("tier"):
        by_tier[tier] = {
            "rows": int(len(grp)),
            "papers": int(grp.groupby(["gene", "pmid"]).ngroups),
            "by_verdict": grp["verdict"].value_counts().to_dict(),
            "affected_recovered": float(grp["recovered"].sum()),
            "affected_beyond_reference": float(grp["beyond"].sum()),
        }
    report["by_tier"] = by_tier
    per_paper = (
        changed.groupby(["gene", "pmid", "tier"])
        .agg(
            rows=("verdict", "size"),
            exact=("verdict", lambda s: int((s == "exact").sum())),
            over=("verdict", lambda s: int((s == "over").sum())),
            under=("verdict", lambda s: int((s == "under").sum())),
            recovered=("recovered", "sum"),
            beyond=("beyond", "sum"),
        )
        .reset_index()
        .sort_values("recovered", ascending=False)
    )
    per_paper.to_csv(OUT.with_name("projected_by_paper.csv"), index=False)
    changed.reset_index().to_csv(
        OUT.with_name("projected_reference_rows.csv"), index=False
    )
    report["top_papers"] = per_paper.head(25).to_dict(orient="records")
    report["papers_with_over"] = (
        per_paper[per_paper["over"] > 0]
        .sort_values("beyond", ascending=False)
        .head(25)
        .to_dict(orient="records")
    )

    # 4. Extra rows (no reference row) that received a projected affected count.
    def extras(df):
        e = df[~df["gold_row"]].copy()
        base = (
            e["gene"]
            + "|"
            + e["pmid"]
            + "|"
            + e["sqlite_variant_norm"]
            + "|"
            + e["sqlite_variant_raw"]
        )
        e["k"] = base + "#" + base.groupby(base).cumcount().astype(str)
        return e.set_index("k")

    e_off, e_on = extras(off), extras(on)
    ce = e_on.index.intersection(e_off.index)
    newly = e_on.loc[ce][
        e_off.loc[ce, "sqlite_affected"].isna()
        & e_on.loc[ce, "sqlite_affected"].notna()
    ]
    report["projected_rows_without_reference_row"] = {
        "rows": int(len(newly)),
        "affected_sum": float(newly["sqlite_affected"].sum()),
        "papers": int(newly.groupby(["gene", "pmid"]).ngroups),
    }

    # 5. Headline before/after and the blanket counterfactual from the pasted proposal.
    blanket = off.copy()
    fill = (
        blanket["matched"]
        & blanket["sqlite_affected"].isna()
        & blanket["sqlite_carriers_total"].notna()
        & blanket["sqlite_unaffected"].isna()
    )
    blanket.loc[fill, "sqlite_affected"] = blanket.loc[fill, "sqlite_carriers_total"]
    arms = {"reader_as_run": off, "guarded_projection": on}
    sens = {}
    for name in ("allow_association_caption", "allow_registry"):
        scores = ROOT / "sensitivity" / name / "recall_scores"
        if (scores / "RYR2" / "discrepancies.csv").exists():
            sens[name] = load(scores)
            arms[name] = sens[name]
    arms["blanket_carriers_to_affected"] = blanket

    # What each relaxed ruling adds on top of the guarded projection, by paper.
    report["sensitivity"] = {}
    for name, df in sens.items():
        s_new = sig(df)
        jj = s_on.join(s_new, lsuffix="_base", rsuffix="_new").join(meta)
        ch = jj[
            jj["sqlite_affected_base"].fillna(-999)
            != jj["sqlite_affected_new"].fillna(-999)
        ].copy()
        ref, newv = ch["excel_affected"], ch["sqlite_affected_new"]
        ch["verdict"] = np.select(
            [newv.isna(), ref.isna(), newv == ref, newv > ref],
            ["now_null", "reference_has_no_affected", "exact", "over"],
            default="under",
        )
        ch["recovered"] = np.minimum(newv, ref).fillna(0)
        ch["beyond"] = np.maximum(newv - ref.fillna(0), 0).fillna(0)
        pp = (
            ch.groupby(["gene", "pmid"])
            .agg(
                rows=("verdict", "size"),
                exact=("verdict", lambda v: int((v == "exact").sum())),
                over=("verdict", lambda v: int((v == "over").sum())),
                under=("verdict", lambda v: int((v == "under").sum())),
                recovered=("recovered", "sum"),
                beyond=("beyond", "sum"),
            )
            .reset_index()
            .sort_values("recovered", ascending=False)
        )
        pp.to_csv(OUT.with_name(f"sensitivity_{name}_by_paper.csv"), index=False)
        report["sensitivity"][name] = {
            "rows_changed": int(len(ch)),
            "rows_changed_from_non_null": int(ch["sqlite_affected_base"].notna().sum()),
            "papers": int(len(pp)),
            "by_verdict": ch["verdict"].value_counts().to_dict(),
            "affected_recovered": float(ch["recovered"].sum()),
            "affected_beyond_reference": float(ch["beyond"].sum()),
            "matched_base": int(s_on["matched"].sum()),
            "matched_new": int(s_new["matched"].sum()),
            "by_paper": pp.head(40).to_dict(orient="records"),
        }
        print(f"\nSENSITIVITY {name}")
        print(pp.head(40).to_string(index=False))
    report["arms"] = {name: summarise(df) for name, df in arms.items()}

    # Paper-cluster bootstrap. One publication is one cluster even when it is
    # scored under two genes, and every arm is resampled with the same draw so
    # the change from the reader-as-run arm is a paired difference.
    per_pmid = {}
    for name, df in arms.items():
        g = df[df["gold_row"] & df["excel_affected"].notna()].copy()
        sup = g["matched"] & g["sqlite_affected"].notna()
        g["exact"] = (sup & (g["sqlite_affected"] == g["excel_affected"])).astype(float)
        g["n"] = 1.0
        g["ref_pos"] = g["excel_affected"].clip(lower=0)
        g["cap"] = np.where(
            sup, np.minimum(g["sqlite_affected"], g["excel_affected"]), 0.0
        )
        g["beyond"] = np.where(
            sup, np.maximum(g["sqlite_affected"] - g["excel_affected"], 0), 0.0
        )
        per_pmid[name] = g.groupby("pmid")[
            ["exact", "n", "ref_pos", "cap", "beyond"]
        ].sum()
    index = per_pmid["reader_as_run"].index
    draws = RNG.integers(0, len(index), size=(N_BOOT, len(index)))
    base = per_pmid["reader_as_run"].loc[index].to_numpy(dtype=float)
    base_s = base[draws].sum(axis=1)  # (N_BOOT, 5): exact, n, ref_pos, cap, beyond

    def pct(v):
        return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]

    ci = {}
    for name, pp in per_pmid.items():
        arr = pp.reindex(index).fillna(0.0).to_numpy(dtype=float)
        tot = arr.sum(axis=0)
        bs = arr[draws].sum(axis=1)
        ci[name] = {
            "publications": int(len(index)),
            "point_exact": float(tot[0] / tot[1]),
            "point_share_captured": float(tot[3] / tot[2]),
            "point_beyond": float(tot[4]),
            "exact_of_reference_rows": pct(bs[:, 0] / bs[:, 1]),
            "share_of_reference_affected_captured": pct(bs[:, 3] / bs[:, 2]),
            "affected_beyond_reference": pct(bs[:, 4]),
            "delta_point_share_captured": float(
                tot[3] / tot[2] - base.sum(axis=0)[3] / base.sum(axis=0)[2]
            ),
            "delta_share_captured": pct(
                bs[:, 3] / bs[:, 2] - base_s[:, 3] / base_s[:, 2]
            ),
            "delta_point_captured_n": float(tot[3] - base.sum(axis=0)[3]),
            "delta_captured_n": pct(bs[:, 3] - base_s[:, 3]),
            "delta_point_exact_rows": float(tot[0] - base.sum(axis=0)[0]),
            "delta_exact_rows": pct(bs[:, 0] - base_s[:, 0]),
            "delta_point_beyond": float(tot[4] - base.sum(axis=0)[4]),
            "delta_beyond": pct(bs[:, 4] - base_s[:, 4]),
            "publications_changed": int(
                (
                    (arr[:, 3] != base[:, 3])
                    | (arr[:, 4] != base[:, 4])
                    | (arr[:, 0] != base[:, 0])
                ).sum()
            ),
        }
    report["bootstrap_95"] = ci

    OUT.write_text(json.dumps(report, indent=1, default=str), encoding="utf-8")
    print(
        json.dumps(
            {
                k: v
                for k, v in report.items()
                if k not in ("top_papers", "papers_with_over")
            },
            indent=1,
            default=str,
        )
    )
    print("\nTOP PAPERS")
    print(per_paper.head(25).to_string(index=False))
    print("\nPAPERS WITH OVER-COUNTS")
    print(
        per_paper[per_paper["over"] > 0]
        .sort_values("beyond", ascending=False)
        .head(25)
        .to_string(index=False)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
