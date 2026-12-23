#!/usr/bin/env python3
"""Write the corrected Cardiac4 ablation and figure scripts from the originals.

Companion to ``fix_penetrance_scripts.py``. Three more scripts live with the
published penetrance outputs, outside git, under
``results/cardiac4_penetrance_e2e_20261220``: the two figure builders and the
papers-only ablation. They read the tables the corrected scripts regenerate, so
they are corrected the same way: this file reads the originals (kept, with
checksums, in ``results/cardiac4_penetrance_rerun_20261220/original_scripts_backup``),
checks each against its SHA-256, applies the replacements below, each of which
must match exactly once, and writes the result.

What changes:

* **Numbers in figure text come from the tables.** The originals typed counts,
  percentages and ratios into titles, KPI lines and footers. A regenerated table
  would leave them stale, so each is now read from the row it described. On the
  published tables the rewritten text equals the published text except where the
  published text did not match its own table (listed in the README beside this
  file). Two values stay typed: variant recall of the standalone and hybrid
  stages, which comes from the recall benchmark and not from these tables.
* **Ablation crosswalk.** ``match_gold_to_stage_papers_only`` gets the cDNA-string
  guard ``run_stage_b_penetrance_density.py`` has, on under the same condition
  (the handoff's ``allele_resolver`` is not ``original``).
* **Plumbing.** ``PEN_HANDOFF_ROOT`` and ``PEN_E2E_ROOT`` choose the inputs
  (defaults: the published folders); ``PEN_ABLATION_OUT`` and ``PEN_FIG_DIR``
  choose where the ablation and the figures are written, so a check can read
  one folder and write to another.

Usage: fix_downstream_scripts.py <originals_dir> <e2e_dir>
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

ORIGINAL_SHA256 = {
    "build_e2e_penetrance_figures.py": "3fa779ad7392d516",
    "run_papers_only_and_residue_profiles.py": "d9ac721592b29998",
    "build_dotplots_profiles_and_heatmaps.py": "6bc0dd3a0f665ebd",
}


def patch(text: str, edits: list[tuple[str, str]], name: str) -> str:
    for old, new in edits:
        if text.count(old) != 1:
            raise SystemExit(
                f"{name}: expected one match, got {text.count(old)}: {old[:70]!r}"
            )
        text = text.replace(old, new)
    return text


# ---------------------------------------------------------------------------
# build_e2e_penetrance_figures.py
# ---------------------------------------------------------------------------
E2E_FIGURE_EDITS = [
    (
        '3D Penetrance Density -> BayesianPenetranceEstimator PyMC NUTS).\n"""\n',
        '''3D Penetrance Density -> BayesianPenetranceEstimator PyMC NUTS).

Every count, percentage and ratio in a title, KPI line or footer is read from
the tables (2026-12-21), so the text follows a regenerated table. The two
variant-recall values in figure 3 panel B are from the recall benchmark.

PEN_E2E_ROOT: tables to draw (default: the published folder).
PEN_FIG_DIR:  where the figures go (default: figures/ beside the tables).
"""
''',
    ),
    (
        'BASE = REPO / "results" / "cardiac4_penetrance_e2e_20261220"\n'
        'FIG_DIR = BASE / "figures"\n',
        'BASE = Path(os.environ.get("PEN_E2E_ROOT") or REPO / "results" / "cardiac4_penetrance_e2e_20261220")\n'
        'FIG_DIR = Path(os.environ.get("PEN_FIG_DIR") or BASE / "figures")\n',
    ),
    (
        "    assert len(sub) == 1, (stage, gene, universe, stratum, step, len(sub))\n"
        "    return sub.iloc[0]\n",
        '''    assert len(sub) == 1, (stage, gene, universe, stratum, step, len(sub))
    return sub.iloc[0]


S02 = "stage_02_gvf_patched_dec18"
S04 = "stage_04_sol62_standalone_final"
S05 = "stage_05_sol62_hybrid_final"
TRUNCATING = ("nonsense_stop", "frameshift_indel", "splice_canonical", "large_del_dup_exon")


def pooled(tbl: pd.DataFrame, stage: str, step: str, universe: str = "gold_literature", stratum: str = "all") -> pd.Series:
    return lookup(tbl, stage, "POOLED_4GENE", universe, stratum, step)


def pct_change(new: float, old: float) -> float:
    """Signed percent change from old to new."""
    return 100.0 * (float(new) - float(old)) / float(old)


def zero_affected_truncating_rows(stage: str, gene: str = "SCN5A") -> int:
    """Literature truncating rows of a stage's fitted table with no affected carrier."""
    df = pd.read_csv(BASE / "stage_b_densities" / f"{stage}_{gene}_train_stage_ab.csv.gz", low_memory=False)
    lit = df[(df["origin"] != "gnomad_only") & df["variant_class"].isin(TRUNCATING)]
    return int((pd.to_numeric(lit["affected_lit_num"], errors="coerce").fillna(0.0) == 0).sum())


def truncating_prior_pct(pv: pd.DataFrame, key: str, gene: str = "SCN5A") -> float:
    """Median all-class prior over a gene's curated truncating variants, in percent."""
    sub = pv[(pv["gene"] == gene) & (pv["is_gold_lit"] == 1) & (pv["is_truncating"] == 1)]
    return 100.0 * float(sub[f"p_prior_{key}"].median())


def common_polymorphism_note(pv: pd.DataFrame, within_pp: float = 1.0) -> str:
    """How many common variants (popmax >= 5%) the standalone stage puts near the reference."""
    common = pv[pv["is_common_af05"] == 1]
    gap = (common["final_pen_s04"] - common["final_pen_s00"]).abs() * 100.0
    far = common[gap >= within_pp].assign(gap=gap[gap >= within_pp]).sort_values("gap", ascending=False)
    note = (
        f"{int((gap < within_pp).sum())}/{len(common)} common polymorphisms (Popmax >=5%) "
        f"sit within {within_pp:g} pp of Gold"
    )
    if len(far):
        note += "; largest gaps: " + ", ".join(f"{g} {v}" for g, v in zip(far["gene"], far["canonical_variant"]))
    return note + "."
''',
    ),
    # ---- Figure E1 ----
    (
        '        "Zero-leakage stage progression across RYR2, KCNH2, KCNQ1, and SCN5A (n=2,769 curated Gold variants; 17,533 pop-inclusive)",\n',
        "        f\"Zero-leakage stage progression across RYR2, KCNH2, KCNQ1, and SCN5A (n={int(pooled(tbl, S04, 'stage_c_final_posterior')['n']):,} curated Gold variants; "
        "{int(pooled(tbl, S04, 'stage_c_final_posterior', universe='full_pop_inclusive')['n']):,} pop-inclusive)\",\n",
    ),
    (
        """        (f"{s04_b['mae_pp']:.2f} pp (-48%)", "3D Penetrance Density MAE", f"rho={s04_b['spearman_rho']:.3f} · 87.4% within +/-10 pp (vs 9.69 pp gvf)", TEAL),\n""",
        """        (f"{s04_b['mae_pp']:.2f} pp ({pct_change(s04_b['mae_pp'], s02_b['mae_pp']):+.0f}%)", "3D Penetrance Density MAE", f"rho={s04_b['spearman_rho']:.3f} · {s04_b['pct_within_10pp']:.1f}% within +/-10 pp (vs {s02_b['mae_pp']:.2f} pp gvf)", TEAL),\n""",
    ),
    (
        """        (f"{s04_ca['mae_pp']:.2f} pp (-37%)", "Final Bayesian All-Class", f">25 pp errors cut 3.2x (34.2% -> 10.8%); MAD 9.09 pp", VIOLET),\n""",
        """        (f"{s04_ca['mae_pp']:.2f} pp ({pct_change(s04_ca['mae_pp'], s02_ca['mae_pp']):+.0f}%)", "Final Bayesian All-Class", f">25 pp errors cut {s02_ca['pct_gt_25pp'] / s04_ca['pct_gt_25pp']:.1f}x ({s02_ca['pct_gt_25pp']:.1f}% -> {s04_ca['pct_gt_25pp']:.1f}%); MAD {s04_ca['mad_pp']:.2f} pp", VIOLET),\n""",
    ),
    (
        """        (f"{s04_full['mae_pp']:.2f} pp / {s04_full['tier3_concordance_pct']:.1f}%", "Full Pop-Inclusive (17.5k)", f"-36% MAE vs {s02_full['mae_pp']:.2f} pp / {s02_full['tier3_concordance_pct']:.1f}% gvf-run", AMBER),\n""",
        """        (f"{s04_full['mae_pp']:.2f} pp / {s04_full['tier3_concordance_pct']:.1f}%", f"Full Pop-Inclusive ({s04_full['n'] / 1000:.1f}k)", f"{pct_change(s04_full['mae_pp'], s02_full['mae_pp']):+.0f}% MAE vs {s02_full['mae_pp']:.2f} pp / {s02_full['tier3_concordance_pct']:.1f}% gvf-run", AMBER),\n""",
    ),
    (
        '    c.text(104, 789, "Key Insight: 3D density & Bayesian shrinkage cushion misses, while Sol 6.2 cuts error ~40–48% at every stage.", size=12.4, color=NAVY, bold=True)\n',
        """    cuts = [-pct_change(pooled(tbl, S04, stp)["mae_pp"], pooled(tbl, S02, stp)["mae_pp"]) for stp, _ in steps]
    cut_note = (
        f"cuts error {min(cuts):.0f}–{max(cuts):.0f}% at every stage"
        if min(cuts) > 0
        else f"changes error by {-max(cuts):+.0f}% to {-min(cuts):+.0f}% across stages"
    )
    c.text(104, 789, f"Key Insight: 3D density & Bayesian shrinkage cushion misses, while Sol 6.2 {cut_note}.", size=12.4, color=NAVY, bold=True)
""",
    ),
    (
        '    c.text(866, 320, "Sol 6.2 Standalone Final (teal) vs. gvf-run Patched (slate) — wins 4 / 4 cardiac genes", size=13.0, color=SLATE)\n',
        """    wins = sum(
        float(lookup(tbl, S04, g, "gold_literature", "all", "stage_c_missense_only_final")["mae_pp"])
        < float(lookup(tbl, S02, g, "gold_literature", "all", "stage_c_missense_only_final")["mae_pp"])
        for g in GENES
    )
    c.text(866, 320, f"Sol 6.2 Standalone Final (teal) vs. gvf-run Patched (slate) — wins {wins} / {len(GENES)} cardiac genes", size=13.0, color=SLATE)
""",
    ),
    (
        '        "*All 48 PyMC NUTS fits converged cleanly (max R-hat=1.010, 0 divergences, S=10 Beta update). Fixed 3D geometry held constant across all 6 stages."\n',
        """        f"*All {len(betas)} PyMC NUTS fits "
        f"{'converged cleanly ' if betas['max_rhat'].max() <= 1.01 and betas['n_divergences'].sum() == 0 else ''}"
        f"(max R-hat={betas['max_rhat'].max():.3f}, {int(betas['n_divergences'].sum())} divergences, S=10 Beta update). "
        f"Fixed 3D geometry held constant across all {betas['stage_id'].nunique()} stages."
""",
    ),
    # ---- Figure E2 ----
    (
        '        "Variant-level posterior penetrance (n=2,019 aligned missense): Sol 6.2 Standalone Final (teal) vs. gvf-run Patched (slate)",\n',
        "        f\"Variant-level posterior penetrance (n={int(pooled(tbl, S04, 'stage_c_missense_only_final')['n']):,} aligned missense): Sol 6.2 Standalone Final (teal) vs. gvf-run Patched (slate)\",\n",
    ),
    # ---- Figure E3 ----
    (
        "def build_fig_e3(tbl: pd.DataFrame, deck_pdf: PdfPages) -> dict:\n",
        "def build_fig_e3(tbl: pd.DataFrame, pv: pd.DataFrame, deck_pdf: PdfPages) -> dict:\n",
    ),
    (
        "        qa.append(build_fig_e3(tbl, deck_pdf))\n",
        "        qa.append(build_fig_e3(tbl, pv, deck_pdf))\n",
    ),
    (
        """    c.text(88, 176, "A. Final Bayesian Penetrance MAE by Variant Class (All 2,769)", size=19.2, color=NAVY, bold=True)
    c.text(88, 201, "Non-missense >25 pp errors drop 4.3x (55.6% -> 13.0%) with comprehensive non-missense capture", size=13.2, color=SLATE)
""",
        """    nm04 = pooled(tbl, S04, "stage_c_final_posterior", stratum="non_missense")
    nm02 = pooled(tbl, S02, "stage_c_final_posterior", stratum="non_missense")
    c.text(88, 176, f"A. Final Bayesian Penetrance MAE by Variant Class (All {int(pooled(tbl, S04, 'stage_c_final_posterior')['n']):,})", size=19.2, color=NAVY, bold=True)
    c.text(88, 201, f"Non-missense >25 pp errors drop {nm02['pct_gt_25pp'] / nm04['pct_gt_25pp']:.1f}x ({nm02['pct_gt_25pp']:.1f}% -> {nm04['pct_gt_25pp']:.1f}%) with comprehensive non-missense capture", size=13.2, color=SLATE)
""",
    ),
    (
        """        ("missense", "Missense (2,071)"),
        ("non_missense", "ALL Non-Missense (698)"),
        ("subtype_nonsense_stop", "Nonsense / Stop (142)"),
        ("subtype_frameshift_indel", "Frameshift Indel (290)"),
        ("subtype_splice_canonical", "Canonical Splice +/-1/2 (42)"),
        ("subtype_large_del_dup_exon", "Exon Del / Dup / CNV (28)"),
        ("subtype_inframe_indel", "In-Frame Indel (89)"),
        ("subtype_splice_extended_intronic", "Extended Intronic (44)"),
    ]
""",
        """        ("missense", "Missense"),
        ("non_missense", "ALL Non-Missense"),
        ("subtype_nonsense_stop", "Nonsense / Stop"),
        ("subtype_frameshift_indel", "Frameshift Indel"),
        ("subtype_splice_canonical", "Canonical Splice +/-1/2"),
        ("subtype_large_del_dup_exon", "Exon Del / Dup / CNV"),
        ("subtype_inframe_indel", "In-Frame Indel"),
        ("subtype_splice_extended_intronic", "Extended Intronic"),
    ]
    deltas: dict[str, float] = {}
""",
    ),
    (
        '        rg = lookup(tbl, "stage_02_gvf_patched_dec18", "POOLED_4GENE", "gold_literature", st_k, "stage_c_final_posterior")\n',
        '        rg = lookup(tbl, "stage_02_gvf_patched_dec18", "POOLED_4GENE", "gold_literature", st_k, "stage_c_final_posterior")\n'
        "        lbl = f\"{lbl} ({int(rs['n']):,})\"\n",
    ),
    (
        "        delta = vs - vg\n",
        "        delta = vs - vg\n        deltas[st_k] = delta\n",
    ),
    (
        '    c.text(106, 782, "Sol 6.2 beats gvf-run across EVERY variant class (missense -5.9 pp; non-missense -10.4 pp; CNVs -12.9 pp).", size=12.2, color=NAVY, bold=True)\n',
        """    n_better = sum(v < 0 for v in deltas.values())
    scope = "across EVERY variant class" if n_better == len(deltas) else f"in {n_better} of {len(deltas)} variant classes"
    c.text(106, 782, f"Sol 6.2 beats gvf-run {scope} (missense {deltas['missense']:+.1f} pp; non-missense {deltas['non_missense']:+.1f} pp; CNVs {deltas['subtype_large_del_dup_exon']:+.1f} pp).", size=12.2, color=NAVY, bold=True)
""",
    ),
    (
        """    hyb_rows = [
        ("Full-Ref Variant Recall (Discovery)", "82.4%", "88.7%", "+6.4 pp (Hybrid)", VIOLET),
        ("Stage B 3D Density MAE (Pooled)", "5.02 pp", "5.43 pp", "-0.41 pp (Paper)", TEAL),
        ("Stage C Final All-Class MAE", "11.97 pp", "12.84 pp", "-0.87 pp (Paper)", TEAL),
        ("Catastrophic Errors (>25 pp)", "10.8%", "15.7%", "-4.9 pp (Paper)", TEAL),
        ("SCN5A Zero-A Truncating Links", "12 rows", "47 rows (+35)", "Dilutes prior", CORAL),
        ("SCN5A Truncating Prior (Gold 58.2%)", "39.9%", "33.6%", "+6.3 pp closer", TEAL),
    ]
""",
        """    def paper_vs_hybrid(step: str, col: str, unit: str, fmt: str) -> tuple[str, str, str, str]:
        v4, v5 = float(pooled(tbl, S04, step)[col]), float(pooled(tbl, S05, step)[col])
        d = v4 - v5
        return f"{v4:{fmt}}{unit}", f"{v5:{fmt}}{unit}", f"{d:+{fmt}} pp ({'Paper' if d < 0 else 'Hybrid'})", TEAL if d < 0 else VIOLET

    z4, z5 = zero_affected_truncating_rows(S04), zero_affected_truncating_rows(S05)
    t0, t4, t5 = (truncating_prior_pct(pv, k) for k in ("s00", "s04", "s05"))
    closer = abs(t0 - t5) - abs(t0 - t4)
    hyb_rows = [
        # Variant recall is from the recall benchmark, not from these tables.
        ("Full-Ref Variant Recall (Discovery)", "82.4%", "88.7%", "+6.4 pp (Hybrid)", VIOLET),
        ("Stage B 3D Density MAE (Pooled)", *paper_vs_hybrid("stage_b_density_loo", "mae_pp", " pp", ".2f")),
        ("Stage C Final All-Class MAE", *paper_vs_hybrid("stage_c_final_posterior", "mae_pp", " pp", ".2f")),
        ("Catastrophic Errors (>25 pp)", *paper_vs_hybrid("stage_c_final_posterior", "pct_gt_25pp", "%", ".1f")),
        ("SCN5A Zero-A Truncating Links", f"{z4} rows", f"{z5} rows ({z5 - z4:+d})", "Dilutes prior" if z5 > z4 else "No added links", CORAL if z5 > z4 else TEAL),
        (f"SCN5A Truncating Prior (Gold {t0:.1f}%)", f"{t4:.1f}%", f"{t5:.1f}%", f"+{closer:.1f} pp closer" if closer > 0 else f"{-closer:.1f} pp farther", TEAL if closer > 0 else VIOLET),
    ]
""",
    ),
    (
        """    c.text(860, 520, "C. Bayesian Prior Rescue on Missed Literature Variants (n=734)", size=18.5, color=NAVY, bold=True)
    c.text(860, 544, "Even when Sol 6.2 misses a variant, 3D density + AlphaMissense cuts error 55%", size=12.8, color=SLATE)

    r_miss_a = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "missed_in_stage_lit", "stage_a_eb_posterior")
    r_miss_c = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "missed_in_stage_lit", "stage_c_final_posterior")
    r_rec_a = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "recovered_in_stage_lit", "stage_a_eb_posterior")
    r_rec_c = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "recovered_in_stage_lit", "stage_c_final_posterior")

    rescue_bars = [
        ("Missed Variants (n=734)\\nStage A EB (no 3D prior)", float(r_miss_a["mae_pp"]), float(r_miss_a["tier3_concordance_pct"]), CORAL),
        ("Missed Variants (n=734)\\nStage C Bayesian (3D + AM)", float(r_miss_c["mae_pp"]), float(r_miss_c["tier3_concordance_pct"]), AMBER),
        ("Recovered Variants (n=2,035)\\nStage A EB (counts + gnomAD)", float(r_rec_a["mae_pp"]), float(r_rec_a["tier3_concordance_pct"]), BLUE),
        ("Recovered Variants (n=2,035)\\nStage C Bayesian (Full Model)", float(r_rec_c["mae_pp"]), float(r_rec_c["tier3_concordance_pct"]), TEAL),
    ]
""",
        """    r_miss_a = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "missed_in_stage_lit", "stage_a_eb_posterior")
    r_miss_c = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "missed_in_stage_lit", "stage_c_final_posterior")
    r_rec_a = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "recovered_in_stage_lit", "stage_a_eb_posterior")
    r_rec_c = lookup(tbl, "stage_04_sol62_standalone_final", "POOLED_4GENE", "gold_literature", "recovered_in_stage_lit", "stage_c_final_posterior")
    n_miss, n_rec = int(r_miss_a["n"]), int(r_rec_a["n"])
    rescue = -pct_change(r_miss_c["mae_pp"], r_miss_a["mae_pp"])

    c.text(860, 520, f"C. Bayesian Prior Rescue on Missed Literature Variants (n={n_miss:,})", size=18.5, color=NAVY, bold=True)
    c.text(860, 544, f"Even when Sol 6.2 misses a variant, 3D density + AlphaMissense {'cuts' if rescue > 0 else 'raises'} error {abs(rescue):.0f}%", size=12.8, color=SLATE)

    rescue_bars = [
        (f"Missed Variants (n={n_miss:,})\\nStage A EB (no 3D prior)", float(r_miss_a["mae_pp"]), float(r_miss_a["tier3_concordance_pct"]), CORAL),
        (f"Missed Variants (n={n_miss:,})\\nStage C Bayesian (3D + AM)", float(r_miss_c["mae_pp"]), float(r_miss_c["tier3_concordance_pct"]), AMBER),
        (f"Recovered Variants (n={n_rec:,})\\nStage A EB (counts + gnomAD)", float(r_rec_a["mae_pp"]), float(r_rec_a["tier3_concordance_pct"]), BLUE),
        (f"Recovered Variants (n={n_rec:,})\\nStage C Bayesian (Full Model)", float(r_rec_c["mae_pp"]), float(r_rec_c["tier3_concordance_pct"]), TEAL),
    ]
""",
    ),
    (
        '        "Technical footnote: 89/91 common polymorphisms (Popmax >=5%) sit <0.1 pp from Gold; Stage C flagged 2 SCN5A VF-ID splits (A29A, S1103Y) for follow-up."\n',
        '        "Technical footnote: " + common_polymorphism_note(pv)\n',
    ),
]


# ---------------------------------------------------------------------------
# ablation_and_residue_profiles/run_papers_only_and_residue_profiles.py
# ---------------------------------------------------------------------------
ABLATION_EDITS = [
    (
        "All outputs are written strictly under:\n"
        "  /Users/kronckbm/GitRepos/GeneVariantFetcher/results/cardiac4_penetrance_e2e_20261220/ablation_and_residue_profiles/\n"
        '"""\n',
        '''All outputs are written strictly under PEN_ABLATION_OUT, by default:
  /Users/kronckbm/GitRepos/GeneVariantFetcher/results/cardiac4_penetrance_e2e_20261220/ablation_and_residue_profiles/
The handoff is read from PEN_HANDOFF_ROOT and the population-inclusive tables
from PEN_E2E_ROOT (defaults: the published folders).

The crosswalk follows the handoff's ``allele_resolver``, as
``run_stage_b_penetrance_density.py`` does: a handoff made with
``protein_all_alleles`` gets the cDNA-string guard in
``match_gold_to_stage_papers_only``; a handoff without the key, or made with
``original``, is matched exactly as published.
"""
''',
    ),
    (
        'HANDOFF_MANIFEST = GVF_REPO / "results/cardiac4_penetrance_handoff_20261220/MANIFEST.json"\n'
        'E2E_ROOT = GVF_REPO / "results/cardiac4_penetrance_e2e_20261220"\n',
        "HANDOFF_MANIFEST = (\n"
        '    Path(os.environ.get("PEN_HANDOFF_ROOT") or GVF_REPO / "results/cardiac4_penetrance_handoff_20261220")\n'
        '    / "MANIFEST.json"\n'
        ")\n"
        'E2E_ROOT = Path(os.environ.get("PEN_E2E_ROOT") or GVF_REPO / "results/cardiac4_penetrance_e2e_20261220")\n',
    ),
    (
        'OUT_DIR = E2E_ROOT / "ablation_and_residue_profiles"\n',
        'OUT_DIR = Path(os.environ.get("PEN_ABLATION_OUT") or E2E_ROOT / "ablation_and_residue_profiles")\n',
    ),
    (
        "def match_gold_to_stage_papers_only(gold_df: pd.DataFrame, stage_df: pd.DataFrame) -> pd.DataFrame:\n"
        '    """Deterministic zero-leakage crosswalk strictly on literature rows (ZERO gnomAD!)."""\n',
        '''def _vf_id_set(rec: dict[str, Any]) -> frozenset[int]:
    """Every warehouse allele of one handoff row (handoffs before 2026-12-20 list one)."""
    raw = rec.get("vf_variant_ids")
    if raw is None or pd.isna(raw) or not str(raw).strip():
        raw = rec.get("vf_vid_int")
    if raw is None or pd.isna(raw):
        return frozenset()
    return frozenset(int(float(x)) for x in str(raw).split(";") if x.strip())


def _cdna_match_contradicts_labels(gold: dict[str, Any], stage: dict[str, Any]) -> bool:
    """True when two missense labels at different residues resolve to different alleles.

    Same rule, for the same reason, as in ``run_stage_b_penetrance_density.py``:
    the reader's SCN5A E1780G row carried the cDNA string the warehouse holds for
    the allele of reference E1781G, and the label has already decided the allele
    on each side.
    """
    m_gold = P1_MISSENSE_RE.match(str(gold["canon_upper"]))
    m_stage = P1_MISSENSE_RE.match(str(stage["canon_upper"]))
    if not (m_gold and m_stage) or m_gold.group(2) == m_stage.group(2):
        return False
    ids_gold, ids_stage = _vf_id_set(gold), _vf_id_set(stage)
    return bool(ids_gold and ids_stage and ids_gold.isdisjoint(ids_stage))


def match_gold_to_stage_papers_only(
    gold_df: pd.DataFrame, stage_df: pd.DataFrame, consistent_alleles: bool = False
) -> pd.DataFrame:
    """Deterministic zero-leakage crosswalk strictly on literature rows (ZERO gnomAD!).

    ``consistent_alleles`` (set when the handoff resolved alleles from the
    protein label) refuses a cDNA-string match that contradicts the labels.
    """
''',
    ),
    (
        """        elif nc and nc in lit_by_c:
            matched_rec = lit_by_c[nc]
            mtype = "lit_to_lit_hgvsc"
""",
        """        elif (
            nc
            and nc in lit_by_c
            and not (consistent_alleles and _cdna_match_contradicts_labels(g, lit_by_c[nc]))
        ):
            matched_rec = lit_by_c[nc]
            mtype = "lit_to_lit_hgvsc"
""",
    ),
    (
        "    manifest = json.loads(HANDOFF_MANIFEST.read_text())\n"
        '    stages_by_id = {st["stage_id"]: st for st in manifest["stages"]}\n',
        "    manifest = json.loads(HANDOFF_MANIFEST.read_text())\n"
        '    stages_by_id = {st["stage_id"]: st for st in manifest["stages"]}\n'
        '    allele_resolver = manifest.get("allele_resolver", "original")\n'
        '    consistent_alleles = allele_resolver != "original"\n'
        '    print(f"Handoff allele resolver: {allele_resolver}", flush=True)\n',
    ),
    (
        "            cw = match_gold_to_stage_papers_only(gold_papers_univ[gene], stage_df)\n",
        "            cw = match_gold_to_stage_papers_only(\n"
        "                gold_papers_univ[gene], stage_df, consistent_alleles=consistent_alleles\n"
        "            )\n",
    ),
]


# ---------------------------------------------------------------------------
# ablation_and_residue_profiles/build_dotplots_profiles_and_heatmaps.py
# ---------------------------------------------------------------------------
DOTPLOT_EDITS = [
    (
        "  7. Residue x Amino-Acid Substitution Difference Heatmaps — 3D Penetrance Density\n"
        '"""\n',
        '''  7. Residue x Amino-Acid Substitution Difference Heatmaps — 3D Penetrance Density

Every count, percentage and ratio in a title, KPI line or footer is read from
the tables (2026-12-21) by ``deck_numbers``, so the text follows a regenerated
table.

PEN_E2E_ROOT:     population-inclusive tables (default: the published folder).
PEN_ABLATION_OUT: ablation tables to draw (default: ablation_and_residue_profiles/
                  under PEN_E2E_ROOT).
PEN_FIG_DIR:      where the figures go (default: figures/ beside the ablation tables).
"""
''',
    ),
    (
        'BASE = REPO / "results" / "cardiac4_penetrance_e2e_20261220" / "ablation_and_residue_profiles"\n'
        'FIG_DIR = BASE / "figures"\n',
        'E2E_BASE = Path(os.environ.get("PEN_E2E_ROOT") or REPO / "results" / "cardiac4_penetrance_e2e_20261220")\n'
        'BASE = Path(os.environ.get("PEN_ABLATION_OUT") or E2E_BASE / "ablation_and_residue_profiles")\n'
        'FIG_DIR = Path(os.environ.get("PEN_FIG_DIR") or BASE / "figures")\n',
    ),
    (
        "    assert len(sub) == 1, (regime, stage_short, gene, step, len(sub))\n"
        "    return sub.iloc[0]\n",
        '''    assert len(sub) == 1, (regime, stage_short, gene, step, len(sub))
    return sub.iloc[0]


NUM: dict = {}


def deck_numbers(pv: pd.DataFrame, tbl: pd.DataFrame, profiles: dict[str, pd.DataFrame]) -> dict:
    """Every number quoted in a title, KPI line or footer, read from the tables."""
    summ = json.loads((BASE / "papers_only_vs_gnomad_summary.json").read_text())
    e2e = pd.read_csv(E2E_BASE / "e2e_stage_comparison_table.csv")
    gold, sol = "stage_00_gold_reference", "stage_04_sol62_standalone_final"

    def e2e_n(universe: str) -> int:
        sub = e2e[
            (e2e["stage_id"] == sol)
            & (e2e["gene"] == "POOLED_4GENE")
            & (e2e["universe"] == universe)
            & (e2e["stratum"] == "all")
            & (e2e["downstream_step"] == "stage_c_final_posterior")
        ]
        assert len(sub) == 1, (universe, len(sub))
        return int(sub.iloc[0]["n"])

    def mu_range(key: str, stages: tuple[str, ...]) -> tuple[float, float]:
        vals = [float(d["empirical_mu_pct"]) for d in summ[key] if d["stage_id"] in stages]
        return min(vals), max(vals)

    def row(regime: str, step: str) -> pd.Series:
        return tbl_row(tbl, regime, "s04", "POOLED_4GENE", step)

    residues = summ["residue_density_profiles_1_to_L"]["POOLED_4GENE"]
    sol_papers = pd.concat([p["density_sol62_papers"] for p in profiles.values()]) * 100.0
    bias = [float(tbl_row(tbl, "papers_only", "s04", g, "stage_b_density_loo")["mean_bias_pp"]) for g in ("KCNH2", "KCNQ1")]
    h558r = pv[(pv["gene"] == "SCN5A") & (pv["canonical_variant"] == "H558R")]["G_s00_gnomad"]
    return {
        "can_den": row("papers_plus_gnomad_canonical", "stage_b_density_loo"),
        "can_fin": row("papers_plus_gnomad_canonical", "stage_c_missense_only_final"),
        "p_den": row("papers_only", "stage_b_density_loo"),
        "g_den": row("papers_plus_gnomad_matched_nlit", "stage_b_density_loo"),
        "p_fin": row("papers_only", "stage_c_missense_only_final"),
        "g_fin": row("papers_plus_gnomad_matched_nlit", "stage_c_missense_only_final"),
        "n_gnomad_only": e2e_n("full_pop_inclusive") - e2e_n("gold_literature"),
        "mu_papers_gold": mu_range("papers_only_empirical_priors", (gold,)),
        "mu_papers_gold_sol": mu_range("papers_only_empirical_priors", (gold, sol)),
        "mu_pop_gold": mu_range("pop_inclusive_empirical_priors", (gold,)),
        "res_n": int(residues["sequence_length"]),
        "res_gnomad": residues["gnomad_sol62_vs_gold"],
        "res_papers": residues["papers_sol62_vs_gold"],
        # Central 95% of residues, to the nearest 5 points.
        "saturation": tuple(int(5 * round(float(sol_papers.quantile(q)) / 5)) for q in (0.025, 0.975)),
        "bias_kcn": (min(bias), max(bias)),
        "h558r_carriers": float(h558r.iloc[0]) if len(h558r) else float("nan"),
    }
''',
    ),
    (
        '        "Without gnomAD, clinical ascertainment compresses priors to 77-93% and destroys rank ordering; adding gnomAD restores rho > 0.91-0.96",\n',
        """        f"Without gnomAD, clinical ascertainment compresses priors to {NUM['mu_papers_gold_sol'][0]:.0f}-{NUM['mu_papers_gold_sol'][1]:.0f}% and destroys rank ordering; "
        f"adding gnomAD restores rho > {min(NUM['g_fin']['spearman_rho'], NUM['g_den']['spearman_rho']):.2f}-{max(NUM['g_fin']['spearman_rho'], NUM['g_den']['spearman_rho']):.2f}",
""",
    ),
    (
        """        (f"{p_den['spearman_rho']:+.2f} -> {g_den['spearman_rho']:+.3f}", "3D Density Rank (rho)", f"MAE {p_den['mae_pp']:.2f} -> {g_den['mae_pp']:.2f} pp · +/-10pp 75% -> 87%", TEAL),
        (f"{p_fin['spearman_rho']:+.2f} -> {g_fin['spearman_rho']:+.3f}", "Final Bayesian Rank (rho)", f"MAE {p_fin['mae_pp']:.2f} -> {g_fin['mae_pp']:.2f} pp · 3-tier 65% -> 79%", BLUE),
        ("77-86% -> 4-17%", "Gold Empirical Prior (mu)", "Papers-Only saturates near 80%; gnomAD restores true spread", VIOLET),
        ("3.06 pp / 96.3%", "All 8,818 Residues (+gnomAD)", "Sol 6.2 within +/-10 pp of Gold (vs 6.36 pp Papers-Only)", AMBER),
""",
        """        (f"{p_den['spearman_rho']:+.2f} -> {g_den['spearman_rho']:+.3f}", "3D Density Rank (rho)", f"MAE {p_den['mae_pp']:.2f} -> {g_den['mae_pp']:.2f} pp · +/-10pp {p_den['pct_within_10pp']:.0f}% -> {g_den['pct_within_10pp']:.0f}%", TEAL),
        (f"{p_fin['spearman_rho']:+.2f} -> {g_fin['spearman_rho']:+.3f}", "Final Bayesian Rank (rho)", f"MAE {p_fin['mae_pp']:.2f} -> {g_fin['mae_pp']:.2f} pp · 3-tier {p_fin['tier3_concordance_pct']:.0f}% -> {g_fin['tier3_concordance_pct']:.0f}%", BLUE),
        (f"{NUM['mu_papers_gold'][0]:.0f}-{NUM['mu_papers_gold'][1]:.0f}% -> {NUM['mu_pop_gold'][0]:.0f}-{NUM['mu_pop_gold'][1]:.0f}%", "Gold Empirical Prior (mu)", "Papers-Only saturates near 80%; gnomAD restores true spread", VIOLET),
        (f"{NUM['res_gnomad']['mae_pp']:.2f} pp / {NUM['res_gnomad']['pct_within_10pp']:.1f}%", f"All {NUM['res_n']:,} Residues (+gnomAD)", f"Sol 6.2 within +/-10 pp of Gold (vs {NUM['res_papers']['mae_pp']:.2f} pp Papers-Only)", AMBER),
""",
    ),
    (
        '        "Diagnostic note: Without gnomAD, KCNH2/KCNQ1 low literature-unaffected capture pushes Sol 6.2 upward (+12-17 pp), and SCN5A H558R lacks its >300k gnomAD anchor."\n',
        """        f"Diagnostic note: Without gnomAD, KCNH2/KCNQ1 low literature-unaffected capture pushes Sol 6.2 upward ({NUM['bias_kcn'][0]:+.0f}-{NUM['bias_kcn'][1]:.0f} pp), "
        f"and SCN5A H558R lacks its >{int(NUM['h558r_carriers'] // 100000) * 100}k gnomAD anchor."
""",
    ),
    (
        '    profiles = {g: pd.read_csv(BASE / f"residue_density_profiles_{g}.csv") for g in GENES}\n',
        '    profiles = {g: pd.read_csv(BASE / f"residue_density_profiles_{g}.csv") for g in GENES}\n'
        "    NUM.update(deck_numbers(pv, tbl, profiles))\n",
    ),
    (
        '            subtitle="Leave-one-variant-out COM sigmoid density (h=3 A; n=2,019 aligned missense) — Sol 6.2 hits 87.4% within +/-10 pp",\n',
        """            subtitle=f"Leave-one-variant-out COM sigmoid density (h=3 A; n={int(NUM['can_den']['n']):,} aligned missense) — Sol 6.2 hits {NUM['can_den']['pct_within_10pp']:.1f}% within +/-10 pp",\n""",
    ),
    (
        '            footer_note="Includes all QC-passing gnomAD r4 joint alleles (14,764 gnomAD-only + curated literature). Fixed 3D geometry held constant across stages.",\n',
        """            footer_note=f"Includes all QC-passing gnomAD r4 joint alleles ({NUM['n_gnomad_only']:,} gnomAD-only + curated literature). Fixed 3D geometry held constant across stages.",\n""",
    ),
    (
        '            subtitle="Literature counts only (n=1,963 aligned missense with A_lit+U_lit>0) — clinical ascertainment compresses scores into upper-right",\n',
        """            subtitle=f"Literature counts only (n={int(NUM['p_fin']['n']):,} aligned missense with A_lit+U_lit>0) — clinical ascertainment compresses scores into upper-right",\n""",
    ),
    (
        '            footer_note="Zero gnomAD alleles included. Compare directly to Papers + All gnomAD (Fig E2): adding gnomAD lifts pooled rho from +0.08 to +0.913.",\n',
        """            footer_note=f"Zero gnomAD alleles included. Compare directly to Papers + All gnomAD (Fig E2): adding gnomAD lifts pooled rho from {NUM['p_fin']['spearman_rho']:+.2f} to {NUM['g_fin']['spearman_rho']:+.3f}.",\n""",
    ),
    (
        '            subtitle="All 8,818 canonical residues across RYR2, KCNH2, KCNQ1, and SCN5A — Sol 6.2 matches 96.3% of residues within +/-10 pp (3.06 pp MAE)",\n',
        """            subtitle=f"All {NUM['res_n']:,} canonical residues across RYR2, KCNH2, KCNQ1, and SCN5A — Sol 6.2 matches {NUM['res_gnomad']['pct_within_10pp']:.1f}% of residues within +/-10 pp ({NUM['res_gnomad']['mae_pp']:.2f} pp MAE)",\n""",
    ),
    (
        '            subtitle="All 8,818 canonical residues without gnomAD — exposes high baseline saturation (75-95%) and KCNH2/KCNQ1 U_lit under-capture",\n',
        """            subtitle=f"All {NUM['res_n']:,} canonical residues without gnomAD — exposes high baseline saturation ({NUM['saturation'][0]}-{NUM['saturation'][1]}%) and KCNH2/KCNQ1 U_lit under-capture",\n""",
    ),
    (
        '            footer_note="Papers-Only LOPO density (zero gnomAD carriers). Adding gnomAD cuts all-residue Sol 6.2 MAE from 6.36 pp -> 3.06 pp and raises rho -0.13 -> +0.955.",\n',
        """            footer_note=f"Papers-Only LOPO density (zero gnomAD carriers). Adding gnomAD cuts all-residue Sol 6.2 MAE from {NUM['res_papers']['mae_pp']:.2f} pp -> {NUM['res_gnomad']['mae_pp']:.2f} pp and raises rho {NUM['res_papers']['spearman_rho']:+.2f} -> {NUM['res_gnomad']['spearman_rho']:+.3f}.",\n""",
    ),
    (
        '            subtitle="Auto - Gold across 20 alt amino acids (grouped by property) x canonical residue bins (Papers + All gnomAD, n=2,019 missense)",\n',
        """            subtitle=f"Auto - Gold across 20 alt amino acids (grouped by property) x canonical residue bins (Papers + All gnomAD, n={int(NUM['can_fin']['n']):,} missense)",\n""",
    ),
]


def main() -> int:
    originals, e2e_dir = (Path(a) for a in sys.argv[1:3])
    ablation_dir = e2e_dir / "ablation_and_residue_profiles"
    jobs = (
        ("build_e2e_penetrance_figures.py", E2E_FIGURE_EDITS, e2e_dir),
        ("run_papers_only_and_residue_profiles.py", ABLATION_EDITS, ablation_dir),
        ("build_dotplots_profiles_and_heatmaps.py", DOTPLOT_EDITS, ablation_dir),
    )
    for name, edits, out_dir in jobs:
        raw = (originals / name).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if not digest.startswith(ORIGINAL_SHA256[name]):
            raise SystemExit(f"{name}: not the original ({digest[:16]})")
        text = patch(raw.decode("utf-8"), edits, name)
        compile(text, name, "exec")
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / name).write_text(text, encoding="utf-8")
        print(f"wrote {out_dir / name} ({len(edits)} edits)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
