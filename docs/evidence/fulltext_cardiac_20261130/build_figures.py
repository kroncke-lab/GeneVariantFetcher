"""Rebuild the source-locked, cohort-specific full-paper figures from scorer CSVs.

From the repository root:
.venv/bin/python docs/evidence/fulltext_cardiac_20261130/build_figures.py
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.build_phenotype_count_recovery import COLORS, bubble_radius, text_element

OUT = HERE / "figures"
METHODS = {
    "trusted_baseline": "GVF before",
    "trusted_paired": "GVF table fixes",
    "trusted_catalog_combined": "GVF revised",
    "astra_subagent": "Astra ultra",
    "azure_api": "Azure full-paper reader",
}
COHORTS = {"strict": "Count-audited cardiac cohort", "broad": "Broad cardiac cohort"}
FIELDS = ("carriers", "affected", "unaffected")
REPORTED, ABSTAINED, MISSED = "Reported", "Matched, no count", "Identity missed"
STATUS = {
    REPORTED: (COLORS["blue"], COLORS["navy"]),
    ABSTAINED: ("white", COLORS["teal"]),
    MISSED: (COLORS["coral_pale"], COLORS["coral"]),
}
FONT = "Avenir Next Condensed, Source Sans 3, Helvetica Neue, Arial, sans-serif"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load_csv(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))


def txt(x, y, value, size=17, *, bold=False, color=None, align="start", rotate=False):
    # The same SVG text/escaping helper as the historical figure. Inline style
    # also works with MuPDF's vector PDF/PNG exporter.
    elem = text_element(
        x,
        y,
        str(value),
        "label",
        anchor=align,
        transform=f"rotate(-90 {x} {y})" if rotate else None,
    )
    return elem.replace(
        'class="label"',
        f'font-family="{FONT}" font-size="{size}" font-weight="{"bold" if bold else "normal"}" fill="{color or COLORS["navy"]}"',
    )


def line(x1, y1, x2, y2, color, width=1, dash=""):
    style = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{width}"{style}/>'


def tidy_export(name, rows, parts, w, h, contract):
    if not rows:
        raise ValueError(f"{name}: empty tidy export")
    path = OUT / name
    csv_path = path.with_suffix(".csv")
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">\n'
        f'<rect width="{w}" height="{h}" fill="white"/>\n'
        + "\n".join(parts)
        + "\n</svg>\n"
    )
    path.with_suffix(".svg").write_text(svg)
    with fitz.open(stream=svg.encode(), filetype="svg") as editable:
        with fitz.open(stream=editable.convert_to_pdf(), filetype="pdf") as pdf:
            pdf.save(path.with_suffix(".pdf"))
            pdf[0].get_pixmap(matrix=fitz.Matrix(1.45, 1.45), alpha=False).save(
                path.with_suffix(".png")
            )
    contract.update(tidy_rows=len(rows), tidy_sha256=digest(csv_path.read_bytes()))
    path.with_suffix(".json").write_text(
        json.dumps(contract, indent=2, ensure_ascii=False) + "\n"
    )


def signed_log(v):
    return math.copysign(math.log1p(abs(v)), v)


def nice_ticks(lo, hi):
    positive = [0, 1, 5, 20, 100, 500, 2000, 10000, 50000, 200000, 1000000]
    last = positive[-1]
    while last < max(abs(lo), hi):
        last *= 5
        positive.append(last)
    return [
        tick
        for tick in sorted(set(positive) | {-v for v in positive})
        if lo <= tick <= hi
    ]


def abbreviated(n):
    return f"{n // 1000}k" if abs(n) >= 1000 else str(n)


def marker(x, y, groups):
    """At coincident pairs, split one canonical-size bubble by outcome."""
    total = sum(groups.values())
    r = bubble_radius(total) * 0.50
    chunks = []
    angle = -math.pi / 2
    for state, (fill, edge) in STATUS.items():
        n = groups.get(state, 0)
        if not n:
            continue
        end = angle + 2 * math.pi * n / total
        if n == total:
            chunks.append(
                f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{fill}" stroke="{edge}" stroke-width="1.4"/>'
            )
            cx, cy = x, y
        else:

            def pt(a):
                return f"{x + r * math.cos(a):.2f} {y + r * math.sin(a):.2f}"

            chunks.append(
                f'<path d="M{x:.2f} {y:.2f} L{pt(angle)} A{r:.2f} {r:.2f} 0 {int(end - angle > math.pi)} 1 {pt(end)} Z" fill="{fill}" stroke="{edge}" stroke-width="0.8"/>'
            )
            mid = (angle + end) / 2
            cx, cy = x + 0.55 * r * math.cos(mid), y + 0.55 * r * math.sin(mid)
        if n / total >= 0.17:
            q = r * (0.42 if n == total else 0.23)
            if state == ABSTAINED:
                chunks.append(line(cx - q, cy, cx + q, cy, edge, 1.3))
            elif state == MISSED:
                chunks.extend(
                    [
                        line(cx - q, cy - q, cx + q, cy + q, edge, 1.25),
                        line(cx - q, cy + q, cx + q, cy - q, edge, 1.25),
                    ]
                )
        angle = end
    return "".join(chunks)


def validate_metrics(rows, metric, paper_metrics):
    fields = {r["field"] for r in rows}
    if fields != set(FIELDS):
        raise ValueError("Missing reference fields")
    id_counts = [p for p in paper_metrics if p["field"] == "carriers"]
    identity = metric["carriers"]
    if len(id_counts) != int(identity["papers"]) or any(
        sum(int(p[tag]) for p in id_counts) != int(identity[summary])
        for tag, summary in (
            ("tp", "TP"),
            ("fp", "unmatched_predictions"),
            ("fn", "FN"),
        )
    ):
        raise ValueError(
            "Paper totals do not reproduce the scored identity denominators"
        )
    validate_count_metrics(rows, metric)


def validate_count_metrics(rows, metric):
    for f, m in metric.items():
        subset = [r for r in rows if r["field"] == f]
        supplied = [r for r in subset if r["value"] != ""]
        errors = [abs(int(r["value"]) - int(r["gold"])) for r in supplied]
        if (
            len(subset) != int(m["eligible"])
            or len(supplied) != int(m["supplied"])
            or sum(v == 0 for v in errors) != int(m["exact"])
            or (
                errors
                and not math.isclose(
                    sum(errors) / len(errors), float(m["mae"]), abs_tol=1e-9
                )
            )
        ):
            raise ValueError(
                f"Count rows do not reproduce scored totals/conditional MAE for {m['method']} {f}"
            )


def points(rows):
    tidy = []
    for r in rows:
        matched = {"True": True, "False": False}[r["identity_matched"]]
        gold = int(r["gold"])
        value = int(r["value"]) if r["value"] != "" else None
        if value is not None and not matched:
            raise ValueError("Non-null count on an identity miss")
        evaluated = value if value is not None else 0
        tidy.append(
            {
                **r,
                "evaluation_count": evaluated,
                "difference": evaluated - gold,
                "status": REPORTED
                if value is not None
                else ABSTAINED
                if matched
                else MISSED,
            }
        )
    return tidy


def common_domains(all_rows, kind):
    x_max = max(int(r["gold"]) for r in all_rows)
    if kind == "agreement":
        maximum = max(x_max, max(r["evaluation_count"] for r in all_rows), 5)
        return (0, maximum), (0, maximum)
    diffs = [r["difference"] for r in all_rows]
    return (0, max(x_max, 5)), (min(min(diffs), -1), max(max(diffs), 1))


def scatter(kind, panel, methods, data, metrics, domains, base):
    agreement = kind == "agreement"
    fields = FIELDS[1:] if agreement else FIELDS
    rows = [
        r
        for m in methods
        for r in data[(m, panel)]
        if r["field"] in fields and (not agreement or r["identity_matched"] == "True")
    ]
    axis_title = "Evaluated count" if agreement else "Evaluated − reference"
    title = (
        "Phenotype counts for matched variants"
        if agreement
        else "Count differences for all asserted reference values"
    )
    w, left, top, rowheight = 1160, 188, 172, 251
    colwidth = (w - left - 42) / len(fields)
    height = top + len(methods) * rowheight + 60
    per_paper = metrics[(methods[0], panel, "whole_reference", "carriers")]["papers"]
    parts = [
        txt(30, 45, title, 33, bold=True),
        txt(30, 80, f"{COHORTS[panel]}   ·   {per_paper} papers", 23),
    ]
    states = list(STATUS)[:2] if agreement else list(STATUS)
    x = 34
    for st in states:
        parts.extend([marker(x + 6, 111, {st: 1}), txt(x + 20, 117, st, 16)])
        x += {REPORTED: 122, ABSTAINED: 184, MISSED: 163}[st]
    for col, f in enumerate(fields):
        parts.append(
            txt(
                left + (col + 0.5) * colwidth,
                158,
                f.capitalize(),
                22,
                bold=True,
                align="middle",
            )
        )
    gx, gy = domains
    group_sizes = []
    for i, m in enumerate(methods):
        y0 = top + i * rowheight
        parts.extend(
            [
                txt(30, y0 + 84, METHODS[m].split(" · ")[0], 18, bold=True),
                txt(
                    30,
                    y0 + 108,
                    ("Trusted counts" if "trusted" in m else ""),
                    15,
                    color=COLORS["slate"],
                ),
            ]
        )
        if i:
            parts.append(line(28, y0 - 11, w - 27, y0 - 11, COLORS["divider"]))
        for col, f in enumerate(fields):
            subset = [r for r in rows if r["method"] == m and r["field"] == f]
            x0 = left + col * colwidth + 48
            x1 = left + (col + 1) * colwidth - 28
            y1 = y0 + 196
            y2 = y0 + 35

            def xp(v):
                return x0 + (x1 - x0) * signed_log(v) / signed_log(gx[1])

            def yp(v):
                return y1 - (y1 - y2) * (signed_log(v) - signed_log(gy[0])) / (
                    signed_log(gy[1]) - signed_log(gy[0])
                )

            parts.append(
                txt(
                    x0,
                    y0 + 14,
                    f"{len(subset)} variant–paper rows",
                    15,
                    color=COLORS["slate"],
                )
            )
            for tick in nice_ticks(*gx):
                xx = xp(tick)
                parts.extend(
                    [
                        line(xx, y2 - 7, xx, y1 + 5, COLORS["divider"], 0.75),
                        txt(xx, y1 + 24, abbreviated(tick), 13, align="middle"),
                    ]
                )
            for tick in nice_ticks(*gy):
                yy = yp(tick)
                parts.extend(
                    [
                        line(x0 - 5, yy, x1 + 6, yy, COLORS["divider"], 0.75),
                        txt(x0 - 11, yy + 4, abbreviated(tick), 13, align="end"),
                    ]
                )
            if agreement:
                parts.append(
                    line(x0, yp(0), x1, yp(gx[1]), COLORS["slate"], 1.7, "5 4")
                )
            else:
                parts.append(
                    line(x0 - 8, yp(0), x1 + 8, yp(0), COLORS["slate"], 1.7, "5 4")
                )
            coords = defaultdict(Counter)
            for row in subset:
                coords[
                    (
                        int(row["gold"]),
                        row["evaluation_count"] if agreement else row["difference"],
                    )
                ][row["status"]] += 1
            for (ax, ay), g in sorted(
                coords.items(), key=lambda item: -sum(item[1].values())
            ):
                parts.append(marker(xp(ax), yp(ay), g))
                group_sizes.append(sum(g.values()))
    parts.append(
        txt(
            28,
            top + len(methods) * rowheight + 25,
            axis_title + " on vertical axes",
            15,
            color=COLORS["slate"],
        )
    )
    parts.append(
        txt(
            (w + left) / 2,
            top + len(methods) * rowheight + 25,
            "Reference count  ·  log(1 + count) spacing",
            17,
            align="middle",
        )
    )
    if group_sizes:
        observed = sorted(set(group_sizes))
        keys = sorted({observed[0], observed[len(observed) // 2], observed[-1]})
        lx = 797
        parts.append(txt(lx, 117, "Rows per bubble", 14, color=COLORS["slate"]))
        lx += 116
        for count in keys:
            rad = bubble_radius(count) * 0.5
            parts.append(
                f'<circle cx="{lx}" cy="111" r="{rad}" fill="white" stroke="{COLORS["slate"]}" stroke-width="1"/>'
            )
            parts.append(txt(lx + rad + 4, 116, count, 14))
            lx += rad * 2 + 35
    contract = {
        **base,
        "view": kind,
        "panel": panel,
        "methods": methods,
        "unit": "person count per variant-paper row",
        "denominator": "identity-matched, asserted reference"
        if agreement
        else "all asserted reference counts (including identity misses)",
        "zero_imputation": "Evaluation only; empty stored values remain empty in tidy CSV.",
        "legend": "Reported = supplied count; open minus = matched without a value; cross = identity missed. Sectors preserve proportions within coincident points.",
        "reference_line": "equality" if agreement else "zero difference",
        "axes": {"x": gx, "y": gy, "scale": "signed log(1 + abs(value))"},
        "size": "half of the shared bubble_radius(n) in SVG user-space units; n counts rows at these coordinates in one facet.",
    }
    tidy_export(f"{panel}_{kind}", rows, parts, w, height, contract)


def summary(methods, metrics, base):
    cols = [
        ("Identity precision", "whole_reference", "carriers", "precision_vs_reference"),
        ("Identity recall", "whole_reference", "carriers", "recall"),
        ("Carriers", "source_verified_targets", "carriers", "counts"),
        ("Affected", "source_verified_targets", "affected", "counts"),
        ("Unaffected", "source_verified_targets", "unaffected", "counts"),
    ]
    left = 222
    cw = 189
    w = 1190
    top = 172
    rh = 74
    h = top + len(methods) * rh + 84
    n = metrics[(methods[0], "strict", "whole_reference", "carriers")]["papers"]
    parts = [
        txt(
            28,
            48,
            "Variant identification and source-verified count recovery",
            31,
            bold=True,
        ),
        txt(28, 84, f"Count-audited cardiac cohort   ·   {n} papers", 22),
    ]
    rows = []
    for j, (label, scope, f, _) in enumerate(cols):
        x = left + j * cw
        parts.append(txt(x, 128, label, 19, bold=True))
        parts.append(
            txt(
                x,
                151,
                "Reference rows" if j < 2 else "Coverage · MAE",
                14,
                color=COLORS["slate"],
            )
        )
    for i, m in enumerate(methods):
        y = top + i * rh
        stage_label = {
            "trusted_baseline": "Trusted counts",
            "trusted_paired": "Trusted counts",
            "trusted_catalog_combined": "Exploratory",
        }.get(m, "")
        parts.extend(
            [
                line(28, y - 7, w - 24, y - 7, COLORS["divider"]),
                txt(28, y + 22, METHODS[m].split(" · ")[0], 18, bold=True),
                txt(
                    28,
                    y + 43,
                    stage_label,
                    14,
                    color=COLORS["slate"],
                ),
            ]
        )
        for j, (_, scope, f, stat) in enumerate(cols):
            metric = metrics[(m, "strict", scope, f)]
            x = left + j * cw
            if j < 2:
                a = int(metric["TP"])
                b = a + int(metric["unmatched_predictions"] if j == 0 else metric["FN"])
                prop = a / b if b else None
                if prop is not None and not math.isclose(prop, float(metric[stat])):
                    raise ValueError("Identity rates disagree")
                main = f"{100 * prop:.1f}%" if prop is not None else "—"
                label = f"{a}/{b}"
                error = ""
            else:
                a, b = int(metric["supplied"]), int(metric["eligible"])
                error = metric["mae"]
                main = f"{a}/{b}  ·  " + (f"{float(error):.2f}" if error else "—")
                label = f"{100 * a / b:.0f}% coverage" if b else "No targets"
            parts.extend(
                [
                    txt(x, y + 22, main, 20, bold=True),
                    txt(x, y + 45, label, 15, color=COLORS["slate"]),
                ]
            )
            rows.append(
                {
                    "method": m,
                    "measure": cols[j][0],
                    "scope": scope,
                    "numerator": a,
                    "denominator": b,
                    "mae": error,
                }
            )
    parts.append(
        txt(
            28,
            h - 39,
            "Count coverage is supplied / source-verified targets. MAE is mean absolute error among supplied values, in people.",
            16,
        )
    )
    parts.append(
        txt(
            28,
            h - 15,
            "A dash indicates that no value was supplied. Identity rates use the full cardiac reference.",
            15,
            color=COLORS["slate"],
        )
    )
    tidy_export(
        "strict_summary",
        rows,
        parts,
        w,
        h,
        {
            **base,
            "view": "strict_summary",
            "panel": "strict",
            "methods": methods,
            "identity_denominator": "Whole cardiac reference",
            "count_denominator": "source_verified_targets",
            "mae": "conditional on supply; blank is undefined",
        },
    )


def main():
    OUT.mkdir(exist_ok=True)
    input_names = (
        "metrics.csv",
        "count_pairs.csv",
        "paper_metrics.csv",
        "score_receipts.json",
        "manifest.strict.json",
        "manifest.v3.json",
        "count_evaluable.tsv",
        "azure_deployment.json",
    )
    raw = {name: (HERE / name).read_bytes() for name in input_names}
    hashes = {name: digest(data) for name, data in raw.items()}
    receipts = json.loads(raw["score_receipts.json"])
    deployment = json.loads(raw["azure_deployment.json"])
    label = deployment.get("model") or deployment.get("deployment")
    if isinstance(label, str):
        served = next(
            (
                p["served_effort"]
                for p in deployment.get("effort_probe", [])
                if p.get("status") == "completed" and p.get("served_effort")
            ),
            "",
        )
        display = "Astra" if label == "gpt-6.2-astra" else label
        METHODS["azure_api"] = f"Azure {display} {served}".strip()
    mrows = load_csv(raw["metrics.csv"])
    metrics = {(r["method"], r["panel"], r["scope"], r["field"]): r for r in mrows}
    pmetrics = load_csv(raw["paper_metrics.csv"])
    pair_rows = load_csv(raw["count_pairs.csv"])
    data = {}
    completed = {}
    lock_audit = {}
    for panel in COHORTS:
        completed[panel] = []
        for method in METHODS:
            receipt = receipts.get(f"{method}/{panel}")
            if not receipt or receipt["missing"]:
                continue
            if (method, panel, "whole_reference", "carriers") not in metrics:
                continue
            assert (
                receipt["manifest_sha256"]
                == hashes[
                    "manifest.strict.json" if panel == "strict" else "manifest.v3.json"
                ]
            )
            if panel == "strict":
                assert receipt["targets_sha256"] == hashes["count_evaluable.tsv"]
            path = ROOT / receipt["score_path"]
            if path.exists() and digest(path.read_bytes()) != receipt["score_sha256"]:
                raise ValueError(f"Changed score: {method}/{panel}")
            verified = unavailable = 0
            for pred, expected in receipt["prediction_file_sha256"].items():
                file = ROOT / pred
                if not file.exists():
                    unavailable += 1
                    continue
                if digest(file.read_bytes()) != expected:
                    raise ValueError(f"Changed prediction: {pred}")
                verified += 1
            pp = [
                r
                for r in pair_rows
                if r["method"] == method
                and r["panel"] == panel
                and r["scope"] == "whole_reference"
            ]
            validate_metrics(
                pp,
                {f: metrics[(method, panel, "whole_reference", f)] for f in FIELDS},
                [
                    r
                    for r in pmetrics
                    if r["method"] == method
                    and r["panel"] == panel
                    and r["gene"] != "BRCA2"
                ],
            )
            if panel == "strict":
                verified_rows = [
                    r
                    for r in pair_rows
                    if r["method"] == method
                    and r["panel"] == panel
                    and r["scope"] == "source_verified_targets"
                ]
                validate_count_metrics(
                    verified_rows,
                    {
                        f: metrics[(method, panel, "source_verified_targets", f)]
                        for f in FIELDS
                    },
                )
            data[(method, panel)] = points(pp)
            completed[panel].append(method)
            lock_audit[f"{method}/{panel}"] = {
                "score_sha256": receipt["score_sha256"],
                "local_score_verified": path.exists(),
                "prediction_hashes_verified": verified,
                "prediction_files_unavailable": unavailable,
            }
    all_rows = [r for v in data.values() for r in v]
    if not all_rows:
        raise ValueError("No completed full-paper arm has scored observations")
    base = {
        "scope": "Paper-scoped cardiac study, independent of historical stratified figures",
        "inputs_sha256": hashes,
        "locks": lock_audit,
    }
    for kind in ("agreement", "difference"):
        relevant = [
            r
            for r in all_rows
            if kind == "difference"
            or (r["field"] != "carriers" and r["identity_matched"] == "True")
        ]
        domains = common_domains(relevant, kind)
        for panel, methods in completed.items():
            if methods:
                scatter(kind, panel, methods, data, metrics, domains, base)
    strict = [
        m
        for m in completed["strict"]
        if all((m, "strict", "source_verified_targets", f) in metrics for f in FIELDS)
    ]
    if strict:
        summary(strict, metrics, base)
    print("Plotted", completed)


if __name__ == "__main__":
    main()
