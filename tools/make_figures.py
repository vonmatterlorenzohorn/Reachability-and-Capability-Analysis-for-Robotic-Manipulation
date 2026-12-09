#!/usr/bin/env python3
"""Turn the CSV written by tools/iiwa.lua into the two map figures and the Table II rows.

Figure (a) is the reachability map, figure (b) the capability map (reachability index R_i).

    python3 tools/make_figures.py reachability_iiwa.csv
    python3 tools/make_figures.py reachability_iiwa.csv reachability_ur5.csv   # \\matchedtrue

The figures are drawn from the FIRST file and saved to figures/ next to main.tex.
The second file (UR5 run of iiwa.lua) only adds the second table column.
Needs numpy and matplotlib.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Rectangle

CLASSES = [
    ("reachable", "reachable", "", "#00b894", None, "Reachable and collision-free"),
    ("collision", "collision (C)", "C", "#f2a600", "#0b0b0b", "All solutions in collision"),
    ("limits", "joint limits (L)", "L", "#257de0", "#ffffff", "Blocked by joint limits"),
    ("unreachable", "unreachable (X)", "X", "#dc3c3d", "#ffffff", "Unreachable"),
]
MEASURES = [
    ("manipulability", r"Manipulability $w$", 1, 3),
    ("sigma_min", r"Smallest singular value $\sigma_{\min}$", 1, 3),
    ("limit_margin", r"Joint-limit margin $m$", 1, 2),
    ("n_solutions", "Distinct solutions", 1, 1),
    ("success_rate", r"Successful seeds in \%", 100, 0),
]
BLUES = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
INK, INK2 = "#191919", "#444444"
SIZE = (3.5, 0.866)
AXES = [0.105, 0.30, 0.765, 0.50]

plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 6,
    "pdf.fonttype": 42, "text.color": INK, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.4,
    "xtick.major.width": 0.4, "ytick.major.width": 0.4, "xtick.major.size": 1.5,
    "ytick.major.size": 1.5, "xtick.major.pad": 1, "ytick.major.pad": 1,
    "hatch.linewidth": 0.4,
})


def load(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    numeric = ["theta_deg", "z", "reach_index", "reach_index_normal"] + [m[0] for m in MEASURES]
    missing = set(numeric + ["row", "col", "status"]) - set(rows[0] if rows else [])
    if "reach_index" in missing:
        raise SystemExit(f"{path}: no capability map in this file. Run tools/iiwa.lua "
                         "(with CAPABILITY_MAP = true) and use the new CSV.")
    if missing:
        raise SystemExit(f"{path}: missing columns {sorted(missing)}")
    for r in rows:
        r["row"], r["col"] = int(r["row"]), int(r["col"])
        for k in numeric:
            r[k] = float(r[k])
    return rows


def share(rows, status):
    n = sum(r["status"] == status for r in rows)
    return n, 100 * n / len(rows)


def values(rows, column, factor):
    return np.array([r[column] * factor for r in rows if r["status"] == "reachable"])


def mean_ri(rows, column="reach_index"):
    return 100 * float(np.mean([r[column] for r in rows]))


def sides(rows):
    for name, lo, hi in [("front, |theta| <= 60", -1, 60), ("sides, 60 < |theta| <= 120", 60, 120),
                         ("back,  |theta| > 120", 120, 181)]:
        part = [r for r in rows if lo < abs(r["theta_deg"]) <= hi]
        if part:
            yield name, part


def describe_capability(rows):
    ri = np.array([100 * r["reach_index"] for r in rows])
    print(f"\nCapability map: mean R_i {ri.mean():.1f} % over all positions (min {ri.min():.0f}, max {ri.max():.0f}); "
          f"probe kept normal, roll only: {mean_ri(rows, 'reach_index_normal'):.1f} %")
    for j in sorted({r["row"] for r in rows}):
        line = [r for r in rows if r["row"] == j]
        print(f"  row {j}  z = {line[0]['z']:.3f} m   mean R_i {mean_ri(line):5.1f} %")
    for name, part in sides(rows):
        print(f"  {name:28s} mean R_i {mean_ri(part):5.1f} %")
    if ri.max() > 0:
        best = [r for r in rows if 100 * r["reach_index"] >= ri.max() - 1e-6]
        angles = sorted({r["theta_deg"] for r in best})
        print(f"  highest R_i ({ri.max():.0f} %) at {len(best)} positions, theta = "
              + ", ".join(f"{a:.0f}" for a in angles) + " deg")
    some = [r for r in rows if r["reach_index"] > 0]
    extra = [r for r in some if r["status"] != "reachable"]
    print(f"  positions with R_i > 0: {len(some)} of {len(rows)}; "
          f"of these not reachable at the nominal orientation: {len(extra)}")


def describe(path, rows):
    ok = [r for r in rows if r["status"] == "reachable"]
    print(f"\n=== {path}: {len(rows)} poses, {len(ok)} reachable")
    print("Reachable poses per row (lowest first):")
    for j in sorted({r["row"] for r in rows}):
        line = [r for r in rows if r["row"] == j]
        print(f"  row {j}  z = {line[0]['z']:.3f} m   {share(line, 'reachable')[0]} of {len(line)}")
    print("Reachable poses per side of the tank (theta = 0 faces the robot):")
    for name, part in sides(rows):
        print(f"  {name:28s} {share(part, 'reachable')[0]} of {len(part)}")
    describe_capability(rows)
    if not ok:
        return
    for column, label in [("manipulability", "manipulability"), ("limit_margin", "joint-limit margin")]:
        top = max(ok, key=lambda r: r[column])
        low = sorted(ok, key=lambda r: r[column])[:5]
        print(f"Highest {label}: {top[column]:.4f} at theta {top['theta_deg']:.0f} deg, z {top['z']:.3f} m")
        print("  five lowest: " + "; ".join(
            f"{r[column]:.4f} ({r['theta_deg']:.0f} deg, {r['z']:.2f} m)" for r in low))


def table_rows(runs):
    matched = len(runs) > 1
    print("\n--- rows for Table II (" + ("\\matchedtrue" if matched else "\\matchedfalse") + ") ---")
    for status, *_, label in CLASSES:
        cells = ["%d (%.1f\\,\\%%)" % share(rows, status) for rows in runs]
        print(f"{label} & " + " & ".join(cells) + r"\\")
    print()
    for column, label, factor, digits in MEASURES:
        if matched and column == "success_rate":
            label = "Successful seeds"
        cells = []
        for rows in runs:
            v = values(rows, column, factor)
            if v.size == 0:
                cells.append("--")
            elif matched:
                unit = r"\,\%" if column == "success_rate" else ""
                cells.append(f"{v.mean():.{digits}f}{unit}")
            else:
                cells.append(f"{v.mean():.{digits}f} ({v.min():.{digits}f}--{v.max():.{digits}f})")
        print(f"{label} & " + " & ".join(cells) + r"\\")
    if matched:
        cells = [f"{mean_ri(rows):.1f}\\,\\%" for rows in runs]
        print("\\midrule\nMean $R_i$ over all positions & " + " & ".join(cells) + r"\\")
    else:
        ri = np.array([100 * r["reach_index"] for r in runs[0]])
        print("\\midrule\n" + r"$R_i$ in \%, all positions: mean (min.--max.) & "
              + f"{ri.mean():.1f} ({ri.min():.0f}--{ri.max():.0f})" + r"\\")


def frame(rows, tag):
    nrow, ncol = max(r["row"] for r in rows), max(r["col"] for r in rows)
    fig = plt.figure(figsize=SIZE)
    ax = fig.add_axes(AXES)
    ax.set_xlim(0, ncol)
    ax.set_ylim(0, nrow)
    theta = {r["col"]: r["theta_deg"] for r in rows}
    ticks = [c for c in sorted(theta) if abs(theta[c] % 90) < 1e-6]
    ax.set_xticks([c - 0.5 for c in ticks], [f"{theta[c]:.0f}°".replace("-", "\u2212") for c in ticks])
    z = {r["row"]: r["z"] for r in rows}
    sel = sorted({1, (nrow + 1) // 2, nrow})
    ax.set_yticks([j - 0.5 for j in sel], [f"{z[j]:.2f}" for j in sel])
    ax.set_ylabel("$z$ (m)", labelpad=1)
    ax.set_xlabel(r"angle $\theta$ around the tank (0° faces the robot)", labelpad=0.5)
    fig.text(0.004, 0.975, tag, va="top", fontsize=7)
    return fig, ax


def cell(ax, r, **style):
    ax.add_patch(Rectangle((r["col"] - 1, r["row"] - 1), 1, 1, **style))


def reachability_map(rows, out):
    fig, ax = frame(rows, "(a)")
    look = {c[0]: c for c in CLASSES}
    for r in rows:
        _, _, letter, fill, ink, _ = look[r["status"]]
        cell(ax, r, facecolor=fill, edgecolor="white", linewidth=0.5)
        if letter:
            ax.text(r["col"] - 0.5, r["row"] - 0.52, letter, color=ink, fontsize=4.5,
                    ha="center", va="center")
    fig.legend(handles=[Patch(facecolor=c[3], label=c[1]) for c in CLASSES], ncol=4,
               loc="upper center", bbox_to_anchor=(0.53, 1.04), frameon=False,
               handlelength=1.0, handleheight=0.8, columnspacing=0.9, handletextpad=0.35)
    fig.savefig(out)
    plt.close(fig)


def capability_map(rows, out):
    fig, ax = frame(rows, "(b)")
    cmap = LinearSegmentedColormap.from_list("blues", BLUES)
    norm = Normalize(0, 100)
    blank = dict(facecolor="#f2f2f2", edgecolor="#b8b8b8", hatch="//////", linewidth=0)
    for r in rows:
        if r["reach_index"] > 0:
            cell(ax, r, facecolor=cmap(norm(100 * r["reach_index"])), edgecolor="white", linewidth=0.5)
        else:
            cell(ax, r, **blank)
    fig.legend(handles=[Patch(**blank, label="$R_i$ = 0 (no orientation reachable)")], loc="upper center",
               bbox_to_anchor=(0.53, 1.04), frameon=False, handlelength=1.4, handleheight=0.8,
               handletextpad=0.35)
    bar = fig.add_axes([AXES[0] + AXES[2] + 0.015, AXES[1], 0.022, AXES[3]])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=bar)
    cb.outline.set_linewidth(0.4)
    cb.set_ticks([0, 50, 100])
    bar.set_title("$R_i$ (%)", fontsize=6.5, pad=1.5)
    fig.savefig(out)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="+", help="reachability_iiwa.csv [reachability_ur5.csv]")
    ap.add_argument("--out", default=Path(__file__).resolve().parent.parent / "figures", type=Path)
    args = ap.parse_args()
    if len(args.csv) > 2:
        ap.error("give one or two CSV files")
    runs = [load(p) for p in args.csv]
    for path, rows in zip(args.csv, runs):
        describe(path, rows)
    table_rows(runs)
    args.out.mkdir(parents=True, exist_ok=True)
    reachability_map(runs[0], args.out / "reachability_map.pdf")
    capability_map(runs[0], args.out / "capability_map.pdf")
    print(f"\nFigures written to {args.out}")


if __name__ == "__main__":
    main()
