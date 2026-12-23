#!/usr/bin/env python3
"""Plot the yielding and fracture validation figures in a light and a dark version.

Usage: python3 scripts/generate_validation_yield_fracture_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_yield_fracture_data.jl.
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

THEMES = {
    "light": {"fig": "#FFFFFF", "ax": "#F8FAFC", "fg": "#1E293B", "grid": "#E2E8F0",
              "ref": "#0072B2", "passes": "#D55E00", "c1": "#009E73", "c2": "#CC79A7",
              "c3": "#B8860B"},
    "dark": {"fig": "#0F172A", "ax": "#1E293B", "fg": "#F1F5F9", "grid": "#334155",
             "ref": "#56B4E9", "passes": "#FF8C42", "c1": "#35C9A1", "c2": "#E7A6C9",
             "c3": "#F0C419"},
}
FLOOR = 1.0e-17
SOLUTIONS = (("closed", "Closed face", "c1", "o"), ("partly", "Partly open face", "c2", "s"),
             ("open", "Open face", "c3", "D"))
NODES = (("yielding", "Yielding node", "c1", "o"), ("lower", "Lower viscosity limit", "c2", "s"),
         ("upper", "Upper viscosity limit", "c3", "D"))


def columns(path):
    """Read a CSV file with a header of numeric columns into a dictionary of lists."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return {key: [float(row[key]) for row in rows] for key in rows[0]}


def paths(path, key):
    """Read rows (name, iteration, error) into a dictionary of (iterations, errors)."""
    out = defaultdict(lambda: ([], []))
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            out[row[key]][0].append(int(row["iteration"]))
            out[row[key]][1].append(max(float(row["error"]), FLOOR))
    return out


def style(fig, axes, t):
    """Apply the colours of theme `t` to a figure and its axes."""
    fig.patch.set_facecolor(t["fig"])
    for ax in axes:
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"], which="both")
        for item in (ax.xaxis.label, ax.yaxis.label, ax.title):
            item.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])


def legend(ax, t, **kwargs):
    """Draw a legend with the colours of theme `t`."""
    leg = ax.legend(frameon=True, fontsize=9, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def face_figure(data, t):
    """Plot the pass map of the face and the errors of the Newton solves and the passes."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.0, 4.4), constrained_layout=True)
    curve = data["face_map"]
    a.loglog(curve["r_before"], curve["r_before"], color=t["ref"], lw=1.6, ls="--",
             label="Unchanged resistance")
    a.loglog(curve["r_before"], curve["r_after"], color=t["fg"], lw=2.0, label="After one pass")
    face = data["face_paths"]
    for name, label, col, mk in SOLUTIONS:
        root = data["roots"][name]
        a.plot(root, root, ls="none", marker=mk, ms=9, color=t[col], label=label, zorder=5)
        b.semilogy(*face[f"newton_{name}"], color=t[col], marker=mk, ms=5, lw=1.6,
                   label=f"Joint solve: {label.lower()}")
    b.semilogy(*face["passes_partly"], color=t["passes"], marker="^", ms=5, lw=1.6, ls="--",
               label="Ordinary passes near the partly open face")
    a.set_xlabel(r"Face resistance before the pass, $r / r_0$")
    a.set_ylabel(r"Face resistance after the pass, $r / r_0$")
    a.set_title("(a) Resistance after one pass")
    b.set_xlabel("Iteration or pass")
    b.set_ylabel(r"Error $|\ln(r / r_\mathrm{exact})|$")
    b.set_title("(b) Distance from each solution")
    b.set_ylim(FLOOR / 3, 1.0e9)
    b.xaxis.set_major_locator(MaxNLocator(integer=True))
    legend(a, t, loc="upper left")
    legend(b, t, loc="upper right")
    style(fig, (a, b), t)
    return fig


def node_figure(data, t):
    """Plot the relative viscosity error of the node against the iteration."""
    fig, a = plt.subplots(figsize=(6.2, 4.2), constrained_layout=True)
    for name, label, col, mk in NODES:
        a.semilogy(*data["node_paths"][name], color=t[col], marker=mk, ms=5, lw=1.6, label=label)
    a.axhline(1.0e-8, color=t["ref"], lw=1.5, ls="--", label="Test tolerance")
    a.set_xlabel("Iteration")
    a.set_ylabel(r"Relative error $|\eta / \eta_\mathrm{exact} - 1|$")
    a.xaxis.set_major_locator(MaxNLocator(integer=True))
    legend(a, t, loc="best")
    style(fig, (a,), t)
    return fig


def column_figure(data, t):
    """Plot the yield residual of the ordinary passes and of the joint solve."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.0, 4.2), constrained_layout=True)
    passes, newton = data["column_passes"], data["column_newton"]
    a.semilogy(passes["pass"], passes["yield_residual"], color=t["passes"], lw=1.2,
               label="Ordinary passes")
    b.semilogy(newton["iterations"], [max(y, 1.0e-12) for y in newton["yield_residual"]],
               color=t["c1"], marker="o", ms=5, lw=1.6, label="Joint solve from the best pass")
    for ax in (a, b):
        ax.axhline(100.0, color=t["ref"], lw=1.6, ls="--", label="Limit of the loop, 100 Pa")
        ax.set_ylabel("Yield residual (Pa)")
    a.set_xlabel("Pass")
    a.set_title("(a) Ordinary passes")
    b.set_xlabel("Iteration")
    b.set_title("(b) Joint solve")
    b.xaxis.set_major_locator(MaxNLocator(integer=True))
    legend(a, t, loc="best")
    legend(b, t, loc="best")
    style(fig, (a, b), t)
    return fig


def main(data_dir, assets_dir, preview_dir=None):
    """Read the data folder and write each figure in both themes.

    Parameters
    ----------
    data_dir : str or Path
        Folder with the CSV files.
    assets_dir : str or Path
        Folder for the SVG figures.
    preview_dir : str or Path, optional
        Folder for PNG previews.
    """
    data_dir = Path(data_dir)
    data = {name: columns(data_dir / f"{name}.csv")
            for name in ("face_map", "column_passes", "column_newton")}
    data["face_paths"] = paths(data_dir / "face_paths.csv", "path")
    data["node_paths"] = paths(data_dir / "node_paths.csv", "case")
    with open(data_dir / "face_roots.csv", newline="") as f:
        data["roots"] = {row["name"]: float(row["r"]) for row in csv.DictReader(f)}
    makers = {"face": face_figure, "node": node_figure, "column": column_figure}
    for theme, t in THEMES.items():
        for name, maker in makers.items():
            fig = maker(data, t)
            fig.savefig(Path(assets_dir) / f"validation_yield_fracture_{name}_{theme}.svg",
                        facecolor=fig.get_facecolor())
            if preview_dir is not None:
                fig.savefig(Path(preview_dir) / f"{name}_{theme}.png", dpi=90,
                            facecolor=fig.get_facecolor())
            plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(
        sys.argv[1],
        sys.argv[2] if len(sys.argv) > 2 else "docs/src/assets",
        sys.argv[3] if len(sys.argv) > 3 else None,
    )
