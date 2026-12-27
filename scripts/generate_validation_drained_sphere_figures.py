#!/usr/bin/env python3
"""Plot the drained sphere validation figure in a light and a dark version.

Panel (a) compares the excess pressure of the pore water at the end of the run with the exact
parabola; panel (b) shows the share of the freed water that the vents gave off against time.

Usage: python3 scripts/generate_validation_drained_sphere_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_drained_sphere_data.jl.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

THEMES = {
    "light": {
        "fig": "#FFFFFF",
        "ax": "#F8FAFC",
        "fg": "#1E293B",
        "grid": "#E2E8F0",
        "ref": "#0072B2",
        "third": "#009E73",
        "c65": "#D55E00",
        "c33": "#B8860B",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "grid": "#334155",
        "ref": "#56B4E9",
        "third": "#2BC49A",
        "c65": "#FF8C42",
        "c33": "#F0C419",
    },
}
GRIDS = (33, 65)
PLACES = ("on a node", "1/4 cell off", "1/2 cell off")


def load(path):
    """Read a CSV file with a header into a named structured array."""
    return np.genfromtxt(path, delimiter=",", names=True)


def style(fig, axes, t):
    """Apply the colours of theme `t` to a figure and its axes."""
    fig.patch.set_facecolor(t["fig"])
    for ax in axes:
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"])
        ax.xaxis.label.set_color(t["fg"])
        ax.yaxis.label.set_color(t["fg"])
        ax.title.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8, which="both")
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])


def legend(ax, t, **kwargs):
    """Draw a legend with the colours of theme `t`."""
    kwargs.setdefault("fontsize", 9)
    leg = ax.legend(frameon=True, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def pressure_panel(a, data, t):
    """Plot the excess pressure in the cells of the body against radius.

    Parameters
    ----------
    a : matplotlib.axes.Axes
        Panel to draw on.
    data : dict
        Structured arrays ``exact_excess`` and one array per grid in ``GRIDS``.
    t : dict
        Colours of the theme.
    """
    exact = data["exact_excess"]
    a.plot(exact["x"], exact["excess"], color=t["ref"], lw=2.2, label="Exact")
    for nx, col, mk in zip(GRIDS, (t["c33"], t["c65"]), ("D", "o")):
        d = data[nx]
        a.plot(
            d["x"],
            d["excess"],
            ls="none",
            marker=mk,
            ms=3.0,
            color=col,
            label=f"Erebus, Nx = {nx}",
            rasterized=True,
        )
    a.set_xlabel("Radius r / R")
    a.set_ylabel("Excess pressure / exact value at the centre")
    a.set_title("(a) Pressure of the pore water after 10 steps")
    a.set_ylim(-0.05, 1.12)
    legend(a, t, loc="lower left")


def share_panel(b, data, t):
    """Plot the vented share of the freed water against time.

    Parameters
    ----------
    b : matplotlib.axes.Axes
        Panel to draw on.
    data : dict
        Structured arrays ``exact_share``, ``shares`` and ``sunk``.
    t : dict
        Colours of the theme.
    """
    exact, runs, sunk = data["exact_share"], data["shares"], data["sunk"]
    b.plot(exact["tau"], exact["share"], color=t["ref"], lw=2.2, label="Exact")
    marks = (("D", 8.0, t["c33"]), ("o", 5.5, t["c65"]), ("x", 5.0, t["fg"]))
    for i, (place, (mk, ms, col)) in enumerate(zip(PLACES, marks), start=1):
        b.plot(
            runs["tau"],
            runs[f"share_{i}"],
            ls="none",
            marker=mk,
            ms=ms,
            color=col,
            mfc="none" if mk == "D" else col,
            label=f"Erebus, centre {place}",
        )
    b.plot(
        sunk["tau"],
        sunk["share"],
        ls="none",
        marker="^",
        ms=5.0,
        color=t["third"],
        label="Erebus, surface 2 cells lower",
    )
    b.set_xlabel("Time t D / R\u00b2")
    b.set_ylabel("Vented share of the freed water")
    b.set_title(f"(b) Water that left the body, Nx = {GRIDS[0]}")
    b.set_ylim(0.0, 1.05)
    legend(b, t, loc="lower right")


def main(data_dir, assets_dir, preview_dir=None):
    """Read the data folder and write the figure in both themes.

    Parameters
    ----------
    data_dir : str or Path
        Folder with the CSV files.
    assets_dir : str or Path
        Folder for the SVG figures.
    preview_dir : str or Path, optional
        Folder for PNG previews.

    Both output folders are created when they are missing.
    """
    data_dir, assets_dir = Path(data_dir), Path(assets_dir)
    data = {n: load(data_dir / f"{n}.csv") for n in ("exact_share", "exact_excess", "shares", "sunk")}
    data.update({nx: load(data_dir / f"profile_{nx}.csv") for nx in GRIDS})
    assets_dir.mkdir(parents=True, exist_ok=True)
    for name, t in THEMES.items():
        fig, (a, b) = plt.subplots(1, 2, figsize=(10.0, 4.2), constrained_layout=True)
        pressure_panel(a, data, t)
        share_panel(b, data, t)
        style(fig, (a, b), t)
        fig.savefig(
            assets_dir / f"validation_drained_sphere_{name}.svg",
            facecolor=fig.get_facecolor(),
            dpi=200,
        )
        if preview_dir is not None:
            Path(preview_dir).mkdir(parents=True, exist_ok=True)
            fig.savefig(
                Path(preview_dir) / f"drained_sphere_{name}.png",
                dpi=90,
                facecolor=fig.get_facecolor(),
            )
        plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(
        sys.argv[1],
        sys.argv[2] if len(sys.argv) > 2 else "docs/src/assets",
        sys.argv[3] if len(sys.argv) > 3 else None,
    )
