#!/usr/bin/env python3
"""Plot the water budget of the heated rock body in light and dark themes.

Usage: python3 scripts/generate_validation_water_budget_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_water_budget_data.jl.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tools"))
from check_figure_collisions import check_ax_collisions  # noqa: E402

THEMES = {
    "light": {
        "fig": "#FFFFFF",
        "ax": "#F8FAFC",
        "fg": "#1E293B",
        "muted": "#64748B",
        "grid": "#E2E8F0",
        "bound": "#0072B2",
        "pore": "#009E73",
        "vented": "#D55E00",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "muted": "#94A3B8",
        "grid": "#334155",
        "bound": "#38BDF8",
        "pore": "#34D399",
        "vented": "#FB923C",
    },
}

T_BREAKDOWN = 667.0  # K, serpentine breakdown temperature without pore pressure
TOLERANCE = 5.0e-3  # limit of the water budget error in the test


def build_figure(data: np.ndarray, t: dict):
    """Build the figure with the water of the body and its budget error.

    Parameters
    ----------
    data : numpy.ndarray
        Rows of heated_body.csv: time [kyr], hottest rock [K], water [kg] and error [-].
    t : dict
        Theme colour dictionary from THEMES.

    Returns
    -------
    matplotlib.figure.Figure
        Figure with panels (a) water against time and (b) budget error against time.
    """
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)
    time = data["t_kyr"]
    start = data["bound_kg"][0] + data["pore_kg"][0]
    total = data["bound_kg"] + data["pore_kg"] + data["vented_kg"]

    ax_a.plot(time, 100.0 * total / start, color=t["fg"], lw=2.4, label="Sum")
    for key, label, style in (
        ("bound", "Bound in the rock", "-"),
        ("pore", "In the pores", "--"),
        ("vented", "Vented", "-."),
    ):
        ax_a.plot(
            time,
            100.0 * data[f"{key}_kg"] / start,
            color=t[key],
            lw=2.0,
            ls=style,
            label=label,
        )
    ax_a.set_ylim(-4.0, 124.0)
    ax_a.set_ylabel("Water (% of the water at the start)")
    ax_a.set_title("(a) Where the water is")

    # An error of exactly 0 has no place on the logarithmic axis: draw it at the lower edge
    floor = 1.0e-17
    error = np.maximum(np.abs(data["error"][1:]), floor)
    ax_b.semilogy(
        time[1:], error, "o", ms=3.6, color=t["bound"], label="Error of the sum"
    )
    ax_b.axhline(
        TOLERANCE, color=t["vented"], lw=1.8, ls="--", label="Limit of the test"
    )
    ax_b.set_ylim(floor / 3.0, 1.0)
    ax_b.set_ylabel("Error of the water sum, relative to the start")
    ax_b.set_title("(b) How well the sum closes")

    for ax, loc, columns in ((ax_a, "upper center", 4), (ax_b, "center right", 1)):
        ax.set_facecolor(t["ax"])
        ax.set_xlabel("Time since the start (kyr)")
        ax.set_xlim(-1.0, time[-1] + 1.0)
        ax.tick_params(colors=t["fg"], which="both")
        for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
            text.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])
        legend = ax.legend(frameon=True, fontsize=8.5, loc=loc, ncol=columns)
        legend.get_frame().set_facecolor(t["ax"])
        legend.get_frame().set_edgecolor(t["grid"])
        for text in legend.get_texts():
            text.set_color(t["fg"])
    fig.patch.set_facecolor(t["fig"])
    return fig


def main(data_dir: str, assets_dir: str = "docs/src/assets", preview_dir=None) -> None:
    """Check the figure for text that crosses a line, and save it in both themes.

    Parameters
    ----------
    data_dir : str
        Folder with heated_body.csv.
    assets_dir : str
        Folder of the SVG files.
    preview_dir : str, optional
        Folder of PNG previews.

    Raises
    ------
    RuntimeError
        If the hottest rock does not pass the breakdown temperature, or text crosses a line.
    """
    data = np.genfromtxt(Path(data_dir) / "heated_body.csv", delimiter=",", names=True)
    if not data["T_max_K"][0] < T_BREAKDOWN < data["T_max_K"][-1]:
        raise RuntimeError("the body does not pass the breakdown temperature")
    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    for name, theme in THEMES.items():
        fig = build_figure(data, theme)
        collisions = [
            c
            for i, ax in enumerate(fig.axes)
            for c in check_ax_collisions(ax, f"{name}_ax{i}")
        ]
        if collisions:
            raise RuntimeError(f"text crosses a line in the {name} theme: {collisions}")
        stem = f"validation_water_budget_{name}"
        fig.savefig(Path(assets_dir) / f"{stem}.svg", facecolor=fig.get_facecolor())
        if preview_dir is not None:
            Path(preview_dir).mkdir(parents=True, exist_ok=True)
            fig.savefig(
                Path(preview_dir) / f"{stem}.png",
                dpi=130,
                facecolor=fig.get_facecolor(),
            )
        plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(*sys.argv[1:4])
