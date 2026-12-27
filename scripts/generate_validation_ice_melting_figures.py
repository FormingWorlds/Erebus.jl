#!/usr/bin/env python3
"""Plot the melting front of the ice melting case in light and dark themes.

Usage: python3 scripts/generate_validation_ice_melting_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_ice_melting_data.jl.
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
        "erebus": "#0072B2",
        "moving": "#009E73",
        "limit": "#D55E00",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "muted": "#94A3B8",
        "grid": "#334155",
        "erebus": "#38BDF8",
        "moving": "#34D399",
        "limit": "#FB923C",
    },
}

T_MELT = (273.0, 275.0)  # K, melting range of the pore ice
CELL_M = 625.0  # m, cell size of the box
TEST_LIMIT_M = 0.15 * CELL_M  # largest distance from the exact front in the test


def build_figure(profile: np.ndarray, error: np.ndarray, t: dict):
    """Build the figure with the temperature profile and the error of the front.

    Parameters
    ----------
    profile : numpy.ndarray
        Rows of front_profile.csv: distance [km] and temperatures [K].
    error : numpy.ndarray
        Rows of front_error.csv: number of steps and distance from the exact front [m].
    t : dict
        Theme colour dictionary from THEMES.

    Returns
    -------
    matplotlib.figure.Figure
        Figure with panels (a) temperature against distance and (b) error against steps.
    """
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)

    ax_a.axhspan(*T_MELT, color=t["limit"], alpha=0.35, lw=0, label="Melting range")
    ax_a.plot(
        profile["x_km"],
        profile["T_start_K"],
        color=t["muted"],
        lw=1.8,
        ls="--",
        label="Exact, 0.1 Myr",
    )
    ax_a.plot(
        profile["x_km"],
        profile["T_exact_K"],
        color=t["fg"],
        lw=2.2,
        label="Exact, 0.6 Myr",
    )
    ax_a.plot(
        profile["x_km"],
        profile["T_erebus_K"],
        "o",
        ms=4.2,
        color=t["erebus"],
        label="Erebus, 0.6 Myr",
    )
    ax_a.set_xlabel("Distance from the middle (km)")
    ax_a.set_ylabel("Temperature (K)")
    ax_a.set_xlim(-20.0, 20.0)
    ax_a.set_ylim(260.0, 335.0)
    ax_a.set_title("(a) Temperature across the front")

    steps = error["steps"]
    ax_b.loglog(
        steps,
        np.abs(error["error_m"]),
        "o-",
        ms=6.0,
        lw=1.8,
        color=t["erebus"],
        label="Rock at rest",
    )
    ax_b.loglog(
        steps,
        np.abs(error["error_moving_m"]),
        "s--",
        ms=5.0,
        lw=1.8,
        color=t["moving"],
        label="Rock moves 2.5 km",
    )
    ax_b.axhline(
        TEST_LIMIT_M, color=t["limit"], lw=1.8, ls="-.", label="Limit of the test"
    )
    ax_b.axhline(CELL_M, color=t["muted"], lw=1.4, ls=":", label="1 cell")
    ax_b.set_xticks(steps, [f"{int(n)}" for n in steps])
    ax_b.minorticks_off()
    ax_b.set_ylim(10.0, 1500.0)
    ax_b.set_xlabel("Number of time steps")
    ax_b.set_ylabel("Distance to the exact front (m)")
    ax_b.set_title("(b) Error of the front at 0.6 Myr")

    for ax, loc in ((ax_a, "upper right"), (ax_b, "upper right")):
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"], which="both")
        for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
            text.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])
        legend = ax.legend(frameon=True, fontsize=8.5, loc=loc, ncol=1 + (ax is ax_b))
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
        Folder with front_profile.csv and front_error.csv.
    assets_dir : str
        Folder of the SVG files.
    preview_dir : str, optional
        Folder of PNG previews.

    Raises
    ------
    RuntimeError
        If the profile does not cross the melting range, or text crosses a line.
    """
    profile, error = (
        np.genfromtxt(Path(data_dir) / f"front_{name}.csv", delimiter=",", names=True)
        for name in ("profile", "error")
    )
    if not profile["T_erebus_K"][-1] < T_MELT[0] < T_MELT[1] < profile["T_erebus_K"][0]:
        raise RuntimeError("the profile does not cross the melting range")
    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    for name, theme in THEMES.items():
        fig = build_figure(profile, error, theme)
        collisions = [
            c
            for i, ax in enumerate(fig.axes)
            for c in check_ax_collisions(ax, f"{name}_ax{i}")
        ]
        if collisions:
            raise RuntimeError(f"text crosses a line in the {name} theme: {collisions}")
        stem = f"validation_ice_melting_{name}"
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
