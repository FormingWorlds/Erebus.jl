#!/usr/bin/env python3
"""Plot the growth of drying rock and the ice that vents leave, in light and dark themes.

Usage: python3 scripts/generate_validation_rock_and_ice_volume_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_rock_and_ice_volume_data.jl.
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
from generate_validation_ice_melting_figures import T_MELT, THEMES  # noqa: E402

TABLES = ("drying_exact", "drying_erebus", "ice_exact", "ice_erebus")


def build_figure(data: dict, t: dict):
    """Build the figure with the growth of drying rock and the ice in drained rock.

    Parameters
    ----------
    data : dict
        Rows of the 4 CSV files, by the names in TABLES.
    t : dict
        Theme colour dictionary from THEMES.

    Returns
    -------
    matplotlib.figure.Figure
        Figure with panels (a) growth against freed water and (b) ice against temperature.
    """
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)
    exact, erebus = data["drying_exact"], data["drying_erebus"]
    ax_a.plot(
        exact["freed_pct"],
        exact["constant_density_pct"],
        color=t["limit"],
        lw=1.8,
        ls="--",
        label="Wrong rule: solid of constant density",
    )
    ax_a.plot(
        exact["freed_pct"],
        exact["growth_pct"],
        color=t["fg"],
        lw=2.2,
        label="Exact: solid shrinks as the minerals do",
    )
    # Markers with a distance of at least 4 % of the axis stay apart
    keep = [0]
    for k, x in enumerate(erebus["freed_pct"]):
        if x - erebus["freed_pct"][keep[-1]] >= 4.0:
            keep.append(k)
    ax_a.plot(
        erebus["freed_pct"][keep],
        erebus["growth_pct"][keep],
        "o",
        ms=5.5,
        color=t["erebus"],
        label="Erebus",
    )
    ax_a.set_xlabel("Bound water that the rock freed (%)")
    ax_a.set_ylabel("Growth of the rock with its pores (%)")
    ax_a.set_xlim(0.0, 100.0)
    ax_a.set_title("(a) Rock that dries in closed pores")

    exact, erebus = data["ice_exact"], data["ice_erebus"]
    ax_b.axvspan(*T_MELT, color=t["limit"], alpha=0.35, lw=0, label="Melting range")
    ax_b.plot(
        exact["T_start_K"],
        np.clip(1.0 - (exact["T_start_K"] - T_MELT[0]) / 2.0, 0.0, 1.0) * 100.0,
        color=t["muted"],
        lw=1.8,
        ls="--",
        label="Ice at the start",
    )
    ax_b.plot(
        exact["T_start_K"],
        exact["left_pct"],
        color=t["fg"],
        lw=2.2,
        label="Exact, after the vents",
    )
    ax_b.plot(
        erebus["T_start_K"],
        erebus["left_pct"],
        "o",
        ms=5.5,
        color=t["erebus"],
        label="Erebus, after the vents",
    )
    ax_b.set_xlabel("Temperature at the start (K)")
    ax_b.set_ylabel("Share of the pore water (%)")
    ax_b.set_xlim(271.0, 277.0)
    ax_b.set_ylim(-5.0, 112.0)
    ax_b.set_title("(b) Ice that the vents leave")

    for ax, loc in ((ax_a, "upper left"), (ax_b, "upper right")):
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"], which="both")
        for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
            text.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])
        legend = ax.legend(frameon=True, fontsize=8.5, loc=loc)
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
        Folder with the 4 CSV files.
    assets_dir : str
        Folder of the SVG files.
    preview_dir : str, optional
        Folder of PNG previews.

    Raises
    ------
    RuntimeError
        If the rock freed less than 90 % of its water, or text crosses a line.
    """
    data = {
        name: np.genfromtxt(Path(data_dir) / f"{name}.csv", delimiter=",", names=True)
        for name in TABLES
    }
    if not data["drying_erebus"]["freed_pct"][-1] > 90.0:
        raise RuntimeError("the rock did not free its bound water")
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
        stem = f"validation_rock_and_ice_volume_{name}"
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
