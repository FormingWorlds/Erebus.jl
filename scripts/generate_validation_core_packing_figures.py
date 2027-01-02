#!/usr/bin/env python3
"""Plot metal at the packing limit of the core in light and dark themes.

Usage: python3 scripts/generate_validation_core_packing_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_core_packing_data.jl.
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
        "grid": "#E2E8F0",
        "erebus": "#0072B2",
        "without": "#009E73",
        "limit": "#D55E00",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "grid": "#334155",
        "erebus": "#38BDF8",
        "without": "#34D399",
        "limit": "#FB923C",
    },
}

PHI_PACK = 0.65  # packing limit of the metal
HINDRANCE = 4.5  # exponent of Richardson and Zaki (1954)
STAGES = ("first_flow", "exchange", "second_flow")


def settling_inflow(share: np.ndarray) -> np.ndarray:
    """Give the metal flux into a cell below rock that is full of metal.

    Parameters
    ----------
    share : numpy.ndarray
        Metal volume fraction of the lower cell.

    Returns
    -------
    numpy.ndarray
        Flux divided by the flux into an empty cell.
    """
    peak = PHI_PACK / (1.0 + HINDRANCE)
    crowded = np.clip(share, peak, PHI_PACK)
    flux = crowded * (1.0 - crowded / PHI_PACK) ** HINDRANCE
    return flux / (peak * (1.0 - peak / PHI_PACK) ** HINDRANCE)


def build_figure(gain: np.ndarray, share: np.ndarray, t: dict):
    """Build the figure with the inflow and the largest metal fraction.

    Parameters
    ----------
    gain : numpy.ndarray
        Rows of packing_gain.csv: metal fraction of the lower cell and its gain.
    share : numpy.ndarray
        Rows of packing_share.csv: carbon and the largest metal fraction after each step.
    t : dict
        Theme colour dictionary from THEMES.

    Returns
    -------
    matplotlib.figure.Figure
        Figure with panels (a) inflow against metal fraction and (b) largest metal fraction.
    """
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)
    limit = {"color": t["limit"], "lw": 1.8, "ls": "-.", "label": "Packing limit"}

    x = np.linspace(0.0, 0.72, 400)
    ax_a.plot(x, settling_inflow(x), color=t["fg"], lw=2.0, label="Exact flux")
    ax_a.plot(
        gain["share"],
        gain["gain"] / gain["gain"][0],
        "o",
        ms=6.0,
        color=t["erebus"],
        label="Erebus",
    )
    ax_a.axvline(PHI_PACK, **limit)
    ax_a.set_xlim(-0.02, 0.72)
    ax_a.set_ylim(-0.05, 1.3)
    ax_a.set_xlabel("Metal fraction of the lower cell")
    ax_a.set_ylabel("Metal inflow / inflow into an empty cell")
    ax_a.set_title("(a) Metal that sinks into the cell below")

    for row, marker, size, color, label in zip(
        share,
        "so",
        (11.0, 7.0),
        (t["without"], t["erebus"]),
        ("Without carbon", "1 % carbon"),
    ):
        ax_b.plot(
            range(3),
            [row[s] for s in STAGES],
            marker + "-",
            ms=size,
            mfc=color if marker == "o" else "none",
            mew=1.8,
            lw=1.8,
            color=color,
            label=label,
        )
    ax_b.axhline(PHI_PACK, **limit)
    ax_b.set_xticks(range(3), ["First flow", "Iron exchange", "Second flow"])
    ax_b.set_xlim(-0.3, 2.3)
    ax_b.set_ylim(0.6495, 0.6518)
    ax_b.set_ylabel("Largest metal fraction")
    ax_b.set_title("(b) Metal that forms in a full cell")

    for ax in (ax_a, ax_b):
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"], which="both")
        for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
            text.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])
        legend = ax.legend(frameon=True, fontsize=8.5, loc="upper left", ncol=3)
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
        Folder with packing_gain.csv and packing_share.csv.
    assets_dir : str
        Folder of the SVG files.
    preview_dir : str, optional
        Folder of PNG previews.

    Raises
    ------
    RuntimeError
        If the lower cell never fills up, or text crosses a line.
    """
    gain, share = (
        np.genfromtxt(Path(data_dir) / f"packing_{name}.csv", delimiter=",", names=True)
        for name in ("gain", "share")
    )
    if not gain["gain"][0] > 0 or gain["share"][-1] <= PHI_PACK:
        raise RuntimeError("the lower cell does not go from empty to overfull")
    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    for name, theme in THEMES.items():
        fig = build_figure(gain, share, theme)
        collisions = [
            c
            for i, ax in enumerate(fig.axes)
            for c in check_ax_collisions(ax, f"{name}_ax{i}")
        ]
        if collisions:
            raise RuntimeError(f"text crosses a line in the {name} theme: {collisions}")
        stem = f"validation_core_packing_{name}"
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
