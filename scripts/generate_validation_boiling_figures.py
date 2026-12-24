#!/usr/bin/env python3
"""Plot the boiling point and the heat of boiling of water in a light and a dark version.

Panel (a) compares the boiling temperature with IAPWS-IF97 (Table 36) and panel (b) the heat
of boiling with IAPWS SR1-86(1992) (Table 1, enthalpy of steam minus enthalpy of liquid).

Usage: python3 scripts/generate_validation_boiling_figures.py <data_dir> [assets_dir]

The data folder comes from scripts/export_validation_boiling_data.jl.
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
        "curve": "#0072B2",
        "ref": "#D55E00",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "grid": "#334155",
        "curve": "#56B4E9",
        "ref": "#FF8C42",
    },
}
# Pressure [Pa] and saturation temperature [K], IAPWS-IF97, Table 36
IF97_TABLE_36 = np.array(
    [(0.1e6, 372.755919), (1.0e6, 453.035632), (10.0e6, 584.149488)]
)
# Temperature [K] and h'' - h' [J/kg], IAPWS SR1-86(1992), Table 1
SR1_86_TABLE_1 = np.array([(273.16, 2.5005e6), (373.1243, 2.25665e6), (647.096, 0.0)])


def panel(ax, t, x, y, points, label, xlabel, ylabel, title):
    """Draw 1 curve and its reference points with the colours of theme `t`."""
    ax.plot(x, y, color=t["curve"], lw=2.2, label="Erebus.jl")
    ax.plot(
        *points,
        ls="none",
        marker="o",
        ms=8,
        mfc="none",
        mew=2,
        color=t["ref"],
        label=label,
    )
    ax.set_xlabel(xlabel, color=t["fg"])
    ax.set_ylabel(ylabel, color=t["fg"])
    ax.set_title(title, color=t["fg"], fontsize=11)
    ax.set_facecolor(t["ax"])
    ax.tick_params(colors=t["fg"], which="both")
    ax.grid(color=t["grid"], linewidth=0.8)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color(t["fg"])
    legend = ax.legend(facecolor=t["ax"], edgecolor=t["grid"], fontsize=9)
    for text in legend.get_texts():
        text.set_color(t["fg"])


def figure(data_dir, t):
    """Return the figure with the boiling point (a) and the heat of boiling (b) for theme `t`."""
    curve = np.genfromtxt(data_dir / "boiling_curve.csv", delimiter=",", names=True)
    heat = np.genfromtxt(data_dir / "heat_of_boiling.csv", delimiter=",", names=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.0, 4.2), constrained_layout=True)
    fig.patch.set_facecolor(t["fig"])
    a.set_xscale("log")
    panel(
        a,
        t,
        curve["p_Pa"] / 1e6,
        curve["T_K"],
        (IF97_TABLE_36[:, 0] / 1e6, IF97_TABLE_36[:, 1]),
        "IAPWS-IF97, Table 36",
        "Pressure (MPa)",
        "Boiling temperature (K)",
        "(a) Boiling point",
    )
    a.minorticks_off()
    a.set_yticks(range(300, 700, 100))
    panel(
        b,
        t,
        heat["T_K"],
        heat["L_J_per_kg"] / 1e6,
        (SR1_86_TABLE_1[:, 0], SR1_86_TABLE_1[:, 1] / 1e6),
        "IAPWS SR1-86, Table 1",
        "Boiling temperature (K)",
        "Heat of boiling (MJ/kg)",
        "(b) Heat of boiling",
    )
    b.set_xticks(range(300, 700, 100))
    return fig


def main():
    """Write the light and the dark figure into the assets folder."""
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    root = Path(__file__).resolve().parents[1]
    assets = (
        Path(sys.argv[2]) if len(sys.argv) > 2 else root / "docs" / "src" / "assets"
    )
    for name, theme in THEMES.items():
        fig = figure(Path(sys.argv[1]), theme)
        path = assets / f"validation_boiling_{name}.svg"
        fig.savefig(path, facecolor=fig.get_facecolor(), metadata={"Date": None})
        plt.close(fig)
        print(path, path.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
