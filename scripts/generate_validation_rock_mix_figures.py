#!/usr/bin/env python3
"""Plot the cases of the page on iron and FeS in the rock, in light and dark themes.

Usage: python3 scripts/generate_validation_rock_mix_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_rock_mix_data.jl, and its files core_*.csv
from scripts/run_validation_metal_mix.jl.
"""

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tools"))
from generate_validation_rock_with_metal_figures import (  # noqa: E402
    erebus,
    exact,
    panels,
    wrong,
)
from generate_validation_rock_with_metal_figures import main as draw_figures  # noqa: E402

MIXES = ("0+16", "6+12", "12+8", "18+3")
PURPLE = {"#1E293B": "#9D4E7C", "#F1F5F9": "#E5A3C7"}  # by the text colour of the theme


def colour_of(name: str, t: dict) -> str:
    """Return the colour of the rock `name` in the theme `t`; orange stays for wrong rules."""
    colours = (PURPLE[t["fg"]], t["moving"], t["erebus"], t["muted"])
    return colours[MIXES.index(name)]


# Waldner and Pelton (2005), Table 6: sulfur [wt%] and temperature [K]
EUTECTIC_ASSESSED = (31.6, 1261.15)
EUTECTIC_CALCULATED = (30.7, 1261.15)
PERITECTIC = (12.55, 1638.15)
MELTING_FES = (36.47, 1461.15)


def mix_names(ax, names) -> None:
    """Write the free iron and the FeS of each rock below its place on the x axis."""
    ax.set_xticks(range(len(names)), [n.replace("+", " + ") for n in names])
    ax.set_xlim(-0.5, len(names) - 0.5)
    ax.set_xlabel("Free iron + FeS (% of the weight)")


def plot_rock(load, t: dict):
    """Density, free iron and all iron of 4 rocks."""
    d = load("rock")
    at = np.arange(len(d))
    fig, axes = panels(3)
    for ax, by_hand, model, other, label in zip(
        axes,
        ("rho", "free", "all"),
        ("rho_erebus", "free_erebus", "all_erebus"),
        ("rho_wrong", "free_wrong", None),
        ("FeS as heavy as iron", "Iron of FeS counted as free", None),
    ):
        ax.hlines(
            d[by_hand], at - 0.2, at + 0.2, color=t["fg"], lw=2.2, label="By hand"
        )
        if other is not None:
            ax.plot(at, d[other], **wrong(t, marker="x", ls="", ms=8, label=label))
        ax.plot(at, d[model], **erebus(t, label="Erebus"))
        mix_names(ax, d["mix"])
    axes[0].set_ylabel("Density of the solid (kg/m$^3$)")
    axes[0].set_title("(a) Weight of the rock")
    axes[0].set_ylim(3400.0, 4050.0)
    axes[1].set_ylabel("Fe$^0$ (mol per kg of rock)")
    axes[1].set_title("(b) Iron that can react as metal")
    axes[1].set_ylim(-0.2, 5.2)
    axes[2].set_ylabel("Iron atoms (% of the weight)")
    axes[2].set_title("(c) All iron: metal, FeS and FeO")
    axes[2].set_ylim(19.0, 25.0)
    return fig, ["upper left"] * 3


def plot_melting(load, t: dict):
    """Phase diagram, melt share and heat of fusion of 4 rocks."""
    d, melt, points, fusion = (
        load(n) for n in ("liquidus", "melt", "melt_erebus", "fusion")
    )
    fig, (ax_a, ax_b, ax_c) = panels(3, 5.0)
    ax_a.plot(
        d["sulfur"], d["T"], **exact(t, label="Fit to experiments, and line to FeS")
    )
    ax_a.plot(d["sulfur"][::3], d["T_erebus"][::3], **erebus(t, label="Erebus"))
    kwargs = {"ls": "", "mfc": "none", "mew": 1.8, "color": t["limit"], "ms": 8}
    table = np.array([EUTECTIC_ASSESSED, PERITECTIC, MELTING_FES]).T
    ax_a.plot(*table, marker="D", label="Waldner and Pelton (2005)", **kwargs)
    ax_a.plot(*EUTECTIC_CALCULATED, marker="s", label="The same, calculated", **kwargs)
    ax_a.set_xlabel("Sulfur in the metal phase (% of the weight)")
    ax_a.set_ylabel("Temperature (K)")
    ax_a.set_title("(a) Where all of the metal is liquid")
    ax_a.set_xlim(-0.8, 38.0)
    ax_a.set_ylim(1200.0, 2100.0)

    ax_b.plot([], [], **wrong(t, label="All metal melts from 1213 to 1263 K"))
    for name in MIXES:
        colour = colour_of(name, t)
        c, p = melt[melt["mix"] == name], points[points["mix"] == name]
        ax_b.plot(c["T"], c["melt"], color=colour, lw=2.0)
        ax_b.plot(
            p["T"], p["melt"], "o", ms=4.5, color=colour, label=name.replace("+", " + ")
        )
        f = fusion[fusion["mix"] == name]
        ax_c.plot(f["T"], f["exact"] / 1.0e6, color=colour, lw=2.0)
        ax_c.plot(f["T"], f["erebus"] / 1.0e6, "o", ms=4.5, color=colour)
    c = melt[melt["mix"] == "12+8"]
    ax_b.plot(c["T"], c["wrong"], **wrong(t))
    ax_b.set_xlabel("Temperature (K)")
    ax_b.set_ylabel("Molten metal (% of the weight of the rock)")
    ax_b.set_title("(b) Melt of 4 rocks")
    ax_b.set_ylim(-0.5, 33.0)
    ax_c.plot([], [], **exact(t, label="Molten mass x $2.7 \\times 10^5$ J/kg"))
    ax_c.plot(
        [],
        [],
        **erebus(t, color=t["fg"], ms=4.5, label="Erebus, from the heat capacity"),
    )
    ax_c.set_xlabel("Temperature (K)")
    ax_c.set_ylabel("Heat of fusion taken (MJ per m$^3$ of rock)")
    ax_c.set_title("(c) Heat that melts the metal")
    ax_c.set_ylim(-5.0, 260.0)
    return fig, ["upper right", "upper left", "upper left"]


def plot_flow(load, t: dict):
    """FeS against metal that the cells of a body gain or lose."""
    cells, lines = load("flow_cells"), load("flow_lines")
    fig, axes = panels(2)
    for ax, line, letter in zip(axes, np.atleast_1d(lines), "ab"):
        d = cells[cells["mix"] == line["mix"]]
        ends = np.array([d["metal"].min(), d["metal"].max()])
        ax.plot(ends, line["melt"] * ends, **exact(t, label="FeS of the melt"))
        ax.plot(
            ends, line["whole_metal"] * ends, **wrong(t, label="FeS of the whole metal")
        )
        ax.plot(
            d["metal"],
            d["sulfide"],
            **erebus(t, ms=4.5, label="Erebus, 1 dot per cell"),
        )
        ax.set_xlabel("Metal gained (% of the metal of a full cell)")
        ax.set_ylabel("FeS gained (% of the metal of a full cell)")
        iron, sulfide = line["mix"].split("+")
        ax.set_title(f"({letter}) {iron} % iron and {sulfide} % FeS at 1330 K")
    return fig, ["upper left"] * 2


def plot_core(load, t: dict):
    """Core of 4 rocks over time, and the metal and its sulfur in the body at the end."""
    fig, (ax_a, ax_b, ax_c) = panels(3, 5.0)
    for name in MIXES:
        colour = colour_of(name, t)
        stem = name.replace("+", "_")
        ref, run = load(f"core_1d_{stem}"), load(f"core_2d_{stem}")
        ax_a.plot(ref["time_myr"], ref["rcore_km"], color=colour, lw=2.0)
        ax_a.plot(
            run["time_myr"],
            run["rcore_km"],
            "o",
            ms=4.5,
            color=colour,
            label=name.replace("+", " + "),
        )
    ref, run = load("profile_1d_12_8"), load("profile_2d_12_8")
    for ax, field in ((ax_b, "metal_pct"), (ax_c, "sulfur_pct")):
        ax.plot(ref["r_km"], ref[field], **exact(t, label="1-D model"))
        ax.plot(run["r_km"], run[field], **erebus(t, label="Erebus"))
        ax.set_xlabel("Distance from the centre (km)")
    ax_a.set_xlabel("Time after formation (Myr)")
    ax_a.set_ylabel("Core radius (km)")
    ax_a.set_title("(a) Core of 4 rocks")
    ax_b.set_ylabel("Metal (% of the volume of the solid)")
    ax_b.set_title("(b) Metal, 12 % iron and 8 % FeS")
    ax_c.set_ylabel("Sulfur in the metal (% of the weight)")
    ax_c.set_title("(c) Sulfur of the metal")
    return fig, ["upper left", "upper right", "upper right"]


FIGURES = {
    "rock": plot_rock,
    "melting": plot_melting,
    "flow": plot_flow,
    "core": plot_core,
}


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    draw_figures(*sys.argv[1:4], figures=FIGURES, prefix="validation_rock_mix")
