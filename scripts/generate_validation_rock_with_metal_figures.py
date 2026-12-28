#!/usr/bin/env python3
"""Plot the cases of the page on rock with metal, in light and dark themes.

Usage: python3 scripts/generate_validation_rock_with_metal_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_rock_with_metal_data.jl, and its file
no_metal.csv from the comparison in scripts/compare_rock_without_metal.jl.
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
from generate_validation_ice_melting_figures import THEMES  # noqa: E402

CLASS_NAMES = {"H": "H chondrite", "L": "L chondrite"}


def panels(count: int, height: float = 4.6):
    """Return a figure with `count` panels side by side, and the list of its axes."""
    fig, axes = plt.subplots(1, count, figsize=(12.0, height), constrained_layout=True)
    return fig, list(np.atleast_1d(axes))


def wrong(t: dict, **kwargs) -> dict:
    """Return the line style of a wrong rule in the theme `t`."""
    return {"color": t["limit"], "lw": 1.8, "ls": "--", **kwargs}


def exact(t: dict, **kwargs) -> dict:
    """Return the line style of a known answer in the theme `t`."""
    return {"color": t["fg"], "lw": 2.2, **kwargs}


def erebus(t: dict, **kwargs) -> dict:
    """Return the marker style of values from Erebus in the theme `t`."""
    return {"color": t["erebus"], "marker": "o", "ms": 5.5, "ls": "", **kwargs}


def plot_no_metal(load, t: dict):
    """Difference between 2 source trees for each field of rock without metal."""
    d = load("no_metal")
    fig, (ax,) = panels(1, 4.2)
    n = np.arange(1, len(d) + 1)
    ax.plot(
        n,
        d["change_with_k"],
        color=t["muted"],
        marker="s",
        ms=3.5,
        ls="",
        label="Change when the silicate conducts 3 in place of 2.7 W/(m K)",
    )
    ax.plot(
        n,
        d["difference"],
        **erebus(t, ms=4.0, label="Metal rule against the code without this rule"),
    )
    ax.set_yscale("symlog", linthresh=1.0e-16)
    ax.set_ylim(-3.0e-17, 1.0e5)
    ax.set_yticks([0.0, 1e-14, 1e-11, 1e-8, 1e-5, 1e-2])
    ax.set_xlabel("Number of the field (markers and grid, 2 bodies)")
    ax.set_ylabel("Largest relative difference")
    ax.set_title("Rock with 0 % metal after 20 steps")
    return fig, ["upper left"]


def plot_mixing(load, t: dict):
    """Conductivity against the metal share and against the porosity."""
    d, p = load("mixing"), load("mixing_points")
    fig, axes = panels(3)
    ax = axes[0]
    ax.fill_between(
        d["metal_pct"],
        d["low"],
        d["high"],
        color=t["muted"],
        alpha=0.25,
        lw=0,
        label="Possible for a random mixture",
    )
    ax.plot(d["metal_pct"], d["parallel"], **wrong(t, label="Parallel layers"))
    ax.plot(d["metal_pct"], d["geometric"], **wrong(t, ls=":", label="Geometric mean"))
    ax.plot(d["metal_pct"], d["erebus"], color=t["erebus"], lw=2.2, label="Erebus")
    ax.plot(p["metal_pct"], p["rule"], "o", ms=6, color=t["fg"], label="Published rule")
    ax.plot(
        p["metal_pct"],
        p["numerical"],
        "D",
        ms=6,
        mfc="none",
        color=t["moving"],
        mew=1.8,
        label="Published numerical solution",
    )
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(0.0, 45.0)
    ax.set_xlabel("Metal in the solid (% of the volume)")
    ax.set_ylabel("Conductivity (W/(m K))")
    ax.set_title("(a) Silicate and metal")

    d, p = load("order"), load("order_points")
    for ax, name, letter in zip(axes[1:], ("H", "L"), "bc"):
        c, q = d[d["class"] == name], p[p["class"] == name]
        x = c["porosity_pct"]
        ax.plot(x, c["pores_first"], **wrong(t, label="Pores first, then metal"))
        ax.plot(x, c["at_once"], **wrong(t, ls=":", label="All parts at once"))
        ax.plot(x, c["solid_first"], color=t["erebus"], lw=2.2, label="Erebus")
        ax.plot(
            q["porosity_pct"],
            q["numerical"],
            "D",
            ms=6,
            mfc="none",
            color=t["moving"],
            mew=1.8,
            label="Published numerical solution",
        )
        ax.set_xlim(0.0, 31.0)
        ax.set_xlabel("Porosity (%)")
        ax.set_ylabel("Conductivity (W/(m K))")
        ax.set_title(f"({letter}) {CLASS_NAMES[name]} with pores")
    return fig, ["upper left", "upper right", "upper right"]


def plot_chondrites(load, t: dict):
    """Conductivity of the minerals of chondrites, and measured stones."""
    d, s, order = load("chondrites"), load("stones"), load("order")
    fig, (ax_a, ax_b) = panels(2)
    at = np.arange(len(d))
    fit, error = d["fit"][0], d["error"][0]
    ax_a.axhspan(
        fit - error,
        fit + error,
        color=t["muted"],
        alpha=0.35,
        lw=0,
        label="Measured stones at 0 % porosity",
    )
    ax_a.axhline(fit, color=t["fg"], lw=1.4, ls=":")
    open_marker = {"mfc": "none", "mew": 1.6}
    for shift, key, label, style in (
        (-0.24, "erebus", "Erebus", {"marker": "o", "color": t["erebus"]}),
        (-0.08, "parallel", "Parallel plates", {"marker": "^", "color": t["limit"]}),
        (
            0.12,
            "yomogida",
            "Calculation of 1983, no pass mark",
            {"marker": "s", "color": t["fg"], **open_marker},
        ),
        (
            0.28,
            "erebus_yomogida",
            "Erebus, minerals of 1983, no pass mark",
            {"marker": "o", "color": t["erebus"], **open_marker},
        ),
    ):
        ax_a.plot(at + shift, d[key], ls="", ms=8, label=label, **style)
    ax_a.set_xticks(at, [CLASS_NAMES[c] for c in d["class"]])
    ax_a.set_xlim(-0.6, 1.6)
    ax_a.set_ylim(3.4, 7.6)
    ax_a.set_ylabel("Conductivity without pores (W/(m K))")
    ax_a.set_title("(a) From the minerals")

    for name, marker, color in (("H", "o", t["fg"]), ("L", "s", t["moving"])):
        c, q = order[order["class"] == name], s[s["class"] == name]
        ax_b.plot(
            q["porosity_pct"],
            q["k"],
            marker,
            ms=5.5,
            color=color,
            label=f"{CLASS_NAMES[name]}, measured",
        )
        ax_b.plot(
            c["porosity_pct"],
            c["solid_first"],
            color=color,
            lw=1.8,
            ls="-" if name == "H" else "--",
            label=f"{CLASS_NAMES[name]}, Erebus with empty pores",
        )
    named = s[s["name"] == "ALH-77288"][0]
    ax_b.annotate(
        "ALH-77288",
        (named["porosity_pct"], named["k"]),
        (1.0, 1.9),
        color=t["fg"],
        fontsize=8.5,
        arrowprops={"arrowstyle": "-", "color": t["muted"]},
    )
    ax_b.set_xlim(0.0, 21.0)
    ax_b.set_ylim(0.0, 7.4)
    ax_b.set_xlabel("Porosity (%)")
    ax_b.set_ylabel("Conductivity at 300 K (W/(m K))")
    ax_b.set_title("(b) Measured stones, without a pass mark")
    return fig, ["upper left", "upper right"]


def plot_shares(load, t: dict):
    """Volume shares and density against porosity and hydration."""
    fig, axes = panels(3)
    for ax, table, key, name, letter in (
        (axes[0], "shares_porosity", "porosity_pct", "Porosity (%)", "a"),
        (axes[1], "shares_hydration", "hydrated_pct", "Hydrated silicate (%)", "b"),
    ):
        d = load(table)
        ax.stackplot(
            d[key],
            d["silicate"],
            d["metal"],
            d["pores"],
            colors=[t["muted"], t["limit"], t["erebus"]],
            alpha=0.75,
            labels=["Silicate", "Metal", "Pores"],
        )
        ax.set_xlim(d[key][0], d[key][-1])
        ax.set_ylim(0.0, 130.0)
        ax.set_yticks([0, 20, 40, 60, 80, 100])
        ax.set_xlabel(name)
        ax.set_ylabel("Share of the rock volume (%)")
    axes[0].set_title("(a) Dry silicate")
    axes[1].set_title("(b) Porosity 20 %")
    ax = axes[2]
    d = load("shares_porosity")
    ax.plot(
        d["porosity_pct"],
        d["wrong"],
        **wrong(t, label="Wrong rule: 20 % of the rock with pores"),
    )
    ax.plot(d["porosity_pct"], d["density"], **exact(t, label="Sum of the parts"))
    ax.plot(d["porosity_pct"][::3], d["erebus"][::3], **erebus(t, label="Erebus"))
    ax.set_xlabel("Porosity (%)")
    ax.set_ylabel("Density with water in the pores (kg/m³)")
    ax.set_title("(c) Density of dry silicate and metal")
    return fig, ["upper left", "upper left", "lower left"]


def plot_hydration(load, t: dict):
    """Bound water and porosity of a closed box against the hydration."""
    d, p = load("hydration_exact"), load("hydration_erebus")
    fig, (ax_a, ax_b) = panels(2)
    x = d["hydrated_pct"]
    ax_a.plot(x, d["bound_wrong"], **wrong(t, label="Wrong rule: metal binds water"))
    ax_a.plot(x, d["bound"], **exact(t, label="Exact"))
    ax_a.plot(p["hydrated_pct"], p["bound"], **erebus(t, label="Erebus"))
    ax_a.set_ylabel("Bound water (kg per m³ of dry solid)")
    ax_a.set_title("(a) Water in the minerals")
    ax_b.plot(
        x,
        d["porosity_wrong_pct"],
        **wrong(t, label="Wrong rule: metal takes no volume"),
    )
    ax_b.plot(x, d["porosity_pct"], **exact(t, label="Exact"))
    ax_b.plot(p["hydrated_pct"], p["porosity_pct"], **erebus(t, label="Erebus"))
    ax_b.set_ylabel("Porosity (%)")
    ax_b.set_title("(b) Pores")
    for ax in (ax_a, ax_b):
        ax.set_xlim(0.0, 102.0)
        ax.set_xlabel("Hydrated silicate (%)")
    return fig, ["upper left", "upper right"]


def plot_heat(load, t: dict):
    """Decay heat against hydration, and temperature while the metal melts."""
    d = load("decay_heat")
    fig, axes = panels(3)
    for ax, key, name, letter in (
        (axes[0], "al", "$^{26}$Al in the silicate", "a"),
        (axes[1], "fe", "$^{60}$Fe in the metal", "b"),
    ):
        x, scale = d["hydrated_pct"], 1.0 / d[key][0]
        ax.plot(x, d[key] * scale, **exact(t, label="Exact"))
        ax.plot(x[::2], d[f"{key}_erebus"][::2] * scale, **erebus(t, label="Erebus"))
        ax.set_ylim(0.6, 1.1)
        ax.set_xlabel("Hydrated silicate (%)")
        ax.set_ylabel("Heat per volume over that of dry rock")
        ax.set_title(f"({letter}) Decay heat of {name}")
    ax = axes[2]
    e, p = load("melting_exact"), load("melting_erebus")
    ax.axhspan(1213.0, 1263.0, color=t["limit"], alpha=0.25, lw=0)
    ax.plot(
        e["wrong"] / 1e8,
        e["T"],
        **wrong(t, label="Wrong rule: 1.25 times the heat of fusion"),
    )
    ax.plot(e["heat"] / 1e8, e["T"], **exact(t, label="Exact"))
    step = max(1, len(p) // 20)
    ax.plot(p["heat"][::step] / 1e8, p["T"][::step], **erebus(t, label="Erebus"))
    ax.set_ylim(1185.0, max(e["T"][-1] + 45.0, 1330.0))
    ax.set_xlabel("Heat from the decay (10⁸ J/m³)")
    ax.set_ylabel("Temperature (K)")
    ax.set_title("(c) Metal melts in the orange band")
    return fig, ["upper right", "upper right", "upper left"]


def plot_sphere(load, t: dict):
    """Temperature profiles of a heated sphere, and the error against the grid."""
    e, w, err = load("sphere_exact"), load("sphere_parallel"), load("sphere_error")
    s = load("sphere_nx65")
    fig, (ax_a, ax_b) = panels(2)
    keys = ("T_first", "T_second", "T_third")
    for i, key in enumerate(keys):
        first = i == 0
        ax_a.plot(
            w["r_km"], w[key], **wrong(t, label="Parallel layers" if first else None)
        )
        ax_a.plot(e["r_km"], e[key], **exact(t, label="1-D model" if first else None))
        # 1 node per 1.5 km keeps the marks apart
        keep = np.unique(np.searchsorted(s["r_km"], np.arange(1.0, 50.0, 1.5)))
        ax_a.plot(
            s["r_km"][keep],
            s[key][keep],
            **erebus(t, ms=4.0, label="Erebus, 65 nodes" if first else None),
        )
    ax_a.set_xlim(0.0, 50.0)
    ax_a.set_ylim(150.0, 1.25 * max(w[k].max() for k in keys))
    ax_a.set_xlabel("Distance from the centre (km)")
    ax_a.set_ylabel("Temperature (K)")
    ax_a.set_title("(a) After 0.2, 1 and 2 million years")
    for i, (marker, color) in enumerate(
        (("o", t["erebus"]), ("s", t["moving"]), ("^", t["fg"])), start=1
    ):
        name = ("0.2", "1", "2")[i - 1]
        ax_b.plot(
            err["nx"],
            np.abs(err[f"rms_{i}"]),
            marker=marker,
            color=color,
            lw=1.6,
            label=f"After {name} million years",
        )
    ax_b.axhline(2.0, **wrong(t, label="Limit of the test"))
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xticks([33, 65, 129], ["33", "65", "129"])
    ax_b.minorticks_off()
    ax_b.set_ylim(0.5 * min(err[f"rms_{i}"].min() for i in (1, 2, 3)), 30.0)
    ax_b.set_xlabel("Nodes per side")
    ax_b.set_ylabel("Error of the profile (% of the largest rise)")
    ax_b.set_title("(b) Error against the 1-D model")
    return fig, ["upper right", "upper right"]


def plot_fall(load, t: dict):
    """Metal inside each radius before and after its fall, and the heat of the fall."""
    m, h = load("fall_metal"), load("fall_heat")
    fig, (ax_a, ax_b) = panels(2)
    ax_a.plot(
        m["r_km"], m["before_pct"], color=t["muted"], lw=2.0, ls="--", label="Start"
    )
    ax_a.plot(m["r_km"], m["after_pct"], color=t["erebus"], lw=2.2, label="End")
    ax_a.axhline(100.0, color=t["fg"], lw=1.0, ls=":", label="All metal of the body")
    ax_a.set_xlim(0.0, m["r_km"][-1])
    ax_a.set_ylim(0.0, 135.0)
    ax_a.set_xlabel("Distance from the centre (km)")
    ax_a.set_ylabel("Metal inside this distance (%)")
    ax_a.set_title("(a) Metal sinks to the centre")
    ax_b.axhspan(
        0.99, 1.01, color=t["muted"], alpha=0.35, lw=0, label="1 % up and down"
    )
    ax_b.axhline(1.0, **exact(t, lw=1.6, label="Potential energy"))
    ax_b.plot(h["nx"], h["heat"] / h["fall"], **erebus(t, ms=8.0, label="Erebus"))
    ax_b.set_xscale("log")
    ax_b.set_xticks(h["nx"], [f"{n:.0f}" for n in h["nx"]])
    ax_b.minorticks_off()
    ax_b.set_xlim(25.0, 170.0)
    ax_b.set_ylim(0.9, 1.15)
    ax_b.set_xlabel("Nodes per side")
    ax_b.set_ylabel("Heat over lost potential energy")
    ax_b.set_title("(b) Heat of the fall")
    return fig, ["upper left", "upper right"]


FIGURES = {
    "no_metal": plot_no_metal,
    "mixing": plot_mixing,
    "chondrites": plot_chondrites,
    "shares": plot_shares,
    "hydration": plot_hydration,
    "heat": plot_heat,
    "sphere": plot_sphere,
    "fall": plot_fall,
}


def finish(fig, places: list, t: dict) -> None:
    """Give the axes, legends and texts of `fig` the colours of the theme `t`.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to change.
    places : list
        Place of the legend in each panel.
    t : dict
        Theme colour dictionary from THEMES.
    """
    for ax, place in zip(fig.axes, places):
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"], which="both")
        for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
            text.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])
        legend = ax.legend(frameon=True, fontsize=8.0, loc=place)
        legend.get_frame().set_facecolor(t["ax"])
        legend.get_frame().set_edgecolor(t["grid"])
        for text in legend.get_texts():
            text.set_color(t["fg"])
    fig.patch.set_facecolor(t["fig"])


def main(
    data_dir: str,
    assets_dir: str = "docs/src/assets",
    preview_dir=None,
    figures=None,
    prefix: str = "validation_rock_with_metal",
) -> None:
    """Draw each figure in both themes and check it for text that crosses a line.

    Parameters
    ----------
    data_dir : str
        Folder with the CSV files. A figure without its files is left out with a message.
    assets_dir : str
        Folder of the SVG files.
    preview_dir : str, optional
        Folder of PNG previews.
    figures : dict, optional
        Name and plot function of each figure; FIGURES when not given.
    prefix : str
        Start of the file names.

    Raises
    ------
    RuntimeError
        If text crosses a line.
    """

    def load(name):
        path = Path(data_dir) / f"{name}.csv"
        return np.genfromtxt(
            path, delimiter=",", names=True, dtype=None, encoding="utf-8"
        )

    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    for figure, draw in (figures or FIGURES).items():
        for name, theme in THEMES.items():
            try:
                fig, places = draw(load, theme)
            except FileNotFoundError as err:
                print(f"left out {figure}: {err}")
                break
            finish(fig, places, theme)
            collisions = [
                c
                for i, ax in enumerate(fig.axes)
                for c in check_ax_collisions(ax, f"{figure}_{name}_ax{i}")
            ]
            if collisions:
                raise RuntimeError(f"text crosses a line: {collisions}")
            stem = f"{prefix}_{figure}_{name}"
            color = fig.get_facecolor()
            fig.savefig(Path(assets_dir) / f"{stem}.svg", facecolor=color)
            if preview_dir is not None:
                Path(preview_dir).mkdir(parents=True, exist_ok=True)
                fig.savefig(Path(preview_dir) / f"{stem}.png", dpi=110, facecolor=color)
            plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(*sys.argv[1:4])
