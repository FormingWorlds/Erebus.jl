#!/usr/bin/env python3
"""Plot the cases of the page on ice and water in the pores, in light and dark themes.

Usage: python3 scripts/generate_validation_pore_heat_figures.py <data_dir> [assets_dir] [preview_dir]

The data folder comes from scripts/export_validation_pore_heat_data.jl.
The plot of the hydrated fraction uses benchmarks/records/pore_heat.toml.
"""

import sys
import tomllib
from math import isclose
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tools"))
from check_figure_collisions import check_ax_collisions  # noqa: E402
from generate_validation_ice_melting_figures import THEMES  # noqa: E402
from generate_validation_rock_with_metal_figures import finish, panels  # noqa: E402

GRIDS = ((33, "v", 9), (65, "s", 6), (129, "o", 3))  # nodes, marker, size


def plot_values(load, t: dict):
    """Conductivity and heat capacity of ice and water with their references."""
    d, ice, water = load("values"), load("values_ice"), load("values_water")
    fig, axes = panels(2)
    names = (("k", "Conductivity (W/(m K))"), ("cp", "Heat capacity (J/(kg K))"))
    constants = (50.0, 1000.0)
    for ax, (name, label), old, letter in zip(axes, names, constants, "ab"):
        ax.plot(d["T_K"], d[name], color=t["erebus"], lw=2.2, label="Erebus")
        ax.plot(ice["T_K"], ice[name], "D", ms=7, color=t["limit"], label="Ice")
        ax.plot(water["T_K"], water[name], "o", ms=6, color=t["fg"], label="Water")
        ax.axhline(old, color=t["muted"], lw=1.8, ls="--", label="Constant setting")
        ax.set_xlim(100.0, 700.0)
        ax.set_xlabel("Temperature (K)")
        ax.set_ylabel(label)
        ax.set_title(f"({letter}) {label.split(' (')[0]}")
    axes[0].set_yscale("log")
    axes[0].set_ylim(0.3, 100.0)
    axes[1].set_ylim(0.0, 8000.0)
    return fig, ["center right", "upper left"]


def plot_cycle(load, t: dict):
    """Temperature of a closed box against the heat that it holds."""
    fig, axes = panels(2)
    cases = (("cycle", "cycle_10", "(a) Fresh water"), ("brine", None, "(b) 20 % salt"))
    for ax, (fine, coarse, title) in zip(axes, cases):
        d = load("cycle_1" if fine == "cycle" else fine)
        half = len(d) // 2
        ax.plot(d["heat"], d["exact_K"], color=t["fg"], lw=2.2, label="Exact")
        for part, marker, color, name in (
            (slice(0, half), "o", t["limit"], "Warming"),
            (slice(half, None), "s", t["erebus"], "Cooling"),
        ):
            every = 9 if marker == "o" else 11
            ax.plot(
                d["heat"][part][::every],
                d["T_K"][part][::every],
                marker,
                ms=8 if marker == "o" else 5,
                mfc="none" if marker == "o" else color,
                color=color,
                label=f"{name}, 1 K",
            )
        if coarse is not None:
            c = load(coarse)
            ax.plot(
                c["heat"], c["T_K"], "+", ms=9, mew=1.6, color=t["moving"], label="10 K"
            )
        ax.set_xlabel("Heat of the rock (MJ/m$^3$)")
        ax.set_ylabel("Temperature (K)")
        ax.set_ylim(165.0, 305.0)
        ax.set_title(title)
    return fig, ["upper left", "upper left"]


def plot_sphere(load, t: dict):
    """Temperature at 2 places of a sphere against time."""
    one = load("sphere_1d")
    fig, axes = panels(2)
    for ax, name, title in zip(axes, ("centre", "half"), ("Centre", "Half radius")):
        ax.plot(one["t_yr"] / 1e6, one[name], color=t["fg"], lw=2.2, label="1-D model")
        colors = (t["moving"], t["limit"], t["erebus"])
        for shift, ((nodes, marker, size), color) in enumerate(zip(GRIDS, colors)):
            d = load(f"sphere_{nodes}")
            part = slice(10 * shift + 9, None, 45)
            ax.plot(
                d["t_yr"][part] / 1e6,
                d[name][part],
                marker,
                ms=size + 1,
                color=color,
                label=f"Erebus, {nodes} nodes",
            )
        ax.axhspan(273.0, 275.0, color=t["muted"], alpha=0.4, lw=0, label="Melting")
        ax.set_xlim(0.0, 6.0)
        ax.set_xlabel("Time after the start (Myr)")
        ax.set_ylabel("Temperature (K)")
        ax.set_title(f"({'ab'[name == 'half']}) {title}")
    return fig, ["lower right", "lower right"]


def plot_onset(load, t: dict):
    """Speed of the water around the onset of flow."""
    d = load("onset")
    fig, axes = panels(1)
    ax = axes[0]
    for name, label, color, style in (
        ("above", "10 % above", t["limit"], "-"),
        ("at", "At the threshold", t["fg"], "--"),
        ("below", "10 % below", t["erebus"], "-"),
    ):
        ax.plot(d["time"], d[name], color=color, lw=2.2, ls=style, label=label)
    sign = {"above": 1.0, "below": -1.0}
    for name, s in sign.items():
        n = len(d) // 2
        t0, v0 = d["time"][n], d[name][n]
        x = d["time"][n::10]
        ax.plot(
            x,
            v0 * np.exp(s * 0.05 * 4.0 * np.pi**2 * (x - t0)),
            "o",
            ms=6,
            color=t["moving"],
            label="Exact rate" if name == "above" else "_",
        )
    ax.set_yscale("log")
    ax.set_xlim(0.0, float(d["time"][-1]))
    ax.set_yticks([0.5, 1.0, 2.0], ["0.5", "1", "2"])
    ax.minorticks_off()
    ax.set_xlabel("Time over the time in which heat crosses the square")
    ax.set_ylabel("Speed over the speed at the start")
    ax.set_title("Flow of the water in a closed square")
    return fig, ["upper left"]


def plot_reaction(load, t: dict):
    """Highest temperature of a sphere whose rock binds water."""
    fig, axes = panels(2)
    cases = (
        ("temperature", "(a) Values of ice and water"),
        ("constant", "(b) Constant"),
    )
    for ax, (setting, title) in zip(axes, cases):
        one = load(f"reaction_1d_{setting}")
        ax.plot(
            one["t_yr"] / 1e6, one["peak"], color=t["fg"], lw=2.2, label="1-D model"
        )
        for nodes, color, style in ((33, t["limit"], ":"), (65, t["erebus"], "--")):
            d = load(f"reaction_{nodes}_{setting}")
            ax.plot(
                d["t_yr"] / 1e6,
                d["peak"],
                color=color,
                ls=style,
                lw=2.4,
                label=f"Erebus, {nodes} nodes",
            )
        ax.set_xlim(2.5, 9.0)
        ax.set_ylim(160.0, 540.0)
        ax.set_xlabel("Time after the first solids (Myr)")
        ax.set_ylabel("Highest temperature (K)")
        ax.set_title(title)
    return fig, ["upper left", "upper right"]


def _share_data(record):
    """Check that the record matches both axes of the hydrated fraction plot.

    Parameters
    ----------
    record : dict
        Sphere measurements and grid definitions from the TOML file.

    Returns
    -------
    tuple
        Grid widths in km, fractions, target, tolerances and vertical limits.

    Raises
    ------
    KeyError
        If a required field is absent.
    TypeError
        If a field has an incompatible type.
    ValueError
        If the measurements disagree with the panel labels or test intervals.
    """
    cfg, metrics = record["config"], record["metrics"]
    shells = [60, 120, 240, 480, 960, 1920]
    nodes = [33, 65, 129]
    if not isclose(cfg["start_Myr"], 2.5, rel_tol=0, abs_tol=0) or not isclose(
        cfg["duration_Myr"], 2.0, rel_tol=0, abs_tol=0
    ):
        raise ValueError("Expected a sphere run from 2.5 to 4.5 Myr")
    if cfg["pore_properties"] != "temperature":
        raise ValueError("Expected temperature-dependent pore properties")
    if cfg["shells"] != shells or cfg["nodes"] != nodes:
        raise ValueError("Unexpected grids for the hydrated fraction")
    target = 0.713
    radial_tol, square_tol = 0.002, 0.02
    grids = [("shells_1920", 0, radial_tol)] + [
        (f"nodes_{n}", n, square_tol) for n in nodes
    ]
    for row, (name, nx, tol) in zip(metrics, grids, strict=True):
        age = row["age_Myr"]
        age_ok = 4.5 < age <= 4.505 if nx else isclose(age, 4.5, rel_tol=0, abs_tol=0)
        if (
            not age_ok
            or row["case"] != "reacting_sphere"
            or row["comparison"] != "isapprox"
            or row["units"] != "dimensionless"
            or row["id"] != name
            or isinstance(row["nx"], bool)
            or row["nx"] != nx
            or isinstance(row["rtol"], bool)
            or not isclose(row["reference"], target, rel_tol=0, abs_tol=0)
            or not isclose(row["atol"], tol, rel_tol=0, abs_tol=0)
            or not isclose(row["rtol"], 0, rel_tol=0, abs_tol=0)
        ):
            raise ValueError(f"Expected grid, age, units and test interval for {name}")

    widths = (50 / np.array(shells), 140 / (np.array(nodes) - 1))
    fractions = (
        cfg["coarser_shares"] + [metrics[0]["value"]],
        [m["value"] for m in metrics[1:]],
    )
    limits = (0.60, 0.745)
    for x, values in zip(widths, fractions, strict=True):
        if len(x) != len(values) or not all(limits[0] < v < limits[1] for v in values):
            raise ValueError(
                "Each grid needs a hydrated fraction inside the plot limits"
            )
    return widths, fractions, target, (radial_tol, square_tol), limits


def plot_share(_load, theme: dict):
    """Show the recorded fractions without a fit between the grid points.

    Parameters
    ----------
    _load : callable
        CSV reader for other figures. This plot reads the sphere record.
    theme : dict
        Colours for the marks, target and tolerance interval.

    Returns
    -------
    tuple
        Figure and legend positions for both axes.

    Raises
    ------
    OSError
        If the record cannot be read.
    tomllib.TOMLDecodeError
        If the record contains invalid TOML.
    ValueError
        If the record lacks valid data for the labelled grids, ages or test intervals.
    """
    record = tomllib.loads(
        (REPO_ROOT / "benchmarks/records/pore_heat.toml").read_text(encoding="utf-8")
    )
    try:
        widths, fractions, target, tolerances, limits = _share_data(record)
    except (KeyError, TypeError) as err:
        raise ValueError(f"Invalid sphere record field: {err}") from err

    fig, axes = panels(2, 4)
    for i, (ax, tol) in enumerate(zip(axes, tolerances, strict=True)):
        ax.axhspan(
            target - tol,
            target + tol,
            facecolor=theme["moving"],
            alpha=0.28,
            label="Test interval",
        )
        ax.axhline(target, color=theme["fg"], linestyle=":", lw=1.5, label="Target")
        ax.plot(
            widths[i],
            fractions[i],
            "o" if i == 0 else "s",
            color=theme["erebus"],
            ms=8,
            label="Recorded fraction",
        )
        ax.set_xscale("log", base=2)
        ax.set_xticks(widths[i], [f"{x:.3f}" for x in widths[i]])
        ax.set_xlim(min(widths[i]) * 0.78, max(widths[i]) * 1.28)
        ax.set_ylim(*limits)
        ax.set_xlabel("Grid spacing (km)")
        ax.set_ylabel("Hydrated fraction")
        ax.set_title(
            (
                "(a) Radial shells at 4.5 Myr",
                "(b) Erebus at the first step past 4.5 Myr",
            )[i]
        )
    return fig, ["lower left", "lower left"]


FIGURES = {
    "share": plot_share,
    "values": plot_values,
    "cycle": plot_cycle,
    "sphere": plot_sphere,
    "onset": plot_onset,
    "reaction": plot_reaction,
}


def main(data_dir: str, assets_dir: str = "docs/src/assets", preview_dir=None) -> None:
    """Draw each figure in both themes and check it for text that crosses a line.

    Parameters
    ----------
    data_dir : str
        Folder with optional CSV files. The hydrated fraction requires the TOML record.
    assets_dir : str
        Folder of the SVG files.
    preview_dir : str, optional
        Folder of PNG previews.

    Raises
    ------
    OSError
        If the sphere record is missing or a file cannot be read or written.
    ValueError
        If the sphere record cannot supply both panels with the test intervals.
    RuntimeError
        If text crosses a line.
    """

    def load(name):
        return np.genfromtxt(Path(data_dir) / f"{name}.csv", delimiter=",", names=True)

    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    for figure, draw in FIGURES.items():
        for name, theme in THEMES.items():
            try:
                fig, places = draw(load, theme)
            except FileNotFoundError as err:
                if figure == "share":
                    raise
                print(f"left out {figure}: {err}")
                plt.close("all")
                break
            finish(fig, places, theme)
            collisions = [
                c
                for i, ax in enumerate(fig.axes)
                for c in check_ax_collisions(ax, f"{figure}_{name}_ax{i}")
            ]
            if collisions:
                raise RuntimeError(f"text crosses a line: {collisions}")
            stem = f"validation_pore_heat_{figure}_{name}"
            color = fig.get_facecolor()
            svg = Path(assets_dir) / f"{stem}.svg"
            if figure == "share":
                with matplotlib.rc_context({"svg.hashsalt": stem}):
                    fig.savefig(
                        svg, facecolor=color, metadata={"Date": None, "Creator": None}
                    )
                lines = svg.read_text(encoding="utf-8").splitlines()
                svg.write_text(
                    "".join(line.rstrip() + "\n" for line in lines), encoding="utf-8"
                )
            else:
                fig.savefig(svg, facecolor=color)
            if preview_dir is not None:
                Path(preview_dir).mkdir(parents=True, exist_ok=True)
                fig.savefig(Path(preview_dir) / f"{stem}.png", dpi=80, facecolor=color)
            plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(*sys.argv[1:4])
