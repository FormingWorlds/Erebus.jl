#!/usr/bin/env python3
"""Compare mineral equilibria with the talc and chrysotile experiments.

The script also calculates the stored temperatures of lizardite breakdown again.

Use CoolProp for pure water, SciPy for integration and root finding, and
Matplotlib for the figure. Pass the output directory for the table and
previews, then optionally the directory for the SVG files.
"""

import csv
import math
import sys
from pathlib import Path

import CoolProp.CoolProp as cp
import matplotlib
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from check_figure_collisions import check_ax_collisions  # noqa: E402
from generate_validation_ice_melting_figures import THEMES  # noqa: E402
from generate_validation_rock_with_metal_figures import finish, panels  # noqa: E402

# Chernosky et al. (1985), Table 1. Pressure (MPa), lower and upper bounds (°C).
BRACKETS = (
    (50, 600, 621),
    (100, 652, 657),
    (200, 650, 677),
    (300, 673, 692),
    (400, 686, 691),
)

# Chernosky (1982), Table 1. Run, pressure (MPa), temperature (°C),
# uncertainty (K) and change in chrysotile (+1 for growth, -1 for loss).
RUNS = (
    ("55m", 50, 409, 3, -1),
    ("53m", 50, 427, 5, -1),
    ("321t", 100, 399, 7, 1),
    ("297t", 200, 422, 7, 1),
    ("289t", 200, 431, 7, 1),
    ("212t", 200, 431, 7, 1),
    ("287t", 200, 442, 7, -1),
    ("215t", 200, 458, 7, -1),
    ("355t", 400, 445, 7, 1),
    ("300t", 400, 462, 7, 1),
    ("356t", 400, 476, 7, 1),
    ("298t", 400, 474, 7, 1),
    ("51m", 400, 497, 7, -1),
    ("448g", 500, 465, 10, 1),
    ("447g", 500, 480, 10, 1),
    ("54m", 500, 496, 5, 1),
    ("49m", 500, 511, 6, -1),
    ("42m", 650, 499, 2, 1),
    ("43m", 650, 508, 5, 1),
    ("44m", 650, 536, 6, -1),
    ("446g", 690, 500, 10, 1),
)

# Holland and Powell (2011), ds62, hp62ver.dat. Columns are H (J/mol),
# S (J/mol/K), V (10^-5 m³/mol) and a, b, c, d for Cp in J/mol/K.
# Rows are forsterite, talc, enstatite (Mg2Si2O6), chrysotile, ideal water and lizardite.
PHASES = np.array(
    [
        [-2172590, 95.1, 4.366, 233.3, 0.001494, -603800, -1869.7],
        [-5897170, 259.0, 13.665, 622.2, 0, -6385500, -3916.3],
        [-3090220, 132.5, 6.262, 356.2, -0.00299, -596900, -3185.3],
        [-4361000, 221.3, 10.746, 624.7, -0.02077, -1721800, -5619.4],
        [-241810, 188.8, 0, 40.1, 0.008656, 487500, -251.2],
        [-4369190, 212, 10.645, 614.7, -0.02077, -1721800, -5619.4],
    ]
)
TALC = np.array([-2, -2, 5, 0, 2, 0]) @ PHASES / 2
CHRYSOTILE = np.array([6, 1, 0, -5, 9, 0]) @ PHASES / 9
LIZARDITE = np.array([6, 1, 0, 0, 9, -5]) @ PHASES / 9


def equilibrium(reaction, pressure):
    """Find the temperature at which the reaction Gibbs energy vanishes.

    Parameters
    ----------
    reaction : numpy.ndarray
        Differences in the seven phase properties per mole of water.
    pressure : float
        Pressure in MPa.

    Returns
    -------
    float
        Equilibrium temperature in degrees Celsius.

    Raises
    ------
    ValueError
        If the interval does not contain a root or water properties are unavailable.
    """
    h, s, volume, a, b, c, d = reaction
    pascal = 1e6 * pressure
    water = cp.AbstractState("HEOS", "Water")

    def gibbs(t):
        """Return the Gibbs energy in J/mol of water at temperature t in K."""
        # Integrate the heat capacity contribution to enthalpy minus T times entropy.
        thermal, _ = quad(
            lambda u: (1 - t / u) * (a + b * u + c / u**2 + d / math.sqrt(u)),
            298.15,
            t,
        )
        water.update(cp.PT_INPUTS, pascal, t)
        fugacity = water.fugacity_coefficient(0) * pascal / 1e5
        solid_work = volume * 1e-5 * (pascal - 1e5)
        return h - t * s + thermal + solid_work + 8.314462 * t * math.log(fugacity)

    return brentq(gibbs, 350, 1100) - 273.15


def check_lizardite(root=ROOT):
    """Compare the stored temperatures of lizardite breakdown with new roots.

    Parameters
    ----------
    root : pathlib.Path
        Folder of the repository with the table of `src/` and the samples of `benchmarks/`.

    Returns
    -------
    float
        Largest difference in K over the 35 table entries and the 40 samples.

    Raises
    ------
    ValueError
        If the number of stored values differs or a difference exceeds 0.001 K.
    """
    source = (root / "src/physics/serpentinization.jl").read_text()
    table = source.split("const SERPENTINE_TEMPERATURES = (")[1].split("\n)")[0]
    source = (root / "benchmarks/validation_serpentine.jl").read_text()
    samples = source.split("const SERPENTINE_ROOTS = (")[1].split("\n)")[0]
    # Six intervals per decade from 1 kPa, with thirds of the intervals 26 and 27
    steps = [*range(26), *(26 + n / 3 for n in range(7)), 29, 30]
    stored = [
        *zip((1e3 * 10 ** (n / 6) for n in steps), map(float, table.split(",")[:-1])),
        *(
            map(float, line.strip(" (),").split(","))
            for line in samples.split("\n")[1:]
        ),
    ]
    if table.count(",") != 35 or len(stored) != 75:
        raise ValueError(f"Expected 35 entries and 40 samples, got {len(stored)}")
    miss = max(abs(equilibrium(LIZARDITE, p / 1e6) + 273.15 - t) for p, t in stored)
    if not miss <= 1e-3:
        raise ValueError(f"A stored temperature of lizardite differs by {miss} K")
    return miss


def check_bracket(pressure, low, high, t):
    """Check the distance from a talc bracket.

    Parameters
    ----------
    pressure : float
        Experimental pressure in MPa.
    low, high, t : float
        Bracket bounds and calculated temperature in degrees Celsius.

    Returns
    -------
    float
        Distance in K, zero inside the bracket.

    Raises
    ------
    ValueError
        If the distance exceeds 5 K or the temperature is not finite.
    """
    miss = max(low - t, t - high, 0)
    if not math.isfinite(t) or miss > 5:
        raise ValueError(f"Talc at {pressure} MPa misses the bracket by {miss} K")
    return miss


def check_run(name, pressure, observed, error, direction, t):
    """Check which side of equilibrium favours the observed reaction.

    Parameters
    ----------
    name : str
        Experimental run identifier.
    pressure : float
        Pressure in MPa.
    observed, t : float
        Observed and calculated temperatures in degrees Celsius.
    error : float
        Experimental uncertainty in K.
    direction : int
        Use 1 for growth of chrysotile and -1 for loss.

    Returns
    -------
    float
        Distance in K beyond the experimental uncertainty on the wrong side.

    Raises
    ------
    ValueError
        If the run exceeds the tolerance or the equilibrium temperature is invalid.
    """
    miss = max(direction * (observed - t) - error, 0)
    limit = {50: 20, 100: 15, 200: 15}.get(pressure, 0)
    if not math.isfinite(t) or direction not in (-1, 1) or miss > limit:
        raise ValueError(f"Chrysotile run {name} misses by {miss} K at {pressure} MPa")
    return miss


def measurements():
    """Compare the calculated equilibria with the published temperatures.

    Yields
    ------
    tuple
        Run, pressure in MPa, temperatures in degrees Celsius, uncertainty
        in K, direction, calculated temperature in degrees Celsius and miss in K.

    Raises
    ------
    ValueError
        If an experiment exceeds its tolerance or a run is missing.
    """
    if len({r[0] for r in RUNS}) != len(RUNS) or len(RUNS) != 21 or len(BRACKETS) != 5:
        raise ValueError("Expected 21 distinct runs and 5 brackets")
    for p, lo, hi in BRACKETS:
        t = equilibrium(TALC, p)
        yield "talc", p, lo, hi, "", "", t, check_bracket(p, lo, hi, t)
    for name, p, obs, err, direction in RUNS:
        t = equilibrium(CHRYSOTILE, p)
        miss = check_run(name, p, obs, err, direction, t)
        yield name, p, obs, "", err, direction, t, miss


def figure(theme, curves):
    """Plot talc brackets and individual chrysotile runs.

    Parameters
    ----------
    theme : dict
        Colours for the axes, lines and markers.
    curves : list
        Two pairs of pressures in MPa and equilibrium temperatures in degrees Celsius.

    Returns
    -------
    matplotlib.figure.Figure
        Two panels with common units.
    """
    fig, (a, b) = panels(2, height=4.5)
    for ax, title, (pressures, values) in zip(
        (a, b), ("(a) Talc and forsterite", "(b) Chrysotile"), curves, strict=True
    ):
        ax.set(title=title, xlabel="Pressure (MPa)", ylabel="Temperature (°C)")
        ax.plot(pressures, values, color=theme["fg"], lw=2, label="Equilibrium")
    p, lo, hi = np.array(BRACKETS).T
    a.errorbar(
        p,
        (hi + lo) / 2,
        (hi - lo) / 2,
        fmt="none",
        capsize=6,
        lw=2.5,
        color=theme["erebus"],
        label="Experimental bracket",
    )
    for direction, symbol, label, colour in (
        (1, "o", "Growth", "erebus"),
        (-1, "^", "Breakdown", "limit"),
    ):
        x, y, err = np.array(
            [r[1:4] for r in RUNS if r[-1] == direction], dtype=float
        ).T
        b.errorbar(
            x,
            y,
            err,
            fmt=symbol,
            capsize=4,
            markersize=5,
            color=theme[colour],
            label=label,
        )
    finish(fig, ["lower right", "lower right"], theme)
    return fig


def main(output, assets=ROOT / "docs/src/assets"):
    """Save both versions of the figure and the results for each experiment.

    Parameters
    ----------
    output, assets : str or pathlib.Path
        Folders for the table and previews, and for the SVG files.

    Raises
    ------
    ValueError
        If an equilibrium or a stored temperature fails the comparison.
    RuntimeError
        If text overlaps a line.
    """
    print(
        f"Lizardite: largest difference from the stored values {check_lizardite():.2g} K"
    )
    rows = list(measurements())
    output, assets = Path(output), Path(assets)
    output.mkdir(parents=True, exist_ok=True)
    assets.mkdir(parents=True, exist_ok=True)
    with (output / "experiment_check.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "id",
                "MPa",
                "observed_C",
                "upper_C",
                "uncertainty_K",
                "direction",
                "curve_C",
                "miss_K",
            ]
        )
        writer.writerows(rows)

    curves = []
    for reaction, last in ((TALC, 400), (CHRYSOTILE, 690)):
        pressures = np.arange(50, last + 1, 5)
        curves.append((pressures, [equilibrium(reaction, p) for p in pressures]))
    matplotlib.rcParams["svg.fonttype"] = "none"
    matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    matplotlib.rcParams["svg.hashsalt"] = "serpentine-experiments"
    for name, theme in THEMES.items():
        fig = figure(theme, curves)
        for ax in fig.axes:
            hits = check_ax_collisions(ax, ax.get_title())
            if hits:
                raise RuntimeError(f"Text crosses a line: {hits}")
        stem = f"validation_serpentine_experiments_{name}"
        svg = assets / f"{stem}.svg"
        fig.savefig(svg, metadata={"Date": None})
        svg.write_text(
            "\n".join(s.rstrip() for s in svg.read_text().splitlines()) + "\n"
        )
        fig.savefig(output / f"{stem}.png", dpi=100)
        plt.close(fig)


if __name__ == "__main__":
    if not 2 <= len(sys.argv) <= 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
