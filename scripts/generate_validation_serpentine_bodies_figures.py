#!/usr/bin/env python3
"""Plot the closed sphere and the growing sphere that lose water, and check their limits.

Run export_validation_serpentine_bodies.jl first. Pass the folder with its CSV files as
the first argument, followed by the asset folder and an optional preview folder.
"""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from check_figure_collisions import check_ax_collisions  # noqa: E402
from generate_validation_ice_melting_figures import THEMES  # noqa: E402
from generate_validation_rock_with_metal_figures import finish  # noqa: E402
from generate_validation_serpentine_figures import write_svg  # noqa: E402

FIELDS = "t_Myr,peak_K,wet,radius_m,dt_yr"
# Limit of the distance from the 1-D change between the laws
CHANGES = {
    "release_Myr": (0.05, "Release time"),
    "lowest": (0.03, "Lowest wet fraction"),
    "final": (0.03, "Wet fraction at 3 Myr"),
    "highest_K": (5.0, "Peak temperature"),
    "early_K": (10.0, "Temperature at 0.65 Myr"),
}
EARLY = 5.0  # K, limit of the temperature at 0.65 Myr with the mineral data
GROWTH = {"highest_K": 2.0, "final": 0.02}  # largest change with half of each time step


def read_histories(folder):
    """Read all histories of the folder and their measures.

    Parameters
    ----------
    folder : pathlib.Path
        Directory with the CSV files of the export.

    Returns
    -------
    histories : dict of str to numpy.ndarray
        Time in Myr, temperature in K, wet fraction, radius in m and step in yr.
    measures : dict of str to dict of str to float
        Values of each history by the name of the column.

    Raises
    ------
    ValueError
        If fields differ, a value is nonfinite, the times do not rise or the measures do
        not belong to the history.
    """
    with (folder / "measures.csv").open() as stream:
        measures = {row.pop("history"): row for row in csv.DictReader(stream)}
    histories = {}
    for name, row in measures.items():
        measures[name] = {key: float(value) for key, value in row.items()}
        with (folder / f"{name}.csv").open() as stream:
            if stream.readline().strip() != FIELDS:
                raise ValueError(f"Unexpected fields in {name}")
            values = np.loadtxt(stream, delimiter=",")
        if not np.isfinite(values).all() or np.any(np.diff(values[:, 0]) <= 0):
            raise ValueError(f"Nonfinite value or falling time in {name}")
        t, peak, wet = values[:, 0], values[:, 1], values[:, 2]
        last = np.interp(3.0, t, peak)
        again = {
            "final": np.interp(3.0, t, wet),
            "highest_K": max(peak[t < 3.0].max(), last),
            "early_K": np.interp(0.65, t, peak),
        }
        if any(abs(measures[name][key] - v) > 1e-6 for key, v in again.items()):
            raise ValueError(f"The measures do not belong to {name}: {again}")
        histories[name] = values
    return histories, measures


def check_closed(body, model):
    """Check the change from the default law to the mineral data against the 1-D model.

    Parameters
    ----------
    body, model : sequence of dict of str to float
        Measures with the default law and with the mineral data, for Erebus and for 1-D.

    Returns
    -------
    dict of str to float
        Distance of each change from the 1-D change, in units of its limit.

    Raises
    ------
    ValueError
        If a change or the temperature at 0.65 Myr lies outside its limit.
    """
    (old, new), (old_1d, new_1d) = body, model
    shares = {
        key: (new[key] - old[key] - new_1d[key] + old_1d[key]) / limit
        for key, (limit, _) in CHANGES.items()
    }
    shares["early"] = (new["early_K"] - new_1d["early_K"]) / EARLY
    # A missing release is nan and fails too
    failed = [key for key, share in shares.items() if not abs(share) <= 1.0]
    if failed:
        raise ValueError(f"Outside the limit: {failed} of {shares}")
    return shares


def check_growth(full, half, steps):
    """Check that half of each time step changes the growing sphere by less than the limits.

    Parameters
    ----------
    full, half : dict of str to float
        Measures of the 2 histories.
    steps : sequence of numpy.ndarray
        Time steps of the 2 histories in yr.

    Returns
    -------
    dict of str to float
        Change of the peak temperature in K and of the wet fraction at 3 Myr.

    Raises
    ------
    ValueError
        If a change is larger than its limit, or the second history does not have more
        steps of at most half the longest step of the first.
    """
    longest = [values.max() for values in steps]
    if longest[1] > 0.501 * longest[0] or len(steps[1]) <= len(steps[0]):
        raise ValueError(f"The time steps are not halved: at most {longest} yr")
    changes = {key: half[key] - full[key] for key in GROWTH}
    if any(not abs(changes[key]) <= limit for key, limit in GROWTH.items()):
        raise ValueError(f"Outside the limit: {changes}")
    return changes


def find_pairs(names):
    """Sort the names of the histories into the pairs that belong together.

    Parameters
    ----------
    names : collection of str
        Names of the histories in the folder.

    Returns
    -------
    closed : dict of int or str to list of str
        Names with the default law and the mineral data by number of nodes, "1d" for 1-D.
    growth : list of str
        Names with whole and half time steps, empty without a history of the growing sphere.

    Raises
    ------
    ValueError
        If the 1-D model, the closed sphere with 65 nodes or one half of a pair is missing.
    """
    closed = {
        n: [f"closed_{n}_{law}" for law in ("default", "mineral")]
        for n in ("1d", 65, 129)
        if n != 129 or any(name.startswith("closed_129_") for name in names)
    }
    growth = [f"growth_65_{step}" for step in ("full", "half")]
    if not any(name in names for name in growth):
        growth = []
    missing = {name for pair in [*closed.values(), growth] for name in pair} - set(
        names
    )
    if missing:
        raise ValueError(f"Missing histories: {sorted(missing)}")
    return closed, growth


def thin(values, count=160):
    """Return the time and a column at `count` equal times, for a small SVG file."""
    t = np.linspace(values[0, 0], 3.0, count)
    return t, [np.interp(t, values[:, 0], values[:, k]) for k in range(1, 5)]


def closed_figure(histories, shares, theme):
    """Compare both laws in the closed sphere with the 1-D model.

    Parameters
    ----------
    histories : dict of str to numpy.ndarray
        Histories by name.
    shares : dict of int to dict of str to float
        Results of `check_closed` by number of nodes.
    theme : dict
        Colours for the lines and text.

    Returns
    -------
    matplotlib.figure.Figure
        Temperature, wet fraction and distance from the 1-D model.
    """
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), layout="constrained")
    marks = {65: "o", 129: "s"}
    for law, colour in (("default", "limit"), ("mineral", "erebus")):
        t, model = thin(histories[f"closed_1d_{law}"])
        for ax, k in zip(axes, (0, 1)):
            ax.plot(t, model[k], color=theme[colour], label=f"1-D, {law} law")
        for nodes in shares:
            t2, body = thin(histories[f"closed_{nodes}_{law}"], 40)
            for ax, k in zip(axes, (0, 1)):
                ax.plot(
                    t2,
                    body[k],
                    marks[nodes],
                    ms=4,
                    mfc="none",
                    color=theme[colour],
                    label=f"Erebus, {nodes} nodes" if law == "mineral" else None,
                )
    axes[0].set(title="(a) Hottest rock", ylabel="Temperature (K)")
    axes[1].set(title="(b) Water in the rock", ylabel="Wet fraction")
    for ax in axes[:2]:
        ax.set_xlabel("Time after the first solids (Myr)")
    ax = axes[2]
    rows = list(CHANGES)[::-1]
    for nodes, share in shares.items():
        ax.plot(
            [share[key] for key in rows],
            range(len(rows)),
            marks[nodes],
            ms=6,
            mfc="none",
            color=theme["erebus"],
            label=f"Erebus, {nodes} nodes",
        )
    for side in (-1, 1):
        ax.axvline(side, ls="--", color=theme["limit"], label="Limits" * (side > 0))
    ax.set_yticks(range(len(rows)), [CHANGES[key][1] for key in rows])
    ax.set(
        title="(c) Change between the laws",
        xlabel="Distance from the 1-D change / limit",
        xlim=(-1.25, 1.25),
        ylim=(-0.6, len(rows) + 0.4),
    )
    finish(fig, ["lower right", "lower right", "upper left"], theme)
    return fig


def growth_figure(full, half, theme):
    """Compare the growing sphere with whole and half time steps.

    Parameters
    ----------
    full, half : numpy.ndarray
        Histories with all limits of the time step, and with half of each.
    theme : dict
        Colours for the lines and text.

    Returns
    -------
    matplotlib.figure.Figure
        Temperature, wet fraction and time step.
    """
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), layout="constrained")
    for values, label, colour, style in (
        (full, "Whole step", "limit", "-"),
        (half, "Half step", "erebus", "--"),
    ):
        t, columns = thin(values)
        for ax, k in zip(axes, (0, 1, 3)):
            ax.plot(t, columns[k], style, color=theme[colour], label=label)
    axes[0].set(title="(a) Hottest rock", ylabel="Temperature (K)")
    axes[1].set(title="(b) Water in the rock", ylabel="Wet fraction")
    axes[2].set(title="(c) Time step", ylabel="Time step (yr)", yscale="log")
    for ax in axes:
        ax.set_xlabel("Time after the first solids (Myr)")
    finish(fig, ["lower right", "lower right", "lower right"], theme)
    return fig


def main(data_dir, assets_dir="docs/src/assets", preview_dir=None):
    """Check the limits, print the measures and write the figures in both themes.

    Parameters
    ----------
    data_dir, assets_dir, preview_dir : str
        Folders for the input data, SVG assets and optional PNG previews.

    Raises
    ------
    ValueError
        If a history is damaged or missing, or a value lies outside its limit.
    RuntimeError
        If text overlaps a line.
    """
    histories, measures = read_histories(Path(data_dir))
    for name, values in measures.items():
        print(name, *(f"{key}={value:.6g}" for key, value in values.items()))
    closed, growth = find_pairs(histories)
    pairs = {n: [measures[name] for name in pair] for n, pair in closed.items()}
    model = pairs.pop("1d")
    shares = {n: check_closed(body, model) for n, body in pairs.items()}
    print("distance from 1-D over the limit", shares)
    figures = {"closed": lambda theme: closed_figure(histories, shares, theme)}
    if growth:
        full, half = (histories[name] for name in growth)
        steps = [full[:, 4], half[:, 4]]
        print("half step", check_growth(*(measures[name] for name in growth), steps))
        figures["growth"] = lambda theme: growth_figure(full, half, theme)
    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    matplotlib.rcParams["svg.fonttype"] = "none"
    matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    matplotlib.rcParams["svg.hashsalt"] = "serpentine-bodies"
    for case, draw in figures.items():
        for name, theme in THEMES.items():
            fig = draw(theme)
            for ax in fig.axes:
                hits = check_ax_collisions(ax, ax.get_title())
                if hits:
                    raise RuntimeError(f"Text crosses a line: {hits}")
            stem = f"validation_serpentine_{case}_{name}"
            svg = Path(assets_dir) / f"{stem}.svg"
            write_svg(fig, svg)
            if preview_dir is not None:
                Path(preview_dir).mkdir(parents=True, exist_ok=True)
                fig.savefig(Path(preview_dir) / f"{stem}.png", dpi=100)
            plt.close(fig)
    if not growth:
        raise ValueError("No figure of the growing sphere: its histories are missing")


if __name__ == "__main__":
    if not 2 <= len(sys.argv) <= 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
