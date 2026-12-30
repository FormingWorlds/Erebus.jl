#!/usr/bin/env python3
"""Plot the pressure law, heat balance and hydration cycle of serpentine.

Run export_validation_serpentine.jl first. Pass the folder with its CSV files
as the first argument, followed by the asset folder and an optional preview folder.
"""

import re
import sys
from collections import Counter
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


def read_case(folder, name, columns, count):
    """Read one case from a Julia export.

    Parameters
    ----------
    folder : pathlib.Path
        Directory with the results.
    name, columns : str
        File stem and comma-separated field names with units.
    count : int
        Number of rows.

    Returns
    -------
    numpy.ndarray
        A row for each pressure, initial state or step.

    Raises
    ------
    ValueError
        If fields differ, a row is missing or a value is nonfinite.
    """
    with (folder / f"{name}.csv").open() as stream:
        if stream.readline().strip() != columns:
            raise ValueError(f"Unexpected fields in {name}")
        values = np.loadtxt(stream, delimiter=",")
    if (
        values.shape != (count, len(columns.split(",")))
        or not np.isfinite(values).all()
    ):
        raise ValueError(f"Incomplete or nonfinite data in {name}")
    return values


def mineral_figure(roots, slopes, theme):
    """Compare the temperature and slope of the table with the mineral calculation.

    Parameters
    ----------
    roots, slopes : numpy.ndarray
        Pressure in Pa and the reference and model values in K.
    theme : dict
        Colours for the lines and text.

    Returns
    -------
    matplotlib.figure.Figure
        Temperature, slope and their errors against pressure in MPa.

    Raises
    ------
    ValueError
        If the pressure samples do not increase or the reference slope is not positive.
    """
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.6), layout="constrained")
    for row, (values, title, units, reference, limit) in enumerate(
        (
            (
                roots,
                "(a) Breakdown temperature",
                "Temperature (K)",
                "Gibbs equilibrium",
                0.6,
            ),
            (
                slopes,
                "(c) Slope in log pressure",
                r"$\mathrm{d}T/\mathrm{d}\ln P$ (K)",
                "Clapeyron relation",
                1.0,
            ),
        )
    ):
        p, target, model = values.T
        if p[0] <= 0 or np.any(np.diff(p) <= 0) or np.any(target <= 0):
            raise ValueError(f"Invalid pressure or reference for {title}")
        left, right = axes[row]
        left.semilogx(p / 1e6, model, color=theme["erebus"], label="Erebus")
        left.semilogx(
            p / 1e6,
            target,
            "o",
            ms=5,
            mfc="none",
            color=theme["limit"],
            label=reference,
        )
        left.set(title=title, ylabel=units)
        error = model - target if row == 0 else 100 * (model / target - 1)
        right.semilogx(p / 1e6, error, "o", ms=4, color=theme["erebus"], label="Error")
        right.axhline(limit, ls="--", color=theme["limit"], label="Limits")
        right.axhline(-limit, ls="--", color=theme["limit"])
        right.margins(y=0.32)
        right.set(
            title=("(b) Temperature error", "(d) Slope error")[row],
            ylabel=("Error (K)", "Relative error (%)")[row],
        )
        for ax in (left, right):
            ax.minorticks_off()
            ax.set_xlabel("Rock pressure (MPa)")
    finish(fig, ["upper left", "lower left", "upper left", "lower left"], theme)
    return fig


def reaction_figure(box, column, theme):
    """Show the two heat balances and both directions of the reaction.

    Parameters
    ----------
    box, column : numpy.ndarray
        Initial and final temperatures in K, wet fractions and marker histories.
    theme : dict
        Colours for the lines and text.

    Returns
    -------
    matplotlib.figure.Figure
        Calorimeter states and wet fractions at 1 and 2.8 MPa.

    Raises
    ------
    ValueError
        If the starting temperatures or the order of the steps differ.
    """
    if not np.array_equal(box[:, 0], [280, 480]):
        raise ValueError("Unexpected starting temperatures")
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    for i, (ref, title, units) in enumerate(
        (
            (
                [414.5016782512, 572.2147449103],
                "(a) Final temperature",
                "Temperature (K)",
            ),
            (
                [0.5043812934419957, 0.3458052934137008],
                "(b) Final wet fraction",
                "Wet fraction",
            ),
        )
    ):
        ax = axes[i]
        ax.plot(
            [0, 1],
            ref,
            "o",
            ms=11,
            mfc="none",
            color=theme["limit"],
            label="Heat balance",
        )
        ax.plot([0, 1], box[:, i + 1], "o", ms=5, color=theme["erebus"], label="Erebus")
        ax.set_xticks([0, 1], ["280", "480"])
        ax.set(
            xlim=(-0.5, 1.5),
            xlabel="Initial temperature (K)",
            title=title,
            ylabel=units,
        )
        ax.margins(y=0.16)
    ax = axes[2]
    for p, key in [(1e6, "erebus"), (2.8e6, "limit")]:
        rows = column[column[:, 0] == p]
        if not np.array_equal(rows[:, 1], np.r_[540:641, 639:539:-1]):
            raise ValueError(f"Unexpected temperature cycle at {p} Pa")
        ax.plot(
            rows[:101, 1], rows[:101, 2], color=theme[key], label=f"{p / 1e6:g} MPa"
        )
        ax.plot(
            rows[100::4, 1], rows[100::4, 2], "o", ms=4, mfc="none", color=theme[key]
        )
    ax.axhline(0.5, ls=":", color=theme["muted"])
    ax.set(
        title="(c) Heating and cooling",
        xlabel="Temperature (K)",
        ylabel="Wet fraction",
        ylim=(-0.06, 1.06),
    )
    finish(fig, ["upper left", "upper right", "lower left"], theme)
    return fig


def write_svg(fig, path):
    """Write a figure as a small SVG file.

    Repeated labels and markers share their style in the file.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to write.
    path : pathlib.Path
        SVG file.
    """
    fig.savefig(path, metadata={"Date": None})
    text = path.read_text()
    rules = []
    for style, count in Counter(re.findall(r' style="([^"]+)"', text)).items():
        if count > 1:
            key = f"s{len(rules)}"
            text = text.replace(f' style="{style}"', f' class="{key}"')
            rules.append(f".{key}{{{style}}}")
    text = text.replace("</style>", "\n".join(rules) + "</style>")
    path.write_text("\n".join(line.rstrip() for line in text.splitlines()) + "\n")


def main(data_dir, assets_dir="docs/src/assets", preview_dir=None):
    """Write both figures in the light and dark themes.

    Parameters
    ----------
    data_dir, assets_dir, preview_dir : str
        Folders for the input data, SVG assets and optional PNG previews.

    Returns
    -------
    None
        Write the plots to disk.

    Raises
    ------
    ValueError
        If the samples are incomplete or out of order.
    RuntimeError
        If text overlaps a line.
    """
    d = Path(data_dir)
    roots = read_case(d, "roots", "P_Pa,reference_K,model_K", 40)
    slopes = read_case(d, "slopes", "P_Pa,reference_K,model_K", 34)
    box = read_case(d, "box", "start_K,final_K,wet,heat_J_mol", 2)
    column = read_case(d, "column", "P_Pa,T_K,wet,phi,heat_J_mol,pore_Pa", 402)
    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    matplotlib.rcParams["svg.fonttype"] = "none"
    matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    matplotlib.rcParams["svg.hashsalt"] = "serpentine"
    for name, theme in THEMES.items():
        for case, fig in (
            ("mineral", mineral_figure(roots, slopes, theme)),
            ("reaction", reaction_figure(box, column, theme)),
        ):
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


if __name__ == "__main__":
    if not 2 <= len(sys.argv) <= 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
