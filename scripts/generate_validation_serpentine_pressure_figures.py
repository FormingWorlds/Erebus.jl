#!/usr/bin/env python3
"""Plot the pressure of the rock and print the error table for a sphere with a dense core.

Read the two CSV files from export_validation_serpentine_pressure.jl.
Run with --shifts to write the 40 pairs of marker shifts to standard output.
"""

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
from generate_validation_rock_with_metal_figures import finish, panels  # noqa: E402


def read_sample(data_dir):
    """Read the profiles and print the relative errors for the dense core.

    Parameters
    ----------
    data_dir : str
        Folder with profiles.csv (m and Pa) and pressure_errors.csv (fractions).

    Returns
    -------
    tuple
        Profiles, dense core errors, grid sizes and root mean square errors in percent.

    Raises
    ------
    ValueError
        If values are nonfinite or the random shifts differ from the requested sample.
    """
    profiles = np.genfromtxt(Path(data_dir) / "profiles.csv", delimiter=",", names=True)
    errors = np.genfromtxt(
        Path(data_dir) / "pressure_errors.csv",
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf-8",
    )
    for data in (profiles, errors):
        for field in data.dtype.names:
            if field != "sample" and not np.isfinite(data[field]).all():
                raise ValueError(f"Nonfinite value in {field}")
    core = errors[errors["core_kg_m3"] == 7000]
    shifts = np.random.default_rng(1).random((40, 2))
    nodes = (33, 65, 129, 257, 513)
    rms = []
    for n in nodes:
        rows = core[(core["nodes"] == n) & (core["sample"] == "random")]
        expected = shifts[:16] if n == 513 else shifts
        if not np.array_equal(np.column_stack((rows["x"], rows["y"])), expected):
            raise ValueError(f"Unexpected shifts at {n} nodes")
        pct = 100 * np.column_stack((rows["centre"], rows["half"]))
        rms.append(np.sqrt(np.mean(pct**2, axis=0)))
        c, h = rms[-1]
        mc, mh = np.mean(pct, axis=0)
        print(f"| {n} | {len(rows)} | {c:.6f} | {h:.6f} | {mc:+.6f} | {mh:+.6f} |")
    return profiles, core, nodes, rms


def pressure_figure(profiles, core, nodes, rms, theme):
    """Compare the pressure profiles and the errors at fixed and random positions.

    Parameters
    ----------
    profiles, core : numpy.ndarray
        Radial profiles in Pa and relative errors for the dense core.
    nodes, rms : sequence
        Grid sizes and root mean square errors in percent at both radii.
    theme : dict
        Colours for the lines and text.

    Returns
    -------
    matplotlib.figure.Figure
        Pressure and error panels.

    Raises
    ------
    ValueError
        If a radius or a fixed position is missing.
    RuntimeError
        If text overlaps a line.
    """
    fig, (a, b, c) = panels(3, height=4.0)
    for rho, label, colour, marker in (
        (3000, "Uniform", theme["erebus"], "o"),
        (7000, "Dense core", theme["limit"], "s"),
    ):
        p = profiles[(profiles["core_kg_m3"] == rho) & (profiles["nodes"] == 129)]
        if len(p) != 201:
            raise ValueError(f"Expected 201 radii for density {rho}")
        r = p["r_m"] / 1000
        a.plot(r, p["exact_Pa"] / 1e6, color=colour, label=label)
        a.plot(
            r[::10],
            p["model_Pa"][::10] / 1e6,
            marker,
            color=colour,
            mfc="none",
            ms=5,
        )
    a.set(
        title="(a) Weight of the rock",
        xlabel="Radius (km)",
        ylabel="Overburden pressure (MPa)",
    )

    for n, shift, key in [(65, -0.2, "erebus"), (129, 0.2, "limit")]:
        p = core[(core["nodes"] == n) & (core["sample"] == "fixed")]
        if list(zip(p["x"], p["y"])) != [(0, 0), (0.5, 0), (0, 0.5), (0.5, 0.5)]:
            raise ValueError(f"Unexpected fixed positions at {n} nodes")
        b.bar(
            np.arange(4) + shift,
            100 * abs(p["centre"]),
            width=0.38,
            color=theme[key],
            label=f"{n} nodes",
        )
    b.set_xticks(np.arange(4), ["Centre", "Edge x", "Edge y", "Corner"])
    b.set(
        title="(b) Dense core, fixed shifts",
        ylabel="Absolute error at centre (%)",
        xlabel="Position in a marker square",
    )

    for y, marker, key, where in zip(
        np.transpose(rms),
        ("o", "s"),
        ("erebus", "limit"),
        ("Centre", "Half radius"),
        strict=True,
    ):
        c.loglog(nodes, y, marker + "-", color=theme[key], label=where)
    c.set_xticks(nodes, nodes)
    c.minorticks_off()
    c.set(
        title="(c) Dense core, random shifts",
        xlabel="Nodes per side",
        ylabel="Root mean square error (%)",
    )
    finish(fig, ["upper right", "upper left", "upper right"], theme)
    for ax in fig.axes:
        collisions = check_ax_collisions(ax, ax.get_title())
        if collisions:
            raise RuntimeError(f"Text crosses a line: {collisions}")
    return fig


def main(data_dir, assets_dir="docs/src/assets", preview_dir=None):
    """Draw the pressure profiles, the four fixed positions and the random sample.

    Parameters
    ----------
    data_dir : str
        Folder with profiles.csv (m and Pa) and pressure_errors.csv (fractions).
    assets_dir : str
        Folder for the light and dark SVG files.
    preview_dir : str, optional
        Folder for PNG previews.

    Returns
    -------
    None
        Write the plots to disk and the error table to standard output.

    Raises
    ------
    ValueError
        If a sample is incomplete, contains nonfinite values or uses other shifts.
    RuntimeError
        If text overlaps a line.
    """
    sample = read_sample(data_dir)
    Path(assets_dir).mkdir(parents=True, exist_ok=True)
    matplotlib.rcParams["svg.fonttype"] = "none"
    matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    matplotlib.rcParams["svg.hashsalt"] = "serpentine-pressure"
    for name, theme in THEMES.items():
        fig = pressure_figure(*sample, theme)
        stem = f"validation_serpentine_pressure_{name}"
        svg = Path(assets_dir) / f"{stem}.svg"
        fig.savefig(svg, metadata={"Date": None})
        svg.write_text(
            "\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n"
        )
        if preview_dir is not None:
            Path(preview_dir).mkdir(parents=True, exist_ok=True)
            fig.savefig(Path(preview_dir) / f"{stem}.png", dpi=110)
        plt.close(fig)


if __name__ == "__main__":
    if sys.argv[1:] == ["--shifts"]:
        np.savetxt(sys.stdout, np.random.default_rng(1).random((40, 2)), fmt="%.17g")
    elif 2 <= len(sys.argv) <= 4:
        main(*sys.argv[1:])
    else:
        sys.exit(__doc__)
