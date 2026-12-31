"""Plot the component errors from check_umfpack_flux.py in both site themes."""

from io import StringIO
from pathlib import Path
import sys

from generate_validation_momentum_figures import THEMES, legend, style
import matplotlib.pyplot as plt
import numpy as np

if len(sys.argv) != 3:
    raise SystemExit(
        "Usage: python3 scripts/generate_validation_umfpack_figure.py <report> <output_dir>"
    )

rows = [line.split() for line in Path(sys.argv[1]).read_text().splitlines()]
if [row[:2] for row in rows] != [[c, v] for c in "AB" for v in ("qx", "qy")]:
    raise ValueError("Expected the x and y fluxes for cases A and B in order")
values = np.array([row[2:] for row in rows], dtype=float)
if (
    values.shape != (4, 5)
    or not np.isfinite(values).all()
    or np.any(values[:, :3] <= 0)
):
    raise ValueError(
        "Expected a positive peak and positive errors for a logarithmic plot"
    )
if np.any(values[:, 3:] < 0) or np.any(values[:, 3:] >= 1e-25):
    raise ValueError("The reference calculation did not converge")

plt.rcParams["svg.hashsalt"] = "flux"
x = np.arange(len(rows))
before, after = values[:, 1:3].T
for name, theme in THEMES.items():
    fig, ax = plt.subplots(figsize=(7, 3.8), layout="constrained")
    style(fig, [ax], theme)
    ax.set_yscale("log")
    ax.minorticks_off()
    ax.grid(False, axis="x")
    ax.set_xticks(x, [f"{case}, {field[-1]}" for case, field, *_ in rows])
    ax.set_xlabel("Case and flux component")
    ax.set_ylabel("Flux error / reference peak")
    ax.margins(x=0.13, y=0.12)
    ax.vlines(x, before, after, color=theme["fg"], alpha=0.5)
    ax.plot(
        x,
        before,
        "o",
        ms=9,
        fillstyle="none",
        color=theme["ref"],
        label="Before correction",
        gid="before",
    )
    ax.plot(
        x, after, "s", ms=5, color=theme["c65"], label="After correction", gid="after"
    )
    legend(ax, theme, loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2)
    output = Path(sys.argv[2]) / f"validation_umfpack_flux_{name}.svg"
    svg = StringIO()
    fig.savefig(svg, format="svg", metadata={"Date": None})
    with output.open("x", encoding="utf-8") as stream:
        for line in svg.getvalue().splitlines():
            print(line.rstrip(), file=stream)
    plt.close(fig)
