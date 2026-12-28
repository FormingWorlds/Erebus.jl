#!/usr/bin/env python3
"""Plot the core-formation validation figure in light and dark themes.

Usage: python3 scripts/generate_validation_core_formation_figures.py <run_dir> [assets_dir] [preview_dir]

The run folder comes from scripts/run_validation_core_formation.jl.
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
        "muted": "#64748B",
        "grid": "#E2E8F0",
        "perc": "#0072B2",
        "perc_65": "#D55E00",
        "perc_129": "#0072B2",
        "rain": "#009E73",
        "rain_65": "#CC79A7",
        "rain_129": "#009E73",
        "ctrl": "#64748B",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "muted": "#94A3B8",
        "grid": "#334155",
        "perc": "#38BDF8",
        "perc_65": "#FB923C",
        "perc_129": "#38BDF8",
        "rain": "#34D399",
        "rain_65": "#F472B6",
        "rain_129": "#34D399",
        "ctrl": "#94A3B8",
    },
}

PHI_PACK = 0.65
XFE_INIT = 0.20
PHI_CRIT_PERC = 0.05


def load_csv(path: Path):
    """Read a CSV file with a header into a structured numpy array."""
    return np.atleast_1d(
        np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    )


def style_axes(fig, axes, t: dict) -> None:
    """Apply theme colours `t` to `fig` and `axes`."""
    fig.patch.set_facecolor(t["fig"])
    for ax in axes:
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"], which="both")
        ax.xaxis.label.set_color(t["fg"])
        ax.yaxis.label.set_color(t["fg"])
        ax.title.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])


def style_legend(ax, t: dict, **kwargs) -> None:
    """Draw a legend styled with theme `t`."""
    leg = ax.legend(frameon=True, fontsize=8.0, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def build_figure(run_dir: Path, t: dict):
    """Build the two-panel core-formation validation figure.

    Parameters
    ----------
    run_dir : Path
        Directory containing CSV outputs of scripts/run_validation_core_formation.jl.
    t : dict
        Theme colour dictionary from THEMES.

    Returns
    -------
    matplotlib.figure.Figure
        Rendered two-panel figure.
    """
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(11.6, 4.6), constrained_layout=True, width_ratios=(1.12, 1.0)
    )

    # Panel (a): Final radial bulk metal volume fraction Xfe(r / R_p)
    p1d_perc = load_csv(run_dir / "profile_1d_perc.csv")
    p1d_rain = load_csv(run_dir / "profile_1d_rainout.csv")
    p65_perc = load_csv(run_dir / "profile_perc_nx65.csv")
    p129_perc = load_csv(run_dir / "profile_perc_nx129.csv")
    p65_rain = load_csv(run_dir / "profile_rainout_nx65.csv")

    for y_val in (PHI_PACK, XFE_INIT, PHI_CRIT_PERC):
        ax_a.plot([0.0, 1.0], [y_val, y_val], color=t["muted"], lw=0.9, ls=":", label="_child_guide")

    ax_a.plot(
        p1d_perc["r_frac"],
        p1d_perc["xfe"],
        color=t["perc"],
        lw=2.1,
        label="Percolation 1-D",
    )
    ax_a.plot(
        p65_perc["r_frac"],
        p65_perc["xfe"],
        ls="none",
        marker="D",
        ms=4.0,
        color=t["perc_65"],
        label="Percolation, Nx = 65",
    )
    ax_a.plot(
        p129_perc["r_frac"][::2],
        p129_perc["xfe"][::2],
        ls="none",
        marker="o",
        ms=3.3,
        mfc="none",
        mew=1.2,
        color=t["perc_129"],
        label="Percolation, Nx = 129",
    )

    ax_a.plot(
        p1d_rain["r_frac"],
        p1d_rain["xfe"],
        color=t["rain"],
        lw=2.1,
        ls="--",
        label="Rain-out 1-D",
    )
    ax_a.plot(
        p65_rain["r_frac"],
        p65_rain["xfe"],
        ls="none",
        marker="s",
        ms=3.8,
        color=t["rain_65"],
        label="Rain-out, Nx = 65",
    )

    ax_a.annotate(
        r"packing $\phi_\mathrm{pack} = 0.65$",
        (0.03, PHI_PACK + 0.015),
        ha="left",
        va="bottom",
        color=t["fg"],
        fontsize=8.0,
    )
    ax_a.annotate(
        r"percolation threshold $0.05$",
        (0.03, PHI_CRIT_PERC + 0.015),
        ha="left",
        va="bottom",
        color=t["fg"],
        fontsize=8.0,
    )

    ax_a.set_xlim(0.0, 1.0)
    ax_a.set_ylim(-0.02, 0.73)
    ax_a.set_xlabel(r"Normalized radius $r / R_p$")
    ax_a.set_ylabel(r"Bulk metal volume fraction $X_{\mathrm{fe}}$")
    ax_a.set_title("(a) Final metal profiles: percolation vs rain-out")
    style_legend(ax_a, t, loc="upper right")

    # Panel (b): Core growth trajectory R_c(t) / R_p
    h1d_perc = load_csv(run_dir / "history_1d_perc.csv")
    h65_perc = load_csv(run_dir / "history_perc_nx65.csv")
    h129_perc = load_csv(run_dir / "history_perc_nx129.csv")
    hslow_perc = load_csv(run_dir / "history_perc_nx65_slow.csv")
    h1d_rain = load_csv(run_dir / "history_1d_rainout.csv")
    h65_rain = load_csv(run_dir / "history_rainout_nx65.csv")
    names = (run_dir / "header.csv").read_text().strip().split(",")
    row = (run_dir / "result_rainout_nx129.csv").read_text().strip().split(",")
    end129 = {k: float(v) for k, v in zip(names, row) if k in ("rcore", "R_planet_m")}

    ax_b.plot(
        h1d_rain["t_myr"],
        h1d_rain["rc_frac"],
        color=t["rain"],
        lw=2.1,
        ls="--",
        label="Rain-out 1-D",
    )
    # The temperature limit makes the steps uneven: mark the core radius every 40 kyr
    t65 = np.asarray(h65_rain["t_myr"])
    pick = np.unique(np.searchsorted(t65, np.arange(0.04, t65[-1], 0.04)))
    ax_b.plot(
        t65[pick],
        np.asarray(h65_rain["rc_frac"])[pick],
        ls="none",
        marker="s",
        ms=4.0,
        color=t["rain_65"],
        label="Rain-out, Nx = 65",
    )
    ax_b.plot(
        [h1d_rain["t_myr"][-1]],
        [end129["rcore"] / end129["R_planet_m"]],
        ls="none",
        marker="^",
        ms=5.0,
        mfc="none",
        mew=1.2,
        color=t["rain_129"],
        label="Rain-out, Nx = 129 (end)",
    )

    ax_b.plot(
        h1d_perc["t_myr"],
        h1d_perc["rc_frac"],
        color=t["perc"],
        lw=2.1,
        label="Percolation 1-D",
    )
    ax_b.plot(
        h65_perc["t_myr"][::5],
        h65_perc["rc_frac"][::5],
        ls="none",
        marker="D",
        ms=4.0,
        color=t["perc_65"],
        label="Percolation, Nx = 65",
    )
    ax_b.plot(
        h129_perc["t_myr"][::5],
        h129_perc["rc_frac"][::5],
        ls="none",
        marker="o",
        ms=3.6,
        mfc="none",
        mew=1.2,
        color=t["perc_129"],
        label="Percolation, Nx = 129",
    )
    ax_b.plot(
        hslow_perc["t_myr"],
        hslow_perc["rc_frac"],
        color=t["ctrl"],
        lw=1.6,
        ls="-.",
        label=r"Percolation $0.1\times k_{\mathrm{ref}}$",
    )

    ax_b.set_xlim(0.0, 1.22)
    ax_b.set_ylim(-0.02, 0.95)
    ax_b.set_xlabel(r"Time after formation $t - t_{\mathrm{form}}$ (Myr)")
    ax_b.set_ylabel(r"Normalized core radius $R_c / R_p$")
    ax_b.set_title("(b) Core growth and permeability sensitivity")
    style_legend(ax_b, t, loc="upper left", ncol=2)

    style_axes(fig, (ax_a, ax_b), t)
    return fig


def main(run_dir_str: str, assets_dir_str: str = "docs/src/assets", preview_dir_str=None) -> None:
    """Render light and dark SVG figures, check zero text/line collisions, and save PNG previews."""
    run_dir = Path(run_dir_str)
    assets_dir = Path(assets_dir_str)
    assets_dir.mkdir(parents=True, exist_ok=True)
    for name, theme in THEMES.items():
        fig = build_figure(run_dir, theme)
        collisions = []
        for idx, ax in enumerate(fig.axes):
            collisions.extend(check_ax_collisions(ax, f"{name}_ax{idx}"))
        if collisions:
            plt.close(fig)
            msg = "; ".join(f"{a}: {i} {d}" for a, i, d in collisions)
            raise RuntimeError(f"Figure collision detected in {name} theme: {msg}")

        fig.savefig(
            assets_dir / f"validation_core_formation_{name}.svg",
            facecolor=fig.get_facecolor(),
            dpi=200,
        )
        if preview_dir_str is not None:
            preview_dir = Path(preview_dir_str)
            preview_dir.mkdir(parents=True, exist_ok=True)
            fig.savefig(
                preview_dir / f"validation_core_formation_{name}.png",
                dpi=140,
                facecolor=fig.get_facecolor(),
            )
            fig.savefig(
                preview_dir / f"validation_core_formation_{name}.pdf",
                facecolor=fig.get_facecolor(),
            )
        plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(
        sys.argv[1],
        sys.argv[2] if len(sys.argv) > 2 else "docs/src/assets",
        sys.argv[3] if len(sys.argv) > 3 else None,
    )
