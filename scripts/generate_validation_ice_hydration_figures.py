#!/usr/bin/env python3
"""Plot the ice-hydration-dehydration validation figure in light and dark themes.

Usage: python3 scripts/generate_validation_ice_hydration_figures.py <run_dir> [assets_dir] [preview_dir]

The run folder comes from scripts/run_validation_ice_hydration.jl.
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
        "nom": "#0072B2",
        "nom_65": "#D55E00",
        "nom_129": "#0072B2",
        "arr": "#009E73",
        "arr_65": "#CC79A7",
        "arr_129": "#009E73",
        "ctrl": "#7F1D1D",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "muted": "#94A3B8",
        "grid": "#334155",
        "nom": "#38BDF8",
        "nom_65": "#FB923C",
        "nom_129": "#38BDF8",
        "arr": "#34D399",
        "arr_65": "#F472B6",
        "arr_129": "#34D399",
        "ctrl": "#FCA5A5",
    },
}

T_MELT_ICE = 273.0
T_DEHYD = 773.0
XW_WATER_LIMITED = 0.5044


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
    leg = ax.legend(frameon=True, fontsize=7.5, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def build_figure(run_dir: Path, t: dict):
    """Build the two-panel hydrous planetesimal validation figure.

    Parameters
    ----------
    run_dir : Path
        Directory containing CSV outputs of scripts/run_validation_ice_hydration.jl.
    t : dict
        Theme colour dictionary from THEMES.

    Returns
    -------
    matplotlib.figure.Figure
        Rendered two-panel figure.
    """
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(12.0, 4.8), constrained_layout=True, width_ratios=(1.12, 1.0)
    )

    # Panel (a): Central temperature evolution showing 273 K and 773 K plateaus
    h1d_nom = load_csv(run_dir / "history_1d_nom.csv")
    h65_nom = load_csv(run_dir / "history_hydrous_nx65.csv")
    h129_nom = load_csv(run_dir / "history_hydrous_nx129.csv")
    h65_nodeh = load_csv(run_dir / "history_hydrous_nx65_nodehyd.csv")
    h1d_arr = load_csv(run_dir / "history_1d_arr.csv")
    h65_arr = load_csv(run_dir / "history_arrhenius_nx65.csv")
    h129_arr = load_csv(run_dir / "history_arrhenius_nx129.csv")

    for y_val in (T_MELT_ICE, T_DEHYD):
        ax_a.plot(
            [0.0, 1.28],
            [y_val, y_val],
            color=t["muted"],
            lw=0.9,
            ls=":",
            label="_child_guide",
        )

    ax_a.plot(
        h65_nodeh["t_myr"],
        h65_nodeh["tc_K"],
        color=t["ctrl"],
        lw=1.6,
        ls="-.",
        label="No dehydration, Nx = 65",
    )
    ax_a.plot(
        h1d_arr["t_myr"],
        h1d_arr["tc_K"],
        color=t["arr"],
        lw=2.0,
        ls="--",
        label=r"Water-limited ($\phi_0=0.20$) 1-D",
    )
    ax_a.plot(
        h65_arr["t_myr"][::9],
        h65_arr["tc_K"][::9],
        ls="none",
        marker="s",
        ms=3.8,
        color=t["arr_65"],
        label=r"Water-limited, Nx = 65",
    )
    ax_a.plot(
        h129_arr["t_myr"][::9],
        h129_arr["tc_K"][::9],
        ls="none",
        marker="^",
        ms=3.8,
        mfc="none",
        mew=1.2,
        color=t["arr_129"],
        label=r"Water-limited, Nx = 129",
    )
    ax_a.plot(
        h1d_nom["t_myr"],
        h1d_nom["tc_K"],
        color=t["nom"],
        lw=2.1,
        label=r"Water-rich ($\phi_0=0.35$) 1-D",
    )
    ax_a.plot(
        h65_nom["t_myr"][::9],
        h65_nom["tc_K"][::9],
        ls="none",
        marker="D",
        ms=4.0,
        color=t["nom_65"],
        label="Water-rich, Nx = 65",
    )
    ax_a.plot(
        h129_nom["t_myr"][::9],
        h129_nom["tc_K"][::9],
        ls="none",
        marker="o",
        ms=3.6,
        mfc="none",
        mew=1.2,
        color=t["nom_129"],
        label="Water-rich, Nx = 129",
    )

    ax_a.annotate(
        "ice fusion (273 K)",
        (0.22, T_MELT_ICE - 22.0),
        ha="left",
        va="top",
        color=t["fg"],
        fontsize=8.0,
    )
    ax_a.annotate(
        "dehydration (773 K)",
        (0.03, T_DEHYD + 20.0),
        ha="left",
        va="bottom",
        color=t["fg"],
        fontsize=8.0,
    )

    ax_a.set_xlim(0.0, 1.28)
    ax_a.set_ylim(140.0, 1260.0)
    ax_a.set_xlabel(r"Time after formation $t - t_{\mathrm{form}}$ (Myr)")
    ax_a.set_ylabel(r"Peak / central temperature $T_c$ (K)")
    ax_a.set_title("(a) Thermal plateaus at 273 K and 773 K")
    style_legend(ax_a, t, loc="lower right")

    # Panel (b): Outer radial shell structure X_W(r / R_p) showing 3 concentric zones
    p1d_nom = load_csv(run_dir / "profile_1d_nom.csv")
    p65_nom = load_csv(run_dir / "profile_hydrous_nx65.csv")
    p129_nom = load_csv(run_dir / "profile_hydrous_nx129.csv")
    p1d_arr = load_csv(run_dir / "profile_1d_arr.csv")
    p65_arr = load_csv(run_dir / "profile_arrhenius_nx65.csv")
    p129_arr = load_csv(run_dir / "profile_arrhenius_nx129.csv")
    hdr_cols = [
        c.strip()
        for c in (run_dir / "header.csv").read_text(encoding="utf-8").strip().split(",")
    ]
    nom_vals = (
        (run_dir / "result_hydrous_nx129.csv")
        .read_text(encoding="utf-8")
        .strip()
        .split(",")
    )
    nom_row = dict(zip(hdr_cols, nom_vals, strict=True))
    rp_m = float(nom_row["R_planet_m"])
    rdry_frac = float(nom_row["r_dry_ref"]) / rp_m
    rhyd_frac = float(nom_row["r_hyd_ref"]) / rp_m

    for y_val in (XW_WATER_LIMITED, 1.0):
        ax_b.plot(
            [0.70, 1.005],
            [y_val, y_val],
            color=t["muted"],
            lw=0.9,
            ls=":",
            label="_child_guide",
        )
    for x_val in (rdry_frac, rhyd_frac):
        ax_b.plot(
            [x_val, x_val],
            [-0.06, 1.13],
            color=t["muted"],
            lw=0.9,
            ls=":",
            label="_child_guide",
        )

    ax_b.plot(
        p1d_arr["r_frac"],
        p1d_arr["xw"],
        color=t["arr"],
        lw=2.0,
        ls="--",
        label=r"Water-limited ($\phi_0=0.20$) 1-D",
    )
    ax_b.plot(
        p65_arr["r_frac"],
        p65_arr["xw"],
        ls="none",
        marker="s",
        ms=3.9,
        color=t["arr_65"],
        label="Water-limited, Nx = 65",
    )
    ax_b.plot(
        p129_arr["r_frac"],
        p129_arr["xw"],
        ls="none",
        marker="^",
        ms=3.8,
        mfc="none",
        mew=1.2,
        color=t["arr_129"],
        label="Water-limited, Nx = 129",
    )
    ax_b.plot(
        p1d_nom["r_frac"],
        p1d_nom["xw"],
        color=t["nom"],
        lw=2.1,
        label=r"Water-rich ($\phi_0=0.35$) 1-D",
    )
    ax_b.plot(
        p65_nom["r_frac"],
        p65_nom["xw"],
        ls="none",
        marker="D",
        ms=4.1,
        color=t["nom_65"],
        label="Water-rich, Nx = 65",
    )
    ax_b.plot(
        p129_nom["r_frac"],
        p129_nom["xw"],
        ls="none",
        marker="o",
        ms=3.7,
        mfc="none",
        mew=1.2,
        color=t["nom_129"],
        label="Water-rich, Nx = 129",
    )

    ax_b.set_xlim(0.70, 1.005)
    ax_b.set_ylim(-0.06, 1.13)
    ax_b.set_xlabel(r"Normalized radius $r / R_p$")
    ax_b.set_ylabel(r"Wet silicate molar fraction $X_W$")
    ax_b.set_title("(b) Dehydrated core, serpentine shell, and icy crust")
    style_legend(ax_b, t, loc="center left")

    style_axes(fig, (ax_a, ax_b), t)
    return fig


def main(
    run_dir_str: str, assets_dir_str: str = "docs/src/assets", preview_dir_str=None
) -> None:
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
            assets_dir / f"validation_ice_hydration_{name}.svg",
            facecolor=fig.get_facecolor(),
            dpi=200,
        )
        if preview_dir_str is not None:
            preview_dir = Path(preview_dir_str)
            preview_dir.mkdir(parents=True, exist_ok=True)
            fig.savefig(
                preview_dir / f"validation_ice_hydration_{name}.png",
                dpi=140,
                facecolor=fig.get_facecolor(),
            )
            fig.savefig(
                preview_dir / f"validation_ice_hydration_{name}.pdf",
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
