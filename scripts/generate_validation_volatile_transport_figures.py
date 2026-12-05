#!/usr/bin/env python3
"""Plot the volatile-transport, core-partitioning, degassing, and escape validation figures.

Usage: python3 scripts/generate_validation_volatile_transport_figures.py <run_dir> [assets_dir] [preview_dir]

Reads CSV outputs produced by scripts/run_validation_volatile_transport.jl and renders
light and dark SVG pairs checked for zero text/line/legend overlaps.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.ticker import NullFormatter, ScalarFormatter  # noqa: E402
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
        "blue": "#0072B2",
        "orange": "#D55E00",
        "green": "#009E73",
        "purple": "#CC79A7",
        "amber": "#E69F00",
        "slate": "#334155",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "muted": "#94A3B8",
        "grid": "#334155",
        "blue": "#38BDF8",
        "orange": "#FB923C",
        "green": "#34D399",
        "purple": "#F472B6",
        "amber": "#FBBF24",
        "slate": "#CBD5E1",
    },
}


def load_csv(path: Path):
    """Read a CSV file with a header into a structured numpy array."""
    return np.atleast_1d(
        np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    )


def load_result_map(run_dir: Path) -> dict:
    """Read all `result_<tag>.csv` rows in `run_dir` keyed by tag."""
    hdr = [
        c.strip()
        for c in (run_dir / "header.csv").read_text(encoding="utf-8").strip().split(",")
    ]
    out = {}
    for p in sorted(run_dir.glob("result_*.csv")):
        vals = p.read_text(encoding="utf-8").strip().split(",")
        row = dict(zip(hdr, vals, strict=True))
        out[row["tag"]] = row
    return out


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
    leg = ax.legend(frameon=True, fontsize=7.6, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def build_transport_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 1: radial metal/volatile profiles across Nx and H/C/S reservoir closure."""
    fig = plt.figure(figsize=(12.0, 5.0), constrained_layout=True)
    gs = GridSpec(2, 2, figure=fig, width_ratios=(1.12, 1.0))
    ax_a1 = fig.add_subplot(gs[0, 0])
    ax_a2 = fig.add_subplot(gs[1, 0], sharex=ax_a1)
    ax_b = fig.add_subplot(gs[:, 1])

    p1d = load_csv(run_dir / "profile_1d_mo.csv")
    p33 = load_csv(run_dir / "profile_grid_nx33.csv")
    p65 = load_csv(run_dir / "profile_grid_nx65.csv")
    p129 = load_csv(run_dir / "profile_grid_nx129.csv")

    ax_a1.plot(
        p1d["r_frac"], p1d["Xfe"], color=t["blue"], lw=2.0, label="1-D spherical"
    )
    ax_a1.plot(
        p33["r_frac"],
        p33["Xfe"],
        ls="none",
        marker="o",
        ms=4.2,
        mfc="none",
        mew=1.1,
        color=t["amber"],
        label="2-D Nx = 33",
    )
    ax_a1.plot(
        p65["r_frac"][::2],
        p65["Xfe"][::2],
        ls="none",
        marker="s",
        ms=3.8,
        color=t["orange"],
        label="2-D Nx = 65",
    )
    ax_a1.plot(
        p129["r_frac"][::4],
        p129["Xfe"][::4],
        ls="none",
        marker="^",
        ms=4.0,
        mfc="none",
        mew=1.2,
        color=t["green"],
        label="2-D Nx = 129",
    )
    ax_a1.set_ylabel(r"Metal fraction $X_{\mathrm{fe}}$ [-]")
    ax_a1.set_ylim(-0.04, 0.82)
    ax_a1.set_xlim(0.0, 1.02)
    ax_a1.set_title(
        r"(a) Differentiating magma-ocean profiles ($R_p = 50\ \mathrm{km}$)"
    )
    style_legend(ax_a1, t, loc="upper right", ncol=2)

    ax_a2.plot(
        p1d["r_frac"],
        p1d["w_H2O_wtpct"],
        color=t["blue"],
        lw=2.0,
        label="1-D spherical",
    )
    ax_a2.plot(
        p33["r_frac"],
        p33["XH2O_wtpct"],
        ls="none",
        marker="o",
        ms=4.2,
        mfc="none",
        mew=1.1,
        color=t["amber"],
        label="2-D Nx = 33",
    )
    ax_a2.plot(
        p65["r_frac"][::2],
        p65["XH2O_wtpct"][::2],
        ls="none",
        marker="s",
        ms=3.8,
        color=t["orange"],
        label="2-D Nx = 65",
    )
    ax_a2.plot(
        p129["r_frac"][::4],
        p129["XH2O_wtpct"][::4],
        ls="none",
        marker="^",
        ms=4.0,
        mfc="none",
        mew=1.2,
        color=t["green"],
        label="2-D Nx = 129",
    )
    ax_a2.set_xlabel(r"Normalized radius $r / R_p$ [-]")
    ax_a2.set_ylabel(r"Silicate $\mathrm{H_2O}$ [wt%]")
    ax_a2.set_ylim(-0.06, 1.30)

    # Panel (b): Elemental reservoir fractions (1-D vs 2-D Nx = 65) for H, C, and S
    r65 = res_map["grid_nx65"]
    fc_c_2d = float(r65["f_core_C"])
    fc_c_1d = float(r65["f_core_C_ref"])
    fo_c_2d = float(r65["f_outgas_C"])
    fo_c_1d = float(r65["f_outgas_C_ref"])
    fc_s_2d = float(r65["f_core_S"])
    fc_s_1d = float(r65["f_core_S_ref"])
    fo_h_2d = float(r65["f_outgas_H"])
    fo_h_1d = float(r65["f_outgas_H_ref"])
    fr_h_2d = float(r65["f_retained_primary"])
    fr_h_1d = float(r65["f_retained_primary_ref"])

    x_pos = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    vals_1d = np.array([fr_h_1d, fo_h_1d, fc_c_1d, fo_c_1d, fc_s_1d])
    vals_2d = np.array([fr_h_2d, fo_h_2d, fc_c_2d, fo_c_2d, fc_s_2d])
    labels_b = [
        r"$\mathrm{H}$ retained",
        r"$\mathrm{H}$ outgas",
        r"$\mathrm{C}$ core",
        r"$\mathrm{C}$ outgas",
        r"$\mathrm{S}$ core",
    ]
    ax_b.plot(
        x_pos - 0.12,
        vals_1d,
        ls="none",
        marker="o",
        ms=7.0,
        color=t["blue"],
        label="1-D spherical reference",
    )
    ax_b.plot(
        x_pos + 0.12,
        vals_2d,
        ls="none",
        marker="s",
        ms=6.5,
        color=t["orange"],
        label="2-D Erebus (Nx = 65)",
    )
    for idx in range(len(x_pos)):
        ax_b.plot(
            [x_pos[idx] - 0.12, x_pos[idx] + 0.12],
            [vals_1d[idx], vals_2d[idx]],
            color=t["muted"],
            lw=1.2,
            label="_nolegend_",
        )
    ax_b.set_xticks(x_pos)
    ax_b.set_xticklabels(labels_b)
    ax_b.set_xlim(-0.6, 4.6)
    ax_b.set_ylim(-0.05, 1.12)
    ax_b.set_ylabel("Mass fraction of initial element inventory [-]")
    ax_b.set_title("(b) Multi-element reservoir partitioning parity")
    style_legend(ax_b, t, loc="upper left")

    style_axes(fig, (ax_a1, ax_a2, ax_b), t)
    return fig


def build_dichotomy_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 2: dual t_form retention dichotomy and Rp escape retention sweep."""
    fig = plt.figure(figsize=(12.0, 4.8), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig, width_ratios=(1.08, 1.0))
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    c_mo = load_csv(run_dir / "curve_1d_mo_tform.csv")
    c_hy = load_csv(run_dir / "curve_1d_hyd_tform.csv")

    ax_a.plot(
        c_mo["t_form_myr"],
        c_mo["f_retained_H"],
        color=t["orange"],
        lw=2.1,
        label=r"Magma ocean $\mathrm{H}$ (1-D)",
    )
    mo_tags = ["mo_tf0p20", "mo_tf0p27", "mo_tf0p35", "mo_tf0p42", "mo_tf2p50"]
    mo_x = [float(res_map[k]["t_form_myr"]) for k in mo_tags]
    mo_y = [float(res_map[k]["f_retained_primary"]) for k in mo_tags]
    ax_a.plot(
        mo_x,
        mo_y,
        ls="none",
        marker="s",
        ms=5.8,
        color=t["orange"],
        label=r"Magma ocean $\mathrm{H}$ (2-D Nx = 65)",
    )

    ax_a.plot(
        c_hy["t_form_myr"],
        c_hy["f_water_retained"],
        color=t["blue"],
        lw=2.1,
        ls="--",
        label=r"Bound $\mathrm{H_2O}$ (serpentine, 1-D)",
    )
    hy_tags = ["hyd_tf1p10", "hyd_tf1p35", "hyd_tf1p65", "hyd_tf2p10", "hyd_tf3p00"]
    hy_x = [float(res_map[k]["t_form_myr"]) for k in hy_tags]
    hy_y = [float(res_map[k]["f_retained_primary"]) for k in hy_tags]
    ax_a.plot(
        hy_x,
        hy_y,
        ls="none",
        marker="o",
        ms=6.0,
        mfc="none",
        mew=1.4,
        color=t["blue"],
        label=r"Bound $\mathrm{H_2O}$ (serpentine, 2-D Nx = 65)",
    )
    ax_a.set_xlabel(r"Formation time after CAIs $t_{\mathrm{form}}$ [Myr]")
    ax_a.set_ylabel(r"Retained $\mathrm{H}$ or bound $\mathrm{H_2O}$ fraction [-]")
    ax_a.set_xlim(0.10, 3.35)
    ax_a.set_ylim(0.0, 1.18)
    ax_a.set_title(r"(a) Volatile retention and dehydration vs $t_{\mathrm{form}}$")
    style_legend(ax_a, t, loc="lower right")

    # Panel (b): Escape mass loss fraction vs planetesimal radius Rp
    c_es = load_csv(run_dir / "curve_1d_escape_rp.csv")
    ax_b.plot(
        c_es["R_p_km"],
        c_es["esc_frac_total"],
        color=t["blue"],
        lw=2.2,
        label="Total outgassed escape (1-D)",
    )
    ax_b.plot(
        c_es["R_p_km"],
        c_es["esc_frac_H2"],
        color=t["green"],
        lw=2.0,
        ls=":",
        zorder=4,
        label=r"$\mathrm{H_2}$ escape (1-D)",
    )
    ax_b.plot(
        c_es["R_p_km"],
        c_es["esc_frac_CO2"],
        color=t["purple"],
        lw=1.8,
        ls="--",
        label=r"$\mathrm{CO_2}$ crossover escape (1-D)",
    )
    es_tags = ["esc_r35", "esc_r50", "esc_r150", "esc_r300"]
    es_x = [float(res_map[k]["R_planet_m"]) * 1.0e-3 for k in es_tags]
    es_y = [float(res_map[k]["esc_frac_total"]) for k in es_tags]
    ax_b.plot(
        es_x,
        es_y,
        ls="none",
        marker="s",
        ms=6.2,
        zorder=5,
        color=t["orange"],
        label="Total escape (2-D Nx = 65)",
    )
    ax_b.set_xscale("log")
    ax_b.set_xticks([35, 50, 100, 150, 300])
    ax_b.xaxis.set_major_formatter(ScalarFormatter())
    ax_b.xaxis.set_minor_formatter(NullFormatter())
    ax_b.set_xlabel(r"Planetesimal radius $R_p$ [km]")
    ax_b.set_ylabel("Escaped fraction of outgassed volatiles [-]")
    ax_b.set_xlim(26.0, 520.0)
    ax_b.set_ylim(-0.04, 0.72)
    ax_b.set_title(r"(b) Crossover escape loss vs body radius $R_p$")
    style_legend(ax_b, t, loc="upper right")

    style_axes(fig, (ax_a, ax_b), t)
    return fig


def render_and_check(
    fig, stem: str, name: str, assets_dir: Path, preview_dir_str
) -> None:
    """Validate zero collisions on `fig` and save SVG (plus optional PNG/PDF previews)."""
    collisions = []
    for idx, ax in enumerate(fig.axes):
        collisions.extend(check_ax_collisions(ax, f"{stem}_{name}_ax{idx}"))
    if collisions:
        plt.close(fig)
        msg = "; ".join(f"{a}: {i} {d}" for a, i, d in collisions)
        raise RuntimeError(f"Figure collision detected in {stem}_{name}: {msg}")

    fig.savefig(
        assets_dir / f"{stem}_{name}.svg",
        facecolor=fig.get_facecolor(),
        dpi=200,
    )
    if preview_dir_str is not None:
        preview_dir = Path(preview_dir_str)
        preview_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(
            preview_dir / f"{stem}_{name}.png",
            dpi=140,
            facecolor=fig.get_facecolor(),
        )
        fig.savefig(
            preview_dir / f"{stem}_{name}.pdf",
            facecolor=fig.get_facecolor(),
        )
    plt.close(fig)


def main(
    run_dir_str: str, assets_dir_str: str = "docs/src/assets", preview_dir_str=None
) -> None:
    """Render light and dark SVG figure pairs and verify zero collisions."""
    run_dir = Path(run_dir_str)
    assets_dir = Path(assets_dir_str)
    assets_dir.mkdir(parents=True, exist_ok=True)
    res_map = load_result_map(run_dir)
    for name, theme in THEMES.items():
        fig1 = build_transport_figure(run_dir, res_map, theme)
        render_and_check(
            fig1, "validation_volatile_transport", name, assets_dir, preview_dir_str
        )
        fig2 = build_dichotomy_figure(run_dir, res_map, theme)
        render_and_check(
            fig2, "validation_volatile_dichotomy", name, assets_dir, preview_dir_str
        )


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(
        sys.argv[1],
        sys.argv[2] if len(sys.argv) > 2 else "docs/src/assets",
        sys.argv[3] if len(sys.argv) > 3 else None,
    )
