#!/usr/bin/env python3
"""Plot the progressive-accretion, domain-telescoping, cold-lid, and impact-burial validation figures.

Usage: python3 scripts/generate_validation_accretion_telescoping_figures.py <run_dir> [assets_dir]

Reads CSV outputs produced by scripts/run_validation_accretion_telescoping.jl and renders
light and dark SVG pairs checked for zero text/line/legend overlaps.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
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
        ax.tick_params(colors=t["fg"], which="both", labelsize=8.5)
        ax.xaxis.label.set_color(t["fg"])
        ax.yaxis.label.set_color(t["fg"])
        ax.title.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.75)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])


def style_legend(ax, t: dict, **kwargs) -> None:
    """Draw a legend placed outside or in clear space with theme `t`."""
    leg = ax.legend(frameon=True, fontsize=7.4, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def build_cold_lid_figure(run_dir: Path, t: dict):
    """Build Figure 1: 3-zone radial structure (T_max, X_W), telescoping parity, and T_c(t) history."""
    fig = plt.figure(figsize=(12.2, 5.4), constrained_layout=True)
    gs = GridSpec(2, 2, figure=fig, width_ratios=(1.10, 1.0))
    ax_t = fig.add_subplot(gs[0, 0])
    ax_xw = fig.add_subplot(gs[1, 0], sharex=ax_t)
    ax_h = fig.add_subplot(gs[:, 1])

    p1d = load_csv(run_dir / "profile_1d_icy.csv")
    p33 = load_csv(run_dir / "profile_grid_nx33.csv")
    p65 = load_csv(run_dir / "profile_grid_nx65.csv")
    p129 = load_csv(run_dir / "profile_grid_nx129.csv")
    ptel0 = load_csv(run_dir / "profile_tel0_nx65.csv")
    ptel2 = load_csv(run_dir / "profile_tel2_nx65.csv")

    ax_t.plot(p1d["r_frac"], p1d["T_max_K"], color=t["blue"], lw=2.0, label="1-D spherical")
    ax_t.plot(
        p33["r_frac"],
        p33["T_max_K"],
        ls="none",
        marker="o",
        ms=4.2,
        mfc="none",
        mew=1.1,
        color=t["amber"],
        label="2-D Nx = 17->33",
    )
    ax_t.plot(
        p65["r_frac"][::2],
        p65["T_max_K"][::2],
        ls="none",
        marker="s",
        ms=3.8,
        color=t["orange"],
        label="2-D Nx = 33->65",
    )
    ax_t.plot(
        p129["r_frac"][::3],
        p129["T_max_K"][::3],
        ls="none",
        marker="^",
        ms=4.0,
        mfc="none",
        mew=1.1,
        color=t["green"],
        label="2-D Nx = 65->129",
    )
    ax_t.axhline(273.0, color=t["muted"], ls="--", lw=1.0, label="273 K / 773 K fronts")
    ax_t.axhline(773.0, color=t["muted"], ls="--", lw=1.0)
    ax_t.set_ylabel(r"Peak $T_{\max}$ [K]", fontsize=9.0)
    ax_t.set_xlim(0.0, 1.03)
    ax_t.set_ylim(0.0, 1180.0)
    ax_t.set_title(
        "(a) Radial peak temperature and hydrated mineral zones",
        fontsize=9.5,
        pad=6,
    )
    plt.setp(ax_t.get_xticklabels(), visible=False)
    style_legend(
        ax_t,
        t,
        loc="upper right",
        ncol=2,
        borderaxespad=0.35,
        handletextpad=0.35,
        columnspacing=0.7,
    )

    ax_xw.plot(p1d["r_frac"], p1d["xw"], color=t["blue"], lw=2.0, label="1-D spherical")
    ax_xw.plot(
        p65["r_frac"][::2],
        p65["xw"][::2],
        ls="none",
        marker="s",
        ms=3.8,
        color=t["orange"],
        label="1-level (33->65)",
    )
    ax_xw.plot(
        ptel0["r_frac"][1::2],
        ptel0["xw"][1::2],
        ls="none",
        marker="o",
        ms=4.4,
        mfc="none",
        mew=1.1,
        color=t["purple"],
        label="0-level (65)",
    )
    ax_xw.plot(
        ptel2["r_frac"][::2],
        ptel2["xw"][::2],
        ls="none",
        marker="D",
        ms=3.6,
        mfc="none",
        mew=1.1,
        color=t["green"],
        label="2-level (17->65)",
    )
    ax_xw.set_xlabel(r"Normalized radius $r / R_{\mathrm{final}}$ [-]", fontsize=9.0)
    ax_xw.set_ylabel(r"Wet fraction $X_W$ [-]", fontsize=9.0)
    ax_xw.set_ylim(-0.08, 1.34)
    style_legend(
        ax_xw,
        t,
        loc="upper left",
        ncol=2,
        borderaxespad=0.35,
        handletextpad=0.35,
        columnspacing=0.7,
    )

    h1d = load_csv(run_dir / "history_1d_icy.csv")
    h33 = load_csv(run_dir / "history_grid_nx33.csv")
    h65 = load_csv(run_dir / "history_grid_nx65.csv")
    h129 = load_csv(run_dir / "history_grid_nx129.csv")

    ax_h.plot(
        h1d["t_myr"], h1d["T_centre_K"], color=t["blue"], lw=2.1, label="1-D spherical"
    )
    ax_h.plot(
        h33["t_myr"][::6],
        h33["T_centre_K"][::6],
        ls="none",
        marker="o",
        ms=4.3,
        mfc="none",
        mew=1.1,
        color=t["amber"],
        label="2-D Nx = 17->33",
    )
    ax_h.plot(
        h65["t_myr"][::6],
        h65["T_centre_K"][::6],
        ls="none",
        marker="s",
        ms=3.9,
        color=t["orange"],
        label="2-D Nx = 33->65",
    )
    ax_h.plot(
        h129["t_myr"][::6],
        h129["T_centre_K"][::6],
        ls="none",
        marker="^",
        ms=4.1,
        mfc="none",
        mew=1.1,
        color=t["green"],
        label="2-D Nx = 65->129",
    )
    ax_h.axvline(2.95, color=t["purple"], ls=":", lw=1.2, label="Accretion end (2.95 Myr)")
    ax_h.axhline(273.0, color=t["muted"], ls="--", lw=0.9)
    ax_h.axhline(773.0, color=t["muted"], ls="--", lw=0.9)
    ax_h.set_xlabel("Time after CAIs [Myr]", fontsize=9.0)
    ax_h.set_ylabel(r"Central temperature $T_c$ [K]", fontsize=9.0)
    ax_h.set_xlim(0.70, 3.20)
    ax_h.set_ylim(20.0, 1180.0)
    ax_h.set_title(
        "(b) Central heating, phase plateaus, and grid convergence",
        fontsize=9.5,
        pad=6,
    )
    style_legend(ax_h, t, loc="upper left", borderaxespad=0.4)

    style_axes(fig, (ax_t, ax_xw, ax_h), t)
    return fig, (ax_t, ax_xw, ax_h)


def build_regimes_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 2: accretion-duration sweep, Kimura 2026 #051 Stage 1, and embryo impact burial."""
    fig = plt.figure(figsize=(13.2, 4.5), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=(1.05, 1.0, 1.0))
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    cdur = load_csv(run_dir / "curve_1d_duration.csv")
    ax_a.plot(
        cdur["t_duration_myr"],
        cdur["cold_lid_frac"],
        color=t["blue"],
        lw=2.0,
        label=r"1-D cold lid $\Delta r_{\mathrm{lid}} / R_f$",
    )
    ax_a.plot(
        cdur["t_duration_myr"],
        cdur["r_dry_frac"],
        color=t["orange"],
        lw=1.9,
        ls="--",
        label=r"1-D dry core $r_{\mathrm{dry}} / R_f$",
    )

    dur_tags = [("dur_0p02", 0.02), ("dur_1p20", 1.20), ("dur_2p20", 2.20)]
    d_x = [x[1] for x in dur_tags]
    d_lid = [
        float(res_map[tg]["cold_lid_m"]) / float(res_map[tg]["R_final_m"])
        for tg, _ in dur_tags
    ]
    d_dry = [
        float(res_map[tg]["r_dry_m"]) / float(res_map[tg]["R_final_m"])
        for tg, _ in dur_tags
    ]
    ax_a.plot(
        d_x,
        d_lid,
        ls="none",
        marker="s",
        ms=5.2,
        color=t["blue"],
        label="2-D Nx = 65 cold lid",
    )
    ax_a.plot(
        d_x,
        d_dry,
        ls="none",
        marker="o",
        ms=5.2,
        mfc="none",
        mew=1.3,
        color=t["orange"],
        label="2-D Nx = 65 dry core",
    )
    ax_a.set_xlabel(r"Accretion duration $\Delta t_{\mathrm{acc}}$ [Myr]", fontsize=9.0)
    ax_a.set_ylabel("Normalized zone size [-]", fontsize=9.0)
    ax_a.set_xlim(-0.08, 2.62)
    ax_a.set_ylim(-0.04, 1.16)
    ax_a.set_title("(a) Cold-lid thickening vs duration", fontsize=9.5, pad=6)
    style_legend(ax_a, t, loc="upper right", borderaxespad=0.35)

    k12_1d = load_csv(run_dir / "profile_1d_kimura_1p2myr.csv")
    k12_pt = load_csv(run_dir / "points_kimura_1p2myr.csv")
    k14_1d = load_csv(run_dir / "profile_1d_kimura_1p4myr.csv")
    k14_pt = load_csv(run_dir / "points_kimura_1p4myr.csv")

    ax_b.plot(
        k12_1d["r_km"],
        k12_1d["T_1d_K"],
        color=t["blue"],
        lw=2.0,
        label="1-D model (1.2 Myr)",
    )
    ax_b.plot(
        k12_pt["r_km"],
        k12_pt["T_kimura_K"],
        ls="none",
        marker="o",
        ms=5.0,
        color=t["blue"],
        mfc="none",
        mew=1.3,
        label="Kimura #051 (1.2 Myr)",
    )
    mask14 = k14_1d["r_km"] >= 75.0
    ax_b.plot(
        k14_1d["r_km"][mask14],
        k14_1d["T_1d_K"][mask14],
        color=t["green"],
        lw=2.0,
        ls="--",
        label="1-D outer lid (1.4 Myr)",
    )
    ax_b.plot(
        k14_pt["r_km"],
        k14_pt["T_kimura_K"],
        ls="none",
        marker="s",
        ms=4.8,
        color=t["green"],
        label="Kimura #051 (1.4 Myr)",
    )
    ax_b.set_xlabel("Radius $r$ [km]", fontsize=9.0)
    ax_b.set_ylabel("Temperature $T$ [K]", fontsize=9.0)
    ax_b.set_xlim(0.0, 104.0)
    ax_b.set_ylim(55.0, 355.0)
    ax_b.set_title("(b) Kimura et al. (2026) #051 Stage 1", fontsize=9.5, pad=6)
    style_legend(ax_b, t, loc="upper right", borderaxespad=0.35)

    c_emb = load_csv(run_dir / "curve_analytical_embryo.csv")
    p_emb = load_csv(run_dir / "profile_embryo_nx65.csv")
    ax_c.plot(
        c_emb["r_km"],
        c_emb["T_analytical_K"],
        color=t["blue"],
        lw=2.0,
        label="Analytical burial law",
    )
    ax_c.plot(
        p_emb["r_km"][::2],
        p_emb["T_2d_K"][::2],
        ls="none",
        marker="s",
        ms=4.2,
        color=t["orange"],
        label="2-D Nx = 33->65",
    )
    ax_c.axvline(
        150.0, color=t["muted"], ls=":", lw=1.1, label="Seed radius (150 km)"
    )
    ax_c.set_xlabel("Radius $r$ [km]", fontsize=9.0)
    ax_c.set_ylabel("Post-accretion $T(r)$ [K]", fontsize=9.0)
    ax_c.set_xlim(0.0, 395.0)
    ax_c.set_ylim(135.0, 290.0)
    ax_c.set_title("(c) Embryo impact-energy burial", fontsize=9.5, pad=6)
    style_legend(ax_c, t, loc="upper right", borderaxespad=0.35)

    style_axes(fig, (ax_a, ax_b, ax_c), t)
    return fig, (ax_a, ax_b, ax_c)


def render_and_check(fig, axes, out_path: Path) -> None:
    """Save `fig` to `out_path` and verify zero text/line/legend overlaps."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    overlaps = []
    for idx, ax in enumerate(axes):
        errs = check_ax_collisions(ax, renderer)
        for e in errs:
            overlaps.append(f"ax[{idx}]: {e}")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, format="svg")
    plt.close(fig)
    if overlaps:
        raise RuntimeError(
            f"Collision check failed for {out_path.name}:\n  " + "\n  ".join(overlaps)
        )


def main() -> int:
    """Entry point."""
    if len(sys.argv) < 2:
        print(
            "Usage: python3 scripts/generate_validation_accretion_telescoping_figures.py <run_dir> [assets_dir]",
            file=sys.stderr,
        )
        return 2
    run_dir = Path(sys.argv[1]).resolve()
    assets_dir = (
        Path(sys.argv[2]).resolve()
        if len(sys.argv) >= 3
        else (REPO_ROOT / "docs" / "src" / "assets")
    )
    res_map = load_result_map(run_dir)

    for theme_name, theme in THEMES.items():
        fig1, axes1 = build_cold_lid_figure(run_dir, theme)
        out1 = assets_dir / f"validation_accretion_cold_lid_{theme_name}.svg"
        render_and_check(fig1, axes1, out1)
        print(f"Wrote {out1}")

        fig2, axes2 = build_regimes_figure(run_dir, res_map, theme)
        out2 = assets_dir / f"validation_accretion_regimes_{theme_name}.svg"
        render_and_check(fig2, axes2, out2)
        print(f"Wrote {out2}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
