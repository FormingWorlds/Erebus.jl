#!/usr/bin/env python3
"""Generate light and dark SVG figures for the aqueous-isotopes validation page.

Usage:
    python3 scripts/generate_validation_aqueous_isotopes_figures.py <plot_data.toml> [assets_dir]
"""

from __future__ import annotations

import sys
import tomllib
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
        "h1": "#0072B2",
        "h2": "#D55E00",
        "h3": "#CC79A7",
        "cbox": "#009E73",
        "adv": "#0072B2",
        "brine": "#0072B2",
        "pure": "#64748B",
        "temp": "#D55E00",
        "liq": "#009E73",
        "ice": "#CC79A7",
        "wr": "#009E73",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "muted": "#94A3B8",
        "grid": "#334155",
        "h1": "#38BDF8",
        "h2": "#FB923C",
        "h3": "#F472B6",
        "cbox": "#34D399",
        "adv": "#38BDF8",
        "brine": "#38BDF8",
        "pure": "#94A3B8",
        "temp": "#FB923C",
        "liq": "#34D399",
        "ice": "#F472B6",
        "wr": "#34D399",
    },
}


def style_axes(fig, axes, t: dict[str, str]) -> None:
    """Apply theme colours `t` to `fig` and `axes`."""
    fig.patch.set_facecolor(t["fig"])
    for ax in axes:
        ax.set_facecolor(t["ax"])
        ax.tick_params(colors=t["fg"], which="both", labelsize=8.5)
        ax.xaxis.label.set_color(t["fg"])
        ax.yaxis.label.set_color(t["fg"])
        ax.title.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.75, alpha=0.85)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])


def style_legend(ax, t: dict[str, str], **kwargs) -> None:
    """Create a themed legend on `ax`."""
    leg = ax.legend(frameon=True, fontsize=7.6, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    leg.get_frame().set_alpha(0.95)
    for text in leg.get_texts():
        text.set_color(t["fg"])


def verify_no_collisions(fig, axes, label: str) -> None:
    """Run `check_ax_collisions` on every axis in `axes` and raise on any overlap."""
    fig.canvas.draw()
    all_issues: list[str] = []
    for idx, ax in enumerate(axes):
        issues = check_ax_collisions(ax, ax_name=f"{label}[ax {idx}]")
        all_issues.extend(issues)
    if all_issues:
        raise RuntimeError(
            "Figure label/element collisions detected:\n" + "\n".join(all_issues)
        )


def build_hypotheses_figure(data: dict, t: dict[str, str]):
    """Build 3-panel H1/H2/H3/H4 geochemical hypothesis-discrimination figure."""
    fig, (ax_a, ax_b, ax_c) = plt.subplots(
        1, 3, figsize=(13.6, 4.35), constrained_layout=True
    )
    style_axes(fig, [ax_a, ax_b, ax_c], t)

    h1 = data["h1"]
    h2 = data["h2"]
    h3 = data["h3"]
    h4 = data["h4"]

    # Panel (a): Carbonate d13C vs d18O (H1 positive slope vs H2 negative slope vs H3 vertical mix)
    h1_o = np.asarray(h1["d18O_carb"], dtype=float)
    h1_c = np.asarray(h1["d13C_carb_pooled"], dtype=float)
    h2_o = np.asarray(h2["d18O_carb"], dtype=float)
    h2_c = np.asarray(h2["d13C_carb_eq4"], dtype=float)
    h3_c = np.asarray(h3["d13C_carb"], dtype=float)
    h3_o = np.full_like(h3_c, 44.0)

    ax_a.plot(h1_o, h1_c, color=t["h1"], lw=2.2, label="H1: CI cooling + CO ox.")
    ax_a.scatter([h1_o[0]], [h1_c[0]], color=t["h1"], s=36, zorder=5)
    ax_a.scatter([h1_o[-1]], [h1_c[-1]], color=t["h1"], marker="^", s=46, zorder=5)

    ax_a.plot(h2_o, h2_c, color=t["h2"], lw=2.2, ls="--", label="H2: CM methanogenesis")
    ax_a.scatter([h2_o[0]], [h2_c[0]], color=t["h2"], marker="s", s=34, zorder=5)
    ax_a.scatter([h2_o[-1]], [h2_c[-1]], color=t["h2"], marker="D", s=38, zorder=5)

    ax_a.plot(
        h3_o, h3_c, color=t["h3"], lw=2.0, ls=":", label="H3: CO2-ice mix (const. O)"
    )
    ax_a.set_xlim(30.0, 56.0)
    ax_a.set_ylim(-30.0, 102.0)
    ax_a.set_xlabel(r"Carbonate $\delta^{18}\mathrm{O}$ (‰, VSMOW)", fontsize=9.0)
    ax_a.set_ylabel(r"Carbonate $\delta^{13}\mathrm{C}$ (‰, VPDB)", fontsize=9.0)
    ax_a.set_title("(a) C-O Isotope Trajectories", fontsize=9.8, fontweight="bold")
    style_legend(ax_a, t, loc="lower left")

    # Panel (b): Carbonate d13C vs Mn/Fe (H1 redox correlation vs H3 vertical redox-independent line)
    h1_mn = np.asarray(h1["Mn_Fe_carb"], dtype=float)
    h3_mn = np.asarray(h3["Mn_Fe_carb"], dtype=float)

    ax_b.plot(h1_mn, h1_c, color=t["h1"], lw=2.2, label="H1: Fe3+ reduction + CO ox.")
    ax_b.scatter([h1_mn[0]], [h1_c[0]], color=t["h1"], s=36, zorder=5)
    ax_b.scatter([h1_mn[-1]], [h1_c[-1]], color=t["h1"], marker="^", s=46, zorder=5)

    ax_b.plot(
        h3_mn,
        h3_c,
        color=t["h3"],
        lw=2.2,
        ls=":",
        label="H3: CO2-ice mix (const. Mn/Fe)",
    )
    ax_b.set_xlim(-0.3, 6.4)
    ax_b.set_ylim(-30.0, 102.0)
    ax_b.set_xlabel(r"Carbonate $\mathrm{Mn/Fe}$ (molar ratio)", fontsize=9.0)
    ax_b.set_ylabel(r"Carbonate $\delta^{13}\mathrm{C}$ (‰, VPDB)", fontsize=9.0)
    ax_b.set_title("(b) Redox Coupling (C vs Mn/Fe)", fontsize=9.8, fontweight="bold")
    style_legend(ax_b, t, loc="lower right")

    # Panel (c): H4 Triple-O closed-box vs advective flow-through
    cb_o = np.asarray(h4["cbox_d18O_carb"], dtype=float)
    cb_d17 = np.asarray(h4["cbox_CapDelta17O_carb"], dtype=float)
    adv_o = np.asarray(h4["adv_d18O_carb"], dtype=float)
    adv_d17 = np.asarray(h4["adv_CapDelta17O_carb"], dtype=float)

    ax_c.plot(
        cb_o,
        cb_d17,
        color=t["cbox"],
        lw=2.8,
        alpha=0.85,
        label="H4: Closed-box hydration",
    )
    ax_c.scatter([cb_o[-1]], [cb_d17[-1]], color=t["cbox"], marker="^", s=50, zorder=5)

    ax_c.plot(
        adv_o,
        adv_d17,
        color=t["adv"],
        lw=2.0,
        ls="--",
        marker="o",
        markevery=[1, 4, 8, 16, 24],
        ms=4.5,
        markerfacecolor=t["ax"],
        label="H4: Advective flushing",
    )
    ax_c.scatter([adv_o[1]], [adv_d17[1]], color=t["adv"], marker="o", s=38, zorder=6)
    ax_c.scatter([adv_o[-1]], [adv_d17[-1]], color=t["adv"], marker="D", s=44, zorder=6)

    ax_c.axhline(0.0, color=t["muted"], lw=0.9, ls="-.")
    ax_c.set_xlim(24.0, 64.0)
    ax_c.set_ylim(-3.2, 3.6)
    ax_c.set_xlabel(r"Carbonate $\delta^{18}\mathrm{O}$ (‰, VSMOW)", fontsize=9.0)
    ax_c.set_ylabel(
        r"Carbonate $\Delta'^{17}\mathrm{O}$ (‰, $\beta=0.528$)", fontsize=9.0
    )
    ax_c.set_title(
        "(c) Closed-Box vs Advective Triple-O", fontsize=9.8, fontweight="bold"
    )
    style_legend(ax_c, t, loc="lower right")

    return fig, [ax_a, ax_b, ax_c]


def build_2d_bridge_figure(data: dict, t: dict[str, str]):
    """Build 2-panel 2-D saline-brine vs pure-water radial and JLD2 time-series figure."""
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(11.8, 4.45), constrained_layout=True
    )
    style_axes(fig, [ax_a, ax_b], t)

    b2 = data["brine_2d"]
    r_mid = np.asarray(b2["radial_r_mid"], dtype=float)
    wr_brine = np.asarray(b2["radial_wr_brine"], dtype=float)
    wr_pure = np.asarray(b2["radial_wr_pure"], dtype=float)
    T_rad = np.asarray(b2["radial_T_brine"], dtype=float)
    T_liq = float(b2["liquidus_K"])

    # Panel (a): Radial WR_flux_m bars (brine vs frozen pure-water control) + temperature overlay
    w = 0.075
    ax_a.bar(
        r_mid - w / 2,
        wr_brine,
        width=w,
        color=t["brine"],
        alpha=0.85,
        label="Brine (20 wt% salt) WR_flux_m",
    )
    ax_a.bar(
        r_mid + w / 2,
        wr_pure,
        width=w,
        color=t["pure"],
        alpha=0.85,
        edgecolor=t["fg"],
        lw=0.8,
        label="Pure-water control (frozen)",
    )
    ax_a.set_xlim(0.0, 1.0)
    ax_a.set_ylim(0.0, 2.75)
    ax_a.set_xlabel(r"Normalized Radius $r / R_p$", fontsize=9.0)
    ax_a.set_ylabel(r"Shell-Mean $\mathrm{WR\_flux\_m}$ (m)", fontsize=9.0)
    ax_a.set_title(
        "(a) 2-D Sub-Zero Brine vs Frozen Control", fontsize=9.8, fontweight="bold"
    )

    ax_a2 = ax_a.twinx()
    ax_a2.tick_params(colors=t["temp"], which="both", labelsize=8.5)
    ax_a2.yaxis.label.set_color(t["temp"])
    ax_a2.spines["right"].set_color(t["temp"])
    ax_a2.spines["top"].set_visible(False)
    ax_a2.spines["left"].set_visible(False)
    ax_a2.spines["bottom"].set_visible(False)

    ax_a2.plot(
        r_mid,
        T_rad,
        color=t["temp"],
        lw=2.0,
        marker="o",
        ms=5,
        label="Shell mean T (K)",
    )
    ax_a2.axhline(
        T_liq, color=t["liq"], lw=1.4, ls="--", label=f"Brine liquidus ({T_liq:.2f} K)"
    )
    ax_a2.axhline(
        273.0, color=t["ice"], lw=1.3, ls=":", label="Pure-ice melting (273.0 K)"
    )
    ax_a2.set_ylim(225.0, 296.0)
    ax_a2.set_ylabel("Shell-Mean Temperature (K)", fontsize=9.0)

    h_l, lab_l = ax_a.get_legend_handles_labels()
    h_r, lab_r = ax_a2.get_legend_handles_labels()
    leg_a = ax_a.legend(
        h_l + h_r,
        lab_l + lab_r,
        loc="upper center",
        ncol=2,
        frameon=True,
        fontsize=6.9,
        columnspacing=0.9,
        handlelength=1.8,
    )
    leg_a.get_frame().set_facecolor(t["ax"])
    leg_a.get_frame().set_edgecolor(t["grid"])
    leg_a.get_frame().set_alpha(0.95)
    for text in leg_a.get_texts():
        text.set_color(t["fg"])

    # Panel (b): JLD2 snapshot bridge inner-shell (r/Rp <= 0.6) WR_cum and carbonate d18O
    times_kyr = np.asarray(b2["times_kyr"], dtype=float)
    wr_cum = np.asarray(b2["WR_cum"], dtype=float)
    d18_carb = np.asarray(b2["d18O_carb"], dtype=float)

    ax_b.plot(
        times_kyr,
        d18_carb,
        color=t["adv"],
        lw=2.2,
        marker="o",
        ms=5.5,
        label=r"Carbonate $\delta^{18}\mathrm{O}$ (‰)",
    )
    ax_b.set_xlim(-0.08, max(times_kyr[-1] * 1.06, 2.2))
    ax_b.set_ylim(49.0, 76.0)
    ax_b.set_xlabel("Elapsed Time (kyr)", fontsize=9.0)
    ax_b.set_ylabel(
        r"Advective Carbonate $\delta^{18}\mathrm{O}$ (‰, VSMOW)", fontsize=9.0
    )
    ax_b.set_title(
        "(b) JLD2 Inner-Shell Bridge (r / Rp <= 0.6)", fontsize=9.8, fontweight="bold"
    )

    ax_b2 = ax_b.twinx()
    ax_b2.tick_params(colors=t["wr"], which="both", labelsize=8.5)
    ax_b2.yaxis.label.set_color(t["wr"])
    ax_b2.spines["right"].set_color(t["wr"])
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["left"].set_visible(False)
    ax_b2.spines["bottom"].set_visible(False)

    ax_b2.plot(
        times_kyr,
        wr_cum,
        color=t["wr"],
        lw=2.2,
        ls="--",
        marker="s",
        ms=5.0,
        label=r"Cumulative $W/R_{\mathrm{mass}}$",
    )
    ax_b2.set_ylim(-0.05, 1.05)
    ax_b2.set_ylabel(r"Cumulative $W/R_{\mathrm{mass}}$ (L = 2 m)", fontsize=9.0)

    h_bl, lab_bl = ax_b.get_legend_handles_labels()
    h_br, lab_br = ax_b2.get_legend_handles_labels()
    leg_b = ax_b.legend(
        h_bl + h_br,
        lab_bl + lab_br,
        loc="upper right",
        frameon=True,
        fontsize=7.6,
    )
    leg_b.get_frame().set_facecolor(t["ax"])
    leg_b.get_frame().set_edgecolor(t["grid"])
    leg_b.get_frame().set_alpha(0.95)
    for text in leg_b.get_texts():
        text.set_color(t["fg"])

    return fig, [ax_a, ax_a2, ax_b, ax_b2]


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print(
            "Usage: python3 scripts/generate_validation_aqueous_isotopes_figures.py "
            "<plot_data.toml> [assets_dir]",
            file=sys.stderr,
        )
        return 2

    plot_data_path = Path(argv[1])
    assets_dir = (
        Path(argv[2]) if len(argv) >= 3 else (REPO_ROOT / "docs" / "src" / "assets")
    )
    assets_dir.mkdir(parents=True, exist_ok=True)

    with plot_data_path.open("rb") as f:
        data = tomllib.load(f)

    for theme_name, theme in THEMES.items():
        fig1, axes1 = build_hypotheses_figure(data, theme)
        verify_no_collisions(fig1, axes1, f"hypotheses_{theme_name}")
        out1 = assets_dir / f"validation_aqueous_isotopes_hypotheses_{theme_name}.svg"
        fig1.savefig(out1, format="svg")
        plt.close(fig1)

        fig2, axes2 = build_2d_bridge_figure(data, theme)
        verify_no_collisions(fig2, axes2, f"2d_{theme_name}")
        out2 = assets_dir / f"validation_aqueous_isotopes_2d_{theme_name}.svg"
        fig2.savefig(out2, format="svg")
        plt.close(fig2)

    print(f"Wrote 4 aqueous-isotopes validation SVGs to {assets_dir} (0 collisions).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
