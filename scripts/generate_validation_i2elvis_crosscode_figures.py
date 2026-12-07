#!/usr/bin/env python3
"""Plot the 2-D cross-code validation figures comparing Erebus.jl and i2elvis_planet.

Usage: python3 scripts/generate_validation_i2elvis_crosscode_figures.py <run_dir> [assets_dir] [pdf_dir]

Reads CSV outputs produced by scripts/run_validation_i2elvis_crosscode.jl and renders
light and dark SVG pairs in docs/src/assets/ (plus optional PDF vector copies), verifying
zero text, line, and legend overlaps via tools/check_figure_collisions.py.
"""

import sys
import tomllib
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
        ax.tick_params(colors=t["fg"], which="both", labelsize=8.3)
        ax.xaxis.label.set_color(t["fg"])
        ax.yaxis.label.set_color(t["fg"])
        ax.title.set_color(t["fg"])
        ax.grid(color=t["grid"], linewidth=0.75)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(t["fg"])


def style_legend_outside(ax, t: dict, ncol: int = 2) -> None:
    """Place legend cleanly above the subplot bounding box to avoid data collisions."""
    leg = ax.legend(
        frameon=True,
        fontsize=7.1,
        ncol=ncol,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.02),
        borderaxespad=0.0,
        handlelength=1.6,
        columnspacing=0.9,
    )
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def build_profiles_figure(run_dir: Path, t: dict):
    """Build Figure 1: (a) radial T(r), (b) radial phi(r), (c) Small 10 km 2-D vs 3-D T(t)."""
    fig = plt.figure(figsize=(13.2, 4.9), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=(1.05, 1.0, 1.05))
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): Hot (50 km, 1.0 Myr) radial T(r/Rp) in L0 and L1
    p_er_l0 = load_csv(run_dir / "profile_l0_hot_nx101.csv")
    p_i2_l0 = load_csv(run_dir / "profile_i2elvis_l0_hot_nx101.csv")
    p_er_l1 = load_csv(run_dir / "profile_l1_hot_nx101.csv")
    p_i2_l1 = load_csv(run_dir / "profile_i2elvis_l1_hot_nx101.csv")

    ax_a.plot(
        p_er_l0["r_frac"],
        p_er_l0["T_erebus_K"],
        color=t["blue"],
        lw=2.0,
        label="Erebus-M L0",
    )
    ax_a.plot(
        p_i2_l0["r_frac"][::3],
        p_i2_l0["T_i2elvis_K"][::3],
        ls="none",
        marker="o",
        ms=4.0,
        color=t["blue"],
        mfc="none",
        mew=1.2,
        label="i2elvis L0",
    )
    ax_a.plot(
        p_er_l1["r_frac"],
        p_er_l1["T_erebus_K"],
        color=t["orange"],
        lw=2.0,
        label="Erebus-M L1",
    )
    ax_a.plot(
        p_i2_l1["r_frac"][::3],
        p_i2_l1["T_i2elvis_K"][::3],
        ls="none",
        marker="s",
        ms=4.0,
        color=t["orange"],
        mfc="none",
        mew=1.2,
        label="i2elvis L1",
    )
    ax_a.set_xlabel("Normalized radius $r / R_p$ [-]", fontsize=8.8)
    ax_a.set_ylabel("Temperature $T(r)$ [K]", fontsize=8.8)
    ax_a.set_xlim(0.0, 1.02)
    ymax_a = max(
        float(np.max(p_er_l0["T_erebus_K"])),
        float(np.max(p_er_l1["T_erebus_K"])),
        float(np.max(p_i2_l1["T_i2elvis_K"])),
    )
    ax_a.set_ylim(240.0, ymax_a * 1.12)
    ax_a.set_title("(a) Radial $T(r)$ (Hot 50 km)", fontsize=9.2, pad=34)
    style_legend_outside(ax_a, t, ncol=2)

    # Panel (b): L1 radial porosity phi(r/Rp) across Hot, Small, Wet
    for tag, col, mk, lbl in (
        ("l1_hot_nx101", t["orange"], "o", "Hot (50 km, 1.0 Myr)"),
        ("l1_small_nx101", t["blue"], "s", "Small (10 km, 1.0 Myr)"),
        ("l1_wet_nx101", t["green"], "^", "Wet (50 km, 2.5 Myr)"),
    ):
        pe = load_csv(run_dir / f"profile_{tag}.csv")
        pi = load_csv(run_dir / f"profile_i2elvis_{tag}.csv")
        ax_b.plot(pe["r_frac"], pe["phi_erebus"], color=col, lw=1.9, label=f"Erebus {lbl}")
        ax_b.plot(
            pi["r_frac"][::4],
            pi["phi_i2elvis"][::4],
            ls="none",
            marker=mk,
            ms=3.8,
            color=col,
            mfc="none",
            mew=1.1,
            label=f"i2elvis {lbl}",
        )
    ax_b.set_xlabel("Normalized radius $r / R_p$ [-]", fontsize=8.8)
    ax_b.set_ylabel("Porosity $\\phi(r)$ [-]", fontsize=8.8)
    ax_b.set_xlim(0.0, 1.02)
    ax_b.set_ylim(-0.03, 0.84)
    ax_b.set_title("(b) L1 sintered porosity $\\phi(r)$", fontsize=9.2, pad=46)
    style_legend_outside(ax_b, t, ncol=2)

    # Panel (c): Small (10 km, 1.0 Myr) L0 T_c(t) 2-D cross-code parity vs 3-D sphere cooling
    c_geom = load_csv(run_dir / "curve_1d_geom_small.csv")
    h_i2 = load_csv(run_dir / "history_i2elvis_l0_small_nx101.csv")
    ax_c.plot(
        c_geom["t_yr"] * 1.0e-6,
        c_geom["T_centre_cyl_K"],
        color=t["blue"],
        lw=2.0,
        label="1-D cylinder (2-D disk)",
    )
    ax_c.plot(
        c_geom["t_yr"] * 1.0e-6,
        c_geom["T_centre_sph_K"],
        color=t["green"],
        lw=2.0,
        ls="--",
        label="1-D sphere (3-D)",
    )
    er_hist_path = run_dir / "history_erebus_l0_small_nx101.csv"
    if er_hist_path.is_file():
        h_er = load_csv(er_hist_path)
        step_e = max(1, len(h_er) // 14)
        ax_c.plot(
            h_er["t_yr"][::step_e] * 1.0e-6,
            h_er["T_peak_erebus_K"][::step_e],
            ls="none",
            marker="o",
            ms=4.0,
            color=t["orange"],
            label="Erebus-M 2-D disk",
        )
    step_i = max(1, len(h_i2) // 14)
    ax_c.plot(
        h_i2["t_yr"][::step_i] * 1.0e-6,
        h_i2["T_centre_i2elvis_K"][::step_i],
        ls="none",
        marker="^",
        ms=4.2,
        color=t["purple"],
        mfc="none",
        mew=1.2,
        label="i2elvis 2-D disk",
    )
    ax_c.set_xlabel("Time after CAIs $t$ [Myr]", fontsize=8.8)
    ax_c.set_ylabel("Central / peak temperature $T(t)$ [K]", fontsize=8.8)
    ymax_c = max(
        float(np.max(c_geom["T_centre_cyl_K"])), float(np.max(h_i2["T_centre_i2elvis_K"]))
    )
    ax_c.set_ylim(260.0, ymax_c * 1.12)
    ax_c.set_title("(c) Small (10 km) 2-D disk vs 3-D sphere", fontsize=9.2, pad=34)
    style_legend_outside(ax_c, t, ncol=2)

    style_axes(fig, (ax_a, ax_b, ax_c), t)
    return fig, (ax_a, ax_b, ax_c)


def build_regimes_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 2: (a) T_peak parity, (b) L2a/L2b/L2c melting regimes, (c) L3 core vs proxies."""
    fig = plt.figure(figsize=(13.2, 4.9), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=(1.0, 1.08, 1.02))
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): Peak temperature parity across L0, L1, L2a, L2b + D-1 unmatched offset
    groups = [
        (
            "L0 dry",
            t["blue"],
            "o",
            ["l0_hot_nx101", "l0_wet_nx101", "l0_small_nx101", "l0_large_nx101"],
        ),
        (
            "L1 porous",
            t["green"],
            "s",
            ["l1_hot_nx101", "l1_wet_nx101", "l1_small_nx101", "l1_large_nx101"],
        ),
        (
            "L2a melt",
            t["orange"],
            "^",
            ["l2a_hot05_nx101", "l2a_hot_nx101", "l2a_wet_nx101", "l2a_small_nx101", "l2a_large_nx101"],
        ),
        (
            "L2b soft turb.",
            t["purple"],
            "D",
            ["l2b_hot05_nx101", "l2b_hot_nx101", "l2b_large_nx101"],
        ),
    ]
    diag = np.linspace(260.0, 2600.0, 50)
    ax_a.plot(diag, diag, color=t["muted"], ls="--", lw=1.2, label="1:1 parity")
    for lbl, col, mk, tags in groups:
        xs = [float(res_map[tg]["T_peak_i2elvis_K"]) for tg in tags]
        ys = [float(res_map[tg]["T_peak_erebus_K"]) for tg in tags]
        ax_a.plot(xs, ys, ls="none", marker=mk, ms=5.2, color=col, label=lbl)

    r_hot = res_map["l0_hot_nx101"]
    ax_a.plot(
        [float(r_hot["T_peak_i2elvis_K"])],
        [float(r_hot["T_peak_default_K"])],
        ls="none",
        marker="X",
        ms=6.5,
        color=t["amber"],
        label="Erebus-D (+8.98% D-1)",
    )
    ax_a.set_xlabel("i2elvis_planet $T_{\\mathrm{peak}}$ [K]", fontsize=8.8)
    ax_a.set_ylabel("Erebus.jl $T_{\\mathrm{peak}}$ [K]", fontsize=8.8)
    ax_a.set_xlim(260.0, 2600.0)
    ax_a.set_ylim(260.0, 2600.0)
    ax_a.set_title("(a) Cross-code $T_{\\mathrm{peak}}$ parity", fontsize=9.2, pad=46)
    style_legend_outside(ax_a, t, ncol=2)

    # Panel (b): L2a vs L2b magma-ocean buffering & L2c D-7 porous density comparison
    case_b = [
        ("l2a_hot05_nx101", "L2a\nHot05"),
        ("l2b_hot05_nx101", "L2b\nHot05"),
        ("l2a_hot_nx101", "L2a\nHot"),
        ("l2b_hot_nx101", "L2b\nHot"),
        ("l2c_hot_nx101", "L2c\nHot (D-7)"),
    ]
    xb = np.arange(len(case_b))
    w = 0.25
    er_v = [float(res_map[tg]["T_peak_erebus_K"]) for tg, _ in case_b]
    i2_v = [float(res_map[tg]["T_peak_i2elvis_K"]) for tg, _ in case_b]
    fv_v = [float(res_map[tg]["T_peak_1d_K"]) for tg, _ in case_b]
    ax_b.bar(xb - w, er_v, width=w, color=t["blue"], label="Erebus-M")
    ax_b.bar(xb, fv_v, width=w, color=t["green"], label="1-D Cyl FV")
    ax_b.bar(xb + w, i2_v, width=w, color=t["orange"], label="i2elvis")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([lbl for _, lbl in case_b], fontsize=7.8)
    ax_b.set_ylabel("Peak temperature $T_{\\mathrm{peak}}$ [K]", fontsize=8.8)
    ax_b.set_ylim(0.0, max(max(er_v), max(i2_v), max(fv_v)) * 1.15)
    ax_b.set_title("(b) Melting, soft turbulence, and D-7", fontsize=9.2, pad=34)
    style_legend_outside(ax_b, t, ncol=3)

    # Panel (c): L3 active 2-phase core area fraction vs i2elvis offline T_max proxies
    suite_toml = REPO_ROOT / "benchmarks" / "records" / "i2elvis_crosscode_suite.toml"
    ref_rcore = {}
    if suite_toml.is_file():
        suite_data = tomllib.loads(suite_toml.read_text(encoding="utf-8"))
        for m in suite_data.get("metrics", []):
            mid = m.get("id", "")
            if mid.startswith("rcore_frac_erebus_"):
                ref_rcore[m["case"]] = float(m["reference"])

    case_c = [
        ("l3_hot_nx101", "Hot\n50 km"),
        ("l3_large_nx101", "Large\n100 km"),
        ("l3_small_nx101", "Small\n10 km"),
        ("l3_wet_nx101", "Wet\n50 km"),
    ]
    xc = np.arange(len(case_c))
    wc = 0.20
    er_core = [float(res_map[tg]["r_core_frac_erebus"]) ** 2 for tg, _ in case_c]
    fv_core = [
        ref_rcore.get(tg, float(res_map[tg]["r_core_frac_1d"])) ** 2 for tg, _ in case_c
    ]
    i2_perc = [float(res_map[tg]["perco_frac_i2elvis"]) for tg, _ in case_c]
    i2_m2 = [float(res_map[tg]["melt2_frac_i2elvis"]) for tg, _ in case_c]
    ax_c.bar(xc - 1.5 * wc, er_core, width=wc, color=t["blue"], label="Erebus $(R_c/R_p)^2$")
    ax_c.bar(xc - 0.5 * wc, fv_core, width=wc, color=t["green"], label="1-D FV $(R_c/R_p)^2$")
    ax_c.bar(xc + 0.5 * wc, i2_perc, width=wc, color=t["orange"], label="i2elvis $T_{\\max}\\geq 1273$ K")
    ax_c.bar(xc + 1.5 * wc, i2_m2, width=wc, color=t["purple"], label="i2elvis $F_{\\max}\\geq 0.40$")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([lbl for _, lbl in case_c], fontsize=7.8)
    ax_c.set_ylabel("Normalized cross-section fraction [-]", fontsize=8.8)
    ax_c.set_ylim(0.0, 1.08)
    ax_c.set_title("(c) L3 active core vs isotherm proxies", fontsize=9.2, pad=46)
    style_legend_outside(ax_c, t, ncol=2)

    style_axes(fig, (ax_a, ax_b, ax_c), t)
    return fig, (ax_a, ax_b, ax_c)


def render_and_check(fig, axes, out_svg: Path, out_pdf: Path | None = None) -> None:
    """Save `fig` to `out_svg` (and optional `out_pdf`) after checking zero overlaps."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    overlaps = []
    for idx, ax in enumerate(axes):
        errs = check_ax_collisions(ax, renderer)
        for e in errs:
            overlaps.append(f"ax[{idx}]: {e}")
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, format="svg")
    if out_pdf is not None:
        out_pdf.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_pdf, format="pdf")
    plt.close(fig)
    if overlaps:
        raise RuntimeError(
            f"Collision check failed for {out_svg.name}:\n  " + "\n  ".join(overlaps)
        )


def main() -> int:
    """Entry point."""
    if len(sys.argv) < 2:
        print(
            "Usage: python3 scripts/generate_validation_i2elvis_crosscode_figures.py <run_dir> [assets_dir] [pdf_dir]",
            file=sys.stderr,
        )
        return 2
    run_dir = Path(sys.argv[1]).resolve()
    assets_dir = (
        Path(sys.argv[2]).resolve()
        if len(sys.argv) >= 3
        else (REPO_ROOT / "docs" / "src" / "assets")
    )
    pdf_dir = Path(sys.argv[3]).resolve() if len(sys.argv) >= 4 else None
    res_map = load_result_map(run_dir)

    for theme_name, theme in THEMES.items():
        fig1, axes1 = build_profiles_figure(run_dir, theme)
        out1 = assets_dir / f"validation_i2elvis_crosscode_profiles_{theme_name}.svg"
        pdf1 = (
            (pdf_dir / f"validation_i2elvis_crosscode_profiles_{theme_name}.pdf")
            if pdf_dir is not None
            else None
        )
        render_and_check(fig1, axes1, out1, pdf1)
        print(f"Wrote {out1}")

        fig2, axes2 = build_regimes_figure(run_dir, res_map, theme)
        out2 = assets_dir / f"validation_i2elvis_crosscode_regimes_{theme_name}.svg"
        pdf2 = (
            (pdf_dir / f"validation_i2elvis_crosscode_regimes_{theme_name}.pdf")
            if pdf_dir is not None
            else None
        )
        render_and_check(fig2, axes2, out2, pdf2)
        print(f"Wrote {out2}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
