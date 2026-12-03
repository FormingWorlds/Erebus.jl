#!/usr/bin/env python3
"""Plot the hydrothermal-convection and spherical cell-flow validation figures in light and dark themes.

Usage: python3 scripts/generate_validation_hydrothermal_flow_figures.py <run_dir> [assets_dir] [preview_dir]

The run folder comes from scripts/run_validation_hydrothermal_flow.jl.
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
        "slice": "#0072B2",
        "slice_65": "#D55E00",
        "slice_129": "#0072B2",
        "sub": "#009E73",
        "sub_65": "#CC79A7",
        "sub_129": "#009E73",
        "therm": "#E69F00",
        "disk": "#7F1D1D",
        "sphere3d": "#334155",
    },
    "dark": {
        "fig": "#0F172A",
        "ax": "#1E293B",
        "fg": "#F1F5F9",
        "muted": "#94A3B8",
        "grid": "#334155",
        "slice": "#38BDF8",
        "slice_65": "#FB923C",
        "slice_129": "#38BDF8",
        "sub": "#34D399",
        "sub_65": "#F472B6",
        "sub_129": "#34D399",
        "therm": "#FBBF24",
        "disk": "#FCA5A5",
        "sphere3d": "#CBD5E1",
    },
}

K_ONSET_M2 = 1.0e-13


def load_csv(path: Path):
    """Read a CSV file with a header into a structured numpy array."""
    return np.atleast_1d(
        np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    )


def load_result_map(run_dir: Path) -> dict:
    """Read all `result_<tag>.csv` files in `run_dir` keyed by tag."""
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
    leg = ax.legend(frameon=True, fontsize=7.4, **kwargs)
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def build_flow_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 1: Boussinesq radial profiles (Ra=45 vs 250) and 26Al permeability sweep."""
    fig = plt.figure(figsize=(12.2, 5.0), constrained_layout=True)
    gs = GridSpec(2, 2, figure=fig, width_ratios=(1.12, 1.0))
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b1 = fig.add_subplot(gs[0, 1])
    ax_b2 = fig.add_subplot(gs[1, 1], sharex=ax_b1)

    # Panel (a): Shell-averaged radial temperature T(r / R_p) at Ra = 45 vs Ra = 250
    psub = load_csv(run_dir / "polar_profile_sub.csv")
    psup = load_csv(run_dir / "polar_profile_sup.csv")
    esub65 = load_csv(run_dir / "profile_sub_nx65.csv")
    esup65 = load_csv(run_dir / "profile_sup_nx65.csv")
    esub129 = load_csv(run_dir / "profile_sub_nx129.csv")
    esup129 = load_csv(run_dir / "profile_sup_nx129.csv")

    ax_a.plot(
        psub["r_frac"],
        psub["T_K"],
        color=t["sub"],
        lw=2.0,
        ls="--",
        label=r"Subcritical $\mathrm{Ra}=45$ polar",
    )
    ax_a.plot(
        esub65["r_frac"][::2],
        esub65["T_K"][::2],
        ls="none",
        marker="s",
        ms=4.0,
        color=t["sub_65"],
        label=r"$\mathrm{Ra}=45$, Nx = 65",
    )
    ax_a.plot(
        esub129["r_frac"][::2],
        esub129["T_K"][::2],
        ls="none",
        marker="^",
        ms=4.0,
        mfc="none",
        mew=1.2,
        color=t["sub_129"],
        label=r"$\mathrm{Ra}=45$, Nx = 129",
    )
    ax_a.plot(
        psup["r_frac"],
        psup["T_K"],
        color=t["slice"],
        lw=2.1,
        label=r"Supercritical $\mathrm{Ra}=250$ polar",
    )
    ax_a.plot(
        esup65["r_frac"][::2],
        esup65["T_K"][::2],
        ls="none",
        marker="D",
        ms=4.0,
        color=t["slice_65"],
        label=r"$\mathrm{Ra}=250$, Nx = 65",
    )
    ax_a.plot(
        esup129["r_frac"][::2],
        esup129["T_K"][::2],
        ls="none",
        marker="o",
        ms=3.8,
        mfc="none",
        mew=1.2,
        color=t["slice_129"],
        label=r"$\mathrm{Ra}=250$, Nx = 129",
    )

    ax_a.set_xlim(0.0, 1.01)
    ax_a.set_ylim(272.0, 565.0)
    ax_a.set_xlabel(r"Normalized radius $r / R_p$")
    ax_a.set_ylabel(r"Shell-mean temperature $T$ (K)")
    ax_a.set_title(r"(a) Subcritical ($\mathrm{Ra}=45$) vs convective ($\mathrm{Ra}=250$) profiles")
    style_legend(ax_a, t, loc="upper right", ncol=2)

    # Panels (b) and (c): Chondritic 26Al permeability sweep across 1e-13 m^2
    pch = load_csv(run_dir / "polar_chondritic_sweep.csv")
    k65 = np.array([1.0e-15, 1.0e-14, 1.0e-13, 3.0e-13, 1.0e-12])
    lbl65 = ["k1e15", "k1e14", "k1e13", "k3e13", "k1e12"]
    tc65 = np.array([float(res_map[f"sweep_{lb}_nx65"]["T_core"]) for lb in lbl65])
    qr65 = np.array([float(res_map[f"sweep_{lb}_nx65"]["q_rms"]) for lb in lbl65])

    k129 = np.array([1.0e-14, 1.0e-13, 1.0e-12])
    lbl129 = ["k1e14", "k1e13", "k1e12"]
    tc129 = np.array([float(res_map[f"sweep_{lb}_nx129"]["T_core"]) for lb in lbl129])
    qr129 = np.array([float(res_map[f"sweep_{lb}_nx129"]["q_rms"]) for lb in lbl129])

    ax_b1.axvline(K_ONSET_M2, color=t["muted"], lw=1.0, ls=":", label="_child_guide")
    ax_b1.semilogx(
        pch["k0_m2"],
        pch["T_core_K"],
        color=t["slice"],
        lw=2.0,
        label="2-D polar reference",
    )
    ax_b1.semilogx(
        k65,
        tc65,
        ls="none",
        marker="D",
        ms=4.3,
        color=t["slice_65"],
        label="Erebus, Nx = 65",
    )
    ax_b1.semilogx(
        k129,
        tc129,
        ls="none",
        marker="o",
        ms=4.3,
        mfc="none",
        mew=1.3,
        color=t["slice_129"],
        label="Erebus, Nx = 129",
    )
    ax_b1.set_xlim(6.0e-16, 1.8e-12)
    ax_b1.set_ylim(540.0, 845.0)
    ax_b1.set_ylabel(r"$T_{\mathrm{core}}$ at 2.95 Myr (K)")
    ax_b1.set_title(r"(b) $^{26}$Al chondritic core cooling across $k_0 = 10^{-13}\,\mathrm{m}^2$")
    style_legend(ax_b1, t, loc="lower left")

    ax_b2.axvline(K_ONSET_M2, color=t["muted"], lw=1.0, ls=":", label="_child_guide")
    ax_b2.loglog(
        pch["k0_m2"],
        pch["q_rms_m_s"],
        color=t["slice"],
        lw=2.0,
        label="2-D polar reference",
    )
    ax_b2.loglog(
        k65,
        qr65,
        ls="none",
        marker="D",
        ms=4.3,
        color=t["slice_65"],
        label="Erebus, Nx = 65",
    )
    ax_b2.loglog(
        k129,
        qr129,
        ls="none",
        marker="o",
        ms=4.3,
        mfc="none",
        mew=1.3,
        color=t["slice_129"],
        label="Erebus, Nx = 129",
    )
    ax_b2.annotate(
        r"$k_0 = 10^{-13}\,\mathrm{m}^2$",
        (1.18e-13, 2.0e-13),
        ha="left",
        va="bottom",
        color=t["fg"],
        fontsize=7.8,
    )
    ax_b2.set_xlim(6.0e-16, 1.8e-12)
    ax_b2.set_ylim(3.0e-14, 1.0e-8)
    ax_b2.set_xlabel(r"Reference porous permeability $k_0$ ($\mathrm{m}^2$)")
    ax_b2.set_ylabel(r"3-D $q_{\mathrm{rms}}$ ($\mathrm{m\,s^{-1}}$)")
    ax_b2.set_title(r"(c) Superlinear Darcy velocity jump across $10^{-13}\,\mathrm{m}^2$")

    style_axes(fig, (ax_a, ax_b1, ax_b2), t)
    return fig


def build_geometry_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 2: 4-arm linear stability Ra_c(m) and 3-arm x 3-seed Ra_sph comparison."""
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(12.2, 4.8), constrained_layout=True, width_ratios=(1.0, 1.12)
    )

    # Panel (a): 4-arm critical Rayleigh-Darcy eigenvalues across modes m = 1..6
    eig = load_csv(run_dir / "eigenvalues_4arm.csv")
    m_vals = eig["mode"]

    ax_a.plot(
        m_vals,
        eig["sphere_3d_bessel"],
        color=t["sphere3d"],
        lw=2.0,
        label="3-D sphere Bessel",
    )
    ax_a.plot(
        m_vals,
        eig["slice_bessel"],
        color=t["slice"],
        lw=2.0,
        ls="--",
        label="Spherical slice Bessel",
    )
    ax_a.plot(
        m_vals,
        eig["thermal_only_sl"],
        color=t["therm"],
        lw=1.9,
        ls=":",
        marker="s",
        ms=4.0,
        label="Thermal-metric only S-L",
    )
    ax_a.plot(
        m_vals,
        eig["disk_bessel"],
        color=t["disk"],
        lw=2.0,
        ls="-.",
        label="2-D disk Bessel",
    )
    ax_a.plot(
        m_vals,
        eig["slice_sl"],
        ls="none",
        marker="o",
        ms=4.5,
        mfc="none",
        mew=1.3,
        color=t["slice"],
        label="Spherical slice S-L",
    )

    ax_a.set_xlim(0.75, 6.25)
    ax_a.set_ylim(48.0, 162.0)
    ax_a.set_xticks([1, 2, 3, 4, 5, 6])
    ax_a.set_xlabel(r"Harmonic degree $\ell$ or azimuthal wavenumber $m$")
    ax_a.set_ylabel(r"Critical Rayleigh-Darcy $\mathrm{Ra}_c$ on $\Delta T_c$")
    ax_a.set_title(r"(a) Quadrupole $m=2$ onset across 4 geometry formulations")
    style_legend(ax_a, t, loc="lower right")

    # Panel (b): 3-arm T_core vs Ra_sph with 3-seed {42, 43, 44} Erebus means at Ra = 300
    c_dk = load_csv(run_dir / "polar_ra_curve_disk_2d.csv")
    c_th = load_csv(run_dir / "polar_ra_curve_thermal_only.csv")
    c_sl = load_csv(run_dir / "polar_ra_curve_spherical_slice.csv")
    m2_idx = int(np.where(m_vals == 2)[0][0])
    rac_disk_m2 = float(eig["disk_bessel"][m2_idx])
    rac_slice_m2 = float(eig["slice_bessel"][m2_idx])

    for x_on in (rac_disk_m2, rac_slice_m2):
        ax_b.axvline(x_on, color=t["muted"], lw=0.95, ls=":", label="_child_guide")

    ax_b.plot(
        c_dk["Ra_sph"],
        c_dk["T_core_K"],
        color=t["disk"],
        lw=2.0,
        ls="-.",
        label="2-D disk polar",
    )
    ax_b.plot(
        c_th["Ra_sph"],
        c_th["T_core_K"],
        color=t["therm"],
        lw=1.9,
        ls="--",
        label="Thermal-only polar",
    )
    ax_b.plot(
        c_sl["Ra_sph"],
        c_sl["T_core_K"],
        color=t["slice"],
        lw=2.1,
        label="Spherical slice polar",
    )

    def mean_tc(arm_lbl: str, sfx: str) -> float:
        return float(
            np.mean(
                [float(res_map[f"geom_{arm_lbl}_s{s}_{sfx}"]["T_core"]) for s in (42, 43, 44)]
            )
        )

    ra_sl_pts = np.array([45.0, 250.0, 300.0])
    tc_sl_65 = np.array(
        [
            float(res_map["sub_nx65"]["T_core"]),
            float(res_map["sup_nx65"]["T_core"]),
            mean_tc("slice", "nx65"),
        ]
    )
    tc_sl_129 = np.array(
        [
            float(res_map["sub_nx129"]["T_core"]),
            float(res_map["sup_nx129"]["T_core"]),
            mean_tc("slice", "nx129"),
        ]
    )

    ax_b.plot(
        ra_sl_pts,
        tc_sl_65,
        ls="none",
        marker="D",
        ms=4.3,
        color=t["slice_65"],
        label="Slice Erebus, Nx = 65",
    )
    ax_b.plot(
        ra_sl_pts,
        tc_sl_129,
        ls="none",
        marker="o",
        ms=4.5,
        mfc="none",
        mew=1.3,
        color=t["slice_129"],
        label="Slice Erebus, Nx = 129",
    )
    ax_b.plot(
        [296.0],
        [mean_tc("thermal", "nx129")],
        ls="none",
        marker="s",
        ms=4.5,
        color=t["therm"],
        label="Thermal-only, Nx = 129",
    )
    ax_b.plot(
        [304.0],
        [mean_tc("disk", "nx129")],
        ls="none",
        marker="^",
        ms=4.8,
        color=t["disk"],
        label="2-D disk, Nx = 129",
    )

    ax_b.set_xlim(12.0, 318.0)
    ax_b.set_ylim(382.0, 645.0)
    ax_b.set_xlabel(r"Spherical Rayleigh-Darcy number $\mathrm{Ra}_{\mathrm{sph}}$")
    ax_b.set_ylabel(r"3-D core-mean temperature $T_{\mathrm{core}}$ (K)")
    ax_b.set_title(r"(b) 3-arm $\times$ 3-seed cell-flow benchmark up to $\mathrm{Ra}_{\mathrm{sph}}=300$")
    style_legend(ax_b, t, loc="upper right")

    style_axes(fig, (ax_a, ax_b), t)
    return fig


def build_controls_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 3: Subgrid Nusselt 1-D radial profiles and spherical advection residual controls."""
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(12.2, 4.6), constrained_layout=True, width_ratios=(1.08, 1.0)
    )

    # Panel (a): 1-D subgrid conductivity closure radial profiles (conduction vs converged vs reset memory)
    sub = load_csv(run_dir / "subgrid_1d_profiles.csv")
    ax_a.plot(
        sub["r_frac"],
        sub["T_cond_K"],
        color=t["disk"],
        lw=2.0,
        ls="-.",
        label="Pure conduction (active = false)",
    )
    ax_a.plot(
        sub["r_frac"],
        sub["T_clobbered_K"],
        color=t["therm"],
        lw=2.0,
        ls="--",
        label=r"Reset $k_{\mathrm{hydro,m}}$ memory ($\gamma=0.5$)",
    )
    ax_a.plot(
        sub["r_frac"],
        sub["T_damp1_K"],
        color=t["slice"],
        lw=2.2,
        label=r"Carried memory ($\gamma=1.0$)",
    )
    ax_a.plot(
        sub["r_frac"][::16],
        sub["T_damp05_K"][::16],
        ls="none",
        marker="o",
        ms=4.0,
        mfc="none",
        mew=1.2,
        color=t["sub"],
        label=r"Carried memory ($\gamma=0.5$)",
    )
    ax_a.set_xlim(0.0, 1.01)
    ax_a.set_ylim(270.0, 825.0)
    ax_a.set_xlabel(r"Normalized radius $r / R_p$")
    ax_a.set_ylabel(r"1-D shell temperature $T$ at 0.90 Myr (K)")
    ax_a.set_title(r"(a) Subgrid Nusselt cooling and $k_{\mathrm{hydro,m}}$ memory control")
    style_legend(ax_a, t, loc="lower left")

    # Panel (b): 3-D spherical fluid heat-advection power residual across conserved vs broken arms
    sl_129 = float(
        np.mean(
            [
                float(res_map[f"geom_slice_s{s}_nx129"]["adv_power_residual"])
                for s in (42, 43, 44)
            ]
        )
    )
    th_129 = float(
        np.mean(
            [
                float(res_map[f"geom_thermal_s{s}_nx129"]["adv_power_residual"])
                for s in (42, 43, 44)
            ]
        )
    )
    vals = [
        float(res_map["sup_nx65"]["adv_power_residual"]),
        float(res_map["sup_nx129"]["adv_power_residual"]),
        sl_129,
        th_129,
    ]
    labels = [
        "Ra = 250\nslice (Nx=65)",
        "Ra = 250\nslice (Nx=129)",
        "Ra = 300\nslice (Nx=129)",
        "Ra = 300\nthermal-only",
    ]
    colors = [t["slice_65"], t["slice_129"], t["sub"], t["therm"]]
    x_pos = np.arange(len(vals))

    ax_b.axhline(1.0e-5, color=t["sub"], lw=1.2, ls="--", label=r"Slice pass limit ($10^{-5}$)")
    ax_b.axhline(
        1.0e-2, color=t["disk"], lw=1.2, ls=":", label=r"Broken-operator floor ($10^{-2}$)"
    )
    ax_b.bar(x_pos, vals, width=0.52, color=colors, edgecolor=t["fg"], linewidth=0.8)
    ax_b.set_yscale("log")
    ax_b.set_xlim(-0.6, 3.6)
    ax_b.set_ylim(5.0e-8, 2.0)
    ax_b.set_xticks(x_pos)
    ax_b.set_xticklabels(labels, fontsize=8.2)
    ax_b.set_ylabel("Normalized 3-D fluid advection residual (-)")
    ax_b.set_title("(b) Spherical-flow conservation vs unweighted planar Darcy")
    style_legend(ax_b, t, loc="upper left")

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
    """Render both light and dark SVG figure pairs and check zero collisions."""
    run_dir = Path(run_dir_str)
    assets_dir = Path(assets_dir_str)
    assets_dir.mkdir(parents=True, exist_ok=True)
    res_map = load_result_map(run_dir)
    for name, theme in THEMES.items():
        fig1 = build_flow_figure(run_dir, res_map, theme)
        render_and_check(fig1, "validation_hydrothermal_flow", name, assets_dir, preview_dir_str)
        fig2 = build_geometry_figure(run_dir, res_map, theme)
        render_and_check(
            fig2, "validation_hydrothermal_geometry", name, assets_dir, preview_dir_str
        )
        fig3 = build_controls_figure(run_dir, res_map, theme)
        render_and_check(
            fig3, "validation_hydrothermal_controls", name, assets_dir, preview_dir_str
        )


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(
        sys.argv[1],
        sys.argv[2] if len(sys.argv) > 2 else "docs/src/assets",
        sys.argv[3] if len(sys.argv) > 3 else None,
    )
