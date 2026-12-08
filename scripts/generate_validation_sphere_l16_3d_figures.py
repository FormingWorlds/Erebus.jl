#!/usr/bin/env python3
"""Plot the 3-D spherical geometry and Lichtenberg et al. (2016a) validation figures.

Usage: python3 scripts/generate_validation_sphere_l16_3d_figures.py <run_dir> [assets_dir] [pdf_dir]

Reads CSV outputs produced by scripts/run_validation_sphere_l16_3d.jl and renders light
and dark SVG pairs in docs/src/assets/ (plus optional PDF vector copies), verifying zero
text, line, and legend overlaps via tools/check_figure_collisions.py.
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

T_SOLIDUS_K = 1416.19
T_DISAGG_K = 1416.19 + 0.40 * (1973.0 - 1416.19)
L16_FIG11_TMAX_K = 1579.0

L16_3D_TAGS = (
    "l16_617_sph_nx101",
    "l16_618_sph_nx101",
    "l16_620_sph_nx101",
    "l16_621_sph_nx101",
    "l16_622_sph_nx101",
    "l16_623_sph_nx101",
    "l16_624_sph_nx101",
    "l16_625_sph_nx101",
    "l16_626_sph_nx101",
    "l16_627_sph_nx101",
)


def load_csv(path: Path):
    """Read a CSV file with a header into a structured NumPy array.

    Parameters
    ----------
    path : Path
        CSV file path with a comma-separated header line.

    Returns
    -------
    numpy.ndarray
        At-least-1-D structured array keyed by column names.
    """
    return np.atleast_1d(
        np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    )


def load_result_map(run_dir: Path) -> dict:
    """Read all ``result_<tag>.csv`` rows in ``run_dir`` keyed by suite tag.

    Parameters
    ----------
    run_dir : Path
        Suite output directory containing ``header.csv`` and ``result_<tag>.csv``.

    Returns
    -------
    dict[str, dict[str, str]]
        Mapping from suite case tag to column-value dictionary.
    """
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
    """Apply light or dark theme colours ``t`` to ``fig`` and ``axes``.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Target figure handle.
    axes : tuple
        Sequence of subplot axes to style.
    t : dict[str, str]
        Theme colour palette dictionary.
    """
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
    """Place legend above the subplot bounding box to avoid data collisions.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target subplot axes.
    t : dict[str, str]
        Theme colour palette dictionary.
    ncol : int, optional
        Number of legend columns.
    """
    leg = ax.legend(
        frameon=True,
        fontsize=7.0,
        ncol=ncol,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.02),
        borderaxespad=0.0,
        handlelength=1.55,
        columnspacing=0.85,
    )
    leg.get_frame().set_facecolor(t["ax"])
    leg.get_frame().set_edgecolor(t["grid"])
    for text in leg.get_texts():
        text.set_color(t["fg"])


def build_geometry_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 1 for 2-D disk vs 3-D sphere conduction and 3-grid convergence.

    Parameters
    ----------
    run_dir : Path
        Suite output directory containing radial profile and cooling history CSVs.
    res_map : dict[str, dict[str, str]]
        Parsed suite summary rows keyed by case tag.
    t : dict[str, str]
        Theme colour palette dictionary.

    Returns
    -------
    tuple
        ``(fig, (ax_a, ax_b, ax_c))`` figure and three panel axes.
    """
    fig = plt.figure(figsize=(13.2, 4.9), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=(1.05, 1.05, 1.0))
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): 10 km Small radial T(r/Rp) at 2.0 Myr in L0 and porous L2c (2-D disk vs 3-D sphere)
    rp_small = 10_000.0
    cases_a = (
        ("geom_small_l0_disk_nx101", "2-D disk L0", t["orange"], "-", "o"),
        ("geom_small_l0_sph_nx101", "3-D sphere L0", t["blue"], "-", "s"),
        ("geom_small_l2c_disk_nx101", "2-D disk L2c", t["purple"], "--", "^"),
        ("geom_small_l2c_sph_nx101", "3-D sphere L2c", t["green"], "--", "D"),
    )
    for tag, lbl, col, ls_2d, mk_1d in cases_a:
        p2 = load_csv(run_dir / f"profile_{tag}.csv")
        p1 = load_csv(run_dir / f"ref1d_profile_{tag}.csv")
        r2 = np.asarray(p2["r_m"], dtype=float) / rp_small
        t2 = np.asarray(p2["T_K"], dtype=float)
        mask = r2 <= 1.0
        ax_a.plot(
            r2[mask], t2[mask], color=col, ls=ls_2d, lw=1.9, label=f"Erebus {lbl}"
        )
        r1 = np.asarray(p1["r_m"], dtype=float) / rp_small
        t1 = np.asarray(p1["T_K"], dtype=float)
        step = max(1, len(r1) // 10)
        ax_a.plot(
            r1[::step],
            t1[::step],
            ls="none",
            marker=mk_1d,
            ms=3.8,
            color=col,
            mfc="none",
            mew=1.15,
            label=f"1-D FV {lbl}",
        )
    ax_a.set_xlabel("Normalized radius $r / R_p$ [-]", fontsize=8.8)
    ax_a.set_ylabel("Temperature $T$ [K]", fontsize=8.8)
    ax_a.set_xlim(0.0, 1.02)
    ax_a.set_title("(a) 10 km radial $T(r)$ at 2.0 Myr", fontsize=9.2, pad=60)
    style_legend_outside(ax_a, t, ncol=2)

    # Panel (b): 50 km Hot L0 15-Myr eigenmode cooling separation (2-D disk vs 3-D sphere)
    h_dsk_2d = load_csv(run_dir / "history_geom_hot_l0_disk_nx101.csv")
    h_sph_2d = load_csv(run_dir / "history_geom_hot_l0_sph_nx101.csv")
    h_dsk_1d = load_csv(run_dir / "ref1d_history_geom_hot_l0_disk_nx101.csv")
    h_sph_1d = load_csv(run_dir / "ref1d_history_geom_hot_l0_sph_nx101.csv")

    ax_b.plot(
        np.asarray(h_dsk_2d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h_dsk_2d["T_peak_K"], dtype=float),
        color=t["orange"],
        lw=2.0,
        label="Erebus 2-D disk",
    )
    ax_b.plot(
        np.asarray(h_dsk_1d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h_dsk_1d["T_centre_K"], dtype=float),
        color=t["orange"],
        ls="--",
        lw=1.5,
        label="1-D cylinder FV",
    )
    ax_b.plot(
        np.asarray(h_sph_2d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h_sph_2d["T_peak_K"], dtype=float),
        color=t["blue"],
        lw=2.0,
        label="Erebus 3-D sphere",
    )
    ax_b.plot(
        np.asarray(h_sph_1d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h_sph_1d["T_centre_K"], dtype=float),
        color=t["blue"],
        ls="--",
        lw=1.5,
        label="1-D sphere FV",
    )
    ax_b.set_xlabel("Time after formation $t - t_{\\mathrm{form}}$ [Myr]", fontsize=8.8)
    ax_b.set_ylabel("Central / peak temperature $T$ [K]", fontsize=8.8)
    ax_b.set_xlim(0.0, 14.3)
    ax_b.set_title("(b) 50 km L0 conductive cooling (G3D-3)", fontsize=9.2, pad=46)
    style_legend_outside(ax_b, t, ncol=2)

    # Panel (c): 3-grid spatial convergence (Nx = 65, 101, 161) on 10 km L0 3-D sphere
    conv_tags = (
        "geom_small_l0_sph_nx65",
        "geom_small_l0_sph_nx101",
        "geom_small_l0_sph_nx161",
    )
    nx_vals = np.array([float(res_map[tg]["Nx"]) for tg in conv_tags])
    # L_box = 2.4 * R_p -> cells per R_p = (Nx - 1) / 2.4
    cells_per_rp = (nx_vals - 1.0) / 2.4
    rmse_vals = np.array([float(res_map[tg]["profile_rmse_1d_K"]) for tg in conv_tags])

    ax_c.loglog(
        cells_per_rp,
        rmse_vals,
        color=t["blue"],
        marker="o",
        ms=5.5,
        lw=2.0,
        label="3-D sphere L0 ($N_x=65,101,161$)",
    )
    ref_line = rmse_vals[0] * (cells_per_rp[0] / cells_per_rp)
    ax_c.loglog(
        cells_per_rp,
        ref_line,
        color=t["muted"],
        ls=":",
        lw=1.5,
        label="$\\mathcal{O}(\\Delta x)$ reference slope",
    )
    dsk_cells = (float(res_map["geom_small_l0_disk_nx101"]["Nx"]) - 1.0) / 2.4
    dsk_rmse = float(res_map["geom_small_l0_disk_nx101"]["profile_rmse_1d_K"])
    ax_c.loglog(
        [dsk_cells],
        [dsk_rmse],
        ls="none",
        marker="s",
        ms=5.8,
        color=t["orange"],
        label="2-D disk L0 ($N_x=101$)",
    )
    ax_c.set_xlabel("Radial resolution $R_p / \\Delta x$ [cells]", fontsize=8.8)
    ax_c.set_ylabel("Radial profile RMSE vs 1-D FV [K]", fontsize=8.8)
    ax_c.set_xlim(22.0, 78.0)
    ymin_c = min(float(np.min(rmse_vals)), float(np.min(ref_line)), dsk_rmse) * 0.65
    ymax_c = max(float(np.max(rmse_vals)), float(np.max(ref_line)), dsk_rmse) * 1.55
    ax_c.set_ylim(max(ymin_c, 0.05), ymax_c)
    ax_c.set_title("(c) 10 km 3-D spherical mesh convergence", fontsize=9.2, pad=46)
    style_legend_outside(ax_c, t, ncol=1)

    style_axes(fig, (ax_a, ax_b, ax_c), t)
    return fig, (ax_a, ax_b, ax_c)


def build_regimes_figure(run_dir: Path, res_map: dict, t: dict):
    """Build Figure 2 for Lichtenberg et al. (2016a) 3-D melting classes and parity.

    Parameters
    ----------
    run_dir : Path
        Suite output directory containing time-history CSVs.
    res_map : dict[str, dict[str, str]]
        Parsed suite summary rows keyed by case tag.
    t : dict[str, str]
        Theme colour palette dictionary.

    Returns
    -------
    tuple
        ``(fig, (ax_a, ax_b, ax_c))`` figure and three panel axes.
    """
    fig = plt.figure(figsize=(13.2, 4.9), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=(1.02, 1.03, 1.05))
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): Lichtenberg et al. (2016a, Table B.4) 3-D parameter points colored by melt class
    class_meta = (
        (0, "Class 0 ($F_{\\max}=0$)", t["blue"], "o"),
        (1, "Class 1 ($0<F_{\\max}<0.40$)", t["amber"], "s"),
        (2, "Class 2 ($F_{\\max}\\geq 0.40$)", t["orange"], "^"),
    )
    # Slight deterministic x-jitter for coincident (t_form=1.50, R_p=50) pair (621 vs 622).
    x_jitter = {"l16_621_sph_nx101": -0.04, "l16_622_sph_nx101": 0.04}
    for cls_val, lbl, col, mk in class_meta:
        xs, ys = [], []
        for tg in L16_3D_TAGS:
            r = res_map[tg]
            if round(float(r["melt_class_erebus"])) == cls_val:
                tf_myr = float(r["t_form_yr"]) * 1.0e-6 + x_jitter.get(tg, 0.0)
                rp_km = float(r["R_p_m"]) * 1.0e-3
                xs.append(tf_myr)
                ys.append(rp_km)
        if xs:
            ax_a.scatter(
                xs,
                ys,
                s=46,
                color=col,
                marker=mk,
                edgecolors=t["fg"],
                linewidths=0.75,
                label=lbl,
                zorder=3,
            )
    ax_a.set_xlabel(
        "Formation time $t_{\\mathrm{form}}$ [Myr after CAIs]", fontsize=8.8
    )
    ax_a.set_ylabel("Planetesimal radius $R_p$ [km]", fontsize=8.8)
    ax_a.set_xlim(-0.15, 2.00)
    ax_a.set_ylim(10.0, 188.0)
    ax_a.set_title("(a) L16a Table B.4 3-D melting classes", fontsize=9.2, pad=46)
    style_legend_outside(ax_a, t, ncol=1)

    # Panel (b): Erebus.jl 3-D sphere vs 1-D spherical FV T_peak parity + Model 624 controls
    t1_all = np.array([float(res_map[tg]["T_peak_1d_K"]) for tg in L16_3D_TAGS])
    t2_all = np.array([float(res_map[tg]["T_peak_erebus_K"]) for tg in L16_3D_TAGS])
    ax_b.plot(
        [1250.0, 2300.0],
        [1250.0, 2300.0],
        color=t["muted"],
        ls="--",
        lw=1.3,
        label="1:1 parity",
    )
    ax_b.axhline(
        T_SOLIDUS_K,
        color=t["purple"],
        ls=":",
        lw=1.2,
        label="$T_{\\mathrm{sol}} = 1416$ K",
    )
    ax_b.axhline(
        T_DISAGG_K,
        color=t["green"],
        ls="-.",
        lw=1.2,
        label="$T_{F=0.40} = 1639$ K",
    )
    ax_b.scatter(
        t1_all,
        t2_all,
        s=38,
        color=t["blue"],
        marker="o",
        edgecolors=t["fg"],
        linewidths=0.65,
        label="Models 617-627 (3-D)",
        zorder=3,
    )
    r624_sil = res_map["l16_624_silnorm_sph_nx101"]
    ax_b.scatter(
        [float(r624_sil["T_peak_1d_K"])],
        [float(r624_sil["T_peak_erebus_K"])],
        s=52,
        color=t["orange"],
        marker="D",
        edgecolors=t["fg"],
        linewidths=0.75,
        label="Model 624 sil-norm (G3D-5)",
        zorder=4,
    )
    ax_b.set_xlabel("1-D spherical FV $T_{\\mathrm{peak}}$ [K]", fontsize=8.8)
    ax_b.set_ylabel("Erebus.jl 3-D $T_{\\mathrm{peak}}$ [K]", fontsize=8.8)
    ax_b.set_xlim(1280.0, 2260.0)
    ax_b.set_ylim(1280.0, 2260.0)
    ax_b.set_title("(b) 3-D vs 1-D $T_{\\mathrm{peak}}$ parity", fontsize=9.2, pad=60)
    style_legend_outside(ax_b, t, ncol=2)

    # Panel (c): Model 623 (110 km, phi=0.25, t_form=0.10 Myr) cooling to 9.55 Myr CAI vs Fig. 11 (1579 K)
    h623_2d = load_csv(run_dir / "history_l16_623_sph_nx101.csv")
    h623_1d = load_csv(run_dir / "ref1d_history_l16_623_sph_nx101.csv")
    h624_2d = load_csv(run_dir / "history_l16_624_sph_nx101.csv")
    h624s_2d = load_csv(run_dir / "history_l16_624_silnorm_sph_nx101.csv")

    ax_c.plot(
        np.asarray(h623_2d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h623_2d["T_peak_K"], dtype=float),
        color=t["orange"],
        lw=2.0,
        label="Model 623 Erebus 3-D",
    )
    ax_c.plot(
        np.asarray(h623_1d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h623_1d["T_centre_K"], dtype=float),
        color=t["orange"],
        ls="--",
        lw=1.45,
        label="Model 623 1-D FV",
    )
    ax_c.scatter(
        [9.45],
        [L16_FIG11_TMAX_K],
        s=54,
        color=t["green"],
        marker="*",
        edgecolors=t["fg"],
        linewidths=0.65,
        label="L16a Fig. 11 (1579 K)",
        zorder=4,
    )
    ax_c.plot(
        np.asarray(h624_2d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h624_2d["T_peak_K"], dtype=float),
        color=t["blue"],
        lw=1.8,
        label="Model 624 chondritic",
    )
    ax_c.plot(
        np.asarray(h624s_2d["t_after_form_yr"], dtype=float) * 1.0e-6,
        np.asarray(h624s_2d["T_peak_K"], dtype=float),
        color=t["purple"],
        ls="-.",
        lw=1.8,
        label="Model 624 sil-norm",
    )
    ax_c.axhline(T_SOLIDUS_K, color=t["muted"], ls=":", lw=1.1)
    ax_c.set_xlabel("Time after formation $t - t_{\\mathrm{form}}$ [Myr]", fontsize=8.8)
    ax_c.set_ylabel("Interior peak temperature $T_{\\mathrm{peak}}$ [K]", fontsize=8.8)
    ax_c.set_xlim(0.0, 15.3)
    ax_c.set_ylim(260.0, 2260.0)
    ax_c.set_title(
        "(c) Models 623 & 624 histories (G3D-4, G3D-5)", fontsize=9.2, pad=60
    )
    style_legend_outside(ax_c, t, ncol=2)

    style_axes(fig, (ax_a, ax_b, ax_c), t)
    return fig, (ax_a, ax_b, ax_c)


def render_and_check(fig, axes, out_svg: Path, out_pdf: Path | None = None) -> None:
    """Save ``fig`` to ``out_svg`` (and optional ``out_pdf``) after collision verification.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to render.
    axes : tuple
        Subplot axes checked via ``check_ax_collisions``.
    out_svg : Path
        Output SVG file path.
    out_pdf : Path or None, optional
        Optional output PDF file path.

    Raises
    ------
    RuntimeError
        If ``check_ax_collisions`` reports any text, artist, or legend overlap.
    """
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
    """Parse CLI arguments and render light and dark validation SVG figure pairs.

    Returns
    -------
    int
        Exit status (`0` on success, `2` on invalid command-line arguments).
    """
    if len(sys.argv) < 2:
        print(
            "Usage: python3 scripts/generate_validation_sphere_l16_3d_figures.py <run_dir> [assets_dir] [pdf_dir]",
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
        fig1, axes1 = build_geometry_figure(run_dir, res_map, theme)
        out1 = assets_dir / f"validation_sphere_l16_3d_geometry_{theme_name}.svg"
        pdf1 = (
            (pdf_dir / f"validation_sphere_l16_3d_geometry_{theme_name}.pdf")
            if pdf_dir is not None
            else None
        )
        render_and_check(fig1, axes1, out1, pdf1)
        print(f"Wrote {out1}")

        fig2, axes2 = build_regimes_figure(run_dir, res_map, theme)
        out2 = assets_dir / f"validation_sphere_l16_3d_regimes_{theme_name}.svg"
        pdf2 = (
            (pdf_dir / f"validation_sphere_l16_3d_regimes_{theme_name}.pdf")
            if pdf_dir is not None
            else None
        )
        render_and_check(fig2, axes2, out2, pdf2)
        print(f"Wrote {out2}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
