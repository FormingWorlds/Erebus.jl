#!/usr/bin/env python3
"""Generate paired light and dark vector architecture figures for Erebus.jl.

Produces four vector SVG assets in docs/src/assets/:
- erebus_execution_pipeline_light.svg and erebus_execution_pipeline_dark.svg
- erebus_planetesimal_stages_light.svg and erebus_planetesimal_stages_dark.svg

Every rendered axis passes automated text-text, text-line, text-arrow,
text-patch-border, and WCAG AA (>= 4.5:1) contrast checks in memory before any
SVG file is written to disk.
"""

from __future__ import annotations

import argparse
import io
import sys
from pathlib import Path

import fwl_mpl
import fwl_visual_language as fvl
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUTDIR = REPO_ROOT / "docs" / "src" / "assets"
sys.path.insert(0, str(REPO_ROOT / "tools"))
from check_figure_collisions import check_ax_collisions, segment_intersects_bbox  # noqa: E402


def hex_to_rgb(hex_str: str) -> tuple[float, float, float]:
    """Convert a hex colour string to an sRGB tuple in [0, 1].

    Parameters
    ----------
    hex_str : str
        Six-digit hexadecimal colour string (with or without leading ``#``).

    Returns
    -------
    tuple of float
        Normalized ``(r, g, b)`` components in ``[0.0, 1.0]``.
    """
    h = hex_str.lstrip("#")
    return tuple(int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4))


def rgb_to_hex(rgb: tuple[float, float, float]) -> str:
    """Convert an sRGB tuple in [0, 1] to a hex colour string.

    Parameters
    ----------
    rgb : tuple of float
        Normalized ``(r, g, b)`` components in ``[0.0, 1.0]``.

    Returns
    -------
    str
        Lowercase ``#rrggbb`` hexadecimal colour string.
    """
    return (
        f"#{int(round(rgb[0] * 255)):02x}"
        f"{int(round(rgb[1] * 255)):02x}"
        f"{int(round(rgb[2] * 255)):02x}"
    )


def mix(a: str, b: str, t: float) -> str:
    """Linearly interpolate fraction t from colour a toward colour b in sRGB.

    Parameters
    ----------
    a : str
        Starting hex colour string.
    b : str
        Target hex colour string.
    t : float
        Interpolation weight in ``[0.0, 1.0]``.

    Returns
    -------
    str
        Interpolated ``#rrggbb`` hex colour string.
    """
    ra, rb = hex_to_rgb(a), hex_to_rgb(b)
    return rgb_to_hex(tuple(x + (y - x) * t for x, y in zip(ra, rb, strict=True)))


def text_safe(
    color: str, ink: str, backgrounds: tuple[str, ...], min_contrast: float = 4.5
) -> str:
    """Shift colour toward ink until WCAG contrast meets threshold on all backgrounds.

    Parameters
    ----------
    color : str
        Candidate foreground hex colour.
    ink : str
        High-contrast ink fallback hex colour.
    backgrounds : tuple of str
        Background hex colours against which contrast must hold simultaneously.
    min_contrast : float, optional
        Minimum WCAG contrast ratio, by default 4.5.

    Returns
    -------
    str
        Contrast-verified ``#rrggbb`` hex colour string.
    """
    for step in range(101):
        cand = mix(color, ink, step / 100.0)
        if all(fvl.contrast(cand, bg) >= min_contrast for bg in backgrounds):
            return cand
    return ink


def get_theme(mode: str = "light", fonttype: str = "path") -> dict:
    """Resolve light or dark Forming Worlds visual-language tokens.

    Parameters
    ----------
    mode : {"light", "dark"}, optional
        Target documentation theme mode, by default ``"light"``.
    fonttype : {"path", "none"}, optional
        SVG font serialization mode applied after loading ``fwl_mpl`` style sheets.

    Returns
    -------
    dict
        Resolved background, ink, border, and semantic hue dictionary.

    Raises
    ------
    ValueError
        If ``mode`` or ``fonttype`` is outside its allowed set.
    """
    if mode not in ("light", "dark"):
        msg = f"Unsupported theme mode: {mode!r}"
        raise ValueError(msg)
    if fonttype not in ("path", "none"):
        msg = f"Unsupported svg.fonttype: {fonttype!r}"
        raise ValueError(msg)

    fwl_mpl.use("light" if mode == "light" else "dark")
    mpl.rcParams["svg.fonttype"] = fonttype
    mpl.rcParams["svg.hashsalt"] = "erebus_architecture_figures_hash"

    role_key = "paper" if mode == "light" else "dark"
    r = fvl.roles(role_key)
    bg = r["background"]
    doc_grounds: tuple[str, ...] = (
        ("#F3F6F9", "#FFFFFF")
        if mode == "light"
        else ("#010305", "#303446", "#24273a", "#1e1e2e")
    )
    surface = r["surface"]
    ink = r["heading"]
    text = r["text"]
    muted = r["muted"]
    line = r["line"]
    axis = r["axis"]
    sub = mix(bg, ink, 0.055 if mode == "light" else 0.09)

    raw_palette = dict(fvl.palette(role_key))
    hues = {n: c for n, c in raw_palette.items() if n != "ink"}
    washes = {
        n: mix(bg, c, 0.095 if mode == "light" else 0.14) for n, c in hues.items()
    }
    tints = {n: mix(bg, c, 0.21 if mode == "light" else 0.27) for n, c in hues.items()}
    mids = {n: mix(bg, c, 0.36 if mode == "light" else 0.38) for n, c in hues.items()}
    surfaces = (bg, *doc_grounds, surface, sub, *washes.values(), *tints.values())

    pal: dict[str, dict[str, str]] = {}
    for n, acc in hues.items():
        pal[n] = {
            "accent": acc,
            "solid": text_safe(acc, ink, (bg, *doc_grounds, surface), min_contrast=3.2),
            "text": text_safe(acc, ink, surfaces, min_contrast=4.5),
            "on_mid": text_safe(acc, ink, (mids[n],), min_contrast=4.5),
            "wash": washes[n],
            "tint": tints[n],
            "mid": mids[n],
            "border": acc,
        }
    pal["ink"] = {
        "accent": axis,
        "solid": text_safe(muted, ink, (bg, *doc_grounds, surface), min_contrast=4.5),
        "text": ink,
        "on_mid": text_safe(ink, ink, (line,), min_contrast=4.5),
        "wash": surface,
        "tint": sub,
        "mid": line,
        "border": axis,
    }

    core_text = "#FFFFFF" if mode == "light" else bg
    core_fill = text_safe(
        pal["garnet"]["accent"],
        ink if mode == "light" else "#FFFFFF",
        (core_text,),
        min_contrast=4.5,
    )

    return {
        "mode": mode,
        "bg": bg,
        "doc_grounds": doc_grounds,
        "surface": surface,
        "sub": sub,
        "ink": ink,
        "text": text_safe(text, ink, surfaces, min_contrast=4.5),
        "muted": text_safe(muted, ink, (bg, *doc_grounds, surface), min_contrast=4.5),
        "line": line,
        "axis": axis,
        "core_fill": core_fill,
        "core_text": core_text,
        "pal": pal,
    }


def new_canvas(
    width_in: float, w_units: float, h_units: float
) -> tuple[plt.Figure, plt.Axes]:
    """Create a 1:1 isotropic transparent canvas with y increasing downward.

    Parameters
    ----------
    width_in : float
        Figure width in inches.
    w_units : float
        Horizontal coordinate span.
    h_units : float
        Vertical coordinate span.

    Returns
    -------
    tuple of (matplotlib.figure.Figure, matplotlib.axes.Axes)
        Figure and full-bleed isotropic Axes.
    """
    height_in = width_in * h_units / w_units
    fig = plt.figure(figsize=(width_in, height_in), facecolor="none", layout="none")
    ax = fig.add_axes([0, 0, 1, 1], facecolor="none")
    ax.set_xlim(0, w_units)
    ax.set_ylim(h_units, 0)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    return fig, ax


def draw_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    facecolor: str,
    edgecolor: str,
    lw: float = 1.9,
    radius: float = 11.0,
    ls: str | tuple = "-",
    zorder: int = 3,
) -> FancyBboxPatch:
    """Draw a rounded rectangular box patch.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target axes.
    x, y : float
        Top-left corner coordinates.
    w, h : float
        Width and height in canvas units.
    facecolor, edgecolor : str
        Fill and stroke hex colours.
    lw : float, optional
        Border line width in points, by default 1.9.
    radius : float, optional
        Corner rounding radius in canvas units, by default 11.0.
    ls : str or tuple, optional
        Matplotlib line style, by default ``"-"``.
    zorder : int, optional
        Drawing layer order, by default 3.

    Returns
    -------
    matplotlib.patches.FancyBboxPatch
        Added box patch.
    """
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        linestyle=ls,
        mutation_aspect=1.0,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def draw_arrow(
    ax: plt.Axes,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    color: str,
    lw: float = 2.0,
    rad: float = 0.0,
    scale: float = 12.5,
    ls: str | tuple = "-",
    zorder: int = 7,
) -> FancyArrowPatch:
    """Draw a straight or curved single-headed arrow patch.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target axes.
    x1, y1 : float
        Tail coordinates.
    x2, y2 : float
        Tip coordinates.
    color : str
        Stroke and fill hex colour.
    lw : float, optional
        Shaft line width, by default 2.0.
    rad : float, optional
        Arc curvature radius parameter, by default 0.0.
    scale : float, optional
        Arrowhead scale factor, by default 12.5.
    ls : str or tuple, optional
        Line style, by default ``"-"``.
    zorder : int, optional
        Drawing layer order, by default 7.

    Returns
    -------
    matplotlib.patches.FancyArrowPatch
        Added arrow patch.
    """
    arr = FancyArrowPatch(
        (x1, y1),
        (x2, y2),
        arrowstyle=f"-|>,head_length={scale * 0.65:.1f},head_width={scale * 0.44:.1f}",
        connectionstyle=f"arc3,rad={rad}",
        color=color,
        linewidth=lw,
        linestyle=ls,
        zorder=zorder,
    )
    ax.add_patch(arr)
    return arr


def draw_polyline_arrow(
    ax: plt.Axes,
    pts: list[tuple[float, float]],
    color: str,
    lw: float = 2.1,
    ls: str | tuple = "-",
    scale: float = 12.5,
    zorder: int = 6,
) -> None:
    """Draw an orthogonal polyline ending in an arrowhead on its final segment.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target axes.
    pts : list of tuple of float
        Ordered ``(x, y)`` vertices along the polyline (at least 2 distinct end points).
    color : str
        Stroke and arrowhead hex colour.
    lw : float, optional
        Line width, by default 2.1.
    ls : str or tuple, optional
        Shaft line style, by default ``"-"``.
    scale : float, optional
        Arrowhead scale factor, by default 12.5.
    zorder : int, optional
        Drawing layer order, by default 6.

    Raises
    ------
    ValueError
        If ``pts`` has fewer than 2 vertices or its final segment has zero length.
    """
    if len(pts) < 2:
        msg = "draw_polyline_arrow requires at least 2 vertices"
        raise ValueError(msg)
    x_prev, y_prev = pts[-2]
    x_end, y_end = pts[-1]
    dx, dy = x_end - x_prev, y_end - y_prev
    seg_len = float(np.hypot(dx, dy))
    if seg_len < 1e-9:
        msg = "draw_polyline_arrow final segment must have positive length"
        raise ValueError(msg)
    trim = min(6.0, 0.35 * seg_len)
    ux, uy = dx / seg_len, dy / seg_len
    body_pts = [*pts[:-1], (x_end - ux * trim, y_end - uy * trim)]
    xs, ys = zip(*body_pts, strict=True)
    ax.plot(
        xs,
        ys,
        color=color,
        lw=lw,
        ls=ls,
        solid_capstyle="round",
        label="polyline_rail",
        zorder=zorder,
    )
    draw_arrow(
        ax,
        x_end - ux * max(12.0, trim * 2.0),
        y_end - uy * max(12.0, trim * 2.0),
        x_end,
        y_end,
        color=color,
        lw=lw,
        scale=scale,
        ls="-",
        zorder=zorder + 1,
    )


def draw_block_arrow(
    ax: plt.Axes,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    facecolor: str,
    edgecolor: str,
    width: float = 10.0,
    head_width: float = 20.0,
    head_len: float = 12.0,
    lw: float = 1.5,
    zorder: int = 8,
) -> Polygon | None:
    """Draw a 2-D polygonal block arrow.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target axes.
    x1, y1 : float
        Tail coordinates.
    x2, y2 : float
        Tip coordinates.
    facecolor, edgecolor : str
        Fill and outline hex colours.
    width : float, optional
        Shaft width in canvas units, by default 10.0.
    head_width : float, optional
        Arrowhead width in canvas units, by default 20.0.
    head_len : float, optional
        Arrowhead length in canvas units, by default 12.0.
    lw : float, optional
        Outline width in points, by default 1.5.
    zorder : int, optional
        Drawing layer order, by default 8.

    Returns
    -------
    matplotlib.patches.Polygon or None
        Added polygon patch, or ``None`` if arrow length is degenerate.
    """
    dx, dy = x2 - x1, y2 - y1
    length = float(np.hypot(dx, dy))
    if length < 1e-6:
        return None
    ux, uy = dx / length, dy / length
    nx, ny = -uy, ux
    shaft_len = max(0.0, length - head_len)
    hw, hhw = width / 2.0, head_width / 2.0
    bx, by = x1 + ux * shaft_len, y1 + uy * shaft_len
    pts = [
        (x1 + nx * hw, y1 + ny * hw),
        (bx + nx * hw, by + ny * hw),
        (bx + nx * hhw, by + ny * hhw),
        (x2, y2),
        (bx - nx * hhw, by - ny * hhw),
        (bx - nx * hw, by - ny * hw),
        (x1 - nx * hw, y1 - ny * hw),
    ]
    poly = Polygon(
        pts,
        closed=True,
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=zorder,
    )
    ax.add_patch(poly)
    return poly


def p_polar(cx: float, cy: float, r: float, deg: float) -> tuple[float, float]:
    """Convert polar coordinates to canvas coordinates (270 deg = top, 90 deg = bottom).

    Parameters
    ----------
    cx, cy : float
        Circle centre coordinates.
    r : float
        Radial distance from ``(cx, cy)``.
    deg : float
        Angle in degrees measured clockwise from ``+x`` in downward-``y`` space.

    Returns
    -------
    tuple of float
        Cartesian ``(x, y)`` coordinates.
    """
    rad = np.deg2rad(deg)
    return cx + r * float(np.cos(rad)), cy + r * float(np.sin(rad))


def check_patch_edge_collisions(ax: plt.Axes, label: str) -> list[tuple[str, str, str]]:
    """Verify that no text bounding box touches any box, circle, polygon, or arrow outline.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Rendered axes to inspect.
    label : str
        Identifier string for diagnostic reporting.

    Returns
    -------
    list of tuple
        Detected ``(label, text_desc, patch_desc)`` collisions.
    """
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    issues: list[tuple[str, str, str]] = []

    for txt in ax.texts:
        s = txt.get_text().strip()
        if not s:
            continue
        bbox = txt.get_window_extent(renderer)
        if bbox.width <= 0 or bbox.height <= 0:
            continue

        for patch in ax.patches:
            if not patch.get_visible() or getattr(patch, "_skip_edge_check", False):
                continue
            if not isinstance(patch, FancyArrowPatch) and patch.get_linewidth() <= 0:
                continue
            path_disp = patch.get_transform().transform_path(patch.get_path())
            polys = path_disp.to_polygons(closed_only=False)
            hit = False
            for poly in polys:
                if len(poly) < 2:
                    continue
                for k in range(len(poly) - 1):
                    if segment_intersects_bbox(poly[k], poly[k + 1], bbox, margin=1.0):
                        hit = True
                        break
                if hit:
                    break
            if hit:
                issues.append(
                    (
                        label,
                        f"Text '{s[:30]}'",
                        f"crosses {type(patch).__name__} outline",
                    )
                )
                break
    return issues


def check_text_contrast(
    ax: plt.Axes,
    theme: dict,
    label: str,
    min_contrast: float = 4.5,
) -> list[tuple[str, str, str]]:
    """Verify WCAG contrast (>= 4.5:1) of every text label against the fill beneath it.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Rendered axes to inspect.
    theme : dict
        Theme dictionary returned by :func:`get_theme`.
    label : str
        Identifier string for diagnostic reporting.
    min_contrast : float, optional
        Minimum WCAG contrast ratio, by default 4.5.

    Returns
    -------
    list of tuple
        Detected contrast violations (empty when every text meets ``min_contrast``).
    """
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    issues: list[tuple[str, str, str]] = []

    filled_patches = []
    for idx, patch in enumerate(ax.patches):
        if not patch.get_visible() or isinstance(patch, FancyArrowPatch):
            continue
        fc = patch.get_facecolor()
        if len(fc) == 4 and fc[3] <= 0.01:
            continue
        path_disp = patch.get_transform().transform_path(patch.get_path())
        filled_patches.append((patch.get_zorder(), idx, path_disp, rgb_to_hex(fc[:3])))
    filled_patches.sort(key=lambda item: (item[0], item[1]))

    for txt in ax.texts:
        s = txt.get_text().strip()
        if not s:
            continue
        bbox = txt.get_window_extent(renderer)
        if bbox.width <= 0 or bbox.height <= 0:
            continue
        tz = txt.get_zorder()
        sample_pts = (
            (0.5 * (bbox.x0 + bbox.x1), 0.5 * (bbox.y0 + bbox.y1)),
            (bbox.x0 + 2.0, bbox.y0 + 2.0),
            (bbox.x1 - 2.0, bbox.y0 + 2.0),
            (bbox.x0 + 2.0, bbox.y1 - 2.0),
            (bbox.x1 - 2.0, bbox.y1 - 2.0),
        )
        fg_hex = rgb_to_hex(mpl.colors.to_rgb(txt.get_color()))

        occluded = False
        for pz, _, path_disp, bg_hex in filled_patches:
            if pz > tz and any(path_disp.contains_point(pt) for pt in sample_pts):
                issues.append(
                    (
                        label,
                        f"Text '{s[:30]}' (z={tz})",
                        f"occluded by higher-zorder patch ({bg_hex}, z={pz})",
                    )
                )
                occluded = True
                break
        if occluded:
            continue

        under_bgs: set[str] = set()
        for pt in sample_pts:
            pt_bgs: tuple[str, ...] = (theme["bg"], *theme["doc_grounds"])
            for pz, _, path_disp, bg_hex in filled_patches:
                if pz <= tz and path_disp.contains_point(pt):
                    pt_bgs = (bg_hex,)
            under_bgs.update(pt_bgs)
        for bg_hex in sorted(under_bgs):
            ratio = fvl.contrast(fg_hex, bg_hex)
            if ratio < min_contrast - 1e-6:
                issues.append(
                    (
                        label,
                        f"Text '{s[:30]}' ({fg_hex})",
                        f"contrast {ratio:.2f} < {min_contrast:.1f} on {bg_hex}",
                    )
                )
    return issues


def serialize_verified_svg(
    fig: plt.Figure,
    ax: plt.Axes,
    out_name: str,
    theme: dict,
    check_collisions: bool = True,
) -> tuple[bytes | None, list[tuple[str, str, str]]]:
    """Validate zero overlaps and WCAG contrast, then serialize SVG bytes in memory.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to verify and serialize.
    ax : matplotlib.axes.Axes
        Axes containing all diagram primitives.
    out_name : str
        Destination SVG filename for diagnostic logging.
    theme : dict
        Theme dictionary returned by :func:`get_theme`.
    check_collisions : bool, optional
        Whether to run overlap and contrast checks before serializing.

    Returns
    -------
    tuple of (bytes or None, list of tuple)
        Serialized SVG bytes (``None`` on failure) and list of detected issues.
    """
    label = out_name.removesuffix(".svg")
    cols: list[tuple[str, str, str]] = []
    if check_collisions:
        cols = (
            check_ax_collisions(ax, label, include_unlabeled=True)
            + check_patch_edge_collisions(ax, label)
            + check_text_contrast(ax, theme, label)
        )
        if cols:
            for c in cols:
                print(f"[COLLISION] {c[0]}: {c[1]} {c[2]}", file=sys.stderr)
            plt.close(fig)
            return None, cols
        print(
            f"[PASS] {label}: 0 line, arrow & patch-border collisions, "
            f">= 4.5:1 contrast -> {out_name}"
        )

    buf = io.BytesIO()
    fig.savefig(
        buf,
        format="svg",
        bbox_inches=None,
        transparent=True,
        metadata={"Date": None},
    )
    plt.close(fig)
    return buf.getvalue(), cols


def build_execution_pipeline(
    mode: str = "light",
    fonttype: str = "path",
    check_collisions: bool = True,
) -> tuple[bytes | None, list[tuple[str, str, str]]]:
    """Build Figure 1: Standalone 10-stage operator-split execution pipeline.

    Parameters
    ----------
    mode : {"light", "dark"}, optional
        Visual theme mode, by default ``"light"``.
    fonttype : {"path", "none"}, optional
        SVG font serialization mode, by default ``"path"``.
    check_collisions : bool, optional
        Enforce zero overlaps and contrast >= 4.5:1, by default ``True``.

    Returns
    -------
    tuple of (bytes or None, list of tuple)
        Serialized SVG bytes and detected collisions.
    """
    t = get_theme(mode, fonttype=fonttype)
    pal = t["pal"]

    w_u, h_u = 696.0, 968.0
    cx = 324.0
    nw, nh = 344.0, 40.0
    x_left, x_right = cx - nw / 2.0, cx + nw / 2.0

    fig, ax = new_canvas(7.6, w_u, h_u)

    # Entry box above simulation_loop
    draw_box(
        ax, cx - 154, 18, 308, 42, t["surface"], t["ink"], lw=2.0, radius=11, zorder=5
    )
    ax.text(
        cx,
        39,
        "Setup or Checkpoint Restart",
        fontsize=12.6,
        fontweight="semibold",
        color=t["ink"],
        ha="center",
        va="center",
        zorder=6,
    )

    # Outer simulation_loop frame
    draw_box(ax, 20, 82, 656, 810, t["surface"], t["ink"], lw=2.2, radius=18, zorder=1)
    ax.text(
        42,
        101,
        "simulation_loop",
        fontsize=11.2,
        fontfamily="Geist Mono",
        color=t["muted"],
        ha="left",
        va="center",
        zorder=3,
    )

    # Trial time step, pre-telescoping & StepSnapshot (_prepare_trial_step_and_snapshot!)
    y_snap, h_snap = 116.0, 38.0
    draw_box(
        ax,
        x_left - 8,
        y_snap,
        nw + 16,
        h_snap,
        t["bg"],
        t["axis"],
        lw=1.7,
        radius=9,
        zorder=5,
    )
    ax.text(
        cx,
        y_snap + h_snap / 2,
        r"Trial $\Delta t$, Pre-Telescoping & $\mathrm{StepSnapshot}$",
        fontsize=11.4,
        fontweight="medium",
        color=t["text"],
        ha="center",
        va="center",
        zorder=6,
    )
    draw_arrow(ax, cx, 60, cx, y_snap, t["ink"], lw=2.0, scale=12.0)

    # 10 operator-split stages in exact call order of src/simulation/loop.jl
    stages = [
        ("1. Ambient & Accretion", pal["lagoon"], 176.0),
        ("2. Radiogenic Heating & Pyrolysis", pal["ochre"], 238.0),
        ("3. Marker-to-Grid, Melt & Gravity", pal["signal"], 300.0),
        ("4. Hydration & Dehydration", pal["fern"], 396.0),
        ("5. Hydro-Mechanical Stokes-Darcy", pal["magma"], 458.0),
        ("6. Thermal Energy & Segregation", pal["garnet"], 520.0),
        ("7. Marker Stress & Subgrid Diffusion", pal["ink"], 598.0),
        ("8. Surface Venting & Atmosphere", pal["iris"], 660.0),
        ("9. Marker Advection & Telescoping", pal["signal"], 722.0),
        (
            r"10. Time Advance ($t \leftarrow t + \Delta t$) & Output",
            pal["garnet"],
            784.0,
        ),
    ]

    # Outer iteration container around Stages 4, 5, and 6
    ix, iy, iw, ih = 86.0, 362.0, 444.0, 214.0
    draw_box(
        ax,
        ix,
        iy,
        iw,
        ih,
        pal["magma"]["wash"],
        pal["magma"]["accent"],
        lw=2.2,
        radius=14,
        zorder=2,
    )
    ax.text(
        cx,
        iy + 17,
        r"Outer Iteration ($1 \dots n_\mathrm{iter}$, converges $T, P_\mathrm{f}$)",
        fontsize=11.4,
        fontweight="bold",
        color=pal["magma"]["text"],
        ha="center",
        va="center",
        zorder=4,
    )

    draw_arrow(ax, cx, y_snap + h_snap, cx, stages[0][2], t["ink"], lw=1.9, scale=11.2)

    for idx, (label, col, yy) in enumerate(stages):
        draw_box(
            ax,
            x_left,
            yy,
            nw,
            nh,
            col["wash"],
            col["accent"],
            lw=2.0,
            radius=10,
            zorder=5,
        )
        ax.text(
            cx,
            yy + nh / 2,
            label,
            fontsize=12.1,
            fontweight="semibold",
            color=col["text"],
            ha="center",
            va="center",
            zorder=6,
        )
        if idx < 9:
            y_from = iy + ih if idx == 5 else yy + nh
            y_to = iy if idx == 2 else stages[idx + 1][2]
            draw_arrow(ax, cx, y_from, cx, y_to, t["ink"], lw=1.9, scale=11.2)

    # Inner iteration loopback: Stage 6 -> Stage 4 inside Outer Iteration
    y4_mid = stages[3][2] + nh / 2
    y6_mid = stages[5][2] + nh / 2
    draw_polyline_arrow(
        ax,
        [(x_left, y6_mid), (112, y6_mid), (112, y4_mid), (x_left, y4_mid)],
        color=pal["fern"]["solid"],
        lw=2.0,
        scale=11.0,
    )

    # Right dashed rollback & retry rail (non-convergence or active-accretion dt shrinkage)
    y1_mid = stages[0][2] + nh / 2
    draw_polyline_arrow(
        ax,
        [(ix + iw, 469.0), (554.0, 469.0), (554.0, y1_mid), (x_right, y1_mid)],
        color=pal["magma"]["accent"],
        lw=2.1,
        ls=(0, (6, 3)),
        scale=11.8,
    )
    ax.text(
        564.0,
        334.0,
        "Restore\nsnapshot &\nreduced " + r"$\Delta t$",
        fontsize=10.5,
        fontweight="semibold",
        color=pal["magma"]["text"],
        ha="left",
        va="center",
        zorder=6,
    )

    # Exit condition diamond below Stage 10 (uniform 22-unit vertical shaft)
    y_dia = 865.0
    hw_dia, hh_dia = 166.0, 19.0
    draw_arrow(
        ax, cx, stages[9][2] + nh, cx, y_dia - hh_dia, t["ink"], lw=1.9, scale=11.2
    )
    d_pts = [
        (cx, y_dia - hh_dia),
        (cx + hw_dia, y_dia),
        (cx, y_dia + hh_dia),
        (cx - hw_dia, y_dia),
    ]
    ax.add_patch(
        Polygon(
            d_pts, closed=True, facecolor=t["bg"], edgecolor=t["ink"], lw=1.9, zorder=5
        )
    )
    ax.text(
        cx,
        y_dia,
        r"$t > t_\mathrm{end}$ or $\mathrm{step} = n_\mathrm{steps}$ ?",
        fontsize=10.8,
        fontweight="semibold",
        color=t["ink"],
        ha="center",
        va="center",
        zorder=6,
    )

    # Left solid next-step rail returning to Trial dt & StepSnapshot
    y_snap_mid = y_snap + h_snap / 2
    draw_polyline_arrow(
        ax,
        [
            (cx - hw_dia, y_dia),
            (52.0, y_dia),
            (52.0, y_snap_mid),
            (x_left - 8, y_snap_mid),
        ],
        color=pal["signal"]["solid"],
        lw=2.2,
        scale=11.8,
    )
    ax.text(
        138.0,
        y_dia - 14.0,
        "No",
        fontsize=11.2,
        fontweight="semibold",
        color=pal["signal"]["text"],
        ha="right",
        va="center",
        zorder=6,
    )

    # End of Simulation terminal node outside simulation_loop
    draw_arrow(
        ax, cx, y_dia + hh_dia, cx, 918.0, pal["fern"]["solid"], lw=2.2, scale=11.5
    )
    ax.text(
        cx + 16.0,
        905.0,
        "Yes",
        fontsize=11.2,
        fontweight="semibold",
        color=pal["fern"]["text"],
        ha="left",
        va="center",
        zorder=6,
    )
    draw_box(
        ax,
        cx - 112,
        918.0,
        224,
        38,
        t["surface"],
        t["ink"],
        lw=2.0,
        radius=19,
        zorder=5,
    )
    ax.text(
        cx,
        937.0,
        "End of Simulation",
        fontsize=12.2,
        fontweight="semibold",
        color=t["ink"],
        ha="center",
        va="center",
        zorder=6,
    )

    return serialize_verified_svg(
        fig,
        ax,
        f"erebus_execution_pipeline_{mode}.svg",
        t,
        check_collisions=check_collisions,
    )


def build_planetesimal_stages(
    mode: str = "light",
    fonttype: str = "path",
    check_collisions: bool = True,
) -> tuple[bytes | None, list[tuple[str, str, str]]]:
    """Build Figure 2: Four-epoch evolutionary timeline of circular planetesimals.

    Parameters
    ----------
    mode : {"light", "dark"}, optional
        Visual theme mode, by default ``"light"``.
    fonttype : {"path", "none"}, optional
        SVG font serialization mode, by default ``"path"``.
    check_collisions : bool, optional
        Enforce zero overlaps and contrast >= 4.5:1, by default ``True``.

    Returns
    -------
    tuple of (bytes or None, list of tuple)
        Serialized SVG bytes and detected collisions.
    """
    t = get_theme(mode, fonttype=fonttype)
    pal = t["pal"]

    w_u, h_u = 1560.0, 752.0
    fig, ax = new_canvas(12.8, w_u, h_u)

    # Top timeline header bar (y = 16 .. 62)
    draw_box(ax, 16, 16, 1528, 46, t["surface"], t["axis"], lw=1.8, radius=13, zorder=2)
    cxs = [201.0, 587.0, 973.0, 1359.0]
    epoch_headers = [
        ("I. Pebble Accretion & Compaction", pal["signal"]),
        ("II. Ice Melting & Hydrothermal Flow", pal["fern"]),
        ("III. Magma Ocean & Core Formation", pal["magma"]),
        ("IV. Secular Cooling & Relict Shells", pal["garnet"]),
    ]
    for i, ((hdr, col), cx) in enumerate(zip(epoch_headers, cxs, strict=True)):
        ax.text(
            cx,
            39,
            hdr,
            fontsize=11.5,
            fontweight="bold",
            color=col["text"],
            ha="center",
            va="center",
            zorder=4,
        )
        if i < 3:
            mid = 0.5 * (cxs[i] + cxs[i + 1])
            draw_arrow(ax, mid - 17, 39, mid + 17, 39, t["muted"], lw=2.1, scale=11.5)

    cy = 282.0

    # --- Epoch I: Growing Porous Ice + Rock Planetesimal ---
    c1 = (cxs[0], cy)
    r1_out, r1_in = 110.0, 68.0
    ax.add_patch(
        Circle(
            c1, 144.0, facecolor="none", edgecolor=t["line"], lw=1.5, ls="--", zorder=1
        )
    )
    ax.add_patch(
        Circle(
            c1,
            r1_out,
            facecolor=pal["signal"]["tint"],
            edgecolor=t["ink"],
            lw=2.1,
            zorder=3,
        )
    )
    ax.add_patch(
        Circle(
            c1,
            r1_in,
            facecolor=pal["lagoon"]["wash"],
            edgecolor=pal["signal"]["accent"],
            lw=1.6,
            ls="--",
            zorder=4,
        )
    )
    for ang in (215, 270, 325):
        x1, y1 = p_polar(*c1, 154.0, ang)
        x2, y2 = p_polar(*c1, r1_out + 5.0, ang)
        draw_block_arrow(
            ax,
            x1,
            y1,
            x2,
            y2,
            pal["lagoon"]["mid"],
            pal["lagoon"]["solid"],
            width=9,
            head_width=18,
            head_len=11,
        )
    ax.text(
        c1[0],
        cy - 190,
        r"$\dot{M}_\mathrm{acc},\; T_\mathrm{amb}(t)$",
        fontsize=11.6,
        fontweight="semibold",
        color=pal["lagoon"]["text"],
        ha="center",
        va="center",
    )
    ax.text(
        c1[0],
        cy - 89,
        "Porous Lid",
        fontsize=10.0,
        fontweight="semibold",
        color=pal["signal"]["text"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c1[0],
        cy,
        "Compacting\nRock + Ice",
        fontsize=10.8,
        fontweight="semibold",
        color=t["ink"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c1[0],
        cy + 174,
        r"Growing $R(t)$ & telescoping box",
        fontsize=10.8,
        color=t["muted"],
        ha="center",
        va="center",
    )

    # --- Epoch II: Ice Melting, Darcy Hydrothermal Convection & Hydration/Dehydration ---
    c2 = (cxs[1], cy)
    r_surf, r_hyd, r_deh = 147.0, 112.0, 59.0
    ax.add_patch(
        Circle(
            c2,
            r_surf,
            facecolor=pal["signal"]["tint"],
            edgecolor=t["ink"],
            lw=2.1,
            zorder=2,
        )
    )
    ax.add_patch(
        Circle(
            c2,
            r_hyd,
            facecolor=pal["fern"]["tint"],
            edgecolor=pal["fern"]["accent"],
            lw=1.7,
            zorder=3,
        )
    )
    ax.add_patch(
        Circle(
            c2,
            r_deh,
            facecolor=pal["ochre"]["tint"],
            edgecolor=pal["ochre"]["accent"],
            lw=1.7,
            zorder=4,
        )
    )
    ax.text(
        c2[0],
        cy + 126,
        "273 K Ice Lid",
        fontsize=9.6,
        fontweight="semibold",
        color=pal["signal"]["text"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c2[0],
        cy + 78,
        "Serpentinization",
        fontsize=9.6,
        fontweight="semibold",
        color=pal["fern"]["text"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c2[0],
        cy,
        "Dehydration",
        fontsize=9.8,
        fontweight="semibold",
        color=pal["ochre"]["text"],
        ha="center",
        va="center",
        zorder=6,
    )
    # Radially symmetric outward buoyant Darcy plumes across all 4 quadrants
    for ang in (32, 148, 225, 315):
        x1, y1 = p_polar(*c2, r_deh + 6, ang)
        x2, y2 = p_polar(*c2, r_hyd - 6, ang)
        draw_arrow(ax, x1, y1, x2, y2, pal["fern"]["solid"], lw=2.0, scale=10.0)
    for side in (-1.0, 1.0):
        xc_sw = c2[0] + side * 85.0
        draw_arrow(
            ax,
            xc_sw - 9.0,
            cy + 9.0,
            xc_sw + 9.0,
            cy - 9.0,
            pal["fern"]["solid"],
            lw=1.7,
            rad=0.75,
            scale=8.5,
        )
        draw_arrow(
            ax,
            xc_sw + 9.0,
            cy - 9.0,
            xc_sw - 9.0,
            cy + 9.0,
            pal["fern"]["solid"],
            lw=1.7,
            rad=0.75,
            scale=8.5,
        )
    # Cold surface pore-fluid venting arrow at top
    x1, y1 = p_polar(*c2, r_hyd + 2, 270)
    x2, y2 = p_polar(*c2, r_surf + 22, 270)
    draw_block_arrow(
        ax,
        x1,
        y1,
        x2,
        y2,
        pal["fern"]["mid"],
        pal["fern"]["solid"],
        width=8.5,
        head_width=17.5,
        head_len=10.5,
    )
    ax.text(
        c2[0],
        cy - 190,
        r"Darcy $\mathbf{q}_\mathrm{D}$ & venting $S_\mathrm{vent}$",
        fontsize=11.4,
        fontweight="semibold",
        color=pal["fern"]["text"],
        ha="center",
        va="center",
    )
    ax.text(
        c2[0],
        cy + 174,
        r"$^{26}\mathrm{Al},\,^{60}\mathrm{Fe}$ heating + C, N, H pyrolysis",
        fontsize=10.8,
        color=t["muted"],
        ha="center",
        va="center",
    )

    # --- Epoch III: Silicate Melting, Magma Ocean, Core Formation & Atmosphere ---
    c3 = (cxs[2], cy)
    r_atm, r_lid, r_mo, r_core = 152.0, 136.0, 114.0, 55.0
    ax.add_patch(
        Circle(
            c3,
            r_atm,
            facecolor=pal["iris"]["tint"],
            edgecolor=pal["iris"]["accent"],
            lw=1.6,
            ls="--",
            zorder=1,
        )
    )
    ax.add_patch(
        Circle(c3, r_lid, facecolor=t["sub"], edgecolor=t["ink"], lw=2.1, zorder=2)
    )
    ax.add_patch(
        Circle(
            c3,
            r_mo,
            facecolor=pal["magma"]["mid"],
            edgecolor=pal["magma"]["accent"],
            lw=1.7,
            zorder=3,
        )
    )
    ax.add_patch(
        Circle(
            c3, r_core, facecolor=t["core_fill"], edgecolor=t["ink"], lw=2.1, zorder=4
        )
    )
    ax.text(
        c3[0],
        cy,
        "Fe-Ni-S\nCore",
        fontsize=11.0,
        fontweight="bold",
        color=t["core_text"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c3[0],
        cy - 78,
        "Magma Ocean",
        fontsize=10.4,
        fontweight="bold",
        color=pal["magma"]["on_mid"],
        ha="center",
        va="center",
        zorder=6,
    )
    # Radially symmetric inward metal segregation arrows + descending Fe-Ni-S droplets
    drop_edge = t["ink"] if mode == "light" else t["bg"]
    for ang in (42, 138, 212, 328):
        x1, y1 = p_polar(*c3, r_mo - 8, ang)
        x2, y2 = p_polar(*c3, r_core + 6, ang)
        draw_arrow(ax, x1, y1, x2, y2, pal["garnet"]["solid"], lw=2.0, scale=10.0)
    for rr, ang in ((82.0, 74.0), (91.0, 92.0), (80.0, 108.0)):
        px, py = p_polar(*c3, rr, ang)
        ax.add_patch(
            Circle(
                (px, py),
                4.5,
                facecolor=t["core_fill"],
                edgecolor=drop_edge,
                lw=1.3,
                zorder=6,
            )
        )
    # Exsolved volatile gas bubbles inside the upper magma ocean feeding outgassing
    for rr, ang in ((102.0, 251.0), (102.0, 289.0)):
        px, py = p_polar(*c3, rr, ang)
        ax.add_patch(
            Circle(
                (px, py),
                3.8,
                facecolor=t["bg"],
                edgecolor=pal["iris"]["solid"],
                lw=1.4,
                zorder=6,
            )
        )
    # Turbulent magma-ocean closed circulation swirls on left/right flanks
    for side in (-1.0, 1.0):
        xc_sw = c3[0] + side * 85.0
        draw_arrow(
            ax,
            xc_sw - 9.0,
            cy + 9.0,
            xc_sw + 9.0,
            cy - 9.0,
            pal["magma"]["solid"],
            lw=1.7,
            rad=0.75,
            scale=8.5,
        )
        draw_arrow(
            ax,
            xc_sw + 9.0,
            cy - 9.0,
            xc_sw - 9.0,
            cy + 9.0,
            pal["magma"]["solid"],
            lw=1.7,
            rad=0.75,
            scale=8.5,
        )
    # Outgassing, radiative cooling & atmospheric escape arrow at top
    x1, y1 = p_polar(*c3, r_mo + 2, 270)
    x2, y2 = p_polar(*c3, r_atm + 14, 270)
    draw_block_arrow(
        ax,
        x1,
        y1,
        x2,
        y2,
        pal["iris"]["mid"],
        pal["iris"]["solid"],
        width=8.5,
        head_width=17.5,
        head_len=10.5,
    )
    ax.text(
        c3[0],
        cy - 190,
        r"1-D Guillot $T(\tau_\mathrm{IR})$, $F_\mathrm{rad}$ & escape",
        fontsize=11.2,
        fontweight="semibold",
        color=pal["iris"]["text"],
        ha="center",
        va="center",
    )
    ax.text(
        c3[0],
        cy + 174,
        r"$\mathbf{J}_\mathrm{Fe}$, partitioning $D_i$, $F_\mathrm{m}>\phi_\mathrm{crit}$",
        fontsize=10.8,
        color=t["muted"],
        ha="center",
        va="center",
    )

    # --- Epoch IV: Secular Cooling & Preserved Relict Architecture ---
    # Core radius r = 55 and solidified mantle r = 114 match Epoch III core and magma ocean,
    # with unmelted altered/porous outer shells preserved outside r = 114.
    c4 = (cxs[3], cy)
    ax.add_patch(
        Circle(
            c4,
            145.0,
            facecolor=pal["signal"]["tint"],
            edgecolor=t["ink"],
            lw=2.1,
            zorder=2,
        )
    )
    ax.add_patch(
        Circle(
            c4,
            114.0,
            facecolor=pal["ochre"]["wash"],
            edgecolor=pal["ink"]["accent"],
            lw=1.6,
            zorder=4,
        )
    )
    ax.add_patch(
        Circle(c4, 55.0, facecolor=t["core_fill"], edgecolor=t["ink"], lw=2.1, zorder=5)
    )
    ax.text(
        c4[0],
        cy,
        "Solid\nCore",
        fontsize=10.6,
        fontweight="bold",
        color=t["core_text"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c4[0],
        cy - 82,
        "Dry Mantle",
        fontsize=9.8,
        fontweight="semibold",
        color=t["ink"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c4[0],
        cy - 127,
        "Porous Lid",
        fontsize=9.5,
        fontweight="semibold",
        color=pal["signal"]["text"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c4[0],
        cy + 127,
        "Relict Crust",
        fontsize=9.5,
        fontweight="semibold",
        color=pal["signal"]["text"],
        ha="center",
        va="center",
        zorder=6,
    )
    ax.text(
        c4[0],
        cy - 190,
        "Conductive Secular Cooling",
        fontsize=11.4,
        fontweight="semibold",
        color=t["ink"],
        ha="center",
        va="center",
    )
    ax.text(
        c4[0],
        cy + 174,
        "Chondrite / achondrite / iron parent body",
        fontsize=10.8,
        color=t["muted"],
        ha="center",
        va="center",
    )

    # Bottom 4 summary cards aligned 1-to-1 under each circle (y = 502 .. 734)
    cards = [
        (
            pal["signal"],
            "Accretion & Porosity Physics",
            [
                r"Pebble & impact mass growth $\dot{M}_\mathrm{acc}$",
                r"Snowline H, C, N, S, P, O ices & rock",
                r"Poroelastic or hot-sintered $\phi(r)$",
                r"Constant-$\Delta x$ box doubling ($2\times L_\mathrm{box}$)",
            ],
        ),
        (
            pal["fern"],
            "Hydrothermal & Reaction Physics",
            [
                r"$273\;\mathrm{K}$ pore-ice fusion enthalpy $Q_\mathrm{ice}$",
                r"Buoyant Darcy flow $\mathbf{q}_\mathrm{D}$ & hydrofracture",
                r"$\mathrm{W_{sil}} \rightleftharpoons \mathrm{D_{sil}} + \mathrm{H_2O}$ at $T_\mathrm{dehyd}(P_\mathrm{f})$",
                r"Rayleigh-Darcy $k_\mathrm{eff}$ & cold venting",
            ],
        ),
        (
            pal["magma"],
            "Melting, Core & Outgassing Physics",
            [
                r"Fe-Ni-S percolation & droplet rain-out",
                r"H, C, N, S metal partitioning $D_i^{\mathrm{met/sil}}$",
                r"Magma ocean ($F_\mathrm{m}>\phi_\mathrm{crit}$) & turbulent $k_\mathrm{eff}$",
                r"$\Delta\mathrm{IW}$/graphite, Guillot $T(\tau_\mathrm{IR})$ & escape",
            ],
        ),
        (
            pal["garnet"],
            "Preserved Observables & Diagnostics",
            [
                r"Porous or altered chondritic outer lid",
                r"Core radius $R_\mathrm{core}$ & light elements",
                r"Mantle $\Delta\mathrm{IW}$ & retained H, C, N, S",
                r"Troilite, schreibersite & cohenite",
            ],
        ),
    ]

    cw, ch, y_card = 370.0, 232.0, 502.0
    for cx, (col, title, bullets) in zip(cxs, cards, strict=True):
        x0 = cx - cw / 2
        draw_box(
            ax,
            x0,
            y_card,
            cw,
            ch,
            col["wash"],
            col["accent"],
            lw=2.1,
            radius=14,
            zorder=3,
        )
        ax.text(
            cx,
            y_card + 28,
            title,
            fontsize=11.1,
            fontweight="bold",
            color=col["text"],
            ha="center",
            va="center",
            zorder=5,
        )
        ax.plot(
            [x0 + 18, x0 + cw - 18],
            [y_card + 47, y_card + 47],
            color=mix(t["bg"], col["accent"], 0.35),
            lw=1.1,
            label="card_divider",
            zorder=4,
        )
        for j, line_txt in enumerate(bullets):
            yy = y_card + 76 + j * 41
            dot = Circle(
                (x0 + 16, yy),
                3.1,
                facecolor=col["accent"],
                edgecolor="none",
                zorder=5,
            )
            dot._skip_edge_check = True
            ax.add_patch(dot)
            ax.text(
                x0 + 27,
                yy,
                line_txt,
                fontsize=10.5,
                color=t["text"],
                ha="left",
                va="center",
                zorder=5,
            )

    return serialize_verified_svg(
        fig,
        ax,
        f"erebus_planetesimal_stages_{mode}.svg",
        t,
        check_collisions=check_collisions,
    )


def generate_all(
    outdir: Path = DEFAULT_OUTDIR,
    fig_choice: str = "all",
    mode_choice: str = "all",
    fonttype: str = "path",
    check_collisions: bool = True,
) -> int:
    """Generate selected light and dark architecture SVG assets atomically.

    Parameters
    ----------
    outdir : pathlib.Path, optional
        Output directory for generated SVG files.
    fig_choice : {"1", "2", "all"}, optional
        Which figure(s) to render, by default ``"all"``.
    mode_choice : {"light", "dark", "all"}, optional
        Which theme variant(s) to render, by default ``"all"``.
    fonttype : {"path", "none"}, optional
        Matplotlib ``svg.fonttype`` setting, by default ``"path"``.
    check_collisions : bool, optional
        Run automated collision and contrast verification before writing SVGs.

    Returns
    -------
    int
        Process exit status (0 if all figures pass and write cleanly, 1 on collision).

    Raises
    ------
    ValueError
        If ``fig_choice``, ``mode_choice``, or ``fonttype`` is invalid.
    """
    if fig_choice not in ("1", "2", "all"):
        msg = f"Invalid fig_choice {fig_choice!r}; expected '1', '2', or 'all'"
        raise ValueError(msg)
    if mode_choice not in ("light", "dark", "all"):
        msg = f"Invalid mode_choice {mode_choice!r}; expected 'light', 'dark', or 'all'"
        raise ValueError(msg)
    if fonttype not in ("path", "none"):
        msg = f"Invalid fonttype {fonttype!r}; expected 'path' or 'none'"
        raise ValueError(msg)

    modes = ("light", "dark") if mode_choice == "all" else (mode_choice,)
    cols: list[tuple[str, str, str]] = []
    pending_writes: list[tuple[Path, bytes]] = []

    for mode in modes:
        if fig_choice in ("1", "all"):
            svg_bytes, c1 = build_execution_pipeline(
                mode=mode,
                fonttype=fonttype,
                check_collisions=check_collisions,
            )
            cols += c1
            if svg_bytes is not None:
                pending_writes.append(
                    (outdir / f"erebus_execution_pipeline_{mode}.svg", svg_bytes)
                )
        if fig_choice in ("2", "all"):
            svg_bytes, c2 = build_planetesimal_stages(
                mode=mode,
                fonttype=fonttype,
                check_collisions=check_collisions,
            )
            cols += c2
            if svg_bytes is not None:
                pending_writes.append(
                    (outdir / f"erebus_planetesimal_stages_{mode}.svg", svg_bytes)
                )

    if cols:
        print(
            f"\nDetected {len(cols)} figure issue(s); aborted before writing any SVG files.",
            file=sys.stderr,
        )
        return 1

    outdir.mkdir(parents=True, exist_ok=True)
    for out_path, payload in pending_writes:
        out_path.write_bytes(payload)
    return 0


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments for architecture figure generation.

    Parameters
    ----------
    argv : list of str or None, optional
        Argument vector (uses ``sys.argv[1:]`` when ``None``).

    Returns
    -------
    argparse.Namespace
        Parsed CLI options.
    """
    parser = argparse.ArgumentParser(
        description="Generate paired light and dark vector architecture figures for Erebus.jl."
    )
    parser.add_argument(
        "--fig",
        choices=("1", "2", "all"),
        default="all",
        help="Figure to generate: 1 (execution pipeline), 2 (planetesimal timeline), or all.",
    )
    parser.add_argument(
        "--mode",
        choices=("light", "dark", "all"),
        default="all",
        help="Theme variant to generate: light, dark, or all.",
    )
    parser.add_argument(
        "--fonttype",
        choices=("path", "none"),
        default="path",
        help="Matplotlib svg.fonttype ('path' embeds portable glyph paths).",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=DEFAULT_OUTDIR,
        help="Output directory for generated SVG files.",
    )
    parser.add_argument(
        "--no-collision-check",
        action="store_true",
        help="Disable automated line/arrow/patch-border/contrast checks.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for architecture figure generation.

    Parameters
    ----------
    argv : list of str or None, optional
        Command-line arguments.

    Returns
    -------
    int
        Exit status code.
    """
    args = parse_args(argv)
    return generate_all(
        outdir=args.outdir,
        fig_choice=args.fig,
        mode_choice=args.mode,
        fonttype=args.fonttype,
        check_collisions=not args.no_collision_check,
    )


if __name__ == "__main__":
    raise SystemExit(main())
