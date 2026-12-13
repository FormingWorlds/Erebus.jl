#!/usr/bin/env python3
"""Generate vector SVG logos, horizontal lockups, and favicon for Erebus.jl.

Writes the light, dark, and monochrome emblems, light and dark horizontal
wordmark lockups (with ``EREBUS`` converted to pure SVG paths from the bundled
``Geist-SemiBold.woff2`` font), and multi-resolution ``favicon.ico`` directly
into ``docs/src/assets/``.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.ttLib import TTFont
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = REPO_ROOT / "docs" / "src" / "assets"
FONT_PATH = ASSETS_DIR / "fwl-fonts" / "Geist-SemiBold.woff2"

# Master 512x512 faceted planetesimal geometry: (plate_id, palette_role, vertices).
PLATES: list[tuple[str, str, list[tuple[float, float]]]] = [
    (
        "ice_far_left",
        "ice_mid",
        [(168.5, 53.0), (185.0, 134.5), (134.0, 172.0), (53.5, 165.5), (100.5, 95.5)],
    ),
    (
        "ice_inner_left",
        "ice_light",
        [
            (253.5, 31.5),
            (291.0, 38.5),
            (264.5, 89.0),
            (267.0, 124.0),
            (232.5, 184.5),
            (196.0, 132.0),
            (176.5, 48.5),
        ],
    ),
    (
        "ice_inner_right",
        "ice_light",
        [
            (343.0, 51.0),
            (409.5, 95.0),
            (364.5, 131.5),
            (355.5, 166.5),
            (308.0, 204.5),
            (307.5, 156.0),
            (321.5, 133.0),
            (316.0, 91.0),
        ],
    ),
    (
        "ice_far_right",
        "ice_mid",
        [
            (364.5, 167.5),
            (372.5, 136.5),
            (416.0, 102.0),
            (460.0, 167.5),
            (402.0, 196.5),
        ],
    ),
    (
        "mantle_upper_left",
        "green_mid",
        [(227.5, 194.5), (196.5, 211.5), (144.0, 175.0), (191.0, 141.5)],
    ),
    (
        "mantle_mid_left_outer",
        "green_bright_mid",
        [(49.0, 175.0), (127.0, 180.0), (97.5, 280.5), (49.5, 334.5), (31.5, 256.0)],
    ),
    (
        "mantle_mid_left_inner",
        "green_mid",
        [(191.5, 219.0), (175.0, 266.0), (107.5, 280.0), (137.5, 183.5)],
    ),
    (
        "mantle_lower_left_outer",
        "green_bright_mid",
        [(52.5, 346.5), (98.0, 295.0), (145.0, 371.0), (163.0, 457.5), (96.5, 412.5)],
    ),
    (
        "mantle_lower_left_inner",
        "green_highlight",
        [
            (178.0, 275.0),
            (200.5, 320.5),
            (251.5, 342.0),
            (251.5, 403.5),
            (155.0, 369.0),
            (107.0, 289.5),
        ],
    ),
    (
        "mantle_bottom_keystone",
        "green_deep",
        [
            (176.0, 463.5),
            (156.5, 380.5),
            (256.0, 415.0),
            (356.5, 379.0),
            (338.0, 462.5),
            (256.0, 480.5),
        ],
    ),
    (
        "mantle_lower_right_inner",
        "green_highlight",
        [(307.0, 322.5), (355.5, 367.5), (260.5, 404.0), (260.5, 342.0)],
    ),
    (
        "mantle_lower_right_outer",
        "green_bright_mid",
        [
            (419.5, 295.0),
            (460.0, 345.5),
            (415.5, 413.0),
            (350.0, 457.5),
            (368.0, 372.0),
        ],
    ),
    (
        "mantle_mid_right_inner",
        "green_mid",
        [
            (319.5, 215.5),
            (360.5, 175.5),
            (396.0, 205.0),
            (413.5, 284.0),
            (363.0, 361.0),
            (316.0, 315.5),
            (337.5, 269.0),
        ],
    ),
    (
        "mantle_mid_right_outer",
        "green_deep",
        [
            (406.0, 206.0),
            (462.5, 176.5),
            (480.5, 253.5),
            (463.5, 334.5),
            (423.5, 284.0),
        ],
    ),
    (
        "core_ember",
        "ember",
        [
            (255.0, 332.0),
            (209.5, 312.5),
            (187.0, 265.5),
            (202.0, 222.5),
            (239.5, 200.0),
            (303.5, 76.5),
            (294.0, 212.0),
            (310.0, 221.5),
            (326.0, 267.5),
            (302.5, 313.5),
        ],
    ),
    (
        "core_gold",
        "gold",
        [
            (255.0, 297.5),
            (225.5, 279.5),
            (220.5, 245.5),
            (248.5, 225.5),
            (286.5, 135.0),
            (273.0, 234.0),
            (293.5, 265.5),
            (283.0, 289.0),
        ],
    ),
]

# Outer silhouette used behind the favicon so browser tabs stay crisp on light and dark chrome.
FAVICON_SILHOUETTE: list[tuple[float, float]] = [
    (253.5, 31.5),
    (291.0, 38.5),
    (264.5, 89.0),
    (267.0, 124.0),
    (239.5, 198.0),
    (294.0, 206.0),
    (307.5, 156.0),
    (321.5, 133.0),
    (316.0, 91.0),
    (343.0, 51.0),
    (409.5, 95.0),
    (416.0, 102.0),
    (460.0, 167.5),
    (462.5, 176.5),
    (480.5, 253.5),
    (463.5, 334.5),
    (460.0, 345.5),
    (415.5, 413.0),
    (350.0, 457.5),
    (338.0, 462.5),
    (256.0, 480.5),
    (176.0, 463.5),
    (163.0, 457.5),
    (96.5, 412.5),
    (52.5, 346.5),
    (49.5, 334.5),
    (31.5, 256.0),
    (49.0, 175.0),
    (53.5, 165.5),
    (100.5, 95.5),
    (168.5, 53.0),
    (176.5, 48.5),
]

PALETTES: dict[str, dict[str, str | None]] = {
    "light": {
        "ice_light": "#7BD0EA",
        "ice_mid": "#3EA2C6",
        "green_highlight": "#29A86A",
        "green_bright_mid": "#1E8555",
        "green_mid": "#166643",
        "green_deep": "#0E3928",
        "ember": "#DE6029",
        "gold": "#F2B130",
        "wordmark": "#111C24",
        "backing": None,
    },
    "dark": {
        "ice_light": "#A8E0F1",
        "ice_mid": "#60BEDA",
        "green_highlight": "#33BD78",
        "green_bright_mid": "#289767",
        "green_mid": "#1E764F",
        "green_deep": "#133E2D",
        "ember": "#E56D38",
        "gold": "#F5BC42",
        "wordmark": "#F3F6F9",
        "backing": None,
    },
    "favicon": {
        "ice_light": "#9ADBF0",
        "ice_mid": "#52B4D4",
        "green_highlight": "#2FB774",
        "green_bright_mid": "#238F60",
        "green_mid": "#196E48",
        "green_deep": "#113A2A",
        "ember": "#E36630",
        "gold": "#F5B93A",
        "wordmark": "#111C24",
        "backing": "#0C1C16",
    },
    "mono": {
        "ice_light": "#111C24",
        "ice_mid": "#111C24",
        "green_highlight": "#111C24",
        "green_bright_mid": "#111C24",
        "green_mid": "#111C24",
        "green_deep": "#111C24",
        "ember": "#111C24",
        "gold": None,
        "wordmark": "#111C24",
        "backing": None,
    },
}

MONO_OPACITIES: dict[str, str] = {
    "ice_light": "0.38",
    "ice_mid": "0.55",
    "green_highlight": "0.72",
    "green_bright_mid": "0.86",
}


def format_points(points: list[tuple[float, float]]) -> str:
    """Format polygon vertices as an SVG ``points`` attribute string.

    Parameters
    ----------
    points : list of tuple of float
        Sequence of ``(x, y)`` coordinates in viewBox units.

    Returns
    -------
    str
        Space-separated ``x,y`` coordinate pairs rounded to one decimal place.
    """
    return " ".join(f"{x:.1f},{y:.1f}" for x, y in points)


def polygon_path_d(points: list[tuple[float, float]]) -> str:
    """Convert polygon vertices into a closed SVG path data string.

    Parameters
    ----------
    points : list of tuple of float
        Sequence of ``(x, y)`` coordinates in viewBox units.

    Returns
    -------
    str
        Closed ``M ... L ... Z`` SVG path command sequence.
    """
    head = f"M{points[0][0]:.1f},{points[0][1]:.1f}"
    tail = " ".join(f"L{x:.1f},{y:.1f}" for x, y in points[1:])
    return f"{head} {tail} Z"


def render_emblem_group(
    palette_name: str,
    tx: float = 0.0,
    ty: float = 0.0,
    scale: float = 1.0,
) -> str:
    """Render the planetesimal emblem polygons as an SVG ``<g>`` block.

    Parameters
    ----------
    palette_name : str
        Key in ``PALETTES`` (``"light"``, ``"dark"``, ``"favicon"``, or ``"mono"``).
    tx : float, optional
        Horizontal translation in target viewBox units.
    ty : float, optional
        Vertical translation in target viewBox units.
    scale : float, optional
        Uniform scale factor applied to the 512x512 master geometry.

    Returns
    -------
    str
        SVG group element containing all emblem shapes.
    """
    pal = PALETTES[palette_name]
    lines = [f'  <g transform="translate({tx:.2f},{ty:.2f}) scale({scale:.5f})">']
    backing = pal["backing"]
    if backing is not None:
        lines.append(
            f'    <polygon id="silhouette-backing" points="{format_points(FAVICON_SILHOUETTE)}" '
            f'fill="{backing}" stroke="{backing}" stroke-width="6" stroke-linejoin="round"/>'
        )
    if palette_name == "mono":
        ember_pts = next(pts for pid, _, pts in PLATES if pid == "core_ember")
        gold_pts = next(pts for pid, _, pts in PLATES if pid == "core_gold")
        for plate_id, role, pts in PLATES:
            if plate_id in ("core_ember", "core_gold"):
                continue
            fill = pal[role]
            opacity_attr = (
                f' fill-opacity="{MONO_OPACITIES[role]}"'
                if role in MONO_OPACITIES
                else ""
            )
            lines.append(
                f'    <polygon id="{plate_id}" points="{format_points(pts)}" '
                f'fill="{fill}"{opacity_attr}/>'
            )
        # Punch the inner core out cleanly so mono stays transparent on any background.
        cutout_d = f"{polygon_path_d(ember_pts)} {polygon_path_d(gold_pts)}"
        lines.append(
            f'    <path id="core_cutout" d="{cutout_d}" '
            f'fill="{pal["ember"]}" fill-rule="evenodd"/>'
        )
    else:
        for plate_id, role, pts in PLATES:
            fill = pal[role]
            lines.append(
                f'    <polygon id="{plate_id}" points="{format_points(pts)}" fill="{fill}"/>'
            )
    lines.append("  </g>")
    return "\n".join(lines)


def render_wordmark_paths(
    text: str,
    font_path: Path,
    target_height: float,
    tracking_em: float,
    fill: str,
) -> tuple[str, float, float]:
    """Convert wordmark characters into standalone SVG ``<path>`` elements.

    Parameters
    ----------
    text : str
        Uppercase wordmark string to outline.
    font_path : Path
        Path to a TrueType or WOFF2 font readable by ``fontTools``.
    target_height : float
        Cap height of the rendered wordmark in viewBox units.
    tracking_em : float
        Additional inter-character letter spacing in em units.
    fill : str
        Hex fill color for the letterform paths.

    Returns
    -------
    paths_svg : str
        Indented SVG ``<path>`` markup for all glyphs.
    total_width : float
        Total advance width of the outlined wordmark.
    target_height : float
        Rendered cap height.
    """
    with TTFont(str(font_path)) as font:
        cmap = font.getBestCmap()
        hmtx = font["hmtx"]
        glyph_set = font.getGlyphSet()
        upm = font["head"].unitsPerEm
        e_glyph = font["glyf"][cmap[ord("E")]]
        cap_height = float(e_glyph.yMax - e_glyph.yMin)
        scale = target_height / cap_height

        x_cursor = 0.0
        paths: list[str] = []
        for idx, ch in enumerate(text):
            glyph_name = cmap[ord(ch)]
            pen = SVGPathPen(glyph_set)
            glyph_set[glyph_name].draw(pen)
            commands = pen.getCommands()
            advance, _ = hmtx[glyph_name]
            if commands:
                paths.append(
                    f'    <path d="{commands}" '
                    f'transform="translate({x_cursor * scale:.2f},{target_height:.2f}) '
                    f'scale({scale:.6f},{-scale:.6f})" fill="{fill}"/>'
                )
            x_cursor += advance + (tracking_em * upm if idx < len(text) - 1 else 0.0)
    return "\n".join(paths), x_cursor * scale, target_height


def write_svg(
    path: Path,
    width: float,
    height: float,
    body: str,
    title: str = "Erebus.jl logo",
) -> None:
    """Write a standalone SVG file with explicit viewBox and accessibility attributes.

    Parameters
    ----------
    path : Path
        Destination SVG file path.
    width : float
        SVG width in viewBox units.
    height : float
        SVG height in viewBox units.
    body : str
        Inner SVG markup.
    title : str, optional
        Accessible SVG title and ``aria-label`` text.
    """
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width:.0f} {height:.0f}" '
        f'width="{width:.0f}" height="{height:.0f}" role="img" aria-label="{title}">\n'
        f"  <title>{title}</title>\n"
        f"{body}\n"
        f"</svg>\n"
    )
    path.write_text(svg, encoding="utf-8")


def write_favicon_ico(svg_body: str, output_ico: Path, rsvg_bin: str) -> None:
    """Rasterize the favicon emblem at 16, 32, and 48 px into a multi-size ICO.

    Parameters
    ----------
    svg_body : str
        Inner SVG markup for the 512x512 favicon emblem.
    output_ico : Path
        Destination ``.ico`` file path.
    rsvg_bin : str
        Resolved path to the ``rsvg-convert`` executable.
    """
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        fav_svg = tmp / "favicon.svg"
        write_svg(fav_svg, 512, 512, svg_body)
        png_256 = tmp / "favicon_256.png"
        subprocess.run(
            [rsvg_bin, "-w", "256", "-h", "256", str(fav_svg), "-o", str(png_256)],
            check=True,
        )
        base_img = Image.open(png_256).convert("RGBA")
        base_img.save(
            output_ico,
            format="ICO",
            sizes=[(16, 16), (32, 32), (48, 48)],
        )


def build_all_assets(output_dir: Path = ASSETS_DIR) -> None:
    """Generate all Erebus brand SVGs and ``favicon.ico`` into ``output_dir``.

    Parameters
    ----------
    output_dir : Path, optional
        Target directory, defaulting to ``docs/src/assets``.

    Raises
    ------
    RuntimeError
        If ``rsvg-convert`` is unavailable on ``PATH``.
    """
    # Verify external rasterizer before writing so partial asset drift cannot occur.
    rsvg_bin = shutil.which("rsvg-convert")
    if rsvg_bin is None:
        raise RuntimeError("rsvg-convert is required on PATH to build favicon.ico")

    output_dir.mkdir(parents=True, exist_ok=True)

    # Standalone 512x512 emblems for Documenter.jl sidebar and print.
    write_svg(output_dir / "logo.svg", 512, 512, render_emblem_group("light"))
    write_svg(output_dir / "logo-dark.svg", 512, 512, render_emblem_group("dark"))
    write_svg(output_dir / "logo-mono.svg", 512, 512, render_emblem_group("mono"))

    # Horizontal wordmark lockups for README and presentations.
    for variant, filename in (
        ("light", "erebus_lockup_light.svg"),
        ("dark", "erebus_lockup_dark.svg"),
    ):
        wordmark_fill = str(PALETTES[variant]["wordmark"])
        wm_paths, wm_w, wm_h = render_wordmark_paths(
            "EREBUS",
            FONT_PATH,
            target_height=108.0,
            tracking_em=0.075,
            fill=wordmark_fill,
        )
        emb_size = 210.0
        emb_scale = emb_size / 512.0
        pad_x = 24.0
        gap = 34.0
        total_w = round(pad_x + emb_size + gap + wm_w + pad_x)
        total_h = 240.0
        emb_y = (total_h - emb_size) / 2.0
        wm_y = (total_h - wm_h) / 2.0
        body = (
            render_emblem_group(variant, tx=pad_x, ty=emb_y, scale=emb_scale)
            + "\n"
            + f'  <g transform="translate({pad_x + emb_size + gap:.2f},{wm_y:.2f})">\n'
            + wm_paths
            + "\n  </g>"
        )
        write_svg(
            output_dir / filename,
            total_w,
            total_h,
            body,
            title="EREBUS wordmark logo",
        )

    # Multi-size favicon with dark seam backing for universal tab legibility.
    write_favicon_ico(
        render_emblem_group("favicon"),
        output_dir / "favicon.ico",
        rsvg_bin,
    )


if __name__ == "__main__":
    build_all_assets()
