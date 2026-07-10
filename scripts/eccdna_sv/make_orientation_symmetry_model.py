#!/usr/bin/env python3
"""Draw a mechanism cartoon that separates orientation symmetry from a polarized repair model."""

from __future__ import annotations

import html
import math
from pathlib import Path


OUTS = [
    Path("reports/panels/figure_orientation_symmetry_vs_repair_model.svg"),
    Path("reports/panels/figure_circle_templated_repair_model.svg"),
]

INK = "#16212a"
MUTED = "#596864"
LINE = "#cfd8d3"
GRID = "#edf2ef"
SOFT = "#f6f9f8"
GENOME = "#98a7a2"
A_COL = "#208f87"
B_COL = "#b28a3f"
MH = "#c94f44"
WARN = "#d87a3d"


def esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def text(
    out: list[str],
    x: float,
    y: float,
    value: object,
    *,
    size: int = 16,
    fill: str = INK,
    weight: int = 400,
    anchor: str = "start",
) -> None:
    out.append(
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
        f'style="font-family:Arial, Helvetica, sans-serif;font-size:{size}px;'
        f'font-weight:{weight};fill:{fill};letter-spacing:0px;">{esc(value)}</text>'
    )


def rect(
    out: list[str],
    x: float,
    y: float,
    w: float,
    h: float,
    *,
    fill: str,
    stroke: str = "none",
    sw: float = 0,
    rx: float = 0,
    opacity: float = 1,
) -> None:
    out.append(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" '
        f'rx="{rx:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}" opacity="{opacity:.3f}"/>'
    )


def line(
    out: list[str],
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    *,
    stroke: str = LINE,
    sw: float = 2,
    arrow: bool = False,
    marker_id: str = "arrowInk",
    dash: str | None = None,
) -> None:
    marker = f' marker-end="url(#{marker_id})"' if arrow else ""
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(
        f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{stroke}" stroke-width="{sw:.1f}" stroke-linecap="round"{marker}{dash_attr}/>'
    )


def path(
    out: list[str],
    d: str,
    *,
    stroke: str = LINE,
    sw: float = 2,
    fill: str = "none",
    arrow: bool = False,
    marker_id: str = "arrowInk",
    dash: str | None = None,
) -> None:
    marker = f' marker-end="url(#{marker_id})"' if arrow else ""
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(
        f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}" '
        f'stroke-linecap="round" stroke-linejoin="round"{marker}{dash_attr}/>'
    )


def polar(cx: float, cy: float, r: float, angle: float) -> tuple[float, float]:
    radians = math.radians(angle)
    return cx + r * math.cos(radians), cy + r * math.sin(radians)


def arc(
    out: list[str],
    cx: float,
    cy: float,
    r: float,
    start: float,
    end: float,
    color: str,
    *,
    sw: float = 16,
    arrow: bool = False,
    marker_id: str = "arrowInk",
) -> None:
    x1, y1 = polar(cx, cy, r, start)
    x2, y2 = polar(cx, cy, r, end)
    large = 1 if abs(end - start) > 180 else 0
    sweep = 1 if end > start else 0
    path(
        out,
        f"M {x1:.1f} {y1:.1f} A {r:.1f} {r:.1f} 0 {large} {sweep} {x2:.1f} {y2:.1f}",
        stroke=color,
        sw=sw,
        arrow=arrow,
        marker_id=marker_id,
    )


def block(
    out: list[str],
    x: float,
    y: float,
    w: float,
    h: float,
    label: str,
    color: str,
    *,
    direction: str = "right",
    outline: str = "none",
) -> None:
    rect(out, x, y, w, h, fill=color, stroke=outline, sw=1.4 if outline != "none" else 0, rx=6)
    text(out, x + w / 2, y + h / 2 + 8, label, size=23, fill="#ffffff", weight=800, anchor="middle")
    if direction == "right":
        line(out, x + 20, y + h / 2, x + w - 31, y + h / 2, stroke="#ffffff", sw=2.4)
        out.append(
            f'<polygon points="{x + w - 30:.1f},{y + h / 2 - 8:.1f} {x + w - 12:.1f},{y + h / 2:.1f} {x + w - 30:.1f},{y + h / 2 + 8:.1f}" fill="#ffffff"/>'
        )
    else:
        line(out, x + w - 20, y + h / 2, x + 31, y + h / 2, stroke="#ffffff", sw=2.4)
        out.append(
            f'<polygon points="{x + 30:.1f},{y + h / 2 - 8:.1f} {x + 12:.1f},{y + h / 2:.1f} {x + 30:.1f},{y + h / 2 + 8:.1f}" fill="#ffffff"/>'
        )


def panel_label(out: list[str], x: float, y: float, title: str, subtitle: str) -> None:
    text(out, x, y, title, size=24, weight=800)
    text(out, x, y + 31, subtitle, size=16, fill=MUTED)


def dsb(out: list[str], x: float, y: float, w: float = 250) -> None:
    line(out, x, y, x + w * 0.43, y, stroke=GENOME, sw=7)
    line(out, x + w * 0.57, y, x + w, y, stroke=GENOME, sw=7)
    line(out, x + w * 0.43, y, x + w * 0.49, y + 22, stroke=GENOME, sw=4)
    line(out, x + w * 0.57, y, x + w * 0.51, y - 22, stroke=GENOME, sw=4)


def outcome(
    out: list[str],
    x: float,
    y: float,
    *,
    flipped: bool,
    label: str,
    percent: str,
    color: str,
) -> None:
    rect(out, x, y, 575, 130, fill="#ffffff", stroke=LINE, sw=1.2, rx=8)
    text(out, x + 24, y + 35, label, size=19, weight=800, fill=color)
    line(out, x + 28, y + 80, x + 151, y + 80, stroke=GENOME, sw=7)
    rect(out, x + 151, y + 69, 18, 22, fill=MH, rx=4)
    if flipped:
        block(out, x + 169, y + 52, 96, 56, "A", A_COL, direction="left")
        block(out, x + 279, y + 52, 96, 56, "B", B_COL, direction="left")
        insert_note = "opposite source orientation"
    else:
        block(out, x + 169, y + 52, 96, 56, "B", B_COL)
        block(out, x + 279, y + 52, 96, 56, "A", A_COL)
        insert_note = "same source orientation"
    rect(out, x + 375, y + 69, 18, 22, fill=MH, rx=4)
    line(out, x + 393, y + 80, x + 535, y + 80, stroke=GENOME, sw=7)
    text(out, x + 421, y + 35, percent, size=20, weight=800, fill=color)
    text(out, x + 169, y + 119, insert_note, size=14, fill=MUTED)


def draw_source_and_circle(out: list[str], x: float, y: float, *, junction_label_y_offset: float = 34) -> None:
    line(out, x, y + 66, x + 360, y + 66, stroke=GENOME, sw=6)
    block(out, x + 86, y + 34, 100, 62, "A", A_COL)
    block(out, x + 206, y + 34, 100, 62, "B", B_COL)
    text(out, x + 86, y + 123, "reference source order: A then B", size=14, fill=MUTED)

    cx, cy, r = x + 525, y + 66, 74
    out.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="{GRID}" stroke-width="20"/>')
    arc(out, cx, cy, r, 205, 18, A_COL, sw=20)
    arc(out, cx, cy, r, 22, 198, B_COL, sw=20)
    rect(out, cx - 14, cy + r - 9, 28, 18, fill=MH, rx=4)
    text(out, cx, cy + r + junction_label_y_offset, "B|A circle junction", size=13, fill=MH, weight=800, anchor="middle")
    path(out, f"M {x + 334:.1f} {y + 46:.1f} C {x + 390:.1f} {y - 10:.1f}, {x + 452:.1f} {y - 9:.1f}, {x + 486:.1f} {y + 25:.1f}", stroke=LINE, sw=3, arrow=True, marker_id="arrowLine")


def draw() -> None:
    width, height = 1800, 1040
    out: list[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        "<defs>",
        '<marker id="arrowInk" markerWidth="8" markerHeight="8" refX="7" refY="3" orient="auto" markerUnits="strokeWidth">',
        f'<path d="M0,0 L9,3 L0,6 Z" fill="{INK}"/>',
        "</marker>",
        '<marker id="arrowTeal" markerWidth="8" markerHeight="8" refX="7" refY="3" orient="auto" markerUnits="strokeWidth">',
        f'<path d="M0,0 L9,3 L0,6 Z" fill="{A_COL}"/>',
        "</marker>",
        '<marker id="arrowLine" markerWidth="8" markerHeight="8" refX="7" refY="3" orient="auto" markerUnits="strokeWidth">',
        f'<path d="M0,0 L9,3 L0,6 Z" fill="{LINE}"/>',
        "</marker>",
        "</defs>",
    ]
    rect(out, 0, 0, width, height, fill="#ffffff")

    text(out, 64, 62, "Why the orientation bias is mechanistically surprising", size=31, weight=800)
    text(
        out,
        66,
        99,
        "A free linearized eccDNA inserted at an unrelated DSB should be orientation-symmetric. The data require a symmetry-breaking step.",
        size=17,
        fill=MUTED,
    )

    # Main panels.
    rect(out, 58, 132, 812, 716, fill=SOFT, stroke=LINE, sw=1.2, rx=8)
    rect(out, 930, 132, 812, 716, fill=SOFT, stroke=LINE, sw=1.2, rx=8)
    panel_label(
        out,
        90,
        181,
        "Null model: free donor + independent DSB",
        "The new break has no memory of the source-strand direction.",
    )
    panel_label(
        out,
        962,
        181,
        "Symmetry-breaking model: end-primed copying",
        "A resected genomic end chooses one circle strand and one copy direction.",
    )

    # Left null model.
    draw_source_and_circle(out, 112, 238)
    dsb(out, 174, 458, 278)
    text(out, 182, 419, "recipient DSB", size=15, fill=MUTED)
    line(out, 552, 458, 746, 458, stroke=LINE, sw=3, arrow=True, marker_id="arrowLine")
    text(out, 579, 424, "random ligation", size=15, fill=MUTED)
    outcome(out, 144, 540, flipped=False, label="Outcome 1", percent="~50%", color=A_COL)
    outcome(out, 144, 686, flipped=True, label="Outcome 2", percent="~50%", color=WARN)
    text(out, 128, 838, "Prediction: same and opposite source orientation should be roughly balanced.", size=16, fill=INK, weight=800)

    # Right polarized model.
    draw_source_and_circle(out, 984, 238, junction_label_y_offset=52)
    dsb(out, 1052, 450, 278)
    rect(out, 1168, 441, 28, 18, fill=MH, rx=4)
    path(out, "M 1183 450 C 1250 520, 1366 506, 1498 386", stroke=MH, sw=3.2, dash="7 6")
    text(out, 1208, 527, "terminal microhomology", size=15, fill=MH, weight=800)
    arc(out, 1509, 304, 110, 56, 222, A_COL, sw=5, arrow=True, marker_id="arrowTeal")
    text(out, 1348, 229, "3' end primes", size=16, fill=A_COL, weight=800)
    text(out, 1348, 253, "directional copying", size=16, fill=A_COL, weight=800)

    rect(out, 1032, 552, 632, 151, fill="#ffffff", stroke=LINE, sw=1.2, rx=8)
    text(out, 1060, 591, "Product enriched by this model", size=20, weight=800)
    line(out, 1062, 644, 1185, 644, stroke=GENOME, sw=7)
    rect(out, 1185, 633, 18, 22, fill=MH, rx=4)
    block(out, 1203, 616, 102, 56, "B", B_COL)
    block(out, 1319, 616, 102, 56, "A", A_COL)
    rect(out, 1421, 633, 18, 22, fill=MH, rx=4)
    line(out, 1439, 644, 1600, 644, stroke=GENOME, sw=7)
    text(out, 1203, 693, "BA circular permutation, same source orientation", size=15, fill=MUTED)

    rect(out, 1032, 724, 632, 87, fill="#ffffff", stroke=LINE, sw=1.2, rx=8)
    text(out, 1060, 760, "Observed in same-chromosome AB->BA set", size=19, weight=800)
    text(out, 1060, 794, "79/80 same orientation; Fisher p=8.3e-08 vs controls", size=18, fill=A_COL, weight=800)

    # Bottom conclusion.
    rect(out, 58, 884, 1684, 100, fill="#ffffff", stroke=LINE, sw=1.2, rx=8)
    text(out, 88, 923, "Take-home:", size=21, weight=800)
    text(
        out,
        230,
        923,
        "Your objection is the point: a new DSB alone should not preserve orientation.",
        size=18,
        fill=INK,
        weight=800,
    )
    text(
        out,
        218,
        956,
        "So the same-orientation excess argues against simple random reintegration and for a polarized repair/copying or annealing process.",
        size=17,
        fill=MUTED,
    )

    out.append("</svg>")

    svg = "\n".join(out) + "\n"
    for out_path in OUTS:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(svg, encoding="utf-8")
        print(f"wrote={out_path}")


if __name__ == "__main__":
    draw()
