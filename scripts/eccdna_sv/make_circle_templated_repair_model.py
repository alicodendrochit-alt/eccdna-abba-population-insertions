#!/usr/bin/env python3
"""Draw a mechanistic cartoon for circle-templated repair synthesis."""

from __future__ import annotations

import html
import math
from pathlib import Path


OUT = Path("reports/panels/figure_circle_templated_repair_model.svg")

INK = "#16212a"
MUTED = "#5a6764"
LINE = "#cfd8d3"
GRID = "#edf2ef"
GENOME = "#94a39e"
A_COL = "#208f87"
B_COL = "#b38a3e"
MH = "#c94f44"
SOFT = "#f5f8f7"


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
    sw: float = 18,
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


def step_label(out: list[str], n: int, x: float, y: float, label: str) -> None:
    out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="17" fill="{SOFT}" stroke="{LINE}" stroke-width="1.2"/>')
    text(out, x, y + 6, n, size=16, weight=800, anchor="middle")
    text(out, x + 28, y + 6, label, size=18, weight=800)


def block(out: list[str], x: float, y: float, w: float, h: float, label: str, color: str) -> None:
    rect(out, x, y, w, h, fill=color, rx=6)
    text(out, x + w / 2, y + h / 2 + 7, label, size=22, fill="#ffffff", weight=800, anchor="middle")
    line(out, x + 22, y + h / 2, x + w - 30, y + h / 2, stroke="#ffffff", sw=2.4)
    out.append(
        f'<polygon points="{x + w - 29:.1f},{y + h / 2 - 8:.1f} {x + w - 12:.1f},{y + h / 2:.1f} {x + w - 29:.1f},{y + h / 2 + 8:.1f}" fill="#ffffff"/>'
    )


def draw() -> None:
    width, height = 1600, 900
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

    text(out, 58, 58, "Circle-templated repair synthesis", size=30, weight=800)
    text(
        out,
        60,
        93,
        "eccDNA acts as a repair template: polymerase copies across the circle junction, producing same-orientation BA insertion.",
        size=16,
        fill=MUTED,
    )

    # Step 1: source locus.
    step_label(out, 1, 80, 160, "Source locus forms a circular template")
    line(out, 112, 235, 520, 235, stroke=GENOME, sw=6)
    block(out, 205, 202, 112, 66, "A", A_COL)
    block(out, 338, 202, 112, 66, "B", B_COL)
    text(out, 207, 292, "reference source order: A then B", size=15, fill=MUTED)
    path(out, "M 492 214 C 585 132, 712 132, 777 214", stroke=LINE, sw=3, arrow=True, marker_id="arrowLine")
    text(out, 593, 144, "circularization", size=15, fill=MUTED)

    # Step 2: circular template.
    step_label(out, 2, 955, 168, "DSB end primes on the circle")
    cx, cy, r = 820, 318, 105
    out.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="{GRID}" stroke-width="25"/>')
    arc(out, cx, cy, r, 203, 18, A_COL, sw=24)
    arc(out, cx, cy, r, 22, 198, B_COL, sw=24)
    text(out, cx - 78, cy - 64, "A", size=24, fill="#ffffff", weight=800, anchor="middle")
    text(out, cx + 83, cy + 56, "B", size=24, fill="#ffffff", weight=800, anchor="middle")
    rect(out, cx - 16, cy + r - 11, 32, 22, fill=MH, rx=5)
    text(out, cx, cy + r + 42, "B|A circle junction", size=15, fill=MH, weight=800, anchor="middle")

    # DSB end and microhomology.
    line(out, 1030, 260, 1136, 260, stroke=GENOME, sw=6)
    line(out, 1184, 260, 1290, 260, stroke=GENOME, sw=6)
    line(out, 1136, 260, 1110, 282, stroke=GENOME, sw=4)
    line(out, 1110, 282, 1006, 330, stroke=GENOME, sw=4)
    rect(out, 995, 321, 30, 18, fill=MH, rx=4)
    text(out, 1113, 304, "resected 3' end", size=15, fill=MUTED)
    path(out, "M 1008 330 C 940 385, 875 382, 833 397", stroke=MH, sw=3, dash="7 6")
    text(out, 970, 424, "microhomology annealing", size=14, fill=MUTED, anchor="middle")

    # Copying arrow around circle.
    arc(out, cx, cy, r + 42, 48, 214, A_COL, sw=5, arrow=True, marker_id="arrowTeal")
    text(out, cx - 205, cy - 80, "directional copying", size=16, fill=A_COL, weight=800)

    # Step 3: copied linear product.
    step_label(out, 3, 80, 510, "Copied product has the circular permutation")
    line(out, 120, 590, 525, 590, stroke=GENOME, sw=5, dash="8 8")
    block(out, 205, 556, 112, 66, "B", B_COL)
    block(out, 338, 556, 112, 66, "A", A_COL)
    rect(out, 184, 578, 22, 24, fill=MH, rx=4)
    rect(out, 450, 578, 22, 24, fill=MH, rx=4)
    text(out, 207, 650, "copied insert: B then A, same strand", size=15, fill=MUTED)

    # Step 4: final repaired chromosome.
    step_label(out, 4, 760, 510, "Repair fills the break with the copied insert")
    line(out, 800, 590, 975, 590, stroke=GENOME, sw=7)
    rect(out, 975, 578, 22, 24, fill=MH, rx=4)
    block(out, 997, 557, 118, 66, "B", B_COL)
    block(out, 1132, 557, 118, 66, "A", A_COL)
    rect(out, 1250, 578, 22, 24, fill=MH, rx=4)
    line(out, 1272, 590, 1480, 590, stroke=GENOME, sw=7)
    text(out, 1000, 650, "observed allele: AB->BA order with same source orientation", size=16, fill=INK, weight=800)

    # Interpretation strip.
    rect(out, 78, 738, 1435, 112, fill=SOFT, stroke=LINE, sw=1.2, rx=8)
    text(out, 108, 775, "Interpretation", size=18, weight=800)
    text(
        out,
        108,
        808,
        "The eccDNA intermediate is still central, but the inserted allele is generated by directional repair synthesis rather than random ligation of a free linear fragment.",
        size=16,
        fill=MUTED,
    )
    text(
        out,
        108,
        838,
        "This naturally explains the combination we see: circular permutation, strong same orientation, and terminal microhomology.",
        size=16,
        fill=MUTED,
    )

    out.append("</svg>")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"wrote={OUT}")


if __name__ == "__main__":
    draw()
