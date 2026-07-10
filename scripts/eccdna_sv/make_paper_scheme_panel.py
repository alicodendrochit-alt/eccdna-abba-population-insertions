#!/usr/bin/env python3
"""Draw a compact manuscript scheme for the AB->BA eccDNA-like SV screen."""

from __future__ import annotations

import csv
import gzip
import html
import math
from collections import Counter
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


WIDTH = 2400
HEIGHT = 1250
OUT_DIR = Path("reports/panels")
OUT_SVG = OUT_DIR / "figure1a_scheme_of_approach.svg"
OUT_PNG = OUT_DIR / "figure1a_scheme_of_approach.png"

ANNOTATED_VCF = Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz")
GENOTYPE_VCF = Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.vcf.gz")
INSERTIONS_TSV = Path("data/raw/pilot.insertions.tsv")
RANKED_TSV = Path("data/genomewide_sources/genomewide_source.circular_permutation_candidates.ranked.tsv")

COLORS = {
    "bg": "#f8f9f6",
    "panel": "#ffffff",
    "ink": "#16212a",
    "muted": "#5a6864",
    "line": "#d8dfda",
    "blue": "#225f78",
    "blue_light": "#dfeff4",
    "teal": "#35a89d",
    "teal_light": "#e3f2ef",
    "gold": "#e3bd4d",
    "gold_light": "#f6edcf",
    "green": "#6e9e5f",
    "green_light": "#e8f2e3",
    "purple": "#7b6ab0",
    "purple_light": "#ebe7f5",
    "rose": "#cf6b5d",
    "rose_light": "#f7e4e1",
    "gray": "#eef2ef",
    "gray_dark": "#75827d",
}


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def vcf_record_and_sample_counts(path: Path) -> tuple[int, int]:
    records = 0
    samples = 0
    if not path.exists():
        return records, samples
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                samples = max(0, len(line.rstrip("\n").split("\t")) - 9)
            elif line and not line.startswith("#"):
                records += 1
    return records, samples


def count_tsv_rows(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open(encoding="utf-8") as handle:
        return max(0, sum(1 for _ in handle) - 1)


def candidate_counts(path: Path) -> dict[str, int]:
    out = {
        "strict_rows": 0,
        "strict_unique": 0,
        "ac_rows": 0,
        "ac_unique": 0,
        "tier_a": 0,
        "tier_b": 0,
        "tier_c": 0,
        "tier_d": 0,
        "tier_f": 0,
    }
    if not path.exists():
        return out
    strict_ids = set()
    ac_ids = set()
    tiers: Counter[str] = Counter()
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            out["strict_rows"] += 1
            strict_ids.add(row.get("variant_id", ""))
            tier = row.get("review_tier", "")
            tiers[tier] += 1
            if tier in {"A", "B", "C"}:
                out["ac_rows"] += 1
                ac_ids.add(row.get("variant_id", ""))
    out["strict_unique"] = len(strict_ids)
    out["ac_unique"] = len(ac_ids)
    out["tier_a"] = tiers["A"]
    out["tier_b"] = tiers["B"]
    out["tier_c"] = tiers["C"]
    out["tier_d"] = tiers["D"]
    out["tier_f"] = tiers["F"]
    return out


def load_counts() -> dict[str, int]:
    site_records, _site_samples = vcf_record_and_sample_counts(ANNOTATED_VCF)
    genotype_records, genotype_samples = vcf_record_and_sample_counts(GENOTYPE_VCF)
    counts = candidate_counts(RANKED_TSV)
    counts["site_records"] = site_records or genotype_records
    counts["cohort_samples"] = genotype_samples
    counts["screened_alleles"] = count_tsv_rows(INSERTIONS_TSV)
    counts["lower_tiers"] = counts["strict_rows"] - counts["ac_rows"]
    return counts


def fmt(value: int) -> str:
    return f"{value:,}" if value else "n/a"


def esc(text: object) -> str:
    return html.escape(str(text), quote=True)


def svg_text(
    out: list[str],
    x: float,
    y: float,
    text: str | list[str],
    *,
    size: int,
    fill: str = COLORS["ink"],
    weight: int | str = 400,
    anchor: str = "start",
    gap: float | None = None,
    italic: bool = False,
) -> None:
    lines = [text] if isinstance(text, str) else text
    style = f"font-size:{size}px;font-weight:{weight};fill:{fill};"
    if italic:
        style += "font-style:italic;"
    out.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" style="{style}">')
    for idx, line in enumerate(lines):
        dy = 0 if idx == 0 else (gap or size * 1.25)
        out.append(f'<tspan x="{x:.1f}" dy="{dy:.1f}">{esc(line)}</tspan>')
    out.append("</text>")


def svg_round(out: list[str], x: float, y: float, w: float, h: float, *, fill: str, stroke: str = COLORS["line"], rx: float = 20, sw: float = 2) -> None:
    out.append(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx:.1f}" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>'
    )


def svg_line(out: list[str], x1: float, y1: float, x2: float, y2: float, *, color: str = COLORS["blue"], width: float = 4, arrow: bool = False) -> None:
    marker = ' marker-end="url(#arrow)"' if arrow else ""
    out.append(
        f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{color}" stroke-width="{width:.1f}" stroke-linecap="round"{marker}/>'
    )


def svg_rect(out: list[str], x: float, y: float, w: float, h: float, *, fill: str, rx: float = 8, stroke: str = "none", sw: float = 0) -> None:
    out.append(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx:.1f}" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>'
    )


def svg_circle(out: list[str], cx: float, cy: float, r: float, *, fill: str, stroke: str = "none", sw: float = 0) -> None:
    out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>')


def svg_person(out: list[str], cx: float, cy: float, scale: float, color: str) -> None:
    svg_circle(out, cx, cy - 34 * scale, 18 * scale, fill=color)
    out.append(
        f'<path d="M {cx - 25*scale:.1f} {cy - 8*scale:.1f} '
        f'Q {cx:.1f} {cy - 24*scale:.1f} {cx + 25*scale:.1f} {cy - 8*scale:.1f} '
        f'L {cx + 34*scale:.1f} {cy + 44*scale:.1f} '
        f'Q {cx + 8*scale:.1f} {cy + 56*scale:.1f} {cx:.1f} {cy + 24*scale:.1f} '
        f'Q {cx - 8*scale:.1f} {cy + 56*scale:.1f} {cx - 34*scale:.1f} {cy + 44*scale:.1f} Z" '
        f'fill="{color}"/>'
    )


def svg_people_group(out: list[str], x: float, y: float) -> None:
    svg_person(out, x + 70, y + 93, 1.05, COLORS["blue"])
    svg_person(out, x + 28, y + 110, 0.82, COLORS["teal"])
    svg_person(out, x + 113, y + 112, 0.82, COLORS["green"])
    svg_person(out, x + 153, y + 124, 0.62, COLORS["gold"])
    svg_person(out, x - 14, y + 124, 0.62, COLORS["purple"])


def svg_block(out: list[str], x: float, y: float, w: float, label: str, color: str, text_color: str = "#ffffff") -> None:
    svg_rect(out, x, y, w, 58, fill=color, rx=8)
    svg_text(out, x + w / 2, y + 39, label, size=27, weight=800, fill=text_color, anchor="middle")


def svg_arc(out: list[str], cx: float, cy: float, r: float, start: float, end: float, color: str) -> None:
    s = math.radians(start)
    e = math.radians(end)
    x1, y1 = cx + r * math.cos(s), cy + r * math.sin(s)
    x2, y2 = cx + r * math.cos(e), cy + r * math.sin(e)
    large = 1 if abs(end - start) > 180 else 0
    sweep = 1 if end > start else 0
    out.append(
        f'<path d="M{x1:.1f},{y1:.1f} A{r:.1f},{r:.1f} 0 {large} {sweep} {x2:.1f},{y2:.1f}" '
        f'fill="none" stroke="{color}" stroke-width="34" stroke-linecap="butt"/>'
    )


def svg_bullet(out: list[str], x: float, y: float, text: str, color: str, *, size: int = 18) -> None:
    svg_circle(out, x, y - 6, 5.5, fill=color)
    svg_text(out, x + 18, y, text, size=size, fill=COLORS["ink"])


def draw_top_workflow(out: list[str], counts: dict[str, int]) -> None:
    y0 = 145
    svg_round(out, 55, y0, 2290, 585, fill=COLORS["panel"], rx=24)
    svg_text(out, 82, y0 + 50, "a", size=54, weight=800)
    svg_text(out, 142, y0 + 42, "Approach", size=36, weight=800)
    svg_text(out, 142, y0 + 76, "population SV calls -> circular-permutation screen -> high-confidence A-C set", size=20, fill=COLORS["muted"])

    # Input cohort.
    x = 120
    svg_text(out, x, y0 + 140, "1000G ONT population cohort", size=29, weight=800)
    svg_text(out, x, y0 + 171, "public long-read SV callset", size=19, fill=COLORS["muted"])
    svg_people_group(out, x + 15, y0 + 205)
    svg_text(out, x + 250, y0 + 235, fmt(counts["cohort_samples"]), size=54, weight=800, fill=COLORS["blue"])
    svg_text(out, x + 252, y0 + 268, "genotyped individuals", size=20, fill=COLORS["muted"])
    svg_text(out, x + 2, y0 + 382, [f"{fmt(counts['site_records'])} biallelic SV sites", f"{fmt(counts['screened_alleles'])} sequence-resolved inserted alleles", "50-5,000 bp inserted sequence window"], size=21, fill=COLORS["ink"], gap=33)

    svg_line(out, 575, y0 + 320, 655, y0 + 320, arrow=True)

    # Align and AB->BA idea.
    x = 700
    svg_text(out, x, y0 + 140, "Genome-wide source search", size=29, weight=800)
    svg_text(out, x, y0 + 171, "inserted allele aligned to GRCh38 primary chromosomes", size=19, fill=COLORS["muted"])
    svg_round(out, x + 5, y0 + 205, 640, 250, fill="#fbfcfb", rx=18)

    # Compact AB -> circle -> BA cartoon.
    cy = y0 + 292
    svg_text(out, x + 44, y0 + 236, "source", size=17, fill=COLORS["muted"], weight=700)
    svg_block(out, x + 42, cy - 29, 92, "A", COLORS["teal"])
    svg_block(out, x + 134, cy - 29, 92, "B", COLORS["gold"], COLORS["ink"])
    svg_line(out, x + 252, cy, x + 310, cy, arrow=True, width=4)
    svg_arc(out, x + 365, cy, 42, -155, 25, COLORS["teal"])
    svg_arc(out, x + 365, cy, 42, 25, 205, COLORS["gold"])
    svg_circle(out, x + 365, cy, 24, fill="#fbfcfb")
    svg_line(out, x + 424, cy, x + 482, cy, arrow=True, width=4)
    svg_text(out, x + 502, y0 + 236, "inserted allele", size=17, fill=COLORS["muted"], weight=700)
    svg_block(out, x + 492, cy - 29, 92, "B", COLORS["gold"], COLORS["ink"])
    svg_block(out, x + 584, cy - 29, 92, "A", COLORS["teal"])
    svg_text(out, x + 300, y0 + 375, "cyclic break changes source AB to inserted BA", size=18, fill=COLORS["muted"], anchor="middle")

    svg_bullet(out, x + 48, y0 + 420, "50-bp exact seeds every 25 bp; extend to exact blocks", COLORS["blue"])
    svg_bullet(out, x + 48, y0 + 450, "both source-forward and source-reverse orientations", COLORS["blue"])
    svg_bullet(out, x + 48, y0 + 480, "blocks >=50 bp; identity >=0.95; compact source span <=5 kb", COLORS["blue"])

    svg_line(out, 1385, y0 + 320, 1465, y0 + 320, arrow=True)

    # Filtering split.
    x = 1510
    svg_text(out, x, y0 + 140, "Filtering and review tiers", size=29, weight=800)
    svg_text(out, x, y0 + 171, "start with about 1k strict AB->BA calls, then split by confidence", size=19, fill=COLORS["muted"])

    top_x = x + 105
    top_y = y0 + 215
    svg_round(out, top_x, top_y, 440, 72, fill=COLORS["blue_light"], stroke=COLORS["blue"], rx=16, sw=2.2)
    svg_text(out, top_x + 26, top_y + 31, "strict AB->BA candidates", size=20, weight=800)
    svg_text(out, top_x + 414, top_y + 50, fmt(counts["strict_rows"]), size=35, weight=800, fill=COLORS["blue"], anchor="end")

    split_y = top_y + 142
    ac_x = x + 20
    rest_x = x + 430
    svg_line(out, top_x + 220, top_y + 78, ac_x + 155, split_y - 14, color=COLORS["line"], width=4, arrow=True)
    svg_line(out, top_x + 220, top_y + 78, rest_x + 155, split_y - 14, color=COLORS["line"], width=4, arrow=True)

    svg_round(out, ac_x, split_y, 330, 78, fill=COLORS["green_light"], stroke=COLORS["green"], rx=16, sw=2)
    svg_text(out, ac_x + 24, split_y + 32, "A-C retained", size=21, weight=800)
    svg_text(out, ac_x + 306, split_y + 54, fmt(counts["ac_rows"]), size=34, weight=800, fill=COLORS["green"], anchor="end")
    svg_text(out, ac_x + 24, split_y + 66, "83 unique alleles", size=15, fill=COLORS["muted"])

    svg_round(out, rest_x, split_y, 330, 78, fill=COLORS["rose_light"], stroke=COLORS["rose"], rx=16, sw=2)
    svg_text(out, rest_x + 24, split_y + 32, "lower tiers", size=21, weight=800)
    svg_text(out, rest_x + 306, split_y + 54, fmt(counts["lower_tiers"]), size=34, weight=800, fill=COLORS["rose"], anchor="end")
    svg_text(out, rest_x + 24, split_y + 66, f"D={fmt(counts['tier_d'])}; F={fmt(counts['tier_f'])}", size=15, fill=COLORS["muted"])

    crit_y = split_y + 125
    svg_text(out, ac_x, crit_y, "A-C criteria", size=20, weight=800, fill=COLORS["green"])
    for idx, line in enumerate(
        [
            "query/source coverage >=95%; overlap <=5%",
            "low homopolymer and N context",
            "no LINE/SINE/Alu/VNTR or repeat-like ambiguity",
        ]
    ):
        svg_bullet(out, ac_x + 4, crit_y + 34 + idx * 28, line, COLORS["green"], size=17)

    svg_text(out, rest_x, crit_y, "relegated if", size=20, weight=800, fill=COLORS["rose"])
    for idx, line in enumerate(
        [
            "repeat-annotated: tier D",
            "repeat-like/source-ambiguous: tier F",
            "or lower technical context",
        ]
    ):
        svg_bullet(out, rest_x + 4, crit_y + 34 + idx * 28, line, COLORS["rose"], size=17)


def draw_order_subpanel(out: list[str]) -> None:
    y0 = 785
    svg_round(out, 55, y0, 2290, 370, fill=COLORS["panel"], rx=24)
    svg_text(out, 82, y0 + 52, "b", size=54, weight=800)
    svg_text(out, 142, y0 + 43, "Formal AB->BA call", size=36, weight=800)
    svg_text(out, 142, y0 + 77, "same source blocks are compared by coordinate order in the source and by order in the inserted allele", size=20, fill=COLORS["muted"])

    # Source/query rank table and visual blocks.
    x = 165
    row_y = y0 + 150
    svg_text(out, x, row_y + 18, "source coordinate order", size=21, weight=800, fill=COLORS["muted"])
    svg_block(out, x + 275, row_y - 22, 115, "A", COLORS["teal"])
    svg_block(out, x + 390, row_y - 22, 115, "B", COLORS["gold"], COLORS["ink"])
    svg_block(out, x + 505, row_y - 22, 115, "C", COLORS["purple"])
    for idx, label in enumerate(["rank 1", "rank 2", "rank 3"]):
        svg_text(out, x + 332 + idx * 115, row_y + 65, label, size=16, fill=COLORS["muted"], anchor="middle")

    row_y2 = y0 + 260
    svg_text(out, x, row_y2 + 18, "inserted allele order", size=21, weight=800, fill=COLORS["muted"])
    svg_block(out, x + 275, row_y2 - 22, 115, "B", COLORS["gold"], COLORS["ink"])
    svg_block(out, x + 390, row_y2 - 22, 115, "C", COLORS["purple"])
    svg_block(out, x + 505, row_y2 - 22, 115, "A", COLORS["teal"])
    for idx, label in enumerate(["rank 2", "rank 3", "rank 1"]):
        svg_text(out, x + 332 + idx * 115, row_y2 + 65, label, size=16, fill=COLORS["muted"], anchor="middle")

    svg_line(out, 845, y0 + 214, 945, y0 + 214, arrow=True, width=4)
    svg_round(out, 980, y0 + 135, 560, 170, fill=COLORS["green_light"], stroke=COLORS["green"], rx=20, sw=2)
    svg_text(out, 1025, y0 + 180, "Pass", size=34, weight=800, fill=COLORS["green"])
    svg_text(out, 1025, y0 + 222, "query ranks are a non-zero cyclic rotation", size=23, weight=800)
    svg_text(out, 1025, y0 + 258, "[2,3,1] or [3,1,2], not [1,2,3]", size=22, fill=COLORS["muted"])

    svg_round(out, 1625, y0 + 135, 560, 170, fill="#fbfcfb", stroke=COLORS["line"], rx=20, sw=2)
    svg_text(out, 1670, y0 + 180, "Controls / rejected order", size=28, weight=800)
    svg_text(out, 1670, y0 + 222, "linear copy: [1,2,3]", size=22, fill=COLORS["muted"])
    svg_text(out, 1670, y0 + 258, "reverse linear copy: [3,2,1]", size=22, fill=COLORS["muted"])

    svg_text(out, 1200, y0 + 340, "Circularity means sequence order is compatible with circularization; the extrachromosomal circle itself is not directly observed.", size=19, fill=COLORS["muted"], anchor="middle", italic=True)


def build_svg(counts: dict[str, int]) -> str:
    out: list[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" viewBox="0 0 {WIDTH} {HEIGHT}">',
        "<defs>",
        '<marker id="arrow" markerWidth="11" markerHeight="11" refX="8" refY="3" orient="auto" markerUnits="strokeWidth">',
        f'<path d="M0,0 L0,6 L8,3 z" fill="{COLORS["blue"]}"/>',
        "</marker>",
        '<style>text{font-family:Arial, Helvetica, sans-serif;dominant-baseline:auto;}</style>',
        "</defs>",
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="{COLORS["bg"]}"/>',
    ]
    svg_text(out, 55, 76, "Scheme of the 1000G ONT AB->BA insertion screen", size=46, weight=800)
    svg_text(out, 56, 113, "Population-scale long-read SV calls are screened for inserted alleles whose source-block order is a cyclic permutation.", size=22, fill=COLORS["muted"])
    draw_top_workflow(out, counts)
    draw_order_subpanel(out)
    out.append("</svg>")
    return "\n".join(out) + "\n"


def font(size: int, bold: bool = False, italic: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    choices = []
    if bold:
        choices += ["C:/Windows/Fonts/arialbd.ttf", "C:/Windows/Fonts/segoeuib.ttf"]
    elif italic:
        choices += ["C:/Windows/Fonts/ariali.ttf", "C:/Windows/Fonts/segoeuii.ttf"]
    else:
        choices += ["C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/segoeui.ttf"]
    choices += ["C:/Windows/Fonts/calibri.ttf"]
    for choice in choices:
        path = Path(choice)
        if path.exists():
            return ImageFont.truetype(str(path), size=size)
    return ImageFont.load_default()


F = {
    "title": font(46, bold=True),
    "subtitle": font(22),
    "panel": font(54, bold=True),
    "h": font(36, bold=True),
    "h2": font(29, bold=True),
    "body": font(21),
    "body_b": font(21, bold=True),
    "small": font(18),
    "small_b": font(18, bold=True),
    "tiny": font(16),
    "num": font(54, bold=True),
    "num2": font(35, bold=True),
    "block": font(27, bold=True),
    "italic": font(19, italic=True),
}


def dr_text(draw: ImageDraw.ImageDraw, xy: tuple[float, float], text: str, fnt, fill: str = COLORS["ink"], anchor: str | None = None) -> None:
    draw.text(xy, text, font=fnt, fill=fill, anchor=anchor)


def dr_round(draw: ImageDraw.ImageDraw, xy: tuple[float, float, float, float], radius: int, fill: str, outline: str = COLORS["line"], width: int = 2) -> None:
    draw.rounded_rectangle(xy, radius=radius, fill=fill, outline=outline, width=width)


def dr_arrow(draw: ImageDraw.ImageDraw, start: tuple[float, float], end: tuple[float, float], color: str = COLORS["blue"], width: int = 4) -> None:
    draw.line([start, end], fill=color, width=width)
    x1, y1 = start
    x2, y2 = end
    angle = math.atan2(y2 - y1, x2 - x1)
    size = 15
    p1 = (x2, y2)
    p2 = (x2 - size * math.cos(angle - 0.45), y2 - size * math.sin(angle - 0.45))
    p3 = (x2 - size * math.cos(angle + 0.45), y2 - size * math.sin(angle + 0.45))
    draw.polygon([p1, p2, p3], fill=color)


def dr_person(draw: ImageDraw.ImageDraw, cx: float, cy: float, scale: float, color: str) -> None:
    draw.ellipse((cx - 18 * scale, cy - 52 * scale, cx + 18 * scale, cy - 16 * scale), fill=color)
    points = [
        (cx - 25 * scale, cy - 8 * scale),
        (cx, cy - 24 * scale),
        (cx + 25 * scale, cy - 8 * scale),
        (cx + 34 * scale, cy + 44 * scale),
        (cx + 8 * scale, cy + 56 * scale),
        (cx, cy + 24 * scale),
        (cx - 8 * scale, cy + 56 * scale),
        (cx - 34 * scale, cy + 44 * scale),
    ]
    draw.polygon(points, fill=color)


def dr_people(draw: ImageDraw.ImageDraw, x: float, y: float) -> None:
    dr_person(draw, x + 70, y + 93, 1.05, COLORS["blue"])
    dr_person(draw, x + 28, y + 110, 0.82, COLORS["teal"])
    dr_person(draw, x + 113, y + 112, 0.82, COLORS["green"])
    dr_person(draw, x + 153, y + 124, 0.62, COLORS["gold"])
    dr_person(draw, x - 14, y + 124, 0.62, COLORS["purple"])


def dr_block(draw: ImageDraw.ImageDraw, x: float, y: float, w: float, label: str, color: str, text_color: str = "#ffffff") -> None:
    dr_round(draw, (x, y, x + w, y + 58), 8, color, color, width=1)
    dr_text(draw, (x + w / 2, y + 17), label, F["block"], text_color, anchor="ma")


def dr_bullet(draw: ImageDraw.ImageDraw, x: float, y: float, text: str, color: str, fnt=None) -> None:
    draw.ellipse((x - 5.5, y - 11.5, x + 5.5, y - 0.5), fill=color)
    dr_text(draw, (x + 18, y - 20), text, fnt or F["small"])


def dr_lines(draw: ImageDraw.ImageDraw, x: float, y: float, lines: list[str], fnt, fill: str = COLORS["ink"], gap: int = 33) -> None:
    for idx, line in enumerate(lines):
        dr_text(draw, (x, y + idx * gap), line, fnt, fill)


def draw_png(counts: dict[str, int], path: Path) -> None:
    img = Image.new("RGB", (WIDTH, HEIGHT), COLORS["bg"])
    draw = ImageDraw.Draw(img)
    dr_text(draw, (55, 35), "Scheme of the 1000G ONT AB->BA insertion screen", F["title"])
    dr_text(draw, (56, 88), "Population-scale long-read SV calls are screened for inserted alleles whose source-block order is a cyclic permutation.", F["subtitle"], COLORS["muted"])

    y0 = 145
    dr_round(draw, (55, y0, 2345, y0 + 585), 24, COLORS["panel"], COLORS["line"], width=2)
    dr_text(draw, (82, y0 + 12), "a", F["panel"])
    dr_text(draw, (142, y0 + 14), "Approach", F["h"])
    dr_text(draw, (142, y0 + 58), "population SV calls -> circular-permutation screen -> high-confidence A-C set", F["small"], COLORS["muted"])

    x = 120
    dr_text(draw, (x, y0 + 105), "1000G ONT population cohort", F["h2"])
    dr_text(draw, (x, y0 + 145), "public long-read SV callset", F["small"], COLORS["muted"])
    dr_people(draw, x + 15, y0 + 205)
    dr_text(draw, (x + 250, y0 + 190), fmt(counts["cohort_samples"]), F["num"], COLORS["blue"])
    dr_text(draw, (x + 252, y0 + 250), "genotyped individuals", F["small"], COLORS["muted"])
    dr_lines(
        draw,
        x + 2,
        y0 + 362,
        [f"{fmt(counts['site_records'])} biallelic SV sites", f"{fmt(counts['screened_alleles'])} sequence-resolved inserted alleles", "50-5,000 bp inserted sequence window"],
        F["body"],
        gap=33,
    )

    dr_arrow(draw, (575, y0 + 320), (655, y0 + 320))

    x = 700
    dr_text(draw, (x, y0 + 105), "Genome-wide source search", F["h2"])
    dr_text(draw, (x, y0 + 145), "inserted allele aligned to GRCh38 primary chromosomes", F["small"], COLORS["muted"])
    dr_round(draw, (x + 5, y0 + 205, x + 645, y0 + 455), 18, "#fbfcfb", COLORS["line"], width=2)

    cy = y0 + 292
    dr_text(draw, (x + 44, y0 + 216), "source", F["tiny"], COLORS["muted"])
    dr_block(draw, x + 42, cy - 29, 92, "A", COLORS["teal"])
    dr_block(draw, x + 134, cy - 29, 92, "B", COLORS["gold"], COLORS["ink"])
    dr_arrow(draw, (x + 252, cy), (x + 310, cy), width=4)
    draw.arc((x + 365 - 42, cy - 42, x + 365 + 42, cy + 42), -155, 25, fill=COLORS["teal"], width=34)
    draw.arc((x + 365 - 42, cy - 42, x + 365 + 42, cy + 42), 25, 205, fill=COLORS["gold"], width=34)
    draw.ellipse((x + 365 - 24, cy - 24, x + 365 + 24, cy + 24), fill="#fbfcfb")
    dr_arrow(draw, (x + 424, cy), (x + 482, cy), width=4)
    dr_text(draw, (x + 502, y0 + 216), "inserted allele", F["tiny"], COLORS["muted"])
    dr_block(draw, x + 492, cy - 29, 92, "B", COLORS["gold"], COLORS["ink"])
    dr_block(draw, x + 584, cy - 29, 92, "A", COLORS["teal"])
    dr_text(draw, (x + 300, y0 + 350), "cyclic break changes source AB to inserted BA", F["small"], COLORS["muted"], anchor="ma")

    dr_bullet(draw, x + 48, y0 + 420, "50-bp exact seeds every 25 bp; extend to exact blocks", COLORS["blue"])
    dr_bullet(draw, x + 48, y0 + 450, "both source-forward and source-reverse orientations", COLORS["blue"])
    dr_bullet(draw, x + 48, y0 + 480, "blocks >=50 bp; identity >=0.95; compact source span <=5 kb", COLORS["blue"])

    dr_arrow(draw, (1385, y0 + 320), (1465, y0 + 320))

    x = 1510
    dr_text(draw, (x, y0 + 105), "Filtering and review tiers", F["h2"])
    dr_text(draw, (x, y0 + 145), "start with about 1k strict AB->BA calls, then split by confidence", F["small"], COLORS["muted"])

    top_x, top_y = x + 105, y0 + 215
    dr_round(draw, (top_x, top_y, top_x + 440, top_y + 72), 16, COLORS["blue_light"], COLORS["blue"], width=2)
    dr_text(draw, (top_x + 26, top_y + 18), "strict AB->BA candidates", F["small_b"])
    dr_text(draw, (top_x + 414, top_y + 24), fmt(counts["strict_rows"]), F["num2"], COLORS["blue"], anchor="ra")

    split_y = top_y + 142
    ac_x, rest_x = x + 20, x + 430
    dr_arrow(draw, (top_x + 220, top_y + 78), (ac_x + 155, split_y - 14), COLORS["line"], width=4)
    dr_arrow(draw, (top_x + 220, top_y + 78), (rest_x + 155, split_y - 14), COLORS["line"], width=4)
    dr_round(draw, (ac_x, split_y, ac_x + 330, split_y + 78), 16, COLORS["green_light"], COLORS["green"], width=2)
    dr_text(draw, (ac_x + 24, split_y + 19), "A-C retained", F["body_b"])
    dr_text(draw, (ac_x + 306, split_y + 25), fmt(counts["ac_rows"]), F["num2"], COLORS["green"], anchor="ra")
    dr_text(draw, (ac_x + 24, split_y + 51), "83 unique alleles", F["tiny"], COLORS["muted"])
    dr_round(draw, (rest_x, split_y, rest_x + 330, split_y + 78), 16, COLORS["rose_light"], COLORS["rose"], width=2)
    dr_text(draw, (rest_x + 24, split_y + 19), "lower tiers", F["body_b"])
    dr_text(draw, (rest_x + 306, split_y + 25), fmt(counts["lower_tiers"]), F["num2"], COLORS["rose"], anchor="ra")
    dr_text(draw, (rest_x + 24, split_y + 51), f"D={fmt(counts['tier_d'])}; F={fmt(counts['tier_f'])}", F["tiny"], COLORS["muted"])

    crit_y = split_y + 125
    dr_text(draw, (ac_x, crit_y - 22), "A-C criteria", F["small_b"], COLORS["green"])
    for idx, line in enumerate(["query/source coverage >=95%; overlap <=5%", "low homopolymer and N context", "no LINE/SINE/Alu/VNTR or repeat-like ambiguity"]):
        dr_bullet(draw, ac_x + 4, crit_y + 34 + idx * 28, line, COLORS["green"], font(17))
    dr_text(draw, (rest_x, crit_y - 22), "relegated if", F["small_b"], COLORS["rose"])
    for idx, line in enumerate(["repeat-annotated: tier D", "repeat-like/source-ambiguous: tier F", "or lower technical context"]):
        dr_bullet(draw, rest_x + 4, crit_y + 34 + idx * 28, line, COLORS["rose"], font(17))

    y0 = 785
    dr_round(draw, (55, y0, 2345, y0 + 370), 24, COLORS["panel"], COLORS["line"], width=2)
    dr_text(draw, (82, y0 + 14), "b", F["panel"])
    dr_text(draw, (142, y0 + 15), "Formal AB->BA call", F["h"])
    dr_text(draw, (142, y0 + 58), "same source blocks are compared by coordinate order in the source and by order in the inserted allele", F["small"], COLORS["muted"])

    x = 165
    row_y = y0 + 150
    dr_text(draw, (x, row_y - 5), "source coordinate order", F["body_b"], COLORS["muted"])
    for idx, (label, color, tcolor) in enumerate([("A", COLORS["teal"], "#ffffff"), ("B", COLORS["gold"], COLORS["ink"]), ("C", COLORS["purple"], "#ffffff")]):
        dr_block(draw, x + 275 + idx * 115, row_y - 22, 115, label, color, tcolor)
        dr_text(draw, (x + 332 + idx * 115, row_y + 65), f"rank {idx + 1}", F["tiny"], COLORS["muted"], anchor="ma")
    row_y2 = y0 + 260
    dr_text(draw, (x, row_y2 - 5), "inserted allele order", F["body_b"], COLORS["muted"])
    for idx, (label, color, tcolor, rank) in enumerate(
        [("B", COLORS["gold"], COLORS["ink"], "rank 2"), ("C", COLORS["purple"], "#ffffff", "rank 3"), ("A", COLORS["teal"], "#ffffff", "rank 1")]
    ):
        dr_block(draw, x + 275 + idx * 115, row_y2 - 22, 115, label, color, tcolor)
        dr_text(draw, (x + 332 + idx * 115, row_y2 + 65), rank, F["tiny"], COLORS["muted"], anchor="ma")

    dr_arrow(draw, (845, y0 + 214), (945, y0 + 214))
    dr_round(draw, (980, y0 + 135, 1540, y0 + 305), 20, COLORS["green_light"], COLORS["green"], width=2)
    dr_text(draw, (1025, y0 + 153), "Pass", font(34, bold=True), COLORS["green"])
    dr_text(draw, (1025, y0 + 200), "query ranks are a non-zero cyclic rotation", F["subheading"] if "subheading" in F else font(23, bold=True))
    dr_text(draw, (1025, y0 + 240), "[2,3,1] or [3,1,2], not [1,2,3]", F["body"], COLORS["muted"])
    dr_round(draw, (1625, y0 + 135, 2185, y0 + 305), 20, "#fbfcfb", COLORS["line"], width=2)
    dr_text(draw, (1670, y0 + 153), "Controls / rejected order", font(28, bold=True))
    dr_text(draw, (1670, y0 + 202), "linear copy: [1,2,3]", F["body"], COLORS["muted"])
    dr_text(draw, (1670, y0 + 242), "reverse linear copy: [3,2,1]", F["body"], COLORS["muted"])
    dr_text(draw, (1200, y0 + 340), "Circularity means sequence order is compatible with circularization; the extrachromosomal circle itself is not directly observed.", F["italic"], COLORS["muted"], anchor="ma")

    img.save(path, dpi=(300, 300))


def main() -> int:
    counts = load_counts()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(build_svg(counts), encoding="utf-8")
    draw_png(counts, OUT_PNG)
    print(f"wrote {OUT_SVG}")
    print(f"wrote {OUT_PNG}")
    print(
        "counts: "
        f"samples={counts['cohort_samples']} "
        f"sites={counts['site_records']} "
        f"screened={counts['screened_alleles']} "
        f"strict={counts['strict_rows']} "
        f"AC={counts['ac_rows']} "
        f"lower={counts['lower_tiers']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
