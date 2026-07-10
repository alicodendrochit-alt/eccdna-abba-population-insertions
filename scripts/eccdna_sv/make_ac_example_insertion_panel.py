#!/usr/bin/env python3
"""Draw two A-C insertion sequences colored by exact source-block matches."""

from __future__ import annotations

import csv
import gzip
import html
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


RANKED = Path("data/genomewide_sources/genomewide_source.circular_permutation_candidates.ranked.tsv")
MANUAL = Path("reports/eccdna_ab_ba_genomewide_source_manual_review.tsv")
FEATURES = Path("reports/eccdna_ab_ba_A-C_feature_annotations.tsv")
INSERTION_FASTA = Path("data/raw/pilot.insertions.fa")

OUT_DIR = Path("reports/panels")
OUT_SVG = OUT_DIR / "figure2_ac_example_insertions.svg"
OUT_PNG = OUT_DIR / "figure2_ac_example_insertions.png"
OUT_TSV = OUT_DIR / "figure2_ac_example_insertions.tsv"

EXAMPLES = [
    "chr5-181063688-INS->s268669<s223649<s223648>s1030978<s223645>s268670-259_alt1",
    "chr2-122802526-INS->s91142<s118416>s1086121>s1046570<s118413>s91143-333_alt1",
]

W = 2200
H = 920
LINE_LEN = 90
CHAR_W = 18
CHAR_H = 25
LINE_GAP = 39
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

COL = {
    "bg": "#f8f9f6",
    "panel": "#ffffff",
    "ink": "#16212a",
    "muted": "#596864",
    "line": "#d8dfda",
    "blue": "#225f78",
    "teal": "#35a89d",
    "teal_light": "#dff2ef",
    "gold": "#e3bd4d",
    "gold_light": "#f7edc9",
    "purple": "#7b6ab0",
    "purple_light": "#ebe7f5",
    "rose": "#cf6b5d",
    "rose_light": "#f8e0dd",
    "gray": "#eef2ef",
}
BLOCK_COLORS = [COL["teal_light"], COL["gold_light"], COL["purple_light"], "#deedf4", "#f2dfd1", "#e5eddc"]
BLOCK_STROKES = [COL["teal"], COL["gold"], COL["purple"], "#7aa6c2", "#d89162", "#8aa46e"]


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = ""
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line.upper())
    return {key: "".join(value) for key, value in seqs.items()}


def read_table(path: Path, key: str = "variant_id") -> dict[str, dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}


def parse_blocks(text: str) -> list[tuple[int, int]]:
    blocks = []
    for item in text.split(";"):
        if not item:
            continue
        start, end = item.split("-")
        blocks.append((int(start), int(end)))
    return blocks


def block_rank_map(source_blocks_query_order: list[tuple[int, int]]) -> dict[int, int]:
    source_order = sorted(range(len(source_blocks_query_order)), key=lambda idx: source_blocks_query_order[idx])
    return {query_idx: rank for rank, query_idx in enumerate(source_order)}


def base_exact_matches(query_blocks: list[tuple[int, int]], source_blocks: list[tuple[int, int]], seq_len: int) -> tuple[list[set[int]], dict[int, int]]:
    rank_by_query_idx = block_rank_map(source_blocks)
    matches = [set() for _ in range(seq_len)]
    for query_idx, (start, end) in enumerate(query_blocks):
        rank = rank_by_query_idx[query_idx]
        for pos in range(max(0, start), min(seq_len, end)):
            matches[pos].add(rank)
    return matches, rank_by_query_idx


def rank_for_display(matches: set[int], pos: int, wrap: int) -> int | None:
    if not matches:
        return None
    if len(matches) == 1:
        return next(iter(matches))
    ordered = sorted(matches)
    # At the exact-match overlap, color the sequence by the side of the wrap
    # but mark the base with a red outline so the dual match is still visible.
    return ordered[-1] if pos < wrap else ordered[0]


def esc(text: object) -> str:
    return html.escape(str(text), quote=True)


def svg_text(out, x, y, text, *, size=18, fill=None, weight=400, anchor="start", family="Arial, Helvetica, sans-serif", italic=False):
    fill = fill or COL["ink"]
    style = f"font-family:{family};font-size:{size}px;font-weight:{weight};fill:{fill};"
    if italic:
        style += "font-style:italic;"
    out.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" style="{style}">{esc(text)}</text>')


def svg_round(out, x, y, w, h, *, fill=None, stroke=None, rx=18, sw=2):
    fill = fill or COL["panel"]
    stroke = stroke or COL["line"]
    out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>')


def svg_rect(out, x, y, w, h, *, fill, stroke="none", sw=0, rx=3):
    out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>')


def source_legend(row: dict[str, str], rank_by_query_idx: dict[int, int]) -> list[tuple[int, int, str, str]]:
    source_blocks = parse_blocks(row["source_blocks"])
    query_blocks = parse_blocks(row["query_blocks"])
    legend = []
    for query_idx, rank in rank_by_query_idx.items():
        q1, q2 = query_blocks[query_idx]
        s1, s2 = source_blocks[query_idx]
        legend.append((rank, query_idx, f"query {q1 + 1}-{q2}", f"{row['target_name']}:{s1:,}-{s2:,}"))
    return sorted(legend)


def line_ranges(seq_len: int) -> list[tuple[int, int]]:
    return [(start, min(seq_len, start + LINE_LEN)) for start in range(0, seq_len, LINE_LEN)]


def draw_example_svg(out, row, manual, features, seq, x, y, panel_w, panel_h):
    query_blocks = parse_blocks(row["query_blocks"])
    source_blocks = parse_blocks(row["source_blocks"])
    matches, rank_by_query_idx = base_exact_matches(query_blocks, source_blocks, len(seq))
    wrap = int(manual["wrap_query_boundary_bp"])
    source_start = int(row["source_start"])
    source_end = int(row["source_end"])
    pos = int(row["pos"])

    svg_round(out, x, y, panel_w, panel_h, fill=COL["panel"], rx=22)
    svg_text(out, x + 28, y + 43, f"Insertion {row['chrom']}:{pos:,}", size=25, weight=800)
    svg_text(out, x + 470, y + 43, f"Source {row['target_name']}:{source_start:,}-{source_end:,}", size=25, weight=800)
    svg_text(
        out,
        x + panel_w - 32,
        y + 43,
        f"AC={row['AC']} | {len(seq)} bp",
        size=22,
        fill=COL["muted"],
        weight=800,
        anchor="end",
    )

    legend_y = y + 90
    for idx, (rank, _query_idx, query_label, source_label) in enumerate(source_legend(row, rank_by_query_idx)):
        lx = x + 30 + idx * 720
        color = BLOCK_COLORS[rank % len(BLOCK_COLORS)]
        stroke = BLOCK_STROKES[rank % len(BLOCK_STROKES)]
        svg_rect(out, lx, legend_y - 18, 34, 24, fill=color, stroke=stroke, sw=1.6, rx=5)
        svg_text(out, lx + 17, legend_y, LETTERS[rank], size=17, weight=800, fill=COL["ink"], anchor="middle")
        svg_text(out, lx + 46, legend_y, f"{LETTERS[rank]}: {query_label} -> {source_label}", size=16, fill=COL["ink"])

    seq_x = x + 192
    seq_y = y + 140
    for line_idx, (start, end) in enumerate(line_ranges(len(seq))):
        yy = seq_y + line_idx * LINE_GAP
        svg_text(out, x + 40, yy + 18, f"{start + 1}", size=15, fill=COL["muted"], anchor="end", family="Consolas, monospace")
        svg_text(out, seq_x + LINE_LEN * CHAR_W + 18, yy + 18, f"{end}", size=15, fill=COL["muted"], family="Consolas, monospace")
        for pos0 in range(start, end):
            base = seq[pos0]
            exact = matches[pos0]
            rank = rank_for_display(exact, pos0, wrap)
            if rank is None:
                fill, stroke, sw = COL["gray"], COL["line"], 0.4
            else:
                fill = BLOCK_COLORS[rank % len(BLOCK_COLORS)]
                stroke = BLOCK_STROKES[rank % len(BLOCK_STROKES)] if len(exact) > 1 else "none"
                sw = 2 if len(exact) > 1 else 0
            xx = seq_x + (pos0 - start) * CHAR_W
            svg_rect(out, xx, yy, CHAR_W - 1, CHAR_H, fill=fill, stroke=stroke, sw=sw, rx=2)
            svg_text(out, xx + (CHAR_W - 1) / 2, yy + 18, base, size=16, fill=COL["ink"], weight=800 if len(exact) > 1 else 600, anchor="middle", family="Consolas, monospace")


def build_svg(rows, manual, features, sequences):
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="{COL["bg"]}"/>',
    ]
    panel_h = 380
    for idx, vid in enumerate(EXAMPLES):
        draw_example_svg(out, rows[vid], manual[vid], features.get(vid, {}), sequences[vid], 70, 45 + idx * 405, W - 140, panel_h)
    out.append("</svg>")
    return "\n".join(out) + "\n"


def font(size: int, bold=False, mono=False):
    if mono:
        choices = ["C:/Windows/Fonts/consolab.ttf" if bold else "C:/Windows/Fonts/consola.ttf", "C:/Windows/Fonts/courbd.ttf" if bold else "C:/Windows/Fonts/cour.ttf"]
    elif bold:
        choices = ["C:/Windows/Fonts/arialbd.ttf", "C:/Windows/Fonts/segoeuib.ttf"]
    else:
        choices = ["C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/segoeui.ttf"]
    for choice in choices:
        path = Path(choice)
        if path.exists():
            return ImageFont.truetype(str(path), size=size)
    return ImageFont.load_default()


F = {
    "title": font(42, bold=True),
    "sub": font(21),
    "h": font(27, bold=True),
    "body": font(18),
    "small": font(16),
    "small_b": font(16, bold=True),
    "mono": font(16, bold=True, mono=True),
    "mono_small": font(15, mono=True),
}


def png_text(draw, xy, text, fnt, fill=None, anchor=None):
    draw.text(xy, text, font=fnt, fill=fill or COL["ink"], anchor=anchor)


def png_round(draw, xy, radius=18, fill=None, outline=None, width=2):
    draw.rounded_rectangle(xy, radius=radius, fill=fill or COL["panel"], outline=outline or COL["line"], width=width)


def png_dashed_line(draw, x, y1, y2, color):
    seg = 7
    pos = y1
    while pos < y2:
        draw.line((x, pos, x, min(pos + seg, y2)), fill=color, width=3)
        pos += seg * 2


def draw_example_png(draw, row, manual, features, seq, x, y, panel_w, panel_h):
    query_blocks = parse_blocks(row["query_blocks"])
    source_blocks = parse_blocks(row["source_blocks"])
    matches, rank_by_query_idx = base_exact_matches(query_blocks, source_blocks, len(seq))
    wrap = int(manual["wrap_query_boundary_bp"])
    source_start = int(row["source_start"])
    source_end = int(row["source_end"])
    pos = int(row["pos"])

    png_round(draw, (x, y, x + panel_w, y + panel_h), radius=22)
    png_text(draw, (x + 28, y + 16), f"Insertion {row['chrom']}:{pos:,}", F["h"])
    png_text(draw, (x + 470, y + 16), f"Source {row['target_name']}:{source_start:,}-{source_end:,}", F["h"])
    png_text(draw, (x + panel_w - 32, y + 18), f"AC={row['AC']} | {len(seq)} bp", font(22, bold=True), COL["muted"], anchor="ra")

    legend_y = y + 90
    for idx, (rank, _query_idx, query_label, source_label) in enumerate(source_legend(row, rank_by_query_idx)):
        lx = x + 30 + idx * 720
        fill = BLOCK_COLORS[rank % len(BLOCK_COLORS)]
        stroke = BLOCK_STROKES[rank % len(BLOCK_STROKES)]
        png_round(draw, (lx, legend_y - 36, lx + 34, legend_y - 12), radius=5, fill=fill, outline=stroke, width=2)
        png_text(draw, (lx + 17, legend_y - 34), LETTERS[rank], F["small_b"], COL["ink"], anchor="ma")
        png_text(draw, (lx + 46, legend_y - 34), f"{LETTERS[rank]}: {query_label} -> {source_label}", F["small"], COL["ink"])

    seq_x = x + 192
    seq_y = y + 140
    for line_idx, (start, end) in enumerate(line_ranges(len(seq))):
        yy = seq_y + line_idx * LINE_GAP
        png_text(draw, (x + 40, yy + 2), f"{start + 1}", F["mono_small"], COL["muted"], anchor="ra")
        png_text(draw, (seq_x + LINE_LEN * CHAR_W + 18, yy + 2), f"{end}", F["mono_small"], COL["muted"])
        for pos0 in range(start, end):
            exact = matches[pos0]
            rank = rank_for_display(exact, pos0, wrap)
            if rank is None:
                fill, outline, width = COL["gray"], COL["line"], 1
            else:
                fill = BLOCK_COLORS[rank % len(BLOCK_COLORS)]
                outline = BLOCK_STROKES[rank % len(BLOCK_STROKES)] if len(exact) > 1 else fill
                width = 2 if len(exact) > 1 else 1
            xx = seq_x + (pos0 - start) * CHAR_W
            draw.rectangle((xx, yy, xx + CHAR_W - 1, yy + CHAR_H), fill=fill, outline=outline, width=width)
            png_text(draw, (xx + (CHAR_W - 1) / 2, yy + 2), seq[pos0], F["mono"], COL["ink"], anchor="ma")


def draw_png(rows, manual, features, sequences):
    img = Image.new("RGB", (W, H), COL["bg"])
    draw = ImageDraw.Draw(img)
    panel_h = 380
    for idx, vid in enumerate(EXAMPLES):
        draw_example_png(draw, rows[vid], manual[vid], features.get(vid, {}), sequences[vid], 70, 45 + idx * 405, W - 140, panel_h)
    img.save(OUT_PNG, dpi=(300, 300))


def write_tsv(rows, manual, features, sequences):
    fields = [
        "variant_id",
        "review_rank",
        "review_tier",
        "insertion_location",
        "source_interval",
        "source_cut_coordinate",
        "wrap_query_boundary_bp",
        "rank_order",
        "query_blocks",
        "source_blocks",
        "mh_terminal_inside",
        "mh_terminal_inside_fuzzy1_id80",
        "vcf_repeat_annotation_flag",
        "source_simple_repeat",
        "insertion_simple_repeat",
        "inserted_sequence",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for vid in EXAMPLES:
            row = rows[vid]
            m = manual[vid]
            f = features.get(vid, {})
            writer.writerow(
                {
                    "variant_id": vid,
                    "review_rank": row["review_rank"],
                    "review_tier": row["review_tier"],
                    "insertion_location": f"{row['chrom']}:{int(row['pos']):,}",
                    "source_interval": f"{row['target_name']}:{int(row['source_start']):,}-{int(row['source_end']):,}",
                    "source_cut_coordinate": m["source_cut_coordinate"],
                    "wrap_query_boundary_bp": m["wrap_query_boundary_bp"],
                    "rank_order": row["rank_order"],
                    "query_blocks": row["query_blocks"],
                    "source_blocks": row["source_blocks"],
                    "mh_terminal_inside": row["mh_terminal_inside"],
                    "mh_terminal_inside_fuzzy1_id80": row["mh_terminal_inside_fuzzy1_id80"],
                    "vcf_repeat_annotation_flag": row["vcf_repeat_annotation_flag"],
                    "source_simple_repeat": f.get("source_simple_repeat", ""),
                    "insertion_simple_repeat": f.get("insertion_simple_repeat", ""),
                    "inserted_sequence": sequences[vid],
                }
            )


def main() -> int:
    rows = read_table(RANKED)
    manual = read_table(MANUAL)
    features = read_table(FEATURES)
    sequences = read_fasta(INSERTION_FASTA)
    missing = [vid for vid in EXAMPLES if vid not in rows or vid not in manual or vid not in sequences]
    if missing:
        raise SystemExit(f"missing selected examples: {missing}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(build_svg(rows, manual, features, sequences), encoding="utf-8")
    draw_png(rows, manual, features, sequences)
    write_tsv(rows, manual, features, sequences)
    print(f"wrote {OUT_SVG}")
    print(f"wrote {OUT_PNG}")
    print(f"wrote {OUT_TSV}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
