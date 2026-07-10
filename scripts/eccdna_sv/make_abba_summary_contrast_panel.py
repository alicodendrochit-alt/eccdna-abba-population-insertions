#!/usr/bin/env python3
"""Build a summary panel contrasting AB->BA and filtered non-AB->BA insertions."""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import math
from collections import defaultdict
from pathlib import Path

from breakpoint_features import features_for_interval, features_for_interval_with_slop


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
ABBA_COLOR = "#208f87"
CONTROL_COLOR = "#9aa8a2"
INK = "#17232c"
MUTED = "#5a6764"
LINE = "#d9e0dc"
GRID = "#eef2ef"
BG = "#ffffff"

MH_TESTS = [
    ("exact_flanking_ge3", "flanking exact MH >=3 bp", "mh_flanking_max", 3),
    ("exact_terminal_ge3", "terminal exact MH >=3 bp", "mh_terminal_inside", 3),
    ("fuzzy_flanking_ge5", "flanking fuzzy MH >=5 bp", "mh_flanking_max_fuzzy1_id80", 5),
    ("fuzzy_terminal_ge5", "terminal fuzzy MH >=5 bp", "mh_terminal_inside_fuzzy1_id80", 5),
    ("slop5_exact_flanking_ge3", "slop5 flanking exact MH >=3 bp", "mh_flanking_max_slop5", 3),
    ("slop5_exact_terminal_ge3", "slop5 terminal exact MH >=3 bp", "mh_terminal_inside_slop5", 3),
    ("slop5_fuzzy_flanking_ge5", "slop5 flanking fuzzy MH >=5 bp", "mh_flanking_max_fuzzy1_id80_slop5", 5),
    ("slop5_fuzzy_terminal_ge5", "slop5 terminal fuzzy MH >=5 bp", "mh_terminal_inside_fuzzy1_id80_slop5", 5),
]


def esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def svg_text(
    out: list[str],
    x: float,
    y: float,
    text: object,
    *,
    size: int = 16,
    fill: str = INK,
    weight: int = 400,
    anchor: str = "start",
) -> None:
    out.append(
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
        f'style="font-family:Arial, Helvetica, sans-serif;font-size:{size}px;'
        f'font-weight:{weight};fill:{fill};letter-spacing:0px;">{esc(text)}</text>'
    )


def svg_rect(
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
) -> None:
    out.append(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" '
        f'rx="{rx:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>'
    )


def svg_line(
    out: list[str],
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    *,
    stroke: str = LINE,
    sw: float = 1,
    dash: str | None = None,
) -> None:
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(
        f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{stroke}" stroke-width="{sw:.1f}"{dash_attr}/>'
    )


def read_chrom_lengths(raw_dir: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    for chrom in PRIMARY_CHROMS:
        path = raw_dir / f"{chrom}.fa.gz"
        total = 0
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith(">"):
                    continue
                total += len(line.strip())
        lengths[chrom] = total
    return lengths


def read_reference(raw_dir: Path, chrom: str) -> str:
    with gzip.open(raw_dir / f"{chrom}.fa.gz", "rt", encoding="utf-8") as handle:
        return "".join(line.strip().upper() for line in handle if not line.startswith(">"))


def parse_source_interval(value: str) -> tuple[str, int, int, str]:
    first = value.split(",", 1)[0]
    chrom, rest = first.split(":", 1)
    coords, strand = rest.rsplit(":", 1)
    start_text, end_text = coords.split("-", 1)
    return chrom, int(float(start_text)), int(float(end_text)), strand


def read_groups(path: Path) -> list[dict[str, object]]:
    groups: list[dict[str, object]] = []
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            source_chrom, source_start, source_end, strand = parse_source_interval(row["source_intervals"])
            classes = row["classes"].split(",")
            contains_abba = row["contains_abba"] == "1"
            group = "AB->BA" if contains_abba else "filtered non-AB->BA"
            insertion_chrom = row["chrom"]
            insertion_pos = int(float(row["pos"]))
            source_mid = (source_start + source_end) / 2
            same_chrom = insertion_chrom == source_chrom
            distance = abs(insertion_pos - source_mid) if same_chrom else None
            groups.append(
                {
                    "cluster_id": row["cluster_id"],
                    "group": group,
                    "contains_abba": contains_abba,
                    "chrom": insertion_chrom,
                    "pos": insertion_pos,
                    "source_chrom": source_chrom,
                    "source_start": source_start,
                    "source_end": source_end,
                    "source_mid": source_mid,
                    "strand": strand,
                    "class": classes[0],
                    "same_chrom": same_chrom,
                    "same_orientation": strand == "+",
                    "distance_bp": distance,
                    "variant_ids": row["variant_ids"],
                }
            )
    return groups


def add_microhomology(groups: list[dict[str, object]], raw_dir: Path) -> None:
    by_chrom: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in groups:
        by_chrom[str(row["source_chrom"])].append(row)

    for chrom, chrom_groups in sorted(by_chrom.items()):
        ref = read_reference(raw_dir, chrom)
        for row in chrom_groups:
            start = int(row["source_start"])
            end = int(row["source_end"])
            try:
                features = features_for_interval(ref, start, end, 20)
                features.update(features_for_interval_with_slop(ref, start, end, 20, 5))
            except Exception:
                features = {}
            for key, value in features.items():
                row[key] = value


def fisher_exact(a: int, b: int, c: int, d: int) -> tuple[float, float]:
    """Two-sided Fisher exact p-value plus Haldane odds ratio."""
    n = a + b + c + d
    row1 = a + b
    col1 = a + c

    def log_choose(n_value: int, k_value: int) -> float:
        if k_value < 0 or k_value > n_value:
            return float("-inf")
        return math.lgamma(n_value + 1) - math.lgamma(k_value + 1) - math.lgamma(n_value - k_value + 1)

    def hypergeom(x: int) -> float:
        return math.exp(log_choose(col1, x) + log_choose(n - col1, row1 - x) - log_choose(n, row1))

    lo = max(0, row1 - (n - col1))
    hi = min(row1, col1)
    observed = hypergeom(a)
    p_value = sum(hypergeom(x) for x in range(lo, hi + 1) if hypergeom(x) <= observed + 1e-12)
    odds_ratio = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    return min(1.0, p_value), odds_ratio


def pct(numer: int, denom: int) -> str:
    return f"{100 * numer / denom:.1f}%" if denom else "NA"


def summarize(groups: list[dict[str, object]]) -> tuple[list[dict[str, str]], dict[str, object]]:
    abba = [row for row in groups if row["group"] == "AB->BA"]
    control = [row for row in groups if row["group"] != "AB->BA"]

    rows: list[dict[str, str]] = []

    def add_fraction_metric(metric: str, scope: str, positives_abba: int, n_abba: int, positives_ctrl: int, n_ctrl: int) -> dict[str, object]:
        p_value, odds_ratio = fisher_exact(positives_abba, n_abba - positives_abba, positives_ctrl, n_ctrl - positives_ctrl)
        out = {
            "metric": metric,
            "scope": scope,
            "abba_count": positives_abba,
            "abba_n": n_abba,
            "control_count": positives_ctrl,
            "control_n": n_ctrl,
            "abba_fraction": positives_abba / n_abba if n_abba else 0.0,
            "control_fraction": positives_ctrl / n_ctrl if n_ctrl else 0.0,
            "fisher_p": p_value,
            "odds_ratio_haldane": odds_ratio,
        }
        rows.append(
            {
                "metric": metric,
                "scope": scope,
                "abba_count": str(positives_abba),
                "abba_n": str(n_abba),
                "abba_fraction": f"{out['abba_fraction']:.6f}",
                "control_count": str(positives_ctrl),
                "control_n": str(n_ctrl),
                "control_fraction": f"{out['control_fraction']:.6f}",
                "fisher_p": f"{p_value:.6g}",
                "odds_ratio_haldane": f"{odds_ratio:.6g}",
            }
        )
        return out

    same_chrom = add_fraction_metric(
        "same_chromosome",
        "all final merged groups",
        sum(bool(row["same_chrom"]) for row in abba),
        len(abba),
        sum(bool(row["same_chrom"]) for row in control),
        len(control),
    )

    abba_same = [row for row in abba if row["same_chrom"]]
    control_same = [row for row in control if row["same_chrom"]]
    same_orientation = add_fraction_metric(
        "same_orientation",
        "same-chromosome groups only",
        sum(bool(row["same_orientation"]) for row in abba_same),
        len(abba_same),
        sum(bool(row["same_orientation"]) for row in control_same),
        len(control_same),
    )

    best_mh: dict[str, object] | None = None
    for key, label, field, threshold in MH_TESTS:
        abba_pos = sum(int(row.get(field, 0)) >= threshold for row in abba)
        ctrl_pos = sum(int(row.get(field, 0)) >= threshold for row in control)
        result = add_fraction_metric(label, "all final merged groups", abba_pos, len(abba), ctrl_pos, len(control))
        result["key"] = key
        result["field"] = field
        result["threshold"] = threshold
        if best_mh is None:
            best_mh = result
        else:
            best_or = float(best_mh["odds_ratio_haldane"])
            this_or = float(result["odds_ratio_haldane"])
            if this_or > best_or and result["abba_fraction"] > result["control_fraction"]:
                best_mh = result

    return rows, {"same_chrom": same_chrom, "same_orientation": same_orientation, "best_mh": best_mh}


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_group_tsv(path: Path, groups: list[dict[str, object]], chrom_offsets: dict[str, int]) -> None:
    rows: list[dict[str, str]] = []
    for row in groups:
        rows.append(
            {
                "cluster_id": str(row["cluster_id"]),
                "group": str(row["group"]),
                "chrom": str(row["chrom"]),
                "pos": str(row["pos"]),
                "source_chrom": str(row["source_chrom"]),
                "source_start": str(row["source_start"]),
                "source_end": str(row["source_end"]),
                "strand": str(row["strand"]),
                "class": str(row["class"]),
                "same_chrom": str(int(bool(row["same_chrom"]))),
                "same_orientation": str(int(bool(row["same_orientation"]))),
                "distance_bp": "" if row["distance_bp"] is None else f"{float(row['distance_bp']):.1f}",
                "insertion_genome_x": str(chrom_offsets[str(row["chrom"])] + int(row["pos"])),
                "source_genome_y": str(chrom_offsets[str(row["source_chrom"])] + float(row["source_mid"])),
                "variant_ids": str(row["variant_ids"]),
            }
        )
    write_tsv(path, rows)


def read_filter_summary(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def format_p(p_value: float) -> str:
    if p_value < 0.001:
        return f"p={p_value:.1e}"
    return f"p={p_value:.3f}"


def draw_fraction_bars(
    out: list[str],
    x: float,
    y: float,
    w: float,
    title: str,
    result: dict[str, object],
    *,
    p_label: bool = True,
) -> None:
    svg_text(out, x, y, title, size=20, weight=800)
    row_y = y + 42
    labels = [
        ("AB->BA", int(result["abba_count"]), int(result["abba_n"]), ABBA_COLOR),
        ("non-AB->BA", int(result["control_count"]), int(result["control_n"]), CONTROL_COLOR),
    ]
    bar_x = x + 108
    bar_w = w - 252
    bar_h = 12
    for idx, (label, count, total, color) in enumerate(labels):
        yy = row_y + idx * 46
        frac = count / total if total else 0
        svg_text(out, x, yy + 12, label, size=15, fill=MUTED)
        svg_rect(out, bar_x, yy, bar_w, bar_h, fill="#edf1ee", rx=3)
        svg_rect(out, bar_x, yy, bar_w * frac, bar_h, fill=color, rx=3)
        svg_text(out, bar_x + bar_w + 20, yy + 12, f"{count}/{total}", size=14, weight=800)
        svg_text(out, x + w, yy + 12, pct(count, total), size=14, weight=800, fill=color, anchor="end")
    if p_label:
        svg_text(out, bar_x, row_y + 104, format_p(float(result["fisher_p"])), size=14, fill=MUTED)


def draw_distance_plot(
    out: list[str],
    x: float,
    y: float,
    w: float,
    h: float,
    groups: list[dict[str, object]],
) -> None:
    svg_text(out, x, y, "Source-insertion distance, same chromosome", size=20, weight=800)
    plot_x = x + 86
    plot_y = y + 46
    plot_w = w - 112
    plot_h = h - 94
    axis_y = plot_y + plot_h
    min_log, max_log = 2.0, 8.5

    def scale(value: float) -> float:
        return plot_x + (math.log10(max(value, 1.0)) - min_log) / (max_log - min_log) * plot_w

    def yscale(value: float, max_fraction: float) -> float:
        return axis_y - min(max(value, 0.0), max_fraction) / max_fraction * plot_h

    bin_edges = [10**value for value in [2, 3, 4, 5, 6, 7, 8]]
    bin_labels = ["0.1-1 kb", "1-10 kb", "10-100 kb", "0.1-1 Mb", "1-10 Mb", "10-100 Mb"]
    subsets: list[tuple[str, str, str, list[dict[str, object]]]] = []
    for group_key, label, color in [
        ("AB->BA", "AB->BA", ABBA_COLOR),
        ("filtered non-AB->BA", "non-AB->BA", CONTROL_COLOR),
    ]:
        subset = [row for row in groups if row["group"] == group_key and row["same_chrom"] and row["distance_bp"] is not None]
        subsets.append((group_key, label, color, subset))

    max_fraction = 0.01
    binned: dict[str, list[int]] = {}
    for group_key, _label, _color, subset in subsets:
        counts = [0] * (len(bin_edges) - 1)
        for row in subset:
            distance = float(row["distance_bp"])
            for idx in range(len(bin_edges) - 1):
                if bin_edges[idx] <= distance < bin_edges[idx + 1]:
                    counts[idx] += 1
                    break
        binned[group_key] = counts
        denom = max(len(subset), 1)
        max_fraction = max(max_fraction, max(count / denom for count in counts))
    y_max = max(0.25, math.ceil(max_fraction * 10) / 10)

    svg_text(out, plot_x - 58, plot_y - 12, "fraction", size=13, fill=MUTED)
    for tick in [0.0, y_max / 2, y_max]:
        ty = yscale(tick, y_max)
        svg_line(out, plot_x, ty, plot_x + plot_w, ty, stroke=GRID if tick else LINE, sw=1)
        svg_text(out, plot_x - 10, ty + 4, f"{tick * 100:.0f}%", size=12, fill=MUTED, anchor="end")

    for idx, label in enumerate(bin_labels):
        tx = (scale(bin_edges[idx]) + scale(bin_edges[idx + 1])) / 2
        svg_line(out, tx, plot_y, tx, axis_y, stroke=GRID, sw=1)
        svg_text(out, tx, axis_y + 22, label, size=12, fill=MUTED, anchor="middle")

    svg_line(out, plot_x, plot_y, plot_x, axis_y, stroke=LINE, sw=1.2)
    svg_line(out, plot_x, axis_y, plot_x + plot_w, axis_y, stroke=LINE, sw=1.2)

    bar_w = 20
    offsets = {"AB->BA": -13, "filtered non-AB->BA": 13}
    for group_key, _label, color, subset in subsets:
        counts = binned[group_key]
        denom = max(len(subset), 1)
        for idx, count in enumerate(counts):
            left = scale(bin_edges[idx])
            right = scale(bin_edges[idx + 1])
            center = (left + right) / 2
            frac = count / denom
            top = yscale(frac, y_max)
            svg_rect(out, center + offsets[group_key] - bar_w / 2, top, bar_w, axis_y - top, fill=color, rx=2)

    legend_x = plot_x + plot_w - 184
    legend_y = plot_y - 19
    svg_rect(out, legend_x, legend_y - 9, 13, 8, fill=ABBA_COLOR, rx=2)
    svg_text(out, legend_x + 19, legend_y, "AB->BA", size=13, fill=MUTED)
    svg_rect(out, legend_x + 78, legend_y - 9, 13, 8, fill=CONTROL_COLOR, rx=2)
    svg_text(out, legend_x + 97, legend_y, "non-AB->BA", size=13, fill=MUTED)


def draw_filter_table(
    out: list[str],
    x: float,
    y: float,
    w: float,
    rows: list[dict[str, str]],
) -> None:
    if not rows:
        return

    display_labels = {
        "source-resolved order": "50-5,000 bp insertion with hg38 source",
        "strict map": "95% identity and coverage with source",
        "sequence/ref QC": "No low-complexity insertion or N-rich source",
        "unique source sequence": "Unique source sequence",
        "no VCF repeat annotation": "Not overlapping transposons or simple repeats",
        "merge same insertion + similar allele": "Merge same insertion point + similar allele",
    }

    panel_h = 294
    svg_rect(out, x, y, w, panel_h, fill="#ffffff", stroke=LINE, sw=1.1, rx=6)
    svg_text(out, x + 22, y + 37, "A", size=20, weight=800)
    svg_text(out, x + 56, y + 37, "Filtering of source-resolved insertions", size=21, weight=800)

    table_x = x + 32
    header_y = y + 72
    filter_x = table_x
    all_x = x + w - 514
    abba_x = x + w - 360
    frac_x = x + w - 205
    bar_x = x + w - 154
    bar_w = 108
    row_h = 31

    svg_text(out, filter_x, header_y, "Filter", size=14, fill=INK, weight=800)
    svg_text(out, all_x, header_y, "All insertions", size=14, fill=INK, weight=800, anchor="end")
    svg_text(out, abba_x, header_y, "AB->BA", size=14, fill=INK, weight=800, anchor="end")
    svg_text(out, frac_x, header_y, "Fraction", size=14, fill=INK, weight=800, anchor="end")
    svg_line(out, table_x, header_y + 13, x + w - 32, header_y + 13, stroke=LINE, sw=1.1)

    fractions: list[float] = []
    for row in rows:
        if row["step"] == "merge same insertion + similar allele":
            denom = int(float(row["denominator_merged_similar_allele_clusters"]))
            abba = int(float(row["abba_merged_similar_allele_clusters"]))
        else:
            denom = int(float(row["denominator_unique_alleles"]))
            abba = int(float(row["abba_unique_alleles"]))
        if denom:
            fractions.append(abba / denom)
    max_fraction = max(fractions) if fractions else 1.0

    for idx, row in enumerate(rows):
        yy = header_y + 39 + idx * row_h
        is_final = idx == len(rows) - 1
        if is_final:
            svg_rect(out, table_x - 10, yy - 18, w - 44, 28, fill="#f3f7f5", stroke=LINE, sw=0.8, rx=5)
        elif idx > 0:
            svg_line(out, table_x, yy - 22, x + w - 32, yy - 22, stroke=GRID, sw=0.8)

        if row["step"] == "merge same insertion + similar allele":
            denom = int(float(row["denominator_merged_similar_allele_clusters"]))
            abba = int(float(row["abba_merged_similar_allele_clusters"]))
        else:
            denom = int(float(row["denominator_unique_alleles"]))
            abba = int(float(row["abba_unique_alleles"]))
        fraction = abba / denom if denom else 0.0
        label = display_labels.get(row["step"], row["step"])
        svg_text(out, filter_x, yy, label, size=14.5, weight=800 if is_final else 600, fill=INK)
        svg_text(out, all_x, yy, f"{denom:,}", size=16, weight=800, anchor="end")
        svg_text(out, abba_x, yy, f"{abba:,}", size=16, weight=800, fill=ABBA_COLOR, anchor="end")
        svg_text(out, frac_x, yy, f"{100 * fraction:.1f}%", size=16, weight=800, fill=ABBA_COLOR, anchor="end")
        svg_rect(out, bar_x, yy - 10, bar_w, 7, fill="#edf1ee", rx=2)
        svg_rect(out, bar_x, yy - 10, bar_w * fraction / max_fraction, 7, fill=ABBA_COLOR, rx=2)


def draw_source_lanes(
    out: list[str],
    x: float,
    y: float,
    w: float,
    h: float,
    groups: list[dict[str, object]],
    chrom_lengths: dict[str, int],
) -> None:
    svg_text(out, x, y, "B", size=20, weight=800)
    svg_text(out, x + 34, y, "AB->BA source and insertion locations", size=20, weight=800)
    plot_x, plot_y = x + 64, y + 36
    plot_w = w - 78
    row_h = (h - 78) / len(PRIMARY_CHROMS)
    source_offset = 4.5
    insertion_offset = -4.5

    abba_rows = [row for row in groups if row["group"] == "AB->BA"]

    def scale(chrom: str, value: float) -> float:
        return plot_x + min(max(value / chrom_lengths[chrom], 0.0), 1.0) * plot_w

    for idx, chrom in enumerate(PRIMARY_CHROMS):
        cy = plot_y + idx * row_h + row_h / 2
        svg_text(out, plot_x - 11, cy + 4, chrom, size=13, fill=MUTED, anchor="end")
        svg_line(out, plot_x, cy, plot_x + plot_w, cy, stroke="#b9c3bd", sw=1)

        for row in abba_rows:
            insertion_x = scale(chrom, int(row["pos"])) if row["chrom"] == chrom else None
            source_x = scale(chrom, float(row["source_mid"])) if row["source_chrom"] == chrom else None
            insertion_y = cy + insertion_offset
            source_y = cy + source_offset
            if insertion_x is not None and source_x is not None:
                svg_line(out, insertion_x, insertion_y, source_x, source_y, stroke=ABBA_COLOR, sw=0.8)
            if insertion_x is not None:
                out.append(f'<circle cx="{insertion_x:.1f}" cy="{insertion_y:.1f}" r="2.7" fill="{ABBA_COLOR}" opacity="0.82"/>')
            if source_x is not None:
                out.append(f'<circle cx="{source_x:.1f}" cy="{source_y:.1f}" r="2.7" fill="{ABBA_COLOR}" opacity="0.82"/>')

    svg_text(out, plot_x, y + h - 18, "top: insertion position; bottom: source midpoint", size=13, fill=MUTED)


def write_svg(
    path: Path,
    groups: list[dict[str, object]],
    chrom_lengths: dict[str, int],
    chrom_offsets: dict[str, int],
    summary: dict[str, object],
    filter_summary: list[dict[str, str]],
) -> None:
    width, height = 1600, 1220
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
    ]
    svg_rect(out, 0, 0, width, height, fill=BG)

    draw_filter_table(out, 54, 42, 1496, filter_summary)

    draw_source_lanes(out, 54, 378, 575, 690, groups, chrom_lengths)
    draw_fraction_bars(out, 700, 396, 390, "Same chromosome", summary["same_chrom"])
    draw_fraction_bars(out, 1160, 396, 390, "Same orientation, same chromosome", summary["same_orientation"])
    draw_distance_plot(out, 700, 632, 850, 255, groups)

    mh = summary["best_mh"]
    draw_fraction_bars(out, 700, 990, 390, str(mh["metric"]), mh, p_label=False)
    svg_text(out, 700, 1154, f"Fisher {format_p(float(mh['fisher_p']))}; OR={float(mh['odds_ratio_haldane']):.1f}", size=14, fill=MUTED)

    abba_n = sum(row["group"] == "AB->BA" for row in groups)
    control_n = sum(row["group"] != "AB->BA" for row in groups)
    svg_rect(out, 1160, 982, 390, 180, fill="#f5f8f7", stroke=LINE, sw=1, rx=6)
    svg_text(out, 1186, 1022, "Groups compared", size=20, weight=800)
    svg_text(out, 1186, 1060, f"AB->BA: {abba_n} merged insertions", size=17, fill=ABBA_COLOR, weight=800)
    svg_text(out, 1186, 1096, f"Filtered non-AB->BA: {control_n}", size=17, fill=MUTED, weight=800)
    svg_text(out, 1186, 1134, "Distance and orientation use same-chromosome events only.", size=13.5, fill=MUTED)

    out.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--merged-clusters", type=Path, default=Path("reports/panels/figure_abba_matched_denominator_funnel_merged_clusters.tsv"))
    parser.add_argument("--filter-summary", type=Path, default=Path("reports/panels/figure_abba_matched_denominator_funnel.tsv"))
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--out-prefix", type=Path, default=Path("reports/panels/figure_population_summary_contrasts"))
    args = parser.parse_args()

    groups = read_groups(args.merged_clusters)
    chrom_lengths = read_chrom_lengths(args.raw_dir)
    chrom_offsets: dict[str, int] = {}
    running = 0
    for chrom in PRIMARY_CHROMS:
        chrom_offsets[chrom] = running
        running += chrom_lengths[chrom]

    add_microhomology(groups, args.raw_dir)
    summary_rows, summary = summarize(groups)
    filter_summary = read_filter_summary(args.filter_summary)

    group_tsv = args.out_prefix.with_name(args.out_prefix.name + "_groups.tsv")
    stats_tsv = args.out_prefix.with_name(args.out_prefix.name + "_stats.tsv")
    write_group_tsv(group_tsv, groups, chrom_offsets)
    write_tsv(stats_tsv, summary_rows)
    write_svg(args.out_prefix.with_suffix(".svg"), groups, chrom_lengths, chrom_offsets, summary, filter_summary)

    print(f"groups={len(groups)} abba={sum(row['group'] == 'AB->BA' for row in groups)} non_abba={sum(row['group'] != 'AB->BA' for row in groups)}")
    print(f"best_mh={summary['best_mh']['metric']} p={summary['best_mh']['fisher_p']:.6g}")
    print(f"wrote={args.out_prefix.with_suffix('.svg')}")
    print(f"wrote={stats_tsv}")
    print(f"wrote={group_tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
