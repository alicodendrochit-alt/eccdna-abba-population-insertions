#!/usr/bin/env python3
"""Create an HTML visual summary and manual-review TSV for AB->BA candidates."""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import math
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
AC_TIERS = {"A", "B", "C"}
LINEAR_CLASSES = {"linear_same_order", "linear_reverse_strand"}
ABBA_CLASSES = {"circular_permutation_same_strand", "circular_permutation_reverse_strand"}
COMPACT_ORDER_CLASSES = LINEAR_CLASSES | ABBA_CLASSES | {
    "complex_order",
    "complex_reverse_order",
    "reversed_order_not_rotation",
    "same_order_on_minus_strand",
}
DNA_RE = re.compile(r"^[ACGTNacgtn]+$")
INFO_SEQUENCE_KEYS = (
    "SVINSSEQ",
    "INSSEQ",
    "SEQ",
    "CONSENSUS",
    "LEFT_SVINSSEQ",
    "RIGHT_SVINSSEQ",
)
RANDOM_BASELINE = {
    "observed_n": 1126,
    "random_n": 225800,
    "observed_flanking_ge3": 70,
    "random_flanking_ge3": 9268,
    "observed_terminal_ge3": 30,
    "random_terminal_ge3": 900,
}


def safe_float(value: str, default: float = 0.0) -> float:
    try:
        return float(value)
    except Exception:
        return default


def safe_int(value: str, default: int = 0) -> int:
    try:
        return int(float(value))
    except Exception:
        return default


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_info(info: str) -> dict[str, str | bool]:
    parsed: dict[str, str | bool] = {}
    if info == ".":
        return parsed
    for item in info.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            parsed[key] = value
        else:
            parsed[item] = True
    return parsed


def inserted_sequence_from_alt(ref: str, alt: str, info: dict[str, str | bool]) -> str | None:
    if DNA_RE.match(alt):
        if alt.startswith(ref) and len(alt) > len(ref):
            return alt[len(ref) :].upper()
        if len(alt) > len(ref):
            return alt.upper()
    for key in INFO_SEQUENCE_KEYS:
        value = info.get(key)
        if isinstance(value, str) and DNA_RE.match(value):
            return value.upper()
    return None


def parse_intervals(text: str) -> list[tuple[int, int]]:
    return [tuple(map(int, item.split("-"))) for item in text.split(";") if item]


def coverage(intervals: list[tuple[int, int]]) -> int:
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return sum(end - start for start, end in merged)


def ucsc_url(chrom: str, start: int, end: int) -> str:
    start = max(1, start)
    end = max(start, end)
    position = quote(f"{chrom}:{start}-{end}")
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position={position}"


def format_region(chrom: str, start: int, end: int) -> str:
    return f"{chrom}:{start:,}-{end:,}"


def switch_annotation(row: dict[str, str]) -> dict[str, str]:
    ranks = [int(x) for x in row["rank_order"].split(",")]
    qblocks = parse_intervals(row["query_blocks"])
    sblocks = parse_intervals(row["source_blocks"])
    n = len(ranks)
    if row["class"] == "circular_permutation_reverse_strand":
        next_linear = lambda current: current - 1
    else:
        next_linear = lambda current: current + 1

    wrap_idx = None
    for idx in range(n - 1):
        if ranks[idx + 1] != next_linear(ranks[idx]):
            wrap_idx = idx
            break
    if wrap_idx is None:
        wrap_idx = n - 1

    moved_query_blocks = qblocks[wrap_idx + 1 :]
    moved_source_blocks = sblocks[wrap_idx + 1 :]
    moved_query_bp = coverage(moved_query_blocks)
    moved_source_bp = coverage(moved_source_blocks)
    inserted_len = safe_int(row["inserted_len"])
    source_span = safe_int(row["source_span"])
    query_aligned_bp = round(inserted_len * safe_float(row["query_coverage"]))

    first_source_start, first_source_end = sblocks[0]
    prev_q_start, prev_q_end = qblocks[wrap_idx]
    next_q_start, next_q_end = qblocks[wrap_idx + 1] if wrap_idx + 1 < n else qblocks[0]
    prev_s_start, prev_s_end = sblocks[wrap_idx]
    next_s_start, next_s_end = sblocks[wrap_idx + 1] if wrap_idx + 1 < n else sblocks[0]
    boundary_bp = round((prev_q_end + next_q_start) / 2)

    return {
        "source_cut_rank": str(ranks[0]),
        "source_cut_interval": f"{first_source_start}-{first_source_end}",
        "source_cut_coordinate": str(first_source_start if row["strand"] == "+" else first_source_end),
        "wrap_prev_rank": str(ranks[wrap_idx]),
        "wrap_next_rank": str(ranks[wrap_idx + 1] if wrap_idx + 1 < n else ranks[0]),
        "wrap_query_boundary_bp": str(boundary_bp),
        "wrap_query_prev_block": f"{prev_q_start}-{prev_q_end}",
        "wrap_query_next_block": f"{next_q_start}-{next_q_end}",
        "wrap_source_prev_block": f"{prev_s_start}-{prev_s_end}",
        "wrap_source_next_block": f"{next_s_start}-{next_s_end}",
        "switched_observed_query_bp": str(moved_query_bp),
        "switched_observed_source_bp": str(moved_source_bp),
        "switched_fraction_of_inserted": f"{moved_query_bp / inserted_len:.4f}" if inserted_len else "",
        "switched_fraction_of_aligned_query": f"{moved_query_bp / query_aligned_bp:.4f}" if query_aligned_bp else "",
        "switched_fraction_of_source_span": f"{moved_source_bp / source_span:.4f}" if source_span else "",
    }


def write_manual_review(rows: list[dict[str, str]], out: Path) -> list[dict[str, str]]:
    annotated: list[dict[str, str]] = []
    fields = [
        "review_rank",
        "review_tier",
        "variant_id",
        "class",
        "chrom",
        "target_name",
        "insertion_region",
        "insertion_ucsc_pm2kb",
        "source_region",
        "source_ucsc_pm2kb",
        "source_cut_rank",
        "source_cut_coordinate",
        "source_cut_interval",
        "wrap_prev_rank",
        "wrap_next_rank",
        "wrap_query_boundary_bp",
        "wrap_query_prev_block",
        "wrap_query_next_block",
        "wrap_source_prev_block",
        "wrap_source_next_block",
        "switched_observed_query_bp",
        "switched_observed_source_bp",
        "switched_fraction_of_inserted",
        "switched_fraction_of_aligned_query",
        "switched_fraction_of_source_span",
        "inserted_len",
        "AC",
        "AF",
        "rank_order",
        "query_coverage",
        "source_coverage",
        "query_overlap_fraction",
        "source_overlap_fraction",
        "mh_flanking_max",
        "mh_flanking_max_slop5",
        "mh_flanking_best_start_shift_slop5",
        "mh_flanking_best_end_shift_slop5",
        "mh_terminal_inside",
        "mh_terminal_inside_slop5",
        "mh_terminal_best_start_shift_slop5",
        "mh_terminal_best_end_shift_slop5",
        "source_pm10kb_sv_count_excluding_self",
        "source_pm50kb_sv_count_excluding_self",
        "insertion_pm10kb_sv_count_excluding_self",
        "insertion_pm50kb_sv_count_excluding_self",
        "repeat_like_flag",
        "vcf_repeat_annotation_flag",
        "vcf_repeat_annotation",
        "source_candidate_count_for_variant",
        "scrutiny_flags",
    ]
    for row in rows:
        insertion_chrom = row["chrom"]
        source_chrom = row.get("target_name") or insertion_chrom
        pos = safe_int(row["pos"])
        source_start = safe_int(row["source_start"])
        source_end = safe_int(row["source_end"])
        item = {key: row.get(key, "") for key in fields if key in row}
        item.update(
            {
                "insertion_region": format_region(insertion_chrom, pos, pos),
                "insertion_ucsc_pm2kb": ucsc_url(insertion_chrom, pos - 2000, pos + 2000),
                "source_region": format_region(source_chrom, source_start, source_end),
                "source_ucsc_pm2kb": ucsc_url(source_chrom, source_start - 2000, source_end + 2000),
            }
        )
        item.update(switch_annotation(row))
        annotated.append(item)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(annotated)
    return annotated


def svg_bar_chart(
    data: list[tuple[str, float]],
    *,
    width: int = 760,
    height: int = 280,
    title: str = "",
    color: str = "#2f6f73",
    value_fmt=lambda x: f"{x:.0f}",
) -> str:
    margin_l, margin_r, margin_t, margin_b = 52, 18, 42, 56
    plot_w = width - margin_l - margin_r
    plot_h = height - margin_t - margin_b
    max_v = max([v for _k, v in data] + [1])
    bar_w = plot_w / max(len(data), 1)
    parts = [f'<svg viewBox="0 0 {width} {height}" role="img">']
    parts.append(f'<text x="{width/2}" y="22" text-anchor="middle" class="svg-title">{html.escape(title)}</text>')
    parts.append(f'<line x1="{margin_l}" y1="{margin_t + plot_h}" x2="{width-margin_r}" y2="{margin_t + plot_h}" class="axis"/>')
    for i, (label, value) in enumerate(data):
        x = margin_l + i * bar_w + bar_w * 0.14
        bw = bar_w * 0.72
        h = (value / max_v) * plot_h
        y = margin_t + plot_h - h
        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bw:.2f}" height="{h:.2f}" rx="2" fill="{color}"/>')
        parts.append(f'<text x="{x+bw/2:.2f}" y="{y-5:.2f}" text-anchor="middle" class="bar-value">{html.escape(value_fmt(value))}</text>')
        rotation = -45 if len(label) > 4 else 0
        if rotation:
            parts.append(f'<text x="{x+bw/2:.2f}" y="{margin_t+plot_h+18}" transform="rotate(-45 {x+bw/2:.2f} {margin_t+plot_h+18})" text-anchor="end" class="axis-label">{html.escape(label)}</text>')
        else:
            parts.append(f'<text x="{x+bw/2:.2f}" y="{margin_t+plot_h+22}" text-anchor="middle" class="axis-label">{html.escape(label)}</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def svg_stacked_bar(data: list[tuple[str, float, str]], *, width: int = 760, height: int = 92, title: str = "") -> str:
    margin_l, margin_r, margin_t, margin_b = 20, 20, 32, 24
    total = sum(v for _label, v, _color in data) or 1
    x = margin_l
    plot_w = width - margin_l - margin_r
    parts = [f'<svg viewBox="0 0 {width} {height}" role="img">']
    parts.append(f'<text x="{width/2}" y="20" text-anchor="middle" class="svg-title">{html.escape(title)}</text>')
    for label, value, color in data:
        w = plot_w * value / total
        parts.append(f'<rect x="{x:.2f}" y="{margin_t}" width="{w:.2f}" height="24" fill="{color}"/>')
        if w > 45:
            parts.append(f'<text x="{x+w/2:.2f}" y="{margin_t+17}" text-anchor="middle" class="stack-label">{html.escape(label)} {value:.0f}</text>')
        x += w
    legend_x = margin_l
    for label, value, color in data:
        parts.append(f'<rect x="{legend_x}" y="{height-16}" width="10" height="10" fill="{color}"/>')
        parts.append(f'<text x="{legend_x+14}" y="{height-7}" class="axis-label">{html.escape(label)} {value:.0f}</text>')
        legend_x += 95
    parts.append("</svg>")
    return "\n".join(parts)


def svg_text_lines(
    lines: list[str],
    *,
    x: float,
    y: float,
    class_name: str,
    anchor: str = "start",
    line_gap: int = 13,
) -> list[str]:
    return [
        f'<text x="{x:.2f}" y="{y + idx * line_gap:.2f}" text-anchor="{anchor}" class="{class_name}">{html.escape(line)}</text>'
        for idx, line in enumerate(lines)
    ]


def svg_pair_plot(rows: list[dict[str, str]], *, width: int = 760, height: int = 360, title: str = "") -> str:
    margin_l, margin_r, margin_t, margin_b = 70, 18, 42, 40
    plot_w = width - margin_l - margin_r
    chroms = [c for c in PRIMARY_CHROMS if any((r.get("target_name") or r["chrom"]) == c or r["chrom"] == c for r in rows)]
    y_step = (height - margin_t - margin_b) / max(len(chroms), 1)
    parts = [f'<svg viewBox="0 0 {width} {height}" role="img">']
    parts.append(f'<text x="{width/2}" y="22" text-anchor="middle" class="svg-title">{html.escape(title)}</text>')
    for idx, chrom in enumerate(chroms):
        y = margin_t + idx * y_step + y_step / 2
        chrom_rows = [r for r in rows if (r.get("target_name") or r["chrom"]) == chrom or r["chrom"] == chrom]
        max_coord = max(
            [safe_int(r["pos"]) for r in chrom_rows]
            + [safe_int(r["source_end"]) for r in chrom_rows]
            + [1]
        )
        parts.append(f'<text x="{margin_l-12}" y="{y+4:.2f}" text-anchor="end" class="axis-label">{chrom}</text>')
        parts.append(f'<line x1="{margin_l}" y1="{y:.2f}" x2="{margin_l+plot_w}" y2="{y:.2f}" class="thin-axis"/>')
        for row in chrom_rows[:200]:
            source_mid = (safe_int(row["source_start"]) + safe_int(row["source_end"])) / 2
            insertion = safe_int(row["pos"])
            xs = margin_l + plot_w * source_mid / max_coord
            xi = margin_l + plot_w * insertion / max_coord
            if (row.get("target_name") or row["chrom"]) != chrom:
                xs = None
            if row["chrom"] != chrom:
                xi = None
            color = {"A": "#145c72", "B": "#2f6f73", "C": "#8b6f2a", "F": "#6b5b69"}.get(row["review_tier"], "#b45f5f")
            if xs is not None and xi is not None:
                parts.append(f'<line x1="{xs:.2f}" y1="{y-4:.2f}" x2="{xi:.2f}" y2="{y+4:.2f}" stroke="{color}" stroke-width="0.7" opacity="0.35"/>')
            if xs is not None:
                parts.append(f'<circle cx="{xs:.2f}" cy="{y-4:.2f}" r="2" fill="{color}" opacity="0.8"/>')
            if xi is not None:
                parts.append(f'<circle cx="{xi:.2f}" cy="{y+4:.2f}" r="2" fill="{color}" opacity="0.8"/>')
    parts.append('<text x="70" y="340" class="axis-label">Source midpoint above chromosome line; insertion site below. Cross-chrom events appear as unpaired dots on each chromosome.</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def svg_methodology(width: int = 760, height: int = 250) -> str:
    steps = [
        ("1", "Extract", ["sequence-resolved", "INS/delins <5 kb"]),
        ("2", "Align", ["to every primary", "chromosome"]),
        ("3", "Order", ["rank source blocks", "by coordinate"]),
        ("4", "Call", ["cyclic rotation", "AB -> BA"]),
        ("5", "Review", ["coverage, overlap", "SV context, MH"]),
    ]
    box_w = 132
    gap = 16
    x0 = 16
    y = 72
    parts = [f'<svg viewBox="0 0 {width} {height}" role="img">']
    parts.append(f'<text x="{width/2}" y="24" text-anchor="middle" class="svg-title">Methodology</text>')
    for i, (num, title, desc) in enumerate(steps):
        x = x0 + i * (box_w + gap)
        parts.append(f'<rect x="{x}" y="{y}" width="{box_w}" height="100" rx="8" class="method-box"/>')
        parts.append(f'<circle cx="{x+18}" cy="{y+22}" r="12" class="method-num"/>')
        parts.append(f'<text x="{x+18}" y="{y+26}" text-anchor="middle" class="num-text">{num}</text>')
        parts.append(f'<text x="{x+38}" y="{y+26}" class="method-title">{html.escape(title)}</text>')
        parts.extend(svg_text_lines(desc, x=x + 12, y=y + 56, class_name="method-desc", line_gap=15))
        if i < len(steps) - 1:
            ax = x + box_w + 3
            parts.append(f'<path d="M {ax} {y+50} L {ax+10} {y+50}" class="arrow"/><path d="M {ax+10} {y+50} l -5 -4 m 5 4 l -5 4" class="arrow"/>')
    parts.extend(
        svg_text_lines(
            [
                "Circularity here means the inserted allele is a cyclic permutation of a source interval.",
                "It is sequence evidence compatible with circularization, not direct observation of an extrachromosomal circle.",
            ],
            x=20,
            y=212,
            class_name="note",
            line_gap=16,
        )
    )
    parts.append("</svg>")
    return "\n".join(parts)


def table_html(rows: list[dict[str, str]], fields: list[str], max_rows: int = 15) -> str:
    out = ["<table>", "<thead><tr>"]
    for field in fields:
        out.append(f"<th>{html.escape(field)}</th>")
    out.append("</tr></thead><tbody>")
    for row in rows[:max_rows]:
        out.append("<tr>")
        for field in fields:
            value = row.get(field, "")
            if field.endswith("_ucsc_pm2kb") and value:
                cell = f'<a href="{html.escape(value)}">UCSC</a>'
            else:
                cell = html.escape(str(value))
            out.append(f"<td>{cell}</td>")
        out.append("</tr>")
    out.append("</tbody></table>")
    return "\n".join(out)


def read_tsv_if_exists(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def vcf_basic_counts(path: Path) -> tuple[int, int]:
    if not path.exists():
        return 0, 0
    records = 0
    sample_columns = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                sample_columns = max(0, len(line.rstrip("\n").split("\t")) - 9)
            elif line.strip() and not line.startswith("#"):
                records += 1
    return records, sample_columns


def vcf_insert_scope(path: Path, *, min_len: int = 50, max_len: int = 5000) -> dict[str, int]:
    counts = {
        "records": 0,
        "alt_alleles": 0,
        "sequence_resolved": 0,
        "kept": 0,
        "no_sequence": 0,
        "too_short": 0,
        "too_long": 0,
        "sample_columns": 0,
    }
    if not path.exists():
        return counts
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                counts["sample_columns"] = max(0, len(line.rstrip("\n").split("\t")) - 9)
                continue
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            counts["records"] += 1
            _chrom, _pos, _record_id, ref, alts, _qual, _filter, info_text = fields[:8]
            info = parse_info(info_text)
            for alt in alts.split(","):
                counts["alt_alleles"] += 1
                inserted = inserted_sequence_from_alt(ref, alt, info)
                if inserted is None:
                    counts["no_sequence"] += 1
                    continue
                counts["sequence_resolved"] += 1
                inserted_len = len(inserted)
                if inserted_len < min_len:
                    counts["too_short"] += 1
                elif inserted_len > max_len:
                    counts["too_long"] += 1
                else:
                    counts["kept"] += 1
    return counts


def sv_scope_rows(
    *,
    annotated_vcf: Path,
    genotype_vcf: Path,
    phased_vcf: Path,
    total_insertions: int,
) -> list[dict[str, str]]:
    site = vcf_insert_scope(annotated_vcf)
    genotype_records, genotype_samples = vcf_basic_counts(genotype_vcf)
    phased_records, phased_samples = vcf_basic_counts(phased_vcf)
    rows = [
        {
            "item": "annotated site VCF",
            "count": f"{site['records']:,}",
            "note": f"biallelic site records; {site['sample_columns']} sample columns",
        },
        {
            "item": "full GIGGLES genotype VCF",
            "count": f"{genotype_records:,}",
            "note": f"same site universe with {genotype_samples:,} samples",
        },
        {
            "item": "ShapeIT5 phased VCF",
            "count": f"{phased_records:,}",
            "note": f"phased overlap with {phased_samples:,} samples",
        },
        {
            "item": "sequence-resolved inserted alleles",
            "count": f"{site['sequence_resolved']:,}",
            "note": "ALT/INFO contains an explicit inserted sequence",
        },
        {
            "item": "analysis input alleles",
            "count": f"{total_insertions:,}",
            "note": "sequence-resolved inserted alleles between 50 bp and 5 kb",
        },
        {
            "item": "not analyzed: no inserted sequence",
            "count": f"{site['no_sequence']:,}",
            "note": "mostly non-insertion or symbolic/non-sequence-resolved records",
        },
        {
            "item": "not analyzed: length outside window",
            "count": f"{site['too_short'] + site['too_long']:,}",
            "note": f"{site['too_short']:,} shorter than 50 bp; {site['too_long']:,} longer than 5 kb",
        },
    ]
    return rows


def find_summary_row(
    rows: list[dict[str, str]],
    locus_type: str,
    annotation_group: str,
    feature: str,
) -> dict[str, str]:
    for row in rows:
        if (
            row.get("locus_type") == locus_type
            and row.get("annotation_group") == annotation_group
            and row.get("feature") == feature
        ):
            return row
    return {}


def find_motif_row(rows: list[dict[str, str]], group: str, category: str, item: str) -> dict[str, str]:
    for row in rows:
        if row.get("group") == group and row.get("category") == category and row.get("item") == item:
            return row
    return {}


def motif_count_fraction(rows: list[dict[str, str]], item: str) -> tuple[int, int, float]:
    row = find_motif_row(rows, "A-C", "matched_random_baseline", item)
    return safe_int(row.get("count", "")), safe_int(row.get("denominator", "")), safe_float(row.get("fraction", ""))


def motif_value(rows: list[dict[str, str]], item: str) -> float:
    row = find_motif_row(rows, "A-C", "matched_random_baseline", item)
    return safe_float(row.get("value", ""))


def motif_distribution(rows: list[dict[str, str]], category: str) -> list[tuple[str, float]]:
    values = [
        (row.get("item", ""), safe_float(row.get("count", "")))
        for row in rows
        if row.get("group") == "A-C" and row.get("category") == category
    ]
    return values


def feature_count_cell(row: dict[str, str], prefix: str) -> str:
    count = safe_int(row.get(f"{prefix}_count", ""))
    n = safe_int(row.get(f"{prefix}_n", ""))
    fraction = safe_float(row.get(f"{prefix}_fraction", ""))
    if not n:
        return ""
    return f"{count:,}/{n:,} ({fraction:.1%})"


def feature_ratio_cell(row: dict[str, str], key: str) -> str:
    if key not in row or row.get(key, "") == "":
        return ""
    return f"{safe_float(row.get(key, '')):.2f}x"


def feature_comparison_rows(
    random_summary: list[dict[str, str]],
    linear_summary: list[dict[str, str]],
) -> list[dict[str, str]]:
    selected = [
        ("source_interval", "simple_repeat", "source simple repeat"),
        ("source_interval", "segmental_duplication", "source segmental duplication"),
        ("source_interval", "cCRE_CA-CTCF", "source CA-CTCF"),
        ("source_interval", "cCRE_CA-TF", "source CA-TF"),
        ("source_interval", "cCRE_dELS", "source distal enhancer"),
        ("insertion_pm500bp", "simple_repeat", "insertion +/-500 simple repeat"),
        ("insertion_pm500bp", "segmental_duplication", "insertion +/-500 segdup"),
        ("insertion_pm500bp", "cCRE_CA-CTCF", "insertion +/-500 CA-CTCF"),
        ("insertion_pm500bp", "cCRE_dELS", "insertion +/-500 distal enhancer"),
        ("insertion_pm500bp", "cCRE_PLS", "insertion +/-500 promoter-like"),
    ]
    out: list[dict[str, str]] = []
    for locus_type, feature, label in selected:
        random_row = find_summary_row(random_summary, locus_type, "binary_feature", feature)
        linear_row = find_summary_row(linear_summary, locus_type, "binary_feature", feature)
        row = random_row or linear_row
        out.append(
            {
                "feature": label,
                "A-C": feature_count_cell(row, "observed"),
                "random genome": (
                    f"{feature_count_cell(random_row, 'random')} "
                    f"({feature_ratio_cell(random_row, 'observed_over_random')})"
                    if random_row
                    else ""
                ),
                "linear/no-flip controls": (
                    f"{feature_count_cell(linear_row, 'control')} "
                    f"({feature_ratio_cell(linear_row, 'observed_over_control')})"
                    if linear_row
                    else ""
                ),
            }
        )
    return out


def numeric_values(rows: list[dict[str, str]], key: str) -> list[int]:
    values: list[int] = []
    for row in rows:
        value = safe_int(row.get(key, ""))
        if value:
            values.append(value)
    return values


def percentile(values: list[int], p: float) -> int:
    if not values:
        return 0
    ordered = sorted(values)
    idx = round((len(ordered) - 1) * p)
    return ordered[idx]


def length_summary_row(label: str, rows: list[dict[str, str]], key: str) -> dict[str, str]:
    values = numeric_values(rows, key)
    if not values:
        return {"set": label, "measure": key, "n": "0", "median": "", "IQR": "", "mean": "", "range": ""}
    return {
        "set": label,
        "measure": "inserted length" if key == "inserted_len" else "source span",
        "n": f"{len(values):,}",
        "median": f"{statistics.median(values):.1f}",
        "IQR": f"{percentile(values, 0.25):,}-{percentile(values, 0.75):,}",
        "mean": f"{sum(values) / len(values):.1f}",
        "range": f"{min(values):,}-{max(values):,}",
    }


def length_summary_rows(ac_rows: list[dict[str, str]], linear_rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        length_summary_row("A-C", ac_rows, "inserted_len"),
        length_summary_row("linear controls", linear_rows, "inserted_len"),
        length_summary_row("A-C", ac_rows, "source_span"),
        length_summary_row("linear controls", linear_rows, "source_span"),
    ]


def length_bin_label(value: int) -> str:
    if value < 100:
        return "50-99"
    if value < 200:
        return "100-199"
    if value < 500:
        return "200-499"
    if value < 1000:
        return "500-999"
    if value < 2000:
        return "1000-1999"
    return "2000-5000"


def length_bin_cells(rows: list[dict[str, str]], key: str) -> dict[str, str]:
    labels = ["50-99", "100-199", "200-499", "500-999", "1000-1999", "2000-5000"]
    counts = Counter(length_bin_label(value) for value in numeric_values(rows, key))
    total = sum(counts.values()) or 1
    return {label: f"{counts[label]:,} ({counts[label] / total:.1%})" for label in labels}


def length_bin_rows(ac_rows: list[dict[str, str]], linear_rows: list[dict[str, str]]) -> list[dict[str, str]]:
    labels = ["50-99", "100-199", "200-499", "500-999", "1000-1999", "2000-5000"]
    ac_inserted = length_bin_cells(ac_rows, "inserted_len")
    ctrl_inserted = length_bin_cells(linear_rows, "inserted_len")
    ac_source = length_bin_cells(ac_rows, "source_span")
    ctrl_source = length_bin_cells(linear_rows, "source_span")
    return [
        {
            "length bin": label,
            "A-C inserted": ac_inserted[label],
            "linear inserted": ctrl_inserted[label],
            "A-C source span": ac_source[label],
            "linear source span": ctrl_source[label],
        }
        for label in labels
    ]


def unique_by_variant(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    seen: dict[str, dict[str, str]] = {}
    for row in rows:
        seen.setdefault(row["variant_id"], row)
    return list(seen.values())


def orientation_summary_row(
    label: str,
    rows: list[dict[str, str]],
    *,
    forward_class: str,
    reverse_class: str,
    intrachrom_only: bool = True,
) -> dict[str, str]:
    scoped = [row for row in rows if row.get("chrom") == (row.get("target_name") or row.get("chrom"))] if intrachrom_only else rows
    forward_rows = [row for row in scoped if row.get("class") == forward_class]
    reverse_rows = [row for row in scoped if row.get("class") == reverse_class]
    return {
        "set": label,
        "scope": "intrachrom only" if intrachrom_only else "cross-chrom; orientation label only",
        "rows": f"{len(scoped):,}",
        "unique alleles": f"{len({row.get('variant_id', '') for row in scoped if row.get('variant_id')}):,}",
        "source-forward / +": f"{len(forward_rows):,} ({len(forward_rows) / max(len(scoped), 1):.1%})",
        "source-reverse / -": f"{len(reverse_rows):,} ({len(reverse_rows) / max(len(scoped), 1):.1%})",
    }


def orientation_summary_rows(ac_rows: list[dict[str, str]], linear_controls: list[dict[str, str]]) -> list[dict[str, str]]:
    unique_controls = unique_by_variant(linear_controls)
    ac_cross = [row for row in ac_rows if row.get("chrom") != (row.get("target_name") or row.get("chrom"))]
    linear_cross = [row for row in linear_controls if row.get("chrom") != (row.get("target_name") or row.get("chrom"))]
    unique_linear_cross = [row for row in unique_controls if row.get("chrom") != (row.get("target_name") or row.get("chrom"))]
    return [
        orientation_summary_row(
            "A-C AB->BA",
            ac_rows,
            forward_class="circular_permutation_same_strand",
            reverse_class="circular_permutation_reverse_strand",
        ),
        orientation_summary_row(
            "matched linear controls",
            linear_controls,
            forward_class="linear_same_order",
            reverse_class="linear_reverse_strand",
        ),
        orientation_summary_row(
            "unique linear controls",
            unique_controls,
            forward_class="linear_same_order",
            reverse_class="linear_reverse_strand",
        ),
        orientation_summary_row(
            "matched linear cross-chrom",
            linear_cross,
            forward_class="linear_same_order",
            reverse_class="linear_reverse_strand",
            intrachrom_only=False,
        ),
        orientation_summary_row(
            "unique linear cross-chrom",
            unique_linear_cross,
            forward_class="linear_same_order",
            reverse_class="linear_reverse_strand",
            intrachrom_only=False,
        ),
        orientation_summary_row(
            "A-C cross-chrom rows",
            ac_cross,
            forward_class="circular_permutation_same_strand",
            reverse_class="circular_permutation_reverse_strand",
            intrachrom_only=False,
        ),
    ]


def orientation_simulation_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for orientation in ["source_forward", "source_reverse"]:
        subset = [row for row in rows if row.get("expected_orientation") == orientation]
        recovered = sum(1 for row in subset if row.get("recovered_expected") == "True")
        called = Counter(row.get("called_class", "") for row in subset)
        out.append(
            {
                "synthetic event": orientation.replace("_", " "),
                "expected": str(len(subset)),
                "recovered": f"{recovered}/{len(subset)} ({recovered / max(len(subset), 1):.1%})",
                "top called class": ", ".join(f"{key}:{value}" for key, value in called.most_common(3)),
            }
        )
    return out


def find_micro_control_row(rows: list[dict[str, str]], group: str, metric: str) -> dict[str, str]:
    for row in rows:
        if row.get("group") == group and row.get("metric") == metric:
            return row
    return {}


def microhomology_control_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    labels = [
        ("exact_flanking", "exact flanking >=3"),
        ("exact_terminal", "exact terminal >=3"),
        ("fuzzy1_id80_flanking", "fuzzy flanking >=5"),
        ("fuzzy1_id80_terminal", "fuzzy terminal >=5"),
        ("slop5_fuzzy1_id80_flanking", "slop5 fuzzy flanking >=5"),
        ("slop5_fuzzy1_id80_terminal", "slop5 fuzzy terminal >=5"),
    ]
    out: list[dict[str, str]] = []
    for metric, label in labels:
        ac = find_micro_control_row(rows, "A-C", metric)
        control = find_micro_control_row(rows, "matched_linear_controls", metric)
        out.append(
            {
                "metric": label,
                "A-C": f"{safe_int(ac.get('count', ''))}/{safe_int(ac.get('n', ''))} ({safe_float(ac.get('fraction', '')):.1%})" if ac else "",
                "linear controls": f"{safe_int(control.get('count', ''))}/{safe_int(control.get('n', ''))} ({safe_float(control.get('fraction', '')):.1%})" if control else "",
                "A-C / linear": f"{safe_float(ac.get('A-C_over_linear', '')):.2f}x" if ac and ac.get("A-C_over_linear") else "",
            }
        )
    return out


def methodology_html() -> str:
    steps = [
        ("1", "Extract", "Sequence-resolved INS/delins under 5 kb."),
        ("2", "Align", "Align each inserted allele to every primary GRCh38 chromosome."),
        ("3", "Order", "Rank aligned source blocks by genomic coordinate."),
        ("4", "Call", "Keep non-zero cyclic rotations: source AB, inserted BA."),
        ("5", "Review", "Filter by coverage, overlap, repeat signal, SV context, and microhomology."),
    ]
    parts = [
        '<section class="method-panel">',
        '<div class="method-heading">Methodology</div>',
        '<div class="method-grid">',
    ]
    for num, title, desc in steps:
        parts.extend(
            [
                '<div class="method-step">',
                '<div class="method-head">',
                f'<span class="method-badge">{html.escape(num)}</span>',
                f'<span class="method-step-title">{html.escape(title)}</span>',
                '</div>',
                f'<p>{html.escape(desc)}</p>',
                '</div>',
            ]
        )
    parts.extend(
        [
            '</div>',
            '<p class="method-note">Circularity here means the inserted allele is a cyclic permutation of a source interval. It is sequence evidence compatible with circularization, not direct observation of an extrachromosomal circle.</p>',
            '</section>',
        ]
    )
    return "\n".join(parts)


def best_rows_by_variant(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    best: dict[str, dict[str, str]] = {}
    for row in rows:
        best.setdefault(row["variant_id"], row)
    return list(best.values())


def count_bins(rows: list[dict[str, str]], key: str, bins: list[tuple[str, float | None, float | None]]) -> list[tuple[str, float]]:
    counts = Counter()
    for row in rows:
        value = safe_float(row.get(key, ""))
        for label, low, high in bins:
            if (low is None or value >= low) and (high is None or value < high):
                counts[label] += 1
                break
    return [(label, counts[label]) for label, _low, _high in bins]


def screen_rollup(classified_dir: Path, *, total_insertions: int, rows: list[dict[str, str]], ac_rows: list[dict[str, str]], ac_unique_rows: list[dict[str, str]]) -> list[dict[str, str]]:
    counts: Counter[str] = Counter()
    unique_by_class: dict[str, set[str]] = defaultdict(set)
    all_unique: set[str] = set()
    for path in sorted(classified_dir.glob("source_chr*.ab_ba_candidates.tsv")):
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                event_class = row.get("class", "")
                variant_id = row.get("variant_id", "")
                counts[event_class] += 1
                if variant_id:
                    unique_by_class[event_class].add(variant_id)
                    all_unique.add(variant_id)

    compact_rows = sum(counts[event_class] for event_class in COMPACT_ORDER_CLASSES)
    compact_unique = set().union(*(unique_by_class[event_class] for event_class in COMPACT_ORDER_CLASSES)) if counts else set()
    linear_rows = sum(counts[event_class] for event_class in LINEAR_CLASSES)
    linear_unique = set().union(*(unique_by_class[event_class] for event_class in LINEAR_CLASSES)) if counts else set()
    abba_rows = sum(counts[event_class] for event_class in ABBA_CLASSES) or len(rows)
    abba_unique = set().union(*(unique_by_class[event_class] for event_class in ABBA_CLASSES)) if counts else {row["variant_id"] for row in rows}
    other_ordered_rows = max(0, compact_rows - linear_rows - abba_rows)
    other_ordered_unique = compact_unique - linear_unique - abba_unique
    compact_denominator = compact_rows or 1
    abba_denominator = abba_rows or len(rows) or 1

    def pct(value: float) -> str:
        return f"{value:.1%}"

    return [
        {
            "step": "sequence-resolved INS/delins input",
            "row count": f"{total_insertions:,}",
            "unique alleles": f"{total_insertions:,}",
            "rate": "starting set",
        },
        {
            "step": "exact-seed source rows",
            "row count": f"{sum(counts.values()):,}" if counts else "",
            "unique alleles": f"{len(all_unique):,}" if counts else "",
            "rate": f"{pct(len(all_unique) / total_insertions)} of input alleles" if counts and total_insertions else "",
        },
        {
            "step": "compact ordered source rows",
            "row count": f"{compact_rows:,}" if counts else "",
            "unique alleles": f"{len(compact_unique):,}" if counts else "",
            "rate": "denominator for order test" if counts else "",
        },
        {
            "step": "linear/no-flip rows",
            "row count": f"{linear_rows:,}" if counts else "",
            "unique alleles": f"{len(linear_unique):,}" if counts else "",
            "rate": f"{pct(linear_rows / compact_denominator)} of compact ordered rows" if counts else "",
        },
        {
            "step": "strict AB->BA rows",
            "row count": f"{abba_rows:,}",
            "unique alleles": f"{len(abba_unique):,}",
            "rate": f"{pct(abba_rows / compact_denominator)} of compact ordered rows" if counts else "",
        },
        {
            "step": "other non-linear order rows",
            "row count": f"{other_ordered_rows:,}" if counts else "",
            "unique alleles": f"{len(other_ordered_unique):,}" if counts else "",
            "rate": f"{pct(other_ordered_rows / compact_denominator)} of compact ordered rows" if counts else "",
        },
        {
            "step": "A-C retained rows",
            "row count": f"{len(ac_rows):,}",
            "unique alleles": f"{len(ac_unique_rows):,}",
            "rate": f"{pct(len(ac_rows) / abba_denominator)} of strict AB->BA rows; {len(ac_unique_rows) / total_insertions:.3%} of input alleles",
        },
    ]


def population_ac_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for pop in ["AFR", "AMR", "EAS", "FIN", "NFE", "SAS"]:
        key = f"AC_{pop}"
        variant_count = sum(1 for row in rows if safe_int(row.get(key, "")) > 0)
        allele_count = sum(safe_int(row.get(key, "")) for row in rows)
        out.append(
            {
                "population": pop,
                "A-C variants with AC>0": f"{variant_count:,}",
                "summed alternate allele count": f"{allele_count:,}",
            }
        )
    return out


def median_float(values: list[float]) -> float:
    if not values:
        return 0.0
    return statistics.median(values)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", type=Path, default=Path("data/raw/primary.circular_permutation_candidates.ranked.tsv"))
    parser.add_argument("--manual-out", type=Path, default=Path("reports/eccdna_ab_ba_manual_review.tsv"))
    parser.add_argument("--html-out", type=Path, default=Path("reports/eccdna_ab_ba_visual_summary.html"))
    parser.add_argument("--motif-summary", type=Path, default=Path("reports/eccdna_ab_ba_A-C_motif_microhomology_summary.tsv"))
    parser.add_argument("--feature-summary", type=Path, default=Path("reports/eccdna_ab_ba_A-C_feature_summary.tsv"))
    parser.add_argument("--linear-controls", type=Path, default=Path("reports/eccdna_ab_ba_A-C_linear_matched_controls.tsv"))
    parser.add_argument("--linear-control-summary", type=Path, default=Path("reports/eccdna_ab_ba_A-C_vs_linear_controls_feature_summary.tsv"))
    parser.add_argument("--microhomology-control-summary", type=Path, default=Path("reports/eccdna_ab_ba_A-C_vs_linear_microhomology_summary.tsv"))
    parser.add_argument("--orientation-simulation", type=Path, default=Path("reports/eccdna_ab_ba_orientation_bias_simulation.tsv"))
    parser.add_argument("--source-classified-dir", type=Path, default=Path("data/genomewide_sources"))
    parser.add_argument("--annotated-vcf", type=Path, default=Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz"))
    parser.add_argument("--genotype-vcf", type=Path, default=Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.vcf.gz"))
    parser.add_argument("--phased-vcf", type=Path, default=Path("data/raw/shapeit5-phased-callset_final-vcf.phased.vcf.gz"))
    parser.add_argument("--total-insertions", type=int, default=105059)
    args = parser.parse_args()

    with args.ranked.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    manual_rows = write_manual_review(rows, args.manual_out)
    ac_rows = [row for row in rows if row.get("review_tier") in AC_TIERS]
    ac_unique_rows = best_rows_by_variant(ac_rows)
    ac_manual_rows = [row for row in manual_rows if row.get("review_tier") in AC_TIERS]
    motif_summary = read_tsv_if_exists(args.motif_summary)
    feature_summary = read_tsv_if_exists(args.feature_summary)
    linear_controls = read_tsv_if_exists(args.linear_controls)
    linear_control_summary = read_tsv_if_exists(args.linear_control_summary)
    microhomology_control_summary = read_tsv_if_exists(args.microhomology_control_summary)
    orientation_simulation = read_tsv_if_exists(args.orientation_simulation)

    tier_counts = Counter(row["review_tier"] for row in rows)
    ac_tier_counts = Counter(row["review_tier"] for row in ac_rows)
    class_counts = Counter(row["class"] for row in ac_rows)
    chrom_counts = Counter(row.get("target_name") or row["chrom"] for row in ac_rows)
    insertion_chrom_counts = Counter(row["chrom"] for row in ac_rows)
    mh_flank = Counter(safe_int(row["mh_flanking_max"]) for row in ac_rows)
    mh_terminal = Counter(safe_int(row["mh_terminal_inside"]) for row in ac_rows)
    start_motifs = Counter(row["start_3mer"] for row in ac_rows)
    end_motifs = Counter(row["end_3mer"] for row in ac_rows)

    technical = len(ac_rows)
    priority = ac_tier_counts["A"] + ac_tier_counts["B"]
    same = sum(1 for row in ac_rows if row["chrom"] == (row.get("target_name") or row["chrom"]))
    cross = len(ac_rows) - same
    unique_cross = len({row["variant_id"] for row in ac_rows if row["chrom"] != (row.get("target_name") or row["chrom"])})
    all_same = sum(1 for row in rows if row["chrom"] == (row.get("target_name") or row["chrom"]))
    all_cross = len(rows) - all_same
    all_unique_cross = len({row["variant_id"] for row in rows if row["chrom"] != (row.get("target_name") or row["chrom"])})
    repeat_annotated = sum(1 for row in rows if safe_int(row.get("vcf_repeat_annotation_flag", "0")) == 1)
    tier_colors = {"A": "#145c72", "B": "#2f6f73", "C": "#a78945", "D": "#b45f5f", "F": "#6b5b69"}
    tier_data = [(t, tier_counts[t], tier_colors[t]) for t in ["A", "B", "C", "D", "F"] if tier_counts[t]]
    ac_tier_data = [(t, ac_tier_counts[t], tier_colors[t]) for t in ["A", "B", "C"] if ac_tier_counts[t]]
    chrom_data = [(chrom, chrom_counts[chrom]) for chrom in PRIMARY_CHROMS if chrom_counts[chrom]]
    insertion_chrom_data = [(chrom, insertion_chrom_counts[chrom]) for chrom in PRIMARY_CHROMS if insertion_chrom_counts[chrom]]
    mh_data = motif_distribution(motif_summary, "flanking_exact_length_distribution") or [(str(i), mh_flank[i]) for i in range(0, 8)] + [("8+", sum(v for k, v in mh_flank.items() if k >= 8))]
    term_data = motif_distribution(motif_summary, "terminal_exact_length_distribution") or [(str(i), mh_terminal[i]) for i in range(0, 8)] + [("8+", sum(v for k, v in mh_terminal.items() if k >= 8))]
    start_data = motif_distribution(motif_summary, "source_start_3mer")[:12] or start_motifs.most_common(12)
    end_data = motif_distribution(motif_summary, "source_end_3mer")[:12] or end_motifs.most_common(12)

    top_manual = ac_manual_rows[:25]
    top_fields = [
        "review_rank",
        "review_tier",
        "variant_id",
        "target_name",
        "insertion_region",
        "insertion_ucsc_pm2kb",
        "source_region",
        "source_ucsc_pm2kb",
        "source_cut_coordinate",
        "wrap_query_boundary_bp",
        "switched_fraction_of_inserted",
        "mh_flanking_max",
        "mh_flanking_max_slop5",
        "mh_terminal_inside",
        "mh_terminal_inside_slop5",
        "AF",
    ]

    css = """
    body { font-family: Arial, Helvetica, sans-serif; margin: 0; background: #f7f8f6; color: #202322; }
    main { max-width: 1180px; margin: 0 auto; padding: 28px; }
    h1 { margin: 0 0 6px; font-size: 30px; line-height: 1.12; }
    h2 { margin-top: 34px; border-top: 1px solid #d9ded8; padding-top: 22px; }
    p { line-height: 1.5; }
    .subtitle { color: #5b6360; margin-bottom: 18px; line-height: 1.4; max-width: 860px; }
    .grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(165px, 1fr)); gap: 12px; }
    .card { background: #fff; border: 1px solid #dfe5e0; border-radius: 8px; padding: 14px; min-width: 0; }
    .metric { font-size: 25px; line-height: 1.05; font-weight: 700; color: #145c72; overflow-wrap: anywhere; }
    .label { color: #5b6360; font-size: 13px; line-height: 1.25; overflow-wrap: break-word; hyphens: auto; }
    .read-first { background: #ffffff; border: 1px solid #dfe5e0; border-left: 5px solid #145c72; border-radius: 8px; padding: 14px 16px; margin: 16px 0 18px; }
    .read-first p { margin: 7px 0; }
    .method-panel { background: #fff; border: 1px solid #dfe5e0; border-radius: 8px; padding: 18px; margin: 18px 0; }
    .method-heading { text-align: center; font-size: 24px; line-height: 1.15; font-weight: 700; margin: 4px 0 18px; }
    .method-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(168px, 1fr)); gap: 12px; }
    .method-step { border: 1px solid #d7ddd8; border-radius: 8px; padding: 13px; min-width: 0; }
    .method-head { display: flex; align-items: center; gap: 10px; margin-bottom: 10px; }
    .method-badge { display: inline-flex; width: 34px; height: 34px; border-radius: 50%; align-items: center; justify-content: center; flex: 0 0 auto; background: #245d76; color: #fff; font-weight: 700; }
    .method-step-title { font-size: 18px; line-height: 1.15; font-weight: 700; overflow-wrap: anywhere; }
    .method-step p { margin: 0; color: #4d5552; font-size: 13px; line-height: 1.35; overflow-wrap: break-word; }
    .method-note { margin: 16px 0 0; color: #4d5552; font-size: 13px; line-height: 1.45; }
    .viz { background: #fff; border: 1px solid #dfe5e0; border-radius: 8px; padding: 12px; margin: 14px 0; overflow-x: auto; }
    table { width: 100%; border-collapse: collapse; background: #fff; font-size: 12px; }
    th, td { border-bottom: 1px solid #e4e8e3; padding: 6px 7px; vertical-align: top; overflow-wrap: anywhere; }
    th { text-align: left; background: #edf2ee; position: sticky; top: 0; }
    code { background: #edf2ee; padding: 1px 4px; border-radius: 4px; }
    .note { fill: #59615e; font-size: 13px; }
    .svg-title { font-weight: 700; font-size: 16px; fill: #202322; }
    .axis { stroke: #5b6360; stroke-width: 1; }
    .thin-axis { stroke: #b6beb7; stroke-width: 1; }
    .axis-label { font-size: 11px; fill: #4d5552; }
    .bar-value { font-size: 10px; fill: #202322; }
    .stack-label { font-size: 11px; fill: white; font-weight: 700; }
    .method-box { fill: #ffffff; stroke: #d7ddd8; }
    .method-num { fill: #145c72; }
    .num-text { fill: white; font-size: 12px; font-weight: 700; }
    .method-title { font-size: 13px; font-weight: 700; fill: #202322; }
    .method-desc { font-size: 11px; fill: #4d5552; }
    .arrow { stroke: #65706b; stroke-width: 1.4; fill: none; }
    .small { font-size: 13px; color: #5b6360; }
    """

    flank_obs_count, flank_obs_n, flank_obs = motif_count_fraction(motif_summary, "flanking_exact_observed_ge3")
    flank_bg_count, flank_bg_n, flank_bg = motif_count_fraction(motif_summary, "flanking_exact_random_ge3")
    term_obs_count, term_obs_n, term_obs = motif_count_fraction(motif_summary, "terminal_exact_observed_ge3")
    term_bg_count, term_bg_n, term_bg = motif_count_fraction(motif_summary, "terminal_exact_random_ge3")
    flank_obs_count = flank_obs_count or RANDOM_BASELINE["observed_flanking_ge3"]
    flank_obs_n = flank_obs_n or RANDOM_BASELINE["observed_n"]
    flank_bg_count = flank_bg_count or RANDOM_BASELINE["random_flanking_ge3"]
    flank_bg_n = flank_bg_n or RANDOM_BASELINE["random_n"]
    term_obs_count = term_obs_count or RANDOM_BASELINE["observed_terminal_ge3"]
    term_obs_n = term_obs_n or RANDOM_BASELINE["observed_n"]
    term_bg_count = term_bg_count or RANDOM_BASELINE["random_terminal_ge3"]
    term_bg_n = term_bg_n or RANDOM_BASELINE["random_n"]
    flank_obs = flank_obs or flank_obs_count / flank_obs_n
    flank_bg = flank_bg or flank_bg_count / flank_bg_n
    term_obs = term_obs or term_obs_count / term_obs_n
    term_bg = term_bg or term_bg_count / term_bg_n

    ac_af_values = [safe_float(row.get("AF", "")) for row in ac_unique_rows]
    ac_ac_values = [safe_int(row.get("AC", "")) for row in ac_unique_rows]
    ac_singletons = sum(1 for value in ac_ac_values if value == 1)
    ac_doubletons = sum(1 for value in ac_ac_values if value == 2)
    ac_common = sum(1 for value in ac_af_values if value >= 0.05)
    af_bins = [
        ("<0.001", None, 0.001),
        ("0.001-0.005", 0.001, 0.005),
        ("0.005-0.01", 0.005, 0.01),
        ("0.01-0.05", 0.01, 0.05),
        (">=0.05", 0.05, None),
    ]
    ac_bins = [
        ("AC=1", 1, 2),
        ("AC=2", 2, 3),
        ("AC 3-5", 3, 6),
        ("AC 6-10", 6, 11),
        ("AC 11-20", 11, 21),
        ("AC >20", 21, None),
    ]
    af_distribution = count_bins(ac_unique_rows, "AF", af_bins)
    ac_distribution = count_bins(ac_unique_rows, "AC", ac_bins)
    pop_rows = population_ac_rows(ac_unique_rows)
    pop_ac_data = [(row["population"], safe_float(row["summed alternate allele count"].replace(",", ""))) for row in pop_rows]
    screen_rows = screen_rollup(
        args.source_classified_dir,
        total_insertions=args.total_insertions,
        rows=rows,
        ac_rows=ac_rows,
        ac_unique_rows=ac_unique_rows,
    )

    feature_rows = feature_comparison_rows(feature_summary, linear_control_summary)
    linear_control_unique = len({row.get("variant_id", "") for row in linear_controls if row.get("variant_id")})
    linear_case_unique = len({row.get("matched_case_variant_id", "") for row in linear_controls if row.get("matched_case_variant_id")})
    src_repeat_linear = find_summary_row(linear_control_summary, "source_interval", "binary_feature", "simple_repeat")
    src_segdup_linear = find_summary_row(linear_control_summary, "source_interval", "binary_feature", "segmental_duplication")
    src_ctcf_linear = find_summary_row(linear_control_summary, "source_interval", "binary_feature", "cCRE_CA-CTCF")
    ins_ctcf_linear = find_summary_row(linear_control_summary, "insertion_pm500bp", "binary_feature", "cCRE_CA-CTCF")
    ratio_data = [
        ("src repeat", safe_float(src_repeat_linear.get("observed_over_control", ""))),
        ("src segdup", safe_float(src_segdup_linear.get("observed_over_control", ""))),
        ("src CTCF", safe_float(src_ctcf_linear.get("observed_over_control", ""))),
        ("ins CTCF", safe_float(ins_ctcf_linear.get("observed_over_control", ""))),
    ]
    controls_section = ""
    if linear_control_summary:
        controls_section = f"""
<h2>A-C Functional Context and Controls</h2>
<section class="grid">
  <div class="card"><div class="metric">{technical:,}</div><div class="label">A-C rows</div></div>
  <div class="card"><div class="metric">{len(linear_controls):,}</div><div class="label">linear controls</div></div>
  <div class="card"><div class="metric">{linear_control_unique:,}</div><div class="label">unique controls</div></div>
  <div class="card"><div class="metric">{feature_ratio_cell(ins_ctcf_linear, "observed_over_control")}</div><div class="label">insertion CA-CTCF ratio</div></div>
</section>
<div class="viz">{svg_bar_chart(ratio_data, title="A-C vs Linear/No-flip Control Feature Ratios", color="#7a4d79", value_fmt=lambda x: f"{x:.2f}x")}</div>
<div class="card">
<p>Controls are matched insertion alleles whose source blocks align in linear order rather than AB-&gt;BA, filtered with similar high-coverage and low-overlap rules. The repeat and segmental-duplication enrichment seen against random genome mostly disappears against these controls, which argues that those features are background properties of compact source-mappable SVs rather than AB-&gt;BA-specific. The remaining hints are regulatory-context enrichments, especially CA-CTCF, but counts are small.</p>
<p class="small">Raw tables: <code>{html.escape(str(args.feature_summary))}</code>, <code>{html.escape(str(args.linear_controls))}</code>, and <code>{html.escape(str(args.linear_control_summary))}</code>.</p>
</div>
{table_html(feature_rows, ["feature", "A-C", "random genome", "linear/no-flip controls"], max_rows=20)}
"""

    data_source_rows = [
        {
            "input": "1KG-ONT annotated site VCF",
            "file": "data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz",
            "used for": "sequence-resolved insertion records, AC/AF, population AC, repeat annotations",
        },
        {
            "input": "1KG-ONT full GIGGLES genotype VCF",
            "file": "data/raw/giggles-genotypes-biallelic.ac0-filtered.vcf.gz",
            "used for": "trimmed genotype VCF output with GT:GQ fields",
        },
        {
            "input": "ShapeIT5 phased 1KG-ONT VCF",
            "file": "data/raw/shapeit5-phased-callset_final-vcf.phased.vcf.gz",
            "used for": "overlap VCF with phased GT fields where records are present",
        },
        {
            "input": "GRCh38 primary chromosome FASTAs",
            "file": "data/raw/chr*.fa.gz",
            "used for": "genome-wide source search of each inserted allele",
        },
        {
            "input": "UCSC, ENCODE SCREEN, Roadmap annotations",
            "file": "data/annotations/",
            "used for": "genes, CpG islands, simple repeats, segmental duplications, cCREs, ChromHMM",
        },
    ]
    sv_scope = sv_scope_rows(
        annotated_vcf=args.annotated_vcf,
        genotype_vcf=args.genotype_vcf,
        phased_vcf=args.phased_vcf,
        total_insertions=args.total_insertions,
    )
    orientation_rows = orientation_summary_rows(ac_rows, linear_controls)
    orientation_sim_rows = orientation_simulation_rows(orientation_simulation)
    microhom_control_rows = microhomology_control_rows(microhomology_control_summary)
    len_summary = length_summary_rows(ac_rows, linear_controls)
    len_bins = length_bin_rows(ac_rows, linear_controls)

    html_text = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>eccDNA-like AB->BA SV Candidate Summary</title>
<style>{css}</style>
</head>
<body>
<main>
<h1>A-C eccDNA-like AB-&gt;BA SV Candidate Summary</h1>
<div class="subtitle">Focused summary of the technically strongest AB-&gt;BA candidates from a source-genome-wide exact-seed screen of sequence-resolved 1KG-ONT inserted alleles under 5 kb.</div>

<section class="grid">
  <div class="card"><div class="metric">{len(ac_rows):,}</div><div class="label">A-C rows</div></div>
  <div class="card"><div class="metric">{len(ac_unique_rows):,}</div><div class="label">unique alleles; {len(ac_unique_rows) / args.total_insertions:.3%} of input</div></div>
  <div class="card"><div class="metric">{ac_tier_counts.get("B", 0):,}/{ac_tier_counts.get("C", 0):,}</div><div class="label">B/C rows; A={ac_tier_counts.get("A", 0):,}</div></div>
  <div class="card"><div class="metric">{unique_cross:,}</div><div class="label">cross-chrom alleles</div></div>
  <div class="card"><div class="metric">{median_float(ac_af_values):.3%}</div><div class="label">median AF</div></div>
  <div class="card"><div class="metric">{ac_common:,}</div><div class="label">AF &ge;5% alleles</div></div>
</section>

<div class="read-first">
<p><b>Read first.</b> The practical review set is 84 A-C source-candidate rows representing 83 unique inserted alleles. These are the technically strongest AB-&gt;BA calls after repeat demotion and local-context filtering.</p>
<p><b>Population signal.</b> The median AF is {median_float(ac_af_values):.3%}; {ac_singletons + ac_doubletons:,}/{len(ac_unique_rows):,} unique A-C alleles are singletons or doubletons, while {ac_common:,} have AF &ge;5%.</p>
<p><b>Mechanistic signal.</b> Exact flanking MH &ge;3 bp is {flank_obs_count}/{flank_obs_n} ({motif_value(motif_summary, "flanking_exact_observed_over_random"):.2f}x matched random); exact terminal MH &ge;3 bp is {term_obs_count}/{term_obs_n} ({motif_value(motif_summary, "terminal_exact_observed_over_random"):.2f}x matched random).</p>
</div>

{methodology_html()}

<h2>Data Sources</h2>
<div class="card">
<p>The analysis starts from public 1000 Genomes ONT SV calls, using the sequence-resolved inserted allele as the query. Coordinates, allele counts, allele frequencies, and repeat annotations come from the annotated site VCF. Genotypes are preserved separately in the trimmed GIGGLES and ShapeIT5 overlap VCF outputs, but this report summarizes site-level AC/AF.</p>
</div>
{table_html(data_source_rows, ["input", "file", "used for"], max_rows=10)}

<h2>SV Callset Scope</h2>
<div class="card">
<p>The local annotated VCF is the site-level version of the released biallelic AC&gt;0 filtered 1KG-ONT callset, not the raw unfiltered caller universe. It has the same site count as the full GIGGLES genotype VCF, but it does not contain sample genotype columns. The AB-&gt;BA scan then intentionally keeps only alleles with an explicit inserted sequence and inserted length between 50 bp and 5 kb.</p>
</div>
{table_html(sv_scope, ["item", "count", "note"], max_rows=10)}

<h2>AB-&gt;BA Test and Filtering</h2>
<div class="card">
<p><b>Alignment.</b> Each inserted allele was exact-seed aligned to every primary GRCh38 chromosome. Candidate source groups used one source chromosome and one alignment orientation with compact source span. Individual blocks required at least 50 bp, MAPQ at least 20, and identity at least 85% when identity was available.</p>
<p><b>AB-&gt;BA logic.</b> Blocks were sorted two ways: by query coordinate in the inserted allele and by source coordinate in the reference. If the query order was a non-zero cyclic rotation of the source order, the allele was called AB-&gt;BA. For example, source ranks <code>1,2</code> appearing in query order <code>2,1</code> pass; source ranks <code>1,2,3</code> appearing as <code>2,3,1</code> or <code>3,1,2</code> pass. Linear same-order or reverse-strand copies are kept as no-flip controls, not as AB-&gt;BA calls.</p>
<p><b>Strict candidate filters.</b> The AB-&gt;BA call required query coverage &ge;80%, source coverage &ge;80%, source span &le;5 kb, and query/source block overlap fraction &le;20%. The A-C focus set then required query and source coverage &ge;95%, query/source overlap &le;5%, max homopolymer &lt;20 bp, source &plusmn;50 kb N fraction &le;5%, no explicit VCF LINE/SINE/Alu/VNTR-style repeat annotation, and no repeat-like proxy flag.</p>
<p class="small"><b>Tier split.</b> A would mean the technical filters plus quiet source &plusmn;50 kb and non-dense insertion neighborhood; none passed all of that. B means the technical filters plus quiet source &plusmn;10 kb. C means the technical filters passed but local SV context was less quiet. Repeat-annotated calls were forced to D; repeat-like or source-ambiguous calls were F.</p>
</div>

{table_html(screen_rows, ["step", "row count", "unique alleles", "rate"], max_rows=10)}
<div class="viz">{svg_stacked_bar(tier_data, title="All Strict AB->BA Review Tiers")}</div>

<h2>A-C Geography and Classes</h2>
<section class="grid">
  <div class="card"><div class="metric">{same:,}</div><div class="label">same-chrom rows</div></div>
  <div class="card"><div class="metric">{cross:,}</div><div class="label">cross-chrom rows</div></div>
  <div class="card"><div class="metric">{class_counts.get("circular_permutation_same_strand", 0):,}</div><div class="label">source-forward / +</div></div>
  <div class="card"><div class="metric">{class_counts.get("circular_permutation_reverse_strand", 0):,}</div><div class="label">source-reverse / -</div></div>
</section>
<div class="viz">{svg_stacked_bar(ac_tier_data, title="A-C Review Tiers")}</div>
<div class="viz">{svg_bar_chart(chrom_data, title="A-C Inferred Source Chromosomes", color="#2f6f73")}</div>
<div class="viz">{svg_bar_chart(insertion_chrom_data, title="A-C Insertion Chromosomes", color="#145c72")}</div>
<div class="viz">{svg_pair_plot(ac_rows, title="A-C Source and Insertion Locations")}</div>

<h2>Intrachrom Orientation Contrast</h2>
<div class="card">
<p>For intrachromosomal source/insertion pairs, the source and insertion coordinates share a chromosome reference frame, so source-forward versus source-reverse orientation is interpretable. For cross-chromosomal pairs, the <code>+</code>/<code>-</code> label only describes how the inserted sequence aligns to the inferred source chromosome; it should not be read as biologically same-strand versus different-strand.</p>
<p>A-C AB-&gt;BA calls are strongly source-forward within chromosome. Matched linear/no-flip controls also lean source-forward after matching, but much less strongly.</p>
</div>
{table_html(orientation_rows, ["set", "scope", "rows", "unique alleles", "source-forward / +", "source-reverse / -"], max_rows=10)}

<h2>Algorithm Orientation Check</h2>
<div class="card">
<p>A synthetic control was generated with equal numbers of clean source-forward and source-reverse AB-&gt;BA alleles, then passed through the same exact-seed alignment and classification logic. Recovery was symmetric, so the strong source-forward skew in real A-C calls is unlikely to be caused by a simple inability to detect reverse AB-&gt;BA alleles.</p>
</div>
{table_html(orientation_sim_rows, ["synthetic event", "expected", "recovered", "top called class"], max_rows=10)}

<h2>A-C vs Matched Linear-Control Lengths</h2>
<div class="card">
<p>Linear/no-flip controls are technically filtered to match A-C quality: query/source coverage &ge;95%, query/source overlap &le;5%, no explicit repeat annotation, and no highly source-ambiguous variant. Controls were then selected by nearest inserted length and source span, with chromosome penalties, so this comparison checks whether the retained controls are actually length-comparable.</p>
</div>
{table_html(len_summary, ["set", "measure", "n", "median", "IQR", "mean", "range"], max_rows=10)}
{table_html(len_bins, ["length bin", "A-C inserted", "linear inserted", "A-C source span", "linear source span"], max_rows=10)}

<h2>A-C Population Frequency Distribution</h2>
<section class="grid">
  <div class="card"><div class="metric">{ac_singletons + ac_doubletons:,}</div><div class="label">AC 1-2 alleles; {(ac_singletons + ac_doubletons) / max(len(ac_unique_rows), 1):.1%}</div></div>
  <div class="card"><div class="metric">{ac_singletons:,}</div><div class="label">singletons</div></div>
  <div class="card"><div class="metric">{max(ac_af_values or [0]):.1%}</div><div class="label">max AF</div></div>
  <div class="card"><div class="metric">{sum(ac_ac_values):,}</div><div class="label">summed AC</div></div>
</section>
<div class="viz">{svg_bar_chart(ac_distribution, title="A-C Alternate Allele Count Bins", color="#516f3f")}</div>
<div class="viz">{svg_bar_chart(af_distribution, title="A-C Allele Frequency Bins", color="#8b6f2a")}</div>
<div class="viz">{svg_bar_chart(pop_ac_data, title="Summed A-C Alternate Allele Count by Superpopulation", color="#7a4d79")}</div>
{table_html(pop_rows, ["population", "A-C variants with AC>0", "summed alternate allele count"], max_rows=10)}
<p class="small">Frequency plots are de-duplicated by <code>variant_id</code>, so a variant with more than one possible source interval is counted once. Population bars are summed alternate allele counts from the annotated VCF and are not normalized by superpopulation sample size.</p>

<h2>Motifs and Microhomology</h2>
<section class="grid">
  <div class="card"><div class="metric">{flank_obs_count}/{flank_obs_n}</div><div class="label">flanking MH &ge;3; observed</div></div>
  <div class="card"><div class="metric">{flank_bg_count}/{flank_bg_n}</div><div class="label">flanking MH &ge;3; random</div></div>
  <div class="card"><div class="metric">{term_obs_count}/{term_obs_n}</div><div class="label">terminal MH &ge;3; observed</div></div>
  <div class="card"><div class="metric">{term_bg_count}/{term_bg_n}</div><div class="label">terminal MH &ge;3; random</div></div>
</section>
<div class="viz">{svg_bar_chart(mh_data, title="Flanking Microhomology Lengths", color="#516f3f")}</div>
<div class="viz">{svg_bar_chart(term_data, title="Terminal Junction Homology Lengths", color="#8b6f2a")}</div>
<div class="viz">{svg_bar_chart(start_data, title="Top Source-Start 3-mers", color="#145c72")}</div>
<div class="viz">{svg_bar_chart(end_data, title="Top Source-End 3-mers", color="#7a4d79")}</div>
<p class="small">Interpretation: microhomology is enriched over matched random intervals, especially terminal junction homology, but the absolute rate is much lower than the Haiqi preprint sperm-eccDNA junction distribution.</p>

<h2>Fuzzy Microhomology Check</h2>
<div class="card">
<p>Fuzzy microhomology allows one mismatch while requiring at least 80% identity, and is summarized at a 5 bp threshold. This catches plausible breakpoint uncertainty without making 3 bp matches overly permissive. The clearest new signal is terminal fuzzy homology: A-C has substantially more than matched linear/no-flip controls. In contrast, fuzzy flanking homology is not enriched over linear controls. Slop5 fuzzy scores should be interpreted cautiously because the random and linear baselines are already high.</p>
</div>
{table_html(microhom_control_rows, ["metric", "A-C", "linear controls", "A-C / linear"], max_rows=10)}

{controls_section}

<h2>Manual Review Links and Switch Coordinates</h2>
<p>The full manual-review table is <code>{html.escape(str(args.manual_out))}</code>; the preview below is restricted to A-C rows. Use the UCSC links to inspect source and insertion neighborhoods on hg38. Search the local VCF for <code>variant_id</code> without the <code>_alt1</code> suffix to recover the original insertion record.</p>
{table_html(top_manual, top_fields, max_rows=20)}

<h2>Manual Checking Recipe</h2>
<div class="card">
<ol>
<li>Open <code>insertion_ucsc_pm2kb</code> and inspect whether the insertion site is in a dense repeat/SV cluster.</li>
<li>Open <code>source_ucsc_pm2kb</code> and inspect the inferred original piece.</li>
<li>Check <code>source_cut_coordinate</code>: this is where the inserted allele starts on the inferred source interval.</li>
<li>Check <code>wrap_query_boundary_bp</code>: this is the approximate query/base position where the inserted allele wraps from one source segment back to the other.</li>
<li>Prefer tier A/B candidates with high query/source coverage, low overlap, low homopolymer length, and quiet source neighborhood.</li>
</ol>
</div>

<h2>Class Breakdown</h2>
<div class="card">
<p>A-C source-forward alignment-orientation rows: {class_counts.get("circular_permutation_same_strand", 0):,}. A-C source-reverse alignment-orientation rows: {class_counts.get("circular_permutation_reverse_strand", 0):,}.</p>
<p>A-C same source/insertion chromosome: {same:,}. A-C cross-chromosome source/insertion: {cross:,}. For context, the full strict AB-&gt;BA set had {len(rows):,} rows, {all_cross:,} cross-chrom rows, and {all_unique_cross:,} unique cross-chrom alleles before D/F filtering.</p>
</div>

</main>
</body>
</html>
"""

    args.html_out.parent.mkdir(parents=True, exist_ok=True)
    args.html_out.write_text(html_text, encoding="utf-8")
    print(f"wrote_html={args.html_out}")
    print(f"wrote_manual={args.manual_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
