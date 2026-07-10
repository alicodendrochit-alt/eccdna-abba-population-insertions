#!/usr/bin/env python3
"""Plot AB->BA candidate counts through review filters.

The main plotted count is the number of exact insertion loci (chrom, POS)
remaining at each step.  This collapses allelic representations that insert at
the same coordinate, such as the chr7 2563/2482 bp pair.  The TSV also reports
source-candidate rows, unique extracted alleles, insertion+source-sequence
clusters, and unique source sequences.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import html
from collections import defaultdict
from pathlib import Path


STEP_LABELS = [
    "AB->BA order",
    "strict map",
    "sequence/ref QC",
    "limited source ambiguity",
    "no VCF repeat annotation",
    "A-C retained",
]


COL = {
    "bg": "#f8f9f6",
    "panel": "#ffffff",
    "ink": "#16212a",
    "muted": "#596864",
    "line": "#d8dfda",
    "teal": "#2c9c92",
    "teal_light": "#dff2ef",
    "gold": "#d49e26",
    "gold_light": "#f7edc9",
    "red": "#c94f44",
    "red_light": "#f8d8d4",
    "gray": "#eef2ef",
}


def as_float(row: dict[str, str], key: str, default: float = 0.0) -> float:
    try:
        return float(row.get(key, ""))
    except Exception:
        return default


def as_int(row: dict[str, str], key: str, default: int = 0) -> int:
    try:
        return int(float(row.get(key, "")))
    except Exception:
        return default


def esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def pct(value: int, denom: int) -> str:
    return f"{100 * value / denom:.4f}" if denom else ""


def strict_map(row: dict[str, str]) -> bool:
    return (
        as_float(row, "query_coverage") >= 0.95
        and as_float(row, "source_coverage") >= 0.95
        and as_float(row, "query_overlap_fraction") <= 0.05
        and as_float(row, "source_overlap_fraction") <= 0.05
    )


def sequence_ref_qc(row: dict[str, str]) -> bool:
    return (
        strict_map(row)
        and as_int(row, "seq_max_homopolymer") < 20
        and as_float(row, "source_pm50kb_n_fraction") <= 0.05
        and as_float(row, "seq_entropy", 2.0) >= 1.6
    )


def limited_source_ambiguity(row: dict[str, str]) -> bool:
    return sequence_ref_qc(row) and as_int(row, "source_candidate_count_for_variant") <= 3


def no_vcf_repeat(row: dict[str, str]) -> bool:
    return limited_source_ambiguity(row) and as_int(row, "vcf_repeat_annotation_flag") == 0


def step_predicate(label: str):
    if label == "AB->BA order":
        return lambda row: True
    if label == "strict map":
        return strict_map
    if label == "sequence/ref QC":
        return sequence_ref_qc
    if label == "limited source ambiguity":
        return limited_source_ambiguity
    if label == "no VCF repeat annotation":
        return no_vcf_repeat
    if label == "A-C retained":
        return lambda row: row.get("review_tier") in {"A", "B", "C"}
    raise ValueError(label)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def count_insertions(path: Path) -> int:
    with path.open(encoding="utf-8", newline="") as handle:
        return sum(1 for _row in csv.DictReader(handle, delimiter="\t"))


def read_reference(raw_dir: Path, chrom: str) -> str:
    with gzip.open(raw_dir / f"{chrom}.fa.gz", "rt", encoding="utf-8") as handle:
        return "".join(line.strip().upper() for line in handle if not line.startswith(">"))


def source_sequence_hashes(rows: list[dict[str, str]], raw_dir: Path) -> list[str]:
    by_chrom: dict[str, list[tuple[int, dict[str, str]]]] = defaultdict(list)
    for idx, row in enumerate(rows):
        by_chrom[row["target_name"]].append((idx, row))

    hashes = [""] * len(rows)
    for chrom, indexed_rows in sorted(by_chrom.items()):
        ref = read_reference(raw_dir, chrom)
        for idx, row in indexed_rows:
            start = int(float(row["source_start"]))
            end = int(float(row["source_end"]))
            seq = ref[start:end]
            hashes[idx] = hashlib.sha1(seq.encode("ascii")).hexdigest()
    return hashes


def summarize(
    rows: list[dict[str, str]],
    source_hashes: list[str],
    total_insertions: int,
) -> list[dict[str, str]]:
    output: list[dict[str, str]] = []
    for step_index, label in enumerate(STEP_LABELS, 1):
        predicate = step_predicate(label)
        indexes = [idx for idx, row in enumerate(rows) if predicate(row)]
        scoped = [rows[idx] for idx in indexes]
        insertion_loci = {(row["chrom"], row["pos"]) for row in scoped}
        insertion_source_clusters = {
            (rows[idx]["chrom"], rows[idx]["pos"], source_hashes[idx])
            for idx in indexes
        }
        unique_sources = {source_hashes[idx] for idx in indexes}
        output.append(
            {
                "step_index": str(step_index),
                "step": label,
                "source_candidate_rows": str(len(scoped)),
                "unique_inserted_alleles": str(len({row["variant_id"] for row in scoped})),
                "collapsed_insertion_loci": str(len(insertion_loci)),
                "collapsed_insertion_source_sequence_clusters": str(len(insertion_source_clusters)),
                "unique_source_sequences": str(len(unique_sources)),
                "fraction_of_all_insertions": f"{len(insertion_loci) / total_insertions:.8f}",
                "percent_of_all_insertions": pct(len(insertion_loci), total_insertions),
            }
        )
    return output


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "step_index",
        "step",
        "source_candidate_rows",
        "unique_inserted_alleles",
        "collapsed_insertion_loci",
        "collapsed_insertion_source_sequence_clusters",
        "unique_source_sequences",
        "fraction_of_all_insertions",
        "percent_of_all_insertions",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_ac_cluster_tsv(
    path: Path,
    rows: list[dict[str, str]],
    source_hashes: list[str],
) -> None:
    members: dict[tuple[str, str, str], list[tuple[int, dict[str, str]]]] = defaultdict(list)
    for idx, row in enumerate(rows):
        if row.get("review_tier") in {"A", "B", "C"}:
            members[(row["chrom"], row["pos"], source_hashes[idx])].append((idx, row))

    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "cluster_id",
        "chrom",
        "pos",
        "source_sequence_hash",
        "member_rows",
        "variant_ids",
        "source_intervals",
        "review_tiers",
        "inserted_lens",
        "ACs",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for cluster_id, ((chrom, pos, source_hash), indexed_rows) in enumerate(sorted(members.items()), 1):
            cluster_rows = [row for _idx, row in indexed_rows]
            writer.writerow(
                {
                    "cluster_id": cluster_id,
                    "chrom": chrom,
                    "pos": pos,
                    "source_sequence_hash": source_hash,
                    "member_rows": len(cluster_rows),
                    "variant_ids": ",".join(row["variant_id"] for row in cluster_rows),
                    "source_intervals": ",".join(
                        f"{row['target_name']}:{row['source_start']}-{row['source_end']}:{row['strand']}"
                        for row in cluster_rows
                    ),
                    "review_tiers": ",".join(row["review_tier"] for row in cluster_rows),
                    "inserted_lens": ",".join(row["inserted_len"] for row in cluster_rows),
                    "ACs": ",".join(row["AC"] for row in cluster_rows),
                }
            )


def svg_text(
    out: list[str],
    x: float,
    y: float,
    text: object,
    *,
    size: int = 18,
    fill: str | None = None,
    weight: int = 400,
    anchor: str = "start",
) -> None:
    fill = fill or COL["ink"]
    out.append(
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
        f'style="font-family:Arial, Helvetica, sans-serif;font-size:{size}px;'
        f'font-weight:{weight};fill:{fill};">{esc(text)}</text>'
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


def write_svg(path: Path, summary: list[dict[str, str]], total_insertions: int) -> None:
    width, height = 1900, 980
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
    ]
    svg_rect(out, 0, 0, width, height, fill=COL["bg"])
    svg_text(out, 70, 68, "AB->BA insertion candidates through filters", size=34, weight=800)
    svg_text(
        out,
        70,
        103,
        f"Denominator: {total_insertions:,} sequence-resolved inserted alleles (50-5,000 bp). Main count collapses records inserted at the same exact coordinate.",
        size=19,
        fill=COL["muted"],
    )

    svg_rect(out, 70, 135, 1760, 105, fill=COL["panel"], stroke=COL["line"], sw=2, rx=22)
    final = summary[-1]
    svg_text(out, 105, 178, "Final retained A-C set", size=18, fill=COL["muted"], weight=800)
    svg_text(out, 105, 215, f"{int(final['collapsed_insertion_loci']):,} collapsed AB->BA insertions", size=34, weight=800)
    svg_text(
        out,
        710,
        190,
        f"{final['percent_of_all_insertions']}% of all screened insertions",
        size=28,
        weight=800,
        fill=COL["teal"],
    )
    svg_text(
        out,
        710,
        220,
        f"{final['source_candidate_rows']} source rows; {final['unique_inserted_alleles']} extracted alleles; {final['unique_source_sequences']} unique source sequences",
        size=18,
        fill=COL["muted"],
    )

    plot_x, plot_y = 100, 305
    label_w = 390
    bar_x = plot_x + label_w
    bar_max_w = 650
    raw_x = bar_x + bar_max_w + 165
    frac_x = bar_x + bar_max_w + 520
    row_h = 92
    max_count = max(int(row["collapsed_insertion_loci"]) for row in summary)

    svg_text(out, plot_x, plot_y - 28, "Filter step", size=17, fill=COL["muted"], weight=800)
    svg_text(out, bar_x, plot_y - 28, "Collapsed insertion loci", size=17, fill=COL["muted"], weight=800)
    svg_text(out, raw_x, plot_y - 28, "Raw source rows / unique alleles", size=17, fill=COL["muted"], weight=800)
    svg_text(out, frac_x, plot_y - 28, "Fraction of all insertions", size=17, fill=COL["muted"], weight=800)

    for idx, row in enumerate(summary):
        y = plot_y + idx * row_h
        count = int(row["collapsed_insertion_loci"])
        raw = int(row["source_candidate_rows"])
        alleles = int(row["unique_inserted_alleles"])
        frac = row["percent_of_all_insertions"]
        bar_w = max(4, bar_max_w * count / max_count)
        fill = COL["teal"] if row["step"] == "A-C retained" else COL["teal_light"]
        stroke = COL["teal"]

        svg_text(out, plot_x, y + 29, row["step"], size=22, weight=800)
        if idx == 0:
            note = "cyclic source-block order after exact-seed search"
        elif row["step"] == "strict map":
            note = "query/source coverage >=95%; overlap <=5%"
        elif row["step"] == "sequence/ref QC":
            note = "homopolymer <20; source +/-50 kb N <=5%; entropy >=1.6"
        elif row["step"] == "limited source ambiguity":
            note = "<=3 source candidates per inserted allele"
        elif row["step"] == "no VCF repeat annotation":
            note = "remove FAM_N, REPEAT_BKP, NESTED_FAM, VNTR"
        else:
            note = "pooled A-C retained category"
        svg_text(out, plot_x, y + 55, note, size=15, fill=COL["muted"])

        svg_rect(out, bar_x, y + 10, bar_max_w, 34, fill=COL["gray"], stroke=COL["line"], sw=1, rx=8)
        svg_rect(out, bar_x, y + 10, bar_w, 34, fill=fill, stroke=stroke, sw=1.5, rx=8)
        svg_text(out, bar_x + bar_w + 12, y + 35, f"{count:,}", size=22, weight=800, fill=COL["ink"])
        svg_text(out, raw_x, y + 35, f"{raw:,} / {alleles:,}", size=22, weight=800)
        svg_text(out, frac_x, y + 35, f"{frac}%", size=22, weight=800, fill=COL["teal"])

    svg_rect(out, 100, 882, 1700, 48, fill=COL["red_light"], stroke=COL["red"], sw=1.5, rx=12)
    svg_text(
        out,
        125,
        912,
        "Interpretation: report the retained set as 82 collapsed AB->BA insertions/source-sequence clusters, not 84 independent rows.",
        size=20,
        fill=COL["red"],
        weight=800,
    )
    svg_text(
        out,
        100,
        956,
        "Collapse rule for the main count: exact insertion coordinate (chrom, POS). The TSV also reports insertion+source-sequence clusters and unique source sequences.",
        size=16,
        fill=COL["muted"],
    )
    out.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", type=Path, default=Path("data/genomewide_sources/genomewide_source.circular_permutation_candidates.ranked.tsv"))
    parser.add_argument("--insertions", type=Path, default=Path("data/raw/pilot.insertions.tsv"))
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--out-prefix", type=Path, default=Path("reports/panels/figure_abba_filter_funnel"))
    args = parser.parse_args()

    rows = read_rows(args.ranked)
    total_insertions = count_insertions(args.insertions)
    source_hashes = source_sequence_hashes(rows, args.raw_dir)
    summary = summarize(rows, source_hashes, total_insertions)

    write_tsv(args.out_prefix.with_suffix(".tsv"), summary)
    write_ac_cluster_tsv(args.out_prefix.with_name(args.out_prefix.name + "_A-C_clusters.tsv"), rows, source_hashes)
    write_svg(args.out_prefix.with_suffix(".svg"), summary, total_insertions)

    print(f"wrote={args.out_prefix.with_suffix('.svg')}")
    print(f"wrote={args.out_prefix.with_suffix('.tsv')}")
    print(f"wrote={args.out_prefix.with_name(args.out_prefix.name + '_A-C_clusters.tsv')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
