#!/usr/bin/env python3
"""Compare exact and fuzzy microhomology between A-C AB->BA and linear controls."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from breakpoint_features import features_for_interval, features_for_interval_with_slop
from scrutinize_candidates import n_fraction, read_one_fasta


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def as_int(value: str, default: int = 0) -> int:
    try:
        return int(float(value))
    except Exception:
        return default


def median(values: list[int]) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2:
        return float(ordered[mid])
    return (ordered[mid - 1] + ordered[mid]) / 2


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_refs(rows: list[dict[str, str]], raw_dir: Path) -> dict[str, str]:
    chroms = {row.get("target_name") or row["chrom"] for row in rows}
    return {
        chrom: read_one_fasta(raw_dir / f"{chrom}.fa.gz")
        for chrom in sorted(chroms, key=lambda c: PRIMARY_CHROMS.index(c) if c in PRIMARY_CHROMS else 999)
    }


def add_features(
    rows: list[dict[str, str]],
    *,
    refs: dict[str, str],
    max_mh: int,
    slop: int,
) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for row in rows:
        chrom = row.get("target_name") or row["chrom"]
        ref = refs[chrom]
        start = as_int(row.get("source_start", ""))
        end = as_int(row.get("source_end", ""))
        if start < max_mh or end + max_mh > len(ref):
            continue
        if n_fraction(ref, start - max_mh, end + max_mh) != 0:
            continue
        feat = features_for_interval(ref, start, end, max_mh)
        feat.update(features_for_interval_with_slop(ref, start, end, max_mh, slop))
        out.append({key: str(value) for key, value in feat.items()})
    return out


def metric_row(group: str, rows: list[dict[str, str]], field: str, label: str, threshold: int) -> dict[str, str]:
    values = [as_int(row.get(field, "")) for row in rows]
    n = len(values)
    ge = sum(1 for value in values if value >= threshold)
    return {
        "group": group,
        "metric": label,
        "threshold": f">={threshold}",
        "count": str(ge),
        "n": str(n),
        "fraction": f"{ge / n:.6f}" if n else "",
        "mean_bp": f"{sum(values) / n:.4f}" if n else "",
        "median_bp": f"{median(values):.4f}" if n else "",
    }


def summarize(group: str, rows: list[dict[str, str]], slop: int) -> list[dict[str, str]]:
    return [
        metric_row(group, rows, "mh_flanking_max", "exact_flanking", 3),
        metric_row(group, rows, "mh_terminal_inside", "exact_terminal", 3),
        metric_row(group, rows, "mh_flanking_max_fuzzy1_id80", "fuzzy1_id80_flanking", 5),
        metric_row(group, rows, "mh_terminal_inside_fuzzy1_id80", "fuzzy1_id80_terminal", 5),
        metric_row(group, rows, f"mh_flanking_max_slop{slop}", f"slop{slop}_exact_flanking", 3),
        metric_row(group, rows, f"mh_terminal_inside_slop{slop}", f"slop{slop}_exact_terminal", 3),
        metric_row(group, rows, f"mh_flanking_max_fuzzy1_id80_slop{slop}", f"slop{slop}_fuzzy1_id80_flanking", 5),
        metric_row(group, rows, f"mh_terminal_inside_fuzzy1_id80_slop{slop}", f"slop{slop}_fuzzy1_id80_terminal", 5),
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", type=Path, default=Path("data/genomewide_sources/genomewide_source.circular_permutation_candidates.ranked.tsv"))
    parser.add_argument("--linear-controls", type=Path, default=Path("reports/eccdna_ab_ba_A-C_linear_matched_controls.tsv"))
    parser.add_argument("--out", type=Path, default=Path("reports/eccdna_ab_ba_A-C_vs_linear_microhomology_summary.tsv"))
    parser.add_argument("--tiers", default="A,B,C")
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--max-mh", type=int, default=20)
    parser.add_argument("--slop", type=int, default=5)
    args = parser.parse_args()

    tiers = {tier.strip() for tier in args.tiers.split(",") if tier.strip()}
    ac_rows = [row for row in read_rows(args.ranked) if row.get("review_tier") in tiers]
    linear_rows = read_rows(args.linear_controls)
    refs = load_refs(ac_rows + linear_rows, args.raw_dir)
    ac_features = add_features(ac_rows, refs=refs, max_mh=args.max_mh, slop=args.slop)
    linear_features = add_features(linear_rows, refs=refs, max_mh=args.max_mh, slop=args.slop)

    output_rows = summarize("A-C", ac_features, args.slop) + summarize("matched_linear_controls", linear_features, args.slop)
    by_metric = {row["metric"]: row for row in output_rows if row["group"] == "matched_linear_controls"}
    for row in output_rows:
        if row["group"] != "A-C":
            row["A-C_over_linear"] = ""
            continue
        control = by_metric.get(row["metric"])
        ac_frac = float(row["fraction"]) if row["fraction"] else 0.0
        control_frac = float(control["fraction"]) if control and control["fraction"] else 0.0
        row["A-C_over_linear"] = f"{ac_frac / control_frac:.4f}" if control_frac else ""

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["group", "metric", "threshold", "count", "n", "fraction", "mean_bp", "median_bp", "A-C_over_linear"]
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"wrote={args.out} ac_rows={len(ac_features)} linear_rows={len(linear_features)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
