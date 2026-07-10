#!/usr/bin/env python3
"""Summarize motifs and microhomology for selected AB->BA review tiers."""

from __future__ import annotations

import argparse
import csv
import random
from collections import Counter
from pathlib import Path

from breakpoint_features import features_for_interval, features_for_interval_with_slop
from scrutinize_candidates import n_fraction, read_one_fasta


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def as_int(value: str, default: int = 0) -> int:
    try:
        return int(float(value))
    except Exception:
        return default


def as_float(value: str, default: float = 0.0) -> float:
    try:
        return float(value)
    except Exception:
        return default


def median(values: list[float]) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2


def pct(numer: int, denom: int) -> str:
    return f"{numer / denom:.6f}" if denom else ""


def tier_sort_key(tier: str) -> tuple[int, str]:
    return ({"A": 0, "B": 1, "C": 2, "D": 3, "F": 4}.get(tier, 9), tier)


def write_rows(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def top_counter_rows(
    rows: list[dict[str, str]],
    group: str,
    category: str,
    field: str,
    *,
    top_n: int,
) -> list[dict[str, str]]:
    denom = len(rows)
    counter = Counter(row.get(field, "") for row in rows if row.get(field, ""))
    return [
        {
            "group": group,
            "category": category,
            "item": item,
            "count": str(count),
            "denominator": str(denom),
            "fraction": pct(count, denom),
            "value": "",
        }
        for item, count in counter.most_common(top_n)
    ]


def source_motif_pair(row: dict[str, str]) -> str:
    return f"{row.get('start_3mer', '')}>{row.get('end_3mer', '')}"


def summarize_group(rows: list[dict[str, str]], group: str, *, top_n: int) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    n = len(rows)
    unique_variants = len({row["variant_id"] for row in rows})

    out.extend(
        [
            {
                "group": group,
                "category": "counts",
                "item": "candidate_rows",
                "count": str(n),
                "denominator": "",
                "fraction": "",
                "value": str(n),
            },
            {
                "group": group,
                "category": "counts",
                "item": "unique_variant_alleles",
                "count": str(unique_variants),
                "denominator": "",
                "fraction": "",
                "value": str(unique_variants),
            },
        ]
    )

    for field, label, threshold in [
        ("mh_flanking_max", "flanking_exact", 3),
        ("mh_terminal_inside", "terminal_exact", 3),
        ("mh_flanking_max_slop5", "flanking_slop5", 3),
        ("mh_terminal_inside_slop5", "terminal_slop5", 3),
        ("mh_flanking_max_fuzzy1_id80", "flanking_fuzzy1_id80", 5),
        ("mh_terminal_inside_fuzzy1_id80", "terminal_fuzzy1_id80", 5),
        ("mh_flanking_max_fuzzy1_id80_slop5", "flanking_fuzzy1_id80_slop5", 5),
        ("mh_terminal_inside_fuzzy1_id80_slop5", "terminal_fuzzy1_id80_slop5", 5),
    ]:
        values = [as_int(row.get(field, "")) for row in rows]
        ge_threshold = sum(1 for value in values if value >= threshold)
        out.extend(
            [
                {
                    "group": group,
                    "category": "microhomology",
                    "item": f"{label}_ge{threshold}",
                    "count": str(ge_threshold),
                    "denominator": str(n),
                    "fraction": pct(ge_threshold, n),
                    "value": "",
                },
                {
                    "group": group,
                    "category": "microhomology",
                    "item": f"{label}_mean_bp",
                    "count": "",
                    "denominator": str(n),
                    "fraction": "",
                    "value": f"{(sum(values) / n) if n else 0:.4f}",
                },
                {
                    "group": group,
                    "category": "microhomology",
                    "item": f"{label}_median_bp",
                    "count": "",
                    "denominator": str(n),
                    "fraction": "",
                    "value": f"{median([float(value) for value in values]):.4f}",
                },
            ]
        )

        capped = Counter(str(min(value, 8)) if value < 8 else "8+" for value in values)
        for item in [str(i) for i in range(8)] + ["8+"]:
            count = capped[item]
            out.append(
                {
                    "group": group,
                    "category": f"{label}_length_distribution",
                    "item": item,
                    "count": str(count),
                    "denominator": str(n),
                    "fraction": pct(count, n),
                    "value": "",
                }
            )

    for field, category in [
        ("left_flank_3mer", "left_flank_3mer"),
        ("start_3mer", "source_start_3mer"),
        ("end_3mer", "source_end_3mer"),
        ("right_flank_3mer", "right_flank_3mer"),
    ]:
        out.extend(top_counter_rows(rows, group, category, field, top_n=top_n))

    pair_counter = Counter(source_motif_pair(row) for row in rows if row.get("start_3mer") and row.get("end_3mer"))
    for item, count in pair_counter.most_common(top_n):
        out.append(
            {
                "group": group,
                "category": "source_start_end_3mer_pair",
                "item": item,
                "count": str(count),
                "denominator": str(n),
                "fraction": pct(count, n),
                "value": "",
            }
        )

    gc_values = [as_float(row.get("gc_start_end_6bp", "")) for row in rows if row.get("gc_start_end_6bp", "")]
    if gc_values:
        out.extend(
            [
                {
                    "group": group,
                    "category": "motif_gc",
                    "item": "start_end_6bp_gc_mean",
                    "count": "",
                    "denominator": str(len(gc_values)),
                    "fraction": "",
                    "value": f"{sum(gc_values) / len(gc_values):.4f}",
                },
                {
                    "group": group,
                    "category": "motif_gc",
                    "item": "start_end_6bp_gc_median",
                    "count": "",
                    "denominator": str(len(gc_values)),
                    "fraction": "",
                    "value": f"{median(gc_values):.4f}",
                },
            ]
        )

    return out


def random_baseline_rows(
    rows: list[dict[str, str]],
    *,
    raw_dir: Path,
    random_per_candidate: int,
    max_mh: int,
    mh_boundary_slop: int,
    seed: int,
) -> list[dict[str, str]]:
    if not rows or random_per_candidate <= 0:
        return []

    chroms = {row.get("target_name", row["chrom"]) for row in rows}
    refs = {
        chrom: read_one_fasta(raw_dir / f"{chrom}.fa.gz")
        for chrom in sorted(chroms, key=lambda c: PRIMARY_CHROMS.index(c) if c in PRIMARY_CHROMS else 999)
    }
    rng = random.Random(seed)

    observed: list[dict[str, object]] = []
    random_rows: list[dict[str, object]] = []
    for row in rows:
        chrom = row.get("target_name") or row["chrom"]
        ref = refs[chrom]
        start = as_int(row["source_start"])
        end = as_int(row["source_end"])
        span = end - start
        if start >= max_mh and end + max_mh <= len(ref) and n_fraction(ref, start - max_mh, end + max_mh) == 0:
            feat = features_for_interval(ref, start, end, max_mh)
            feat.update(features_for_interval_with_slop(ref, start, end, max_mh, mh_boundary_slop))
            observed.append(feat)

        made = 0
        attempts = 0
        while made < random_per_candidate and attempts < random_per_candidate * 500:
            attempts += 1
            r_start = rng.randrange(max_mh, len(ref) - span - max_mh)
            r_end = r_start + span
            if n_fraction(ref, r_start - max_mh, r_end + max_mh) != 0:
                continue
            feat = features_for_interval(ref, r_start, r_end, max_mh)
            feat.update(features_for_interval_with_slop(ref, r_start, r_end, max_mh, mh_boundary_slop))
            random_rows.append(feat)
            made += 1

    def ge(feats: list[dict[str, object]], key: str, threshold: int) -> int:
        return sum(1 for feat in feats if int(feat.get(key, 0)) >= threshold)

    out: list[dict[str, str]] = []
    for key, label, threshold in [
        ("mh_flanking_max", "flanking_exact", 3),
        ("mh_terminal_inside", "terminal_exact", 3),
        (f"mh_flanking_max_slop{mh_boundary_slop}", f"flanking_slop{mh_boundary_slop}", 3),
        (f"mh_terminal_inside_slop{mh_boundary_slop}", f"terminal_slop{mh_boundary_slop}", 3),
        ("mh_flanking_max_fuzzy1_id80", "flanking_fuzzy1_id80", 5),
        ("mh_terminal_inside_fuzzy1_id80", "terminal_fuzzy1_id80", 5),
        (f"mh_flanking_max_fuzzy1_id80_slop{mh_boundary_slop}", f"flanking_fuzzy1_id80_slop{mh_boundary_slop}", 5),
        (f"mh_terminal_inside_fuzzy1_id80_slop{mh_boundary_slop}", f"terminal_fuzzy1_id80_slop{mh_boundary_slop}", 5),
    ]:
        obs_n = len(observed)
        rand_n = len(random_rows)
        obs_ge = ge(observed, key, threshold)
        rand_ge = ge(random_rows, key, threshold)
        obs_frac = obs_ge / obs_n if obs_n else 0.0
        rand_frac = rand_ge / rand_n if rand_n else 0.0
        enrich = obs_frac / rand_frac if rand_frac else 0.0
        out.extend(
            [
                {
                    "group": "A-C",
                    "category": "matched_random_baseline",
                    "item": f"{label}_observed_ge{threshold}",
                    "count": str(obs_ge),
                    "denominator": str(obs_n),
                    "fraction": f"{obs_frac:.6f}",
                    "value": "",
                },
                {
                    "group": "A-C",
                    "category": "matched_random_baseline",
                    "item": f"{label}_random_ge{threshold}",
                    "count": str(rand_ge),
                    "denominator": str(rand_n),
                    "fraction": f"{rand_frac:.6f}",
                    "value": "",
                },
                {
                    "group": "A-C",
                    "category": "matched_random_baseline",
                    "item": f"{label}_observed_over_random",
                    "count": "",
                    "denominator": "",
                    "fraction": "",
                    "value": f"{enrich:.4f}",
                },
            ]
        )
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tiers", default="A,B,C")
    parser.add_argument("--top-n", type=int, default=12)
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--random-per-candidate", type=int, default=200)
    parser.add_argument("--max-mh", type=int, default=20)
    parser.add_argument("--mh-boundary-slop", type=int, default=5)
    parser.add_argument("--seed", type=int, default=17)
    args = parser.parse_args()

    tiers = {tier.strip() for tier in args.tiers.split(",") if tier.strip()}
    with args.ranked.open(encoding="utf-8", newline="") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row.get("review_tier") in tiers]

    output_rows: list[dict[str, str]] = []
    output_rows.extend(summarize_group(rows, "A-C", top_n=args.top_n))
    for tier in sorted({row["review_tier"] for row in rows}, key=tier_sort_key):
        output_rows.extend(summarize_group([row for row in rows if row["review_tier"] == tier], tier, top_n=args.top_n))
    output_rows.extend(
        random_baseline_rows(
            rows,
            raw_dir=args.raw_dir,
            random_per_candidate=args.random_per_candidate,
            max_mh=args.max_mh,
            mh_boundary_slop=args.mh_boundary_slop,
            seed=args.seed,
        )
    )

    fieldnames = ["group", "category", "item", "count", "denominator", "fraction", "value"]
    write_rows(args.out, output_rows, fieldnames)
    print(f"wrote={args.out} rows={len(output_rows)} candidate_rows={len(rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
