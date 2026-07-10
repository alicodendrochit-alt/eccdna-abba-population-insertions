#!/usr/bin/env python3
"""Matched random microhomology baseline for primary-chromosome candidates."""

from __future__ import annotations

import argparse
import csv
import random
from collections import Counter
from pathlib import Path

from breakpoint_features import features_for_interval, features_for_interval_with_slop
from scrutinize_candidates import read_one_fasta, n_fraction


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def summarize(rows: list[dict[str, object]], label: str) -> None:
    n = len(rows)
    flank = [int(row["mh_flanking_max"]) for row in rows]
    terminal = [int(row["mh_terminal_inside"]) for row in rows]
    flank3 = sum(1 for row in rows if int(row["mh_flanking_max"]) >= 3)
    terminal3 = sum(1 for row in rows if int(row["mh_terminal_inside"]) >= 3)
    print(f"{label}: n={n}")
    print(f"  flanking_mh_ge3: {flank3}/{n} = {flank3 / n:.4f}")
    print(f"  terminal_mh_ge3: {terminal3}/{n} = {terminal3 / n:.4f}")
    print(f"  flanking_lengths: {Counter(flank).most_common(12)}")
    print(f"  terminal_lengths: {Counter(terminal).most_common(12)}")
    for key in ["left_flank_3mer", "start_3mer", "end_3mer", "right_flank_3mer"]:
        print(f"  top_{key}: {Counter(str(row[key]) for row in rows).most_common(10)}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--random-per-candidate", type=int, default=200)
    parser.add_argument("--max-mh", type=int, default=20)
    parser.add_argument("--mh-boundary-slop", type=int, default=5)
    parser.add_argument("--seed", type=int, default=17)
    args = parser.parse_args()

    with args.candidates.open(encoding="utf-8") as handle:
        candidates = list(csv.DictReader(handle, delimiter="\t"))

    refs = {
        chrom: read_one_fasta(args.raw_dir / f"{chrom}.fa.gz")
        for chrom in sorted(
            {row.get("target_name", row["chrom"]) for row in candidates},
            key=lambda c: PRIMARY_CHROMS.index(c),
        )
    }
    rng = random.Random(args.seed)

    observed = []
    random_rows = []
    for row in candidates:
        chrom = row.get("target_name", row["chrom"])
        ref = refs[chrom]
        start = int(row["source_start"])
        end = int(row["source_end"])
        span = end - start
        if start >= args.max_mh and end + args.max_mh <= len(ref) and n_fraction(ref, start - args.max_mh, end + args.max_mh) == 0:
            feat = features_for_interval(ref, start, end, args.max_mh)
            feat.update(features_for_interval_with_slop(ref, start, end, args.max_mh, args.mh_boundary_slop))
            observed.append(feat)
        made = 0
        attempts = 0
        while made < args.random_per_candidate and attempts < args.random_per_candidate * 500:
            attempts += 1
            r_start = rng.randrange(args.max_mh, len(ref) - span - args.max_mh)
            r_end = r_start + span
            if n_fraction(ref, r_start - args.max_mh, r_end + args.max_mh) != 0:
                continue
            feat = features_for_interval(ref, r_start, r_end, args.max_mh)
            feat.update(features_for_interval_with_slop(ref, r_start, r_end, args.max_mh, args.mh_boundary_slop))
            random_rows.append(feat)
            made += 1

    summarize(observed, "observed")
    summarize(random_rows, "matched_random")
    obs_flank = sum(1 for row in observed if int(row["mh_flanking_max"]) >= 3) / len(observed)
    bg_flank = sum(1 for row in random_rows if int(row["mh_flanking_max"]) >= 3) / len(random_rows)
    obs_terminal = sum(1 for row in observed if int(row["mh_terminal_inside"]) >= 3) / len(observed)
    bg_terminal = sum(1 for row in random_rows if int(row["mh_terminal_inside"]) >= 3) / len(random_rows)
    print(f"flanking_enrichment_observed_over_random: {obs_flank / bg_flank if bg_flank else 'inf'}")
    print(f"terminal_enrichment_observed_over_random: {obs_terminal / bg_terminal if bg_terminal else 'inf'}")
    slop = args.mh_boundary_slop
    obs_flank_slop = sum(1 for row in observed if int(row[f"mh_flanking_max_slop{slop}"]) >= 3) / len(observed)
    bg_flank_slop = sum(1 for row in random_rows if int(row[f"mh_flanking_max_slop{slop}"]) >= 3) / len(random_rows)
    obs_terminal_slop = sum(1 for row in observed if int(row[f"mh_terminal_inside_slop{slop}"]) >= 3) / len(observed)
    bg_terminal_slop = sum(1 for row in random_rows if int(row[f"mh_terminal_inside_slop{slop}"]) >= 3) / len(random_rows)
    print(f"flanking_slop{slop}_ge3_observed: {obs_flank_slop:.4f}")
    print(f"flanking_slop{slop}_ge3_random: {bg_flank_slop:.4f}")
    print(f"flanking_slop{slop}_enrichment_observed_over_random: {obs_flank_slop / bg_flank_slop if bg_flank_slop else 'inf'}")
    print(f"terminal_slop{slop}_ge3_observed: {obs_terminal_slop:.4f}")
    print(f"terminal_slop{slop}_ge3_random: {bg_terminal_slop:.4f}")
    print(f"terminal_slop{slop}_enrichment_observed_over_random: {obs_terminal_slop / bg_terminal_slop if bg_terminal_slop else 'inf'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
