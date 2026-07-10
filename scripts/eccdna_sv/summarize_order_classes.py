#!/usr/bin/env python3
"""Summarize compact-source order classes across source-chromosome files."""

from __future__ import annotations

import argparse
import csv
import glob
from collections import Counter, defaultdict
from pathlib import Path


PASS_CLASSES = {
    "circular_permutation_same_strand",
    "circular_permutation_reverse_strand",
    "linear_same_order",
    "linear_reverse_strand",
    "reversed_order_not_rotation",
    "same_order_on_minus_strand",
    "complex_order",
    "complex_reverse_order",
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--glob", default="data/genomewide_sources/source_chr*.ab_ba_candidates.tsv")
    args = parser.parse_args()

    counts = Counter()
    unique: dict[str, set[str]] = defaultdict(set)
    rows = 0
    for file_name in glob.glob(args.glob):
        with Path(file_name).open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows += 1
                cls = row["class"]
                counts[cls] += 1
                unique[cls].add(row["variant_id"])

    print(f"source_classified_rows\t{rows}")
    for cls, count in counts.most_common():
        print(f"class\t{cls}\trows\t{count}\tunique_alleles\t{len(unique[cls])}")

    flip = counts["circular_permutation_same_strand"] + counts["circular_permutation_reverse_strand"]
    linear = counts["linear_same_order"] + counts["linear_reverse_strand"]
    other = sum(
        counts[cls]
        for cls in [
            "reversed_order_not_rotation",
            "same_order_on_minus_strand",
            "complex_order",
            "complex_reverse_order",
        ]
    )
    pass_total = flip + linear + other
    print(f"pass_compact_total_rows\t{pass_total}")
    print(f"flip_rows\t{flip}\t{flip / pass_total:.6f}")
    print(f"linear_no_flip_rows\t{linear}\t{linear / pass_total:.6f}")
    print(f"other_order_rows\t{other}\t{other / pass_total:.6f}")

    unique_flip = unique["circular_permutation_same_strand"] | unique["circular_permutation_reverse_strand"]
    unique_linear = unique["linear_same_order"] | unique["linear_reverse_strand"]
    unique_other = set().union(
        *[
            unique[cls]
            for cls in [
                "reversed_order_not_rotation",
                "same_order_on_minus_strand",
                "complex_order",
                "complex_reverse_order",
            ]
        ]
    )
    unique_all = set().union(*[unique[cls] for cls in PASS_CLASSES])
    print(f"pass_compact_unique_alleles\t{len(unique_all)}")
    print(f"flip_unique_alleles\t{len(unique_flip)}\t{len(unique_flip) / len(unique_all):.6f}")
    print(f"linear_no_flip_unique_alleles\t{len(unique_linear)}\t{len(unique_linear) / len(unique_all):.6f}")
    print(f"other_order_unique_alleles\t{len(unique_other)}\t{len(unique_other) / len(unique_all):.6f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

