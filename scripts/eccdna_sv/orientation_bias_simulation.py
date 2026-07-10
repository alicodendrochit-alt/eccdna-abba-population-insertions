#!/usr/bin/env python3
"""Synthetic orientation-bias check for exact-seed AB->BA calling."""

from __future__ import annotations

import argparse
import csv
import random
from collections import Counter, defaultdict
from pathlib import Path

from classify_ab_ba import Block, classify_variant
from exact_seed_source_chrom import (
    build_query_seed_map,
    extend_exact,
    iter_rolling_kmers,
    prune_hits,
    revcomp,
)


def random_dna(length: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def make_events(
    ref: str,
    *,
    n_per_orientation: int,
    span_min: int,
    span_max: int,
    seed: int,
) -> dict[str, dict[str, str]]:
    rng = random.Random(seed)
    events: dict[str, dict[str, str]] = {}
    used: list[tuple[int, int]] = []

    def unused_interval(span: int) -> tuple[int, int]:
        for _attempt in range(10_000):
            start = rng.randrange(200, len(ref) - span - 200)
            end = start + span
            if all(end + 50 < old_start or start - 50 > old_end for old_start, old_end in used):
                used.append((start, end))
                return start, end
        raise RuntimeError("Could not sample non-overlapping interval")

    for orientation in ["source_forward", "source_reverse"]:
        for idx in range(n_per_orientation):
            span = rng.randrange(span_min, span_max + 1)
            start, end = unused_interval(span)
            cut = rng.randrange(60, span - 60)
            source = ref[start:end]
            rotated = source[cut:] + source[:cut]
            query = rotated if orientation == "source_forward" else revcomp(rotated)
            variant_id = f"sim_{orientation}_{idx:04d}"
            events[variant_id] = {
                "variant_id": variant_id,
                "query": query,
                "expected_orientation": orientation,
                "expected_class": (
                    "circular_permutation_same_strand"
                    if orientation == "source_forward"
                    else "circular_permutation_reverse_strand"
                ),
                "source_start": str(start),
                "source_end": str(end),
                "source_span": str(span),
                "cut": str(cut),
            }
    return events


def align_queries_to_ref(
    ref: str,
    queries: dict[str, str],
    *,
    k: int,
    seed_step: int,
    min_match: int,
    max_query_occ: int,
    max_raw_hits_per_query: int,
    max_blocks_per_query: int,
) -> dict[str, list[Block]]:
    names = list(queries)
    plus = [queries[name] for name in names]
    minus = [revcomp(seq) for seq in plus]
    seed_map = build_query_seed_map(
        names,
        plus,
        minus,
        k=k,
        seed_step=seed_step,
        max_query_occ=max_query_occ,
    )

    hits: dict[int, set[tuple[int, int, int, int, str]]] = defaultdict(set)
    for rpos, code in iter_rolling_kmers(ref, k):
        entries = seed_map.get(code)
        if not entries:
            continue
        for qidx, oqpos, strand in entries:
            oriented = plus[qidx] if strand == "+" else minus[qidx]
            oqs, oqe, rs, re = extend_exact(oriented, ref, oqpos, rpos, k)
            if oqe - oqs < min_match:
                continue
            if strand == "+":
                qs, qe = oqs, oqe
            else:
                qs, qe = len(plus[qidx]) - oqe, len(plus[qidx]) - oqs
            if len(hits[qidx]) < max_raw_hits_per_query:
                hits[qidx].add((qs, qe, rs, re, strand))

    out: dict[str, list[Block]] = {}
    for qidx, raw_hits in hits.items():
        blocks = prune_hits(raw_hits, max_blocks=max_blocks_per_query)
        out[names[qidx]] = [
            Block(
                variant_id=names[qidx],
                query_len=len(plus[qidx]),
                query_start=qs,
                query_end=qe,
                strand=strand,
                target_name="chrSim",
                target_len=len(ref),
                target_start=rs,
                target_end=re,
                mapq=60,
                identity=1.0,
            )
            for qs, qe, rs, re, strand in blocks
        ]
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("reports/eccdna_ab_ba_orientation_bias_simulation.tsv"))
    parser.add_argument("--ref-len", type=int, default=2_000_000)
    parser.add_argument("--n-per-orientation", type=int, default=250)
    parser.add_argument("--span-min", type=int, default=180)
    parser.add_argument("--span-max", type=int, default=2_000)
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument("--k", type=int, default=50)
    parser.add_argument("--seed-step", type=int, default=25)
    parser.add_argument("--min-match", type=int, default=50)
    args = parser.parse_args()

    rng = random.Random(args.seed)
    ref = random_dna(args.ref_len, rng)
    events = make_events(
        ref,
        n_per_orientation=args.n_per_orientation,
        span_min=args.span_min,
        span_max=args.span_max,
        seed=args.seed + 1,
    )
    alignments = align_queries_to_ref(
        ref,
        {variant_id: row["query"] for variant_id, row in events.items()},
        k=args.k,
        seed_step=args.seed_step,
        min_match=args.min_match,
        max_query_occ=100,
        max_raw_hits_per_query=600,
        max_blocks_per_query=120,
    )

    rows: list[dict[str, str]] = []
    for variant_id, event in events.items():
        result = classify_variant(
            alignments.get(variant_id, []),
            min_block_len=args.min_match,
            min_mapq=20,
            min_identity=0.85,
            min_query_coverage=0.80,
            min_source_coverage=0.80,
            max_source_span=10_000,
            max_overlap_fraction=0.20,
        )
        called_class = str(result.get("class", "missing"))
        rows.append(
            {
                **{key: value for key, value in event.items() if key != "query"},
                "called_class": called_class,
                "called_strand": str(result.get("strand", "")),
                "called_rank_order": str(result.get("rank_order", "")),
                "query_coverage": str(result.get("query_coverage", "")),
                "source_coverage": str(result.get("source_coverage", "")),
                "recovered_expected": str(called_class == event["expected_class"]),
            }
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "variant_id",
        "expected_orientation",
        "expected_class",
        "called_class",
        "called_strand",
        "called_rank_order",
        "source_start",
        "source_end",
        "source_span",
        "cut",
        "query_coverage",
        "source_coverage",
        "recovered_expected",
    ]
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    by_expected = Counter(row["expected_orientation"] for row in rows)
    recovered = Counter(row["expected_orientation"] for row in rows if row["recovered_expected"] == "True")
    called = Counter(row["called_class"] for row in rows)
    print(f"wrote={args.out}")
    print(f"expected={dict(by_expected)}")
    print(f"called={dict(called)}")
    for orientation in ["source_forward", "source_reverse"]:
        denom = by_expected[orientation]
        print(f"{orientation}_recovered_expected={recovered[orientation]}/{denom}={recovered[orientation] / denom:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
