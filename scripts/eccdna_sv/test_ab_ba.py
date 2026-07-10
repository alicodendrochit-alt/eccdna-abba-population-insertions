#!/usr/bin/env python3
"""Synthetic tests for AB -> BA classification logic."""

from __future__ import annotations

from classify_ab_ba import Block, classify_variant


def block(vid, qlen, qs, qe, strand, ts, te, target="chrT"):
    return Block(
        variant_id=vid,
        query_len=qlen,
        query_start=qs,
        query_end=qe,
        strand=strand,
        target_name=target,
        target_len=1000,
        target_start=ts,
        target_end=te,
        mapq=60,
        identity=1.0,
    )


def assert_class(name, blocks, expected):
    observed = classify_variant(
        blocks,
        min_block_len=2,
        min_mapq=0,
        min_identity=0.0,
        min_query_coverage=0.80,
        max_source_span=100,
    )
    actual = observed["class"]
    if actual != expected:
        raise AssertionError(f"{name}: expected {expected}, saw {actual}: {observed}")
    print(f"ok {name}: {actual} rank_order={observed.get('rank_order', '')}")


def main() -> int:
    # Source is A|B: A=target 100-104, B=target 104-107.
    # Query is A|B, so this is not an eccDNA-like permutation.
    assert_class(
        "linear_AB",
        [
            block("linear_AB", 7, 0, 4, "+", 100, 104),
            block("linear_AB", 7, 4, 7, "+", 104, 107),
        ],
        "linear_same_order",
    )

    # Query is B|A, the simplest circular permutation.
    assert_class(
        "circular_BA",
        [
            block("circular_BA", 7, 0, 3, "+", 104, 107),
            block("circular_BA", 7, 3, 7, "+", 100, 104),
        ],
        "circular_permutation_same_strand",
    )

    # Three-block version: A|B|C source becomes C|A|B in the inserted allele.
    assert_class(
        "circular_CAB",
        [
            block("circular_CAB", 9, 0, 3, "+", 106, 109),
            block("circular_CAB", 9, 3, 6, "+", 100, 103),
            block("circular_CAB", 9, 6, 9, "+", 103, 106),
        ],
        "circular_permutation_same_strand",
    )

    # Reverse-complement of circular B|A appears in plus-coordinate order on
    # the minus strand, which is a cyclic shift of reverse-strand source order.
    assert_class(
        "reverse_strand_circular",
        [
            block("reverse_strand_circular", 7, 0, 4, "-", 100, 104),
            block("reverse_strand_circular", 7, 4, 7, "-", 104, 107),
        ],
        "circular_permutation_reverse_strand",
    )

    # A true reverse-strand linear copy is not the circular signal.
    assert_class(
        "reverse_strand_linear",
        [
            block("reverse_strand_linear", 7, 0, 3, "-", 104, 107),
            block("reverse_strand_linear", 7, 3, 7, "-", 100, 104),
        ],
        "linear_reverse_strand",
    )

    # Blocks on different chromosomes should not form a compact source group.
    assert_class(
        "chimeric_two_loci",
        [
            block("chimeric_two_loci", 7, 0, 3, "+", 104, 107, target="chr1"),
            block("chimeric_two_loci", 7, 3, 7, "+", 100, 104, target="chr2"),
        ],
        "not_permuted",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

