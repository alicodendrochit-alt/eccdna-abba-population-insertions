#!/usr/bin/env python3
"""Classify insertion-to-reference alignments for AB -> BA circular permutation."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


@dataclass(frozen=True)
class Block:
    variant_id: str
    query_len: int
    query_start: int
    query_end: int
    strand: str
    target_name: str
    target_len: int
    target_start: int
    target_end: int
    mapq: int = 60
    identity: float | None = None

    @property
    def query_span(self) -> int:
        return max(0, self.query_end - self.query_start)

    @property
    def target_span(self) -> int:
        return max(0, self.target_end - self.target_start)


def parse_paf(path: Path) -> list[Block]:
    blocks: list[Block] = []
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise ValueError(f"PAF line has fewer than 12 columns: {line[:120]}")
            identity = None
            matches = int(fields[9])
            aln_len = int(fields[10])
            if aln_len:
                identity = matches / aln_len
            blocks.append(
                Block(
                    variant_id=fields[0],
                    query_len=int(fields[1]),
                    query_start=int(fields[2]),
                    query_end=int(fields[3]),
                    strand=fields[4],
                    target_name=fields[5],
                    target_len=int(fields[6]),
                    target_start=int(fields[7]),
                    target_end=int(fields[8]),
                    mapq=int(fields[11]),
                    identity=identity,
                )
            )
    return blocks


def open_text(path: Path):
    if path.suffix == ".gz":
        import gzip

        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def interval_coverage(intervals: Iterable[tuple[int, int]]) -> int:
    merged: list[list[int]] = []
    for start, end in sorted((s, e) for s, e in intervals if e > s):
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return sum(end - start for start, end in merged)


def is_nonzero_rotation(values: list[int], reference: list[int]) -> bool:
    if len(values) != len(reference) or len(values) < 2:
        return False
    for shift in range(1, len(reference)):
        if values == reference[shift:] + reference[:shift]:
            return True
    return False


def rank_blocks_by_target(blocks: list[Block]) -> dict[Block, int]:
    ordered = sorted(blocks, key=lambda b: (b.target_start, b.target_end))
    return {block: idx + 1 for idx, block in enumerate(ordered)}


def filter_blocks(
    blocks: Iterable[Block],
    *,
    min_block_len: int,
    min_mapq: int,
    min_identity: float,
) -> list[Block]:
    kept = []
    for block in blocks:
        if block.query_span < min_block_len:
            continue
        if block.target_span < min_block_len:
            continue
        if block.mapq < min_mapq:
            continue
        if block.identity is not None and block.identity < min_identity:
            continue
        kept.append(block)
    return kept


def best_compact_group(blocks: list[Block], max_source_span: int) -> list[Block]:
    """Pick the same-target/same-strand group with best query coverage."""
    best: list[Block] = []
    best_score: tuple[int, int, int] = (-1, -1, -1)
    grouped: dict[tuple[str, str], list[Block]] = defaultdict(list)
    for block in blocks:
        grouped[(block.target_name, block.strand)].append(block)

    for group in grouped.values():
        group = sorted(group, key=lambda b: (b.target_start, b.target_end))
        for i in range(len(group)):
            current: list[Block] = []
            for block in group[i:]:
                trial = current + [block]
                span = max(b.target_end for b in trial) - min(b.target_start for b in trial)
                if span > max_source_span:
                    break
                current = trial
                qcov = interval_coverage((b.query_start, b.query_end) for b in current)
                score = (qcov, len(current), -span)
                if score > best_score:
                    best_score = score
                    best = current
    return best


def classify_variant(
    blocks: list[Block],
    *,
    min_block_len: int = 50,
    min_mapq: int = 20,
    min_identity: float = 0.85,
    min_query_coverage: float = 0.80,
    min_source_coverage: float = 0.80,
    max_source_span: int = 10_000,
    max_overlap_fraction: float = 0.20,
) -> dict[str, str | int | float]:
    blocks = filter_blocks(
        blocks,
        min_block_len=min_block_len,
        min_mapq=min_mapq,
        min_identity=min_identity,
    )
    if not blocks:
        return {"class": "no_usable_alignment", "reason": "no block passed filters"}

    group = best_compact_group(blocks, max_source_span=max_source_span)
    if len(group) < 2:
        return {"class": "not_permuted", "reason": "fewer than two compact blocks"}

    query_len = group[0].query_len
    query_covered = interval_coverage((b.query_start, b.query_end) for b in group)
    source_covered = interval_coverage((b.target_start, b.target_end) for b in group)
    query_span_sum = sum(b.query_span for b in group)
    source_span_sum = sum(b.target_span for b in group)
    query_overlap_fraction = 1.0 - (query_covered / query_span_sum) if query_span_sum else 1.0
    source_overlap_fraction = 1.0 - (source_covered / source_span_sum) if source_span_sum else 1.0
    qcov = query_covered / query_len
    source_span = max(b.target_end for b in group) - min(b.target_start for b in group)
    source_coverage = source_covered / source_span if source_span else 0.0
    if qcov < min_query_coverage:
        return {
            "class": "low_query_coverage",
            "reason": f"query coverage {qcov:.3f} below threshold",
            "query_coverage": round(qcov, 4),
            "source_span": source_span,
        }
    if source_coverage < min_source_coverage:
        return {
            "class": "low_source_coverage",
            "reason": f"source coverage {source_coverage:.3f} below threshold",
            "query_coverage": round(qcov, 4),
            "source_coverage": round(source_coverage, 4),
            "source_span": source_span,
            "block_count": len(group),
        }
    if query_overlap_fraction > max_overlap_fraction or source_overlap_fraction > max_overlap_fraction:
        return {
            "class": "overlapping_blocks",
            "reason": "alignment blocks overlap too much to support distinct A/B pieces",
            "query_coverage": round(qcov, 4),
            "source_coverage": round(source_coverage, 4),
            "source_span": source_span,
            "query_overlap_fraction": round(query_overlap_fraction, 4),
            "source_overlap_fraction": round(source_overlap_fraction, 4),
            "block_count": len(group),
        }

    ranks = rank_blocks_by_target(group)
    query_order = sorted(group, key=lambda b: (b.query_start, b.query_end))
    rank_order = [ranks[b] for b in query_order]
    n = len(rank_order)
    plus_reference = list(range(1, n + 1))
    minus_reference = list(range(n, 0, -1))

    if group[0].strand == "+":
        if is_nonzero_rotation(rank_order, plus_reference):
            event_class = "circular_permutation_same_strand"
            reason = "query block order is a non-zero cyclic shift of source order"
        elif rank_order == plus_reference:
            event_class = "linear_same_order"
            reason = "query block order matches source order"
        elif rank_order == minus_reference:
            event_class = "reversed_order_not_rotation"
            reason = "query block order is reversed, not a circular shift"
        else:
            event_class = "complex_order"
            reason = "query block order is neither linear nor cyclic"
    else:
        if is_nonzero_rotation(rank_order, minus_reference):
            event_class = "circular_permutation_reverse_strand"
            reason = "query order is a cyclic shift of reverse-strand source order"
        elif rank_order == minus_reference:
            event_class = "linear_reverse_strand"
            reason = "query order matches reverse-strand linear copy"
        elif rank_order == plus_reference:
            event_class = "same_order_on_minus_strand"
            reason = "minus-strand blocks appear in plus-coordinate order"
        else:
            event_class = "complex_reverse_order"
            reason = "minus-strand block order is neither linear nor cyclic"

    return {
        "class": event_class,
        "reason": reason,
        "target_name": group[0].target_name,
        "strand": group[0].strand,
        "query_coverage": round(qcov, 4),
        "source_coverage": round(source_coverage, 4),
        "source_start": min(b.target_start for b in group),
        "source_end": max(b.target_end for b in group),
        "source_span": source_span,
        "query_overlap_fraction": round(query_overlap_fraction, 4),
        "source_overlap_fraction": round(source_overlap_fraction, 4),
        "block_count": len(group),
        "rank_order": ",".join(str(x) for x in rank_order),
        "query_blocks": ";".join(f"{b.query_start}-{b.query_end}" for b in query_order),
        "source_blocks": ";".join(f"{b.target_start}-{b.target_end}" for b in query_order),
    }


def load_metadata(path: Path | None) -> dict[str, dict[str, str]]:
    if path is None:
        return {}
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {row["variant_id"]: row for row in reader}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", type=Path, required=True)
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--min-block-len", type=int, default=50)
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--min-identity", type=float, default=0.85)
    parser.add_argument("--min-query-coverage", type=float, default=0.80)
    parser.add_argument("--min-source-coverage", type=float, default=0.80)
    parser.add_argument("--max-source-span", type=int, default=10_000)
    parser.add_argument("--max-overlap-fraction", type=float, default=0.20)
    args = parser.parse_args()

    by_variant: dict[str, list[Block]] = defaultdict(list)
    for block in parse_paf(args.paf):
        by_variant[block.variant_id].append(block)

    metadata = load_metadata(args.metadata)
    fieldnames = [
        "variant_id",
        "class",
        "reason",
        "chrom",
        "pos",
        "svtype",
        "svlen",
        "inserted_len",
        "AC",
        "AF",
        "AC_AFR",
        "AC_AMR",
        "AC_EAS",
        "AC_FIN",
        "AC_NFE",
        "AC_SAS",
        "target_name",
        "strand",
        "query_coverage",
        "source_coverage",
        "source_start",
        "source_end",
        "source_span",
        "query_overlap_fraction",
        "source_overlap_fraction",
        "block_count",
        "rank_order",
        "query_blocks",
        "source_blocks",
    ]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for variant_id in sorted(by_variant):
            row = {"variant_id": variant_id}
            row.update(metadata.get(variant_id, {}))
            row.update(
                classify_variant(
                    by_variant[variant_id],
                    min_block_len=args.min_block_len,
                    min_mapq=args.min_mapq,
                    min_identity=args.min_identity,
                    min_query_coverage=args.min_query_coverage,
                    min_source_coverage=args.min_source_coverage,
                    max_source_span=args.max_source_span,
                    max_overlap_fraction=args.max_overlap_fraction,
                )
            )
            writer.writerow(row)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
