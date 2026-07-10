#!/usr/bin/env python3
"""Build a reverse-complement insertion control from existing PAF alignments.

The exact-seed source screen indexes each insertion allele in both orientations.
Therefore reverse-complementing every query allele is equivalent to flipping the
query strand and reflecting query coordinates in the existing PAF files.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from classify_ab_ba import Block, classify_variant, load_metadata, open_text


PRIMARY_SOURCE_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

CLASSIFIED_FIELDNAMES = [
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

CANDIDATE_FIELDNAMES = [
    "variant_id",
    "class",
    "chrom",
    "pos",
    "svtype",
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
    "source_start",
    "source_end",
    "source_span",
    "strand",
    "query_coverage",
    "source_coverage",
    "query_overlap_fraction",
    "source_overlap_fraction",
    "block_count",
    "rank_order",
    "query_blocks",
    "source_blocks",
]


def iter_paf(path: Path):
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise ValueError(f"PAF line has fewer than 12 columns: {line[:120]}")
            matches = int(fields[9])
            aln_len = int(fields[10])
            yield Block(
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
                identity=matches / aln_len if aln_len else None,
            )


def revcomp_query_block(block: Block) -> Block:
    return Block(
        variant_id=block.variant_id,
        query_len=block.query_len,
        query_start=block.query_len - block.query_end,
        query_end=block.query_len - block.query_start,
        strand="-" if block.strand == "+" else "+",
        target_name=block.target_name,
        target_len=block.target_len,
        target_start=block.target_start,
        target_end=block.target_end,
        mapq=block.mapq,
        identity=block.identity,
    )


def classify_one_chrom(
    chrom: str,
    in_paf: Path,
    metadata: dict[str, dict[str, str]],
    out_dir: Path,
) -> list[dict[str, str]]:
    by_variant: dict[str, list[Block]] = defaultdict(list)
    for block in iter_paf(in_paf):
        by_variant[block.variant_id].append(revcomp_query_block(block))

    classified = out_dir / f"source_{chrom}.ab_ba_candidates.tsv"
    candidates = out_dir / f"source_{chrom}.circular_permutation_candidates.tsv"
    candidate_rows: list[dict[str, str]] = []
    class_counts: Counter[str] = Counter()

    with classified.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CLASSIFIED_FIELDNAMES, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for variant_id in sorted(by_variant):
            row: dict[str, str] = {"variant_id": variant_id}
            row.update(metadata.get(variant_id, {}))
            row.update(
                classify_variant(
                    by_variant[variant_id],
                    min_block_len=50,
                    min_mapq=0,
                    min_identity=0.95,
                    min_query_coverage=0.80,
                    min_source_coverage=0.80,
                    max_source_span=5000,
                    max_overlap_fraction=0.20,
                )
            )
            class_counts[str(row["class"])] += 1
            writer.writerow(row)
            if str(row["class"]).startswith("circular_permutation"):
                candidate_rows.append(row)

    with candidates.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CANDIDATE_FIELDNAMES, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(candidate_rows)

    compact = ", ".join(f"{key}={value}" for key, value in class_counts.most_common(5))
    print(f"{chrom}\tvariants={len(by_variant)}\tcandidates={len(candidate_rows)}\t{compact}", flush=True)
    return candidate_rows


def combine_candidate_rows(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CANDIDATE_FIELDNAMES, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path("data/genomewide_sources"))
    parser.add_argument("--metadata", type=Path, default=Path("data/raw/pilot.insertions.tsv"))
    parser.add_argument("--out-dir", type=Path, default=Path("data/genomewide_sources_revcomp_paf_control"))
    parser.add_argument("--source-chrom", action="append", choices=PRIMARY_SOURCE_CHROMS)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    metadata = load_metadata(args.metadata)
    all_candidate_rows: list[dict[str, str]] = []
    for chrom in args.source_chrom or PRIMARY_SOURCE_CHROMS:
        in_paf = args.source_dir / f"source_{chrom}.all_insertions.exact.paf"
        all_candidate_rows.extend(classify_one_chrom(chrom, in_paf, metadata, args.out_dir))

    combined = args.out_dir / "genomewide_source.circular_permutation_candidates.tsv"
    combine_candidate_rows(combined, all_candidate_rows)
    print(f"combined_candidates={len(all_candidate_rows)}")
    print(f"wrote={combined}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
