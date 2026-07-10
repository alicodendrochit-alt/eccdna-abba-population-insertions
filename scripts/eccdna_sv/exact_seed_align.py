#!/usr/bin/env python3
"""Small exact-seed aligner for chromosome-scale AB -> BA pilot screens.

This is intentionally conservative. It only emits exact-match blocks and is not
a replacement for minimap2. Its use here is to test the circular-permutation
classifier on a small local pilot when a full aligner is unavailable.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name: str | None = None
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line.upper())
    return {key: "".join(parts) for key, parts in records.items()}


def read_metadata(path: Path | None) -> dict[str, dict[str, str]]:
    if path is None:
        return {}
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {row["variant_id"]: row for row in reader}


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def iter_kmers(seq: str, k: int, step: int):
    for pos in range(0, len(seq) - k + 1, step):
        kmer = seq[pos : pos + k]
        if "N" not in kmer:
            yield pos, kmer


def collect_query_kmers(queries: dict[str, str], k: int, step: int) -> set[str]:
    kmers: set[str] = set()
    for seq in queries.values():
        for _pos, kmer in iter_kmers(seq, k, step):
            kmers.add(kmer)
        for _pos, kmer in iter_kmers(revcomp(seq), k, step):
            kmers.add(kmer)
    return kmers


def build_reference_index(ref: str, wanted: set[str], k: int, max_occ: int) -> dict[str, list[int] | None]:
    index: dict[str, list[int] | None] = {}
    for pos in range(0, len(ref) - k + 1):
        kmer = ref[pos : pos + k]
        if kmer not in wanted:
            continue
        current = index.setdefault(kmer, [])
        if current is None:
            continue
        current.append(pos)
        if len(current) > max_occ:
            index[kmer] = None
    return index


def extend_exact(query: str, ref: str, qpos: int, rpos: int, k: int) -> tuple[int, int, int, int]:
    qs, rs = qpos, rpos
    qe, re = qpos + k, rpos + k
    while qs > 0 and rs > 0 and query[qs - 1] == ref[rs - 1]:
        qs -= 1
        rs -= 1
    while qe < len(query) and re < len(ref) and query[qe] == ref[re]:
        qe += 1
        re += 1
    return qs, qe, rs, re


def contained(candidate: tuple[int, int, int, int, str], kept: list[tuple[int, int, int, int, str]]) -> bool:
    qs, qe, rs, re, strand = candidate
    for kqs, kqe, krs, kre, kstrand in kept:
        if strand != kstrand:
            continue
        if qs >= kqs and qe <= kqe and rs >= krs and re <= kre:
            return True
    return False


def exact_blocks_for_query(
    seq: str,
    ref: str,
    index: dict[str, list[int] | None],
    *,
    k: int,
    seed_step: int,
    min_match: int,
    max_blocks: int,
) -> list[tuple[int, int, int, int, str]]:
    raw: set[tuple[int, int, int, int, str]] = set()

    for strand, oriented in (("+", seq), ("-", revcomp(seq))):
        for qpos, kmer in iter_kmers(oriented, k, seed_step):
            positions = index.get(kmer)
            if not positions:
                continue
            for rpos in positions:
                oqs, oqe, rs, re = extend_exact(oriented, ref, qpos, rpos, k)
                if oqe - oqs < min_match:
                    continue
                if strand == "+":
                    qs, qe = oqs, oqe
                else:
                    qs, qe = len(seq) - oqe, len(seq) - oqs
                raw.add((qs, qe, rs, re, strand))

    ordered = sorted(raw, key=lambda x: (x[1] - x[0], x[3] - x[2]), reverse=True)
    kept: list[tuple[int, int, int, int, str]] = []
    for item in ordered:
        if contained(item, kept):
            continue
        kept.append(item)
        if len(kept) >= max_blocks:
            break
    return sorted(kept, key=lambda x: (x[0], x[1], x[2], x[3], x[4]))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-fasta", type=Path, required=True)
    parser.add_argument("--query-fasta", type=Path, required=True)
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--metadata-chrom")
    parser.add_argument("--out-paf", type=Path, required=True)
    parser.add_argument("--k", type=int, default=17)
    parser.add_argument("--seed-step", type=int, default=3)
    parser.add_argument("--min-match", type=int, default=50)
    parser.add_argument("--max-occ", type=int, default=200)
    parser.add_argument("--max-blocks-per-query", type=int, default=80)
    parser.add_argument("--max-queries", type=int)
    args = parser.parse_args()

    references = read_fasta(args.reference_fasta)
    if len(references) != 1:
        raise ValueError("This pilot aligner expects exactly one reference sequence.")
    ref_name, ref_seq = next(iter(references.items()))
    metadata = read_metadata(args.metadata)
    queries = read_fasta(args.query_fasta)

    if args.metadata_chrom:
        allowed = {
            variant_id
            for variant_id, row in metadata.items()
            if row.get("chrom") == args.metadata_chrom
        }
        queries = {key: seq for key, seq in queries.items() if key in allowed}
    if args.max_queries is not None:
        queries = dict(list(queries.items())[: args.max_queries])

    print(f"reference={ref_name} reference_len={len(ref_seq)} queries={len(queries)}")
    wanted = collect_query_kmers(queries, args.k, args.seed_step)
    print(f"query_kmers={len(wanted)}")
    index = build_reference_index(ref_seq, wanted, args.k, args.max_occ)
    indexed = sum(1 for value in index.values() if value)
    repetitive = sum(1 for value in index.values() if value is None)
    print(f"indexed_kmers={indexed} skipped_repetitive_kmers={repetitive}")

    args.out_paf.parent.mkdir(parents=True, exist_ok=True)
    emitted = 0
    with args.out_paf.open("w", encoding="utf-8") as out:
        for qname, qseq in queries.items():
            blocks = exact_blocks_for_query(
                qseq,
                ref_seq,
                index,
                k=args.k,
                seed_step=args.seed_step,
                min_match=args.min_match,
                max_blocks=args.max_blocks_per_query,
            )
            for qs, qe, rs, re, strand in blocks:
                length = qe - qs
                out.write(
                    "\t".join(
                        [
                            qname,
                            str(len(qseq)),
                            str(qs),
                            str(qe),
                            strand,
                            ref_name,
                            str(len(ref_seq)),
                            str(rs),
                            str(re),
                            str(length),
                            str(length),
                            "60",
                        ]
                    )
                    + "\n"
                )
                emitted += 1
    print(f"emitted_blocks={emitted}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

