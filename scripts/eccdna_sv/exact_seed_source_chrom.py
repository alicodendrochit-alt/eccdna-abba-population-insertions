#!/usr/bin/env python3
"""Exact-seed alignment of all insertion alleles to one source chromosome.

This is a conservative fallback for environments without minimap2. It indexes
fixed-length exact seeds from all query alleles, scans one source chromosome,
extends exact matches, and emits PAF-like blocks. It is intended for finding
high-identity source candidates; gapped or mutated sources require minimap2.
"""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path


BASE_CODE = {
    "A": 0,
    "C": 1,
    "G": 2,
    "T": 3,
    "a": 0,
    "c": 1,
    "g": 2,
    "t": 3,
}


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name:
                records[name].append(line.upper())
    return {key: "".join(parts) for key, parts in records.items()}


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def encode_kmer(seq: str) -> int | None:
    code = 0
    for base in seq:
        value = BASE_CODE.get(base)
        if value is None:
            return None
        code = (code << 2) | value
    return code


def iter_rolling_kmers(seq: str, k: int):
    mask = (1 << (2 * k)) - 1
    code = 0
    valid = 0
    for idx, base in enumerate(seq):
        value = BASE_CODE.get(base)
        if value is None:
            code = 0
            valid = 0
            continue
        code = ((code << 2) | value) & mask
        valid += 1
        if valid >= k:
            yield idx - k + 1, code


def build_query_seed_map(
    names: list[str],
    plus_seqs: list[str],
    minus_seqs: list[str],
    *,
    k: int,
    seed_step: int,
    max_query_occ: int,
) -> dict[int, list[tuple[int, int, str]]]:
    seed_map: dict[int, list[tuple[int, int, str]] | None] = {}
    for qidx, seq in enumerate(plus_seqs):
        for strand, oriented in (("+", seq), ("-", minus_seqs[qidx])):
            if len(oriented) < k:
                continue
            for qpos in range(0, len(oriented) - k + 1, seed_step):
                code = encode_kmer(oriented[qpos : qpos + k])
                if code is None:
                    continue
                entries = seed_map.setdefault(code, [])
                if entries is None:
                    continue
                entries.append((qidx, qpos, strand))
                if len(entries) > max_query_occ:
                    seed_map[code] = None
    return {code: entries for code, entries in seed_map.items() if entries}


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


def add_hit(
    hits: dict[int, set[tuple[int, int, int, int, str]]],
    qidx: int,
    hit: tuple[int, int, int, int, str],
    *,
    max_raw_hits_per_query: int,
) -> None:
    bucket = hits[qidx]
    if len(bucket) >= max_raw_hits_per_query:
        return
    bucket.add(hit)


def contained(candidate: tuple[int, int, int, int, str], kept: list[tuple[int, int, int, int, str]]) -> bool:
    qs, qe, rs, re, strand = candidate
    for kqs, kqe, krs, kre, kstrand in kept:
        if strand != kstrand:
            continue
        if qs >= kqs and qe <= kqe and rs >= krs and re <= kre:
            return True
    return False


def prune_hits(
    raw_hits: set[tuple[int, int, int, int, str]],
    *,
    max_blocks: int,
) -> list[tuple[int, int, int, int, str]]:
    ordered = sorted(raw_hits, key=lambda item: (item[1] - item[0], item[3] - item[2]), reverse=True)
    kept: list[tuple[int, int, int, int, str]] = []
    for item in ordered:
        if contained(item, kept):
            continue
        kept.append(item)
        if len(kept) >= max_blocks:
            break
    return sorted(kept, key=lambda item: (item[0], item[1], item[2], item[3], item[4]))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-fasta", type=Path, required=True)
    parser.add_argument("--query-fasta", type=Path, required=True)
    parser.add_argument("--out-paf", type=Path, required=True)
    parser.add_argument("--k", type=int, default=50)
    parser.add_argument("--seed-step", type=int, default=25)
    parser.add_argument("--min-match", type=int, default=50)
    parser.add_argument("--max-query-occ", type=int, default=40)
    parser.add_argument("--max-raw-hits-per-query", type=int, default=600)
    parser.add_argument("--max-blocks-per-query", type=int, default=120)
    args = parser.parse_args()

    references = read_fasta(args.reference_fasta)
    if len(references) != 1:
        raise ValueError("Expected exactly one source chromosome FASTA record.")
    target_name, ref_seq = next(iter(references.items()))
    queries = read_fasta(args.query_fasta)
    names = list(queries)
    plus = [queries[name] for name in names]
    minus = [revcomp(seq) for seq in plus]

    print(f"source={target_name} source_len={len(ref_seq)} queries={len(names)}", flush=True)
    seed_map = build_query_seed_map(
        names,
        plus,
        minus,
        k=args.k,
        seed_step=args.seed_step,
        max_query_occ=args.max_query_occ,
    )
    total_entries = sum(len(entries) for entries in seed_map.values())
    print(f"query_seed_codes={len(seed_map)} query_seed_entries={total_entries}", flush=True)

    hits: dict[int, set[tuple[int, int, int, int, str]]] = defaultdict(set)
    seed_hits = 0
    for rpos, code in iter_rolling_kmers(ref_seq, args.k):
        entries = seed_map.get(code)
        if not entries:
            continue
        seed_hits += len(entries)
        for qidx, oqpos, strand in entries:
            oriented = plus[qidx] if strand == "+" else minus[qidx]
            oqs, oqe, rs, re = extend_exact(oriented, ref_seq, oqpos, rpos, args.k)
            if oqe - oqs < args.min_match:
                continue
            if strand == "+":
                qs, qe = oqs, oqe
            else:
                qs, qe = len(plus[qidx]) - oqe, len(plus[qidx]) - oqs
            add_hit(
                hits,
                qidx,
                (qs, qe, rs, re, strand),
                max_raw_hits_per_query=args.max_raw_hits_per_query,
            )
    print(f"seed_hits={seed_hits} queries_with_hits={len(hits)}", flush=True)

    args.out_paf.parent.mkdir(parents=True, exist_ok=True)
    emitted = 0
    with args.out_paf.open("w", encoding="utf-8") as out:
        for qidx, raw in sorted(hits.items(), key=lambda kv: names[kv[0]]):
            blocks = prune_hits(raw, max_blocks=args.max_blocks_per_query)
            qname = names[qidx]
            qlen = len(plus[qidx])
            for qs, qe, rs, re, strand in blocks:
                length = qe - qs
                out.write(
                    "\t".join(
                        [
                            qname,
                            str(qlen),
                            str(qs),
                            str(qe),
                            strand,
                            target_name,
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
    print(f"emitted_blocks={emitted}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

