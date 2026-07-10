#!/usr/bin/env python3
"""Pretty-print one candidate and summarize nearby SV context."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from collections import Counter
from pathlib import Path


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


def parse_intervals(text: str) -> list[tuple[int, int]]:
    return [tuple(map(int, item.split("-"))) for item in text.split(";") if item]


def interval_coverage(intervals: list[tuple[int, int]]) -> tuple[int, list[tuple[int, int]]]:
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return sum(end - start for start, end in merged), [(s, e) for s, e in merged]


def entropy(seq: str) -> float:
    counts = Counter(seq)
    n = len(seq)
    return -sum((value / n) * math.log2(value / n) for value in counts.values())


def max_homopolymer(seq: str) -> int:
    best = current = 0
    previous = None
    for base in seq:
        current = current + 1 if base == previous else 1
        previous = base
        best = max(best, current)
    return best


def parse_info(info: str) -> dict[str, str | bool]:
    parsed: dict[str, str | bool] = {}
    if info == ".":
        return parsed
    for item in info.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            parsed[key] = value
        else:
            parsed[item] = True
    return parsed


def svtype_from_id(record_id: str, info: dict[str, str | bool]) -> str:
    value = info.get("SVTYPE")
    if isinstance(value, str) and value:
        return value
    for part in record_id.split("-"):
        if part in {"INS", "DEL", "DUP", "INV", "COMPLEX", "BND"}:
            return part
    return "OTHER"


def vcf_span(pos: int, ref: str, alt: str, svtype: str) -> tuple[int, int]:
    if svtype == "INS":
        return pos, pos
    return pos, pos + max(len(ref), 1) - 1


def overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return a_start <= b_end and b_start <= a_end


def summarize_records(records: list[dict[str, str | int | float]]) -> dict[str, object]:
    counts = Counter(str(record["svtype"]) for record in records)
    afs = [float(record["AF"]) for record in records if record.get("AF") not in ("", None)]
    return {
        "n": len(records),
        "types": dict(counts),
        "max_af": max(afs) if afs else None,
        "median_af": sorted(afs)[len(afs) // 2] if afs else None,
    }


def collect_region_records(
    vcf_path: Path,
    chrom: str,
    windows: dict[str, tuple[int, int]],
    candidate_id_without_alt: str,
) -> dict[str, list[dict[str, str | int | float]]]:
    out: dict[str, list[dict[str, str | int | float]]] = {key: [] for key in windows}
    with open_text(vcf_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            rec_chrom, pos_text, record_id, ref, alts, _qual, _flt, info_text = fields[:8]
            if rec_chrom != chrom:
                continue
            pos = int(pos_text)
            info = parse_info(info_text)
            svtype = svtype_from_id(record_id, info)
            alt = alts.split(",")[0]
            start, end = vcf_span(pos, ref, alt, svtype)
            row = {
                "id": record_id,
                "pos": pos,
                "start": start,
                "end": end,
                "svtype": svtype,
                "ref_len": len(ref),
                "alt_len": len(alt) if re.fullmatch("[ACGTNacgtn]+", alt) else 0,
                "AC": info.get("AC", ""),
                "AF": info.get("AF", ""),
                "same_candidate": record_id == candidate_id_without_alt,
            }
            for name, (w_start, w_end) in windows.items():
                if overlap(start, end, w_start, w_end):
                    out[name].append(row)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate-id", required=True)
    parser.add_argument("--candidates", type=Path, default=Path("data/raw/chr22.circular_permutation_candidates.tsv"))
    parser.add_argument("--fasta", type=Path, default=Path("data/raw/pilot.insertions.fa"))
    parser.add_argument("--vcf", type=Path, default=Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz"))
    parser.add_argument("--context", type=int, default=10_000)
    parser.add_argument("--wide-context", type=int, default=50_000)
    args = parser.parse_args()

    candidate = None
    with args.candidates.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["variant_id"] == args.candidate_id:
                candidate = row
                break
    if candidate is None:
        raise SystemExit(f"Candidate not found: {args.candidate_id}")

    seq = read_fasta(args.fasta)[args.candidate_id]
    qblocks = parse_intervals(candidate["query_blocks"])
    sblocks = parse_intervals(candidate["source_blocks"])
    ranks = [int(value) for value in candidate["rank_order"].split(",")]
    q_lengths = [end - start for start, end in qblocks]
    s_lengths = [end - start for start, end in sblocks]

    source_start = int(candidate["source_start"])
    source_end = int(candidate["source_end"])
    source_span = int(candidate["source_span"])
    insertion_pos = int(candidate["pos"])
    qlen = int(candidate["inserted_len"])

    q_covered, q_merged = interval_coverage(qblocks)
    s_covered, s_merged = interval_coverage(sblocks)
    moved_index = ranks.index(1)
    observed_moved_bp = q_lengths[moved_index]
    implied_prefix_bp = sblocks[0][0] - source_start

    print("CANDIDATE")
    display_keys = [
        "variant_id",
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
    ]
    for key in display_keys:
        print(f"{key}: {candidate.get(key, '')}")

    print("\nSEQUENCE")
    print(f"entropy: {entropy(seq):.3f}")
    print(f"max_homopolymer: {max_homopolymer(seq)}")
    print(f"AT_fraction: {(seq.count('A') + seq.count('T')) / len(seq):.3f}")

    print("\nBLOCKS")
    print("idx\trank\tquery\tq_bp\tsource\ts_bp")
    for i, ((q_start, q_end), (s_start, s_end), rank) in enumerate(zip(qblocks, sblocks, ranks), 1):
        print(f"{i}\t{rank}\t{q_start}-{q_end}\t{q_end - q_start}\tchr22:{s_start}-{s_end}\t{s_end - s_start}")

    print("\nFRACTIONS")
    print(f"query_aligned: {q_covered}/{qlen} = {q_covered / qlen:.4f}")
    print(f"source_covered: {s_covered}/{source_span} = {s_covered / source_span:.4f}")
    print(f"observed_moved_block: {observed_moved_bp} bp")
    print(f"observed_moved_fraction_of_inserted: {observed_moved_bp / qlen:.4f}")
    print(f"observed_moved_fraction_of_aligned_query: {observed_moved_bp / q_covered:.4f}")
    print(f"implied_source_prefix_before_cut: {implied_prefix_bp} bp")
    print(f"implied_prefix_fraction_of_source_span: {implied_prefix_bp / source_span:.4f}")

    windows = {
        "insertion_site_exact": (insertion_pos, insertion_pos),
        f"insertion_site_pm{args.context}": (insertion_pos - args.context, insertion_pos + args.context),
        f"insertion_site_pm{args.wide_context}": (insertion_pos - args.wide_context, insertion_pos + args.wide_context),
        "source_interval": (source_start, source_end),
        f"source_interval_pm{args.context}": (source_start - args.context, source_end + args.context),
        f"source_interval_pm{args.wide_context}": (source_start - args.wide_context, source_end + args.wide_context),
    }
    print("\nREGION_CONTEXT")
    candidate_id_without_alt = args.candidate_id.rsplit("_alt", 1)[0]
    grouped = collect_region_records(args.vcf, candidate["chrom"], windows, candidate_id_without_alt)
    for name, records in grouped.items():
        summary = summarize_records(records)
        print(f"{name}: {summary}")
        for record in sorted(records, key=lambda r: (bool(r["same_candidate"]), -float(r["AF"] or 0)))[:8]:
            flag = " SAME_CANDIDATE" if record["same_candidate"] else ""
            print(
                "  "
                f"{record['id']}\t{record['svtype']}\t{record['start']}-{record['end']}"
                f"\tAC={record['AC']}\tAF={record['AF']}{flag}"
            )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

