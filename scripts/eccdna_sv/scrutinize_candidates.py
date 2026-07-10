#!/usr/bin/env python3
"""Add sequence, breakpoint, and local-SV context to candidate TSVs."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path

from breakpoint_features import features_for_interval, features_for_interval_with_slop


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def read_fasta_records(path: Path) -> dict[str, str]:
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


def read_one_fasta(path: Path) -> str:
    records = read_fasta_records(path)
    if len(records) != 1:
        raise ValueError(f"Expected one FASTA record in {path}")
    return next(iter(records.values()))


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


def n_fraction(seq: str, start: int, end: int) -> float:
    start = max(0, start)
    end = min(len(seq), end)
    if end <= start:
        return 1.0
    sub = seq[start:end]
    return sub.count("N") / len(sub)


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


def record_span(pos: int, ref: str, alt: str, svtype: str) -> tuple[int, int]:
    if svtype == "INS":
        return pos, pos
    return pos, pos + max(len(ref), 1) - 1


def overlaps(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return a_start <= b_end and b_start <= a_end


def load_sv_records(vcf: Path, chroms: set[str]) -> dict[str, list[dict[str, object]]]:
    by_chrom: dict[str, list[dict[str, object]]] = defaultdict(list)
    with open_text(vcf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            chrom = fields[0]
            if chrom not in chroms:
                continue
            pos = int(fields[1])
            record_id = fields[2]
            ref = fields[3]
            alt = fields[4].split(",")[0]
            info = parse_info(fields[7])
            svtype = svtype_from_id(record_id, info)
            start, end = record_span(pos, ref, alt, svtype)
            by_chrom[chrom].append(
                {
                    "id": record_id,
                    "start": start,
                    "end": end,
                    "svtype": svtype,
                    "AC": info.get("AC", ""),
                    "AF": info.get("AF", ""),
                }
            )
    for records in by_chrom.values():
        records.sort(key=lambda row: int(row["start"]))
    return by_chrom


def count_records(records: list[dict[str, object]], start: int, end: int, candidate_id: str) -> tuple[int, int, float]:
    n = 0
    n_excluding_self = 0
    max_af = 0.0
    for record in records:
        r_start = int(record["start"])
        if r_start > end:
            break
        if overlaps(r_start, int(record["end"]), start, end):
            n += 1
            if record["id"] != candidate_id:
                n_excluding_self += 1
                try:
                    max_af = max(max_af, float(record["AF"]))
                except Exception:
                    pass
    return n, n_excluding_self, max_af


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--query-fasta", type=Path, default=Path("data/raw/pilot.insertions.fa"))
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--vcf", type=Path, default=Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-mh", type=int, default=20)
    parser.add_argument("--mh-boundary-slop", type=int, default=5)
    args = parser.parse_args()

    with args.candidates.open(encoding="utf-8") as handle:
        candidates = list(csv.DictReader(handle, delimiter="\t"))
    chroms = {row["chrom"] for row in candidates} | {row.get("target_name", row["chrom"]) for row in candidates}
    query_sequences = read_fasta_records(args.query_fasta)
    sv_records = load_sv_records(args.vcf, chroms)

    references: dict[str, str] = {}
    for chrom in sorted(chroms, key=lambda c: PRIMARY_CHROMS.index(c) if c in PRIMARY_CHROMS else 999):
        references[chrom] = read_one_fasta(args.raw_dir / f"{chrom}.fa.gz")

    extra_fields = [
        "seq_entropy",
        "seq_max_homopolymer",
        "seq_at_fraction",
        "left_flank_3mer",
        "start_3mer",
        "end_3mer",
        "right_flank_3mer",
        "mh_start_vs_after_end",
        "mh_end_vs_before_start",
        "mh_flanking_max",
        "mh_terminal_inside",
        "has_3bp_flanking_mh",
        "has_3bp_terminal_mh",
        "mh_start_vs_after_end_fuzzy1_id80",
        "mh_end_vs_before_start_fuzzy1_id80",
        "mh_flanking_max_fuzzy1_id80",
        "mh_terminal_inside_fuzzy1_id80",
        "has_5bp_flanking_mh_fuzzy1_id80",
        "has_5bp_terminal_mh_fuzzy1_id80",
        "gc_start_end_6bp",
        "mh_flanking_max_slop5",
        "mh_flanking_best_start_shift_slop5",
        "mh_flanking_best_end_shift_slop5",
        "has_3bp_flanking_mh_slop5",
        "mh_terminal_inside_slop5",
        "mh_terminal_best_start_shift_slop5",
        "mh_terminal_best_end_shift_slop5",
        "has_3bp_terminal_mh_slop5",
        "mh_flanking_max_fuzzy1_id80_slop5",
        "mh_flanking_fuzzy1_id80_best_start_shift_slop5",
        "mh_flanking_fuzzy1_id80_best_end_shift_slop5",
        "has_5bp_flanking_mh_fuzzy1_id80_slop5",
        "mh_terminal_inside_fuzzy1_id80_slop5",
        "mh_terminal_fuzzy1_id80_best_start_shift_slop5",
        "mh_terminal_fuzzy1_id80_best_end_shift_slop5",
        "has_5bp_terminal_mh_fuzzy1_id80_slop5",
        "source_exact_sv_count",
        "source_pm10kb_sv_count",
        "source_pm50kb_sv_count",
        "source_pm10kb_sv_count_excluding_self",
        "source_pm50kb_sv_count_excluding_self",
        "insertion_exact_sv_count",
        "insertion_pm10kb_sv_count",
        "insertion_pm50kb_sv_count",
        "insertion_pm10kb_sv_count_excluding_self",
        "insertion_pm50kb_sv_count_excluding_self",
        "source_pm50kb_max_neighbor_af",
        "insertion_pm50kb_max_neighbor_af",
        "source_interval_n_fraction",
        "source_pm50kb_n_fraction",
        "insertion_pm50kb_n_fraction",
        "scrutiny_flags",
    ]

    for row in candidates:
        insertion_chrom = row["chrom"]
        source_chrom = row.get("target_name") or insertion_chrom
        source_ref = references[source_chrom]
        insertion_ref = references[insertion_chrom]
        seq = query_sequences[row["variant_id"]]
        source_start = int(row["source_start"])
        source_end = int(row["source_end"])
        insertion_pos = int(row["pos"])
        candidate_id = row["variant_id"].rsplit("_alt", 1)[0]

        row["seq_entropy"] = f"{entropy(seq):.4f}"
        row["seq_max_homopolymer"] = str(max_homopolymer(seq))
        row["seq_at_fraction"] = f"{(seq.count('A') + seq.count('T')) / len(seq):.4f}"

        if source_start >= args.max_mh and source_end + args.max_mh <= len(source_ref):
            features = features_for_interval(source_ref, source_start, source_end, args.max_mh)
            features.update(
                features_for_interval_with_slop(
                    source_ref,
                    source_start,
                    source_end,
                    args.max_mh,
                    args.mh_boundary_slop,
                )
            )
            row.update({key: str(value) for key, value in features.items()})
        else:
            for key in extra_fields[3:36]:
                row[key] = ""

        source_records = sv_records[source_chrom]
        insertion_records = sv_records[insertion_chrom]
        source_exact = count_records(source_records, source_start, source_end, candidate_id)
        source_pm10 = count_records(source_records, source_start - 10_000, source_end + 10_000, candidate_id)
        source_pm50 = count_records(source_records, source_start - 50_000, source_end + 50_000, candidate_id)
        insert_exact = count_records(insertion_records, insertion_pos, insertion_pos, candidate_id)
        insert_pm10 = count_records(insertion_records, insertion_pos - 10_000, insertion_pos + 10_000, candidate_id)
        insert_pm50 = count_records(insertion_records, insertion_pos - 50_000, insertion_pos + 50_000, candidate_id)

        row["source_exact_sv_count"] = str(source_exact[0])
        row["source_pm10kb_sv_count"] = str(source_pm10[0])
        row["source_pm50kb_sv_count"] = str(source_pm50[0])
        row["source_pm10kb_sv_count_excluding_self"] = str(source_pm10[1])
        row["source_pm50kb_sv_count_excluding_self"] = str(source_pm50[1])
        row["insertion_exact_sv_count"] = str(insert_exact[0])
        row["insertion_pm10kb_sv_count"] = str(insert_pm10[0])
        row["insertion_pm50kb_sv_count"] = str(insert_pm50[0])
        row["insertion_pm10kb_sv_count_excluding_self"] = str(insert_pm10[1])
        row["insertion_pm50kb_sv_count_excluding_self"] = str(insert_pm50[1])
        row["source_pm50kb_max_neighbor_af"] = f"{source_pm50[2]:.6g}"
        row["insertion_pm50kb_max_neighbor_af"] = f"{insert_pm50[2]:.6g}"
        row["source_interval_n_fraction"] = f"{n_fraction(source_ref, source_start, source_end):.4f}"
        row["source_pm50kb_n_fraction"] = f"{n_fraction(source_ref, source_start - 50_000, source_end + 50_000):.4f}"
        row["insertion_pm50kb_n_fraction"] = f"{n_fraction(insertion_ref, insertion_pos - 50_000, insertion_pos + 50_000):.4f}"

        flags = []
        if float(row["query_coverage"]) < 0.95:
            flags.append("query_cov_lt_0.95")
        if float(row["source_coverage"]) < 0.95:
            flags.append("source_cov_lt_0.95")
        if float(row["source_overlap_fraction"]) > 0.05:
            flags.append("source_overlap_gt_0.05")
        if float(row["query_overlap_fraction"]) > 0.05:
            flags.append("query_overlap_gt_0.05")
        if int(row["source_pm50kb_sv_count_excluding_self"]) > 0:
            flags.append("source_neighbor_svs")
        if int(row["insertion_pm50kb_sv_count_excluding_self"]) > 5:
            flags.append("insertion_sv_dense")
        if float(row["source_pm50kb_n_fraction"]) > 0.05:
            flags.append("source_pm50kb_has_N")
        if int(row["seq_max_homopolymer"]) >= 20:
            flags.append("long_homopolymer")
        row["scrutiny_flags"] = ",".join(flags) if flags else "clean_basic_filters"

    fieldnames = list(candidates[0].keys()) if candidates else []
    for field in extra_fields:
        if field not in fieldnames:
            fieldnames.append(field)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(candidates)

    print(f"wrote={args.out} n={len(candidates)}")
    print("flags")
    flag_counter = Counter()
    for row in candidates:
        for flag in row["scrutiny_flags"].split(","):
            flag_counter[flag] += 1
    for flag, count in flag_counter.most_common():
        print(f"{flag}\t{count}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
