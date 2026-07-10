#!/usr/bin/env python3
"""Filter an original VCF down to AB->BA circular-permutation candidates."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path


ALT_SUFFIX_RE = re.compile(r"_alt(\d+)$")
TIER_ORDER = {"A": 0, "B": 1, "C": 2, "D": 3, "F": 4}


def open_text(path: Path, mode: str = "rt"):
    if path.suffix == ".gz":
        return gzip.open(path, mode, encoding="utf-8")
    return path.open(mode.replace("t", ""), encoding="utf-8")


def record_id_from_candidate_id(variant_id: str) -> str:
    return ALT_SUFFIX_RE.sub("", variant_id)


def alt_index_from_candidate_id(variant_id: str) -> str:
    match = ALT_SUFFIX_RE.search(variant_id)
    return match.group(1) if match else "."


def as_int(value: str, default: int = 0) -> int:
    try:
        return int(float(value))
    except Exception:
        return default


def sortable_rank(row: dict[str, str]) -> tuple[int, int]:
    return (TIER_ORDER.get(row.get("review_tier", "F"), 9), as_int(row.get("review_rank", ""), 999999999))


def unique_values(rows: list[dict[str, str]], field: str) -> list[str]:
    seen: set[str] = set()
    values: list[str] = []
    for row in rows:
        value = row.get(field, "")
        if value and value not in seen:
            seen.add(value)
            values.append(value)
    return values


def comma_join(values: list[str]) -> str:
    return ",".join(values) if values else "."


def source_interval(row: dict[str, str]) -> str:
    chrom = row.get("target_name", ".") or "."
    start = row.get("source_start", ".") or "."
    end = row.get("source_end", ".") or "."
    strand = row.get("strand", ".") or "."
    tier = row.get("review_tier", ".") or "."
    return f"{chrom}:{start}-{end}:{strand}:{tier}"


def load_candidates(path: Path, allowed_tiers: set[str] | None = None) -> dict[str, list[dict[str, str]]]:
    by_record: dict[str, list[dict[str, str]]] = defaultdict(list)
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if not row.get("class", "").startswith("circular_permutation"):
                continue
            if allowed_tiers is not None and row.get("review_tier") not in allowed_tiers:
                continue
            record_id = record_id_from_candidate_id(row["variant_id"])
            by_record[record_id].append(row)

    for rows in by_record.values():
        rows.sort(key=sortable_rank)
    return by_record


def abba_info(rows: list[dict[str, str]]) -> str:
    best = rows[0]
    insertion_chroms = unique_values(rows, "chrom")
    source_chroms = unique_values(rows, "target_name")
    cross_chr = any(row.get("chrom") != row.get("target_name") for row in rows)
    repeat_like = any(as_int(row.get("repeat_like_flag", "")) == 1 for row in rows)
    repeat_annotated = any(as_int(row.get("vcf_repeat_annotation_flag", "")) == 1 for row in rows)
    alt_indexes = [alt_index_from_candidate_id(row["variant_id"]) for row in rows]

    fields = [
        "ABBA",
        f"ABBA_NSRC={len(rows)}",
        f"ABBA_BEST_TIER={best.get('review_tier', '.') or '.'}",
        f"ABBA_BEST_RANK={best.get('review_rank', '.') or '.'}",
        f"ABBA_TIERS={comma_join(unique_values(rows, 'review_tier'))}",
        f"ABBA_CLASSES={comma_join(unique_values(rows, 'class'))}",
        f"ABBA_ALT_INDEXES={comma_join(sorted(set(alt_indexes), key=lambda x: as_int(x, 999999)))}",
        f"ABBA_INSERTION_CHROMS={comma_join(insertion_chroms)}",
        f"ABBA_SOURCE_CHROMS={comma_join(source_chroms)}",
        f"ABBA_SOURCE_INTERVALS={comma_join([source_interval(row) for row in rows])}",
        f"ABBA_CROSS_CHR={1 if cross_chr else 0}",
        f"ABBA_REPEAT_ANNOTATED={1 if repeat_annotated else 0}",
        f"ABBA_REPEAT_LIKE={1 if repeat_like else 0}",
    ]
    return ";".join(fields)


def annotated_info(original_info: str, rows: list[dict[str, str]]) -> str:
    addition = abba_info(rows)
    if original_info == ".":
        return addition
    return f"{original_info};{addition}"


def injected_header_lines(candidate_path: Path) -> list[str]:
    candidate_name = candidate_path.as_posix()
    return [
        f"##ABBA_candidate_source={candidate_name}\n",
        "##ABBA_filter_note=Original source VCF columns were preserved; phased genotypes are present only if the source VCF contains FORMAT/sample columns.\n",
        '##INFO=<ID=ABBA,Number=0,Type=Flag,Description="Record has at least one inserted allele classified as an AB->BA circular permutation candidate.">\n',
        '##INFO=<ID=ABBA_NSRC,Number=1,Type=Integer,Description="Number of AB->BA source-candidate rows represented by this VCF record.">\n',
        '##INFO=<ID=ABBA_BEST_TIER,Number=1,Type=String,Description="Best manual-review tier among represented AB->BA candidates; A is highest, F is repeat-like/source-ambiguous.">\n',
        '##INFO=<ID=ABBA_BEST_RANK,Number=1,Type=Integer,Description="Best review-rank value among represented AB->BA candidates.">\n',
        '##INFO=<ID=ABBA_TIERS,Number=.,Type=String,Description="Unique AB->BA review tiers represented by this VCF record.">\n',
        '##INFO=<ID=ABBA_CLASSES,Number=.,Type=String,Description="Unique AB->BA order classes represented by this VCF record.">\n',
        '##INFO=<ID=ABBA_ALT_INDEXES,Number=.,Type=String,Description="Candidate ALT indexes from the extracted insertion allele identifiers.">\n',
        '##INFO=<ID=ABBA_INSERTION_CHROMS,Number=.,Type=String,Description="Insertion-record chromosomes represented by this VCF record.">\n',
        '##INFO=<ID=ABBA_SOURCE_CHROMS,Number=.,Type=String,Description="Candidate source chromosomes for the AB->BA source intervals.">\n',
        '##INFO=<ID=ABBA_SOURCE_INTERVALS,Number=.,Type=String,Description="Candidate source intervals as chrom:start-end:strand:tier, ordered by best tier/rank first.">\n',
        '##INFO=<ID=ABBA_CROSS_CHR,Number=1,Type=Integer,Description="1 if any AB->BA source interval is on a different chromosome than the insertion record.">\n',
        '##INFO=<ID=ABBA_REPEAT_ANNOTATED,Number=1,Type=Integer,Description="1 if the original VCF record has repeat annotation such as FAM_N, REPEAT_BKP, NESTED_FAM, or ITYPE_N=VNTR.">\n',
        '##INFO=<ID=ABBA_REPEAT_LIKE,Number=1,Type=Integer,Description="1 if any represented AB->BA candidate is repeat-like or source-ambiguous tier F.">\n',
    ]


def filter_vcf(
    vcf_path: Path,
    candidate_path: Path,
    out_path: Path,
    allowed_tiers: set[str] | None = None,
    allow_missing: bool = False,
    missing_out: Path | None = None,
) -> tuple[int, int, int, int, bool]:
    candidates = load_candidates(candidate_path, allowed_tiers)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    candidate_records = len(candidates)
    records_seen = 0
    records_written = 0
    columns = 0
    saw_sample_columns = False
    missing_ids = set(candidates)

    with open_text(vcf_path, "rt") as vcf, open_text(out_path, "wt") as out:
        for line in vcf:
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#CHROM"):
                out.writelines(injected_header_lines(candidate_path))
                out.write(line)
                columns = len(line.rstrip("\n").split("\t"))
                saw_sample_columns = columns > 8
                continue
            if not line.strip():
                continue

            records_seen += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            record_id = parts[2]
            rows = candidates.get(record_id)
            if rows is None:
                continue

            parts[7] = annotated_info(parts[7], rows)
            out.write("\t".join(parts) + "\n")
            records_written += 1
            missing_ids.discard(record_id)

    if not candidates:
        raise RuntimeError("No candidates passed the requested tier/class filters")

    if missing_ids:
        if missing_out is not None:
            missing_out.parent.mkdir(parents=True, exist_ok=True)
            missing_out.write_text("\n".join(sorted(missing_ids)) + "\n", encoding="utf-8")
        if allow_missing:
            print(f"missing_candidate_record_ids\t{len(missing_ids)}")
            if missing_out is not None:
                print(f"missing_ids_output\t{missing_out}")
            return records_seen, records_written, candidate_records, columns, saw_sample_columns
        preview = ", ".join(sorted(missing_ids)[:5])
        raise RuntimeError(f"{len(missing_ids)} candidate record IDs were not found in the VCF; examples: {preview}")

    if missing_out is not None:
        missing_out.parent.mkdir(parents=True, exist_ok=True)
        missing_out.write_text("", encoding="utf-8")
    return records_seen, records_written, candidate_records, columns, saw_sample_columns


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True, help="Original VCF to filter.")
    parser.add_argument("--candidates", type=Path, required=True, help="Ranked AB->BA candidate TSV.")
    parser.add_argument("--out", type=Path, required=True, help="Filtered output VCF; .gz is supported.")
    parser.add_argument(
        "--tiers",
        default="",
        help="Optional comma-separated review tiers to include, for example A,B,C. Default includes all tiers.",
    )
    parser.add_argument("--allow-missing", action="store_true", help="Allow candidate IDs absent from the input VCF.")
    parser.add_argument("--missing-out", type=Path, help="Optional text file of candidate record IDs absent from the input VCF.")
    args = parser.parse_args()

    allowed_tiers = {tier.strip() for tier in args.tiers.split(",") if tier.strip()} or None
    seen, written, candidate_records, columns, has_samples = filter_vcf(
        args.vcf,
        args.candidates,
        args.out,
        allowed_tiers,
        allow_missing=args.allow_missing,
        missing_out=args.missing_out,
    )
    print(f"input_records\t{seen}")
    print(f"candidate_record_ids\t{candidate_records}")
    print(f"abba_records\t{written}")
    print(f"vcf_columns\t{columns}")
    print(f"has_format_or_sample_columns\t{has_samples}")
    print(f"output\t{args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
