#!/usr/bin/env python3
"""Rank scrutinized circular-permutation candidates for manual review."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from pathlib import Path


ALT_SUFFIX_RE = re.compile(r"_alt(\d+)$")
REPEAT_INFO_KEYS = ("FAM_N", "REPEAT_BKP", "NESTED_FAM")
REPEAT_ITYPE_VALUES = {"VNTR"}


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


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


def record_id_from_candidate_id(variant_id: str) -> str:
    return ALT_SUFFIX_RE.sub("", variant_id)


def clean_info_value(value: str | bool | None) -> str:
    if not isinstance(value, str):
        return ""
    if value in {"", "."}:
        return ""
    return value


def repeat_annotation_from_info(info: dict[str, str | bool]) -> str:
    parts: list[str] = []
    for key in REPEAT_INFO_KEYS:
        value = clean_info_value(info.get(key))
        if value:
            parts.append(f"{key}={value}")

    itype = clean_info_value(info.get("ITYPE_N"))
    if itype and any(value in REPEAT_ITYPE_VALUES for value in itype.split(",")):
        parts.append(f"ITYPE_N={itype}")

    return "|".join(parts)


def load_repeat_annotations(vcf: Path, record_ids: set[str]) -> dict[str, str]:
    annotations: dict[str, str] = {}
    if not vcf.exists():
        return annotations

    remaining = set(record_ids)
    with open_text(vcf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            record_id = fields[2]
            if record_id not in remaining:
                continue
            annotation = repeat_annotation_from_info(parse_info(fields[7]))
            if annotation:
                annotations[record_id] = annotation
            remaining.discard(record_id)
            if not remaining:
                break
    return annotations


def f(row: dict[str, str], key: str, default: float = 0.0) -> float:
    try:
        return float(row.get(key, ""))
    except Exception:
        return default


def i(row: dict[str, str], key: str, default: int = 0) -> int:
    try:
        return int(float(row.get(key, "")))
    except Exception:
        return default


def repeat_like(row: dict[str, str]) -> bool:
    return (
        f(row, "seq_entropy", 2.0) < 1.6
        or i(row, "seq_max_homopolymer") >= 20
        or f(row, "query_overlap_fraction") > 0.10
        or f(row, "source_overlap_fraction") > 0.10
        or i(row, "source_candidate_count_for_variant") > 3
    )


def vcf_repeat_annotated(row: dict[str, str]) -> bool:
    return i(row, "vcf_repeat_annotation_flag") == 1


def tier(row: dict[str, str]) -> str:
    if vcf_repeat_annotated(row):
        return "D"
    if repeat_like(row):
        return "F"

    technical = (
        f(row, "query_coverage") >= 0.95
        and f(row, "source_coverage") >= 0.95
        and f(row, "query_overlap_fraction") <= 0.05
        and f(row, "source_overlap_fraction") <= 0.05
        and i(row, "seq_max_homopolymer") < 20
        and f(row, "source_pm50kb_n_fraction") <= 0.05
    )
    source_quiet_10 = i(row, "source_pm10kb_sv_count_excluding_self") == 0
    source_quiet_50 = i(row, "source_pm50kb_sv_count_excluding_self") == 0
    insertion_not_dense = i(row, "insertion_pm50kb_sv_count_excluding_self") <= 5

    if technical and source_quiet_50 and insertion_not_dense:
        return "A"
    if technical and source_quiet_10:
        return "B"
    if technical:
        return "C"
    return "D"


def score(row: dict[str, str]) -> float:
    base = 0.0
    base += 100 * (f(row, "query_coverage") + f(row, "source_coverage"))
    base -= 80 * f(row, "query_overlap_fraction")
    base -= 80 * f(row, "source_overlap_fraction")
    base -= 3 * min(i(row, "source_pm10kb_sv_count_excluding_self"), 20)
    base -= 1 * min(i(row, "insertion_pm10kb_sv_count_excluding_self"), 20)
    base -= 12 if i(row, "seq_max_homopolymer") >= 20 else 0
    base -= 8 if f(row, "seq_entropy", 2.0) < 1.6 else 0
    base -= 8 if i(row, "source_candidate_count_for_variant") > 3 else 0
    base -= 12 if f(row, "source_pm50kb_n_fraction") > 0.05 else 0
    base += 8 if i(row, "has_3bp_flanking_mh") else 0
    base += 12 if i(row, "has_3bp_terminal_mh") else 0
    base += min(i(row, "mh_flanking_max"), 8)
    base += min(i(row, "mh_terminal_inside"), 8)
    return base


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--vcf",
        type=Path,
        default=Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz"),
        help="Original VCF with repeat annotations such as FAM_N and REPEAT_BKP.",
    )
    args = parser.parse_args()

    with args.input.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    record_ids = {record_id_from_candidate_id(row["variant_id"]) for row in rows}
    repeat_annotations = load_repeat_annotations(args.vcf, record_ids)

    per_variant: dict[str, set[tuple[str, str, str]]] = {}
    for row in rows:
        per_variant.setdefault(row["variant_id"], set()).add(
            (
                row.get("target_name", row.get("chrom", "")),
                row.get("source_start", ""),
                row.get("source_end", ""),
            )
        )

    for row in rows:
        record_id = record_id_from_candidate_id(row["variant_id"])
        repeat_annotation = repeat_annotations.get(record_id, "")
        row["vcf_repeat_annotation_flag"] = "1" if repeat_annotation else "0"
        row["vcf_repeat_annotation"] = repeat_annotation
        row["source_candidate_count_for_variant"] = str(len(per_variant.get(row["variant_id"], set())))
        row["repeat_like_flag"] = "1" if repeat_like(row) else "0"
        row["review_tier"] = tier(row)
        row["review_score"] = f"{score(row):.4f}"
        row["source_quiet_pm10kb"] = str(i(row, "source_pm10kb_sv_count_excluding_self") == 0)
        row["source_quiet_pm50kb"] = str(i(row, "source_pm50kb_sv_count_excluding_self") == 0)

    rows.sort(
        key=lambda row: (
            {"A": 0, "B": 1, "C": 2, "D": 3, "F": 4}.get(row["review_tier"], 9),
            -f(row, "review_score"),
            -f(row, "query_coverage"),
            -f(row, "source_coverage"),
            i(row, "insertion_pm50kb_sv_count_excluding_self"),
        )
    )
    for idx, row in enumerate(rows, 1):
        row["review_rank"] = str(idx)

    fieldnames = [
        "review_rank",
        "review_tier",
        "review_score",
        "repeat_like_flag",
        "vcf_repeat_annotation_flag",
        "vcf_repeat_annotation",
        "source_candidate_count_for_variant",
        "source_quiet_pm10kb",
        "source_quiet_pm50kb",
    ]
    for name in rows[0].keys():
        if name not in fieldnames:
            fieldnames.append(name)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote={args.out} n={len(rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
