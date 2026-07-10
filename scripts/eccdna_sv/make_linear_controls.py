#!/usr/bin/env python3
"""Build matched linear/no-flip controls for tier A-C AB->BA candidates."""

from __future__ import annotations

import argparse
import csv
import glob
import gzip
import math
import random
import re
from collections import defaultdict
from pathlib import Path


ALT_SUFFIX_RE = re.compile(r"_alt(\d+)$")
LINEAR_CLASSES = {"linear_same_order", "linear_reverse_strand"}
REPEAT_INFO_KEYS = ("FAM_N", "REPEAT_BKP", "NESTED_FAM")
REPEAT_ITYPE_VALUES = {"VNTR"}


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def record_id(variant_id: str) -> str:
    return ALT_SUFFIX_RE.sub("", variant_id)


def as_float(value: str, default: float = 0.0) -> float:
    try:
        return float(value)
    except Exception:
        return default


def as_int(value: str, default: int = 0) -> int:
    try:
        return int(float(value))
    except Exception:
        return default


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


def clean_info_value(value: str | bool | None) -> str:
    if not isinstance(value, str) or value in {"", "."}:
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


def load_repeat_annotations(vcf: Path, ids: set[str]) -> dict[str, str]:
    annotations: dict[str, str] = {}
    remaining = set(ids)
    with open_text(vcf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            rid = fields[2]
            if rid not in remaining:
                continue
            annotation = repeat_annotation_from_info(parse_info(fields[7]))
            if annotation:
                annotations[rid] = annotation
            remaining.discard(rid)
            if not remaining:
                break
    return annotations


def is_technical_pass(row: dict[str, str]) -> bool:
    return (
        row.get("class") in LINEAR_CLASSES
        and row.get("target_name")
        and as_float(row.get("query_coverage", "")) >= 0.95
        and as_float(row.get("source_coverage", "")) >= 0.95
        and as_float(row.get("query_overlap_fraction", "")) <= 0.05
        and as_float(row.get("source_overlap_fraction", "")) <= 0.05
    )


def load_ac_rows(path: Path, tiers: set[str]) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row.get("review_tier") in tiers]


def load_linear_pool(files_glob: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for file_name in glob.glob(files_glob):
        with Path(file_name).open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if is_technical_pass(row):
                    rows.append(row)
    return rows


def log_ratio(a: int, b: int) -> float:
    a = max(a, 1)
    b = max(b, 1)
    return abs(math.log(a / b))


def match_score(case: dict[str, str], control: dict[str, str]) -> float:
    score = 0.0
    score += log_ratio(as_int(control.get("inserted_len", "")), as_int(case.get("inserted_len", "")))
    score += log_ratio(as_int(control.get("source_span", "")), as_int(case.get("source_span", "")))
    score += 1.5 if control.get("target_name") != (case.get("target_name") or case.get("chrom")) else 0.0
    score += 1.0 if control.get("chrom") != case.get("chrom") else 0.0
    return score


def representative_by_variant(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by_variant: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_variant[row["variant_id"]].append(row)
    representatives: list[dict[str, str]] = []
    for variant_rows in by_variant.values():
        variant_rows.sort(
            key=lambda row: (
                -as_float(row.get("query_coverage", "")),
                -as_float(row.get("source_coverage", "")),
                as_float(row.get("query_overlap_fraction", "")) + as_float(row.get("source_overlap_fraction", "")),
            )
        )
        representatives.append(variant_rows[0])
    return representatives


def build_controls(
    cases: list[dict[str, str]],
    pool: list[dict[str, str]],
    controls_per_case: int,
    seed: int,
) -> list[dict[str, str]]:
    rng = random.Random(seed)
    used_variants: set[str] = set()
    controls: list[dict[str, str]] = []

    for case in cases:
        candidates = [row for row in pool if row["variant_id"] not in used_variants]
        if not candidates:
            candidates = pool

        ranked = sorted(candidates, key=lambda row: match_score(case, row))
        top = ranked[: max(controls_per_case * 20, 50)]
        rng.shuffle(top)
        selected = sorted(top, key=lambda row: match_score(case, row))[:controls_per_case]

        for row in selected:
            out = dict(row)
            out["review_rank"] = str(len(controls) + 1)
            out["review_tier"] = "CONTROL_LINEAR"
            out["review_score"] = ""
            out["matched_case_variant_id"] = case["variant_id"]
            out["matched_case_review_rank"] = case["review_rank"]
            out["match_score"] = f"{match_score(case, row):.6f}"
            out["control_record_id"] = record_id(row["variant_id"])
            controls.append(out)
            used_variants.add(row["variant_id"])

    return controls


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", type=Path, default=Path("data/genomewide_sources/genomewide_source.circular_permutation_candidates.ranked.tsv"))
    parser.add_argument("--source-glob", default="data/genomewide_sources/source_chr*.ab_ba_candidates.tsv")
    parser.add_argument("--vcf", type=Path, default=Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz"))
    parser.add_argument("--out", type=Path, default=Path("reports/eccdna_ab_ba_A-C_linear_matched_controls.tsv"))
    parser.add_argument("--tiers", default="A,B,C")
    parser.add_argument("--controls-per-case", type=int, default=10)
    parser.add_argument("--max-source-candidates-per-variant", type=int, default=3)
    parser.add_argument("--seed", type=int, default=41)
    args = parser.parse_args()

    tiers = {tier.strip() for tier in args.tiers.split(",") if tier.strip()}
    cases = load_ac_rows(args.ranked, tiers)
    case_record_ids = {record_id(row["variant_id"]) for row in cases}

    print("loading linear/no-flip pool", flush=True)
    raw_pool = load_linear_pool(args.source_glob)
    raw_pool = [row for row in raw_pool if record_id(row["variant_id"]) not in case_record_ids]

    per_variant_sources: dict[str, set[tuple[str, str, str]]] = defaultdict(set)
    for row in raw_pool:
        per_variant_sources[row["variant_id"]].add((row.get("target_name", ""), row.get("source_start", ""), row.get("source_end", "")))
    raw_pool = [
        row
        for row in raw_pool
        if len(per_variant_sources[row["variant_id"]]) <= args.max_source_candidates_per_variant
    ]

    repeat_annotations = load_repeat_annotations(args.vcf, {record_id(row["variant_id"]) for row in raw_pool})
    raw_pool = [row for row in raw_pool if record_id(row["variant_id"]) not in repeat_annotations]
    pool = representative_by_variant(raw_pool)

    controls = build_controls(cases, pool, args.controls_per_case, args.seed)

    fieldnames = [
        "review_rank",
        "review_tier",
        "matched_case_review_rank",
        "matched_case_variant_id",
        "match_score",
        "control_record_id",
    ]
    for row in controls:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(controls)

    print(f"cases\t{len(cases)}")
    print(f"eligible_linear_rows_after_filters\t{len(raw_pool)}")
    print(f"eligible_linear_unique_variants\t{len(pool)}")
    print(f"controls\t{len(controls)}")
    print(f"wrote\t{args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
