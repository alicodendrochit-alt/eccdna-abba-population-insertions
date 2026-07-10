#!/usr/bin/env python3
"""Plot AB->BA fraction against a matched source-resolved denominator.

The numerator is the AB->BA/circular-permutation subset.  The denominator is
all compact source-resolved insertion/source candidates that pass the same
filters, without requiring AB->BA block order.  The main plotted count collapses
rows by exact insertion coordinate plus inferred source-sequence identity until
the final row, which additionally merges similar inserted alleles at the same
insertion point.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import html
import math
import re
from collections import Counter, defaultdict
from difflib import SequenceMatcher
from pathlib import Path


STEP_LABELS = [
    "source-resolved order",
    "strict map",
    "sequence/ref QC",
    "unique source sequence",
    "no VCF repeat annotation",
    "merge same insertion + similar allele",
]

FILTER_STEP_LABELS = STEP_LABELS[:-1]
MERGE_STEP_LABEL = STEP_LABELS[-1]

SIMILAR_SHORTER_FRACTION = 0.95
SIMILAR_LONGER_FRACTION = 0.80

REPEAT_INFO_KEYS = ("FAM_N", "REPEAT_BKP", "NESTED_FAM")
REPEAT_ITYPE_VALUES = {"VNTR"}
ALT_SUFFIX_RE = re.compile(r"_alt\d+$")

COL = {
    "bg": "#ffffff",
    "panel": "#ffffff",
    "ink": "#16212a",
    "muted": "#596864",
    "line": "#cfd8d3",
    "soft_line": "#e8eeeb",
    "denom": "#dbe3df",
    "denom_dark": "#8fa49c",
    "abba": "#208f87",
    "abba_dark": "#126d68",
    "highlight": "#f3f7f5",
    "red": "#c94f44",
    "red_light": "#f8d8d4",
}


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def as_float(row: dict[str, str], key: str, default: float = 0.0) -> float:
    try:
        value = row.get(key, "")
        return float(value) if value not in {"", None} else default
    except Exception:
        return default


def as_int(row: dict[str, str], key: str, default: int = 0) -> int:
    try:
        value = row.get(key, "")
        return int(float(value)) if value not in {"", None} else default
    except Exception:
        return default


def esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def pct(value: int, denom: int, places: int = 2) -> str:
    return f"{100 * value / denom:.{places}f}" if denom else ""


def display_pct(value: str) -> str:
    return f"{float(value):.2f}" if value else ""


def record_id_from_variant_id(variant_id: str) -> str:
    return ALT_SUFFIX_RE.sub("", variant_id)


def read_source_rows(source_glob: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for path in sorted(Path().glob(source_glob)):
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if not row.get("source_start") or not row.get("source_end"):
                    continue
                if not row.get("target_name"):
                    continue
                rows.append(row)
    return rows


def read_fasta_subset(path: Path, wanted: set[str]) -> dict[str, str]:
    records: dict[str, str] = {}
    name: str | None = None
    keep = False
    parts: list[str] = []
    with open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None and keep:
                    records[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                keep = name in wanted
                parts = []
            elif keep:
                parts.append(line)
    if name is not None and keep:
        records[name] = "".join(parts).upper()
    return records


def entropy(seq: str) -> float:
    if not seq:
        return 0.0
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


def read_reference(raw_dir: Path, chrom: str) -> str:
    with gzip.open(raw_dir / f"{chrom}.fa.gz", "rt", encoding="utf-8") as handle:
        return "".join(line.strip().upper() for line in handle if not line.startswith(">"))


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


def add_denominator_annotations(
    rows: list[dict[str, str]],
    query_fasta: Path,
    raw_dir: Path,
    vcf: Path,
) -> list[str]:
    variant_ids = {row["variant_id"] for row in rows}
    sequences = read_fasta_subset(query_fasta, variant_ids)
    repeat_annotations = load_repeat_annotations(vcf, {record_id_from_variant_id(vid) for vid in variant_ids})

    per_variant_sources: dict[str, set[tuple[str, str, str]]] = defaultdict(set)
    for row in rows:
        per_variant_sources[row["variant_id"]].add(
            (row.get("target_name", ""), row.get("source_start", ""), row.get("source_end", ""))
        )

    by_chrom: dict[str, list[tuple[int, dict[str, str]]]] = defaultdict(list)
    for idx, row in enumerate(rows):
        by_chrom[row["target_name"]].append((idx, row))

    source_hashes = [""] * len(rows)
    for chrom, indexed_rows in sorted(by_chrom.items()):
        ref = read_reference(raw_dir, chrom)
        for idx, row in indexed_rows:
            start = int(float(row["source_start"]))
            end = int(float(row["source_end"]))
            source_seq = ref[start:end]
            source_hashes[idx] = hashlib.sha1(source_seq.encode("ascii")).hexdigest()
            row["source_pm50kb_n_fraction"] = f"{n_fraction(ref, start - 50_000, end + 50_000):.4f}"

    for row in rows:
        seq = sequences.get(row["variant_id"], "")
        row["_inserted_sequence"] = seq
        row["seq_entropy"] = f"{entropy(seq):.4f}"
        row["seq_max_homopolymer"] = str(max_homopolymer(seq))
        row["source_candidate_count_for_variant"] = str(len(per_variant_sources[row["variant_id"]]))
        annotation = repeat_annotations.get(record_id_from_variant_id(row["variant_id"]), "")
        row["vcf_repeat_annotation"] = annotation
        row["vcf_repeat_annotation_flag"] = "1" if annotation else "0"
        row["is_abba_order"] = "1" if row.get("class", "").startswith("circular_permutation") else "0"

    all_source_sequences_by_variant: dict[str, set[str]] = defaultdict(set)
    qc_source_sequences_by_variant: dict[str, set[str]] = defaultdict(set)
    for idx, row in enumerate(rows):
        all_source_sequences_by_variant[row["variant_id"]].add(source_hashes[idx])
        if sequence_ref_qc(row):
            qc_source_sequences_by_variant[row["variant_id"]].add(source_hashes[idx])
    for row in rows:
        row["all_source_sequence_count_for_variant"] = str(len(all_source_sequences_by_variant[row["variant_id"]]))
        row["qc_source_sequence_count_for_variant"] = str(len(qc_source_sequences_by_variant[row["variant_id"]]))
    return source_hashes


def strict_map(row: dict[str, str]) -> bool:
    return (
        as_float(row, "query_coverage") >= 0.95
        and as_float(row, "source_coverage") >= 0.95
        and as_float(row, "query_overlap_fraction") <= 0.05
        and as_float(row, "source_overlap_fraction") <= 0.05
    )


def sequence_ref_qc(row: dict[str, str]) -> bool:
    return (
        strict_map(row)
        and as_int(row, "seq_max_homopolymer") < 20
        and as_float(row, "source_pm50kb_n_fraction") <= 0.05
        and as_float(row, "seq_entropy", 2.0) >= 1.6
    )


def unique_source_sequence(row: dict[str, str]) -> bool:
    return sequence_ref_qc(row) and as_int(row, "qc_source_sequence_count_for_variant") == 1


def no_vcf_repeat(row: dict[str, str]) -> bool:
    return unique_source_sequence(row) and as_int(row, "vcf_repeat_annotation_flag") == 0


def step_predicate(label: str):
    if label == "source-resolved order":
        return lambda row: True
    if label == "strict map":
        return strict_map
    if label == "sequence/ref QC":
        return sequence_ref_qc
    if label == "unique source sequence":
        return unique_source_sequence
    if label in {"no VCF repeat annotation", MERGE_STEP_LABEL}:
        return no_vcf_repeat
    raise ValueError(label)


def similar_inserted_sequences(left: str, right: str) -> bool:
    if left == right:
        return True
    if not left or not right:
        return False
    shorter = min(len(left), len(right))
    longer = max(len(left), len(right))
    matcher = SequenceMatcher(None, left, right, autojunk=False)
    matches = sum(block.size for block in matcher.get_matching_blocks())
    return (
        matches / shorter >= SIMILAR_SHORTER_FRACTION
        and matches / longer >= SIMILAR_LONGER_FRACTION
    )


def merged_similar_allele_clusters(
    rows: list[dict[str, str]],
    indexes: list[int],
) -> list[list[int]]:
    by_locus: dict[tuple[str, str], list[int]] = defaultdict(list)
    seen_variants_at_locus: set[tuple[str, str, str]] = set()
    for idx in indexes:
        row = rows[idx]
        key = (row["chrom"], row["pos"], row["variant_id"])
        if key in seen_variants_at_locus:
            continue
        seen_variants_at_locus.add(key)
        by_locus[(row["chrom"], row["pos"])].append(idx)

    clusters: list[list[int]] = []
    for locus_indexes in by_locus.values():
        parent = {idx: idx for idx in locus_indexes}

        def find(value: int) -> int:
            while parent[value] != value:
                parent[value] = parent[parent[value]]
                value = parent[value]
            return value

        def union(left: int, right: int) -> None:
            left_root = find(left)
            right_root = find(right)
            if left_root != right_root:
                parent[right_root] = left_root

        for offset, left_idx in enumerate(locus_indexes):
            left_seq = rows[left_idx].get("_inserted_sequence", "")
            for right_idx in locus_indexes[offset + 1 :]:
                right_seq = rows[right_idx].get("_inserted_sequence", "")
                if similar_inserted_sequences(left_seq, right_seq):
                    union(left_idx, right_idx)

        grouped: dict[int, list[int]] = defaultdict(list)
        for idx in locus_indexes:
            grouped[find(idx)].append(idx)
        clusters.extend(grouped.values())
    return clusters


def metrics(
    rows: list[dict[str, str]],
    source_hashes: list[str],
    indexes: list[int],
    *,
    include_merged: bool = False,
) -> dict[str, int]:
    scoped = [rows[idx] for idx in indexes]
    result = {
        "rows": len(scoped),
        "unique_alleles": len({row["variant_id"] for row in scoped}),
        "insertion_loci": len({(row["chrom"], row["pos"]) for row in scoped}),
        "insertion_source_clusters": len(
            {(rows[idx]["chrom"], rows[idx]["pos"], source_hashes[idx]) for idx in indexes}
        ),
        "unique_source_sequences": len({source_hashes[idx] for idx in indexes}),
    }
    if include_merged:
        result["merged_similar_allele_clusters"] = len(merged_similar_allele_clusters(rows, indexes))
    else:
        result["merged_similar_allele_clusters"] = 0
    return result


def summarize(rows: list[dict[str, str]], source_hashes: list[str]) -> list[dict[str, str]]:
    summary: list[dict[str, str]] = []
    for step_index, label in enumerate(STEP_LABELS, 1):
        predicate = step_predicate(label)
        denom_indexes = [idx for idx, row in enumerate(rows) if predicate(row)]
        abba_indexes = [idx for idx in denom_indexes if rows[idx].get("is_abba_order") == "1"]
        include_merged = label == MERGE_STEP_LABEL
        denom = metrics(rows, source_hashes, denom_indexes, include_merged=include_merged)
        abba = metrics(rows, source_hashes, abba_indexes, include_merged=include_merged)
        count_key = "merged_similar_allele_clusters" if include_merged else "insertion_source_clusters"
        row: dict[str, str] = {"step_index": str(step_index), "step": label}
        for key, value in denom.items():
            row[f"denominator_{key}"] = str(value)
        for key, value in abba.items():
            row[f"abba_{key}"] = str(value)
        row["plotted_count_type"] = count_key
        row["denominator_plotted_groups"] = str(denom[count_key])
        row["abba_plotted_groups"] = str(abba[count_key])
        row["abba_fraction_of_denominator_groups"] = (
            f"{abba[count_key] / denom[count_key]:.8f}" if denom[count_key] else ""
        )
        row["abba_percent_of_denominator_groups"] = pct(abba[count_key], denom[count_key], places=4)
        row["abba_fraction_of_denominator_clusters"] = (
            f"{abba['insertion_source_clusters'] / denom['insertion_source_clusters']:.8f}"
            if denom["insertion_source_clusters"]
            else ""
        )
        row["abba_percent_of_denominator_clusters"] = pct(
            abba["insertion_source_clusters"], denom["insertion_source_clusters"], places=4
        )
        row["abba_fraction_of_denominator_loci"] = (
            f"{abba['insertion_loci'] / denom['insertion_loci']:.8f}" if denom["insertion_loci"] else ""
        )
        row["abba_percent_of_denominator_loci"] = pct(abba["insertion_loci"], denom["insertion_loci"], places=4)
        row["abba_fraction_of_denominator_alleles"] = (
            f"{abba['unique_alleles'] / denom['unique_alleles']:.8f}" if denom["unique_alleles"] else ""
        )
        row["abba_percent_of_denominator_alleles"] = pct(
            abba["unique_alleles"], denom["unique_alleles"], places=4
        )
        summary.append(row)
    return summary


def write_summary_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "step_index",
        "step",
        "denominator_rows",
        "abba_rows",
        "denominator_unique_alleles",
        "abba_unique_alleles",
        "denominator_insertion_loci",
        "abba_insertion_loci",
        "denominator_insertion_source_clusters",
        "abba_insertion_source_clusters",
        "denominator_merged_similar_allele_clusters",
        "abba_merged_similar_allele_clusters",
        "denominator_unique_source_sequences",
        "abba_unique_source_sequences",
        "plotted_count_type",
        "denominator_plotted_groups",
        "abba_plotted_groups",
        "abba_fraction_of_denominator_groups",
        "abba_percent_of_denominator_groups",
        "abba_fraction_of_denominator_clusters",
        "abba_percent_of_denominator_clusters",
        "abba_fraction_of_denominator_loci",
        "abba_percent_of_denominator_loci",
        "abba_fraction_of_denominator_alleles",
        "abba_percent_of_denominator_alleles",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_class_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["step_index", "step", "class", "source_rows"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for step_index, label in enumerate(STEP_LABELS, 1):
            predicate = step_predicate(label)
            counts = Counter(row["class"] for row in rows if predicate(row))
            for class_name, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
                writer.writerow(
                    {
                        "step_index": step_index,
                        "step": label,
                        "class": class_name,
                        "source_rows": count,
                    }
                )


def write_merged_clusters_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    final_indexes = [idx for idx, row in enumerate(rows) if no_vcf_repeat(row)]
    clusters = merged_similar_allele_clusters(rows, final_indexes)
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "cluster_id",
        "chrom",
        "pos",
        "member_alleles",
        "contains_abba",
        "abba_member_alleles",
        "variant_ids",
        "classes",
        "source_intervals",
        "inserted_lengths",
        "ACs",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for cluster_id, cluster_indexes in enumerate(
            sorted(clusters, key=lambda group: (rows[group[0]]["chrom"], int(rows[group[0]]["pos"]), rows[group[0]]["variant_id"])),
            1,
        ):
            cluster_rows = [rows[idx] for idx in cluster_indexes]
            abba_rows = [row for row in cluster_rows if row.get("is_abba_order") == "1"]
            writer.writerow(
                {
                    "cluster_id": cluster_id,
                    "chrom": cluster_rows[0]["chrom"],
                    "pos": cluster_rows[0]["pos"],
                    "member_alleles": len(cluster_rows),
                    "contains_abba": "1" if abba_rows else "0",
                    "abba_member_alleles": len(abba_rows),
                    "variant_ids": ",".join(row["variant_id"] for row in cluster_rows),
                    "classes": ",".join(row["class"] for row in cluster_rows),
                    "source_intervals": ",".join(
                        f"{row['target_name']}:{row['source_start']}-{row['source_end']}:{row['strand']}"
                        for row in cluster_rows
                    ),
                    "inserted_lengths": ",".join(row["inserted_len"] for row in cluster_rows),
                    "ACs": ",".join(row["AC"] for row in cluster_rows),
                }
            )


def write_source_uniqueness_audit_tsv(path: Path, rows: list[dict[str, str]], source_hashes: list[str]) -> None:
    final_abba_indexes = [
        idx for idx, row in enumerate(rows) if no_vcf_repeat(row) and row.get("is_abba_order") == "1"
    ]
    by_variant: dict[str, list[int]] = defaultdict(list)
    for idx in final_abba_indexes:
        by_variant[rows[idx]["variant_id"]].append(idx)

    all_indexes_by_variant: dict[str, list[int]] = defaultdict(list)
    for idx, row in enumerate(rows):
        all_indexes_by_variant[row["variant_id"]].append(idx)

    fieldnames = [
        "variant_id",
        "chrom",
        "pos",
        "inserted_len",
        "AC",
        "final_source_intervals",
        "all_source_candidate_count",
        "all_source_sequence_count",
        "qc_source_sequence_count",
        "would_fail_raw_unique_candidate_filter",
        "interpretation",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for variant_id, indexes in sorted(by_variant.items(), key=lambda item: (rows[item[1][0]]["chrom"], int(rows[item[1][0]]["pos"]))):
            row = rows[indexes[0]]
            raw_count = as_int(row, "source_candidate_count_for_variant")
            all_seq_count = as_int(row, "all_source_sequence_count_for_variant")
            qc_seq_count = as_int(row, "qc_source_sequence_count_for_variant")
            would_fail_raw = raw_count != 1
            if not would_fail_raw:
                continue
            if all_seq_count == 1:
                interpretation = "multiple source loci have the same source sequence; PAR-style duplicate collapsed by sequence"
            elif qc_seq_count == 1:
                interpretation = "secondary source sequence exists, but only one source sequence passes sequence/ref QC"
            else:
                interpretation = "multiple raw source candidates, retained only by sequence-level uniqueness"
            source_intervals = sorted(
                {
                    f"{rows[idx]['target_name']}:{rows[idx]['source_start']}-{rows[idx]['source_end']}:{rows[idx]['strand']}"
                    for idx in indexes
                }
            )
            writer.writerow(
                {
                    "variant_id": variant_id,
                    "chrom": row["chrom"],
                    "pos": row["pos"],
                    "inserted_len": row["inserted_len"],
                    "AC": row["AC"],
                    "final_source_intervals": ",".join(source_intervals),
                    "all_source_candidate_count": raw_count,
                    "all_source_sequence_count": all_seq_count,
                    "qc_source_sequence_count": qc_seq_count,
                    "would_fail_raw_unique_candidate_filter": "1",
                    "interpretation": interpretation,
                }
            )


def svg_text(
    out: list[str],
    x: float,
    y: float,
    text: object,
    *,
    size: int = 18,
    fill: str | None = None,
    weight: int = 400,
    anchor: str = "start",
) -> None:
    fill = fill or COL["ink"]
    out.append(
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
        f'style="font-family:Arial, Helvetica, sans-serif;font-size:{size}px;'
        f'font-weight:{weight};fill:{fill};letter-spacing:0px;">{esc(text)}</text>'
    )


def svg_rect(
    out: list[str],
    x: float,
    y: float,
    w: float,
    h: float,
    *,
    fill: str,
    stroke: str = "none",
    sw: float = 0,
    rx: float = 0,
) -> None:
    out.append(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" '
        f'rx="{rx:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>'
    )


def write_svg(path: Path, summary: list[dict[str, str]]) -> None:
    width, height = 860, 445
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
    ]
    svg_rect(out, 0, 0, width, height, fill=COL["bg"])

    plot_x, plot_y = 58, 72
    step_x = plot_x
    denom_x = 500
    abba_x = 635
    frac_text_x = 790
    row_h = 58

    svg_text(out, step_x, plot_y - 28, "Filter", size=14, fill=COL["ink"], weight=800)
    svg_text(out, denom_x, plot_y - 28, "All insertions", size=14, fill=COL["ink"], weight=800, anchor="end")
    svg_text(out, abba_x, plot_y - 28, "AB->BA", size=14, fill=COL["ink"], weight=800, anchor="end")
    svg_text(out, frac_text_x, plot_y - 28, "Fraction", size=14, fill=COL["ink"], weight=800, anchor="end")
    out.append(f'<line x1="{plot_x:.1f}" y1="{plot_y - 10:.1f}" x2="{818:.1f}" y2="{plot_y - 10:.1f}" stroke="{COL["line"]}" stroke-width="1.2"/>')

    display_labels = {
        "source-resolved order": "50-5,000 bp insertion with hg38 source",
        "strict map": ">=95% identity with source sequence",
        "sequence/ref QC": "No low-complexity or N-rich source",
        "unique source sequence": "Unique source sequence",
        "no VCF repeat annotation": "No transposon/simple-repeat overlap",
        "merge same insertion + similar allele": "merge same insertion + similar allele",
    }

    for idx, row in enumerate(summary):
        y = plot_y + idx * row_h
        denom = int(row["denominator_plotted_groups"])
        abba = int(row["abba_plotted_groups"])
        is_final = row["step"] == MERGE_STEP_LABEL

        if is_final:
            svg_rect(out, plot_x - 15, y - 18, 790, 44, fill=COL["highlight"], stroke=COL["line"], sw=1, rx=6)
        elif idx > 0:
            out.append(f'<line x1="{plot_x:.1f}" y1="{y - 18:.1f}" x2="{818:.1f}" y2="{y - 18:.1f}" stroke="{COL["soft_line"]}" stroke-width="1"/>')

        svg_text(out, step_x, y + 7, display_labels[row["step"]], size=15, weight=800)
        svg_text(out, denom_x, y + 10, f"{denom:,}", size=18, weight=800, anchor="end")
        svg_text(out, abba_x, y + 10, f"{abba:,}", size=18, weight=800, anchor="end", fill=COL["abba_dark"])
        svg_text(out, frac_text_x, y + 10, f"{display_pct(row['abba_percent_of_denominator_groups'])}%", size=18, weight=800, anchor="end", fill=COL["abba"])
    out.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-glob", default="data/genomewide_sources/source_chr*.ab_ba_candidates.tsv")
    parser.add_argument("--query-fasta", type=Path, default=Path("data/raw/pilot.insertions.fa"))
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--vcf", type=Path, default=Path("data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz"))
    parser.add_argument("--out-prefix", type=Path, default=Path("reports/panels/figure_abba_matched_denominator_funnel"))
    args = parser.parse_args()

    rows = read_source_rows(args.source_glob)
    source_hashes = add_denominator_annotations(rows, args.query_fasta, args.raw_dir, args.vcf)
    summary = summarize(rows, source_hashes)

    write_summary_tsv(args.out_prefix.with_suffix(".tsv"), summary)
    write_class_tsv(args.out_prefix.with_name(args.out_prefix.name + "_classes.tsv"), rows)
    write_merged_clusters_tsv(args.out_prefix.with_name(args.out_prefix.name + "_merged_clusters.tsv"), rows)
    write_source_uniqueness_audit_tsv(
        args.out_prefix.with_name(args.out_prefix.name + "_source_uniqueness_audit.tsv"), rows, source_hashes
    )
    write_svg(args.out_prefix.with_suffix(".svg"), summary)

    print(f"source_rows={len(rows)}")
    print(f"wrote={args.out_prefix.with_suffix('.svg')}")
    print(f"wrote={args.out_prefix.with_suffix('.tsv')}")
    print(f"wrote={args.out_prefix.with_name(args.out_prefix.name + '_classes.tsv')}")
    print(f"wrote={args.out_prefix.with_name(args.out_prefix.name + '_merged_clusters.tsv')}")
    print(f"wrote={args.out_prefix.with_name(args.out_prefix.name + '_source_uniqueness_audit.tsv')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
