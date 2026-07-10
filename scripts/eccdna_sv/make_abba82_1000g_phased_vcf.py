#!/usr/bin/env python3
"""Build the collapsed 82-record AB->BA VCF with 1000G phases where available."""

from __future__ import annotations

import csv
import re
from collections import OrderedDict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

CLUSTER_TSV = ROOT / "reports" / "panels" / "figure_abba_filter_funnel_A-C_clusters.tsv"
UNPHASED_VCF = (
    ROOT
    / "data"
    / "genomewide_sources"
    / "genomewide_source.ABBA.tiers_A-C.giggles_full_genotypes.unphased.vcf"
)
PHASED_VCF = (
    ROOT
    / "data"
    / "genomewide_sources"
    / "genomewide_source.ABBA.tiers_A-C.shapeit5_phased.overlap.vcf"
)
OUT_VCF = (
    ROOT
    / "data"
    / "genomewide_sources"
    / "genomewide_source.ABBA.tiers_A-C.82_insertions.1000G_phased.vcf"
)
OUT_SUMMARY = OUT_VCF.with_suffix(".summary.tsv")


ALT_SUFFIX_RE = re.compile(r"_alt\d+$")
GT_SPLIT_RE = re.compile(r"[\/|]")
CHROM_ORDER = {f"chr{i}": i for i in range(1, 23)}
CHROM_ORDER.update({"chrX": 23, "chrY": 24, "chrM": 25, "chrMT": 25})

GENOTYPE_INFO_TAGS = {
    "AC",
    "AN",
    "NS",
    "AF",
    "MAF",
    "AC_Het",
    "AC_Hom",
    "AC_Hemi",
    "F_MISSING",
    "HWE",
    "ExcHet",
}
DROP_INFO_TAGS = {
    "ID",
    "ABBA_CLUSTER_ID",
    "ABBA_CLUSTER_MEMBER_COUNT",
    "ABBA_CLUSTER_SOURCE_ROW_COUNT",
    "ABBA_CLUSTER_MEMBER_VARIANT_IDS",
    "ABBA_CLUSTER_MEMBER_RECORD_IDS",
    "ABBA_COLLAPSED",
    "ABBA_PHASE_STATUS",
    "ABBA_GT_SOURCE",
}


def record_id_from_variant_id(variant_id: str) -> str:
    return ALT_SUFFIX_RE.sub("", variant_id)


def read_vcf(path: Path) -> tuple[list[str], list[str], OrderedDict[str, list[str]]]:
    meta: list[str] = []
    header: list[str] | None = None
    records: OrderedDict[str, list[str]] = OrderedDict()

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("##"):
                meta.append(line)
            elif line.startswith("#CHROM"):
                header = line.split("\t")
            else:
                fields = line.split("\t")
                records[fields[2]] = fields

    if header is None:
        raise ValueError(f"No #CHROM header found in {path}")
    return meta, header, records


def parse_info(info_text: str) -> OrderedDict[str, str | None]:
    info: OrderedDict[str, str | None] = OrderedDict()
    if info_text == "." or not info_text:
        return info
    for item in info_text.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = None
    return info


def format_info(info: OrderedDict[str, str | None]) -> str:
    if not info:
        return "."
    items: list[str] = []
    for key, value in info.items():
        if value is None:
            items.append(key)
        else:
            items.append(f"{key}={value}")
    return ";".join(items)


def sample_gt_from_record(record: list[str], sample_index: int, format_keys: list[str]) -> str:
    if sample_index < 0:
        return "./."
    try:
        gt_index = format_keys.index("GT")
    except ValueError:
        return "./."
    value = record[9 + sample_index]
    parts = value.split(":")
    if gt_index >= len(parts) or parts[gt_index] == ".":
        return "./."
    return parts[gt_index]


def summarize_gts(gts: list[str]) -> OrderedDict[str, str]:
    ac = 0
    an = 0
    ns = 0
    ac_het = 0
    ac_hom = 0
    ac_hemi = 0

    for gt in gts:
        alleles = [a for a in GT_SPLIT_RE.split(gt) if a != "."]
        if not alleles:
            continue
        ns += 1
        an += len(alleles)
        alt_count = sum(1 for allele in alleles if allele == "1")
        ac += alt_count
        unique = set(alleles)
        if len(alleles) == 1:
            ac_hemi += alt_count
        elif len(unique) == 1 and "1" in unique:
            ac_hom += alt_count
        elif "1" in unique:
            ac_het += alt_count

    af = ac / an if an else 0.0
    maf = min(af, 1.0 - af) if an else 0.0
    return OrderedDict(
        [
            ("AC", str(ac)),
            ("AN", str(an)),
            ("NS", str(ns)),
            ("AF", f"{af:.8g}"),
            ("MAF", f"{maf:.8g}"),
            ("AC_Het", str(ac_het)),
            ("AC_Hom", str(ac_hom)),
            ("AC_Hemi", str(ac_hemi)),
        ]
    )


def clean_info(base_info_text: str) -> OrderedDict[str, str | None]:
    original = parse_info(base_info_text)
    cleaned: OrderedDict[str, str | None] = OrderedDict()
    for key, value in original.items():
        if key in GENOTYPE_INFO_TAGS or key in DROP_INFO_TAGS:
            continue
        cleaned[key] = value
    return cleaned


def ensure_header(meta: list[str], line: str) -> None:
    if line not in meta:
        meta.append(line)


def chrom_sort_key(record: list[str]) -> tuple[int, int, str]:
    chrom = record[0]
    return (CHROM_ORDER.get(chrom, 1000), int(record[1]), record[2])


def main() -> None:
    phased_meta, phased_header, phased_records = read_vcf(PHASED_VCF)
    _, unphased_header, unphased_records = read_vcf(UNPHASED_VCF)

    phased_samples = phased_header[9:]
    unphased_samples = unphased_header[9:]
    unphased_sample_to_index = {sample: idx for idx, sample in enumerate(unphased_samples)}

    with CLUSTER_TSV.open("r", encoding="utf-8", newline="") as handle:
        clusters = list(csv.DictReader(handle, delimiter="\t"))

    if len(clusters) != 82:
        raise ValueError(f"Expected 82 collapsed clusters, found {len(clusters)} in {CLUSTER_TSV}")

    out_records: list[list[str]] = []
    summary_rows: list[dict[str, str]] = []

    for cluster in clusters:
        raw_variant_ids = [value for value in cluster["variant_ids"].split(",") if value]
        variant_ids = list(OrderedDict((value, None) for value in raw_variant_ids).keys())
        record_ids = list(
            OrderedDict((record_id_from_variant_id(value), None) for value in raw_variant_ids).keys()
        )
        phased_member_ids = [record_id for record_id in record_ids if record_id in phased_records]

        if phased_member_ids:
            representative_id = phased_member_ids[0]
            base_record = phased_records[representative_id].copy()
            gts = base_record[9:]
            phase_status = "shapeit5_phased"
            gt_source = "1000G_shapeit5"
        else:
            representative_id = record_ids[0]
            if representative_id not in unphased_records:
                raise KeyError(f"Representative {representative_id} not found in {UNPHASED_VCF}")
            base_record = unphased_records[representative_id].copy()
            format_keys = base_record[8].split(":")
            gts = []
            for sample in phased_samples:
                sample_index = unphased_sample_to_index.get(sample, -1)
                gts.append(sample_gt_from_record(base_record, sample_index, format_keys))
            phase_status = "not_in_shapeit5_unphased_giggles_gt"
            gt_source = "Giggles_unphased"

        info = OrderedDict()
        info.update(summarize_gts(gts))
        info.update(clean_info(base_record[7]))
        info["ABBA_CLUSTER_ID"] = cluster["cluster_id"]
        info["ABBA_CLUSTER_MEMBER_COUNT"] = str(len(record_ids))
        info["ABBA_CLUSTER_SOURCE_ROW_COUNT"] = cluster["member_rows"]
        info["ABBA_CLUSTER_MEMBER_VARIANT_IDS"] = "|".join(variant_ids)
        info["ABBA_CLUSTER_MEMBER_RECORD_IDS"] = "|".join(record_ids)
        info["ABBA_COLLAPSED"] = "1"
        info["ABBA_PHASE_STATUS"] = phase_status
        info["ABBA_GT_SOURCE"] = gt_source

        out_record = base_record[:8] + ["GT"] + gts
        out_record[7] = format_info(info)
        out_records.append(out_record)

        summary_rows.append(
            {
                "cluster_id": cluster["cluster_id"],
                "representative_record_id": representative_id,
                "member_count": str(len(record_ids)),
                "source_row_count": cluster["member_rows"],
                "member_record_ids": "|".join(record_ids),
                "member_variant_ids": "|".join(variant_ids),
                "chrom": cluster["chrom"],
                "insertion_pos_from_cluster": cluster["pos"],
                "source_sequence_hash": cluster["source_sequence_hash"],
                "source_intervals": cluster["source_intervals"],
                "review_tiers": cluster["review_tiers"],
                "phase_status": phase_status,
                "gt_source": gt_source,
                "output_AC": info["AC"] or "0",
                "output_AN": info["AN"] or "0",
                "output_NS": info["NS"] or "0",
            }
        )

    out_records.sort(key=chrom_sort_key)
    summary_by_id = {row["representative_record_id"]: row for row in summary_rows}
    summary_rows = [summary_by_id[record[2]] for record in out_records]

    meta = [
        (
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotypes; records present in the 1000G Shapeit5 VCF use phased separators, while records absent from that VCF use unphased Giggles genotypes for the same sample set.">'
            if line.startswith("##FORMAT=<ID=GT,")
            else line
        )
        for line in phased_meta
    ]
    ensure_header(
        meta,
        "##ABBA82_cluster_source=reports/panels/figure_abba_filter_funnel_A-C_clusters.tsv",
    )
    ensure_header(
        meta,
        "##ABBA82_note=Collapsed 83 A-C allele records to 82 insertion/source-sequence clusters; Shapeit5 phased genotypes retained where available, otherwise Giggles genotypes are represented as unphased GT for the Shapeit5 sample set.",
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_CLUSTER_ID,Number=1,Type=Integer,Description="Collapsed AB->BA insertion/source-sequence cluster identifier from the A-C cluster table.">',
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_CLUSTER_MEMBER_COUNT,Number=1,Type=Integer,Description="Number of A-C inserted-allele records collapsed into this output VCF record.">',
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_CLUSTER_SOURCE_ROW_COUNT,Number=1,Type=Integer,Description="Number of A-C source-candidate rows represented by this collapsed output VCF record.">',
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_CLUSTER_MEMBER_VARIANT_IDS,Number=1,Type=String,Description="Pipe-delimited inserted-allele IDs from the collapsed A-C cluster.">',
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_CLUSTER_MEMBER_RECORD_IDS,Number=1,Type=String,Description="Pipe-delimited source VCF record IDs represented by the collapsed A-C cluster.">',
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_COLLAPSED,Number=1,Type=Integer,Description="1 if record belongs to the collapsed 82-cluster AB->BA set.">',
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_PHASE_STATUS,Number=1,Type=String,Description="shapeit5_phased when the representative record was present in the 1000G Shapeit5 phased callset; not_in_shapeit5_unphased_giggles_gt otherwise.">',
    )
    ensure_header(
        meta,
        '##INFO=<ID=ABBA_GT_SOURCE,Number=1,Type=String,Description="Genotype source used for this output record.">',
    )

    with OUT_VCF.open("w", encoding="utf-8", newline="\n") as handle:
        for line in meta:
            handle.write(line + "\n")
        handle.write("\t".join(phased_header[:8] + ["FORMAT"] + phased_samples) + "\n")
        for record in out_records:
            handle.write("\t".join(record) + "\n")

    with OUT_SUMMARY.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "cluster_id",
            "representative_record_id",
            "member_count",
            "source_row_count",
            "member_record_ids",
            "member_variant_ids",
            "chrom",
            "insertion_pos_from_cluster",
            "source_sequence_hash",
            "source_intervals",
            "review_tiers",
            "phase_status",
            "gt_source",
            "output_AC",
            "output_AN",
            "output_NS",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary_rows)

    phase_counts: dict[str, int] = {}
    for row in summary_rows:
        phase_counts[row["phase_status"]] = phase_counts.get(row["phase_status"], 0) + 1

    print(f"Wrote {OUT_VCF}")
    print(f"Wrote {OUT_SUMMARY}")
    print(f"records={len(out_records)} samples={len(phased_samples)} phase_status={phase_counts}")


if __name__ == "__main__":
    main()
