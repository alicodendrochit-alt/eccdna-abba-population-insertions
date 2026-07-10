#!/usr/bin/env python3
"""Extract sequence-resolved short insertion alleles from a VCF."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from pathlib import Path


DNA_RE = re.compile(r"^[ACGTNacgtn]+$")
INFO_SEQUENCE_KEYS = (
    "SVINSSEQ",
    "INSSEQ",
    "SEQ",
    "CONSENSUS",
    "LEFT_SVINSSEQ",
    "RIGHT_SVINSSEQ",
)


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


def parse_svlen(info: dict[str, str | bool], alt_seq: str | None = None, ref: str | None = None) -> int | None:
    value = info.get("SVLEN")
    if isinstance(value, str):
        first = value.split(",")[0]
        try:
            return abs(int(first))
        except ValueError:
            pass
    if alt_seq is not None and ref is not None:
        return max(0, len(alt_seq) - len(ref))
    return None


def svtype_from_record(record_id: str, info: dict[str, str | bool]) -> str:
    value = info.get("SVTYPE")
    if isinstance(value, str) and value:
        return value
    parts = record_id.split("-")
    for part in parts:
        if part in {"INS", "DEL", "DUP", "INV", "COMPLEX", "BND"}:
            return part
    return ""


def inserted_sequence_from_alt(ref: str, alt: str, info: dict[str, str | bool]) -> str | None:
    if DNA_RE.match(alt):
        if alt.startswith(ref) and len(alt) > len(ref):
            return alt[len(ref) :].upper()
        if len(alt) > len(ref):
            return alt.upper()
    for key in INFO_SEQUENCE_KEYS:
        value = info.get(key)
        if isinstance(value, str) and DNA_RE.match(value):
            return value.upper()
    return None


def fasta_wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--min-len", type=int, default=50)
    parser.add_argument("--max-len", type=int, default=5000)
    args = parser.parse_args()

    args.fasta.parent.mkdir(parents=True, exist_ok=True)
    args.metadata.parent.mkdir(parents=True, exist_ok=True)

    kept = 0
    skipped_no_sequence = 0
    skipped_len = 0
    with open_text(args.vcf) as vcf, args.fasta.open("w", encoding="utf-8") as fasta, args.metadata.open(
        "w", encoding="utf-8", newline=""
    ) as meta:
        writer = csv.DictWriter(
            meta,
            fieldnames=[
                "variant_id",
                "chrom",
                "pos",
                "id",
                "alt_index",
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
            ],
            delimiter="\t",
        )
        writer.writeheader()
        for line in vcf:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            chrom, pos, record_id, ref, alts, _qual, _filter, info_text = fields[:8]
            info = parse_info(info_text)
            svtype = svtype_from_record(record_id, info)
            for alt_index, alt in enumerate(alts.split(","), start=1):
                inserted = inserted_sequence_from_alt(ref, alt, info)
                if inserted is None:
                    skipped_no_sequence += 1
                    continue
                svlen = parse_svlen(info, alt_seq=alt, ref=ref)
                inserted_len = len(inserted)
                if inserted_len < args.min_len or inserted_len > args.max_len:
                    skipped_len += 1
                    continue
                variant_id = f"{record_id or chrom + '_' + pos}_alt{alt_index}"
                fasta.write(f">{variant_id}\n{fasta_wrap(inserted)}\n")
                writer.writerow(
                    {
                        "variant_id": variant_id,
                        "chrom": chrom,
                        "pos": pos,
                        "id": record_id,
                        "alt_index": alt_index,
                        "svtype": svtype,
                        "svlen": svlen if svlen is not None else "",
                        "inserted_len": inserted_len,
                        "AC": info.get("AC", ""),
                        "AF": info.get("AF", ""),
                        "AC_AFR": info.get("AC_AFR", ""),
                        "AC_AMR": info.get("AC_AMR", ""),
                        "AC_EAS": info.get("AC_EAS", ""),
                        "AC_FIN": info.get("AC_FIN", ""),
                        "AC_NFE": info.get("AC_NFE", ""),
                        "AC_SAS": info.get("AC_SAS", ""),
                    }
                )
                kept += 1
    print(f"kept={kept} skipped_no_sequence={skipped_no_sequence} skipped_len={skipped_len}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
