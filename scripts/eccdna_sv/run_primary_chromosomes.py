#!/usr/bin/env python3
"""Run the conservative same-chromosome AB->BA screen on primary chromosomes."""

from __future__ import annotations

import argparse
import csv
import gzip
import subprocess
import sys
import urllib.request
from pathlib import Path


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
UCSC_CHROM_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/{chrom}.fa.gz"


def fasta_is_valid(path: Path) -> bool:
    if not path.exists() or path.stat().st_size == 0:
        return False
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            header = handle.readline()
            if not header.startswith(">"):
                return False
            for _line in handle:
                pass
        return True
    except Exception:
        return False


def download_reference(chrom: str, raw_dir: Path) -> Path:
    path = raw_dir / f"{chrom}.fa.gz"
    if fasta_is_valid(path):
        print(f"[ref] {chrom} exists and validates: {path}", flush=True)
        return path

    tmp = raw_dir / f"{chrom}.fa.gz.download"
    if tmp.exists():
        tmp.unlink()
    url = UCSC_CHROM_URL.format(chrom=chrom)
    print(f"[ref] downloading {chrom}: {url}", flush=True)
    urllib.request.urlretrieve(url, tmp)
    tmp.replace(path)
    if not fasta_is_valid(path):
        raise RuntimeError(f"Downloaded reference failed validation: {path}")
    return path


def count_metadata_by_chrom(metadata: Path) -> dict[str, int]:
    counts = {chrom: 0 for chrom in PRIMARY_CHROMS}
    with metadata.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row["chrom"] in counts:
                counts[row["chrom"]] += 1
    return counts


def run(cmd: list[str]) -> None:
    print("[run] " + " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def write_candidate_only(classified_tsv: Path, candidate_tsv: Path) -> int:
    with classified_tsv.open(encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["class"].startswith("circular_permutation")]
        fieldnames = [
            "variant_id",
            "class",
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
            "query_blocks",
            "source_blocks",
        ]
    with candidate_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def combine_candidate_files(paths: list[Path], out: Path) -> int:
    rows = []
    fieldnames = None
    for path in paths:
        if not path.exists():
            continue
        with path.open(encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if fieldnames is None:
                fieldnames = reader.fieldnames
            rows.extend(reader)
    if fieldnames is None:
        return 0
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--query-fasta", type=Path, default=Path("data/raw/pilot.insertions.fa"))
    parser.add_argument("--metadata", type=Path, default=Path("data/raw/pilot.insertions.tsv"))
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--force-align", action="store_true")
    parser.add_argument("--force-classify", action="store_true")
    parser.add_argument("--chrom", action="append", choices=PRIMARY_CHROMS)
    args = parser.parse_args()

    chroms = args.chrom or PRIMARY_CHROMS
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    counts = count_metadata_by_chrom(args.metadata)
    candidate_paths: list[Path] = []

    for chrom in chroms:
        n_queries = counts.get(chrom, 0)
        print(f"\n=== {chrom}: {n_queries} insertion alleles ===", flush=True)
        if n_queries == 0:
            continue
        ref = download_reference(chrom, args.raw_dir)
        paf = args.raw_dir / f"{chrom}.insertions.exact.paf"
        classified = args.raw_dir / f"{chrom}.ab_ba_candidates.tsv"
        candidates = args.raw_dir / f"{chrom}.circular_permutation_candidates.tsv"

        if args.force_align or not paf.exists() or paf.stat().st_size == 0:
            run(
                [
                    args.python,
                    "eccdna_sv/exact_seed_align.py",
                    "--reference-fasta",
                    str(ref),
                    "--query-fasta",
                    str(args.query_fasta),
                    "--metadata",
                    str(args.metadata),
                    "--metadata-chrom",
                    chrom,
                    "--out-paf",
                    str(paf),
                    "--k",
                    "17",
                    "--seed-step",
                    "3",
                    "--min-match",
                    "50",
                    "--max-occ",
                    "200",
                    "--max-blocks-per-query",
                    "80",
                ]
            )
        else:
            print(f"[skip] alignment exists: {paf}", flush=True)

        if args.force_classify or not classified.exists() or classified.stat().st_size == 0:
            run(
                [
                    args.python,
                    "eccdna_sv/classify_ab_ba.py",
                    "--paf",
                    str(paf),
                    "--metadata",
                    str(args.metadata),
                    "--out",
                    str(classified),
                    "--min-block-len",
                    "50",
                    "--min-mapq",
                    "0",
                    "--min-identity",
                    "0.95",
                    "--min-query-coverage",
                    "0.80",
                    "--min-source-coverage",
                    "0.80",
                    "--max-source-span",
                    "5000",
                    "--max-overlap-fraction",
                    "0.20",
                ]
            )
        else:
            print(f"[skip] classification exists: {classified}", flush=True)

        n_candidates = write_candidate_only(classified, candidates)
        print(f"[candidate] {chrom}: {n_candidates}", flush=True)
        candidate_paths.append(candidates)

    total = combine_candidate_files(candidate_paths, args.raw_dir / "primary.circular_permutation_candidates.tsv")
    print(f"\n[done] combined primary candidates: {total}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

