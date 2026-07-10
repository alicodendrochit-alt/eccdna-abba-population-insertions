#!/usr/bin/env python3
"""Run source-chromosome genome-wide exact AB->BA screen."""

from __future__ import annotations

import argparse
import csv
import gzip
import subprocess
import sys
import urllib.request
from pathlib import Path


PRIMARY_SOURCE_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
UCSC_CHROM_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/{chrom}.fa.gz"


def fasta_is_valid(path: Path) -> bool:
    if not path.exists() or path.stat().st_size == 0:
        return False
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            if not handle.readline().startswith(">"):
                return False
            for _line in handle:
                pass
        return True
    except Exception:
        return False


def download_reference(chrom: str, raw_dir: Path) -> Path:
    path = raw_dir / f"{chrom}.fa.gz"
    if fasta_is_valid(path):
        print(f"[ref] {chrom} exists and validates", flush=True)
        return path
    tmp = raw_dir / f"{chrom}.fa.gz.download"
    if tmp.exists():
        tmp.unlink()
    url = UCSC_CHROM_URL.format(chrom=chrom)
    print(f"[ref] downloading {chrom}: {url}", flush=True)
    urllib.request.urlretrieve(url, tmp)
    tmp.replace(path)
    if not fasta_is_valid(path):
        raise RuntimeError(f"Reference failed validation: {path}")
    return path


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


def combine(paths: list[Path], out: Path) -> int:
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
    parser.add_argument("--out-dir", type=Path, default=Path("data/genomewide_sources"))
    parser.add_argument("--query-fasta", type=Path, default=Path("data/raw/pilot.insertions.fa"))
    parser.add_argument("--metadata", type=Path, default=Path("data/raw/pilot.insertions.tsv"))
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--source-chrom", action="append", choices=PRIMARY_SOURCE_CHROMS)
    parser.add_argument("--force-align", action="store_true")
    parser.add_argument("--force-classify", action="store_true")
    args = parser.parse_args()

    source_chroms = args.source_chrom or PRIMARY_SOURCE_CHROMS
    args.out_dir.mkdir(parents=True, exist_ok=True)
    candidate_paths = []

    for chrom in source_chroms:
        print(f"\n=== source {chrom} ===", flush=True)
        ref = download_reference(chrom, args.raw_dir)
        paf = args.out_dir / f"source_{chrom}.all_insertions.exact.paf"
        classified = args.out_dir / f"source_{chrom}.ab_ba_candidates.tsv"
        candidates = args.out_dir / f"source_{chrom}.circular_permutation_candidates.tsv"

        if args.force_align or not paf.exists() or paf.stat().st_size == 0:
            run(
                [
                    args.python,
                    "eccdna_sv/exact_seed_source_chrom.py",
                    "--reference-fasta",
                    str(ref),
                    "--query-fasta",
                    str(args.query_fasta),
                    "--out-paf",
                    str(paf),
                    "--k",
                    "50",
                    "--seed-step",
                    "25",
                    "--min-match",
                    "50",
                    "--max-query-occ",
                    "40",
                    "--max-raw-hits-per-query",
                    "600",
                    "--max-blocks-per-query",
                    "120",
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
        n = write_candidate_only(classified, candidates)
        print(f"[candidate] source {chrom}: {n}", flush=True)
        candidate_paths.append(candidates)

    total = combine(candidate_paths, args.out_dir / "genomewide_source.circular_permutation_candidates.tsv")
    print(f"\n[done] combined source candidates: {total}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

