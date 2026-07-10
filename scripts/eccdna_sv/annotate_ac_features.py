#!/usr/bin/env python3
"""Annotate tier A-C AB->BA source intervals and insertion windows."""

from __future__ import annotations

import argparse
import csv
import gzip
import random
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path


PRIMARY_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CHROMHMM_FILES = {
    "H1_ESC_E003": "E003_H1_15_coreMarks_hg38lift_mnemonics.bed.gz",
    "IMR90_E017": "E017_IMR90_15_coreMarks_hg38lift_mnemonics.bed.gz",
    "GM12878_E116": "E116_GM12878_15_coreMarks_hg38lift_mnemonics.bed.gz",
    "K562_E123": "E123_K562_15_coreMarks_hg38lift_mnemonics.bed.gz",
}
CCRE_FILES = {
    "PLS": "GRCh38-cCREs.PLS.bed",
    "pELS": "GRCh38-cCREs.pELS.bed",
    "dELS": "GRCh38-cCREs.dELS.bed",
    "CA-CTCF": "GRCh38-cCREs.CA-CTCF.bed",
    "CA-H3K4me3": "GRCh38-cCREs.CA-H3K4me3.bed",
    "CA-TF": "GRCh38-cCREs.CA-TF.bed",
    "CA": "GRCh38-cCREs.CA.bed",
    "TF": "GRCh38-cCREs.TF.bed",
}
FEATURES = [
    "gene_body",
    "exon",
    "intron",
    "promoter_2kb",
    "cpg_island",
    "simple_repeat",
    "segmental_duplication",
    "cCRE_any",
    "cCRE_PLS",
    "cCRE_pELS",
    "cCRE_dELS",
    "cCRE_CA-CTCF",
    "cCRE_CA-H3K4me3",
    "cCRE_CA-TF",
    "cCRE_CA",
    "cCRE_TF",
]
CHROMHMM_GROUPS = ["promoter", "enhancer", "transcribed", "repressed", "znf_het", "quiescent", "other"]


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def as_int(value: str, default: int = 0) -> int:
    try:
        return int(float(value))
    except Exception:
        return default


def overlap_bp(start: int, end: int, other_start: int, other_end: int) -> int:
    return max(0, min(end, other_end) - max(start, other_start))


class IntervalIndex:
    def __init__(self, bin_size: int = 100_000):
        self.bin_size = bin_size
        self.records: list[dict[str, object]] = []
        self.bins: dict[tuple[str, int], list[int]] = defaultdict(list)

    def add(self, chrom: str, start: int, end: int, label: str = "", name: str = "") -> None:
        if chrom not in PRIMARY_CHROMS or end <= start:
            return
        idx = len(self.records)
        self.records.append({"chrom": chrom, "start": start, "end": end, "label": label, "name": name})
        first = start // self.bin_size
        last = (end - 1) // self.bin_size
        for bin_id in range(first, last + 1):
            self.bins[(chrom, bin_id)].append(idx)

    def query(self, chrom: str, start: int, end: int) -> list[dict[str, object]]:
        if end <= start:
            return []
        seen: set[int] = set()
        hits: list[dict[str, object]] = []
        first = start // self.bin_size
        last = (end - 1) // self.bin_size
        for bin_id in range(first, last + 1):
            for idx in self.bins.get((chrom, bin_id), []):
                if idx in seen:
                    continue
                seen.add(idx)
                record = self.records[idx]
                if overlap_bp(start, end, int(record["start"]), int(record["end"])):
                    hits.append(record)
        return hits


def parse_int_list(text: str) -> list[int]:
    return [int(item) for item in text.rstrip(",").split(",") if item]


def load_chrom_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[0] in PRIMARY_CHROMS:
                sizes[fields[0]] = int(fields[1])
    return sizes


def load_gap_index(path: Path) -> IntervalIndex:
    idx = IntervalIndex()
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue
            idx.add(fields[1], int(fields[2]), int(fields[3]), fields[7] if len(fields) > 7 else "gap")
    return idx


def load_refgene(path: Path) -> tuple[IntervalIndex, IntervalIndex, IntervalIndex, dict[str, list[tuple[int, str]]]]:
    tx_idx = IntervalIndex()
    exon_idx = IntervalIndex()
    promoter_idx = IntervalIndex()
    tss_by_chrom: dict[str, list[tuple[int, str]]] = defaultdict(list)
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 13:
                continue
            chrom = fields[2]
            if chrom not in PRIMARY_CHROMS:
                continue
            strand = fields[3]
            tx_start = int(fields[4])
            tx_end = int(fields[5])
            gene = fields[12] or fields[1]
            tss = tx_end if strand == "-" else tx_start
            tx_idx.add(chrom, tx_start, tx_end, "transcript", gene)
            promoter_idx.add(chrom, max(0, tss - 2000), tss + 2000, "promoter_2kb", gene)
            tss_by_chrom[chrom].append((tss, gene))
            starts = parse_int_list(fields[9])
            ends = parse_int_list(fields[10])
            for start, end in zip(starts, ends):
                exon_idx.add(chrom, start, end, "exon", gene)
    for values in tss_by_chrom.values():
        values.sort()
    return tx_idx, exon_idx, promoter_idx, tss_by_chrom


def load_table_interval(path: Path, chrom_col: int, start_col: int, end_col: int, label: str, name_col: int | None = None) -> IntervalIndex:
    idx = IntervalIndex()
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= max(chrom_col, start_col, end_col):
                continue
            name = fields[name_col] if name_col is not None and len(fields) > name_col else ""
            idx.add(fields[chrom_col], int(fields[start_col]), int(fields[end_col]), label, name)
    return idx


def load_ccre_index(annotation_dir: Path) -> IntervalIndex:
    idx = IntervalIndex()
    for label, filename in CCRE_FILES.items():
        with (annotation_dir / filename).open("r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 3:
                    continue
                name = fields[3] if len(fields) > 3 else ""
                idx.add(fields[0], int(fields[1]), int(fields[2]), label, name)
    return idx


def load_chromhmm(annotation_dir: Path) -> dict[str, IntervalIndex]:
    out: dict[str, IntervalIndex] = {}
    for label, filename in CHROMHMM_FILES.items():
        idx = IntervalIndex()
        with open_text(annotation_dir / filename) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    continue
                idx.add(fields[0], int(fields[1]), int(fields[2]), fields[3])
        out[label] = idx
    return out


def nearest_tss(chrom: str, start: int, end: int, tss_by_chrom: dict[str, list[tuple[int, str]]]) -> tuple[str, int]:
    values = tss_by_chrom.get(chrom, [])
    if not values:
        return "", -1
    positions = [pos for pos, _gene in values]
    idx = bisect_left(positions, start)
    candidates = []
    for j in [idx - 1, idx, idx + 1]:
        if 0 <= j < len(values):
            pos, gene = values[j]
            if start <= pos <= end:
                dist = 0
            elif pos < start:
                dist = start - pos
            else:
                dist = pos - end
            candidates.append((dist, gene))
    dist, gene = min(candidates, key=lambda item: item[0])
    return gene, dist


def chromhmm_group(state: str) -> str:
    if not state:
        return "other"
    state_name = state.split("_", 1)[1] if "_" in state else state
    if state_name in {"TssA", "TssAFlnk", "TssBiv", "BivFlnk"}:
        return "promoter"
    if state_name in {"EnhG", "Enh", "EnhBiv"}:
        return "enhancer"
    if state_name in {"TxFlnk", "Tx", "TxWk"}:
        return "transcribed"
    if state_name in {"ReprPC", "ReprPCWk"}:
        return "repressed"
    if state_name in {"ZNF/Rpts", "Het"}:
        return "znf_het"
    if state_name == "Quies":
        return "quiescent"
    return "other"


def dominant_label(records: list[dict[str, object]], start: int, end: int) -> str:
    counts: Counter[str] = Counter()
    for record in records:
        bp = overlap_bp(start, end, int(record["start"]), int(record["end"]))
        if bp:
            counts[str(record["label"])] += bp
    return counts.most_common(1)[0][0] if counts else ""


def feature_flags(
    chrom: str,
    start: int,
    end: int,
    *,
    tx_idx: IntervalIndex,
    exon_idx: IntervalIndex,
    promoter_idx: IntervalIndex,
    cpg_idx: IntervalIndex,
    simple_idx: IntervalIndex,
    segdup_idx: IntervalIndex,
    ccre_idx: IntervalIndex,
    chromhmm: dict[str, IntervalIndex],
    tss_by_chrom: dict[str, list[tuple[int, str]]],
) -> dict[str, str]:
    tx_hits = tx_idx.query(chrom, start, end)
    exon_hits = exon_idx.query(chrom, start, end)
    promoter_hits = promoter_idx.query(chrom, start, end)
    cpg_hits = cpg_idx.query(chrom, start, end)
    simple_hits = simple_idx.query(chrom, start, end)
    segdup_hits = segdup_idx.query(chrom, start, end)
    ccre_hits = ccre_idx.query(chrom, start, end)
    ccre_classes = sorted({str(hit["label"]) for hit in ccre_hits})
    genes = sorted({str(hit["name"]) for hit in tx_hits if hit.get("name")})
    exon_genes = sorted({str(hit["name"]) for hit in exon_hits if hit.get("name")})
    promoter_genes = sorted({str(hit["name"]) for hit in promoter_hits if hit.get("name")})
    nearest_gene, nearest_dist = nearest_tss(chrom, start, end, tss_by_chrom)

    if promoter_hits:
        gene_context = "promoter_2kb"
    elif exon_hits:
        gene_context = "exon"
    elif tx_hits:
        gene_context = "intron"
    else:
        gene_context = "intergenic"

    out = {
        "gene_context": gene_context,
        "genes": ",".join(genes[:12]),
        "exon_genes": ",".join(exon_genes[:12]),
        "promoter_genes": ",".join(promoter_genes[:12]),
        "nearest_tss_gene": nearest_gene,
        "nearest_tss_distance_bp": str(nearest_dist),
        "cCRE_classes": ",".join(ccre_classes),
        "simple_repeat_motifs": ",".join(sorted({str(hit["name"]) for hit in simple_hits if hit.get("name")})[:10]),
        "gene_body": str(bool(tx_hits)),
        "exon": str(bool(exon_hits)),
        "intron": str(bool(tx_hits and not exon_hits)),
        "promoter_2kb": str(bool(promoter_hits)),
        "cpg_island": str(bool(cpg_hits)),
        "simple_repeat": str(bool(simple_hits)),
        "segmental_duplication": str(bool(segdup_hits)),
        "cCRE_any": str(bool(ccre_hits)),
    }
    for label in CCRE_FILES:
        out[f"cCRE_{label}"] = str(label in ccre_classes)
    for label, idx in chromhmm.items():
        state = dominant_label(idx.query(chrom, start, end), start, end)
        out[f"chromHMM_{label}_state"] = state
        out[f"chromHMM_{label}_group"] = chromhmm_group(state)
    return out


def bool_value(row: dict[str, str], feature: str) -> bool:
    return row.get(feature, "False") == "True"


def random_interval(
    rng: random.Random,
    chrom: str,
    width: int,
    chrom_sizes: dict[str, int],
    gap_idx: IntervalIndex,
) -> tuple[int, int]:
    chrom_len = chrom_sizes[chrom]
    for _ in range(10_000):
        start = rng.randrange(0, max(1, chrom_len - width))
        end = start + width
        if not gap_idx.query(chrom, start, end):
            return start, end
    start = rng.randrange(0, max(1, chrom_len - width))
    return start, start + width


def make_bed(rows: list[dict[str, str]], out_source: Path, out_insert: Path, insert_window: int) -> None:
    out_source.parent.mkdir(parents=True, exist_ok=True)
    with out_source.open("w", encoding="utf-8") as src, out_insert.open("w", encoding="utf-8") as ins:
        for row in rows:
            variant = row["variant_id"]
            src.write(
                "\t".join(
                    [
                        row.get("target_name") or row["chrom"],
                        row["source_start"],
                        row["source_end"],
                        f"{variant}|source|tier_{row['review_tier']}",
                    ]
                )
                + "\n"
            )
            pos0 = max(0, as_int(row["pos"]) - 1)
            ins.write(
                "\t".join(
                    [
                        row["chrom"],
                        str(max(0, pos0 - insert_window)),
                        str(pos0 + insert_window),
                        f"{variant}|insertion_pm{insert_window}|tier_{row['review_tier']}",
                    ]
                )
                + "\n"
            )


def summarize(observed: list[dict[str, str]], random_rows: list[dict[str, str]], locus_type: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    obs_n = len(observed)
    rnd_n = len(random_rows)

    for feature in FEATURES:
        obs = sum(1 for row in observed if bool_value(row, feature))
        rnd = sum(1 for row in random_rows if bool_value(row, feature))
        obs_frac = obs / obs_n if obs_n else 0.0
        rnd_frac = rnd / rnd_n if rnd_n else 0.0
        rows.append(
            {
                "locus_type": locus_type,
                "annotation_group": "binary_feature",
                "feature": feature,
                "observed_count": str(obs),
                "observed_n": str(obs_n),
                "observed_fraction": f"{obs_frac:.6f}",
                "random_count": str(rnd),
                "random_n": str(rnd_n),
                "random_fraction": f"{rnd_frac:.6f}",
                "observed_over_random": f"{(obs_frac / rnd_frac):.4f}" if rnd_frac else "",
            }
        )

    for label in CHROMHMM_FILES:
        obs_counter = Counter(row.get(f"chromHMM_{label}_group", "other") for row in observed)
        rnd_counter = Counter(row.get(f"chromHMM_{label}_group", "other") for row in random_rows)
        for group in CHROMHMM_GROUPS:
            obs = obs_counter[group]
            rnd = rnd_counter[group]
            obs_frac = obs / obs_n if obs_n else 0.0
            rnd_frac = rnd / rnd_n if rnd_n else 0.0
            rows.append(
                {
                    "locus_type": locus_type,
                    "annotation_group": f"chromHMM_{label}",
                    "feature": group,
                    "observed_count": str(obs),
                    "observed_n": str(obs_n),
                    "observed_fraction": f"{obs_frac:.6f}",
                    "random_count": str(rnd),
                    "random_n": str(rnd_n),
                    "random_fraction": f"{rnd_frac:.6f}",
                    "observed_over_random": f"{(obs_frac / rnd_frac):.4f}" if rnd_frac else "",
                }
            )

    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", type=Path, default=Path("data/genomewide_sources/genomewide_source.circular_permutation_candidates.ranked.tsv"))
    parser.add_argument("--annotation-dir", type=Path, default=Path("data/annotations"))
    parser.add_argument("--per-candidate-out", type=Path, default=Path("reports/eccdna_ab_ba_A-C_feature_annotations.tsv"))
    parser.add_argument("--summary-out", type=Path, default=Path("reports/eccdna_ab_ba_A-C_feature_summary.tsv"))
    parser.add_argument("--source-bed-out", type=Path, default=Path("reports/eccdna_ab_ba_A-C_sources.bed"))
    parser.add_argument("--insertion-bed-out", type=Path, default=Path("reports/eccdna_ab_ba_A-C_insertions_pm500.bed"))
    parser.add_argument("--tiers", default="A,B,C")
    parser.add_argument("--insert-window", type=int, default=500)
    parser.add_argument("--random-per-candidate", type=int, default=200)
    parser.add_argument("--seed", type=int, default=29)
    args = parser.parse_args()

    tiers = {tier.strip() for tier in args.tiers.split(",") if tier.strip()}
    with args.ranked.open(encoding="utf-8", newline="") as handle:
        candidates = [row for row in csv.DictReader(handle, delimiter="\t") if row.get("review_tier") in tiers]

    print("loading annotations", flush=True)
    chrom_sizes = load_chrom_sizes(args.annotation_dir / "chromInfo.txt.gz")
    gap_idx = load_gap_index(args.annotation_dir / "gap.txt.gz")
    tx_idx, exon_idx, promoter_idx, tss_by_chrom = load_refgene(args.annotation_dir / "refGene.txt.gz")
    cpg_idx = load_table_interval(args.annotation_dir / "cpgIslandExt.txt.gz", 1, 2, 3, "CpG")
    simple_idx = load_table_interval(args.annotation_dir / "simpleRepeat.txt.gz", 1, 2, 3, "simple_repeat", name_col=16)
    segdup_idx = load_table_interval(args.annotation_dir / "genomicSuperDups.txt.gz", 1, 2, 3, "segmental_duplication", name_col=4)
    ccre_idx = load_ccre_index(args.annotation_dir)
    chromhmm = load_chromhmm(args.annotation_dir)

    kwargs = dict(
        tx_idx=tx_idx,
        exon_idx=exon_idx,
        promoter_idx=promoter_idx,
        cpg_idx=cpg_idx,
        simple_idx=simple_idx,
        segdup_idx=segdup_idx,
        ccre_idx=ccre_idx,
        chromhmm=chromhmm,
        tss_by_chrom=tss_by_chrom,
    )

    annotated: list[dict[str, str]] = []
    observed_source: list[dict[str, str]] = []
    observed_insert: list[dict[str, str]] = []
    for row in candidates:
        source_chrom = row.get("target_name") or row["chrom"]
        source_start = as_int(row["source_start"])
        source_end = as_int(row["source_end"])
        pos0 = max(0, as_int(row["pos"]) - 1)
        insert_start = max(0, pos0 - args.insert_window)
        insert_end = pos0 + args.insert_window
        source = feature_flags(source_chrom, source_start, source_end, **kwargs)
        insert = feature_flags(row["chrom"], insert_start, insert_end, **kwargs)
        observed_source.append(source)
        observed_insert.append(insert)

        out = {
            "review_rank": row["review_rank"],
            "review_tier": row["review_tier"],
            "variant_id": row["variant_id"],
            "class": row["class"],
            "source_chrom": source_chrom,
            "source_start": str(source_start),
            "source_end": str(source_end),
            "insertion_chrom": row["chrom"],
            "insertion_pos": row["pos"],
            "insertion_window_start": str(insert_start),
            "insertion_window_end": str(insert_end),
            "inserted_len": row["inserted_len"],
            "AF": row["AF"],
        }
        for key, value in source.items():
            out[f"source_{key}"] = value
        for key, value in insert.items():
            out[f"insertion_{key}"] = value
        annotated.append(out)

    print("sampling random controls", flush=True)
    rng = random.Random(args.seed)
    random_source: list[dict[str, str]] = []
    random_insert: list[dict[str, str]] = []
    for row in candidates:
        source_chrom = row.get("target_name") or row["chrom"]
        source_width = max(1, as_int(row["source_end"]) - as_int(row["source_start"]))
        insert_width = args.insert_window * 2
        for _ in range(args.random_per_candidate):
            start, end = random_interval(rng, source_chrom, source_width, chrom_sizes, gap_idx)
            random_source.append(feature_flags(source_chrom, start, end, **kwargs))
            istart, iend = random_interval(rng, row["chrom"], insert_width, chrom_sizes, gap_idx)
            random_insert.append(feature_flags(row["chrom"], istart, iend, **kwargs))

    summary = summarize(observed_source, random_source, "source_interval")
    summary.extend(summarize(observed_insert, random_insert, f"insertion_pm{args.insert_window}bp"))

    args.per_candidate_out.parent.mkdir(parents=True, exist_ok=True)
    with args.per_candidate_out.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = list(annotated[0].keys()) if annotated else []
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(annotated)

    with args.summary_out.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "locus_type",
            "annotation_group",
            "feature",
            "observed_count",
            "observed_n",
            "observed_fraction",
            "random_count",
            "random_n",
            "random_fraction",
            "observed_over_random",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(summary)

    make_bed(candidates, args.source_bed_out, args.insertion_bed_out, args.insert_window)
    print(f"wrote_per_candidate={args.per_candidate_out} n={len(annotated)}")
    print(f"wrote_summary={args.summary_out} n={len(summary)}")
    print(f"wrote_source_bed={args.source_bed_out}")
    print(f"wrote_insertion_bed={args.insertion_bed_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
