#!/usr/bin/env python3
"""Measure breakpoint motifs and microhomology for AB->BA candidates."""

from __future__ import annotations

import argparse
import csv
import gzip
import random
from collections import Counter
from pathlib import Path


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def read_one_fasta(path: Path) -> tuple[str, str]:
    name = None
    parts: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                parts.append(line.upper())
    if name is None:
        raise ValueError(f"No FASTA record found in {path}")
    return name, "".join(parts)


def longest_prefix_match(a: str, b: str, max_len: int) -> int:
    n = min(len(a), len(b), max_len)
    out = 0
    for i in range(n):
        if a[i] != b[i] or a[i] == "N":
            break
        out += 1
    return out


def longest_suffix_prefix_match(left: str, right: str, max_len: int) -> int:
    n = min(len(left), len(right), max_len)
    out = 0
    for size in range(1, n + 1):
        if "N" in left[-size:] or "N" in right[:size]:
            break
        if left[-size:] == right[:size]:
            out = size
        else:
            break
    return out


def longest_prefix_fuzzy_match(
    a: str,
    b: str,
    max_len: int,
    *,
    max_mismatches: int = 1,
    min_identity: float = 0.80,
) -> int:
    n = min(len(a), len(b), max_len)
    mismatches = 0
    best = 0
    for idx in range(n):
        if a[idx] == "N" or b[idx] == "N":
            break
        if a[idx] != b[idx]:
            mismatches += 1
        length = idx + 1
        matches = length - mismatches
        if mismatches <= max_mismatches and matches / length >= min_identity:
            best = length
    return best


def longest_suffix_prefix_fuzzy_match(
    left: str,
    right: str,
    max_len: int,
    *,
    max_mismatches: int = 1,
    min_identity: float = 0.80,
) -> int:
    n = min(len(left), len(right), max_len)
    best = 0
    for size in range(1, n + 1):
        left_part = left[-size:]
        right_part = right[:size]
        if "N" in left_part or "N" in right_part:
            break
        mismatches = sum(1 for left_base, right_base in zip(left_part, right_part) if left_base != right_base)
        matches = size - mismatches
        if mismatches <= max_mismatches and matches / size >= min_identity:
            best = size
    return best


def has_n(seq: str, start: int, end: int) -> bool:
    if start < 0 or end > len(seq):
        return True
    return "N" in seq[start:end]


def features_for_interval(seq: str, start: int, end: int, max_mh: int) -> dict[str, str | int | float]:
    """Coordinates are 0-based half-open."""
    if start < max_mh or end + max_mh > len(seq):
        raise ValueError("Interval is too close to chromosome boundary")

    left_flank = seq[start - 3 : start]
    start_tri = seq[start : start + 3]
    end_tri = seq[end - 3 : end]
    right_flank = seq[end : end + 3]

    start_inside = seq[start : start + max_mh]
    end_inside = seq[end - max_mh : end]
    left_outside = seq[start - max_mh : start]
    right_outside = seq[end : end + max_mh]

    # Matches corresponding to the motif described by Chen/eLife-style analyses:
    # start of eccDNA vs sequence following the end, and end of eccDNA vs sequence
    # in front of the start.
    mh_start_vs_after_end = longest_prefix_match(start_inside, right_outside, max_mh)
    mh_end_vs_before_start = longest_prefix_match(end_inside[::-1], left_outside[::-1], max_mh)

    # A direct terminal repeat across the circular junction; useful as an extra
    # sanity check, but not used as the main Chen-style microhomology score.
    mh_terminal_inside = longest_suffix_prefix_match(end_inside, start_inside, max_mh)

    mh_start_vs_after_end_fuzzy = longest_prefix_fuzzy_match(start_inside, right_outside, max_mh)
    mh_end_vs_before_start_fuzzy = longest_prefix_fuzzy_match(end_inside[::-1], left_outside[::-1], max_mh)
    mh_terminal_inside_fuzzy = longest_suffix_prefix_fuzzy_match(end_inside, start_inside, max_mh)
    mh_flanking_max_fuzzy = max(mh_start_vs_after_end_fuzzy, mh_end_vs_before_start_fuzzy)

    mh_flanking_max = max(mh_start_vs_after_end, mh_end_vs_before_start)
    return {
        "left_flank_3mer": left_flank,
        "start_3mer": start_tri,
        "end_3mer": end_tri,
        "right_flank_3mer": right_flank,
        "mh_start_vs_after_end": mh_start_vs_after_end,
        "mh_end_vs_before_start": mh_end_vs_before_start,
        "mh_flanking_max": mh_flanking_max,
        "mh_terminal_inside": mh_terminal_inside,
        "has_3bp_flanking_mh": int(mh_flanking_max >= 3),
        "has_3bp_terminal_mh": int(mh_terminal_inside >= 3),
        "mh_start_vs_after_end_fuzzy1_id80": mh_start_vs_after_end_fuzzy,
        "mh_end_vs_before_start_fuzzy1_id80": mh_end_vs_before_start_fuzzy,
        "mh_flanking_max_fuzzy1_id80": mh_flanking_max_fuzzy,
        "mh_terminal_inside_fuzzy1_id80": mh_terminal_inside_fuzzy,
        "has_5bp_flanking_mh_fuzzy1_id80": int(mh_flanking_max_fuzzy >= 5),
        "has_5bp_terminal_mh_fuzzy1_id80": int(mh_terminal_inside_fuzzy >= 5),
        "gc_start_end_6bp": (start_tri + end_tri).count("G") + (start_tri + end_tri).count("C"),
    }


def features_for_interval_with_slop(
    seq: str,
    start: int,
    end: int,
    max_mh: int,
    slop: int,
) -> dict[str, str | int]:
    """Best microhomology metrics after small independent start/end shifts."""
    best_flank = {
        "score": -1,
        "start_shift": 0,
        "end_shift": 0,
    }
    best_terminal = {
        "score": -1,
        "start_shift": 0,
        "end_shift": 0,
    }
    best_fuzzy_flank = {
        "score": -1,
        "start_shift": 0,
        "end_shift": 0,
    }
    best_fuzzy_terminal = {
        "score": -1,
        "start_shift": 0,
        "end_shift": 0,
    }
    for start_shift in range(-slop, slop + 1):
        for end_shift in range(-slop, slop + 1):
            shifted_start = start + start_shift
            shifted_end = end + end_shift
            if shifted_end <= shifted_start:
                continue
            if shifted_start < max_mh or shifted_end + max_mh > len(seq):
                continue
            if has_n(seq, shifted_start - max_mh, shifted_end + max_mh):
                continue
            feat = features_for_interval(seq, shifted_start, shifted_end, max_mh)
            flank = int(feat["mh_flanking_max"])
            terminal = int(feat["mh_terminal_inside"])
            fuzzy_flank = int(feat["mh_flanking_max_fuzzy1_id80"])
            fuzzy_terminal = int(feat["mh_terminal_inside_fuzzy1_id80"])
            if flank > best_flank["score"]:
                best_flank = {"score": flank, "start_shift": start_shift, "end_shift": end_shift}
            if terminal > best_terminal["score"]:
                best_terminal = {"score": terminal, "start_shift": start_shift, "end_shift": end_shift}
            if fuzzy_flank > best_fuzzy_flank["score"]:
                best_fuzzy_flank = {"score": fuzzy_flank, "start_shift": start_shift, "end_shift": end_shift}
            if fuzzy_terminal > best_fuzzy_terminal["score"]:
                best_fuzzy_terminal = {"score": fuzzy_terminal, "start_shift": start_shift, "end_shift": end_shift}

    return {
        f"mh_flanking_max_slop{slop}": max(0, int(best_flank["score"])),
        f"mh_flanking_best_start_shift_slop{slop}": int(best_flank["start_shift"]),
        f"mh_flanking_best_end_shift_slop{slop}": int(best_flank["end_shift"]),
        f"has_3bp_flanking_mh_slop{slop}": int(best_flank["score"] >= 3),
        f"mh_terminal_inside_slop{slop}": max(0, int(best_terminal["score"])),
        f"mh_terminal_best_start_shift_slop{slop}": int(best_terminal["start_shift"]),
        f"mh_terminal_best_end_shift_slop{slop}": int(best_terminal["end_shift"]),
        f"has_3bp_terminal_mh_slop{slop}": int(best_terminal["score"] >= 3),
        f"mh_flanking_max_fuzzy1_id80_slop{slop}": max(0, int(best_fuzzy_flank["score"])),
        f"mh_flanking_fuzzy1_id80_best_start_shift_slop{slop}": int(best_fuzzy_flank["start_shift"]),
        f"mh_flanking_fuzzy1_id80_best_end_shift_slop{slop}": int(best_fuzzy_flank["end_shift"]),
        f"has_5bp_flanking_mh_fuzzy1_id80_slop{slop}": int(best_fuzzy_flank["score"] >= 5),
        f"mh_terminal_inside_fuzzy1_id80_slop{slop}": max(0, int(best_fuzzy_terminal["score"])),
        f"mh_terminal_fuzzy1_id80_best_start_shift_slop{slop}": int(best_fuzzy_terminal["start_shift"]),
        f"mh_terminal_fuzzy1_id80_best_end_shift_slop{slop}": int(best_fuzzy_terminal["end_shift"]),
        f"has_5bp_terminal_mh_fuzzy1_id80_slop{slop}": int(best_fuzzy_terminal["score"] >= 5),
    }


def summarize(rows: list[dict[str, str | int | float]], label: str) -> None:
    n = len(rows)
    if not n:
        print(f"{label}: n=0")
        return
    flanking = [int(row["mh_flanking_max"]) for row in rows]
    terminal = [int(row["mh_terminal_inside"]) for row in rows]
    has_flanking = sum(int(row["has_3bp_flanking_mh"]) for row in rows)
    has_terminal = sum(int(row["has_3bp_terminal_mh"]) for row in rows)
    print(f"{label}: n={n}")
    print(f"  >=3bp_flanking_microhomology: {has_flanking}/{n} = {has_flanking / n:.3f}")
    print(f"  >=3bp_terminal_microhomology: {has_terminal}/{n} = {has_terminal / n:.3f}")
    print(f"  flanking_mh_lengths: {Counter(flanking)}")
    print(f"  terminal_mh_lengths: {Counter(terminal)}")
    for key in ["left_flank_3mer", "start_3mer", "end_3mer", "right_flank_3mer"]:
        counts = Counter(str(row[key]) for row in rows)
        print(f"  top_{key}: {counts.most_common(8)}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-mh", type=int, default=20)
    parser.add_argument("--random-per-candidate", type=int, default=500)
    parser.add_argument("--seed", type=int, default=13)
    args = parser.parse_args()

    _name, seq = read_one_fasta(args.reference)
    rng = random.Random(args.seed)

    candidates: list[dict[str, str]] = []
    with args.candidates.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            candidates.append(row)

    observed: list[dict[str, str | int | float]] = []
    random_rows: list[dict[str, str | int | float]] = []

    for row in candidates:
        start = int(row["source_start"])
        end = int(row["source_end"])
        if has_n(seq, start - args.max_mh, end + args.max_mh):
            status = "has_N_in_breakpoint_window"
            feat = {
                "left_flank_3mer": "",
                "start_3mer": "",
                "end_3mer": "",
                "right_flank_3mer": "",
                "mh_start_vs_after_end": "",
                "mh_end_vs_before_start": "",
                "mh_flanking_max": "",
                "mh_terminal_inside": "",
                "has_3bp_flanking_mh": "",
                "has_3bp_terminal_mh": "",
                "gc_start_end_6bp": "",
            }
        else:
            status = "ok"
            feat = features_for_interval(seq, start, end, args.max_mh)
            observed.append({"variant_id": row["variant_id"], **feat})

        row.update({key: str(value) for key, value in feat.items()})
        row["breakpoint_feature_status"] = status

        span = end - start
        made = 0
        attempts = 0
        while made < args.random_per_candidate and attempts < args.random_per_candidate * 200:
            attempts += 1
            r_start = rng.randrange(args.max_mh, len(seq) - span - args.max_mh)
            r_end = r_start + span
            if has_n(seq, r_start - args.max_mh, r_end + args.max_mh):
                continue
            random_rows.append(features_for_interval(seq, r_start, r_end, args.max_mh))
            made += 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    base_fields = list(candidates[0].keys()) if candidates else []
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=base_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(candidates)

    summarize(observed, "observed_candidates_without_N")
    summarize(random_rows, "matched_random_chr22_without_N")
    if observed and random_rows:
        obs = sum(int(row["has_3bp_flanking_mh"]) for row in observed) / len(observed)
        bg = sum(int(row["has_3bp_flanking_mh"]) for row in random_rows) / len(random_rows)
        print(f"flanking_mh_enrichment_ratio_observed_over_random: {obs / bg if bg else 'inf'}")
    print(f"wrote={args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
