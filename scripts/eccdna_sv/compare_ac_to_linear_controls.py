#!/usr/bin/env python3
"""Compare A-C AB->BA annotations against matched linear/no-flip controls."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


BINARY_FEATURES = [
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
CHROMHMM_LABELS = ["H1_ESC_E003", "IMR90_E017", "GM12878_E116", "K562_E123"]
CHROMHMM_GROUPS = ["promoter", "enhancer", "transcribed", "repressed", "znf_het", "quiescent", "other"]
GENE_CONTEXTS = ["promoter_2kb", "exon", "intron", "intergenic"]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fraction(count: int, total: int) -> float:
    return count / total if total else 0.0


def ratio(obs_frac: float, ctl_frac: float) -> str:
    return f"{obs_frac / ctl_frac:.4f}" if ctl_frac else ""


def odds_ratio(obs_count: int, obs_n: int, ctl_count: int, ctl_n: int) -> str:
    a = obs_count + 0.5
    b = (obs_n - obs_count) + 0.5
    c = ctl_count + 0.5
    d = (ctl_n - ctl_count) + 0.5
    return f"{(a / b) / (c / d):.4f}"


def bool_value(row: dict[str, str], key: str) -> bool:
    return row.get(key, "False") == "True"


def add_row(
    rows: list[dict[str, str]],
    *,
    locus_type: str,
    annotation_group: str,
    feature: str,
    obs_count: int,
    obs_n: int,
    ctl_count: int,
    ctl_n: int,
) -> None:
    obs_frac = fraction(obs_count, obs_n)
    ctl_frac = fraction(ctl_count, ctl_n)
    rows.append(
        {
            "locus_type": locus_type,
            "annotation_group": annotation_group,
            "feature": feature,
            "observed_count": str(obs_count),
            "observed_n": str(obs_n),
            "observed_fraction": f"{obs_frac:.6f}",
            "control_count": str(ctl_count),
            "control_n": str(ctl_n),
            "control_fraction": f"{ctl_frac:.6f}",
            "observed_over_control": ratio(obs_frac, ctl_frac),
            "haldane_odds_ratio": odds_ratio(obs_count, obs_n, ctl_count, ctl_n),
        }
    )


def summarize_locus(observed: list[dict[str, str]], controls: list[dict[str, str]], prefix: str, locus_type: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    obs_n = len(observed)
    ctl_n = len(controls)

    for feature in BINARY_FEATURES:
        key = f"{prefix}_{feature}"
        add_row(
            rows,
            locus_type=locus_type,
            annotation_group="binary_feature",
            feature=feature,
            obs_count=sum(1 for row in observed if bool_value(row, key)),
            obs_n=obs_n,
            ctl_count=sum(1 for row in controls if bool_value(row, key)),
            ctl_n=ctl_n,
        )

    obs_context = Counter(row.get(f"{prefix}_gene_context", "") for row in observed)
    ctl_context = Counter(row.get(f"{prefix}_gene_context", "") for row in controls)
    for context in GENE_CONTEXTS:
        add_row(
            rows,
            locus_type=locus_type,
            annotation_group="gene_context",
            feature=context,
            obs_count=obs_context[context],
            obs_n=obs_n,
            ctl_count=ctl_context[context],
            ctl_n=ctl_n,
        )

    for label in CHROMHMM_LABELS:
        key = f"{prefix}_chromHMM_{label}_group"
        obs_counter = Counter(row.get(key, "other") for row in observed)
        ctl_counter = Counter(row.get(key, "other") for row in controls)
        for group in CHROMHMM_GROUPS:
            add_row(
                rows,
                locus_type=locus_type,
                annotation_group=f"chromHMM_{label}",
                feature=group,
                obs_count=obs_counter[group],
                obs_n=obs_n,
                ctl_count=ctl_counter[group],
                ctl_n=ctl_n,
            )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observed", type=Path, default=Path("reports/eccdna_ab_ba_A-C_feature_annotations.tsv"))
    parser.add_argument("--controls", type=Path, default=Path("reports/eccdna_ab_ba_A-C_linear_control_feature_annotations.tsv"))
    parser.add_argument("--out", type=Path, default=Path("reports/eccdna_ab_ba_A-C_vs_linear_controls_feature_summary.tsv"))
    args = parser.parse_args()

    observed = read_tsv(args.observed)
    controls = read_tsv(args.controls)
    rows: list[dict[str, str]] = []
    rows.extend(summarize_locus(observed, controls, "source", "source_interval"))
    rows.extend(summarize_locus(observed, controls, "insertion", "insertion_pm500bp"))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "locus_type",
        "annotation_group",
        "feature",
        "observed_count",
        "observed_n",
        "observed_fraction",
        "control_count",
        "control_n",
        "control_fraction",
        "observed_over_control",
        "haldane_odds_ratio",
    ]
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    print(f"observed\t{len(observed)}")
    print(f"controls\t{len(controls)}")
    print(f"wrote\t{args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
