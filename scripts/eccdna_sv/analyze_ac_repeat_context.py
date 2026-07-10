#!/usr/bin/env python3
"""Check repeat/transposon context within A-C AB->BA candidates."""

from __future__ import annotations

import csv
import html
import statistics
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


RANKED = Path("data/genomewide_sources/genomewide_source.circular_permutation_candidates.ranked.tsv")
FEATURES = Path("reports/eccdna_ab_ba_A-C_feature_annotations.tsv")
OUT_SUMMARY = Path("reports/eccdna_ab_ba_A-C_repeat_context_summary.tsv")
OUT_CANDIDATES = Path("reports/eccdna_ab_ba_A-C_repeat_context_per_candidate.tsv")
OUT_SVG = Path("reports/panels/figure2_ac_repeat_context.svg")
OUT_PNG = Path("reports/panels/figure2_ac_repeat_context.png")

W = 1900
H = 1120
COL = {
    "bg": "#f8f9f6",
    "panel": "#ffffff",
    "ink": "#16212a",
    "muted": "#596864",
    "line": "#d8dfda",
    "blue": "#225f78",
    "blue_light": "#dfeff4",
    "teal": "#35a89d",
    "gold": "#e3bd4d",
    "green": "#6e9e5f",
    "green_light": "#e8f2e3",
    "rose": "#cf6b5d",
    "rose_light": "#f7e4e1",
    "purple": "#7b6ab0",
    "gray": "#eef2ef",
}
TE_TERMS = ("LINE", "SINE", "ALU", "LTR", "ERV", "SVA", "DNA", "HERV", "L1")


def read_ranked() -> list[dict[str, str]]:
    with RANKED.open(encoding="utf-8") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row["review_tier"] in {"A", "B", "C"}]


def read_features() -> dict[str, dict[str, str]]:
    with FEATURES.open(encoding="utf-8") as handle:
        return {row["variant_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def truth(value: str | None) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes"}


def num(row: dict[str, str], key: str, default: float = 0.0) -> float:
    try:
        return float(row.get(key, "") or default)
    except ValueError:
        return default


def frac(count: int, denom: int) -> float:
    return count / denom if denom else 0.0


def median(values: list[float]) -> float:
    return float(statistics.median(values)) if values else 0.0


def vcf_te_annotation(row: dict[str, str]) -> bool:
    text = row.get("vcf_repeat_annotation", "").upper()
    return any(term in text for term in TE_TERMS)


def feature_count(rows: list[dict[str, str]], features: dict[str, dict[str, str]], key: str) -> int:
    return sum(truth(features.get(row["variant_id"], {}).get(key)) for row in rows)


def summarize(rows: list[dict[str, str]], features: dict[str, dict[str, str]]) -> list[dict[str, str]]:
    n = len(rows)
    unique = len({row["variant_id"] for row in rows})
    summary: list[dict[str, str]] = []

    def add(group: str, feature: str, count: int, denom: int, note: str = "") -> None:
        summary.append(
            {
                "group": group,
                "feature": feature,
                "count": str(count),
                "denominator": str(denom),
                "fraction": f"{frac(count, denom):.6f}" if denom else "",
                "note": note,
            }
        )

    add("A-C", "candidate_rows", n, n, "source-candidate rows")
    add("A-C", "unique_variant_alleles", unique, n, "unique inserted alleles")
    add("transposon_annotation", "any_vcf_repeat_annotation", sum(truth(row["vcf_repeat_annotation_flag"]) for row in rows), n, "FAM_N, REPEAT_BKP, NESTED_FAM, or ITYPE_N in VCF annotation")
    add("transposon_annotation", "vcf_LINE_SINE_Alu_LTR_DNA_annotation", sum(vcf_te_annotation(row) for row in rows), n, "TE-like terms in VCF repeat annotation text")
    add("transposon_annotation", "repeat_like_flag", sum(truth(row["repeat_like_flag"]) for row in rows), n, "local low-complexity, overlap, or source-ambiguity proxy")

    for locus, prefix in [("source_interval", "source"), ("insertion_pm500bp", "insertion")]:
        for feature in ["simple_repeat", "segmental_duplication", "cCRE_any", "gene_body", "promoter_2kb", "cpg_island"]:
            add(locus, feature, feature_count(rows, features, f"{prefix}_{feature}"), n)
        combined = sum(
            truth(features.get(row["variant_id"], {}).get(f"{prefix}_simple_repeat"))
            or truth(features.get(row["variant_id"], {}).get(f"{prefix}_segmental_duplication"))
            for row in rows
        )
        add(locus, "simple_repeat_or_segmental_duplication", combined, n)

    flank = []
    no_flank = []
    for row in rows:
        f = features.get(row["variant_id"], {})
        has_flank_element = truth(f.get("insertion_simple_repeat")) or truth(f.get("insertion_segmental_duplication"))
        (flank if has_flank_element else no_flank).append(row)

    for label, subset in [("insertion_flank_simple_or_segdup", flank), ("no_insertion_flank_simple_or_segdup", no_flank)]:
        denom = len(subset)
        add("A-C_split", f"{label}_rows", denom, n)
        add("A-C_split", f"{label}_median_inserted_len_bp", int(round(median([num(row, "inserted_len") for row in subset]))), 1, "value stored in count column")
        add("A-C_split", f"{label}_terminal_fuzzy_mh_ge5", sum(num(row, "mh_terminal_inside_fuzzy1_id80") >= 5 for row in subset), denom)
        add("A-C_split", f"{label}_terminal_exact_mh_ge3", sum(num(row, "mh_terminal_inside") >= 3 for row in subset), denom)
        add("A-C_split", f"{label}_source_simple_repeat", feature_count(subset, features, "source_simple_repeat"), denom)
        add("A-C_split", f"{label}_source_segmental_duplication", feature_count(subset, features, "source_segmental_duplication"), denom)
        add("A-C_split", f"{label}_insertion_cCRE_any", feature_count(subset, features, "insertion_cCRE_any"), denom)

    return summary


def write_outputs(rows: list[dict[str, str]], features: dict[str, dict[str, str]], summary: list[dict[str, str]]) -> None:
    OUT_SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    with OUT_SUMMARY.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = ["group", "feature", "count", "denominator", "fraction", "note"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary)

    fields = [
        "review_rank",
        "review_tier",
        "variant_id",
        "chrom",
        "pos",
        "target_name",
        "source_start",
        "source_end",
        "inserted_len",
        "AF",
        "vcf_repeat_annotation_flag",
        "vcf_repeat_annotation",
        "vcf_te_annotation",
        "repeat_like_flag",
        "source_simple_repeat",
        "source_simple_repeat_motifs",
        "source_segmental_duplication",
        "insertion_simple_repeat",
        "insertion_simple_repeat_motifs",
        "insertion_segmental_duplication",
        "insertion_flank_simple_or_segdup",
        "mh_terminal_inside",
        "mh_terminal_inside_fuzzy1_id80",
    ]
    with OUT_CANDIDATES.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            f = features.get(row["variant_id"], {})
            out = {key: row.get(key, "") for key in fields}
            for key in [
                "source_simple_repeat",
                "source_simple_repeat_motifs",
                "source_segmental_duplication",
                "insertion_simple_repeat",
                "insertion_simple_repeat_motifs",
                "insertion_segmental_duplication",
            ]:
                out[key] = f.get(key, "")
            out["vcf_te_annotation"] = str(vcf_te_annotation(row))
            out["insertion_flank_simple_or_segdup"] = str(truth(f.get("insertion_simple_repeat")) or truth(f.get("insertion_segmental_duplication")))
            writer.writerow(out)


def esc(text: object) -> str:
    return html.escape(str(text), quote=True)


def svg_text(out, x, y, text, *, size=18, fill=None, weight=400, anchor="start"):
    fill = fill or COL["ink"]
    out.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" style="font-size:{size}px;font-weight:{weight};fill:{fill};">{esc(text)}</text>')


def svg_round(out, x, y, w, h, *, fill=None, stroke=None, rx=18, sw=2):
    fill = fill or COL["panel"]
    stroke = stroke or COL["line"]
    out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.1f}"/>')


def svg_bar(out, x, y, w, h, frac_value, color):
    svg_round(out, x, y, w, h, fill=COL["gray"], stroke="none", rx=8, sw=0)
    svg_round(out, x, y, w * max(0, min(1, frac_value)), h, fill=color, stroke="none", rx=8, sw=0)


def summary_lookup(summary: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    return {(row["group"], row["feature"]): row for row in summary}


def build_svg(summary: list[dict[str, str]]) -> str:
    s = summary_lookup(summary)
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>text{font-family:Arial, Helvetica, sans-serif;dominant-baseline:auto;}</style>',
        f'<rect width="{W}" height="{H}" fill="{COL["bg"]}"/>',
    ]
    svg_text(out, 58, 64, "A-C repeat and transposon context check", size=40, weight=800)
    svg_text(out, 60, 102, "A-C candidates have no VCF TE/repeat annotation, but some lie in simple-repeat or segmental-duplication contexts.", size=22, fill=COL["muted"])

    svg_round(out, 60, 145, 520, 250, fill=COL["panel"])
    svg_text(out, 92, 194, "Direct TE/repeat annotation", size=25, weight=800)
    cards = [
        ("A-C rows", "A-C", "candidate_rows", COL["blue"]),
        ("VCF repeat-annotated", "transposon_annotation", "any_vcf_repeat_annotation", COL["rose"]),
        ("TE-like VCF terms", "transposon_annotation", "vcf_LINE_SINE_Alu_LTR_DNA_annotation", COL["rose"]),
        ("repeat-like proxy", "transposon_annotation", "repeat_like_flag", COL["rose"]),
    ]
    for idx, (label, group, feature, color) in enumerate(cards):
        row = s[(group, feature)]
        y = 230 + idx * 38
        svg_text(out, 96, y, label, size=19, fill=COL["muted"])
        svg_text(out, 510, y, row["count"], size=24, fill=color, weight=800, anchor="end")

    svg_round(out, 620, 145, 1220, 470, fill=COL["panel"])
    svg_text(out, 655, 194, "Where repeat-like context remains inside A-C", size=25, weight=800)
    features = [
        ("simple_repeat", "simple repeat", COL["teal"]),
        ("segmental_duplication", "segmental duplication", COL["gold"]),
        ("cCRE_any", "candidate cis-regulatory overlap", COL["purple"]),
    ]
    max_w = 455
    for i, (feature, label, color) in enumerate(features):
        y = 255 + i * 110
        src = s[("source_interval", feature)]
        ins = s[("insertion_pm500bp", feature)]
        svg_text(out, 660, y, label, size=20, weight=800)
        for j, (prefix, row, bar_color) in enumerate([("source interval", src, color), ("insertion +/-500 bp", ins, color)]):
            yy = y + 28 + j * 32
            svg_text(out, 680, yy + 18, prefix, size=17, fill=COL["muted"])
            f = float(row["fraction"])
            svg_bar(out, 860, yy, max_w, 22, f, bar_color)
            svg_text(out, 1330, yy + 18, f"{row['count']}/{row['denominator']} ({f:.0%})", size=17, fill=COL["ink"])

    svg_round(out, 60, 650, 1780, 360, fill=COL["panel"])
    svg_text(out, 92, 700, "Within A-C: insertion-flank repeat/segdup group versus the rest", size=25, weight=800)
    group_rows = [
        ("insertion_flank_simple_or_segdup", "flank simpleRepeat/segdup"),
        ("no_insertion_flank_simple_or_segdup", "no flank simpleRepeat/segdup"),
    ]
    metrics = [
        ("rows", "_rows", COL["blue"], "n"),
        ("median inserted length", "_median_inserted_len_bp", COL["blue"], "bp"),
        ("terminal fuzzy MH >=5 bp", "_terminal_fuzzy_mh_ge5", COL["green"], ""),
        ("source simple repeat", "_source_simple_repeat", COL["teal"], ""),
        ("source segmental duplication", "_source_segmental_duplication", COL["gold"], ""),
    ]
    x0 = 120
    for idx, (base, label) in enumerate(group_rows):
        x = x0 + idx * 840
        svg_text(out, x, 750, label, size=22, weight=800)
        for m_idx, (metric_label, suffix, color, unit) in enumerate(metrics):
            row = s[("A-C_split", base + suffix)]
            yy = 795 + m_idx * 42
            svg_text(out, x, yy, metric_label, size=18, fill=COL["muted"])
            if suffix == "_median_inserted_len_bp":
                value = f"{int(row['count']):,} {unit}"
            elif suffix == "_rows":
                value = row["count"]
            else:
                value = f"{row['count']}/{row['denominator']} ({float(row['fraction']):.0%})"
            svg_text(out, x + 430, yy, value, size=20, fill=color, weight=800, anchor="end")

    out.append("</svg>")
    return "\n".join(out) + "\n"


def font(size: int, bold=False):
    choices = ["C:/Windows/Fonts/arialbd.ttf" if bold else "C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/segoeuib.ttf" if bold else "C:/Windows/Fonts/segoeui.ttf"]
    for name in choices:
        path = Path(name)
        if path.exists():
            return ImageFont.truetype(str(path), size=size)
    return ImageFont.load_default()


def draw_png_from_svg_like(summary: list[dict[str, str]]) -> None:
    # A compact PNG companion; the SVG is the editable source.
    s = summary_lookup(summary)
    img = Image.new("RGB", (W, H), COL["bg"])
    d = ImageDraw.Draw(img)
    title = font(40, True)
    h = font(25, True)
    body = font(18)
    small = font(17)
    d.text((58, 28), "A-C repeat and transposon context check", font=title, fill=COL["ink"])
    d.text((60, 78), "A-C candidates have no VCF TE/repeat annotation, but some lie in simple-repeat or segmental-duplication contexts.", font=font(22), fill=COL["muted"])

    def rr(x1, y1, x2, y2, fill=COL["panel"], outline=COL["line"], radius=18, width=2):
        d.rounded_rectangle((x1, y1, x2, y2), radius=radius, fill=fill, outline=outline, width=width)

    rr(60, 145, 580, 395)
    d.text((92, 166), "Direct TE/repeat annotation", font=h, fill=COL["ink"])
    cards = [
        ("A-C rows", "A-C", "candidate_rows", COL["blue"]),
        ("VCF repeat-annotated", "transposon_annotation", "any_vcf_repeat_annotation", COL["rose"]),
        ("TE-like VCF terms", "transposon_annotation", "vcf_LINE_SINE_Alu_LTR_DNA_annotation", COL["rose"]),
        ("repeat-like proxy", "transposon_annotation", "repeat_like_flag", COL["rose"]),
    ]
    for idx, (label, group, feature, color) in enumerate(cards):
        row = s[(group, feature)]
        y = 211 + idx * 38
        d.text((96, y), label, font=body, fill=COL["muted"])
        d.text((510, y - 5), row["count"], font=font(24, True), fill=color, anchor="ra")

    rr(620, 145, 1840, 615)
    d.text((655, 166), "Where repeat-like context remains inside A-C", font=h, fill=COL["ink"])
    features = [("simple_repeat", "simple repeat", COL["teal"]), ("segmental_duplication", "segmental duplication", COL["gold"]), ("cCRE_any", "candidate cis-regulatory overlap", COL["purple"])]
    max_w = 455
    for i, (feature, label, color) in enumerate(features):
        y = 238 + i * 110
        d.text((660, y), label, font=font(20, True), fill=COL["ink"])
        for j, (prefix, row) in enumerate([("source interval", s[("source_interval", feature)]), ("insertion +/-500 bp", s[("insertion_pm500bp", feature)])]):
            yy = y + 28 + j * 32
            d.text((680, yy), prefix, font=small, fill=COL["muted"])
            f = float(row["fraction"])
            d.rounded_rectangle((860, yy, 860 + max_w, yy + 22), radius=8, fill=COL["gray"])
            d.rounded_rectangle((860, yy, 860 + max_w * f, yy + 22), radius=8, fill=color)
            d.text((1330, yy), f"{row['count']}/{row['denominator']} ({f:.0%})", font=small, fill=COL["ink"])

    rr(60, 650, 1840, 1010)
    d.text((92, 672), "Within A-C: insertion-flank repeat/segdup group versus the rest", font=h, fill=COL["ink"])
    group_rows = [("insertion_flank_simple_or_segdup", "flank simpleRepeat/segdup"), ("no_insertion_flank_simple_or_segdup", "no flank simpleRepeat/segdup")]
    metrics = [
        ("rows", "_rows", COL["blue"], "n"),
        ("median inserted length", "_median_inserted_len_bp", COL["blue"], "bp"),
        ("terminal fuzzy MH >=5 bp", "_terminal_fuzzy_mh_ge5", COL["green"], ""),
        ("source simple repeat", "_source_simple_repeat", COL["teal"], ""),
        ("source segmental duplication", "_source_segmental_duplication", COL["gold"], ""),
    ]
    for idx, (base, label) in enumerate(group_rows):
        x = 120 + idx * 840
        d.text((x, 728), label, font=font(22, True), fill=COL["ink"])
        for m_idx, (metric_label, suffix, color, unit) in enumerate(metrics):
            row = s[("A-C_split", base + suffix)]
            yy = 772 + m_idx * 42
            d.text((x, yy), metric_label, font=body, fill=COL["muted"])
            if suffix == "_median_inserted_len_bp":
                value = f"{int(row['count']):,} {unit}"
            elif suffix == "_rows":
                value = row["count"]
            else:
                value = f"{row['count']}/{row['denominator']} ({float(row['fraction']):.0%})"
            d.text((x + 430, yy - 2), value, font=font(20, True), fill=color, anchor="ra")

    img.save(OUT_PNG, dpi=(300, 300))


def main() -> int:
    rows = read_ranked()
    features = read_features()
    summary = summarize(rows, features)
    write_outputs(rows, features, summary)
    OUT_SVG.parent.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(build_svg(summary), encoding="utf-8")
    draw_png_from_svg_like(summary)
    print(f"wrote {OUT_SUMMARY}")
    print(f"wrote {OUT_CANDIDATES}")
    print(f"wrote {OUT_SVG}")
    print(f"wrote {OUT_PNG}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
