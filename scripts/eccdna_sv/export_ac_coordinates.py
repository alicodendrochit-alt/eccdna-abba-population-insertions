#!/usr/bin/env python3
"""Export A-C AB->BA coordinates with UCSC browser links."""

from __future__ import annotations

import csv
import html
from pathlib import Path


MANUAL_REVIEW = Path("reports/eccdna_ab_ba_genomewide_source_manual_review.tsv")
OUT_TSV = Path("reports/eccdna_ab_ba_A-C_coordinates_ucsc.tsv")
OUT_HTML = Path("reports/eccdna_ab_ba_A-C_coordinates_ucsc.html")


FIELDS = [
    "review_rank",
    "review_tier",
    "variant_id",
    "class",
    "chrom",
    "target_name",
    "insertion_region",
    "insertion_ucsc_pm2kb",
    "source_region",
    "source_ucsc_pm2kb",
    "source_cut_coordinate",
    "wrap_query_boundary_bp",
    "inserted_len",
    "AC",
    "AF",
    "rank_order",
    "query_coverage",
    "source_coverage",
    "query_overlap_fraction",
    "source_overlap_fraction",
    "mh_flanking_max",
    "mh_terminal_inside",
    "source_candidate_count_for_variant",
    "scrutiny_flags",
]


def sort_key(row: dict[str, str]) -> tuple[int, str]:
    try:
        rank = int(row.get("review_rank", "999999") or 999999)
    except ValueError:
        rank = 999999
    return rank, row.get("variant_id", "")


def load_ac_rows() -> list[dict[str, str]]:
    with MANUAL_REVIEW.open(encoding="utf-8") as handle:
        rows = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row.get("review_tier") in {"A", "B", "C"}
        ]
    return sorted(rows, key=sort_key)


def write_tsv(rows: list[dict[str, str]]) -> None:
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def link(url: str, label: str) -> str:
    if not url:
        return html.escape(label)
    return f'<a href="{html.escape(url, quote=True)}">{html.escape(label)}</a>'


def write_html(rows: list[dict[str, str]]) -> None:
    unique = len({row["variant_id"] for row in rows})
    cross = sum(1 for row in rows if row.get("chrom") != row.get("target_name"))
    table_rows = []
    for row in rows:
        table_rows.append(
            "<tr>"
            f"<td>{html.escape(row['review_rank'])}</td>"
            f"<td>{html.escape(row['review_tier'])}</td>"
            f"<td class=\"variant\">{html.escape(row['variant_id'])}</td>"
            f"<td>{link(row['insertion_ucsc_pm2kb'], row['insertion_region'])}</td>"
            f"<td>{link(row['source_ucsc_pm2kb'], row['source_region'])}</td>"
            f"<td>{html.escape(row['source_cut_coordinate'])}</td>"
            f"<td>{html.escape(row['wrap_query_boundary_bp'])}</td>"
            f"<td>{html.escape(row['inserted_len'])}</td>"
            f"<td>{html.escape(row['AC'])}</td>"
            f"<td>{html.escape(row['rank_order'])}</td>"
            f"<td>{html.escape(row['mh_terminal_inside'])}</td>"
            f"<td>{html.escape(row['scrutiny_flags'])}</td>"
            "</tr>"
        )
    html_text = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>A-C AB-&gt;BA Coordinates</title>
<style>
body {{ font-family: Arial, Helvetica, sans-serif; margin: 28px; color: #16212a; background: #f8f9f6; }}
h1 {{ margin-bottom: 6px; }}
.sub {{ color: #596864; margin-bottom: 20px; }}
table {{ border-collapse: collapse; width: 100%; background: #fff; border: 1px solid #d8dfda; }}
th, td {{ border-bottom: 1px solid #e4e9e5; padding: 7px 9px; text-align: left; vertical-align: top; font-size: 13px; }}
th {{ position: sticky; top: 0; background: #eef2ef; z-index: 1; }}
.variant {{ max-width: 420px; overflow-wrap: anywhere; font-family: Consolas, monospace; font-size: 12px; }}
a {{ color: #225f78; text-decoration: none; }}
a:hover {{ text-decoration: underline; }}
</style>
</head>
<body>
<h1>A-C AB-&gt;BA Candidate Coordinates</h1>
<div class="sub">{len(rows):,} A-C source-candidate rows; {unique:,} unique inserted alleles; {cross:,} cross-chromosome source/insertion rows. Links open hg38 UCSC Browser windows centered +/-2 kb around the insertion or source interval.</div>
<table>
<thead>
<tr>
<th>rank</th><th>tier</th><th>variant_id</th><th>insertion hg38</th><th>source hg38</th>
<th>source cut</th><th>query wrap bp</th><th>len</th><th>AC</th><th>rank order</th><th>terminal MH</th><th>flags</th>
</tr>
</thead>
<tbody>
{''.join(table_rows)}
</tbody>
</table>
</body>
</html>
"""
    OUT_HTML.write_text(html_text, encoding="utf-8")


def main() -> int:
    rows = load_ac_rows()
    write_tsv(rows)
    write_html(rows)
    print(f"wrote {OUT_TSV}")
    print(f"wrote {OUT_HTML}")
    print(f"A-C rows={len(rows)} unique_alleles={len({row['variant_id'] for row in rows})}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
