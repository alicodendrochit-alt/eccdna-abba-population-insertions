# Analysis Summary

## Biological question

The project asks whether human population structural-variant insertions contain
sequence signatures consistent with reintegration of eccDNA-derived molecules.
The searched signature is an AB->BA circular permutation: the inserted allele
matches a compact genomic source interval but begins at an internal source
coordinate and wraps around the putative circular junction.

## Final data set

After applying shared quality, repeat, source-uniqueness, and merging filters,
the final source-resolved denominator contained 327 insertion groups:

- 82 AB->BA groups;
- 245 filtered non-AB->BA groups.

The AB->BA groups are listed in:

```text
results/tables/figure_abba_filter_funnel_A-C_clusters.tsv
```

The denominator and group-level annotations are listed in:

```text
results/tables/figure_abba_matched_denominator_funnel_merged_clusters.tsv
results/tables/figure_population_summary_contrasts_groups.tsv
```

## Main contrasts

AB->BA groups were more often on the same chromosome as their inferred source
than filtered non-AB->BA source-resolved insertions:

```text
AB->BA:      80/82  = 97.6%
non-AB->BA: 219/245 = 89.4%
Fisher p = 0.0215905
```

Among same-chromosome source/insertion pairs, AB->BA groups were strongly
enriched for the same orientation:

```text
AB->BA:      79/80  = 98.8%
non-AB->BA: 162/219 = 74.0%
Fisher p = 8.283e-08
```

Terminal fuzzy microhomology of at least 5 bp was also enriched:

```text
AB->BA:      23/82  = 28.0%
non-AB->BA: 10/245 = 4.1%
Fisher p = 1.273e-08
```

These patterns are summarized in:

```text
results/figures/figure_population_summary_contrasts.svg
results/tables/figure_population_summary_contrasts_stats.tsv
```

## Reverse-complement control

The reverse-complement control repeated classification and downstream analysis
after reflecting query coordinates and flipping query strand, equivalent to
replacing every inserted allele by its reverse complement while preserving
variant metadata.

The control recovered the same 327 final insertion/source clusters:

```text
reported orientation:           82 AB->BA groups
reverse-complement control:     83 AB->BA groups
exact shared AB->BA groups:     80
```

As expected, the same-orientation signal inverted under the
reverse-complement transformation. Terminal fuzzy microhomology enrichment was
preserved:

```text
reported orientation:       23/82 versus 10/245
reverse-complement control: 23/83 versus 10/244
```

## Confidence annotation

Ten AB->BA groups are flagged as lower-confidence cases where a short segment
or near-boundary configuration supports the AB->BA pattern. They remain in the
primary 82 count because they pass the same filtering and source-resolution
rules, but they are tracked separately for reviewer transparency.

Relevant tables:

```text
results/tables/abba82_circularity_confidence_audit.tsv
results/tables/abba72_excluded_short_segment_supported_cases.tsv
```

## Population-genetic follow-up

The final VCF handoff file is:

```text
data/processed/genomewide_source.ABBA.tiers_A-C.82_insertions.1000G_phased.vcf
```

It is intended for local relatedness analyses that test whether insertion
carriers share nearby haplotypes more often than expected by chance.
