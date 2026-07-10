# Data Dictionary

## Included processed data

### `data/processed/genomewide_source.ABBA.tiers_A-C.82_insertions.1000G_phased.vcf`

Final 82-record AB->BA VCF for population-genetic downstream analysis.

Important INFO fields:

- `ABBA`: record has at least one AB->BA source-candidate row.
- `ABBA_NSRC`: number of source rows represented by the VCF record.
- `ABBA_BEST_TIER`: best review tier among represented AB->BA candidates.
- `ABBA_SOURCE_CHROMS`: inferred source chromosome or chromosomes.
- `ABBA_SOURCE_INTERVALS`: source interval or intervals in
  `chrom:start-end:strand:tier` format.
- `ABBA_CROSS_CHR`: whether any represented source interval is on a different
  chromosome from the insertion record.
- `ABBA_CLUSTER_ID`: collapsed 82-set cluster identifier.
- `ABBA_CLUSTER_MEMBER_COUNT`: number of unique inserted-allele VCF records
  represented by the collapsed cluster.
- `ABBA_CLUSTER_SOURCE_ROW_COUNT`: number of source rows represented by the
  collapsed cluster.
- `ABBA_CLUSTER_MEMBER_RECORD_IDS`: pipe-delimited source VCF record IDs.
- `ABBA_PHASE_STATUS`: `shapeit5_phased` or
  `not_in_shapeit5_unphased_giggles_gt`.
- `ABBA_GT_SOURCE`: `1000G_shapeit5` or `Giggles_unphased`.

The VCF contains 908 sample columns. Forty-nine records retain Shapeit5 phased
GT values. Thirty-three records were absent from the Shapeit5 phased overlap
and carry unphased Giggles GT values for the same sample set.

### `data/processed/genomewide_source.ABBA.tiers_A-C.82_insertions.1000G_phased.summary.tsv`

Audit table for the 82-record VCF. It records the representative VCF record ID,
collapsed member IDs, source intervals, phase status, genotype source, and
output AC/AN/NS.

## Included result tables

### Filtering and denominator

- `figure_abba_filter_funnel.tsv`: AB->BA counts after each numerator filter.
- `figure_abba_filter_funnel_A-C_clusters.tsv`: final 82 collapsed AB->BA
  insertion/source-sequence clusters.
- `figure_abba_matched_denominator_funnel.tsv`: matched denominator counts
  after each filter.
- `figure_abba_matched_denominator_funnel_merged_clusters.tsv`: final 327
  filtered insertion groups used for AB->BA versus non-AB->BA contrasts.

### Population summary contrasts

- `figure_population_summary_contrasts_stats.tsv`: Fisher-test summary for
  same-chromosome status, same orientation, and microhomology metrics.
- `figure_population_summary_contrasts_groups.tsv`: per-group annotations used
  by the population summary contrast panel.

### Confidence and reverse-complement control

- `abba82_circularity_confidence_audit.tsv`: confidence audit for the 82 AB->BA
  groups.
- `abba72_excluded_short_segment_supported_cases.tsv`: the 10 lower-confidence
  AB->BA groups flagged as short-segment-supported.
- `revcomp_control_downstream_metric_comparison.tsv`: original versus
  reverse-complement downstream metrics.
- `revcomp_control_final_cluster_audit.tsv`: per-cluster reverse-complement
  control audit.
- `revcomp_control_class_transition_matrix.tsv`: class transitions under the
  reverse-complement control.
- `revcomp_control_funnel_comparison.tsv`: original versus reverse-complement
  filter counts.

### Annotation and microhomology

- `eccdna_ab_ba_A-C_coordinates_ucsc.tsv`: insertion and source coordinates
  with UCSC Genome Browser links.
- `eccdna_ab_ba_A-C_feature_summary.tsv`: annotation overlap summary for the
  retained AB->BA set.
- `eccdna_ab_ba_A-C_motif_microhomology_summary.tsv`: breakpoint motif and
  microhomology summaries.
- `eccdna_ab_ba_A-C_repeat_context_summary.tsv`: repeat-context summaries.
- `eccdna_ab_ba_A-C_vs_linear_controls_feature_summary.tsv`: feature comparison
  against matched linear/no-flip controls.
- `eccdna_ab_ba_A-C_vs_linear_microhomology_summary.tsv`: microhomology
  comparison against matched linear/no-flip controls.

## Included figures

The `results/figures/` folder contains SVG and PNG versions of final panels:

- filter funnel for AB->BA candidates;
- matched denominator funnel;
- population source/insertion contrast panel;
- overlap/context and microhomology detail panels;
- chr7 duplicate-allele alignment audit;
- orientation-symmetry and circle-templated repair explanatory panels;
- reverse-complement control population summary panel.

## Raw data not included

The following inputs are required to rebuild the full analysis but are too
large for this GitHub package:

- 1000 Genomes ONT biallelic SV VCF after AC > 0 filtering;
- annotated version of the same VCF containing repeat-related INFO fields;
- Shapeit5 phased 1000G SV VCF;
- hg38 primary chromosome FASTA files;
- annotation tracks such as refGene, simpleRepeat, segmental duplications,
  CpG islands, cCREs, ChromHMM state calls, and gap intervals;
- genome-wide PAF-like exact-seed alignment files.
