# Methods Summary

## Population structural-variant input

The analysis screened sequence-resolved insertion alleles from the 1000
Genomes Project long-read structural-variant call set. Inserted allele
sequences between 50 and 5,000 bp were extracted from insertion and
insertion-like records when sequence was available in the ALT allele or
sequence-bearing INFO fields.

The extracted alleles were analyzed as candidate reintegration products of
genomic source intervals. The central sequence signature was a circular
permutation: if the source interval is represented by adjacent segments A and
B, an inserted allele in B-A order was classified as AB->BA.

## Source search

Each inserted allele was aligned to the hg38 primary reference chromosomes to
identify compact source intervals. The search used 50-nt exact-match seeds
sampled every 25 nt from both the reported inserted sequence and its reverse
complement. Seed hits were extended into exact alignment blocks.

For each allele, candidate blocks were grouped by source chromosome and strand.
Compact block groups were retained when the inferred source span was no greater
than 5 kb. The best source group was then classified by comparing block order in
query coordinates with block order in source coordinates.

## AB->BA classification

An insertion was classified as AB->BA when the query block order was a non-zero
cyclic shift of the source-coordinate block order. For example, source block
order `[1,2,3]` and inserted block order `[2,3,1]` or `[3,1,2]` are circular
permutations. Reverse-strand events were evaluated against the reverse
source-coordinate order. Colinear copies, reverse colinear copies, and complex
non-cyclic block orders were retained as non-AB->BA source-resolved insertion
classes for comparison.

## Shared filters

The same sequence and source-resolution filters were applied to AB->BA
candidates and to the matched non-AB->BA denominator:

- inserted sequence length 50 to 5,000 bp;
- inferred source sequence present in hg38;
- query coverage >=95%;
- source coverage >=95%;
- query block overlap <=5%;
- source block overlap <=5%;
- inserted-sequence homopolymer tract <20 bp;
- inserted-sequence Shannon entropy >=1.6;
- hg38 N fraction <=5% across the inferred source interval plus 50 kb of
  flanking sequence on each side;
- unique source sequence after quality filtering;
- no VCF repeat annotation indicating transposon/simple-repeat/VNTR/nested
  repeat context.

The only retained case with the same source sequence represented at more than
one genomic locus is the chrX/chrY pseudoautosomal-region source assignment.
This case is one unique inserted allele but two equivalent source rows.

## Collapsing and final sets

Candidates were collapsed by insertion coordinate and inferred source-sequence
identity. Highly similar inserted alleles at the same insertion point were
merged when matching bases covered at least 95% of the shorter allele and at
least 80% of the longer allele.

The final matched source-resolved set contained 327 insertion groups:

- 82 AB->BA insertion/source-sequence groups;
- 245 filtered non-AB->BA groups.

Within the 82 AB->BA set, one chr7 insertion point has two highly similar
inserted-allele records collapsed into one group. The chrX/chrY
pseudoautosomal case is one unique inserted allele with two equivalent source
rows.

## Lower-confidence AB->BA cases

A secondary review flagged 10 of the 82 AB->BA groups as lower confidence
because the AB->BA call was supported by a short segment or a near-boundary
configuration. These include two groups whose AB->BA classification was not
stable under the reverse-complement control and eight additional groups
supported by a small terminal block, overlapping block structure, or another
near-boundary arrangement.

These 10 groups remain in the primary 82 count because they pass the same
source, repeat, uniqueness, and merging filters as the other AB->BA groups.
They are tracked separately in:

```text
results/tables/abba82_circularity_confidence_audit.tsv
results/tables/abba72_excluded_short_segment_supported_cases.tsv
```

## Downstream contrasts

The final 82 AB->BA groups were compared with 245 filtered non-AB->BA
source-resolved insertion groups for:

- source and insertion on the same chromosome;
- source-insertion distance for same-chromosome groups;
- same versus opposite source/insertion orientation for same-chromosome groups;
- breakpoint microhomology at inferred source boundaries;
- repeat, gene, cCRE, ChromHMM, CpG island, simple-repeat, and segmental
  duplication context.

The most pronounced final differences were same-orientation enrichment among
same-chromosome events and terminal fuzzy microhomology enrichment at the
putative circular junction.

## Reverse-complement control

As a robustness control, the analysis was repeated after replacing each
inserted allele sequence by its reverse complement while keeping variant IDs,
insertion coordinates, and genotype metadata fixed. Because the source search
indexes both orientations, this was implemented by reflecting query
coordinates in the existing alignment blocks and flipping query strand, then
rerunning classification, filtering, merging, and downstream feature analysis.

The reverse-complement control recovered the same 327 insertion/source
clusters, with 83 AB->BA groups compared with 82 in the reported orientation.
Eighty AB->BA groups were shared exactly between orientations. Same-orientation
status inverted as expected, while source localization and terminal
microhomology enrichment were preserved.

## Population-genetic handoff

The final 82 AB->BA groups were exported to:

```text
data/processed/genomewide_source.ABBA.tiers_A-C.82_insertions.1000G_phased.vcf
```

The VCF contains the 908-sample Shapeit5/1000G sample set. Shapeit5 phased
genotypes are used when the candidate record was present in the phased callset.
For records absent from Shapeit5, Giggles genotypes are retained as unphased
GT calls for the same sample set. This file is the input used by the companion
local-relatedness analysis in `srl130/eccDNA`.
