# eccDNA-associated AB->BA insertion screen

This repository contains code and lightweight output files for detecting
population structural-variant insertions whose inserted sequence is compatible
with reintegration of a circularly permuted genomic source molecule.

The analysis was developed for the population-genetic component of the eccDNA
insertion project. It screens sequence-resolved insertion alleles
from the 1000 Genomes long-read structural-variant call set, aligns each
inserted allele back to hg38, and classifies alleles whose block order follows
an AB->BA pattern relative to the inferred source interval.

```text
source interval:   A | B
inserted allele:   B | A
```

This pattern is used as a sequence signature consistent with an eccDNA-related
intermediate. The final analysis reports 82 AB->BA insertion/source-sequence
groups and compares them with 245 filtered source-resolved non-AB->BA insertion
groups.

## Example AB->BA insertions

Two representative retained AB->BA calls are shown below. In each case, the
source-aligned blocks are consecutive in hg38 but appear in the inserted allele
as a circular permutation: the allele starts in the downstream block and wraps
back across the inferred circular junction.

![AB->BA example insertion alignments](results/figures/figure2_ac_example_insertions.svg)

The `query block order` column gives the order of source-aligned blocks as they
appear in the inserted allele, after numbering blocks by their order along the
inferred hg38 source interval.

| insertion allele | insertion site | inferred source interval | inserted length | AC | query block order |
| --- | --- | --- | ---: | ---: | --- |
| `chr5-181063688-INS->s268669<s223649<s223648>s1030978<s223645>s268670-259_alt1` | `chr5:181,063,688` | `chr5:180,507,736-180,507,999:+` | 259 bp | 2 | `2,1` |
| `chr3-183528148-INS->s164682>s981165>s164683-306_alt1` | `chr3:183,528,148` | `chr3:180,726,125-180,726,431:+` | 306 bp | 3 | `2,3,1` |

## Repository contents

```text
scripts/eccdna_sv/        Python scripts used for insertion extraction,
                          source search, AB->BA classification, filtering,
                          reverse-complement control, and figure/table output.

data/processed/           Final 82-record VCF and VCF summary table.

results/tables/           Final filter tables, AB->BA cluster table,
                          matched denominator tables, microhomology summaries,
                          repeat/context summaries, and reverse-complement
                          control audits.

results/figures/          Paper-ready SVG/PNG panels generated from the
                          final 82 AB->BA versus 245 non-AB->BA analysis.

docs/                     Method, data dictionary, reproducibility notes,
                          and GitHub upload notes.
```

Large raw inputs are intentionally not included. See
[docs/DATA_DICTIONARY.md](docs/DATA_DICTIONARY.md) and
[docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

## Key outputs

The primary candidate table is:

```text
results/tables/figure_abba_filter_funnel_A-C_clusters.tsv
```

The final VCF handoff for downstream population-genetic analyses is:

```text
data/processed/genomewide_source.ABBA.tiers_A-C.82_insertions.1000G_phased.vcf
```

This VCF contains 82 collapsed AB->BA insertion groups and 908 1000G/Shapeit5
samples. Records present in the Shapeit5 phased VCF retain phased `GT` values;
records absent from that phased callset retain Giggles `GT` calls as unphased
genotypes for the same sample set. Per-record provenance is stored in
`ABBA_PHASE_STATUS` and `ABBA_GT_SOURCE`.

The related local ancestry/relatedness analysis repository is:

```text
https://github.com/srl130/eccDNA
```

That repository uses the 82-insertion VCF as the input for MRCA/local
relatedness analyses.

## Final counts

The final matched denominator analysis contains:

| group | count |
| --- | ---: |
| AB->BA insertion groups | 82 |
| filtered non-AB->BA insertion groups | 245 |
| total filtered source-resolved groups | 327 |

Important contrasts from the final comparison:

| feature | AB->BA | non-AB->BA | Fisher p-value |
| --- | ---: | ---: | ---: |
| same chromosome source and insertion | 80/82 | 219/245 | 0.0215905 |
| same orientation, same-chromosome only | 79/80 | 162/219 | 8.283e-08 |
| terminal fuzzy microhomology >=5 bp | 23/82 | 10/245 | 1.273e-08 |

The reverse-complement control recovered the same 327 insertion/source
clusters, with 83 AB->BA calls versus 82 in the reported orientation. Eighty
AB->BA calls were shared exactly. As expected, the same-orientation signal was
inverted by the reverse-complement transformation, while source localization
and terminal microhomology enrichment were preserved.

## Quick start

To inspect the final results:

```bash
python scripts/eccdna_sv/test_ab_ba.py
```

To rebuild the final 82-record VCF from the local full project outputs:

```bash
python scripts/eccdna_sv/make_abba82_1000g_phased_vcf.py
```

The full discovery workflow requires the raw 1000 Genomes ONT SV VCF, the
Shapeit5 phased VCF, hg38 primary-chromosome FASTA files, and annotation
tracks. Those raw inputs are not stored in this GitHub package.

## Citation and license

This repository is part of an in-progress manuscript analysis. Add the final
paper citation and license before public release.
