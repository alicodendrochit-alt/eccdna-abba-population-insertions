# Reproducibility Notes

The repository includes the code and lightweight final outputs needed to
inspect the analysis, but the full genome-wide discovery run requires raw
inputs that are not stored in GitHub.

## Environment

Python 3.10 or newer is recommended.

Install the minimal package dependencies:

```bash
pip install -r requirements.txt
```

Most discovery scripts use only the Python standard library. `Pillow` is used
by figure-rendering scripts that write PNG panels.

## Raw input layout expected by scripts

The original local project used this layout:

```text
data/raw/
  giggles-genotypes-biallelic.ac0-filtered.vcf.gz
  giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz
  shapeit5-phased-callset_final-vcf.phased.vcf.gz
  chr1.fa.gz ... chr22.fa.gz chrX.fa.gz chrY.fa.gz

data/annotations/
  chromInfo.txt.gz
  gap.txt.gz
  refGene.txt.gz
  simpleRepeat.txt.gz
  genomicSuperDups.txt.gz
  cpgIslandExt.txt.gz
  GRCh38-cCREs.*.bed
  E*_15_coreMarks_hg38lift_mnemonics.bed.gz
```

## Discovery workflow

The high-level workflow is:

1. Extract sequence-resolved inserted alleles from the population SV VCF.
2. Search each inserted allele against hg38 using 50-nt perfect seeds sampled
   every 25 nt from both orientations.
3. Classify compact source-resolved alignments by block order.
4. Rank and filter AB->BA candidates.
5. Build the matched denominator from all source-resolved order classes.
6. Run downstream source/insertion distance, orientation, annotation, repeat,
   microhomology, and reverse-complement control analyses.
7. Export the collapsed 82-record VCF for population-genetic analyses.

Representative commands:

```bash
python scripts/eccdna_sv/extract_insertions_from_vcf.py \
  --vcf data/raw/giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz \
  --max-len 5000 \
  --fasta data/raw/pilot.insertions.fa \
  --metadata data/raw/pilot.insertions.tsv
```

```bash
python scripts/eccdna_sv/run_genomewide_sources.py
```

```bash
python scripts/eccdna_sv/rank_candidates.py
```

```bash
python scripts/eccdna_sv/make_abba_filter_funnel.py
python scripts/eccdna_sv/make_abba_matched_denominator_funnel.py
python scripts/eccdna_sv/make_abba_summary_contrast_panel.py
```

```bash
python scripts/eccdna_sv/run_revcomp_control_from_paf.py
```

```bash
python scripts/eccdna_sv/make_abba82_1000g_phased_vcf.py
```

Several scripts were written for the local analysis directory and assume the
`data/` and `reports/` layout used above. If running from this GitHub package
alone, either recreate that layout or edit the path constants at the top of
the relevant script.

## Built-in sanity checks

Basic classifier tests can be run without raw genomic inputs:

```bash
python scripts/eccdna_sv/test_ab_ba.py
```

The final VCF builder should produce:

```text
records=82
samples=908
shapeit5_phased=49
not_in_shapeit5_unphased_giggles_gt=33
```

## Companion relatedness analysis

The final 82-record VCF is designed to be used by the companion population
relatedness repository:

```text
https://github.com/srl130/eccDNA
```

That repository computes local MRCA/clade-size statistics around the putative
eccDNA-mediated insertions using the phased 1000G haplotype context.
