# eccDNA-like SV permutation pilot

This folder contains a small pilot workflow for finding population SV alleles
whose inserted sequence looks like a circularly permuted copy of a short source
interval.

The core hypothesis is:

```text
source interval:  A | B
inserted allele:  B | A
```

For a real callset, the intended workflow is:

1. Extract sequence-resolved insertion or delins alleles shorter than 5 kb from
   a population SV VCF.
2. Align each inserted allele back to GRCh38 with minimap2 and emit PAF.
3. Classify alignments whose blocks map to one compact source interval, but in
   a cyclically shifted order in the inserted allele.
4. Join classifications back to VCF genotypes to quantify carrier count and
   allele frequency.

Example commands:

```powershell
python eccdna_sv/extract_insertions_from_vcf.py `
  --vcf giggles-genotypes-biallelic.ac0-filtered.annotated.vcf.gz `
  --max-len 5000 `
  --fasta pilot.insertions.fa `
  --metadata pilot.insertions.tsv

minimap2 -x asm20 -c --secondary=no GRCh38.fa pilot.insertions.fa > pilot.insertions.paf

python eccdna_sv/classify_ab_ba.py `
  --paf pilot.insertions.paf `
  --metadata pilot.insertions.tsv `
  --min-block-len 50 `
  --min-query-coverage 0.80 `
  --max-source-span 10000 `
  --out pilot.ab_ba_candidates.tsv
```

For development without minimap2 or a reference genome, run:

```powershell
python eccdna_sv/test_ab_ba.py
```

