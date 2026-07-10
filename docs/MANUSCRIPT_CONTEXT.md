# Manuscript Context

This repository was prepared against the updated manuscript file:

```text
eccDNA with Haiqi/Papers/Manuscipt_v6_eccDNA_insertion_methods_updated.docx
```

The repository text follows the manuscript's current population-analysis
methods:

- insertion alleles between 50 and 5,000 bp;
- 50-nt perfect-match seeds every 25 nt;
- source span no greater than 5 kb;
- shared 95% query/source coverage filter;
- shared <=5% query/source block-overlap filter;
- source interval plus 50 kb flanking hg38 N-content filter;
- unique source sequence after quality filtering;
- repeat-annotated insertion exclusion;
- final merged denominator of 327 source-resolved insertion groups;
- 82 AB->BA groups and 245 filtered non-AB->BA groups;
- 10 lower-confidence AB->BA groups flagged but retained;
- reverse-complement control with 83 AB->BA calls, including 80 exact shared
  calls with the reported orientation.

If the manuscript changes, update:

```text
README.md
docs/METHODS.md
docs/ANALYSIS_SUMMARY.md
docs/DATA_DICTIONARY.md
```
