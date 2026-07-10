# Scripts

`eccdna_sv/` contains the Python workflow used for the AB->BA discovery and
analysis:

- insertion sequence extraction from VCF;
- exact-seed source search;
- AB->BA circular-permutation classification;
- candidate ranking and filtering;
- matched non-AB->BA denominator construction;
- reverse-complement control;
- annotation, repeat, motif, microhomology, and figure/table generation;
- final 82-record VCF export.

Some scripts assume the original local project directory layout. See
`../docs/REPRODUCIBILITY.md` for expected inputs and example commands.
