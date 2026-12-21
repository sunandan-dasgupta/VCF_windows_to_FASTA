# Changelog

## [1.0.0] — Unreleased

- Initial release of three independent command line programs for chromosome extraction, deterministic reference-coordinate window generation and diploid IUPAC FASTA conversion.
- Support for indexed per position all-sites and biallelic SNP-only VCF/BCF inputs; chromosome extraction also accepts sorted unindexed inputs.
- Optional inclusion/exclusion masks and sample selection during chromosome extraction.
- Explicit non-diploid genotype policy: strict error by default, optional masking to N with QC counts. Malformed genotypes remain errors.
- Optional raw sequences and compressed genomic position maps, with per-window and per-sample QC.

