# CellCoal (next version) — what changed

- **VCF header `##siteRule`.** The VCF of read counts says which sites it lists: those where the called (maximum-likelihood) genotype of at least one cell has an allele different from the reference, with the conditions of `--min-alt-reads`, `--min-alt-vaf`, `-M` and `--keep-true-sites` when they are used. A site with a non-reference read in a cell but with every called genotype homozygous reference is not listed (in `--wga pta`, 39% of the sites without a mutation are listed, in `--wga mda` 22%). Only the header changes.
- **Bug fixed: a user tree (`-T`) with a node of one child** (for example `((a:1,b:1)):1`, extra parentheses) crashed with a segmentation fault; it now stops with a message that shows where.
