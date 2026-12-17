# CellCoal (next version) — what changed


- Hardening, no change of results: the genotype field of the read-count VCF is written as one digit (the compiler could not prove that the allele code fits the buffer), and the BCF writer stops with a message when it runs out of memory instead of using a null pointer.
