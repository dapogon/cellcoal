# CellCoal (next version) — what changed


- Hardening, no change of results: the genotype field of the read-count VCF is written as one digit (the compiler could not prove that the allele code fits the buffer), and the BCF writer stops with a message when it runs out of memory instead of using a null pointer.

- Fix: `-1` (or `--output snv-genotypes`) with `--bam`/`--fastq` crashed at the end of the run (the reads mode has no read counts per site to call the genotypes from). It is now a parameter error that points to `truth.vcf`, as with the other options of the read counts. The reads-mode example of `--help` used `--output snv-genotypes,vcf-gz`, which the reads mode refuses; the example is now valid and the suite runs it. Two tests added.
