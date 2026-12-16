# CellCoal (next version) — what changed

- **New option `--vcf-all-sites`** (needs `-C`): the VCF/BCF lists every site of the genome with the reads, likelihoods and true genotype of every cell (`inv` for the sites that no cell calls as variable, ALT `.` when no read shows another base, no `AF` there), also when the reads are streamed. For measuring the error reads at the sites without a mutation or the false positives of a caller. Without it the output is identical to before.
- **New tool `tools/error_reads_by_site.py`**: from a VCF written with `--vcf-all-sites` it gives the error reads of the cells without a mutation by the mutation status of the site (example in the manual, section 5.6).
