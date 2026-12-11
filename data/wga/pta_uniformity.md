# Calibration of the PTA gain (`--wga pta`): evenness of the depth and allelic imbalance

**What is fitted.** The amplification gain of `--wga pta`: `--gain-sd` (a gain for each haplotype: unbalances the two alleles), `--gain-shared-sd` (a gain for both haplotypes together: depth only), `--gain-len` and the allelic dropout `-D`. They are fitted to two properties of real PTA data at once: (1) how uneven the depth is along the genome (Gini and MAPD of windows of 100 kb) and (2) how unbalanced the two alleles of a heterozygous site are (overdispersion rho of the allele counts and the fraction of sites with one allele lost). The amplification error `-A` is fitted separately (last section); the rest of the preset (`-J5`, `--ado-block`, the PTA error signature) is not calibrated here, and `--wga mda` is not calibrated yet (the real SCMDA numbers are at the end).

Until 2.11.0 the preset was `--gain-sd 0.55 --gain-len 180000 -D0.05` (2.8.1, fitted only to the depth). With one gain per haplotype the same parameter sets the depth unevenness and the allelic imbalance, and the allelic imbalance of that preset was about twice the real one (rho 0.14 against 0.075), as CallMeCell found on real data (9 Dec 2026, its fit of rho at the grid cap of 0.33 against 0.05-0.15 in NA12878).

## Real data

NA12878 (GM12878 cell line, GIAB HG001), Gonzalez-Pena et al. 2021 (SRP178894): 10 PTA cells, 10 SCMDA cells and the bulk, about 30x, GRCh38 (no alt).

**Depth.** Windows of 100 kb on chr1-22, 1/4 of the reads, `tools/seq_summary.py` (cesga-box jobs `cram_summary`). The variation of the bulk (mappability, repeats, GC, gaps) is not made by CellCoal, so the target is the amplification only, PTA and bulk taken as independent and added in quadrature:

| Depth of windows of 100 kb | Bulk | PTA (10 cells; mean, min-max) | Amplification only (PTA minus bulk, in quadrature) |
|---|---|---|---|
| Gini | 0.095 | 0.226 (0.206-0.253) | 0.205 |
| MAPD (median of the absolute log2 ratio of adjacent windows) | 0.028 | 0.208 (0.188-0.228) | 0.206 |

**Allele counts at heterozygous sites** (cesga-box job `hetvaf_counts`, read only): reads of each allele at the GIAB v4.2.1 heterozygous SNPs of chr20:10,000,000-30,000,000 that are in the GIAB confident regions and outside the GIAB difficult regions (10,177 sites), `samtools mpileup` with base and mapping quality 20, no BAQ, duplicates removed. Sites with at least 10 reads of the two alleles are used; `tools/het_overdispersion.py` gives rho (moment estimator, around an allele fraction of 0.5) from the sites with an allele fraction from 0.03 to 0.97 and the fraction of sites outside that range, the allele lost or nearly so ("dropout-like", which includes extreme imbalance as well as dropout):

| Sample | Cells | Mean depth | rho: median (min-max) | Dropout-like sites: median (min-max) | Allele fraction: mean of the cells |
|---|---|---|---|---|---|
| Bulk | 1 | 30.2 | 0.002 | 0.001 | 0.499 |
| PTA | 10 | 24-30 | **0.075** (0.058-0.107) | **0.014** (0.003-0.027) | 0.49-0.51 |
| SCMDA (MDA) | 10 | 18-41 | 0.26 (0.10-0.57) | 0.13 (0.02-0.59) | 0.45-0.53 |

The bulk is a binomial (rho 0): the imbalance is made by the amplification. The rho of PTA agrees with the 0.05-0.15 that CallMeCell fitted with its own model on NA12878 and cord blood. For a beta distribution of the allele fraction rho = 4 Var(fraction), so 0.075 is a standard deviation of about 0.14 of the allele fraction besides the sampling noise.

## Simulation

Counts mode, `-C30 -E0.001 -A0.01 0.002 0 --amp-signature pta --ado-block 5000 -J5`, germline SNPs (`-c`) as the heterozygous sites, the same estimator and the same cuts as in the real data (10 or more reads, 0.03-0.97). One real-data property is matched at a time with a fast emulator of the gain process, and then checked with CellCoal.

| Setting | rho: median (min-max) | Dropout-like sites | Depth: Gini | Depth: MAPD |
|---|---|---|---|---|
| Real PTA | 0.075 (0.058-0.107) | 0.014 | 0.205 | 0.206 |
| 2.8.0, `--gain-sd 0.2 --gain-len 20000 -D0.05` | 0.022 | 0.037 | 0.053 | 0.126 |
| 2.8.1 to 2.11.0, `--gain-sd 0.55 --gain-len 180000 -D0.05` | 0.143 (0.04-0.25) | 0.035 | 0.19-0.21 | 0.16-0.23 |
| **Now:** `--gain-sd 0.37 --gain-shared-sd 0.31 --gain-len 200000 -D0.02` | **0.077** (0.047-0.094) | **0.013** | **0.211** | **0.203** |

Conditions of the last row: rho and dropout-like, 10 cells, 20 Mb, about 7,900 germline heterozygous sites per cell (`-c5e-4`), one simulation; depth, 10 cells, 20 Mb, windows of 100 kb, one simulation. The earlier rows: 20 cells and 2 Mb for rho (so a wider range of the cells) and 4 cells and 10 Mb for the depth.

Reading of the fit: rho depends mainly on `--gain-sd` (about rho = 0.55 x gain-sd squared in CellCoal), the Gini of the depth on both gains and the MAPD on `--gain-len` (longer segments, smaller MAPD). The allelic dropout `-D` was lowered from 0.05 to 0.02 so that the fraction of sites with an allele lost matches the real one, because the extreme imbalance of the gain already puts some sites below the 0.03 cut.

## Limits

One real sample, one lab, one 20 Mb slice (chr20), sites in the GIAB confident regions: the imbalance of regions that are hard to map is not measured. The estimator is the same in the real and the simulated data, but the real counts have reference bias and mapping effects that CellCoal does not simulate (the bulk, with no amplification, has a mean allele fraction of 0.499 and rho 0.002, so they are small here). The values have a spread between simulations of about 0.01-0.02 (the cells have only a few segments in 20 Mb). The depth of the real cells is similar among them (the library was sequenced to about 30x), which `-J5` does not imitate: `-J` describes the variation among cells of a design, not of this dataset. `-D` and `--ado-block` are tuned only through the fraction of sites with an allele lost; the length of the lost segments is not measured.

## Reproduce

Real counts: box job `hetvaf_counts` of `dapogon/cesga-box` (result in `results/box/20261209-1620-hetvaf-counts/counts.tsv.gz`), then `python3 tools/het_overdispersion.py counts counts.tsv.gz`. Simulation: `python3 tools/het_overdispersion.py vcf RESULTS/vcf` on a run with `-c` and read counts, for example `cellcoal -n1 -s10 -l20000000 -u1e-8 -e10000 -c5e-4 -C30 -E0.001 -4 --wga pta`.

## Amplification error (`-A`)

**Target.** Reads that are neither the reference nor the alternative allele at germline heterozygous sites (NA12878, chr20:10-30 Mb, GIAB HG001 v4.2.1 hets outside difficult regions, sites with 20-45 reads). They come from sequencing error (`-E`) and from errors made during amplification (`-A`). The real bulk (no amplification) gives the sequencing error alone.

| Sample | Third-allele fraction of the reads | P(>=1 such read) | P(>=2) | P(>=3) |
|---|---|---|---|---|
| Real bulk | 0.00010 | 0.0032 | 0 | 0 |
| Real PTA (10 cells) | 0.00207 | 0.0541 | 0.0064 | 0.00101 |
| Real SCMDA (10 cells) | 0.00097 | 0.0283 | 0.0007 | 0.00005 |
| Simulated, old preset `-A0.01 0.002 0` | 0.0072 | | | |
| Simulated, new preset `-A0.0028 0.00005 0` (seed 1 / seed 9) | 0.00200 / 0.00193 | 0.0527 / 0.0509 | 0.0064 / 0.0064 | 0.00104 / 0.00095 |

**Conditions.** Counts mode, `-C30 -c3e-3 -s8 -l1000000 -u1e-8 -e10000 -4 -E0.00015 --amp-signature pta`; tri-allelic germline sites (two SNPs on the two haplotypes) are excluded by their true genotype. The real sequencing error is about 0.00015 per base (tests elsewhere use 0.001, which is higher).

**Result.** The old preset made 3.6 times more third-allele reads than the real PTA cells; `-A0.0028 0.00005 0` matches the fraction and the tail (P(>=2), P(>=3)). Only the amount is fitted: the error spectrum is the PTA signature of `--amp-signature pta`, not fitted here.
