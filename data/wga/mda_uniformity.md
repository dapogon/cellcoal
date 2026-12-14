# Calibration of the MDA gain (`--wga mda`): evenness of the depth and allelic imbalance

**What is fitted.** The amplification gain of `--wga mda`: `--gain-sd` (a gain for each haplotype: unbalances the two alleles), `--gain-shared-sd` (a gain for both haplotypes together: depth only), `--gain-len` and the allelic dropout `-D`, with the same method as for PTA (`data/wga/pta_uniformity.md`, the real counts and the estimator are the same). The amplification error `-A` is fitted separately (last section). The rest of the preset (`-J2`, `--ado-block`) is not calibrated: `-J` describes the variation among the cells of a design (the real cells have a coefficient of variation of the depth of 0.36, which is a gamma shape of about 8, but that depends on how the library was sequenced), the length of the lost segments and the amplification errors are not measured here.

Until 2.11.1 the preset was `--gain-sd 0.8 --gain-len 100000 -D0.2`, theoretical values. Its allelic imbalance was already right, but its depth was far too even (it had no gain shared by the two haplotypes).

## Real data

NA12878 (GM12878 cell line, GIAB HG001), Gonzalez-Pena et al. 2021 (SRP178894): 10 single cells amplified by MDA (SCMDA), the bulk and 10 PTA cells for comparison, about 30x, GRCh38 (no alt).

**Depth.** Windows of 100 kb on chr1-22, 1/4 of the reads, `tools/seq_summary.py` (cesga-box jobs `cram_summary`: `box/20261209-1620-cram-scmda10`, `box/20261204-0830-cram-pta10`, `box/20261204-2100-cram-bulk`). The target is the amplification only (cell and bulk taken as independent and added in quadrature, as for PTA):

| Depth of windows of 100 kb | Bulk | PTA (10 cells; mean) | SCMDA (10 cells; mean, min-max) | SCMDA, amplification only (minus bulk, in quadrature) |
|---|---|---|---|---|
| Gini | 0.095 | 0.226 | 0.536 (0.395-0.750) | 0.527 |
| MAPD (median of the absolute log2 ratio of adjacent windows) | 0.028 | 0.208 | 0.819 (0.596-1.001) | 0.81 |
| Coefficient of variation | 0.84 | 0.45 | 1.29 (0.88-2.08) | - |
| Windows with less than 10% of the median depth | 0.041 | 0.050 | 0.106 (0.084-0.163) | - |
| Median depth of the cell (x) | 40.5 | 36.9 | 25.7 (9.6-39.0) | - |
| Duplicate fraction | 0.260 | 0.204 | 0.025 (0.019-0.032) | - |

The SCMDA windows are much more uneven than the PTA ones, and the adjacent windows differ a lot (MAPD 0.8: the depth changes at a scale of less than a window).

**Allele counts at heterozygous sites** (cesga-box job `hetvaf_counts`, read only; the same sites and cuts as for PTA: GIAB v4.2.1 heterozygous SNPs of chr20:10-30 Mb in the confident regions and outside the difficult ones; sites with 10 or more reads of the two alleles; `tools/het_overdispersion.py`):

| SCMDA cell | Sites with 10 or more reads | rho | Dropout-like sites (allele fraction below 0.03 or above 0.97) |
|---|---|---|---|
| C1 | 7,277 | 0.099 | 0.016 |
| C2 | 7,519 | 0.152 | 0.109 |
| C3 | 3,986 | 0.317 | 0.557 |
| C4 | 5,896 | 0.269 | 0.079 |
| C5 | 6,303 | 0.133 | 0.070 |
| C6 | 2,374 | 0.572 | 0.590 |
| C7 | 3,177 | 0.366 | 0.384 |
| C8 | 5,727 | 0.253 | 0.149 |
| C9 | 6,675 | 0.220 | 0.119 |
| C10 | 3,610 | 0.469 | 0.411 |
| **Median** | | **0.26** (0.10-0.57) | **0.13** (0.02-0.59) |

The cells with fewer informative sites (low depth) are the ones with more imbalance and more dropout (the correlation between the number of sites and the dropout-like fraction is about -0.9). The pooled allele fraction is almost flat between 0 and 1 (0.04 per bin of 0.05, a Beta(1, 1)) with an excess in the two extreme bins (0.115 and 0.108).

## Simulation

Counts mode, `-C25 -E0.001 -J2 -A0.05 0.01 0 --ado-block 20000`, germline SNPs (`-c`) as the heterozygous sites, the same estimator and cuts. rho and dropout-like: 20 cells, 3 Mb, about 3,900 germline heterozygous sites per cell; depth: 8 cells, 20 Mb, windows of 100 kb; one simulation each (seeds 11 to 31).

| Setting | rho: median (min-max) | Dropout-like sites: median (min-max) | Depth: Gini | Depth: MAPD |
|---|---|---|---|---|
| Real SCMDA | 0.26 (0.10-0.57) | 0.13 (0.02-0.59) | 0.527 | 0.81 |
| Until 2.11.1: `--gain-sd 0.8 --gain-len 100000 -D0.2` | 0.25 (0.15-0.38) | 0.10 (0.05-0.32) | 0.289 | 0.441 |
| **Now:** `--gain-sd 0.8 --gain-shared-sd 1.0 --gain-len 100000 -D0.2` | **0.23** (0.04-0.55) | **0.12** (0.04-0.24) | **0.517** | **0.792** |

The allelic imbalance (`--gain-sd 0.8`, the only parameter of the old preset that was already right) and the dropout of the preset reproduce the real median values. The depth needed a gain that is shared by the two haplotypes of 1.0 (log-standard deviation); without it the depth was twice too even. With that gain, the evenness of the depth is as real in Gini and in MAPD. A candidate with a larger gain per haplotype (`--gain-sd 1.5`) for the same depth gave rho 0.58 (too unbalanced), which is why the gain shared by both was needed. The pooled allele-fraction histogram has the same flat middle as the real one (0.048 per bin against 0.043), and the extreme bins are lower (0.069 and 0.070 against 0.115 and 0.108).

## Limits

One real sample (10 cells, one lab). The cells of MDA differ much among themselves: in the real data rho goes from 0.10 to 0.57 and the dropout-like fraction from 0.02 to 0.59, and the worst cells are the low-depth ones. CellCoal reproduces the median, but the preset gives all the cells the same gain, so the simulated cells vary less (rho 0.04-0.55, dropout-like 0.04-0.24 here), and the pooled fraction of sites with an allele lost is lower than the real one (0.14 against 0.22 in the two extreme bins). `-P` (variation of the dropout among cells) and `--cell-corr ado-depth=-0.8` give more variation of the dropout among cells (0.03-0.41 in one test) but also change rho, and they were left out of the preset. As for PTA the real counts have reference bias and mapping effects that CellCoal does not simulate, only sites in the GIAB confident regions of chr20:10-30 Mb are used, and the values have a spread between simulations of about 0.02 in rho.

## Reproduce

The real counts: box job `hetvaf_counts` of `dapogon/cesga-box` (`results/box/20261209-1620-hetvaf-counts/counts.tsv.gz`), then `python3 tools/het_overdispersion.py counts counts.tsv.gz`. The simulation: `python3 tools/het_overdispersion.py vcf RESULTS/vcf` on a run with `-c` and read counts, for example `cellcoal -n1 -s20 -l3000000 -u1e-8 -e10000 -c3e-3 -C25 -E0.001 -4 --wga mda`; the depth with `--depth window=100000` (file `coverage.tsv`).

## Amplification error (`-A`)

Same target, method and real numbers as in `data/wga/pta_uniformity.md` (section "Amplification error"). Real SCMDA: third-allele fraction 0.00097, P(>=1) 0.0283, P(>=2) 0.0007, P(>=3) 0.00005; the real bulk (sequencing error alone) 0.00010. The old preset `-A0.05 0.01 0` gave 0.034, 35 times too many. The new `-A0.0012 0.000003 0` (with `-E0.00015`) gives 0.00097, 0.0283, 0.0009 and 0.00009. The real amplification error of SCMDA is therefore lower than that of PTA (the opposite of the theoretical starting values). The variance 0.000006 gave P(>=2) 0.0012, a little too high. The error spectrum is the generic one (no signature).

## Length of the lost segments (`--ado-block`) and `-J`

See the section of the same name in `data/wga/pta_uniformity.md` (table of real SCMDA against `--ado-block` 5000, 20000, 40000 and 80000). The preset keeps `--ado-block 20000`; `-J` is not calibrated.
